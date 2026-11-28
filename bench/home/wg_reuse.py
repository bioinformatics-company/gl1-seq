"""Whole-genome certified reuse against full recomputation (home runs; bench/home/README.md, GO.md).

For each read set and update in the config: the original analysis (mapping with minimap2, sorted
BAM, calls per chromosome), then the full arm (map every pair to the new reference, sort, call) and
the reuse arm (gsq reuse-reads, map the pairs it writes, gsq reuse-merge, sort, gsq reuse-regions,
call the compute regions per chromosome, gsq reuse-calls), each step in a fresh process with its
wall time, the peak memory of its largest process and of its whole process tree (the sum of
proportional set sizes, sampled every second), and how much the disks holding the work and sort_tmp
grew; then the merged alignments
against the full ones (multisets of records) and the merged calls against the full ones (VCF bodies,
streamed), and the bytes each arm wrote. Lift-over arms (the config's "liftover": LevioSAM2, AirLift
or any tool, given as command steps) lift the original BAM through one chain file for the whole
reference, built from the verified certificates, and are compared with the full arm read by read
(they do not aim at equality: the kinds of difference are the result).

Every mapping uses one minimap2 build (the ht3 build: stock output plus the ht tag, so that the
tie-free rule can read the original mapping's report; gsq refuses files of two versions), with a
read group naming the sample, so that bcftools names it the same way in every VCF. minimap2 takes k,
w and its index flags from a prebuilt index, not from -x sr, and gsq sees only the command lines: the
run reads both indexes' headers and refuses indexes built with different parameters. bcftools runs
one process per chromosome: a chromosome's start is a natural start, so no region effect arises
(THEORY 14.7), and the per-chromosome outputs are concatenated.

Config keys beyond the paths (config_example_32gb.json): "pipe_full" maps and sorts the full arm in
one pipe (minimap2 | samtools sort, no SAM file: the baseline as a production pipeline runs it);
"audit_bound" (e.g. 1e-4) and "audit_windows" (e.g. 20) run gsq's audits in every reuse arm and
record what they found (a difference is a result, the run goes on); an update with "after": NAME is
a successive correction applied to update NAME's new reference, whose reuse arm starts from NAME's
merged outputs (stationary rule) instead of the original analysis.

Usage: python3 -I wg_reuse.py --config CONFIG.json [--out RESULTS.json]
       python3 -I wg_reuse.py --dry-run                (every step on B20's chr21 data, 100,000 pairs:
                                                         B19_WORK, B20_TOOLS, B20_PYSAM, B28_MM2_HT)
Resuming: a step is skipped when each of its outputs has the PATH.done marker written after the step
succeeded, so a step cut off by a power failure or a crash is run again rather than trusted, and the
marker keeps the step's time, memory and bytes for the results. To redo a step, delete its outputs and
their .done files; if it reads a file that was already removed, delete that file's .done as well (for
the re-mapped pairs' FASTQ, the .done of redo.reuse.json), so that the step writing it runs again.

Disk ("delete_sam", default true): each intermediate goes as soon as its last reader is done: the
re-mapped pairs' FASTQ after their mapping, the merged SAM after its sort, the re-mapped pairs' SAM
after reuse-regions, the full arm's SAM (without "pipe_full") after its sort, and the original
analysis' SAM once every update of its sample is done ("keep_old_sam" keeps it; to add an update to
a finished sample later, delete SAMPLE.old.sam.done so that the original mapping is redone). A merged
BAM equal to the full one is removed after the comparison, its digest kept in the marker
("keep_merged_bam"); the merged files a successive update starts from stay until it is done; the
name-sorted copies go after the lift-over comparisons ("keep_name_sorted"). "sort_tmp" puts samtools
sort's temporary files on another disk. Results are written after every sample and update; each
step's standard error goes to WORK/logs/."""
import argparse
import itertools
import json
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
RSS_PY = ("import resource, subprocess, sys; r = subprocess.run(sys.argv[1:]); "
          "sys.stderr.write('\\nMAXRSS %d\\n' % resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss); "
          "sys.exit(r.returncode)")
GSQ_CLI = "import sys; sys.path.insert(0, sys.argv[1]); from gl1seq.cli import run; sys.exit(run(sys.argv[2:]))"
# samtools and bcftools through pysam, for machines without the binaries (the dry run)
PYSAM_PY = r'''
import sys
import pysam
from pysam import bcftools
tool, args = sys.argv[1], sys.argv[2:]
if tool == "samtools" and args[0] == "depth":     # pysam drops samtools' standard output unless it catches it
    sys.stdout.write(pysam.depth(*args[1:]))
elif tool == "samtools":
    getattr(pysam, args[0])(*args[1:], catch_stdout=False)
else:
    getattr(bcftools, args[0])(*args[1:], catch_stdout=False)
'''


def load_marker(path):
    """The record a finished step left beside its output (PATH.done), or None."""
    try:
        with open(path + ".done") as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def save_marker(path, rec):
    with open(path + ".done.tmp", "w") as f:
        json.dump(rec, f)
    os.replace(path + ".done.tmp", path + ".done")


def finished(path):
    """An output is finished when the step that wrote it succeeded (its marker exists) and the file
    is there, or was removed on purpose after use (consumed: a SAM file whose BAM exists)."""
    m = load_marker(path)
    return m is not None and (bool(m.get("consumed")) or os.path.exists(path))


def newer_inputs(outputs, inputs):
    """Whether an input that still exists changed after the step that wrote `outputs` finished (the
    time of its markers), so that redoing an upstream step redoes the steps that read its output."""
    try:
        t = min(os.path.getmtime(x + ".done") for x in outputs)
    except (OSError, ValueError):
        return True
    return any(os.path.exists(i) and os.path.getmtime(i) > t for i in inputs)


def consume(path):
    """Remove a finished intermediate and keep its marker, so a resumed run does not redo the step
    that wrote it."""
    m = load_marker(path)
    if m is None:
        return
    m["consumed"] = True
    save_marker(path, m)
    if os.path.exists(path):
        os.remove(path)


# ----------------------------------------------------------------------------- measuring a step
def _children(pid):
    out = []
    try:
        for t in os.listdir("/proc/%d/task" % pid):
            try:
                with open("/proc/%d/task/%s/children" % (pid, t)) as f:
                    out += [int(x) for x in f.read().split()]
            except OSError:
                pass
    except OSError:
        pass
    return out


def _pss_kb(p):
    """A process's proportional set size (kB): its private pages plus its share of pages it shares
    with others, such as the parent's memory that forked workers still map. Summed over a process
    tree it counts each page once, which resident sizes (VmRSS) do not. VmRSS where the kernel has no
    smaps_rollup."""
    try:
        with open("/proc/%d/smaps_rollup" % p) as f:
            for line in f:
                if line.startswith("Pss:"):
                    return int(line.split()[1])
    except OSError:
        pass
    try:
        with open("/proc/%d/status" % p) as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1])
    except OSError:
        pass
    return 0


def tree_memory_kb(pid):
    """The memory of a process and all its descendants (kB): the sum of their proportional set sizes."""
    total, todo, seen = 0, [pid], set()
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        total += _pss_kb(p)
        todo += _children(p)
    return total


class Sampler(threading.Thread):
    """While a step runs: the peak of its process tree's memory (tree_memory_kb; every second, every
    tenth of a second during the first three) and the peak space used on the disks given (every ten
    seconds)."""

    def __init__(self, pid, disks):
        super().__init__(daemon=True)
        self.pid, self.disks = pid, disks
        self.peak_kb = 0
        self.disk_peak = {}
        self.halt = threading.Event()

    def run(self):
        t0, last_disk = time.monotonic(), -1e9
        while not self.halt.is_set():
            self.peak_kb = max(self.peak_kb, tree_memory_kb(self.pid))
            now = time.monotonic()
            if now - last_disk >= 10:
                self.sample_disks()
                last_disk = now
            self.halt.wait(0.1 if now - t0 < 3 else 1.0)   # short steps are sampled more often
        self.sample_disks()

    def sample_disks(self):
        for label, path in self.disks.items():
            try:
                used = shutil.disk_usage(path).used
            except OSError:
                continue
            self.disk_peak[label] = max(self.disk_peak.get(label, 0), used)


class Runner:
    def __init__(self, cfg, log):
        self.cfg, self.log = cfg, log
        self.env = dict(os.environ, PYTHONPATH=ROOT + (os.pathsep + cfg["pysam"] if cfg.get("pysam") else ""))
        self.disks, devs = {}, set()
        for label in ("work", "sort_tmp"):           # one entry per device: the same disk is not counted twice
            p = cfg.get(label)
            if p and os.path.isdir(p) and os.stat(p).st_dev not in devs:
                devs.add(os.stat(p).st_dev)
                self.disks[label] = p

    def run(self, step, args, out=None, outputs=(), ok=(0,), inputs=()):
        """Run args (stdout to `out`, written under a temporary name and renamed when the step
        succeeds), measured, unless every output is finished and no input changed since; a skipped
        step's record comes back from its marker. An exit status in `ok` counts as success (gsq's 3:
        an audit found a difference)."""
        if outputs and all(finished(x) for x in outputs) and not newer_inputs(outputs, inputs):
            rec = (load_marker(outputs[0]) or {}).get("log")
            if rec:
                self.log[step] = rec
            return self.log.get(step)
        base = {}
        for label, path in self.disks.items():
            base[label] = shutil.disk_usage(path).used
        t0 = time.perf_counter()
        with (open(out + ".part", "w") if out else open(os.devnull, "w")) as f:
            p = subprocess.Popen([sys.executable, "-c", RSS_PY] + [str(x) for x in args], stdout=f,
                                 stderr=subprocess.PIPE, env=self.env, text=True, errors="replace")
            smp = Sampler(p.pid, self.disks)
            smp.start()
            _, err = p.communicate()
            smp.halt.set()
            smp.join()
        wall = time.perf_counter() - t0
        logs = os.path.join(self.cfg["work"], "logs")
        os.makedirs(logs, exist_ok=True)
        with open(os.path.join(logs, re.sub(r"[^A-Za-z0-9_.+-]+", "_", step) + ".err"), "w") as f:
            f.write(err[-(1 << 20):])
        if p.returncode not in ok:
            raise SystemExit("step %s failed (exit %d): %s" % (step, p.returncode, err[-3000:]))
        if out:
            os.replace(out + ".part", out)
        found = re.findall(r"MAXRSS (\d+)", err)
        rec = {"s": wall, "peak_rss_mb": int(found[-1]) / 1024 if found else None,
               "peak_tree_mb": smp.peak_kb / 1024,
               "disk_growth_gb": {k: (smp.disk_peak.get(k, base[k]) - base[k]) / 1e9 for k in base},
               "bytes": sum(os.path.getsize(x) for x in set(outputs) | ({out} if out else set()) if os.path.exists(x))}
        if p.returncode:
            rec["exit"] = p.returncode
        self.log[step] = rec
        for x in outputs:
            save_marker(x, {"step": step, "log": rec})
        print("%-40s %8.1f s %8.0f MB (tree %.0f MB)" % (step, wall, rec["peak_rss_mb"] or 0, rec["peak_tree_mb"]),
              flush=True)
        return rec

    def tool(self, name):
        """samtools or bcftools: the binary, or ["python", -c, PYSAM_PY, name] through pysam."""
        b = self.cfg.get(name, name)
        return [sys.executable, "-c", PYSAM_PY, name] if b == "pysam" else [b]

    def gsq(self, step, args, outputs=(), ok=(0,), inputs=()):
        """A gsq command; its JSON result is kept beside its first output (so that each sample and
        update keeps its own, and a resumed run reads it back)."""
        cmd = [sys.executable, "-I", "-c", GSQ_CLI, ROOT, "--json"] + list(args)
        out = (outputs[0] + ".gsq.json" if outputs else
               os.path.join(self.cfg["work"], "logs", step.replace(" ", "_") + ".json"))
        self.run(step, cmd, out, tuple(outputs), ok, inputs)
        with open(out) as f:
            return json.loads(f.read() or "{}")


def mm2_args(cfg, index, r1, r2, sample):
    rg = "@RG\\tID:%s\\tSM:%s" % (sample, sample)
    return [cfg["minimap2"], "-ax", "sr", "-t", cfg["threads"], "--secondary=no", "-R", rg, index, r1, r2]


def mm2(r, cfg, step, index, r1, r2, out, sample):
    return r.run(step, mm2_args(cfg, index, r1, r2, sample), out, (out,), inputs=(index, r1, r2))


def sort_tmp(cfg, bam):
    """samtools sort's temporary files: beside the output, or under the config's "sort_tmp" (a faster
    disk than the one holding the BAMs, such as the internal SSD when the work is on a hard disk)."""
    return ["-T", os.path.join(cfg["sort_tmp"], os.path.basename(bam))] if cfg.get("sort_tmp") else []


def sort_args(r, cfg, bam, src):
    return (r.tool("samtools") + ["sort", "-@", str(cfg.get("sort_threads", 4)), "-m", cfg.get("sort_mem", "1500M")]
            + sort_tmp(cfg, bam) + ["-o", bam, src])


def sort_index(r, cfg, step, sam, bam):
    r.run(step + " sort", sort_args(r, cfg, bam, sam), None, (bam,), inputs=(sam,))
    r.run(step + " index", r.tool("samtools") + ["index", bam], None, (bam + ".bai",), inputs=(bam,))


def map_sort_index(r, cfg, step, index, r1, r2, bam, sample):
    """minimap2 | samtools sort as one step (no SAM file), then the index: the full arm as a
    production pipeline runs it. Its memory is the two processes together (the tree's peak)."""
    cmd = " ".join(shlex.quote(str(x)) for x in mm2_args(cfg, index, r1, r2, sample))
    cmd += " | " + " ".join(shlex.quote(str(x)) for x in sort_args(r, cfg, bam, "-"))
    r.run(step + " map+sort", ["bash", "-o", "pipefail", "-c", cmd], None, (bam,), inputs=(index, r1, r2))
    r.run(step + " index", r.tool("samtools") + ["index", bam], None, (bam + ".bai",), inputs=(bam,))


def index_parameters(mmi):
    """(w, k, b, flag) from a minimap2 index's header (index.c mm_idx_dump: "MMI\\2", then
    uint32 w, k, b, n_seq, flag)."""
    with open(mmi, "rb") as f:
        h = f.read(24)
    if len(h) < 24 or h[:4] != b"MMI\x02":
        raise SystemExit("%s is not a minimap2 index" % mmi)
    w, k, b, n_seq, flag = struct.unpack("<5I", h[4:24])
    return {"w": w, "k": k, "b": b, "flag": flag, "sequences": n_seq}


STALE_NOTE = ("##gsq_caller=bcftools mpileup | bcftools call -mv, then INFO/MQSBZ and INFO/BQBZ removed from INDEL "
              "records: bcftools computes these two tests for SNVs only and leaves the last SNV candidate's values in "
              "its call structure, which it writes into the next indel records (bam2bcf.c, bcf_call_combine), a "
              "dependency on an arbitrarily distant earlier site\n")
_STALE = re.compile(r";?\b(MQSBZ|BQBZ)=[^;\t]*")


def strip_stale(src, dst):
    """Copy a VCF, removing INFO/MQSBZ and INFO/BQBZ from INDEL records (STALE_NOTE) and adding the
    note to the header; returns the number of indel records changed."""
    n = 0
    with open(src) as f, open(dst, "w") as o:
        for line in f:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    o.write(STALE_NOTE)
                o.write(line)
                continue
            c = line.split("\t", 8)
            if len(c) > 7 and "INDEL" in c[7].split(";"):
                info = _STALE.sub("", c[7]).lstrip(";") or "."
                if info != c[7]:
                    n += 1
                    c[7] = info
                    line = "\t".join(c)
            o.write(line)
    return n


# bcftools mpileup reads every read: its per-file depth cap (-d, 250 by default) skips the reads that
# start at the current column once that many are held, so which reads count depends on their order
# in the BAM among reads that start at the same position and, at a region's start, on reads outside
# it (htslib bam_plp_push). Without the cap a column's reads are the BAM's, whatever their order.
CALL_MAX_DEPTH = 2147483647
# Above 255 bases at a column, htslib's errmod_cal keeps a random 255 of them for the genotype
# likelihoods, from one generator per process (seeded once by mpileup, --seed 0): such a column's
# calls depend on its bases' order and on every earlier such column the process computed. A
# sequence whose regions hold a column covered by more reads than this is called whole, as full
# recomputation calls it (call/bcftools-mpileup/3; THEORY §14.7).
DEEP_COLUMN = 255


def mpileup_options(cfg):
    return ["-a", "AD,DP", "-d", str(int(cfg.get("call_max_depth", CALL_MAX_DEPTH)))]


def call_per_chromosome(r, cfg, step, ref, bam, out_vcf, chroms, bed=None, whole=()):
    """bcftools mpileup | bcftools call, one job per chromosome (cfg["call_jobs"] at a time), then
    concatenated, and INFO/MQSBZ and INFO/BQBZ removed from indel records (STALE_NOTE; the config's
    "strip_stale_indel_fields": false keeps bcftools' output as it is). With `bed`, only the
    chromosomes it names, each restricted to its lines, and the chromosomes in `whole`, each called
    whole as the full arm calls it. A call made with other options, or other whole chromosomes, is
    redone, its parts too (the options are kept in the step's record)."""
    strip = bool(cfg.get("strip_stale_indel_fields", True))
    caller = {"mpileup": mpileup_options(cfg), "call": ["-mv"], "whole": sorted(whole)}
    prev = {}
    if finished(out_vcf) and not newer_inputs((out_vcf,), (bam, bed or "")):
        prev = (load_marker(out_vcf) or {}).get("log") or {}  # done, with the same options and post-processing
        if prev.get("caller") == caller and (bool(prev.get("stripped", False)) == strip   # (a VCF made without
                                             or prev.get("chromosomes") == 0):           # it is redone from its
            r.log[step] = prev                                                          # parts)
            return
    from concurrent.futures import ThreadPoolExecutor, as_completed
    if os.path.exists(out_vcf + ".done"):           # an earlier run's record must not outlive the file it describes
        os.remove(out_vcf + ".done")
    bt = r.tool("bcftools")
    work = out_vcf + ".parts"
    os.makedirs(work, exist_ok=True)
    sig = os.path.join(work, "caller.json")
    try:
        with open(sig) as f:
            same = json.load(f) == caller
    except (OSError, ValueError):
        same = False
    if not same:                                     # parts made with other options are not reused
        for x in os.listdir(work):
            if x.endswith((".vcf.gz", ".err", ".bed", ".tmp")) or x == "elapsed.json":
                os.remove(os.path.join(work, x))
        with open(sig, "w") as f:
            json.dump(caller, f)
    beds = {}
    if bed:
        with open(bed) as f:
            for line in f:
                beds.setdefault(line.split("\t")[0], []).append(line)
    todo, parts = [], []
    newest = max(os.path.getmtime(x) for x in (bam, bed) if x and os.path.exists(x))
    for c in chroms:
        if bed and c not in beds and c not in whole:
            continue
        part = os.path.join(work, c + ".vcf.gz")
        parts.append(part)
        if os.path.exists(part) and os.path.getmtime(part) >= newest:
            continue                                 # a chromosome done before an interruption, from this BAM
        region = ["-r", c]
        if bed and c not in whole:
            cb = os.path.join(work, c + ".bed")
            with open(cb, "w") as f:
                f.writelines(beds[c])
            region = ["-R", cb]
        todo.append((c, region, part))

    def job(item):                                   # mpileup piped into call: no all-sites file on disk
        c, region, part = item
        q = lambda xs: " ".join(shlex.quote(str(x)) for x in xs)          # noqa: E731
        cmd = (q(bt + ["mpileup", "-f", ref] + mpileup_options(cfg) + region + ["-Ou", bam]) + " | "
               + q(bt + ["call", "-mv", "-Oz", "-o", part + ".tmp", "-"]))
        with open(part + ".err", "w") as err:
            p = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], env=r.env, stdout=subprocess.DEVNULL, stderr=err)
        if p.returncode:
            with open(part + ".err") as f:
                raise SystemExit("calling %s failed (exit %d): %s" % (c, p.returncode, f.read()[-2000:]))
        os.replace(part + ".tmp", part)
    # the step's clock survives an interruption: each finished chromosome writes the time so far, and
    # a resumed step adds to it (the chromosomes it reuses were timed by the interrupted run)
    clock = os.path.join(work, "elapsed.json")
    reused = len(parts) - len(todo)
    before = 0.0
    if reused:
        try:
            with open(clock) as f:
                before = float(json.load(f)["s"])
        except (OSError, ValueError, KeyError):
            before = float(prev.get("s", 0.0)) if reused == len(parts) else 0.0   # redone from its parts only
    t0 = time.perf_counter()

    def tick():
        with open(clock + ".tmp", "w") as f:
            json.dump({"s": before + time.perf_counter() - t0}, f)
        os.replace(clock + ".tmp", clock)
    with ThreadPoolExecutor(int(cfg.get("call_jobs", 4))) as ex:
        for fut in as_completed([ex.submit(job, x) for x in todo]):
            fut.result()
            tick()
    stripped = None
    if not parts:                                    # nothing to call: the caller writes a header-only VCF
        open(out_vcf + ".tmp", "w").close()
    else:
        subprocess.run(bt + ["concat", "-Ov", "-o", out_vcf + ".tmp"] + parts, check=True, env=r.env,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if strip:
            stripped = strip_stale(out_vcf + ".tmp", out_vcf + ".tmp2")
            os.replace(out_vcf + ".tmp2", out_vcf + ".tmp")
    os.replace(out_vcf + ".tmp", out_vcf)
    r.log[step] = {"s": before + time.perf_counter() - t0, "chromosomes": len(parts),
                   "bytes": os.path.getsize(out_vcf), "stripped": strip, "caller": caller}
    if whole:
        r.log[step]["whole_chromosomes"] = len(whole)
    if stripped is not None:
        r.log[step]["indel_records_stripped"] = stripped
    if reused:
        r.log[step]["resumed_chromosomes"] = reused
    save_marker(out_vcf, {"step": step, "log": r.log[step]})
    if os.path.exists(clock):
        os.remove(clock)
    print("%-40s %8.1f s (%d chromosomes)" % (step, r.log[step]["s"], len(parts)), flush=True)


def deep_limit(cfg):
    """DEEP_COLUMN, or a lower limit from the config (a test of the whole-sequence calls: a lower
    limit calls more sequences whole, which changes no call)."""
    v = int(cfg.get("deep_column", DEEP_COLUMN))
    if not 0 <= v <= DEEP_COLUMN:
        raise SystemExit("deep_column is at most %d (errmod_cal samples columns above it)" % DEEP_COLUMN)
    return v


def _deep(r, bam, region, bed=None, limit=DEEP_COLUMN):
    """Whether `region` of `bam` (restricted to `bed`'s lines) holds a column covered by more than
    `limit` reads: samtools depth, with mpileup's read filters (unmapped, secondary, QC-failed and
    duplicate records left out), deletions counted (-J), so that it counts at least the bases
    errmod_cal is given for an SNV (deletions left out) or an indel (deletions in; mpileup calls
    indels only below 250 reads, -L, but the count does not rely on it)."""
    q = lambda xs: " ".join(shlex.quote(str(x)) for x in xs)          # noqa: E731
    cmd = (q(r.tool("samtools") + ["depth", "-J", "-r", region] + (["-b", bed] if bed else []) + [bam])
           + " | awk -v L=%d '$3 > L {f = 1} END {print f + 0, NR + 0}'" % limit)
    p = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], env=r.env, capture_output=True, text=True)
    out = p.stdout.split()
    if p.returncode or len(out) != 2 or out[0] not in ("0", "1"):
        raise SystemExit("samtools depth -r %s %s failed (exit %d): %s" % (region, bam, p.returncode, p.stderr[-2000:]))
    return out[0] == "1", int(out[1])


def deep_sequences(r, cfg, step, regions_bed, merged_bam, old_bam, moved, windows, out_json):
    """The sequences to call whole (DEEP_COLUMN): those whose regions hold a column covered by more
    than 255 reads in the merged alignments, or in the old ones (over the same regions, or over the
    whole sequence when its coordinates moved: `moved`), where bcftools' calls depend on every such
    column before them; and the call audit's windows (new coordinates) that hold such a column in
    the merged alignments on the other sequences, which a region call cannot recompute and the
    audit leaves out. Kept in `out_json`, redone when an input changed."""
    if finished(out_json) and not newer_inputs((out_json,), (regions_bed, merged_bam, old_bam)):
        with open(out_json) as f:
            res = json.load(f)
        if res.get("limit") == deep_limit(cfg):
            r.log[step] = (load_marker(out_json) or {}).get("log") or {}
            return res
    from concurrent.futures import ThreadPoolExecutor
    t0 = time.perf_counter()
    work = out_json + ".d"
    os.makedirs(work, exist_ok=True)
    beds = {}
    with open(regions_bed) as f:
        for line in f:
            if line.strip():
                beds.setdefault(line.split("\t")[0], []).append(line)
    jobs = []
    for nm, lines in beds.items():
        b = os.path.join(work, nm + ".bed")
        with open(b, "w") as f:
            f.writelines(lines)
        jobs.append(("merged", nm, merged_bam, nm, b))
        jobs.append(("old", nm, old_bam, nm, None if nm in moved else b))
    for nm, v in (windows or {}).items():
        for x, y in v:
            jobs.append(("window", (nm, x, y), merged_bam, "%s:%d-%d" % (nm, x + 1, y), None))
    no_old = not os.path.exists(old_bam)             # removed: every sequence with a region is called whole
    limit = deep_limit(cfg)
    with ThreadPoolExecutor(int(cfg.get("call_jobs", 4))) as ex:
        found = list(ex.map(lambda j: (True, 0) if (j[0] == "old" and no_old) else _deep(r, j[2], j[3], j[4], limit),
                            jobs))
    hits = [(j[0], j[1], f[0]) for j, f in zip(jobs, found)]
    columns = {k: sum(f[1] for j, f in zip(jobs, found) if j[0] == k) for k in ("merged", "old", "window")}
    whole = sorted({nm for kind, nm, hit in hits if hit and kind != "window"})
    skip = sorted({w for kind, w, hit in hits if hit and kind == "window" and w[0] not in whole})
    res = {"limit": limit, "whole": whole, "audit_windows_skipped": [list(w) for w in skip],
           "sequences_with_regions": len(beds), "old_alignments_missing": no_old,
           "deep_in_merged": sorted({nm for kind, nm, hit in hits if hit and kind == "merged"}),
           "deep_in_old": sorted({nm for kind, nm, hit in hits if hit and kind == "old"}),
           "columns_counted": columns}
    with open(out_json + ".tmp", "w") as f:
        json.dump(res, f)
    os.replace(out_json + ".tmp", out_json)
    r.log[step] = {"s": time.perf_counter() - t0, "whole_chromosomes": len(whole), "sequences_with_regions": len(beds),
                   "audit_windows_skipped": len(skip), "bytes": os.path.getsize(out_json)}
    save_marker(out_json, {"step": step, "log": r.log[step]})
    print("%-40s %8.1f s (%d of %d sequences with regions to call whole)" % (
        step, r.log[step]["s"], len(whole), len(beds)), flush=True)
    return res


_MULTISETS = {}


def record_multiset(r, bam):
    """(records, order-free 64-bit digest) of a BAM's records, as text, ht and float tags canonical;
    computed once per file version and kept in the BAM's marker, so that it survives the BAM's
    removal (a merged BAM equal to the full one is removed after the comparison)."""
    m = load_marker(bam)
    if not os.path.exists(bam):
        if m and m.get("multiset"):
            return tuple(m["multiset"])
        raise SystemExit("%s is missing and its record multiset was not kept" % bam)
    st = os.stat(bam)
    version = [st.st_size, st.st_mtime_ns]
    if m and m.get("multiset") and m.get("multiset_of") == version:
        return tuple(m["multiset"])
    key = (os.path.realpath(bam), st.st_size, st.st_mtime_ns)
    if key not in _MULTISETS:
        _MULTISETS[key] = _record_multiset(r, bam)
    if m is not None:
        m["multiset"], m["multiset_of"] = list(_MULTISETS[key]), version
        save_marker(bam, m)
    return _MULTISETS[key]


# one region of a BAM file: (records, sum of record hashes mod 2^64), printed by a worker process
DIGEST_PY = r'''
import json, re, subprocess, sys
sys.path.insert(0, sys.argv[1])
from gl1seq import pipeline as PL
st, bam, region = json.loads(sys.argv[2]), sys.argv[3], sys.argv[4:]
p = subprocess.Popen(st + ["view", bam] + region, stdout=subprocess.PIPE)
ht = re.compile(rb"\tht:i:\d+")
n = acc = 0
for line in p.stdout:
    n += 1
    acc = (acc + PL.name_hash(PL.canonical_record(ht.sub(b"", line)))) & PL.M64
p.wait()
if p.returncode:
    sys.exit("samtools view failed")
print(n, acc)
'''


def _record_multiset(r, bam):
    """The multiset digest of a BAM's records: a sum of record hashes mod 2^64, so the regions of an
    indexed BAM (each reference sequence, and "*" for the unplaced reads) are digested by
    cfg["compare_jobs"] worker processes and added; the regions' record count is checked against
    samtools idxstats, and on any mismatch the whole file is read in one process."""
    jobs = int(r.cfg.get("compare_jobs", r.cfg.get("call_jobs", 4)))
    st = r.tool("samtools")

    def run(region):
        p = subprocess.run([sys.executable, "-c", DIGEST_PY, ROOT, json.dumps(st), bam] + region,
                           capture_output=True, text=True, env=r.env)
        if p.returncode:
            raise SystemExit("digesting %s %s failed: %s" % (bam, " ".join(region), p.stderr[-2000:]))
        n, acc = p.stdout.split()
        return int(n), int(acc)
    if jobs > 1 and os.path.exists(bam + ".bai"):
        p = subprocess.run(st + ["idxstats", bam], capture_output=True, text=True, env=r.env)
        rows = [x.split("\t") for x in p.stdout.splitlines() if x.count("\t") >= 3] if p.returncode == 0 else []
        if rows:
            total = sum(int(x[2]) + int(x[3]) for x in rows)
            regions = [x[0] for x in sorted(rows, key=lambda x: -int(x[1])) if int(x[2]) + int(x[3]) > 0]
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(jobs) as ex:
                parts = list(ex.map(run, [[x] for x in regions]))
            n = sum(x[0] for x in parts)
            if n == total:
                return n, "%016x" % (sum(x[1] for x in parts) & 0xFFFFFFFFFFFFFFFF)
    n, acc = run([])
    return n, "%016x" % acc


def vcf_bodies_equal(a, b):
    """(equal, records in a, first differing record number or None): the two VCFs' record lines,
    streamed in order (a whole genome's calls are not held in memory)."""
    def body(path):
        with open(path) as f:
            for line in f:
                if not line.startswith("#"):
                    yield line
    n, first = 0, None
    for x, y in itertools.zip_longest(body(a), body(b)):
        if x is not None:
            n += 1
        if x != y and first is None:
            first = n
    return first is None, n, first


def chromosomes(fai):
    with open(fai) as f:
        return [line.split("\t")[0] for line in f if line.strip()]


def seq_digest(fa, name):
    """SHA-256 of one sequence's residues (line breaks removed), read through the .fai index."""
    import hashlib
    with open(fa + ".fai") as f:
        for line in f:
            x = line.split("\t")
            if x[0] == name:
                n, off, lb, lw = int(x[1]), int(x[2]), int(x[3]), int(x[4])
                break
        else:
            raise SystemExit("no %s in %s.fai" % (name, fa))
    span = (n // lb) * lw + n % lb if lb else 0
    h, got = hashlib.sha256(), 0
    with open(fa, "rb") as f:
        f.seek(off)
        while span > 0:
            b = f.read(min(span, 1 << 24))
            if not b:
                break
            span -= len(b)
            b = b.translate(None, b"\r\n")
            got += len(b)
            h.update(b)
    if got != n:
        raise SystemExit("%s in %s: %d residues read, %d indexed" % (name, fa, got, n))
    return h.hexdigest()


def genome_chain(r, upd, old_fa, new_fa, path, budget):
    """One UCSC chain file over the whole reference, for lift-over tools: each certificate's verified
    map (`gsq verify CERT --chain`, a chain carrying no proof of its own, with its certificate beside
    it) and an identity chain for every sequence that no certificate changes (checked: the same
    residues in both references, or the run stops). A certificate applies to the sequence its file
    is named after (chr1.gsq, as make_updates.py writes) or that the update's "certificate_names"
    gives; certificates here have one input, the same sequence in the old reference."""
    if os.path.exists(path):                         # written whole (renamed into place); its steps' times
        if r is not None:                            # come back from its marker
            for step, rec in ((load_marker(path) or {}).get("logs") or {}).items():
                r.log[step] = rec
        return path

    def sizes(fai):
        with open(fai) as f:
            return [(x.split("\t")[0], int(x.split("\t")[1])) for x in f if x.strip()]
    old, new = sizes(old_fa + ".fai"), dict(sizes(new_fa + ".fai"))
    names = upd.get("certificate_names", {})
    covered, parts, steps = set(), [], []
    for cert in upd["certificates"]:
        base = os.path.basename(cert)
        nm = names.get(base) or (base[:-4] if base.endswith(".gsq") else base)
        if nm not in new:
            raise SystemExit("no sequence named %s for certificate %s: give it in the update's certificate_names"
                             % (nm, cert))
        tmp = "%s.%s.chain" % (path, nm)
        r.gsq("chain " + nm, ["verify", cert, "--chain", tmp, "--names", "%s,%s" % (nm, nm)] + budget, (tmp,))
        steps.append("chain " + nm)
        with open(tmp) as f:
            parts.append(f.read())
        covered.add(nm)
    out, cid = [], 0
    for text in parts:
        for line in text.splitlines():
            if line.startswith("chain "):
                cid += 1
                f = line.split()
                f[-1] = str(cid)
                line = " ".join(f)
            out.append(line)
    for nm, n in old:
        if nm in covered or nm not in new:          # a sequence the new reference drops gets no chain
            continue
        if new[nm] != n or seq_digest(old_fa, nm) != seq_digest(new_fa, nm):
            raise SystemExit("%s differs between the references but no certificate covers it" % nm)
        cid += 1
        out += ["chain %d %s %d + 0 %d %s %d + 0 %d %d" % (n, nm, n, n, nm, n, n, cid), str(n), ""]
    with open(path + ".tmp", "w") as f:
        f.write("\n".join(out) + "\n")
    os.replace(path + ".tmp", path)
    if r is not None:
        save_marker(path, {"step": "genome chain", "logs": {x: r.log.get(x) for x in steps}})
    return path


def _primary_groups(stream):
    """(read name, {segment: core fields}) per read of name-sorted SAM text; core fields as B23
    compares them: FLAG, RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN of each primary record."""
    cur, prim = None, {}
    for line in stream:
        c = line.split(b"\t", 9)
        if c[0] != cur:
            if cur is not None:
                yield cur, prim
            cur, prim = c[0], {}
        f = int(c[1])
        if not f & 0x900:
            prim[f & 0xC0] = c[1:9]
    if cur is not None:
        yield cur, prim


def pair_kind(p, q):
    """How two reads' primary records ({segment: core fields}) differ: equal; mapped_unmapped (a
    segment mapped in one file only); placement (RNAME, POS or CIGAR); other (any other field, or
    other segments); mapq_only. A read takes the first kind that applies to any segment, in the
    order mapped_unmapped, placement, other, mapq_only."""
    if p == q:
        return "equal"
    if set(p) != set(q):
        return "other"
    kinds = set()
    for seg in p:
        a, b = p[seg], q[seg]
        if (int(a[0]) & 4) != (int(b[0]) & 4):
            kinds.add("mapped_unmapped")
        elif a[1] != b[1] or a[2] != b[2] or a[4] != b[4]:
            kinds.add("placement")
        elif a[3] != b[3] and a[:3] + a[4:] == b[:3] + b[4:]:
            kinds.add("mapq_only")
        elif a != b:
            kinds.add("other")
    for k in ("mapped_unmapped", "placement", "other", "mapq_only"):
        if k in kinds:
            return k
    return "equal"


def join_by_name(ga, gb, missing):
    """(a, b) for every name both streams of (name, value) hold, the streams being in the same name
    order (both sorted by one samtools sort -n); missing[0] counts the names only one holds. A name
    one stream holds from before a matched name was never in the other, so it is counted and
    dropped then: memory follows the lag between the streams, not the number of missing names."""
    from collections import OrderedDict
    gens, wait, live = (ga, gb), (OrderedDict(), OrderedDict()), [True, True]
    while any(live):
        for i in (0, 1):
            if not live[i]:
                continue
            item = next(gens[i], None)
            if item is None:
                live[i] = False
                continue
            nm, val = item
            other = wait[1 - i]
            if nm in other:
                while True:
                    k, q = other.popitem(last=False)
                    if k == nm:
                        break
                    missing[0] += 1
                yield (val, q) if i == 0 else (q, val)
            else:
                wait[i][nm] = val
    missing[0] += len(wait[0]) + len(wait[1])


def compare_pairs(r, cfg, full_bam, arm_bam):
    """Reads whose primary records differ between the full arm and a lift-over arm, by kind
    (pair_kind): both files sorted by name with the same samtools and streamed together (reads in
    one file only are counted as missing). Tags are not compared, since lift-over tools rewrite some."""
    st = r.tool("samtools")
    procs = []
    for bam in (full_bam, arm_bam):
        ns = bam + ".nsort.bam"
        if not (os.path.exists(ns) and os.path.getmtime(ns) >= os.path.getmtime(bam)):
            subprocess.run(st + ["sort", "-n", "-@", str(cfg.get("sort_threads", 4)),
                                 "-m", cfg.get("sort_mem", "1500M")] + sort_tmp(cfg, ns)
                           + ["-o", ns + ".tmp.bam", bam], check=True, env=r.env,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            os.replace(ns + ".tmp.bam", ns)
        procs.append(subprocess.Popen(st + ["view", ns], stdout=subprocess.PIPE, env=r.env))
    counts = dict.fromkeys(("reads", "equal", "mapq_only", "placement", "mapped_unmapped", "other", "missing"), 0)
    missing = [0]
    for p, q in join_by_name(_primary_groups(procs[0].stdout), _primary_groups(procs[1].stdout), missing):
        counts["reads"] += 1
        counts[pair_kind(p, q)] += 1
    for x in procs:
        x.wait()
        if x.returncode:
            raise SystemExit("samtools view failed while comparing %s with %s" % (arm_bam, full_bam))
    counts["missing"] = missing[0]
    return counts


def fill_output(arm, ph, P, cfg):
    """The path of a lift-over arm's final BAM, its placeholders filled."""
    out = arm["output"]
    for k, v in dict(ph, out=P("lift." + arm["name"]), **cfg.get("tools", {})).items():
        out = out.replace("{%s}" % k, str(v))
    return out


def liftover_arms(r, cfg, upd, ph, full_bam, budget, P):
    """The lift-over tools the config names, each a list of command steps with {placeholders}
    (old_bam, old_sam, old_fa, new_fa, chain, threads, out, r1, r2, minimap2, and the config's
    "tools"), timed like every other step; each arm's final BAM is compared with the full arm,
    read by read. Lift-over tools do not aim at equality with full re-mapping, so the comparison
    reports kinds of difference (placement, mapping quality only, mapped in one file only)."""
    res, outs = {}, []
    for arm in cfg.get("liftover", []):
        if not arm.get("enabled", True):
            continue
        name = arm["name"]
        if not os.path.exists(ph["old_bam"]) and not finished(fill_output(arm, ph, P, cfg)):
            res[name] = {"skipped": "the BAM it lifts (%s) was removed after its update was done" % ph["old_bam"]}
            print(name, json.dumps(res[name]), flush=True)
            continue
        vals = dict(ph, out=P("lift." + name), **cfg.get("tools", {}))
        if any("{chain}" in a for st in arm["steps"] for a in st):
            vals["chain"] = genome_chain(r, upd, ph["old_fa"], ph["new_fa"], P("genome.chain"), budget)

        def fill(a):
            for k, v in vals.items():
                a = a.replace("{%s}" % k, str(v))
            return a
        out_bam = fill(arm["output"])
        outs.append(out_bam)
        steps = ["lift %s %d" % (name, i + 1) for i in range(len(arm["steps"]))]
        if finished(out_bam):
            for label, rec in ((load_marker(out_bam) or {}).get("logs") or {}).items():
                r.log[label] = rec
        else:
            for label, st in zip(steps, arm["steps"]):
                r.run(label, [fill(a) for a in st], None, ())
            if not os.path.exists(out_bam):
                raise SystemExit("lift-over arm %s wrote no %s" % (name, out_bam))
            save_marker(out_bam, {"step": "lift " + name, "logs": {x: r.log.get(x) for x in steps}})
        res[name] = {"seconds": sum((r.log.get(x) or {}).get("s", 0.0) for x in steps),
                     "peak_rss_mb": max([(r.log.get(x) or {}).get("peak_rss_mb") or 0.0 for x in steps] or [0.0]),
                     "records_equal": record_multiset(r, full_bam) == record_multiset(r, out_bam)}
        if arm.get("compare", True):                 # name-sorts both BAMs: hours and ~2x disk at 30x
            m = load_marker(out_bam) or {}
            if "against_full" not in m:              # kept in the arm's marker: a resumed run does not sort again
                m["against_full"] = compare_pairs(r, cfg, full_bam, out_bam)
                save_marker(out_bam, m)
            res[name]["against_full"] = m["against_full"]
        print(name, json.dumps(res[name]), flush=True)
    if not cfg.get("keep_name_sorted", False):       # the name-sorted copies (~ a BAM each) once every arm is compared
        for x in [full_bam] + outs:
            if os.path.exists(x + ".nsort.bam"):
                os.remove(x + ".nsort.bam")
    return res


def _sum(log, steps, key):
    return sum((log.get(x) or {}).get(key) or 0.0 for x in steps)


def _peak(log, steps, key):
    return max([(log.get(x) or {}).get(key) or 0.0 for x in steps] or [0.0])


def one(cfg, sample, reads, upd, results):
    W = lambda *p: os.path.join(cfg["work"], *p)          # noqa: E731
    os.makedirs(W("logs"), exist_ok=True)
    log = {}
    r = Runner(cfg, log)
    r1, r2 = reads
    tag = sample
    u = upd["name"].replace(" ", "_")
    P = lambda x: W("%s.%s.%s" % (tag, u, x))              # noqa: E731
    after = upd.get("after")
    if after:                                        # a successive correction: start from `after`'s merged outputs
        prev = [x for x in cfg["updates"] if x["name"] == after][0]
        pu = after.replace(" ", "_")
        old_fa = prev["new_reference"]
        Pp = lambda x: W("%s.%s.stationary.%s" % (tag, pu, x))   # noqa: E731
        old_sam, old_bam, old_vcf = Pp("merged.sam"), Pp("merged.bam"), Pp("merged.vcf")
        for x in (old_sam, old_bam, old_vcf):        # there, or removed after this update was done (resuming)
            if not (os.path.exists(x) or finished(x)):
                raise SystemExit("%s starts from %s's merged outputs, but %s is missing (run %s first, with "
                                 "its merged files kept)" % (upd["name"], after, x, after))
    else:
        old_fa = cfg["old_reference"]
        old_sam, old_bam, old_vcf = W(tag + ".old.sam"), W(tag + ".old.bam"), W(tag + ".old.vcf")
    new_fa = upd["new_reference"]
    for fa in (old_fa, new_fa):
        if not os.path.exists(fa + ".fai") or load_marker(fa + ".fai"):   # an index made elsewhere is used as is
            r.run("faidx " + os.path.basename(fa), r.tool("samtools") + ["faidx", fa], None, (fa + ".fai",))
        r.run("index " + os.path.basename(fa), [cfg["minimap2"], "-x", "sr", "-d", fa + ".mmi", fa], None, (fa + ".mmi",))
    ip_old, ip_new = index_parameters(old_fa + ".mmi"), index_parameters(new_fa + ".mmi")
    if [ip_old[k] for k in "wkb"] + [ip_old["flag"]] != [ip_new[k] for k in "wkb"] + [ip_new["flag"]]:
        raise SystemExit("the minimap2 indexes were built with different parameters (%s; %s): minimap2 takes k, w and "
                         "flags from the index, so the runs would differ" % (ip_old, ip_new))
    chroms_old, chroms_new = chromosomes(old_fa + ".fai"), chromosomes(new_fa + ".fai")
    if not after:
        mm2(r, cfg, "original map", old_fa + ".mmi", r1, r2, old_sam, sample)
        sort_index(r, cfg, "original", old_sam, old_bam)
        call_per_chromosome(r, cfg, "original call", old_fa, old_bam, old_vcf, chroms_old)
    full_sam, full_bam, full_vcf = P("full.sam"), P("full.bam"), P("full.vcf")
    if cfg.get("pipe_full"):
        map_sort_index(r, cfg, "full", new_fa + ".mmi", r1, r2, full_bam, sample)
        full_steps = ["full map+sort", "full index", "full call"]
    else:
        mm2(r, cfg, "full map", new_fa + ".mmi", r1, r2, full_sam, sample)
        sort_index(r, cfg, "full", full_sam, full_bam)
        if cfg.get("delete_sam", True):              # ~300 GB at 30x; the comparisons read the BAM
            consume(full_sam)
        full_steps = ["full map", "full sort", "full index", "full call"]
    call_per_chromosome(r, cfg, "full call", new_fa, full_bam, full_vcf, chroms_new)
    out = {"sample": sample, "update": upd["name"], "rules": {}, "index_parameters": ip_new,
           "pipe_full": bool(cfg.get("pipe_full"))}
    if after:
        out["after"] = after
    budget = ["--max-symbols", str(cfg.get("max_symbols", 500000000)), "--max-steps", str(cfg.get("max_steps", 40000000))]
    rules = upd.get("moving_rules", ["stationary"])
    if after and rules != ["stationary"]:
        raise SystemExit("%s: a successive update uses the stationary rule only (the merged SAM's tie reports "
                         "describe the first mapping, not the corrected reference)" % upd["name"])
    audit = []
    if cfg.get("audit_bound"):
        audit = ["--audit-bound", str(cfg["audit_bound"])]
    for rule in rules:
        R = lambda x: P("%s.%s" % (rule, x))               # noqa: E731
        args = ["reuse-reads"] + upd["certificates"] + ["--old", old_fa, "--reads", r1, r2, "--remap", R("redo"),
                                                        "--threads", cfg["threads"], "--plan", "report",
                                                        "--max-memory-gb", str(cfg.get("max_memory_gb", 40))] + budget
        args += audit
        if rule != "stationary":
            args += ["--moving-rule", rule, "--old-sam", old_sam]
        if cfg.get("block_cache"):                   # one per update and rule, shared by every sample (the
            os.makedirs(W("block-cache"), exist_ok=True)  # cache's label names the change, k, window and rule)
            args += ["--block-cache", W("block-cache", "%s.%s.npz" % (u, rule))]
        rr = r.gsq("reuse-reads " + rule, args, (R("redo.reuse.json"),),
                   inputs=tuple(upd["certificates"]) + (old_fa, r1, r2) + ((old_sam,) if rule != "stationary" else ()))
        fq = (R("redo_1.fq"), R("redo_2.fq"))        # reuse-reads also wrote the pairs to re-map: count them
        rec = log.get("reuse-reads " + rule)          # in its bytes once (kept in its marker; removed below)
        if rec is not None and "fastq_bytes" not in rec and all(os.path.exists(x) for x in fq):
            rec["fastq_bytes"] = sum(os.path.getsize(x) for x in fq)
            rec["bytes"] = (rec.get("bytes") or 0) + rec["fastq_bytes"]
            m = load_marker(R("redo.reuse.json"))
            if m is not None:
                m["log"] = rec
                save_marker(R("redo.reuse.json"), m)
        # a later update that starts from this one's merged outputs keeps them until it is done
        chained = rule == "stationary" and any(x.get("after") == upd["name"] for x in cfg["updates"])
        drop = cfg.get("delete_sam", True)
        redo_sam = R("redo.sam")
        mm2(r, cfg, "remap " + rule, new_fa + ".mmi", R("redo_1.fq"), R("redo_2.fq"), redo_sam, sample)
        if drop:                                     # each intermediate goes as soon as its last reader is done
            for x in (R("redo_1.fq"), R("redo_2.fq")):   # (the re-mapped pairs' reads: reuse-reads' output,
                if os.path.exists(x):                     # its marker on redo.reuse.json; up to ~200 GB when an
                    os.remove(x)                          # update re-maps most pairs)
        merged_sam, merged_bam = R("merged.sam"), R("merged.bam")
        jobs = ["--jobs", str(cfg.get("gsq_jobs", 1))]
        rm = r.gsq("reuse-merge " + rule, ["reuse-merge", "--reuse", R("redo.reuse.json"), "--old-sam", old_sam,
                                           "--new-sam", redo_sam, "-o", merged_sam, "--order", "input"] + jobs + budget,
                   (merged_sam,),
                   ok=(0, 3), inputs=(R("redo.reuse.json"), old_sam, redo_sam))
        sort_index(r, cfg, "merged " + rule, merged_sam, merged_bam)
        if drop and not chained:
            consume(merged_sam)
        win = ["--audit-windows", str(cfg["audit_windows"])] if cfg.get("audit_windows") else []
        rg = r.gsq("reuse-regions " + rule, ["reuse-regions", "--reuse", R("redo.reuse.json"), "--old-sam", old_sam,
                                             "--new-sam", redo_sam, "--regions", R("r.bed"), "--compute", R("c.bed"),
                                             "--plan", "report"] + jobs + win + budget, (R("r.bed"), R("c.bed")),
                   inputs=(R("redo.reuse.json"), old_sam, redo_sam))
        if drop:
            consume(redo_sam)
        # sequences whose regions hold a column deeper than bcftools' 255-base sample are called whole,
        # and audit windows holding one are left out (DEEP_COLUMN; call/bcftools-mpileup/3)
        try:
            with open(rg["regions_record"]) as f:
                windows = (json.load(f).get("audit") or {}).get("windows") or {}
        except (KeyError, OSError, ValueError):
            windows = {}
        moved = set() if rr.get("coordinate_preserving", True) else set(rr.get("changed_sequences") or [])
        deep = deep_sequences(r, cfg, "deep columns " + rule, R("r.bed"), merged_bam, old_bam, moved, windows,
                              R("deep.json"))
        cvcf = R("c.vcf")
        call_per_chromosome(r, cfg, "region call " + rule, new_fa, merged_bam, cvcf, chroms_new, bed=R("c.bed"),
                            whole=deep["whole"])
        if os.path.getsize(cvcf) == 0:               # no compute region: the full call's header, no records
            with open(full_vcf) as f, open(cvcf + ".tmp", "w") as o:
                o.writelines(x for x in f if x.startswith("#"))
            os.replace(cvcf + ".tmp", cvcf)
        extra = ["--whole-sequences", ",".join(deep["whole"])] if deep["whole"] else []
        if deep["audit_windows_skipped"]:
            with open(R("audit_skip.bed"), "w") as f:
                f.writelines("%s\t%d\t%d\n" % tuple(w) for w in deep["audit_windows_skipped"])
            extra += ["--audit-skip", R("audit_skip.bed")]
        rc = r.gsq("reuse-calls " + rule, ["reuse-calls", "--reuse", R("redo.reuse.json"), "--old-vcf", old_vcf,
                                           "--new-vcf", cvcf, "--regions", R("r.bed"), "-o", R("merged.vcf")]
                   + extra + budget,
                   (R("merged.vcf"),), ok=(0, 3), inputs=(R("redo.reuse.json"), old_vcf, cvcf, R("r.bed"), R("deep.json")))
        tc = time.perf_counter()
        fa_ms, mg_ms = record_multiset(r, full_bam), record_multiset(r, merged_bam)
        calls_equal, n_calls, first_diff = vcf_bodies_equal(full_vcf, R("merged.vcf"))
        steps = ["reuse-reads " + rule, "remap " + rule, "reuse-merge " + rule, "merged %s sort" % rule,
                 "merged %s index" % rule, "reuse-regions " + rule, "deep columns " + rule, "region call " + rule,
                 "reuse-calls " + rule]
        out["rules"][rule] = {
            "reuse_reads": rr, "reuse_merge": rm, "reuse_regions": rg, "reuse_calls": rc,
            "alignments_equal": fa_ms == mg_ms, "alignment_records": fa_ms[0],
            "calls_equal_every_field": calls_equal, "call_records": n_calls, "first_differing_call": first_diff,
            "audit_pairs_differing": (rm.get("audit") or {}).get("differing"),
            "audit_windows_differing": (rc.get("audit") or {}).get("differing"),
            "whole_sequences_called": deep["whole"], "audit_windows_skipped": len(deep["audit_windows_skipped"]),
            "merge_order": rm.get("order"),
            "reuse_s": _sum(log, steps, "s"), "full_s": _sum(log, full_steps, "s"),
            "reuse_bytes": _sum(log, steps, "bytes"), "full_bytes": _sum(log, full_steps, "bytes"),
            "peak_rss_mb": max(_peak(log, steps + full_steps, "peak_rss_mb"), 0.0),
            "peak_tree_mb": _peak(log, steps + full_steps, "peak_tree_mb"),
            "reuse_peak_tree_mb": _peak(log, steps, "peak_tree_mb"),
            "full_peak_tree_mb": _peak(log, full_steps, "peak_tree_mb"),
            "comparison_s": time.perf_counter() - tc}
        print(sample, upd["name"], rule, json.dumps({k: out["rules"][rule][k] for k in
              ("alignments_equal", "calls_equal_every_field", "reuse_s", "full_s", "peak_tree_mb")}), flush=True)
        if fa_ms == mg_ms and not cfg.get("keep_merged_bam", False) and not chained:
            consume(merged_bam)                      # equal to the full BAM: its digest stays in the marker
            consume(merged_bam + ".bai")
    ph = {"old_bam": old_bam, "old_sam": old_sam, "old_fa": old_fa, "new_fa": new_fa, "threads": cfg["threads"],
          "r1": r1, "r2": r2, "minimap2": cfg["minimap2"]}
    out["liftover"] = liftover_arms(r, cfg, upd, ph, full_bam, budget, P)
    if upd.get("write_chain"):                       # the genome-wide chain alone (the dry run checks it)
        out["genome_chain"] = genome_chain(r, upd, old_fa, new_fa, P("genome.chain"), budget)
    out["original_steps"] = ["original map", "original sort", "original index", "original call"] if not after else []
    out["steps"] = log
    results.append(out)


def check_updates(cfg):
    names = []
    for upd in cfg["updates"]:
        if upd.get("after") and upd["after"] not in names:
            raise SystemExit("update %s starts from %s, which must come before it in the config" % (upd["name"], upd["after"]))
        names.append(upd["name"])


def dry_run_config():
    w19 = os.environ.get("B19_WORK", "/tmp")
    W20 = os.path.join(w19, "b20")
    work = os.path.join(w19, "wg_dry")
    os.makedirs(work, exist_ok=True)
    r1, r2 = os.path.join(work, "r_1.fq"), os.path.join(work, "r_2.fq")
    if not os.path.exists(r2):
        with open(os.path.join(W20, "reads_1.fq")) as a, open(os.path.join(W20, "reads_2.fq")) as b, \
                open(r1, "w") as o1, open(r2, "w") as o2:
            for _ in range(4 * 100000):
                o1.write(a.readline())
                o2.write(b.readline())
    for x in ("R.fa", "R2_certified.fa"):
        if not os.path.exists(os.path.join(work, x)):
            shutil.copy(os.path.join(W20, x), os.path.join(work, x))
    return {"work": work, "threads": "2", "call_jobs": 2, "gsq_jobs": 2, "sort_threads": 1, "sort_mem": "500M",
            # at 0.6x no column reaches 255 reads: a low limit calls sequences whole and leaves audit
            # windows out, as deep columns do at 30x (DEEP_COLUMN), so that the dry run takes that path
            "deep_column": int(os.environ.get("WG_DRY_DEEP_COLUMN", "1")), "audit_windows": 10,
            "minimap2": os.environ["B28_MM2_HT"], "samtools": "pysam", "bcftools": "pysam",
            "pysam": os.environ.get("B20_PYSAM", ""), "old_reference": os.path.join(work, "R.fa"),
            "reads": {"SIM": [r1, r2]}, "max_symbols": 100000000, "max_steps": 4000000,
            "updates": [{"name": "five masks", "new_reference": os.path.join(work, "R2_certified.fa"),
                         "certificates": [os.path.join(W20, "correction.gsq")], "moving_rules": ["stationary"],
                         "certificate_names": {"correction.gsq": "chr21"}, "write_chain": True}],
            # a stand-in lift-over arm that keeps every old alignment (exact here only where nothing
            # changed): it exercises the steps and the read-by-read comparison the real tools get
            "liftover": [{"name": "keep-old", "steps": [["cp", "{old_bam}", "{out}.bam"]], "output": "{out}.bam"}]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--out", help="the results file (default bench/results/wg_reuse.json; wg_dry_run.json for --dry-run)")
    a = ap.parse_args()
    if a.dry_run:
        cfg = dry_run_config()
    else:
        with open(a.config) as f:
            cfg = json.load(f)
    cfg["threads"] = str(cfg.get("threads", 8))
    check_updates(cfg)
    if cfg.get("sort_tmp"):
        os.makedirs(cfg["sort_tmp"], exist_ok=True)
    results = []
    t0 = time.perf_counter()
    out = a.out or os.path.join(ROOT, "bench", "results", "wg_dry_run.json" if a.dry_run else "wg_reuse.json")

    def save():                                      # after every sample and update: days of work are not
        res = {"config": {k: v for k, v in cfg.items() if k != "reads"}, "runs": results,   # held in memory
               "seconds": time.perf_counter() - t0, "dry_run": a.dry_run}
        with open(out + ".tmp", "w") as f:
            json.dump(res, f, indent=1, default=str)
        os.replace(out + ".tmp", out)
    for sample, reads in cfg["reads"].items():
        done = set()
        for upd in cfg["updates"]:
            one(cfg, sample, reads, upd, results)
            save()
            done.add(upd["name"])
            # the merged files successive updates started from, once all of them are done (the BAM only
            # when it equals the full one, as for any merged BAM)
            for x in results:
                succ = [y["name"] for y in cfg["updates"] if y.get("after") == x["update"]]
                if x["sample"] != sample or not succ or not all(n in done for n in succ):
                    continue
                stem = os.path.join(cfg["work"], "%s.%s.stationary.merged" % (sample, x["update"].replace(" ", "_")))
                if cfg.get("delete_sam", True):
                    consume(stem + ".sam")
                if (x["rules"].get("stationary") or {}).get("alignments_equal") and not cfg.get("keep_merged_bam", False):
                    consume(stem + ".bam")
                    consume(stem + ".bam.bai")
        if cfg.get("delete_sam", True) and not cfg.get("keep_old_sam", False):
            consume(os.path.join(cfg["work"], sample + ".old.sam"))   # every update of this sample is done
    save()
    print("wrote", out)
    bad = [(x["sample"], x["update"], k) for x in results for k, v in x["rules"].items()
           if not (v["alignments_equal"] and v["calls_equal_every_field"])]
    audits = [(x["sample"], x["update"], k) for x in results for k, v in x["rules"].items()
              if v.get("audit_pairs_differing") or v.get("audit_windows_differing")]
    if audits:
        print("AUDITS FOUND DIFFERENCES (the declarations failed on these data):", audits)
    if bad:
        print("NOT EQUAL to full recomputation:", bad)
    if bad or audits:
        sys.exit(3)


if __name__ == "__main__":
    main()
