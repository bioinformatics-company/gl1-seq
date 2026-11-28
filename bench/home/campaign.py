"""The whole-genome campaign on one machine, from the tools to the report (bench/home/GO.md).

  python3 -I bench/home/campaign.py init --home ~/gsq --data /data/gsq   # writes ~/gsq/campaign.json
  python3 -I bench/home/campaign.py --config ~/gsq/campaign.json all     # every stage, in order
  python3 -I bench/home/campaign.py --config ~/gsq/campaign.json smoke   # or one or more stages
  python3 -I bench/home/campaign.py --config ~/gsq/campaign.json status

Stages (all runs them in this order; a finished stage, or a finished sample within a stage, is
skipped, and every step inside resumes from its .done markers):

  check    the machine, Python packages, disks and tools                                  minutes
  tools    samtools, bcftools, minimap2 stock and ht3 (with the tie report's harnesses),
           wgsim, built from their published sources (tools.py)                          ~15 min
  fetch    GRCh38, FixItFelix, the CRAMs' reference, the GIAB truth, GENCODE, the main
           samples' CRAMs (fetch.py: each download in its own new directory, hashed)     network
  fastq    each main sample's CRAM to read pairs (samtools collate | samtools fastq)      ~1-2 h a sample
  updates  certificates and new references (make_updates.py; the 1000 Genomes panel is
           fetched first when an update needs it)                                         ~1-3 h
  smoke    the whole reference with the first smoke_pairs pairs of the first sample, every
           update, both arms, audits on; stock minimap2 against the ht3 build            ~1-2 h
  run      each main sample, every update, the full and the reuse arm (wg_reuse.py)      ~1 day an update
  bio      what the false-duplication masks change in the calls (bio_readout.py)          ~30 min a sample
  long     B28's adversarial references (30 seeds) and B30's scaling (to 16 M pairs)      ~6-10 h
  cohort   more samples (fetch, fastq, run with cohort_updates, readout, clean up)        ~1 day a sample
  report   bench/RESULTS.md and bench/results/campaign.json                               seconds

A run whose merged outputs differ from full recomputation, or whose audit finds a difference, is a
result: the smoke stage stops there (look before spending days), the other stages record it and go
on. Results land in bench/results/ (wg_smoke.json, wg_identity.json, wg_reuse_SAMPLE.json,
wg_bio_SAMPLE.json, b28_home.json, b30_home.json, campaign.json); logs in WORK/logs/campaign/;
the campaign's own state in WORK/campaign.state.json."""
import argparse
import fcntl
import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.dirname(HERE)
ROOT = os.path.dirname(BENCH)
RESULTS = os.path.join(BENCH, "results")
sys.path.insert(0, HERE)                             # python3 -I leaves the script's directory off sys.path (3.11+)

import wg_reuse as WG  # noqa: E402

STAGES = ["check", "tools", "fetch", "fastq", "updates", "smoke", "run", "bio", "long", "cohort", "report"]
# the successive correction right after its base (the base's merged SAM is kept until then), the dense
# update that moves coordinates last (it needs the most disk and is the likeliest to lose)
UPDATES = ["fixitfelix", "fixitfelix+major-snv", "major-snv", "rearrange", "major"]
LABELS = {"fixitfelix": "false duplications masked (FixItFelix)", "major-snv": "major alleles, substitutions only",
          "major": "major alleles with indels", "rearrange": "chr1 rearranged (a block moved, an insertion, a deletion)",
          "fixitfelix+major-snv": "major-allele substitutions after the masks (successive correction)"}
HT = re.compile(rb"\tht:i:\d+")


class StageError(Exception):
    pass


# ----------------------------------------------------------------------------- configuration
def mem_gb():
    try:
        with open("/proc/meminfo") as f:
            return int([x for x in f if x.startswith("MemTotal")][0].split()[1]) / 1024 / 1024
    except (OSError, IndexError, ValueError):
        return None


def init(home, data, path):
    home, data = os.path.abspath(os.path.expanduser(home)), os.path.abspath(os.path.expanduser(data))
    mem, cores = mem_gb() or 32, os.cpu_count() or 8
    small = mem < 44
    cfg = {
        "_note": ("The campaign's settings (bench/home/GO.md). Paths: tools, ref (references, certificates and "
                  "minimap2 indexes) and sort_tmp on the fast internal disk; downloads, reads and work on the "
                  "large data disk. Resources were set from this machine (%.0f GB, %d threads): one big step at "
                  "a time." % (mem, cores)),
        "tools": os.path.join(home, "tools"), "ref": os.path.join(home, "ref"), "sort_tmp": os.path.join(home, "sorttmp"),
        "downloads": os.path.join(data, "data"), "reads": os.path.join(data, "reads"), "work": os.path.join(data, "work"),
        "threads": max(2, cores - 2), "sort_threads": 8, "sort_mem": "1G" if small else "1500M",
        "call_jobs": max(4, min(16, cores - 4)), "gsq_jobs": 8, "max_memory_gb": 20 if small else 40,
        "samples": ["NA12878"], "truth": {"NA12878": "truth_NA12878"},
        "updates": list(UPDATES),
        "moving_rules": {"rearrange": ["stationary", "tie-free"], "major": ["stationary", "tie-free"]},
        "smoke_pairs": 2000000, "smoke_identity": ["fixitfelix", "rearrange"],
        "audit_bound": 0.0001, "audit_windows": 20, "pipe_full": True,
        "cohort": ["NA12891", "NA12892", "HG00096", "NA19240"], "cohort_updates": ["fixitfelix"],
        "keep_cram": False, "keep_fastq_cohort": False, "keep_bams_cohort": False,
        "leviosam2": shutil.which("leviosam2") or "",
        "long": {"B28_SEEDS": 30, "B28_LEN": 5000000, "B28_PAIRS": 300000,
                 "B30_SIZES": "1000000,4000000,16000000", "B30_JOBS": "1,8"},
        "min_free_gb": {"run": 1300, "smoke": 100, "sort_tmp": 150},
    }
    if os.path.exists(path):
        raise SystemExit("%s exists: edit it, or remove it to start again" % path)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        json.dump(cfg, f, indent=1)
    print("wrote", path)
    print(json.dumps({k: cfg[k] for k in ("tools", "ref", "sort_tmp", "downloads", "reads", "work", "threads",
                                          "sort_mem", "max_memory_gb", "samples", "updates", "cohort")}, indent=1))


def load_config(path):
    with open(path) as f:
        C = json.load(f)
    for k in ("tools", "ref", "sort_tmp", "downloads", "reads", "work"):
        C[k] = os.path.abspath(os.path.expanduser(C[k]))
    C.setdefault("moving_rules", {})
    C.setdefault("min_free_gb", {"run": 1300, "smoke": 100, "sort_tmp": 150})
    C["_path"] = os.path.abspath(path)
    return C


# ----------------------------------------------------------------------------- state and logs
class State:
    def __init__(self, C):
        self.path = os.path.join(C["work"], "campaign.state.json")
        self.d = {}
        if os.path.exists(self.path):
            with open(self.path) as f:
                self.d = json.load(f)

    def save(self):
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        with open(self.path + ".tmp", "w") as f:
            json.dump(self.d, f, indent=1)
        os.replace(self.path + ".tmp", self.path)

    def done(self, key):
        return self.d.get(key, {}).get("status") == "done"


def lock_work(C):
    """One campaign at a time on a work folder: an exclusive lock on WORK/campaign.lock, held while
    the returned file stays open (the kernel drops it when the process ends, so a power cut or a
    kill leaves no stale lock). A second campaign.py on the same folder stops, naming the holder."""
    os.makedirs(C["work"], exist_ok=True)
    f = open(os.path.join(C["work"], "campaign.lock"), "a+")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        f.seek(0)
        who = f.read().strip()
        f.close()
        raise SystemExit("another campaign.py is running on %s (%s): wait for it, or stop it by its PID"
                         % (C["work"], who or "its PID is not recorded"))
    f.seek(0)
    f.truncate()
    f.write("PID %d, started %s\n" % (os.getpid(), time.strftime("%Y-%m-%d %H:%M:%S")))
    f.flush()
    return f


def lock_holder(C):
    """What WORK/campaign.lock says when another process holds it (a campaign is running), else None."""
    p = os.path.join(C["work"], "campaign.lock")
    if not os.path.exists(p):
        return None
    with open(p, "a+") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            f.seek(0)
            return f.read().strip() or "a campaign"
        fcntl.flock(f, fcntl.LOCK_UN)
    return None


def mark_interrupted(S):
    """With the work folder's lock held, a stage the state still calls running was cut off (a power
    cut, a kill, a closed terminal) and is redone; the state says so instead of "running"."""
    n = 0
    for v in S.d.values():
        if v.get("status") == "running":
            v["status"] = "interrupted"
            v.setdefault("error", "cut off before it finished; redone by the next run")
            n += 1
    if n:
        S.save()
    return n


def logpath(C, key):
    d = os.path.join(C["work"], "logs", "campaign")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, re.sub(r"[^A-Za-z0-9_.+-]+", "_", key) + ".log")


def stage(C, S, key, fn, *args, redo=False):
    """Run fn(C, log, *args) as the stage `key` unless it is done; record its status and time."""
    if S.done(key) and not redo:
        print("done   %-28s (%s, %.0f s)" % (key, S.d[key].get("end", ""), S.d[key].get("seconds", 0)), flush=True)
        return S.d[key].get("info", {})
    log = logpath(C, key)
    print("start  %-28s log: %s" % (key, log), flush=True)
    S.d[key] = {"status": "running", "start": time.strftime("%Y-%m-%d %H:%M:%S"), "log": log}
    S.save()
    t0 = time.time()
    try:
        info = fn(C, log, *args) or {}
    except KeyboardInterrupt:
        S.d[key].update(status="interrupted", seconds=time.time() - t0)
        S.save()
        raise
    except (StageError, SystemExit, subprocess.CalledProcessError, OSError) as e:
        S.d[key].update(status="failed", error=str(e)[-2000:], seconds=time.time() - t0,
                        end=time.strftime("%Y-%m-%d %H:%M:%S"))
        S.save()
        raise StageError("%s failed: %s (log: %s)" % (key, str(e)[-2000:], log)) from None
    S.d[key].update(status="done", info=info, seconds=time.time() - t0, end=time.strftime("%Y-%m-%d %H:%M:%S"))
    S.save()
    print("done   %-28s %.0f s" % (key, time.time() - t0), flush=True)
    return info


def sh(cmd, log, env=None, ok=(0,), echo=True):
    """Run cmd, its output appended to `log` and echoed; returns the exit status (one in `ok`)."""
    cmd = [str(x) for x in cmd]
    with open(log, "a") as lf:
        lf.write("\n$ %s\n" % " ".join(shlex.quote(x) for x in cmd))
        lf.flush()
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, text=True,
                             errors="replace", bufsize=1)
        for line in p.stdout:
            lf.write(line)
            lf.flush()
            if echo:
                print("       " + line.rstrip("\n"), flush=True)
        p.wait()
        lf.write("[exit %d]\n" % p.returncode)
    if p.returncode not in ok:
        raise StageError("%s exited with %d" % (" ".join(cmd[:4]), p.returncode))
    return p.returncode


def py(script, *args):
    return [sys.executable, "-I", os.path.join(HERE, script) if os.sep not in script else script] + list(args)


# ----------------------------------------------------------------------------- tools and inputs
def tools(C):
    """Program paths: the config's own entries first (e.g. "samtools": "pysam" in tests), then
    TOOLS/tools.json (the tools stage)."""
    out = {}
    tj = os.path.join(C["tools"], "tools.json")
    if os.path.exists(tj):
        with open(tj) as f:
            out.update(json.load(f)["programs"])
    for k in ("samtools", "bcftools", "minimap2", "minimap2_ht3", "wgsim"):
        if C.get(k):
            out[k] = C[k]
    return out


def tool_cmd(C, name):
    b = tools(C).get(name, name)
    return [sys.executable, "-c", WG.PYSAM_PY, name] if b == "pysam" else [b]


def tool_env(C):
    return dict(os.environ, PYTHONPATH=ROOT + (os.pathsep + C["pysam"] if C.get("pysam") else ""))


def lock(C):
    p = os.path.join(C["downloads"], "sources.lock.json")
    if not os.path.exists(p):
        return {}
    with open(p) as f:
        return json.load(f)


def lock_paths(C, source, sample=None, suffix=None):
    return sorted(v["path"] for v in lock(C).values()
                  if v["source"] == source and (sample is None or v.get("sample") == sample)
                  and (suffix is None or v["path"].endswith(suffix)) and os.path.exists(v["path"]))


def updates_json(C):
    p = os.path.join(C["ref"], "updates.json")
    if not os.path.exists(p):
        raise StageError("no %s: run the updates stage" % p)
    with open(p) as f:
        return json.load(f)


def with_bases(names):
    """The updates in an order where each successive update follows its base (added if missing)."""
    out = []
    for nm in names:
        parts = nm.split("+")
        for i in range(1, len(parts) + 1):
            x = "+".join(parts[:i])
            if x not in out:
                out.append(x)
    return out


def free_gb(path):
    return shutil.disk_usage(path).free / 1e9


def need_space(C, key, path, force):
    want = C["min_free_gb"].get(key)
    if want and free_gb(path) < want and not force:
        raise StageError("%.0f GB free on %s, %s needs about %d GB (min_free_gb.%s; --force to go on anyway)"
                         % (free_gb(path), path, key, want, key))


# ----------------------------------------------------------------------------- stages
def st_check(C, log):
    info = {"python": sys.version.split()[0], "cores": os.cpu_count(), "memory_gb": mem_gb(), "disks": {}}
    problems, notes = [], []
    if sys.version_info < (3, 10):
        problems.append("Python 3.10 or newer is needed")
    try:
        import numpy
        info["numpy"] = numpy.__version__
        if tuple(int(x) for x in numpy.__version__.split(".")[:2]) < (1, 24):
            problems.append("numpy %s is older than 1.24: python3 -m pip install -U numpy (in the venv)" % numpy.__version__)
    except ImportError:
        problems.append("numpy is missing: python3 -m pip install numpy pycryptodome (in the venv)")
    try:
        import Crypto
        info["pycryptodome"] = Crypto.__version__
    except ImportError:
        problems.append("pycryptodome is missing: without it gsq hashes a genome in pure Python (hours): "
                        "python3 -m pip install pycryptodome (in the venv)")
    devs = {}
    for k in ("tools", "ref", "sort_tmp", "downloads", "reads", "work"):
        os.makedirs(C[k], exist_ok=True)
        st = os.statvfs(C[k])
        info["disks"][k] = {"path": C[k], "free_gb": round(st.f_bavail * st.f_frsize / 1e9, 1),
                            "device": os.stat(C[k]).st_dev}
        devs.setdefault(os.stat(C[k]).st_dev, []).append(k)
    if info["disks"]["work"]["free_gb"] < C["min_free_gb"].get("run", 1300):
        notes.append("%.0f GB free for the work: a 30x sample needs 0.9-1.2 TB at its peak" % info["disks"]["work"]["free_gb"])
    if info["disks"]["sort_tmp"]["free_gb"] < C["min_free_gb"].get("sort_tmp", 150):
        notes.append("%.0f GB free for sort_tmp: samtools sort of a 30x BAM writes ~60-100 GB of temporary files"
                     % info["disks"]["sort_tmp"]["free_gb"])
    if len(devs) == 1:
        notes.append("every path is on one disk: fine on a large SSD, slow on a hard disk")
    if (info["memory_gb"] or 0) < C.get("min_memory_gb", 30):
        problems.append("%.0f GB of memory: the mapping alone needs ~11 GB and the full arm's pipe ~20 GB; 32 GB is the "
                        "smallest machine this campaign is set up for (min_memory_gb)" % (info["memory_gb"] or 0))
    T = tools(C)
    for name in ("samtools", "bcftools", "minimap2", "minimap2_ht3", "wgsim"):
        b = T.get(name)
        if not b:
            notes.append("%s: not built yet (the tools stage)" % name)
            continue
        if b == "pysam":
            info[name] = "pysam"
            continue
        try:
            p = subprocess.run([b, "--version"], capture_output=True, text=True, timeout=30)
            info[name] = ((p.stdout + p.stderr).strip().splitlines() or ["?"])[0]
        except OSError as e:
            problems.append("%s at %s does not run: %s" % (name, b, e))
    if not os.path.exists(os.path.join(C["tools"], "tools.json")) and not C.get("minimap2_ht3"):
        missing = [x for x in ("cc", "make") if shutil.which(x) is None]
        heads = {"zlib.h": "zlib1g-dev", "bzlib.h": "libbz2-dev", "lzma.h": "liblzma-dev", "curl/curl.h": "libcurl4-openssl-dev",
                 "ncurses.h": "libncurses-dev"}
        inc = ["/usr/include", "/usr/local/include", "/usr/include/x86_64-linux-gnu", "/usr/include/aarch64-linux-gnu"]
        pk = [p for h, p in heads.items() if not any(os.path.exists(os.path.join(d, h)) for d in inc)]
        if missing or pk:
            problems.append("to build the tools: sudo apt install build-essential zlib1g-dev libbz2-dev liblzma-dev "
                            "libcurl4-openssl-dev libncurses-dev libdeflate-dev (missing: %s)" % ", ".join(missing + pk))
    try:
        p = subprocess.run(["systemctl", "is-enabled", "sleep.target", "suspend.target"], capture_output=True, text=True,
                           timeout=10)
        info["sleep"] = p.stdout.split()
        if any(x != "masked" for x in info["sleep"]):
            notes.append("sleep is not masked: sudo systemctl mask sleep.target suspend.target hibernate.target "
                         "hybrid-sleep.target (a day-long step must not be suspended)")
    except (OSError, subprocess.TimeoutExpired):
        pass
    if C.get("leviosam2") and not os.path.exists(C["leviosam2"]):
        notes.append("leviosam2 %s does not exist: the lift-over arm is left out" % C["leviosam2"])
    info["problems"], info["notes"] = problems, notes
    with open(os.path.join(C["work"], "env.json"), "w") as f:
        json.dump(info, f, indent=1)
    with open(log, "a") as f:
        json.dump(info, f, indent=1)
    for x in notes:
        print("       note:", x)
    if problems:
        raise StageError("; ".join(problems))
    return info


def st_tools(C, log):
    sh(py("tools.py", C["tools"], "--jobs", str(C["threads"])) + (["--bwa"] if C.get("bwa") else []), log)
    with open(os.path.join(C["tools"], "tools.json")) as f:
        t = json.load(f)
    if not str(t["versions"].get("ht3_harnesses", "")).startswith("all flagged"):
        raise StageError("the ht3 build failed its harnesses")
    return t["versions"]


def st_fetch(C, log):
    names = ["reference", "fixitfelix", "sample_reference", "annotation"]
    names += [C["truth"][s] for s in C["samples"] if s in C.get("truth", {})]
    names += ["sample:" + s for s in C["samples"]]
    sh(py("fetch.py", C["downloads"], *names), log)
    return {"fetched": names}


def head_pairs(f1, f2, o1, o2, n):
    """The first n pairs of two FASTQ files (gzip or plain) as plain FASTQ."""
    op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)   # noqa: E731
    k = 0
    with op(f1) as a, op(f2) as b, open(o1 + ".tmp", "w") as x, open(o2 + ".tmp", "w") as y:
        while k < n:
            ra = [a.readline() for _ in range(4)]
            rb = [b.readline() for _ in range(4)]
            if not ra[0] or not rb[0]:
                break
            x.writelines(ra)
            y.writelines(rb)
            k += 1
    os.replace(o1 + ".tmp", o1)
    os.replace(o2 + ".tmp", o2)
    return k


def fastq_paths(C, s):
    return os.path.join(C["reads"], s + "_1.fq.gz"), os.path.join(C["reads"], s + "_2.fq.gz")


def st_fastq(C, log, s):
    """One sample's CRAM(s) to two gzip FASTQ files of pairs (samtools collate | samtools fastq; the
    reads in the order collate groups them, names without /1 /2, secondary and supplementary records,
    singletons and unpaired reads left out)."""
    os.makedirs(C["reads"], exist_ok=True)
    o1, o2 = fastq_paths(C, s)
    m = WG.load_marker(o1)
    if m and os.path.exists(o1) and os.path.exists(o2):
        return m
    crams = lock_paths(C, "sample", s, ".cram")
    if not crams:
        raise StageError("no CRAM of %s in %s: run fetch (sample:%s)" % (s, C["downloads"], s))
    refs = lock_paths(C, "sample_reference")
    if not refs:
        raise StageError("the CRAMs' reference is missing: run fetch (sample_reference)")
    ref, st = refs[0], tool_cmd(C, "samtools")
    if not os.path.exists(ref + ".fai"):
        sh(st + ["faidx", ref], log, env=tool_env(C))
    t0 = time.time()
    parts1, parts2 = [], []
    for i, cram in enumerate(crams):
        p1, p2 = os.path.join(C["reads"], "%s.%d_1.part.fq.gz" % (s, i)), os.path.join(C["reads"], "%s.%d_2.part.fq.gz" % (s, i))
        tmp = os.path.join(C["sort_tmp"], "collate_%s_%d" % (s, i))
        os.makedirs(C["sort_tmp"], exist_ok=True)
        collate = st + ["collate", "-@", str(C["threads"]), "-O", "-u", "--reference", ref, cram, tmp]
        fq = st + ["fastq", "-@", "4", "-n", "-1", p1, "-2", p2, "-0", "/dev/null", "-s", "/dev/null", "-"]
        cmd = " ".join(shlex.quote(x) for x in collate) + " | " + " ".join(shlex.quote(x) for x in fq)
        sh(["bash", "-o", "pipefail", "-c", cmd], log, env=tool_env(C))
        parts1.append(p1)
        parts2.append(p2)
    reads = None
    with open(log) as f:                             # samtools fastq: "[M::bam2fq_mainloop] processed N reads"
        found = re.findall(r"processed (\d+) reads", f.read())
        if found:
            reads = sum(int(x) for x in found[-len(crams):])
    for parts, o in ((parts1, o1), (parts2, o2)):
        if len(parts) == 1:
            os.replace(parts[0], o)
        else:                                        # gzip members concatenate into one valid file
            with open(o + ".tmp", "wb") as out:
                for p in parts:
                    with open(p, "rb") as f:
                        shutil.copyfileobj(f, out, 1 << 24)
            os.replace(o + ".tmp", o)
            for p in parts:
                os.remove(p)
    rec = {"crams": crams, "reads": reads, "seconds": time.time() - t0,
           "bytes": os.path.getsize(o1) + os.path.getsize(o2)}
    WG.save_marker(o1, rec)
    if not C.get("keep_cram", False):
        for cram in crams:                           # the lock keeps its hash: fetch can bring it back
            os.remove(cram)
    return rec


def st_updates(C, log):
    names = with_bases(C["updates"] + [u for u in C.get("cohort_updates", []) if u not in C["updates"]])
    kinds = {p for u in names for p in u.split("+")}
    if kinds & {"major", "major-snv"} and not lock_paths(C, "panel_sites"):
        sh(py("fetch.py", C["downloads"], "panel_sites"), log)
    sh(py("make_updates.py", C["downloads"], C["ref"], *names), log)
    U = updates_json(C)
    return {u: U["updates"][u].get("stats", {}) for u in names}


def wg_config(C, work, reads, names):
    """A wg_reuse.py configuration for these read sets and updates."""
    U = updates_json(C)
    T = tools(C)
    ups = []
    for nm in with_bases(names):
        e = U["updates"].get(nm)
        if e is None:
            raise StageError("update %s is not built: run the updates stage" % nm)
        d = {"name": nm, "label": LABELS.get(nm, nm), "new_reference": e["new_reference"],
             "certificates": e["certificates"], "moving_rules": list(C["moving_rules"].get(nm, ["stationary"]))}
        if e.get("after"):
            d["after"], d["moving_rules"] = e["after"], ["stationary"]
        ups.append(d)
    cfg = {"work": work, "threads": C["threads"], "sort_threads": C.get("sort_threads", 8),
           "sort_mem": C.get("sort_mem", "1G"), "sort_tmp": C["sort_tmp"], "call_jobs": C.get("call_jobs", 8),
           "gsq_jobs": C.get("gsq_jobs", 8), "minimap2": T.get("minimap2_ht3"), "samtools": T.get("samtools", "samtools"),
           "bcftools": T.get("bcftools", "bcftools"), "pysam": C.get("pysam", ""),
           "max_memory_gb": C.get("max_memory_gb", 20), "max_symbols": C.get("max_symbols", 2000000000),
           "max_steps": C.get("max_steps", 200000000), "block_cache": True, "delete_sam": True,
           "keep_old_sam": bool(C.get("keep_old_sam", False)), "keep_merged_bam": bool(C.get("keep_merged_bam", False)),
           "keep_name_sorted": bool(C.get("keep_name_sorted", False)), "pipe_full": bool(C.get("pipe_full", True)),
           "audit_bound": C.get("audit_bound"), "audit_windows": C.get("audit_windows"),
           "old_reference": U["old_reference"], "reads": reads, "updates": ups}
    if not cfg["minimap2"]:
        raise StageError("no minimap2 ht3 build: run the tools stage")
    if C.get("leviosam2") and os.path.exists(C["leviosam2"]):
        cfg["tools"] = {"leviosam2": C["leviosam2"]}
        cfg["liftover"] = [{"name": "leviosam2", "steps": [
            ["{leviosam2}", "index", "-c", "{chain}", "-p", "{out}.index", "-F", "{new_fa}.fai"],
            ["{leviosam2}", "lift", "-C", "{out}.index.clft", "-a", "{old_bam}", "-p", "{out}.lifted", "-O", "bam",
             "-t", "{threads}"]], "output": "{out}.lifted.bam"}]
        cfg["liftover"] += C.get("liftover_extra", [])
    return cfg


def write_config(cfg, path):
    with open(path + ".tmp", "w") as f:
        json.dump(cfg, f, indent=1)
    os.replace(path + ".tmp", path)
    return path


def identity(stock_sam, ht_sam):
    """Byte identity of stock minimap2's SAM and the ht3 build's once ht tags and @PG lines are
    removed (B28's identity check), with the number of records."""
    out = {"identical_without_ht": True, "records": 0, "mapped_records_without_tag": 0}
    with open(stock_sam, "rb") as fa, open(ht_sam, "rb") as fb:
        for la, lb in zip(fa, fb):
            if la.startswith(b"@PG") and lb.startswith(b"@PG"):
                continue
            if lb[:1] != b"@":
                out["records"] += 1
                if not int(lb.split(b"\t", 2)[1]) & 4 and HT.search(lb) is None:
                    out["mapped_records_without_tag"] += 1
            if HT.sub(b"", lb) != la:
                out["identical_without_ht"] = False
        if fa.read(1) or fb.read(1):
            out["identical_without_ht"] = False
    return out


def st_smoke(C, log, force=False):
    s = C["samples"][0]
    sw = os.path.join(C["work"], "smoke")
    os.makedirs(sw, exist_ok=True)
    need_space(C, "smoke", sw, force)
    sub1, sub2 = os.path.join(sw, s + "_1.fq"), os.path.join(sw, s + "_2.fq")
    if not WG.finished(sub1):
        f1, f2 = fastq_paths(C, s)
        n = head_pairs(f1, f2, sub1, sub2, int(C.get("smoke_pairs", 2000000)))
        WG.save_marker(sub1, {"pairs": n})
    cfg = wg_config(C, sw, {s: [sub1, sub2]}, C["updates"])
    cp = write_config(cfg, os.path.join(sw, "config.json"))
    rc = sh(py("wg_reuse.py", "--config", cp, "--out", os.path.join(RESULTS, "wg_smoke.json")), log, env=tool_env(C), ok=(0, 3))
    # stock minimap2 against the ht3 build on the whole reference: the tie report changes no record
    T, U = tools(C), updates_json(C)
    def version(b):
        try:
            return subprocess.run([b, "--version"], capture_output=True, text=True, timeout=30).stdout.strip()
        except OSError:
            return None
    ident = {"stock": T.get("minimap2"), "ht3": T.get("minimap2_ht3"), "pairs": WG.load_marker(sub1).get("pairs"),
             "stock_version": version(T["minimap2"]), "ht3_version": version(T["minimap2_ht3"]), "comparisons": []}
    refs = [("old", U["old_reference"])] + [(u, U["updates"][u]["new_reference"]) for u in C.get("smoke_identity", [])
                                            if u in U["updates"]]
    for label, fa in refs:
        outs = []
        for b in (T["minimap2"], T["minimap2_ht3"]):
            o = os.path.join(sw, "identity.%s.%s.sam" % (label, "ht3" if b == T["minimap2_ht3"] else "stock"))
            with open(o, "w") as f:
                subprocess.run(WG.mm2_args({"minimap2": b, "threads": str(C["threads"])}, fa + ".mmi", sub1, sub2, s),
                               stdout=f, stderr=subprocess.DEVNULL, check=True)
            outs.append(o)
        c = dict(identity(*outs), reference=label)
        ident["comparisons"].append(c)
        print("       identity", json.dumps(c), flush=True)
        for o in outs:
            os.remove(o)
    ident["all_identical"] = all(c["identical_without_ht"] for c in ident["comparisons"])
    with open(os.path.join(RESULTS, "wg_identity.json"), "w") as f:
        json.dump(ident, f, indent=1)
    proj = project(C, s, ident["pairs"])
    for x in proj:
        print("       projected for %s (%s pairs): %-22s %-10s full %5.1f h, reuse %5.1f h" % (
            s, "{:,}".format(x["pairs"]), x["update"], x["rule"], x["full_h"], x["reuse_h"]), flush=True)
    if rc == 0 and ident["all_identical"] and os.path.isdir(os.path.join(sw, "block-cache")):
        shutil.rmtree(os.path.join(sw, "block-cache"))      # the full runs build and time their own
    if rc == 3 or not ident["all_identical"]:
        raise StageError("the smoke run found a difference (merged outputs against full recomputation, an audit, or "
                         "stock minimap2 against the ht3 build): look at bench/results/wg_smoke.json and wg_identity.json "
                         "before the full runs. A difference is a result: report it with the pair, never tune it away")
    return {"pairs": ident["pairs"], "identity": ident["all_identical"], "projection": proj}


def project(C, s, smoke_pairs):
    """Each arm's time for the whole sample, scaled linearly from the smoke run (an upper bound for
    steps with a fixed part, such as loading an index or building a block set; the calls scale with
    the read bases). The sample's pairs: samtools fastq's count, else C["expected_pairs"]."""
    m = WG.load_marker(fastq_paths(C, s)[0]) or {}
    pairs = (m.get("reads") or 0) // 2 or int(C.get("expected_pairs", 310000000))
    try:
        with open(os.path.join(RESULTS, "wg_smoke.json")) as f:
            d = json.load(f)
    except (OSError, ValueError):
        return []
    f = pairs / max(1, smoke_pairs or 1)
    return [{"update": r["update"], "rule": rule, "pairs": pairs, "full_h": v["full_s"] * f / 3600,
             "reuse_h": v["reuse_s"] * f / 3600} for r in d.get("runs", []) for rule, v in r["rules"].items()]


def st_run(C, log, s, names, force=False):
    w = os.path.join(C["work"], "main")
    os.makedirs(w, exist_ok=True)
    f1, f2 = fastq_paths(C, s)
    if not (os.path.exists(f1) and os.path.exists(f2)):
        raise StageError("no FASTQ of %s: run the fastq stage" % s)
    if WG.load_marker(os.path.join(w, s + ".old.sam")) is None:   # a resumed run already holds its files
        need_space(C, "run", w, force)
        need_space(C, "sort_tmp", C["sort_tmp"], force)
    else:
        print("       resuming %s: %.0f GB free on the work disk" % (s, free_gb(w)), flush=True)
    cfg = wg_config(C, w, {s: [f1, f2]}, names)
    cp = write_config(cfg, os.path.join(w, "config.%s.json" % s))
    out = os.path.join(RESULTS, "wg_reuse_%s.json" % s)
    rc = sh(py("wg_reuse.py", "--config", cp, "--out", out), log, env=tool_env(C), ok=(0, 3))
    with open(out) as f:
        res = json.load(f)
    rows = {"%s %s" % (x["update"], k): {"equal": v["alignments_equal"] and v["calls_equal_every_field"],
                                         "reuse_s": round(v["reuse_s"]), "full_s": round(v["full_s"])}
            for x in res["runs"] for k, v in x["rules"].items()}
    if rc == 3:
        print("       NOTE: a difference from full recomputation or an audit difference: a result to report "
              "(bench/results/wg_reuse_%s.json)" % s, flush=True)
    return {"differences": rc == 3, "rules": rows}


def st_bio(C, log, s, names):
    if "fixitfelix" not in names:
        return {"skipped": "no fixitfelix update for this sample"}
    w = os.path.join(C["work"], "main")
    U, T = updates_json(C), tools(C)
    masks = [p for p in lock_paths(C, "fixitfelix") if p.endswith("duplicated.bed")]
    if not masks:
        raise StageError("FixItFelix's duplicated.bed is missing: run fetch")
    args = ["--old-ref", U["old_reference"], "--new-ref", U["updates"]["fixitfelix"]["new_reference"],
            "--masks", masks[0], "--minimap2", T.get("minimap2") or T["minimap2_ht3"], "--threads", str(C["threads"]),
            "--work", os.path.join(w, "bio_" + s)]
    key = C.get("truth", {}).get(s)
    if key:
        vcf, bed = lock_paths(C, key, suffix=".vcf.gz"), lock_paths(C, key, suffix=".bed")
        if not (vcf and bed):
            raise StageError("the truth set %s is missing: run fetch" % key)
        args += ["--truth", vcf[0], "--bed", bed[0]]
    gtf = lock_paths(C, "annotation")
    if gtf:
        args += ["--genes", gtf[0]]
    args += ["--calls", "original=old:" + os.path.join(w, s + ".old.vcf"),
             "--calls", "corrected=new:" + os.path.join(w, s + ".fixitfelix.full.vcf"),
             "--calls", "corrected (reuse)=new:" + os.path.join(w, s + ".fixitfelix.stationary.merged.vcf"),
             "-o", os.path.join(RESULTS, "wg_bio_%s.json" % s)]
    sh(py("bio_readout.py", *args), log)
    return {"truth": key}


def st_long(C, log, which):
    T = tools(C)
    L = C.get("long", {})
    os.makedirs(os.path.join(C["work"], "long"), exist_ok=True)
    if which == "b28":
        env = dict(os.environ, B20_TOOLS=os.path.join(C["tools"], "local"), B28_MM2_HT=T["minimap2_ht3"],
                   B19_WORK=os.path.join(C["work"], "long"), B28_OUT="b28_home", B28_SEEDS=str(L.get("B28_SEEDS", 30)),
                   B28_LEN=str(L.get("B28_LEN", 5000000)), B28_PAIRS=str(L.get("B28_PAIRS", 300000)),
                   B28_THREADS=str(C["threads"]))
        sh(py(os.path.join(BENCH, "b28_adversarial.py")), log, env=env)
    else:
        env = dict(os.environ, B30_SIZES=str(L.get("B30_SIZES", "1000000,4000000,16000000")),
                   B30_JOBS=str(L.get("B30_JOBS", "1,8")), B30_DIR=os.path.join(C["work"], "long", "b30"),
                   B30_OUT="b30_home")
        sh(py(os.path.join(BENCH, "b30_scale.py")), log, env=env)
    return {}


def st_cohort_fetch(C, log, s):
    sh(py("fetch.py", C["downloads"], "sample:" + s), log)
    return {}


def st_clean(C, log, s):
    """A cohort sample's reads, and its BAMs unless kept: the calls, results and markers stay (a BAM's
    record digest stays in its marker)."""
    freed = 0
    if not C.get("keep_fastq_cohort", False):
        for p in fastq_paths(C, s):
            if os.path.exists(p):
                freed += os.path.getsize(p)
                os.remove(p)
    if not C.get("keep_bams_cohort", False):
        w = os.path.join(C["work"], "main")
        for name in os.listdir(w):
            if name.startswith(s + ".") and name.endswith((".bam", ".bam.bai")):
                p = os.path.join(w, name)
                freed += os.path.getsize(p)
                if WG.load_marker(p) is not None:
                    WG.consume(p)
                else:
                    os.remove(p)
    return {"freed_gb": round(freed / 1e9, 1)}


def st_report(C, log):
    S = State(C)
    env = {}
    p = os.path.join(C["work"], "env.json")
    if os.path.exists(p):
        with open(p) as f:
            env = json.load(f)
    tj = os.path.join(C["tools"], "tools.json")
    tv = {}
    if os.path.exists(tj):
        with open(tj) as f:
            tv = json.load(f).get("versions", {})
    U = {}
    try:
        U = {k: v.get("stats", {}) for k, v in updates_json(C)["updates"].items()}
    except StageError:
        pass
    out = {"config": {k: v for k, v in C.items() if not k.startswith("_")}, "machine": env, "tools": tv,
           "updates": U, "stages": {k: v for k, v in S.d.items() if k != "report"},
           "written": time.strftime("%Y-%m-%d %H:%M:%S")}
    with open(os.path.join(RESULTS, "campaign.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    sh(py(os.path.join(BENCH, "summarize.py")), log)      # after campaign.json, which it reads
    return {"results": RESULTS}


# ----------------------------------------------------------------------------- driver
def run_stage(C, S, name, force=False):
    if name == "check":
        stage(C, S, "check", st_check, redo=True)
    elif name == "tools":
        stage(C, S, "tools", st_tools)
    elif name == "fetch":
        stage(C, S, "fetch", st_fetch)
    elif name == "fastq":
        for s in C["samples"]:
            stage(C, S, "fastq:" + s, st_fastq, s)
    elif name == "updates":
        stage(C, S, "updates", st_updates)
    elif name == "smoke":
        stage(C, S, "smoke", st_smoke, force)
    elif name == "run":
        for s in C["samples"]:
            stage(C, S, "run:" + s, st_run, s, C["updates"], force)
    elif name == "bio":
        for s in C["samples"]:
            if S.d.get("run:" + s, {}).get("status") not in ("done", None) and not S.done("bio:" + s):
                raise StageError("the run of %s did not finish, so its readout waits" % s)
            stage(C, S, "bio:" + s, st_bio, s, C["updates"])
    elif name == "long":
        stage(C, S, "long:b28", st_long, "b28")
        stage(C, S, "long:b30", st_long, "b30")
    elif name == "cohort":
        failed = []
        for s in C.get("cohort", []):                # a sample that fails does not stop the others
            try:
                stage(C, S, "cohort-fetch:" + s, st_cohort_fetch, s)
                stage(C, S, "fastq:" + s, st_fastq, s)
                stage(C, S, "run:" + s, st_run, s, C.get("cohort_updates", ["fixitfelix"]), force)
                stage(C, S, "bio:" + s, st_bio, s, C.get("cohort_updates", ["fixitfelix"]))
                stage(C, S, "clean:" + s, st_clean, s)
            except StageError as e:
                print("       %s: %s; going on with the next sample" % (s, e), flush=True)
                failed.append(s)
        if failed:
            raise StageError("cohort samples that did not finish: %s (see their logs)" % ", ".join(failed))
    elif name == "report":
        stage(C, S, "report", st_report, redo=True)
    else:
        raise SystemExit("unknown stage %r (stages: %s, all, status)" % (name, ", ".join(STAGES)))


def status(C, S):
    who = lock_holder(C)
    if who:
        print("a campaign is running now: %s" % who)
    elif any(v.get("status") == "running" for v in S.d.values()):
        print("no campaign is running now: a stage shown as running was cut off, and the next run redoes it")
    if not S.d:
        print("nothing run yet (state: %s)" % S.path)
    for k, v in S.d.items():
        print("%-12s %-28s %-20s %8.0f s  %s" % (v.get("status"), k, v.get("end", v.get("start", "")),
                                                v.get("seconds", 0), v.get("error", "")[:120]))
    for k in ("work", "sort_tmp", "ref", "downloads"):
        if os.path.exists(C[k]):
            print("free on %-9s %8.0f GB  (%s)" % (k, free_gb(C[k]), C[k]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("stages", nargs="+", help="init, status, all, or stages: " + " ".join(STAGES))
    ap.add_argument("--config", help="the campaign's settings (written by init)")
    ap.add_argument("--home", default="~/gsq", help="init: the fast disk's folder (tools, ref, sorttmp)")
    ap.add_argument("--data", default="/data/gsq", help="init: the data disk's folder (data, reads, work)")
    ap.add_argument("--force", action="store_true", help="go on below the free-space minimums")
    ap.add_argument("--redo", action="append", default=[], metavar="STAGE",
                    help="forget that STAGE (e.g. bio:NA12878) finished, so it runs again")
    a = ap.parse_args(argv)
    if a.stages[0] == "init":
        init(a.home, a.data, a.config or os.path.join(os.path.expanduser(a.home), "campaign.json"))
        return 0
    if not a.config:
        ap.error("--config CAMPAIGN.json (written by init)")
    C = load_config(a.config)
    if a.stages == ["status"]:
        status(C, State(C))
        return 0
    lock = lock_work(C)                               # noqa: F841 (held until this process ends)
    S = State(C)                                     # read under the lock
    mark_interrupted(S)
    for k in a.redo:
        S.d.pop(k, None)
    S.save()
    todo = STAGES if a.stages == ["all"] else a.stages
    t0 = time.time()
    # the stages up to the smoke run are prerequisites: the first failure stops; after it, a failed stage
    # is recorded and the independent ones go on, and the report is written whatever happened
    prereq = set(STAGES[:STAGES.index("smoke") + 1])
    failures = []
    for name in todo:
        try:
            run_stage(C, S, name, a.force)
        except StageError as e:
            failures.append("%s: %s" % (name, e))
            if name in prereq or a.stages != ["all"]:
                print("\nSTOPPED: %s\n(after fixing the cause, run the same command again: finished stages and steps "
                      "are skipped)" % e, flush=True)
                return 1
            print("\nFAILED: %s\n(going on with the stages that do not depend on it)" % e, flush=True)
    if failures:
        print("\ncampaign: %d stage(s) did not finish:\n  %s\n(fix the cause and run the same command again; finished "
              "stages and steps are skipped)" % (len(failures), "\n  ".join(failures)), flush=True)
        return 1
    print("campaign: %s finished in %.1f h" % (" ".join(todo), (time.time() - t0) / 3600), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
