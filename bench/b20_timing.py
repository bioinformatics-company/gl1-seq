"""B20 timings on an otherwise idle machine.

b20_reads.py runs for over an hour and its timings are disturbed by anything else running; this
script repeats the timed steps on the files it leaves (reads, the two references, the corrected
BAM, the recall regions), one after another with nothing else running, and records them under
`timing_clean` in results/b20_reads.json: full mapping against deciding reuse plus re-mapping the
rest (minimap2 -t 2 and two classification threads), full calling against calling the regions. It
also probes where bcftools' records come from: at 300 low-depth called sites it compares the record
of a run starting 100 bases before the site with that of a run starting 3,000 bases before
(`history_probe`; THEORY §14).

Run after b20_reads.py, with its environment: python3 -I b20_timing.py; then
python3 -I b20_timing.py merge times the steps after re-mapping (merging alignments, finding the
regions to re-call) with gl1seq.pipeline, the code behind the command-line tools, and
python3 -I b20_timing.py regions compares the region-restricted calls with the whole-chromosome
calls record by record (where they differ, and how far from a region start), and
python3 -I b20_timing.py cache runs `gsq reuse-reads` twice with --kmer-counts: the first use,
which counts the old reference's k-mers and writes the cache, and a later use, which reads it
(both with --max-occ 5000, align/minimap2-sr/1, the default before 3.3a3); and
python3 -I b20_timing.py noexempt runs it with the 3.3a3 default (align/minimap2-sr/2: no
exemption, so no k-mer counts and no cache); and
python3 -I b20_timing.py e2e times the two complete workflows command by command (fifth review:
the comparison of 202 s against 435 s summed stage timings and left out sorting and indexing):
full recomputation (minimap2, samtools sort and index, bcftools on the whole sequence) against the
certified update (gsq reuse-reads, minimap2 on the pairs it writes, gsq reuse-merge, samtools sort
and index, gsq reuse-regions, bcftools on the compute regions, gsq reuse-calls), three times each,
alternating, and compares their outputs.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, RESULTS, save  # noqa: E402

from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402

import b19_reuse as B19  # noqa: E402
import b20_reads as B20  # noqa: E402


PROBE_PY = r'''
import json, os, sys
from pysam import bcftools
ref, bam, sites_path, out_path, tmp = sys.argv[1:6]
with open(sites_path) as f:
    sites = json.load(f)
res = []
for chrom, pos in sites:
    got = {}
    for label, start in (("near", pos - 100), ("far", pos - 3000)):
        region = "%s:%d-%d" % (chrom, max(1, start), pos + 100)
        bcftools.mpileup("-f", ref, "-a", "AD,DP", "-r", region, "-Ob", "-o", tmp + ".bcf", bam, catch_stdout=False)
        bcftools.call("-mv", "-Ov", "-o", tmp + ".vcf", tmp + ".bcf", catch_stdout=False)
        with open(tmp + ".vcf") as f:
            got[label] = [line for line in f if not line.startswith("#") and int(line.split("\t")[1]) == pos]
    res.append([chrom, pos, got["near"], got["far"]])
with open(out_path, "w") as f:
    json.dump(res, f)
'''


def history_probe(new_fa, bam, vcf, work, n=300, seed=7):
    """Does a call depend on where the run starts? For low-depth called sites, call the site in a
    run that starts 100 bases before it and in one that starts 3,000 bases before it."""
    import random
    import subprocess
    rows = [line.split("\t") for line in B20.vcf_body(vcf)]
    low = [(c[0], int(c[1])) for c in rows if "DP=" in c[7] and
           int(c[7].split("DP=")[1].split(";")[0]) <= 15]
    rng = random.Random(seed)
    sites = rng.sample(low, min(n, len(low)))
    sp, op = os.path.join(work, "probe_sites.json"), os.path.join(work, "probe_out.json")
    with open(sp, "w") as f:
        json.dump(sites, f)
    env = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])
    t0 = time.perf_counter()
    subprocess.run([sys.executable, "-c", PROBE_PY, new_fa, bam, sp, op, os.path.join(work, "probe_tmp")],
                   check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(op) as f:
        res = json.load(f)
    differ = z_only = 0
    examples = []
    for chrom, pos, near, far in res:
        if near != far:
            differ += 1
            if [B20.drop_z(x) for x in near] == [B20.drop_z(x) for x in far]:
                z_only += 1
                if len(examples) < 5:
                    examples.append({"pos": pos, "near": near[0][:300] if near else None,
                                     "far": far[0][:300] if far else None})
    for p in (sp, op):
        os.remove(p)
    for ext in (".bcf", ".vcf"):
        if os.path.exists(os.path.join(work, "probe_tmp") + ext):
            os.remove(os.path.join(work, "probe_tmp") + ext)
    return {"sites": len(res), "records_differ": differ, "differ_only_in_z_scores": z_only,
            "probe_s": time.perf_counter() - t0, "examples": examples}


def main():
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    mm2 = os.path.join(B20.TOOLS, "bin", "minimap2")
    opts = ["-ax", "sr", "-t", "2", "--secondary=no"]
    r1, r2, new_fa = J("reads_1.fq"), J("reads_2.fq"), J("R2.fa")
    out = {}
    tmp = J("timing.sam")
    out["map_full_s"] = B20.run([mm2] + opts + [new_fa, r1, r2], tmp)
    os.remove(tmp)
    old = B19.Ref.from_fasta("GRCh38 chr21", CHR21)
    T = S.Tree.of(old.tree)
    pieces, pos = [], 0
    for a, b in B19.MASKS21:
        pieces += [S.Ref(T, pos, a), S.Lit(bytes([15]) * (b - a))]
        pos = b
    pieces.append(S.Ref(T, pos, old.n))
    ch, new, cert, cost = B19.certify_change(old, pieces)
    t0 = time.perf_counter()
    counts = RU.KmerCounts(old.codes, 21)
    out["kmer_index_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    block, _ = RU.seed_reuse_set(ch, 21, 2000, old.read, new.read, counts, 5000)
    out["block_set_s"] = time.perf_counter() - t0
    del counts
    t0 = time.perf_counter()
    names, s1, s2 = B20.read_fastq_pairs(r1, r2)
    out["read_fastq_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    bs = RU.BlockSet(block)
    keep = RU.reads_reusable(s1, 21, bs) & RU.reads_reusable(s2, 21, bs)
    out["classify_s"] = time.perf_counter() - t0
    out["threads"] = min(8, os.cpu_count() or 1)
    del s1, s2, names
    s1_, s2_ = J("timing_1.fq"), J("timing_2.fq")
    t0 = time.perf_counter()
    B20.subset_fastq(r1, r2, ~keep, s1_, s2_)
    out["subset_fastq_s"] = time.perf_counter() - t0
    out["remap_subset_s"] = B20.run([mm2] + opts + [new_fa, s1_, s2_], tmp)
    for path in (tmp, s1_, s2_):
        os.remove(path)
    out["pairs_reused"] = int(keep.sum())
    out["certified_path_s"] = out["block_set_s"] + out["classify_s"] + out["subset_fastq_s"] + out["remap_subset_s"]
    vcf = J("timing_full.vcf")
    for p in (vcf, vcf + ".bcf"):
        if os.path.exists(p):
            os.remove(p)
    out["call_full_s"] = B20.pysam_run("call", new_fa, J("R2.bam"), vcf, "--sample", B20.SAMPLE)
    vcf_r = J("timing_regions.vcf")
    for p in (vcf_r, vcf_r + ".bcf"):
        if os.path.exists(p):
            os.remove(p)
    out["call_regions_s"] = B20.pysam_run("call", new_fa, J("R2_merged.bam"), vcf_r, "-R", J("recall.bed"),
                                          "--sample", B20.SAMPLE)
    for p in (vcf, vcf + ".bcf", vcf_r, vcf_r + ".bcf"):
        os.remove(p)
    out["history_probe"] = history_probe(new_fa, J("R2.bam"), J("calls_ordinary.vcf"), B20.WORK)
    print(json.dumps(out, indent=1), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as f:
        res = json.load(f)
    res["timing_clean"] = out
    save("b20_reads", res)


def merge_timing():
    """The steps after re-mapping, timed the same way: merging the reused and re-mapped alignments,
    and finding the regions to re-call, with gl1seq.pipeline (the code behind `gsq reuse-merge` and
    `gsq reuse-regions`) on SAM text as minimap2 writes it; the regions are compared with those
    b20_reads.py derived with its own code (recall.bed)."""
    from gl1seq import pipeline as PL
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    mm2 = os.path.join(B20.TOOLS, "bin", "minimap2")
    opts = ["-ax", "sr", "-t", "2", "--secondary=no"]
    r1, r2 = J("reads_1.fq"), J("reads_2.fq")
    old_fa, new_fa = J("R.fa"), J("R2.fa")
    old = B19.Ref.from_fasta("GRCh38 chr21", CHR21)
    T = S.Tree.of(old.tree)
    pieces, pos = [], 0
    for a, b in B19.MASKS21:
        pieces += [S.Ref(T, pos, a), S.Lit(bytes([15]) * (b - a))]
        pos = b
    pieces.append(S.Ref(T, pos, old.n))
    ch, new, cert, cost = B19.certify_change(old, pieces)
    out = {}
    old_sam, new_sam, merged = J("timing_old.sam"), J("timing_new.sam"), J("timing_merged.sam")
    s1_, s2_ = J("timing_1.fq"), J("timing_2.fq")
    out["map_old_s"] = B20.run([mm2] + opts + [old_fa, r1, r2], old_sam)
    t0 = time.perf_counter()
    st = PL.reads_to_remap(ch, old.codes, new.codes, r1, r2, s1_, s2_, max_occ=5000)
    out["reads_to_remap_s"] = time.perf_counter() - t0          # index, block set, classify, write
    out["pairs_reused"] = st["reused"]
    out["remap_s"] = B20.run([mm2] + opts + [new_fa, s1_, s2_], new_sam)
    for path in (s1_, s2_):
        os.remove(path)
    t0 = time.perf_counter()
    m = PL.merge_alignments(old_sam, new_sam, merged)
    out["merge_s"] = time.perf_counter() - t0
    out["merge"] = m
    os.remove(merged)
    t0 = time.perf_counter()
    reg = PL.recall_regions(ch, old_sam, new_sam, pad=B20.PAD_CALLS, guard=B20.GUARD_CALLS)
    out["regions_s"] = time.perf_counter() - t0
    for path in (old_sam, new_sam):
        os.remove(path)
    with open(J("recall.bed")) as f:
        b20_compute = [(int(c[1]), int(c[2])) for c in (line.split("\t") for line in f) if len(c) >= 3]
    out["regions"] = len(reg["regions"])
    out["region_bases"] = reg["region_bases"]
    out["changed_pairs"] = reg["changed_pairs"]
    out["compute_equals_b20"] = [tuple(x) for x in reg["compute"]] == b20_compute
    print(json.dumps(out, indent=1), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as f:
        res = json.load(f)
    res.setdefault("timing_clean", {})["after_remap"] = out
    save("b20_reads", res)


def region_start_probe():
    """Where region-restricted calling differs from whole-chromosome calling: the records of B20's
    run restricted to the guard-widened regions (calls_regions.vcf, on the merged alignments, which
    equal full re-mapping) against the whole-chromosome calls (calls_ordinary.vcf) at the same
    positions, with each differing record's distance from the start of its region. Reads only files
    b20_reads.py leaves; no caller is run."""
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    with open(J("recall.bed")) as f:
        compute = [(int(c[1]), int(c[2])) for c in (line.split("\t") for line in f) if len(c) >= 3]
    restricted = B20.vcf_body(J("calls_regions.vcf"))
    whole = [x for x in B20.vcf_body(J("calls_ordinary.vcf")) if B20.in_ivs(compute, int(x.split("\t", 2)[1]) - 1)]

    def key(line):
        c = line.split("\t", 5)
        return (int(c[1]), c[3], c[4])
    a, b = {key(x): x for x in restricted}, {key(x): x for x in whole}
    differ = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
    starts = [s for s, _ in compute]

    def dist(pos0):
        i = max(0, __import__("bisect").bisect_right(starts, pos0) - 1)
        return pos0 - starts[i]
    out = {"regions": len(compute), "records_restricted_run": len(restricted), "records_whole_run_in_regions": len(whole),
           "records_differing": len(differ),
           "differing_only_in_z_scores": sum(1 for k in differ if k in a and k in b and B20.drop_z(a[k]) == B20.drop_z(b[k])),
           "distances_from_region_start": [dist(k[0] - 1) for k in differ]}
    print(json.dumps(out, indent=1), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as f:
        res = json.load(f)
    res.setdefault("timing_clean", {})["region_start_probe"] = out
    save("b20_reads", res)


GSQ_CLI = ("import sys; sys.path.insert(0, sys.argv[1]); from gl1seq.cli import run; "
           "sys.exit(run(sys.argv[2:]))")


def cli_steps(J) -> dict:
    """The steps of `gsq reuse-reads` (gl1seq.cli._pipeline) timed one by one in this process."""
    from gl1seq import certify as CE
    from gl1seq import pipeline as PL
    from gl1seq.alphabet import normalize
    from gl1seq.cli import _load_certificate
    from gl1seq.fasta import read_fasta
    t = {}
    t0 = time.perf_counter()
    cert = _load_certificate(J("correction.gsq"))
    change = RU.Change.of(cert, max_symbols=50_000_000, max_steps=4_000_000)
    t["decode_and_verify_certificate_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    first = next(iter(read_fasta(J("R.fa"))))
    old = normalize(first[1], int(cert["profile"]))[0]
    t["read_reference_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    summary, new = CE.materialize(cert, [old])         # identifies the copy (builds its tree), builds R'
    t["identify_reference_and_build_new_s"] = time.perf_counter() - t0
    in_id = bytes.fromhex(summary["inputs"][0][2:])
    t0 = time.perf_counter()
    counts = RU.KmerCounts(old, 21)
    t["count_kmers_s"] = time.perf_counter() - t0
    path = J("timing_steps.npz")
    t0 = time.perf_counter()
    counts.save(path, in_id)
    t["save_counts_s"] = time.perf_counter() - t0
    del counts
    t0 = time.perf_counter()
    counts = RU.KmerCounts.load(path, in_id, 21)
    t["load_counts_s"] = time.perf_counter() - t0
    os.remove(path)
    o1, o2 = J("timing_steps_1.fq"), J("timing_steps_2.fq")
    t0 = time.perf_counter()
    st = PL.reads_to_remap(change, old, new, J("reads_1.fq"), J("reads_2.fq"), o1, o2, threads=2, counts=counts,
                           max_occ=5000)
    t["decide_and_write_s"] = time.perf_counter() - t0
    t["pairs_reused"] = st["reused"]
    for p in (o1, o2):
        os.remove(p)
    return t


def cli_steps_no_exemption(J) -> dict:
    """The steps of `gsq reuse-reads` with its 3.3a3 default (align/minimap2-sr/2: no exemption for
    frequent k-mers, so no k-mer counts), timed one by one in this process."""
    from gl1seq import certify as CE
    from gl1seq import pipeline as PL
    from gl1seq.alphabet import normalize
    from gl1seq.cli import _load_certificate
    from gl1seq.fasta import read_fasta
    t = {}
    t0 = time.perf_counter()
    cert = _load_certificate(J("correction.gsq"))
    change = RU.Change.of(cert, max_symbols=50_000_000, max_steps=4_000_000)
    t["decode_and_verify_certificate_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    first = next(iter(read_fasta(J("R.fa"))))
    old = normalize(first[1], int(cert["profile"]))[0]
    t["read_reference_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    summary, new = CE.materialize(cert, [old])
    t["identify_reference_and_build_new_s"] = time.perf_counter() - t0
    o1, o2 = J("timing_steps_1.fq"), J("timing_steps_2.fq")
    t0 = time.perf_counter()
    st = PL.reads_to_remap(change, old, new, J("reads_1.fq"), J("reads_2.fq"), o1, o2, threads=2, names=True)
    t["decide_and_write_s"] = time.perf_counter() - t0
    t["pairs_reused"], t["pairs_remapped"] = st["reused"], st["to_remap"]
    for p in (o1, o2):
        os.remove(p)
    return t


def no_exemption_timing():
    """`gsq reuse-reads` with its 3.3a3 default (no exemption, no k-mer counts, reuse record with
    read-name digests) on the B20 files, end to end in a fresh process, and its steps one by one."""
    import subprocess
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    prefix = J("timing_cli2")
    args = [sys.executable, "-I", "-c", GSQ_CLI, root, "reuse-reads", J("correction.gsq"), "--old", J("R.fa"),
            "--reads", J("reads_1.fq"), J("reads_2.fq"), "--remap", prefix, "--threads", "2"]
    t0 = time.perf_counter()
    p = subprocess.run(args, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    res = json.loads(p.stdout)
    if p.returncode:
        raise SystemExit("reuse-reads failed: %s" % res)
    out = {"wall_s": wall, "pairs": res["pairs"], "pairs_reused": res["reused"], "pairs_remapped": res["to_remap"],
           "semantics": res["semantics"], "record_bytes": os.path.getsize(res["record"])}
    for suffix in ("_1.fq", "_2.fq", ".reuse.json"):
        os.remove(prefix + suffix)
    print("cli", json.dumps(out), flush=True)
    out["steps"] = cli_steps_no_exemption(J)
    print("steps", json.dumps(out["steps"]), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as f:
        res = json.load(f)
    res.setdefault("timing_clean", {})["no_exemption"] = out
    save("b20_reads", res)


def cache_timing():
    """`gsq reuse-reads` run twice on the B20 files with --kmer-counts, as a user would run it after
    two corrections of the same reference: the first run counts the old reference's 21-mers and
    writes the cache, the second reads it (3.3 review: report the first use as well as the cached
    one). Wall-clock times of the whole command in a fresh process — reading the old reference,
    verifying the certificate against it and building the new sequence, the counts, the block set,
    classifying the pairs (two threads, as above) and writing those to re-map."""
    import subprocess
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cache, prefix = J("timing_kmer_counts.npz"), J("timing_cli")
    if os.path.exists(cache):
        os.remove(cache)
    out = {}
    for label in ("first_use", "cached"):
        args = [sys.executable, "-I", "-c", GSQ_CLI, root, "reuse-reads", J("correction.gsq"), "--old", J("R.fa"),
                "--reads", J("reads_1.fq"), J("reads_2.fq"), "--remap", prefix, "--threads", "2",
                "--max-occ", "5000", "--kmer-counts", cache]
        t0 = time.perf_counter()
        p = subprocess.run(args, capture_output=True, text=True)
        wall = time.perf_counter() - t0
        res = json.loads(p.stdout)
        if p.returncode:
            raise SystemExit("reuse-reads failed: %s" % res)
        out[label] = {"wall_s": wall, "pairs": res["pairs"], "pairs_reused": res["reused"],
                      "cache": res["kmer_counts"]["cache"]}
        for suffix in ("_1.fq", "_2.fq", ".reuse.json"):
            if os.path.exists(prefix + suffix):
                os.remove(prefix + suffix)
        print(label, json.dumps(out[label]), flush=True)
    out["cache_bytes"] = os.path.getsize(cache)
    os.remove(cache)
    out["steps"] = cli_steps(J)
    print("steps", json.dumps(out["steps"]), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as f:
        res = json.load(f)
    out["decisions_equal_benchmark"] = (out["first_use"]["pairs_reused"] == out["cached"]["pairs_reused"]
                                        == res["reuse_alignments"]["pairs_reused"])
    res.setdefault("timing_clean", {})["kmer_cache"] = out
    save("b20_reads", res)


VIEW_HASH_PY = r'''
import hashlib, sys
import pysam
n, acc = 0, 0
with pysam.AlignmentFile(sys.argv[1]) as f:
    for r in f.fetch(until_eof=True):
        n += 1
        acc = (acc + int.from_bytes(hashlib.blake2b(r.to_string().encode(), digest_size=8).digest(), "little")) % (1 << 64)
print(n, acc)
'''


def record_multiset(bam):
    """(records, sum of 64-bit hashes of each record as samtools prints it): equal for two BAM
    files holding the same records in any order."""
    import subprocess
    env = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])
    p = subprocess.run([sys.executable, "-c", VIEW_HASH_PY, bam], check=True, env=env, capture_output=True, text=True)
    n, acc = p.stdout.split()
    return int(n), int(acc)


RSS_PY = ("import resource, subprocess, sys; r = subprocess.run(sys.argv[1:]); "
          "sys.stderr.write('\\nMAXRSS %d\\n' % resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss); "
          "sys.exit(r.returncode)")


def end_to_end(reps=3, jobs=None):
    """The two complete workflows, command by command (wall clock and peak memory of each, fresh
    processes), from the original analysis' files: reads, old reference, old alignments (SAM), old
    calls and its manifest; the new reference's minimap2 index is built once for both (timed
    separately). Storage: the files each workflow writes and keeps. 3.3a4: the original calls name
    the sample as every later call does (B20's own name it after the BAM file, which reuse-calls
    now refuses), and reuse-merge and reuse-regions run with --jobs (B20_E2E_JOBS, default 2, the
    machine's cores; the output is the same for any number)."""
    import re
    import statistics
    import subprocess
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    E = lambda *p: os.path.join(B20.WORK, "e2e", *p)  # noqa: E731
    os.makedirs(E(), exist_ok=True)
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    mm2 = os.path.join(B20.TOOLS, "bin", "minimap2")
    opts = ["-ax", "sr", "-t", "2", "--secondary=no"]
    r1, r2, old_fa, new_fa, cert = J("reads_1.fq"), J("reads_2.fq"), J("R.fa"), J("R2.fa"), J("correction.gsq")
    old_sam, old_vcf = E("old.sam"), E("old.vcf")
    penv = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])
    jobs = str(jobs or os.environ.get("B20_E2E_JOBS", "2"))

    def run(args, out=None, env=None, capture=False):
        """(wall seconds, peak resident memory in MB, stdout if captured) of one command."""
        t0 = time.perf_counter()
        with (open(out, "w") if out else open(os.devnull, "w")) as f:
            p = subprocess.run([sys.executable, "-c", RSS_PY] + args, stdout=subprocess.PIPE if capture else f,
                               stderr=subprocess.PIPE, env=env, text=True)
        wall = time.perf_counter() - t0
        if p.returncode:
            raise SystemExit("%s failed: %s %s" % (args[:3], (p.stdout or "")[-1500:], p.stderr[-1500:]))
        rss = int(re.findall(r"MAXRSS (\d+)", p.stderr)[-1]) / 1024
        return wall, rss, p.stdout if capture else None

    def gsq(*args):
        wall, rss, txt = run([sys.executable, "-I", "-c", GSQ_CLI, root, "--json"] + list(args), capture=True)
        return wall, rss, json.loads(txt)

    def pysam(*args):
        wall, rss, _ = run([sys.executable, "-c", B20.CALL_PY] + list(args), env=penv)
        return wall, rss

    if not os.path.exists(old_sam):            # the original analysis' alignments, as SAM text (not timed)
        subprocess.run([sys.executable, "-c", "import sys, pysam; pysam.samtools.view('-h', '-o', sys.argv[2], "
                        "sys.argv[1], catch_stdout=False)", J("R.bam"), old_sam], check=True, env=penv)
    if not os.path.exists(old_vcf):            # the original calls, the sample named (not timed)
        pysam("call", old_fa, J("R.bam"), old_vcf, "--sample", B20.SAMPLE)
        if os.path.exists(old_vcf + ".bcf"):
            os.remove(old_vcf + ".bcf")
    man = E("run.json")                        # the original analysis' manifest (not timed)
    if not os.path.exists(man):
        gsq("manifest", "make", "--reference", old_fa, "--reads", r1, r2, "--alignments", old_sam, "--calls", old_vcf,
            "--program", "minimap2", "--program-version", "2.28-r1209", "--args", " ".join(opts),
            "--semantics", "align/minimap2-sr/2", "--param", "k=21", "--param", "window=2000", "-o", man)
    mmi = E("R2.fa.mmi")
    t_idx, rss_idx, _ = run([mm2, "-x", "sr", "-d", mmi, new_fa])
    out = {"reps": reps, "index_new_s": t_idx, "index_new_rss_mb": rss_idx, "full": [], "certified": [],
           "manifest": True, "jobs": int(jobs), "sample_named": True}

    def rm(*paths):
        for q in paths:
            if os.path.exists(q):
                os.remove(q)

    def step(d, name, res):
        d[name + "_s"], d[name + "_rss_mb"] = res[0], res[1]
        return res[2] if len(res) > 2 else None
    for rep in range(reps):
        f = {}
        step(f, "map", run([mm2] + opts + [mmi, r1, r2], E("full.sam")))
        step(f, "sort_index", pysam("bam", E("full.sam"), E("full.bam")))
        step(f, "call", pysam("call", new_fa, E("full.bam"), E("full.vcf"), "--sample", B20.SAMPLE))
        f["total_s"] = sum(v for k, v in f.items() if k.endswith("_s"))
        f["peak_rss_mb"] = max(v for k, v in f.items() if k.endswith("_rss_mb"))
        out["full"].append(f)
        print("full", rep, json.dumps(f), flush=True)
        c = {}
        rr = step(c, "reuse_reads", gsq("reuse-reads", cert, "--old", old_fa, "--reads", r1, r2, "--remap", E("redo"),
                                        "--threads", "2", "--manifest", man))
        step(c, "remap", run([mm2] + opts + [mmi, E("redo_1.fq"), E("redo_2.fq")], E("redo.sam")))
        step(c, "reuse_merge", gsq("reuse-merge", "--reuse", E("redo.reuse.json"), "--old-sam", old_sam, "--new-sam",
                                   E("redo.sam"), "-o", E("merged.sam"), "--jobs", jobs))
        step(c, "sort_index", pysam("bam", E("merged.sam"), E("merged.bam")))
        rg = step(c, "reuse_regions", gsq("reuse-regions", "--reuse", E("redo.reuse.json"), "--old-sam", old_sam,
                                          "--new-sam", E("redo.sam"), "--regions", E("r.bed"), "--compute", E("c.bed"),
                                          "--jobs", jobs))
        step(c, "call_regions", pysam("call", new_fa, E("merged.bam"), E("c.vcf"), "-R", E("c.bed"),
                                      "--sample", B20.SAMPLE))
        step(c, "reuse_calls", gsq("reuse-calls", "--reuse", E("redo.reuse.json"), "--old-vcf", old_vcf, "--new-vcf",
                                   E("c.vcf"), "--regions", E("r.bed"), "-o", E("merged.vcf")))
        c["total_s"] = sum(v for k, v in c.items() if k.endswith("_s"))
        c["peak_rss_mb"] = max(v for k, v in c.items() if k.endswith("_rss_mb"))
        c.update({"pairs_reused": rr["reused"], "pairs_remapped": rr["to_remap"], "regions": rg["regions"],
                  "reference_ids": rr.get("reference_ids")})
        if rep == 0:                           # the outputs are the same as full recomputation's; what each keeps
            fa, fb = record_multiset(E("full.bam")), record_multiset(E("merged.bam"))
            out["alignments_equal"] = fa == fb
            out["alignment_records"] = fa[0]
            out["calls_equal_every_field"] = B20.vcf_body(E("full.vcf")) == B20.vcf_body(E("merged.vcf"))
            out["call_records"] = len(B20.vcf_body(E("full.vcf")))
            size = lambda q: os.path.getsize(q) if os.path.exists(q) else 0       # noqa: E731
            out["storage_bytes"] = {
                "full": {"bam": size(E("full.bam")) + size(E("full.bam.bai")), "vcf": size(E("full.vcf"))},
                "certified": {"bam": size(E("merged.bam")) + size(E("merged.bam.bai")), "vcf": size(E("merged.vcf")),
                              "certificate": size(cert), "reuse_record": size(E("redo.reuse.json")),
                              "regions_record_and_beds": size(E("redo.reuse.regions.json")) + size(E("r.bed")) + size(E("c.bed")),
                              "manifest": size(man)},
                "intermediate": {"full_sam": size(E("full.sam")), "remap_fastq": size(E("redo_1.fq")) + size(E("redo_2.fq")),
                                 "remap_sam": size(E("redo.sam")), "merged_sam": size(E("merged.sam"))}}
        out["certified"].append(c)
        print("certified", rep, json.dumps(c), flush=True)
        rm(E("full.sam"), E("full.bam"), E("full.bam.bai"), E("full.vcf"), E("full.vcf.bcf"), E("redo_1.fq"),
           E("redo_2.fq"), E("redo.reuse.json"), E("redo.sam"), E("merged.sam"), E("merged.bam"), E("merged.bam.bai"),
           E("r.bed"), E("c.bed"), E("c.vcf"), E("c.vcf.bcf"), E("merged.vcf"), E("redo.reuse.regions.json"))
    for k in ("full", "certified"):
        tot = [x["total_s"] for x in out[k]]
        out[k + "_median_s"], out[k + "_range_s"] = statistics.median(tot), [min(tot), max(tot)]
        out[k + "_peak_rss_mb"] = max(x["peak_rss_mb"] for x in out[k])
    out["speedup_median"] = out["full_median_s"] / out["certified_median_s"]
    rm(mmi, old_sam, man, old_vcf)
    print(json.dumps({k: v for k, v in out.items() if k not in ("full", "certified")}), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as f:
        res = json.load(f)
    tc = res.setdefault("timing_clean", {})
    if "end_to_end" in tc and "jobs" not in tc["end_to_end"]:
        tc["end_to_end_3_3a3"] = tc["end_to_end"]     # kept: the run the 3.3a3 manuscript reported
    tc["end_to_end"] = out
    save("b20_reads", res)


def audit_cost(reps=2, bound="0.0001", windows="20"):
    """Sixth review: what the audits cost. The certified update as in `end_to_end`, with and without
    the audits a user would switch on (`reuse-reads --audit-bound 1e-4`: the smallest keyed sample
    that bounds the run's rate of wrong reuse below 10^-4 at 95% when none differs, 29,956 pairs;
    `reuse-regions --audit-windows 20`: twenty 10-kb windows where calls are reused, recomputed and
    compared), alternating, every command timed; the full arm once, for the speedup. Outputs of both
    certified arms are compared with full recomputation."""
    import re
    import statistics
    import subprocess
    J = lambda *p: os.path.join(B20.WORK, *p)      # noqa: E731
    E = lambda *p: os.path.join(B20.WORK, "audit", *p)  # noqa: E731
    os.makedirs(E(), exist_ok=True)
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    mm2 = os.path.join(B20.TOOLS, "bin", "minimap2")
    opts = ["-ax", "sr", "-t", "2", "--secondary=no"]
    r1, r2, old_fa, new_fa, cert = J("reads_1.fq"), J("reads_2.fq"), J("R.fa"), J("R2.fa"), J("correction.gsq")
    # the original calls with the sample named as every later call names it (B20's own original calls
    # name it after the BAM file, which reuse-calls, binding samples since 3.3a4, rightly refuses)
    old_sam, old_vcf = E("old.sam"), E("old.vcf")
    penv = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])

    def run(args, out=None, env=None, capture=False):
        t0 = time.perf_counter()
        with (open(out, "w") if out else open(os.devnull, "w")) as f:
            p = subprocess.run([sys.executable, "-c", RSS_PY] + args, stdout=subprocess.PIPE if capture else f,
                               stderr=subprocess.PIPE, env=env, text=True)
        wall = time.perf_counter() - t0
        if p.returncode:
            raise SystemExit("%s failed: %s %s" % (args[:3], (p.stdout or "")[-1500:], p.stderr[-1500:]))
        rss = int(re.findall(r"MAXRSS (\d+)", p.stderr)[-1]) / 1024
        return wall, rss, p.stdout if capture else None

    def gsq(*args):
        wall, rss, txt = run([sys.executable, "-I", "-c", GSQ_CLI, root, "--json"] + list(args), capture=True)
        return wall, rss, json.loads(txt)

    def pysam(*args):
        wall, rss, _ = run([sys.executable, "-c", B20.CALL_PY] + list(args), env=penv)
        return wall, rss

    def step(d, name, res):
        d[name + "_s"], d[name + "_rss_mb"] = res[0], res[1]
        return res[2] if len(res) > 2 else None

    def rm(*paths):
        for q in paths:
            if os.path.exists(q):
                os.remove(q)

    if not os.path.exists(old_sam):
        subprocess.run([sys.executable, "-c", "import sys, pysam; pysam.samtools.view('-h', '-o', sys.argv[2], "
                        "sys.argv[1], catch_stdout=False)", J("R.bam"), old_sam], check=True, env=penv)
    if not os.path.exists(old_vcf):
        pysam("call", old_fa, J("R.bam"), old_vcf, "--sample", B20.SAMPLE)
        rm(old_vcf + ".bcf")
    man = E("run.json")
    if not os.path.exists(man):
        gsq("manifest", "make", "--reference", old_fa, "--reads", r1, r2, "--alignments", old_sam, "--calls", old_vcf,
            "--program", "minimap2", "--program-version", "2.28-r1209", "--args", " ".join(opts),
            "--semantics", "align/minimap2-sr/2", "--param", "k=21", "--param", "window=2000", "-o", man)
    mmi = E("R2.fa.mmi")
    run([mm2, "-x", "sr", "-d", mmi, new_fa])
    out = {"reps": reps, "audit_bound": float(bound), "audit_windows": int(windows), "plain": [], "audited": []}
    f = {}
    step(f, "map", run([mm2] + opts + [mmi, r1, r2], E("full.sam")))
    step(f, "sort_index", pysam("bam", E("full.sam"), E("full.bam")))
    rm(E("full.sam"))                            # disk: each SAM file of B20 is 1.8 GB
    step(f, "call", pysam("call", new_fa, E("full.bam"), E("full.vcf"), "--sample", B20.SAMPLE))
    rm(E("full.vcf.bcf"))
    f["total_s"] = sum(v for k, v in f.items() if k.endswith("_s"))
    out["full"] = f
    print("full", json.dumps(f), flush=True)
    full_ms, full_calls = record_multiset(E("full.bam")), B20.vcf_body(E("full.vcf"))
    for rep in range(reps):
        for kind in ("plain", "audited"):
            au = kind == "audited"
            c = {}
            rr = step(c, "reuse_reads", gsq("reuse-reads", cert, "--old", old_fa, "--reads", r1, r2, "--remap",
                                            E("redo"), "--threads", "2", "--manifest", man,
                                            *(["--audit-bound", bound] if au else [])))
            step(c, "remap", run([mm2] + opts + [mmi, E("redo_1.fq"), E("redo_2.fq")], E("redo.sam")))
            mg = step(c, "reuse_merge", gsq("reuse-merge", "--reuse", E("redo.reuse.json"), "--old-sam", old_sam,
                                            "--new-sam", E("redo.sam"), "-o", E("merged.sam")))
            step(c, "sort_index", pysam("bam", E("merged.sam"), E("merged.bam")))
            rm(E("merged.sam"))
            rg = step(c, "reuse_regions", gsq("reuse-regions", "--reuse", E("redo.reuse.json"), "--old-sam", old_sam,
                                              "--new-sam", E("redo.sam"), "--regions", E("r.bed"), "--compute",
                                              E("c.bed"), *(["--audit-windows", windows] if au else [])))
            step(c, "call_regions", pysam("call", new_fa, E("merged.bam"), E("c.vcf"), "-R", E("c.bed"),
                                          "--sample", B20.SAMPLE))
            rm(E("c.vcf.bcf"))
            rc = step(c, "reuse_calls", gsq("reuse-calls", "--reuse", E("redo.reuse.json"), "--old-vcf", old_vcf,
                                            "--new-vcf", E("c.vcf"), "--regions", E("r.bed"), "-o", E("merged.vcf")))
            c["total_s"] = sum(v for k, v in c.items() if k.endswith("_s"))
            c.update({"pairs_reused": rr["reused"], "pairs_remapped": rr["to_remap"], "regions": rg["regions"]})
            if au:
                a = mg["audit"]
                c["alignment_audit"] = {k: a.get(k) for k in ("sampled", "differing", "rate_upper", "target_met",
                                                              "exhaustive", "needed")}
                c["call_audit"] = {k: rc["audit"].get(k) for k in ("windows", "differing_windows", "window_bases",
                                                                   "records_compared", "declaration_held")}
            if rep == 0:
                c["alignments_equal"] = record_multiset(E("merged.bam")) == full_ms
                c["calls_equal_every_field"] = B20.vcf_body(E("merged.vcf")) == full_calls
            out[kind].append(c)
            print(kind, rep, json.dumps(c), flush=True)
            rm(E("redo_1.fq"), E("redo_2.fq"), E("redo.reuse.json"), E("redo.sam"), E("merged.sam"), E("merged.bam"),
               E("merged.bam.bai"), E("r.bed"), E("c.bed"), E("c.vcf"), E("c.vcf.bcf"), E("merged.vcf"),
               E("redo.reuse.regions.json"), E("redo.remap-names.npy"), E("redo.audit.txt"))
    for k in ("plain", "audited"):
        out[k + "_median_s"] = statistics.median(x["total_s"] for x in out[k])
    out["audit_overhead"] = out["audited_median_s"] / out["plain_median_s"] - 1
    out["speedup_plain"] = f["total_s"] / out["plain_median_s"]
    out["speedup_audited"] = f["total_s"] / out["audited_median_s"]
    rm(E("full.sam"), E("full.bam"), E("full.bam.bai"), E("full.vcf"), E("full.vcf.bcf"), mmi, old_sam, man, old_vcf,
       old_vcf + ".bcf")
    print(json.dumps({k: v for k, v in out.items() if k not in ("plain", "audited", "full")}), flush=True)
    path = os.path.join(RESULTS, "b20_reads.json")
    with open(path) as fh:
        res = json.load(fh)
    res.setdefault("timing_clean", {})["audit_cost"] = out
    save("b20_reads", res)


if __name__ == "__main__":
    if sys.argv[1:] == ["e2e"]:
        end_to_end()
    elif sys.argv[1:] == ["audit"]:
        audit_cost()
    elif sys.argv[1:] == ["merge"]:
        merge_timing()
    elif sys.argv[1:] == ["regions"]:
        region_start_probe()
    elif sys.argv[1:] == ["cache"]:
        cache_timing()
    elif sys.argv[1:] == ["noexempt"]:
        no_exemption_timing()
    else:
        main()
