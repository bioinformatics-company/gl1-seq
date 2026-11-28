"""AGC versus gl1-seq on the same collection.

AGC (Assembled Genomes Compressor, Deorowicz et al., Bioinformatics 2023) compresses collections of
assemblies, adds samples incrementally and extracts contigs or ranges of them. gl1-seq offers
random access too, plus canonical ids, proofs, certificates and version control; this script
measures what that costs in space and time against AGC on the same input. AGC is an outside
program, run here for benchmarking only (never a dependency of gl1-seq), single-threaded like
the Python reference.

    python3 -I bench/agc_compare.py --agc /path/to/agc --simulate 16 --out results/agc_compare.json
    python3 -I bench/agc_compare.py --agc /path/to/agc ref.fa sample1.fa sample2.fa ...

Measured for both tools: collection size on disk, build time, time to add one more sample, and
the time to extract 200 random 10-kb ranges (AGC: one process per range, and all 200 in one call);
the first range AGC returns is compared with the source to fix its coordinate convention; for
gl1-seq also proof sizes and verification time. The simulated collection is chr21 and haplotypes
carrying gnomAD variants drawn at their allele frequencies, independently (no linkage, B2), which
is harder for both tools than real haplotypes.
"""
import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# One thread, like gl1-seq's reference implementation (-t 1 is also AGC 3.2.5's default on the
# benchmark machine, so results/agc_compare.json is unchanged by spelling it out).
AGC_CREATE = "{agc} create -t 1 -o {out} {ref} {samples}"
AGC_APPEND = "{agc} append -t 1 -o {out} {inp} {sample}"
AGC_GETCTG = "{agc} getctg -t 1 {inp} {spec}"     # spec = contig@sample:from-to (1-based, inclusive)


def run(cmd):
    t = time.perf_counter()
    p = subprocess.run(cmd, shell=True, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError("command failed: %s\n%s" % (cmd, p.stderr.decode(errors="replace")[-2000:]))
    return time.perf_counter() - t, p.stdout


def write_fasta(path, name, codes):
    letters = "-ACMGRSVTWYHKDBN"
    with open(path, "w") as f:
        f.write(">%s\n" % name)
        s = "".join(letters[c] for c in codes)
        for i in range(0, len(s), 80):
            f.write(s[i:i + 80] + "\n")


def simulate(k, work):
    """chr21 and k haplotypes carrying gnomAD variants drawn at their allele frequencies (B2)."""
    import numpy as np
    from common import CHR21, GNOMAD21, read_one
    from b2_cohort import haplotype_edits, load_gnomad
    from gl1seq import DNA, normalize
    from gl1seq import delta as DL
    _, name, seq = read_one(CHR21)
    ref, _ = normalize(seq.upper(), DNA)
    pos, r, a, af, _ = load_gnomad(GNOMAD21, ref)
    rng = np.random.default_rng(21)
    paths = [os.path.join(work, "ref.fa")]
    write_fasta(paths[0], "chr21", ref)
    for i in range(k):
        eds = haplotype_edits(rng, pos, r, a, af, ref)
        p = os.path.join(work, "hap%02d.fa" % i)
        write_fasta(p, "chr21", DL.apply(ref, eds))
        paths.append(p)
    return paths


def gl1seq_side(paths, ranges, extra):
    from gl1seq import DNA, normalize
    from gl1seq import binary as BIN
    from gl1seq import proof as P
    from gl1seq.repo import Repo
    from common import read_one
    work = tempfile.mkdtemp()
    repo = Repo(os.path.join(work, "c.gsq"))
    t = time.perf_counter()
    ids = []
    for p in paths:
        _, name, seq = read_one(p)
        codes, mask = normalize(seq, DNA)
        ids.append(repo.add_codes(codes, DNA, mask)["id"])
    build_s = time.perf_counter() - t
    size = repo.object_bytes()
    t = time.perf_counter()
    _, _, seq = read_one(extra)
    codes, mask = normalize(seq, DNA)
    repo.add_codes(codes, DNA, mask)
    add_s = time.perf_counter() - t
    t = time.perf_counter()
    for k, s, e in ranges:
        repo.codes(ids[k], s, e)
    read_s = time.perf_counter() - t
    proofs, vt = [], 0.0
    for k, s, e in ranges[:50]:
        pr = repo.prove(ids[k], s, e)
        b = BIN.encode_proof(pr)
        t = time.perf_counter()
        P.verify(BIN.decode_proof(b))
        vt += time.perf_counter() - t
        proofs.append(len(b))
    repo.close()
    shutil.rmtree(work, ignore_errors=True)
    return {"object_bytes": size, "build_s": build_s, "add_one_s": add_s, "read_200_ranges_s": read_s,
            "proof_binary_bytes_mean": sum(proofs) / len(proofs), "verify_ms_mean": 1e3 * vt / len(proofs)}


def agc_side(agc, paths, ranges, extra, names):
    from common import read_one
    work = tempfile.mkdtemp()
    out = os.path.join(work, "c.agc")
    cmd = AGC_CREATE.format(agc=agc, out=out, ref=paths[0], samples=" ".join(paths[1:]))
    build_s, _ = run(cmd)
    size = os.path.getsize(out)
    out2 = os.path.join(work, "c2.agc")
    add_s, _ = run(AGC_APPEND.format(agc=agc, out=out2, inp=out, sample=extra))
    # coordinate convention: compare the first range with the source, as 0-based and as 1-based
    k, s, e = ranges[0]
    src = read_one(paths[k])[2].upper()
    _, got = run(AGC_GETCTG.format(agc=agc, inp=out, spec="%s@%s:%d-%d" % ("chr21", names[k], s, e - 1)))
    seq = b"".join(got.split(b"\n")[1:]).upper()
    base = 0 if seq == src[s:e] else 1
    _, got1 = run(AGC_GETCTG.format(agc=agc, inp=out, spec="%s@%s:%d-%d" % ("chr21", names[k], s + 1, e)))
    ok1 = b"".join(got1.split(b"\n")[1:]).upper() == src[s:e]
    if base == 1 and not ok1:
        raise RuntimeError("AGC range output matches the source in neither coordinate convention")
    t = time.perf_counter()
    for k, s, e in ranges:
        run(AGC_GETCTG.format(agc=agc, inp=out, spec="%s@%s:%d-%d" % ("chr21", names[k], s + base, e - 1 + base)))
    read_s = time.perf_counter() - t
    specs = " ".join("%s@%s:%d-%d" % ("chr21", names[k], s + base, e - 1 + base) for k, s, e in ranges)
    t = time.perf_counter()
    run(AGC_GETCTG.format(agc=agc, inp=out, spec=specs))
    batch_s = time.perf_counter() - t
    shutil.rmtree(work, ignore_errors=True)
    return {"archive_bytes": size, "build_s": build_s, "add_one_s": add_s, "read_200_ranges_s": read_s,
            "read_200_ranges_one_call_s": batch_s, "coordinates": "0-based inclusive" if base == 0 else "1-based inclusive",
            "commands": [AGC_CREATE.format(agc="agc", out="c.agc", ref=os.path.basename(paths[0]),
                                           samples=" ".join(os.path.basename(x) for x in paths[1:]))]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta", nargs="*")
    ap.add_argument("--agc", required=True, help="path to the agc binary you installed")
    ap.add_argument("--simulate", type=int, default=0, help="simulate this many chr21 haplotypes (needs GSQ_DATA)")
    ap.add_argument("--out", default=os.path.join(HERE, "results", "agc_compare.json"))
    a = ap.parse_args()
    work = tempfile.mkdtemp()
    paths = simulate(a.simulate + 1, work) if a.simulate else list(a.fasta)
    if len(paths) < 3:
        sys.exit("need a reference and at least two samples")
    extra = paths.pop()
    names = [os.path.splitext(os.path.basename(p))[0] for p in paths]
    from common import read_one
    n = len(read_one(paths[0])[2])
    rng = random.Random(7)
    ranges = []
    for _ in range(200):
        s = rng.randrange(0, n - 10000)
        ranges.append((rng.randrange(len(paths)), s, s + 10000))
    res = {"samples": len(paths), "length": n, "gl1seq": gl1seq_side(paths, ranges, extra)}
    try:
        res["agc"] = agc_side(a.agc, paths, ranges, extra, names)
    except Exception as e:
        res["agc_error"] = str(e)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
