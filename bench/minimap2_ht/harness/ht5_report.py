"""gsq-ht5's tie positions on hand-made pairs (gl1-seq 5.1, engine/DESIGN.md §2.8).

A random reference holds a locus whose read pair overlaps (the mates share minimizers, so each shared
minimizer's occurrence gets two anchors at one position) and, 30 kb later, one more copy of a k-mer
the overlap holds, alone (random flanks: no other anchor of the pair within chaining distance). The
k-mer is chosen with a hash so small that minimap2 stores it as a minimizer wherever it occurs.
ht5's report must place the first pass's last tie at the locus, not at the later lone copy; a pair
whose mates do not overlap has no tie (bit 32 clear, no position); the same on the reverse strand.

    python3 run.py MINIMAP2_HT5 [--json OUT]       (run_harnesses.py calls it on an ht5 build)
Exit status 0 when every case holds."""
import json
import os
import random
import subprocess
import sys
import tempfile

K = 21
MASK = (1 << (2 * K)) - 1
NT = {"A": 0, "C": 1, "G": 2, "T": 3}


def hash64(key):
    key = (~key + (key << 21)) & MASK
    key = key ^ (key >> 24)
    key = ((key + (key << 3)) + (key << 8)) & MASK
    key = key ^ (key >> 14)
    key = ((key + (key << 2)) + (key << 4)) & MASK
    key = key ^ (key >> 28)
    key = (key + (key << 31)) & MASK
    return key


def canon_hash(s):
    f = r = 0
    for c in s:
        f = (f << 2 | NT[c]) & MASK
    for c in reversed(s):
        r = (r << 2 | (3 - NT[c])) & MASK
    return hash64(min(f, r))


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def small_kmer(rng):
    best = None
    for _ in range(200000):
        s = "".join(rng.choice("ACGT") for _ in range(K))
        h = canon_hash(s)
        if best is None or h < best[0]:
            best = (h, s)
    return best[1]


def hf_of(sam_text):
    for line in sam_text.splitlines():
        if line.startswith("@"):
            continue
        for f in line.split("\t")[11:]:
            if f.startswith("hf:B:I,"):
                v = [int(x) for x in f[7:].split(",")]
                n = v[1] & 0xffff
                ties = v[2 + 3 * n:]
                return {"bits": v[0], "flags": v[1], "ht5": bool(v[1] >> 18 & 1),
                        "tie1": None if not ties or ties[0] == 0xffffffff else (ties[0], ties[1]),
                        "tie2": None if len(ties) < 4 or ties[2] == 0xffffffff else (ties[2], ties[3])}
    return None


def main():
    exe = sys.argv[1]
    out_json = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
    rng = random.Random(51)
    ref = [rng.choice("ACGT") for _ in range(120000)]
    kmer = small_kmer(rng)
    L, M = 40000, 70000
    # the overlap of the pair is [L + 100, L + 150): the small k-mer ends at L + 130
    ref[L + 110:L + 131] = list(kmer)
    ref[M:M + K] = list(kmer)                     # the lone copy, ending at M + 20
    ref = "".join(ref)
    res, ok = {}, True
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "ref.fa")
        with open(fa, "w") as f:
            f.write(">a\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")

        def run(name, r1, r2):
            p1, p2 = os.path.join(d, name + "_1.fq"), os.path.join(d, name + "_2.fq")
            for p, s in ((p1, r1), (p2, r2)):
                with open(p, "w") as f:
                    f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))
            sam = subprocess.run([exe, "-ax", "sr", "--secondary=no", fa, p1, p2], capture_output=True, text=True, check=True).stdout
            return hf_of(sam)

        # 1. mates overlapping by 50 (insert 250) on the forward strand
        h = run("overlap", ref[L:L + 150], revcomp(ref[L + 100:L + 250]))
        c1 = bool(h and h["ht5"] and h["bits"] & 32 and h["tie1"] and h["tie1"][0] == 0 and L <= h["tie1"][1] < L + 250 and not h["tie2"])
        res["overlap_forward"] = {"hf": h, "ok": c1, "want": "a tie at the locus (%d..%d), not at the lone copy (%d)" % (L, L + 250, M + K - 1)}
        # 2. no overlap (insert 400): no two anchors at one position
        h = run("apart", ref[L:L + 150], revcomp(ref[L + 250:L + 400]))
        c2 = bool(h and h["ht5"] and not h["bits"] & 32 and h["tie1"] is None and h["tie2"] is None)
        res["no_overlap"] = {"hf": h, "ok": c2, "want": "no tie"}
        # 3. the same overlapping pair read from the reverse strand
        h = run("reverse", ref[L + 100:L + 250], revcomp(ref[L:L + 150]))
        c3 = bool(h and h["ht5"] and h["bits"] & 32 and h["tie1"] and L <= h["tie1"][1] < L + 250)
        res["overlap_reverse"] = {"hf": h, "ok": c3, "want": "a tie at the locus"}
        ok = c1 and c2 and c3
    res["all_ok"] = ok
    print(json.dumps(res, indent=1))
    if out_json:
        with open(out_json, "w") as f:
            json.dump(res, f, indent=1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
