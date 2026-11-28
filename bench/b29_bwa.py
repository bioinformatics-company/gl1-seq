"""B29: the reuse contract on a second, substantially different aligner (BWA-MEM).

THEORY 14.9 writes certified reuse of a program P as a contract C(P, R, R', x, delta) => P(R', x) =
T_delta(P(R, x)): conditions on the change, the input and the execution under which the old output,
moved by the certificate's coordinate map, is the new output, each condition settled one of four
ways (certified by gsq, reported by the program, assumed, audited). minimap2's contract was derived
in B20-B28. This benchmark derives bwa mem's (0.7.19; Li 2013) from its source and tests it:

  seeds   bwa mem seeds with super-maximal exact matches of at least -k 19 bases, re-seeds long
          ones (-r), drops seeds with more than -c 500 occurrences and extends within a band; a
          pair none of whose 19-mers is touched, or lies within W of a change, has the same seeds,
          counts and nearby reference: gsq's block set with k = 19 (certified)
  reads   bwa mem estimates the insert-size distribution from each batch of reads (mem_pestat),
          which then decides pairing, mate rescue and MAPQ: reads are independent only when the
          distribution is fixed with -I (checked from the @PG command line)
  order   bwa mem breaks ties among alignments and pairs of equal score with a hash of the read's
          ordinal in the input (bwamem.c mem_mark_primary_se: hash_64(id + i); bwamem_pair.c
          mem_pair: hash_64(y ^ id << 8)), so re-mapping a subset re-draws them; the name-keyed
          build (bench/bwa_nk, 0.7.19-r1273-gsq-nk1) keys them on the read name (reported by the
          aligner's version); minimap2 keys its own on the name already
  coords  the certificate here keeps coordinates (B20's five masked windows of chr21); bwa's
          dedup and pairing sort candidates by position, so a certificate that moves coordinates
          would add the stationary rule's condition, as for minimap2

  index   bwa index replaces every ambiguous base (N and other IUPAC codes) with the next value of
          lrand48() & 3 after srand48(11), in reference order (bntseq.c): bwa aligns to those bases,
          and a change that adds or removes ambiguous bases re-draws every later one, so bwa's
          reference changes where the certified sequences do not (found by this benchmark; gsq
          reproduces bwa's index, pipeline.bwa_effective, and blocks reads within W of every
          ambiguous base whose replacement changed: certified)

Part A (no change of reference): every pair mapped together, then a keyed 10% subset mapped alone,
compared record for record, with stock bwa and the name-keyed build, each with the insert-size
distribution estimated (default) and fixed (-I 400,50: B20's simulation). Part B (the certified
update): pairs whose 19-mers allow reuse keep their old records, the others come from re-mapping
them alone, against mapping every pair to the new reference, per arm, with the block set of gsq's
k-mer rule on the certified sequences and with bwa's reference model added.

Inputs: B20's work files (R.fa, R2_certified.fa, correction.gsq, reads_*.fq; first B29_PAIRS pairs,
default 100,000), B20_TOOLS (bin/bwa, stock 0.7.19) and B29_BWA_NK (the name-keyed build).
Run: python3 -I b29_bwa.py
     python3 -I b29_bwa.py pac   (pipeline.bwa_effective against bwa index's .pac files, base for base)
"""
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import save  # noqa: E402

from gl1seq import binary as BIN  # noqa: E402
from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq.fasta import read_fasta  # noqa: E402
from gl1seq.alphabet import normalize, DNA  # noqa: E402

TOOLS = os.environ.get("B20_TOOLS", "")
BWA_NK = os.environ.get("B29_BWA_NK", "")
W20 = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b20")
WORK = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b29")
PAIRS = int(os.environ.get("B29_PAIRS", "100000"))
THREADS = os.environ.get("B29_THREADS", "2")
KEY, FRACTION = b"gl1seq-b29-subset", 0.10
INSERT = "400,50"


def J(*p):
    return os.path.join(WORK, *p)


def run(args, out=None):
    t0 = time.perf_counter()
    with open(out, "w") if out else open(os.devnull, "w") as f:
        subprocess.run(args, check=True, stdout=f, stderr=subprocess.DEVNULL)
    return time.perf_counter() - t0


def head_pairs(src1, src2, dst1, dst2, n):
    with open(src1) as a, open(src2) as b, open(dst1, "w") as o1, open(dst2, "w") as o2:
        for _ in range(4 * n):
            o1.write(a.readline())
            o2.write(b.readline())


def subset(src1, src2, dst1, dst2):
    names = set()
    with open(src1, "rb") as a, open(src2, "rb") as b, open(dst1, "wb") as o1, open(dst2, "wb") as o2:
        while True:
            r1 = [a.readline() for _ in range(4)]
            r2 = [b.readline() for _ in range(4)]
            if not r1[0]:
                break
            nm = PL.fastq_name(b"".join(r1))
            if PL.audit_pick(KEY, nm, FRACTION):
                o1.writelines(r1)
                o2.writelines(r2)
                names.add(nm)
    return names


def groups(sam):
    """read name -> its records (bytes, in file order), without @ lines."""
    out = {}
    with open(sam, "rb") as f:
        for line in f:
            if line[:1] == b"@":
                continue
            nm = line[:line.index(b"\t")]
            out.setdefault(nm[:-2] if nm.endswith((b"/1", b"/2")) else nm, []).append(line)
    return out


def bwa(exe, idx, r1, r2, out, insert):
    args = [exe, "mem", "-t", THREADS, "-K", "10000000"] + (["-I", INSERT] if insert else []) + [idx, r1, r2]
    return run(args, out)


def compare(a, b, names=None):
    keys = names if names is not None else a.keys()
    differ = [nm for nm in keys if a.get(nm) != b.get(nm)]
    return len(differ), [{"name": nm.decode(), "full": [x.decode() for x in a.get(nm, [])][:2],
                          "other": [x.decode() for x in b.get(nm, [])][:2]} for nm in differ[:2]]


def main():
    if not TOOLS or not BWA_NK:
        raise SystemExit("set B20_TOOLS (bin/bwa) and B29_BWA_NK (bwa built with bench/bwa_nk)")
    os.makedirs(WORK, exist_ok=True)
    stock = os.path.join(TOOLS, "bin", "bwa")
    t_all = time.perf_counter()
    res = {"pairs": PAIRS, "subset_fraction": FRACTION, "insert": INSERT, "threads": THREADS,
           "versions": {}, "index_s": {}}
    for name, exe in (("stock", stock), ("name-keyed", BWA_NK)):
        p = subprocess.run([exe], capture_output=True, text=True)
        res["versions"][name] = [x.split(": ", 1)[1] for x in p.stderr.splitlines() if x.startswith("Version")][0]
    old_fa, new_fa = os.path.join(W20, "R.fa"), os.path.join(W20, "R2_certified.fa")
    for tag, fa in (("R", old_fa), ("R2c", new_fa)):
        if not os.path.exists(J(tag + ".bwt")):
            res["index_s"][tag] = run([stock, "index", "-p", J(tag), fa])
    head_pairs(os.path.join(W20, "reads_1.fq"), os.path.join(W20, "reads_2.fq"), J("r_1.fq"), J("r_2.fq"), PAIRS)
    sub = subset(J("r_1.fq"), J("r_2.fq"), J("s_1.fq"), J("s_2.fq"))
    res["subset_pairs"] = len(sub)
    arms = [("stock", stock, False), ("stock", stock, True), ("name-keyed", BWA_NK, False), ("name-keyed", BWA_NK, True)]
    full_old = {}
    res["A_subset_alone_vs_together"] = {}
    for name, exe, ins in arms:
        label = "%s, insert %s" % (name, "fixed (-I)" if ins else "estimated")
        t1 = bwa(exe, J("R"), J("r_1.fq"), J("r_2.fq"), J("full.sam"), ins)
        t2 = bwa(exe, J("R"), J("s_1.fq"), J("s_2.fq"), J("sub.sam"), ins)
        gf, gs = groups(J("full.sam")), groups(J("sub.sam"))
        n, ex = compare(gf, gs, sub)
        res["A_subset_alone_vs_together"][label] = {"subset_pairs_differing": n, "examples": ex,
                                                    "map_all_s": t1, "map_subset_s": t2}
        full_old[label] = gf
        print("A", label, n, flush=True)
    # part B: the certified update
    with open(os.path.join(W20, "correction.gsq"), "rb") as f:
        cert = BIN.decode(f.read())
    ch = RU.Change.of(cert)
    old_codes = [normalize(raw, DNA)[0] for _, raw in read_fasta(old_fa)][0]
    new_codes = [normalize(raw, DNA)[0] for _, raw in read_fasta(new_fa)][0]
    asm = PL.AssemblyChange(["chr21"], {"chr21": ch}, {"chr21": ch.n}, {"chr21": old_codes}, {"chr21": new_codes})
    base_block = PL.block_set(asm, None, None, 19, 2000)
    extra = PL.bwa_block_extra(asm, 19, 2000)
    changed_amb = PL.bwa_changed_ambiguity(asm)
    rules = {"k-mer rule on the certified sequences": base_block,
             "with bwa's reference model": (RU.unique_inplace([base_block[0].copy(), extra]), dict(base_block[1]))}
    res["B_reuse"] = {"k": 19, "window": 2000, "coordinate_preserving": asm.coordinate_preserving(),
                      "ambiguous_bases_whose_bwa_replacement_changed": sum(len(v) for v in changed_amb.values()),
                      "extra_blocked_kmers": int(extra.size), "rules": {}}
    full_new = {}
    for name, exe, ins in arms:
        label = "%s, insert %s" % (name, "fixed (-I)" if ins else "estimated")
        bwa(exe, J("R2c"), J("r_1.fq"), J("r_2.fq"), J("full2.sam"), ins)
        full_new[label] = groups(J("full2.sam"))
    for rule, block in rules.items():
        st = PL.reads_to_remap(asm, None, None, J("r_1.fq"), J("r_2.fq"), J("x_1.fq"), J("x_2.fq"), 19, 2000,
                               names=True, block=block)
        remap = set()
        with open(J("x_1.fq"), "rb") as f:
            for k, line in enumerate(f):
                if k % 4 == 0:
                    nm = line[1:].split()[0]
                    remap.add(nm[:-2] if nm.endswith((b"/1", b"/2")) else nm)
        q = res["B_reuse"]["rules"][rule] = {"pairs_reused": st["reused"], "pairs_remapped": st["to_remap"], "arms": {}}
        for name, exe, ins in arms:
            label = "%s, insert %s" % (name, "fixed (-I)" if ins else "estimated")
            bwa(exe, J("R2c"), J("x_1.fq"), J("x_2.fq"), J("sub2.sam"), ins)
            gf, gs, go = full_new[label], groups(J("sub2.sam")), full_old[label]
            reused = [nm for nm in gf if nm not in remap]
            n_reused, ex_r = compare(gf, go, reused)      # old records (coordinates kept) against full re-mapping
            n_remap, ex_m = compare(gf, gs, remap)        # the re-mapped subset against full re-mapping
            q["arms"][label] = {"reused_pairs_differing": n_reused, "remapped_pairs_differing": n_remap,
                                "merged_equals_full": n_reused == 0 and n_remap == 0,
                                "examples_reused": ex_r, "examples_remapped": ex_m}
            print("B", rule, "|", label, n_reused, n_remap, flush=True)
    for x in ("full.sam", "sub.sam", "full2.sam", "sub2.sam", "x_1.fq", "x_2.fq"):
        if os.path.exists(J(x)):
            os.remove(J(x))
    res["seconds"] = time.perf_counter() - t_all
    save("b29_bwa", res)
    print(json.dumps({k: v for k, v in res.items() if k not in ("A_subset_alone_vs_together", "B_reuse")}), flush=True)


def pac_bases(prefix):
    """The forward strand bwa index stored (PREFIX.pac: 2-bit codes, four per byte, first base in the
    high bits; length from PREFIX.ann), as gl1seq codes."""
    import numpy as np
    with open(prefix + ".ann") as f:
        n = int(f.readline().split()[0])
    raw = np.fromfile(prefix + ".pac", np.uint8)
    two = np.empty(raw.size * 4, np.uint8)
    for i, shift in enumerate((6, 4, 2, 0)):
        two[i::4] = (raw >> shift) & 3
    return PL._NT4_CODE[two[:n]].tobytes()


def pac_check():
    """gsq's model of bwa's reference (pipeline.bwa_effective) against the .pac files bwa index
    wrote for B20's two references (the files part B indexes), base for base."""
    out = {}
    for tag, fa in (("R", os.path.join(W20, "R.fa")), ("R2c", os.path.join(W20, "R2_certified.fa"))):
        seqs = [normalize(s, DNA)[0] for _, s in read_fasta(fa)]
        model = b"".join(PL.bwa_effective(seqs))
        stored = pac_bases(J(tag))
        diff = sum(1 for a, b in zip(model, stored) if a != b) if model != stored else 0
        out[tag] = {"bases": len(stored), "equal": model == stored, "differing_bases": diff,
                    "ambiguous_bases": sum(len(x) - sum(x.count(c) for c in b"\x01\x02\x04\x08") for x in seqs)}
        print(tag, json.dumps(out[tag]), flush=True)
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "b29_bwa.json")
    with open(path) as f:
        res = json.load(f)
    res["bwa_effective_equals_pac"] = out
    save("b29_bwa", res)


if __name__ == "__main__":
    if sys.argv[1:] == ["pac"]:
        pac_check()
        sys.exit(0)
    main()
