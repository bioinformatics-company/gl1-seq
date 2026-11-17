"""B28: the rules for certificates that move coordinates, against an adversarial reference search.

An independent review of minimap2's source (3.3a4) found decisions that depend on the order of
candidates of equal score and that the 3.3a3 tie report (ht2) did not flag: a parent read from a
slot that in-place compaction had overwritten (hit.c mm_select_sub, pe.c mm_select_sub_multi), chain
ends of equal score left by an unstable sort in an order that depends on other loci (lchain.c
mg_chain_backtrack), pairing candidates with one sort key (pe.c mm_pair), pairing keys that overflow
from 2^30, and inversion MAPQ taken from coordinate-order neighbours. ht3 (bench/minimap2_ht)
flags each of them under any order of the tied candidates, so that the old mapping's report covers
the new mapping's. Rule "stationary" (the default since 3.3a4) needs no report: it moves a pair only
when none of its k-mers occurs in a piece copied to another position, so every candidate keeps its
coordinates, and every order minimap2 takes from them (THEORY Proposition 22).

This benchmark searches for counterexamples where they are likeliest. Each synthetic reference (seed
s) is built to make ties: an interspersed repeat family (300-bp element, 8% divergence), segmental
duplications (5-30 kb, 0.5-2% divergence), tandem arrays (units of 2-60 bp) and a satellite (171-bp
unit), on a random background. Each is changed by five certificates that move coordinates: "shift"
(1 kb of new sequence prepended: every coordinate moves, every hash tie is drawn again), "indels"
(200 of 1-50 bp), "move" (a block of a tenth of the sequence moved far away), "swap" (two distant
blocks exchanged) and "duplication" (a 20-kb block copied elsewhere). Read pairs are simulated with
wgsim from the old reference with two libraries (insert 300 +- 50, and 180 +- 30, whose 125-bp mates
overlap). Both references are mapped with minimap2 ht3; for every pair the k-mer test allows, its
old records moved into the new coordinates are compared with its records from the new mapping (ht
tags removed), under each rule: none (every allowed pair), unique (by its records), tie-free as ht2
would have reported (bits 1-32), tie-free with ht3, stationary, and stationary or tie-free (what
--moving-rule tie-free moves). A rule is refuted by one differing pair; for "none", whether every
differing pair carried a reported tie (ht3, ht2) or a moved k-mer.

Inputs: B28_MM2_HT (minimap2 built with bench/minimap2_ht/minimap2-2.28-gsq-ht3.patch) and B20_TOOLS
(bin/wgsim). Scale: B28_SEEDS (default 3), B28_LEN (1,500,000 bases of background; the inserted
repeats bring each reference to 1.9-2.1 Mb), B28_PAIRS (60,000 + half as many short-insert pairs per
reference). A short campaign runs here; bench/home runs a long one.
Run: python3 -I b28_adversarial.py            (the campaign; results/b28_adversarial.json)
     python3 -I b28_adversarial.py identity   (stock minimap2 against the ht3 build, tags removed, on
                                                these references and B20's pairs; results/b28_identity.json)
"""
import json
import os
import random
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import save  # noqa: E402

from gl1seq import DNA, build  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402

TOOLS = os.environ.get("B20_TOOLS", "")
MM2_HT = os.environ.get("B28_MM2_HT", "")
WORK = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b28")
OUT = os.environ.get("B28_OUT", "b28_adversarial")
SEEDS = int(os.environ.get("B28_SEEDS", "3"))
LEN = int(os.environ.get("B28_LEN", "1500000"))
PAIRS = int(os.environ.get("B28_PAIRS", "60000"))
THREADS = os.environ.get("B28_THREADS", "2")
OPTS = ["-ax", "sr", "-t", THREADS, "--secondary=no"]
HT = re.compile(rb"\tht:i:(\d+)")
CODE = {"A": 1, "C": 2, "G": 4, "T": 8}
RULES = ("none", "unique", "tie-free (ht2 bits)", "tie-free (ht3)", "stationary", "stationary or tie-free (ht3)")
CERTS = ("shift", "indels", "move", "swap", "duplication")


def J(*p):
    return os.path.join(WORK, *p)


def mutate(rng, s, rate):
    b = list(s)
    for i in range(len(b)):
        if rng.random() < rate:
            b[i] = rng.choice("ACGT".replace(b[i], ""))
    return "".join(b)


def synthetic_reference(seed, n):
    """A sequence of about n bases built to make equal-score candidates."""
    rng = random.Random(seed)
    seq = [rng.choices("ACGT", weights=(0.295, 0.205, 0.205, 0.295))[0] for _ in range(n)]
    s = "".join(seq)
    pieces, info = [], {"elements": 0, "duplications": 0, "tandem_arrays": 0}
    element = "".join(rng.choice("ACGT") for _ in range(300))
    sat = "".join(rng.choice("ACGT") for _ in range(171))
    inserts = []
    for _ in range(max(1, n // 5000)):                    # interspersed family, 8% divergence
        inserts.append((rng.randrange(n), mutate(rng, element, 0.08)))
        info["elements"] += 1
    for _ in range(max(1, n // 150000)):                  # segmental duplications
        a = rng.randrange(n - 30000)
        seg = s[a:a + rng.randrange(5000, 30000)]
        inserts.append((rng.randrange(n), mutate(rng, seg, rng.uniform(0.005, 0.02))))
        info["duplications"] += 1
    for _ in range(max(1, n // 40000)):                   # tandem arrays
        unit = "".join(rng.choice("ACGT") for _ in range(rng.randrange(2, 61)))
        inserts.append((rng.randrange(n), mutate(rng, unit * rng.randrange(20, 300), rng.uniform(0.01, 0.03))))
        info["tandem_arrays"] += 1
    inserts.append((rng.randrange(n), mutate(rng, sat * 200, 0.01)))
    out, pos = [], 0
    for p, ins in sorted(inserts):
        out.append(s[pos:p])
        out.append(ins)
        pos = p
    out.append(s[pos:])
    text = "".join(out)
    info["length"] = len(text)
    return bytes(CODE[c] for c in text), info


def pieces_for(kind, T, n, rng):
    """Splice pieces for one certificate that moves coordinates."""
    lit = lambda m: S.Lit(bytes(rng.choice((1, 2, 4, 8)) for _ in range(m)))   # noqa: E731
    if kind == "shift":
        return [lit(1000), S.Ref(T, 0, n)]
    if kind == "indels":
        cuts = sorted(rng.sample(range(5000, n - 5000), 200))
        out, pos = [], 0
        for c in cuts:
            if c <= pos:
                continue
            out.append(S.Ref(T, pos, c))
            m = rng.randrange(1, 51)
            if rng.random() < 0.5:
                out.append(lit(m))
                pos = c
            else:
                pos = c + m
        out.append(S.Ref(T, pos, n))
        return out
    if kind == "move":
        L = n // 10
        a = rng.randrange(n // 2, n - L - 1)
        b = rng.randrange(1000, n // 4)
        return [S.Ref(T, 0, b), S.Ref(T, a, a + L), S.Ref(T, b, a), S.Ref(T, a + L, n)]
    if kind == "swap":
        L1, L2 = rng.randrange(50000, 150000), rng.randrange(50000, 150000)
        a = rng.randrange(10000, n // 3)
        b = rng.randrange(2 * n // 3, n - L2 - 10000)
        return [S.Ref(T, 0, a), S.Ref(T, b, b + L2), S.Ref(T, a + L1, b), S.Ref(T, a, a + L1), S.Ref(T, b + L2, n)]
    if kind == "duplication":
        a = rng.randrange(10000, n - 30000)
        b = rng.randrange(10000, n - 10000)
        return [S.Ref(T, 0, b), S.Ref(T, a, a + 20000), S.Ref(T, b, n)]
    raise ValueError(kind)


def certify(codes, tree, pieces):
    T = S.Tree.of(tree)
    store = dict(tree.objects)
    r = S.splice(store.get, pieces, DNA)
    cert = CE.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
    ch = RU.Change.of(BIN.decode(BIN.encode_certificate_compact(cert)))
    _, new = CE.materialize(cert, [codes])
    assert build(new, DNA).id == r.tree.id == ch.output_id
    return ch, new


def write_fa(path, codes):
    t = render(codes, DNA)
    with open(path, "w") as f:
        f.write(">syn\n")
        for i in range(0, len(t), 80):
            f.write(t[i:i + 80] + "\n")


def run(args, out=None):
    with open(out, "w") if out else open(os.devnull, "w") as f:
        subprocess.run(args, check=True, stdout=f, stderr=subprocess.DEVNULL)


def groups(sam):
    name, lines = None, []
    with open(sam, "rb") as f:
        for line in f:
            if line[:1] == b"@":
                continue
            q = line[:line.index(b"\t")]
            if q != name:
                if name is not None:
                    yield name, lines
                name, lines = q, []
            lines.append(line)
    if name is not None:
        yield name, lines


def fastq(path):
    """(names, sequences) of a FASTQ file."""
    names, seqs = [], []
    with open(path, "rb") as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip()
            f.readline()
            f.readline()
            nm = h[1:].split()[0]
            names.append(nm[:-2] if nm.endswith((b"/1", b"/2")) else nm)
            seqs.append(s)
    return names, seqs


def evaluate(asm, old_codes, new_codes, r1, r2, old_sam, new_sam):
    names, s1 = fastq(r1)
    _, s2 = fastq(r2)
    block, st = PL.block_set(asm, None, None, 21, 2000)
    bs = RU.BlockSet(block)
    allowed = RU.reads_reusable(s1, 21, bs) & RU.reads_reusable(s2, 21, bs)
    moved, mst = PL.moved_block(asm, None, 21)
    mb = PL._moved_set((moved, mst))
    stationary = RU.reads_reusable(s1, 21, mb) & RU.reads_reusable(s2, 21, mb)
    mask = PL.tie_mask(asm)
    notu = PL.ambiguity(old_sam)
    tr = PL.Translator(asm)
    allow = dict(zip(names, allowed.tolist()))
    stat = dict(zip(names, stationary.tolist()))
    tally = {r: {"pairs_moved": 0, "differing": 0, "examples": []} for r in RULES}
    c = {"pairs": 0, "allowed": 0, "translation_refused": 0, "differing_allowed": 0,
         "differing_with_ht3_tie": 0, "differing_with_ht2_tie": 0, "differing_not_stationary": 0,
         "ht3_bits_of_differing": {}, "ht3_bits_of_allowed": {}}
    for (n1, l1), (n2, l2) in zip(groups(old_sam), groups(new_sam)):
        assert n1 == n2, (n1, n2)
        nm = n1[:-2] if n1.endswith((b"/1", b"/2")) else n1
        c["pairs"] += 1
        if not allow[nm]:
            continue
        c["allowed"] += 1
        ht = 0
        for x in l1:
            m = HT.search(x)
            if m:
                ht |= int(m.group(1))
        for b in PL.TIE_BITS:
            if ht & b:
                c["ht3_bits_of_allowed"][PL.TIE_BITS[b]] = c["ht3_bits_of_allowed"].get(PL.TIE_BITS[b], 0) + 1
        try:
            moved_recs = [HT.sub(b"", PL.translate_sam_record(x, tr)) for x in l1]
        except RU.ReuseError:
            c["translation_refused"] += 1
            continue
        same = moved_recs == [HT.sub(b"", x) for x in l2]
        t3 = not (ht & mask)
        t2 = not (ht & mask & 63)
        ok = {"none": True, "unique": nm not in notu, "tie-free (ht2 bits)": t2, "tie-free (ht3)": t3,
              "stationary": stat[nm], "stationary or tie-free (ht3)": stat[nm] or t3}
        if not same:
            c["differing_allowed"] += 1
            c["differing_with_ht3_tie"] += not t3
            c["differing_with_ht2_tie"] += not t2
            c["differing_not_stationary"] += not stat[nm]
            for b in PL.TIE_BITS:
                if ht & b:
                    c["ht3_bits_of_differing"][PL.TIE_BITS[b]] = c["ht3_bits_of_differing"].get(PL.TIE_BITS[b], 0) + 1
        for r, v in ok.items():
            if v:
                q = tally[r]
                q["pairs_moved"] += 1
                if not same:
                    q["differing"] += 1
                    if len(q["examples"]) < 2:
                        q["examples"].append({"name": nm.decode(), "ht": ht, "stationary": stat[nm],
                                              "old": [x.decode() for x in l1], "new": [x.decode() for x in l2]})
    c["block_set"] = st.get("set", 0)
    c["moved_block"] = mst
    c["tie_mask"] = mask
    c["rules"] = tally
    return c


def main():
    if not MM2_HT or not TOOLS:
        raise SystemExit("set B28_MM2_HT (minimap2 with the ht3 tie report) and B20_TOOLS (bin/wgsim)")
    v = subprocess.run([MM2_HT, "--version"], capture_output=True, text=True).stdout.strip()
    if v != PL.TIE_REPORT_VERSION:
        raise SystemExit("B28_MM2_HT is minimap2 %s, not %s" % (v, PL.TIE_REPORT_VERSION))
    os.makedirs(WORK, exist_ok=True)
    t_all = time.perf_counter()
    res = {"aligner": v, "seeds": SEEDS, "length": LEN, "pairs_per_library": [PAIRS, PAIRS // 2], "cases": []}
    wgsim = os.path.join(TOOLS, "bin", "wgsim")
    totals = {r: {"pairs_moved": 0, "differing": 0} for r in RULES}
    for seed in range(1, SEEDS + 1):
        codes, info = synthetic_reference(28000 + seed, LEN)
        tree = build(codes, DNA)
        write_fa(J("old.fa"), codes)
        r1, r2 = J("r_1.fq"), J("r_2.fq")
        with open(r1, "w") as f1, open(r2, "w") as f2:
            for lib, (n, d, sd) in enumerate(((PAIRS, 300, 50), (PAIRS // 2, 180, 30))):
                run([wgsim, "-S", str(seed * 10 + lib), "-N", str(n), "-1", "125", "-2", "125", "-d", str(d), "-s", str(sd),
                     "-e", "0.004", "-r", "0.001", J("old.fa"), J("l_1.fq"), J("l_2.fq")])
                for src, dst in ((J("l_1.fq"), f1), (J("l_2.fq"), f2)):
                    with open(src) as f:
                        for k, line in enumerate(f):
                            dst.write(line.replace("@syn_", "@L%d_syn_" % lib, 1) if k % 4 == 0 else line)
        run([MM2_HT] + OPTS + [J("old.fa"), r1, r2], J("old.sam"))
        rng = random.Random(seed)
        T = S.Tree.of(tree)
        for kind in CERTS:
            t0 = time.perf_counter()
            ch, new = certify(codes, tree, pieces_for(kind, T, len(codes), rng))
            asm = PL.AssemblyChange(["syn"], {"syn": ch}, {"syn": len(codes)}, {"syn": codes}, {"syn": new})
            write_fa(J("new.fa"), new)
            run([MM2_HT] + OPTS + [J("new.fa"), r1, r2], J("new.sam"))
            c = evaluate(asm, codes, new, r1, r2, J("old.sam"), J("new.sam"))
            c.update({"seed": seed, "certificate": kind, "reference": info, "order_preserving": asm.order_preserving(),
                      "stationary_fraction": asm.stationary_fraction(), "seconds": time.perf_counter() - t0})
            for r in RULES:
                totals[r]["pairs_moved"] += c["rules"][r]["pairs_moved"]
                totals[r]["differing"] += c["rules"][r]["differing"]
            res["cases"].append(c)
            print(seed, kind, json.dumps({r: (c["rules"][r]["pairs_moved"], c["rules"][r]["differing"]) for r in RULES}),
                  "differing allowed %d, with ht3 tie %d, with ht2 tie %d, not stationary %d" % (
                      c["differing_allowed"], c["differing_with_ht3_tie"], c["differing_with_ht2_tie"],
                      c["differing_not_stationary"]), flush=True)
    res["totals"] = totals
    res["refuted"] = {r: totals[r]["differing"] > 0 for r in RULES}
    # every pair whose moved records differ had a moved k-mer and a reported tie (ht3): neither the
    # stationary test nor the tie report let it through
    res["every_differing_pair_flagged_by_ht3_and_moved"] = all(
        x["rules"]["stationary or tie-free (ht3)"]["differing"] == 0 for x in res["cases"])
    res["seconds"] = time.perf_counter() - t_all
    save(OUT, res)
    print(json.dumps({"totals": totals, "refuted": res["refuted"], "seconds": res["seconds"]}), flush=True)


def identity(stock, patched):
    """Byte identity of stock minimap2's SAM and the ht3 build's once ht tags and @PG lines are
    removed (B27's A1 check), with the number of records and of mapped records without the tag."""
    out = {"identical_without_ht": True, "records": 0, "mapped_records_without_tag": 0}
    with open(stock, "rb") as fa, open(patched, "rb") as fb:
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


def identity_main():
    """A1 for ht3 (sixth review): stock minimap2 2.28 and the ht3 build on B28's tie-rich references
    (seeds 1-3, the old reference and its five moved versions, both libraries) and on B20's chr21
    pairs (the first B28_ID_PAIRS, default 500,000; GRCh38 chr21 and its five-mask correction)."""
    stock = os.path.join(TOOLS, "bin", "minimap2")
    if not MM2_HT or not TOOLS:
        raise SystemExit("set B28_MM2_HT (the ht3 build) and B20_TOOLS (bin/minimap2, bin/wgsim)")
    vs = [subprocess.run([x, "--version"], capture_output=True, text=True).stdout.strip() for x in (stock, MM2_HT)]
    if vs[1] != PL.TIE_REPORT_VERSION or not vs[1].startswith(vs[0] + "-gsq"):
        raise SystemExit("need stock minimap2 and its ht3 build, got %s and %s" % tuple(vs))
    os.makedirs(WORK, exist_ok=True)
    wgsim = os.path.join(TOOLS, "bin", "wgsim")
    res = {"stock": vs[0], "patched": vs[1], "comparisons": []}

    def compare(label, fa, r1, r2):
        a, b = J("id_stock.sam"), J("id_ht3.sam")
        run([stock] + OPTS + [fa, r1, r2], a)
        run([MM2_HT] + OPTS + [fa, r1, r2], b)
        c = dict(identity(a, b), case=label)
        res["comparisons"].append(c)
        print(json.dumps(c), flush=True)
        for x in (a, b):
            os.remove(x)
    for seed in range(1, SEEDS + 1):
        codes, info = synthetic_reference(28000 + seed, LEN)
        write_fa(J("id_old.fa"), codes)
        r1, r2 = J("id_r_1.fq"), J("id_r_2.fq")
        with open(r1, "w") as f1, open(r2, "w") as f2:
            for lib, (n, d, sd) in enumerate(((PAIRS, 300, 50), (PAIRS // 2, 180, 30))):
                run([wgsim, "-S", str(seed * 10 + lib), "-N", str(n), "-1", "125", "-2", "125", "-d", str(d), "-s", str(sd),
                     "-e", "0.004", "-r", "0.001", J("id_old.fa"), J("id_l_1.fq"), J("id_l_2.fq")])
                for src, dst in ((J("id_l_1.fq"), f1), (J("id_l_2.fq"), f2)):
                    with open(src) as f:
                        for k, line in enumerate(f):
                            dst.write(line.replace("@syn_", "@L%d_syn_" % lib, 1) if k % 4 == 0 else line)
        compare("seed %d old" % seed, J("id_old.fa"), r1, r2)
        T, rng = S.Tree.of(build(codes, DNA)), random.Random(seed)
        for kind in CERTS:
            new = b"".join(codes[p.start:p.end] if isinstance(p, S.Ref) else p.codes
                           for p in pieces_for(kind, T, len(codes), rng))
            write_fa(J("id_new.fa"), new)
            compare("seed %d %s" % (seed, kind), J("id_new.fa"), r1, r2)
    w20 = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b20")
    n = int(os.environ.get("B28_ID_PAIRS", "500000"))
    r1, r2 = J("id_b20_1.fq"), J("id_b20_2.fq")
    for src, dst in ((os.path.join(w20, "reads_1.fq"), r1), (os.path.join(w20, "reads_2.fq"), r2)):
        with open(src) as f, open(dst, "w") as o:
            for _ in range(4 * n):
                o.write(f.readline())
    for fa in ("R.fa", "R2.fa"):
        compare("B20 chr21 %s, %d pairs" % (fa, n), os.path.join(w20, fa), r1, r2)
    res["comparisons_identical"] = sum(c["identical_without_ht"] for c in res["comparisons"])
    res["records"] = sum(c["records"] for c in res["comparisons"])
    res["all_identical"] = res["comparisons_identical"] == len(res["comparisons"])
    res["mapped_records_without_tag"] = sum(c["mapped_records_without_tag"] for c in res["comparisons"])
    save("b28_identity", res)
    print(json.dumps({k: v for k, v in res.items() if k != "comparisons"}), flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["identity"]:
        identity_main()
        sys.exit(0)
    main()
