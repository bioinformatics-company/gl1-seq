"""E7, targeted cases (5.11): the dependencies an external review of the paper probed, and a chain
of two updates that both move coordinates. Each case is run end to end with the campaign's own
arms (bench/v4/arms.py): the original analysis with recording, full recomputation on the new
reference, gl1-seq, and the comparison of every alignment record and every call.

  long_ref     bcftools writes an indel's REF allele to the end of the repeat that continues the
               indel (est_indelreg), however far. An A-rich tract of 12 kb, interrupted every 11-20
               bases so that the tiler cuts inside it; a haplotype with one A fewer at its start;
               an update far beyond the tile of that deletion, inside the tract: a substitution, a
               mask, an insertion (which moves coordinates). Run with the reach check of
               call/bcftools-mpileup/6 and, to show what it is for, without it (`call_reach` off:
               the expected result there is a VCF that differs from full recomputation's).
  seed_filter  minimap2 skips seed selection for a pair with one matching minimizer. Pairs that
               match a minimizer stored 6,001 times (H) and one stored once (U), in three
               arrangements, among ordinary pairs; updates that mask U, restore it, and mask one
               occurrence of H.
  chain_moves  two updates in a row on a repeat-rich reference (the E7 generator's), under both
               moving rules: an insertion then a deletion (move after move), and a mask then an
               insertion (the second step has footprints no longer, and pairs the first re-mapped
               have no tie report).

    python3 -I engine/tests/targeted.py --root ROOT --work DIR --engine gl1seq --minimap2 minimap2 \
        --minimap2-ht minimap2-ht5 --samtools samtools --bcftools bcftools --wgsim wgsim \
        [--cases long_ref,seed_filter,chain_moves] [--seeds 3] [--threads 4] [--python PY] [--pythonpath P]

Writes DIR/targeted.json; exit status 3 when a case that must be exact is not.
"""
import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import time

p = argparse.ArgumentParser()
p.add_argument("--root", required=True)
p.add_argument("--work", required=True)
p.add_argument("--engine", required=True)
p.add_argument("--minimap2", required=True)
p.add_argument("--minimap2-ht", dest="minimap2_ht", default="")
p.add_argument("--samtools", required=True)
p.add_argument("--bcftools", required=True)
p.add_argument("--bcftools-gsq", dest="bcftools_gsq", default="")
p.add_argument("--wgsim", default="wgsim")
p.add_argument("--threads", type=int, default=4)
p.add_argument("--python", default=sys.executable)
p.add_argument("--pythonpath", default="")
p.add_argument("--cases", default="long_ref,seed_filter,chain_moves")
p.add_argument("--seeds", type=int, default=3)
p.add_argument("--keep", action="store_true", help="keep every file of every case")
a = p.parse_args()

sys.path.insert(0, a.root)
sys.path.insert(0, os.path.join(a.root, "bench", "home"))
sys.path.insert(0, os.path.join(a.root, "bench", "v4"))
sys.path.insert(0, os.path.join(a.root, "engine", "tests"))
import make_updates as MU  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import splice as S  # noqa: E402
import arms as A  # noqa: E402
import evaluate as EV  # noqa: E402
from runner import Runner  # noqa: E402

CODE = {"A": 1, "C": 2, "G": 4, "T": 8, "N": 15}
LET = {1: "A", 2: "C", 4: "G", 8: "T", 15: "N"}
K = 21
MASK = (1 << (2 * K)) - 1
comp = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(comp)[::-1]


def codes_of(text):
    return bytes(CODE[c] for c in text)


def text_of(codes):
    return "".join(LET[c] for c in codes)


def write_fa(path, codes):
    MU.write_fasta(path, [("syn", codes)])


def tiled_pairs(hap, step, prefix, r1, r2, mode="w"):
    """Error-free pairs of 150 bases, 400 apart, every `step` bases of a haplotype."""
    n = 0
    with open(r1, mode) as f1, open(r2, mode) as f2:
        for q in range(0, len(hap) - 400, step):
            x, y = hap[q:q + 150], rc(hap[q + 250:q + 400])
            if "N" in x or "N" in y:
                continue
            f1.write("@%s%d\n%s\n+\n%s\n" % (prefix, n, x, "I" * 150))
            f2.write("@%s%d\n%s\n+\n%s\n" % (prefix, n, y, "I" * 150))
            n += 1
    return n


def config(W, old_fa, tiles_mean, seed, **more):
    T = {"samtools": a.samtools, "bcftools": a.bcftools, "minimap2": a.minimap2, "minimap2_ht": a.minimap2_ht or a.minimap2,
         "gl1seq": a.engine, "python": a.python}
    if a.bcftools_gsq:
        T["bcftools_gsq"] = a.bcftools_gsq
    C = {"root": a.root, "work": os.path.join(W, "v4"), "sort_tmp": os.path.join(W, "tmp"), "threads": a.threads,
         "sort_mem_total_mb": 1024, "standalone_sort_mem_total_mb": 1024, "tools": T, "competitors": {}, "old_reference": old_fa,
         "tiles_mean": tiles_mean, "window": 2000, "pad": 1000, "audit_fraction": 0.05, "audit_vanish_fraction": 0.25,
         "call_audit_fraction": 0.0, "audit_key": "%032x" % seed, "keep_parts": False, "merge_out_format": "raw", "dense_cutoff": 2.0}
    C.update(more)
    return C


def next_state(cur, UW, tag, keeps, new_fa, X):
    """The analysis a step leaves for the step after it (bench/v4/campaign.py st_e6, next_reports)."""
    import campaign as CP
    foot, unrep = CP.next_reports(cur, os.path.join(UW, tag + ".classify", "remap.bits"), keeps, os.path.join(UW, tag + ".unreported.bits"))
    bam = os.path.join(UW, tag + ".bam")
    return dict(cur, bam=bam, vcf=os.path.join(UW, tag + ".vcf"), tiles=X.tiles_path(new_fa), fa=new_fa, foot=foot, unreported=unrep,
                reach=bam + ".reach")


def run_chain(W, old_codes, steps, r1, r2, tiles_mean, seed, rules=("stationary", "tie-free"), **more):
    """The original analysis of the pairs on `old_codes`, then the updates of `steps` in a row
    ((label, pieces_of) each made from the sequence before it): full recomputation on each new
    reference, and gl1-seq from the analysis before it, once per moving rule where a step moves
    coordinates. Returns the case's record."""
    os.makedirs(W, exist_ok=True)
    old_fa = os.path.join(W, "old.fa")
    write_fa(old_fa, old_codes)
    C = config(W, old_fa, tiles_mean, seed, **more)
    env = dict(os.environ)
    if a.pythonpath:
        env["PYTHONPATH"] = a.pythonpath
    R = Runner(os.path.join(W, "v4", "state"), os.path.join(W, "v4", "logs"), env)
    X = A.Ctx(C, R)
    out = {"steps": [], "pairs": sum(1 for _ in open(r1)) // 4, "length": len(old_codes), "tiles_mean": tiles_mean,
           "call_reach": bool(C.get("call_reach", True))}
    t0 = time.time()
    try:
        A.prepare_reference(X, old_fa, "old")
        OW = os.path.join(W, "v4", "orig")
        A.original(X, "SYN", r1, r2, old_fa, OW)
        old = {"bam": os.path.join(OW, "SYN.old.bam"), "vcf": os.path.join(OW, "SYN.old.vcf"), "names": os.path.join(OW, "SYN.names"),
               "ties": os.path.join(OW, "SYN.ties"), "foot": os.path.join(OW, "SYN.foot"), "tiles": A.tiles_path_of(C, old_fa),
               "r1": r1, "r2": r2, "fa": old_fa, "reach": os.path.join(OW, "SYN.old.bam.reach"), "reads_json": os.path.join(OW, "SYN.reads.json")}
        if not os.path.exists(old["foot"]):
            old["foot"] = None
        out["original_reach"] = EV._json(old["bam"] + ".reach.json")
        # the references of the chain
        refs, codes, cur_fa = [], old_codes, old_fa
        for i, (label, pieces_of) in enumerate(steps):
            cert, new = MU.certify_pieces(codes, pieces_of)
            d = os.path.join(W, "upd%d" % i)
            os.makedirs(d, exist_ok=True)
            cp = os.path.join(d, "syn.gsq")
            with open(cp, "wb") as f:
                f.write(BIN.encode_certificate_compact(cert))
            new_fa = os.path.join(d, "new.fa")
            write_fa(new_fa, new)
            U = {"name": "step%d" % i, "new_reference": new_fa, "certificates": [cp]}
            A.prepare_reference(X, new_fa, "new%d" % i)
            A.update_plan(X, U, cur_fa)
            info = A.plan_info(X, U)
            UW = os.path.join(W, "v4", "upd%d" % i)
            os.makedirs(UW, exist_ok=True)
            A.arm_full(X, "SYN", r1, r2, U, UW)
            refs.append((label, U, info, UW, new_fa))
            codes, cur_fa = new, new_fa
        moving = any(not info["coordinate_preserving"] for _, _, info, _, _ in refs)
        for rule in (rules if moving else (None,)):
            cur = old
            for i, (label, U, info, UW, new_fa) in enumerate(refs):
                keeps = info["coordinate_preserving"]
                r = None if keeps else rule
                variant = "" if (keeps or not moving) else ""
                tag = "gl1seq" + ("." + r if r else "")
                if keeps and moving and rule != rules[0] and i == 0:
                    pass  # the first step of this chain is the same run under either rule: its step marker serves
                A.arm_gl1seq(X, "SYN", U, UW, cur, r, variant=variant)
                ex = EV.exactness(X, "SYN step%d %s" % (i, tag), os.path.join(UW, "full.bam"), os.path.join(UW, tag + ".bam"),
                                  os.path.join(UW, "full.vcf"), os.path.join(UW, tag + ".vcf"), UW, tag)
                same_reach = None
                nb = os.path.join(UW, tag + ".bam")
                if C.get("call_reach", True) and os.path.exists(nb + ".reach"):
                    # the reach file made from the called tiles alone is the one made from every record
                    subprocess.run([a.engine, "reach", "--bam", nb, "--fasta", new_fa, "--tiles", X.tiles_path(new_fa), "--out", nb + ".reach.all",
                                    "--threads", str(a.threads)], check=True, stdout=subprocess.DEVNULL)
                    same_reach = open(nb + ".reach").read() == open(nb + ".reach.all").read()
                cl = EV._json(os.path.join(UW, tag + ".classify", "classify.json"))
                cpj = EV._json(os.path.join(UW, tag + ".callplan.tsv.json"))
                out["steps"].append({"step": i, "update": label, "rule": r, "chain_rule": rule, "coordinate_preserving": keeps,
                                     "exact": ex.get("exact"), "alignments_identical_in_order": ex.get("alignments_identical_in_order"),
                                     "calls_equal_every_field": ex.get("calls_equal_every_field"),
                                     "pairs_remapped": cl.get("to_remap"), "by_reason": cl.get("by_reason"),
                                     "reads_checked": (cl.get("reads") or {}).get("digest_checked"),
                                     "tiles": cpj.get("tiles"), "tiles_called": cpj.get("called_tiles"),
                                     "tiles_called_for_reach": cpj.get("called_for_reach"),
                                     "tiles_reused_with_reach": cpj.get("reused_with_reach_beyond_pad_margin"),
                                     "call_semantics": cpj.get("semantics"),
                                     "vcf_first_difference": (EV._json(os.path.join(UW, tag + ".exact_vcf.json")) or {}).get("first_difference"),
                                     "new_reach": EV._json(os.path.join(UW, tag + ".bam.reach.json")),
                                     "reach_from_called_tiles_equals_reach_from_all_records": same_reach})
                cur = next_state(cur, UW, tag, keeps, new_fa, X)
        out["exact"] = all(s["exact"] for s in out["steps"])
        out["reach_files_agree"] = all(s["reach_from_called_tiles_equals_reach_from_all_records"] is not False for s in out["steps"])
    except Exception as e:  # a failure is a result of the case, recorded
        out["error"] = "%s: %s" % (type(e).__name__, str(e)[-3000:])
        out["exact"] = False
    out["seconds"] = time.time() - t0
    return out


def cleanup(W):
    if a.keep:
        return
    for dp, _, fns in os.walk(W):
        for fn in fns:
            if fn.endswith((".bam", ".bai", ".gord", ".mmi", ".names", ".ties", ".foot", ".bits", ".ord", ".fq", ".sam", ".fa", ".fai")):
                try:
                    os.remove(os.path.join(dp, fn))
                except OSError:
                    pass
    shutil.rmtree(os.path.join(W, "tmp"), ignore_errors=True)


# ------------------------------------------------------------------------------------ long_ref
def tract_genome(rng):
    left = "".join(rng.choice("ACGT") for _ in range(5000))
    left = left[:-1] + "C"
    tract, first = [], True
    while sum(map(len, tract)) < 12000:
        tract.append("A" * (12 if first else rng.randint(11, 20)) + rng.choice("CGT"))
        first = False
    tract = "".join(tract)
    right = "".join(rng.choice("ACGT") for _ in range(20000))
    return left + tract + right, 5000, 5000 + len(tract)


def case_long_ref(W, seed):
    rng = random.Random(1000 + seed)
    ref, t0, t1 = tract_genome(rng)
    hap = ref[:t0] + ref[t0 + 1:]                       # one A fewer in the tract's first run
    os.makedirs(W, exist_ok=True)
    r1, r2 = os.path.join(W, "r1.fq"), os.path.join(W, "r2.fq")
    tiled_pairs(hap, 10, "p", r1, r2)
    codes = codes_of(ref)
    # the old tiles (the engine's own), to put the change beyond the pad of the deletion's tile
    fa = os.path.join(W, "probe.fa")
    write_fa(fa, codes)
    subprocess.run([a.engine, "tiles", "--fasta", fa, "--out", fa + ".tiles", "--mean", "5000"], check=True, stdout=subprocess.DEVNULL)
    tiles = [(int(x.split("\t")[1]), int(x.split("\t")[2])) for x in open(fa + ".tiles") if not x.startswith("#")]
    tile = [t for t in tiles if t[0] <= t0 - 1 < t[1]][0]
    lo, hi = tile[1] + 1000 + 2500 + 32 + 1, t1 - 200
    rec = {"case": "long_ref", "seed": seed, "tract": [t0, t1], "deletion_column": t0 - 1, "tile_of_the_deletion": list(tile),
           "old_tiles_in_the_tract": [list(t) for t in tiles if t[1] > t0 and t[0] < t1]}
    if hi <= lo:
        rec.update({"skipped": "the tiler put the whole tract in one tile (a change in it is in the deletion's own tile)", "exact": True})
        return [rec]
    c = (lo + hi) // 2
    while ref[c] != "A":
        c += 1
    sub = rng.choice("CGT")
    ins = bytes(CODE[x] for x in "GCG")
    updates = {"substitution": lambda T: [S.Ref(T, 0, c), S.Lit(bytes([CODE[sub]])), S.Ref(T, c + 1, T.n)],
               "mask": lambda T: [S.Ref(T, 0, c), S.Lit(bytes([15]) * 50), S.Ref(T, c + 50, T.n)],
               "insertion": lambda T: [S.Ref(T, 0, c), S.Lit(ins), S.Ref(T, c, T.n)]}
    out = []
    for name, pieces_of in updates.items():
        for reach_on in (True, False):
            Wc = os.path.join(W, "%s.%s" % (name, "reach" if reach_on else "noreach"))
            r = run_chain(Wc, codes, [("%s at %d, %d bases past the deletion's tile" % (name, c, c - tile[1]), pieces_of)], r1, r2, 5000,
                          seed, call_reach=reach_on)
            r.update(rec, update=name, changed_at=c, must_be_exact=reach_on)
            out.append(r)
            cleanup(Wc)
    return out


# ------------------------------------------------------------------------------------ seed_filter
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
    nt = {"A": 0, "C": 1, "G": 2, "T": 3}
    f = r = 0
    for c in s:
        f = (f << 2 | nt[c]) & MASK
    for c in reversed(s):
        r = (r << 2 | (3 - nt[c])) & MASK
    return hash64(min(f, r))


def case_seed_filter(W, seed):
    rng = random.Random(2000 + seed)
    cands = sorted((canon_hash(s), s) for s in ("".join(rng.choice("ACGT") for _ in range(K)) for _ in range(200000)))
    H, U = cands[0][1], cands[1][1]                    # the two smallest hashes: minimizers wherever they occur
    n_h, spacing, flank = 6001, 200, 60000
    ref = [rng.choice("ACGT") for _ in range(flank + n_h * spacing + flank)]
    h_pos = [flank + i * spacing for i in range(n_h)]
    for q in h_pos:                                     # A beside H and U in the reference, C in the reads:
        ref[q:q + K] = list(H)                          # no k-mer that overlaps them in part is shared
        ref[q - 1] = ref[q + K] = "A"
    u_pos = flank + n_h * spacing + 30000
    ref[u_pos:u_pos + K] = list(U)
    ref[u_pos - 1] = ref[u_pos + K] = "A"
    ref = "".join(ref)

    def foreign(h_at=None, u_at=None):
        s = [rng.choice("ACGT") for _ in range(400)]
        for at, kmer in ((h_at, H), (u_at, U)):
            if at is not None:
                s[at:at + K] = list(kmer)
                s[at - 1] = s[at + K] = "C"
        s = "".join(s)
        return s[0:150], rc(s[250:400])

    special = [("HU", foreign(60, 300)), ("UH", foreign(300, 60)), ("HU1", foreign(30, 100)), ("Honly", foreign(60, None)),
               ("Uonly", foreign(None, 300))]
    os.makedirs(W, exist_ok=True)
    r1, r2 = os.path.join(W, "r1.fq"), os.path.join(W, "r2.fq")
    # ordinary pairs over the flanks and the start of the H region, the special pairs among them
    n = tiled_pairs(ref[:flank + 40000], 120, "a", r1, r2)
    with open(r1, "a") as f1, open(r2, "a") as f2:
        for nm, (x, y) in special:
            f1.write("@%s\n%s\n+\n%s\n" % (nm, x, "I" * 150))
            f2.write("@%s\n%s\n+\n%s\n" % (nm, y, "I" * 150))
    n += tiled_pairs(ref[u_pos - 20000:u_pos + 20000], 120, "b", r1, r2, "a")
    mu = (u_pos - 40, u_pos + K + 40)
    mh = (h_pos[3000] - 40, h_pos[3000] + K + 40)
    base = codes_of(ref)
    u_masked = base[:mu[0]] + bytes([15]) * (mu[1] - mu[0]) + base[mu[1]:]
    cases = [("mask_U", base, lambda T: [S.Ref(T, 0, mu[0]), S.Lit(bytes([15]) * (mu[1] - mu[0])), S.Ref(T, mu[1], T.n)]),
             ("unmask_U", u_masked, lambda T: [S.Ref(T, 0, mu[0]), S.Lit(base[mu[0]:mu[1]]), S.Ref(T, mu[1], T.n)]),
             ("mask_H", base, lambda T: [S.Ref(T, 0, mh[0]), S.Lit(bytes([15]) * (mh[1] - mh[0])), S.Ref(T, mh[1], T.n)])]
    out = []
    for name, old_codes, pieces_of in cases:
        Wc = os.path.join(W, name)
        r = run_chain(Wc, old_codes, [(name, pieces_of)], r1, r2, 5000, seed)
        # the special pairs' decisions (the reasons file holds one code per pair, in input order)
        try:
            rp = os.path.join(Wc, "v4", "upd0", "gl1seq.classify", "reasons.bin")
            raw = open(rp, "rb").read()
            names = [x[1:].strip() for i, x in enumerate(open(r1)) if i % 4 == 0]
            codes = raw[len(raw) - len(names):]
            REASON = {0: "reused", 15: "reused_local", 16: "local_cluster", 17: "local_standing", 18: "local_duplicate", 20: "reused_local_footprint"}
            r["special_pairs"] = {nm: REASON.get(codes[names.index(nm)], codes[names.index(nm)]) for nm, _ in special}
        except (OSError, ValueError) as e:
            r["special_pairs"] = "not read: %s" % e
        r.update(case="seed_filter", seed=seed, update=name, must_be_exact=True, H_occurrences=n_h)
        out.append(r)
        cleanup(Wc)
    return out


# ------------------------------------------------------------------------------------ chain_moves
def case_chain_moves(W, seed):
    import adversarial as ADV
    rng = random.Random(3000 + seed)
    g, notes = ADV.genome(rng, 600_000)
    os.makedirs(W, exist_ok=True)
    hap = ADV.mutate(rng, g, 0.001)
    hap_fa = os.path.join(W, "hap.fa")
    write_fa(hap_fa, hap)
    r1, r2 = os.path.join(W, "r1.fq"), os.path.join(W, "r2.fq")
    subprocess.run([a.wgsim, "-S", str(seed), "-N", "30000", "-1", "150", "-2", "150", "-d", "400", "-s", "60", "-e", "0.002", "-r", "0.0005",
                    "-R", "0.1", hap_fa, r1, r2], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    p1 = rng.randrange(100_000, 200_000)
    ins = bytes(rng.choice((1, 2, 4, 8)) for _ in range(7))
    dup = notes["dups"][0] if notes["dups"] else (50_000, 300_000, 20_000)
    chains = {"insertion_then_deletion": [("insert 7 bases at %d" % p1, lambda T: [S.Ref(T, 0, p1), S.Lit(ins), S.Ref(T, p1, T.n)]),
                                          ("delete 5 bases at 400000", lambda T: [S.Ref(T, 0, 400_000), S.Ref(T, 400_005, T.n)])],
              "mask_then_insertion": [("mask 2 kb of a duplicated copy at %d" % dup[1],
                                       lambda T: [S.Ref(T, 0, dup[1]), S.Lit(bytes([15]) * 2000), S.Ref(T, dup[1] + 2000, T.n)]),
                                      ("insert 7 bases at %d" % p1, lambda T: [S.Ref(T, 0, p1), S.Lit(ins), S.Ref(T, p1, T.n)])]}
    out = []
    for name, steps in chains.items():
        Wc = os.path.join(W, name)
        r = run_chain(Wc, g, steps, r1, r2, 100_000, seed)
        r.update(case="chain_moves", seed=seed, chain=name, must_be_exact=True)
        out.append(r)
        cleanup(Wc)
    return out


def main():
    os.makedirs(a.work, exist_ok=True)
    results = []
    todo = {"long_ref": case_long_ref, "seed_filter": case_seed_filter, "chain_moves": case_chain_moves}
    for name in [x for x in a.cases.split(",") if x]:
        for seed in range(1, a.seeds + 1):
            W = os.path.join(a.work, "%s.%d" % (name, seed))
            rec_path = os.path.join(W, "case.json")
            if os.path.exists(rec_path):
                with open(rec_path) as f:
                    rs = json.load(f)
            else:
                rs = todo[name](W, seed)
                with open(rec_path, "w") as f:
                    json.dump(rs, f, indent=1, default=str)
            for r in rs:
                print("%-12s seed %d %-28s reach=%-5s exact=%-5s must=%s%s" % (
                    r.get("case"), seed, (r.get("update") or r.get("chain") or "")[:28], r.get("call_reach"), r.get("exact"),
                    r.get("must_be_exact"), "  ERROR " + r["error"][:200] if r.get("error") else ""), flush=True)
            results += rs
            if name == "seed_filter":
                break                                    # one reference of 1.3 Mb is the case; seeds add nothing
    for r in results:
        if r.get("must_be_exact") and r.get("reach_files_agree") is False:
            r["exact"] = False
            r["error"] = (r.get("error") or "") + " the reach file from called tiles differs from the one from every record"
    must = [r for r in results if r.get("must_be_exact")]
    shown = [r for r in results if r.get("case") == "long_ref" and r.get("must_be_exact") is False and not r.get("skipped")]
    summary = {"cases": len(results), "must_be_exact": len(must), "exact_of_those": sum(1 for r in must if r.get("exact")),
               "failed": [dict(case=r.get("case"), seed=r.get("seed"), update=r.get("update") or r.get("chain"), error=r.get("error"))
                          for r in must if not r.get("exact")],
               "without_the_reach_check": {"runs": len(shown), "calls_differ": sum(1 for r in shown if not r.get("exact"))},
               "errors": sum(1 for r in results if r.get("error")), "cases_detail": results}
    with open(os.path.join(a.work, "targeted.json"), "w") as f:
        json.dump(summary, f, indent=1, default=str)
    print("targeted: %d runs that must be exact, %d exact; without the reach check %d of %d runs differ" % (
        summary["must_be_exact"], summary["exact_of_those"], summary["without_the_reach_check"]["calls_differ"],
        summary["without_the_reach_check"]["runs"]))
    sys.exit(0 if summary["must_be_exact"] == summary["exact_of_those"] else 3)


if __name__ == "__main__":
    main()
