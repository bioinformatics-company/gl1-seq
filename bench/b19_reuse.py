"""B19: certified reuse of downstream results across reference and annotation changes.

The 3.2 review asked for certified reuse: after a reference or annotation update, prove which
results remain valid, recompute only the rest, and show that this equals full recomputation. For
each scenario below a certificate proves the change between the two references; each semantics of
gl1seq.reuse (protein/1, promoter/1, uniq/1, conseq/1) is evaluated on (old record, new record)
pairs; every reused result is compared with full recomputation on the new inputs (a wrong reuse
would be a soundness failure; none is allowed), refused results are recomputed, and the total update
cost is measured against full recomputation:

    change detection + certificate + verification + reuse checks + necessary recomputation.

Scenarios (inputs listed in bench/README.md; transcript ids are matched across releases):
  masks21   GRCh38 chr21 -> the same with five false duplications of the p-arm masked with N: segments
            present twice in GRCh38 and once in CHM13 v2.0 whose partners lie on the q-arm (the three
            GRC-flagged ones, with copies of ICOSLG, GATD3, PWP2, SIK1, CBS, U2AF1 and CRYAA, and two more,
            one the copy of the KCNE1 locus). Annotation: RefSeq (GRCh38) on both. Variants: GIAB HG002
            v4.2 (chr21).
  chr22     GRCh37 -> GRCh38 chr22, Ensembl 75 (GRCh37) and Ensembl 111 (GRCh38) protein-coding
            transcripts, in four conditions: unchanged (R37, A75 -> R37, A75); reference changed
            (R37, A75 -> R38, A75 lifted by CrossMap with Ensembl's chain); annotation changed (R38,
            lifted A75 -> R38, A111); both changed (R37, A75 -> R38, A111). Variants: 5,000 SNVs and
            500 indels drawn in Ensembl 75 CDS (+-3 bp) on GRCh37, lifted to GRCh38 with CrossMap.
  sv21      GRCh38 chr21 -> 40 simulated structural variants (B16's draw); the annotation is lifted
            by CrossMap through the certificate's own chain file (gsq verify --chain).

Run: GSQ_DATA=... B16_GRCH37=... B18_ENSEMBL_GTF=... B19_ENS75_GTF=.../hicar/chr22.gtf.gz \
     B19_REFSEQ21_GTF=.../GRCh38_chr21.gtf B19_HG002_38=...vcf.gz B19_CHAIN_37_38=...chain.gz \
     B19_CROSSMAP_PY=<dir with CrossMap and its dependencies> python3 -I b19_reuse.py [scenario ...]
"""
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, RESULTS, read_one, save  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import annot as AN  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402

K_UNIQ = 32
# GRCh38 chr21 p-arm segments present twice in GRCh38 and once in CHM13 v2.0, with their partner copies
# on the q-arm (bench/b21_atlas.py finds them: 10-kb windows where most 32-mers occur >= 2 times in GRCh38
# and once in CHM13, refined to 1 kb): the three GRC-flagged false duplications, at their published
# coordinates, and two more found the same way (partners at 13.7 Mb and at 34.4 Mb, the KCNE1 locus).
MASKS21 = [(5010000 - 1, 5166246), (5966593 - 1, 6161371), (6427259 - 1, 6580181),
           (6789000, 6934000), (7744000, 7866000)]                    # 0-based, end-exclusive
WORK = os.environ.get("B19_WORK") or tempfile.mkdtemp(prefix="b19_")


def timed(f, *a, **kw):
    t = time.perf_counter()
    r = f(*a, **kw)
    return r, time.perf_counter() - t


class Ref:
    def __init__(self, name, codes):
        self.name, self.codes = name, codes
        self.n = len(codes)
        self.tree, self.build_s = timed(build, codes, DNA)

    @classmethod
    def from_fasta(cls, name, path):
        _, _, seq = read_one(path)
        return cls(name, normalize(seq, DNA)[0])

    def read(self, a, b):
        return self.codes[a:b]


def certify_change(old, pieces, new_codes=None):
    """Certificate for `pieces` over `old`; returns (Change, new Ref, cost dict)."""
    store = dict(old.tree.objects)
    r, t_splice = timed(S.splice, store.get, pieces, DNA)
    get2 = lambda h: r.objects.get(h) or store.get(h)          # noqa: E731
    cert, t_cert = timed(C.certify, get2, pieces, r.tree, r.objects)
    compact = BIN.encode_certificate_compact(cert)
    decoded, t_dec = timed(BIN.decode, compact)
    ch, t_ver = timed(RU.Change.of, decoded)
    codes = new_codes if new_codes is not None else b"".join(
        old.codes[p.start:p.end] if isinstance(p, S.Ref) else p.codes for p in pieces)
    new = Ref(old.name + "'", codes)
    assert new.tree.id == r.tree.id
    return ch, new, cert, {"pieces": len(pieces), "splice_s": t_splice, "certify_s": t_cert,
                           "certificate_compact_bytes": len(compact), "decode_s": t_dec, "verify_s": t_ver}


# ----------------------------------------------------------------------------- CrossMap
def crossmap(kind, chain, inp, out, ref_fa=None):
    py = os.environ.get("B19_CROSSMAP_PY")
    if not py:
        raise SystemExit("set B19_CROSSMAP_PY to the directory holding CrossMap (pip install --target ...)")
    args = [sys.executable, os.path.join(py, "bin", "CrossMap"), kind, chain, inp]
    if ref_fa:
        args.append(ref_fa)
    args.append(out)
    env = dict(os.environ, PYTHONPATH=py)
    t0 = time.perf_counter()
    subprocess.run(args, check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return time.perf_counter() - t0


def rename_gtf(src, dst, old_chrom, new_chrom):
    op = gzip.open if src.endswith(".gz") else open
    with op(src, "rt") as f, open(dst, "w") as g:
        for line in f:
            if line.startswith(old_chrom + "\t"):
                g.write(new_chrom + line[len(old_chrom):])
            elif line.startswith("#"):
                g.write(line)


# ----------------------------------------------------------------------------- evaluation
def evaluate(ch, sem, pairs, params, old, new, counts=None):
    """Decisions, soundness against full recomputation, and costs for one semantics."""
    params = dict(params)
    out = {"semantics": sem.name, "pairs": len(pairs)}
    t0 = time.perf_counter()
    res = RU.reuse_all(ch, sem, pairs, params, old.read, new.read)
    out["check_s"] = time.perf_counter() - t0
    dec = res["decisions"]
    out["touched_kmers"] = res["touched_kmers"]
    out["symbols_read_for_touched"] = res["symbols_read_for_touched"]
    # old results (assumed stored), full recomputation on the new inputs
    if sem.kind == "global":
        key = (id(old), sem.k(params))
        if counts is not None and key in counts:
            c_old = counts[key]
        else:
            c_old = RU.KmerCounts(old.codes, sem.k(params))
            if counts is not None:
                counts[key] = c_old
        c_new, t_idx = timed(RU.KmerCounts, new.codes, sem.k(params))
        out["full_index_s"] = t_idx
        out["index_bytes"] = c_new.nbytes()

        def run(ref, rec, cnt):
            w = [ref.codes[s:e] for s, e in sem.footprint(rec, params)]
            if any(e > ref.n for s, e in sem.footprint(rec, params)) or any(len(x) < sem.k(params) for x in w):
                raise RU.ReuseError("footprint outside the sequence")
            return sem.compute_with_counts(w, params, cnt.count)
        y_old, y_new, valid = [], [], []
        t0 = time.perf_counter()
        for a, b in pairs:
            try:
                y_new.append(run(new, b, c_new))
                valid.append(True)
            except (RU.ReuseError, ValueError, KeyError):
                y_new.append(None)
                valid.append(False)
        out["full_recompute_s"] = time.perf_counter() - t0 + t_idx
        for (a, b), v in zip(pairs, valid):
            try:
                y_old.append(run(old, a, c_old) if v else None)
            except (RU.ReuseError, ValueError, KeyError):
                y_old.append(None)
        # necessary recomputation: refused results from the old index plus the certificate's count changes
        c_old.delta = res["delta"]
        t0 = time.perf_counter()
        y_inc = {}
        for i, ((a, b), (ok, why)) in enumerate(zip(pairs, dec)):
            if not ok and valid[i]:
                y_inc[i] = run(new, b, c_old)
        out["recompute_refused_s"] = time.perf_counter() - t0
        c_old.delta = {}
        out["incremental_recompute_exact"] = all(y_inc[i] == y_new[i] for i in y_inc)
    else:
        y_old, y_new, valid = [], [], []
        t0 = time.perf_counter()
        for a, b in pairs:
            try:
                y_new.append(sem.compute(new.read, b, params, new.n))
                valid.append(True)
            except (RU.ReuseError, ValueError, KeyError):
                y_new.append(None)
                valid.append(False)
        out["full_recompute_s"] = time.perf_counter() - t0
        for (a, b), v in zip(pairs, valid):
            try:
                y_old.append(sem.compute(old.read, a, params, old.n) if v else None)
            except (RU.ReuseError, ValueError, KeyError):
                y_old.append(None)
        t0 = time.perf_counter()
        for (a, b), (ok, why), v in zip(pairs, dec, valid):
            if not ok and v:
                sem.compute(new.read, b, params, new.n)
        out["recompute_refused_s"] = time.perf_counter() - t0
    reasons = {}
    n_valid = reused = wrong = ref_changed = ref_same = 0
    for (ok, why), yo, yn, v in zip(dec, y_old, y_new, valid):
        if not v:
            continue
        n_valid += 1
        reasons[why] = reasons.get(why, 0) + 1
        if ok:
            reused += 1
            wrong += (yo != yn)
        elif yo == yn:
            ref_same += 1
        else:
            ref_changed += 1
    out.update({"evaluated": n_valid, "reused": reused, "wrong_reuse": wrong, "refused_changed": ref_changed,
                "refused_unchanged": ref_same, "reasons": reasons,
                "reuse_recall": reused / max(1, reused + ref_same)})
    print("   ", sem.name, {k: out[k] for k in ("evaluated", "reused", "wrong_reuse", "refused_changed",
                                                 "refused_unchanged")},
          "check %.2fs recompute %.2fs full %.2fs" % (out["check_s"], out["recompute_refused_s"], out["full_recompute_s"]),
          flush=True)
    return out


def tx_pairs(old_recs, new_recs):
    ids = sorted(set(old_recs) & set(new_recs))
    return [(old_recs[i], new_recs[i]) for i in ids]


def read_vcf(path, chrom):
    op = gzip.open if path.endswith(".gz") else open
    out = []
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 8)
            if c[0] != chrom:
                continue
            ref = c[3].upper()
            for alt in c[4].split(","):
                alt = alt.upper()
                if alt and set(ref + alt) <= set("ACGT"):
                    out.append((int(c[1]) - 1, ref, alt, c[2]))
    return out


def variant_pairs(variants_old, variants_new, recs_old, recs_new, ids):
    """(old, new) conseq records: a variant paired with every transcript whose CDS span (+-2)
    contains it; old and new variants are matched by their VCF ID column."""
    newv = {v[3]: v for v in variants_new}
    spans = {}
    for i in ids:
        r = recs_old[i]
        spans[i] = (r["cds"][0][0] - 2, r["cds"][-1][1] + 2)
    order = sorted(spans.items(), key=lambda x: x[1][0])
    starts = [s for _, (s, e) in order]
    import bisect
    pairs = []
    for v in variants_old:
        if v[3] not in newv:
            continue
        nv = newv[v[3]]
        j = bisect.bisect_right(starts, v[0])
        for i, (s, e) in order[max(0, j - 400):j]:
            if s <= v[0] < e and i in recs_new:
                pairs.append(({"transcript": recs_old[i], "variant": {"pos": v[0], "ref": v[1], "alt": v[2]}},
                              {"transcript": recs_new[i], "variant": {"pos": nv[0], "ref": nv[1], "alt": nv[2]}}))
    return pairs


_COUNTS = {}


def run_semantics(ch, pairs_tx, conseq_pairs, old, new, label):
    rows = {}
    for name, params in (("protein/1", {}), ("promoter/1", {"up": 1000, "down": 200}), ("uniq/1", {"k": K_UNIQ})):
        rows[name] = evaluate(ch, RU.semantics(name), pairs_tx, params, old, new, _COUNTS)
    if conseq_pairs:
        rows["conseq/1"] = evaluate(ch, RU.semantics("conseq/1"), conseq_pairs, {}, old, new)
    return rows


# ----------------------------------------------------------------------------- scenarios
def scenario_masks21():
    print("== masks21", flush=True)
    old = Ref.from_fasta("GRCh38 chr21", CHR21)
    T = S.Tree.of(old.tree)
    recs = AN.read_gtf(os.environ["B19_REFSEQ21_GTF"], "chr21")
    out = {"transcripts": len(recs), "masks": MASKS21}
    hg = read_vcf(os.environ["B19_HG002_38"], "chr21")
    hg = [(p, r, a, "v%d" % i) for i, (p, r, a, _) in enumerate(hg)]
    ids = sorted(recs)
    for label, masks in (("U2AF1 locus only", MASKS21[2:3]), ("five false duplications", MASKS21)):
        pieces, pos = [], 0
        for a, b in masks:
            pieces += [S.Ref(T, pos, a), S.Lit(bytes([15]) * (b - a))]
            pos = b
        pieces.append(S.Ref(T, pos, old.n))
        (ch, new, cert, cost), t = timed(certify_change, old, pieces)
        print(" ", label, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in cost.items()}, flush=True)
        pairs = [(recs[i], recs[i]) for i in ids]
        cpairs = variant_pairs(hg, hg, recs, recs, ids)
        rows = run_semantics(ch, pairs, cpairs, old, new, label)
        out[label] = {"change": cost, "semantics": rows, "variant_transcript_pairs": len(cpairs)}
    return out


def scenario_chr22():
    print("== chr22", flush=True)
    import b16_assembly_sv as B16
    r37 = Ref.from_fasta("GRCh37 chr22", os.environ["B16_GRCH37"])
    r38 = Ref.from_fasta("GRCh38 chr22", CHR22)
    (pieces, _), t_table = timed(B16.piece_table_between, r37.codes, r37.tree, r38.codes, r38.tree)
    ch, new, cert, cost = certify_change(r37, pieces, r38.codes)
    cost["change_detection_s"] = t_table
    print("  certificate", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in cost.items()}, flush=True)
    work = os.path.join(WORK, "chr22")
    os.makedirs(work, exist_ok=True)
    g75 = os.path.join(work, "ens75_22.gtf")
    rename_gtf(os.environ["B19_ENS75_GTF"], g75, "chr22", "22")
    g75l = os.path.join(work, "ens75_lifted_GRCh38.gtf")
    t_cm = crossmap("gff", os.environ["B19_CHAIN_37_38"], g75, g75l)
    pc = {"protein_coding"}
    a75 = AN.read_gtf(g75, "22", pc)
    a75l = AN.read_gtf(g75l, "22", pc)
    a111 = AN.read_gtf(os.environ["B18_ENSEMBL_GTF"], "22", pc)
    out = {"change": cost, "crossmap_gff_s": t_cm,
           "transcripts": {"ens75": len(a75), "ens75_lifted": len(a75l), "ens111": len(a111)}}
    # synthetic variants in Ensembl 75 CDS on GRCh37, lifted with CrossMap
    rng = random.Random(1922)
    ids75 = sorted(a75)
    vs = []
    while len(vs) < 5500:
        r = a75[rng.choice(ids75)]
        s, e = rng.choice(r["cds"])
        p = rng.randrange(max(1, s - 3), e + 3)
        b = r37.codes[p]
        if b not in (1, 2, 4, 8):
            continue
        ref = "ACGT"[(1, 2, 4, 8).index(b)]
        if len(vs) < 5000:
            alt = rng.choice([x for x in "ACGT" if x != ref])
        elif rng.random() < 0.5:
            alt = ref + "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 6)))
        else:
            n_del = rng.randint(1, 6)
            seg = r37.codes[p:p + 1 + n_del]
            if any(x not in (1, 2, 4, 8) for x in seg):
                continue
            ref, alt = render(seg, DNA), ref
        vs.append((p, ref, alt, "s%d" % len(vs)))
    vcf37 = os.path.join(work, "synth37.vcf")
    with open(vcf37, "w") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=22,length=%d>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" % r37.n)
        for p, ref, alt, i in sorted(vs):
            f.write("22\t%d\t%s\t%s\t%s\t.\tPASS\t.\n" % (p + 1, i, ref, alt))
    fa38 = os.path.join(work, "GRCh38_22.fa")
    with open(fa38, "w") as f:
        txt = render(r38.codes, DNA)
        f.write(">22\n")
        for i in range(0, len(txt), 60):
            f.write(txt[i:i + 60] + "\n")
    vcf38 = os.path.join(work, "synth38.vcf")
    t_cmv = crossmap("vcf", os.environ["B19_CHAIN_37_38"], vcf37, vcf38, fa38)
    v38 = read_vcf(vcf38, "22")
    out["synthetic_variants"] = {"drawn": len(vs), "lifted_by_crossmap": len(v38), "crossmap_vcf_s": t_cmv}
    conditions = {}
    ident37 = timed(certify_change, r37, [S.Ref(S.Tree.of(r37.tree), 0, r37.n)], r37.codes)[0]
    ident38 = timed(certify_change, r38, [S.Ref(S.Tree.of(r38.tree), 0, r38.n)], r38.codes)[0]
    for label, (chg, old, newr, ra, rb, va, vb) in (
            ("unchanged", (ident37[0], r37, ident37[1], a75, a75, vs, vs)),
            ("reference changed", (ch, r37, new, a75, a75l, vs, v38)),
            ("annotation changed", (ident38[0], r38, ident38[1], a75l, a111, v38, v38)),
            ("both changed", (ch, r37, new, a75, a111, vs, v38))):
        print("  condition:", label, flush=True)
        pairs = tx_pairs(ra, rb)
        ids = sorted(set(ra) & set(rb))
        cpairs = variant_pairs(va, vb, ra, rb, ids)
        rows = run_semantics(chg, pairs, cpairs, old, newr, label)
        conditions[label] = {"transcript_pairs": len(pairs), "variant_transcript_pairs": len(cpairs),
                             "only_old": len(set(ra) - set(rb)), "only_new": len(set(rb) - set(ra)), "semantics": rows}
    out["conditions"] = conditions
    return out


def scenario_sv21():
    print("== sv21", flush=True)
    import b16_assembly_sv as B16
    old = Ref.from_fasta("GRCh38 chr21", CHR21)
    pieces, new_codes, sizes, events = B16.sv_pieces(old.codes, S.Tree.of(old.tree), random.Random(16), 40)
    ch, new, cert, cost = certify_change(old, pieces, new_codes)
    events = {k: len(v) for k, v in sizes.items()}
    work = os.path.join(WORK, "sv21")
    os.makedirs(work, exist_ok=True)
    chain = os.path.join(work, "sv.chain")
    with open(chain, "w") as f:
        f.write(C.chain_file(ch.segments, [old.n], new.n, ["chr21"], "chr21"))
    g = os.path.join(work, "refseq21.gtf")
    rename_gtf(os.environ["B19_REFSEQ21_GTF"], g, "chr21", "chr21")
    gl = os.path.join(work, "refseq21_lifted.gtf")
    t_cm = crossmap("gff", chain, g, gl)
    a = AN.read_gtf(g, "chr21")
    al = AN.read_gtf(gl, "chr21")
    pairs = tx_pairs(a, al)
    rows = run_semantics(ch, pairs, [], old, new, "sv21")
    return {"change": cost, "events": events, "crossmap_gff_s": t_cm, "transcript_pairs": len(pairs), "semantics": rows}


def main():
    want = sys.argv[1:] or ["masks21", "chr22", "sv21"]
    path = os.path.join(RESULTS, "b19_reuse.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    for name in want:
        res[name] = {"masks21": scenario_masks21, "chr22": scenario_chr22, "sv21": scenario_sv21}[name]()
        save("b19_reuse", res)


if __name__ == "__main__":
    main()
