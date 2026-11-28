"""E7: adversarial updates. For each seed: a synthetic reference built to stress reuse (repeat
families at several divergences, segmental duplications, tandem arrays, N runs, G and C runs, one
in both copies of each duplication), an update mixing
the hardest edits (masking one copy of a duplication, substitutions and indels inside repeats, a
moved block, a duplicated block, a deleted repeat copy), simulated pairs from a haplotype (3% of
them NovaSeq-like: a short insert, the adapter and a poly-G tail, whose minimizer can seed tied
placements on G runs, the case of NA12878 in the 4.1 campaign), and the
gl1-seq 4 pipeline against full recomputation (bench/v4 arms: original analysis, full arm, gl1-seq
arm under both moving rules, exactness of the BAM's record sequence and of every call).

    python3 -I engine/tests/adversarial.py --root ROOT --work DIR --seeds N --engine gl1seq \
        --minimap2 minimap2 --minimap2-ht minimap2-ht4 --samtools samtools --bcftools bcftools \
        --wgsim wgsim [--threads 4] [--python PY] [--pythonpath P]
"""
import argparse
import json
import os
import random
import subprocess
import sys
import time

p = argparse.ArgumentParser()
p.add_argument("--root", required=True)
p.add_argument("--work", required=True)
p.add_argument("--seeds", type=int, default=20)
p.add_argument("--first-seed", type=int, default=1)
p.add_argument("--engine", required=True)
p.add_argument("--minimap2", required=True)
p.add_argument("--minimap2-ht", "--minimap2-ht3", dest="minimap2_ht", default="")
p.add_argument("--samtools", required=True)
p.add_argument("--bcftools", required=True)
p.add_argument("--wgsim", default="wgsim")
p.add_argument("--threads", type=int, default=4)
p.add_argument("--python", default=sys.executable)
p.add_argument("--pythonpath", default="")
p.add_argument("--length", type=int, default=3_000_000)
p.add_argument("--pairs", type=int, default=150_000)
p.add_argument("--zones", default="", help="comma-separated zone rules to run (default: the local rule, and vanish and block where coordinates stay)")
# run as a script it takes its arguments; imported (engine/tests/stream_calls.py takes its synthetic
# reference and updates, 5.7) it uses the tree it lives in
a = p.parse_args() if __name__ == "__main__" else None
_root = a.root if a is not None else os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

sys.path.insert(0, _root)
sys.path.insert(0, os.path.join(_root, "bench", "home"))
sys.path.insert(0, os.path.join(_root, "bench", "v4"))
import make_updates as MU  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import splice as S  # noqa: E402
import arms as A  # noqa: E402
import evaluate as EV  # noqa: E402
from runner import Runner, StepError  # noqa: E402

CODES = (1, 2, 4, 8)
LET = {1: "A", 2: "C", 4: "G", 8: "T", 15: "N"}


def mutate(rng, s, d):
    out = bytearray(s)
    for i in range(len(out)):
        if out[i] != 15 and rng.random() < d:
            out[i] = rng.choice([c for c in CODES if c != out[i]])
    return bytes(out)


def genome(rng, L):
    g = bytearray(rng.choice(CODES) for _ in range(L))
    notes = {"families": [], "dups": [], "tandem": [], "nruns": []}
    for fam in range(3):
        unit_len = rng.choice([300, 300, 1000, 6000])
        cons = bytes(rng.choice(CODES) for _ in range(unit_len))
        for _ in range(rng.randint(20, 120) if unit_len <= 1000 else rng.randint(5, 15)):
            d = rng.choice([0.0, 0.002, 0.01, 0.05, 0.12])
            pos = rng.randrange(0, L - unit_len)
            g[pos:pos + unit_len] = mutate(rng, cons, d)
            notes["families"].append((pos, unit_len, d))
    for _ in range(rng.randint(2, 5)):
        ln = rng.randint(10_000, 60_000)
        src = rng.randrange(0, L - ln)
        dst = rng.randrange(0, L - ln)
        if abs(src - dst) < ln:
            continue
        g[dst:dst + ln] = mutate(rng, bytes(g[src:src + ln]), rng.choice([0.0, 0.001, 0.005]))
        notes["dups"].append((src, dst, ln))
    for _ in range(rng.randint(3, 8)):
        unit = bytes(rng.choice(CODES) for _ in range(rng.choice([1, 2, 3, 6, 12, 48, 171])))
        ln = rng.randint(500, 15_000)
        pos = rng.randrange(0, L - ln)
        g[pos:pos + ln] = (unit * (ln // len(unit) + 1))[:ln]
        notes["tandem"].append((pos, ln, len(unit)))
    for _ in range(rng.randint(1, 3)):
        ln = rng.randint(100, 5000)
        pos = rng.randrange(0, L - ln)
        g[pos:pos + ln] = bytes([15]) * ln
        notes["nruns"].append((pos, ln))
    # G and C runs (4.3): one at the same offset in both copies of each duplication, so that masking,
    # moving or deleting a copy changes one of two tied placements of a poly-G read, and some alone
    notes["gruns"] = []
    for src, dst, ln in notes["dups"]:
        off, gl = rng.randrange(100, max(101, ln - 200)), rng.randint(26, 60)
        for p0 in (src, dst):
            if p0 + off + gl < L:
                g[p0 + off:p0 + off + gl] = bytes([4]) * gl
                notes["gruns"].append((p0 + off, gl))
    for _ in range(rng.randint(8, 16)):
        gl = rng.randint(22, 70)
        pos = rng.randrange(0, L - gl)
        g[pos:pos + gl] = bytes([rng.choice((4, 2))]) * gl
        notes["gruns"].append((pos, gl))
    return bytes(g), notes


ADAPTER1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"


def novaseq_tails(r1, r2, rng, frac):
    """Rewrite a fraction of the pairs as NovaSeq reads of a short insert: the insert (15-70 bases,
    read 1's start), the adapter, then G to the read length; read 2 reads the insert's reverse
    complement the same way. Qualities are kept."""
    comp = str.maketrans("ACGTN", "TGCAN")

    def recs(path):
        with open(path) as f:
            lines = f.read().split("\n")
        return [lines[i:i + 4] for i in range(0, len(lines) - 3, 4)]
    a1, a2 = recs(r1), recs(r2)
    for x, y in zip(a1, a2):
        if rng.random() >= frac:
            continue
        n1, n2 = len(x[1]), len(y[1])
        ins = x[1][:rng.randint(15, 70)]
        x[1] = (ins + ADAPTER1 + "G" * n1)[:n1]
        y[1] = (ins[::-1].translate(comp) + ADAPTER2 + "G" * n2)[:n2]
    for path, rs in ((r1, a1), (r2, a2)):
        with open(path, "w") as f:
            f.write("".join("\n".join(r) + "\n" for r in rs))


def update_pieces(rng, g, notes, kind):
    """Pieces (a splice of the old sequence) for one adversarial update; returns (pieces_of, label)."""
    L = len(g)
    edits = []

    def ok(p, ln):
        return 0 < p and p + ln < L and all(not (x < p + ln + 50 and p < y + 50) for x, y in taken)
    taken = []

    def add(p, d, ins):
        edits.append((p, d, ins))
        taken.append((p, p + max(d, 1)))
    labels = []
    if kind in ("mask", "mixed") and notes["dups"]:
        src, dst, ln = rng.choice(notes["dups"])
        if ok(dst, ln):
            add(dst, ln, [15] * ln)
            labels.append("mask a duplicated copy (%d bp)" % ln)
    if kind in ("snv", "mixed"):
        for _ in range(rng.randint(5, 60)):
            fam = rng.choice(notes["families"] + notes["tandem"] if notes["tandem"] else notes["families"])
            pos = fam[0] + rng.randrange(0, max(1, fam[1]))
            if ok(pos, 1) and g[pos] != 15:
                add(pos, 1, [rng.choice([c for c in CODES if c != g[pos]])])
        labels.append("substitutions in repeats")
    if kind in ("indel", "mixed"):
        for _ in range(rng.randint(3, 30)):
            fam = rng.choice(notes["tandem"] or notes["families"])
            pos = fam[0] + rng.randrange(0, max(1, fam[1]))
            if rng.random() < 0.5:
                dl = rng.randint(1, 40)
                if ok(pos, dl):
                    add(pos, dl, [])
            elif ok(pos, 1):
                add(pos, 0, [rng.choice(CODES) for _ in range(rng.randint(1, 40))])
        labels.append("indels in repeats")
    if kind in ("delete", "mixed") and notes["families"]:
        pos, ln, d = rng.choice(notes["families"])
        if ok(pos, ln):
            add(pos, ln, [])
            labels.append("delete a repeat copy")
    edits.sort()
    base_f = MU.pieces_of_edits(edits)
    if kind in ("move", "dup", "mixed") and rng.random() < 0.8:
        # a block containing repeats moved downstream, or copied twice (a duplication)
        blk = rng.randint(5_000, 80_000)
        a0 = rng.randrange(L // 10, L // 2)
        b0 = rng.randrange(a0 + blk + 10_000, L - 10_000)
        dup = kind == "dup" or (kind == "mixed" and rng.random() < 0.4)
        if all(not (x < b0 + 1 and a0 < y) for x, y in taken):
            labels.append(("duplicate" if dup else "move") + " a %d-bp block" % blk)

            def f(T, a0=a0, b0=b0, blk=blk, dup=dup):
                # edits apply left of a0 (indels before the block keep it intact), then the block
                inner = [e for e in edits if e[0] + max(e[1], 1) <= a0]
                outer = [e for e in edits if e[0] >= b0]
                out, pos = [], 0
                for p0, d0, ins in inner:
                    if p0 > pos:
                        out.append(S.Ref(T, pos, p0))
                    if ins:
                        out.append(S.Lit(bytes(ins)))
                    pos = p0 + d0
                out.append(S.Ref(T, pos, a0))
                if dup:
                    out.append(S.Ref(T, a0, a0 + blk))
                out.append(S.Ref(T, a0 + blk, b0))
                out.append(S.Ref(T, a0, a0 + blk))
                pos = b0
                for p0, d0, ins in outer:
                    if p0 > pos:
                        out.append(S.Ref(T, pos, p0))
                    if ins:
                        out.append(S.Lit(bytes(ins)))
                    pos = p0 + d0
                out.append(S.Ref(T, pos, T.n))
                return out
            return f, "; ".join(labels)
    return base_f, "; ".join(labels) or "no edit"


def write_fa(path, name, codes):
    MU.write_fasta(path, [(name, codes)])


def main():
    os.makedirs(a.work, exist_ok=True)
    results = []
    kinds = ["mixed", "mask", "snv", "indel", "move", "dup", "delete"]
    for seed in range(a.first_seed, a.first_seed + a.seeds):
        W = os.path.join(a.work, "seed%04d" % seed)
        os.makedirs(W, exist_ok=True)
        rec_path = os.path.join(W, "case.json")
        if os.path.exists(rec_path):
            with open(rec_path) as f:
                results.append(json.load(f))
            continue
        rng = random.Random(seed)
        t0 = time.time()
        g, notes = genome(rng, a.length)
        old_fa = os.path.join(W, "old.fa")
        write_fa(old_fa, "syn", g)
        kind = kinds[seed % len(kinds)]
        pieces_of, label = update_pieces(rng, g, notes, kind)
        cert, new = MU.certify_pieces(g, pieces_of)
        cdir = os.path.join(W, "upd")
        os.makedirs(cdir, exist_ok=True)
        cp = os.path.join(cdir, "syn.gsq")
        with open(cp, "wb") as f:
            f.write(BIN.encode_certificate_compact(cert))
        new_fa = os.path.join(cdir, "new.fa")
        write_fa(new_fa, "syn", new)
        # a haplotype: the old sequence with 0.1% substitutions; pairs from it
        hap = mutate(rng, g, 0.001)
        hap_fa = os.path.join(W, "hap.fa")
        write_fa(hap_fa, "syn", hap)
        r1, r2 = os.path.join(W, "r1.fq"), os.path.join(W, "r2.fq")
        subprocess.run([a.wgsim, "-S", str(seed), "-N", str(a.pairs), "-1", "150", "-2", "150", "-d", "400", "-s", "60",
                        "-e", "0.002", "-r", "0.0005", "-R", "0.1", hap_fa, r1, r2], check=True, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        novaseq_tails(r1, r2, random.Random(seed * 7919 + 1), 0.03)
        C = {"root": a.root, "work": os.path.join(W, "v4"), "sort_tmp": os.path.join(W, "tmp"), "threads": a.threads,
             "sort_mem_total_mb": 1024, "standalone_sort_mem_total_mb": 1024,
             "tools": {"samtools": a.samtools, "bcftools": a.bcftools, "minimap2": a.minimap2,
                       "minimap2_ht": a.minimap2_ht or a.minimap2, "gl1seq": a.engine, "python": a.python},
             "competitors": {}, "old_reference": old_fa, "tiles_mean": 100_000, "window": 2000, "pad": 1000,
             "audit_fraction": 0.05, "audit_vanish_fraction": 0.25, "call_audit_fraction": 0.25, "audit_key": "%032x" % seed, "keep_parts": False,
             "merge_out_format": "raw", "dense_cutoff": 2.0}
        env = dict(os.environ)
        if a.pythonpath:
            env["PYTHONPATH"] = a.pythonpath
        R = Runner(os.path.join(W, "v4", "state"), os.path.join(W, "v4", "logs"), env)
        X = A.Ctx(C, R)
        U = {"name": "adv", "new_reference": new_fa, "certificates": [cp]}
        case = {"seed": seed, "kind": kind, "update": label, "length": len(g), "new_length": len(new), "pairs": a.pairs}
        try:
            A.prepare_reference(X, old_fa, "old")
            A.prepare_reference(X, new_fa, "new")
            A.update_plan(X, U, old_fa)
            info = A.plan_info(X, U)
            case["plan"] = info
            OW = os.path.join(W, "v4", "orig")
            A.original(X, "SYN", r1, r2, old_fa, OW)
            old = {"bam": os.path.join(OW, "SYN.old.bam"), "vcf": os.path.join(OW, "SYN.old.vcf"),
                   "names": os.path.join(OW, "SYN.names"), "ties": os.path.join(OW, "SYN.ties"),
                   "foot": os.path.join(OW, "SYN.foot"), "tiles": A.tiles_path_of(C, old_fa), "r1": r1, "r2": r2, "fa": old_fa,
                   "reach": os.path.join(OW, "SYN.old.bam.reach"), "reads_json": os.path.join(OW, "SYN.reads.json")}
            UW = os.path.join(W, "v4", "upd")
            os.makedirs(UW, exist_ok=True)
            A.arm_full(X, "SYN", r1, r2, U, UW)
            rules = ["stationary", "tie-free"] if not info["coordinate_preserving"] else [None]
            # align/minimap2-sr/5 (the local rule), and /4 (the vanish rule, with the ht4 footprints) and
            # /3 (the block rule) for comparison where coordinates stay (where they move, the moving
            # rules decide pairs with a moved minimizer alike under every zone rule)
            zones = [X.zone_rule(old)]
            if info["coordinate_preserving"]:
                zones += [z for z in ("vanish", "block") if z not in zones and X.zone_rule(old, z) == z]
            if a.zones:
                zones = [X.zone_rule(old, z) for z in a.zones.split(",")]
            case["runs"] = {}
            for rule, zone in [(r, z) for r in rules for z in zones]:
                variant = "" if zone == zones[0] else zone
                tag = "gl1seq" + ("." + rule if rule else "") + ("." + variant if variant else "")
                A.arm_gl1seq(X, "SYN", U, UW, old, rule, zone=zone, variant=variant)
                ex = EV.exactness(X, "SYN adv " + tag, os.path.join(UW, "full.bam"), os.path.join(UW, tag + ".bam"),
                                  os.path.join(UW, "full.vcf"), os.path.join(UW, tag + ".vcf"), UW, tag)
                cl = EV._json(os.path.join(UW, tag + ".classify", "classify.json"))
                mg = EV._json(os.path.join(UW, tag + ".merge.json"))
                cp = EV._json(os.path.join(UW, tag + ".callplan.tsv.json"))
                asm = EV._json(os.path.join(UW, tag + ".vcf.assemble.json"))
                case["runs"]["%s/%s" % (rule or "none", zone)] = {"exact": ex.get("exact"), "exactness": ex, "zone_rule": zone,
                                               "fraction_remapped": (cl.get("to_remap", 0) / cl["pairs"]) if cl.get("pairs") else None,
                                               "by_reason": cl.get("by_reason"), "vanish_reused": cl.get("vanish_reused"),
                                               "local_reused": cl.get("local_reused"),
                                               "audit": mg.get("audit"),
                                               "regions": mg.get("regions"), "tiles": cp.get("tiles"),
                                               "tiles_called": cp.get("called_tiles"), "call_audit": asm.get("audit")}
            case["exact"] = all(r["exact"] for r in case["runs"].values())
        except (StepError, Exception) as e:  # a failure is a result of the case, recorded
            case["error"] = str(e)[-3000:]
            case["exact"] = False
        case["seconds"] = time.time() - t0
        with open(rec_path, "w") as f:
            json.dump(case, f, indent=1, default=str)
        results.append(case)
        print("seed %d %-7s %-60s exact=%s %.0f s" % (seed, kind, label[:60], case.get("exact"), case["seconds"]), flush=True)
        # keep the case record and the small reports, drop the bulky files
        for fn in ("r1.fq", "r2.fq", "hap.fa"):
            try:
                os.remove(os.path.join(W, fn))
            except OSError:
                pass
        for dp, dn, fns in os.walk(W):
            for fn in fns:
                if fn.endswith((".bam", ".bai", ".gord", ".mmi", ".names", ".ties", ".foot", ".bits", ".ord", ".fq", ".sam")):
                    try:
                        os.remove(os.path.join(dp, fn))
                    except OSError:
                        pass
    summary = {"cases": len(results), "exact": sum(1 for r in results if r.get("exact")),
               "not_exact": sum(1 for r in results if not r.get("exact")),
               "errors": sum(1 for r in results if r.get("error")), "cases_detail": results}
    with open(os.path.join(a.work, "adversarial.json"), "w") as f:
        json.dump(summary, f, indent=1, default=str)
    print("adversarial: %d cases, %d exact" % (summary["cases"], summary["exact"]))
    sys.exit(0 if summary["not_exact"] == 0 else 3)


if __name__ == "__main__":
    main()
