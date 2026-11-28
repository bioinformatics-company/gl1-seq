"""5.7, calls streamed during the merge (DESIGN §4.6), end to end through the campaign code: a
reference of six sequences, the first of them updated (a masked copy of a duplication, as E7 makes
them; the five others unchanged), simulated pairs from a haplotype of all six, the original analysis,
full recomputation, and the gl1-seq arm twice: with the calls after the merge, and with the calls of
each finished sequence while the merge writes the later ones (bcftools-gsq on the announced BAM and
its partial index). `--kind move` (or indel, dup, delete, mixed) moves coordinates in the first
sequence instead, and the arm runs under the tie-free rule, whose moved records the merge takes out
of order (its diverted run) before it announces the first sequence. Both arms' BAMs and calls must be those of full recomputation, the two VCFs and
call plans byte for byte the same, and the streamed arm must have planned its calls in more than one
part (the merge announced finished sequences before its end; a fast poll makes that visible here).

    python3 -I engine/tests/stream_calls.py --root ROOT --work DIR --engine gl1seq --minimap2 minimap2 \\
        --minimap2-ht5 minimap2-ht5 --samtools samtools --bcftools bcftools --bcftools-gsq bcftools-gsq \\
        --wgsim wgsim [--minimap2-ht4 minimap2-ht4] [--threads 2] [--python PY] [--pythonpath P] \\
        [--pairs 200000] [--seed 57] [--kind mask|snv|indel|move|dup|delete|mixed] [--json OUT]

Exit status 0 when everything holds.
"""
import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import adversarial as ADV  # noqa: E402  (its synthetic genome and updates; it runs no case when imported)

A, EV, MU, BIN = ADV.A, ADV.EV, ADV.MU, ADV.BIN
from runner import Runner  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--engine", required=True)
    ap.add_argument("--minimap2", required=True)
    ap.add_argument("--minimap2-ht5", required=True)
    ap.add_argument("--minimap2-ht4", default="")
    ap.add_argument("--samtools", required=True)
    ap.add_argument("--bcftools", required=True)
    ap.add_argument("--bcftools-gsq", required=True)
    ap.add_argument("--wgsim", default="wgsim")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--pythonpath", default="")
    ap.add_argument("--pairs", type=int, default=200_000)
    ap.add_argument("--seed", type=int, default=57)
    ap.add_argument("--kind", default="mask", choices=("mask", "snv", "indel", "move", "dup", "delete", "mixed"))
    ap.add_argument("--json")
    a = ap.parse_args()
    W = os.path.abspath(a.work)
    if os.path.exists(W):
        shutil.rmtree(W)
    os.makedirs(W)
    t0 = time.time()
    rng = random.Random(a.seed)
    g, notes = ADV.genome(rng, 1_200_000)
    ext = [("ext%d" % i, bytes(rng.choice(ADV.CODES) for _ in range(300_000))) for i in range(5)]
    old_fa = os.path.join(W, "old.fa")
    MU.write_fasta(old_fa, [("syn", g)] + ext)
    pieces_of, label = ADV.update_pieces(rng, g, notes, a.kind)
    cert, new = MU.certify_pieces(g, pieces_of)
    cdir = os.path.join(W, "upd")
    os.makedirs(cdir)
    cp = os.path.join(cdir, "syn.gsq")
    with open(cp, "wb") as f:
        f.write(BIN.encode_certificate_compact(cert))
    new_fa = os.path.join(cdir, "new.fa")
    MU.write_fasta(new_fa, [("syn", new)] + ext)
    hap_fa = os.path.join(W, "hap.fa")
    MU.write_fasta(hap_fa, [("syn", ADV.mutate(rng, g, 0.001))] + [(n, ADV.mutate(rng, x, 0.001)) for n, x in ext])
    r1, r2 = os.path.join(W, "r1.fq"), os.path.join(W, "r2.fq")
    subprocess.run([a.wgsim, "-S", str(a.seed), "-N", str(a.pairs), "-1", "150", "-2", "150", "-d", "400", "-s", "60",
                    "-e", "0.002", "-r", "0.0005", "-R", "0.1", hap_fa, r1, r2], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    C = {"root": a.root, "work": os.path.join(W, "v4"), "sort_tmp": os.path.join(W, "tmp"), "threads": a.threads,
         "sort_mem_total_mb": 1024, "standalone_sort_mem_total_mb": 1024,
         "tools": {"samtools": a.samtools, "bcftools": a.bcftools, "bcftools_gsq": a.bcftools_gsq, "minimap2": a.minimap2,
                   "minimap2_ht": a.minimap2_ht4 or a.minimap2_ht5, "minimap2_ht5": a.minimap2_ht5,
                   "gl1seq": a.engine, "python": a.python},
         "competitors": {}, "old_reference": old_fa, "tiles_mean": 25_000, "window": 2000, "pad": 1000,
         "audit_fraction": 0.05, "audit_vanish_fraction": 0.25, "call_audit_fraction": 0.25, "audit_key": "%032x" % a.seed,
         "keep_parts": False, "call_batch": True, "merge_bam_output": True, "zone_rule": "local", "dense_cutoff": 2.0,
         "call_jobs": a.threads, "stream_calls_poll_s": 0.001, "settle": False}
    env = dict(os.environ)
    if a.pythonpath:
        env["PYTHONPATH"] = a.pythonpath
    R = Runner(os.path.join(W, "v4", "state"), os.path.join(W, "v4", "logs"), env)
    X = A.Ctx(C, R)
    U = {"name": "adv", "new_reference": new_fa, "certificates": [cp]}
    A.prepare_reference(X, old_fa, "old")
    A.prepare_reference(X, new_fa, "new")
    A.update_plan(X, U, old_fa)
    OW = os.path.join(W, "v4", "orig")
    A.original(X, "SYN", r1, r2, old_fa, OW)
    old = {"bam": os.path.join(OW, "SYN.old.bam"), "vcf": os.path.join(OW, "SYN.old.vcf"), "names": os.path.join(OW, "SYN.names"),
           "ties": os.path.join(OW, "SYN.ties"), "foot": os.path.join(OW, "SYN.foot"), "tiles": A.tiles_path_of(C, old_fa),
           "r1": r1, "r2": r2, "fa": old_fa}
    UW = os.path.join(W, "v4", "upd")
    os.makedirs(UW)
    A.arm_full(X, "SYN", r1, r2, U, UW)
    info = A.plan_info(X, U)
    rule = None if info["coordinate_preserving"] else "tie-free"
    out = {"update": label, "kind": a.kind, "rule": rule, "sequences": 6, "pairs": a.pairs}
    pre = "gl1seq." + (rule + "." if rule else "")
    for stream in (False, True):
        X.C["stream_calls"] = stream
        variant = "stream" if stream else "after"
        tag = pre + variant
        recs = A.arm_gl1seq(X, "SYN", U, UW, old, rule, variant=variant)
        ex = EV.exactness(X, "SYN adv " + tag, os.path.join(UW, "full.bam"), os.path.join(UW, tag + ".bam"),
                          os.path.join(UW, "full.vcf"), os.path.join(UW, tag + ".vcf"), UW, tag)
        rm = recs.get("remap") if isinstance(recs.get("remap"), dict) else {}
        mg = EV._json(os.path.join(UW, tag + ".merge.json")) or {}
        out[variant] = {"exact": bool(ex.get("exact")), "side": rm.get("side"), "diverted_records": mg.get("diverted_records"),
                        "steps": {k: round(v.get("wall_s", 0), 1) for k, v in recs.items() if isinstance(v, dict)}}
    with open(os.path.join(UW, pre + "after.vcf"), "rb") as f1, open(os.path.join(UW, pre + "stream.vcf"), "rb") as f2:
        out["vcfs_identical"] = f1.read() == f2.read()
    with open(os.path.join(UW, pre + "after.callplan.tsv"), "rb") as f1, open(os.path.join(UW, pre + "stream.callplan.tsv"), "rb") as f2:
        out["callplans_identical"] = f1.read() == f2.read()
    side = out["stream"]["side"] or {}
    out["parts"] = side.get("plan_parts", 0)
    out["ok"] = bool(out["after"]["exact"] and out["stream"]["exact"] and out["vcfs_identical"] and out["callplans_identical"]
                     and side.get("kind") == "stream_calls" and out["parts"] >= 2)
    out["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(out, indent=1))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
