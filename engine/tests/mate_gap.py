"""align/minimap2-sr/6, the moving case (DESIGN §2.8, 6): a change inside the gap between two mates
that no anchor's alignment window reaches. Translating such a pair keeps its old records, but its
mates' distance changes, and minimap2's cross-mate chaining link, pairing and proper-pair flag read
that distance. The first build of engine 5.1 reused such pairs under the tie-free rule; the review
of 5.3.0 found it with this test (35 of 225 reused pairs differed after a 10-bp insertion).

One random 60-kb reference, one 10-bp insertion, deletion or same-length substitution at 30,000, and
480 read pairs whose mate gap holds it (gaps 200-299 and 470-529, the change at 30%, 50% and 70% of
the gap). Plan (gl1seq engine-export), prep, the original mapping with minimap2-ht5 through
original-tee, classify (`--zone-rule local`, the tie-free rule where coordinates move), and stock
minimap2 on both references. Every pair classify reuses must get the same records from stock
minimap2 on both references (FLAG, MAPQ, CIGAR, tags; positions and TLEN move with the pieces).

    python3 -I engine/tests/mate_gap.py --root ROOT --engine gl1seq --minimap2 minimap2 \
        --minimap2-ht minimap2-ht5 --work DIR [--mode insert|delete|subst] [--json OUT]

Exit status 0 when no reused pair differs.
"""
import argparse
import json
import os
import random
import subprocess
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--engine", required=True)
ap.add_argument("--minimap2", required=True)
ap.add_argument("--minimap2-ht", required=True)
ap.add_argument("--work", required=True)
ap.add_argument("--mode", default="insert", choices=("insert", "delete", "subst"))
ap.add_argument("--json")
a = ap.parse_args()
sys.path.insert(0, a.root)
from gl1seq import DNA, build  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402
from gl1seq.engine import export_plan  # noqa: E402

os.makedirs(a.work, exist_ok=True)
J = lambda *p: os.path.join(a.work, *p)  # noqa: E731
CODE = {"A": 1, "C": 2, "G": 4, "T": 8}
REASONS = {0: "reused", 9: "moved", 10: "tie", 12: "reused_tie_free", 15: "reused_local", 16: "local_cluster",
           17: "local_standing", 18: "local_duplicate", 19: "local_long_read", 20: "reused_local_footprint", 22: "local_seam"}
rng = random.Random(51)
N, C, D = 60000, 30000, 10
text = "".join(rng.choice("ACGT") for _ in range(N))
codes = bytes(CODE[c] for c in text)
tree = build(codes, DNA)
T = S.Tree.of(tree)
if a.mode == "insert":
    pieces = [S.Ref(T, 0, C), S.Lit(bytes(rng.choice((1, 2, 4, 8)) for _ in range(D))), S.Ref(T, C, N)]
elif a.mode == "subst":
    pieces = [S.Ref(T, 0, C), S.Lit(bytes(rng.choice((1, 2, 4, 8)) for _ in range(D))), S.Ref(T, C + D, N)]
else:
    pieces = [S.Ref(T, 0, C), S.Ref(T, C + D, N)]
store = dict(tree.objects)
r = S.splice(store.get, pieces, DNA)
cert = CE.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
_, new = CE.materialize(cert, [codes])
with open(J("cert.gsq"), "wb") as f:
    f.write(BIN.encode_certificate_compact(cert))


def write_fa(path, cs):
    t = render(cs, DNA)
    with open(path, "w") as f:
        f.write(">syn\n")
        for i in range(0, len(t), 80):
            f.write(t[i:i + 80] + "\n")


def run(args, out=None, stdin=None):
    with open(out, "w") if out else open(os.devnull, "w") as f:
        p = subprocess.run(args, stdout=f, stderr=subprocess.PIPE, stdin=stdin)
    if p.returncode != 0:
        raise SystemExit("%s failed: %s" % (" ".join(args), p.stderr.decode()[-2000:]))


write_fa(J("old.fa"), codes)
write_fa(J("new.fa"), new)
export_plan([J("cert.gsq")], J("old.fa"), J("new.fa"), out=J("plan.json"))
run([a.minimap2, "-x", "sr", "-t", "1", "-d", J("old.mmi"), J("old.fa")])
run([a.minimap2, "-x", "sr", "-t", "1", "-d", J("new.mmi"), J("new.fa")])
run([a.engine, "prep", "--plan", J("plan.json"), "--old-mmi", J("old.mmi"), "--new-mmi", J("new.mmi"), "--out", J("prep")])

comp = str.maketrans("ACGT", "TGCA")
pairs = []  # read 1 = old[p, p + 150), read 2 = rc(old[s2, s2 + 150)), the change at C inside the gap
for G in list(range(200, 300)) + list(range(470, 530)):
    for frac in (0.3, 0.5, 0.7):
        off = int(G * frac)
        p, s2 = C - off - 150, C - off + G
        if a.mode == "delete" and s2 < C + D:
            continue
        pairs.append(("g%d_f%d" % (G, int(frac * 10)), G, off, p, s2))
with open(J("r1.fq"), "w") as f1, open(J("r2.fq"), "w") as f2:
    for nm, G, off, p, s2 in pairs:
        f1.write("@%s\n%s\n+\n%s\n" % (nm, text[p:p + 150], "I" * 150))
        f2.write("@%s\n%s\n+\n%s\n" % (nm, text[s2:s2 + 150].translate(comp)[::-1], "I" * 150))
mm = subprocess.Popen([a.minimap2_ht, "-ax", "sr", "-t", "1", "--secondary=no", J("old.mmi"), J("r1.fq"), J("r2.fq")],
                      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
run([a.engine, "original-tee", "--prefix", J("orig")], J("orig.sam"), stdin=mm.stdout)
mm.wait()
rule = [] if a.mode == "subst" else ["--rule", "tie-free", "--ties", J("orig.ties")]
run([a.engine, "classify", "--plan", J("plan.json"), "--prep", J("prep"), "--r1", J("r1.fq"), "--r2", J("r2.fq"), "--out", J("cls"),
     "--no-output", "--zone-rule", "local"] + rule + ["--foot", J("orig.foot"), "--names", J("orig.names"),
                                                       "--reasons", J("cls", "reasons.bin"), "--threads", "1"])
with open(J("cls", "reasons.bin"), "rb") as f:
    reasons = list(f.read()[16:])
run([a.minimap2, "-ax", "sr", "-t", "1", "--secondary=no", J("old.mmi"), J("r1.fq"), J("r2.fq")], J("old.sam"))
run([a.minimap2, "-ax", "sr", "-t", "1", "--secondary=no", J("new.mmi"), J("r1.fq"), J("r2.fq")], J("new.sam"))


def recs(path):
    out = {}
    for line in open(path):
        if not line.startswith("@"):
            f = line.rstrip("\n").split("\t")
            out.setdefault(f[0], []).append(f)
    return out


old, newm = recs(J("old.sam")), recs(J("new.sam"))
rows = []
for i, (nm, G, off, p, s2) in enumerate(pairs):
    diffs = []
    for x, y in zip(old[nm], newm[nm]):
        for col, label in ((1, "FLAG"), (4, "MAPQ"), (5, "CIGAR")):
            if x[col] != y[col]:
                diffs.append("%s %s->%s" % (label, x[col], y[col]))
        if sorted(x[11:]) != sorted(y[11:]):
            diffs.append("tags %s -> %s" % (sorted(set(x[11:]) - set(y[11:])), sorted(set(y[11:]) - set(x[11:]))))
    rows.append({"pair": nm, "gap": G, "change_after_read1": off, "reason": REASONS.get(reasons[i], str(reasons[i])), "differs": diffs})
bad = [x for x in rows if x["reason"].startswith("reused") and x["differs"]]
by = {}
for x in rows:
    by[x["reason"]] = by.get(x["reason"], 0) + 1
summary = {"mode": a.mode, "pairs": len(rows), "by_reason": by, "differing_after_remapping": sum(bool(x["differs"]) for x in rows),
           "reused_and_differing": len(bad), "examples": bad[:12], "ok": not bad}
if a.json:
    with open(a.json, "w") as f:
        json.dump({"summary": summary, "rows": rows}, f, indent=1)
print(json.dumps({k: v for k, v in summary.items() if k != "examples"}))
sys.exit(0 if not bad else 1)
