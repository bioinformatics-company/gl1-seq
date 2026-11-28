"""align/minimap2-sr/7 and /8 (DESIGN §2.9, §2.10): the engine's replay of minimap2 2.28's seed merge,
chaining and chain_post against minimap2's own anchors, chains and regions.

One synthetic reference built so that every branch of the seed path runs: unique sequence, repeat
families whose minimizers occur about 1,000 (mid_occ), 2,000 (ranked by count in a streak), 4,500
(between max_max_occ and max_occ) and 5,500 (above max_occ) times, a tandem array; a
substitution-only update (SNVs, short blocks, masked stretches) inside and outside the repeats; and
read pairs with sequencing errors from every part of it (pairs in repeats run mm_seed_select's
per-streak heap and the re-chaining pass). minimap2 2.28 with a test patch (GSQ_DUMP_ANCHORS:
`collect_seed_hits_heap` prints the count, an FNV-1a digest of its anchors (x, y) in order and
rep_len, for every pass that runs; `mm_map_frag` prints, after each pass's chaining, the number of
chains and chained anchors and a digest of u and the chained anchors, and after chain_post the
number of regions it keeps, rep_len and a digest of each region's score, count, hash, parent and
anchors) maps them on both references; `gl1seq replay-dump` prints the same (chains and regions
with --chains) from

  1. the old index's own lists          (against minimap2 on the old index),
  2. the new index's own lists          (against minimap2 on the new index),
  3. the old index's lists with the prep's zone map, the new lists derived as classify derives them
     (against minimap2 on the new index).

Every pass minimap2 runs must agree in count, digest and rep_len, every chaining pass in chains,
anchors and digest, the re-chaining passes included (the engine runs one exactly when minimap2 does),
and every pair's regions at the end of chain_post in count, rep_len and digest.

    python3 -I engine/tests/replay_check.py --root ROOT --engine gl1seq --minimap2-dump MM_DUMP \
        --work DIR [--pairs N] [--seed S] [--json OUT]

MM_DUMP: minimap2 2.28 built with bench/minimap2_ht/minimap2-2.28-gsq-dump.patch.
Exit status 0 when nothing differs.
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
ap.add_argument("--minimap2-dump", required=True)
ap.add_argument("--work", required=True)
ap.add_argument("--pairs", type=int, default=40000)
ap.add_argument("--seed", type=int, default=7)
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
rng = random.Random(a.seed)
CODES = (1, 2, 4, 8)


def rand(n):
    return bytes(rng.choice(CODES) for _ in range(n))


def mutate(s, d):
    out = bytearray(s)
    for i in range(len(out)):
        if rng.random() < d:
            out[i] = rng.choice([c for c in CODES if c != out[i]])
    return bytes(out)


# the reference: unique stretches between repeat families (unit, copies, divergence, spacer)
FAMILIES = [("mid_occ", 300, 1080, 0.004, (0, 40)), ("ranked", 350, 2300, 0.012, (20, 120)),
            ("max_max_occ", 160, 4700, 0.002, (0, 12)), ("max_occ", 150, 5700, 0.0015, (0, 10))]
parts = [rand(150_000)]
spans = {}
for name, unit_len, copies, div, (s0, s1) in FAMILIES:
    unit = rand(unit_len)
    st = sum(len(p) for p in parts)
    for _ in range(copies):
        parts.append(mutate(unit, div))
        parts.append(rand(rng.randint(s0, s1)))
    spans[name] = (st, sum(len(p) for p in parts))
    parts.append(rand(60_000))
tandem = rand(37)
st = sum(len(p) for p in parts)
parts.append(b"".join(mutate(tandem, 0.01) for _ in range(300)))
spans["tandem"] = (st, sum(len(p) for p in parts))
parts.append(rand(150_000))
old = b"".join(parts)
N = len(old)

# the update: substitutions only (coordinates stay): SNVs, short blocks, masked stretches
edits = []
taken = []


def free(p, ln):
    return all(p + ln + 50 < q or q + l2 + 50 < p for q, l2 in taken)


for i in range(700):
    kind = rng.random()
    ln = 1 if kind < 0.6 else rng.randint(2, 12) if kind < 0.9 else rng.randint(40, 300)
    region = rng.random()
    if region < 0.55:
        lo, hi = spans[rng.choice(list(spans))]
    else:
        lo, hi = 0, N
    p = rng.randrange(lo, max(lo + 1, hi - ln))
    if p + ln >= N or not free(p, ln):
        continue
    taken.append((p, ln))
    ins = bytes([15]) * ln if kind >= 0.9 and rng.random() < 0.5 else mutate(old[p:p + ln], 1.0)
    edits.append((p, ln, ins))
edits.sort()
tree = build(old, DNA)
T = S.Tree.of(tree)
pieces, at = [], 0
for p, ln, ins in edits:
    if p > at:
        pieces.append(S.Ref(T, at, p))
    pieces.append(S.Lit(ins))
    at = p + ln
pieces.append(S.Ref(T, at, N))
store = dict(tree.objects)
r = S.splice(store.get, pieces, DNA)
cert = CE.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
_, new = CE.materialize(cert, [old])
with open(J("cert.gsq"), "wb") as f:
    f.write(BIN.encode_certificate_compact(cert))


def write_fa(path, cs):
    t = render(cs, DNA)
    with open(path, "w") as f:
        f.write(">syn\n")
        for i in range(0, len(t), 80):
            f.write(t[i:i + 80] + "\n")


def run(args, out=None, err=None, env=None):
    with open(out, "w") if out else open(os.devnull, "w") as fo, open(err, "w") if err else open(os.devnull, "w") as fe:
        p = subprocess.run(args, stdout=fo, stderr=fe if err else subprocess.PIPE, env=env)
    if p.returncode != 0:
        raise SystemExit("%s failed%s" % (" ".join(args), "" if err else ": " + p.stderr.decode()[-2000:]))


write_fa(J("old.fa"), old)
write_fa(J("new.fa"), new)
export_plan([J("cert.gsq")], J("old.fa"), J("new.fa"), out=J("plan.json"))
for v in ("old", "new"):
    run([a.minimap2_dump, "-x", "sr", "-t", "2", "-d", J(v + ".mmi"), J(v + ".fa")])
run([a.engine, "prep", "--plan", J("plan.json"), "--old-mmi", J("old.mmi"), "--new-mmi", J("new.mmi"), "--out", J("prep")])

# read pairs from the old reference, 0.3% errors, inserts 220-650, every part of the genome
LET = "NACNGNNNTNNNNNNN"
text = render(old, DNA)
comp = str.maketrans("ACGTN", "TGCAN")


def err(s):
    return "".join(rng.choice("ACGT".replace(c, "")) if c != "N" and rng.random() < 0.003 else c for c in s)


with open(J("r1.fq"), "w") as f1, open(J("r2.fq"), "w") as f2:
    for i in range(a.pairs):
        ins = rng.randint(220, 650)
        p = rng.randrange(0, N - ins)
        s1, s2 = text[p:p + 150], text[p + ins - 150:p + ins].translate(comp)[::-1]
        if rng.random() < 0.5:
            s1, s2 = s2, s1
        f1.write("@p%d\n%s\n+\n%s\n" % (i, err(s1), "I" * 150))
        f2.write("@p%d\n%s\n+\n%s\n" % (i, err(s2), "I" * 150))

env = dict(os.environ, GSQ_DUMP_ANCHORS="1")
for v in ("old", "new"):
    run([a.minimap2_dump, "-ax", "sr", "-t", "1", "--secondary=no", J(v + ".mmi"), J("r1.fq"), J("r2.fq")], err=J("mm_%s.txt" % v), env=env)
run([a.engine, "replay-dump", "--mmi", J("old.mmi"), "--r1", J("r1.fq"), "--r2", J("r2.fq"), "--chains", J("eng_old.chains")], out=J("eng_old.txt"))
run([a.engine, "replay-dump", "--mmi", J("new.mmi"), "--r1", J("r1.fq"), "--r2", J("r2.fq"), "--chains", J("eng_new.chains")], out=J("eng_new.txt"))
run([a.engine, "replay-dump", "--mmi", J("old.mmi"), "--zmap", J("prep", "Z.zmap"), "--r1", J("r1.fq"), "--r2", J("r2.fq"),
     "--chains", J("eng_derived.chains")], out=J("eng_derived.txt"))


def compare(eng_path, mm_path):
    eng = {}
    for line in open(eng_path):
        f = line.rstrip("\n").split("\t")
        eng[(f[0], f[1])] = f[2:5]
    res = {"passes": 0, "second_passes": 0, "with_rep_len": 0, "unavailable": 0, "differing": 0, "examples": []}
    for line in open(mm_path):
        if not line.startswith("GSQA\t"):
            continue
        f = line.rstrip("\n").split("\t")
        key = (f[1][:-2] if f[1].endswith("/1") else f[1], f[2])
        res["passes"] += 1
        res["second_passes"] += f[2] != "1000"
        res["with_rep_len"] += f[5] != "0"
        e = eng.get(key)
        if e is not None and e[0] == "unavailable":
            res["unavailable"] += 1
            continue
        if e != f[3:6]:
            res["differing"] += 1
            if len(res["examples"]) < 8:
                res["examples"].append({"pair": key[0], "max_occ": key[1], "engine": e, "minimap2": f[3:6]})
    return res


def compare_chains(eng_path, mm_path):
    eng, mm = {}, {}
    for line in open(eng_path):
        f = line.rstrip("\n").split("\t")
        if f[1] != "R":
            eng[(f[0], f[1])] = f[2:5]
    for line in open(mm_path):
        if line.startswith("GSQC\t"):
            f = line.rstrip("\n").split("\t")
            mm[(f[1][:-2] if f[1].endswith("/1") else f[1], f[2])] = f[3:6]
    res = {"chain_passes": len(mm), "second_passes": sum(1 for k in mm if k[1] == "2"), "with_chains": sum(1 for v in mm.values() if v[0] != "0"),
           "unavailable": 0, "differing": 0, "examples": []}
    for key in sorted(set(mm) | set(eng)):
        e, m = eng.get(key), mm.get(key)
        if e is not None and e[0] == "unavailable":
            res["unavailable"] += 1
            continue
        if e != m:
            res["differing"] += 1
            if len(res["examples"]) < 8:
                res["examples"].append({"pair": key[0], "pass": key[1], "engine": e, "minimap2": m})
    return res


def compare_regions(eng_path, mm_path):
    eng, mm, unav = {}, {}, set()
    for line in open(eng_path):
        f = line.rstrip("\n").split("\t")
        if f[1] == "R":
            eng[f[0]] = f[2:5]
        elif f[2] == "unavailable":
            unav.add(f[0])
    for line in open(mm_path):
        if line.startswith("GSQR\t"):
            f = line.rstrip("\n").split("\t")
            mm[f[1][:-2] if f[1].endswith("/1") else f[1]] = f[2:5]
    res = {"pairs": len(mm), "with_several_regions": sum(1 for v in mm.values() if int(v[0]) > 1), "unavailable": 0, "differing": 0, "examples": []}
    for key in sorted(set(mm) | set(eng)):
        if key in unav:
            res["unavailable"] += 1
            continue
        e, m = eng.get(key), mm.get(key)
        if e != m:
            res["differing"] += 1
            if len(res["examples"]) < 8:
                res["examples"].append({"pair": key, "engine": e, "minimap2": m})
    return res


out = {"reference": N, "edits": len(edits), "pairs": a.pairs, "families": {k: list(v) for k, v in spans.items()},
       "old": compare(J("eng_old.txt"), J("mm_old.txt")),
       "new": compare(J("eng_new.txt"), J("mm_new.txt")),
       "derived": compare(J("eng_derived.txt"), J("mm_new.txt")),
       "chains_old": compare_chains(J("eng_old.chains"), J("mm_old.txt")),
       "chains_new": compare_chains(J("eng_new.chains"), J("mm_new.txt")),
       "chains_derived": compare_chains(J("eng_derived.chains"), J("mm_new.txt")),
       "regions_old": compare_regions(J("eng_old.chains"), J("mm_old.txt")),
       "regions_new": compare_regions(J("eng_new.chains"), J("mm_new.txt")),
       "regions_derived": compare_regions(J("eng_derived.chains"), J("mm_new.txt"))}
with open(J("prep", "prep.json")) as f:
    pj = json.load(f)
out["zone_map"] = pj["vanish"]["zone_map"]
out["exempt_hashes"] = pj.get("exempt_hashes")
CHECKS = ("old", "new", "derived", "chains_old", "chains_new", "chains_derived", "regions_old", "regions_new", "regions_derived")
ok = all(out[x]["differing"] == 0 for x in CHECKS)
out["ok"] = ok
if a.json:
    with open(a.json, "w") as f:
        json.dump(out, f, indent=1)
print(json.dumps({k: ({kk: vv for kk, vv in v.items() if kk != "examples"} if isinstance(v, dict) and "differing" in v else v) for k, v in out.items()}))
for x in CHECKS:
    for e in out[x]["examples"]:
        print(x, e)
sys.exit(0 if ok else 1)
