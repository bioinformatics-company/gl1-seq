"""History and coordinate-map fixture for the JavaScript port (SPEC §9.1 coordinate maps, §10.4).

Histories are made with gl1seq.api.Service in a temporary directory, with a deterministic clock in
place of the commit times, so the file regenerates byte for byte. The fixture stores:

* "histories": history bundles (an assembly member edited on two branches and merged, with an
  insertion by reference; another member of the same assembly; a sequence tree; a soft-masked view
  with an insertion by reference; a protein), each with the results of verify_history (also against
  the trusted root and a wrong one) and lift_history, strict and loose, for intervals of the root;
* "tampered": edits of those bundles with the reference's verdicts (and, when accepted, the summary
  and lifted intervals). Edits marked "rechained" are followed by the commit ids and first parents
  recomputed along the chain, as a forger would, so that the checks behind the commit ids are
  reached; the recomputed values are stored as further edits, so a port only replays edits;
* "maps": coordinate maps of certificates (the splice vectors' accepted certificates, and the
  certificates, receipts and inserted-sequence certificates inside the histories): the segments of
  coordinate_map, and lift (strict and loose, per input) and origin of intervals at and around
  every seam, empty intervals, intervals past the end and random ones.

JSON edits are those of make_cert_fuzz.py.

    python3 ports/js/fixtures/make_history_fixture.py           # rewrite history_expected.json
    python3 ports/js/fixtures/make_history_fixture.py --check   # compare with the stored file
"""
import json
import os
import random
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import gl1seq.repo as RP                   # noqa: E402
from gl1seq import certify as C            # noqa: E402
from gl1seq import history as H            # noqa: E402
from gl1seq.api import Service             # noqa: E402
from make_cert_fuzz import apply_json, cert_edits, hx, refused, unhex   # noqa: E402

SEED = 3104
T0 = 1761264000
AA = "ACDEFGHIKLMNPQRSTVWY"


class Clock:
    """Commit times: one minute apart from T0, whatever the wall clock says."""

    def __init__(self):
        self.t = T0

    def time(self):
        self.t += 60
        return self.t


def letters(rng, n, alpha="ACGT"):
    return "".join(rng.choice(alpha) for _ in range(n))


def other(rng, c, alpha="ACGT"):
    return rng.choice([x for x in alpha if x != c])


# ----------------------------------------------------------------------------- histories
def make_histories(tmp, rng):
    out = []
    # an assembly: chrT edited on main and on a branch (an insertion long enough to go by
    # reference), merged, edited again; chrU edited once
    svc = Service(os.path.join(tmp, "a.gsq"))
    t, u = letters(rng, 40000), letters(rng, 20000)
    fa = os.path.join(tmp, "a.fa")
    with open(fa, "w") as f:
        f.write(">chrT\n" + t + "\n>chrU\n" + u + "\n")
    svc.add(fasta_path=fa, message="root", branch="main")
    svc.edit("main:chrT", [{"pos": 1000, "del": 1, "ins": other(rng, t[1000])}], message="snv", branch="main",
             meta={"agent": "a", "evidence": ["PMID:1"]})
    svc.branch("side", "main")
    svc.edit("side:chrT", [{"pos": 20000, "del": 0, "ins": "A" * 5000}], message="insert", branch="side")
    svc.edit("main:chrT", [{"pos": 30000, "del": 30}], message="delete", branch="main")
    svc.edit("main:chrU", [{"pos": 5, "del": 2, "ins": "TTT"}], message="chrU", branch="main")
    svc.merge("main", "side", message="merge side", branch="main")
    svc.edit("main:chrT", [{"pos": 100, "del": 0, "ins": "GATTACA"}, {"pos": 39000, "del": 3, "ins": "CA"}],
             message="two edits", branch="main")
    out.append({"name": "assembly member chrT", "root_n": len(t), "bundle": svc.history("main:chrT")})
    out.append({"name": "assembly member chrU", "root_n": len(u), "bundle": svc.history("main:chrU")})
    svc.repo.close()
    # a sequence tree
    svc = Service(os.path.join(tmp, "s.gsq"))
    s = letters(rng, 25000)
    svc.add(sequence=s, message="root", branch="main")
    svc.edit("main", [{"pos": 0, "del": 0, "ins": "CCCC"}], message="at the start", branch="main")
    svc.edit("main", [{"pos": 12000, "del": 3000}], message="a cut", branch="main")
    svc.edit("main", [{"pos": 21990, "del": 14, "ins": "N" * 20}], message="near the end", branch="main")
    svc.edit("main", [{"pos": 7, "del": 1, "ins": "G"}, {"pos": 5000, "del": 0, "ins": letters(rng, 300)}],
             message="two more", branch="main")
    out.append({"name": "sequence tree", "root_n": len(s), "bundle": svc.history("main")})
    svc.repo.close()
    # a soft-masked view (the tree is a view id), with an insertion by reference
    svc = Service(os.path.join(tmp, "v.gsq"))
    v = letters(rng, 30000)
    v = v[:5000] + v[5000:7000].lower() + v[7000:]
    svc.add(sequence=v, message="root", branch="main")
    svc.edit("main", [{"pos": 6000, "del": 2, "ins": "GGGGCC"}], message="in the mask", branch="main", meta={"agent": "b"})
    svc.edit("main", [{"pos": 100, "del": 0, "ins": "A" * 4500}], message="by reference", branch="main")
    out.append({"name": "soft-masked view", "root_n": len(v), "bundle": svc.history("main")})
    svc.repo.close()
    # a protein
    svc = Service(os.path.join(tmp, "p.gsq"))
    p = letters(rng, 12000, AA)
    svc.add(sequence=p, profile="protein", message="root", branch="main")
    svc.edit("main", [{"pos": 3000, "del": 1, "ins": "W"}], message="substitution", branch="main")
    svc.edit("main", [{"pos": 8000, "del": 40, "ins": "MKV"}], message="replacement", branch="main")
    out.append({"name": "protein", "root_n": len(p), "bundle": svc.history("main")})
    svc.repo.close()
    return out


def root_intervals(rng, n, bundle):
    """Intervals of the root: at and around the seams of the first change, empty, whole, past the end, random."""
    pts = {0, n}
    for e in bundle["entries"][1:]:
        cert = e["certified_receipt"]["certificate"] if "certified_receipt" in e else e.get("certificate")
        if cert:
            for pc in cert["pieces"]:
                if "input" in pc and cert["inputs"][pc["input"]]["id"] == bundle["root_sequence"]:
                    pts.update([pc["start"], pc["end"]])
            break
    ivs = []
    for q in sorted(pts):
        ivs += [[q, q], [max(0, q - 3), q], [q, q + 3], [max(0, q - 3), q + 3]]
    ivs += [[0, n], [n + 3, n + 9]]
    for _ in range(10):
        a = rng.randrange(n + 1)
        ivs.append([a, min(n, a + rng.choice([0, 1, 10, 500, 5000]))])
    return ivs


def lifted(bundle, ivs, strict):
    return H.lift_history(bundle, ivs, strict)["lifted"]


def verdict(fn):
    try:
        return {"ok": True, "result": fn()}
    except Exception as e:                  # any exception is a refusal; its type and message are kept
        return refused(e)


# ----------------------------------------------------------------------------- tampering
def rechain(b):
    """Recompute the commit ids and first parents along the chain, as a forger would; the edits that do it."""
    ops, prev = [], None
    for k, e in enumerate(b.get("entries") or []):
        if not isinstance(e, dict):
            prev = None
            continue
        if prev is not None and isinstance(e.get("parents"), list) and e["parents"] and e["parents"][0] != prev:
            e["parents"][0] = prev
            ops.append(["set", ["entries", k, "parents", 0], prev])
        try:
            cid = hx(RP.commit_id(unhex(e["tree"]), [unhex(p) for p in e["parents"]], unhex(e["author"]),
                                  C._uint(e["time"], "time"), RP.meta_digest(e["meta"])))
        except Exception:
            cid = e.get("commit")
        if cid != e.get("commit"):
            e["commit"] = cid
            ops.append(["set", ["entries", k, "commit"], cid])
        prev = e.get("commit")
    return ops


def history_edits(rng, h):
    """One random tampering (JSON edits) of a history bundle and whether to re-chain it, or None."""
    E = h["entries"]
    n = len(E)
    i = rng.randrange(n)
    e = E[i]
    P = lambda *k: ["entries"] + list(k)     # noqa: E731
    certs = [k for k in range(n) if "certificate" in E[k]]
    recs = [k for k in range(n) if "certified_receipt" in E[k]]
    # input certificates live in the certified receipt (by-reference insertions) or, for a plain
    # certificate, on the entry
    inserted = [(k, ("certified_receipt", "input_certificates")) for k in range(n)
                if (E[k].get("certified_receipt") or {}).get("input_certificates")]
    inserted += [(k, ("input_certificates",)) for k in range(n) if E[k].get("input_certificates")]
    r = rng.randrange(26)
    chain = rng.random() < 0.6
    if r == 0 and isinstance(e.get("meta"), dict):
        return [["set", P(i, "meta", "agent"), "mallory"]], chain
    if r == 1:
        return [["add", P(i, "time"), rng.choice([1, 3600, -60])]], chain
    if r == 2:
        return [["flip", P(i, "author"), rng.randrange(20), 1 << rng.randrange(8)]], chain
    if r == 3:
        return [["flip", P(i, "commit"), rng.randrange(32), 1]], False
    if r == 4 and i > 0:
        return [rng.choice([["del", P(i, "parents", 0)], ["set", P(i, "parents"), []],
                            ["insert", P(i, "parents", 1), hx(bytes(rng.randrange(256) for _ in range(32)))]])], chain
    if r == 5:
        return [["flip", P(i, "tree"), rng.randrange(32), 1]], chain
    if r == 6:
        return [["flip", P(i, "sequence"), rng.randrange(32), 1]], False
    if r == 7 and "member_proof" in e:
        mp = e["member_proof"]
        return [rng.choice([["add", P(i, "member_proof", "index"), 1], ["set", P(i, "member_proof", "rkind"), 2],
                            ["flip", P(i, "member_proof", "page"), rng.randrange(len(unhex(mp["page"]))), 4],
                            ["flip", P(i, "member_proof", "rtree"), 0, 1]]
                           + ([["del", P(i, "member_proof", "nodes", 0)]] if mp.get("nodes") else []))], chain
    if r == 8 and "view" in e:
        return [rng.choice([["flip", P(i, "view", "seq"), rng.randrange(32), 1], ["set", P(i, "view", "layers"), []],
                            ["flip", P(i, "view", "layers", 0, 1), 3, 8], ["set", P(i, "view", "layers", 0, 0), 5]])], chain
    if r == 9 and (certs or recs):
        k = rng.choice(certs + recs)
        return [["del", P(k, "certificate" if k in certs else "certified_receipt")]], False
    if r in (10, 11) and certs:
        k = rng.choice(certs)
        ops = cert_edits(rng, E[k]["certificate"], tuple(P(k, "certificate")))
        return (ops, False) if ops else None
    if r in (12, 13) and recs:
        k = rng.choice(recs)
        b = E[k]["certified_receipt"]
        if rng.random() < 0.5:
            ops = cert_edits(rng, b["certificate"], tuple(P(k, "certified_receipt", "certificate")))
            return (ops, False) if ops else None
        nrec = len(b.get("delta_records", []))
        return [rng.choice([["set", P(k, "certified_receipt", "op"), "slice"], ["reverse", P(k, "certified_receipt", "inputs")],
                            ["flip", P(k, "certified_receipt", "params"), rng.randrange(32), 1],
                            ["flip", P(k, "certified_receipt", "receipt"), rng.randrange(32), 1],
                            ["set", P(k, "certified_receipt", "inputs"), []]]
                           + ([["del", P(k, "certified_receipt", "delta_records", rng.randrange(nrec))]] if nrec else []))], False
    if r == 14 and recs:
        k = rng.choice(recs)
        return [rng.choice([["set", P(k, "meta", "edit_script", "member"), "chrZ"],
                            ["flip", P(k, "meta", "edit_script", "delta"), rng.randrange(32), 1],
                            ["flip", P(k, "meta", "edit_script", "base"), rng.randrange(32), 1],
                            ["del", P(k, "meta", "edit_script")]])], True
    if r == 15 and inserted:
        k, where = rng.choice(inserted)
        holder = E[k]
        for w in where:
            holder = holder[w]
        key = sorted(holder)[0]
        ic = holder[key]
        Q = lambda *x: P(k, *where, *x)              # noqa: E731
        return [rng.choice([["del", P(k, *where)], ["del", Q(key)], ["set", Q(key, "pieces"), []],
                            ["flip", Q(key, "leaves", 0), rng.randrange(len(unhex(ic["leaves"][0]))), 2]])], False
    if r == 16 and n > 1:
        return [["del", ["entries", i]]], chain
    if r == 17 and n > 2:
        j = rng.randrange(n)
        if j != i:
            return [["move", ["entries", i], ["entries", j]]], chain
    if r == 18:
        return [rng.choice([["set", ["kind"], "splice"], ["set", ["gsq"], 2], ["set", ["member"], "chrX"],
                            ["set", ["entries"], []], ["del", ["entries"]]])], False
    if r == 19:
        return [rng.choice([["flip", ["head"], 0, 1], ["flip", ["root_sequence"], 0, 1], ["del", ["head"]]])], False
    if r == 20:
        return [["set", P(i, "meta"), None]], chain
    if r == 21 and n > 1:
        return [["copy", ["entries", i], ["entries", i]]], chain
    if r == 22 and (certs or recs) and n > 2:
        k = rng.choice(certs + recs)                    # another entry's proof replaced by null
        j = rng.choice([x for x in range(1, n) if x != k])
        return [["set", P(j, "certificate" if k in certs else "certified_receipt"), None]], False
    if r == 23 and recs:
        k = rng.choice(recs)
        return [["set", P(k, "meta", "edit_script", "member"), None if h.get("member") is not None else "chrT"]], True
    if r == 24:
        return [["set", P(i, "time"), str(e.get("time"))]], chain
    if r == 25 and certs and recs:
        k, j = rng.choice(certs), rng.choice(recs)          # a change that carries two proofs
        return [["set", P(k, "certified_receipt"), E[j]["certified_receipt"]]], False
    return None


# ----------------------------------------------------------------------------- coordinate maps
def map_case(rng, ref, cert):
    if cert.get("kind") == "certified_receipt":
        s = C.verify_receipt_bundle(cert)
        inner = cert["certificate"]
        segs = C._segments(inner, C._parse(inner)[2])
        inputs = inner["inputs"]
    else:
        s, segs = C.coordinate_map(cert)
        inputs = cert["inputs"]
    lifts = []
    for k, t in enumerate(inputs):
        n = t["n"]
        mine = [x for x in segs if x[2] == k]
        pts = {0, n}
        for o0, o1, _, st in mine:
            pts.update([st, st + o1 - o0])
        pts = sorted(pts)
        if len(pts) > 14:
            pts = sorted(rng.sample(pts, 14))
        ivs = []
        for q in pts:
            ivs += [[q, q], [max(0, q - 3), q], [q, q + 3], [max(0, q - 3), q + 3]]
        ivs += [[n + 2, n + 5]]
        for _ in range(6):
            a = rng.randrange(n + 1)
            ivs.append([a, min(n, a + rng.choice([0, 1, 10, 1000, 100000]))])
        lifts.append({"input": k, "intervals": ivs, "strict": [[list(x) for x in im] for im in C.lift(segs, ivs, k, True)],
                      "loose": [[list(x) for x in im] for im in C.lift(segs, ivs, k, False)]})
    n = s["n"]
    pts = {0, n}
    for o0, o1, _, _ in segs:
        pts.update([o0, o1])
    pts = sorted(pts)
    if len(pts) > 14:
        pts = sorted(rng.sample(pts, 14))
    ivs = []
    for q in pts:
        ivs += [[q, q], [max(0, q - 3), q + 3], [q, q + 1]]
    ivs += [[0, n], [n + 1, n + 4]]
    for _ in range(4):
        a = rng.randrange(n + 1)
        ivs.append([a, min(n + 2, a + rng.choice([1, 50, 5000]))])
    return {"ref": ref, "output": s["output"], "segments": [list(x) for x in segs], "lift": lifts,
            "origin": {"intervals": ivs, "result": [[list(p) for p in parts] for parts in C.origin(segs, ivs)]}}


# ----------------------------------------------------------------------------- the fixture
def main():
    with open(os.path.join(ROOT, "tests", "vectors", "splice_vectors.json")) as f:
        vec = json.load(f)
    rng = random.Random(SEED)
    RP._time = Clock()
    tmp = tempfile.mkdtemp(prefix="gsq-history-fixture-")
    try:
        hists = make_histories(tmp, random.Random(SEED + 1))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    histories = []
    for hk, h in enumerate(hists):
        b = json.loads(json.dumps(h["bundle"]))
        root = b["root_sequence"]
        ivs = root_intervals(rng, h["root_n"], b)
        histories.append({
            "name": h["name"], "bundle": b,
            "verify": verdict(lambda: H.verify_history(b)),
            "verify_trusted": verdict(lambda: H.verify_history(b, trusted_root=root)),
            "verify_wrong_root": verdict(lambda: H.verify_history(b, trusted_root="0x" + "11" * 32)),
            "intervals": ivs,
            "lift_strict": verdict(lambda: lifted(b, ivs, True)),
            "lift_loose": verdict(lambda: lifted(b, ivs, False)),
        })
    tampered = []
    for hk, h in enumerate(histories):
        made = 0
        while made < 30:
            got = history_edits(rng, h["bundle"])
            if got is None:
                continue
            ops, chain = got
            made += 1
            t = apply_json(h["bundle"], ops)
            if chain:
                ops = ops + rechain(t)
            v = verdict(lambda: H.verify_history(t))
            case = {"history": hk, "ops": ops, "rechained": chain, **v}
            if v["ok"]:
                ivs = h["intervals"][:12]
                case["intervals"] = ivs
                case["lift"] = verdict(lambda: lifted(t, ivs, True))
            tampered.append(case)
        for bound in (0, 10000):
            tampered.append({"history": hk, "ops": [], "max_symbols": bound,
                             **verdict(lambda: H.verify_history(h["bundle"], max_symbols=bound))})
    maps = []
    for c in vec["certificates"]["accept"]:
        maps.append(map_case(rng, {"vector": c["name"]}, c["certificate"]))
    for hk, h in enumerate(histories):
        for k, e in enumerate(h["bundle"]["entries"]):
            for f in ("certificate", "certified_receipt"):
                if f in e:
                    maps.append(map_case(rng, {"history": hk, "entry": k, "field": [f]}, e[f]))
            for key in sorted(e.get("input_certificates") or {}):
                maps.append(map_case(rng, {"history": hk, "entry": k, "field": ["input_certificates", key]},
                                     e["input_certificates"][key]))
            ric = (e.get("certified_receipt") or {}).get("input_certificates") or {}
            for key in sorted(ric):
                maps.append(map_case(rng, {"history": hk, "entry": k,
                                           "field": ["certified_receipt", "input_certificates", key]}, ric[key]))
    out = {"note": "history bundles, tamperings and coordinate maps with the Python reference's results; see make_history_fixture.py",
           "seed": SEED, "histories": histories, "tampered": tampered, "maps": maps}
    path = os.path.join(HERE, "history_expected.json")
    if "--check" in sys.argv:
        with open(path) as f:
            if json.load(f) != json.loads(json.dumps(out)):
                print("MISMATCH: history_expected.json differs from the Python reference")
                return 1
        print("history fixture matches the Python reference")
        return 0
    with open(path, "w") as f:
        json.dump(out, f, separators=(",", ":"))
        f.write("\n")
    acc = sum(1 for c in tampered if c["ok"])
    print("wrote", path, os.path.getsize(path), "bytes;", len(histories), "histories,", len(tampered), "tamperings (",
          acc, "accepted),", len(maps), "coordinate maps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
