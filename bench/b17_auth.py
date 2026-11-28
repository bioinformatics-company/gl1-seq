"""B17: splice certificates against authenticated execution of conventional canonical trees.

A review of v3.1 asked for "a direct comparison against authenticated execution of a conventional
canonical tree update". Authenticated execution (Miller et al., POPL 2014) proves any operation of
any data structure: the prover records the objects the operation reads and the verifier reruns it
on that record (bench/adsbase.py). Its proof is the operation's read set, so the comparison is a
comparison of structures and of proof systems on one structure:

  AMST      gl1-seq's tree, with three proofs of the same statement:
            check     v3.1 splice certificate, plain binary (kind 0x02)
            compact   the same certificate in the v3.2 compact binary (kind 0x03)
            replay    authenticated execution of the reference splice engine (its witness)
  FB2       fixed 4,096-symbol leaves, binary Merkle tree by index (BitTorrent v2-like)
  FB32      fixed 4,096-symbol leaves, 32 children per node
  IPFS      fixed 262,144-symbol leaves, 174 children per node (UnixFS balanced-layout defaults)
  CDC2      the AMST's content-defined leaves, binary Merkle tree by index
  CDC32     the AMST's content-defined leaves, 32 children per node by index

All use gl1-seq's leaf codec and Keccak-256, and every proof here is checked by its verifier
(certificates by the walk; replays by rerunning the update from the input's root alone and
comparing the root). Workloads on human chr21 (46.7 Mb; positions uniform over non-N bases):
SNV, 1-bp insertion, 1-bp deletion, 1-kb insertion, 5-Mb slice, 1-Mb block moved, 1,000 SNVs in
one statement, 1-kb range read; and GRCh38 chr22 as a 4,279-piece table over GRCh37 chr22 (B16).
Sizes are bytes of the proof including the statement (inputs, pieces, output), charged to every
proof in the same (compact) encoding. The replay witness is what the reference splice engine reads,
including the left spine of each input it starts from, which a witness-minimal engine would avoid.

Run: GSQ_DATA=... B16_GRCH37=.../GRCh37_chr22.fasta.gz python3 -I b17_auth.py
"""
import os
import random
import statistics
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, read_one, save  # noqa: E402  (puts the repository on the path)
import adsbase as AB  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import splice as S  # noqa: E402

STRUCTS = [("FB2", 2, 4096), ("FB32", 32, 4096), ("IPFS", 174, 262144), ("CDC2", 2, None), ("CDC32", 32, None)]
TRIALS = {"snv": 40, "ins1": 20, "del1": 20, "ins1kb": 10, "slice5M": 6, "move1M": 6, "snv1000": 2}


def uv_len(x: int) -> int:
    k = 1
    while x >= 128:
        x >>= 7
        k += 1
    return k


def objects_bytes(objs) -> int:
    return sum(uv_len(len(x)) + len(x) for x in objs) + 2 * uv_len(len(objs))


def statement_bytes(cert: dict) -> int:
    """The statement (inputs, pieces, output) in the plain binary form: letters one byte each."""
    c = dict(cert)
    c["nodes"], c["leaves"] = [], []
    return len(BIN.encode_certificate(c)) - 2


def statement_bytes_compact(cert: dict) -> int:
    """The same statement in the compact form (letters packed by the leaf codec). Every proof below
    is charged this one, so that no structure pays more for the same letters (3.2 review: the
    baselines and the replay were first charged the plain statement)."""
    c = dict(cert)
    c["nodes"], c["leaves"] = [], []
    return len(BIN.encode_certificate_compact(c)) - 2


def workloads(codes, rng, T):
    n = len(codes)

    def nonN():
        while True:
            p = rng.randrange(1000, n - 2_000_000)
            if codes[p] in (1, 2, 4, 8):
                return p

    def alt(p):
        return bytes([next(c for c in (2, 4, 8, 1) if c != codes[p])])
    for _ in range(TRIALS["snv"]):
        p = nonN()
        yield "snv", S.edit_pieces(T, [(p, 1, alt(p))])
    for _ in range(TRIALS["ins1"]):
        p = nonN()
        yield "ins1", S.edit_pieces(T, [(p, 0, b"\x02")])
    for _ in range(TRIALS["del1"]):
        p = nonN()
        yield "del1", S.edit_pieces(T, [(p, 1, b"")])
    for _ in range(TRIALS["ins1kb"]):
        p = nonN()
        yield "ins1kb", S.edit_pieces(T, [(p, 0, bytes(rng.choice((1, 2, 4, 8)) for _ in range(1000)))])
    for _ in range(TRIALS["slice5M"]):
        a = nonN()
        a = min(a, n - 5_000_001)
        yield "slice5M", [S.Ref(T, a, a + 5_000_000)]
    for _ in range(TRIALS["move1M"]):
        a = nonN()
        c = rng.randrange(a + 1, n - 1_000_001)
        yield "move1M", [S.Ref(T, 0, a), S.Ref(T, c, c + 1_000_000), S.Ref(T, a, c), S.Ref(T, c + 1_000_000, n)]
    for _ in range(TRIALS["snv1000"]):
        ps = sorted({nonN() for _ in range(1000)})
        ps = [p for k, p in enumerate(ps) if k == 0 or p > ps[k - 1] + 1]
        yield "snv1000", S.edit_pieces(T, [(p, 1, alt(p)) for p in ps])


def amst_row(store_get, pieces, timing=True):
    t0 = time.perf_counter()
    r = S.splice(store_get, pieces, DNA, record=True)
    get2 = lambda h: r.objects.get(h) or store_get(h)       # noqa: E731
    cert = C.certify(get2, pieces, r.tree, r.objects)
    plain = BIN.encode_certificate(cert)
    compact = BIN.encode_certificate_compact(cert)
    t_prove = time.perf_counter() - t0
    t0 = time.perf_counter()
    C.verify_certificate(BIN.decode(compact))
    t_verify = time.perf_counter() - t0
    st = statement_bytes(cert)
    stc = statement_bytes_compact(cert)
    wit = r.witness
    t0 = time.perf_counter()
    r2 = S.splice(wit.get, pieces, DNA)                     # replay: from the witness alone
    t_replay = time.perf_counter() - t0
    if r2.tree != r.tree:
        raise AssertionError("replay disagrees")
    return {"check": len(plain), "compact": len(compact), "replay": stc + objects_bytes(list(wit.values())),
            "statement": st, "statement_compact": stc, "prove_s": t_prove, "verify_s": t_verify,
            "replay_verify_s": t_replay}, r.tree, cert


def ads_row(t, F, B, pieces, st, want=None):
    t0 = time.perf_counter()
    top, n, m, _, proof = AB.update(t.store, t.root, t.n, t.m0, F, B, pieces, record=True)
    t_prove = time.perf_counter() - t0
    t0 = time.perf_counter()
    top2, n2, m2, _, _ = AB.update(proof, t.root, t.n, t.m0, F, B, pieces)
    t_verify = time.perf_counter() - t0
    if (top2, n2, m2) != (top, n, m):
        raise AssertionError("verifier disagrees")
    if want is not None and want != top:
        raise AssertionError("update is not the canonical tree")
    return {"bytes": st + 16 + objects_bytes(list(proof.values())), "objects": len(proof),
            "prove_s": t_prove, "verify_s": t_verify}


def summarize(rows):
    out = {}
    for w in sorted({r["workload"] for r in rows}, key=lambda x: list(TRIALS).index(x) if x in TRIALS else 99):
        sub = [r for r in rows if r["workload"] == w]
        d = {"trials": len(sub)}
        for k in sub[0]:
            if k in ("workload",):
                continue
            if isinstance(sub[0][k], dict):
                d[k] = {kk: statistics.median(r[k][kk] for r in sub) for kk in sub[0][k]}
        out[w] = d
    return out


def main():
    _, _, seq = read_one(CHR21)
    codes, _ = normalize(seq, DNA)
    n = len(codes)
    t0 = time.perf_counter()
    amst = build(codes, DNA)
    store = dict(amst.objects)
    T = S.Tree.of(amst)
    trees = {}
    structure = {"AMST": {"leaves": len(amst.leaves), "nodes": sum(len(l) for l in amst.levels[1:]),
                          "bytes": sum(len(x) for x in amst.objects.values()), "depth": amst.depth}}
    for name, F, B in STRUCTS:
        t = AB.build(codes, F, B)
        trees[name] = t
        nodes = sum(1 for h, x in t.store.items() if AB.K(x) == h)
        structure[name] = {"leaves": t.m0, "nodes": nodes, "bytes": sum(len(x) for x in t.store.values()),
                           "depth": t.depth}
    print("built in %.1f s" % (time.perf_counter() - t0), structure, flush=True)
    rng = random.Random(17)
    rows = []
    for w, pieces in workloads(codes, rng, T):
        row = {"workload": w}
        row["AMST"], out_tree, cert = amst_row(store.get, pieces)
        st = row["AMST"]["statement_compact"]
        for name, F, B in STRUCTS:
            row[name] = ads_row(trees[name], F, B, pieces, st)
        rows.append(row)
        print(w, {k: (v["compact"] if k == "AMST" else v["bytes"]) for k, v in row.items() if k != "workload"}, flush=True)
    # range reads
    for _ in range(40):
        a = rng.randrange(1000, n - 2000)
        while codes[a] not in (1, 2, 4, 8):
            a = rng.randrange(1000, n - 2000)
        pr = P.prove(amst, a, a + 1000)
        row = {"workload": "read1kb", "AMST": {"check": len(BIN.encode_proof(pr)), "compact": len(BIN.encode_proof(pr)),
                                                "replay": len(BIN.encode_proof(pr))}}
        # an estimate for a format variant that hashes a node's children as a binary tree (EMB-trees,
        # Li et al. SIGMOD 2006): each node on the path costs its child entry and a log2(m) path
        emb = len(BIN.encode_proof(pr)) - sum(len(bytes.fromhex(x[2:])) for x in pr["nodes"])
        for x in pr["nodes"]:
            m = bytes.fromhex(x[2:])[2]
            emb += 3 + 40 + 32 * max(1, (m - 1).bit_length())
        row["AMST"]["emb_estimate"] = emb
        for name, F, B in STRUCTS:
            t = trees[name]
            objs = AB.range_proof(t.store, t.root, t.n, t.m0, F, a, a + 1000)
            row[name] = {"bytes": 8 + 32 + 16 + 16 + objects_bytes(list(objs.values())), "objects": len(objs)}
        rows.append(row)
    res = {"n": n, "structures": structure, "trials": TRIALS, "summary": summarize(rows), "rows": rows}
    # GRCh38 chr22 as a piece table over GRCh37 chr22
    g37 = os.environ.get("B16_GRCH37")
    if g37:
        import b16_assembly_sv as B16
        from common import CHR22
        _, _, s37 = read_one(g37)
        _, _, s38 = read_one(CHR22)
        c37, c38 = normalize(s37, DNA)[0], normalize(s38, DNA)[0]
        t37, t38 = build(c37, DNA), build(c38, DNA)
        st37 = dict(t37.objects)
        pieces, _ = B16.piece_table_between(c37, t37, c38, t38)
        row = {"workload": "grch37_to_38"}
        row["AMST"], out_tree, cert = amst_row(st37.get, pieces)
        if out_tree.id != t38.id:
            raise AssertionError("GRCh38 not rebuilt")
        row["AMST"]["grch38_object_bytes"] = sum(len(x) for x in t38.objects.values())
        st = row["AMST"]["statement_compact"]
        for name, F, B in STRUCTS:
            tb = AB.build(c37, F, B)
            want = AB.build(c38, F, B).root
            row[name] = ads_row(tb, F, B, pieces, st, want)
            row[name]["grch38_object_bytes"] = sum(len(x) for x in AB.build(c38, F, B).store.values())
        print("grch37_to_38", {k: (v["compact"] if k == "AMST" else v["bytes"]) for k, v in row.items() if k != "workload"},
              flush=True)
        res["grch37_to_38"] = row
    save("b17_auth", res)


def leaf_count_changes(edits_per_kind: int = 3000) -> dict:
    """How often a point edit of chr21 changes the number of leaves: then every index-grouped tree
    over content-defined leaves (CDC2, CDC32) must regroup everything after it."""
    import json
    from gl1seq import tree as TR
    _, _, seq = read_one(CHR21)
    codes, _ = normalize(seq, DNA)
    t = build(codes, DNA)
    rng = random.Random(4)
    n = len(codes)

    def nonN():
        while True:
            p = rng.randrange(n - 100)
            if codes[p] in (1, 2, 4, 8):
                return p
    res = {}
    for kind in ("snv", "ins1", "del1", "ins20", "del20"):
        changed = 0
        for _ in range(edits_per_kind):
            p = nonN()
            e = {"snv": (p, 1, bytes([next(c for c in (2, 4, 8, 1) if c != codes[p])])), "ins1": (p, 0, b"\x02"),
                 "del1": (p, 1, b""), "ins20": (p, 0, bytes(rng.choice((1, 2, 4, 8)) for _ in range(20))),
                 "del20": (p, 20, b"")}[kind]
            _, ch = TR.edit_many(t, lambda a, b: codes[a:b], [e])
            changed += sum(len(it) - (j1 - j0) for j0, j1, it in ch) != 0
        res[kind] = changed / edits_per_kind
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "b17_auth.json")
    with open(path) as f:
        d = json.load(f)
    d["leaf_count_changes"] = {"edits_per_kind": edits_per_kind, "fraction": res}
    save("b17_auth", d)
    return res


if __name__ == "__main__":
    if sys.argv[1:] == ["q"]:
        print(leaf_count_changes())
    else:
        main()
        leaf_count_changes()
