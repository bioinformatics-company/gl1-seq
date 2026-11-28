#!/usr/bin/env python3
"""B4. On-chain costs on real data (revm, Cancun rules, no precompiles).

Uploads a 2 Mb region of human chr21 and real human proteins to the verify-on-write store,
registers them, reads them back, builds an assembly record tree, commits and moves a branch,
computes a refget alias on chain, and runs the optimistic receipt for a personal haplotype of the
region (gnomAD-sampled variants applied as a delta): claim, a full honest dispute, finalize, and
the cost a false claim imposes before it is refuted. A dispute ends with the challenger naming one
symbol of the revealed leaf; the whole-leaf check (attestation) is measured too, also for an
adversarial delta whose records each keep one base and delete 16,500."""
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # runs under python -I too
from common import CHR21, GNOMAD21, PROTEOME, ROOT, read_one, save

sys.path.insert(0, os.path.join(ROOT, "tests"))
from evmtools import ME, deploy, fund, set_time  # noqa: E402
from test_evm_store import deploy_with, upload  # noqa: E402

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import dispute as D  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.fasta import read_fasta  # noqa: E402
from gl1seq.hashing import K  # noqa: E402
from b2_cohort import haplotype_edits, load_gnomad  # noqa: E402

C = os.path.join(ROOT, "contracts")
CH = "0x2000000000000000000000000000000000000002"
BOND = 10 ** 18
R = random.Random(4)
REGION = (30_000_000, 32_000_000)


def main():
    g = {}
    codec = deploy(os.path.join(C, "GsqCodec.vy"))
    evm = codec.evm
    fund(evm, CH)
    set_time(evm, 1_000_000)
    store = deploy_with(evm, "GsqStore.vy", ["address"], [codec.addr])
    hist = deploy_with(evm, "GsqHistory.vy", ["address", "address"], [store.addr, "0x" + "00" * 20])
    ops = deploy_with(evm, "GsqOps.vy", ["address", "address"], [codec.addr, store.addr])
    der = deploy_with(evm, "GsqDerive.vy", ["address"] * 3 + ["uint256"] * 4,
                      [codec.addr, store.addr, ops.addr, BOND, BOND, 1000, 100])
    sha = deploy(os.path.join(C, "Sha512.vy"), evm=evm)
    alias = deploy_with(evm, "GsqAlias.vy", ["address", "address"], [store.addr, sha.addr])

    _, name, seq = read_one(CHR21)
    full, _ = A.normalize(seq, A.DNA)
    region = full[REGION[0]:REGION[1]]
    t = T.build(region, A.DNA)
    gas = upload(store, t)
    g["dna upload: gas per base (2 Mb chr21)"] = round(gas / t.n, 1)
    g["dna upload: total gas for 2 Mb"] = gas
    sid = store.call("register", A.DNA, t.top)
    g["register (any length)"] = store.last_gas
    store.call("symbol_at", sid, 123_456)
    g["symbol_at"] = store.last_gas
    store.call("read", sid, 500_000, 16384)
    g["read 16384 symbols"] = store.last_gas
    nodes, leaf, off = P.path_proof(t, 777_777)
    codec.call("verify_symbol", t.id, A.DNA, t.n, t.top, nodes, leaf, 777_777)
    g["light-client verify_symbol (depth %d)" % t.depth] = codec.last_gas

    prots = [A.normalize(s, A.PROTEIN)[0] for _, s in list(read_fasta(PROTEOME))[:640]]
    trees = [T.build(c, A.PROTEIN) for c in prots]
    pg, pa = 0, sum(len(c) for c in prots)
    leaves = list(dict.fromkeys(pt.objects[h] for pt in trees for h, _ in pt.leaves))
    for i in range(0, len(leaves), 64):                 # proteins are mostly one leaf: batch them
        store.call("put_leaves", leaves[i:i + 64])
        pg += store.last_gas
    for pt in trees:
        for lvl in pt.levels[1:]:
            store.call("put_nodes", [pt.objects[h] for h, _ in lvl])
            pg += store.last_gas
        store.call("register", A.PROTEIN, pt.top)
        pg += store.last_gas
    g["protein upload + register: gas per residue (640 human proteins, batched)"] = round(pg / pa, 1)

    entries = [RC.assembly_record("chr%d" % i, R.randbytes(32), R.randrange(10 ** 8)) for i in range(1, 25)]
    asm = RC.build_rtree(RC.KIND_ASSEMBLY, entries)
    g["assembly record tree upload (24 sequences)"] = upload(store, asm)
    aid = store.call("register_rtree", RC.KIND_ASSEMBLY, asm.top)
    store.call("record_at", aid, 7)
    g["record_at"] = store.last_gas
    c1 = hist.call("commit", sid, [], K(b'{"agent":"bench"}'))
    g["commit"] = hist.last_gas
    hist.call("update_ref", "main", c1, b"\0" * 32)
    g["update_ref (create)"] = hist.last_gas

    p0 = A.normalize(list(read_fasta(PROTEOME))[0][1], A.PROTEIN)[0]
    psid = T.build(p0, A.PROTEIN).id
    alias.call("begin", psid)
    tot = alias.last_gas
    while store.call("sequences", psid)[1] - alias.call("jobs", psid, ME)[1] >= 128:
        alias.call("step", psid, 4)
        tot += alias.last_gas
    alias.call("finish", psid)
    tot += alias.last_gas
    g["refget alias on chain: gas per residue (%d aa protein)" % len(p0)] = round(tot / len(p0), 1)

    # a personal haplotype of the region as reference + delta (gnomAD allele frequencies)
    pos, ref, alt, af, _ = load_gnomad(GNOMAD21, full)
    keep = [i for i in range(len(pos)) if REGION[0] <= pos[i] and pos[i] + len(ref[i]) < REGION[1]]
    rng = np.random.default_rng(1)
    eds = haplotype_edits(rng, pos[keep] - REGION[0], [ref[i] for i in keep], [alt[i] for i in keep], af[keep], region)
    dt = DL.build_delta(eds, "nuc")
    g["haplotype variants in region"] = len(eds)
    g["delta record tree upload"] = upload(store, dt)
    store.call("register_rtree", RC.KIND_DELTA, dt.top)
    out = DL.apply(region, eds)
    ot = T.build(out, A.DNA)
    cid = der.call("claim", DV.OP_APPLY, [sid], dt.id, A.DNA, ot.n, ot.top, value=BOND)
    g["claim a 2 Mb personal sequence (O(1))"] = der.last_gas
    g["reference + delta, no dispute: delta upload + claim + finalize"] = None      # filled below

    def play(cid, challenger, objects, choose, label, truth, inputs=None, params=None):
        """One dispute to its end; gas split between the claimant's reveals and the challenger. At
        the revealed leaf the challenger names the first symbol that differs from `truth` (a
        challenger of a true claim names a random symbol and loses)."""
        inputs, params = inputs or [sid], params or dt.id
        der.call("challenge", cid, sender=challenger, value=BOND)
        rounds, by_claimant, by_challenger = 0, 0, der.last_gas
        while True:
            game = der.call("games", cid, challenger)
            h, off, turn = game[0], game[1], game[4]
            if der.call("claims", cid)[3] != 1 or turn not in (1, 2, 6):
                break
            if turn == 1:
                obj = objects[h]
                if obj[:1] == b"\x01" and K(obj) == h:
                    der.call("reveal_node", cid, challenger, obj)
                else:
                    der.call("reveal_leaf", cid, challenger, obj, inputs, params)
                    syms = int.from_bytes(obj[1:5], "big")
                    g[f"{label}: reveal leaf (encoding and segmentation, {syms} symbols)"] = der.last_gas
                    ops.call("check_leaf_content", DV.OP_APPLY, inputs, params, A.DNA, off, obj)
                    g[f"{label}: whole-leaf APPLY check (attestation), gas per symbol"] = round(ops.last_gas / syms, 1)
                by_claimant += der.last_gas
            elif turn == 6:
                codes = LC.decode_leaf(objects[h])[1]
                i = next((j for j in range(len(codes)) if codes[j] != truth[off + j]), None)
                der.call("point", cid, objects[h], inputs, params, R.randrange(len(codes)) if i is None else i, 1,
                         sender=challenger)
                g[f"{label}: point at one symbol (APPLY)"] = der.last_gas
                by_challenger += der.last_gas
            else:
                lvl, kids = T.decode_node(objects[h])
                der.call("choose", cid, objects[h], choose(lvl, off, kids), sender=challenger)
                by_challenger += der.last_gas
            rounds += 1
        g[f"{label}: rounds"] = rounds
        g[f"{label}: claimant gas"] = by_claimant
        g[f"{label}: challenger gas (incl. challenge)"] = by_challenger
        return der.call("claims", cid)[3]

    st = play(cid, CH, ot.objects, lambda lvl, off, kids: R.randrange(len(kids)), "true claim, disputed", out)
    assert st == 1
    set_time(evm, 1_000_000 + 2000)
    der.call("finalize", cid)
    g["finalize"] = der.last_gas
    g["reference + delta, no dispute: delta upload + claim + finalize"] = \
        g["delta record tree upload"] + g["claim a 2 Mb personal sequence (O(1))"] + der.last_gas
    # a false claim (one wrong base) against an honest challenger
    wrong = bytearray(out)
    p = R.randrange(len(wrong))
    wrong[p] = 1 if wrong[p] != 1 else 2
    wt = T.build(bytes(wrong), A.DNA)
    cid_bad = der.call("claim", DV.OP_APPLY, [sid], dt.id, A.DNA, wt.n, wt.top, value=BOND)
    st = play(cid_bad, CH, wt.objects, D.honest_challenger(ot), "false claim (1 wrong base), refuted", out)
    assert st == 3, st
    # an adversarial but valid delta: 200 records that each keep one base and delete 16,500, all in
    # the first output leaf (16,384 N): the whole-leaf check needs one base read per record, the
    # dispute only the named symbol
    k, dl = 200, 16500
    parts, aeds, p0 = [], [], 0
    for _ in range(k):
        parts.append(b"\x0f" + bytes(R.choice((1, 2, 4, 8)) for _ in range(dl)))
        aeds.append(DL.Edit(p0 + 1, dl, b""))
        p0 += 1 + dl
    parts.append(b"\x0f" * 30000 + bytes(R.choice((1, 2, 4, 8)) for _ in range(5000)))
    abase = b"".join(parts)
    abt = T.build(abase, A.DNA)
    upload(store, abt)
    asid = store.call("register", A.DNA, abt.top)
    adt = DL.build_delta(aeds, "nuc")
    upload(store, adt)
    store.call("register_rtree", RC.KIND_DELTA, adt.top)
    aout = DL.apply(abase, aeds)
    aot = T.build(aout, A.DNA)
    h0, l0 = aot.leaves[0]
    ops.call("check_leaf_content", DV.OP_APPLY, [asid], adt.id, A.DNA, 0, aot.objects[h0])
    g[f"adversarial delta ({k} records in one {l0}-symbol leaf, each deleting {dl}): whole-leaf check"] = ops.last_gas
    acid = der.call("claim", DV.OP_APPLY, [asid], adt.id, A.DNA, aot.n, aot.top, value=BOND)
    st = play(acid, CH, aot.objects, lambda lvl, off, kids: 0, "adversarial delta, true claim, disputed", aout,
              inputs=[asid], params=adt.id)
    assert st == 1, st
    # materializing the haplotype instead: full upload, or only what the reference does not share
    g["materializing the haplotype instead: full verified upload"] = gas
    have = set(t.objects)
    new_leaves = list(dict.fromkeys(ot.objects[h] for h, _ in ot.levels[0] if h not in have))
    mg = 0
    for i in range(0, len(new_leaves), 64):
        store.call("put_leaves", new_leaves[i:i + 64])
        mg += store.last_gas
    for lvl in ot.levels[1:]:
        nodes = list(dict.fromkeys(ot.objects[h] for h, _ in lvl if h not in have))
        for i in range(0, len(nodes), 200):
            store.call("put_nodes", nodes[i:i + 200])
            mg += store.last_gas
    store.call("register", A.DNA, ot.top)
    mg += store.last_gas
    g["materializing the haplotype instead: leaves not shared with the reference"] = \
        f"{len(new_leaves)} of {len(ot.leaves)}"
    g["materializing the haplotype instead: upload of unshared objects + register"] = mg
    # direct attestation of a materialized 200 kb reverse complement
    sl = T.build(region[:200_000], A.DNA)
    rc = T.build(DV.revcomp(region[:200_000]), A.DNA)
    upload(store, sl)
    upload(store, rc)
    s1 = store.call("register", A.DNA, sl.top)
    s2 = store.call("register", A.DNA, rc.top)
    der.call("attest", DV.OP_SLICE, [sid], DV.slice_params(0, 200_000), s1)
    g["attest slice: gas per base (200 kb)"] = round(der.last_gas / 200_000, 1)
    der.call("attest", DV.OP_REVCOMP, [s1], b"", s2)
    g["attest revcomp: gas per base (200 kb)"] = round(der.last_gas / 200_000, 1)
    save("b4_gas", g)


if __name__ == "__main__":
    main()
