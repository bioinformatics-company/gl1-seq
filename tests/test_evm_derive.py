"""EVM: derivation semantics (GsqOps), direct attestation and the optimistic one-path dispute game
(GsqDerive) agree with the reference model, and false claims lose."""
import json
import os
import random
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from evmtools import ME, deploy, fund, set_time  # noqa: E402
from test_evm_store import deploy_with, upload  # noqa: E402
from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import dispute as D  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import segment as S  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.hashing import K  # noqa: E402

R = random.Random(77)
GAS = {}
CONTRACTS = os.path.join(HERE, "..", "contracts")
CH = "0x2000000000000000000000000000000000000002"
CH2 = "0x3000000000000000000000000000000000000003"
CH3 = "0x4000000000000000000000000000000000000004"
BOND = 10 ** 18
WINDOW, RESP = 1000, 100


def dna(n, amb=0.0):
    return A.normalize("".join(R.choice("NRYKM") if R.random() < amb else R.choice("ACGT") for _ in range(n)), A.DNA)[0]


def variants(base, n_snv, n_indel, long_ins=None):
    eds = []
    for p in R.sample(range(len(base) - 50), n_snv + n_indel):
        if len(eds) < n_snv:
            eds.append(DL.Edit(p, 1, bytes([R.choice([c for c in (1, 2, 4, 8) if c != base[p]])])))
        elif R.random() < 0.5:
            eds.append(DL.Edit(p, R.randint(1, 30), b""))
        else:
            eds.append(DL.Edit(p, 0, dna(R.randint(1, 40))))
    if long_ins is not None:
        eds.append(DL.Edit(len(base) // 2, 3, long_ins))
    out = []
    for e in sorted(eds, key=lambda e: e.pos):
        if not out or e.pos > out[-1].pos + out[-1].dellen:
            out.append(e)
    return DL.canonicalize(out, len(base))


class TestDeriveEVM(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.codec = deploy(os.path.join(CONTRACTS, "GsqCodec.vy"))
        evm = cls.evm = cls.codec.evm
        for a in (CH, CH2, CH3):
            fund(evm, a)
        set_time(evm, 10_000)
        cls.store = deploy_with(evm, "GsqStore.vy", ["address"], [cls.codec.addr])
        cls.ops = deploy_with(evm, "GsqOps.vy", ["address", "address"], [cls.codec.addr, cls.store.addr])
        cls.der = deploy_with(evm, "GsqDerive.vy", ["address"] * 3 + ["uint256"] * 4,
                              [cls.codec.addr, cls.store.addr, cls.ops.addr, BOND, BOND, WINDOW, RESP])
        cls.hist = deploy_with(evm, "GsqHistory.vy", ["address", "address"], [cls.store.addr, cls.der.addr])
        # inputs on chain: a base with some ambiguity codes, a long insertion registered by reference
        cls.base = dna(250000, 0.002)
        cls.longins = dna(20000)
        for codes in (cls.base, cls.longins):
            t = T.build(codes, A.DNA)
            upload(cls.store, t)
            cls.store.call("register", A.DNA, t.top)
        cls.base_id = T.build(cls.base, A.DNA).id
        cls.longins_id = T.build(cls.longins, A.DNA).id
        cls.edits = variants(cls.base, 200, 60, cls.longins)
        cls.recs = DL.to_records(cls.edits, "nuc", by_ref=lambda c: T.build(c, A.DNA).id)
        cls.delta = RC.build_rtree(RC.KIND_DELTA, cls.recs)
        upload(cls.store, cls.delta)
        cls.store.call("register_rtree", RC.KIND_DELTA, cls.delta.top)
        cls.out = DL.apply(cls.base, cls.edits)
        cls.out_tree = T.build(cls.out, A.DNA)
        cls.resolve = {cls.longins_id: cls.longins}.get

    # ------------------------------------------------------------------ semantics
    def check_all_leaves(self, op, inputs, params, tree, profile):
        ok = 0
        for (h, ln), end in zip(tree.leaves, tree.cuts):
            leaf = tree.objects[h]
            self.assertTrue(self.ops.call("check_leaf_content", op, inputs, params, profile, end - ln, leaf), (op, end))
            ok += 1
        # a corrupted leaf (one code changed, re-encoded) must fail
        h, ln = tree.leaves[len(tree.leaves) // 2]
        end = tree.cuts[len(tree.leaves) // 2]
        _, codes = LC.decode_leaf(tree.objects[h])
        bad = bytearray(codes)
        bad[ln // 3] = 1 if bad[ln // 3] != 1 else 2
        fam = A.get_profile(profile).family
        self.assertFalse(self.ops.call("check_leaf_content", op, inputs, params, profile, end - ln,
                                       LC.encode_leaf(fam, bytes(bad))))
        return ok

    def test_ops_match_reference(self):
        b = self.base
        cases = [(DV.OP_SLICE, [self.base_id], DV.slice_params(777, 200000), A.DNA, b[777:200000]),
                 (DV.OP_CONCAT, [self.base_id, self.longins_id], b"", A.DNA, b + self.longins),
                 (DV.OP_REVCOMP, [self.base_id], b"", A.DNA, DV.revcomp(b)),
                 (DV.OP_TRANSLATE, [self.base_id], DV.translate_params(1), A.PROTEIN, DV.translate(b, 1)),
                 (DV.OP_APPLY, [self.base_id], self.delta.id, A.DNA, self.out)]
        for op, inputs, params, prof, full in cases:
            t = T.build(full, prof)
            self.check_all_leaves(op, inputs, params, t, prof)
            h, ln = t.leaves[1]
            self.ops.call("check_leaf_content", op, inputs, params, prof, t.cuts[1] - ln, t.objects[h])
            GAS["check_leaf_content_%s_%d_symbols" % (DV.OP_NAMES[op], ln)] = self.ops.last_gas
            self.assertTrue(self.ops.call("output_length_ok", op, inputs, params, prof, len(full)))
            self.assertFalse(self.ops.call("output_length_ok", op, inputs, params, prof, len(full) + 1))
        tr = DV.translate(b, 0, 1, True)
        self.assertTrue(self.ops.call("output_length_ok", DV.OP_TRANSLATE, [self.base_id],
                                      DV.translate_params(0, 1, True), A.PROTEIN, len(tr)))
        self.assertFalse(self.ops.call("output_length_ok", DV.OP_TRANSLATE, [self.base_id],
                                       DV.translate_params(0, 1, True), A.PROTEIN, len(tr) + 1))
        for stop_byte in (2, 255):          # to_stop is 0 or 1, so one derivation has one receipt id
            self.assertFalse(self.ops.call("output_length_ok", DV.OP_TRANSLATE, [self.base_id],
                                           bytes([0, 1, stop_byte]), A.PROTEIN, len(tr)))

    # ------------------------------------------------------------------ direct attestation
    def test_apply_check_rejects_every_single_symbol_change(self):
        """The single-pass APPLY check compares word-aligned buffers with shifts: a change to any one
        symbol of a leaf must fail it, wherever the symbol sits (first, last, a word boundary, inside
        an inserted run, right after a deletion)."""
        t = self.out_tree
        fam = A.get_profile(A.DNA).family
        shift, starts = 0, []
        for e in self.edits:
            starts.append(e.pos + shift)
            shift += len(e.ins) - e.dellen
        for j in sorted(R.sample(range(len(t.leaves)), 6)):
            h, ln = t.leaves[j]
            off = t.cuts[j] - ln
            _, codes = LC.decode_leaf(t.objects[h])
            near = [p - off for p in starts if off <= p < off + ln]
            spots = {0, ln - 1, 31, 32, 33, ln // 2} | {q for p in near[:4] for q in (p - 1, p, p + 1)}
            for q in sorted(x for x in spots if 0 <= x < ln):
                bad = bytearray(codes)
                bad[q] = 1 if bad[q] != 1 else 2
                self.assertFalse(self.ops.call("check_leaf_content", DV.OP_APPLY, [self.base_id], self.delta.id, A.DNA,
                                               off, LC.encode_leaf(fam, bytes(bad))), (j, q))
            self.assertTrue(self.ops.call("check_leaf_content", DV.OP_APPLY, [self.base_id], self.delta.id, A.DNA,
                                          off, t.objects[h]))

    def test_attest_materialized_output(self):
        t = T.build(DV.revcomp(self.base[:60000]), A.DNA)
        sl = T.build(self.base[:60000], A.DNA)
        for tt in (t, sl):
            upload(self.store, tt)
            self.store.call("register", A.DNA, tt.top)
        rid_sl = self.der.call("attest", DV.OP_SLICE, [self.base_id], DV.slice_params(0, 60000), sl.id)
        rid = self.der.call("attest", DV.OP_REVCOMP, [sl.id], b"", t.id)
        GAS["attest_revcomp_60kb"] = self.der.last_gas
        self.assertEqual(rid, DV.receipt_id(DV.OP_REVCOMP, [sl.id], b"", t.id))
        self.assertTrue(self.der.call("receipt_valid", rid) and self.der.call("output_valid", t.id))
        self.assertTrue(self.der.call("receipt_valid", rid_sl))
        with self.assertRaises(RuntimeError):     # a wrong output cannot be attested
            self.der.call("attest", DV.OP_REVCOMP, [sl.id], b"", sl.id)

    # ------------------------------------------------------------------ optimistic claims
    # claims(cid) = (claimant, op, profile, status, n, deadline, top, output, rid, args, bond, open_games)
    # games(cid, challenger) = (h, off, span, level, turn, deadline, bond)
    def make_claim(self, tree, n=None, sender=ME, delta=None):
        cid = self.der.call("claim", DV.OP_APPLY, [self.base_id], delta or self.delta.id, A.DNA, n or tree.n, tree.top,
                            value=BOND, sender=sender)
        GAS["claim"] = self.der.last_gas
        return cid

    def status(self, cid):
        return self.der.call("claims", cid)[3]

    def drive(self, cid, challenger, objects, choose, inputs=None, params=None, truth=None):
        """Play one dispute to its end. The claimant reveals from `objects` (a reveal that the
        contract refuses, or a missing object, ends in a timeout); `choose` is the challenger, who
        at the revealed leaf names the first symbol that differs from `truth` (the true output;
        default: the APPLY result), or symbol 0 when none differs."""
        inputs = inputs or [self.base_id]
        params = self.delta.id if params is None else params
        truth = self.out if truth is None else truth
        rounds = 0
        while True:
            if self.status(cid) != 1:
                return self.status(cid), rounds
            g = self.der.call("games", cid, challenger)
            h, off, turn = g[0], g[1], g[4]
            if turn == 6:
                _, codes = LC.decode_leaf(objects[h])
                i = next((j for j in range(len(codes)) if codes[j] != truth[off + j]), 0)
                self.der.call("point", cid, objects[h], inputs, params, i, 1, sender=challenger)
                GAS["point"] = self.der.last_gas
                rounds += 1
                continue
            if turn not in (1, 2):
                return self.status(cid), rounds
            if turn == 1:
                obj = objects.get(h)
                try:
                    if obj is None:
                        raise RuntimeError("withheld")
                    if obj[:1] == b"\x01" and K(obj) == h:
                        self.der.call("reveal_node", cid, challenger, obj)
                        GAS["reveal_node"] = self.der.last_gas
                    else:
                        self.der.call("reveal_leaf", cid, challenger, obj, inputs, params)
                        GAS["reveal_leaf"] = self.der.last_gas
                except RuntimeError:
                    set_time(self.evm, self.now() + RESP + 1)
                    self.der.call("timeout", cid, challenger, sender=challenger)
            else:
                node = objects[h]
                lvl, kids = T.decode_node(node)
                self.der.call("choose", cid, node, choose(lvl, off, kids), sender=challenger)
                GAS["choose"] = self.der.last_gas
            rounds += 1

    def now(self):
        return self.evm.env.block.timestamp

    def fresh(self):
        """A new funded account (claims are keyed by claimant, and the EVM persists across tests)."""
        TestDeriveEVM._n = getattr(TestDeriveEVM, "_n", 0) + 1
        a = "0x%040x" % (0xC1A1 << 140 | TestDeriveEVM._n)
        fund(self.evm, a)
        return a

    def test_true_claim_survives_every_challenger_and_finalizes(self):
        t = self.out_tree
        me = self.fresh()
        cid = self.make_claim(t, sender=me)
        challengers = [CH, CH2, CH3]
        for ch in challengers:
            self.der.call("challenge", cid, sender=ch, value=BOND)
        with self.assertRaises(RuntimeError):                       # disputes are still open
            set_time(self.evm, self.now() + WINDOW + 1)
            self.der.call("finalize", cid)
        for ch in challengers:
            status, rounds = self.drive(cid, ch, t.objects, lambda lvl, off, kids: R.randrange(len(kids)))
            self.assertEqual(status, 1)
            self.assertEqual(rounds, 2 * t.depth + 2)          # depth reveals and choices, leaf, pointer
        self.der.call("finalize", cid)
        self.assertEqual(self.status(cid), 2)
        self.assertTrue(self.der.call("output_valid", t.id))
        self.assertEqual(self.der.call("credit", me), BOND * (1 + len(challengers)))   # own bond + 3 lost bonds
        bal = self.evm.get_balance(me)
        self.der.call("withdraw", sender=me)
        self.assertEqual(self.der.call("credit", me), 0)
        self.assertGreater(self.evm.get_balance(me), bal + BOND * 3)
        # a valid derived output can be committed and shared like any registered sequence
        c1 = self.hist.call("commit", t.id, [], K(b'{"op":"apply"}'))
        self.assertEqual(self.hist.call("commits", c1)[0], t.id)

    def test_wrong_symbol_claim_is_refuted(self):
        wrong = bytearray(self.out)
        p = R.randrange(len(wrong))
        wrong[p] = 1 if wrong[p] != 1 else 2
        t = T.build(bytes(wrong), A.DNA)
        cid = self.make_claim(t, sender=self.fresh())
        before = self.der.call("credit", CH)
        self.der.call("challenge", cid, sender=CH, value=BOND)
        status, rounds = self.drive(cid, CH, t.objects, D.honest_challenger(self.out_tree))
        self.assertEqual(status, 3)
        self.assertLessEqual(rounds, 2 * self.out_tree.depth + 2)
        self.assertEqual(self.der.call("credit", CH), before + 2 * BOND)   # own bond + the claimant's
        with self.assertRaises(RuntimeError):
            self.der.call("finalize", cid)

    def test_claimant_sybil_cannot_shield_a_false_claim(self):
        """Review regression: with one dispute slot, a claimant-controlled challenger could hold the
        slot and let a false claim finalize. Now every challenger has its own dispute."""
        wrong = bytearray(self.out)
        p = R.randrange(len(wrong))
        wrong[p] = 1 if wrong[p] != 1 else 2
        t = T.build(bytes(wrong), A.DNA)
        cid = self.make_claim(t, sender=self.fresh())
        sybil = CH3
        self.der.call("challenge", cid, sender=sybil, value=BOND)
        # the sybil steers clear of the bad leaf (it picks the child the claimant likes)
        good = D.honest_challenger(self.out_tree)
        status, _ = self.drive(cid, sybil, t.objects, lambda lvl, off, kids: (good(lvl, off, kids) + 1) % len(kids))
        self.der.call("challenge", cid, sender=CH, value=BOND)          # an honest challenger still gets in
        status, _ = self.drive(cid, CH, t.objects, good)
        self.assertEqual(status, 3)

    def test_front_runner_cannot_burn_a_receipt(self):
        """Review regression: a copy of someone's claim, lost on purpose, used to block the receipt."""
        t = T.build(self.base[1000:150000], A.DNA)
        params = DV.slice_params(1000, 150000)
        attacker = self.fresh()
        cid_bad = self.der.call("claim", DV.OP_SLICE, [self.base_id], params, A.DNA, t.n, t.top, value=BOND,
                                sender=attacker)
        self.der.call("challenge", cid_bad, sender=CH3, value=BOND)
        set_time(self.evm, self.now() + RESP + 1)
        self.der.call("timeout", cid_bad, CH3, sender=CH3)               # the copy loses on purpose
        self.assertEqual(self.status(cid_bad), 3)
        cid = self.der.call("claim", DV.OP_SLICE, [self.base_id], params, A.DNA, t.n, t.top, value=BOND,
                            sender=self.fresh())                         # the honest claim is unaffected
        self.assertNotEqual(cid, cid_bad)
        set_time(self.evm, self.now() + WINDOW + 1)
        self.der.call("finalize", cid)
        self.assertEqual(self.status(cid), 2)

    def test_empty_leaf_and_deep_tops_are_refuted(self):
        """Review regression: a trailing zero-length leaf, or a top claimed deeper than any canonical
        tree of length n, used to pass every local check."""
        canon = self.out_tree
        empty = LC.encode_leaf("nuc", b"")
        objs = dict(canon.objects)
        objs[LC.leaf_hash(empty)] = empty
        node = bytes([1, canon.depth + 1, 2]) + canon.n.to_bytes(8, "big") + canon.top + (0).to_bytes(8, "big") + \
            LC.leaf_hash(empty)
        objs[K(node)] = node
        forged = T.SeqTree(A.DNA, canon.n, [], [[(K(node), canon.n)]], objs)
        cid = self.make_claim(forged, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH, value=BOND)
        status, _ = self.drive(cid, CH, objs, D.honest_challenger(canon))    # the reveal is refused
        self.assertEqual(status, 3)
        # a top whose level exceeds D(n) loses at the first reveal
        deep = bytes([1, D.max_depth(canon.n, A.DNA) + 1, 2]) + (canon.n - 1).to_bytes(8, "big") + canon.top + \
            (1).to_bytes(8, "big") + canon.top
        objs[K(deep)] = deep
        deep_t = T.SeqTree(A.DNA, canon.n, [], [[(K(deep), canon.n)]], objs)
        cid = self.make_claim(deep_t, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH, value=BOND)
        self.der.call("reveal_node", cid, CH, deep)
        self.assertEqual(self.status(cid), 3)

    def test_withheld_data_times_out(self):
        t = T.build(self.base[5:200005], A.DNA)                 # a true SLICE claim, data withheld
        objs = {h: v for h, v in t.objects.items() if h != t.top}
        cid = self.der.call("claim", DV.OP_SLICE, [self.base_id], DV.slice_params(5, 200005), A.DNA, t.n, t.top,
                            value=BOND, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH, value=BOND)
        status, _ = self.drive(cid, CH, objs, lambda lvl, off, kids: 0, params=DV.slice_params(5, 200005),
                               truth=self.base[5:200005])
        self.assertEqual(status, 3)

    def test_other_challengers_get_their_bonds_back(self):
        wrong = bytearray(self.out)
        wrong[10] = 1 if wrong[10] != 1 else 2
        t = T.build(bytes(wrong), A.DNA)
        cid = self.make_claim(t, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH, value=BOND)
        self.der.call("challenge", cid, sender=CH2, value=BOND)
        status, _ = self.drive(cid, CH, t.objects, D.honest_challenger(self.out_tree))
        self.assertEqual(status, 3)
        before = self.der.call("credit", CH2)
        self.der.call("refund", cid, sender=CH2)
        self.assertEqual(self.der.call("credit", CH2), before + BOND)
        with self.assertRaises(RuntimeError):
            self.der.call("refund", cid, sender=CH2)

    def test_wrong_length_rejected_at_claim(self):
        with self.assertRaises(RuntimeError):
            self.make_claim(self.out_tree, n=self.out_tree.n + 1, sender=self.fresh())

    def register_delta(self, recs):
        dt = RC.build_rtree(RC.KIND_DELTA, recs)
        upload(self.store, dt)
        self.store.call("register_rtree", RC.KIND_DELTA, dt.top)
        return dt

    def test_bad_delta_fraud_proofs(self):
        n0 = len(self.base)
        good = DL.to_records([DL.Edit(100, 1, b"\x01"), DL.Edit(5000, 2, b""), DL.Edit(9000, 0, b"\x02\x04")], "nuc")
        self.assertFalse(self.ops.call("delta_record_bad", self.register_delta(good).id, self.base_id, 1))
        self.assertFalse(self.ops.call("delta_record_bad", self.delta.id, self.base_id, 5))
        prot = T.build(bytes(R.randrange(1, 21) for _ in range(5000)), A.PROTEIN)
        upload(self.store, prot)
        self.store.call("register", A.PROTEIN, prot.top)
        cases = {
            "running shift": [good[0], DL.encode_record(5000, 2, 7, 0, b""), good[2]],
            "raw code outside the alphabet": [DL.encode_record(100, 1, 0, 1, b"\x20")],
            "leaf of another family": [DL.encode_record(100, 0, 0, 128, LC.encode_leaf("aa", bytes([3]) * 200))],
            "by-reference sequence of another family": [DL.encode_record(100, 0, 0, 129, prot.id)],
        }
        for why, recs in cases.items():
            dt = self.register_delta(recs)
            k = 1 if why == "running shift" else 0
            self.assertTrue(self.ops.call("delta_record_bad", dt.id, self.base_id, k), why)
        # a claim on the shift-broken delta is refuted in one call
        dt = self.register_delta(cases["running shift"])
        t = T.build(DL.apply(self.base, [DL.Edit(100, 1, b"\x01")]), A.DNA)
        n = n0 - 2 + 2                       # the last record's running shift (-2) plus its insertion
        cid = self.der.call("claim", DV.OP_APPLY, [self.base_id], dt.id, A.DNA, n, t.top, value=BOND,
                            sender=self.fresh())
        self.der.call("reject_bad_delta", cid, [self.base_id], dt.id, 1, sender=CH)
        self.assertEqual(self.status(cid), 3)

    def test_delta_past_the_end_is_rejected_at_claim(self):
        """Review regression: a last record deleting past the end of the base used to pass."""
        n0 = len(self.base)
        dt = self.register_delta([DL.encode_record(n0 - 10, 100, 0, 0, b"")])
        t = T.build(self.base[:n0 - 100], A.DNA)
        with self.assertRaises(RuntimeError):
            self.der.call("claim", DV.OP_APPLY, [self.base_id], dt.id, A.DNA, n0 - 100, t.top, value=BOND)
        self.assertTrue(self.ops.call("delta_record_bad", dt.id, self.base_id, 0))

    def test_pointer_ends_a_dispute_at_bounded_cost(self):
        """Review regression: a valid delta whose records keep one base and delete 16,500 made the
        whole-leaf APPLY check cost ~1.2B gas (above a 1B-gas block), so an honest claimant could not
        finish its last reveal. The dispute now checks only the symbols the challenger names, and the
        whole-leaf check (attestation) reads only what each gap needs after a deletion jumps away."""
        k, d = 40, 16500
        rr = random.Random(5)
        parts, eds, pos = [], [], 0
        for _ in range(k):
            parts.append(b"\x0f" + bytes(rr.choice((1, 2, 4, 8)) for _ in range(d)))
            eds.append(DL.Edit(pos + 1, d, b""))
            pos += 1 + d
        parts.append(b"\x0f" * 30000 + bytes(rr.choice((1, 2, 4, 8)) for _ in range(5000)))
        base = b"".join(parts)
        bt = T.build(base, A.DNA)
        upload(self.store, bt)
        self.store.call("register", A.DNA, bt.top)
        dt = self.register_delta(DL.to_records(eds, "nuc"))
        out = DL.apply(base, eds)
        ot = T.build(out, A.DNA)
        h, ln = ot.leaves[0]                       # 16,384 N's holding all 40 records
        self.assertTrue(self.ops.call("check_leaf_content", DV.OP_APPLY, [bt.id], dt.id, A.DNA, 0, ot.objects[h],
                                      gas=1_000_000_000))
        GAS["check_leaf_content_APPLY_40_far_deletions"] = self.ops.last_gas
        self.assertLess(self.ops.last_gas, 40 * 400_000)
        # a true claim: random challengers lose, each step well under a block
        cid = self.der.call("claim", DV.OP_APPLY, [bt.id], dt.id, A.DNA, ot.n, ot.top, value=BOND, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH, value=BOND)
        status, _ = self.drive(cid, CH, ot.objects, lambda lvl, off, kids: 0, inputs=[bt.id], params=dt.id, truth=out)
        self.assertEqual(status, 1)
        GAS["point_APPLY_far_deletions"] = GAS["point"]
        self.assertLess(GAS["point"], 3_000_000)
        # a false claim (one symbol of that leaf changed) loses to the pointer
        bad = bytearray(out)
        bad[k // 2] = 1
        wt = T.build(bytes(bad), A.DNA)
        cid = self.der.call("claim", DV.OP_APPLY, [bt.id], dt.id, A.DNA, wt.n, wt.top, value=BOND, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH, value=BOND)
        status, _ = self.drive(cid, CH, wt.objects, D.honest_challenger(ot), inputs=[bt.id], params=dt.id, truth=out)
        self.assertEqual(status, 3)

    def test_pointer_rules(self):
        """Only the challenger points, only inside the revealed leaf, and only before its deadline;
        a pointer at correct symbols, or no pointer, concedes."""
        t = self.out_tree
        cid = self.make_claim(t, sender=self.fresh())
        self.der.call("challenge", cid, sender=CH2, value=BOND)
        while self.der.call("games", cid, CH2)[4] != 6:          # walk down to a leaf
            g = self.der.call("games", cid, CH2)
            obj = t.objects[g[0]]
            if g[4] == 1:
                if obj[:1] == b"\x01" and K(obj) == g[0]:
                    self.der.call("reveal_node", cid, CH2, obj)
                else:
                    self.der.call("reveal_leaf", cid, CH2, obj, [self.base_id], self.delta.id)
            else:
                self.der.call("choose", cid, obj, 0, sender=CH2)
        g = self.der.call("games", cid, CH2)
        leaf = t.objects[g[0]]
        L = LC.leaf_length(leaf)
        with self.assertRaises(RuntimeError):                    # someone else cannot point for CH2
            self.der.call("point", cid, leaf, [self.base_id], self.delta.id, 0, 1, sender=CH)
        with self.assertRaises(RuntimeError):                    # the window must lie in the leaf
            self.der.call("point", cid, leaf, [self.base_id], self.delta.id, L - 1, 2, sender=CH2)
        with self.assertRaises(RuntimeError):
            self.der.call("point", cid, leaf, [self.base_id], self.delta.id, 0, 0, sender=CH2)
        set_time(self.evm, self.now() + RESP + 1)                # no pointer in time: the claimant wins
        self.der.call("timeout", cid, CH2)
        self.assertEqual(self.der.call("games", cid, CH2)[4], 3)
        self.assertEqual(self.status(cid), 1)

    def test_noncanonical_inline_leaf_is_refuted(self):
        """Review regression: an inline insertion encoded as N4 where N2R is canonical passed on chain
        when it held an anchor before its last symbol (the codec stopped checking at the anchor)."""
        rr = random.Random(1)
        while True:
            ins = bytes(rr.choice((1, 2, 4, 8)) for _ in range(3000))
            if any(1023 <= a < 2998 for a in S.anchors_py(ins, S.SEG["nuc"])):
                break
        n4 = bytes([LC.TAG_N4]) + len(ins).to_bytes(4, "big") + LC._pack4(ins)
        with self.assertRaises(RuntimeError):
            self.codec.call("check_leaf", n4)
        dt = self.register_delta([DL.encode_record(5000, 0, 0, DL.TAG_LEAF, n4)])
        self.assertTrue(self.ops.call("delta_record_bad", dt.id, self.base_id, 0))
        out = DL.apply(self.base, [DL.Edit(5000, 0, ins)])
        t = T.build(out, A.DNA)
        j = next(j for j, e in enumerate(t.cuts) if e > 5000)
        h, ln = t.leaves[j]
        self.assertFalse(self.ops.call("check_leaf_content", DV.OP_APPLY, [self.base_id], dt.id, A.DNA,
                                       t.cuts[j] - ln, t.objects[h]))

    def test_convert_is_immediate(self):
        top = T.build(self.base, A.DNA).top
        self.der.call("claim", DV.OP_CONVERT, [self.base_id], bytes([A.RNA]), A.RNA, len(self.base), top)
        rid = DV.receipt_id(DV.OP_CONVERT, [self.base_id], bytes([A.RNA]), T.seq_id(A.RNA, len(self.base), top))
        self.assertTrue(self.der.call("receipt_valid", rid))

    @classmethod
    def tearDownClass(cls):
        print("\nGAS", json.dumps(GAS, indent=1))


if __name__ == "__main__":
    unittest.main(verbosity=1)
