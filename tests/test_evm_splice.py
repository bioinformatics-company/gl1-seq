"""EVM: splice certificates on chain (GsqSplice).

A registered sequence is the canonical tree of its content (GsqStore verifies on write), so a
receipt for SLICE, CONCAT or APPLY whose output is registered holds iff the output's content is the
concatenation of the op's piece table. GsqSplice checks that relation from the seams. Every case is
also run through the Python reference (gl1seq.certify) on the same statement, reading the same
objects (what the store holds) and treating only registered ids as known, and the two must agree.
"""
import json
import os
import random
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from evmtools import deploy  # noqa: E402  (skips the module without the EVM tools)
from test_evm_store import deploy_with  # noqa: E402
from gl1seq import alphabet as A  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq import tree as T  # noqa: E402

R = random.Random(14)
GAS = {}
CONTRACTS = os.path.join(HERE, "..", "contracts")
ACGT = (1, 2, 4, 8)


def rnd(n, alphabet=ACGT):
    return bytes(R.choice(alphabet) for _ in range(n))


def snv(base, p):
    return DL.Edit(p, 1, bytes([R.choice([c for c in ACGT if c != base[p]])]))


class TestSpliceEVM(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.codec = deploy(os.path.join(CONTRACTS, "GsqCodec.vy"))
        evm = cls.codec.evm
        cls.store = deploy_with(evm, "GsqStore.vy", ["address"], [cls.codec.addr])
        cls.spl = deploy_with(evm, "GsqSplice.vy", ["address", "address"], [cls.codec.addr, cls.store.addr])
        cls.objs, cls.seqs, cls.deltas = {}, {}, {}
        # x: 2 Mb of DNA (depth 3) with features the codecs and the walk must handle: a run of N (an
        # anchor-free stretch of N2R leaves holding one run each), a stretch dense in IUPAC codes
        # (N4 leaves), sparse IUPAC codes (N2R leaves with a few runs) and a homopolymer run
        x = bytearray(rnd(2_000_000))
        x[300_000:340_000] = bytes([15]) * 40_000
        x[600_000:606_000] = rnd(6_000, tuple(range(1, 16)))
        for p in R.sample(range(900_000, 1_000_000), 40):
            x[p] = R.choice((3, 5, 6, 9, 10, 12, 15))
        x[1_400_000:1_430_000] = bytes([4]) * 30_000
        cls.x = bytes(x)
        cls.y = rnd(350_000)                         # for concatenations
        cls.z = rnd(9_000)                           # a long insertion, inserted by reference
        cls.prot = bytes(R.randint(1, 25) for _ in range(60_000))
        cls.text = bytes(R.randint(0x21, 0x7E) for _ in range(50_000))
        cls.tx = cls.reg(cls.x)
        cls.ty = cls.reg(cls.y)
        cls.tz = cls.reg(cls.z)
        cls.tp = cls.reg(cls.prot, A.PROTEIN)
        cls.tt = cls.reg(cls.text, A.TEXT)
        assert cls.tx.depth >= 3 and cls.ty.depth >= 2, (cls.tx.depth, cls.ty.depth)

    # ------------------------------------------------------------------ chain and Python model
    @classmethod
    def put(cls, t):
        """Upload the objects of a sequence tree or record tree the store does not hold yet."""
        first = list(dict.fromkeys(t.objects[h] for h, _ in t.levels[0] if h not in cls.objs))
        fn = "put_pages" if first and first[0][:1] == b"\x10" else "put_leaves"
        for i in range(0, len(first), 64):
            cls.store.call(fn, first[i:i + 64])
        for lvl in t.levels[1:]:
            nodes = list(dict.fromkeys(t.objects[h] for h, _ in lvl if h not in cls.objs))
            for i in range(0, len(nodes), 200):
                cls.store.call("put_nodes", nodes[i:i + 200])
        cls.objs.update(t.objects)

    @classmethod
    def reg(cls, codes, profile=A.DNA):
        t = T.build(codes, profile)
        cls.put(t)
        sid = cls.store.call("register", profile, t.top)
        assert sid == t.id
        cls.seqs[sid] = S.Tree(profile, t.n, t.top)
        return t

    @classmethod
    def reg_delta(cls, records):
        dt = RC.build_rtree(RC.KIND_DELTA, records)
        cls.put(dt)
        rid = cls.store.call("register_rtree", RC.KIND_DELTA, dt.top)
        assert rid == dt.id
        cls.deltas[rid] = list(records)
        return rid

    def py_pieces(self, pieces, out_id):
        """The Python verifier on the same statement: only registered ids are known (the on-chain
        rule), objects are read from what the store holds."""
        if out_id not in self.seqs:
            return False
        try:
            C.certify(self.objs.get, pieces, self.seqs[out_id])
            return True
        except (C.CertError, S.SpliceError):
            return False

    def py_attest(self, op, inputs, params, out_id):
        if any(i not in self.seqs for i in inputs):
            return False
        recs = self.deltas.get(bytes(params)) if op == DV.OP_APPLY else None
        try:
            pieces = C.receipt_pieces(op, [self.seqs[i] for i in inputs], params, recs, self.seqs)
        except C.CertError:
            return False
        return self.py_pieces(pieces, out_id)

    def attest(self, op, inputs, params, out_id, expect, label=None):
        """attest on chain and the Python verifier must both give `expect`."""
        try:
            rid = self.spl.call("attest", op, inputs, params, out_id)
            chain = True
            gas = self.spl.last_gas
        except RuntimeError:
            chain = False
        py = self.py_attest(op, inputs, params, out_id)
        self.assertEqual((chain, py), (expect, expect), label)
        if chain:
            self.assertEqual(rid, DV.receipt_id(op, inputs, params, out_id), label)
            self.assertTrue(self.spl.call("certified", rid))
            if label:
                GAS["attest " + label] = gas
        return chain

    def verify(self, profile, out_id, pieces, literals, expect, label=None):
        """verify_pieces (False or a revert both refuse) and the Python verifier must agree."""
        chain_pieces, py = [], []
        for pc in pieces:              # (sid, start, end) is a range, (start, end) a literal range
            if len(pc) == 3:
                sid, a, b = pc
                chain_pieces.append((0, sid, a, b))
                py.append(S.Ref(self.seqs[sid], a, b) if sid in self.seqs else None)
            else:
                a, b = pc
                chain_pieces.append((1, b"\0" * 32, a, b))
                py.append(S.Lit(literals[a:b]))
        try:
            chain = self.spl.call("verify_pieces", profile, out_id, chain_pieces, literals)
            gas = self.spl.last_gas
        except RuntimeError:
            chain = False
        pyok = None not in py and out_id in self.seqs and self.seqs[out_id].profile == profile and \
            self.py_pieces(py, out_id)
        self.assertEqual((chain, pyok), (expect, expect), label)
        if chain and label:
            GAS["verify_pieces " + label] = gas
        return chain

    def output(self, codes, profile=A.DNA):
        return self.reg(codes, profile).id

    def apply_case(self, edits, label=None, base=None, expect=True, by_ref=None, family="nuc", profile=A.DNA):
        base = self.x if base is None else base
        tb = T.build(base, profile) if base is not self.x else self.tx
        edits = DL.canonicalize(edits, len(base))
        rid = self.reg_delta(DL.to_records(edits, family, by_ref=by_ref))
        out = self.output(DL.apply(base, edits), profile)
        self.attest(DV.OP_APPLY, [tb.id], rid, out, expect, label)
        return rid, out

    # ------------------------------------------------------------------ APPLY
    def test_apply_point_edits(self):
        x = self.x
        self.apply_case([snv(x, 777_777)], "SNV")
        self.apply_case([DL.Edit(1_100_001, 1, b"")], "1-bp deletion")
        self.apply_case([DL.Edit(1_200_003, 0, rnd(5))], "5-bp insertion")
        self.apply_case([DL.Edit(1_300_007, 20, b"")], "20-bp deletion")
        self.apply_case([DL.Edit(1_500_011, 0, rnd(20))], "20-bp insertion")
        self.apply_case([DL.Edit(1_600_013, 3, rnd(7))], "3-bp replaced by 7")
        self.apply_case([snv(x, 0)])                                    # first and last symbols
        self.apply_case([snv(x, len(x) - 1)])
        self.apply_case([DL.Edit(len(x) - 10, 10, b"")])                # delete the tail
        self.apply_case([DL.Edit(0, 0, rnd(3))])                        # insert at the start
        self.apply_case([DL.Edit(len(x), 0, rnd(3))])                   # append

    def test_apply_insertions_of_every_record_kind(self):
        for n, label in ((1, "insertion of 1 (raw)"), (127, "insertion of 127 (raw)"),
                         (128, "insertion of 128 (inline leaf)"), (1000, "insertion of 1000 (inline leaf)"),
                         (4000, "insertion of 4000 (inline leaf)")):
            self.apply_case([DL.Edit(1_700_000 + n, 0, rnd(n))], label)
        ids = {bytes(self.z): self.tz.id}
        self.apply_case([DL.Edit(1_800_000, 2, self.z)], "insertion of 9000 (by reference)", by_ref=ids.get)
        # an insertion that is not ACGT: IUPAC codes, inline (N2R with runs) and raw
        self.apply_case([DL.Edit(950_000, 0, rnd(2000, tuple(range(16))))])
        self.apply_case([DL.Edit(950_001, 1, rnd(30, tuple(range(16))))])

    def test_apply_deletions_at_leaf_boundaries(self):
        cuts = self.tx.cuts
        j = len(cuts) // 2
        a, b = cuts[j], cuts[j + 2]
        self.apply_case([DL.Edit(a, b - a, b"")], "deletion of two whole leaves")
        self.apply_case([DL.Edit(cuts[j + 5] - 100, 100, b"")])         # ending at a cut
        self.apply_case([DL.Edit(cuts[j + 7], 100, b"")])               # starting at a cut
        self.apply_case([DL.Edit(cuts[j + 9], 0, rnd(50))])             # inserting at a cut
        # deletion of a whole level-1 node's span (a boundary of every level below it)
        lvl1 = self.tx.levels[1]
        off = sum(ln for _, ln in lvl1[:3])
        self.apply_case([DL.Edit(off, lvl1[3][1], b"")])

    def test_apply_several_edits(self):
        x = self.x
        ps = sorted(R.sample(range(10, len(x) - 10), 10))
        self.apply_case([snv(x, p) for p in ps], "10 scattered SNVs")
        eds = []
        for p in sorted(R.sample(range(10, len(x) - 50), 8)):
            eds.append(R.choice([snv(x, p), DL.Edit(p, R.randint(1, 30), b""), DL.Edit(p, 0, rnd(R.randint(1, 40)))]))
        self.apply_case(eds, "8 mixed edits")
        # dense edits within one leaf, and edits close to each other across a leaf boundary
        c = self.tx.cuts[100]
        self.apply_case([snv(x, c - 3), DL.Edit(c - 1, 2, b""), DL.Edit(c + 2, 0, b"\x01\x02"), snv(x, c + 9)])

    def test_apply_in_special_regions(self):
        x = self.x
        self.apply_case([DL.Edit(320_000, 0, b"\x0f\x0f\x0f")], "insertion in a run of N")
        self.apply_case([DL.Edit(310_000, 5, b"")])                     # deletion inside the N run
        self.apply_case([DL.Edit(339_990, 20, rnd(4))])                 # across the run's end
        self.apply_case([DL.Edit(603_000, 4, b"")], "deletion in an IUPAC-dense stretch (N4 leaves)")
        self.apply_case([DL.Edit(603_100, 0, rnd(300))])                # ACGT into N4 leaves
        p = next(p for p in range(900_000, 1_000_000) if x[p] not in ACGT)
        self.apply_case([DL.Edit(p - 2, 5, rnd(3))])                    # around a sparse IUPAC code
        self.apply_case([DL.Edit(1_415_000, 0, b"\x04" * 9)])           # inside a homopolymer run

    def test_apply_empty_delta_and_identity(self):
        rid = self.reg_delta([])
        self.attest(DV.OP_APPLY, [self.tx.id], rid, self.tx.id, True, "empty delta (output = input)")
        self.attest(DV.OP_SLICE, [self.tx.id], DV.slice_params(0, self.tx.n), self.tx.id, True,
                    "whole slice (output = input)")

    def test_apply_protein_and_text(self):
        p = self.prot
        eds = [DL.Edit(30_000, 1, b"\x05"), DL.Edit(45_000, 0, bytes(R.randint(1, 25) for _ in range(700)))]
        rid = self.reg_delta(DL.to_records(eds, "aa"))
        out = self.output(DL.apply(p, eds), A.PROTEIN)
        self.attest(DV.OP_APPLY, [self.tp.id], rid, out, True, "protein SNV + 700-residue insertion")
        out = self.output(self.text[1234:45678], A.TEXT)
        self.attest(DV.OP_SLICE, [self.tt.id], DV.slice_params(1234, 45678), out, True, "text slice")

    # ------------------------------------------------------------------ SLICE and CONCAT
    def test_slices(self):
        x, n = self.x, len(self.x)
        for a, b, label in ((1_000_003, 1_000_103, "slice 100"), (500_000, 550_000, "slice 50 kb"),
                            (123_457, 1_623_457, "slice 1.5 Mb"), (0, 1_000_000, "slice of a prefix"),
                            (1_000_000, n, "slice of a suffix"), (310_000, 330_000, None),
                            (self.tx.cuts[40], self.tx.cuts[60], None), (5, 10, None)):
            out = self.output(x[a:b])
            self.attest(DV.OP_SLICE, [self.tx.id], DV.slice_params(a, b), out, True, label)
        empty = self.output(b"")
        self.attest(DV.OP_SLICE, [self.tx.id], DV.slice_params(777, 777), empty, True)

    def test_concats(self):
        x, y = self.x, self.y
        out = self.output(x + y)
        self.attest(DV.OP_CONCAT, [self.tx.id, self.ty.id], b"", out, True, "concat of 2 (2 Mb + 350 kb)")
        out = self.output(y + x + y)
        self.attest(DV.OP_CONCAT, [self.ty.id, self.tx.id, self.ty.id], b"", out, True, "concat of 3")
        tiny = self.reg(b"\x01\x02\x04\x08\x0f")            # a one-leaf input of 5 codes (10 bytes)
        out = self.output(y + b"\x01\x02\x04\x08\x0f")
        self.attest(DV.OP_CONCAT, [self.ty.id, tiny.id], b"", out, True, "concat with a tiny sequence")

    # ------------------------------------------------------------------ verify_pieces
    def test_rearrangements(self):
        x, sx, n = self.x, self.tx.id, len(self.x)
        a, c, d = 400_001, 1_100_003, 1_250_007
        out = self.output(x[:a] + x[c:d] + x[a:c] + x[d:])
        self.verify(A.DNA, out, [(sx, 0, a), (sx, c, d), (sx, a, c), (sx, d, n)], b"", True, "translocation")
        out2 = self.output(x[:d] + x[c:d] + x[d:])
        self.verify(A.DNA, out2, [(sx, 0, d), (sx, c, d), (sx, d, n)], b"", True, "tandem duplication")
        lits = bytes([1, 2, 4, 8, 15, 3]) * 50
        out3 = self.output(x[:a] + lits[:100] + self.y[5:200_000] + lits[100:] + x[a:])
        self.verify(A.DNA, out3, [(sx, 0, a), (0, 100), (self.ty.id, 5, 200_000), (100, len(lits)), (sx, a, n)],
                    lits, True, "pieces with literals and two inputs")
        self.verify(A.DNA, sx, [(sx, 0, n)], b"", True, "identity")
        # refusals: a translocation claimed in the wrong order, off by one, a missing or extra
        # piece, a wrong literal, a literal that is not a nucleotide code, another profile
        self.verify(A.DNA, out, [(sx, 0, a), (sx, a, c), (sx, c, d), (sx, d, n)], b"", False)
        self.verify(A.DNA, out, [(sx, 0, a), (sx, c + 1, d + 1), (sx, a, c), (sx, d, n)], b"", False)
        self.verify(A.DNA, out, [(sx, 0, a), (sx, c, d), (sx, a, c)], b"", False)
        self.verify(A.DNA, out2, [(sx, 0, d), (sx, c, d), (sx, d, n), (sx, 0, 1)], b"", False)
        bad = bytearray(lits)
        bad[150] = 8 if bad[150] != 8 else 4
        self.verify(A.DNA, out3, [(sx, 0, a), (0, 100), (self.ty.id, 5, 200_000), (100, len(lits)), (sx, a, n)],
                    bytes(bad), False)
        bad[150] = 0x41
        self.verify(A.DNA, out3, [(sx, 0, a), (0, 100), (self.ty.id, 5, 200_000), (100, len(lits)), (sx, a, n)],
                    bytes(bad), False)
        self.verify(A.RNA, out, [(sx, 0, a), (sx, c, d), (sx, a, c), (sx, d, n)], b"", False)

    # ------------------------------------------------------------------ refusals
    def test_wrong_outputs_are_refused(self):
        x, sx = self.x, self.tx.id
        p = 1_234_567
        e1 = snv(x, p)
        rid = self.reg_delta(DL.to_records([e1], "nuc"))
        out = DL.apply(x, [e1])                                           # the true output
        other = self.output(DL.apply(x, [snv(x, p + 1)]))                 # registered, other content
        self.attest(DV.OP_APPLY, [sx], rid, other, False)
        self.attest(DV.OP_APPLY, [sx], rid, sx, False)                    # the input itself
        ot = T.build(out, A.DNA)
        self.attest(DV.OP_APPLY, [sx], rid, ot.id, False)                 # canonical, not registered
        # right content, but not the canonical tree (the first leaf split where no anchor is): the
        # store accepts both halves as last leaves, but no node can hold the first one inside
        h0, l0 = ot.leaves[0]
        halves = [LC.encode_leaf("nuc", out[:500]), LC.encode_leaf("nuc", out[500:l0])]
        objs = {}
        levels = T.build_levels([(LC.leaf_hash(halves[0]), 500), (LC.leaf_hash(halves[1]), l0 - 500)] +
                                list(ot.leaves[1:]), objs)
        self.store.call("put_leaves", halves)
        with self.assertRaises(RuntimeError):
            self.store.call("put_node", objs[levels[1][0][0]])
        self.attest(DV.OP_APPLY, [sx], rid, T.seq_id(A.DNA, len(out), levels[-1][0][0]), False)
        # an output of another profile (same codes, RNA), then the true output once registered
        rna = self.output(out, A.RNA)
        self.attest(DV.OP_APPLY, [sx], rid, rna, False)
        self.attest(DV.OP_APPLY, [sx], rid, self.output(out), True)

    def test_wrong_params_are_refused(self):
        x, sx, n = self.x, self.tx.id, len(self.x)
        out = self.output(x[1000:2000])
        self.attest(DV.OP_SLICE, [sx], DV.slice_params(1000, 2000), out, True)
        self.attest(DV.OP_SLICE, [sx], DV.slice_params(1001, 2001), out, False)      # another range
        self.attest(DV.OP_SLICE, [sx], DV.slice_params(1000, 2000)[:15], out, False)  # 15 bytes
        self.attest(DV.OP_SLICE, [sx], DV.slice_params(1000, 2000) + b"\0", out, False)
        self.attest(DV.OP_SLICE, [sx], DV.slice_params(n - 5, n + 995), out, False)  # past the end
        self.attest(DV.OP_SLICE, [sx, sx], DV.slice_params(1000, 2000), out, False)  # two inputs
        cat = self.output(x + self.y)
        self.attest(DV.OP_CONCAT, [sx, self.ty.id], b"\x00", cat, False)            # params given
        self.attest(DV.OP_CONCAT, [self.ty.id, sx], b"", cat, False)                # wrong order
        self.attest(DV.OP_CONCAT, [sx, self.ty.id, self.tz.id], b"", cat, False)    # one more
        self.attest(DV.OP_CONCAT, [sx, self.tp.id], b"", cat, False)                # other profile
        self.attest(DV.OP_REVCOMP, [sx], b"", out, False)                           # no piece table
        # APPLY: a delta that is not registered, a record tree of another kind, a short id
        ed = snv(x, 4242)
        recs = DL.to_records([ed], "nuc")
        dt = RC.build_rtree(RC.KIND_DELTA, recs)
        out = self.output(DL.apply(x, [ed]))
        self.attest(DV.OP_APPLY, [sx], dt.id, out, False)
        mp = RC.build_rtree(RC.KIND_MAP, [RC.map_record(b"k", b"v")])
        self.put(mp)
        self.store.call("register_rtree", RC.KIND_MAP, mp.top)
        self.attest(DV.OP_APPLY, [sx], mp.id, out, False)
        rid = self.reg_delta(recs)
        self.attest(DV.OP_APPLY, [sx], rid[:31], out, False)
        self.attest(DV.OP_APPLY, [sx], rid, out, True)

    def test_bad_deltas_are_refused(self):
        x, sx, n = self.x, self.tx.id, len(self.x)
        prot_id = self.tp.id
        base_out = self.output(DL.apply(x, [DL.Edit(5000, 1, b"\x01")]))
        e = DL.encode_record
        cases = {
            "raw code outside the alphabet": ([e(5000, 1, 0, 1, b"\x10")], None),
            "inline leaf of another family": ([e(5000, 1, 0, 128, LC.encode_leaf("aa", bytes([3]) * 200))], None),
            "non-canonical inline leaf": ([e(5000, 1, 0, 128, bytes([LC.TAG_N4]) + (200).to_bytes(4, "big")
                                            + LC._pack4(rnd(200)))], None),
            "inline leaf below 128 codes": ([e(5000, 1, 0, 128, LC.encode_leaf("nuc", rnd(100)))], None),
            "by-reference insertion of a protein": ([e(5000, 1, 0, 129, prot_id)], None),
            "by-reference insertion of an unregistered id": ([e(5000, 1, 0, 129, b"\x42" * 32)], None),
            "by-reference insertion of 4000 codes or fewer": ([e(5000, 1, 0, 129, self.output(rnd(3000)))], None),
            "overlapping records": ([e(5000, 10, 0, 0, b""), e(5005, 1, -10, 1, b"\x01")], None),
            "touching records": ([e(5000, 5, 0, 0, b""), e(5005, 1, -5, 1, b"\x01")], None),
            "wrong shift_before": ([e(5000, 1, 0, 1, b"\x01"), e(9000, 2, 3, 0, b"")], None),
            "non-zero first shift": ([e(5000, 1, 1, 1, b"\x01")], None),
            "no-op record": ([e(5000, 0, 0, 0, b"")], None),
            "record past the end of the base": ([e(n - 3, 5, 0, 0, b"")], None),
            "raw length mismatch": ([e(5000, 1, 0, 2, b"\x01")], None),
            "unknown tag": ([e(5000, 1, 0, 130, b"\x01")], None),
            "non-minimal varint": ([(5000).to_bytes(5, "big") + b"\x81\x00" + b"\x00\x01\x01"], None),
        }
        for why, (recs, _) in cases.items():
            rid = self.reg_delta(recs)
            # the output these records would claim if they were read leniently
            self.attest(DV.OP_APPLY, [sx], rid, base_out, False, None)
        # a valid delta with the same effect is certified
        rid = self.reg_delta([e(5000, 1, 0, 1, b"\x01")])
        self.attest(DV.OP_APPLY, [sx], rid, base_out, True)

    def test_bounds(self):
        """A delta of more than MAXREC records is refused (it stays optimistic); MAXREC is fine."""
        x, sx = self.x, self.tx.id
        ps = sorted(R.sample(range(10, len(x) - 10), 65))
        eds = [snv(x, p) for p in ps]
        rid = self.reg_delta(DL.to_records(eds, "nuc"))
        out = self.output(DL.apply(x, eds))
        with self.assertRaises(RuntimeError):
            self.spl.call("attest", DV.OP_APPLY, [sx], rid, out)
        self.apply_case(eds[:64], "64 scattered SNVs")

    @classmethod
    def tearDownClass(cls):
        print("\nGAS", json.dumps(GAS, indent=1))


if __name__ == "__main__":
    unittest.main(verbosity=1)
