"""Canonical splices (gl1seq.splice) and splice certificates (gl1seq.certify).

The splice engine must return exactly the tree a full rebuild gives (THEORY, Theorem 5), for edits,
slices, concatenations and rearrangements, at leaf and node boundaries, inside runs without
anchors, and for all three families. Certificates must verify from their own objects alone and
must be refused when the output's content is wrong, an object is missing, or the output has the
right content but is not the canonical tree of it (THEORY, Theorem 6).
"""
import json
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from gl1seq import DNA, PROTEIN, TEXT, build  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq import tree as TR  # noqa: E402
from gl1seq.leafcodec import encode_leaf, leaf_hash  # noqa: E402

ACGT = bytes([1, 2, 4, 8])


class Gen:
    def __init__(self, seed):
        self.r = random.Random(seed)

    def rnd(self, n):
        return bytes(self.r.choice(ACGT) for _ in range(n))

    def dna(self, n):
        """Random DNA with runs of N, homopolymers and periodic repeats (anchor-free stretches)."""
        r, out = self.r, bytearray()
        while len(out) < n:
            x = r.random()
            if x < 0.82:
                out += self.rnd(r.randint(1, 40000))
            elif x < 0.88:
                out += bytes([15]) * r.randint(1, 50000)
            elif x < 0.94:
                out += bytes([r.choice(ACGT)]) * r.randint(1, 30000)
            else:
                per = self.rnd(r.randint(2, 250))
                out += per * (r.randint(1, 60000) // len(per) + 1)
        return bytes(out[:n])

    def protein(self, n):
        return bytes(self.r.randint(1, 26) for _ in range(n))

    def text(self, n):
        return bytes(self.r.randint(0x21, 0x7E) for _ in range(n))


class Store(dict):
    def add(self, codes, profile=DNA):
        t = build(codes, profile)
        self.update(t.objects)
        return t


def boundaries(t):
    """Boundaries of every level of a built tree."""
    out = []
    for lvl in t.levels:
        p, ps = 0, [0]
        for _, ln in lvl:
            p += ln
            ps.append(p)
        out.append(ps)
    return out


def expected(x, pieces):
    out = bytearray()
    for pc in pieces:
        out += pc.codes if isinstance(pc, S.Lit) else x[pc.tree][pc.start:pc.end]
    return bytes(out)


class TestSpliceEqualsBuild(unittest.TestCase):
    def check(self, store, codes_of, pieces, profile):
        r = S.splice(store.get, pieces, profile)
        want = build(expected(codes_of, pieces), profile)
        self.assertEqual((r.tree.n, r.tree.top), (want.n, want.top))
        for lvl in want.levels:          # every object of the result is new or already stored
            for h, _ in lvl:
                self.assertTrue(h in r.objects or h in store)
        return r

    def test_random_piece_tables(self):
        g = Gen(1)
        store = Store()
        for trial in range(70):
            prof = g.r.choice([DNA, DNA, DNA, PROTEIN, TEXT])
            make = {DNA: g.dna, PROTEIN: g.protein, TEXT: g.text}[prof]
            n = g.r.choice([0, 1, 1023, 1024, 1025, 16384, 16385, 60000, 300000, 900000])
            x = make(n)
            tx = store.add(x, prof)
            T = S.Tree.of(tx)
            codes_of = {T: x}
            B = boundaries(tx)

            def pos():
                ps = B[g.r.randrange(len(B))]
                p = g.r.choice(ps) + g.r.choice([0, 0, -1, 1, -15, 16, -1024, 1023])
                return max(0, min(n, p))

            kind = g.r.choice(["edit", "slice", "concat", "move"])
            if kind == "edit":
                edits, last = [], -1
                for p in sorted(pos() for _ in range(g.r.randint(1, 4))):
                    if p <= last:
                        continue
                    d = min(n - p, g.r.choice([0, 1, 7, 4096, 20000]))
                    if g.r.random() < 0.3:     # delete exactly up to a boundary of some level
                        nxt = [q for q in B[g.r.randrange(len(B))] if q > p]
                        if nxt:
                            d = nxt[0] - p
                    ins = make(g.r.choice([0, 1, 5, 1024, 17000]))
                    if d or ins:
                        edits.append((p, d, ins))
                        last = p + d
                if not edits:
                    continue
                pieces = S.edit_pieces(T, edits)
            elif kind == "slice":
                a, b = sorted((pos(), pos()))
                pieces = [S.Ref(T, a, b)]
            elif kind == "concat":
                y = make(g.r.choice([1, 999, 16384, 70000]))
                ty = S.Tree.of(store.add(y, prof))
                codes_of[ty] = y
                a = pos()
                pieces = [S.Ref(T, 0, a), S.Ref(ty, 0, ty.n), S.Ref(T, a, n)]
            else:
                cuts = sorted(pos() for _ in range(g.r.randint(2, 5)))
                bd = [0] + cuts + [n]
                parts = [(bd[i], bd[i + 1]) for i in range(len(bd) - 1)]
                g.r.shuffle(parts)
                if g.r.random() < 0.4:
                    parts.append(g.r.choice(parts))          # a duplication
                pieces = [S.Ref(T, a, b) for a, b in parts]
            with self.subTest(trial=trial, kind=kind, n=n, profile=prof):
                self.check(store, codes_of, pieces, prof)

    def test_point_edits_touch_few_objects(self):
        g = Gen(2)
        store = Store()
        x = g.rnd(3_000_000)
        T = S.Tree.of(store.add(x))
        for _ in range(20):
            p = g.r.randrange(len(x) - 1)
            alt = bytes([g.r.choice([c for c in ACGT if c != x[p]])])
            r = S.apply_edits(store.get, T, [(p, 1, alt)])
            self.assertEqual(r.tree.top, build(x[:p] + alt + x[p + 1:], DNA).top)
            self.assertLessEqual(r.stats["objects_read"], 40)     # paths + re-cut leaves, never O(n)
            self.assertLessEqual(len(r.objects), 12)

    def test_run_without_anchors(self):
        g = Gen(3)
        store = Store()
        x = g.rnd(40000) + bytes([15]) * 300000 + g.rnd(40000)
        T = S.Tree.of(store.add(x))
        for p in (100000, 200001, 339999):
            r = S.apply_edits(store.get, T, [(p, 0, b"\x0f\x0f\x0f")])
            self.assertEqual(r.tree.top, build(x[:p] + b"\x0f" * 3 + x[p:], DNA).top)
            self.assertLessEqual(len(r.objects), 12)     # re-cut leaves are identical copies

    def test_helpers(self):
        g = Gen(4)
        store = Store()
        x, y = g.dna(200000), g.dna(50000)
        tx, ty = S.Tree.of(store.add(x)), S.Tree.of(store.add(y))
        self.assertEqual(S.slice_tree(store.get, tx, 5, 150000).tree.top, build(x[5:150000], DNA).top)
        self.assertEqual(S.concat_trees(store.get, [tx, ty, tx]).tree.top, build(x + y + x, DNA).top)
        self.assertEqual(S.splice(store.get, [], DNA).tree.top, leaf_hash(encode_leaf("nuc", b"")))
        with self.assertRaises(S.SpliceError):
            S.splice(store.get, [S.Lit(b"\x10")], DNA)
        with self.assertRaises(S.SpliceError):
            S.splice(store.get, [S.Ref(tx, 0, 10), S.Lit(b"\x01")], PROTEIN)


class TestCertificates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        g = Gen(5)
        cls.g = g
        cls.store = Store()
        cls.x = g.dna(1_500_000)
        cls.tx = cls.store.add(cls.x)
        cls.T = S.Tree.of(cls.tx)

    def roundtrip(self, cert):
        return json.loads(json.dumps(cert))

    def test_valid_certificates_verify_alone(self):
        g, T, n = self.g, self.T, self.T.n
        y = g.dna(70000)
        ty = S.Tree.of(self.store.add(y))
        cases = [
            S.edit_pieces(T, [(700000, 1, b"\x02"), (900000, 30, b"")]),
            [S.Ref(T, 12345, 1234567)],
            [S.Ref(T, 0, n), S.Ref(ty, 0, ty.n)],
            [S.Ref(T, 0, 500000), S.Ref(T, 1000000, n), S.Ref(T, 500000, 1000000)],
            [S.Ref(T, 0, n)],
            [S.Lit(b"\x01\x02\x04\x08" * 600)],
        ]
        for pieces in cases:
            r, cert = C.splice_certified(self.store.get, pieces, DNA)
            s = C.verify_certificate(self.roundtrip(cert))
            self.assertEqual(s["output"], "0x" + r.tree.id.hex())
            if pieces[0] != S.Lit(b"\x01\x02\x04\x08" * 600):
                self.assertLess(s["bytes"], 60000)     # near the seams only, whatever n

    def test_every_object_is_needed(self):
        r, cert = C.splice_certified(self.store.get, S.edit_pieces(self.T, [(600001, 2, b"\x08")]), DNA)
        for key in ("nodes", "leaves"):
            for j in range(len(cert[key])):
                c2 = self.roundtrip(cert)
                del c2[key][j]
                with self.assertRaises(C.CertError):
                    C.verify_certificate(c2)

    def test_wrong_content_is_refused(self):
        pieces = S.edit_pieces(self.T, [(800000, 1, b"\x04" if self.x[800000] != 4 else b"\x08")])
        r, cert = C.splice_certified(self.store.get, pieces, DNA)
        # the same certificate claiming the input itself (or a different literal) is refused
        bad = self.roundtrip(cert)
        bad["output"] = {"n": self.T.n, "top": "0x" + self.T.top.hex()}
        bad["nodes"] = cert["nodes"] + ["0x" + self.tx.objects[self.T.top].hex()]
        with self.assertRaises(C.CertError):
            C.verify_certificate(bad)
        bad = self.roundtrip(cert)
        bad["pieces"][1] = {"letters": "N"}
        with self.assertRaises(C.CertError):
            C.verify_certificate(bad)
        bad = self.roundtrip(cert)
        bad["pieces"][2]["start"] += 1
        with self.assertRaises(C.CertError):
            C.verify_certificate(bad)

    def _forged(self, leaves):
        """A tree over the given leaf items, grouped canonically above level 0."""
        objs = {}
        levels = TR.build_levels(list(leaves), objs)
        top = levels[-1][0][0]
        return objs, S.Tree(DNA, sum(ln for _, ln in leaves), top)

    def test_right_content_wrong_tree_is_refused(self):
        g = self.g
        y = g.rnd(100000)
        ty = self.store.add(y)
        # CONCAT that keeps x's last leaf instead of re-cutting it: right content, not canonical
        objs, forged = self._forged(list(self.tx.leaves) + list(ty.leaves))
        canon = build(self.x + y, DNA)
        self.assertNotEqual(forged.top, canon.top)
        pieces = [S.Ref(self.T, 0, self.T.n), S.Ref(S.Tree.of(ty), 0, ty.n)]
        cert = C.certify(self.store.get, pieces, S.Tree.of(canon), canon.objects)
        C.verify_certificate(cert)
        everything = dict(self.store)
        everything.update(objs)
        with self.assertRaises(C.CertError):
            C.certify(everything.get, pieces, forged)
        # a leaf split where no anchor is: right content, invalid cut
        h0, l0 = self.tx.leaves[0]
        codes = self.x[:l0]
        a, b = encode_leaf("nuc", codes[:500]), encode_leaf("nuc", codes[500:])
        split = [(leaf_hash(a), 500), (leaf_hash(b), l0 - 500)] + list(self.tx.leaves[1:])
        objs, forged = self._forged(split)
        everything.update(objs)
        everything[leaf_hash(a)], everything[leaf_hash(b)] = a, b
        with self.assertRaises(C.CertError):
            C.certify(everything.get, [S.Ref(self.T, 0, self.T.n)], forged)
        # an extra level: the canonical top under a node with one child
        node = TR.encode_node(self.tx.depth + 1, [(self.T.top, self.T.n)])
        everything[TR.K(node)] = node
        with self.assertRaises(C.CertError):
            C.certify(everything.get, [S.Ref(self.T, 0, self.T.n)], S.Tree(DNA, self.T.n, TR.K(node)))

    def test_letters_and_profiles(self):
        r, cert = C.splice_certified(self.store.get, [S.Ref(self.T, 0, 100), S.Lit(b"\x0f\x00\x05")], DNA)
        self.assertEqual(cert["pieces"][1]["letters"], "N-R")
        C.verify_certificate(cert)
        bad = self.roundtrip(cert)
        bad["pieces"][1]["letters"] = "n-r"
        with self.assertRaises(C.CertError):
            C.verify_certificate(bad)
        store = Store()
        t = store.add(b"Hello,World!" * 500, TEXT)
        r, cert = C.splice_certified(store.get, [S.Ref(S.Tree.of(t), 0, 12), S.Lit(b"abc")], TEXT)
        self.assertEqual(C.verify_certificate(cert)["n"], 15)

    def test_work_bound(self):
        r, cert = C.splice_certified(self.store.get, [S.Lit(self.x[:200000])], DNA)
        with self.assertRaises(C.CertError):
            C.verify_certificate(cert, max_symbols=100000)


class TestSelfCertificationBoundary(unittest.TestCase):
    """THEORY, Theorem 2(b): with the anchor function of SPEC §4 (k = 16) and Lmin < 16, a leaf's
    canonicality needs exactly 16 - Lmin symbols before it. For every Lmin from 1 to 15, x and x'
    differ only at q = s - (16 - Lmin) (A in x, C in x'), share the forced boundary s = Lmax, and
    the Lmin-symbol segment at s is canonical in x and not in x', though they agree from q + 1 on.
    The witnesses (u, y) were found by searching the 15 free symbols of the deciding window."""

    WITNESSES = {1: ("GTGATCCTACAACT", "A"), 2: ("ACGCGGTTTATAG", "CT"), 3: ("GGGGTCCATTTG", "TAT"),
                 4: ("TCAATAGCCTG", "ACGT"), 5: ("GTTAGCGAGA", "TCGGC"), 6: ("GTAATCGAA", "TGCAGC")}
    WITNESSES.update({lmin: ("A" * (15 - lmin), "A" * (lmin - 7) + "CAAATTT") for lmin in range(7, 16)})

    def test_context_is_necessary_for_every_lmin_below_k(self):
        from gl1seq.alphabet import FAMILY_NUC, normalize
        from gl1seq.segment import SEG, SegParams, anchors_py, cuts_from_anchors
        p0 = SEG[FAMILY_NUC]
        s = p0.lmax
        for lmin, (u, y) in sorted(self.WITNESSES.items()):
            p = SegParams(FAMILY_NUC, p0.bits, p0.k, lmin, p0.lmax, p0.tau, p0.sigma)
            c = p0.k - lmin
            self.assertEqual(len(u), c - 1)
            self.assertEqual(len(y), lmin)
            tail = "ACGTTGCAACGTTGCA" * 2
            x = normalize("A" * (s - c) + "A" + u + y + tail, DNA)[0]
            xp = normalize("A" * (s - c) + "C" + u + y + tail, DNA)[0]
            diff = [i for i in range(len(x)) if x[i] != xp[i]]
            self.assertEqual(diff, [s - c])                 # agree on [s - c + 1, end)
            cx = cuts_from_anchors(len(x), anchors_py(x, p), p)
            cxp = cuts_from_anchors(len(xp), anchors_py(xp, p), p)
            self.assertEqual((cx[0], cxp[0]), (s, s), lmin)  # common forced boundary at Lmax
            self.assertIn(s + lmin, cx, lmin)               # [s, s + Lmin) is canonical in x
            self.assertNotIn(s + lmin, cxp, lmin)           # ... and not in x'
        # with Lmin = k (and for the v3 parameters, Lmin = 1024 >= 16) no context is needed:
        self.assertGreaterEqual(SEG[FAMILY_NUC].lmin, SEG[FAMILY_NUC].k)


if __name__ == "__main__":
    unittest.main()
