"""Core tests: codecs, hashing, anchors, trees, proofs, incremental edits."""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import alphabet as A
from gl1seq import leafcodec as LC
from gl1seq import segment as S
from gl1seq import tree as T
from gl1seq import proof as P
from gl1seq._keccak import keccak256 as keccak_pure
from gl1seq.hashing import keccak256, mix64

R = random.Random(20261023)


def rand_dna(n, amb=0.0, rng=R):
    out = []
    for _ in range(n):
        if amb and rng.random() < amb:
            out.append(rng.choice("NNNNRYKMSWBDHV-"))
        else:
            out.append(rng.choice("ACGT"))
    return "".join(out)


def rand_prot(n, rng=R):
    return "".join(rng.choice(A.AA_LETTERS[1:21]) for _ in range(n))


class TestHashing(unittest.TestCase):
    def test_keccak_known(self):
        self.assertEqual(keccak256(b"").hex(),
                         "c5d2460186f7233c927e7db2dcc703c0e500b653ca82273b7bfad8045d85a470")

    def test_keccak_pure_matches(self):
        for n in list(range(0, 300)) + [1000, 5000]:
            data = bytes(R.getrandbits(8) for _ in range(n))
            self.assertEqual(keccak_pure(data), keccak256(data), n)

    def test_mix64_bijective_sample(self):
        seen = {mix64(i) for i in range(100000)}
        self.assertEqual(len(seen), 100000)


class TestNormalize(unittest.TestCase):
    def test_basic(self):
        codes, mask = A.normalize("ac gT\nNn", A.DNA)
        self.assertEqual(A.render(codes, A.DNA), "ACGTNN")
        self.assertEqual(mask, [(0, 3), (5, 1)])

    def test_rejects_unicode_and_controls(self):
        for bad in ["ACGTſ", "ß", "AC\x0cGT", "AC\x00GT", "ACXGT"]:
            with self.assertRaises(A.NormalizationError):
                A.normalize(bad, A.DNA)

    def test_rna_dna_share_codes(self):
        d, _ = A.normalize("ACGT", A.DNA)
        r, _ = A.normalize("ACGU", A.RNA)
        self.assertEqual(d, r)
        self.assertEqual(A.render(r, A.RNA), "ACGU")

    def test_complement(self):
        codes, _ = A.normalize("ACGTRYKMSWBDHVN-", A.DNA)
        comp = bytes(A.COMPLEMENT_TABLE[c] for c in codes)
        self.assertEqual(A.render(comp, A.DNA), "TGCAYRMKSWVHDBN-")

    def test_fasta_names_end_at_ascii_whitespace(self):
        # as samtools faidx, minimap2 and BWA name sequences (and the Go, C++ and JavaScript ports)
        import tempfile
        from gl1seq.fasta import read_fasta_full
        text = (b"junk\n>chr1  AC:CM000663.2  LN:9\nACG\n>t1\tdesc\r\nA\n>t2\x0bx\nC\n>t3\x0cy\nG\n"
                b">t4\rz\nT\n>t5\x1cno\nA\n>\nN\n")
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "h.fa")
            with open(p, "wb") as f:
                f.write(text)
            got = [(n, desc, raw) for n, desc, raw in read_fasta_full(p)]
        self.assertEqual(got, [("chr1", " AC:CM000663.2  LN:9", b"ACG"), ("t1", "desc", b"A"), ("t2", "x", b"C"),
                               ("t3", "y", b"G"), ("t4", "z", b"T"), ("t5\x1cno", "", b"A"), ("seq", "", b"N")])
        # stripped first; each byte >= 0x80 is one U+FFFD (a UTF-8 no-break space does not end a name)
        text = b">  \tlead d \n" + b"A\n>chr\xc3\xa9 x\nC\n>u\xc2\xa0v\nG\n> \t \r\nT\n"
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "h.fa")
            with open(p, "wb") as f:
                f.write(text)
            got = [(n, desc) for n, desc, _ in read_fasta_full(p)]
        self.assertEqual(got, [("lead", "d"), ("chr��", "x"), ("u��v", ""), ("seq", "")])


class TestLeafCodec(unittest.TestCase):
    def roundtrip(self, fam, codes):
        leaf = LC.encode_leaf(fam, codes)
        f2, c2 = LC.decode_leaf(leaf)
        self.assertEqual((f2, c2), (fam, codes))
        for i in range(0, len(codes), max(1, len(codes) // 37)):
            self.assertEqual(LC.leaf_symbol(leaf, i), codes[i])
        return leaf

    def test_nuc_roundtrip_and_choice(self):
        for n in list(range(0, 40)) + [100, 1023, 1024, 4097, 16384]:
            for amb in (0.0, 0.01, 0.3, 1.0):
                codes, _ = A.normalize(rand_dna(n, amb), A.DNA)
                leaf = self.roundtrip(A.FAMILY_NUC, codes)
                runs = LC.nuc_runs(codes)
                size2 = 7 + -(-n // 4) + 5 * len(runs)
                size4 = 5 + -(-n // 2)
                self.assertEqual(leaf[0], LC.TAG_N2R if size2 <= size4 else LC.TAG_N4)

    def test_aa_and_bytes_roundtrip(self):
        for n in list(range(0, 50)) + [333, 8192]:
            codes, _ = A.normalize(rand_prot(n), A.PROTEIN)
            self.roundtrip(A.FAMILY_AA, codes)
            txt = bytes(R.randrange(0x21, 0x7F) for _ in range(n))
            self.roundtrip(A.FAMILY_BYTE, txt)

    def test_strict_decoder_rejects_every_single_bit_flip(self):
        codes, _ = A.normalize(rand_dna(301, 0.05), A.DNA)
        leaf = LC.encode_leaf(A.FAMILY_NUC, codes)
        accepted = 0
        for i in range(len(leaf)):
            for bit in range(8):
                bad = bytearray(leaf)
                bad[i] ^= 1 << bit
                try:
                    fam, c2 = LC.decode_leaf(bytes(bad))
                except Exception:
                    continue
                # a flip may yield another *valid* leaf, but never a second encoding of `codes`
                self.assertNotEqual(c2, codes)
                self.assertEqual(LC.encode_leaf(fam, c2), bytes(bad))
                accepted += 1
        self.assertGreater(accepted, 0)

    def test_noncanonical_choice_rejected(self):
        codes, _ = A.normalize("ACGT" * 100, A.DNA)
        n4 = bytes([LC.TAG_N4]) + len(codes).to_bytes(4, "big") + LC._pack4(codes)
        with self.assertRaises(LC.LeafError):
            LC.decode_leaf(n4)


class TestAnchors(unittest.TestCase):
    def test_np_matches_py(self):
        for fam, gen in ((A.FAMILY_NUC, lambda n: rand_dna(n, 0.01)),
                         (A.FAMILY_AA, rand_prot)):
            prof = A.DNA if fam == A.FAMILY_NUC else A.PROTEIN
            codes, _ = A.normalize(gen(60000), prof)
            p = S.SEG[fam]
            self.assertEqual(list(S.anchors_np(codes, p, block=7777)), S.anchors_py(codes, p))

    def test_density(self):
        codes, _ = A.normalize(rand_dna(3000000), A.DNA)
        a = S.anchors(codes, S.SEG[A.FAMILY_NUC])
        q = len(a) / len(codes)
        self.assertAlmostEqual(q * 3072, 1.0, delta=0.1)


class TestTree(unittest.TestCase):
    def test_build_check_and_proofs(self):
        for n in (0, 1, 15, 1023, 1024, 5000, 100000, 333333):
            codes, _ = A.normalize(rand_dna(n, 0.002), A.DNA)
            t = T.build(codes, A.DNA)
            self.assertEqual(t.n, n)
            get = lambda h, kind: t.objects.get(h)
            T.check_tree(A.DNA, n, t.top, get)
            for _ in range(5):
                s = R.randrange(0, n + 1)
                e = R.randrange(s, min(n, s + 20000) + 1)
                pr = P.prove(t, s, e)
                got, _ = P.verify(pr)
                self.assertEqual(got, codes[s:e])

    def test_leaf_lengths_respect_bounds(self):
        codes, _ = A.normalize(rand_dna(500000), A.DNA)
        t = T.build(codes, A.DNA)
        lens = [ln for _, ln in t.leaves]
        p = S.SEG[A.FAMILY_NUC]
        self.assertTrue(all(p.lmin <= x <= p.lmax for x in lens[:-1]))
        self.assertAlmostEqual(sum(lens) / len(lens) / 4096, 1.0, delta=0.15)

    def test_tamper_detected(self):
        codes, _ = A.normalize(rand_dna(50000), A.DNA)
        t = T.build(codes, A.DNA)
        pr = P.prove(t, 100, 200)
        leaf = bytearray(bytes.fromhex(pr["leaves"][0][2:]))
        leaf[20] ^= 0x40
        pr["leaves"][0] = "0x" + bytes(leaf).hex()
        with self.assertRaises(Exception):
            P.verify(pr)

    def test_noncanonical_tree_rejected(self):
        codes, _ = A.normalize(rand_dna(30000), A.DNA)
        t = T.build(codes, A.DNA)
        # re-cut the first leaf one symbol early: hashes are consistent but the cut is illegal
        c0 = t.cuts[0]
        objs = dict(t.objects)
        l1 = LC.encode_leaf(A.FAMILY_NUC, codes[:c0 - 1])
        l2 = LC.encode_leaf(A.FAMILY_NUC, codes[c0 - 1:t.cuts[1]])
        leaves = [(LC.leaf_hash(l1), c0 - 1), (LC.leaf_hash(l2), t.cuts[1] - c0 + 1)] + t.leaves[2:]
        objs[LC.leaf_hash(l1)] = l1
        objs[LC.leaf_hash(l2)] = l2
        levels = T.build_levels(leaves, objs)
        with self.assertRaises(T.TreeError):
            T.check_tree(A.DNA, t.n, levels[-1][0][0], lambda h, k: objs.get(h))

    def test_protein_single_leaf(self):
        codes, _ = A.normalize(rand_prot(1500), A.PROTEIN)
        t = T.build(codes, A.PROTEIN)
        self.assertEqual(len(t.leaves), 1)
        self.assertEqual(t.top, t.leaves[0][0])


class TestEdits(unittest.TestCase):
    def test_incremental_equals_rebuild(self):
        base, _ = A.normalize(rand_dna(200000, 0.001), A.DNA)
        t = T.build(base, A.DNA)
        codes = base
        for trial in range(60):
            n = len(codes)
            kind = trial % 4
            pos = R.randrange(0, n + 1)
            if kind == 0:   # SNV
                pos = min(pos, n - 1)
                ins, dl = A.normalize(R.choice("ACGT"), A.DNA)[0], 1
            elif kind == 1:  # small insertion
                ins, dl = A.normalize(rand_dna(R.randint(1, 12)), A.DNA)[0], 0
            elif kind == 2:  # small deletion
                dl = min(R.randint(1, 12), n - pos)
                ins = b""
            else:            # large replacement
                dl = min(R.randint(0, 9000), n - pos)
                ins = A.normalize(rand_dna(R.randint(0, 9000)), A.DNA)[0]
            t2, codes2 = T.edit(t, codes, pos, dl, ins)
            full = T.build(codes2, A.DNA)
            self.assertEqual(t2.id, full.id, (trial, kind, pos, dl, len(ins)))
            self.assertEqual(t2.cuts, full.cuts)
            t, codes = t2, codes2


if __name__ == "__main__":
    unittest.main(verbosity=1)
