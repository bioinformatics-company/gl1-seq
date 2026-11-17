"""Certified reuse (gl1seq/reuse.py; THEORY Theorems 18-19).

The property under test is soundness: whenever `check` reuses a result, recomputing the result on
the new sequence and record gives exactly the old result. Updates are random certified piece
tables over random DNA with planted repeats (substitutions, indels, deletions, duplications,
moves, masking with N); new records are the old records carried through the certificate where it
proves a copy, perturbed at random (phase, strand, exceptions, a shifted interval) or left at old
coordinates. Refusals are allowed for unchanged results (reuse is conservative); wrong reuse never.
"""
import os
import random
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import DNA, build  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402
from gl1seq import splice as S  # noqa: E402

NUC = (1, 2, 4, 8)


def rnd(rng, n):
    return bytes(rng.choice(NUC) for _ in range(n))


def apply_pieces(codes, pieces):
    return b"".join(codes[p.start:p.end] if isinstance(p, S.Ref) else p.codes for p in pieces)


def certified(codes, tree, pieces):
    store = dict(tree.objects)
    r = S.splice(store.get, pieces, DNA)
    get2 = lambda h: r.objects.get(h) or store.get(h)      # noqa: E731
    cert = C.certify(get2, pieces, r.tree, r.objects)
    new = apply_pieces(codes, pieces)
    assert build(new, DNA).id == r.tree.id
    return cert, new


def random_update(rng, codes, T):
    n = len(codes)
    kind = rng.choice(["snv", "indel", "del", "dup", "move", "mask", "multi"])
    if kind == "snv":
        p = rng.randrange(n)
        return kind, [S.Ref(T, 0, p), S.Lit(bytes([rng.choice([c for c in NUC if c != codes[p]])])), S.Ref(T, p + 1, n)]
    if kind == "indel":
        p = rng.randrange(1, n - 50)
        return kind, [S.Ref(T, 0, p), S.Lit(rnd(rng, rng.randint(1, 30))), S.Ref(T, p + rng.randint(0, 30), n)]
    if kind == "del":
        a = rng.randrange(1, n - 20000)
        return kind, [S.Ref(T, 0, a), S.Ref(T, a + rng.randint(100, 15000), n)]
    if kind == "dup":
        a = rng.randrange(1, n - 20000)
        b = a + rng.randint(500, 15000)
        return kind, [S.Ref(T, 0, b), S.Ref(T, a, b), S.Ref(T, b, n)]
    if kind == "move":
        a, b, c = sorted(rng.sample(range(1, n), 3))
        return kind, [S.Ref(T, 0, a), S.Ref(T, b, c), S.Ref(T, a, b), S.Ref(T, c, n)]
    if kind == "mask":
        a = rng.randrange(1, n - 20000)
        L = rng.randint(1000, 15000)
        return kind, [S.Ref(T, 0, a), S.Lit(bytes([15]) * L), S.Ref(T, a + L, n)]
    pieces, pos = [], 0
    for p in sorted(rng.sample(range(1, n - 10), 6)):
        if p <= pos:
            continue
        pieces += [S.Ref(T, pos, p), S.Lit(rnd(rng, rng.randint(0, 3)))]
        pos = p + rng.randint(0, 3)
        if pos >= n:
            break
    pieces.append(S.Ref(T, min(pos, n), n))
    return kind, [p for p in pieces if len(p)]


def random_transcripts(rng, n, count):
    out = []
    for i in range(count):
        start = rng.randrange(1500, n - 30000)
        cds, pos = [], start
        for _ in range(rng.randint(1, 6)):
            L = rng.randint(30, 400)
            cds.append([pos, pos + L])
            pos += L + rng.randint(80, 3000)
        strand = rng.choice("+-")
        total = sum(e - s for s, e in cds)
        exc = [[3 * rng.randrange(1, total // 3 - 1), "U"]] if rng.random() < 0.1 and total > 12 else []
        out.append({"id": "t%d" % i, "gene": "g%d" % (i // 2), "strand": strand, "cds": cds,
                    "phase": rng.choice([0, 0, 0, 1, 2]), "code": 1, "exceptions": exc,
                    "start_nf": False, "end_nf": False, "tss": cds[0][0] - 50 if strand == "+" else cds[-1][1] + 50})
    return out


def carry(change, rec, rng):
    """The new record: carried through the certificate where every interval has an image (the
    first image), or perturbed / left in place, to exercise refusals."""
    new = dict(rec)
    cds = []
    for s, e in rec["cds"]:
        im = change.images(s, e)
        cds.append(list(im[0]) if im else [s, e])
    new["cds"] = cds if all(b > a for a, b in cds) and all(cds[i][1] <= cds[i + 1][0] for i in range(len(cds) - 1)) else rec["cds"]
    if rec.get("tss") is not None:
        t = rec["tss"]
        im = change.images(t, t + 1) if rec["strand"] == "+" else change.images(t - 1, t)
        new["tss"] = (im[0][0] if rec["strand"] == "+" else im[0][1]) if im else t
    r = rng.random()
    if r < 0.05:
        new["phase"] = (rec["phase"] + 1) % 3
    elif r < 0.08:
        new["strand"] = "+" if rec["strand"] == "-" else "-"
    elif r < 0.10:
        new["cds"] = [[s + 3, e + 3] for s, e in new["cds"]]
    elif r < 0.12:
        new["exceptions"] = [] if rec["exceptions"] else [[0, "U"]]
    elif r < 0.14:
        new["start_nf"] = not rec["start_nf"]
    elif r < 0.16:
        new["end_nf"] = not rec["end_nf"]
    return new


class TestReuse(unittest.TestCase):
    def setUp(self):
        rng = random.Random(7)
        unit = rnd(rng, 3000)
        parts = []
        for i in range(40):                      # random DNA with planted repeats (exact copies)
            parts.append(rnd(rng, rng.randint(2000, 9000)))
            if i % 5 == 0:
                parts.append(unit)
        self.codes = b"".join(parts)
        self.tree = build(self.codes, DNA)
        self.T = S.Tree.of(self.tree)

    def reader(self, codes):
        return lambda a, b: codes[a:b]

    def test_local_semantics_never_reuse_wrongly(self):
        rng = random.Random(11)
        n = len(self.codes)
        recs = random_transcripts(rng, n, 60)
        stats = {"reused": 0, "refused": 0, "refused_unchanged": 0}
        for trial in range(14):
            kind, pieces = random_update(rng, self.codes, self.T)
            cert, new = certified(self.codes, self.tree, pieces)
            ch = RU.Change.of(cert)
            for name in ("cds/1", "protein/1", "promoter/1"):
                sem = RU.semantics(name)
                for rec in recs:
                    nrec = carry(ch, rec, rng)
                    ok, why = RU.check(ch, sem, rec, nrec, {})
                    try:
                        y0 = sem.compute(self.reader(self.codes), rec, {}, n)
                        y1 = sem.compute(self.reader(new), nrec, {}, len(new))
                    except RU.ReuseError:
                        self.assertFalse(ok)
                        continue
                    if ok:
                        stats["reused"] += 1
                        self.assertEqual(y0, y1, (kind, name, rec["id"]))
                    else:
                        stats["refused"] += 1
                        stats["refused_unchanged"] += (y0 == y1)
        self.assertGreater(stats["reused"], 1000)
        self.assertGreater(stats["refused"], 50)

    def test_variant_consequences(self):
        rng = random.Random(5)
        n = len(self.codes)
        recs = random_transcripts(rng, n, 30)
        sem = RU.semantics("conseq/1")
        reused = 0
        for trial in range(8):
            kind, pieces = random_update(rng, self.codes, self.T)
            cert, new = certified(self.codes, self.tree, pieces)
            ch = RU.Change.of(cert)
            for t in recs:
                nt = carry(ch, t, rng)
                for _ in range(6):
                    s, e = rng.choice(t["cds"])
                    pos = rng.randrange(max(0, s - 3), e + 3)
                    ref = "ACGT"[(NUC.index(self.codes[pos]) if self.codes[pos] in NUC else 0)]
                    if self.codes[pos] not in NUC:
                        continue
                    alt = rng.choice([x for x in "ACGT" if x != ref]) if rng.random() < 0.8 else ref + "A"
                    old = {"transcript": t, "variant": {"pos": pos, "ref": ref, "alt": alt}}
                    im = ch.images(pos, pos + 1)
                    newv = {"transcript": nt, "variant": {"pos": im[0][0] if im else pos, "ref": ref, "alt": alt}}
                    ok, why = RU.check(ch, sem, old, newv, {})
                    y0 = sem.compute(self.reader(self.codes), old, {}, n)
                    try:
                        y1 = sem.compute(self.reader(new), newv, {}, len(new))
                    except (RU.ReuseError, KeyError):
                        self.assertFalse(ok)
                        continue
                    if ok:
                        reused += 1
                        self.assertEqual(y0, y1)
        self.assertGreater(reused, 200)

    def test_global_uniqueness(self):
        """uniq/1 depends on counts over the whole sequence: a deletion of one copy of a planted
        repeat far from a transcript changes the transcript's unique k-mers, and the touched set
        refuses exactly such reuse."""
        rng = random.Random(3)
        n = len(self.codes)
        k = 24
        sem = RU.semantics("uniq/1")
        params = {"k": k}
        recs = random_transcripts(rng, n, 40)
        counts0 = RU.KmerCounts(self.codes, k)
        reused = refused_changed = 0
        for trial in range(10):
            kind, pieces = random_update(rng, self.codes, self.T)
            cert, new = certified(self.codes, self.tree, pieces)
            ch = RU.Change.of(cert)
            touched, delta, _ = ch.touched(k, self.reader(self.codes), self.reader(new))
            counts1 = RU.KmerCounts(new, k)
            # the count changes predicted from the certificate's seams are the true ones
            for x, d in list(delta.items())[:2000]:
                q = np.array([x], np.uint64)
                self.assertEqual(int(counts1.count(q)[0]) - int(counts0.count(q)[0]), d)
            for rec in recs:
                nrec = carry(ch, rec, rng)
                ok, why = RU.check(ch, sem, rec, nrec, params, touched, self.reader(self.codes))
                try:
                    w0 = [self.codes[s:e] for s, e in sem.footprint(rec, params)]
                    w1 = [new[s:e] for s, e in sem.footprint(nrec, params)]
                except RU.ReuseError:
                    continue
                if any(len(w) < k for w in w0 + w1) or any(e > len(new) for s, e in sem.footprint(nrec, params)):
                    self.assertFalse(ok)
                    continue
                y0 = sem.compute_with_counts(w0, params, counts0.count)
                y1 = sem.compute_with_counts(w1, params, counts1.count)
                if ok:
                    reused += 1
                    self.assertEqual(y0, y1, (kind, rec["id"]))
                elif y0 != y1:
                    refused_changed += 1
        self.assertGreater(reused, 100)

    def test_dependencies_come_from_the_semantics(self):
        """A producer cannot widen reuse by what it claims: the checker reads only the records."""
        rng = random.Random(1)
        n = len(self.codes)
        rec = random_transcripts(rng, n, 1)[0]
        p = rec["cds"][0][0] + 5
        pieces = [S.Ref(self.T, 0, p), S.Lit(b"\x02" if self.codes[p] != 2 else b"\x04"), S.Ref(self.T, p + 1, n)]
        cert, new = certified(self.codes, self.tree, pieces)
        ch = RU.Change.of(cert)
        sem = RU.semantics("protein/1")
        ok, why = RU.check(ch, sem, rec, dict(rec), {})
        self.assertFalse(ok)                      # an edit inside the CDS: not a proven copy
        self.assertIn("not a proven copy", why)
        bad = dict(rec, cds=[[s, e] for s, e in rec["cds"]][1:] or rec["cds"])
        self.assertFalse(RU.check(ch, sem, rec, bad, {})[0])
        forged = dict(cert)
        forged["pieces"] = list(cert["pieces"])[:-1]
        with self.assertRaises(C.CertError):
            RU.Change.of(forged)

    def test_every_field_the_output_reads_is_in_the_structure(self):
        """Theorem 18 needs each kernel to read the record only through its footprint and its
        structure. Under an identity certificate every footprint is a strict image of itself, so a
        record that differs in one field is reused exactly when the structures agree: then the
        output must not change. (3.3's first build left start_nf out of conseq/1's structure, so
        start_lost and missense:p.M1L could be confused.)"""
        rng = random.Random(9)
        codes = bytearray(rnd(rng, 40000))
        codes[20000:20003] = bytes([1, 8, 4])                     # ATG: a start codon at the CDS start
        codes[21150:21153] = bytes([8, 1, 1])                     # TAA: a stop codon at the CDS end
        codes = bytes(codes)
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        cert, new = certified(codes, tree, [S.Ref(T, 0, len(codes))])
        ch = RU.Change.of(cert)
        read = self.reader(codes)
        base = {"id": "t", "gene": "g", "strand": "+", "cds": [[20000, 20300], [21000, 21153]], "phase": 0,
                "code": 1, "exceptions": [], "start_nf": False, "end_nf": False, "tss": 19900}
        changes = [("id", "u"), ("gene", "h"), ("start_nf", True), ("end_nf", True), ("tss", 19950),
                   ("code", 11), ("phase", 1), ("strand", "-"), ("exceptions", [[3, "U"]])]
        variants = [{"pos": 20000, "ref": "A", "alt": "C"}, {"pos": 20001, "ref": "T", "alt": "G"},
                    {"pos": 20150, "ref": "ACGT"[NUC.index(codes[20150])], "alt": "ACGT"[NUC.index(codes[20150]) - 1]},
                    {"pos": 21150, "ref": "T", "alt": "C"}]
        tried = reused = 0
        for name in ("cds/1", "protein/1", "promoter/1", "conseq/1"):
            sem = RU.semantics(name)
            olds = [base] if name != "conseq/1" else [{"transcript": base, "variant": v} for v in variants]
            for old in olds:
                for field, value in changes:
                    if name == "conseq/1":
                        new_rec = {"transcript": dict(old["transcript"], **{field: value}), "variant": old["variant"]}
                    else:
                        new_rec = dict(old, **{field: value})
                    ok, why = RU.check(ch, sem, old, new_rec, {})
                    tried += 1
                    if ok:
                        reused += 1
                        self.assertEqual(sem.compute(read, old, {}, len(codes)), sem.compute(read, new_rec, {}, len(codes)),
                                         (name, field, old.get("variant")))
        self.assertGreater(reused, 20)
        self.assertGreater(tried - reused, 20)

    def test_variants_across_boundaries(self):
        """An indel across an exon-intron boundary touches the splice site; one across the start or
        end of the CDS is a CDS-boundary change; neither is 'outside' (3.3)."""
        rng = random.Random(10)
        codes = rnd(rng, 30000)
        sem = RU.semantics("conseq/1")
        tr = {"id": "t", "gene": "g", "strand": "+", "cds": [[10000, 10100], [10500, 10700]], "phase": 0,
              "code": 1, "exceptions": [], "start_nf": False, "end_nf": False, "tss": 9900}
        letters = lambda a, b: "".join("ACGT"[NUC.index(x)] for x in codes[a:b])      # noqa: E731

        def conseq(pos, length):
            ref = letters(pos, pos + length)
            v = {"transcript": tr, "variant": {"pos": pos, "ref": ref, "alt": ref[0]}}
            return sem.compute(self.reader(codes), v, {}, len(codes))
        self.assertEqual(conseq(10098, 5), "splice_site")         # CDS end into the donor
        self.assertEqual(conseq(10101, 5), "splice_site")         # donor into the intron
        self.assertEqual(conseq(10496, 6), "splice_site")         # intron into the acceptor and the CDS
        self.assertEqual(conseq(9997, 5), "cds_boundary")         # across the CDS start
        self.assertEqual(conseq(10698, 6), "cds_boundary")        # across the CDS end
        self.assertEqual(conseq(10800, 3), "outside")
        self.assertEqual(conseq(10300, 3), "intronic")


class TestReuseService(unittest.TestCase):
    def test_api_and_tools(self):
        """The service checks a JSON or binary certificate and returns one decision per pair; the
        MCP server exposes it; a forged certificate is refused, not reused."""
        from gl1seq import binary as BIN
        from gl1seq.api import reuse_check
        from gl1seq.mcp import make_tools
        from gl1seq.api import Service
        rng = random.Random(2)
        codes = rnd(rng, 60000)
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        rec = {"id": "t", "gene": "g", "strand": "+", "cds": [[30000, 30300], [31000, 31201]], "phase": 0,
               "code": 1, "exceptions": [], "start_nf": False, "end_nf": False, "tss": 29900}
        pieces = [S.Ref(T, 0, 1000), S.Lit(b"\x02\x04"), S.Ref(T, 1000, 60000)]
        cert, new = certified(codes, tree, pieces)
        moved = dict(rec, cds=[[s + 2, e + 2] for s, e in rec["cds"]], tss=29902)
        r = reuse_check(cert, "protein/1", [[rec, moved], [rec, rec]], {})
        self.assertTrue(r["valid"])
        self.assertEqual([d["reused"] for d in r["decisions"]], [True, False])
        r2 = reuse_check("0x" + BIN.encode_certificate_compact(cert).hex(), "protein/1", [[rec, moved]], {})
        self.assertEqual(r2["reused"], 1)
        bad = dict(cert, pieces=cert["pieces"][:-1])
        self.assertFalse(reuse_check(bad, "protein/1", [[rec, moved]], {})["valid"])
        import tempfile
        d = tempfile.mkdtemp()
        names = [t["name"] for t in make_tools(Service(os.path.join(d, "r.gsq")))]
        self.assertIn("gsq_reuse", names)

    def test_global_reuse_reads_only_bound_sequences(self):
        """uniq/1 reads sequence symbols, so its readers must read the certificate's own input and
        output. Deleting one copy of a duplicated segment makes the other copy unique; with the right
        sequences the checker refuses reuse, and naming any other sequence as old or new is refused
        outright (3.3: an unbound reader let an all-N sequence turn the refusal into a reuse)."""
        import tempfile
        from gl1seq.alphabet import render
        from gl1seq.api import ApiError, Service, reuse_check
        rng = random.Random(31)
        unit = rnd(rng, 2000)
        codes = rnd(rng, 20000) + unit + rnd(rng, 20000) + unit + rnd(rng, 20000)
        a = 40000 + 2000                                     # the second copy of the unit
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        cert, new = certified(codes, tree, [S.Ref(T, 0, a), S.Ref(T, a + 2000, len(codes))])
        d = tempfile.mkdtemp()
        svc = Service(os.path.join(d, "r.gsq"))
        old_id = svc.add(sequence=render(codes, DNA), name="old")["id"]
        new_id = svc.add(sequence=render(new, DNA), name="new")["id"]
        other = svc.add(sequence="N" * len(codes), name="other")["id"]
        rec = {"id": "t", "gene": "g", "strand": "+", "cds": [[20000, 22000 - 40]], "phase": 0, "code": 1,
               "exceptions": [], "start_nf": False, "end_nf": False, "tss": 19900}
        params = {"k": 24}
        r = svc.reuse(cert, "uniq/1", [[rec, rec]], params, old=old_id, new=new_id)
        self.assertTrue(r["valid"])
        self.assertEqual(r["reused"], 0)                     # the unit is now unique: a touched k-mer
        for o, n_ in ((other, new_id), (old_id, other), (new_id, old_id)):
            r = svc.reuse(cert, "uniq/1", [[rec, rec]], params, old=o, new=n_)
            self.assertFalse(r["valid"])
            self.assertIn("is not the certificate's", r["error"])
        read = lambda a_, b_: codes[a_:b_]                   # noqa: E731
        with self.assertRaises(ApiError):                    # a reader without an id is not accepted
            reuse_check(cert, "uniq/1", [[rec, rec]], params, read, read)

    def test_call_regions_need_matching_alignments(self):
        """Call reuse refuses SAM files mapped to a sequence of another length than the
        certificate's (a weak binding; M5 tags or a manifest bind them fully)."""
        import tempfile
        from gl1seq import pipeline as PL
        rng = random.Random(32)
        codes = rnd(rng, 30000)
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        cert, new = certified(codes, tree, [S.Ref(T, 0, 10000), S.Lit(bytes([15]) * 500), S.Ref(T, 10500, 30000)])
        ch = RU.Change.of(cert)
        d = tempfile.mkdtemp()

        def sam(name, ln):
            path = os.path.join(d, name)
            with open(path, "w") as f:
                f.write("@HD\tVN:1.6\n@SQ\tSN:chr\tLN:%d\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\t"
                        "CL:minimap2 -ax sr ref.fa r1.fq r2.fq\n" % ln)
                f.write("r1\t99\tchr\t101\t60\t10M\t=\t301\t210\tACGTACGTAC\t*\n"
                        "r1\t147\tchr\t301\t60\t10M\t=\t101\t-210\tACGTACGTAC\t*\n")
            return path
        good = sam("good.sam", 30000)
        self.assertIn("regions", PL.recall_regions(ch, good, good))
        with self.assertRaises(ValueError):
            PL.recall_regions(ch, sam("other.sam", 29999), good)

    def test_materialize(self):
        """A recipient holding the input builds the certified output from the certificate alone
        (literal pieces travel in it); a different input, or a certificate with a forged piece, is
        refused; the CLI writes the output FASTA."""
        import subprocess
        import tempfile
        from gl1seq import binary as BIN
        from gl1seq.alphabet import render
        rng = random.Random(4)
        codes = rnd(rng, 80000)
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        pieces = [S.Ref(T, 0, 20000), S.Lit(bytes([15]) * 5000), S.Ref(T, 25000, 50000), S.Ref(T, 10000, 12000),
                  S.Lit(b"\x01\x02\x04\x08"), S.Ref(T, 50000, 80000)]
        cert, new = certified(codes, tree, pieces)
        summary, out = C.materialize(cert, [codes])
        self.assertEqual(out, new)
        self.assertEqual(summary["output"], "0x" + build(new, DNA).id.hex())
        self.assertEqual(C.materialize(cert, [codes], input_ids=[tree.id])[1], new)
        other = codes[:100] + bytes([1 if codes[100] != 1 else 2]) + codes[101:]
        with self.assertRaises(C.CertError):
            C.materialize(cert, [other])                 # not the sequence the certificate names
        with self.assertRaises(C.CertError):
            C.materialize(dict(cert, pieces=cert["pieces"][:-1]), [codes])
        d = tempfile.mkdtemp()
        with open(os.path.join(d, "in.fa"), "w") as f:
            f.write(">in\n" + render(codes, DNA) + "\n")
        with open(os.path.join(d, "c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(cert))
        env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))
        r = subprocess.run([sys.executable, "-m", "gl1seq", "verify", os.path.join(d, "c.gsq"), "--apply",
                            os.path.join(d, "in.fa"), "--output-fasta", os.path.join(d, "out.fa")],
                           capture_output=True, text=True, env=env)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        with open(os.path.join(d, "out.fa")) as f:
            self.assertEqual("".join(f.read().split("\n")[1:]), render(new, DNA))

    def test_chain_bundle(self):
        """A chain file is written with its certificate and a sidecar naming the ids; --check-chain
        accepts exactly the verified map and refuses an altered block."""
        import json
        import subprocess
        import tempfile
        from gl1seq import binary as BIN
        rng = random.Random(6)
        codes = rnd(rng, 60000)
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        cert, new = certified(codes, tree, [S.Ref(T, 0, 20000), S.Lit(bytes([15]) * 3000), S.Ref(T, 23000, 60000)])
        d = tempfile.mkdtemp()
        cp = os.path.join(d, "c.gsq")
        with open(cp, "wb") as f:
            f.write(BIN.encode_certificate_compact(cert))
        env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))

        def gsq(*a):
            return subprocess.run([sys.executable, "-m", "gl1seq", *a], capture_output=True, text=True, env=env)
        mp = os.path.join(d, "m.chain")
        r = gsq("verify", cp, "--chain", mp, "--names", "a,b")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        with open(mp + ".json") as f:
            side = json.load(f)
        self.assertEqual(side["inputs"][0]["id"], "0x" + tree.id.hex())
        self.assertEqual(side["output"]["id"], "0x" + build(new, DNA).id.hex())
        self.assertTrue(os.path.exists(mp + ".gsq"))
        self.assertEqual(gsq("verify", mp + ".gsq", "--check-chain", mp).returncode, 0)
        with open(mp) as f:
            lines = f.read().split("\n")
        i = next(k for k, line in enumerate(lines) if line and line[0].isdigit())
        parts = lines[i].split("\t")
        parts[0] = str(int(parts[0]) + 1)
        lines[i] = "\t".join(parts)
        with open(mp, "w") as f:
            f.write("\n".join(lines))
        r = gsq("verify", mp + ".gsq", "--check-chain", mp)
        self.assertNotEqual(r.returncode, 0)
        self.assertFalse(json.loads(r.stdout)["chain_matches"])

    def test_certify_many_pieces(self):
        """A certificate is the same whether the inputs are listed or found from the pieces, with
        a piece repeated identically; certifying thousands of pieces is linear (3.2 rescanned the
        pieces for every piece)."""
        import time
        from gl1seq import binary as BIN
        rng = random.Random(12)
        codes = rnd(rng, 400000)
        tree = build(codes, DNA)
        T = S.Tree.of(tree)
        pieces, pos = [], 0
        for p in sorted(rng.sample(range(100, 399000), 3000)):
            if p <= pos:
                continue
            pieces += [S.Ref(T, pos, p), S.Lit(bytes([rng.choice(NUC)]))]
            pos = p + 1
        pieces += [S.Ref(T, pos, len(codes)), S.Ref(T, 0, 3000), S.Ref(T, 0, 3000)]
        store = dict(tree.objects)
        r = S.splice(store.get, pieces, DNA)
        get2 = lambda h: r.objects.get(h) or store.get(h)      # noqa: E731
        t0 = time.perf_counter()
        a = C.certify(get2, pieces, r.tree, r.objects)
        elapsed = time.perf_counter() - t0
        b = C.certify(get2, pieces, r.tree, r.objects, inputs=[T])
        self.assertEqual(BIN.encode_certificate_compact(a), BIN.encode_certificate_compact(b))
        self.assertEqual(C.verify_certificate(a)["output"], "0x" + r.tree.id.hex())
        self.assertLess(elapsed, 30.0)

    def test_fast_kmers(self):
        """The doubling k-mer code equals the direct definition for every k, with N; threaded and
        serial read classification agree."""
        def naive(codes, k):
            m = len(codes) - k + 1
            v = RU._TWO[codes]
            bad = v == 255
            v = np.where(bad, 0, v).astype(np.uint64)
            fw = np.zeros(m, np.uint64)
            rc = np.zeros(m, np.uint64)
            for t in range(k):
                fw = (fw << np.uint64(2)) | v[t:t + m]
                rc |= (np.uint64(3) - v[t:t + m]) << np.uint64(2 * t)
            cb = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
            return np.minimum(fw, rc), (cb[k:k + m] - cb[:m]) == 0
        g = np.random.default_rng(1)
        codes = g.choice(np.array([1, 2, 4, 8, 15], np.uint8), 5000, p=[.24, .24, .24, .24, .04])
        for k in range(1, 33):
            a, oa = naive(codes, k)
            b, ob = RU.kmers(codes, k)
            self.assertTrue(np.array_equal(oa, ob))
            self.assertTrue(np.array_equal(a[oa], b[ob]))
        reads = [bytes(g.choice(np.frombuffer(b"ACGTN", np.uint8), 100, p=[.249, .249, .249, .249, .004]))
                 for _ in range(3000)]
        block = np.unique(np.concatenate([g.integers(0, 1 << 42, 20000, dtype=np.uint64),
                                          [RU.kmers(np.frombuffer(r.translate(bytes.maketrans(b"ACGTN", bytes(
                                              [1, 2, 4, 8, 15]))), np.uint8), 21)[0][5] for r in reads[::50]]]))
        bs = RU.BlockSet(block)
        one = RU.reads_reusable(reads, 21, bs, batch=500, threads=1)
        two = RU.reads_reusable(reads, 21, bs, batch=500, threads=2)
        self.assertTrue(np.array_equal(one, two))
        self.assertGreater(int((~one).sum()), 0)

    def test_part_images(self):
        """Change.part_images (bisection) equals a scan of every piece, for changes with literal,
        moved, repeated and dropped pieces."""
        rng = random.Random(7)
        for trial in range(200):
            n = rng.randrange(50, 400)
            segs, o = [], 0
            for _ in range(rng.randrange(1, 12)):
                ln = rng.randrange(1, 60)
                if rng.random() < 0.25:
                    segs.append((o, o + ln, None, 0))                       # literal
                else:
                    s = rng.randrange(0, n - min(ln, n - 1))
                    ln = min(ln, n - s)
                    segs.append((o, o + ln, 0, s))
                o += ln
            ch = RU.Change(segs, n, o)
            for _ in range(30):
                a = rng.randrange(0, n)
                b = rng.randrange(a + 1, n + 1)
                brute = sorted((o0 + max(a, s) - s, o0 + min(b, s + o1 - o0) - s) for o0, o1, k, s in segs
                               if k == 0 and max(a, s) < min(b, s + o1 - o0))
                self.assertEqual(ch.part_images(a, b), brute, (trial, segs, a, b))


class TestPipeline(unittest.TestCase):
    """gsq reuse-reads / reuse-regions / reuse-merge on a small masked reference (no aligner is run:
    the decisions are checked against their definitions)."""

    def setUp(self):
        import tempfile
        from gl1seq.alphabet import render
        rng = random.Random(21)
        unit = rnd(rng, 4000)
        parts = []
        for i in range(30):
            parts.append(rnd(rng, rng.randint(3000, 8000)))
            if i in (3, 20):
                parts.append(unit)                      # a duplicated segment, one copy to be masked
        self.codes = b"".join(parts)
        self.tree = build(self.codes, DNA)
        T = S.Tree.of(self.tree)
        a = self.codes.find(unit)
        self.mask = (a, a + len(unit))
        pieces = [S.Ref(T, 0, a), S.Lit(bytes([15]) * len(unit)), S.Ref(T, a + len(unit), len(self.codes))]
        self.cert, self.new = certified(self.codes, self.tree, pieces)
        self.d = tempfile.mkdtemp()
        J = lambda x: os.path.join(self.d, x)              # noqa: E731
        from gl1seq import binary as BIN
        with open(J("c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(self.cert))
        with open(J("old.fa"), "w") as f:
            f.write(">chr\n" + render(self.codes, DNA) + "\n")
        txt = render(self.new, DNA)
        comp = str.maketrans("ACGT", "TGCA")
        with open(J("r_1.fq"), "w") as f1, open(J("r_2.fq"), "w") as f2:
            for i in range(600):
                p = rng.randrange(0, len(txt) - 400)
                if "N" in txt[p:p + 400]:
                    continue
                f1.write("@p%d/1\n%s\n+\n%s\n" % (i, txt[p:p + 100], "I" * 100))
                f2.write("@p%d/2\n%s\n+\n%s\n" % (i, txt[p + 300:p + 400].translate(comp)[::-1], "I" * 100))
        self.J = J
        self.env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))

    def gsq(self, *args):
        import json
        import subprocess
        r = subprocess.run([sys.executable, "-m", "gl1seq", *args], capture_output=True, text=True, env=self.env)
        return r.returncode, (json.loads(r.stdout) if r.stdout.strip() else {}), r.stderr

    def test_reads_regions_merge(self):
        J = self.J
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("remap"), "--window", "500")
        self.assertEqual(rc, 0, err + str(res))
        self.assertTrue(res["coordinate_preserving"])
        # the decision equals its definition: a pair is re-mapped iff one of its 21-mers is in the block set
        ch = RU.Change.of(self.cert)
        block, _ = RU.seed_reuse_set(ch, 21, 500, lambda a, b: self.codes[a:b], lambda a, b: self.new[a:b],
                                     None, None)                 # the default: no exemption (minimap2-sr/2)
        block1, _ = RU.seed_reuse_set(ch, 21, 500, lambda a, b: self.codes[a:b], lambda a, b: self.new[a:b],
                                      RU.KmerCounts(self.codes, 21), 5000)
        self.assertTrue(set(block1.tolist()) <= set(block.tolist()))
        from gl1seq.pipeline import fastq_batches
        want = 0
        for raw1, raw2, s1, s2 in fastq_batches(J("r_1.fq"), J("r_2.fq")):
            ok = RU.reads_reusable(s1, 21, block, threads=1) & RU.reads_reusable(s2, 21, block, threads=1)
            want += int((~ok).sum())
        self.assertEqual(res["to_remap"], want)
        self.assertGreater(res["to_remap"], 0)
        self.assertGreater(res["reused"], 0)
        with open(J("remap_1.fq")) as f:
            self.assertEqual(sum(1 for line in f) // 4, want)
        # with the exemption (minimap2-sr/1) the old reference's k-mer counts are needed, and can be kept
        # from one run to the next; a cache of another sequence is refused, and so is a cache without
        # an exemption to serve
        rc, res2, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                 "--remap", J("remap2"), "--window", "500", "--kmer-counts", J("old.k21.npz"))
        self.assertNotEqual(rc, 0)
        want1 = 0
        for raw1, raw2, s1, s2 in fastq_batches(J("r_1.fq"), J("r_2.fq")):
            ok = RU.reads_reusable(s1, 21, block1, threads=1) & RU.reads_reusable(s2, 21, block1, threads=1)
            want1 += int((~ok).sum())
        for expect in ("written", "read"):
            rc, res2, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                     "--remap", J("remap2"), "--window", "500", "--max-occ", "5000",
                                     "--kmer-counts", J("old.k21.npz"))
            self.assertEqual(rc, 0, err)
            self.assertEqual((res2["kmer_counts"]["cache"], res2["to_remap"], res2["semantics"]),
                             (expect, want1, "align/minimap2-sr/1"))
        # an edited cache (counts changed, label and old digest kept) is refused
        import numpy as np
        with np.load(J("old.k21.npz")) as z:
            parts = {k: z[k] for k in z.files}
        parts["counts"] = parts["counts"].copy()
        parts["counts"][0] += 1
        with open(J("edited.k21.npz"), "wb") as f:
            np.savez(f, **parts)
        with self.assertRaises(RU.ReuseError):
            RU.KmerCounts.load(J("edited.k21.npz"), bytes.fromhex(res2["input"][2:]), 21)
        rc, res4, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                 "--remap", J("remap4"), "--window", "500", "--max-occ", "5000",
                                 "--kmer-counts", J("edited.k21.npz"))
        self.assertNotEqual(rc, 0)
        RU.KmerCounts(self.new, 21).save(J("other.k21.npz"), b"\x00" * 32)
        rc, res3, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                 "--remap", J("remap3"), "--window", "500", "--max-occ", "5000",
                                 "--kmer-counts", J("other.k21.npz"))
        self.assertNotEqual(rc, 0)
        # regions: a changed pair's spans and the masked interval, padded; merge keeps old records of others
        hdr = "@SQ\tSN:chr\tLN:%d\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax sr\n" % len(self.codes)
        with open(J("old.sam"), "w") as f:
            f.write(hdr + "p1\t99\tchr\t1001\t60\t100M\t=\t1301\t400\t*\t*\n"
                    "p1\t147\tchr\t1301\t60\t100M\t=\t1001\t-400\t*\t*\n"
                    "p2\t99\tchr\t50001\t0\t100M\t=\t50301\t400\t*\t*\n"
                    "p2\t147\tchr\t50301\t0\t100M\t=\t50001\t-400\t*\t*\n"
                    "p3\t99\tchr\t70001\t60\t100M\t=\t70301\t400\t*\t*\n"
                    "p3\t147\tchr\t70301\t60\t100M\t=\t70001\t-400\t*\t*\n")
        with open(J("new.sam"), "w") as f:
            f.write(hdr + "p2\t99\tchr\t90001\t60\t100M\t=\t90301\t400\t*\t*\n"
                    "p2\t147\tchr\t90301\t60\t100M\t=\t90001\t-400\t*\t*\n"
                    "p3\t99\tchr\t70001\t60\t100M\t=\t70301\t400\t*\t*\n"
                    "p3\t147\tchr\t70301\t60\t100M\t=\t70001\t-400\t*\t*\n")
        rc, res, err = self.gsq("reuse-regions", J("c.gsq"), "--old-sam", J("old.sam"), "--new-sam", J("new.sam"),
                                "--name", "chr", "--regions", J("reg.bed"), "--compute", J("cmp.bed"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["changed_pairs"], 1)                 # p2 moved, p3 re-mapped but unchanged
        with open(J("reg.bed")) as f:
            reg = [tuple(map(int, line.split()[1:3])) for line in f]
        inside = lambda x: any(a <= x < b for a, b in reg)       # noqa: E731
        self.assertTrue(inside(50000) and inside(90300) and inside(self.mask[0]) and not inside(1000)
                        and not inside(70000))
        rc, res, err = self.gsq("reuse-merge", "--old-sam", J("old.sam"), "--new-sam", J("new.sam"), "-o", J("m.sam"))
        self.assertEqual(rc, 0, err)
        with open(J("m.sam")) as f:
            body = [line for line in f if not line.startswith("@")]
        self.assertEqual([line.split("\t")[0] for line in body], ["p1", "p1", "p2", "p2", "p3", "p3"])
        self.assertIn("90001", body[2])


if __name__ == "__main__":
    unittest.main()
