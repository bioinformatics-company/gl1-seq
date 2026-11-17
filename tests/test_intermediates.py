"""Corrupted or mismatched intermediates are refused (3.3a4; sixth review).

Each test damages one file of a reuse run the way a pipeline can (a mate lost, a record repeated, a
flag rewritten, a mate field edited, a stray record, another aligner version or option, another
read group or sample, another header definition or caller option) and checks that the step refuses
it, says why, and writes nothing; and that what legitimately differs between the old and new runs
(file names, thread counts, regions, sorting and format conversion) is accepted."""
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import DNA, build  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import binding as BD  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import pipeline as PL  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import render  # noqa: E402

CODES = bytes([1, 2, 4, 8])
PG = "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax sr -t 8 %s %s %s\n"
VCF_HEAD = ("##fileformat=VCFv4.2\n"
            "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            "##bcftoolsVersion=1.24+htslib-1.24\n"
            "##bcftoolsCommand=mpileup -f %(ref)s -a AD,DP%(regions)s -Ob -o %(out)s.bcf %(bam)s\n"
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Raw read depth\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "##bcftools_callVersion=1.24+htslib-1.24\n"
            "##bcftools_callCommand=call -mv -Ov -o %(out)s %(out)s.bcf; Date=%(date)s\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%(sample)s\n")


def rnd(rng, n):
    return bytes(rng.choice(CODES) for _ in range(n))


def certify(codes, pieces_of):
    tree = build(codes, DNA)
    T = S.Tree.of(tree)
    pieces = pieces_of(T)
    store = dict(tree.objects)
    r = S.splice(store.get, pieces, DNA)
    cert = CE.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
    summary, new = CE.materialize(cert, [codes])
    return cert, new


def revcomp_text(t):
    return t.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class Base(unittest.TestCase):
    def setUp(self):
        rng = random.Random(61)
        self.A = rnd(rng, 40000)
        self.B = rnd(rng, 20000)
        self.cert, self.A2 = certify(self.A, lambda T: [S.Ref(T, 0, 15000), S.Lit(bytes([15]) * 2000),
                                                         S.Ref(T, 17000, 40000)])
        self.d = tempfile.mkdtemp()
        J = self.J = lambda x: os.path.join(self.d, x)    # noqa: E731
        with open(J("c.gsq"), "wb") as f:
            f.write(BIN.encode_certificate_compact(self.cert))
        with open(J("old.fa"), "w") as f:
            f.write(">A\n%s\n>B\n%s\n" % (render(self.A, DNA), render(self.B, DNA)))
        tA, tB = render(self.A, DNA), render(self.B, DNA)
        self.pairs = []
        with open(J("r_1.fq"), "w") as f1, open(J("r_2.fq"), "w") as f2:
            for i in range(300):
                nm, t = ("A", tA) if i % 3 else ("B", tB)
                p = rng.randrange(0, len(t) - 400)
                f1.write("@p%d/1\n%s\n+\n%s\n" % (i, t[p:p + 100], "I" * 100))
                f2.write("@p%d/2\n%s\n+\n%s\n" % (i, revcomp_text(t[p + 300:p + 400]), "I" * 100))
                self.pairs.append(("p%d" % i, nm, p))
        self.env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(__file__), ".."))
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo"), "--window", "500")
        self.assertEqual(rc, 0, err + str(res))
        self.record = res["record"]
        with open(J("redo_1.fq")) as f:
            self.redo = {line[1:].split()[0][:-2] for k, line in enumerate(f) if k % 4 == 0}
        self.assertTrue(0 < len(self.redo) < 300)
        self.write_sam(J("old.sam"), [x for x in self.pairs], "old.fa")
        self.write_sam(J("new.sam"), [x for x in self.pairs if x[0] in self.redo], "new.fa", new=True)

    def gsq(self, *args):
        r = subprocess.run([sys.executable, "-m", "gl1seq", *args], capture_output=True, text=True, env=self.env)
        return r.returncode, (json.loads(r.stdout) if r.stdout.strip() else {}), r.stderr

    @staticmethod
    def pair_lines(nm, seq, p):
        return ["%s\t99\t%s\t%d\t60\t100M\t=\t%d\t400\t*\t*\n" % (nm, seq, p + 1, p + 301),
                "%s\t147\t%s\t%d\t60\t100M\t=\t%d\t-400\t*\t*\n" % (nm, seq, p + 301, p + 1)]

    def write_sam(self, path, pairs, ref, new=False, pg=None, extra_header="", edit=None):
        lines = []
        for nm, seq, p in pairs:
            lines += self.pair_lines(nm, seq, p)
        if edit:
            lines = edit(lines)
        with open(path, "w") as f:
            f.write("@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:A\tLN:40000\n@SQ\tSN:B\tLN:20000\n" + extra_header +
                    (pg if pg is not None else PG % (ref, "x_1.fq" if new else "r_1.fq", "x_2.fq" if new else "r_2.fq")))
            f.writelines(lines)

    def merge(self, old="old.sam", new="new.sam", out="m.sam", *extra):
        J = self.J
        if os.path.exists(J(out)):
            os.remove(J(out))
        return self.gsq("reuse-merge", "--reuse", self.record, "--old-sam", J(old), "--new-sam", J(new), "-o", J(out),
                        *extra)


class TestMergeRefusesBrokenPairs(Base):
    def test_good_merge(self):
        rc, res, err = self.merge()
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["checks"]["merged"]["pairs"], 300)
        self.assertEqual(res["checks"]["new"]["pairs"], len(self.redo))
        self.assertEqual(res["tools"]["status"], "checked")
        with open(self.J("m.sam")) as f:
            text = f.read()
        hdr = [x for x in text.splitlines() if x.startswith("@")]
        self.assertIn("@HD\tVN:1.6\tSO:unsorted\tGO:query", hdr)            # both inputs grouped by read
        self.assertTrue(hdr[-1].startswith("@PG\tID:gsq.reuse-merge\tPN:gsq\tPP:minimap2"))
        body = [x for x in text.splitlines() if not x.startswith("@")]
        self.assertEqual(len(body), 600)

    def test_missing_second_mates(self):
        # the review's case: the re-mapped reads' second mates are gone; the merge used to succeed
        J = self.J
        self.write_sam(J("new_r1.sam"), [x for x in self.pairs if x[0] in self.redo], "new.fa", new=True,
                       edit=lambda lines: [x for x in lines if "\t147\t" not in x])
        rc, res, err = self.merge(new="new_r1.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("do not pair up", res["error"])
        self.assertFalse(os.path.exists(J("m.sam")))                  # nothing written
        self.assertEqual([x for x in os.listdir(self.d) if ".tmp" in x], [])

    def test_missing_or_repeated_mate_in_old(self):
        J = self.J
        reused = next(x for x in self.pairs if x[0] not in self.redo)
        target = "%s\t147\t" % reused[0]
        self.write_sam(J("old_lost.sam"), self.pairs, "old.fa", edit=lambda lines: [x for x in lines if not x.startswith(target)])
        rc, res, err = self.merge(old="old_lost.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("do not pair up", res["error"])
        self.write_sam(J("old_twice.sam"), self.pairs, "old.fa",
                       edit=lambda lines: lines + [x for x in lines if x.startswith(target)])
        rc, res, err = self.merge(old="old_twice.sam")
        self.assertEqual(rc, 1, err + str(res))
        # a first mate repeated in place of another pair's first mate: the counts agree, the names do not
        other = next(x for x in self.pairs if x[0] not in self.redo and x[0] != reused[0])

        def swap(lines):
            r1 = [x for x in lines if x.startswith("%s\t99\t" % reused[0])][0]
            return [r1 if x.startswith("%s\t99\t" % other[0]) else x for x in lines]
        self.write_sam(J("old_swap.sam"), self.pairs, "old.fa", edit=swap)
        rc, res, err = self.merge(old="old_swap.sam")
        self.assertEqual(rc, 1, err + str(res))

    def test_pairing_flags(self):
        J = self.J
        some = next(iter(sorted(self.redo)))

        def drop_read2_flag(lines):                     # 147 -> 19: paired, but neither read 1 nor read 2
            return [x.replace("\t147\t", "\t19\t", 1) if x.startswith(some + "\t147\t") else x for x in lines]
        self.write_sam(J("new_flag.sam"), [x for x in self.pairs if x[0] in self.redo], "new.fa", new=True,
                       edit=drop_read2_flag)
        rc, res, err = self.merge(new="new_flag.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("read 1 or read 2", res["error"])

        def single(lines):                              # one pair written as two single reads
            return [x.replace("\t99\t", "\t0\t", 1).replace("\t147\t", "\t16\t", 1) if x.startswith(some + "\t") else x
                    for x in lines]
        self.write_sam(J("new_mixed.sam"), [x for x in self.pairs if x[0] in self.redo], "new.fa", new=True, edit=single)
        rc, res, err = self.merge(new="new_mixed.sam")
        self.assertEqual(rc, 1, err + str(res))

    def test_mate_fields(self):
        # a reused pair whose first mate points one base past its mate: names and counts are intact
        J = self.J
        reused = next(x for x in self.pairs if x[0] not in self.redo)
        bad = "%s\t99\t%s\t%d\t60\t100M\t=\t%d\t400\t*\t*\n" % (reused[0], reused[1], reused[2] + 1, reused[2] + 302)

        def edit(lines):
            return [bad if x.startswith(reused[0] + "\t99\t") else x for x in lines]
        self.write_sam(J("old_mate.sam"), self.pairs, "old.fa", edit=edit)
        rc, res, err = self.merge(old="old_mate.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("mate fields", res["error"])
        # TLEN of a mate that does not mirror its mate's
        bad_t = "%s\t147\t%s\t%d\t60\t100M\t=\t%d\t-401\t*\t*\n" % (reused[0], reused[1], reused[2] + 301, reused[2] + 1)
        self.write_sam(J("old_tlen.sam"), self.pairs, "old.fa",
                       edit=lambda lines: [bad_t if x.startswith(reused[0] + "\t147\t") else x for x in lines])
        rc, res, err = self.merge(old="old_tlen.sam")
        self.assertEqual(rc, 1, err + str(res))

    def test_stray_records(self):
        J = self.J
        reused = next(x for x in self.pairs if x[0] not in self.redo)
        supp = "%s\t2113\tA\t30001\t60\t50M50H\t=\t%d\t0\t*\t*\n" % (reused[0], reused[2] + 301)
        # a supplementary record of a reused read in the new SAM: it would have dropped the read's old records
        self.write_sam(J("new_stray.sam"), [x for x in self.pairs if x[0] in self.redo], "new.fa", new=True,
                       edit=lambda lines: lines + [supp])
        rc, res, err = self.merge(new="new_stray.sam")
        self.assertEqual(rc, 1, err + str(res))
        # a supplementary record of a read that does not exist, in the old SAM
        self.write_sam(J("old_stray.sam"), self.pairs, "old.fa",
                       edit=lambda lines: lines + ["ghost\t2113\tA\t30001\t60\t50M50H\t=\t1\t0\t*\t*\n"])
        rc, res, err = self.merge(old="old_stray.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("belong to no read", res["error"])

    def test_name_file_bound(self):
        J = self.J
        with open(self.record) as f:
            rec = json.load(f)
        path = os.path.join(os.path.dirname(self.record), rec["remap_names_file"]["path"])
        import numpy as np
        keys = np.load(path)
        np.save(path, keys[:-1], allow_pickle=False)
        rc, res, err = self.merge()
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("name file", res["error"])

    def test_samcheck_unmapped_mates(self):
        # minimap2's conventions for unmapped mates: placed at the mapped mate's position, 0x8/0x20 set
        J = self.J
        with open(J("u.sam"), "w") as f:
            f.write("a\t73\tA\t101\t60\t100M\t=\t101\t0\t*\t*\n"        # mapped, mate unmapped (0x8)
                    "a\t133\tA\t101\t0\t*\t=\t101\t0\t*\t*\n"           # unmapped, at its mate's position
                    "b\t77\t*\t0\t0\t*\t*\t0\t0\t*\t*\nb\t141\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
                    "c\t97\tA\t501\t60\t100M\tB\t801\t0\t*\t*\n"        # mates on two sequences, mate reverse
                    "c\t145\tB\t801\t60\t100M\tA\t501\t0\t*\t*\n")
        ck = PL.SamCheck("u.sam")
        for line in PL._records(J("u.sam")):
            c = line.split(b"\t", 9)
            ck.add(c, PL.name_hash(c[0]))
        self.assertEqual(ck.finish()["pairs"], 3)
        with open(J("u.sam")) as f:
            txt = f.read()
        with open(J("u2.sam"), "w") as f:                              # mate-reverse flag lost on c's read 1
            f.write(txt.replace("c\t97\t", "c\t65\t"))
        ck = PL.SamCheck("u2.sam")
        for line in PL._records(J("u2.sam")):
            c = line.split(b"\t", 9)
            ck.add(c, PL.name_hash(c[0]))
        with self.assertRaises(PL.SamCheckError):
            ck.finish()


class TestToolBinding(Base):
    def test_aligner_identity(self):
        J = self.J
        sub = [x for x in self.pairs if x[0] in self.redo]
        # another thread count and other file names: the same run
        self.write_sam(J("new_t.sam"), sub, "new.fa", new=True,
                       pg="@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -t 16 -ax sr /data/new.mmi a.fq b.fq\n")
        rc, res, err = self.merge(new="new_t.sam")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["tools"]["aligner"]["options"], ["-x sr", "-a"])
        for pg, why in (("@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1210\tCL:minimap2 -ax sr new.fa a.fq b.fq\n", "version"),
                        ("@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax sr -k 19 new.fa a.fq b.fq\n", "options"),
                        ("@PG\tID:bwa\tPN:bwa\tVN:0.7.18\tCL:bwa mem new.fa a.fq b.fq\n", "program"),
                        ("", "names no program")):
            self.write_sam(J("new_x.sam"), sub, "new.fa", new=True, pg=pg)
            rc, res, err = self.merge(new="new_x.sam")
            self.assertEqual(rc, 1, (why, err, res))
            self.assertIn(why, res["error"])
        # accepted only when the user says so, and the result records it
        self.write_sam(J("new_x.sam"), sub, "new.fa", new=True,
                       pg="@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1210\tCL:minimap2 -ax sr new.fa a.fq b.fq\n")
        rc, res, err = self.merge("old.sam", "new_x.sam", "m.sam", "--unchecked-tools")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["tools"]["status"], "unchecked by request")

    def test_read_groups_and_post_processing(self):
        J = self.J
        sub = [x for x in self.pairs if x[0] in self.redo]
        self.write_sam(J("new_rg.sam"), sub, "new.fa", new=True, extra_header="@RG\tID:x\tSM:SAMPLE_B\n")
        rc, res, err = self.merge(new="new_rg.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("read groups", res["error"])
        # the seventh review's case: --unchecked-tools does not waive the read groups
        rc, res, err = self.merge("old.sam", "new_rg.sam", "m.sam", "--unchecked-tools")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("read groups", res["error"])
        self.assertFalse(os.path.exists(J("m.sam")))
        # sorted and converted by samtools after alignment: records unchanged, accepted
        post = ("@PG\tID:samtools\tPN:samtools\tPP:minimap2\tVN:1.24\tCL:samtools sort -o old.bam old.sam\n"
                "@PG\tID:samtools.1\tPN:samtools\tPP:samtools\tVN:1.24\tCL:samtools view -h -o old.sam old.bam\n")
        self.write_sam(J("old_post.sam"), self.pairs, "old.fa",
                       pg=PG % ("old.fa", "r_1.fq", "r_2.fq") + post)
        with open(self.record) as f:
            rec = json.load(f)
        rc, res, err = self.merge(old="old_post.sam")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["tools"]["post_processing"], [])
        # filtered after alignment: records may differ from the new run's
        filt = "@PG\tID:samtools\tPN:samtools\tPP:minimap2\tVN:1.24\tCL:samtools view -h -q 20 -o old.sam old.bam\n"
        self.write_sam(J("old_filt.sam"), self.pairs, "old.fa", pg=PG % ("old.fa", "r_1.fq", "r_2.fq") + filt)
        rc, res, err = self.merge(old="old_filt.sam")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("processed differently", res["error"])
        self.assertIsNone(rec.get("old_sam"))

    def test_semantics_domain(self):
        # both runs agree, but outside the domain the declaration was validated for: refused
        J = self.J
        sub = [x for x in self.pairs if x[0] in self.redo]
        for opts, why in (("-ax sr -r 5000", "outside the domain"), ("-ax sr -k 19", "-k 19"),
                          ("-ax map-ont", "preset"), ("-ax sr -I 50k", "split into parts")):
            pg_old = "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 %s old.fa r_1.fq r_2.fq\n" % opts
            pg_new = "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 %s new.fa x_1.fq x_2.fq\n" % opts
            self.write_sam(J("old_d.sam"), self.pairs, "old.fa", pg=pg_old)
            self.write_sam(J("new_d.sam"), sub, "new.fa", new=True, pg=pg_new)
            rc, res, err = self.merge(old="old_d.sam", new="new_d.sam")
            self.assertEqual(rc, 1, (opts, err, res))
            self.assertIn(why, res["error"])
            # reuse-reads refuses it up front when it reads the old SAM
            rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"),
                                    J("r_2.fq"), "--remap", J("redo_d"), "--window", "500", "--old-sam", J("old_d.sam"))
            self.assertEqual(rc, 1, (opts, err, res))
        # an index of one part (the 60-kb reference fits -I 100k) is in the domain
        pg = "@PG\tID:minimap2\tPN:minimap2\tVN:2.28-r1209\tCL:minimap2 -ax sr -I 100k %s r_1.fq r_2.fq\n"
        self.write_sam(J("old_i.sam"), self.pairs, "old.fa", pg=pg % "old.fa")
        self.write_sam(J("new_i.sam"), sub, "new.fa", new=True, pg=pg % "new.fa")
        rc, res, err = self.merge(old="old_i.sam", new="new_i.sam")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["tools"]["domain"]["index_parts"], 1)
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("redo_d"), "--window", "500", "--old-sam", J("old.sam"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["aligner_domain"]["status"], "checked")
        rc, res, err = self.merge()
        self.assertEqual(res["tools"]["domain"]["status"], "checked")

    def test_normalization(self):
        n = BD.normalize_command
        self.assertEqual(n("minimap2", "minimap2 -t 8 -ax sr ref.fa a.fq b.fq"),
                         n("minimap2", "minimap2 -ax sr -t2 /x/ref.mmi c.fq d.fq"))
        self.assertEqual(n("minimap2", "minimap2 -a -x sr --secondary=no r.fa a.fq"),
                         ["-x sr", "-a", "--secondary no"])
        self.assertNotEqual(n("minimap2", "minimap2 -ax sr r a b"), n("minimap2", "minimap2 -ax sr --seed 7 r a b"))
        self.assertEqual(n("mpileup", "mpileup -f /a/ref.fa -a AD,DP -R c.bed -Ob -o x.bcf m.bam"),
                         ["-f", "<file>", "-a", "AD,DP", "<file>"])
        self.assertEqual(n("call", "call -mv -Ov -o x.vcf x.bcf; Date=Sun Oct 25 01:30:17 2026"), ["-mv", "<file>"])
        self.assertTrue(BD.record_preserving({"PN": "samtools", "CL": "samtools view -h -o a.sam a.bam"}))
        self.assertTrue(BD.record_preserving({"PN": "samtools", "CL": "samtools sort -@ 4 -m 2G -o a.bam a.sam"}))
        self.assertFalse(BD.record_preserving({"PN": "samtools", "CL": "samtools view -h -F 4 a.bam"}))
        self.assertFalse(BD.record_preserving({"PN": "samtools", "CL": "samtools view -h a.bam chr1"}))
        self.assertFalse(BD.record_preserving({"PN": "samtools", "CL": "samtools calmd a.bam ref.fa"}))
        self.assertTrue(BD.record_preserving({"ID": "gsq.reuse-merge", "PN": "gsq"}))


class TestCallsBinding(Base):
    def vcf(self, path, sample, regions="", ver="1.24+htslib-1.24", ad="R", extra_opts="", records=None):
        head = VCF_HEAD % {"ref": "/x/ref.fa", "regions": regions, "out": path, "bam": "/x/in.bam",
                           "date": "Mon Oct 26 10:00:00 2026", "sample": sample}
        head = head.replace("Number=R,Type=Integer,Description=\"Allelic depths\"",
                            "Number=%s,Type=Integer,Description=\"Allelic depths\"" % ad)
        head = head.replace("1.24+htslib-1.24", ver).replace("-a AD,DP", "-a AD,DP" + extra_opts)
        with open(path, "w") as f:
            f.write(head)
            for nm, p, alt in records or []:
                f.write("%s\t%d\t.\tA\t%s\t50\tPASS\tDP=10\tGT:AD\t0/1:5,5\n" % (nm, p, alt))

    def regions(self):
        J = self.J
        rc, res, err = self.gsq("reuse-regions", "--reuse", self.record, "--old-sam", J("old.sam"), "--new-sam",
                                J("new.sam"), "--regions", J("r.bed"), "--compute", J("c.bed"))
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["tools"]["status"], "checked")

    def calls(self, new, *extra):
        J = self.J
        return self.gsq("reuse-calls", "--reuse", self.record, "--old-vcf", J("old.vcf"), "--new-vcf", J(new),
                        "--regions", J("r.bed"), "-o", J("calls.vcf"), *extra)

    def test_samples_must_match(self):
        J = self.J
        self.regions()
        self.vcf(J("old.vcf"), "SAMPLE_A", records=[("A", 1001, "C"), ("B", 501, "G")])
        self.vcf(J("fresh.vcf"), "SAMPLE_B", regions=" -R /x/c.bed", records=[("A", 15501, "T")])
        rc, res, err = self.calls("fresh.vcf")
        self.assertEqual(rc, 1, err + str(res))                       # the review's case: refused
        self.assertIn("sample columns differ", res["error"])
        self.assertFalse(os.path.exists(J("calls.vcf")))
        rc, res, err = self.calls("fresh.vcf", "--unchecked-tools")    # not a tool question: still refused
        self.assertEqual(rc, 1, err + str(res))
        rc, res, err = self.calls("fresh.vcf", "--rename-sample", "SAMPLE_A=SAMPLE_B")
        self.assertEqual(rc, 0, err + str(res))                       # an explicit statement, recorded
        self.assertEqual(res["binding"]["renamed"], {"SAMPLE_A": "SAMPLE_B"})
        with open(J("calls.vcf")) as f:
            self.assertTrue(f.read().split("#CHROM")[1].split("\n")[0].endswith("\tSAMPLE_B"))
        rc, res, err = self.calls("fresh.vcf", "--rename-sample", "SAMPLE_C=SAMPLE_B")
        self.assertEqual(rc, 1, err + str(res))
        # same sample, regions differ (the caller ran on the compute regions): accepted
        self.vcf(J("fresh_same.vcf"), "SAMPLE_A", regions=" -R /x/c.bed", records=[("A", 15501, "T")])
        rc, res, err = self.calls("fresh_same.vcf")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["binding"]["status"], "checked")

    def test_definitions_and_caller(self):
        J = self.J
        self.regions()
        self.vcf(J("old.vcf"), "S", records=[("A", 1001, "C")])
        for kw, why in (({"ad": "1"}, "definitions"), ({"ver": "1.21+htslib-1.21"}, "Version"),
                        ({"extra_opts": " -q 20"}, "Command")):
            self.vcf(J("fresh.vcf"), "S", regions=" -R /x/c.bed", records=[("A", 15501, "T")], **kw)
            rc, res, err = self.calls("fresh.vcf")
            self.assertEqual(rc, 1, (kw, err, res))
            self.assertIn(why, res["error"])
        # another caller version accepted only on request, and recorded; definitions still compared
        self.vcf(J("fresh.vcf"), "S", regions=" -R /x/c.bed", ver="1.21+htslib-1.21", records=[("A", 15501, "T")])
        rc, res, err = self.calls("fresh.vcf", "--unchecked-tools")
        self.assertEqual(rc, 0, err + str(res))
        self.assertEqual(res["binding"]["status"], "unchecked by request")

    def test_semantic_files_bound_by_content(self):
        """The seventh review's case: another ploidy file under the same option passed as checked.
        Files that define the calls are compared by content against the original manifest."""
        import hashlib
        J = self.J
        with open(J("diploid.txt"), "w") as f:
            f.write("* * * * 2\n")
        with open(J("haploid.txt"), "w") as f:
            f.write("* * * * 1\n")
        def sha(p):
            with open(p, "rb") as f:
                return hashlib.sha256(f.read()).hexdigest()

        def header(path, ploidy):
            self.vcf(path, "S", extra_opts="")
            with open(path) as f:
                txt = f.read()
            with open(path, "w") as f:
                f.write(txt.replace("call -mv", "call -mv --ploidy-file %s" % ploidy))
            return BD.vcf_header(path)
        old = header(J("old_p.vcf"), "/run1/ploidy.txt")
        new_h = header(J("new_p.vcf"), J("haploid.txt"))
        # the paths differ, the normalized commands do not: content decides
        self.assertEqual(BD._norm_program_line("bcftools_callCommand", old["programs"]["bcftools_callCommand"]),
                         BD._norm_program_line("bcftools_callCommand", new_h["programs"]["bcftools_callCommand"]))
        with self.assertRaises(BD.BindingError) as e:                  # no manifest record of the old file
            BD.caller_binding(old, new_h)
        self.assertIn("manifest", str(e.exception))
        with self.assertRaises(BD.BindingError) as e:                  # recorded, other content: refused
            BD.caller_binding(old, new_h, old_files={"ploidy.txt": sha(J("diploid.txt"))})
        self.assertIn("other content", str(e.exception))
        new_d = header(J("new_d.vcf"), J("diploid.txt"))
        res = BD.caller_binding(old, new_d, old_files={"ploidy.txt": sha(J("diploid.txt"))})
        self.assertEqual(res["status"], "checked")
        self.assertEqual(res["semantic_files"], [{"line": "bcftools_callCommand", "option": "--ploidy-file",
                                                  "sha256": sha(J("diploid.txt"))}])
        new_m = header(J("new_m.vcf"), J("missing.txt"))
        with self.assertRaises(BD.BindingError) as e:                  # the new file cannot be read here
            BD.caller_binding(old, new_m, old_files={"ploidy.txt": sha(J("diploid.txt"))})
        self.assertIn("cannot be read", str(e.exception))
        self.assertEqual(BD.caller_binding(old, new_h, unchecked=True)["status"], "unchecked by request")
        self.assertEqual(BD.semantic_files("call", "call -mv --ploidy-file=a.txt -S s.txt -o x.vcf"),
                         [("--ploidy-file", "a.txt"), ("-S", "s.txt")])
        self.assertEqual(BD.semantic_files("mpileup", "mpileup -G rg.txt -f r.fa x.bam"), [("-G", "rg.txt")])


if __name__ == "__main__":
    unittest.main()


class TestScale(Base):
    """What keeps a whole genome within 48 GB: Bloom filters for block sets too large to sort, a
    block-set cache shared by a cohort, and a refusal for the k-mer counts of /1."""

    def test_bloom_block_is_a_safe_superset(self):
        import numpy as np
        from gl1seq import reuse as RU
        asm = PL.AssemblyChange.of([self.cert], ["A", "B"], [self.A, self.B], [build(self.A, DNA).id, build(self.B, DNA).id])
        exact, st = PL.block_set(asm, None, None, 21, 500)
        bloom, st2 = PL.block_set(asm, None, None, 21, 500, exact_max=1)
        self.assertIsInstance(bloom, RU.KmerBloom)
        self.assertEqual(st2["kind"], "bloom")
        self.assertTrue(bloom.maybe(exact).all())                        # never misses a blocked k-mer
        J = self.J
        a = PL.reads_to_remap(asm, None, None, J("r_1.fq"), J("r_2.fq"), J("x_1.fq"), J("x_2.fq"), 21, 500,
                              block=(exact, st), names=True)
        b = PL.reads_to_remap(asm, None, None, J("r_1.fq"), J("r_2.fq"), J("y_1.fq"), J("y_2.fq"), 21, 500,
                              block=(bloom, st2), names=True)
        self.assertTrue(set(a["remap_hashes"].tolist()) <= set(b["remap_hashes"].tolist()))
        self.assertLessEqual(b["to_remap"] - a["to_remap"], 0.02 * a["pairs"] + 1)
        # the moved block too
        rng = random.Random(3)
        A = rnd(rng, 30000)
        cert, A2 = certify(A, lambda T: [S.Ref(T, 0, 10000), S.Lit(bytes([1]) * 7), S.Ref(T, 10000, 30000)])
        ch = PL.RU.Change.of(cert)
        m_exact, _ = PL.moved_block(ch, A, 21)
        m_bloom, mst = PL.moved_block(ch, A, 21, exact_max=1)
        self.assertEqual(mst["kind"], "bloom")
        self.assertTrue(m_bloom.maybe(m_exact).all())
        self.assertEqual(ch.moved_ranges(), [(10000, 30000)])

    def test_block_cache(self):
        J = self.J
        args = ["reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"), "--remap",
                J("bc"), "--block-cache", J("blocks.npz")]
        rc, r1, err = self.gsq(*args, "--window", "500")
        self.assertEqual((rc, r1.get("block_cache")), (0, "written"), err + str(r1))
        rc, r2, err = self.gsq(*args, "--window", "500")
        self.assertEqual((rc, r2.get("block_cache")), (0, "read"), err + str(r2))
        self.assertEqual((r1["to_remap"], r1["set"]), (r2["to_remap"], r2["set"]))
        rc, r3, err = self.gsq(*args, "--window", "600")                 # another window: not this cache
        self.assertEqual(rc, 1, err + str(r3))
        self.assertIn("block sets of another", r3["error"])

    def test_bloom_block_cache_round_trip(self):
        """A dense update's block sets are Bloom filters; read back from the cache they must hash as
        they were built (3.3a5's cache left out the number of hash positions: the whole-genome smoke
        run's second reading of a cached Bloom filter failed on it). A 3.3a5 cache, without that
        number, reads with KmerBloom's default."""
        import numpy as np
        from gl1seq import cli as CLI
        from gl1seq import reuse as RU
        J = self.J
        rng = np.random.default_rng(5)
        keys = rng.integers(0, 2 ** 62, 5000, dtype=np.uint64)
        b = RU.KmerBloom(5000)
        b.add(keys)
        probe = np.concatenate([keys[:1000], rng.integers(0, 2 ** 62, 3000, dtype=np.uint64)])
        label = b"L" * 32
        CLI._save_block_cache(J("bloom.npz"), label, (b, {"kind": "bloom"}), (b, {"kind": "bloom"}))
        got = CLI._load_block_cache(J("bloom.npz"), label)
        for blk in (got["block"][0], got["moved"][0]):
            self.assertIsInstance(blk, RU.KmerBloom)
            self.assertEqual((blk.k, blk.m, blk.n), (b.k, b.m, b.n))
            self.assertTrue(bool(blk.maybe(keys).all()))
            np.testing.assert_array_equal(blk.maybe(probe), b.maybe(probe))
        old = {"label": np.frombuffer(label, np.uint8), "b_kind": np.array([1], np.int64), "b_words": b.words,
               "b_m": np.array([b.m, b.n], np.int64), "b_stats": np.frombuffer(b"{}", np.uint8)}
        with open(J("bloom_a5.npz"), "wb") as f:
            np.savez(f, **old)
        blk = CLI._load_block_cache(J("bloom_a5.npz"), label)["block"][0]
        self.assertEqual(blk.k, 8)
        np.testing.assert_array_equal(blk.maybe(probe), b.maybe(probe))

    def test_exemption_memory_guard(self):
        J = self.J
        rc, res, err = self.gsq("reuse-reads", J("c.gsq"), "--old", J("old.fa"), "--reads", J("r_1.fq"), J("r_2.fq"),
                                "--remap", J("mo"), "--max-occ", "5000", "--max-memory-gb", "0.000001")
        self.assertEqual(rc, 1, err + str(res))
        self.assertIn("align/minimap2-sr/2", res["error"])


class TestParallelPasses(Base):
    """reuse-merge and reuse-regions share their passes among worker processes (--jobs): output,
    checks and refusals are the same, byte for byte, for any number of workers and any block size."""

    def lib(self):
        from gl1seq import cli as CLI
        rec = CLI._load_record(self.record)
        base = os.path.dirname(os.path.abspath(self.record))
        return dict(asm=CLI._record_assembly(rec, base), paired=CLI._record_paired(rec), reads=rec["reads_names"],
                    remap=rec["remap_names"], remap_names=CLI._record_remap_names(rec, base))

    def small_blocks(self):
        saved = PL._BLOCK
        PL._BLOCK = 3000                         # about 60 records per block: many blocks, many workers
        self.addCleanup(setattr, PL, "_BLOCK", saved)

    def merge_lib(self, jobs, new="new.sam", out="mp.sam", **kw):
        a = self.lib()
        J = self.J
        return PL.merge_alignments_assembly(a["asm"], J("old.sam"), J(new), J(out), paired=a["paired"], reads=a["reads"],
                                            remap=a["remap"], remap_names=a["remap_names"], jobs=jobs, **kw)

    def test_audit_ignores_the_order_of_a_pairs_records(self):
        """A coordinate-sorted old file holds a pair's records in another order than the aligner wrote
        them; the audit compares each read's records as a multiset (3.3a4: the comparison in file
        order reported every audited pair of B20's sorted alignments as differing)."""
        names = {nm.encode() for nm in self.redo}

        def swap(lines):                          # each pair's second record first
            return [x for i in range(0, len(lines), 2) for x in (lines[i + 1], lines[i])]
        r_plain = self.merge_lib(1, out="ma.sam", audit_names=names)["audit"]
        self.write_sam(self.J("old.sam"), self.pairs, "old.fa", edit=swap)
        for jobs in (1, 2):
            r_swapped = self.merge_lib(jobs, out="mb%d.sam" % jobs, audit_names=names)["audit"]
            self.assertEqual((r_swapped["sampled"], r_swapped["differing"]), (r_plain["sampled"], r_plain["differing"]))
        self.assertEqual(r_plain["sampled"], len(names))
        self.assertLess(r_plain["differing"], len(names))
        a = {b"r": [b"x\t99\tA\t1", b"x\t147\tA\t301"]}
        b = {b"r": [b"x\t147\tA\t301", b"x\t99\tA\t1"]}
        self.assertEqual(PL._audit_result(a, b, {b"r"})["differing"], 0)
        b[b"r"][0] = b"x\t147\tA\t302"
        self.assertEqual(PL._audit_result(a, b, {b"r"})["differing"], 1)

    def test_merge_same_for_any_jobs(self):
        self.small_blocks()
        names = {nm.encode() for nm in sorted(self.redo)[:5]} | {b"p1", b"p2"}
        r1 = self.merge_lib(1, out="m1.sam", audit_names=names)
        r3 = self.merge_lib(3, out="m3.sam", audit_names=names)
        self.assertEqual(r1, r3)
        with open(self.J("m1.sam"), "rb") as f1, open(self.J("m3.sam"), "rb") as f3:
            self.assertEqual(f1.read(), f3.read())
        self.assertEqual(r1["checks"]["merged"]["pairs"], 300)
        rc, res, err = self.merge(out="m_cli.sam")
        rc2, res2, err2 = self.merge("old.sam", "new.sam", "m_cli2.sam", "--jobs", "2")
        self.assertEqual((rc, rc2), (0, 0), err + err2)
        with open(self.J("m_cli.sam"), "rb") as f1, open(self.J("m_cli2.sam"), "rb") as f2:
            a, b = f1.read(), f2.read()
        strip = lambda t: [x for x in t.split(b"\n") if not x.startswith(b"@PG\tID:gsq")]    # noqa: E731
        self.assertEqual(strip(a), strip(b))     # the gsq @PG line records the command line

    def test_merged_in_read_order(self):
        """reuse-merge writes the old SAM's read order, each re-mapped read's new records where its old
        ones were (3.3a6), so that a stable sort gives full re-mapping's file with ties in the same
        order; an audit sample written after the other pairs (reuse-reads' bottom-k sample) goes to
        its place too, for any number of workers and blocks that cut reads apart."""
        self.small_blocks()
        J = self.J
        tag = lambda lines: [x.rstrip("\n") + "\tXN:i:1\n" for x in lines]      # noqa: E731
        redo = [x for x in self.pairs if x[0] in self.redo]
        audit = redo[1::4]
        rest = [x for x in redo if x not in audit]
        self.write_sam(J("new_t.sam"), rest + audit, "new.fa", new=True, edit=tag)
        expect = []
        for nm, seq, p in self.pairs:
            lines = self.pair_lines(nm, seq, p)
            expect += tag(lines) if nm in self.redo else lines
        names = {x[0].encode() for x in audit}
        res = []
        for jobs in (1, 3):
            r = self.merge_lib(jobs, new="new_t.sam", out="o%d.sam" % jobs, audit_names=names)
            self.assertEqual(r["order"], "input")
            with open(J("o%d.sam" % jobs)) as f:
                self.assertEqual([x for x in f if not x.startswith("@")], expect)
            res.append(r)
        self.assertEqual(res[0], res[1])
        self.assertEqual(res[0]["audit"]["sampled"], len(names))
        r = self.merge_lib(1, new="new_t.sam", out="oa.sam", audit_names=names, order="appended")
        self.assertEqual(r["order"], "appended")
        with open(J("oa.sam")) as f:
            body = [x for x in f if not x.startswith("@")]
        self.assertNotEqual(body, expect)
        self.assertEqual(sorted(body), sorted(expect))

    def test_read_order_refused_for_another_order(self):
        """In read order, a new SAM that holds the re-mapped reads in another order, or an old SAM
        that holds a read's records apart (sorted by coordinate), is refused and nothing written;
        --order appended merges them as 3.3a5 did."""
        self.small_blocks()
        J = self.J
        redo = [x for x in self.pairs if x[0] in self.redo]
        swapped = redo[:]
        swapped[2], swapped[-3] = swapped[-3], swapped[2]
        self.write_sam(J("new_s.sam"), swapped, "new.fa", new=True)
        self.write_sam(J("old_sorted.sam"), self.pairs, "old.fa",
                       edit=lambda lines: sorted(lines, key=lambda x: (x.split("\t")[2], int(x.split("\t")[3]))))
        a = self.lib()
        for jobs in (1, 3):
            for old, new in (("old.sam", "new_s.sam"), ("old_sorted.sam", "new.sam")):
                with self.assertRaises(PL.SamCheckError) as cm:
                    PL.merge_alignments_assembly(a["asm"], J(old), J(new), J("s.sam"), paired=a["paired"],
                                                 reads=a["reads"], remap=a["remap"], remap_names=a["remap_names"],
                                                 jobs=jobs)
                self.assertIn("read order", str(cm.exception))
                self.assertFalse(os.path.exists(J("s.sam")))
        self.assertEqual(self.merge_lib(1, new="new_s.sam", out="sa.sam", order="appended")["order"], "appended")
        rc, res, err = self.merge("old.sam", "new_s.sam", "s_cli.sam")
        self.assertNotEqual(rc, 0)
        self.assertIn("read order", json.dumps(res) + err)
        rc, res, err = self.merge("old.sam", "new_s.sam", "s_cli.sam", "--order", "appended")
        self.assertEqual(rc, 0, err)
        self.assertEqual(res["order"], "appended")

    def test_read_order_refusals_name_the_cause(self):
        """In read order (an independent review of 3.3a6): an audit read whose records lie both before
        the audit tail and in it is refused, not written short; an old SAM that holds a kept read's
        records apart is refused; a new SAM that lacks a re-mapped read is refused as lacking it;
        a sample drawn by fraction, in input order with the others, needs no tail."""
        self.small_blocks()
        J = self.J
        a = self.lib()
        redo = [x for x in self.pairs if x[0] in self.redo]
        audit = redo[1::4]
        rest = [x for x in redo if x not in audit]
        names = {x[0].encode() for x in audit}
        first = audit[0][0]

        def split_audit(lines):                   # the first audit pair's first record, before the tail
            i = next(k for k, x in enumerate(lines) if x.startswith(first + "\t"))
            return [lines[i]] + lines[:i] + lines[i + 1:]
        self.write_sam(J("new_split.sam"), rest + audit, "new.fa", new=True, edit=split_audit)
        kept = next(x[0] for x in self.pairs if x[0] not in self.redo)

        def apart(lines):                         # a kept pair's second record at the end of the file
            i = next(k for k, x in enumerate(lines) if x.startswith(kept + "\t147"))
            return lines[:i] + lines[i + 1:] + [lines[i]]
        self.write_sam(J("old_apart.sam"), self.pairs, "old.fa", edit=apart)
        self.write_sam(J("new_short.sam"), redo[:-1], "new.fa", new=True)
        for jobs in (1, 3):
            with self.assertRaises(PL.SamCheckError) as cm:
                self.merge_lib(jobs, new="new_split.sam", out="x.sam", audit_names=names)
            self.assertIn("read order", str(cm.exception))
            with self.assertRaises(PL.SamCheckError) as cm:
                PL.merge_alignments_assembly(a["asm"], J("old_apart.sam"), J("new.sam"), J("x.sam"), paired=a["paired"],
                                             reads=a["reads"], remap=a["remap"], remap_names=a["remap_names"], jobs=jobs)
            self.assertIn("records apart", str(cm.exception))
            with self.assertRaises(PL.SamCheckError) as cm:
                self.merge_lib(jobs, new="new_short.sam", out="x.sam")
            self.assertIn("does not hold the re-mapped reads the reuse record names", str(cm.exception))
            self.assertFalse(os.path.exists(J("x.sam")))
        # a fraction-drawn sample comes in input order with the others: placed by the stream alone
        self.write_sam(J("new_frac.sam"), redo, "new.fa", new=True)
        r = self.merge_lib(3, new="new_frac.sam", out="f.sam", audit_names=names, audit_tail=False)
        with open(J("f.sam")) as f:
            body = [x for x in f if not x.startswith("@")]
        with open(J("old.sam")) as f:
            self.assertEqual(body, [x for x in f if not x.startswith("@")])
        self.assertEqual(r["audit"]["sampled"], len(names))

    def test_refusals_same_for_any_jobs(self):
        self.small_blocks()
        J = self.J
        self.write_sam(J("new_r1.sam"), [x for x in self.pairs if x[0] in self.redo], "new.fa", new=True,
                       edit=lambda lines: [x for x in lines if "\t147\t" not in x])
        msgs = []
        for jobs in (1, 3):
            with self.assertRaises(PL.SamCheckError) as cm:
                self.merge_lib(jobs, new="new_r1.sam", out="bad%d.sam" % jobs)
            msgs.append(str(cm.exception))
            self.assertFalse(os.path.exists(J("bad%d.sam" % jobs)))
        self.assertEqual(msgs[0], msgs[1])
        # a stray record in the middle of the old file, past the first blocks
        self.write_sam(J("old_stray.sam"), self.pairs, "old.fa",
                       edit=lambda lines: lines[:400] + ["zz\t355\tA\t10\t0\t10M\t=\t20\t0\t*\t*\n"] + lines[400:])
        a = self.lib()
        msgs = []
        for jobs in (1, 3):
            with self.assertRaises(PL.SamCheckError) as cm:
                PL.recall_regions_assembly(a["asm"], J("old_stray.sam"), J("new.sam"), paired=a["paired"],
                                           reads=a["reads"], remap=a["remap"], remap_names=a["remap_names"], jobs=jobs)
            msgs.append(str(cm.exception))
        self.assertEqual(msgs[0], msgs[1])

    def test_kept_records_checked_in_place(self):
        # under a certificate that keeps coordinates, reused records are written as they are once
        # checked; one placed in the certificate's letters is refused with the translation's error
        from gl1seq import reuse as RU
        self.small_blocks()
        J = self.J
        nm, seq, _ = next(x for x in self.pairs if x[0] not in self.redo and x[1] == "A")
        moved = [(n, s, 15500 if n == nm else q) for n, s, q in self.pairs]
        self.write_sam(J("old_in_letters.sam"), moved, "old.fa")
        a = self.lib()
        line = self.pair_lines(nm, "A", 15500)[0].encode()
        with self.assertRaises(RU.ReuseError) as cm:
            PL.translate_sam_record(line, PL.Translator(a["asm"]))
        for jobs in (1, 3):
            with self.assertRaises(RU.ReuseError) as cm2:
                PL.merge_alignments_assembly(a["asm"], J("old_in_letters.sam"), J("new.sam"), J("x.sam"),
                                             paired=a["paired"], reads=a["reads"], remap=a["remap"],
                                             remap_names=a["remap_names"], jobs=jobs)
            self.assertEqual(str(cm2.exception), str(cm.exception))
            self.assertFalse(os.path.exists(J("x.sam")))

    def test_regions_same_for_any_jobs(self):
        self.small_blocks()
        J = self.J
        moved = [(nm, seq, p + (7 if nm in sorted(self.redo)[:9] else 0)) for nm, seq, p in self.pairs
                 if nm in self.redo]
        self.write_sam(J("new_moved.sam"), moved, "new.fa", new=True)
        a = self.lib()
        out = [PL.recall_regions_assembly(a["asm"], J("old.sam"), J("new_moved.sam"), paired=a["paired"], reads=a["reads"],
                                          remap=a["remap"], remap_names=a["remap_names"], jobs=jobs)
               for jobs in (1, 3)]
        self.assertEqual(out[0], out[1])
        self.assertGreater(out[0]["changed_pairs"], 0)


class TestBwaReferenceModel(unittest.TestCase):
    """bwa index replaces ambiguous bases with lrand48() & 3 after srand48(11), in reference order
    (bntseq.c); gsq reproduces it to find where bwa's reference changed though the certified one
    did not (B29)."""

    FIRST = [1, 2, 2, 2, 0, 0, 1, 0, 2, 1, 3, 1, 3, 1, 1, 3, 3, 2, 0, 2, 1, 3, 1, 3]   # glibc lrand48() & 3, srand48(11)

    def test_lrand48(self):
        self.assertEqual(PL.lrand48_bits(11, 24).tolist(), self.FIRST)
        self.assertEqual(PL.lrand48_bits(11, 300000, block=1000).tolist(), PL.lrand48_bits(11, 300000).tolist())
        try:
            import ctypes
            libc = ctypes.CDLL("libc.so.6")
        except OSError:
            self.skipTest("no glibc to compare with")
        libc.srand48(11)
        libc.lrand48.restype = ctypes.c_long
        self.assertEqual([libc.lrand48() & 3 for _ in range(5000)], PL.lrand48_bits(11, 5000).tolist())

    def test_changed_replacements(self):
        rng = random.Random(29)
        A = bytearray(rnd(rng, 40000))
        A[30000:30100] = bytes([15]) * 100                # an N run
        B = rnd(rng, 5000)
        A = bytes(A)
        nt = [PL._NT4_CODE[x] for x in self.FIRST]
        eff = PL.bwa_effective([A, B])[0]
        self.assertEqual(list(eff[30000:30024]), nt)       # the stream starts at the first ambiguous base
        self.assertEqual(eff[:30000], A[:30000])
        # masking before the run re-draws its replacements; a substitution after it does not
        for pieces, expect in ((lambda T: [S.Ref(T, 0, 1000), S.Lit(bytes([15]) * 100), S.Ref(T, 1100, 40000)], True),
                               (lambda T: [S.Ref(T, 0, 35000), S.Lit(bytes([1])), S.Ref(T, 35001, 40000)], False)):
            cert, A2 = certify(A, pieces)
            ch = PL.RU.Change.of(cert)
            asm = PL.AssemblyChange(["A", "B"], {"A": ch}, {"A": len(A), "B": len(B)}, {"A": A, "B": B}, {"A": A2, "B": B})
            changed = PL.bwa_changed_ambiguity(asm).get("A", [])
            if expect:
                self.assertGreater(len(changed), 50)          # about three in four replacements differ
                self.assertTrue(all(30000 <= p < 30100 for p in changed))
                self.assertGreater(PL.bwa_block_extra(asm, 19, 500).size, 0)
            else:
                self.assertEqual(changed, [])
