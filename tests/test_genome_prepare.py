"""The genome preparer (gl1seq.genome): ids, deltas, haplotypes, the pack and the plan.

Every reference id is the one gl1seq computes; every haplotype rebuilt from the pack's objects
(reference + delta) is the VCF's genotype applied as written and has the id its manifest records;
what the VCF reader skips is counted; two spellings of one indel give one delta; the pack holds
exactly the plan's objects, each checked against its id; two runs write the same state.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from genome_data import naive_haplotype, synthetic          # noqa: E402
from gl1seq.alphabet import normalize, render                # noqa: E402
from gl1seq.delta import Edit, decode_record                 # noqa: E402
from gl1seq.genome import onchain as OC                      # noqa: E402
from gl1seq.genome.pack import Pack                          # noqa: E402
from gl1seq.genome.prepare import overview_records, prepare  # noqa: E402
from gl1seq.genome.reader import Genomes, ReadError, records  # noqa: E402
from gl1seq.genome.vcf import VcfReader                      # noqa: E402
from gl1seq.records import rtree_id                          # noqa: E402
from gl1seq.tree import build                                # noqa: E402


def quiet(*a):
    pass


class Prepared(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-")
        cls.data = synthetic(cls.tmp)
        vcf = os.path.join(cls.tmp, "g.vcf")
        cls.genomes = [{"name": "A", "sample": "A", "vcf": [vcf], "meta": {"population": "SYN"}},
                       {"name": "B", "sample": "B", "vcf": [vcf]}]
        cls.out = os.path.join(cls.tmp, "out")
        cls.report = prepare(os.path.join(cls.tmp, "ref.fa"), cls.out, "Synthetic", cls.genomes, log=quiet)
        cls.pack = Pack(os.path.join(cls.out, "genome.gsqpack"))
        cls.gs = Genomes(cls.pack)

    @classmethod
    def tearDownClass(cls):
        cls.pack.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_reference_ids(self):
        for e in self.report["reference"]["sequences"]:
            codes, runs = normalize(self.data["refs"][e["name"]], "dna")
            t = build(codes, 1)
            self.assertEqual(e["id"], t.id.hex())
            self.assertEqual(self.gs.reference(e["name"]), codes)
            sid, n, mask = self.gs.members[e["name"]]
            self.assertEqual((sid, n), (t.id, t.n))
            self.assertIsNotNone(mask)                         # both have lowercase runs
            self.assertEqual(mask.hex(), e["mask"]["id"])

    def test_haplotypes_are_the_vcf_genotypes(self):
        rows = self.data["rows"]
        for col, g in enumerate(("A", "B")):
            man = self.gs.manifest(g)
            self.assertEqual({(e["name"], e["hap"]) for e in man},
                             {("chr1", 1), ("chr1", 2), ("chrX", 1)} | ({("chrX", 2)} if g == "A" else set()))
            for e in man:
                got = self.gs.haplotype(g, e["name"], e["hap"])            # checks the recorded id
                want = naive_haplotype(self.data["refs"][e["name"]], rows, e["name"], col, e["hap"])
                self.assertEqual(render(got, 1), want, "%s %s/%d" % (g, e["name"], e["hap"]))

    def test_long_insertion_by_reference(self):
        e = next(x for x in self.gs.manifest("A") if x["name"] == "chr1" and x["hap"] == 1)
        recs = records(self.gs.get, e["delta_top"], e["delta_count"])
        refs = [r for r in recs if len(r) > 38 and r[-33] == 129]
        self.assertEqual(len(refs), 1)                          # the 4,500-base insertion
        sid = refs[0][-32:]
        self.assertIn(sid, self.gs.sequences)
        p, n, top = self.gs.sequences[sid]
        self.assertEqual(n, 4500)
        from gl1seq.genome.reader import sequence
        ins = sequence(self.gs.get, top, n)
        _, dl, _, got = decode_record(refs[0], "nuc", resolve=lambda x: ins if x == sid else None)
        self.assertEqual(got, ins)
        self.assertEqual(build(ins, 1).id, sid)

    def test_vcf_counts(self):
        st = self.pack.header["genomes"]
        meta = json.loads(st[0]["meta"])
        s = meta["vcf_stats"]["g.vcf"]
        self.assertEqual(s["skipped"]["filter"], 1)
        self.assertEqual(s["skipped"]["symbolic"], 2)          # one record, both haplotypes
        self.assertEqual(s["skipped"]["overlap"], 2)
        self.assertEqual(s["skipped"]["ref_mismatch"], 1)
        self.assertGreater(s["unphased_heterozygous"], 0)
        sb = json.loads(st[1]["meta"])["vcf_stats"]["g.vcf"]
        self.assertGreater(sb["haploid_genotypes"], 0)

    def test_one_delta_for_two_spellings(self):
        # a deletion of one T inside TTTT, written at its first and at its last position
        ref = "ACGGA" + "TTTT" + "CGATCGAAGGCT" * 5
        d = tempfile.mkdtemp(dir=self.tmp)
        with open(os.path.join(d, "r.fa"), "w") as f:
            f.write(">c\n%s\n" % ref)
        ids = []
        for pos, r in ((5, "AT"), (8, "TT")):
            with open(os.path.join(d, "v%d.vcf" % pos), "w") as f:
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nc\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t1|1\n" % (pos, r, r[0]))
            rep = prepare(os.path.join(d, "r.fa"), os.path.join(d, "o%d" % pos), "t",
                          [{"name": "S", "vcf": [os.path.join(d, "v%d.vcf" % pos)]}], overview=False, log=quiet)
            ids.append(rep["genomes"][0]["entries"][0]["delta"])
        self.assertEqual(ids[0], ids[1])
        codes = normalize(ref, "dna")[0]
        rd = VcfReader(os.path.join(d, "v8.vcf"), ["S"])
        (chrom, per), = list(rd.chromosomes(lambda c: codes))
        self.assertEqual(per["S"].haplotypes[1], [Edit(5, 1, b"")])      # left-aligned to the run's start

    def test_overview_layer(self):
        codes, runs = normalize(self.data["refs"]["chr1"], "dna")
        t = build(codes, 1)
        recs = overview_records(codes, t.cuts, runs)
        total = {"L": 0, "gc": 0, "n": 0, "m": 0}
        for r in recs:
            k = r[0]
            self.assertEqual(len(r), 1 + 8 * k)
            for i in range(k):
                o = 1 + 8 * i
                for j, key in enumerate(("L", "gc", "n", "m")):
                    total[key] += int.from_bytes(r[o + 2 * j:o + 2 * j + 2], "big")
        s = self.data["refs"]["chr1"].upper()
        self.assertEqual(total["L"], len(s))
        self.assertEqual(total["gc"], s.count("G") + s.count("C"))
        self.assertEqual(total["n"], s.count("N"))
        self.assertEqual(total["m"], sum(1 for ch in self.data["refs"]["chr1"] if ch.islower()))

    def test_pack(self):
        n = 0
        for oid, data, lvl, fam in self.pack.items():
            self.assertIsNotNone(self.pack.get(oid, verify=True))
            n += 1
        self.assertEqual(n, len(self.pack))
        self.assertEqual(n, self.report["objects"])
        h = self.pack.header
        self.assertEqual(h["format"], "gl1seq-genome-pack/1")
        a = h["assemblies"][0]
        self.assertEqual(a["id"][2:], rtree_id(1, a["count"], bytes.fromhex(a["top"][2:])).hex())

    def test_plan_matches_pack(self):
        seen, order = set(), []
        with open(os.path.join(self.out, "plan.jsonl")) as f:
            plan = [json.loads(x) for x in f]
        for line in plan:
            for i in line.get("ids", []):
                oid = bytes.fromhex(i[2:])
                self.assertNotIn(oid, seen)
                seen.add(oid)
                order.append((line["fn"], oid))
            self.assertLessEqual(line["calldata_bytes"], 900_000)
        self.assertEqual(seen, set(self.pack.index))
        # children before parents
        pos = {oid: k for k, (_, oid) in enumerate(order)}
        for fn, oid in order:
            if fn == "putNodes":
                b = self.pack.get(oid)
                for j in range(b[2]):
                    self.assertLess(pos[b[3 + 40 * j + 8:3 + 40 * j + 40]], pos[oid])
        self.assertEqual([x["fn"] for x in plan[-3:]], ["addAssembly", "addGenome", "addGenome"])

    def test_tampered_object_is_refused(self):
        oid = next(iter(self.pack.index))
        gs = Genomes(self.pack)
        orig = self.pack.get
        self.pack.get = lambda o, verify=True: (orig(o, verify=False)[:-1] + b"\x00") if o == oid else orig(o, verify=False)
        try:
            with self.assertRaises((ReadError, ValueError)):
                for g in gs.genomes:
                    for e in gs.manifest(g):
                        gs.haplotype(g, e["name"], e["hap"])
                for name in gs.members:
                    gs.reference(name)
        finally:
            self.pack.get = orig

    def test_same_state_twice(self):
        out2 = os.path.join(self.tmp, "again")
        rep = prepare(os.path.join(self.tmp, "ref.fa"), out2, "Synthetic", self.genomes, jobs=2, log=quiet)
        self.assertEqual(rep["state_digest"], self.report["state_digest"])
        p2 = Pack(os.path.join(out2, "genome.gsqpack"))
        try:
            self.assertEqual(p2.index.keys(), self.pack.index.keys())
        finally:
            p2.close()

    def test_mirror_framing(self):
        leaf = next(self.pack.get(o) for o, e in self.pack.index.items() if e[2] == 0 and e[3] == 1)
        self.assertTrue(OC.leaf_frame(leaf)[2])
        self.assertFalse(OC.leaf_frame(leaf[:-1])[2])
        page = next(self.pack.get(o) for o, e in self.pack.index.items() if e[2] == 0 and e[3] == 16)
        self.assertTrue(OC.page_frame(page)[1])
        self.assertFalse(OC.page_frame(page + b"\x00")[1])

    def test_abi_encoding_matches_eth_abi(self):
        try:
            import eth_abi
        except ImportError:
            self.skipTest("eth_abi not installed")
        items = [b"", b"\x01" * 33, bytes(range(70))]
        self.assertEqual(OC.encode_args(["bytes[]"], [items]), eth_abi.encode(["bytes[]"], [items]))
        args = ([1, 2, 3], [b"\x11" * 32, b"\x22" * 32, b"\x33" * 32])
        self.assertEqual(OC.encode_args(["uint8[]", "bytes32[]"], list(args)), eth_abi.encode(["uint8[]", "bytes32[]"], list(args)))
        t = (b"\x44" * 32, b"\x55" * 32, "name", '{"a":"é"}')
        self.assertEqual(OC.encode_args(["bytes32", "bytes32", "string", "string"], list(t)),
                         eth_abi.encode(["bytes32", "bytes32", "string", "string"], list(t)))


if __name__ == "__main__":
    unittest.main()
