"""5.8: genes compared across genomes from a genome pack and from the chain (gl1seq.genome.compare,
reader.region_edits, mirror). On the designed genes of tests/genome_genes_data.py carried by five
genomes in different combinations: reads of a region (the reference's leaves there, a delta's pages
there, found by interpolation search) equal the whole reads cut to the region; a comparison read by
region equals the analysis of the whole reference and whole deltas; every format is written. Then
the pack is deployed on a revm node (tests/genome_rpc.py), mirrored back (every object checked) into
a pack that holds exactly the prepared pack's objects and the registry's entries, compared from the
chain directly, checked against the chain, and updated after a sixth genome is pushed (only its
objects fetched). The chain part needs pyrevm."""
import io
import json
import os
import random
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from genome_genes_data import synthetic_genes                     # noqa: E402
from gl1seq.delta import Edit, build_delta, canonicalize          # noqa: E402
from gl1seq.genome import cohort as C                             # noqa: E402
from gl1seq.genome import compare as CMP                          # noqa: E402
from gl1seq.genome.pack import Pack                               # noqa: E402
from gl1seq.genome.prepare import prepare                         # noqa: E402
from gl1seq.genome.reader import Genomes, checked, region_edits   # noqa: E402

GENES = ["GMIS", "GSTOP", "GFS", "GDEL", "GDUP", "GSYN", "GSPL", "GNC", "GSTART", "GSTOPL", "GSEC", "MTGENE"]


def cohort_vcf(tmp: str, fx: dict, samples) -> str:
    """A VCF of the designed variants (rows: haplotype 1 of G; rows2: haplotype 2) carried by each
    sample as `samples` says: name -> (genotype of rows, genotype of rows2); rows and rows2 never on
    one haplotype."""
    names = list(samples)
    allrows = [(r, 0) for r in fx["rows"]] + [(r, 1) for r in fx["rows2"]]
    allrows.sort(key=lambda x: (x[0][0], x[0][1]))
    path = os.path.join(tmp, "cohort.vcf")
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for (c, p, r, a), which in allrows:
            gts = [samples[n][which] if c != "chrM" else samples[n][which].split("|")[0] for n in names]
            f.write("%s\t%d\t.\t%s\t%s\t50\tPASS\t.\tGT\t%s\n" % (c, p, r, a, "\t".join(gts)))
    return path


SAMPLES = {"S1": ("1|0", "0|1"), "S2": ("0|1", "1|0"), "S3": ("1|1", "0|0"), "S4": ("0|0", "1|0"), "S5": ("0|0", "0|0")}


def build(tmp, extra=False):
    fx = synthetic_genes(tmp)
    samples = dict(SAMPLES, **({"S6": ("1|0", "0|0")} if extra else {}))
    vcf = cohort_vcf(tmp, fx, samples)
    out = os.path.join(tmp, "out6" if extra else "out")
    prepare(os.path.join(tmp, "genes.fa"), out, "Genes", [{"name": n, "sample": n, "vcf": [vcf]} for n in samples],
            log=lambda *a: None, annotation=os.path.join(tmp, "genes.gtf"), hgnc=os.path.join(tmp, "hgnc.txt"),
            uniprot=os.path.join(tmp, "uniprot.fa"), annotation_meta={"release": "synthetic 1"}, max_tx_bytes=60_000)
    return fx, out


class RegionReads(unittest.TestCase):
    def test_region_edits_against_whole_reads(self):
        """A delta of 90,000 edits (SNVs, insertions, deletions up to 1.5 kb) in a 3-Mb sequence:
        400 windows from empty to 100 kb read by region equal the whole delta cut to them."""
        R = random.Random(5)
        n = 3_000_000
        edits, p = [], 0
        while p < n - 2000:
            p += R.randint(2, 60)
            k = R.random()
            if k < 0.8:
                edits.append(Edit(p, 1, bytes([R.choice([1, 2, 4, 8])])))
            elif k < 0.9:
                edits.append(Edit(p, 0, bytes(R.choice([1, 2, 4, 8]) for _ in range(R.randint(1, 30)))))
            elif k < 0.98:
                edits.append(Edit(p, R.randint(1, 20), b""))
            else:
                edits.append(Edit(p, R.randint(100, 1500), b""))
            p += edits[-1].dellen
        edits = canonicalize(edits)
        t = build_delta(edits, "nuc")
        get = checked(lambda oid: t.objects[oid])
        for _ in range(400):
            s = R.randint(0, n)
            e = s + R.choice([0, 1, 50, 2000, 100000])
            want = [x for x in edits if (x.dellen > 0 and x.pos < e and x.pos + x.dellen > s) or (x.dellen == 0 and s <= x.pos <= e)]
            self.assertEqual(region_edits(get, t.top, t.count, n, s, e), want)
        self.assertEqual(region_edits(get, t.top, t.count, n, 0, n), edits)


class Compare(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-compare-")
        cls.fx, cls.out = build(cls.tmp)
        cls.pack = Pack(os.path.join(cls.out, "genome.gsqpack"))
        cls.G = Genomes(cls.pack)

    @classmethod
    def tearDownClass(cls):
        cls.pack.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_windows_and_edits(self):
        G = self.G
        R = random.Random(3)
        for chrom in ("chrG", "chrM"):
            whole = G.reference(chrom)
            n = len(whole)
            for _ in range(30):
                a = R.randint(0, n)
                b = a + R.randint(0, 3000)
                self.assertEqual(G.window(chrom, a, b), whole[a:min(b, n)])
            for name, e in G.entries(chrom):
                full = G.edits(e)
                for _ in range(20):
                    a = R.randint(0, n)
                    b = a + R.randint(0, 2500)
                    want = [x for x in full if (x.dellen > 0 and x.pos < b and x.pos + x.dellen > a) or (x.dellen == 0 and a <= x.pos <= b)]
                    self.assertEqual(G.edits_in(e, a, b), want)

    def test_compare_equals_whole_analysis(self):
        G = self.G
        for sym in GENES:
            with self.subTest(sym):
                r = CMP.compare(G, sym)
                chrom, gene = G.find_gene(sym)
                t = CMP.pick_transcript(gene)
                haps = []
                ent = G.entries(chrom)
                for name, e in ent:
                    haps.append(C.Hap(name, e["hap"], G.edits(e), sum(1 for x, _ in ent if x == name)))
                up = CMP.uniprot_for(G, gene) if t.coding else None
                w = C.analyse(C.Ref(G.reference(chrom), 0, G.length(chrom)), gene, t, haps, chrom, uniprot=up["sequence"] if up else None)
                got = {k: v for k, v in r.items() if k in w}
                got["transcript"] = {k: v for k, v in r["transcript"].items() if k != "tag_names"}
                self.assertEqual(C.to_json(w), C.to_json(got))
                self.assertEqual(r["summary"]["genomes"], 0 if sym == "MTGENE" else 5)   # no genome has a chrM haplotype

    def test_designed_consequences(self):
        """S1 carries G's first haplotype, so its haplotype 1 has each gene's designed class."""
        for sym, cls in self.fx["expect"].items():
            r = CMP.compare(self.G, sym)
            h = next(x for x in r["haplotypes"] if x["genome"] == "S1" and x["hap"] == min(y["hap"] for y in r["haplotypes"] if y["genome"] == "S1"))
            self.assertEqual(h["class"], cls, sym)
        r = CMP.compare(self.G, "GMIS")
        s3 = [h for h in r["haplotypes"] if h["genome"] == "S3"]
        self.assertTrue(all(h["class"] == "missense" for h in s3))           # homozygous
        mis = [v for v in r["variants"] if v["terms"] == ["missense_variant"]]
        first = min(mis, key=lambda v: v["pos"])
        self.assertEqual((first["ac"], first["an"], first["hom"], first["het"]), (4, 10, 1, 2))
        self.assertEqual(r["proteins"][0]["count"], sum(1 for h in r["haplotypes"] if not h["variants"]) +
                         sum(1 for h in r["haplotypes"] if h["variants"] and h["allele"] == "P0"))
        stop = CMP.compare(self.G, "GSTOP")
        self.assertIn("uniprot", stop)
        self.assertFalse(stop["uniprot"]["equals_reference"])                # the entry that differs at one residue
        self.assertTrue(CMP.compare(self.G, "GMIS")["uniprot"]["equals_reference"])

    def test_formats(self):
        pk = os.path.join(self.out, "genome.gsqpack")
        for fmt in CMP.FORMATS:
            buf = io.StringIO()
            with redirect_stdout(buf):
                code = CMP.main(["--pack", pk, "--gene", "GDUP", "--format", fmt])
            self.assertEqual(code, 0, fmt)
            text = buf.getvalue()
            self.assertTrue(text.strip(), fmt)
            if fmt == "json":
                js = json.loads(text)
                self.assertEqual(len(js["alignment"]["rows"]), len([p for p in js["proteins"] if p["count"]]) + (0 if js["proteins"][0]["count"] else 1)
                                 + (1 if js.get("uniprot") and not js["uniprot"]["equals_reference"] else 0))
            if fmt == "vcf":
                self.assertTrue(text.startswith("##fileformat=VCFv4.3"))
        buf = io.StringIO()
        with redirect_stdout(buf):
            self.assertEqual(CMP.main(["--pack", pk, "--gene", "GNC", "--format", "summary"]), 0)
        self.assertIn("non-coding", buf.getvalue())
        with redirect_stdout(io.StringIO()):
            self.assertEqual(CMP.main(["--pack", pk, "--gene", "NOPE"]), 1)
        sub = CMP.compare(self.G, "GMIS", genomes=["S1", "S3"])
        self.assertEqual([g["name"] for g in sub["genomes"]], ["S1", "S3"])


    def test_agent_tools(self):
        """gsq_gene_compare and gsq_genome_info through the MCP server: bounded JSON, text formats, and
        a pack outside GSQ_ALLOW refused."""
        from unittest import mock
        from gl1seq.mcp import Server
        pk = os.path.join(self.out, "genome.gsqpack")
        with mock.patch.dict(os.environ, {"GSQ_ALLOW": self.tmp}):
            srv = Server(repo_path=os.path.join(self.tmp, ".gsq"), out=io.StringIO())

            def call(name, args):
                res = srv.handle({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": name, "arguments": args}})["result"]
                return res["isError"], res["structuredContent"]
            err, info = call("gsq_genome_info", {"pack": pk})
            self.assertFalse(err, info)
            self.assertEqual([g["name"] for g in info["genomes"]], ["S1", "S2", "S3", "S4", "S5"])
            self.assertEqual(info["genes"], 12)
            err, r = call("gsq_gene_compare", {"pack": pk, "gene": "GSTOP", "max_variants": 1})
            self.assertFalse(err, r)
            self.assertEqual(len(r["variants"]), 1)
            self.assertTrue(r["variants_truncated"])
            self.assertEqual(r["variants"][0]["impact"], "HIGH")
            self.assertIn("p.(", r["proteins"][1]["hgvs"])
            self.assertTrue(all(isinstance(c, str) for p in r["proteins"] for c in p["carriers"]))
            err, r = call("gsq_gene_compare", {"pack": pk, "gene": "GSTOP", "format": "clustal"})
            self.assertFalse(err, r)
            self.assertTrue(r["text"].startswith("CLUSTAL"))
            err, r = call("gsq_gene_compare", {"pack": "/etc/passwd", "gene": "GSTOP"})
            self.assertTrue(err)
            self.assertIn("outside the directories", r["message"])
            tools = srv.handle({"jsonrpc": "2.0", "id": 2, "method": "tools/list"})["result"]["tools"]
            self.assertIn("gsq_gene_compare", {x["name"] for x in tools})


try:
    import pyrevm  # noqa: F401
    HAVE_REVM = True
except ImportError:  # pragma: no cover
    HAVE_REVM = False


@unittest.skipUnless(HAVE_REVM, "the chain part needs pyrevm")
class Mirror(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import importlib.util
        from genome_rpc import Node, serve
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-mirror-")
        cls.fx, cls.out = build(cls.tmp)
        _, cls.out6 = build(cls.tmp, extra=True)
        spec = importlib.util.spec_from_file_location("gsq_genome_deploy_m", os.path.join(ROOT, "genome", "deploy.py"))
        cls.D = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.D)
        cls.me = "0x" + "10" + "00" * 18 + "01"
        cls.node = Node([cls.me])
        cls.srv, cls.url = serve(cls.node)
        code, out = cls.run_deploy(["deploy", "--rpc", cls.url, "--from", cls.me, "--yes"])
        addr = json.loads(out[out.index("{"):])
        cls.store, cls.registry = addr["store"], addr["registry"]
        code, out = cls.run_deploy(["push", "--rpc", cls.url, "--from", cls.me, "--yes", "--out", cls.out, "--store", cls.store, "--registry", cls.registry])
        assert code == 0, out

    @classmethod
    def run_deploy(cls, argv):
        buf = io.StringIO()
        with redirect_stdout(buf):
            code = cls.D.main(argv)
        return code, buf.getvalue()

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()
        cls.srv.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_mirror_check_compare_update(self):
        from gl1seq.genome import mirror as M
        from gl1seq.genome.chain_source import Chain
        chain = Chain(self.url, self.registry)
        mp = os.path.join(self.tmp, "mirror.gsqpack")
        logs = []
        rep = M.mirror(chain, mp, log=logs.append)
        prepared = Pack(os.path.join(self.out, "genome.gsqpack"))
        mine = Pack(mp)
        try:
            self.assertEqual(set(mine.index), set(prepared.index))            # exactly the prepared pack's objects
            for oid in prepared.index:
                self.assertEqual(mine.get(oid), prepared.get(oid))
                self.assertEqual(mine.index[oid][2:], prepared.index[oid][2:])  # level and family
            self.assertEqual(rep["objects"], len(prepared.index))
            self.assertEqual(rep["store_objects"], len(prepared.index))
            keys = ("id", "top", "count", "name", "meta", "status")
            for kind in ("assemblies", "genomes"):
                self.assertEqual([{k: e[k] for k in keys} for e in mine.header[kind]], [{k: e[k] for k in keys} for e in prepared.header[kind]])
            self.assertEqual(mine.header["assemblies"][0]["layers_top"], prepared.header["assemblies"][0]["layers_top"])
            self.assertEqual(sorted(map(tuple, mine.header["sequences"])), sorted(map(tuple, prepared.header["sequences"])))
            self.assertEqual(mine.header["chain"]["registry"], self.registry.lower())
            # the mirror reads as the prepared pack does: every haplotype rebuilt, every gene compared alike
            from gl1seq.genome.reader import main as reader_main
            with redirect_stdout(io.StringIO()):
                self.assertEqual(reader_main(["verify", mp]), 0)
            Gm, Gp = Genomes(mine), Genomes(prepared)
            for sym in ("GMIS", "GDEL", "GSEC", "MTGENE"):
                a, b = CMP.compare(Gm, sym), CMP.compare(Gp, sym)
                self.assertEqual(CMP.as_json(dict(a, read=None)), CMP.as_json(dict(b, read=None)))
            # straight from the chain, read by region
            Gc = CMP.open_source(rpc=self.url, registry=self.registry)
            for sym in ("GMIS", "GSTOPL"):
                a, b = CMP.compare(Gc, sym, workers=4), CMP.compare(Gp, sym)
                self.assertEqual(CMP.as_json(dict(a, read=None)), CMP.as_json(dict(b, read=None)))
            self.assertEqual(M.check(chain, mine, log=lambda s: None), 0)
        finally:
            prepared.close()
            mine.close()
        # a sixth genome pushed: the update fetches its objects only
        code, out = self.run_deploy(["push", "--rpc", self.url, "--from", self.me, "--yes", "--out", self.out6,
                                     "--store", self.store, "--registry", self.registry])
        self.assertEqual(code, 0, out)
        p6 = Pack(os.path.join(self.out6, "genome.gsqpack"))
        with Pack(mp) as old:
            before = set(old.index)
        chain = Chain(self.url, self.registry)
        rep2 = M.mirror(chain, mp, update=True, log=lambda s: None)
        mine = Pack(mp)
        try:
            new = set(p6.index) - before
            self.assertGreater(len(new), 0)
            self.assertEqual(rep2["fetched"], len(new))
            self.assertEqual(set(mine.index), before | set(p6.index))
            self.assertEqual(len(mine.header["genomes"]), 6)
            self.assertEqual(CMP.compare(Genomes(mine), "GMIS")["summary"]["genomes"], 6)
            with redirect_stdout(io.StringIO()):
                self.assertEqual(M.main(["--rpc", self.url, "--registry", self.registry, "--check", mp]), 0)
        finally:
            mine.close()
            p6.close()
        # a pack the chain does not hold is reported
        stale = Pack(os.path.join(self.out, "genome.gsqpack"))
        try:
            msgs = []
            self.assertEqual(M.check(chain, stale, log=msgs.append), 0)          # every object stored, entries equal
            self.assertTrue(any("entries the pack does not" in m for m in msgs))  # but the registry holds more
        finally:
            stale.close()


if __name__ == "__main__":
    unittest.main()
