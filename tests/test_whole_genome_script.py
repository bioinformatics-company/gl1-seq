"""5.11.19: genome/pilot_chr21.sh and genome/whole_genome.sh run end to end, stage by stage, as they
are run for real: on mock downloads (tests/whole_genome_mock.py, with curl and bcftools stand-ins
first on PATH) and a local chain that mines a block every 0.2 s (genome_rpc). The pilot first (fetch,
prepare, deploy, push, check), then the whole genome on top of it, to the pilot's contracts with the
pilot's key (fetch, prepare, push, check, supersede, atlas). Needs bash, pyrevm and eth-account;
a few minutes."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]

try:
    import pyrevm  # noqa: F401
    import eth_account
except ImportError:  # pragma: no cover
    raise unittest.SkipTest("the scripts' end-to-end test needs pyrevm and eth-account")
if shutil.which("bash") is None:  # pragma: no cover
    raise unittest.SkipTest("the scripts' end-to-end test needs bash")

import whole_genome_mock as M                                 # noqa: E402
from genome_rpc import Node, serve                            # noqa: E402
from gl1seq.genome.pack import Pack                           # noqa: E402

KEY = "0x" + "4c" * 32
CLEAR = ("PILOT", "STORE", "REGISTRY", "OFFLINE", "INFLIGHT", "MAXTX", "GWEI", "VCF_JOBS", "W")


class Scripts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-wg-scripts-")
        cls.mock = os.path.join(cls.tmp, "mock")
        M.tools(os.path.join(cls.tmp, "bin"))
        M.make(cls.mock)
        cls.key = os.path.join(cls.tmp, "owner.key")
        with open(cls.key, "w") as f:
            f.write(KEY + "\n")
        os.chmod(cls.key, 0o600)
        cls.me = eth_account.Account.from_key(KEY).address
        cls.node = Node([cls.me.lower()])
        cls.node.base_fee = 50 * 10 ** 9
        cls.node.start_blocks(0.2, gas_limit=1_000_000_000)
        cls.srv, cls.url = serve(cls.node)
        env = {k: v for k, v in os.environ.items() if k not in CLEAR}
        env.update(PATH=os.path.join(cls.tmp, "bin") + os.pathsep + os.environ.get("PATH", ""), GSQ_MOCK=cls.mock,
                   FROM=cls.me, KEY=cls.key, RPC=cls.url, SAMPLES=" ".join(M.SAMPLES12), JOBS="2", SPACE_OK="1")
        cls.env = env

    @classmethod
    def tearDownClass(cls):
        cls.node.stop_blocks()
        cls.srv.shutdown()
        cls.srv.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def sh(self, script, stage, w, yes=False, **extra):
        r = subprocess.run(["bash", os.path.join(ROOT, "genome", script)] + ([stage] if stage else []), cwd=ROOT,
                           env=dict(self.env, W=w, **extra), input="yes\n" if yes else "", capture_output=True, text=True,
                           timeout=1200)
        return r.returncode, r.stdout + r.stderr

    def ok(self, script, stage, w, yes=False, **extra):
        code, out = self.sh(script, stage, w, yes, **extra)
        self.assertEqual(code, 0, "%s %s:\n%s" % (script, stage, out[-4000:]))
        return out

    def test_pilot_then_whole_genome(self):
        pilot, whole = os.path.join(self.tmp, "pilot21"), os.path.join(self.tmp, "grch38")
        for stage in ("fetch", "prepare", "deploy", "push", "check"):
            self.ok("pilot_chr21.sh", stage, pilot, yes=stage in ("deploy", "push"))
        with open(os.path.join(pilot, "contracts.json")) as f:
            contracts = json.load(f)

        open(os.path.join(self.mock, "requests.log"), "w").close()
        out = self.ok("whole_genome.sh", "fetch", whole, PILOT=pilot)
        self.assertIn("from the pilot: hg38.analysisSet.fa.gz", out)
        self.assertIn("from the pilot: %s.vcf.gz" % (M.PANEL % "chr21"), out)
        self.assertIn("the files the pilot used are the same", out)
        self.assertIn("the panel's 23 files: about", out)
        with open(os.path.join(whole, "work", "vcf", "panel_files.txt")) as f:
            files = dict(line.split() for line in f)
        self.assertEqual(len(files), 23)
        self.assertEqual(files["chrX"], M.PANEL % "chrX" + ".v2.vcf.gz")          # the latest version
        with open(os.path.join(self.mock, "requests.log")) as f:
            asked = f.read()
        self.assertIn(M.PANEL % "chr22", asked)
        self.assertNotIn(M.PANEL % "chr21", asked)                                 # the pilot's copy
        self.assertNotIn("hg38.analysisSet.fa.gz", asked)

        out = self.ok("whole_genome.sh", "prepare", whole, PILOT=pilot)
        self.assertIn("chr21: the pilot's own subset", out)
        self.assertIn("27 sequences; left out: chrEBV", out)
        self.assertIn("the plan's contracts are the pilot's", out)
        self.assertIn("haplotypes checked and every reference sequence: all ok", out)
        self.assertIn("chr21 as the pilot wrote it", out)
        self.assertIn("6 sequence(s) carried once checked against the genotypes: as expected", out)
        self.assertIn("the reference, layers, genes and proteins; the assembly", out)
        with open(os.path.join(whole, "work", "genomes.json")) as f:
            gj = json.load(f)
        with open(os.path.join(whole, "work", "pilot.json")) as f:
            pj = json.load(f)
        men = [g["name"] for g in gj["genomes"] if g["meta"]["sex"] == "male"]
        self.assertEqual(sorted(men), sorted([t[0] for t in M.TRIOS if t[3] == "1"] + [t[1] for t in M.TRIOS]))
        self.assertTrue(all(g.get("haploid") == ["chrX"] for g in gj["genomes"] if g["name"] in men))
        self.assertEqual({g["meta"]["supersedes"] for g in gj["genomes"]}, {g["id"] for g in pj["genomes"]})
        with open(os.path.join(whole, "work", "assembly-meta.json")) as f:
            self.assertEqual(json.load(f)["supersedes"], pj["assembly"]["id"])

        # push refuses what prepare's checks found, before it sends anything
        work = os.path.join(whole, "work")
        self.assertTrue(os.path.exists(os.path.join(work, "prepared.ok")))
        for log, line, why in (("compare.log", "DIFF S01 chr21: (as a test)\n", "chr21 differing from the pilot's"),
                               ("sexcheck.log", "SUSPECT S02 chrX: (as a test)\n", "check of the men's chrX did not pass"),
                               ("prepared.ok", None, "prepare did not finish with every check passed")):
            with open(os.path.join(work, log)) as f:
                keep = f.read()
            if line is None:
                os.remove(os.path.join(work, log))
            else:
                with open(os.path.join(work, log), "a") as f:
                    f.write(line)
            code, out = self.sh("whole_genome.sh", "push", whole, yes=True, PILOT=pilot)
            with open(os.path.join(work, log), "w") as f:
                f.write(keep)
            self.assertEqual(code, 1, out)
            self.assertIn(why, out)
            self.assertFalse(os.path.exists(os.path.join(whole, "pack", "push.log")), "nothing sent")

        out = self.ok("whole_genome.sh", "push", whole, yes=True, PILOT=pilot)
        self.assertIn("entry by entry", out)
        sent = 0
        with open(os.path.join(whole, "pack", "push.log")) as f:
            for line in f:
                sent += json.loads(line).get("objects", 0)
        with Pack(os.path.join(whole, "pack", "genome.gsqpack")) as a, Pack(os.path.join(pilot, "pack", "genome.gsqpack")) as b:
            shared = len(set(a.index) & set(b.index))
            self.assertGreater(shared, 0)
            self.assertEqual(sent, len(a) - shared, "chr21's objects are not sent again")

        out = self.ok("whole_genome.sh", "check", whole, PILOT=pilot)
        self.assertIn("the chain holds the pack", out)
        out = self.ok("whole_genome.sh", "supersede", whole, yes=True, PILOT=pilot)
        self.assertIn("all in the registry, active", out)
        self.assertEqual(out.count("now superseded"), 13)
        out = self.ok("whole_genome.sh", "atlas", whole, PILOT=pilot)
        self.assertIn('PACK="$PWD/genome.gsqpack"', out)
        self.assertEqual(contracts["registry"].lower(), pj["registry"].lower())

        code, out = self.sh("whole_genome.sh", "", whole)
        self.assertEqual(code, 2)
        self.assertIn("# Settings:", out)
        self.assertIn("never printed", out)


if __name__ == "__main__":
    unittest.main()
