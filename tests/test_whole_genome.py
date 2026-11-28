"""5.11.19: the whole genome on top of a one-sequence pilot, end to end, on a revm node (genome_rpc).

A synthetic assembly (chr1, chr2, chr21, chrX with two pseudoautosomal regions, chrY, chrM, an
unplaced scaffold and chrEBV) and four genomes, two of them male, in one VCF file a sequence as the
1000 Genomes panel ships them; one male's chrX written as diploid genotypes, heterozygous ones among
them, the other's as haploid ones. First the pilot (chr21 only, the plan by kind as the pilot was
written), then the whole genome (chrEBV left out, the males' chrX carried once, the plan entry by
entry, large calls), pushed to the same contracts with transactions in flight on a node that mines
blocks, refuses transactions ahead of the nonce it has seen and raises its base fee for a while.
Checked: the one-copy rule, the plan's order and the state it ends in (the same as by kind), chr21
written once and reused, the chain against both packs, the pilot read back and compared, the new
entries in the registry, and the pilot's entries marked superseded; and a push whose account runs out
of funds stopping cleanly and going on once funded. Needs pyrevm and eth-account.
"""
import io
import json
import os
import random
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

try:
    import pyrevm  # noqa: F401
    import eth_account  # noqa: F401
except ImportError:  # pragma: no cover
    raise unittest.SkipTest("the whole-genome test needs pyrevm and eth-account")

import importlib.util                                         # noqa: E402

from genome_rpc import Node, serve                           # noqa: E402
from gl1seq.genome import onchain as OC                      # noqa: E402
from gl1seq.genome.pack import Pack                          # noqa: E402
from gl1seq.genome.prepare import prepare                    # noqa: E402
from gl1seq.genome.reader import Genomes                     # noqa: E402
from gl1seq.genome.vcf import VcfReader                      # noqa: E402


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


D = module("gsq_genome_deploy_wg", os.path.join(ROOT, "genome", "deploy.py"))
WG = module("gsq_whole_genome", os.path.join(ROOT, "genome", "whole_genome.py"))
KEY = "0x" + "4c" * 32
ME = eth_account.Account.from_key(KEY).address.lower()
PAR = {"chrX": [[1000, 9000], [70000, 76000]]}
SEXES = {"F1": "female", "M1": "male", "M2": "male", "F2": "female"}


def run(mod, argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = mod.main(argv)
    return code, buf.getvalue()


def make(d: str, seed: int = 7) -> dict:
    """ref.fa and one VCF a sequence (chr1, chr2, chr21, chrX) for F1, M1, M2, F2."""
    R = random.Random(seed)

    def seq(n):
        s = "".join(R.choice("ACGT") for _ in range(n))
        if n > 20000:
            s = s[:5000] + "N" * 300 + s[5300:]
            s = s[:12000] + s[12000:15000].lower() + s[15000:]
        return s
    refs = {"chr1": seq(90_000), "chr2": seq(60_000), "chr21": seq(70_000), "chrX": seq(80_000), "chrY": seq(20_000),
            "chrM": seq(3_000), "chrUn_KI270302v1": seq(2_000), "chrEBV": seq(5_000)}
    with open(os.path.join(d, "ref.fa"), "w") as f:
        for k, v in refs.items():
            f.write(">%s\n" % k)
            for i in range(0, len(v), 60):
                f.write(v[i:i + 60] + "\n")
    expect = {"M1": {"par": 0, "haploid": 0, "applied": 0}}
    for ch in ("chr1", "chr2", "chr21", "chrX"):
        ref = refs[ch]
        rows = []
        for p in sorted(R.sample(range(100, len(ref) - 100), 80)):
            r = ref[p - 1].upper()
            if r == "N":
                continue
            kind = R.random()
            if kind < 0.8:
                alt = R.choice([x for x in "ACGT" if x != r])
                rr = r
            elif kind < 0.9:
                rr, alt = r, r + "".join(R.choice("ACGT") for _ in range(R.randint(1, 6)))
            else:
                n = R.randint(1, 5)
                rr, alt = ref[p - 1:p - 1 + n + 1].upper(), r
                if "N" in rr:
                    continue
            gts = []
            for smp in ("F1", "M1", "M2", "F2"):
                if ch == "chrX" and smp == "M1":     # diploid genotypes for a male, heterozygous ones among them
                    gt = R.choice(["0|0", "1|1", "0|1", "1|0"])
                    inside = any(a <= p - 1 < b for a, b in PAR["chrX"])
                    if gt in ("0|1", "1|0"):
                        expect["M1"]["par" if inside else "haploid"] += 1
                    elif gt == "1|1":
                        expect["M1"]["applied"] += 1
                elif ch == "chrX" and smp == "M2":   # haploid genotypes outside the PARs, diploid inside
                    inside = any(a <= p - 1 < b for a, b in PAR["chrX"])
                    gt = R.choice(["0|0", "1|1"]) if inside else R.choice(["0", "1"])
                else:
                    gt = R.choice(["0|0", "0|1", "1|0", "1|1"])
                gts.append(gt)
            rows.append((ch, p, rr, alt, gts))
        rows.sort(key=lambda x: x[1])
        # the 1000 Genomes panel keeps overlapping records; the reader skips what overlaps, as bcftools
        with open(os.path.join(d, "%s.vcf" % ch), "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF1\tM1\tM2\tF2\n")
            for c, p, rr, alt, gts in rows:
                f.write("%s\t%d\t.\t%s\t%s\t50\tPASS\t.\tGT\t%s\n" % (c, p, rr, alt, "\t".join(gts)))
    return {"refs": refs, "expect": expect}


def genomes(d: str, seqs, whole: bool) -> list:
    out = []
    for s in ("F1", "M1", "M2", "F2"):
        g = {"name": s, "sample": s, "vcf": [os.path.join(d, "%s.vcf" % c) for c in seqs],
             "meta": {"dataset": "synthetic", "sex": SEXES[s]}}
        if whole and SEXES[s] == "male":
            g["haploid"] = ["chrX"]
        out.append(g)
    return out


def pack_len(path):
    """The number of objects in a pack, which is closed again."""
    p = Pack(path)
    try:
        return len(p)
    finally:
        p.close()


class WholeGenome(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-whole-genome-")
        cls.data = make(cls.tmp)
        ref = os.path.join(cls.tmp, "ref.fa")
        quiet = lambda *a: None
        cls.pilot = os.path.join(cls.tmp, "pilot")
        prepare(ref, cls.pilot, "Synthetic chr21 (pilot)", genomes(cls.tmp, ["chr21"], False), chromosomes=["chr21"],
                log=quiet, deployer=bytes.fromhex(ME[2:]))
        cls.whole = os.path.join(cls.tmp, "whole")
        whole_genomes = genomes(cls.tmp, ["chr1", "chr2", "chr21", "chrX"], True)
        prepare(ref, cls.whole, "Synthetic", whole_genomes, exclude=["chrEBV"], par=PAR, plan_by_entry=True,
                max_call_objects=4096, max_tx_bytes=60_000, max_tx_gas=300_000_000, log=quiet, deployer=bytes.fromhex(ME[2:]))
        cls.bykind = os.path.join(cls.tmp, "bykind")    # the same, the plan by kind
        prepare(ref, cls.bykind, "Synthetic", whole_genomes, exclude=["chrEBV"], par=PAR,
                max_tx_bytes=60_000, max_tx_gas=300_000_000, log=quiet, deployer=bytes.fromhex(ME[2:]))
        cls.keyfile = os.path.join(cls.tmp, "owner.key")
        with open(cls.keyfile, "w") as f:
            f.write(KEY + "\n")
        cls.node = Node([ME])
        cls.srv, cls.url = serve(cls.node)

    @classmethod
    def tearDownClass(cls):
        cls.node.stop_blocks()
        cls.srv.shutdown()
        cls.srv.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def plan(self, out):
        with open(os.path.join(out, "plan.jsonl")) as f:
            return [json.loads(x) for x in f]

    # ------------------------------------------------------------------------- offline
    def test_1_one_copy_rule(self):
        refs = self.data["refs"]
        codes = {}
        from gl1seq.alphabet import normalize
        for c in ("chrX",):
            codes[c] = normalize(refs[c], "dna")[0]
        rd = VcfReader(os.path.join(self.tmp, "chrX.vcf"), ["F1", "M1", "M2"], haploid={"M1": ["chrX"], "M2": ["chrX"]}, par=PAR)
        (chrom, per), = list(rd.chromosomes(lambda c: codes.get(c)))
        self.assertEqual(sorted(per["F1"].haplotypes), [1, 2])
        self.assertEqual(sorted(per["M1"].haplotypes), [1])                 # one X, whatever the file writes
        self.assertEqual(sorted(per["M2"].haplotypes), [1])
        st = rd.stats["M1"].to_json()
        exp = self.data["expect"]["M1"]
        self.assertEqual(st["skipped"]["heterozygous_par"], exp["par"])
        self.assertEqual(st["skipped"]["heterozygous_haploid"], exp["haploid"])
        self.assertGreater(exp["par"] + exp["haploid"], 0)
        self.assertEqual(st["haploid_sequences"], ["chrX"])
        self.assertLessEqual(len(per["M1"].haplotypes[1]), exp["applied"])  # less what overlaps
        self.assertNotIn("heterozygous_par", rd.stats["F1"].to_json()["skipped"])

    def test_2_whole_pack(self):
        with Pack(os.path.join(self.whole, "genome.gsqpack")) as pk:
            gs = Genomes(pk)
            self.assertEqual(list(gs.members), ["chr1", "chr2", "chr21", "chrX", "chrY", "chrM", "chrUn_KI270302v1"])
            meta = json.loads(gs.assembly["meta"])
            self.assertEqual(meta["sequences"], 7)
            for name in ("F1", "M1", "M2", "F2"):
                m = gs.manifest(name)
                byseq = {}
                for e in m:
                    byseq.setdefault(e["name"], []).append(e["hap"])
                self.assertEqual(sorted(byseq), ["chr1", "chr2", "chr21", "chrX"])   # chrY, chrM: no genotypes, no haplotypes
                self.assertEqual(byseq["chrX"], [1] if SEXES[name] == "male" else [1, 2])
                for e in m:
                    gs.haplotype(name, e["name"], e["hap"])                         # rebuilt to its recorded id
            gm = json.loads(gs.genomes["M1"]["meta"])
            self.assertIn("one haplotype of chrX", gm["haplotypes"])
        code, out = run(module("gsq_reader_main", os.path.join(ROOT, "genome", "verify.py")),
                        ["verify", os.path.join(self.whole, "genome.gsqpack"), "--jobs", "2", "--reference"])
        self.assertEqual(code, 0, out)
        self.assertIn("all ok", out)
        self.assertIn("ok   reference chrUn_KI270302v1", out)

    def test_2b_sexcheck(self):
        """A man's chrX against his genotypes: M2's are one copy; M1's file writes two, heterozygous ones
        among them as a woman's has, which the check reports."""
        gj = os.path.join(self.tmp, "genomes-sex.json")
        with open(gj, "w") as f:
            json.dump({"genomes": [{"name": n, "haploid": ["chrX"] if SEXES[n] == "male" else []} for n in SEXES]}, f)
        code, out = run(WG, ["sexcheck", "--out", self.whole, "--genomes", gj])
        self.assertEqual(code, 2, out)
        self.assertIn("SUSPECT M1 chrX", out)
        self.assertIn("ok   M2 chrX: one copy", out)
        self.assertNotIn(" F1 ", out)
        exp = self.data["expect"]["M1"]
        self.assertIn("%d heterozygous outside the pseudoautosomal regions" % exp["haploid"], out)
        with open(gj, "w") as f:
            json.dump({"genomes": [{"name": "M2", "haploid": ["chrX"]}]}, f)
        code, out = run(WG, ["sexcheck", "--out", self.whole, "--genomes", gj])
        self.assertEqual(code, 0, out)
        self.assertIn("1 sequence(s) carried once checked against the genotypes: as expected", out)

    def test_3_plan_by_entry(self):
        plan = self.plan(self.whole)
        regs = [i for i, c in enumerate(plan) if c["fn"] in ("addAssembly", "addGenome")]
        self.assertEqual([plan[i]["fn"] for i in regs], ["addAssembly"] + ["addGenome"] * 4)
        self.assertEqual([plan[i]["args"][2] for i in regs[1:]], ["F1", "M1", "M2", "F2"])
        # the reference's objects (and nothing else) before the assembly: a pack without genomes has them all
        ref_only = os.path.join(self.tmp, "refonly")
        prepare(os.path.join(self.tmp, "ref.fa"), ref_only, "Synthetic", [], exclude=["chrEBV"], log=lambda *a: None,
                deployer=bytes.fromhex(ME[2:]))
        with Pack(os.path.join(ref_only, "genome.gsqpack")) as pk:
            want = set("0x" + k.hex() for k in pk.index)
        got = set(i for c in plan[:regs[0]] for i in c.get("ids", []))
        self.assertEqual(got, want)
        # large calls: more than 256 objects where they fit, calldata within the limit
        self.assertTrue(all(c["calldata_bytes"] <= 60_000 for c in plan if "ids" in c))
        small = [bytes([0, 0, 1]) + bytes(60)] * 2000          # 159 bytes of call data each, 75,366 gas
        self.assertEqual([c.objects for c in OC._object_calls("putPages", small, 380_000, 300_000_000, 4096)], [2000])
        self.assertEqual(len(OC._object_calls("putPages", small, 380_000, 300_000_000, 256)), 8)
        self.assertEqual(len(OC._object_calls("putPages", small * 2, 380_000, 300_000_000, 4096)), 2)  # 636 kB
        # the same objects, entries and state as the plan by kind
        a = json.loads(Path(self.whole, "state.json").read_text())
        b = json.loads(Path(self.bykind, "state.json").read_text())
        self.assertEqual(a["state_digest"], b["state_digest"])
        self.assertEqual((a["objects"], a["assemblies"], a["genomes"]), (b["objects"], b["assemblies"], b["genomes"]))

    # ------------------------------------------------------------------------- on chain
    def test_4_pilot_then_whole(self):
        D.POLL = 0.05
        D.Sender.base_poll = 0.1
        code, out = run(D, ["deploy", "--rpc", self.url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50"])
        self.assertEqual(code, 0, out)
        addr = json.loads(out[out.index("{"):])
        self.assertEqual(addr["store"].lower(), json.loads(Path(self.whole, "state.json").read_text())["store"])
        store, registry = addr["store"], addr["registry"]
        self.node.base_fee = 50 * 10 ** 9
        code, out = run(D, ["push", "--rpc", self.url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50",
                            "--out", self.pilot, "--store", store, "--registry", registry])
        self.assertEqual(code, 0, out)
        pilot_objects = pack_len(os.path.join(self.pilot, "genome.gsqpack"))

        # the pilot read back from the chain, as whole_genome.sh does before preparing
        pj = os.path.join(self.tmp, "pilot.json")
        code, out = run(WG, ["pilot", "--rpc", self.url, "--registry", registry, "--out", pj, "--assembly", "Synthetic chr21 (pilot)"])
        self.assertEqual(code, 0, out)
        code, out = run(WG, ["compare", "--pack", os.path.join(self.whole, "genome.gsqpack"), "--pilot", pj])
        self.assertEqual(code, 0, out)
        self.assertIn("ok   chr21 reference", out)
        self.assertEqual(out.count("the same deltas and haplotype ids"), 4)

        # the whole genome: blocks, transactions in flight, a node behind on nonces, a base fee that rises
        self.node.start_blocks(0.15, gas_limit=1_000_000_000)
        self.node.lag_rejects = 2
        b0 = self.node.block
        self.node.base_fees = [(b0 + 3, 80 * 10 ** 9), (b0 + 12, 50 * 10 ** 9)]
        code, out = run(D, ["push", "--rpc", self.url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50",
                            "--out", self.whole, "--store", store, "--registry", registry, "--max-tx-bytes", "60000",
                            "--inflight-gas", "400000000", "--base-fee-wait", "5"])
        self.assertEqual(code, 0, out)
        self.assertIn("has not yet seen this account's transactions in flight", out)
        self.assertIn("waiting for it to come down", out)
        self.assertGreater(max(len(h) for _, h, _ in self.node.blocks), 1, "several transactions a block")
        self.assertEqual(self.node.lag_rejects, 0)
        sent = 0
        with open(os.path.join(self.whole, "push.log")) as f:
            for line in f:
                sent += json.loads(line).get("objects", 0)
        whole = Pack(os.path.join(self.whole, "genome.gsqpack"))
        pilot = Pack(os.path.join(self.pilot, "genome.gsqpack"))
        shared = len(set(whole.index) & set(pilot.index))
        self.assertGreater(shared, 0)
        self.assertEqual(sent, len(whole) - shared, "the pilot's objects are not sent again")
        whole.close()
        pilot.close()

        for folder in (self.pilot, self.whole):
            code, out = run(D, ["verify", "--rpc", self.url, "--out", folder, "--store", store, "--registry", registry, "--codes", "all"])
            self.assertEqual(code, 0, out)
        code, out = run(WG, ["entries", "--rpc", self.url, "--registry", registry, "--pack", os.path.join(self.whole, "genome.gsqpack")])
        self.assertEqual(code, 0, out)
        self.assertIn("5 entries of the pack: all in the registry, active", out)

        # the pilot's entries superseded; the whole genome's stay active
        p = json.loads(Path(pj).read_text())
        ids = ",".join([p["assembly"]["id"]] + [g["id"] for g in p["genomes"]])
        code, out = run(D, ["status", "--rpc", self.url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50",
                            "--registry", registry, "--status", "superseded", "--ids", ids])
        self.assertEqual(code, 0, out)
        self.assertEqual(out.count("now superseded"), 5)
        code, out = run(D, ["status", "--rpc", self.url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50",
                            "--registry", registry, "--status", "superseded", "--ids", ids])
        self.assertIn("every entry is superseded already", out)
        code, out = run(WG, ["entries", "--rpc", self.url, "--registry", registry, "--pack", os.path.join(self.whole, "genome.gsqpack")])
        self.assertEqual(code, 0, out)
        code, out = run(D, ["verify", "--rpc", self.url, "--out", self.pilot, "--store", store, "--registry", registry])
        self.assertEqual(code, 1)                      # the pilot's entries: now superseded, as the check reports
        self.assertIn("status is 2 on chain, 0 in the pack", out)
        self.assertEqual(pilot_objects, pack_len(os.path.join(self.pilot, "genome.gsqpack")))

    def test_5_funds_run_out(self):
        """The balance runs out in the middle of the genomes: the push waits for what is in flight, stops with a
        message, and what it wrote is in the registry; once the account is funded the same command goes on,
        and nothing is sent twice."""
        D.POLL = 0.05
        node = Node([ME])
        srv, url = serve(node)
        folder = os.path.join(self.tmp, "whole-funds")
        shutil.copytree(self.whole, folder, ignore=shutil.ignore_patterns("push.*"))
        try:
            code, out = run(D, ["deploy", "--rpc", url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50"])
            self.assertEqual(code, 0, out)
            addr = json.loads(out[out.index("{"):])
            node.base_fee = 50 * 10 ** 9
            node.start_blocks(0.1, gas_limit=1_000_000_000)
            plan = self.plan(folder)
            first = next(i for i, c in enumerate(plan) if c["fn"] == "addGenome")
            fee = lambda c: (min(int(c["gas"] * 1.2) + 50_000, 1_000_000_000)) * 50 * 10 ** 9
            # the reference and the first genome, and half the next call; the fees taken in full (no refunds) so
            # that the push stops at that call however many transactions are in flight
            node.refunds = False
            node.funds[ME] = sum(fee(c) for c in plan[:first + 1]) + fee(plan[first + 1]) // 2
            argv = ["push", "--rpc", url, "--from", ME, "--key-file", self.keyfile, "--yes", "--gas-price-gwei", "50",
                    "--out", folder, "--store", addr["store"], "--registry", addr["registry"], "--max-tx-bytes", "60000",
                    "--inflight-gas", "400000000"]
            buf = io.StringIO()
            with redirect_stdout(buf), self.assertRaises(SystemExit) as cm:
                D.main(argv)
            self.assertIn("does not cover the next transaction", str(cm.exception))
            self.assertIn("less than the plan", buf.getvalue())
            code, out = run(WG, ["entries", "--rpc", url, "--registry", addr["registry"], "--pack", os.path.join(folder, "genome.gsqpack")])
            self.assertEqual(code, 1, out)
            self.assertIn("ok      assembly Synthetic", out)
            self.assertIn("ok      genome F1", out)
            self.assertIn("MISSING genome M1", out)
            self.assertIn("MISSING genome F2", out)
            self.assertFalse(node.mempool)
            node.funds.clear()
            code, out = run(D, argv)
            self.assertEqual(code, 0, out)
            code, out = run(D, ["verify", "--rpc", url, "--out", folder, "--store", addr["store"], "--registry", addr["registry"],
                                "--codes", "all"])
            self.assertEqual(code, 0, out)
            sent = 0
            with open(os.path.join(folder, "push.log")) as f:
                for line in f:
                    sent += json.loads(line).get("objects", 0)
            with Pack(os.path.join(folder, "genome.gsqpack")) as pk:
                self.assertEqual(sent, len(pk), "every object sent once")
        finally:
            node.stop_blocks()
            srv.shutdown()
            srv.server_close()


if __name__ == "__main__":
    unittest.main()
