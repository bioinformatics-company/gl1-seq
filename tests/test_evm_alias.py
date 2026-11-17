"""EVM: trustless GA4GH refget aliases computed on chain (GsqAlias + Sha512) match the reference."""
import json
import os
import random
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from evmtools import ME, deploy, fund  # noqa: E402
from test_evm_store import ZERO_ADDR, deploy_with, upload  # noqa: E402
from gl1seq import alphabet as A  # noqa: E402
from gl1seq import interop as IO  # noqa: E402
from gl1seq import tree as T  # noqa: E402

R = random.Random(5)
GAS = {}
CONTRACTS = os.path.join(HERE, "..", "contracts")


class TestAliasEVM(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.codec = deploy(os.path.join(CONTRACTS, "GsqCodec.vy"))
        evm = cls.codec.evm
        cls.store = deploy_with(evm, "GsqStore.vy", ["address"], [cls.codec.addr])
        cls.sha = deploy(os.path.join(CONTRACTS, "Sha512.vy"), evm=evm)
        cls.alias = deploy_with(evm, "GsqAlias.vy", ["address", "address"], [cls.store.addr, cls.sha.addr])

    def register(self, text, prof):
        codes, _ = A.normalize(text, prof)
        t = T.build(codes, prof)
        upload(self.store, t)
        return self.store.call("register", prof, t.top), codes

    def run_alias(self, sid):
        self.alias.call("begin", sid)
        gas = self.alias.last_gas
        n = self.store.call("sequences", sid)[1]
        while n - self.alias.call("jobs", sid, ME)[1] >= 128:
            self.alias.call("step", sid, 4)
            gas += self.alias.last_gas
        d = self.alias.call("finish", sid)
        gas += self.alias.last_gas
        return d, gas

    def test_dna_rna_protein_match_python(self):
        cases = [("".join(R.choice("ACGTACGTACGTRYN") for _ in range(70001)), A.DNA),
                 ("".join(R.choice("ACGU") for _ in range(3000)), A.RNA),
                 ("".join(R.choice(A.AA_LETTERS[1:27]) for _ in range(1234)), A.PROTEIN),
                 ("ACGT", A.DNA), ("ACGTACGTAC" * 13, A.DNA)]
        for text, prof in cases:
            sid, codes = self.register(text, prof)
            d, gas = self.run_alias(sid)
            want = IO.refget_id(codes, prof)
            self.assertEqual("SQ." + self.alias.call("refget_id", sid)[3:], want)
            self.assertEqual(self.alias.call("by_refget", d), sid)
            if len(codes) == 70001:
                GAS["alias_dna_70kb_total"] = gas
                GAS["alias_gas_per_base"] = round(gas / len(codes), 1)
        self.assertEqual(self.alias.call("refget_id", self.register("ACGT", A.DNA)[0]),
                         "SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")

    def test_gap_has_no_refget(self):
        sid, _ = self.register("ACGT-ACGT" * 40, A.DNA)
        self.alias.call("begin", sid)
        with self.assertRaises(RuntimeError):
            self.alias.call("step", sid, 1)

    def test_jobs_cannot_be_forged_or_reset(self):
        """Review regression: finish() without begin() used to write the empty-string digest, and
        anyone could reset another caller's job."""
        other = "0x" + "77" * 20
        fund(self.alias.evm, other)
        sid, codes = self.register("".join(R.choice("ACGT") for _ in range(5000)), A.DNA)
        with self.assertRaises(RuntimeError):
            self.alias.call("finish", sid)                         # never begun
        with self.assertRaises(RuntimeError):
            self.alias.call("finish", sid, sender=other)
        self.alias.call("begin", sid)
        self.alias.call("step", sid, 1)
        done = self.alias.call("jobs", sid, ME)[1]
        self.alias.call("begin", sid, sender=other)                # another caller's own job
        self.assertEqual(self.alias.call("jobs", sid, ME)[1], done)
        with self.assertRaises(RuntimeError):
            self.alias.call("finish", sid, sender=other)           # its job has not hashed everything
        while 5000 - self.alias.call("jobs", sid, ME)[1] >= 128:
            self.alias.call("step", sid, 4)
        d = self.alias.call("finish", sid)
        self.assertEqual("SQ." + self.alias.call("refget_id", sid)[3:], IO.refget_id(codes, A.DNA))
        self.assertEqual(self.alias.call("by_refget", d), sid)

    @classmethod
    def tearDownClass(cls):
        print("\nGAS", json.dumps(GAS, indent=1))


if __name__ == "__main__":
    unittest.main(verbosity=1)
