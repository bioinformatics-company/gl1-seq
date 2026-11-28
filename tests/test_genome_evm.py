"""genome/contracts against their Python mirror (gl1seq.genome.onchain), in revm.

The preparer's plan, run on the compiled GenomeStore and GenomeRegistry, writes exactly the state
the mirror predicts: every object's word in the slot Solidity gives `obj[id]`, every data contract
at its CREATE2 address with the SPEC §12 code, the counters, the registry's entries, and the same
events in the same order; every call costs at most the plan's estimate and at least 80% of it.
Calls the contracts refuse are refused by the mirror with the same error. Compiles with solc 0.8.28
(GSQ_SOLC, or `solc` on PATH) when it is at hand, and otherwise runs the bytecode deploy.py deploys
(contracts/build/GenomeContracts.json) after checking that it was compiled from these sources.
Needs pyrevm with eth_abi; skipped without them.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

try:
    import eth_abi
    from pyrevm import EVM, AccountInfo
except ImportError:  # pragma: no cover
    raise unittest.SkipTest("the genome EVM tests need pyrevm and eth_abi")

from gl1seq.genome import onchain as OC                     # noqa: E402
from gl1seq.genome.pack import Pack                         # noqa: E402
from gl1seq.genome.prepare import prepare                   # noqa: E402
from gl1seq.hashing import K                                # noqa: E402
from genome_data import synthetic                           # noqa: E402

SOLC = os.environ.get("GSQ_SOLC") or shutil.which("solc")

DEPLOYER = bytes.fromhex("1000000000000000000000000000000000000001")
OTHER = bytes.fromhex("2000000000000000000000000000000000000002")
CONTRACTS = os.path.join(ROOT, "genome", "contracts")
STORE_ABI_TYPES = {"info": ["address", "uint64", "uint8", "uint8"]}
ASSEMBLY_T = "(bytes32,bytes32,uint64,bytes32,uint64,address,uint64,uint8,string,string)"
GENOME_T = "(bytes32,bytes32,bytes32,uint64,address,uint64,uint8,string,string)"


def hexa(b: bytes) -> str:
    return "0x" + b.hex()


def shipped_contracts() -> dict:
    """The bytecode deploy.py deploys (contracts/build/GenomeContracts.json), if it was made from these sources."""
    import hashlib
    with open(os.path.join(CONTRACTS, "build", "GenomeContracts.json")) as f:
        art = json.load(f)
    out = {}
    for name, x in art["contracts"].items():
        with open(os.path.join(CONTRACTS, x["source"]), "rb") as f:
            if hashlib.sha256(f.read()).hexdigest() != x["source_sha256"]:
                raise unittest.SkipTest("%s changed since build/GenomeContracts.json was compiled; set GSQ_SOLC" % x["source"])
        out["%s:%s" % (x["source"], name)] = {"bin": x["bytecode"][2:], "abi": x["abi"]}
    return out


def compile_contracts() -> dict:
    if not SOLC:          # without solc: the shipped bytecode, whose sources are these (test_genome_deploy checks the rest)
        return shipped_contracts()
    out = subprocess.run([SOLC, "--evm-version", "cancun", "--optimize", "--optimize-runs", "200", "--combined-json",
                          "abi,bin", "GenomeStore.sol", "GenomeRegistry.sol"], cwd=CONTRACTS, capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(out.stderr)
    v = subprocess.run([SOLC, "--version"], capture_output=True, text=True).stdout
    if "0.8.28" not in v:
        raise unittest.SkipTest("solc 0.8.28 expected, found %s" % v.strip().splitlines()[-1])
    return json.loads(out.stdout)["contracts"]


class GenomeContracts(unittest.TestCase):
    @classmethod
    def dataset(cls):
        """(reference, genomes, other arguments of prepare) of this run's plan."""
        synthetic(cls.tmp)
        genomes = [{"name": "A", "sample": "A", "vcf": [os.path.join(cls.tmp, "g.vcf")], "meta": {"population": "SYN"}},
                   {"name": "B", "sample": "B", "vcf": [os.path.join(cls.tmp, "g.vcf")], "meta": {"population": "SYN"}}]
        return os.path.join(cls.tmp, "ref.fa"), genomes, {}

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="gsq-genome-evm-")
        ref, genomes, extra = cls.dataset()
        cls.out = os.path.join(cls.tmp, "out")
        cls.report = prepare(ref, cls.out, "Synthetic", genomes, deployer=DEPLOYER,
                             with_calldata=True, log=lambda *a: None, **extra)
        with open(os.path.join(cls.out, "plan.jsonl")) as f:
            cls.plan = [json.loads(x) for x in f]
        with open(os.path.join(cls.out, "state.json")) as f:
            cls.state = json.load(f)
        cls.pack = Pack(os.path.join(cls.out, "genome.gsqpack"))
        cls.c = compile_contracts()
        cls.evm = EVM(gas_limit=4_000_000_000)
        for a in (DEPLOYER, OTHER):
            cls.evm.insert_account_info(hexa(a), AccountInfo(balance=10 ** 30))
        cls.store = cls.evm.deploy(hexa(DEPLOYER), bytes.fromhex(cls.c["GenomeStore.sol:GenomeStore"]["bin"]), gas=2_000_000_000)
        reg_init = bytes.fromhex(cls.c["GenomeRegistry.sol:GenomeRegistry"]["bin"]) + eth_abi.encode(["address"], [cls.store])
        cls.registry = cls.evm.deploy(hexa(DEPLOYER), reg_init, gas=2_000_000_000)
        # the mirror, run from the same plan lines
        cls.mirror = OC.LocalChain(DEPLOYER)
        cls.gas, cls.logs = [], []
        for line in cls.plan:
            to = cls.store if line["to"] == "store" else cls.registry
            data = bytes.fromhex(line["calldata"][2:])
            assert K(data).hex() == line["calldata_keccak"][2:]
            cls.evm.message_call(hexa(DEPLOYER), to, calldata=data, gas=3_000_000_000)
            r = cls.evm.result
            if not r.is_success:
                raise AssertionError("%s reverted: %s" % (line["fn"], r.reason))
            cls.gas.append((line["fn"], line["gas"], r.gas_used))
            cls.logs += list(r.logs)
            cls.mirror.apply(cls._call(line))

    @classmethod
    def tearDownClass(cls):
        cls.pack.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    @classmethod
    def _call(cls, line) -> OC.Call:
        if "ids" in line:
            items = [cls.pack.get(bytes.fromhex(i[2:])) for i in line["ids"]]
            return OC.Call("store", line["fn"], (items,), b"", 0)
        args = line["args"]
        if line["fn"] == "registerSequences":
            return OC.Call("registry", line["fn"], (args[0], [bytes.fromhex(t[2:]) for t in args[1]]), b"", 0)
        conv = tuple(bytes.fromhex(a[2:]) if isinstance(a, str) and a.startswith("0x") and len(a) == 66 else a for a in args)
        return OC.Call("registry", line["fn"], conv, b"", 0)

    def view(self, to, sig, types, *args):
        data = OC.calldata(sig, *args)
        out = self.evm.message_call(hexa(DEPLOYER), to, calldata=data, gas=1_000_000_000)
        self.assertTrue(self.evm.result.is_success, sig)
        return eth_abi.decode(types, bytes(out))

    def revert(self, to, sig, *args, sender=DEPLOYER) -> bytes:
        data = OC.calldata(sig, *args)
        try:
            out = self.evm.message_call(hexa(sender), to, calldata=data, gas=1_000_000_000)
        except Exception as e:                                       # pyrevm raises on a revert
            msg = str(e)
            i = msg.find("0x")
            return bytes.fromhex(msg[i + 2:i + 10]) if i >= 0 else b""
        self.assertFalse(self.evm.result.is_success, "%s did not revert" % sig)
        return bytes(out)[:4]

    # ------------------------------------------------------------------------- the state
    def test_addresses(self):
        self.assertEqual(self.store.lower(), self.state["store"])
        self.assertEqual(self.registry.lower(), self.state["registry"])

    def test_every_word_code_and_counter(self):
        ms = self.mirror.store
        self.assertEqual(len(ms.obj), len(self.pack))
        for oid, word in ms.obj.items():
            self.assertEqual(self.evm.storage(self.store, OC.mapping_slot(oid, OC.STORE_SLOT_OBJ)), word)
            a = (word & ((1 << 160) - 1)).to_bytes(20, "big")
            data = self.pack.get(oid)
            self.assertEqual(a, OC.create2_address(bytes.fromhex(self.store[2:]), oid, OC.init_code(data)))
            # revm keeps analysed code padded with zero bytes; the contract reads EXTCODESIZE bytes
            code, rt = bytes(self.evm.get_code(hexa(a))), OC.runtime_code(data)
            self.assertEqual(code[:len(rt)], rt)
            self.assertFalse(any(code[len(rt):]))
        ids = list(ms.obj)
        for i in range(0, len(ids), 50):           # the bytes as the contract returns them (EXTCODESIZE)
            (objs,) = self.view(self.store, "getMany(bytes32[])", ["bytes[]"], ids[i:i + 50])
            self.assertEqual(list(objs), [self.pack.get(x) for x in ids[i:i + 50]])
        self.assertEqual(self.evm.storage(self.store, OC.STORE_SLOT_COUNT), ms.object_count)
        self.assertEqual(self.evm.storage(self.store, OC.STORE_SLOT_BYTES), ms.stored_bytes)
        self.assertEqual(self.mirror.state_digest(), self.state["state_digest"])

    def test_registry_entries(self):
        mr = self.mirror.registry
        (n,) = self.view(self.registry, "assemblyCount()", ["uint256"])
        self.assertEqual(n, len(mr.assemblies))
        for i, e in enumerate(mr.assemblies):
            (got,) = self.view(self.registry, "assemblyAt(uint256)", [ASSEMBLY_T], i)
            self.assertEqual(got[:6] + got[7:], (e.id, e.top, e.count, e.layers_top, e.layers_count, hexa(e.curator),
                                                 e.status, e.name, e.meta))
        (n,) = self.view(self.registry, "genomeCount()", ["uint256"])
        self.assertEqual(n, len(mr.genomes))
        for i, e in enumerate(mr.genomes):
            (got,) = self.view(self.registry, "genomeAt(uint256)", [GENOME_T], i)
            self.assertEqual(got[:5] + got[6:], (e.id, e.assembly_id, e.top, e.count, hexa(e.curator), e.status, e.name, e.meta))
        (cnt,) = self.view(self.registry, "sequenceCount()", ["uint256"])
        self.assertEqual(cnt, mr.sequence_count)
        self.assertEqual(cnt, len(self.pack.header["sequences"]))
        for sid, (p, n_, t) in mr.seqs.items():
            (got,) = self.view(self.registry, "sequence(bytes32)", ["(uint8,uint64,bytes32)"], sid)
            self.assertEqual(got, (p, n_, t))
        # what the pack says the registry holds is what it holds
        self.assertEqual([g["id"] for g in self.pack.header["genomes"]], [hexa(g.id) for g in mr.genomes])
        self.assertEqual(self.pack.header["assemblies"][0]["id"], hexa(mr.assemblies[0].id))

    def test_events(self):
        stored = K(b"Stored(bytes32,uint8,uint8,uint64,uint32)")
        got = []
        for lg in self.logs:
            topics = [bytes(t) if not isinstance(t, str) else bytes.fromhex(t[2:]) for t in lg.topics]
            data = lg.data[1] if isinstance(lg.data, tuple) else lg.data    # pyrevm: (topics, data)
            if topics and topics[0] == stored and lg.address.lower() == self.store.lower():
                lvl, fam, ln, size = eth_abi.decode(["uint8", "uint8", "uint64", "uint32"], bytes(data))
                got.append((topics[1], lvl, fam, ln, size))
        want = [e.args for e in self.mirror.store.events if e.name == "Stored"]
        self.assertEqual(got, want)

    def test_gas_estimates(self):
        for fn, est, used in self.gas:
            self.assertGreaterEqual(est, used, fn)
            self.assertLessEqual(est, int(used * 1.25), "%s: estimate %d, used %d" % (fn, est, used))

    # ------------------------------------------------------------------------- reads
    def test_views(self):
        ms = self.mirror.store
        ids = list(ms.obj)[:20] + [bytes(32)]
        (objs,) = self.view(self.store, "getMany(bytes32[])", ["bytes[]"], ids)
        self.assertEqual(list(objs), [ms.get(i) for i in ids])
        (words,) = self.view(self.store, "infoMany(bytes32[])", ["uint256[]"], ids)
        self.assertEqual(list(words), [ms.obj.get(i, 0) for i in ids])
        a = self.mirror.registry.assemblies[0]
        (rid,) = self.view(self.store, "rtreeId(uint8,bytes32)", ["bytes32"], 1, a.top)
        self.assertEqual(rid, a.id)
        for sid, (p, n, t) in self.mirror.registry.seqs.items():
            (got,) = self.view(self.store, "seqId(uint8,bytes32)", ["bytes32"], p, t)
            self.assertEqual(got, sid)

    def test_writes_are_idempotent(self):
        line = self.plan[0]
        snap = self.evm.snapshot()
        before = self.evm.storage(self.store, OC.STORE_SLOT_COUNT)
        out = self.evm.message_call(hexa(DEPLOYER), self.store, calldata=bytes.fromhex(line["calldata"][2:]), gas=3_000_000_000)
        self.assertEqual(eth_abi.decode(["uint256"], bytes(out))[0], 0)
        self.assertEqual(self.evm.storage(self.store, OC.STORE_SLOT_COUNT), before)
        self.evm.revert(snap)

    # ------------------------------------------------------------------------- refusals
    def assert_refused(self, to, sig, args, error_sig, mirror_call, sender=DEPLOYER):
        snap = self.evm.snapshot()
        try:
            sel = self.revert(to, sig, *args, sender=sender)
        finally:
            self.evm.revert(snap)
        self.assertEqual(sel, OC.selector(error_sig), "%s: expected %s" % (sig, error_sig))
        with self.assertRaises(OC.Revert) as cm:
            mirror_call()
        self.assertEqual(cm.exception.name, error_sig.split("(")[0])

    def test_refusals(self):
        ms, mr = self.mirror.store, self.mirror.registry
        bad_leaf = b"\x02" + (100).to_bytes(4, "big") + bytes(49)     # N4 of 100 codes takes 50 bytes
        self.assert_refused(self.store, "putLeaves(bytes[])", ([bad_leaf],), "BadLeaf(uint256)", lambda: ms.put_leaves([bad_leaf]))
        bad_page = b"\x10\x00\x02\x00\x03abc\x00\x05abc"
        self.assert_refused(self.store, "putPages(bytes[])", ([bad_page],), "BadPage(uint256)", lambda: ms.put_pages([bad_page]))
        orphan = b"\x01\x01\x01" + (5).to_bytes(8, "big") + K(b"none")
        self.assert_refused(self.store, "putNodes(bytes[])", ([orphan],), "BadNode(uint256,uint256)", lambda: ms.put_nodes([orphan]))
        # a node over a leaf and a page (two families), and one at the wrong level
        leaf_id = next(i for i, w in ms.obj.items() if (w >> 224) & 0xFF == 0 and (w >> 232) & 0xFF == 1)
        page_id = next(i for i, w in ms.obj.items() if (w >> 224) & 0xFF == 0 and (w >> 232) & 0xFF == 16)
        ln = lambda i: (ms.obj[i] >> 160) & ((1 << 64) - 1)
        mixed = b"\x01\x01\x02" + ln(leaf_id).to_bytes(8, "big") + leaf_id + ln(page_id).to_bytes(8, "big") + page_id
        self.assert_refused(self.store, "putNodes(bytes[])", ([mixed],), "BadNode(uint256,uint256)", lambda: ms.put_nodes([mixed]))
        high = b"\x01\x02\x01" + ln(leaf_id).to_bytes(8, "big") + leaf_id
        self.assert_refused(self.store, "putNodes(bytes[])", ([high],), "BadNode(uint256,uint256)", lambda: ms.put_nodes([high]))
        wrong_len = b"\x01\x01\x01" + (ln(leaf_id) + 1).to_bytes(8, "big") + leaf_id
        self.assert_refused(self.store, "putNodes(bytes[])", ([wrong_len],), "BadNode(uint256,uint256)", lambda: ms.put_nodes([wrong_len]))
        a = mr.assemblies[0]
        seq_top = next(iter(mr.seqs.values()))[2]
        self.assert_refused(self.registry, "registerSequences(uint8[],bytes32[])", ([3], [seq_top]), "WrongFamily(bytes32)",
                            lambda: mr.register_sequences(DEPLOYER, [3], [seq_top]))
        self.assert_refused(self.registry, "registerSequences(uint8[],bytes32[])", ([1], [K(b"x")]), "NotStored(bytes32)",
                            lambda: mr.register_sequences(DEPLOYER, [1], [K(b"x")]))
        self.assert_refused(self.registry, "addAssembly(bytes32,bytes32,string,string)", (a.top, a.layers_top, "again", "{}"),
                            "Exists(bytes32)", lambda: mr.add_assembly(DEPLOYER, a.top, a.layers_top, "again", "{}", 0))
        self.assert_refused(self.registry, "addGenome(bytes32,bytes32,string,string)", (a.id, a.top, "x", "{}"),
                            "NotCurator()", lambda: mr.add_genome(OTHER, a.id, a.top, "x", "{}", 0), sender=OTHER)
        self.assert_refused(self.registry, "addGenome(bytes32,bytes32,string,string)", (K(b"none"), a.top, "x", "{}"),
                            "Unknown(bytes32)", lambda: mr.add_genome(DEPLOYER, K(b"none"), a.top, "x", "{}", 0))
        self.assert_refused(self.registry, "addAssembly(bytes32,bytes32,string,string)", (seq_top, bytes(32), "x", "{}"),
                            "WrongFamily(bytes32)", lambda: mr.add_assembly(DEPLOYER, seq_top, bytes(32), "x", "{}", 0))
        self.assert_refused(self.registry, "setCurator(address,bool)", (OTHER, True), "NotOwner()",
                            lambda: mr.set_curator(OTHER, OTHER, True), sender=OTHER)

    def test_status(self):
        g = self.mirror.registry.genomes[0]
        snap = self.evm.snapshot()
        try:
            self.evm.message_call(hexa(DEPLOYER), self.registry, calldata=OC.calldata("setStatus(bytes32,uint8)", g.id, 1),
                                  gas=100_000_000)
            self.assertTrue(self.evm.result.is_success)
            (got,) = self.view(self.registry, "genomeAt(uint256)", [GENOME_T], 0)
            self.assertEqual(got[6], 1)
        finally:
            self.evm.revert(snap)

    def call_both(self, mr, sender, sig, args, mirror_call, error_sig=None):
        """The same call on the contracts and on a mirror: both succeed, or both refuse with error_sig."""
        if error_sig is None:
            self.evm.message_call(hexa(sender), self.registry, calldata=OC.calldata(sig, *args), gas=100_000_000)
            self.assertTrue(self.evm.result.is_success, sig)
            mirror_call()
            return
        sel = self.revert(self.registry, sig, *args, sender=sender)
        self.assertEqual(sel, OC.selector(error_sig), "%s: expected %s" % (sig, error_sig))
        with self.assertRaises(OC.Revert) as cm:
            mirror_call()
        self.assertEqual(cm.exception.name, error_sig.split("(")[0])

    def test_registry_roles(self):
        """An entry's status and layers: its curator or the owner; another curator is refused; a
        withdrawn assembly takes no genome; passing ownership on changes no curator's role."""
        THIRD = bytes.fromhex("3000000000000000000000000000000000000003")
        self.evm.insert_account_info(hexa(THIRD), AccountInfo(balance=10 ** 30))
        mr = copy.deepcopy(self.mirror.registry)
        snap = self.evm.snapshot()
        try:
            page = b"\x10\x00\x01\x00\x05hello"
            self.evm.message_call(hexa(OTHER), self.store, calldata=OC.calldata("putPages(bytes[])", [page]), gas=100_000_000)
            mr.store.put_pages([page])
            top = OC.page_id(page)
            for who in (OTHER, THIRD):
                self.call_both(mr, DEPLOYER, "setCurator(address,bool)", (who, True), lambda w=who: mr.set_curator(DEPLOYER, w, True))
            self.call_both(mr, OTHER, "addAssembly(bytes32,bytes32,string,string)", (top, bytes(32), "theirs", "{}"),
                           lambda: mr.add_assembly(OTHER, top, bytes(32), "theirs", "{}", 0))
            aid = mr.assemblies[-1].id
            layers = mr.assemblies[0].layers_top
            self.call_both(mr, THIRD, "setStatus(bytes32,uint8)", (aid, 1), lambda: mr.set_status(THIRD, aid, 1), "NotEntryCurator(bytes32)")
            self.call_both(mr, THIRD, "setLayers(bytes32,bytes32)", (aid, layers), lambda: mr.set_layers(THIRD, aid, layers), "NotEntryCurator(bytes32)")
            self.call_both(mr, bytes(19) + b"\x09", "setStatus(bytes32,uint8)", (aid, 1),
                           lambda: mr.set_status(bytes(19) + b"\x09", aid, 1), "NotCurator()")
            self.call_both(mr, OTHER, "setLayers(bytes32,bytes32)", (aid, layers), lambda: mr.set_layers(OTHER, aid, layers))
            self.call_both(mr, OTHER, "setLayers(bytes32,bytes32)", (aid, top), lambda: mr.set_layers(OTHER, aid, top))
            (got,) = self.view(self.registry, "assemblyAt(uint256)", [ASSEMBLY_T], len(mr.assemblies) - 1)
            e = mr.assemblies[-1]
            self.assertEqual((got[3], got[4]), (e.layers_top, e.layers_count))
            self.assertEqual((got[3], got[4]), (top, 1))
            self.call_both(mr, OTHER, "setStatus(bytes32,uint8)", (aid, 1), lambda: mr.set_status(OTHER, aid, 1))
            man = mr.genomes[0]
            self.call_both(mr, OTHER, "addGenome(bytes32,bytes32,string,string)", (aid, man.top, "x", "{}"),
                           lambda: mr.add_genome(OTHER, aid, man.top, "x", "{}", 0), "Withdrawn(bytes32)")
            self.call_both(mr, DEPLOYER, "setStatus(bytes32,uint8)", (aid, 0), lambda: mr.set_status(DEPLOYER, aid, 0))   # the owner
            self.call_both(mr, DEPLOYER, "setOwner(address)", (THIRD,), lambda: mr.set_owner(DEPLOYER, THIRD))
            (owner,) = self.view(self.registry, "owner()", ["address"])
            self.assertEqual(owner.lower(), hexa(THIRD))
            (still,) = self.view(self.registry, "isCurator(address)", ["bool"], DEPLOYER)
            self.assertTrue(still and mr.curators[DEPLOYER])
            self.call_both(mr, DEPLOYER, "setStatus(bytes32,uint8)", (aid, 2), lambda: mr.set_status(DEPLOYER, aid, 2), "NotEntryCurator(bytes32)")
            self.call_both(mr, THIRD, "setStatus(bytes32,uint8)", (aid, 2), lambda: mr.set_status(THIRD, aid, 2))
            (got,) = self.view(self.registry, "assemblyAt(uint256)", [ASSEMBLY_T], len(mr.assemblies) - 1)
            self.assertEqual(got[7], mr.assemblies[-1].status)
            self.assertEqual(got[7], 2)
        finally:
            self.evm.revert(snap)

    def test_level_255_child(self):
        """A node over a child at level 255 (a chain of 255 one-child nodes): BadNode in both, not a panic."""
        ms = copy.deepcopy(self.mirror.store)
        snap = self.evm.snapshot()
        try:
            leaf = b"\x02" + (2).to_bytes(4, "big") + b"\x12"
            child, nodes = OC.leaf_id(leaf), []
            for level in range(1, 256):
                x = b"\x01" + bytes([level, 1]) + (2).to_bytes(8, "big") + child
                nodes.append(x)
                child = OC.node_id(x)
            for batch in [[leaf]] + [nodes[i:i + 64] for i in range(0, 255, 64)]:
                fn = "putLeaves(bytes[])" if batch[0] is leaf else "putNodes(bytes[])"
                self.evm.message_call(hexa(DEPLOYER), self.store, calldata=OC.calldata(fn, batch), gas=1_000_000_000)
                self.assertTrue(self.evm.result.is_success)
                (ms.put_leaves if batch[0] is leaf else ms.put_nodes)(batch)
            bad = b"\x01\x01\x01" + (2).to_bytes(8, "big") + child
            self.assert_refused(self.store, "putNodes(bytes[])", ([bad],), "BadNode(uint256,uint256)", lambda: ms.put_nodes([bad]))
        finally:
            self.evm.revert(snap)

    def test_sizes(self):
        for k in ("GenomeStore.sol:GenomeStore", "GenomeRegistry.sol:GenomeRegistry"):
            init = bytes.fromhex(self.c[k]["bin"])
            self.assertLess(len(init), 2 * 24576)
        self.assertLessEqual(len(bytes(self.evm.get_code(self.store))), 24576)
        self.assertLessEqual(len(bytes(self.evm.get_code(self.registry))), 24576)


class GenomeContractsWithGenes(GenomeContracts):
    """Every check above on a plan that also writes gene layers, the gene index and proteins (protein
    leaves, A5 codec, in the store beside the nucleotide ones)."""

    @classmethod
    def dataset(cls):
        from genome_genes_data import synthetic_genes
        synthetic_genes(cls.tmp)
        j = lambda f: os.path.join(cls.tmp, f)
        return j("genes.fa"), [{"name": "G", "vcf": [j("genes.vcf")]}], {
            "annotation": j("genes.gtf"), "hgnc": j("hgnc.txt"), "uniprot": j("uniprot.fa")}

    def test_protein_leaves(self):
        aa = [w for w in self.mirror.store.obj.values() if (w >> 224) & 0xFF == 0 and (w >> 232) & 0xFF == OC.FAM_AA]
        self.assertEqual(len(aa), 11)                   # one leaf for each designed protein


if __name__ == "__main__":
    unittest.main()
