"""EVM integration: verify-on-write store, registry, reads, record trees, commits and refs."""
import json
import os
import random
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)

from evmtools import ME, Contract, compile_vy, deploy  # noqa: E402  (skips the module without the EVM tools)
import eth_abi  # noqa: E402
from gl1seq import alphabet as A  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import leafcodec as LC  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.hashing import K  # noqa: E402

R = random.Random(11)
GAS = {}
CONTRACTS = os.path.join(HERE, "..", "contracts")
ZERO_ADDR = "0x" + "00" * 20


def deploy_with(evm, name, types, args):
    bc, abi = compile_vy(os.path.join(CONTRACTS, name))
    addr = evm.deploy(ME, bc + eth_abi.encode(types, args), gas=2_000_000_000)
    return Contract(evm, addr, abi)


def upload(store, tree, batch=64):
    """Leaves (or pages) in batches, then nodes level by level (children first). Returns gas."""
    gas = 0
    first = list(dict.fromkeys(tree.objects[h] for h, _ in tree.levels[0]))
    fn = "put_pages" if first and first[0][:1] == b"\x10" else "put_leaves"
    for i in range(0, len(first), batch):
        store.call(fn, first[i:i + batch])
        gas += store.last_gas
    for lvl in tree.levels[1:]:
        nodes = list(dict.fromkeys(tree.objects[h] for h, _ in lvl))
        for i in range(0, len(nodes), 200):
            store.call("put_nodes", nodes[i:i + 200])
            gas += store.last_gas
    return gas


def unpack(words, count):
    return b"".join(w.to_bytes(32, "big") for w in words)[:count]


class TestStoreEVM(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.codec = deploy(os.path.join(CONTRACTS, "GsqCodec.vy"))
        evm = cls.codec.evm
        cls.store = deploy_with(evm, "GsqStore.vy", ["address"], [cls.codec.addr])
        cls.hist = deploy_with(evm, "GsqHistory.vy", ["address", "address"], [cls.store.addr, ZERO_ADDR])

    def test_upload_register_read(self):
        s = "".join(R.choice("ACGT") for _ in range(400000))
        s = s[:100000] + "N" * 60000 + s[160000:250000] + "RYKMSWN" * 30 + s[250210:]
        codes, _ = A.normalize(s, A.DNA)
        t = T.build(codes, A.DNA)
        gas = upload(self.store, t)
        GAS["upload_400kb_total"] = gas
        GAS["upload_gas_per_base"] = round(gas / t.n, 1)
        sid = self.store.call("register", A.DNA, t.top)
        GAS["register"] = self.store.last_gas
        self.assertEqual(sid, t.id)
        for pos in [0, 1, 99999, 100000, 159999, 250000, 250005, t.n - 1] + R.sample(range(t.n), 30):
            self.assertEqual(self.store.call("symbol_at", sid, pos), codes[pos], pos)
        GAS["symbol_at"] = self.store.last_gas
        for start, count in [(249900, 256), (0, 1), (t.cuts[0] - 7, 40), (123, 16384), (t.n - 5000, 5000)]:
            got = unpack(self.store.call("read", sid, start, count), count)
            self.assertEqual(got, codes[start:start + count], (start, count))
        GAS["read_16384"] = None
        self.store.call("read", sid, 123, 16384)
        GAS["read_16384"] = self.store.last_gas
        h, off, leaf = self.store.call("leaf_at", sid, 123456)
        self.assertEqual(LC.leaf_hash(leaf), h)
        _, lc = LC.decode_leaf(leaf)
        self.assertEqual(lc, codes[off:off + len(lc)])

    def test_protein_and_text(self):
        for prof, alpha, n in ((A.PROTEIN, A.AA_LETTERS[1:21], 30000), (A.TEXT, "ACDEFGHIK0123-_.:", 50000)):
            codes, _ = A.normalize("".join(R.choice(alpha) for _ in range(n)), prof)
            t = T.build(codes, prof)
            upload(self.store, t)
            sid = self.store.call("register", prof, t.top)
            self.assertEqual(sid, t.id)
            for pos in R.sample(range(n), 10):
                self.assertEqual(self.store.call("symbol_at", sid, pos), codes[pos])
            self.assertEqual(unpack(self.store.call("read", sid, 1000, 3000), 3000), codes[1000:4000])

    def test_single_protein_one_tx(self):
        codes, _ = A.normalize("".join(R.choice(A.AA_LETTERS[1:21]) for _ in range(400)), A.PROTEIN)
        t = T.build(codes, A.PROTEIN)
        self.store.call("put_leaf", t.objects[t.top])
        GAS["put_leaf_protein_400aa"] = self.store.last_gas
        self.assertEqual(self.store.call("register", A.PROTEIN, t.top), t.id)

    def test_rejects_illegal_cut(self):
        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(30000)), A.DNA)
        t = T.build(codes, A.DNA)
        c0 = t.cuts[0]
        bad = LC.encode_leaf("nuc", codes[c0 - 1:t.cuts[1]])   # starts one base early ...
        self.store.call("put_leaf", bad)                        # ... it can still be a *last* leaf
        early = LC.encode_leaf("nuc", codes[:c0 - 1])           # ends one base early: never valid
        self.store.call("put_leaf", early)
        node = T.encode_node(1, [(LC.leaf_hash(early), c0 - 1), (LC.leaf_hash(bad), t.cuts[1] - c0 + 1)])
        with self.assertRaises(RuntimeError):
            self.store.call("put_node", node)

    def test_rejects_empty_children(self):
        """Review regression: canonical leaves plus a trailing empty leaf (or page) used to register
        as a second id for the same content. Only a lone top may be empty."""
        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(30000)), A.DNA)
        t = T.build(codes, A.DNA)
        empty = LC.encode_leaf("nuc", b"")
        self.store.call("put_leaves", [t.objects[h] for h, _ in t.leaves[:4]] + [empty])
        node = bytes([1, 1, 5]) + b"".join(ln.to_bytes(8, "big") + h for h, ln in t.leaves[:4]) + \
            (0).to_bytes(8, "big") + LC.leaf_hash(empty)
        with self.assertRaises(RuntimeError):
            self.store.call("put_node", node)
        self.assertEqual(self.store.call("register", A.DNA, LC.leaf_hash(empty)), T.build(b"", A.DNA).id)

    def test_rejects_noncanonical_leaf(self):
        acgt, _ = A.normalize("ACGT" * 50, A.DNA)
        n4 = bytes([LC.TAG_N4]) + len(acgt).to_bytes(4, "big") + LC._pack4(acgt)
        with self.assertRaises(RuntimeError):
            self.store.call("put_leaf", n4)

    def test_record_trees(self):
        # an assembly (ordered), a map (sorted) and a delta (sorted): register, read, look up
        entries = [RC.assembly_record("chr%d" % i, R.randbytes(32), R.randrange(10 ** 8)) for i in range(1, 300)]
        asm = RC.build_rtree(RC.KIND_ASSEMBLY, entries)
        GAS["upload_assembly_299"] = upload(self.store, asm)
        rid = self.store.call("register_rtree", RC.KIND_ASSEMBLY, asm.top)
        self.assertEqual(rid, asm.id)
        for i in R.sample(range(len(entries)), 10):
            self.assertEqual(self.store.call("record_at", rid, i), entries[i])
        keys = sorted({("K%07d" % R.randrange(10 ** 7)).encode() for _ in range(3000)})
        mp = RC.build_rtree(RC.KIND_MAP, [RC.map_record(k, R.randbytes(20)) for k in keys])
        upload(self.store, mp)
        mid = self.store.call("register_rtree", RC.KIND_MAP, mp.top)
        self.assertEqual(mid, mp.id)
        for k in R.sample(keys, 8):
            found, idx = self.store.call("lookup", mid, k.ljust(32, b"\0"))
            self.assertTrue(found)
            self.assertEqual(mp.records[idx][:32].rstrip(b"\0"), k)
        GAS["lookup_map_3000"] = self.store.last_gas
        found, idx = self.store.call("lookup", mid, b"K".ljust(32, b"\0"))
        self.assertFalse(found)
        self.assertEqual(idx, 0)
        # an unsorted list cannot be registered as a sorted kind
        lst = RC.build_rtree(RC.KIND_LIST, [b"b" * 10, b"a" * 10] * 40)
        upload(self.store, lst)
        with self.assertRaises(RuntimeError):
            self.store.call("register_rtree", RC.KIND_MAP, lst.top)
        self.assertEqual(self.store.call("register_rtree", RC.KIND_LIST, lst.top), lst.id)
        # a soft mask is leaf-aligned (one record per leaf of its sequence), not sorted
        seq, _ = A.normalize("".join(R.choice("ACGT") for _ in range(60000)), A.DNA)
        st = T.build(seq, A.DNA)
        runs = [(s, R.randrange(1, 4000)) for s in sorted(R.sample(range(0, 55000, 5000), 8))]
        mk = RC.build_rtree(RC.KIND_MASK, RC.mask_track(st.cuts, runs))
        self.assertEqual(RC.mask_track_runs(st.cuts, mk.records), runs)
        upload(self.store, mk)
        self.assertEqual(self.store.call("register_rtree", RC.KIND_MASK, mk.top), mk.id)
        with self.assertRaises(RuntimeError):
            self.store.call("lookup", mk.id, b"\0" * 32)       # not a sorted kind
        base, _ = A.normalize("".join(R.choice("ACGT") for _ in range(100000)), A.DNA)
        edits = [DL.Edit(p, 1, b"\x01") for p in sorted(R.sample(range(100000), 500))]
        dt = DL.build_delta(edits, "nuc")
        upload(self.store, dt)
        self.assertEqual(self.store.call("register_rtree", RC.KIND_DELTA, dt.top), dt.id)

    def test_commits_and_refs(self):
        codes, _ = A.normalize("".join(R.choice("ACGT") for _ in range(5000)), A.DNA)
        t = T.build(codes, A.DNA)
        upload(self.store, t)
        sid = self.store.call("register", A.DNA, t.top)
        meta = K(b'{"agent":"test","tool":"gl1seq/3.0.0a1"}')
        c1 = self.hist.call("commit", sid, [], meta)
        GAS["commit"] = self.hist.last_gas
        self.hist.call("update_ref", "main", c1, b"\0" * 32)
        self.assertEqual(self.hist.call("ref", "main"), c1)
        t2, codes2 = T.edit(t, codes, 2500, 1, b"\x04")
        upload(self.store, t2)
        sid2 = self.store.call("register", A.DNA, t2.top)
        c2 = self.hist.call("commit", sid2, [c1], meta)
        self.hist.call("update_ref", "main", c2, c1)
        GAS["update_ref"] = self.hist.last_gas
        self.assertEqual(self.hist.call("ref", "main"), c2)
        self.assertTrue(self.hist.call("is_parent", c2, [c1], c1))
        with self.assertRaises(RuntimeError):
            self.hist.call("update_ref", "main", c1, c1)   # stale expected_old
        with self.assertRaises(RuntimeError):
            self.hist.call("commit", b"\x42" * 32, [], meta)   # unknown tree

    @classmethod
    def tearDownClass(cls):
        GAS["stored_bytes"] = cls.store.call("stored_bytes")
        print("\nGAS", json.dumps(GAS, indent=1))


if __name__ == "__main__":
    unittest.main(verbosity=1)
