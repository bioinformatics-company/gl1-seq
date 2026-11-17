"""Putting trees on chain: upload plans (calldata batches sized for a block), gas estimates, and
a minimal JSON-RPC pusher.

A plan is an ordered list of calls to GsqStore: unique leaves or record pages first
(put_leaves / put_pages, at most 64 per call), then internal nodes level by level
(put_nodes, at most 256 per call), then register / register_rtree. Each call fits the chain's
transaction size and gas limits (GenesisL1: 1 MB transactions, about 1e9 gas per block). Plans are
deterministic, so several agents can split one upload and the store deduplicates whatever they
both send.
"""
from __future__ import annotations

import json
import time
import urllib.request
from dataclasses import dataclass, field
from typing import Dict, List, Optional

from .hashing import K
from .records import RTree
from .tree import SeqTree

MAX_LEAVES_PER_CALL = 64
MAX_NODES_PER_CALL = 256

# gas model fitted to the EVM tests (revm, Cancun): verification + storage + calldata
GAS_PER_SYMBOL_VERIFY = 230
GAS_PER_RECORD_BYTE = 60
GAS_PER_STORED_BYTE = 200
GAS_PER_CALLDATA_BYTE = 16
GAS_PER_OBJECT = 75_000
GAS_PER_CALL = 21_000 + 2_000_000


def selector(sig: str) -> bytes:
    return K(sig.encode())[:4]


def _u256(x: int) -> bytes:
    return int(x).to_bytes(32, "big")


def abi_bytes_array(items: List[bytes]) -> bytes:
    """Solidity ABI encoding of a single `bytes[]` argument (head offset, length, element offsets,
    then each element as length + data padded to 32 bytes)."""
    offs, data = [], bytearray()
    for it in items:
        offs.append(_u256(32 * len(items) + len(data)))
        data += _u256(len(it)) + it + b"\0" * (-len(it) % 32)
    return _u256(32) + _u256(len(items)) + b"".join(offs) + bytes(data)


@dataclass
class Call:
    fn: str
    calldata: bytes
    objects: int
    payload_bytes: int
    gas: int

    def to_json(self, with_data: bool = False) -> dict:
        d = {"fn": self.fn, "objects": self.objects, "payload_bytes": self.payload_bytes,
             "calldata_bytes": len(self.calldata), "gas_estimate": self.gas}
        if with_data:
            d["data"] = "0x" + self.calldata.hex()
        return d


@dataclass
class Plan:
    target: str                      # sequence or record-tree id
    kind: str
    calls: List[Call] = field(default_factory=list)

    def summary(self, with_data: bool = False) -> dict:
        return {"target": self.target, "kind": self.kind, "transactions": len(self.calls),
                "objects": sum(c.objects for c in self.calls),
                "payload_bytes": sum(c.payload_bytes for c in self.calls),
                "calldata_bytes": sum(len(c.calldata) for c in self.calls),
                "gas_estimate": sum(c.gas for c in self.calls),
                "calls": [c.to_json(with_data) for c in self.calls]}


def _batches(fn: str, items: List[bytes], per_call: int, max_bytes: int, max_gas: int, gas_of) -> List[Call]:
    sig = fn + "(bytes[])"
    out: List[Call] = []
    cur: List[bytes] = []
    cur_gas = GAS_PER_CALL

    def flush():
        nonlocal cur, cur_gas
        if cur:
            data = selector(sig) + abi_bytes_array(cur)
            out.append(Call(fn, data, len(cur), sum(len(x) for x in cur), cur_gas))
        cur, cur_gas = [], GAS_PER_CALL

    for x in items:
        g = gas_of(x)
        size = sum(len(y) + 64 for y in cur) + len(x) + 64 + 100
        if cur and (len(cur) >= per_call or size > max_bytes or cur_gas + g > max_gas):
            flush()
        cur.append(x)
        cur_gas += g
    flush()
    return out


def _leaf_gas(leaf: bytes) -> int:
    L = int.from_bytes(leaf[1:5], "big")
    return GAS_PER_OBJECT + GAS_PER_SYMBOL_VERIFY * L + (GAS_PER_STORED_BYTE + GAS_PER_CALLDATA_BYTE) * len(leaf)


def _blob_gas(b: bytes) -> int:
    return GAS_PER_OBJECT + (GAS_PER_RECORD_BYTE + GAS_PER_STORED_BYTE + GAS_PER_CALLDATA_BYTE) * len(b)


def _levels_plan(levels, objects, first_fn: str, first_gas, max_bytes, max_gas) -> List[Call]:
    calls: List[Call] = []
    first = list(dict.fromkeys(objects[h] for h, _ in levels[0]))
    calls += _batches(first_fn, first, MAX_LEAVES_PER_CALL, max_bytes, max_gas, first_gas)
    for lvl in levels[1:]:
        nodes = list(dict.fromkeys(objects[h] for h, _ in lvl))
        calls += _batches("put_nodes", nodes, MAX_NODES_PER_CALL, max_bytes, max_gas, _blob_gas)
    return calls


def plan_tree(t: SeqTree, max_tx_bytes: int = 1_000_000, max_tx_gas: int = 900_000_000) -> Plan:
    p = Plan("0x" + t.id.hex(), "sequence")
    p.calls = _levels_plan(t.levels, t.objects, "put_leaves", _leaf_gas, max_tx_bytes, max_tx_gas)
    data = selector("register(uint256,bytes32)") + _u256(t.profile) + t.top
    p.calls.append(Call("register", data, 0, 0, 150_000))
    return p


def plan_rtree(rt: RTree, max_tx_bytes: int = 1_000_000, max_tx_gas: int = 900_000_000) -> Plan:
    p = Plan("0x" + rt.id.hex(), "record_tree")
    p.calls = _levels_plan(rt.levels, rt.objects, "put_pages", _blob_gas, max_tx_bytes, max_tx_gas)
    data = selector("register_rtree(uint256,bytes32)") + _u256(rt.kind) + rt.top
    p.calls.append(Call("register_rtree", data, 0, 0, 150_000))
    return p


# ----------------------------------------------------------------------------- JSON-RPC
class Rpc:
    def __init__(self, url: str, timeout: float = 60):
        self.url, self.timeout, self._id = url, timeout, 0

    def __call__(self, method: str, *params):
        self._id += 1
        body = json.dumps({"jsonrpc": "2.0", "id": self._id, "method": method, "params": list(params)}).encode()
        req = urllib.request.Request(self.url, body, {"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=self.timeout) as r:
            res = json.loads(r.read())
        if "error" in res:
            raise RuntimeError(f"{method}: {res['error']}")
        return res["result"]

    def call(self, to: str, data: bytes) -> bytes:
        return bytes.fromhex(self("eth_call", {"to": to, "data": "0x" + data.hex()}, "latest")[2:])


def push(plan: Plan, rpc: Rpc, store: str, sender: str, private_key: Optional[str] = None,
         wait: bool = True, log=print) -> List[str]:
    """Send every call of a plan. With `private_key` (and the optional `eth-account` package) the
    transactions are signed locally; otherwise eth_sendTransaction asks the node to sign for an
    account it manages. Returns transaction hashes."""
    hashes = []
    chain_id = int(rpc("eth_chainId"), 16)
    nonce = int(rpc("eth_getTransactionCount", sender, "pending"), 16)
    acct = None
    if private_key:
        try:
            from eth_account import Account          # optional dependency
        except ImportError as e:
            raise RuntimeError("signing locally needs `pip install eth-account`; or use a node-managed account") from e
        acct = Account.from_key(private_key)
    gas_price = int(rpc("eth_gasPrice"), 16)
    blk = rpc("eth_getBlockByNumber", "latest", False) or {}
    cap = int(blk["gasLimit"], 16) if blk.get("gasLimit") else 1_000_000_000   # never above the block limit
    for i, c in enumerate(plan.calls):
        gas = min(int(c.gas * 1.3) + 100_000, cap)
        tx = {"from": sender, "to": store, "data": "0x" + c.calldata.hex(), "gas": hex(gas),
              "gasPrice": hex(gas_price), "nonce": hex(nonce + i), "chainId": hex(chain_id)}
        if acct is not None:
            signed = acct.sign_transaction({"to": bytes.fromhex(store[2:]), "data": c.calldata, "gas": gas,
                                            "gasPrice": gas_price, "nonce": nonce + i, "chainId": chain_id})
            raw = getattr(signed, "raw_transaction", None) or signed.rawTransaction
            h = rpc("eth_sendRawTransaction", "0x" + raw.hex())
        else:
            h = rpc("eth_sendTransaction", tx)
        hashes.append(h)
        log(json.dumps({"tx": h, "fn": c.fn, "objects": c.objects}))
        if wait:
            for _ in range(600):
                r = rpc("eth_getTransactionReceipt", h)
                if r:
                    if int(r["status"], 16) != 1:
                        raise RuntimeError(f"transaction {h} reverted")
                    break
                time.sleep(1)
    return hashes
