#!/usr/bin/env python3
"""Salted commitments to private genomic data: the client of pilot/contracts/GsqCommitments.sol.

An institution describes each private object (a read set, an alignment, a call set, an update's
result) by a record: canonical JSON (gl1seq.repo.canonical_json) of its digests and of how it was
made. Records carry the institution's own codes for samples, never names or other identifiers, and
never leave its custody except to a party it chooses to show them to. For each record the client
draws a salt (32 random bytes) and computes

    leaf = keccak256("gl1seq-commit/1" | salt | keccak256(record))

and a batch commits the head of the RFC 9162 Merkle tree over its leaves (keccak256; 0x00 before a
leaf, 0x01 before a pair of nodes) in one transaction. The batch folder is private: batch.json (what
goes on chain: schema, size, root, the public references and parent batches) and book.jsonl (per
leaf: the object's code, its record, the salt, the leaf), written readable by its owner only.

    python3 -I pilot/commitments.py batch  --records R.jsonl --schema gl1seq/alignment/1 [--ref HEX ...] [--parent N ...] --out DIR
    python3 -I pilot/commitments.py prove  --batch DIR --object CODE [--out P.json]     # record, salt, audit path
    python3 -I pilot/commitments.py check  --proof P.json [--rpc URL --registry 0x..]   # offline, then on chain
    python3 -I pilot/commitments.py unlink --batch DIR --object CODE                    # the salt destroyed
    python3 -I pilot/commitments.py deploy   --rpc URL --from 0x.. [--key-file F] [--owner 0x..]
    python3 -I pilot/commitments.py register --rpc URL --registry 0x.. --name NAME [--meta JSON] --from 0x.. [--key-file F]
    python3 -I pilot/commitments.py commit   --batch DIR --rpc URL --registry 0x.. --institution N --from 0x.. [--key-file F]
    python3 -I pilot/commitments.py withdraw --batch DIR --leaf HEX [...] --rpc ... --from ...
    python3 -I pilot/commitments.py revoke   --batch DIR --reason TEXT --rpc ... --from ...
    python3 -I pilot/commitments.py operator --registry 0x.. --institution N --operator 0x.. [--disable] --rpc ... --from ...
    python3 -I pilot/commitments.py transfer --registry 0x.. --institution N --to 0x.. --rpc ... --from ...
    python3 -I pilot/commitments.py accept   --registry 0x.. --institution N --rpc ... --from ...      # the new owner
    python3 -I pilot/commitments.py attest   --registry 0x.. --batch-id B (--statement TEXT | --statement-file F) --rpc ... --from ...

R.jsonl holds one object per line: {"object": "<the institution's code>", "record": {...}}. A
key file holds the hex private key of the sending account (signed locally with the optional
eth-account package); without one, the node signs for an account it manages (eth_sendTransaction).
Standard library only otherwise (with gl1seq's Keccak).
"""
from __future__ import annotations

import argparse
import json
import os
import secrets
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from gl1seq.hashing import keccak256  # noqa: E402
from gl1seq.repo import canonical_json  # noqa: E402

LEAF_TAG = b"gl1seq-commit/1"
FORMAT = "gl1seq-commit-batch/1"
BUILD = os.path.join(HERE, "contracts", "build", "GsqCommitments.json")


# ------------------------------------------------------------------------------ commitments
def record_hash(record: dict) -> bytes:
    """keccak256 of the record's canonical JSON (sorted keys, no whitespace, integers only)."""
    return keccak256(canonical_json(record))


def new_salt() -> bytes:
    return secrets.token_bytes(32)


def leaf_of(salt: bytes, rhash: bytes) -> bytes:
    if len(salt) != 32 or len(rhash) != 32:
        raise ValueError("a salt and a record hash are 32 bytes each")
    return keccak256(LEAF_TAG + salt + rhash)


def schema_id(name: str) -> bytes:
    return keccak256(name.encode("utf-8"))


def ref32(x: str) -> bytes:
    """A public reference as 32 bytes: a 0x-prefixed or bare 64-digit hex id as it is (a gl1-seq
    sequence, assembly or certificate id), anything else (an engine version, a semantics name) by
    its keccak256."""
    h = x[2:] if x.startswith("0x") else x
    if len(h) == 64:
        try:
            return bytes.fromhex(h)
        except ValueError:
            pass
    return keccak256(x.encode("utf-8"))


# ------------------------------------------------------------------------------ RFC 9162 trees
def _leaf_node(leaf: bytes) -> bytes:
    return keccak256(b"\x00" + leaf)


def _node(a: bytes, b: bytes) -> bytes:
    return keccak256(b"\x01" + a + b)


class Tree:
    """An RFC 9162 Merkle tree over leaves (keccak256). Built level by level, an odd last node moving
    up unpaired, which gives RFC 9162's tree head (the left subtree of every node holds the largest
    power of two below its size)."""

    def __init__(self, leaves: Sequence[bytes]):
        if not leaves:
            raise ValueError("a tree needs at least one leaf")
        lvl = [_leaf_node(x) for x in leaves]
        self.levels = [lvl]
        while len(lvl) > 1:
            nxt = [_node(lvl[i], lvl[i + 1]) for i in range(0, len(lvl) - 1, 2)]
            if len(lvl) % 2:
                nxt.append(lvl[-1])
            self.levels.append(nxt)
            lvl = nxt
        self.size = len(leaves)

    @property
    def root(self) -> bytes:
        return self.levels[-1][0]

    def path(self, index: int) -> List[bytes]:
        """The audit path of leaf `index`, bottom up (RFC 9162 §2.1.3.1)."""
        if not 0 <= index < self.size:
            raise IndexError("leaf %d of %d" % (index, self.size))
        out, i = [], index
        for lvl in self.levels[:-1]:
            j = i ^ 1
            if j < len(lvl):
                out.append(lvl[j])
            i >>= 1
        return out


def inclusion(root: bytes, size: int, leaf: bytes, index: int, path: Sequence[bytes]) -> bool:
    """RFC 9162 §2.1.3.2, as GsqCommitments.inclusion computes it."""
    if not 0 <= index < size or len(path) > 64:
        return False
    fn, sn, r = index, size - 1, _leaf_node(leaf)
    for p in path:
        if sn == 0:
            return False
        if fn & 1 or fn == sn:
            r = _node(p, r)
            if not fn & 1:
                while not fn & 1 and fn != 0:
                    fn >>= 1
                    sn >>= 1
        else:
            r = _node(r, p)
        fn >>= 1
        sn >>= 1
    return sn == 0 and r == root


# ------------------------------------------------------------------------------ batch folders
def _write_private(path: str, text: str) -> None:
    tmp = path + ".tmp"
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def build_batch(objects: Sequence[Tuple[str, dict]], schema: str, refs: Sequence[str] = (), parents: Sequence[int] = (),
                out: Optional[str] = None) -> Tuple[dict, List[dict]]:
    """A batch over (code, record) pairs: the public batch and the private book. Codes are unique."""
    codes = [c for c, _ in objects]
    if len(set(codes)) != len(codes):
        raise ValueError("object codes must be unique within a batch")
    if len(refs) > 32 or len(parents) > 32:
        raise ValueError("at most 32 public references and 32 parent batches")
    book = []
    for i, (code, rec) in enumerate(objects):
        rh, salt = record_hash(rec), new_salt()
        book.append({"index": i, "object": code, "record": rec, "record_hash": rh.hex(), "salt": salt.hex(), "leaf": leaf_of(salt, rh).hex()})
    t = Tree([bytes.fromhex(e["leaf"]) for e in book])
    batch = {"format": FORMAT, "schema": schema, "schema_id": schema_id(schema).hex(), "size": t.size, "root": t.root.hex(),
             "refs": list(refs), "refs32": [ref32(r).hex() for r in refs], "parents": [int(p) for p in parents],
             "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if out:
        os.makedirs(out, exist_ok=True)
        os.chmod(out, 0o700)
        _write_private(os.path.join(out, "book.jsonl"), "".join(json.dumps(e, sort_keys=True) + "\n" for e in book))
        _write_private(os.path.join(out, "batch.json"), json.dumps(batch, indent=1, sort_keys=True) + "\n")
    return batch, book


def load_batch(d: str) -> Tuple[dict, List[dict]]:
    with open(os.path.join(d, "batch.json")) as f:
        batch = json.load(f)
    if batch.get("format") != FORMAT:
        raise SystemExit("%s is not a %s folder" % (d, FORMAT))
    with open(os.path.join(d, "book.jsonl")) as f:
        book = [json.loads(x) for x in f if x.strip()]
    return batch, book


def prove(batch: dict, book: List[dict], code: str) -> dict:
    """A disclosure bundle for one object: its record, salt, leaf, index and audit path, and the batch
    (root, size, and its id on chain once committed). Whoever holds it can check the commitment."""
    e = next((x for x in book if x["object"] == code), None)
    if e is None:
        raise SystemExit("no object %s in this batch" % code)
    if not e.get("salt"):
        raise SystemExit("object %s was unlinked: its salt is gone, so nobody can prove the link" % code)
    t = Tree([bytes.fromhex(x["leaf"]) for x in book])
    if t.root.hex() != batch["root"]:
        raise SystemExit("the book does not give the batch's root")
    return {"format": "gl1seq-commit-proof/1", "record": e["record"], "salt": e["salt"], "leaf": e["leaf"], "index": e["index"],
            "path": [p.hex() for p in t.path(e["index"])], "root": batch["root"], "size": batch["size"], "schema": batch["schema"],
            "batch_id": batch.get("batch_id"), "registry": batch.get("registry"), "chain_id": batch.get("chain_id")}


def check(proof: dict) -> dict:
    """Offline: the record gives the leaf, the leaf and path give the root."""
    rh = record_hash(proof["record"])
    leaf = leaf_of(bytes.fromhex(proof["salt"]), rh)
    ok_leaf = leaf.hex() == proof["leaf"]
    ok_path = inclusion(bytes.fromhex(proof["root"]), int(proof["size"]), leaf, int(proof["index"]), [bytes.fromhex(p) for p in proof["path"]])
    return {"record_gives_leaf": ok_leaf, "leaf_in_root": ok_path, "ok": ok_leaf and ok_path}


def unlink(d: str, code: str) -> str:
    """Destroy an object's salt (and its record) in the book: the commitment can no longer be tied to
    the data. Returns the leaf, which `withdraw` can mark on chain."""
    batch, book = load_batch(d)
    e = next((x for x in book if x["object"] == code), None)
    if e is None:
        raise SystemExit("no object %s in this batch" % code)
    e["salt"], e["record"], e["unlinked"] = None, None, time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    _write_private(os.path.join(d, "book.jsonl"), "".join(json.dumps(x, sort_keys=True) + "\n" for x in book))
    return e["leaf"]


# ------------------------------------------------------------------------------ ABI (the few calls)
def selector(sig: str) -> bytes:
    return keccak256(sig.encode())[:4]


def _u(x: int) -> bytes:
    return int(x).to_bytes(32, "big")


def abi_encode(types: Sequence[str], values: Sequence) -> bytes:
    """ABI encoding for uint, bytes32, address, string and arrays of uint/bytes32 (what the client calls)."""
    head, tail = [], []
    dyn = lambda t: t == "string" or t.endswith("[]")  # noqa: E731
    off = 32 * len(types)
    for t, v in zip(types, values):
        if not dyn(t):
            if t == "bytes32":
                b = bytes(v)
                head.append(b.ljust(32, b"\0")[:32])
            elif t == "address":
                head.append(bytes(12) + bytes.fromhex(v[2:] if v.startswith("0x") else v))
            else:
                head.append(_u(v))
            continue
        head.append(_u(off + sum(len(x) for x in tail)))
        if t == "string":
            b = v.encode("utf-8")
            enc = _u(len(b)) + b + bytes((32 - len(b) % 32) % 32)
        else:
            et = t[:-2]
            enc = _u(len(v)) + b"".join(bytes(x).ljust(32, b"\0") if et == "bytes32" else _u(x) for x in v)
        tail.append(enc)
    return b"".join(head) + b"".join(tail)


def calldata(sig: str, *values) -> bytes:
    types = sig[sig.index("(") + 1:-1].split(",") if not sig.endswith("()") else []
    return selector(sig) + abi_encode(types, values)


SIG = {
    "register": "registerInstitution(string,string)",
    "commit": "commit(uint64,bytes32,uint64,bytes32,bytes32[],uint64[])",
    "revoke": "revoke(uint64,bytes32)",
    "withdraw": "withdraw(uint64,bytes32[])",
    "attest": "attest(uint64,bytes32)",
    "verify": "verify(uint64,bytes32,uint64,bytes32[])",
    "batchOfRoot": "batchOfRoot(bytes32)",
    "institutionCount": "institutionCount()",
    "operator": "setOperator(uint64,address,bool)",
    "transfer": "transferInstitution(uint64,address)",
    "accept": "acceptInstitution(uint64)",
}
REGISTERED = "0x" + keccak256(b"InstitutionRegistered(uint64,address,string,string)").hex()


# ------------------------------------------------------------------------------ chain
def _rpc(url: str):
    from gl1seq.chain import Rpc
    return Rpc(url)


def send(rpc, to: Optional[str], data: bytes, sender: str, key_file: Optional[str] = None, gas: int = 3_000_000) -> dict:
    """One transaction (`to` None deploys), its receipt once mined; raises when it reverts."""
    chain_id = int(rpc("eth_chainId"), 16)
    nonce = int(rpc("eth_getTransactionCount", sender, "pending"), 16)
    gas_price = int(rpc("eth_gasPrice"), 16)
    if key_file:
        try:
            from eth_account import Account          # optional dependency
        except ImportError as e:
            raise SystemExit("signing locally needs `pip install eth-account`; or use an account the node manages") from e
        with open(key_file) as f:
            acct = Account.from_key(f.read().strip())
        if acct.address.lower() != sender.lower():
            raise SystemExit("the key file's account is %s, not --from %s" % (acct.address, sender))
        tx = {"data": data, "gas": gas, "gasPrice": gas_price, "nonce": nonce, "chainId": chain_id}
        if to:
            tx["to"] = bytes.fromhex(to[2:])      # eth-account takes bytes, or only checksummed text
        signed = acct.sign_transaction(tx)
        raw = getattr(signed, "raw_transaction", None) or signed.rawTransaction
        h = rpc("eth_sendRawTransaction", "0x" + raw.hex())
    else:
        tx = {"from": sender, "data": "0x" + data.hex(), "gas": hex(gas), "gasPrice": hex(gas_price), "nonce": hex(nonce), "chainId": hex(chain_id)}
        if to:
            tx["to"] = to
        h = rpc("eth_sendTransaction", tx)
    for _ in range(600):
        r = rpc("eth_getTransactionReceipt", h)
        if r:
            if int(r["status"], 16) != 1:
                raise SystemExit("transaction %s reverted" % h)
            return dict(r, chain_id=chain_id)
        time.sleep(1)
    raise SystemExit("transaction %s was not mined in 10 minutes" % h)


def chain_verify(rpc, registry: str, batch_id: int, leaf: bytes, index: int, path: Sequence[bytes]) -> dict:
    out = rpc.call(registry, calldata(SIG["verify"], batch_id, leaf, index, list(path)))
    w = [int.from_bytes(out[i:i + 32], "big") for i in range(0, 128, 32)]
    return {"included": bool(w[0]), "current": bool(w[1]), "institution": w[2], "time": w[3]}


def _batch_id(rpc, registry: str, root: bytes) -> int:
    return int.from_bytes(rpc.call(registry, calldata(SIG["batchOfRoot"], root))[:32], "big")


# ------------------------------------------------------------------------------ command line
def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("batch")
    b.add_argument("--records", required=True)
    b.add_argument("--schema", required=True)
    b.add_argument("--ref", action="append", default=[])
    b.add_argument("--parent", action="append", type=int, default=[])
    b.add_argument("--out", required=True)
    p = sub.add_parser("prove")
    p.add_argument("--batch", required=True)
    p.add_argument("--object", required=True)
    p.add_argument("--out")
    c = sub.add_parser("check")
    c.add_argument("--proof", required=True)
    c.add_argument("--rpc")
    c.add_argument("--registry")
    u = sub.add_parser("unlink")
    u.add_argument("--batch", required=True)
    u.add_argument("--object", required=True)
    for name in ("deploy", "register", "commit", "withdraw", "revoke", "operator", "transfer", "accept", "attest"):
        s = sub.add_parser(name)
        s.add_argument("--rpc", required=True)
        s.add_argument("--from", dest="sender", required=True)
        s.add_argument("--key-file")
        if name != "deploy":
            s.add_argument("--registry", required=name not in ("commit", "withdraw", "revoke"))
        if name in ("operator", "transfer", "accept"):
            s.add_argument("--institution", type=int, required=True)
        if name == "operator":
            s.add_argument("--operator", required=True)
            s.add_argument("--disable", action="store_true")
        if name == "transfer":
            s.add_argument("--to", required=True)
        if name == "attest":
            s.add_argument("--batch-id", type=int, required=True)
            g = s.add_mutually_exclusive_group(required=True)
            g.add_argument("--statement", help="text whose keccak256 is recorded (keep the text)")
            g.add_argument("--statement-file", help="a file (an audit report) whose keccak256 is recorded")
        if name == "deploy":
            s.add_argument("--owner")
        if name == "register":
            s.add_argument("--name", required=True)
            s.add_argument("--meta", default="{}")
        if name in ("commit", "withdraw", "revoke"):
            s.add_argument("--batch", required=True)
        if name == "commit":
            s.add_argument("--institution", type=int, required=True)
        if name == "withdraw":
            s.add_argument("--leaf", action="append", required=True)
        if name == "revoke":
            s.add_argument("--reason", required=True)
    a = ap.parse_args(argv)

    if a.cmd == "batch":
        objs = []
        with open(a.records) as f:
            for n, line in enumerate(f, 1):
                if line.strip():
                    o = json.loads(line)
                    if not isinstance(o, dict) or "object" not in o or not isinstance(o.get("record"), dict):
                        raise SystemExit("%s line %d: expected {\"object\": CODE, \"record\": {...}}" % (a.records, n))
                    objs.append((str(o["object"]), o["record"]))
        batch, _ = build_batch(objs, a.schema, a.ref, a.parent, a.out)
        print(json.dumps({k: batch[k] for k in ("schema", "size", "root", "refs", "parents")}))
        return 0
    if a.cmd == "prove":
        batch, book = load_batch(a.batch)
        pr = prove(batch, book, a.object)
        text = json.dumps(pr, indent=1, sort_keys=True) + "\n"
        if a.out:
            _write_private(a.out, text)
            print(json.dumps({"object": a.object, "proof": a.out, "leaf": pr["leaf"], "batch_id": pr["batch_id"]}))
        else:
            sys.stdout.write(text)
        return 0
    if a.cmd == "check":
        with open(a.proof) as f:
            pr = json.load(f)
        res = check(pr)
        if a.rpc:
            reg = a.registry or pr.get("registry")
            if not reg or pr.get("batch_id") is None:
                raise SystemExit("an on-chain check needs the registry's address and the batch's id")
            res["chain"] = chain_verify(_rpc(a.rpc), reg, int(pr["batch_id"]), bytes.fromhex(pr["leaf"]), int(pr["index"]),
                                        [bytes.fromhex(x) for x in pr["path"]])
            res["ok"] = res["ok"] and res["chain"]["current"]
        print(json.dumps(res))
        return 0 if res["ok"] else 3
    if a.cmd == "unlink":
        leaf = unlink(a.batch, a.object)
        print(json.dumps({"object": a.object, "leaf": leaf, "unlinked": True}))
        return 0
    rpc = _rpc(a.rpc)
    if a.cmd == "deploy":
        with open(BUILD) as f:
            art = json.load(f)["contracts"]["GsqCommitments"]
        data = bytes.fromhex(art["bytecode"][2:]) + abi_encode(["address"], [a.owner or a.sender])
        r = send(rpc, None, data, a.sender, a.key_file, gas=4_000_000)
        print(json.dumps({"registry": r["contractAddress"], "tx": r["transactionHash"], "chain_id": r["chain_id"]}))
        return 0
    if a.cmd == "register":
        json.loads(a.meta)
        r = send(rpc, a.registry, calldata(SIG["register"], a.name, a.meta), a.sender, a.key_file)
        ids = [int(lg["topics"][1], 16) for lg in r.get("logs") or []
               if (lg.get("address") or "").lower() == a.registry.lower() and lg.get("topics")
               and lg["topics"][0].lower() == REGISTERED and int(lg["topics"][2], 16) == int(a.sender, 16)]
        if len(ids) != 1:
            raise SystemExit("the receipt of %s holds no registration of %s by %s" % (r["transactionHash"], a.registry, a.sender))
        print(json.dumps({"institution": ids[0], "name": a.name, "owner": a.sender, "tx": r["transactionHash"]}))
        return 0
    if a.cmd in ("operator", "transfer", "accept", "attest"):
        if a.cmd == "operator":
            data = calldata(SIG["operator"], a.institution, a.operator, not a.disable)
            what = {"institution": a.institution, "operator": a.operator, "enabled": not a.disable}
        elif a.cmd == "transfer":
            data = calldata(SIG["transfer"], a.institution, a.to)
            what = {"institution": a.institution, "pending_owner": a.to, "note": "the new owner takes it with accept"}
        elif a.cmd == "accept":
            data = calldata(SIG["accept"], a.institution)
            what = {"institution": a.institution, "owner": a.sender}
        else:
            if a.statement_file:
                with open(a.statement_file, "rb") as f:
                    st = keccak256(f.read())
            else:
                st = keccak256(a.statement.encode("utf-8"))
            data = calldata(SIG["attest"], a.batch_id, st)
            what = {"batch_id": a.batch_id, "attester": a.sender, "statement": "0x" + st.hex()}
        r = send(rpc, a.registry, data, a.sender, a.key_file)
        print(json.dumps(dict(what, tx=r["transactionHash"])))
        return 0
    batch, _ = load_batch(a.batch)
    reg = a.registry or batch.get("registry")
    if not reg:
        raise SystemExit("--registry is needed (this batch has not been committed)")
    if a.cmd == "commit":
        if batch.get("batch_id"):
            raise SystemExit("this batch is batch %s on %s already" % (batch["batch_id"], batch.get("registry")))
        root = bytes.fromhex(batch["root"])
        r = send(rpc, reg, calldata(SIG["commit"], a.institution, root, batch["size"], bytes.fromhex(batch["schema_id"]),
                                    [bytes.fromhex(x) for x in batch["refs32"]], batch["parents"]), a.sender, a.key_file)
        batch.update({"batch_id": _batch_id(rpc, reg, root), "registry": reg, "institution": a.institution,
                      "tx": r["transactionHash"], "chain_id": r["chain_id"]})
        _write_private(os.path.join(a.batch, "batch.json"), json.dumps(batch, indent=1, sort_keys=True) + "\n")
        print(json.dumps({"batch_id": batch["batch_id"], "tx": batch["tx"]}))
        return 0
    if not batch.get("batch_id"):
        raise SystemExit("this batch has not been committed")
    if a.cmd == "withdraw":
        r = send(rpc, reg, calldata(SIG["withdraw"], batch["batch_id"], [bytes.fromhex(x) for x in a.leaf]), a.sender, a.key_file)
        print(json.dumps({"withdrawn": a.leaf, "tx": r["transactionHash"]}))
        return 0
    if a.cmd == "revoke":
        r = send(rpc, reg, calldata(SIG["revoke"], batch["batch_id"], keccak256(a.reason.encode("utf-8"))), a.sender, a.key_file)
        print(json.dumps({"revoked": batch["batch_id"], "reason": a.reason, "tx": r["transactionHash"]}))
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
