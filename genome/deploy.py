#!/usr/bin/env python3
"""Deploy the genome contracts, write a prepared genome to them, and check the chain against it.

    python3 -I genome/deploy.py deploy --rpc URL --from 0xADDR [--key-file FILE] [--gas-price-gwei 50]
    python3 -I genome/deploy.py push   --rpc URL --from 0xADDR [--key-file FILE] [--gas-price-gwei 50] --out OUT --store 0x.. --registry 0x..
                                       [--max-tx-bytes 384000]
    python3 -I genome/deploy.py verify --rpc URL --out OUT --store 0x.. --registry 0x.. [--codes N] [--jobs 8]

`deploy` sends GenomeStore and GenomeRegistry(store) as compiled in
contracts/build/GenomeContracts.json (contracts/compile.py; tests check it is what solc makes of
the sources). `push` sends the calls of OUT/plan.jsonl (gl1seq.genome.prepare) in order, each
object batch rebuilt from OUT/genome.gsqpack and checked against the plan; before each call it asks
the chain what is already there and leaves that out, so an interrupted push is simply run again.
`verify` reads the chain back: every object's word (length, level, family, data contract at its
CREATE2 address), the code of N objects (all with --codes all), the registered sequences and the
registry's entries, and compares them with the pack.

5.11.14: `push` sends each call's objects in transactions of at most --max-tx-bytes of call data
(default 384,000 bytes); a transaction that the endpoint or the node refuses for its size, gas or fee
is split, the limit lowered to three quarters of its call data for it and every later one. An
endpoint that fails for a moment is asked again: a read after a pause, a signed transaction as the
same bytes (which the chain takes once at most). A push first waits until the account has no pending
transaction, and two pushes of one folder do not run at once. `verify` reads the data contracts'
code --jobs at a time.

Transactions are signed by the node for an account it manages (eth_sendTransaction), or locally with
--key-file (a file that holds the hex private key; needs the optional `eth-account` package). Keys
are never read from the command line. Transactions go at the node's eth_gasPrice, or at exactly
--gas-price-gwei (none is sent while the base fee is above it; run again later to go on). Before
sending, the plan's calls, gas, cost in L1 and chain are shown and the word `yes` is asked for (--yes
skips the question); afterwards the fees paid are reported from the receipts. Only public genomes may be written: chain
state cannot be erased.
"""
from __future__ import annotations

import argparse
import http.client
import json
import os
import re
import sys
import threading
import time
import urllib.error
from concurrent.futures import ThreadPoolExecutor

try:
    import fcntl
except ImportError:                                   # pragma: no cover  (Windows: pushes are not locked)
    fcntl = None

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from gl1seq.chain import Rpc                          # noqa: E402
from gl1seq.genome import onchain as OC               # noqa: E402
from gl1seq.genome.pack import Pack                   # noqa: E402
from gl1seq.hashing import K                          # noqa: E402

ARTIFACT = os.path.join(HERE, "contracts", "build", "GenomeContracts.json")
DEPLOY_GAS = 3_408_253          # GenomeStore and GenomeRegistry as built, measured (tests/test_genome_deploy.py)
# 5.11.14: what one transaction of a push carries. A plan's object calls hold up to 900 kB of call
# data (gl1seq.genome.prepare), and a transaction travels as hex, twice its size; GenesisL1's JSON-RPC
# endpoint refused the chr21 pilot's first with HTTP 413. A push sends each call's objects in
# transactions of at most --max-tx-bytes of call data, and when the endpoint or the node refuses one
# for its size (a proxy, CometBFT's mempool), its gas or its fee (Ethermint's txfee-cap), splits it and
# cuts the limit to three quarters of the refused transaction's call data for every later one.
DEFAULT_TX_BYTES = 384_000
TOO_LARGE = re.compile(r"too large|too big|oversized|exceeds the configured cap|exceeds block gas limit|"
                       r"is greater than max gas|max(imum)? (tx |transaction )?size|size limit", re.I)
# 5.11.14: an endpoint that fails for a moment is asked again: a read after a pause; a signed
# transaction as the same bytes, which the chain takes once at most (a later try is told that it is
# known, or that its nonce is used)
RETRY_SLEEPS = (2, 4, 8, 15, 30, 30, 30, 30, 30)      # seconds between tries: about 3 minutes in all
POLL = 1.0                                            # seconds between receipt polls
TRANSIENT_HTTP = {408, 425, 429, 500, 502, 503, 504, 520, 521, 522, 523, 524}
TRANSIENT_RPC = re.compile(r"rate limit|too many requests|try again|temporar|timed? ?out|deadline exceeded|unavailable|"
                           r"busy|mempool is full|header not found|connection reset", re.I)
KNOWN_TX = re.compile(r"already in (the )?mempool|already exists in cache|already known|known transaction", re.I)
NONCE_USED = re.compile(r"invalid nonce|nonce too (low|high)|invalid sequence|account sequence mismatch|"
                        r"incorrect account sequence", re.I)
READS = frozenset({"eth_chainId", "eth_blockNumber", "eth_getBlockByNumber", "eth_gasPrice", "eth_getTransactionCount",
                   "eth_getTransactionReceipt", "eth_getTransactionByHash", "eth_call", "eth_getCode", "eth_getBalance"})
STOPPED = ("the endpoint failed while taking a transaction (%s), which it may have taken; nothing more sent. Run the same "
           "command again: it waits for this account's pending transactions, then goes on where it stopped. If it stops "
           "here again, an endpoint may be dropping large requests: try smaller transactions (--max-tx-bytes 100000; "
           "MAXTX=100000 for genome/pilot_chr21.sh)")


class TooLarge(Exception):
    """The endpoint or the node refused a transaction for its size, gas or fee (nothing was taken)."""


class EndpointDown(Exception):
    """The endpoint failed every time it was asked, for minutes."""


def say(text: str) -> None:
    print(text, flush=True)


NOTES = {"last": 0.0, "quiet": 0}
NOTES_LOCK = threading.Lock()


def note(text: str) -> None:
    """A read asked again, said at most every 30 s (the others counted): a busy endpoint answering many
    reads with HTTP 429 does not fill the screen."""
    with NOTES_LOCK:
        now = time.time()
        if now - NOTES["last"] < 30:
            NOTES["quiet"] += 1
            return
        more, NOTES["last"], NOTES["quiet"] = NOTES["quiet"], now, 0
    say(text + ("; %d more reads were asked again since the last such line" % more if more else ""))


def brief(e: BaseException) -> str:
    return ((str(e) or type(e).__name__).splitlines() or [type(e).__name__])[0][:240]


def closed(e: BaseException) -> BaseException:
    """An HTTP error holds the endpoint's answer open: close it (it is not read)."""
    if isinstance(e, urllib.error.HTTPError):
        e.close()
    return e


def transient(e: BaseException) -> bool:
    """A failure of the network or the endpoint that asking again may get past."""
    if isinstance(e, urllib.error.HTTPError):
        return e.code in TRANSIENT_HTTP
    if isinstance(e, (OSError, http.client.HTTPException, json.JSONDecodeError)):
        return True               # unreachable, reset, timed out, an answer cut short or not JSON
    return isinstance(e, RuntimeError) and bool(TRANSIENT_RPC.search(str(e)))


def size_refusal(e: BaseException) -> None:
    """Raise TooLarge when `e` refuses a transaction for its size, gas or fee."""
    if isinstance(e, urllib.error.HTTPError) and e.code == 413:
        raise TooLarge("HTTP 413 from the endpoint") from e
    if isinstance(e, RuntimeError) and TOO_LARGE.search(str(e)) and "insufficient funds" not in str(e).lower():
        raise TooLarge(brief(e)) from e


class PatientRpc(Rpc):
    """Rpc whose reads are asked again, after a pause, when the endpoint fails for a moment (5.11.14)."""

    def __call__(self, method: str, *params):
        if method not in READS:
            return Rpc.__call__(self, method, *params)
        for pause in RETRY_SLEEPS + (None,):
            try:
                return Rpc.__call__(self, method, *params)
            except Exception as e:
                if not transient(closed(e)):
                    raise
                if pause is None:
                    raise EndpointDown("%s: %s" % (method, brief(e))) from e
                note("     the endpoint did not answer %s (%s); asking again in %g s" % (method, brief(e), pause))
                time.sleep(pause)


# ----------------------------------------------------------------------------- ABI reads (no dependencies)
def _word(b: bytes, i: int) -> int:
    return int.from_bytes(b[32 * i:32 * i + 32], "big")


def dec_uint(b: bytes) -> int:
    return _word(b, 0)


def dec_address(b: bytes) -> str:
    return "0x" + b[12:32].hex()


def dec_uint_array(b: bytes) -> list:
    off = _word(b, 0) // 32
    n = _word(b, off)
    return [_word(b, off + 1 + i) for i in range(n)]


def dec_seq_array(b: bytes) -> list:
    """(uint8,uint64,bytes32)[]: static tuples, three words each."""
    off = _word(b, 0) // 32
    n = _word(b, off)
    return [(_word(b, off + 1 + 3 * i), _word(b, off + 2 + 3 * i), b[32 * (off + 3 + 3 * i):32 * (off + 4 + 3 * i)]) for i in range(n)]


def dec_string_at(b: bytes, base: int) -> str:
    n = int.from_bytes(b[base:base + 32], "big")
    return b[base + 32:base + 32 + n].decode()


def _dec_entry_at(b: bytes, t: int, assembly: bool) -> dict:
    """An Assembly or a Genome tuple whose head starts at byte t (its strings' offsets are from t)."""
    w = lambda k: b[t + 32 * k:t + 32 * k + 32]
    if assembly:
        return {"id": "0x" + w(0).hex(), "top": "0x" + w(1).hex(), "count": int.from_bytes(w(2), "big"),
                "layers_top": "0x" + w(3).hex(), "layers_count": int.from_bytes(w(4), "big"), "curator": "0x" + w(5)[12:].hex(),
                "time": int.from_bytes(w(6), "big"), "status": int.from_bytes(w(7), "big"),
                "name": dec_string_at(b, t + int.from_bytes(w(8), "big")), "meta": dec_string_at(b, t + int.from_bytes(w(9), "big"))}
    return {"id": "0x" + w(0).hex(), "assembly_id": "0x" + w(1).hex(), "top": "0x" + w(2).hex(), "count": int.from_bytes(w(3), "big"),
            "curator": "0x" + w(4)[12:].hex(), "time": int.from_bytes(w(5), "big"), "status": int.from_bytes(w(6), "big"),
            "name": dec_string_at(b, t + int.from_bytes(w(7), "big")), "meta": dec_string_at(b, t + int.from_bytes(w(8), "big"))}


def dec_entries(b: bytes, assembly: bool) -> list:
    """Assembly[] or Genome[] of assembliesPage / genomesPage (dynamic tuples)."""
    off = _word(b, 0)
    n = int.from_bytes(b[off:off + 32], "big")
    return [_dec_entry_at(b, off + 32 + int.from_bytes(b[off + 32 + 32 * i:off + 64 + 32 * i], "big"), assembly) for i in range(n)]


def entry_of(rpc: Rpc, registry: str, assembly: bool, eid: bytes):
    """The registry's assembly or genome under id `eid`, or None: one lookup, however long the lists."""
    index = dec_uint(rpc.call(registry, OC.calldata("assemblyIndex(bytes32)" if assembly else "genomeIndex(bytes32)", eid)))
    if not index:
        return None
    b = rpc.call(registry, OC.calldata("assemblyAt(uint256)" if assembly else "genomeAt(uint256)", index - 1))
    return _dec_entry_at(b, _word(b, 0), assembly)


ENTRY_FIELDS = {True: ("top", "count", "layers_top", "layers_count", "status", "name", "meta"),
                False: ("assembly_id", "top", "count", "status", "name", "meta")}


def entry_differences(want: dict, got: dict, assembly: bool) -> list:
    """The fields in which the registry's entry differs from the pack's: [(field, pack, chain)]."""
    norm = lambda v: v.lower() if isinstance(v, str) and v.startswith("0x") else v
    return [(k, want[k], got[k]) for k in ENTRY_FIELDS[assembly] if norm(want[k]) != norm(got[k])]


# ----------------------------------------------------------------------------- sending
class Sender:
    def __init__(self, rpc: Rpc, sender: str, key_file: str = None, price_gwei: float = None,
                 max_tx_bytes: int = DEFAULT_TX_BYTES):
        self.rpc, self.sender = rpc, sender.lower()
        self.max_tx_bytes = max(1, int(max_tx_bytes))
        self.next_nonce = 0             # 5.11.14: the next nonce is never below this (an endpoint behind a balancer may lag)
        self.chain_id = int(rpc("eth_chainId"), 16)
        blk = rpc("eth_getBlockByNumber", "latest", False) or {}
        self.block_gas = int(blk["gasLimit"], 16) if blk.get("gasLimit") else 1_000_000_000
        # --gas-price-gwei: every transaction at exactly this price (none is sent while the base fee is
        # above it); without it, the node's eth_gasPrice, which may include a tip over the base fee
        self.fixed_price = int(round(price_gwei * 1e9)) if price_gwei else None
        self.spent_wei, self.gas_used = 0, 0
        self.acct = None
        if key_file:
            try:
                from eth_account import Account          # optional dependency
            except ImportError as e:
                raise SystemExit("signing locally needs `pip install eth-account`, or use an account the node manages") from e
            with open(key_file) as f:
                self.acct = Account.from_key(f.read().strip())
            if self.acct.address.lower() != self.sender:
                raise SystemExit("the key in %s is for %s, not %s" % (key_file, self.acct.address, sender))

    def base_fee(self) -> int:
        blk = self.rpc("eth_getBlockByNumber", "latest", False) or {}
        return int(blk["baseFeePerGas"], 16) if blk.get("baseFeePerGas") else 0

    def price(self) -> int:
        """The gas price the next transaction is sent at (wei)."""
        if self.fixed_price is None:
            return int(self.rpc("eth_gasPrice"), 16)
        base = self.base_fee()
        if base > self.fixed_price:
            raise SystemExit("the base fee is %.4g gwei, above --gas-price-gwei %.4g: nothing more sent. Run the same "
                             "command again later (it goes on where it stopped) or with a higher price."
                             % (base / 1e9, self.fixed_price / 1e9))
        return self.fixed_price

    def block_time(self, span: int = 500):
        """The chain's mean block time over its last `span` blocks (seconds), or None."""
        try:
            top = self.rpc("eth_getBlockByNumber", "latest", False)
            n = int(top["number"], 16)
            old = self.rpc("eth_getBlockByNumber", hex(max(0, n - span)), False)
            blocks, dt = n - int(old["number"], 16), int(top["timestamp"], 16) - int(old["timestamp"], 16)
            return dt / blocks if blocks > 0 and dt > 0 else None
        except Exception:
            return None

    def wait_pending(self, limit: float = 900) -> None:
        """Wait until the account has no pending transaction: a push asks the chain what it holds before
        each call, and what a stopped push left pending would otherwise be sent again (5.11.14)."""
        end, said = time.time() + limit, False
        while True:
            latest = int(self.rpc("eth_getTransactionCount", self.sender, "latest"), 16)
            pending = int(self.rpc("eth_getTransactionCount", self.sender, "pending"), 16)
            if pending <= latest:
                return
            if not said:
                say("%d transaction(s) of %s pending: waiting until they are mined" % (pending - latest, self.sender))
                said = True
            if time.time() > end:
                raise SystemExit("transactions of %s still pending after %d minutes: nothing sent. Run the same command "
                                 "again later" % (self.sender, limit // 60))
            time.sleep(5 * POLL)

    def send(self, to, data: bytes, gas: int) -> dict:
        gas = min(int(gas * 1.2) + 50_000, self.block_gas)
        price = self.price()
        if self.acct is None:
            tx = {"from": self.sender, "data": "0x" + data.hex(), "gas": hex(gas), "gasPrice": hex(price)}
            if to:
                tx["to"] = to
            try:
                h = self.rpc("eth_sendTransaction", tx)
            except Exception as e:
                size_refusal(closed(e))
                if transient(e):
                    raise SystemExit(STOPPED % brief(e)) from e
                raise
            return self._receipt(h, price)
        nonce = max(int(self.rpc("eth_getTransactionCount", self.sender, "pending"), 16), self.next_nonce)
        tx = {"data": data, "gas": gas, "gasPrice": price, "nonce": nonce, "chainId": self.chain_id}
        if to:
            tx["to"] = bytes.fromhex(to[2:])      # eth-account takes bytes, or only checksummed text
        signed = self.acct.sign_transaction(tx)
        raw = bytes(getattr(signed, "raw_transaction", None) or signed.rawTransaction)
        h = "0x" + bytes(signed.hash).hex()
        if self._send_raw("0x" + raw.hex(), h) == "nonce used":
            # an earlier try was taken and mined (its receipt comes now), or another transaction took the nonce
            r = self._receipt(h, price, 120, "nonce %d of %s was taken by another transaction: is something else sending "
                              "from this account? Nothing more sent" % (nonce, self.sender))
        else:
            r = self._receipt(h, price)
        self.next_nonce = nonce + 1
        return r

    def _send_raw(self, raw: str, h: str) -> str:
        """eth_sendRawTransaction; when the endpoint fails for a moment, the same bytes again (5.11.14).
        The chain takes a signed transaction once at most, so a try that it took without answering is not
        sent twice: a later try is told that the transaction is known, or that its nonce is used."""
        failed = None
        for pause in RETRY_SLEEPS + (None,):
            try:
                self.rpc("eth_sendRawTransaction", raw)
                return "sent"
            except Exception as e:
                closed(e)
                if isinstance(e, RuntimeError) and KNOWN_TX.search(str(e)):
                    return "known"                       # taken by an earlier try
                if isinstance(e, RuntimeError) and NONCE_USED.search(str(e)):
                    if failed is not None:
                        return "nonce used"
                    raise SystemExit("the chain refused the transaction's nonce (%s): is something else sending from %s? "
                                     "Nothing more sent; run the same command again" % (brief(e), self.sender)) from e
                if failed is None:
                    size_refusal(e)                      # nothing was taken: the caller splits the transaction
                if pause is None or not transient(e):
                    if failed is not None:
                        raise SystemExit(STOPPED % brief(e)) from e
                    raise
                failed = e
                say("     the endpoint failed while taking %s (%s); the same transaction again in %g s (it is taken once "
                    "at most)" % (h, brief(e), pause))
                time.sleep(pause)

    def _receipt(self, h: str, price: int, limit: float = 1200, why: str = None) -> dict:
        end = time.time() + limit
        while True:
            r = self.rpc("eth_getTransactionReceipt", h)
            if r:
                used = int(r["gasUsed"], 16)
                paid = int(r["effectiveGasPrice"], 16) if r.get("effectiveGasPrice") else price
                self.gas_used += used
                self.spent_wei += used * paid
                r["_paid_wei"] = used * paid
                if int(r["status"], 16) != 1:
                    raise SystemExit("transaction %s reverted" % h)
                return r
            if time.time() > end:
                raise SystemExit(why or "no receipt for %s after %d minutes; it may still be mined. Run the same command "
                                 "again later: it waits for this account's pending transactions, then goes on" % (h, limit // 60))
            time.sleep(POLL)


def confirm(text: str, yes: bool) -> None:
    print(text)
    if yes:
        return
    if input("Type yes to send: ").strip() != "yes":
        raise SystemExit("nothing sent")


# ----------------------------------------------------------------------------- commands
def cmd_deploy(a) -> int:
    with open(ARTIFACT) as f:
        art = json.load(f)["contracts"]
    rpc = PatientRpc(a.rpc)
    s = Sender(rpc, a.sender, a.key_file, a.gas_price_gwei)
    p = s.price()
    confirm("Deploy GenomeStore (%d bytes) and GenomeRegistry (%d bytes) from %s on chain %d, at %.4g gwei: "
            "about %.1f million gas, %.3f L1." % (
                art["GenomeStore"]["runtime_bytes"], art["GenomeRegistry"]["runtime_bytes"], a.sender, s.chain_id,
                p / 1e9, DEPLOY_GAS / 1e6, DEPLOY_GAS * p / 1e18), a.yes)
    r1 = s.send(None, bytes.fromhex(art["GenomeStore"]["bytecode"][2:]), 3_000_000)
    store = r1["contractAddress"]
    init = bytes.fromhex(art["GenomeRegistry"]["bytecode"][2:]) + bytes(12) + bytes.fromhex(store[2:])
    r2 = s.send(None, init, 5_000_000)
    registry = r2["contractAddress"]
    got = dec_address(rpc.call(registry, OC.selector("store()")))
    if got.lower() != store.lower():
        raise SystemExit("the registry points at %s, not the store %s" % (got, store))
    print(json.dumps({"chain_id": s.chain_id, "store": store, "registry": registry, "deployer": a.sender,
                      "gas_used": s.gas_used, "paid_L1": s.spent_wei / 1e18}, indent=1))
    return 0


def _stored(rpc: Rpc, store: str, ids: list) -> list:
    out = []
    for i in range(0, len(ids), 200):
        out += dec_uint_array(rpc.call(store, OC.calldata("infoMany(bytes32[])", ids[i:i + 200])))
    return out


def cmd_push(a) -> int:
    with open(os.path.join(a.out, "push.lock"), "a") as lock:     # held until the push ends (5.11.14)
        try:
            if fcntl is not None:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise SystemExit("another push of %s is running: let it finish, or stop it (by its PID) and run this again" % a.out)
        return _push(a)


def _push(a) -> int:
    rpc = PatientRpc(a.rpc)
    s = Sender(rpc, a.sender, a.key_file, a.gas_price_gwei, a.max_tx_bytes)
    p = s.price()
    pack = Pack(os.path.join(a.out, "genome.gsqpack"))
    with open(os.path.join(a.out, "plan.jsonl")) as f:
        plan = [json.loads(x) for x in f]
    gas = sum(x["gas"] for x in plan)
    ntx, bt = plan_transactions(plan, pack, s.max_tx_bytes), s.block_time()
    confirm("Send %d calls (%d objects, %.1f MB, about %.2f billion gas) from %s to GenomeStore %s and GenomeRegistry %s on chain %d,\n"
            "in about %d transactions of at most %s bytes of call data each (smaller if the endpoint refuses one)%s.\n"
            "At %.4g gwei that is about %.1f L1 if nothing is on chain yet (what is there already is left out).\n"
            "Only public, open-consent genomes may be written: chain state cannot be erased." % (
                len(plan), len(pack), pack.header["object_bytes"] / 1e6, gas / 1e9, a.sender, a.store, a.registry, s.chain_id,
                ntx, format(s.max_tx_bytes, ","), "; one a block, about %.0f minutes at %.1f s a block" % (ntx * bt / 60, bt) if bt else "",
                p / 1e9, gas * p / 1e18), a.yes)
    with open(os.path.join(a.out, "push.log"), "a") as log:
        try:
            s.wait_pending()
            _push_calls(a, rpc, s, pack, plan, log)
        finally:
            pack.close()
            print("sent this run: %d gas, %.4f L1 in fees" % (s.gas_used, s.spent_wei / 1e18), flush=True)
    print("done: verify with  python3 -I genome/deploy.py verify --rpc %s --out %s --store %s --registry %s" % (a.rpc, a.out, a.store, a.registry))
    return 0


def _push_calls(a, rpc, s, pack, plan, log) -> None:
    t0 = time.time()
    for k, line in enumerate(plan):
        fn = line["fn"]
        to = a.store if line["to"] == "store" else a.registry
        if "ids" in line:
            ids = [bytes.fromhex(i[2:]) for i in line["ids"]]
            items = [pack.get(i) for i in ids]                       # each checked against its id
            full = OC.calldata(OC.SIG[fn], items)
            if K(full).hex() != line["calldata_keccak"][2:]:
                raise SystemExit("call %d: the pack does not give the plan's calldata" % k)
            words = _stored(rpc, a.store, ids)
            todo = [x for x, w in zip(items, words) if w == 0]
            if not todo:
                print("%4d/%d %-18s already stored" % (k + 1, len(plan), fn), flush=True)
                continue
            _send_objects(s, to, fn, todo, k, len(plan), log, t0)
            continue
        args = line["args"]
        if fn == "registerSequences":
            tops = [bytes.fromhex(t[2:]) for t in args[1]]
            sid_of = {x[3].lower(): bytes.fromhex(x[0][2:]) for x in pack.header["sequences"]}
            rows = dec_seq_array(rpc.call(a.registry, OC.calldata("sequencesOf(bytes32[])", [sid_of["0x" + t.hex()] for t in tops])))
            todo = [(p, t) for p, t, (_, _, top) in zip(args[0], tops, rows) if top == bytes(32)]
            if not todo:
                print("%4d/%d %-18s already registered" % (k + 1, len(plan), fn), flush=True)
                continue
            data = OC.calldata(OC.SIG[fn], [p for p, _ in todo], [t for _, t in todo])
        else:
            conv = [bytes.fromhex(x[2:]) if isinstance(x, str) and x.startswith("0x") and len(x) == 66 else x for x in args]
            assembly = fn == "addAssembly"
            eid = _rtree_id(rpc, a.store, 1 if assembly else 6, conv[0] if assembly else conv[1])
            got = entry_of(rpc, a.registry, assembly, eid)
            if got is not None:
                _existing_entry(a, rpc, s, k, len(plan), fn, conv, eid, got, log)
                continue
            data = OC.calldata(OC.SIG[fn], *conv)
        try:
            r = s.send(to, data, line["gas"])
        except TooLarge as e:
            raise SystemExit("call %d (%s, %s bytes of call data) refused: %s. Nothing more sent; use an endpoint that "
                             "takes it (--rpc)" % (k + 1, fn, format(len(data), ","), e)) from e
        log.write(json.dumps({"call": k, "fn": fn, "tx": r["transactionHash"], "gas_used": int(r["gasUsed"], 16),
                              "paid_wei": r["_paid_wei"]}) + "\n")
        log.flush()
        print("%4d/%d %-18s %s gas %s (%.0f s)" % (k + 1, len(plan), fn, r["transactionHash"], int(r["gasUsed"], 16), time.time() - t0), flush=True)


def chunk_counts(sizes: list, max_bytes: int) -> list:
    """How many consecutive objects of these sizes each transaction takes: as many as fit in `max_bytes`
    of call data (`fn(bytes[])`: a selector, an offset and a count, and for each object an offset, a
    length and its bytes padded to 32), an object alone when it does not fit (5.11.14). Order is kept:
    a call's nodes need only nodes sent before them."""
    out, count, size = [], 0, 4 + 64
    for n in sizes:
        add = 64 + (n + 31) // 32 * 32
        if count and size + add > max_bytes:
            out.append(count)
            count, size = 0, 4 + 64
        count += 1
        size += add
    if count:
        out.append(count)
    return out


def plan_transactions(plan: list, pack: Pack, max_bytes: int) -> int:
    """The transactions a push of the whole plan sends at this limit, if none is refused."""
    return sum(len(chunk_counts([pack.index[bytes.fromhex(i[2:])][1] for i in x["ids"]], max_bytes)) if "ids" in x else 1
               for x in plan)


def _send_objects(s: Sender, to: str, fn: str, todo: list, k: int, n: int, log, t0: float) -> None:
    """One plan call's objects that the chain lacks, in transactions of at most s.max_tx_bytes of call
    data. A transaction refused for its size, gas or fee is split: the limit becomes three quarters of
    its call data for it and every later one (5.11.14)."""
    i, part = 0, 0
    while i < len(todo):
        m = chunk_counts([len(x) for x in todo[i:]], s.max_tx_bytes)[0]
        chunk = todo[i:i + m]
        data = OC.calldata(OC.SIG[fn], chunk)
        g = OC.GAS_CALL_BASE + OC.calldata_gas(data) + sum(OC.object_gas(fn, x) for x in chunk)
        try:
            r = s.send(to, data, g)
        except TooLarge as e:
            if m == 1:
                raise SystemExit("call %d: one object (%s bytes of call data) refused: %s. Nothing more sent; use an endpoint "
                                 "that takes it (--rpc)" % (k + 1, format(len(data), ","), e))
            s.max_tx_bytes = len(data) * 3 // 4
            say("     %s bytes of call data refused (%s); from now on at most %s bytes a transaction"
                % (format(len(data), ","), e, format(s.max_tx_bytes, ",")))
            continue
        i += m
        part += 1
        log.write(json.dumps({"call": k, "part": part, "fn": fn, "objects": m, "bytes": len(data),
                              "tx": r["transactionHash"], "gas_used": int(r["gasUsed"], 16), "paid_wei": r["_paid_wei"]}) + "\n")
        log.flush()
        print("%4d/%d %-18s %s gas %s (%d objects, %.0f kB; %.0f s)" % (
            k + 1, n, fn, r["transactionHash"], int(r["gasUsed"], 16), m, len(data) / 1000, time.time() - t0), flush=True)


def _existing_entry(a, rpc, s, k, n, fn, conv, eid, got, log) -> None:
    """An entry the registry holds already: its records are fixed, so a different name, metadata or
    assembly stops the push; different layers are set again (by its curator or the owner); a status
    other than active is reported and left as its curator set it."""
    if fn == "addAssembly":
        top, layers_top, name, meta = conv
        fixed = [("name", name, got["name"]), ("meta", meta, got["meta"])]
    else:
        assembly_id, top, name, meta = conv
        fixed = [("assembly_id", "0x" + assembly_id.hex(), got["assembly_id"]), ("name", name, got["name"]), ("meta", meta, got["meta"])]
    diff = [(f, w, g) for f, w, g in fixed if (w.lower() if f == "assembly_id" else w) != g]
    if diff:
        raise SystemExit("call %d: %s %s is in the registry already, with another %s; an entry's records are fixed once added"
                         % (k + 1, "assembly" if fn == "addAssembly" else "genome", "0x" + eid.hex(), ", ".join(f for f, _, _ in diff)))
    if got["status"] != 0:
        print("%4d/%d %-18s already there, %s (left as its curator set it)" % (
            k + 1, n, fn, {1: "withdrawn", 2: "superseded"}.get(got["status"], "status %d" % got["status"])), flush=True)
    if fn == "addAssembly" and got["layers_top"].lower() != "0x" + layers_top.hex():
        owner = dec_address(rpc.call(a.registry, OC.selector("owner()")))
        if s.sender not in (got["curator"].lower(), owner.lower()):
            raise SystemExit("call %d: assembly %s has other layers in the registry (%s); only its curator %s or the owner %s can set them"
                             % (k + 1, "0x" + eid.hex(), got["layers_top"], got["curator"], owner))
        c = OC.call_set_layers(eid, layers_top)
        r = s.send(a.registry, c.calldata, c.gas)
        log.write(json.dumps({"call": k, "fn": "setLayers", "tx": r["transactionHash"], "gas_used": int(r["gasUsed"], 16)}) + "\n")
        log.flush()
        print("%4d/%d %-18s already there; its layers set to the pack's: %s gas %s" % (
            k + 1, n, fn, r["transactionHash"], int(r["gasUsed"], 16)), flush=True)
        return
    print("%4d/%d %-18s already there" % (k + 1, n, fn), flush=True)


def _rtree_id(rpc: Rpc, store: str, kind: int, top: bytes) -> bytes:
    return rpc.call(store, OC.calldata("rtreeId(uint8,bytes32)", kind, top))[:32]


def cmd_verify(a) -> int:
    rpc = PatientRpc(a.rpc)
    pack = Pack(os.path.join(a.out, "genome.gsqpack"))
    try:
        return _verify(a, rpc, pack)
    finally:
        pack.close()


def _verify(a, rpc, pack) -> int:
    store_b = bytes.fromhex(a.store[2:])
    ids = list(pack.index)
    words = _stored(rpc, a.store, ids)
    bad = 0
    sample = len(ids) if a.codes == "all" else min(len(ids), int(a.codes))
    step = max(1, len(ids) // max(1, sample))
    read = []                                   # (object id, data contract address): the codes to read
    for n, (oid, w) in enumerate(zip(ids, words)):
        off, ln, lvl, fam = pack.index[oid]
        data = pack.get(oid)
        length = OC.leaf_frame(data)[0] if lvl == 0 and fam != OC.FAM_REC else (OC.page_frame(data)[0] if lvl == 0 else
                                                                             sum(int.from_bytes(data[3 + 40 * j:11 + 40 * j], "big") for j in range(data[2])))
        addr = OC.create2_address(store_b, oid, OC.init_code(data))
        want = int.from_bytes(addr, "big") | (length << 160) | (lvl << 224) | (fam << 232)
        if w != want:
            bad += 1
            print("object %s: word %x, expected %x" % (oid.hex(), w, want))
            continue
        if n % step == 0:
            read.append((oid, addr))
    bad += _check_codes(a.rpc, pack, read, a.jobs)
    seqs = pack.header["sequences"]
    rows = []
    for i in range(0, len(seqs), 200):
        rows += dec_seq_array(rpc.call(a.registry, OC.calldata("sequencesOf(bytes32[])", [bytes.fromhex(x[0][2:]) for x in seqs[i:i + 200]])))
    for x, (p, n, top) in zip(seqs, rows):
        if (p, n, "0x" + top.hex()) != (x[1], x[2], x[3].lower()):
            bad += 1
            print("sequence %s is not registered as in the pack" % x[0])
    for assembly, kind in ((True, "assembly"), (False, "genome")):
        for e in pack.header["assemblies" if assembly else "genomes"]:
            g = entry_of(rpc, a.registry, assembly, bytes.fromhex(e["id"][2:]))
            if g is None:
                bad += 1
                print("%s %s (%s) is not in the registry" % (kind, e["name"], e["id"]))
                continue
            for f, w, got in entry_differences(e, g, assembly):
                bad += 1
                print("%s %s (%s): %s is %r on chain, %r in the pack" % (kind, e["name"], e["id"], f, got, w))
    print("%d objects, %d codes, %d sequences, %d assemblies, %d genomes checked: %s" % (
        len(ids), len(range(0, len(ids), step)), len(seqs), len(pack.header["assemblies"]), len(pack.header["genomes"]),
        "the chain holds the pack" if not bad else "%d differences" % bad))
    return 0 if not bad else 1


def _check_codes(url: str, pack: Pack, read: list, jobs: int) -> int:
    """The data contracts' code, read `jobs` at a time (5.11.14: 71,219 of them for the chr21 pilot),
    each compared with its object; the differences printed in the pack's order."""
    local = threading.local()

    def code(addr: bytes) -> bytes:
        if not hasattr(local, "rpc"):
            local.rpc = PatientRpc(url)
        return bytes.fromhex(local.rpc("eth_getCode", "0x" + addr.hex(), "latest")[2:])

    bad, t0 = 0, time.time()
    last = t0
    ex = ThreadPoolExecutor(max(1, jobs))
    try:
        for j, ((oid, _), got) in enumerate(zip(read, ex.map(lambda x: code(x[1]), read))):
            if got != OC.runtime_code(pack.get(oid)):
                bad += 1
                print("object %s: the data contract's code is not the object" % oid.hex())
            if time.time() - last >= 60:
                last = time.time()
                say("     %d of %d data contracts read (%.0f s)" % (j + 1, len(read), last - t0))
    finally:
        ex.shutdown(wait=True, cancel_futures=True)
    return bad


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("deploy", "push", "verify"):
        p = sub.add_parser(name)
        p.add_argument("--rpc", required=True)
        if name != "verify":
            p.add_argument("--from", dest="sender", required=True)
            p.add_argument("--key-file")
            p.add_argument("--gas-price-gwei", type=float,
                           help="send every transaction at this price; none is sent while the base fee is above it "
                                "(default: the node's eth_gasPrice)")
            p.add_argument("--yes", action="store_true")
        if name == "push":
            p.add_argument("--max-tx-bytes", type=int, default=DEFAULT_TX_BYTES,
                           help="call data per transaction at most (default %d; lowered by itself whenever the endpoint "
                                "or the node refuses a transaction for its size, gas or fee)" % DEFAULT_TX_BYTES)
        if name != "deploy":
            p.add_argument("--out", required=True, help="the folder gl1seq.genome.prepare wrote")
            p.add_argument("--store", required=True)
            p.add_argument("--registry", required=True)
        if name == "verify":
            p.add_argument("--codes", default="64", help="how many objects' codes to read (or all)")
            p.add_argument("--jobs", type=int, default=8, help="codes read at a time (default 8)")
    a = ap.parse_args(argv)
    try:
        return {"deploy": cmd_deploy, "push": cmd_push, "verify": cmd_verify}[a.cmd](a)
    except EndpointDown as e:
        raise SystemExit("the endpoint has not answered for minutes (%s); %s" % (
            e, "run the check again later" if a.cmd == "verify" else
            "nothing more sent. Run the same command again later: a push goes on where it stopped")) from e


if __name__ == "__main__":
    sys.exit(main())
