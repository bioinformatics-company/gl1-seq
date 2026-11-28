"""A JSON-RPC node for tests: revm (pyrevm) behind the Ethereum methods that genome/deploy.py and the
genome browser's chain source use. Accounts are node-managed (eth_sendTransaction executes at once
and mines one block per transaction); signed transactions (eth_sendRawTransaction) are checked for
their nonce and taken once. CORS is open so that a page served elsewhere can call it. 5.11.14: it can
refuse and fail as a real endpoint and chain do (max_body, max_tx_bytes, fee_cap, faults).
5.11.19: `start_blocks(seconds, gas_limit)` mines as a chain does instead: transactions wait in a
mempool (nonces checked against the account's pending ones) and a block every `seconds` takes them
in order up to its gas limit; receipts exist once mined; `latest` and `pending` nonces differ;
`base_fees` sets the base fee from given blocks on; `lag_rejects` makes the node refuse the next so
many transactions whose nonce is above the account's mined one, as a balancer's other node that has
not seen the account's pending transactions does; `funds` gives an account a balance that its
transactions' fees come out of (gas limit times price when taken, what was not used back when mined,
unless `refunds` is False), and a transaction whose fee is above what is left is refused as Ethermint
refuses it. Test use only; it holds no keys."""
import json
import time
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from pyrevm import EVM, AccountInfo

from gl1seq.hashing import K

CHAIN_ID = 29


class Node:
    def __init__(self, accounts):
        self.evm = EVM(gas_limit=4_000_000_000)
        for a in accounts:
            self.evm.insert_account_info(a, AccountInfo(balance=10 ** 30))
        self.lock = threading.Lock()
        self.receipts = {}
        self.block = 1
        self.sent = 0
        self.base_fee = None          # set to serve baseFeePerGas in blocks
        self.prices = []              # the gasPrice of each transaction sent
        self.nonces = {}              # transactions sent by each account (revm counts only creations)
        self.raw_hashes = set()       # signed transactions taken
        self.mined_answer = "mempool" # a signed transaction sent again: "tx already in mempool", or "nonce" (invalid nonce)
        # 5.11.14: an endpoint and a chain that refuse and fail as real ones do
        self.max_body = None          # serve(): a request body above this many bytes is answered HTTP 413, as a proxy does
        self.max_tx_bytes = None      # a signed transaction above this many bytes is refused, as CometBFT's mempool does
        self.fee_cap = None           # wei: a transaction whose gas limit times price is above it is refused (Ethermint's txfee-cap)
        self.faults = {}              # {(method, n): "before" | "after"}: the n-th call of the method (from 1) is answered
                                      # HTTP 502 without being handled ("before"), or after it was handled ("after")
        self.calls = {}               # calls of each method so far
        self.largest_body = 0         # the largest request body handled
        # 5.11.15: a distant endpoint behind a balancer. Each request waits `delay` seconds (the network)
        # plus `call_delay` for each call it holds, one after another (a node runs a batch's calls in
        # turn); requests wait side by side (separate requests go to separate nodes). `slow`:
        # {(method, n): seconds} keeps the n-th call of the method waiting (a node that hangs).
        self.delay = 0.0
        self.call_delay = 0.0
        self.object_delay = 0.0       # and this for each object a getMany call reads (a node's state reads)
        self.slow = {}
        self.inflight = 0             # requests being answered now, and the most at once
        self.max_inflight = 0
        self.timeline = None          # a list to record (start, end, [(method, selector, objects)]) of each request into
        # 5.11.19: blocks with a mempool (start_blocks)
        self.interval = None
        self.block_gas_limit = 4_000_000_000
        self.mempool = []             # (hash, tx, method) waiting for a block
        self.mined = {}               # transactions mined of each account (the `latest` nonce)
        self.blocks = []              # (number, [hashes], gas used) of each block mined
        self.base_fees = []           # [(from block, base fee)]
        self.lag_rejects = 0
        self.funds = {}               # {account (lower case): wei}: its balance (see the docstring)
        self.spent = {}
        self.refunds = True
        self._stop = None

    def nonce(self, addr):
        return self.nonces.get(addr.lower(), self.evm.basic(addr).nonce)

    def latest_nonce(self, addr):
        if not self.interval:
            return self.nonce(addr)
        return self.mined.get(addr.lower(), self.nonces.get(addr.lower(), 0))

    def start_blocks(self, seconds: float, gas_limit: int = 1_000_000_000):
        """Mine a block every `seconds` from now on (5.11.19)."""
        self.interval, self.block_gas_limit = seconds, gas_limit
        self.mined = dict(self.nonces)            # everything sent so far was mined at once
        self._stop = threading.Event()

        def loop():
            while not self._stop.wait(self.interval):
                self.mine_block()
        threading.Thread(target=loop, daemon=True).start()

    def stop_blocks(self):
        if self._stop is not None:
            self._stop.set()
            self.mine_block()

    def mine_block(self):
        with self.lock:
            used, hashes, keep = 0, [], []
            for h, tx, method in self.mempool:
                gas = int(tx.get("gas", hex(1_000_000_000)), 16)
                if keep or used + gas > self.block_gas_limit:
                    keep.append((h, tx, method))
                    continue
                rec = self._execute(h, tx)
                self._refund(tx, int(rec["gasUsed"], 16))
                used += int(rec["gasUsed"], 16)
                hashes.append(h)
                a = tx["from"].lower()
                self.mined[a] = self.mined.get(a, 0) + 1
            self.mempool = keep
            self.blocks.append((self.block, hashes, used))
            self.block += 1
            for b, fee in self.base_fees:
                if self.block >= b:
                    self.base_fee = fee

    def _execute(self, h, tx):
        data = bytes.fromhex(tx.get("data", "0x")[2:])
        gas = int(tx.get("gas", hex(1_000_000_000)), 16)
        price = int(tx.get("gasPrice", "0x1"), 16)
        rec = {"transactionHash": h, "blockNumber": hex(self.block), "status": "0x1", "contractAddress": None, "logs": []}
        if not tx.get("to"):
            rec["contractAddress"] = self.evm.deploy(tx["from"], data, gas=gas)
        else:
            self.evm.message_call(tx["from"], tx["to"], calldata=data, gas=gas)
        r = self.evm.result
        rec["gasUsed"] = hex(r.gas_used)
        rec["effectiveGasPrice"] = hex(price)
        if not r.is_success:
            rec["status"] = "0x0"
        self.receipts[h] = rec
        return rec

    def _refund(self, tx, used):
        a = tx["from"].lower()
        if a in self.funds and self.refunds:
            self.spent[a] -= (int(tx.get("gas", hex(1_000_000_000)), 16) - used) * int(tx.get("gasPrice", "0x1"), 16)

    def fault(self, method):
        with self.lock:
            n = self.calls[method] = self.calls.get(method, 0) + 1
            return self.faults.get((method, n)), self.slow.get((method, n), 0.0)

    def handle(self, method, params):
        with self.lock:
            if method == "eth_chainId":
                return hex(CHAIN_ID)
            if method == "eth_blockNumber":
                return hex(self.block)
            if method == "eth_getBlockByNumber":
                n = self.block if not params or params[0] in ("latest", "pending") else int(params[0], 16)
                blk = {"number": hex(n), "gasLimit": hex(self.block_gas_limit), "timestamp": hex(1_700_000_000 + 2 * n)}
                if self.base_fee is not None:
                    blk["baseFeePerGas"] = hex(self.base_fee)
                return blk
            if method == "eth_gasPrice":
                return hex(1)
            if method == "eth_getTransactionCount":
                if self.interval and len(params) > 1 and params[1] == "latest":
                    return hex(self.latest_nonce(params[0]))
                return hex(self.nonce(params[0]))
            if method == "eth_getCode":
                code = bytes(self.evm.get_code(params[0]) or b"")
                # revm pads analysed code with zero bytes: the node answers what EXTCODESIZE covers
                size = self._codesize(params[0])
                return "0x" + code[:size].hex()
            if method == "eth_call":
                tx = params[0]
                snap = self.evm.snapshot()
                try:
                    out = self.evm.message_call(tx.get("from") or "0x" + "00" * 19 + "01", tx["to"],
                                                calldata=bytes.fromhex(tx["data"][2:]), gas=1_000_000_000)
                    if not self.evm.result.is_success:
                        raise RuntimeError("execution reverted")
                    return "0x" + bytes(out).hex()
                finally:
                    self.evm.revert(snap)
            if method == "eth_getBalance":
                if params[0].lower() in self.funds:
                    return hex(self.funds[params[0].lower()] - self.spent.get(params[0].lower(), 0))
                return hex(self.evm.basic(params[0]).balance)
            h = None
            if method == "eth_sendRawTransaction":
                raw = bytes.fromhex(params[0][2:])
                h = "0x" + K(raw).hex()
                if self.max_tx_bytes is not None and len(raw) > self.max_tx_bytes:
                    raise ValueError("tx too large. Max size is %d, but got %d" % (self.max_tx_bytes, len(raw)))
                if h in self.raw_hashes:
                    raise ValueError("tx already in mempool" if self.mined_answer == "mempool" else
                                     "invalid nonce; got %d, expected %d: invalid sequence" % (self._raw(params[0])["nonce"],
                                                                                              self.nonce(self._raw(params[0])["from"])))
                tx = self._raw(params[0])
                if self.lag_rejects and tx["nonce"] > self.latest_nonce(tx["from"]):
                    self.lag_rejects -= 1          # a node that has seen only the mined transactions
                    raise ValueError("invalid nonce; got %d, expected %d: invalid sequence" % (tx["nonce"], self.latest_nonce(tx["from"])))
                if tx["nonce"] != self.nonce(tx["from"]):
                    raise ValueError("invalid nonce; got %d, expected %d: invalid sequence" % (tx["nonce"], self.nonce(tx["from"])))
                self.evm.insert_account_info(tx["from"], AccountInfo(balance=10 ** 30, nonce=self.nonce(tx["from"])))
            if method in ("eth_sendTransaction", "eth_sendRawTransaction"):
                if method == "eth_sendTransaction":
                    tx = params[0]
                data = bytes.fromhex(tx.get("data", "0x")[2:])
                gas = int(tx.get("gas", hex(1_000_000_000)), 16)
                price = int(tx.get("gasPrice", "0x1"), 16)
                if self.fee_cap is not None and gas * price > self.fee_cap:
                    raise ValueError("tx fee (%.2f ether) exceeds the configured cap (%.2f ether)" % (gas * price / 1e18, self.fee_cap / 1e18))
                if self.interval and self.base_fee is not None and price < self.base_fee:
                    raise ValueError("insufficient fee; gas price %d below the base fee %d" % (price, self.base_fee))
                a = tx["from"].lower()
                if a in self.funds:
                    left = self.funds[a] - self.spent.get(a, 0)
                    if gas * price > left:
                        raise ValueError("insufficient funds for gas * price + value: address %s have %d want %d"
                                         % (tx["from"], left, gas * price))
                    self.spent[a] = self.spent.get(a, 0) + gas * price
                self.prices.append(price)
                self.sent += 1
                self.nonces[tx["from"].lower()] = self.nonce(tx["from"]) + 1
                if h is not None:
                    self.raw_hashes.add(h)
                else:
                    h = "0x" + K(b"tx" + self.sent.to_bytes(8, "big")).hex()
                if self.interval:
                    self.mempool.append((h, tx, method))
                    return h
                rec = {"transactionHash": h, "blockNumber": hex(self.block), "status": "0x1", "contractAddress": None, "logs": []}
                if not tx.get("to"):
                    addr = self.evm.deploy(tx["from"], data, gas=gas)
                    rec["contractAddress"] = addr
                else:
                    self.evm.message_call(tx["from"], tx["to"], calldata=data, gas=gas)
                r = self.evm.result
                rec["gasUsed"] = hex(r.gas_used)
                rec["effectiveGasPrice"] = hex(price)
                if not r.is_success:
                    rec["status"] = "0x0"
                self._refund(tx, r.gas_used)
                self.receipts[h] = rec
                self.block += 1
                return h
            if method == "eth_getTransactionReceipt":
                return self.receipts.get(params[0])
        raise ValueError("method %s is not served" % method)

    @staticmethod
    def _raw(raw_hex):
        """A signed legacy transaction (EIP-155, as genome/deploy.py --key-file sends): its fields as
        eth_sendTransaction takes them, the sender recovered from the signature. Needs eth-account."""
        import rlp
        from eth_account import Account
        raw = bytes.fromhex(raw_hex[2:])
        nonce, price, gas, to, value, data, v, r, s = rlp.decode(raw)
        if (int.from_bytes(v, "big") - 35) // 2 != CHAIN_ID:
            raise ValueError("signed for chain %d, not %d" % ((int.from_bytes(v, "big") - 35) // 2, CHAIN_ID))
        tx = {"from": Account.recover_transaction(raw), "gas": hex(int.from_bytes(gas, "big")),
              "gasPrice": hex(int.from_bytes(price, "big")), "data": "0x" + data.hex(), "nonce": int.from_bytes(nonce, "big")}
        if to:
            tx["to"] = "0x" + to.hex()
        return tx

    def _codesize(self, addr):
        # EXTCODESIZE through a tiny call: PUSH20 addr, EXTCODESIZE, PUSH1 0, MSTORE, PUSH1 32, PUSH1 0, RETURN
        code = bytes.fromhex("73" + addr[2:].lower().rjust(40, "0") + "3b60005260206000f3")
        probe = "0x" + "77" * 20
        self.evm.insert_account_info(probe, AccountInfo(code=code))
        out = self.evm.message_call("0x" + "00" * 19 + "01", probe, calldata=b"", gas=100_000)
        return int.from_bytes(bytes(out), "big")


GETMANY = K(b"getMany(bytes32[])")[:4].hex()


def _objects(q) -> int:
    """How many objects a getMany eth_call asks for (0 for any other call)."""
    try:
        d = q["params"][0].get("data", "") if q.get("method") == "eth_call" else ""
        return int(d[2 + 8 + 64:2 + 8 + 128], 16) if d[2:10] == GETMANY else 0
    except Exception:
        return 0


def serve(node: Node, port: int = 0):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def _cors(self):
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Access-Control-Allow-Headers", "Content-Type")
            self.send_header("Access-Control-Allow-Methods", "POST, OPTIONS")

        def do_OPTIONS(self):
            self.send_response(204)
            self._cors()
            self.end_headers()

        def _page(self, code, title):
            data = ("<html><head><title>%d %s</title></head><body><center><h1>%d %s</h1></center></body></html>"
                    % (code, title, code, title)).encode()
            self.send_response(code)
            self._cors()
            self.send_header("Content-Type", "text/html")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)

        def do_POST(self):
            raw = self.rfile.read(int(self.headers["Content-Length"]))
            if node.max_body is not None and len(raw) > node.max_body:
                return self._page(413, "Request Entity Too Large")            # as nginx answers
            body = json.loads(raw)
            reqs = body if isinstance(body, list) else [body]
            if len(reqs) == 1:
                fault, hang = node.fault(reqs[0].get("method"))
            else:                                    # a batch: counted call by call, held as long as its slowest
                fault, hang = None, max([node.fault(q.get("method"))[1] for q in reqs] or [0.0])
            with node.lock:
                node.inflight += 1
                node.max_inflight = max(node.max_inflight, node.inflight)
            try:
                t_start = time.time()
                wait = node.delay + sum(node.call_delay + node.object_delay * _objects(q) for q in reqs) + hang
                if wait:
                    time.sleep(wait)
                if node.timeline is not None:
                    node.timeline.append((t_start, time.time(), [(q.get("method"), ((q.get("params") or [{}])[0] or {}).get("data", "")[2:10]
                                                                  if q.get("method") == "eth_call" else "", _objects(q)) for q in reqs]))
                if fault == "before":
                    return self._page(502, "Bad Gateway")
                node.largest_body = max(node.largest_body, len(raw))
                out = []
                for q in reqs:
                    try:
                        out.append({"jsonrpc": "2.0", "id": q.get("id"), "result": node.handle(q["method"], q.get("params", []))})
                    except Exception as e:
                        out.append({"jsonrpc": "2.0", "id": q.get("id"), "error": {"code": -32000, "message": str(e)}})
            finally:
                with node.lock:
                    node.inflight -= 1
            if fault == "after":
                return self._page(502, "Bad Gateway")
            data = json.dumps(out if isinstance(body, list) else out[0]).encode()
            self.send_response(200)
            self._cors()
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)

    srv = ThreadingHTTPServer(("127.0.0.1", port), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, "http://127.0.0.1:%d" % srv.server_address[1]
