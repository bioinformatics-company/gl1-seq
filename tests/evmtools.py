"""Tiny EVM harness: compile Vyper with `python -m vyper`, run in revm via pyrevm."""
import importlib.util
import json
import os
import subprocess
import sys
import unittest
from functools import lru_cache

# The contract tests need the optional EVM tools; without them they are skipped, not failed.
_missing = [m for m in ("vyper", "pyrevm", "eth_abi", "Crypto") if importlib.util.find_spec(m) is None]
if _missing:
    raise unittest.SkipTest("contract tests need " + ", ".join(_missing) + ": pip install -e '.[evm]'")

import eth_abi  # noqa: E402
from Crypto.Hash import keccak as _k  # noqa: E402
from pyrevm import EVM, AccountInfo  # noqa: E402

ME = "0x1000000000000000000000000000000000000001"
ROOT = os.path.join(os.path.dirname(__file__), "..")


def sel(sig: str) -> bytes:
    return _k.new(digest_bits=256, data=sig.encode()).digest()[:4]


@lru_cache(maxsize=None)
def compile_vy(path: str, evm_version: str = "cancun"):
    out = subprocess.run([sys.executable, "-m", "vyper", "-f", "bytecode,abi", "--evm-version", evm_version, path],
                         capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(out.stderr)
    lines = out.stdout.strip().split("\n")
    return bytes.fromhex(lines[0][2:]), json.loads(lines[1])


class Contract:
    def __init__(self, evm, addr, abi):
        self.evm, self.addr, self.abi = evm, addr, abi
        self.fns = {f["name"]: f for f in abi if f.get("type") == "function"}
        self.last_gas = None

    def _sig(self, f):
        def t(x):
            if x["type"].startswith("tuple"):
                inner = ",".join(t(c) for c in x["components"])
                return "(" + inner + ")" + x["type"][5:]
            return x["type"]
        return f["name"] + "(" + ",".join(t(i) for i in f["inputs"]) + ")", [t(i) for i in f["inputs"]], [t(o) for o in f["outputs"]]

    def call(self, name, *args, gas=2_000_000_000, transact=False, sender=ME, value=0):
        f = self.fns[name]
        sig, ins, outs = self._sig(f)
        data = sel(sig) + eth_abi.encode(ins, list(args))
        res = self.evm.message_call(sender, self.addr, calldata=data, gas=gas, value=value)
        r = self.evm.result
        self.last_gas = getattr(r, "gas_used", None)
        if not getattr(r, "is_success", True):
            raise RuntimeError(f"{name} reverted")
        dec = eth_abi.decode(outs, bytes(res)) if outs else ()
        return dec[0] if len(dec) == 1 else dec


def deploy(path, evm=None, evm_version="cancun"):
    code, abi = compile_vy(path, evm_version)
    if evm is None:
        evm = EVM(gas_limit=4_000_000_000)
        evm.insert_account_info(ME, AccountInfo(balance=10 ** 30))
    addr = evm.deploy(ME, code, gas=2_000_000_000)
    return Contract(evm, addr, abi)


def set_time(evm, timestamp: int, number: int = None):
    """Move the block clock (and number) of the in-process EVM."""
    from pyrevm import BlockEnv
    evm.set_block_env(BlockEnv(number=number if number is not None else timestamp, timestamp=timestamp,
                               gas_limit=4_000_000_000))


def fund(evm, addr: str, wei: int = 10 ** 30):
    evm.insert_account_info(addr, AccountInfo(balance=wei))
