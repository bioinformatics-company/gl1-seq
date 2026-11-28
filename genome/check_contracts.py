#!/usr/bin/env python3
"""Check that the genome contracts on GenesisL1 run the code built from this repository's sources.

    python3 -I genome/check_contracts.py
    python3 -I genome/check_contracts.py --rpc URL --registry 0x... [--chain-id N]

The checks need Python's standard library and a JSON-RPC endpoint, nothing else:

  sources   genome/contracts/*.sol have the SHA-256 that genome/contracts/build/GenomeContracts.json
            records (genome/contracts/compile.py --check recompiles them with solc 0.8.28);
  network   the endpoint answers chain id 29, GenesisL1's (--chain-id for another network);
  registry  the registry answers store(), the store checked next (for GenesisL1's registry, the
            store DEPLOYMENTS.md names), and owner(), which is printed;
  store     the store's runtime code (eth_getCode) equals the build's, byte for byte;
  registry  the registry's runtime code equals the build's once its immutable slots hold zeros
            again: solc writes every read of an immutable as a PUSH32 whose value the build leaves
            as zeros and the constructor fills in, here with the store's address, which every slot
            must hold.

Equal code means equal sources: the code ends with solc's metadata, whose hash commits to the
sources and the compiler settings. Exit status 0 when every check passes, 1 when one fails.
"""
import argparse
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from gl1seq.genome import onchain as OC  # noqa: E402
from gl1seq.genome.chain_source import Chain, ChainError  # noqa: E402

CONTRACTS = os.path.join(ROOT, "genome", "contracts")
BUILD = os.path.join(CONTRACTS, "build", "GenomeContracts.json")
RPC = "https://rpc.genesisl1.org"
CHAIN_ID = 29
REGISTRY = "0x7380e7787566eb1a2f069aeefb9664abbebae020"
STORE = "0x955ee39cca0e281cb74b672ade7dbc3ced1e5374"   # GenesisL1's registry reads this store


def immutable_slots(code: bytes) -> list:
    """Offsets of the 32-byte values of the PUSH32 0 instructions in runtime code, opcode by opcode
    (the data of other PUSH instructions is skipped). In solc's runtime output these are the
    immutable slots: solc never pushes a zero with PUSH32 otherwise."""
    out, i = [], 0
    while i < len(code):
        op = code[i]
        if 0x60 <= op <= 0x7f:                       # PUSH1 .. PUSH32
            if op == 0x7f and code[i + 1:i + 33] == bytes(32):
                out.append(i + 1)
            i += 1 + op - 0x5f
        else:
            i += 1
    return out


def compare(name: str, onchain: bytes, built: bytes, fill: bytes = b"") -> list:
    """What differs between a contract's code on chain and its build (empty when they match). With
    `fill`, the address the constructor wrote into the build's immutable slots."""
    if not onchain:
        return [f"{name}: no code at this address"]
    if len(onchain) != len(built):
        return [f"{name}: {len(onchain):,} bytes on chain, {len(built):,} in the build"]
    out, code = [], bytearray(onchain)
    slots = immutable_slots(built)
    if fill:
        word = bytes(12) + fill
        wrong = [o for o in slots if code[o:o + 32] != word]
        if wrong:
            out.append(f"{name}: {len(wrong)} of {len(slots)} immutable slots do not hold 0x{fill.hex()} "
                       f"(offsets {', '.join(hex(o) for o in wrong)})")
        for o in slots:
            code[o:o + 32] = bytes(32)
    if bytes(code) != built:
        first = next(i for i, (x, y) in enumerate(zip(code, built)) if x != y)
        out.append(f"{name}: the code differs from the build from byte {first:,} (0x{first:x})")
    return out


def check_sources(build: dict, contracts: str) -> list:
    out = []
    for name, c in build["contracts"].items():
        path = os.path.join(contracts, c["source"])
        try:
            with open(path, "rb") as f:
                sha = hashlib.sha256(f.read()).hexdigest()
        except OSError as e:
            out.append(f"{c['source']}: {e.strerror}")
            continue
        if sha != c["source_sha256"]:
            out.append(f"{c['source']}: SHA-256 {sha}, the build record names {c['source_sha256']}")
    return out


def check(rpc: str = RPC, registry: str = REGISTRY, chain_id: int = CHAIN_ID, build_path: str = BUILD,
          contracts: str = CONTRACTS, say=print) -> int:
    """Runs every check, printing one line per check; returns the exit status."""
    with open(build_path, encoding="utf-8") as f:
        build = json.load(f)
    bc = build["contracts"]
    bad = []

    def report(label: str, problems: list, ok: str) -> None:
        bad.extend(problems)
        say(f"{label:15s} " + (ok if not problems else "FAIL " + "; ".join(problems)))

    report("sources", check_sources(build, contracts),
           f"{' and '.join(c['source'] for c in bc.values())} are the sources the build record names "
           f"({build['compiler']}, {build['settings']})")
    try:
        chain = Chain(rpc, registry)
    except (ChainError, OSError, ValueError) as e:
        report("network", [f"{rpc}: {e}"], "")
        say("the chain could not be read")
        return 1
    report("network", [] if chain.chain_id == chain_id else [f"chain id {chain.chain_id}, not {chain_id}"],
           f"{rpc}: chain id {chain.chain_id}, block {chain.block:,}")
    owner = "0x" + chain.call(chain.registry, OC.calldata("owner()"))[12:32].hex()
    expected = STORE if chain.registry == REGISTRY else chain.store
    report("registry", [] if chain.store == expected else [f"store() is {chain.store}, not {expected}"],
           f"{chain.registry}: store() {chain.store}, owner() {owner}")
    for name, address, fill in (("GenomeStore", chain.store, b""),
                                ("GenomeRegistry", chain.registry, bytes.fromhex(chain.store[2:]))):
        code = bytes.fromhex(chain.rpc("eth_getCode", address, "latest")[2:])
        built = bytes.fromhex(bc[name]["runtime"][2:])
        slots = len(immutable_slots(built))
        ok = f"{address}: {len(code):,} bytes, the build's runtime code"
        if fill:
            ok += f", the store's address in all {slots} immutable slots"
        report(name, compare(name, code, built, fill), ok)
    say("both contracts run the code built from genome/contracts/" if not bad
        else f"{len(bad)} check{'s' if len(bad) > 1 else ''} failed")
    return 1 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rpc", default=RPC, help=f"JSON-RPC endpoint (default {RPC})")
    ap.add_argument("--registry", default=REGISTRY, help=f"the registry's address (default GenesisL1's, {REGISTRY})")
    ap.add_argument("--chain-id", type=int, default=CHAIN_ID, help=f"the network's chain id (default {CHAIN_ID}, GenesisL1)")
    ap.add_argument("--build", default=BUILD, help="the build record (default genome/contracts/build/GenomeContracts.json)")
    a = ap.parse_args(argv)
    return check(a.rpc, a.registry, a.chain_id, a.build)


if __name__ == "__main__":
    sys.exit(main())
