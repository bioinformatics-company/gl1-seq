#!/usr/bin/env python3
"""Compile GsqCommitments with solc 0.8.28 into build/GsqCommitments.json.

    python3 -I pilot/contracts/compile.py [--solc PATH] [--check]

The settings are genome/contracts/compile.py's (EVM version cancun, GenesisL1's generation;
optimizer on, 200 runs), so the bytecode is a function of the source and the compiler:
pilot/commitments.py deploys what this file holds, and tests/test_pilot_commitments.py checks that
it is what solc makes of the source now. --check compiles and compares without writing.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "build", "GsqCommitments.json")
SOURCE = "GsqCommitments.sol"
SETTINGS = ["--evm-version", "cancun", "--optimize", "--optimize-runs", "200"]
VERSION = "0.8.28"


def compile_contract(solc: str) -> dict:
    v = subprocess.run([solc, "--version"], capture_output=True, text=True).stdout
    if VERSION not in v:
        raise SystemExit("solc %s is needed (found: %s)" % (VERSION, v.strip().splitlines()[-1] if v.strip() else "nothing"))
    out = subprocess.run([solc, *SETTINGS, "--combined-json", "abi,bin,bin-runtime", SOURCE], cwd=HERE, capture_output=True, text=True)
    if out.returncode != 0:
        raise SystemExit(out.stderr)
    x = json.loads(out.stdout)["contracts"]["%s:GsqCommitments" % SOURCE]
    with open(os.path.join(HERE, SOURCE), "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    return {"compiler": "solc " + v.strip().splitlines()[-1].replace("Version: ", ""), "settings": " ".join(SETTINGS),
            "contracts": {"GsqCommitments": {"source": SOURCE, "source_sha256": sha,
                                             "abi": x["abi"] if isinstance(x["abi"], list) else json.loads(x["abi"]),
                                             "bytecode": "0x" + x["bin"], "runtime": "0x" + x["bin-runtime"],
                                             "runtime_bytes": len(x["bin-runtime"]) // 2}}}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--solc", default=os.environ.get("GSQ_SOLC") or shutil.which("solc") or "solc")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    # solc runs in this directory, so a relative path to it is taken from where the command was given
    art = compile_contract(os.path.abspath(a.solc) if os.sep in a.solc else a.solc)
    if a.check:
        with open(OUT) as f:
            old = json.load(f)
        same = old["contracts"]["GsqCommitments"]["bytecode"] == art["contracts"]["GsqCommitments"]["bytecode"]
        print("build/GsqCommitments.json %s the source" % ("matches" if same else "DOES NOT match"))
        return 0 if same else 1
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(art, f, indent=1)
    print("wrote %s (%d runtime bytes)" % (OUT, art["contracts"]["GsqCommitments"]["runtime_bytes"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
