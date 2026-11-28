#!/usr/bin/env python3
"""Compile GenomeStore and GenomeRegistry with solc 0.8.28 into build/GenomeContracts.json.

    python3 -I genome/contracts/compile.py [--solc PATH] [--check]

The settings are fixed (EVM version cancun, GenesisL1's generation; optimizer on, 200 runs), so the
bytecode is a function of the sources and the compiler: deploy.py deploys what this file holds,
and tests/test_genome_evm.py checks that it is what solc makes of the sources now. --check
compiles and compares without writing.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "build", "GenomeContracts.json")
SOURCES = ("GenomeStore.sol", "GenomeRegistry.sol")
SETTINGS = ["--evm-version", "cancun", "--optimize", "--optimize-runs", "200"]
VERSION = "0.8.28"


def compile_contracts(solc: str) -> dict:
    v = subprocess.run([solc, "--version"], capture_output=True, text=True).stdout
    if VERSION not in v:
        raise SystemExit("solc %s is needed (found: %s)" % (VERSION, v.strip().splitlines()[-1] if v.strip() else "nothing"))
    out = subprocess.run([solc, *SETTINGS, "--combined-json", "abi,bin,bin-runtime", *SOURCES], cwd=HERE, capture_output=True, text=True)
    if out.returncode != 0:
        raise SystemExit(out.stderr)
    c = json.loads(out.stdout)["contracts"]
    art = {"compiler": "solc " + v.strip().splitlines()[-1].replace("Version: ", ""), "settings": " ".join(SETTINGS), "contracts": {}}
    for src in SOURCES:
        name = src[:-4]
        x = c["%s:%s" % (src, name)]
        with open(os.path.join(HERE, src), "rb") as f:
            sha = hashlib.sha256(f.read()).hexdigest()
        art["contracts"][name] = {"source": src, "source_sha256": sha, "abi": x["abi"] if isinstance(x["abi"], list) else json.loads(x["abi"]),
                                  "bytecode": "0x" + x["bin"], "runtime": "0x" + x["bin-runtime"],
                                  "runtime_bytes": len(x["bin-runtime"]) // 2}
    return art


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--solc", default=os.environ.get("GSQ_SOLC") or shutil.which("solc") or "solc")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    # solc runs in this directory, so a relative path to it is taken from where the command was given
    art = compile_contracts(os.path.abspath(a.solc) if os.sep in a.solc else a.solc)
    if a.check:
        with open(OUT) as f:
            old = json.load(f)
        same = all(old["contracts"][k]["bytecode"] == v["bytecode"] for k, v in art["contracts"].items())
        print("build/GenomeContracts.json %s the sources" % ("matches" if same else "DOES NOT match"))
        return 0 if same else 1
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(art, f, indent=1)
    for k, v in art["contracts"].items():
        print("%s: %d bytes of runtime (limit 24,576)" % (k, v["runtime_bytes"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
