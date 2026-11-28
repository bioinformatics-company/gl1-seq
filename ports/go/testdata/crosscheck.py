"""Cross-check the Go CLI (cmd/gsq-id) against the Python reference.

    python3 ports/go/testdata/crosscheck.py

Builds gsq-id with the local Go toolchain into a temporary directory, writes FASTA files made of
the conformance-vector sequences plus record-handling cases, and compares:
  * every record's id, length, leaves, depth, soft-mask layer and view ids, and the assembly id,
    with gl1seq.repo.Repo.add_fasta, for the DNA, RNA, PROTEIN and TEXT profiles;
  * range proofs both ways (gl1seq.proof.prove -> gsq-id -verify, gsq-id -prove -> verify);
  * the files of `gsq prove -o` and `gsq-id -prove -o`, byte for byte;
  * the verdicts of both verifiers on tampered proofs, on the range proofs of proof_reject in
    tests/vectors/extra_vectors.json (both must refuse each), and with a bound on end - start
    (verify(proof, max_range) and gsq-id -max-range);
  * splice certificates and certified receipts (SPEC 3.1, tests/vectors/splice_vectors.json):
    `gsq-id -verify` against gl1seq.certify on every certificate and receipt of the file, as JSON
    and in the binary encodings written by gl1seq.binary, plain and compact (SPEC 3.2) (verdicts,
    and the whole summary of every accepted one), with -max-symbols at and below the symbols a
    certificate needs, with each object of each certificate removed, on random byte flips of the
    binary forms, on the compact strings to refuse (binary.compact_reject), and with -max-symbols
    as the bound on what a compact certificate decodes to (binary.decode(b, max_bytes));
  * coordinate maps and histories: `gsq-id -verify` with -lift, -input, -loose, -origin and
    -trusted-root against gl1seq.api.verify_certificate and gl1seq.history (the maps and
    histories of the vectors, random lifts and origins through every certificate, receipts).
Exits non-zero on any disagreement.
"""
import copy
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile

GO_DIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
ROOT = os.path.abspath(os.path.join(GO_DIR, "..", ".."))
sys.path.insert(0, ROOT)

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.fasta import read_fasta  # noqa: E402
from gl1seq.hashing import K  # noqa: E402
from gl1seq.repo import Repo  # noqa: E402

GO_TOOL = os.environ.get("GO") or shutil.which("go") or "/usr/local/go/bin/go"
TMP = tempfile.mkdtemp(prefix="gsq-crosscheck-")
GO = os.path.join(TMP, "gsq-id")
total = bad = 0


def agree(ok, what):
    global total, bad
    total += 1
    if not ok:
        bad += 1
        print("DISAGREE:", what)


def recipe(pieces):
    """Letters of a vector recipe (SPEC §13): rnd pieces from K("gl1-seq vectors" | u64(seed) | u64(j))."""
    out = []
    for p in pieces:
        if p[0] == "rnd":
            stream, j = bytearray(), 0
            while len(stream) < p[3]:
                stream += K(b"gl1-seq vectors" + p[1].to_bytes(8, "big") + j.to_bytes(8, "big"))
                j += 1
            out.append("".join(p[2][b % len(p[2])] for b in stream[:p[3]]))
        elif p[0] == "lit":
            out.append(p[1])
        else:
            out.append(p[1] * p[2])
    return "".join(out)


def wrap(s, w=60, eol="\n"):
    return eol.join(s[i:i + w] for i in range(0, len(s), w)) + eol


def mask(s, *ranges):
    s = list(s)
    for a, b in ranges:
        for i in range(a, b):
            s[i] = s[i].lower()
    return "".join(s)


def make_fasta():
    core = json.load(open(os.path.join(ROOT, "tests", "vectors", "core_vectors.json")))
    seqs = core["sequences"]
    dna6000 = A.render(bytes.fromhex(seqs[2]["codes"][2:]), A.DNA)
    prot9000 = A.render(bytes.fromhex(seqs[4]["codes"][2:]), A.PROTEIN)
    mixed = A.render(bytes.fromhex(core["leaves"][7]["codes"][2:]), A.DNA)
    prot777 = A.render(bytes.fromhex(core["leaves"][10]["codes"][2:]), A.PROTEIN)
    big = recipe(seqs[3]["pieces"])              # the 150,000-symbol vector sequence (with its N run)
    files = {}
    p = os.path.join(TMP, "dna.fa")
    with open(p, "w", newline="") as f:
        f.write(">vec6000 the 6000-symbol vector sequence, soft-masked in places\n")
        f.write(wrap(mask(dna6000, (100, 300), (2990, 3010), (5990, 6000))) + "\n")
        f.write(">mixed IUPAC codes, gaps and a masked run\n" + wrap(mask(mixed, (0, 7), (250, 400)), 70))
        f.write(">\n" + wrap("ACGTRYKMSWBDHVN-" * 40))
        f.write(">crlf description, CRLF line ends\r\n" + wrap(dna6000[:2500], 80, "\r\n") + "   \r\n")
        f.write(">longline 70 kb on one line, through the N run\n" + big[30000:100000] + "\n")
        f.write(">empty\n")
        f.write(">uracil U reads as T in the DNA profile\n" + wrap(dna6000[:1500].replace("T", "U")))
        f.write(">big150k the 150,000-symbol vector sequence\n" + wrap(big[:75000] + mask(big[75000:], (0, 4000)), 61))
        f.write(">tail-without-newline\nACGTACGTNNNNacgt")
    files["dna"] = p
    with open(p, "rb") as src, gzip.open(p + ".gz", "wb") as dst:
        dst.write(src.read())
    files["dnagz"] = p + ".gz"
    p = os.path.join(TMP, "protein.fa")
    with open(p, "w") as f:
        f.write(">prot9000 the 9000-residue vector protein\n" + wrap(mask(prot9000, (0, 30), (4000, 4100))))
        f.write(">prot777 every protein letter\n" + wrap(prot777) + ">short\nMKWVTFISLLFLFSSAYS\n")
    files["protein"] = p
    rt = random.Random(5)
    text = "".join(rt.choice([chr(c) for c in range(0x21, 0x7F) if chr(c) != ">"]) for _ in range(30000))
    p = os.path.join(TMP, "text.fa")
    with open(p, "w") as f:
        f.write(">text30k printable ASCII, case-sensitive\n" + wrap(text, 100) + ">hello\nHello-World:1\n")
    files["text"] = p
    p = os.path.join(TMP, "names.fa")
    with open(p, "w") as f:
        f.write(">a\tb tab inside the name\nACGT\n>dup\nACGTN\n>dup\nacgtnn\n")
    files["names"] = p
    return files


def compare_ids(fa, prof):
    out = subprocess.run([GO, "-profile", prof, "-json", "-assembly", fa], capture_output=True, text=True)
    lines = [json.loads(x) for x in out.stdout.splitlines()]
    go_asm = lines.pop()["assembly_id"] if lines and "assembly_id" in lines[-1] else None
    d = tempfile.mkdtemp(dir=TMP)
    try:
        with Repo(d) as r:
            py = r.add_fasta(fa, prof)
    except Exception as e:                       # the reference rejects this file's assembly
        agree(out.returncode != 0 and "assembly" in out.stderr, f"{fa}: assembly accepted by Go, rejected by Python ({e})")
        for (name, raw), g in zip(read_fasta(fa), lines):
            agree(g["id"] == "0x" + T.build(A.normalize(raw, prof)[0], prof).id.hex(), f"{fa}:{name} id")
        print(f"  {os.path.basename(fa):12s} {prof:8s} assembly rejected by both")
        return
    agree(out.returncode == 0, f"{fa}: {out.stderr}")
    keys = ("name", "id", "n", "profile", "leaves", "depth", "mask_id", "view_id", "mask_runs")
    agree(len(lines) == len(py["records"]), f"{fa}: record count")
    for g, p in zip(lines, py["records"]):
        agree({k: g.get(k) for k in keys} == {k: p.get(k) for k in keys}, f"{fa}:{p['name']} {g} {p}")
    agree(go_asm == "0x" + py["assembly_id"].hex(), f"{fa}: assembly id")
    print(f"  {os.path.basename(fa):12s} {prof:8s} {len(lines)} records, assembly {go_asm[:18]}...")


def go_verify(pr, args=()):
    p = os.path.join(TMP, "p.json")
    with open(p, "w") as f:
        json.dump(pr, f)
    out = subprocess.run([GO, *args, "-verify", p], capture_output=True, text=True)
    return out.returncode == 0, json.loads(out.stdout)


def py_verify(pr, max_range=None):
    try:
        return True, P.verify(pr, max_range=max_range)[1]
    except Exception as e:
        return False, str(e)


def compare_proofs(files):
    rng = random.Random(7)
    for key, prof in (("dna", "dna"), ("protein", "protein"), ("text", "text")):
        fa = files[key]
        for name, raw in read_fasta(fa):
            c = A.normalize(raw, prof)[0]
            t = T.build(c, prof)
            n = t.n
            ranges = [(0, n), (0, 0), (n // 2, n // 2)]
            if n >= 2:
                ranges += [tuple(sorted(rng.sample(range(n + 1), 2))) for _ in range(6)]
            for s, e in ranges:
                want = A.render(c[s:e], prof)
                pr = P.prove(t, s, e)
                ok, res = go_verify(pr)
                agree(ok and res["sequence"] == (want if len(want) <= 10000 else want[:10000] + "..."),
                      f"go verify of a Python proof {name}[{s}:{e}]")
                g = os.path.join(TMP, "g.json")
                r = subprocess.run([GO, "-profile", prof, "-prove", f"{s}-{e}", "-record", name, "-o", g, fa],
                                   capture_output=True, text=True)
                agree(r.returncode == 0, f"go prove {name}[{s}:{e}]: {r.stderr}")
                gp = json.load(open(g))
                ok, text = py_verify(gp)
                agree(ok and text == want, f"python verify of a Go proof {name}[{s}:{e}]")
                gp.pop("bytes")
                agree(gp == pr, f"proofs differ {name}[{s}:{e}]")
    repo = os.path.join(TMP, "repo")
    env = dict(os.environ, PYTHONPATH=ROOT)
    subprocess.run([sys.executable, "-m", "gl1seq", "--repo", repo, "add", files["dna"], "-m", "import"],
                   check=True, capture_output=True, env=env)
    for name, s, e in (("vec6000", 100, 200), ("big150k", 49000, 72000), ("longline", 0, 70000), ("mixed", 3, 4)):
        a, b = os.path.join(TMP, "py.json"), os.path.join(TMP, "go.json")
        subprocess.run([sys.executable, "-m", "gl1seq", "--repo", repo, "prove", f"main:{name}", str(s), str(e),
                        "-o", a], check=True, capture_output=True, env=env)
        subprocess.run([GO, "-prove", f"{s}-{e}", "-record", name, "-o", b, files["dna"]], check=True)
        agree(open(a, "rb").read() == open(b, "rb").read(), f"gsq prove -o differs for {name}[{s}:{e}]")
    t = T.build(A.normalize(list(read_fasta(files["dna"]))[7][1], A.DNA)[0], A.DNA)
    base = P.prove(t, 40000, 90000)

    def flip(pr, key, i, at):
        b = bytearray(bytes.fromhex(pr[key][i][2:]))
        b[at] ^= 1
        pr[key][i] = "0x" + b.hex()

    tampers = [lambda pr: None, lambda pr: flip(pr, "leaves", 0, 40), lambda pr: flip(pr, "nodes", 0, 50),
               lambda pr: flip(pr, "leaves", 1, 4), lambda pr: pr["leaves"].pop(), lambda pr: pr["nodes"].pop(),
               lambda pr: pr.update(end=pr["end"] + 1), lambda pr: pr.update(start=pr["start"] - 1),
               lambda pr: pr.update(end=pr["n"] + 1), lambda pr: pr.update(n=pr["n"] + 1),
               lambda pr: pr.update(profile=2), lambda pr: pr.update(profile=9),
               lambda pr: pr.update(top="0x" + "00" * 32), lambda pr: pr.update(leaves=pr["leaves"] * 2),
               lambda pr: pr["nodes"].reverse(), lambda pr: pr["nodes"].append("0x0102"),
               lambda pr: pr.update(start=5, end=5), lambda pr: pr.pop("nodes"), lambda pr: pr.pop("start"),
               lambda pr: pr.update(start=pr["end"] + 1)]
    for i, f in enumerate(tampers):
        pr = copy.deepcopy(base)
        f(pr)
        agree(py_verify(pr)[0] == go_verify(pr)[0], f"verdicts differ on tampered proof {i}")
    # the caller's bound on end - start (SPEC §6): verify(max_range) and gsq-id -max-range
    w = base["end"] - base["start"]
    for m in (w, w - 1):
        agree(py_verify(base, m)[0] == go_verify(base, ["-max-range", str(m)])[0] == (m >= w), f"max range {m}")
    # the range proofs of proof_reject (extra_vectors.json), which every verifier must refuse
    with open(os.path.join(ROOT, "tests", "vectors", "extra_vectors.json")) as f:
        rejects = json.load(f)["proof_reject"]["range"]
    for case in rejects:
        agree(not py_verify(case["proof"])[0] and not go_verify(case["proof"])[0], "proof_reject: " + case["why"])


def go_verify_file(path, args=()):
    out = subprocess.run([GO, *args, "-verify", path], capture_output=True, text=True)
    return out.returncode == 0, json.loads(out.stdout)


def py_verify_raw(raw, max_symbols=50_000_000, max_steps=4_000_000):
    """What `gsq verify` does with a file's bytes (gl1seq/cli.py), with its bounds."""
    from gl1seq.history import verify_history
    try:
        if raw.startswith(BIN.MAGIC):
            obj = BIN.decode(raw, max_bytes=max_symbols)
        else:
            try:
                obj = CE.loads(raw)
            except CE.CertError as e:
                raise ValueError("not a gl1-seq proof, certificate or receipt (JSON or binary): %s" % e) from None
            if not isinstance(obj, dict):
                raise ValueError("not a gl1-seq proof, certificate or receipt")
        if obj.get("kind") == "range":
            text = P.verify(obj, max_range=300_000_000)[1]
            return True, {"id": obj["id"], "start": obj["start"], "end": obj["end"],
                          "sequence": text if len(text) <= 10000 else text[:10000] + "..."}
        if obj.get("kind") == "certified_receipt":
            return True, CE.verify_receipt_bundle(obj, max_symbols, max_steps)
        if obj.get("kind") == "history":
            return True, verify_history(obj, None, max_symbols, max_steps)
        return True, CE.verify_certificate(obj, max_symbols, max_steps)
    except Exception as e:
        return False, str(e)


def compare_certificates():
    with open(os.path.join(ROOT, "tests", "vectors", "splice_vectors.json")) as f:
        v = json.load(f)
    path = os.path.join(TMP, "cert")

    def both(raw, args=(), max_symbols=50_000_000, max_steps=4_000_000):
        with open(path, "wb") as f:
            f.write(raw)
        return py_verify_raw(raw, max_symbols, max_steps), go_verify_file(path, args)

    def summary(res):
        return {k: x for k, x in res.items() if k not in ("valid", "kind")}

    for case in v["certificates"]["accept"]:
        cert, name = case["certificate"], case["name"]
        for form, raw in (("json", json.dumps(cert).encode()), ("binary", BIN.encode_certificate(cert)),
                          ("compact binary", BIN.encode_certificate_compact(cert))):
            (pok, pres), (gok, gres) = both(raw)
            agree(pok and gok and summary(gres) == pres, f"certificate {name} ({form}): {pres} vs {gres}")
        need = CE.verify_certificate(copy.deepcopy(cert))
        k, s = need["symbols_compared"], need["steps"]
        for m, st in [(k, s)] + ([(k - 1, s)] if k else []) + ([(k, s - 1)] if s else []):
            (pok, _), (gok, _) = both(json.dumps(cert).encode(), ["-max-symbols", str(m), "-max-steps", str(st)], m, st)
            agree(pok == gok == (m >= k and st >= s), f"certificate {name}: verdicts with bounds of {m} symbols, {st} steps")
        for key in ("nodes", "leaves"):
            for i in range(len(cert[key])):
                c = copy.deepcopy(cert)
                del c[key][i]
                (pok, _), (gok, _) = both(json.dumps(c).encode())
                agree(not pok and not gok, f"certificate {name} without {key}[{i}]")
    for case in v["certificates"]["reject"]:
        (pok, perr), (gok, gres) = both(json.dumps(case["certificate"]).encode())
        agree(not pok and not gok and perr in gres.get("error", ""), f"certificate {case['name']}: {perr} vs {gres}")
    for group in ("accept", "reject"):
        for case in v["receipts"][group]:
            (pok, pres), (gok, gres) = both(json.dumps(case["bundle"]).encode())
            agree(pok == gok == (group == "accept") and (not pok or summary(gres) == pres),
                  f"receipt {case['name']}: {pres} vs {gres}")
    # random byte flips of the binary forms: the same verdict, and the same summary when accepted
    rng = random.Random(11)
    blobs = [bytes.fromhex(d["hex"][2:]) for d in v["binary"]["proofs"] + v["binary"]["certificates"]]
    for blob in blobs:
        for _ in range(60):
            b = bytearray(blob)
            i = rng.randrange(len(b)) if rng.random() < 0.5 else rng.randrange(min(len(b), 120))
            b[i] ^= 1 << rng.randrange(8)
            (pok, pres), (gok, gres) = both(bytes(b))
            agree(pok == gok and (not pok or summary(gres) == pres), f"binary flip at {i}: {pres} vs {gres}")
    for case in v["binary"]["reject"]:
        (pok, _), (gok, _) = both(bytes.fromhex(case["hex"][2:]))
        agree(not pok and not gok, "binary reject: " + case["name"])
    # compact certificates (kind 0x03, SPEC 3.2): random bit flips, and the strings both must refuse,
    # with the reference's message
    for d in v["binary"]["compact"]:
        blob = bytes.fromhex(d["hex"][2:])
        for _ in range(20):
            b = bytearray(blob)
            i = rng.randrange(len(b)) if rng.random() < 0.5 else rng.randrange(min(len(b), 120))
            b[i] ^= 1 << rng.randrange(8)
            (pok, pres), (gok, gres) = both(bytes(b))
            binary = bytes(b).startswith(BIN.MAGIC)   # else read as JSON text: its UTF-8 messages are worded apart
            agree(pok == gok and (summary(gres) == pres if pok else not binary or pres in gres.get("error", "")),
                  f"compact {d['name']}: flip at {i}: {pres} vs {gres}")
    for case in v["binary"]["compact_reject"]:
        (pok, perr), (gok, gres) = both(bytes.fromhex(case["hex"][2:]))
        agree(not pok and not gok and perr in gres.get("error", ""), f"compact reject {case['name']}: {perr} vs {gres}")
    # -max-symbols also bounds what a compact certificate decodes to: 300 derived copies of one packed
    # letters piece (about 1.2 MB of leaves from 2.8 kB), at, below and above that size
    from gl1seq.leafcodec import encode_leaf
    codes = bytes(random.Random(9).choice((1, 2, 4, 8)) for _ in range(16384))
    leaf = encode_leaf("nuc", codes)
    U = BIN._uv
    blob = (BIN.MAGIC + bytes([BIN.KIND_SPLICE_COMPACT, A.DNA]) + U(0) + U(1) + b"\x02" + U(len(codes)) + U(len(leaf))
            + leaf + (0).to_bytes(8, "big") + bytes(32) + U(0) + U(300) + (b"\x01\x01\x01\x00\x00" + U(len(codes))) * 300)
    size = len(codes) + 300 * len(leaf)
    for m in (1_000_000, size - 1, size, 50_000_000):
        (pok, pres), (gok, gres) = both(blob, ["-max-symbols", str(m)], m)
        agree(not pok and not gok and (pres in gres.get("error", "")), f"compact bound {m}: {pres} vs {gres}")
    # JSON text read as gl1seq.certify.loads reads it: the same verdict, the reference's message
    raw = json.dumps(v["certificates"]["accept"][0]["certificate"]).encode()
    texts = [("a repeated key", True, raw.replace(b'"gsq"', b'"gsq": 3, "gsq"', 1)),
             ("a repeated key in a piece", True, raw.replace(b'"pieces": [{', b'"pieces": [{"x": 1, "x": 1, ', 1)),
             ("a fraction", True, raw.replace(b'"gsq": 3', b'"gsq": 3, "c": 1.5', 1)),
             ("an exponent", True, raw.replace(b'"gsq": 3', b'"gsq": 3, "c": 1e2', 1)),
             ("a byte-order mark", True, b"\xef\xbb\xbf" + raw),
             ("invalid UTF-8", False, raw.replace(b'"gsq": 3', b'"gsq": 3, "c": "\xff"', 1)),
             ("NaN", False, raw.replace(b'"gsq": 3', b'"gsq": 3, "c": NaN', 1)),
             ("-0 in an unread field", True, raw.replace(b'"gsq": 3', b'"gsq": 3, "c": -0', 1)),
             ("an integer as 20 digits", True, raw.replace(b'"profile": 1', b'"profile": "00000000000000000001"', 1)),
             ("an integer as 21 digits", False, raw.replace(b'"profile": 1', b'"profile": "000000000000000000001"', 1))]
    for what, same_message, text in texts:
        assert text != raw, what
        (pok, pres), (gok, gres) = both(text)
        agree(pok == gok and (summary(gres) == pres if pok else not same_message or pres in gres.get("error", "")),
              f"JSON text with {what}: {pres} vs {gres}")


def compare_maps_and_histories():
    """gsq-id -verify with -lift, -input, -loose, -origin and -trusted-root against
    gl1seq.api.verify_certificate and gl1seq.history (SPEC 9.1 coordinate maps, SPEC 10.4)."""
    from gl1seq import api as API
    from gl1seq.history import lift_history, verify_history
    with open(os.path.join(ROOT, "tests", "vectors", "splice_vectors.json")) as f:
        v = json.load(f)
    path = os.path.join(TMP, "m.json")

    def go(obj, args):
        with open(path, "w") as f:
            json.dump(obj, f)
        out = subprocess.run([GO, *args, "-verify", path], capture_output=True, text=True)
        return json.loads(out.stdout)

    def text(ivs):
        return ",".join("%d-%d" % (a, b) for a, b in ivs)

    certs = {c["name"]: c["certificate"] for c in v["certificates"]["accept"]}
    for m in v["maps"]:
        cert, ori = certs[m["certificate"]], m["origin"]["intervals"]
        for lf in m["lift"]:
            for strict in (True, False):
                py = API.verify_certificate(copy.deepcopy(cert), lf["intervals"], lf["input"], strict, ori)
                g = go(cert, ["-lift", text(lf["intervals"]), "-input", str(lf["input"]), "-origin", text(ori)]
                       + ([] if strict else ["-loose"]))
                agree(py == g, f"map {m['certificate']} input {lf['input']} strict {strict}: {py} vs {g}")
    rng = random.Random(23)
    for name, cert in certs.items():          # random lifts and origins through every certificate
        n = cert["output"]["n"]
        ivs = [sorted(rng.sample(range(max(n, 2) + 1), 2)) for _ in range(5)] + [[0, 0]]
        py = API.verify_certificate(copy.deepcopy(cert), ivs, 0, False, ivs)
        g = go(cert, ["-lift", text(ivs), "-loose", "-origin", text(ivs)])
        agree(py == g, f"random lift and origin through {name}")
    for case in v["receipts"]["accept"]:      # receipts: the certificate's map, or none by recomputation
        py = API.verify_certificate(copy.deepcopy(case["bundle"]), [[0, 100]], 0, True, [[0, 10]])
        g = go(case["bundle"], ["-lift", "0-100", "-origin", "0-10"])
        agree(py == g if py["valid"] else not g["valid"], f"receipt {case['name']} with -lift and -origin")

    def py_hist(b, trusted=None, ivs=None, strict=True):
        try:
            res = lift_history(copy.deepcopy(b), ivs, strict, trusted, 50_000_000, 4_000_000) if ivs is not None \
                else verify_history(copy.deepcopy(b), trusted, 50_000_000, 4_000_000)
            return {"valid": True, "kind": "history", **res}
        except Exception as e:
            return {"valid": False, "error": str(e)}

    for case in v["histories"]["accept"]:
        b, root = case["bundle"], case["trusted_root"]
        agree(py_hist(b, root) == go(b, ["-trusted-root", root]), "history " + case["name"])
        agree(py_hist(b) == go(b, []), "history %s without a trusted root" % case["name"])
        for strict in (True, False):
            ivs = case["lift"]["intervals"]
            agree(py_hist(b, None, ivs, strict) == go(b, ["-lift", text(ivs)] + ([] if strict else ["-loose"])),
                  "history %s lifted (strict %s)" % (case["name"], strict))
        other = "0x" + "00" * 32
        agree(not py_hist(b, other)["valid"] and not go(b, ["-trusted-root", other])["valid"], "another trusted root")
        agree(not go(b, ["-origin", "0-10"])["valid"], "a history has no origin")
    for case in v["histories"]["reject"]:
        py, g = py_hist(case["bundle"], case["trusted_root"]), go(case["bundle"], ["-trusted-root", case["trusted_root"]])
        agree(not py["valid"] and not g["valid"] and py["error"] in g["error"], "history reject %s: %s vs %s"
              % (case["name"], py, g))


def main():
    subprocess.run([GO_TOOL, "build", "-o", GO, "./cmd/gsq-id"], cwd=GO_DIR, check=True,
                   env=dict(os.environ, GOTOOLCHAIN="local", GOPROXY="off"))
    try:
        files = make_fasta()
        print("ids (gsq-id -json -assembly vs Repo.add_fasta):")
        for key, prof in (("dna", "dna"), ("dnagz", "dna"), ("dna", "rna"), ("protein", "protein"),
                          ("text", "text"), ("names", "dna")):
            compare_ids(files[key], prof)
        n0 = total
        compare_proofs(files)
        print(f"proofs: {total - n0} comparisons")
        n0 = total
        compare_certificates()
        print(f"certificates, receipts and binary forms: {total - n0} comparisons")
        n0 = total
        compare_maps_and_histories()
        print(f"coordinate maps and histories: {total - n0} comparisons")
    finally:
        shutil.rmtree(TMP)
    print(f"{total - bad}/{total} comparisons agree")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
