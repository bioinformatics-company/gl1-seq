"""Builds the cross-check fixture of the JavaScript port.

Writes three FASTA files made from the conformance vectors (DNA with soft-masked runs, an N run,
IUPAC codes, gaps, an empty record, U letters and a header whose name ends at a tab; protein with
CRLF line ends; text) and
crosscheck_expected.json: what the Python reference computes for them through repo.add_fasta
(sequence, soft-mask, view and assembly ids), plus refget/MD5 aliases, range proofs, top CIDs,
derivation receipts and a delta. The browser test (test.html) recomputes everything in
JavaScript and compares.

    python3 ports/js/fixtures/make_crosscheck.py           # rewrite the fixture
    python3 ports/js/fixtures/make_crosscheck.py --check   # compare with the stored fixture
"""
import json
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, ROOT)

from gl1seq import alphabet as A          # noqa: E402
from gl1seq import delta as DL            # noqa: E402
from gl1seq import derive as DV           # noqa: E402
from gl1seq import interop as IO          # noqa: E402
from gl1seq import repo as RP             # noqa: E402
from gl1seq import tree as T              # noqa: E402


def hx(b):
    return None if b is None else "0x" + bytes(b).hex()


def wrap(s, w):
    return [s[i:i + w] for i in range(0, len(s), w)]


def fasta_files():
    with open(os.path.join(ROOT, "tests", "vectors", "core_vectors.json")) as f:
        core = json.load(f)
    dna6000 = A.render(bytes.fromhex(core["sequences"][2]["codes"][2:]), A.DNA)
    prot9000 = A.render(bytes.fromhex(core["sequences"][4]["codes"][2:]), A.PROTEIN)
    leafmix = "".join(A.render(bytes.fromhex(x["codes"][2:]), A.DNA) for x in core["leaves"][5:9])
    s = list(dna6000)
    for i in range(4000, 4100):
        s[i] = "N"
    for a, b in ((100, 250), (2990, 3010), (5700, 5800), (5990, 6000)):
        for i in range(a, b):
            s[i] = s[i].lower()
    seq6000 = "".join(s)
    dna = [">seq6000 6000-symbol DNA from core_vectors, soft-masked, with an N run"] + wrap(seq6000, 60)
    dna += [">leafmix leaf vectors 5-8 joined: ACGT, ACGT+NNN, IUPAC with gaps, N x 1024"] + wrap(leafmix, 70)
    dna += [">tiny", "  AC GT\tNa cgtn  ", ">empty", "", ">uracil RNA letters read as DNA", "ACGUUU", "acgu"]
    dna += [">tabbed\tthe name ends at the tab, as samtools reads it", "GATTACA"]
    p = list(prot9000)
    for i in range(1000, 1100):
        p[i] = p[i].lower()
    prot = [">prot9000 9000 residues from core_vectors"] + wrap("".join(p), 60)
    prot += [">short with a stop", "MKWVTFISLLFLFSSAYS*", ">peptide", "acdefghik"]
    text = [">t1 printable bytes", "Hello-World:1", ">t2", "ACGT", "TTGA"]
    return [
        ("crosscheck_dna.fa", A.DNA, "\n".join(dna)),              # no newline at the end
        ("crosscheck_protein.fa", A.PROTEIN, "\r\n".join(prot) + "\r\n"),
        ("crosscheck_text.fa", A.TEXT, "\n".join(text) + "\n"),
    ]


def expected(write_fasta):
    tmp = tempfile.mkdtemp(prefix="gsq-js-crosscheck-")
    try:
        repo = RP.Repo(os.path.join(tmp, "repo"))
        out = {"note": "computed by the Python reference (gl1seq) through repo.add_fasta; see make_crosscheck.py",
               "files": []}
        for name, profile, text in fasta_files():
            path = os.path.join(HERE, name) if write_fasta else os.path.join(tmp, name)
            with open(path, "w", newline="") as f:
                f.write(text)
            res = repo.add_fasta(path, profile)
            recs = []
            for r in res["records"]:
                sid = bytes.fromhex(r["id"][2:])
                t = repo.load_tree(sid)
                codes = repo.codes(sid)
                e = {"name": r["name"], "n": r["n"], "id": r["id"], "leaves": r["leaves"], "depth": r["depth"],
                     "mask_id": r.get("mask_id"), "view_id": r.get("view_id"), "mask_runs": r.get("mask_runs", 0),
                     "refget": IO.refget_id(codes, profile), "md5": IO.md5_id(codes, profile), "cuts": t.cuts,
                     "top_cid": IO.cid_raw_keccak((b"\x00" + t.objects[t.top]) if t.depth == 0 else t.objects[t.top])}
                if t.n:
                    if len(t.cuts) > 1:
                        a, b = max(0, t.cuts[0] - 100), min(t.n, t.cuts[0] + 100)
                    else:
                        a, b = t.n // 3, min(t.n, t.n // 3 + 50)
                    e["proof"] = repo.prove(sid, a, b)
                recs.append(e)
            out["files"].append({"file": name, "profile": profile, "assembly_id": hx(res["assembly_id"]),
                                 "records": recs})
        # derivations and a delta on the DNA records
        dna = {r["name"]: r for r in out["files"][0]["records"]}
        seq = bytes.fromhex(dna["seq6000"]["id"][2:])
        mix = bytes.fromhex(dna["leafmix"]["id"][2:])
        sc, mc = repo.codes(seq), repo.codes(mix)
        derivs = []
        for op, inp, params in ((DV.OP_SLICE, seq, DV.slice_params(10, 4010)), (DV.OP_REVCOMP, mix, b""),
                                (DV.OP_TRANSLATE, mix, DV.translate_params(0, 1, False)),
                                (DV.OP_TRANSLATE, mix, DV.translate_params(1, 11, True)),
                                (DV.OP_CONVERT, seq, bytes([A.RNA]))):
            prof, oc = DV.run(op, [(A.DNA, repo.codes(inp))], params)
            oid = T.build(oc, prof).id
            derivs.append({"op": DV.OP_NAMES[op], "input": hx(inp), "params": hx(params), "output": hx(oid),
                           "receipt": hx(DV.receipt_id(op, [inp], params, oid))})
        letters = lambda s: A.normalize(s, A.DNA)[0]
        edits = [DL.Edit(10, 1, letters("T")), DL.Edit(500, 0, letters("ACGTACGT")), DL.Edit(1000, 5, b""),
                 DL.Edit(3000, 2, mc[:200]), DL.Edit(5990, 10, b"")]
        dt = DL.build_delta(edits, "nuc")
        res_codes = DL.apply(sc, edits)
        rid = T.build(res_codes, A.DNA).id
        delta = {"base": hx(seq), "edits": [[e.pos, e.dellen, A.render(e.ins, A.DNA)] for e in edits],
                 "records": [hx(r) for r in dt.records], "id": hx(dt.id), "result_id": hx(rid),
                 "receipt": hx(DV.receipt_id(DV.OP_APPLY, [seq], dt.id, rid)),
                 "normalized": [[e.pos, e.dellen, A.render(e.ins, A.DNA)] for e in DL.normalize(sc, edits)]}
        out["derivations"] = derivs
        out["delta"] = delta
        repo.close()
        return out
    finally:
        shutil.rmtree(tmp)


def main():
    check = "--check" in sys.argv
    out = expected(write_fasta=not check)
    path = os.path.join(HERE, "crosscheck_expected.json")
    if check:
        with open(path) as f:
            stored = json.load(f)
        for name, _, text in fasta_files():
            with open(os.path.join(HERE, name), newline="") as f:
                if f.read() != text:
                    print("MISMATCH: " + name + " differs from what the generator writes")
                    return 1
        if stored != out:
            print("MISMATCH: crosscheck_expected.json differs from the Python reference")
            return 1
        print("crosscheck fixture matches the Python reference")
        return 0
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
