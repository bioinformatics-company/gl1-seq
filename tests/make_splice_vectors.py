"""Generate the splice conformance vectors (tests/vectors/splice_vectors.json), SPEC 3.1.

* `splice`: piece tables over recipe inputs and the id of the canonical tree of their value
  (implementations may build the concatenation directly; the splice engine is an optimization);
* `certificates`: splice certificates (SPEC §9.1) every verifier must accept, and certificates it
  must refuse (wrong content, missing objects, tampered pieces or headers, outputs that have the
  right content but are not canonical trees);
* `receipts`: certified receipts, accepted and refused;
* `binary`: exact binary encodings (SPEC §6.1) of given proofs and certificates, and byte strings
  every decoder must refuse;
* `maps`: coordinate maps of accepted certificates (SPEC §9.1, informative) with lifted intervals
  (strict and loose) and traced origins;
* `histories`: a verifiable history (SPEC §10.4) every verifier must accept, with intervals lifted
  from its root to its head, and tampered copies it must refuse.

Inputs are recipes (SPEC §13): a list of ["rnd", seed, alphabet, n], ["lit", letters] and
["rep", letter, n] parts, concatenated. Deterministic; asserts that the reference accepts and
refuses as labelled.
"""
import json
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gl1seq import DNA, PROTEIN, TEXT, build, normalize  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import proof as P  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq import tree as T  # noqa: E402
from gl1seq.alphabet import AA_LETTERS  # noqa: E402
from gl1seq.hashing import keccak256  # noqa: E402
from gl1seq.leafcodec import encode_leaf, leaf_hash  # noqa: E402

rng = random.Random(31)


def hx(b):
    return "0x" + bytes(b).hex()


def stream(seed, n):
    out, j = bytearray(), 0
    while len(out) < n:
        out += keccak256(b"gl1-seq vectors" + seed.to_bytes(8, "big") + j.to_bytes(8, "big"))
        j += 1
    return bytes(out[:n])


def recipe(parts):
    out = []
    for p in parts:
        if p[0] == "rnd":
            out.append("".join(p[2][b % len(p[2])] for b in stream(p[1], p[3])))
        elif p[0] == "lit":
            out.append(p[1])
        else:
            out.append(p[1] * p[2])
    return "".join(out)


AA = AA_LETTERS[1:-1]          # residues without the gap and the stop
PRINTABLE = "".join(chr(c) for c in range(0x21, 0x7F))

INPUTS = {
    "dna_big": (DNA, [["rnd", 101, "ACGT", 700000], ["rep", "N", 60000], ["rnd", 102, "ACGT", 500000],
                      ["lit", "CAG" * 700], ["rnd", 103, "ACGTRYN", 300000], ["rep", "T", 25000],
                      ["rnd", 104, "ACGT", 700000]]),
    "dna_small": (DNA, [["rnd", 201, "ACGT", 150000]]),
    "dna_deep": (DNA, [["rnd", 211, "ACGT", 6000000]]),
    "dna_runs": (DNA, [["rnd", 301, "ACGT", 200000], ["rep", "N", 100000], ["rnd", 302, "ACGT", 300000]]),
    "dna_insert": (DNA, [["rnd", 351, "ACGT", 5000]]),
    "protein": (PROTEIN, [["rnd", 401, AA, 100000]]),
    "text": (TEXT, [["rnd", 501, PRINTABLE, 50000]]),
    "cds": (DNA, [["lit", "ATG"], ["rnd", 601, "ACGT", 2997]]),
}


class World:
    def __init__(self):
        self.store = {}
        self.codes = {}
        self.trees = {}
        for name, (prof, parts) in INPUTS.items():
            codes, _ = normalize(recipe(parts), prof)
            t = build(codes, prof)
            self.store.update(t.objects)
            self.codes[name] = codes
            self.trees[name] = t

    def T(self, name):
        return S.Tree.of(self.trees[name])

    def add(self, codes, prof):
        t = build(codes, prof)
        self.store.update(t.objects)
        return t


def pieces_json(world, pieces):
    names = {world.T(k): k for k in world.trees}
    out = []
    for pc in pieces:
        if isinstance(pc, S.Ref):
            out.append({"input": names[pc.tree], "start": pc.start, "end": pc.end})
        else:
            prof = next(iter({t.profile for t in names}))
            out.append({"letters": None, "codes": hx(pc.codes)})
    return out


def value(world, pieces):
    names = {world.T(k): k for k in world.trees}
    out = bytearray()
    for pc in pieces:
        out += world.codes[names[pc.tree]][pc.start:pc.end] if isinstance(pc, S.Ref) else pc.codes
    return bytes(out)


def history_vectors(w):
    """A small curated branch with an edit, an insertion by reference and a merge, made through
    the service layer with a fixed clock so that commit ids are deterministic."""
    import itertools
    import shutil
    import tempfile
    import types
    from gl1seq import repo as RP
    from gl1seq.alphabet import render
    from gl1seq.api import Service
    from gl1seq.history import HistoryError, lift_history, verify_history
    clock = itertools.count(1761264000, 60)
    saved = RP._time
    RP._time = types.SimpleNamespace(time=lambda: next(clock))
    d = tempfile.mkdtemp()
    try:
        svc = Service(os.path.join(d, "h.gsq"))
        fa = os.path.join(d, "h.fa")
        with open(fa, "w") as f:
            f.write(">chrH\n" + render(w.codes["dna_small"][:60000], DNA) + "\n")
        root = svc.add(fasta_path=fa, message="root", branch="main")
        root_sid = root["sequences"][0]["id"]
        svc.edit("main:chrH", [{"pos": 1000, "del": 1, "ins": "G"}], message="fix one base", branch="main",
                 meta={"agent": "curator-a"})
        svc.branch("side", "main")
        svc.edit("main:chrH", [{"pos": 30000, "del": 0, "ins": "ACGT" * 1250}], message="insert 5 kb", branch="main",
                 meta={"agent": "curator-a"})
        svc.edit("side:chrH", [{"pos": 50000, "del": 30}], message="delete 30 bases", branch="side",
                 meta={"agent": "curator-b"})
        svc.merge("main", "side", message="merge side", branch="main")
        h = json.loads(json.dumps(svc.history("main:chrH")))
        # the merged sequence certified from its letters alone: valid, but unrelated to its parent
        merged = bytes.fromhex(h["entries"][3]["sequence"][2:])
        letters_only = C.certify(svc.repo.get, [S.Lit(svc.repo.codes(merged))], svc.repo.seq_tree(merged))
        svc.repo.close()
    finally:
        RP._time = saved
        shutil.rmtree(d, ignore_errors=True)
    kinds = [("certified_receipt" in e, "input_certificates" in e.get("certified_receipt", {}), "certificate" in e)
             for e in h["entries"]]
    assert kinds[1][0] and kinds[2][0] and kinds[2][1] and kinds[3][2], kinds
    ivs = [[10, 20], [999, 1002], [29990, 30010], [40000, 40010], [50010, 50020], [50025, 50040], [59990, 60000]]
    summary = verify_history(json.loads(json.dumps(h)), trusted_root=root_sid)
    res = {"accept": [{"name": "curated_branch", "trusted_root": root_sid, "bundle": h, "summary": summary,
                       "lift": {"intervals": ivs,
                                "strict": lift_history(json.loads(json.dumps(h)), ivs, True)["lifted"],
                                "loose": lift_history(json.loads(json.dumps(h)), ivs, False)["lifted"]}}],
           "reject": []}

    def bad(name, why, change, trusted=root_sid):
        b = json.loads(json.dumps(h))
        change(b)
        try:
            verify_history(b, trusted_root=trusted)
        except HistoryError as e:
            res["reject"].append({"name": name, "why": why, "error": str(e), "trusted_root": trusted, "bundle": b})
            return
        raise AssertionError("reference accepted history " + name)

    def set_agent(b):
        b["entries"][1]["meta"]["agent"] = "mallory"
    bad("meta_tampered", "a commit's metadata no longer hashes to its id", set_agent)
    bad("commit_left_out", "the chain skips a commit", lambda b: b["entries"].pop(1))
    bad("uncertified_change", "a change carries no certificate", lambda b: b["entries"][3].pop("certificate"))
    bad("inserted_sequence_uncertified", "an inserted sequence is not certified from its letters",
        lambda b: b["entries"][2]["certified_receipt"].pop("input_certificates"))

    def plain_for_script(b):
        e = b["entries"][1]
        e["certificate"] = e.pop("certified_receipt")["certificate"]
    bad("recorded_script_not_certified", "the commit records an edit script, but a plain certificate "
        "proves some piece table, not that script", plain_for_script)

    def from_letters(b):
        b["entries"][3]["certificate"] = json.loads(json.dumps(letters_only))
    bad("change_from_letters_only", "the change's certificate does not start from the previous sequence",
        from_letters)

    def two_proofs(b):
        b["entries"][3]["certified_receipt"] = b["entries"][2]["certified_receipt"]
    bad("change_with_two_proofs", "a change carries one proof: a second, unverified one could be lifted through",
        two_proofs)

    def wrong_head(b):
        b["head"] = b["entries"][2]["commit"]
    bad("head_misstated", "the bundle's head is not its last commit", wrong_head)

    def wrong_root(b):
        b["root_sequence"] = b["entries"][1]["sequence"]
    bad("root_sequence_misstated", "the bundle's root_sequence is not its first sequence", wrong_root)
    bad("wrong_trusted_root", "the history does not start at the trusted root", lambda b: None, trusted=hx(bytes(32)))

    def misstate(b):
        b["entries"][3]["sequence"] = b["entries"][2]["sequence"]
    bad("sequence_misstated", "the stated sequence is not the commit's", misstate)

    def swap_receipt(b):
        b["entries"][1]["certified_receipt"] = b["entries"][2]["certified_receipt"]
    bad("receipt_of_another_commit", "the receipt does not apply to the previous sequence", swap_receipt)
    return res


def BIN_pack4(codes):
    from gl1seq.leafcodec import _pack4
    return _pack4(codes)


def main():
    w = World()
    big, small = w.T("dna_big"), w.T("dna_small")
    tb = w.trees["dna_big"]
    xb = w.codes["dna_big"]
    nb = len(xb)
    cuts = tb.cuts
    lvl1 = [0]
    for h, ln in tb.levels[1]:
        lvl1.append(lvl1[-1] + ln)

    def alt(p):
        return bytes([next(c for c in (1, 2, 4, 8) if c != xb[p])])

    def nonN(lo, hi):
        while True:
            p = rng.randrange(lo, hi)
            if xb[p] in (1, 2, 4, 8):
                return p

    c5 = cuts[len(cuts) // 3]
    cases = [
        ("snv", DNA, S.edit_pieces(big, [(p, 1, alt(p)) for p in [nonN(10000, nb - 10000)]])),
        ("snv_depth3", DNA, S.edit_pieces(w.T("dna_deep"), [(3141592, 1, bytes([1 if w.codes["dna_deep"][3141592] != 1 else 2]))])),
        ("slice_depth3", DNA, [S.Ref(w.T("dna_deep"), 271828, 5000000)]),
        ("deletion_20", DNA, S.edit_pieces(big, [(nonN(10000, nb - 10000), 20, b"")])),
        ("insertion_at_leaf_boundary", DNA, S.edit_pieces(big, [(c5, 0, normalize("GATTA", DNA)[0])])),
        ("delete_one_whole_leaf", DNA, S.edit_pieces(big, [(cuts[10], cuts[11] - cuts[10], b"")])),
        ("insert_at_start", DNA, S.edit_pieces(big, [(0, 0, normalize("CCCC", DNA)[0])])),
        ("delete_tail", DNA, S.edit_pieces(big, [(nb - 100, 100, b"")])),
        ("three_edits", DNA, S.edit_pieces(big, sorted([(p, 1, alt(p)) for p in (nonN(1000, 500000), nonN(600000, 1200000))]
                                                       + [(nonN(1400000, 2000000), 3, normalize("ACGTACGT", DNA)[0])]))),
        ("insert_in_N_run", DNA, S.edit_pieces(big, [(730000, 0, normalize("NNN", DNA)[0])])),
        ("slice_one_node", DNA, [S.Ref(big, lvl1[3], lvl1[4])]),
        ("slice_random", DNA, [S.Ref(big, 123457, 1876543)]),
        ("slice_whole", DNA, [S.Ref(big, 0, nb)]),
        ("concat_three", DNA, [S.Ref(small, 0, small.n), S.Ref(w.T("dna_runs"), 0, w.T("dna_runs").n), S.Ref(small, 0, small.n)]),
        ("translocation", DNA, [S.Ref(big, 0, 400000), S.Ref(big, 1500000, 1800000), S.Ref(big, 400000, 1500000), S.Ref(big, 1800000, nb)]),
        ("duplication", DNA, [S.Ref(big, 0, 900000), S.Ref(big, 800000, nb)]),
        ("protein_edits", PROTEIN, S.edit_pieces(w.T("protein"), [(5000, 1, bytes([5])), (70000, 0, bytes([1, 2, 3, 4, 5, 6]))])),
        ("text_concat", TEXT, [S.Ref(w.T("text"), 0, 20000), S.Lit(b"gl1-seq"), S.Ref(w.T("text"), 20000, 50000)]),
        ("literal_only", DNA, [S.Lit(normalize(recipe([["rnd", 701, "ACGT", 3000]]), DNA)[0])]),
        ("long_literal", DNA, [S.Ref(small, 0, 1000),
                               S.Lit(normalize(recipe([["rnd", 702, "ACGT", 30000], ["rep", "N", 500],
                                                       ["rnd", 703, "ACGTRY", 9500]]), DNA)[0]),
                               S.Ref(small, 1000, small.n)]),
        ("empty", DNA, []),
    ]
    out = {"spec": "gl1-seq v3.2", "inputs": {k: {"profile": p, "recipe": r} for k, (p, r) in INPUTS.items()},
           "input_ids": {k: hx(t.id) for k, t in w.trees.items()},
           "input_depths": {k: t.depth for k, t in w.trees.items()},
           "splice": [], "certificates": {"accept": [], "reject": []}, "receipts": {"accept": [], "reject": []},
           "binary": {}}
    certs = {}
    for name, prof, pieces in cases:
        r = S.splice(w.store.get, pieces, prof)
        want = build(value(w, pieces), prof)
        assert (r.tree.n, r.tree.top) == (want.n, want.top), name
        cert = C.certify(w.store.get, pieces, r.tree, r.objects)
        summ = C.verify_certificate(cert)
        certs[name] = (cert, r, pieces)
        names = {w.T(k): k for k in w.trees}
        out["splice"].append({
            "name": name, "profile": prof,
            "pieces": [{"input": names[pc.tree], "start": pc.start, "end": pc.end} if isinstance(pc, S.Ref)
                       else {"codes": hx(pc.codes)} for pc in pieces],
            "output": {"n": r.tree.n, "top": hx(r.tree.top), "id": hx(r.tree.id)}})
        # the walk's work, counted as SPEC 9.1 defines it: verifiers given a bound between these
        # numbers and above must agree on the verdict
        out["certificates"]["accept"].append({"name": name, "certificate": cert,
                                              "walk": {"steps": summ["steps"],
                                                       "symbols_compared": summ["symbols_compared"]}})

    # ------------------------------------------------------------------ certificates to refuse
    def refuse(name, cert, why):
        try:
            C.verify_certificate(json.loads(json.dumps(cert)))
        except (C.CertError, ValueError, KeyError) as e:
            out["certificates"]["reject"].append({"name": name, "why": why, "error": str(e), "certificate": cert})
            return
        raise AssertionError("reference accepted %s" % name)

    xs = w.codes["dna_small"]
    ps = xs.find(b"\x01", 70000)
    snv_small = S.edit_pieces(small, [(ps, 1, b"\x02")])
    r = S.splice(w.store.get, snv_small, DNA)
    base_cert = C.certify(w.store.get, snv_small, r.tree, r.objects)
    C.verify_certificate(base_cert)
    ts = w.trees["dna_small"]
    c = json.loads(json.dumps(base_cert))
    c["output"] = {"id": hx(small.id), "n": small.n, "top": hx(small.top)}
    c["nodes"] = c["nodes"] + [hx(ts.objects[small.top])]
    refuse("claims_the_unedited_input", c, "the output's content is not the pieces' (the edit is missing)")
    for key, label in (("nodes", "missing_node"), ("leaves", "missing_leaf")):
        c = json.loads(json.dumps(base_cert))
        del c[key][len(c[key]) // 2]
        refuse(label, c, "an object the procedure needs is missing")
    c = json.loads(json.dumps(base_cert))
    c["pieces"][2]["start"] += 1
    refuse("piece_shifted", c, "a piece range differs from the content")
    c = json.loads(json.dumps(base_cert))
    c["pieces"][1] = {"letters": "G"}
    refuse("wrong_letters", c, "the literal differs from the content")
    c = json.loads(json.dumps(base_cert))
    c["pieces"][1] = {"letters": "c"}
    refuse("lowercase_letters", c, "letters must be uppercase")
    c = json.loads(json.dumps(certs["literal_only"][0]))
    assert "T" in c["pieces"][0]["letters"]
    c["pieces"][0]["letters"] = c["pieces"][0]["letters"].replace("T", "U")
    refuse("letters_spell_T_as_U", c, "right content, but letters must be the profile's spelling (U only in RNA)")
    c = json.loads(json.dumps(base_cert))
    c["pieces"][0]["input"] = 5
    refuse("missing_input", c, "a piece names an input the certificate does not have")
    c = json.loads(json.dumps(base_cert))
    c["output"]["id"] = hx(bytes(32))
    refuse("output_id_mismatch", c, "the output id does not hash from its header")
    c = json.loads(json.dumps(base_cert))
    c["inputs"].append({"n": 0, "top": hx(bytes(32))})
    refuse("empty_input_with_a_top", c, "an empty sequence's only canonical top is the empty leaf")
    c = json.loads(json.dumps(base_cert))
    c["leaves"].append("0x")
    refuse("empty_object", c, "no valid object is empty (and the binary form could not carry one)")
    c = json.loads(json.dumps(base_cert))
    c["leaves"].append("0x" + "01" * (5 + 16384 + 1))
    refuse("object_too_large", c, "no valid leaf is longer than 16,389 bytes (the binary decoder refuses one)")
    c = json.loads(json.dumps(base_cert))
    del c["pieces"][-1]
    refuse("output_longer_than_pieces", c, "the pieces end before the output does")
    # right content, not canonical: CONCAT that keeps the first input's last leaf
    y = w.trees["dna_runs"]
    objs = {}
    levels = T.build_levels(list(ts.leaves) + list(y.leaves), objs)
    forged = S.Tree(DNA, ts.n + y.n, levels[-1][0][0])
    canon = build(xs + w.codes["dna_runs"], DNA)
    assert forged.top != canon.top
    everything = dict(w.store)
    everything.update(objs)
    concat = [S.Ref(small, 0, small.n), S.Ref(w.T("dna_runs"), 0, y.n)]
    def forged_cert(source, pieces, out_tree):
        """The certificate a cheating prover sends: the objects the procedure opens, up to the
        check that fails."""
        src = C._StoreSource(source.get)
        walk = C._Walk(src, DNA)
        for pc in pieces:
            if isinstance(pc, S.Ref):
                walk.top_level(pc.tree.top, pc.tree.n, "input")
        try:
            walk.run(out_tree, C._input_deque(walk, pieces))
        except C.CertError:
            pass
        else:
            raise AssertionError("forged statement accepted")
        ins = []
        for pc in pieces:
            if isinstance(pc, S.Ref) and pc.tree not in ins:
                ins.append(pc.tree)
        return {"gsq": 3, "kind": "splice", "profile": DNA,
                "inputs": [{"id": hx(t.id), "n": t.n, "top": hx(t.top)} for t in ins],
                "pieces": [{"input": ins.index(pc.tree), "start": pc.start, "end": pc.end} for pc in pieces],
                "output": {"id": hx(out_tree.id), "n": out_tree.n, "top": hx(out_tree.top)},
                "nodes": [hx(x) for x in src.used_nodes.values()], "leaves": [hx(x) for x in src.used_leaves.values()]}

    refuse("concat_keeps_last_leaf", forged_cert(everything, concat, forged),
           "right content; the first input's last leaf is not valid as an inner leaf")
    # right content, invalid cut: the first leaf split in two
    h0, l0 = ts.leaves[0]
    a_, b_ = encode_leaf("nuc", xs[:500]), encode_leaf("nuc", xs[500:l0])
    split = [(leaf_hash(a_), 500), (leaf_hash(b_), l0 - 500)] + list(ts.leaves[1:])
    objs = {}
    levels = T.build_levels(split, objs)
    forged = S.Tree(DNA, ts.n, levels[-1][0][0])
    everything.update(objs)
    everything[leaf_hash(a_)], everything[leaf_hash(b_)] = a_, b_
    refuse("leaf_split_without_anchor", forged_cert(everything, [S.Ref(small, 0, small.n)], forged),
           "right content; a leaf ends where the cut rule does not cut")
    # an extra level: the canonical top under a one-child node
    node = T.encode_node(ts.depth + 1, [(small.top, small.n)])
    everything[T.K(node)] = node
    refuse("extra_level", forged_cert(everything, [S.Ref(small, 0, small.n)], S.Tree(DNA, small.n, T.K(node))),
           "right content; a top with one child is not canonical")

    # ------------------------------------------------------------------ certified receipts
    def receipt_ok(name, bundle):
        summary = C.verify_receipt_bundle(json.loads(json.dumps(bundle)))
        out["receipts"]["accept"].append({"name": name, "bundle": bundle,
                                          "assumes_canonical": summary["assumes_canonical"]})

    def receipt_bad(name, bundle, why):
        try:
            C.verify_receipt_bundle(json.loads(json.dumps(bundle)))
        except (C.CertError, ValueError, KeyError) as e:
            out["receipts"]["reject"].append({"name": name, "why": why, "error": str(e), "bundle": bundle})
            return
        raise AssertionError("reference accepted receipt %s" % name)

    sl = C.certify_receipt(w.store.get, DV.OP_SLICE, [small], DV.slice_params(1000, 120000))
    receipt_ok("slice", sl)
    cc = C.certify_receipt(w.store.get, DV.OP_CONCAT, [small, w.T("dna_runs")], b"")
    receipt_ok("concat", cc)
    ins_ref = w.T("dna_insert")
    edits = [DL.Edit(ps, 1, b"\x02"), DL.Edit(90000, 0, normalize("ACGT" * 50, DNA)[0]),
             DL.Edit(120000, 10, w.codes["dna_insert"])]
    dt = DL.build_delta(edits, "nuc", by_ref=lambda codes: ins_ref.id if codes == w.codes["dna_insert"] else None)
    ap = C.certify_receipt(w.store.get, DV.OP_APPLY, [small], dt.id, dt.records, {ins_ref.id: ins_ref})
    assert list(ap["input_certificates"]) == [hx(ins_ref.id)]
    receipt_ok("apply_raw_inline_and_by_reference", ap)
    ap_bare = json.loads(json.dumps(ap))
    del ap_bare["input_certificates"]
    receipt_ok("apply_by_reference_assumed", ap_bare)        # valid; assumes the inserted sequence canonical
    tr = C.certify_recompute(w.store.get, DV.OP_TRANSLATE, [w.T("cds")], DV.translate_params(0, 1, False))
    receipt_ok("translate_by_recomputation", tr)
    b = json.loads(json.dumps(sl))
    b["receipt"] = hx(bytes(32))
    receipt_bad("wrong_receipt_id", b, "the receipt id does not match op, inputs, params and output")
    b = json.loads(json.dumps(sl))
    b["params"] = hx(DV.slice_params(1000, 120001))
    receipt_bad("params_changed", b, "the certificate proves another slice")
    b = json.loads(json.dumps(ap))
    del b["delta_records"][0]
    receipt_bad("delta_record_missing", b, "the records do not rebuild the delta id")
    b = json.loads(json.dumps(cc))
    b["inputs"] = b["inputs"][::-1]
    receipt_bad("concat_order", b, "the certificate's pieces are not the op's")
    b = json.loads(json.dumps(tr))
    p0 = b["recompute"]["proofs"][0]
    b["recompute"]["proofs"][0] = P.prove(w.trees["cds"], 3, w.trees["cds"].n)
    receipt_bad("partial_proof", b, "recomputation needs whole-sequence proofs")
    b = json.loads(json.dumps(ap))
    b["input_certificates"][hx(ins_ref.id)] = C.certify(w.store.get, [S.Ref(ins_ref, 0, ins_ref.n)], ins_ref)
    receipt_bad("input_certificate_not_from_letters", b,
                "an inserted sequence must be certified from its letters alone")
    b = json.loads(json.dumps(ap))
    b["input_certificates"][hx(small.id)] = b["input_certificates"][hx(ins_ref.id)]
    receipt_bad("input_certificate_for_another_sequence", b,
                "input certificates are only for sequences the delta inserts by reference")
    b = json.loads(json.dumps(sl))
    b["certificate"]["inputs"].append({"id": hx(ins_ref.id), "n": ins_ref.n, "top": hx(ins_ref.top)})
    receipt_bad("certificate_with_unused_input", b, "the certificate's inputs are the derivation's, no others")

    # ------------------------------------------------------------------ binary encodings
    p1 = P.prove(w.trees["dna_small"], 77777, 77778)
    p2 = P.prove(w.trees["dna_small"], 10000, 11000)
    bc1 = base_cert
    bc2 = certs["text_concat"][0]
    out["binary"]["proofs"] = [{"json": p, "hex": hx(BIN.encode_proof(p))} for p in (p1, p2)]
    out["binary"]["certificates"] = [{"json": c, "hex": hx(BIN.encode_certificate(c))} for c in (bc1, bc2)]
    for d in out["binary"]["proofs"]:
        assert BIN.decode_proof(bytes.fromhex(d["hex"][2:])) == d["json"]
    for d in out["binary"]["certificates"]:
        back = BIN.decode_certificate(bytes.fromhex(d["hex"][2:]))
        C.verify_certificate(back)
    good = BIN.encode_proof(p1)
    goodc = BIN.encode_certificate(bc1)
    bad = [
        ("bad_magic", b"GSR\x03" + good[4:]),
        ("version_2", b"GSQ\x02" + good[4:]),
        ("unknown_kind", good[:4] + b"\x07" + good[5:]),
        ("truncated", good[:-1]),
        ("trailing_byte", good + b"\x00"),
        ("non_minimal_varint", good[:4 + 1 + 1 + 8 + 32 + 8 + 8] + b"\x80\x00"),
        ("node_too_long", good[:4 + 1 + 1 + 8 + 32 + 8 + 8] + b"\x01" + BIN._uv(2564) + b"\x01" * 2564 + b"\x00"),
        ("literal_code_out_of_range", None),
    ]
    rej = []
    for name, data in bad:
        if data is None:
            # a certificate whose literal piece holds code 16 (no such nucleotide code)
            c = json.loads(json.dumps(bc1))
            raw = bytearray(BIN.encode_certificate(c))
            i = raw.find(b"\x01\x01" + bytes([2]))       # piece tag 1, length 1, code 2 (C)
            assert i > 0
            raw[i + 2] = 16
            data = bytes(raw)
        try:
            BIN.decode(data)
        except (BIN.BinaryError, ValueError):
            rej.append({"name": name, "hex": hx(data)})
            continue
        raise AssertionError("binary decoder accepted " + name)
    out["binary"]["reject"] = rej

    # ------------------------------------------------------------------ compact certificates (kind 0x03)
    out["binary"]["compact"] = []
    for name in ("snv", "three_edits", "insertion_at_leaf_boundary", "translocation", "slice_random",
                 "duplication", "protein_edits", "text_concat", "literal_only", "long_literal",
                 "insert_in_N_run", "empty"):
        c = certs[name][0]
        raw = BIN.encode_certificate_compact(c)
        assert BIN.decode(raw) == c, name                 # decoding gives the certificate back exactly
        C.verify_certificate(BIN.decode(raw))
        out["binary"]["compact"].append({"name": name, "hex": hx(raw), "bytes": len(raw),
                                         "plain_bytes": len(BIN.encode_certificate(c))})
    base = certs["three_edits"][0]
    head, pcs, tail, nds, lvs = BIN._compact_parts(base)
    lit_n = [i for i, e in enumerate(nds) if e[0] == 0]
    der_n = [i for i, e in enumerate(nds) if e[0] == 1]
    lit_l = [i for i, e in enumerate(lvs) if e[0] == 0]
    der_l = [i for i, e in enumerate(lvs) if e[0] == 1]
    assert der_n and der_l and len(der_n) >= 2
    from gl1seq.leafcodec import decode_leaf
    from gl1seq.tree import decode_node
    nb_kids = len(decode_node(bytes.fromhex(base["nodes"][lit_n[0]][2:]))[1])
    lit_leaf_len = len(decode_leaf(bytes.fromhex(base["leaves"][lit_l[0]][2:]))[1])
    letters_ix = max((i for i, d in enumerate(base["pieces"]) if "letters" in d),
                     key=lambda i: (len(base["pieces"][i]["letters"]), -i))     # ACGTACGT: N2R is canonical
    ref_ix = next(i for i, d in enumerate(base["pieces"]) if "input" in d)
    U = BIN._uv

    def asm(pieces=None, nodes=None, leaves=None, extra=b""):
        pieces = pcs if pieces is None else pieces
        nodes = nds if nodes is None else nodes
        leaves = lvs if leaves is None else leaves
        return (head + U(len(pieces)) + b"".join(pieces) + tail + U(len(nodes)) + b"".join(nodes)
                + U(len(leaves)) + b"".join(leaves) + extra)

    def with_node(i, e):
        x = list(nds)
        x[i] = e
        return asm(nodes=x)

    def with_leaf(i, e):
        x = list(lvs)
        x[i] = e
        return asm(leaves=x)

    def with_piece(i, e):
        x = list(pcs)
        x[i] = e
        return asm(pieces=x)

    good = asm()
    assert good == BIN.encode_certificate_compact(base)
    lv1 = bytes([1])
    dn, dl = der_n[0], der_l[0]
    from gl1seq.leafcodec import encode_leaf as _enc
    letters_codes = normalize(base["pieces"][letters_ix]["letters"], DNA)[0]
    bad_c = [
        ("compact_unknown_object_tag", with_node(dn, b"\x02" + nds[dn][1:])),
        ("compact_base_is_derived", with_node(dn, b"\x01" + U(der_n[1]) + lv1 + U(1) + b"\x00" + U(0) + U(1))),
        ("compact_base_missing", with_node(dn, b"\x01" + U(len(nds)) + lv1 + U(1) + b"\x00" + U(0) + U(1))),
        ("compact_child_range_outside", with_node(dn, b"\x01" + U(lit_n[0]) + lv1 + U(1) + b"\x00" + U(0) + U(nb_kids + 1))),
        ("compact_child_range_empty", with_node(dn, b"\x01" + U(lit_n[0]) + lv1 + U(1) + b"\x00" + U(1) + U(1))),
        ("compact_node_without_children", with_node(dn, b"\x01" + U(lit_n[0]) + lv1 + U(0))),
        ("compact_node_with_65_children", with_node(dn, b"\x01" + U(lit_n[0]) + lv1 + U(65)
                                                     + (b"\x01" + bytes(32) + U(1)) * 65)),
        ("compact_new_child_of_length_0", with_node(dn, b"\x01" + U(lit_n[0]) + lv1 + U(1) + b"\x01" + bytes(32) + U(0))),
        ("compact_node_at_level_0", with_node(dn, b"\x01" + U(lit_n[0]) + b"\x00" + U(1) + b"\x00" + U(0) + U(1))),
        ("compact_leaf_from_derived_leaf", with_leaf(dl, b"\x01" + U(1) + b"\x00" + U(dl) + U(0) + U(1))),
        ("compact_leaf_segment_outside", with_leaf(dl, b"\x01" + U(1) + b"\x00" + U(lit_l[0]) + U(0) + U(lit_leaf_len + 1))),
        ("compact_leaf_segment_empty", with_leaf(dl, b"\x01" + U(1) + b"\x00" + U(lit_l[0]) + U(5) + U(5))),
        ("compact_leaf_from_a_ref_piece", with_leaf(dl, b"\x01" + U(1) + b"\x01" + U(ref_ix) + U(0) + U(1))),
        ("compact_leaf_without_segments", with_leaf(dl, b"\x01" + U(0))),
        ("compact_leaf_longer_than_lmax", with_leaf(dl, b"\x01" + U(17) + (b"\x00" + U(lit_l[0]) + U(0) + U(1000)) * 17)),
        ("compact_empty_literal_object", with_node(lit_n[0], b"\x00" + U(0))),
        ("compact_letters_of_another_family", with_piece(letters_ix, b"\x02" + U(len(letters_codes))
                                                         + U(len(_enc("aa", bytes([1] * len(letters_codes)))))
                                                         + _enc("aa", bytes([1] * len(letters_codes))))),
        ("compact_letters_not_canonical", with_piece(letters_ix, b"\x02" + U(len(letters_codes))
                                                     + U(5 + (len(letters_codes) + 1) // 2) + b"\x02"
                                                     + len(letters_codes).to_bytes(4, "big")
                                                     + BIN_pack4(letters_codes))),
        ("compact_letters_count_too_large", with_piece(letters_ix, b"\x02" + U(len(letters_codes) + 1)
                                                       + pcs[letters_ix][1 + len(U(len(letters_codes))):])),
        ("compact_unknown_piece_tag", with_piece(letters_ix, b"\x03" + U(len(letters_codes)) + letters_codes)),
        ("compact_plain_letter_out_of_range", with_piece(letters_ix, b"\x01" + U(len(letters_codes))
                                                         + bytes([16]) + letters_codes[1:])),
        ("compact_trailing_byte", good + b"\x00"),
        ("compact_truncated", good[:-1]),
        ("compact_unknown_segment_kind", with_leaf(dl, b"\x01" + U(1) + b"\x02" + U(lit_l[0]) + U(0) + U(1))),
        ("compact_literal_object_too_large", with_node(lit_n[0], b"\x00" + U(BIN.MAX_NODE + 1))),
    ]
    # a base that does not decode as a node, and source leaves that do not decode strictly in the
    # profile's family (3.2: found missing from the vectors by the Go port)
    xs = list(nds)
    xs[lit_n[0]] = b"\x00" + U(41) + b"\x02" + bytes(40)
    xs[dn] = b"\x01" + U(lit_n[0]) + lv1 + U(1) + b"\x00" + U(0) + U(1)
    bad_c.append(("compact_base_not_a_node", asm(nodes=xs)))
    other = _enc("aa", bytes([1, 2, 3]))
    n2r_where_n4 = b"\x01" + (2).to_bytes(4, "big") + b"\x00\x00\x10"     # AC as N2R, where N4 is canonical
    for name, src in (("compact_source_leaf_of_another_family", other),
                      ("compact_source_leaf_not_canonical", n2r_where_n4)):
        ys = list(lvs)
        ys[lit_l[0]] = b"\x00" + U(len(src)) + src
        ys[dl] = b"\x01" + U(1) + b"\x00" + U(lit_l[0]) + U(0) + U(1)
        bad_c.append((name, asm(leaves=ys)))
    # a literal longer than Lmax split into a short first chunk
    lc = certs["long_literal"][0]
    lh, lp, lt, ln_, ll = BIN._compact_parts(lc)
    li = next(i for i, d in enumerate(lc["pieces"]) if "letters" in d)
    lcodes = normalize(lc["pieces"][li]["letters"], DNA)[0]
    ch1, ch2 = _enc("nuc", lcodes[:1000]), _enc("nuc", lcodes[1000:])
    lp2 = list(lp)
    lp2[li] = b"\x02" + U(len(lcodes)) + U(len(ch1)) + ch1 + U(len(ch2)) + ch2 if len(lcodes) - 1000 <= 16384 else None
    if lp2[li] is None:
        chunks = [lcodes[:1000]] + [lcodes[i:i + 16384] for i in range(1000, len(lcodes), 16384)]
        lp2[li] = b"\x02" + U(len(lcodes)) + b"".join(U(len(_enc("nuc", x))) + _enc("nuc", x) for x in chunks)
    bad_c.append(("compact_letters_chunk_not_lmax", lh + U(len(lp2)) + b"".join(lp2) + lt + U(len(ln_)) + b"".join(ln_)
                  + U(len(ll)) + b"".join(ll)))
    crej = []
    for name, data in bad_c:
        try:
            BIN.decode(data)
        except (BIN.BinaryError, ValueError) as e:
            crej.append({"name": name, "error": str(e), "hex": hx(data)})
            continue
        raise AssertionError("compact decoder accepted " + name)
    out["binary"]["compact_reject"] = crej

    # ------------------------------------------------------------------ coordinate maps (SPEC 9.1, informative)
    out["maps"] = []
    queries = [
        ("snv", [(0, [[0, 100], [61400, 61600], [61498, 61499], [61499, 61500], [61498, 61498], [61499, 61499],
                      [2287000, 2287100]])], [[61490, 61510], [0, 10]]),
        ("duplication", [(0, [[850000, 850100], [100, 200], [899990, 900010], [2000000, 2000001]])],
         [[899990, 900010], [900000, 900005]]),
        ("translocation", [(0, [[1500000, 1500100], [399990, 400010], [0, 10], [1799995, 1800005]])],
         [[399990, 400010], [700000, 700010]]),
        ("concat_three", [(0, [[100, 200], [149990, 150000]]), (1, [[0, 10], [599990, 600000]])],
         [[149990, 150010], [749995, 750005]]),
        ("insertion_at_leaf_boundary", [(0, [[761000, 761020], [761000, 761010], [761010, 761020]])], [[761005, 761012]]),
        ("three_edits", [(0, [[59920, 59940], [1000, 2000]])], [[59925, 59935]]),
    ]
    for name, lifts, origins in queries:
        _, segs = C.coordinate_map(certs[name][0])
        out["maps"].append({
            "certificate": name,
            "segments": [list(sg) for sg in segs],
            "lift": [{"input": k, "intervals": ivs,
                      "strict": [[list(x) for x in im] for im in C.lift(segs, ivs, k, True)],
                      "loose": [[list(x) for x in im] for im in C.lift(segs, ivs, k, False)]} for k, ivs in lifts],
            "origin": {"intervals": origins, "parts": [[list(x) for x in parts] for parts in C.origin(segs, origins)]}})

    # ------------------------------------------------------------------ verifiable histories (SPEC 10.4)
    out["histories"] = history_vectors(w)
    path = os.path.join(os.path.dirname(__file__), "vectors", "splice_vectors.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    print("wrote", path, os.path.getsize(path), "bytes;", len(out["splice"]), "splices,",
          len(out["certificates"]["accept"]), "+", len(out["certificates"]["reject"]), "certificates,",
          len(out["receipts"]["accept"]), "+", len(out["receipts"]["reject"]), "receipts,",
          len(out["maps"]), "maps,", len(out["histories"]["accept"]), "+", len(out["histories"]["reject"]), "histories")


if __name__ == "__main__":
    main()
