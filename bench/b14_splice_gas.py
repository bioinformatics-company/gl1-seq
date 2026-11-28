#!/usr/bin/env python3
"""B14. Certified receipts on chain: gas of GsqSplice against optimistic claims, uploads and direct
attestation (revm, Cancun rules, no precompiles).

A registered sequence is the canonical tree of its content, so a SLICE, CONCAT or APPLY receipt for a
registered output needs only "content(output) = concatenation of the op's piece table", which
GsqSplice checks from the seams (THEORY §5). For synthetic DNA of ~2 Mb and ~16 Mb, and human chr21
when GSQ_DATA holds it, the script registers the base, then for each derivation (an SNV, 20-bp
deletion and insertion, a 1-kb insertion, 10 scattered SNVs, 8 mixed edits, 64 scattered SNVs (the
largest delta a certificate takes), a 50-kb and a 5-Mb slice, a concat of two ~2 Mb sequences, a
translocation and a tandem duplication) builds the output, uploads the objects the store does not
hold yet, registers it, and measures GsqSplice.attest (or verify_pieces for rearrangements, which
have no op). Every statement is also checked by the Python reference (gl1seq.certify) on the same
objects. The undisputed optimistic path (GsqDerive.claim + finalize) is measured on the same deltas
and quoted from b4_gas.json; direct attestation (GsqDerive.attest, every output leaf checked) is
measured on a 50-kb slice and a 2-Mb APPLY output and estimated per base otherwise. The per-seam
cost is fitted from k scattered SNVs and from a sequence certified as k pieces of itself.

    GSQ_DATA=<nf-core test-datasets>/data python3 -I bench/b14_splice_gas.py      [B14_NO_CHR21=1]
"""
import json
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))     # runs under python -I too
from common import CHR21, RESULTS, ROOT, read_one, save  # noqa: E402

sys.path.insert(0, os.path.join(ROOT, "tests"))
from evmtools import deploy, set_time  # noqa: E402
from test_evm_store import deploy_with  # noqa: E402

from gl1seq import alphabet as A  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import derive as DV  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq import tree as T  # noqa: E402

CON = os.path.join(ROOT, "contracts")
R = random.Random(14)
ACGT = (1, 2, 4, 8)
BOND = 10 ** 18
B4 = json.load(open(os.path.join(RESULTS, "b4_gas.json")))
B4_CLAIM = B4["claim a 2 Mb personal sequence (O(1))"]
B4_FINALIZE = B4["finalize"]
B4_UPLOAD_PER_BASE = B4["dna upload: gas per base (2 Mb chr21)"]
CALL_BUDGET = 1_000_000_000            # we keep every call under ~1 billion gas
MEASURE_LIMIT = 3_900_000_000          # largest call the harness runs


def fmt(x):
    return "{:,}".format(int(round(x)))


class Chain:
    def __init__(self):
        self.codec = deploy(os.path.join(CON, "GsqCodec.vy"))
        self.evm = self.codec.evm
        self.now = 1_000_000
        set_time(self.evm, self.now)
        self.store = deploy_with(self.evm, "GsqStore.vy", ["address"], [self.codec.addr])
        self.spl = deploy_with(self.evm, "GsqSplice.vy", ["address", "address"], [self.codec.addr, self.store.addr])
        self.ops = deploy_with(self.evm, "GsqOps.vy", ["address", "address"], [self.codec.addr, self.store.addr])
        self.der = deploy_with(self.evm, "GsqDerive.vy", ["address"] * 3 + ["uint256"] * 4,
                               [self.codec.addr, self.store.addr, self.ops.addr, BOND, BOND, 1000, 100])
        self.objs, self.seqs, self.deltas = {}, {}, {}

    def put(self, t):
        """Upload the objects of a tree the store does not hold yet; returns (gas, new objects). A level
        with at most 4 new objects goes one object per call (put_leaf / put_page / put_node): the batch
        calls take arrays sized for 64 leaves (256 nodes), whose memory alone costs 1.3-2M gas a call."""
        gas = new = 0
        for lv, lvl in enumerate(t.levels):
            objs = list(dict.fromkeys(t.objects[h] for h, _ in lvl if h not in self.objs))
            if not objs:
                continue
            kind = "node" if lv else ("page" if objs[0][:1] == b"\x10" else "leaf")
            if len(objs) <= 4:
                for o in objs:
                    self.store.call("put_" + kind, o)
                    gas += self.store.last_gas
            else:
                step = 200 if kind == "node" else 64
                for i in range(0, len(objs), step):
                    self.store.call({"leaf": "put_leaves", "page": "put_pages", "node": "put_nodes"}[kind], objs[i:i + step])
                    gas += self.store.last_gas
            new += len(objs)
        self.objs.update(t.objects)
        return gas, new

    def reg(self, codes, profile=A.DNA):
        t = T.build(codes, profile)
        gas, new = self.put(t)
        sid = self.store.call("register", profile, t.top)
        rgas = self.store.last_gas
        self.seqs[sid] = S.Tree(profile, t.n, t.top)
        return t, {"upload_gas": gas, "new_objects": new, "register_gas": rgas}

    def reg_delta(self, edits):
        recs = DL.to_records(edits, "nuc")
        dt = RC.build_rtree(RC.KIND_DELTA, recs)
        gas, _ = self.put(dt)
        rid = self.store.call("register_rtree", RC.KIND_DELTA, dt.top)
        self.deltas[rid] = recs
        return rid, gas + self.store.last_gas

    def py_ok(self, pieces, out):
        try:
            C.certify(self.objs.get, pieces, self.seqs[out])
            return True
        except C.CertError:
            return False

    def claim_finalize(self, inputs, rid, out_tree):
        """The undisputed optimistic path for the same APPLY: claim (bond), finalize after the window."""
        cid = self.der.call("claim", DV.OP_APPLY, inputs, rid, A.DNA, out_tree.n, out_tree.top, value=BOND)
        g1 = self.der.last_gas
        self.now += 2000
        set_time(self.evm, self.now)
        self.der.call("finalize", cid)
        return g1, self.der.last_gas


def snv(base, p):
    return DL.Edit(p, 1, bytes([R.choice([c for c in ACGT if c != base[p]])]))


def positions(base, k, lo=1000):
    """k sorted positions in ACGT context (outside runs of N), at least 50 apart."""
    out = set()
    while len(out) < k:
        p = R.randrange(lo, len(base) - lo)
        if all(c in ACGT for c in base[p - 30:p + 30]) and all(abs(p - q) > 50 for q in out):
            out.add(p)
    return sorted(out)


def start_in_acgt(base, hi):
    """A slice start in ACGT context below hi (a start inside a run of N would re-cut the whole run)."""
    while True:
        p = R.randrange(1000, hi)
        if all(c in ACGT for c in base[p - 30:p + 30]):
            return p


def run_dataset(ch, name, base, res, extra=False):
    rows = res["rows"]
    t0 = time.time()
    tb, up = ch.reg(base)
    sid = tb.id
    info = {"dataset": name, "n": tb.n, "depth": tb.depth, "leaves": len(tb.leaves),
            "base upload gas": up["upload_gas"], "base upload seconds": round(time.time() - t0, 1)}
    res["datasets"].append(info)
    up_per_base = up["upload_gas"] / tb.n
    print(name, info, flush=True)

    def finish(row, ot, ou, gas, agree, t1):
        row.update({"dataset": name, "n_out": ot.n, "python_agrees": agree, "new_objects": ou["new_objects"],
                    "upload_new_gas": ou["upload_gas"], "register_gas": ou["register_gas"],
                    "full_upload_gas_estimate": round(up_per_base * ot.n), "seconds": round(time.time() - t1, 1)})
        rows.append(row)
        print("  ", row["case"], {k: row.get(k) for k in ("attest_gas", "verify_gas", "python_agrees", "new_objects")},
              row["seconds"], "s", flush=True)
        assert gas is not None and agree, row

    def certify(label, op, inputs, params, out_codes, delta_gas=None, k_edits=None, fit_only=False):
        t1 = time.time()
        ot, ou = ch.reg(out_codes)
        try:
            ch.spl.call("attest", op, inputs, params, ot.id, gas=MEASURE_LIMIT)
            gas = ch.spl.last_gas
        except RuntimeError:
            gas = None
        pieces = C.receipt_pieces(op, [ch.seqs[i] for i in inputs], params,
                                  ch.deltas.get(bytes(params)) if op == DV.OP_APPLY else None, ch.seqs)
        row = {"case": label, "attest_gas": gas, "op": op}
        if delta_gas is not None:
            row["delta_upload_gas"] = delta_gas
            row["claim_gas"], row["finalize_gas"] = ch.claim_finalize(inputs, params, ot)
        if k_edits is not None:
            row["edits"] = k_edits
        if fit_only:
            row["fit_only"] = True
        finish(row, ot, ou, gas, (gas is not None) == ch.py_ok(pieces, ot.id), t1)
        return row

    def apply(label, edits, k_edits=None, fit_only=False):
        edits = DL.canonicalize(edits, len(base))
        rid, dg = ch.reg_delta(edits)
        return certify(label, DV.OP_APPLY, [sid], rid, DL.apply(base, edits), dg, k_edits, fit_only)

    def pieces_case(label, ranges):
        t1 = time.time()
        ot, ou = ch.reg(b"".join(base[a:b] for a, b in ranges))
        try:
            ok = ch.spl.call("verify_pieces", A.DNA, ot.id, [(0, sid, a, b) for a, b in ranges], b"",
                             gas=MEASURE_LIMIT)
            gas = ch.spl.last_gas if ok else None
        except RuntimeError:
            gas = None
        pyok = ch.py_ok([S.Ref(ch.seqs[sid], a, b) for a, b in ranges], ot.id)
        finish({"case": label, "verify_gas": gas, "pieces": len(ranges)}, ot, ou, gas, (gas is not None) == pyok, t1)

    p = positions(base, 4)
    apply("SNV", [snv(base, p[0])], 1)
    apply("20-bp deletion", [DL.Edit(p[1], 20, b"")], 1)
    apply("20-bp insertion", [DL.Edit(p[2], 0, bytes(R.choice(ACGT) for _ in range(20)))], 1)
    apply("1-kb insertion", [DL.Edit(p[3], 0, bytes(R.choice(ACGT) for _ in range(1000)))], 1)
    apply("10 scattered SNVs", [snv(base, q) for q in positions(base, 10)], 10)
    mixed = []
    for q in positions(base, 8):
        mixed.append(R.choice([snv(base, q), DL.Edit(q, R.randint(1, 30), b""),
                               DL.Edit(q, 0, bytes(R.choice(ACGT) for _ in range(R.randint(1, 40))))]))
    apply("8 mixed edits (SNVs, indels)", mixed, 8)
    if extra:
        for k in (2, 3, 5, 20, 40):
            apply("%d scattered SNVs" % k, [snv(base, q) for q in positions(base, k)], k, fit_only=True)
    apply("64 scattered SNVs (largest delta)", [snv(base, q) for q in positions(base, 64)], 64)
    a = start_in_acgt(base, len(base) - 60_000)
    certify("50-kb slice", DV.OP_SLICE, [sid], DV.slice_params(a, a + 50_000), base[a:a + 50_000])
    if len(base) > 6_000_000:
        a = start_in_acgt(base, len(base) - 5_001_000)
        certify("5-Mb slice", DV.OP_SLICE, [sid], DV.slice_params(a, a + 5_000_000), base[a:a + 5_000_000])
    if len(base) > 4_200_000:                   # two registered ~2 Mb parts of this dataset
        a1, a2 = len(base) // 5, len(base) // 2
        s1, s2 = base[a1:a1 + 2_000_000], base[a2:a2 + 2_100_000]
    else:                                       # this dataset and a second ~2 Mb
        s1, s2 = base, bytes(R.choice(ACGT) for _ in range(2_100_000))
    t1, _ = ch.reg(s1)
    t2, _ = ch.reg(s2)
    certify("concat of two ~2 Mb", DV.OP_CONCAT, [t1.id, t2.id], b"", s1 + s2)
    n = len(base)
    a, c, d = sorted(positions(base, 3))
    pieces_case("translocation (4 pieces)", [(0, a), (c, d), (a, c), (d, n)])
    pieces_case("tandem duplication (3 pieces)", [(0, d), (c, d), (d, n)])
    if extra:
        # pure seams: the sequence certified as k pieces of itself (no content changes)
        for k in (1, 2, 5, 9, 17):
            cuts = [0] + positions(base, k - 1) + [n] if k > 1 else [0, n]
            ranges = [(cuts[i], cuts[i + 1]) for i in range(k)]
            ok = ch.spl.call("verify_pieces", A.DNA, sid, [(0, sid, x, y) for x, y in ranges], b"", gas=MEASURE_LIMIT)
            assert ok
            res["seams"].append((k, ch.spl.last_gas))
            print("   itself as %d pieces: %d gas" % (k, ch.spl.last_gas), flush=True)
    return tb


def direct_attestation(ch, base_t, base):
    """GsqDerive.attest (every output leaf checked) on a 50-kb slice and a 2-Mb APPLY output."""
    out = {}
    a = 100_000
    st, _ = ch.reg(base[a:a + 50_000])
    ch.der.call("attest", DV.OP_SLICE, [base_t.id], DV.slice_params(a, a + 50_000), st.id, gas=MEASURE_LIMIT)
    out["slice, 50,000-symbol output"] = (ch.der.last_gas, 50_000)
    edits = [snv(base, q) for q in positions(base, 1)]
    rid, _ = ch.reg_delta(edits)
    ot, _ = ch.reg(DL.apply(base, edits))
    t0 = time.time()
    try:
        ch.der.call("attest", DV.OP_APPLY, [base_t.id], rid, ot.id, gas=MEASURE_LIMIT)
        out["apply (SNV), %s-symbol output" % fmt(ot.n)] = (ch.der.last_gas, ot.n)
    except RuntimeError:
        out["apply (SNV), %s-symbol output" % fmt(ot.n)] = (None, ot.n)
    print("direct attestation", out, round(time.time() - t0, 1), "s", flush=True)
    return out


def fit(points):
    n = len(points)
    mx = sum(k for k, _ in points) / n
    my = sum(g for _, g in points) / n
    b = sum((k - mx) * (g - my) for k, g in points) / sum((k - mx) ** 2 for k, _ in points)
    return my - b * mx, b


def md(res):
    rt = res["runtime_bytes"]
    L = ["# B14. Certified receipts on chain (GsqSplice)", "",
         "Gas measured in revm (Cancun rules, no precompiles) unless marked *est.*. `GsqSplice` runtime: %s bytes." % fmt(rt),
         "A receipt for SLICE, CONCAT or APPLY whose output is registered is certified by `attest` from the",
         "seams; rearrangements (no op) are checked by `verify_pieces`. Every statement below was also",
         "accepted by the Python reference (`gl1seq.certify`) on the same objects.", "",
         "Columns: **certify** = `attest` (or `verify_pieces`); **upload new + register** = storing the output's",
         "objects the store did not hold (verify on write) and `register`, which the certificate needs (as",
         "does direct attestation; an optimistic claim needs it only if the output is to be read on chain);",
         "**full upload** = storing the output from scratch (*est.*: the base's measured upload gas per base",
         "times the output length); **claim + finalize** = the undisputed optimistic path on the same delta",
         "(b4 measured %s + %s on chr21; APPLY also needs the delta uploaded, on every path);" % (fmt(B4_CLAIM), fmt(B4_FINALIZE)),
         "**direct attestation** = `GsqDerive.attest`, which checks every output leaf.", ""]
    for ds in res["datasets"]:
        L.append("* **%s**: %s symbols, depth %d, %s leaves; base upload %s gas (%s per base)." % (
            ds["dataset"], fmt(ds["n"]), ds["depth"], fmt(ds["leaves"]), fmt(ds["base upload gas"]),
            round(ds["base upload gas"] / ds["n"], 1)))
    L += ["", "| Dataset | Derivation | certify | upload new + register (objects) | full upload | delta upload |"
          " claim + finalize | direct attestation |", "|---|---|---|---|---|---|---|---|"]
    for r in res["rows"]:
        if r.get("fit_only"):
            continue
        g = r.get("attest_gas") or r.get("verify_gas")
        cf = fmt(r["claim_gas"] + r["finalize_gas"]) if "claim_gas" in r else "—"
        if "direct_attest_gas_estimate" in r:
            e = r["direct_attest_gas_estimate"]
            dtxt = "~%s *est.*%s" % (fmt(round(e, -6)), " (over 1B)" if e > CALL_BUDGET else "")
        else:
            dtxt = "—"
        L.append("| %s | %s | %s%s | %s (%d) | ~%s *est.* | %s | %s | %s |" % (
            r["dataset"], r["case"], fmt(g), "" if "attest_gas" in r else " (verify_pieces)",
            fmt(r["upload_new_gas"] + r["register_gas"]), r["new_objects"], fmt(round(r["full_upload_gas_estimate"], -6)),
            fmt(r["delta_upload_gas"]) if "delta_upload_gas" in r else "—", cf, dtxt))
    cx = res["crossover"]
    L += ["", "## Per-seam cost and crossover", "",
          "k scattered SNVs on %s (APPLY, `attest`):" % cx["dataset"], "",
          "| k | " + " | ".join(str(k) for k, _ in cx["points"]) + " |", "|---|" + "---|" * len(cx["points"]),
          "| attest gas | " + " | ".join(fmt(g) for _, g in cx["points"]) + " |", "",
          "Least squares: attest ≈ %s + %s·k gas. The same sequence certified as k pieces of itself" % (fmt(cx["fit_a"]), fmt(cx["fit_b"])),
          "(`verify_pieces`, no change, so only the walk across each seam) costs %s; least squares %s + %s per seam." % (
              ", ".join("%s (k = %d)" % (fmt(g), k) for k, g in res["seams"]), fmt(cx["seam_a"]), fmt(cx["seam_b"])),
          "A seam costs the root-to-leaf paths of output and input (objects read cold: 2.1k + 2.6k gas each),",
          "the equal siblings skipped beside them, and the comparison of the leaf it falls in (both N2R:",
          "248 bits, 124 nucleotides, per step, about 1k gas), so it varies with the leaf's length (1-16 kb).", "",
          "**Crossover.** An undisputed claim + finalize costs %s here (%s in b4). Measured, the certificate" % (
              fmt(cx["claim_finalize"]), fmt(B4_CLAIM + B4_FINALIZE)),
          "costs less for a single edit (%s) and more from **k = %d** scattered edits on (%s; against b4's" % (
              fmt(cx["points"][0][1]), cx["crossover_k"], fmt(dict(cx["points"])[cx["crossover_k"]])),
          "figure also from k = %d); each further edit adds about %s (the slope above). Below the crossover the" % (
              cx["crossover_k_b4"], fmt(cx["fit_b"])),
          "certificate is also final at once, with no bond, challenge window or watcher (THEORY §9.4); above it",
          "the certificate still fits a block with a wide margin (64 records, the bound: %s gas). If the output" % fmt(cx["points"][-1][1]),
          "is to be read on chain, both paths upload its new objects (column above), which dominates either way;",
          "a full upload of the edited sequence costs hundreds of millions to billions of gas."]
    L += ["", "## Direct attestation (measured)", ""]
    for k, (g, nn) in res["direct"].items():
        L.append("* %s: %s gas (%s per symbol)." % (k, fmt(g) if g else "did not fit %s gas" % fmt(MEASURE_LIMIT),
                                                     round(g / nn, 1) if g else "—"))
    L += ["", "These per-symbol costs give the *est.* column: direct attestation of a 2-Mb output already",
          "needs more than the 1B gas we allow a call, and of chr21 tens of billions; the certificate stays",
          "flat in the length.", "",
          "## Limits", "",
          "* `attest` takes at most 8 inputs (CONCAT) and an APPLY delta of at most 64 records (`MAXREC`);",
          "  denser deltas stay optimistic. `verify_pieces` takes at most 129 pieces and 4,096 literal codes.",
          "  Trees up to 32 levels per side (any sequence below 2^64 symbols has fewer).",
          "* Calldata: `attest` is under 0.5 kB (op, at most 8 ids, at most 64 parameter bytes, the output id);",
          "  `verify_pieces` at most about 21 kB (129 pieces x 128 bytes + 4,096 literal bytes), far below",
          "  GenesisL1's 1 MB transaction limit. The output's new objects are uploaded beforehand in ordinary",
          "  transactions: one object per call for a few objects (as here), or `put_leaves` / `put_nodes` batches",
          "  (at most 64 leaves or 256 nodes, 1 MB, each; a batch call carries 1.3-2M gas of memory for its",
          "  argument array, so batches pay off from a handful of objects on).",
          "* Objects read per call are bounded only by gas: per seam the paths of output and input, the",
          "  re-cut leaves and the equal siblings skipped beside the path. Inside an anchor-free stretch (runs",
          "  of N, homopolymers) the re-cut runs to the stretch's end (THEORY Prop. 8), so a seam there costs",
          "  O(stretch) symbols compared; edit positions above are drawn outside runs of N.",
          "* Fixed costs per call: memory (about 0.1 MB, ~30k gas), the receipt's storage slot (22k), the",
          "  output, input and delta headers (a few cold reads).",
          "* Measured: every certify, upload, register, claim and finalize figure and the two direct",
          "  attestations above. Estimated: full uploads (gas per base x length) and the other direct",
          "  attestations (gas per symbol x length)."]
    return "\n".join(L) + "\n"


def main():
    ch = Chain()
    out = subprocess.run([sys.executable, "-m", "vyper", "-f", "bytecode_runtime", "--evm-version", "cancun",
                          os.path.join(CON, "GsqSplice.vy")], capture_output=True, text=True)
    res = {"rows": [], "datasets": [], "seams": [], "runtime_bytes": (len(out.stdout.strip()) - 2) // 2}
    syn2 = bytes(R.choice(ACGT) for _ in range(2_000_000))
    tb2 = run_dataset(ch, "synthetic 2 Mb", syn2, res, extra=True)
    direct = direct_attestation(ch, tb2, syn2)
    res["direct"] = direct
    (gs, ns), (ga, na) = list(direct.values())
    per_base = {DV.OP_SLICE: gs / ns, DV.OP_CONCAT: gs / ns, DV.OP_APPLY: (ga or 0) / na}
    res["direct_per_symbol"] = {DV.OP_NAMES[k]: round(v, 1) for k, v in per_base.items()}
    syn16 = bytes(R.choice(ACGT) for _ in range(16_000_000))
    run_dataset(ch, "synthetic 16 Mb", syn16, res)
    del syn16
    if not os.environ.get("B14_NO_CHR21") and os.path.exists(CHR21):
        _, _, seq = read_one(CHR21)
        chr21, _ = A.normalize(seq, A.DNA)
        del seq
        run_dataset(ch, "human chr21", bytes(chr21), res)
        del chr21
    for r in res["rows"]:
        if "op" in r:
            r["direct_attest_gas_estimate"] = round(per_base[r["op"]] * r["n_out"])
    pts = sorted((r["edits"], r["attest_gas"]) for r in res["rows"]
                 if r["dataset"] == "synthetic 2 Mb" and ("scattered SNVs" in r["case"] or r["case"] == "SNV"))
    cf = [r["claim_gas"] + r["finalize_gas"] for r in res["rows"] if r["dataset"] == "synthetic 2 Mb" and r["case"] == "SNV"][0]
    a, b = fit(pts)
    sa, sb = fit(res["seams"])
    res["crossover"] = {"dataset": "synthetic 2 Mb", "points": pts, "claim_finalize": cf, "fit_a": a, "fit_b": b,
                        "seam_a": sa, "seam_b": sb,
                        "crossover_k": next((k for k, g in pts if g > cf), None),
                        "crossover_k_b4": next((k for k, g in pts if g > B4_CLAIM + B4_FINALIZE), None)}
    res["b4"] = {"claim": B4_CLAIM, "finalize": B4_FINALIZE, "upload gas per base": B4_UPLOAD_PER_BASE}
    save("b14_splice_gas", res)
    with open(os.path.join(RESULTS, "b14_splice_gas.md"), "w") as f:
        f.write(md(res))
    print("wrote", os.path.join(RESULTS, "b14_splice_gas.md"))


if __name__ == "__main__":
    main()
