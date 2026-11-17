#!/usr/bin/env python3
"""Headless checks of the genome browser (no Node.js): its data layer and the built page.

    python3 genome/ui/check.py [--pack PACK] [--genome NAME] [--chrom NAME]

Without --pack it prepares a synthetic genome pack (gl1seq.genome.prepare, two sequences, two
genomes) in a temporary folder. It serves a folder that holds the repository's genome/ and ports/
and the pack (genome/serve.py, which answers range requests), opens genome/ui/test/data.html in
headless Chromium (Playwright's, driven from Python) and checks what the page computes from the
pack alone: windows, soft-mask runs, a range proof it verifies, liftover round trips, a haplotype
window equal to the slice of the whole haplotype, and the whole haplotype rebuilt in the page with
the id its manifest records. Then it opens the built single file (dist/gl1seq-genome.html, built
first) with the pack and drives it: the browser, the comparison, a reconstruction in the worker,
the tools; then the page on hostile packs (HTML in the header and in a sequence's name, a malformed
header, an overview whose leaves are not the sequence tree's). The server and the browser are
stopped by PID. Exit status 0 when everything passes.
"""
import argparse
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))


def free_port() -> int:
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    p = s.getsockname()[1]
    s.close()
    return p


def synthetic_pack(d: str) -> str:
    """The synthetic genome (chr1, chrX; genomes A and B) with the designed genes beside it (chrG, chrM;
    genome G, whose variants have known consequences), their annotation, names and proteins."""
    from genome_data import synthetic
    from genome_genes_data import synthetic_genes
    from gl1seq.genome.prepare import prepare
    synthetic(d)
    synthetic_genes(d)
    with open(os.path.join(d, "all.fa"), "w") as f:
        for part in ("ref.fa", "genes.fa"):
            with open(os.path.join(d, part)) as g:
                f.write(g.read())
    vcf = os.path.join(d, "g.vcf")
    j = lambda x: os.path.join(d, x)
    prepare(j("all.fa"), j("out"), "Synthetic",
            [{"name": "A", "sample": "A", "vcf": [vcf]}, {"name": "B", "sample": "B", "vcf": [vcf]}, {"name": "G", "vcf": [j("genes.vcf")]}],
            log=lambda *a: None, annotation=j("genes.gtf"), hgnc=j("hgnc.txt"), uniprot=j("uniprot.fa"))
    return os.path.join(d, "out", "genome.gsqpack")


def genes_expected(pack_path: str, uniprot: str = None):
    """What gl1seq/genome/genes.py computes from a pack: every transcript's protein and residues, every
    genome's haplotypes' consequences, six frames of a window in every code, the proteins' residues
    (UniProt's FASTA when given, else the pack's trees), the gene index's size. None without genes."""
    from gl1seq.genome import genes as GN
    from gl1seq.genome.pack import Pack
    from gl1seq.genome.reader import Genomes, checked, records, sequence
    pk = Pack(pack_path)
    try:
        get = checked(lambda oid: pk.get(oid, verify=False))
        asm = pk.header["assemblies"][0]
        if not asm["layers_count"]:
            return None
        kinds = {}
        for r in records(get, bytes.fromhex(asm["layers_top"][2:]), asm["layers_count"]):
            nl = r[1]
            kinds[(r[2:2 + nl].decode(), r[2 + nl])] = (r[11 + nl:43 + nl], int.from_bytes(r[3 + nl:11 + nl], "big"))
        gl = {k[0]: v for k, v in kinds.items() if k[1] == GN.LAYER_GENES}
        if not gl:
            return None
        G = Genomes(pk)
        out = {"genes": {}, "proteins": {}, "index": 0}
        for chrom, (top, cnt) in gl.items():
            genes = GN.parse_gene_layer(records(get, top, cnt))
            ref = G.reference(chrom)
            edits = {}
            for name in G.genomes:
                for e in G.manifest(name):
                    if e["name"] == chrom:
                        edits["%s/%d" % (name, e["hap"])] = G.edits(e)
            rows = []
            for g in genes:
                ts = []
                for t in g.transcripts:
                    cds = sum(e - s for s, e in t.cds_intervals())
                    aa = ((cds - t.phase) // 3 - (0 if t.flags & GN.F_END_NF else 1)) if t.coding else 0
                    cons = {}
                    for k, ed in edits.items():
                        c = GN.consequence(ref, ed, g, t)
                        cons[k] = {"class": c["class"], "hgvs": c["hgvs"], "splice": c.get("splice", 0)}
                    ts.append({"id": t.id, "protein": GN.protein(ref, g, t), "aa": aa, "consequences": cons})
                rows.append({"id": g.id, "symbol": g.symbol, "transcripts": ts})
            out["genes"][chrom] = rows
        chrom = sorted(gl)[0]
        ref = G.reference(chrom)
        a = min(1500, max(0, len(ref) - 2500))
        win = ref[a:a + 2500]
        out["frames"] = {"chrom": chrom, "start": a, "end": a + len(win), "tables": {
            str(t): [GN.translate(win[f:], t) for f in range(3)] + [GN.translate(GN.revcomp(win)[f:], t) for f in range(3)]
            for t in sorted(GN.REASSIGN)}}
        if ("*", GN.LAYER_PROTEINS) in kinds:
            meta, prots = GN.parse_proteins(records(get, *kinds[("*", GN.LAYER_PROTEINS)]))
            given = {e["accession"]: e["sequence"] for e in GN.read_uniprot(uniprot)} if uniprot else {}
            for p in prots:
                out["proteins"][p["accession"]] = given.get(p["accession"]) or "".join(
                    "-ACDEFGHIKLMNPQRSTVWYBZJUOX*"[c] for c in sequence(get, p["top"], p["n"]))
        if ("*", GN.LAYER_GENE_INDEX) in kinds:
            out["index"] = len(GN.parse_index(records(get, *kinds[("*", GN.LAYER_GENE_INDEX)]))[1])
        return out
    finally:
        pk.close()


def _gene_json(g) -> dict:
    return {"id": g.id, "symbol": g.symbol, "biotype": g.biotype, "description": g.description, "start": g.start, "end": g.end,
            "strand": g.strand, "transcripts": [{"id": t.id, "name": t.name, "biotype": t.biotype, "tags": t.tags, "proteinId": t.protein_id,
                                                 "start": t.start, "end": t.end, "cdsStart": t.cds_start, "cdsEnd": t.cds_end, "phase": t.phase,
                                                 "code": t.code, "flags": t.flags, "exons": [list(x) for x in t.exons], "sec": list(t.sec),
                                                 "coding": t.coding} for t in g.transcripts]}


def _edit_json(e) -> dict:
    from gl1seq.genome.cohort import letters
    return {"pos": e.pos, "del": e.dellen, "ins": letters(e.ins)}


def _exports(r, aln) -> dict:
    from gl1seq.genome import cohort as C
    out = {"tsv": C.tsv(r), "vcf": C.vcf(r, assembly=(r.get("assembly") or {}).get("name", ""), contig_len=r.get("reference_length"))}
    if r["transcript"]["coding"]:
        out.update(fasta=C.fasta(r), aln=C.aligned_fasta(r, aln), clustal=C.clustal(r, aln))
    return out


def cohort_expected(packs: dict) -> dict:
    """What gl1seq/genome/cohort.py and compare.py compute: the designed transcript of
    tests/test_genome_cohort.py on both strands (every single-variant case, the cohort, the alignment
    cohort, their exports) and every gene of the pack compared across all its genomes."""
    import test_genome_cohort as T
    from gl1seq.genome import cohort as C
    from gl1seq.genome import compare as CMP
    from gl1seq.genome.pack import Pack
    from gl1seq.genome.reader import Genomes
    gp, tp = T.plus_gene()
    gm, tm = T.minus_gene()
    hap_json = lambda hs: [{"genome": h.genome, "hap": h.hap, "ploidy": h.ploidy, "edits": [_edit_json(e) for e in h.edits]} for h in hs]
    aln_haps = [C.Hap("A", 0, [T.E(T.g(22), 0, "GGA")]), C.Hap("A", 1, [T.E(T.g(24), 3)]), C.Hap("B", 0, [T.E(T.g(124), 1, "C")]),
                C.Hap("B", 1, [T.E(T.g(122), 1)]), C.Hap("C", 0, [T.E(T.g(8), 1)]), C.Hap("C", 1, [T.E(T.g(121), 6)])]
    designed = {"seq": T.SEQ, "plus": _gene_json(gp), "minus": _gene_json(gm), "cases": [], "cohorts": []}
    mp, mm = C.TxMap(gp, tp), C.TxMap(gm, tm)
    for name, e, _, _, _ in T.cases():
        designed["cases"].append({"name": name, "plus": _edit_json(e), "minus": _edit_json(T.mirror(e)),
                                  "want_plus": C.annotate(T.REF_P, mp, e), "want_minus": C.annotate(T.REF_M, mm, T.mirror(e)),
                                  "hgvs_g": C.hgvs_g(T.REF_P, "chrT", e), "vcf": list(C.vcf_alleles(T.REF_P, e))})
    for label, haps in (("cohort", T.cohort()), ("alignment", aln_haps)):
        for strand, gene, t, ref, hs in (("plus", gp, tp, T.REF_P, haps), ("minus", gm, tm, T.REF_M, T.mirrored(haps))):
            r = C.analyse(ref, gene, t, hs, "chrT", uniprot=T.PROTEIN)
            aln = C.alignment(r)
            designed["cohorts"].append({"label": label, "strand": strand, "haps": hap_json(hs), "result": C.public(r), "alignment": aln,
                                        "exports": _exports(r, aln)})
    out = {"designed": designed, "packs": {}}
    for name, path in packs.items():
        pk = Pack(path)
        try:
            G = Genomes(pk)
            _, rows = G.gene_index()
            genes = out["packs"][name] = {}
            for row in rows:
                r = CMP.compare(G, row["symbol"])
                r.pop("read", None)
                aln = r.get("_alignment")
                genes[row["symbol"]] = {"chrom": r["chrom"], "transcript": r["transcript"]["id"], "result": C.public(r),
                                        "alignment": aln, "exports": _exports(r, aln)}
        finally:
            pk.close()
    return out


def cohort_pack(d: str) -> str:
    """The designed genes carried by five genomes in different combinations (tests/test_genome_compare.py)."""
    import test_genome_compare as TC
    os.makedirs(d, exist_ok=True)
    _, out = TC.build(d)
    return os.path.join(out, "genome.gsqpack")


PAYLOAD = '<img src=x onerror="window.__pwned=(window.__pwned||0)+1">'


def rewrite_header(src: str, dst: str, mutate) -> None:
    """A copy of a pack whose header JSON `mutate` changed (objects and index untouched)."""
    import struct
    with open(src, "rb") as f:
        data = f.read()
    index_off, count, header_off, header_len, end = struct.unpack(">QQQQ8s", data[-40:])
    h = json.loads(data[header_off:header_off + header_len])
    mutate(h)
    hb = json.dumps(h, sort_keys=True, separators=(",", ":")).encode()
    with open(dst, "wb") as f:
        f.write(data[:header_off] + hb + struct.pack(">QQQQ8s", index_off, count, header_off, len(hb), end))


def hostile_packs(d: str, pack: str) -> dict:
    """Packs a hostile source could serve, each next to the pack under test:
    html:     HTML in every text field of the header (names, metadata, tool, the plan's function names)
    count:    a genome count that is not a number
    name:     a sequence whose name in the assembly's own records is HTML (printable ASCII, so allowed)
    overview: an overview layer whose first leaf is 500 bases shorter and last 500 longer: the same
              assembly, sequence and mask ids, a list of layers the ids do not cover"""
    import random
    from gl1seq.genome import prepare as P
    from gl1seq.genome.pack import Pack, PackWriter
    from gl1seq.genome.reader import checked, records
    from gl1seq.records import KIND_LIST, build_rtree
    out = {}

    def html(h):
        for e in h["assemblies"] + h["genomes"]:
            e["name"] += PAYLOAD
            e["meta"] = json.dumps({"dataset": PAYLOAD, "note": PAYLOAD})
        h["tool"] = h["created"] = PAYLOAD
        plan = (h.get("chain") or {}).get("plan")
        if plan:
            plan["by_function"][PAYLOAD] = dict(next(iter(plan["by_function"].values())))
    out["html"] = os.path.join(d, "hostile-html.gsqpack")
    rewrite_header(pack, out["html"], html)

    def count(h):
        h["genomes"][0]["count"] = PAYLOAD
    out["count"] = os.path.join(d, "hostile-count.gsqpack")
    rewrite_header(pack, out["count"], count)

    nd = os.path.join(d, "hostile-name")
    os.makedirs(nd, exist_ok=True)
    R = random.Random(5)
    with open(os.path.join(nd, "ref.fa"), "w") as f:
        for name, n in (("chr1", 30000), ("x" + PAYLOAD.replace(" ", "/"), 5000)):
            seq = "".join(R.choice("ACGT") for _ in range(n))
            f.write(">%s\n" % name + "".join(seq[i:i + 60] + "\n" for i in range(0, n, 60)))
    P.prepare(os.path.join(nd, "ref.fa"), os.path.join(nd, "out"), "Hostile names", [], log=lambda *a: None)
    out["name"] = os.path.join(nd, "out", "genome.gsqpack")
    out["name_chrom"] = "x" + PAYLOAD.replace(" ", "/")

    src = Pack(pack)
    get = checked(lambda oid: src.get(oid, verify=False))
    asm = src.header["assemblies"][0]
    layers = records(get, bytes.fromhex(asm["layers_top"][2:]), asm["layers_count"])
    new_layers, extra = [], []
    for r in layers:
        nl = r[1]
        name, kind = r[2:2 + nl].decode(), r[2 + nl]
        cnt, top = int.from_bytes(r[3 + nl:11 + nl], "big"), r[11 + nl:43 + nl]
        if kind == P.LAYER_OVERVIEW and not extra:
            recs = [bytearray(x) for x in records(get, top, cnt)]
            first = int.from_bytes(recs[0][1:3], "big")
            assert first > 600, "the first leaf is too short to shift"
            recs[0][1:3] = (first - 500).to_bytes(2, "big")
            j = 1 + 8 * (recs[-1][0] - 1)
            recs[-1][j:j + 2] = (int.from_bytes(recs[-1][j:j + 2], "big") + 500).to_bytes(2, "big")
            t = build_rtree(KIND_LIST, [bytes(x) for x in recs])
            extra.append(t)
            out["overview_chrom"] = name
            r = P.layer_record(name, kind, t.count, t.top)
        new_layers.append(r)
    lt = build_rtree(KIND_LIST, new_layers)
    out["overview"] = os.path.join(d, "hostile-overview.gsqpack")
    w = PackWriter(out["overview"])
    for oid, (off, ln, lvl, fam) in src.index.items():
        w.add(oid, src.get(oid), lvl, fam)
    for t in extra + [lt]:
        P.add_tree(w, t, 16)
    h = dict(src.header)
    h["assemblies"] = [dict(asm, layers_top="0x" + lt.top.hex(), layers_count=lt.count)] + src.header["assemblies"][1:]
    src.close()
    w.close(h)
    return out


def hostile_checks(browser, base, hp) -> list:
    """The page on hostile packs: no script from a pack ever runs, a malformed header is refused, and
    layers are placed by the sequence tree, whatever the list of layers says."""
    fails = []

    def check(cond, what):
        if not cond:
            fails.append(what)
        print(("ok   " if cond else "FAIL ") + what, flush=True)

    def visit(pg):
        for tab in ("compare", "rebuild", "tools", "chain", "browse"):
            pg.evaluate("t => window.__gsq.setTab(t)", tab)
            pg.wait_for_timeout(700)
        box = pg.locator("#tracks").bounding_box()
        pg.mouse.click(box["x"] + box["width"] * 0.6, box["y"] + 40)
        pg.mouse.move(box["x"] + box["width"] * 0.4, box["y"] + 60)
        pg.wait_for_timeout(500)
        return pg.evaluate("window.__pwned || 0")

    pg = browser.new_page(viewport={"width": 1440, "height": 900})
    pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?pack=/hostile-html.gsqpack")
    pg.wait_for_selector("#tracks", timeout=180000)
    pwned = visit(pg)
    pg.evaluate("window.__gsq.setTab('chain')")
    pg.wait_for_timeout(500)
    check(pwned == 0 and PAYLOAD in pg.inner_text("#rail") and pg.locator("h4", has_text="Upload plan").count() == 0,
          "a pack with HTML in every header text: shown as text, no script runs, a malformed plan is left out")
    pg.close()
    # the same genome names in the gene page's comparison across genomes (carriers, genotype grid)
    pg = browser.new_page(viewport={"width": 1440, "height": 900})
    pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?pack=/hostile-html.gsqpack&gene=GSTOP&tab=genes")
    pg.wait_for_selector("#gp-cohort .ch-summary", timeout=180000)
    pg.click("#gp-cohort-block [data-scope=all]")
    pg.wait_for_selector("#gp-cohort .ch-summary", timeout=180000)
    pg.wait_for_timeout(300)
    txt = pg.inner_text("#gp-cohort")
    check(not pg.evaluate("window.__pwned || 0") and PAYLOAD in txt,
          "a pack with HTML in its genome names: the comparison across genomes shows them as text, no script runs")
    pg.close()

    pg = browser.new_page()
    pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?pack=/hostile-count.gsqpack")
    pg.wait_for_function("document.querySelector('.start .err') && document.querySelector('.start .err').innerText.length > 0", timeout=60000)
    check("not a whole number" in pg.inner_text(".start .err") and not pg.evaluate("window.__pwned || 0"),
          "a pack whose genome count is not a number is refused: " + pg.inner_text(".start .err")[:80])
    pg.close()

    pg = browser.new_page(viewport={"width": 1440, "height": 900})
    from urllib.parse import quote
    pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?pack=/hostile-name.gsqpack&chrom=" + quote(hp["name_chrom"]))
    pg.wait_for_selector("#tracks", timeout=180000)
    pwned = visit(pg)
    check(pwned == 0 and hp["name_chrom"] in pg.inner_text(".ideo-head"),
          "a sequence named with HTML in the assembly's records: shown as text, no script runs")
    pg.close()

    res = {}
    for name in ("pack.gsqpack", "hostile-overview.gsqpack"):
        pg = browser.new_page(viewport={"width": 1440, "height": 900})
        pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?pack=/" + name + "&chrom=" + quote(hp["overview_chrom"]))
        pg.wait_for_selector("#tracks", timeout=180000)
        res[name] = pg.evaluate("""async (c) => { const m = window.__gsq.S.model; const n = m.member(c).n;
            return { ov: !!window.__gsq.S.ov, issue: m.layerIssue(c), head: document.querySelector('.ideo-head').innerText,
                     runs: await m.maskRuns(c, 0, Math.min(n, 400000)) }; }""", hp["overview_chrom"])
        pg.close()
    good, bad = res["pack.gsqpack"], res["hostile-overview.gsqpack"]
    check(good["ov"] and not good["issue"] and not bad["ov"] and "not those of the sequence tree" in bad["head"],
          "an overview whose leaves are not the sequence tree's is not used, and the page says why")
    check(bad["runs"] == good["runs"] and len(good["runs"]) > 0,
          "soft-masked runs are placed by the sequence tree's leaves (%d runs, the same with either list of layers)" % len(good["runs"]))
    return fails


def chain_checks(browser, base, a, pack):
    """Deploy the contracts on a revm node, push the pack's plan with genome/deploy.py, and run the
    page's checks with the chain as its source (?rpc=…&registry=…)."""
    import importlib.util
    import io
    from contextlib import redirect_stdout
    from genome_rpc import Node, serve
    from app_checks import run_app_checks
    spec = importlib.util.spec_from_file_location("gsq_genome_deploy", os.path.join(ROOT, "genome", "deploy.py"))
    D = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(D)
    me = "0x10" + "00" * 18 + "01"
    node = Node([me])
    srv, url = serve(node)
    try:
        out = os.path.dirname(pack)
        buf = io.StringIO()
        with redirect_stdout(buf):
            D.main(["deploy", "--rpc", url, "--from", me, "--yes"])
        txt = buf.getvalue()
        addr = json.loads(txt[txt.index("{"):])
        with redirect_stdout(io.StringIO()):
            if D.main(["push", "--rpc", url, "--from", me, "--yes", "--out", out, "--store", addr["store"], "--registry", addr["registry"]]):
                return ["deploy.py push failed"]
        fails = run_app_checks(browser, base, a, "rpc=%s&registry=%s" % (url, addr["registry"]), tampered=False)
        return fails + flaky_chain_checks(browser, base, node, url, addr["registry"]) + kept_checks(browser, base, url, addr["registry"])
    finally:
        srv.shutdown()
        srv.server_close()


def kept_checks(browser, base, url, registry):
    """5.11.16: the page keeps the objects it read from a chain in the browser (IndexedDB) and reads them
    back on the next visit instead of from the chain, each checked against its id again: a kept copy
    that a hand changed is read from the chain again, and the haplotype still rebuilds with its id."""
    fails = []
    ctx = browser.new_context()
    page = base + "/genome/ui/test/chain.html?rpc=%s&registry=%s" % (url, registry)

    def visit():
        pg = ctx.new_page()
        pg.goto(page)
        pg.wait_for_function("document.title !== 'running'", timeout=180000)
        r = json.loads(pg.title())
        pg.close()
        return r
    try:
        first = visit()
        pg = ctx.new_page()
        pg.goto(base + "/genome/ui/test/chain.html")          # the same origin, to reach the store; changes one kept copy
        changed = pg.evaluate("""() => new Promise((ok) => { const r = indexedDB.open("gl1seq-objects", 1);
            r.onsuccess = () => { const db = r.result, tx = db.transaction("o", "readwrite"), st = tx.objectStore("o");
              const c = st.openCursor(); let done = false;
              c.onsuccess = () => { const cur = c.result; if (cur && !done) { done = true; st.put(new Uint8Array([1, 2, 3]), cur.key); } };
              tx.oncomplete = () => ok(done); tx.onerror = () => ok(false); }; r.onerror = () => ok(false); })""")
        pg.close()
        second = visit()
    finally:
        ctx.close()
    s1, s2 = first.get("stats") or {}, second.get("stats") or {}
    for cond, what in ((first.get("ok") and second.get("ok"), "rebuilds the haplotype with the id on chain on both visits"),
                       (changed, "a kept copy changed by hand"),
                       (s2.get("kept", 0) == s1.get("objects", 0) - 1 and s2.get("objects") == s1.get("objects"),
                        "the second visit reads back every kept copy but the changed one (%s of %s), which it reads from the chain"
                        % (s2.get("kept"), s1.get("objects"))),
                       (s2.get("requests", 0) < s1.get("requests", 0), "with fewer requests (%s, first visit %s)" % (s2.get("requests"), s1.get("requests")))):
        print(("ok   " if cond else "FAIL ") + "chain, kept in the browser: " + what, flush=True)
        if not cond:
            fails.append("chain, kept in the browser: " + what)
    return fails


def flaky_chain_checks(browser, base, node, url, registry):
    """5.11.15: the page reads the chain through an endpoint that fails some requests (HTTP 502 before
    and after answering them) and holds four for 10 s, as a balancer with a node that hangs does: it
    asks again after a failure, sends a held request again beside the first, keeps at most `parallel`
    requests (each with its second) in flight, and still rebuilds a haplotype with the id on chain."""
    fails = []
    node.calls, node.max_inflight, node.delay = {}, 0, 0.02
    node.faults = {("eth_chainId", 1): "before", ("eth_call", 3): "before", ("eth_call", 9): "after", ("eth_call", 20): "before"}
    node.slow = {("eth_call", n): 10.0 for n in (6, 12, 17, 22)}
    try:
        pg = browser.new_page()
        t0 = time.time()
        pg.goto(base + "/genome/ui/test/chain.html?rpc=%s&registry=%s&hedge=300&timeout=4000&parallel=4" % (url, registry))
        pg.wait_for_function("document.title !== 'running'", timeout=180000)
        res = json.loads(pg.title())
        pg.close()
    finally:
        node.faults, node.slow, node.delay = {}, {}, 0.0
    st = res.get("stats") or {}
    print("     chain, flaky endpoint: %s calls; the page's stats %s" % (dict(node.calls), {k: st.get(k) for k in ("requests", "retries", "hedged", "answered")}), flush=True)
    for cond, what in ((res.get("ok"), "reads through a failing endpoint and rebuilds %s with the id on chain (%s)"
                        % ((res.get("rebuilt") or {}).get("chrom"), res.get("error") or "%.1f s" % (time.time() - t0))),
                       (st.get("retries", 0) >= 3, "asks again after HTTP 502 (%s retries)" % st.get("retries")),
                       (st.get("hedged", 0) >= 2, "sends a held request again beside the first (%s)" % st.get("hedged")),
                       (node.max_inflight <= 8, "keeps at most 4 requests, each with its second, in flight (%d at once)" % node.max_inflight)):
        print(("ok   " if cond else "FAIL ") + "chain, flaky endpoint: " + what, flush=True)
        if not cond:
            fails.append("chain, flaky endpoint: " + what)
    return fails


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--pack")
    ap.add_argument("--genome")
    ap.add_argument("--chrom")
    ap.add_argument("--hap", type=int, default=1)
    ap.add_argument("--no-app", action="store_true", help="the data layer only")
    ap.add_argument("--no-chain", action="store_true", help="not the page on a chain (revm node)")
    a = ap.parse_args()
    tmp = tempfile.mkdtemp(prefix="gsq-genome-ui-")
    srv = None
    fails = []
    try:
        pack = os.path.abspath(a.pack) if a.pack else synthetic_pack(tmp)
        site = os.path.join(tmp, "site")
        os.makedirs(site)
        for d in ("genome", "ports"):
            os.symlink(os.path.join(ROOT, d), os.path.join(site, d))
        os.symlink(pack, os.path.join(site, "pack.gsqpack"))
        expected = genes_expected(pack, None if a.pack else os.path.join(tmp, "uniprot.fa"))
        if expected:
            with open(os.path.join(site, "genes_expected.json"), "w") as f:
                json.dump(expected, f)
            packs = {"pack.gsqpack": pack}
            if not a.pack:
                packs["cohort.gsqpack"] = cohort_pack(os.path.join(tmp, "cohort"))
                os.symlink(packs["cohort.gsqpack"], os.path.join(site, "cohort.gsqpack"))
            with open(os.path.join(site, "cohort_expected.json"), "w") as f:
                json.dump(cohort_expected(packs), f)
        # the same pack with one byte of the assembly's top object changed: the page must refuse it
        from gl1seq.genome.pack import Pack
        pk = Pack(pack)
        off, ln, _, _ = pk.index[bytes.fromhex(pk.header["assemblies"][0]["top"][2:])]
        pk.close()
        tampered = os.path.join(site, "tampered.gsqpack")
        shutil.copyfile(pack, tampered)
        with open(tampered, "r+b") as f:
            f.seek(off + ln // 2)
            b = f.read(1)
            f.seek(off + ln // 2)
            f.write(bytes([b[0] ^ 0x01]))
        hp = None
        if not a.no_app:
            subprocess.run([sys.executable, os.path.join(HERE, "build.py")], check=True, stdout=subprocess.DEVNULL)
            if not a.pack:      # hostile variants of the synthetic pack
                hp = hostile_packs(tmp, pack)
                for k in ("html", "count", "overview"):
                    os.symlink(hp[k], os.path.join(site, os.path.basename(hp[k])))
                os.symlink(hp["name"], os.path.join(site, "hostile-name.gsqpack"))
        port = free_port()
        srv = subprocess.Popen([sys.executable, "-I", os.path.join(ROOT, "genome", "serve.py"), "--dir", site, "--port", str(port)],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        base = "http://127.0.0.1:%d" % port
        for _ in range(50):
            try:
                socket.create_connection(("127.0.0.1", port), 0.2).close()
                break
            except OSError:
                time.sleep(0.1)
        from playwright.sync_api import sync_playwright
        with sync_playwright() as p:
            b = p.chromium.launch()
            try:
                pg = b.new_page()
                logs = []
                pg.on("console", lambda m: logs.append(m.text))
                q = "pack=/pack.gsqpack&hap=%d" % a.hap + ("&genome=" + a.genome if a.genome else "") + ("&chrom=" + a.chrom if a.chrom else "")
                pg.goto(base + "/genome/ui/test/data.html?" + q)
                pg.wait_for_function("document.title !== 'running'", timeout=600000)
                res = json.loads(pg.title())
                print(json.dumps(res, indent=1)[:3000])
                if not res.get("ok"):
                    fails.append("data layer: %s" % (res.get("error") or "a check failed"))
                if expected:
                    pg.goto(base + "/genome/ui/test/genes.html?pack=/pack.gsqpack")
                    pg.wait_for_function("document.title !== 'running'", timeout=900000)
                    gr = json.loads(pg.title())
                    ok = gr.get("ok")
                    print(("ok   " if ok else "FAIL ") + "genes: the browser's proteins, consequences and translations equal Python's (%s)"
                          % json.dumps(gr.get("checks")), flush=True)
                    for mm in (gr.get("mismatches") or [])[:12]:
                        print("     " + mm)
                    if not ok:
                        fails.append("genes data layer: %s" % (gr.get("error") or "%d mismatches" % len(gr.get("mismatches") or [])))
                    pg.goto(base + "/genome/ui/test/cohort.html")
                    pg.wait_for_function("document.title !== 'running'", timeout=900000)
                    cr = json.loads(pg.title())
                    ok = cr.get("ok")
                    print(("ok   " if ok else "FAIL ") + "across genomes: the browser's annotations, cohorts, alignments and exports equal Python's (%s)"
                          % json.dumps(cr.get("checks")), flush=True)
                    for mm in (cr.get("mismatches") or [])[:12]:
                        print("     " + mm[:400])
                    if not ok:
                        fails.append("cohort data layer: %s" % (cr.get("error") or "%d mismatches" % len(cr.get("mismatches") or [])))
                if not a.no_app:
                    from app_checks import run_app_checks
                    fails += run_app_checks(b, base, a, "pack=/pack.gsqpack", tampered=True)
                    if hp:
                        print("-- hostile packs", flush=True)
                        fails += hostile_checks(b, base, hp)
                    if not a.no_chain:
                        print("-- the same, read from a chain (revm node over JSON-RPC, written by genome/deploy.py)", flush=True)
                        fails += chain_checks(b, base, a, pack)
            finally:
                b.close()
    finally:
        if srv is not None:
            os.kill(srv.pid, signal.SIGTERM)
            srv.wait(10)
        shutil.rmtree(tmp, ignore_errors=True)
    for f in fails:
        print("FAIL", f)
    print("ALL PASS" if not fails else "%d FAILED" % len(fails))
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
