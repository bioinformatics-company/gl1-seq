"""Checks of the built genome browser (dist/gl1seq-genome.html), driven as a user would drive it.
Called by check.py with a running headless Chromium and a server that serves /pack.gsqpack (the
pack under test) and /tampered.gsqpack (the same pack with one byte of the assembly's top object
changed). Returns a list of failures."""


def genes_checks(pg, check):
    """The genes features, driven as a user would: find a gene from the locus box, click it in the
    tracks, read its residue row, open it in the Genes tab (protein, consequences, plot), filter the
    list, download its protein, translate it and a pasted sequence. On the synthetic pack the
    designed GSTOP gene is used, whose haplotype G h1 gains a stop at Trp7."""
    hit = pg.evaluate("s => window.__gsq.findGene(s)", "GSTOP")
    designed = hit is not None
    if not designed:
        hit = pg.evaluate("""async () => { const m = window.__gsq.S.model;
            for (const mem of m.members) if (mem.layers.genes) { const gs = await m.genes(mem.name);
              const g = gs.find(x => x.transcripts.some(t => t.coding)); if (g) return { chrom: mem.name, start: g.start, end: g.end, id: g.id, symbol: g.symbol }; }
            return null; }""")
    check(hit is not None, "Genes: a coding gene to look at (%s)" % (hit and hit["symbol"]))
    if not hit:
        return
    sym = hit["symbol"]
    pg.evaluate("window.__gsq.setTab('browse')")
    pg.fill("#where", sym)
    pg.press("#where", "Enter")
    pg.wait_for_function("s => { const S = window.__gsq.S; return S.chrom === s.chrom && S.gene === s.id && S.start <= s.start && S.end >= s.end; }", arg=hit, timeout=120000)
    pg.wait_for_function("window.__gsq.S.shown.every(g => window.__gsq.S.haps.has(g.id))", timeout=120000)
    pg.wait_for_function("s => document.querySelector('#drawer') && document.querySelector('#drawer').innerText.includes(s)", arg=sym, timeout=60000)
    check(True, "Browse: typing %s in the locus box goes to the gene and selects it" % sym)
    pg.focus("#tracks")
    pg.keyboard.press("Escape")
    pg.wait_for_timeout(200)
    # click the gene's glyph in the genes row
    geo = pg.evaluate("""s => { const S = window.__gsq.S; const r = S.lay.rows.find(x => x.key === 'genes' && (x.items || []).some(i => i.g.id === s.id));
        if (!r) return null; const it = r.items.find(i => i.g.id === s.id); return { x: (it.px0 + it.px1) / 2, y: r.y + r.h / 2 }; }""", hit)
    check(geo is not None, "Browse: the gene is drawn in the genes row")
    if geo:
        box = pg.locator("#tracks").bounding_box()
        pg.mouse.click(box["x"] + geo["x"], box["y"] + geo["y"])
        pg.wait_for_function("s => window.__gsq.S.pick && window.__gsq.S.pick.gene === s.id", arg=hit, timeout=30000)
        pg.wait_for_function("() => document.querySelector('#gd-cq') && !/Reading/.test(document.querySelector('#gd-cq').innerText)", timeout=60000)
        dtxt = pg.inner_text("#drawer")
        ok = sym in dtxt and (("stop gained" in dtxt and "p.(Trp7Ter)" in dtxt) if designed else True)
        if designed:
            ok = ok and "p.[(Ala3Thr);(Gln20Ter)]" in dtxt
        check(ok, "Browse: a click on the gene lists what the shown haplotypes do to it%s" % (" (h1: p.(Trp7Ter); h2: p.[(Ala3Thr);(Gln20Ter)])" if designed else ""))
    # the residue row at the start of the coding sequence
    pg.evaluate("""s => { const S = window.__gsq.S; const g = S.genes.find(x => x.id === s.id); const t = g.transcripts[0];
        const p = g.strand === '+' ? t.cdsStart : t.cdsEnd - 1; window.__gsq.go(S.chrom, p - 60, p + 60); }""", hit)
    pg.wait_for_function("() => window.__gsq.S.lay && window.__gsq.S.lay.rows.some(r => r.key === 'aa') && window.__gsq.S.lay.aa", timeout=60000)
    first = pg.evaluate("() => window.__gsq.S.lay.aa.protein[0]")
    check(first == "M", "Browse: the residue row shows the protein under its codons, Met first (%s)" % first)
    # the Genes tab
    pg.evaluate("window.__gsq.setTab('genes')")
    pg.wait_for_function("s => document.querySelector('#gene-panel h3') && document.querySelector('#gene-panel h3').innerText === s", arg=sym, timeout=60000)
    asked = pg.evaluate("() => !!document.querySelector('#gl-find') && [...window.__gsq.S.haps.values()].every(hs => [...hs.values()].every(h => !h.whole))")
    check(asked, "Genes: what the shown genomes change waits to be asked for (a button); opening the tab reads no whole delta")
    pg.wait_for_function("() => document.querySelector('#gp-cq') && !/Computing/.test(document.querySelector('#gp-cq').innerText)", timeout=120000)
    pg.wait_for_function("() => document.querySelector('#gp-protein .protein')", timeout=60000)
    prot = pg.evaluate("() => [...document.querySelectorAll('#gp-protein .ps')].map(e => e.innerText.replace(/\\s+/g, '')).join('')")

    check(prot.startswith("M") and prot.endswith("*"), "Genes: the panel shows the protein, Met to the stop (%d residues)" % (len(prot) - 1))
    if designed:
        cq = pg.inner_text("#gp-cq")
        marks = pg.locator("#gp-cq svg.lollipop .lp").count()
        check("stop gained" in cq and "p.(Trp7Ter)" in cq and marks == 3,
              "Genes: the consequence table and the protein plot show h1's stop at Trp7 and h2's two changes (%d residues marked)" % marks)
        pg.wait_for_function("() => document.querySelector('#gp-up') && !/Reading/.test(document.querySelector('#gp-up').innerText)", timeout=60000)
        check("differs from UniProt" in pg.inner_text("#gp-up") and "W4L" in pg.inner_text("#gp-up"),
              "Genes: the comparison with UniProt names the one residue that differs (W4L)")
    # the gene across genomes
    pg.wait_for_function("() => document.querySelector('#gp-cohort .ch-summary')", timeout=120000)
    summ = pg.inner_text("#gp-cohort .ch-summary")
    prot_rows = pg.locator("#gp-cohort table.ch-prot tbody tr").count()
    aln_rows = pg.locator("#gp-cohort .al-block").first.locator(".al-row").count() if pg.locator("#gp-cohort .al-block").count() else 0
    var_rows = pg.locator("#gp-cohort table.ch-var tbody tr").count()
    if designed:          # GSTOP: h1 p.(Trp7Ter); h2 p.[(Ala3Thr);(Gln20Ter)]; UniProt differs at one residue
        check("2 haplotypes" in summ and "3 variants" in summ and prot_rows == 3 and aln_rows == 4 and var_rows == 3,
              "Across genomes: the summary, the reference and two distinct proteins, four aligned rows (with UniProt's), three variants (%s)" % summ)
        txt = pg.inner_text("#gp-cohort table.ch-prot")
        check("p.(Trp7Ter)" in txt and "Gln20Ter" in txt, "Across genomes: the proteins table names each protein's change")
    else:
        check(prot_rows >= 1 and var_rows >= 0, "Across genomes: the block renders (%s)" % summ)
    full = pg.evaluate("() => document.querySelector('#gp-cohort .al') ? document.querySelector('#gp-cohort .al').innerText.length : 0")
    if full:
        pg.check("#ch-cond")
        pg.wait_for_function("n => document.querySelector('#gp-cohort .al') && document.querySelector('#gp-cohort .al').innerText.length < n", arg=full, timeout=10000)
        check(True, "Across genomes: 'only columns that differ' condenses the alignment")
        pg.uncheck("#ch-cond")
    if var_rows:
        high = pg.evaluate("() => (window.__gsq.S.cohortResult.variants || []).filter(v => v.impact === 'HIGH').length")
        pg.click("#gp-cohort [data-imp=HIGH]")
        pg.wait_for_timeout(150)
        after = pg.locator("#gp-cohort table.ch-var tbody tr").count() if pg.locator("#gp-cohort table.ch-var").count() else 0
        check(after == var_rows - high, "Across genomes: turning off high impact hides its %d variant(s) (%d rows left)" % (high, after))
        pg.click("#gp-cohort [data-imp=HIGH]")
        pg.wait_for_timeout(150)
        with pg.expect_download() as dl:
            pg.click("#gp-cohort [data-x=vcf]")
        with open(dl.value.path()) as f:
            v = f.read()
        body = [x for x in v.split("\n") if x and not x.startswith("#")]
        check(v.startswith("##fileformat=VCFv4.3") and len(body) == var_rows and all(len(x.split("\t")) >= 10 for x in body),
              "Across genomes: the VCF export holds every variant with genotypes (%d lines)" % len(body))
    if pg.locator("#gp-cohort [data-x=clustal]").count():
        with pg.expect_download() as dl:
            pg.click("#gp-cohort [data-x=clustal]")
        with open(dl.value.path()) as f:
            cl = f.read()
        check(cl.startswith("CLUSTAL"), "Across genomes: the Clustal export is a Clustal alignment")
    pg.click("#gp-cohort-block [data-scope=all]")
    pg.wait_for_function("() => document.querySelector('#gp-cohort .ch-summary')", timeout=120000)
    n_all = pg.evaluate("() => window.__gsq.S.cohortResult.summary.genomes")
    want_all = pg.evaluate("""async () => { const S = window.__gsq.S; let n = 0;
        for (const g of S.model.genomes) if (g.status === 0 && (await S.model.entries(g, S.chrom)).length) n++; return n; }""")
    check(n_all == want_all, "Across genomes: 'All' compares every genome that has the sequence (%d)" % n_all)
    pg.click("#gp-cohort-block [data-scope=shown]")
    pg.wait_for_timeout(100)
    if pg.locator("#gl-find").count():          # 5.11.17: asked for (the whole deltas, unless Browse read them already)
        pg.click("#gl-find")
    pg.wait_for_function("() => /genes changed in their protein/.test(document.querySelector('#gl-status').innerText)", timeout=300000)
    st = pg.inner_text("#gl-status")
    import re
    m = re.search(r"([\d,]+) genes changed in their protein", st)
    changed = int(m.group(1).replace(",", "")) if m else -1
    if designed:          # h1: GMIS GSTOP GFS GDEL GDUP GSPL GSTART GSTOPL; h2 adds GSYN and GSEC
        check(changed == 10, "Genes: 10 designed genes are changed in their protein by G's haplotypes (%s)" % st)
    pg.check("#gc")
    pg.wait_for_timeout(200)
    rows = pg.locator("#gl-rows .gl-row").count()
    check(rows == changed, "Genes: 'only genes the shown genomes change' lists those %d genes (%d rows)" % (changed, rows))
    pg.uncheck("#gc")
    pg.fill("#gq", sym.lower())
    pg.wait_for_timeout(150)
    top = pg.locator("#gl-rows .gl-row .sym").first.inner_text()
    check(top == sym, "Genes: searching %s puts it first (%s)" % (sym.lower(), top))
    with pg.expect_download() as dl:
        pg.click("[data-dl=protein]")
    with open(dl.value.path()) as f:
        fa = f.read()
    seq = "".join(fa.split("\n")[1:])
    check(fa.startswith(">") and seq == prot.rstrip("*"), "Genes: the protein FASTA is the translation shown")
    # translate the coding sequence in Tools, and a pasted sequence
    pg.click("#gp-translate")
    pg.wait_for_selector("#tr-out .frames", timeout=60000)
    f1 = pg.evaluate("() => document.querySelector('#tr-out .frame .residues').innerText.replace(/\\s+/g, '')")
    check(f1 == prot.replace("*", "-"), "Tools: frame 1 of the coding sequence is the protein")
    pg.select_option("#tr-src", "paste")
    pg.fill("#tr-text", ">a test\n1 ATG GCC TAA ugg\n")
    pg.click("#tr-go")
    pg.wait_for_selector("#tr-out .frames", timeout=30000)
    f1 = pg.evaluate("() => document.querySelector('#tr-out .frame .residues').innerText.replace(/\\s+/g, '')")
    check(f1 == "MA-W", "Tools: a pasted RNA/DNA sequence with a header and numbers translates (frame 1 %s)" % f1)
    pg.fill("#tr-text", "ATGXX")
    pg.click("#tr-go")
    pg.wait_for_selector("#tr-out .bad", timeout=30000)
    check("not in the" in pg.inner_text("#tr-out"), "Tools: a pasted sequence with letters that are not nucleotides is refused")


def run_app_checks(browser, base, args, source, tampered=True):
    fails = []
    errors = []

    def check(cond, what):
        if not cond:
            fails.append(what)
        print(("ok   " if cond else "FAIL ") + what, flush=True)

    pg = browser.new_page(viewport={"width": 1440, "height": 900})
    pg.on("pageerror", lambda e: errors.append(str(e)))
    pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?" + source)
    pg.wait_for_selector("#tracks", timeout=180000)
    names = pg.evaluate("window.__gsq.S.model.genomes.map(g => g.name)")
    pg.evaluate("names => window.__gsq.select(names)", names)
    pg.wait_for_function("window.__gsq.S.shown.every(g => window.__gsq.S.haps.has(g.id))", timeout=180000)
    pg.wait_for_function("window.__gsq.ready()", timeout=180000)
    info = pg.evaluate("""async () => { const S = window.__gsq.S; return { chrom: S.chrom, n: S.n, members: S.model.members.length,
        genomes: S.model.genomes.length, haps: S.shown.map(g => S.haps.get(g.id).size),
        entries: await Promise.all(S.shown.map(g => S.model.entries(g, S.chrom).then(e => e.length))) }; }""")
    check(info["members"] >= 1 and info["genomes"] == len(names), "opens the source: %d sequences, %d genomes" % (info["members"], info["genomes"]))
    check(info["haps"] == info["entries"] and sum(info["haps"]) >= 1,
          "knows every shown genome's haplotypes of %s (%s; a genome without data there has none)" % (info["chrom"], "+".join(map(str, info["haps"]))))
    # 5.11.17: the edits are read for the window on view, not whole deltas
    od = pg.evaluate("""() => { const S = window.__gsq.S; const hs = []; for (const g of S.shown) for (const x of S.haps.get(g.id).values()) hs.push(x);
        return { whole: S.model.editCache.size, haps: hs.length, window: hs.filter(x => x.edits && !x.whole && x.lo <= S.start && S.end <= x.hi).length,
                 records: hs.reduce((a, x) => a + (x.edits ? x.edits.length : 0), 0), all: hs.reduce((a, x) => a + x.entry.deltaCount, 0) }; }""")
    check(od["whole"] == 0 and od["window"] == od["haps"],
          "opens on the window's edits: no whole delta read; %d of %d haplotypes read for the window (%d of their %d records)"
          % (od["window"], od["haps"], od["records"], od["all"]))
    if pg.evaluate("window.__gsq.S.model.hasGenes() && !!window.__gsq.S.genes"):
        pg.evaluate("window.__gsq.setTab('genes')")
        pg.wait_for_function("() => document.querySelector('#gl-status') && /what the shown genomes change/.test(document.querySelector('#gl-status').innerText)", timeout=60000)
        check(pg.locator("#gl-find").count() == 1 and pg.evaluate("window.__gsq.S.model.editCache.size") == 0,
              "Genes: what the shown genomes change is read when asked for (a button), not on opening the tab")
        pg.evaluate("window.__gsq.setTab('browse')")
    # the window's edits read by region are the whole deltas' there, with the same haplotype coordinates
    eq = pg.evaluate("""async () => { const S = window.__gsq.S, L = window.__gsq.lib, a = S.start, b = S.end;
        const key = (x) => [x.pos, x.del, Array.from(x.ins).join("."), x.shift, x.shiftAfter].join(":");
        let n = 0, edits = 0; const bad = [];
        for (const g of S.shown) for (const [h, x] of S.haps.get(g.id)) {
          const all = await S.model.edits(g, x.entry);
          const r = L.editsIn(x.edits, a, b), w = L.editsIn(all, a, b);
          if (r.map(key).join("|") !== w.map(key).join("|")) bad.push(g.name + " h" + h + ": edits");
          for (let k = 0; k <= 64; k++) {
            const p = Math.min(b - 1, a + Math.floor((b - a) * k / 64)), u = L.refToHap(x.edits, p), v = L.refToHap(all, p);
            if (u.pos !== v.pos || u.deleted !== v.deleted) { bad.push(g.name + " h" + h + ": haplotype position of " + p); break; }
          }
          n++; edits += w.length;
        }
        return { n, edits, bad }; }""")
    check(eq["n"] > 0 and not eq["bad"], "the window's edits read by region are the whole deltas' there, with the same haplotype coordinates (%d haplotypes, %d edits%s)"
          % (eq["n"], eq["edits"], ("; " + "; ".join(eq["bad"][:4])) if eq["bad"] else ""))
    # a window too wide to read as it moves (here: at most one record a read): on a sequence the shown
    # genomes have records of, its rows say so, and the note's button reads the whole deltas
    home = info["chrom"]
    other = pg.evaluate("""async () => { const S = window.__gsq.S;
        for (const m of S.model.members) { if (m.name === S.chrom) continue;
          for (const g of S.shown) if ((await S.model.entries(g, m.name)).some(e => e.deltaCount >= 2)) return m.name; }
        return null; }""")
    if other:
        pg.evaluate("window.__gsq.setRegionRecords(1)")
        pg.evaluate("c => window.__gsq.go(c, 0, window.__gsq.S.model.member(c).n)", other)
        pg.wait_for_function("() => window.__gsq.S.lay && window.__gsq.S.lay.rows.some(r => r.key === 'far') && document.querySelector('#far-read')", timeout=60000)
        far = pg.evaluate("window.__gsq.S.lay.rows.filter(r => r.key === 'far').length")
        whole0 = pg.evaluate("[...window.__gsq.S.haps.values()].some(hs => [...hs.values()].some(h => h.whole))")
        pg.click("#far-read")
        pg.wait_for_function("() => window.__gsq.S.lay && !window.__gsq.S.lay.rows.some(r => r.key === 'far' || r.key === 'wait') && !document.querySelector('#far-read')", timeout=180000)
        rows = pg.evaluate("window.__gsq.S.lay.rows.filter(r => r.key === 'hap').length")
        want = pg.evaluate("[...window.__gsq.S.haps.values()].reduce((a, hs) => a + hs.size, 0)")
        check(far >= 1 and not whole0 and rows == want,
              "Browse: on %s whole, too wide a window says so in %d row(s) and reads nothing; its button reads the whole deltas and every haplotype is drawn (%d of %d)"
              % (other, far, rows, want))
        pg.evaluate("window.__gsq.setRegionRecords(3000)")
        pg.evaluate("c => window.__gsq.go(c, 0, 60000)", home)
        pg.wait_for_function("() => window.__gsq.S.chrom === '%s' && window.__gsq.ready()" % home, timeout=60000)
    # go to the first variant of the first genome and click it
    v = pg.evaluate("""async () => { const S = window.__gsq.S; for (const g of S.shown) for (const [h, x] of S.haps.get(g.id)) {
        const all = await S.model.edits(g, x.entry);
        if (all.length) { const e = all[Math.floor(all.length / 2)]; return { pos: e.pos, del: e.del, ins: e.ins.length, g: g.name, h }; } } return null; }""")
    check(v is not None, "a genome has variants")
    if v:
        pg.evaluate("p => window.__gsq.go(window.__gsq.S.chrom, p - 40, p + 40)", v["pos"])
        pg.wait_for_function("window.__gsq.S.seq && window.__gsq.S.seqStart === window.__gsq.S.start && window.__gsq.ready()", timeout=60000)
        box = pg.locator("#tracks").bounding_box()
        span = pg.evaluate("window.__gsq.S.end - window.__gsq.S.start")
        start = pg.evaluate("window.__gsq.S.start")
        x = box["x"] + 136 + (v["pos"] - start + 0.5) / span * (box["width"] - 136 - 12)
        pg.mouse.click(x, box["y"] + 40)
        pg.wait_for_timeout(300)
        txt = pg.inner_text("#drawer")
        check(("%s" % (v["pos"] + 1)) in txt.replace(",", "") and any(k in txt for k in ("snv", "ins", "del", "complex")),
              "a click on the variant at %d lists the alleles there" % (v["pos"] + 1))
        first = pg.locator("#drawer tbody tr").first
        check("differs" in (first.get_attribute("class") or "") and v["g"] in first.inner_text(),
              "the haplotypes that differ there come first (%s)" % first.inner_text().split("\t")[0])
        pg.focus("#tracks")
        pg.keyboard.press("Escape")
        pg.wait_for_timeout(200)
        check(pg.locator("#drawer.picked").count() == 0 and pg.evaluate("window.__gsq.S.pick") is None,
              "Esc closes the alleles of the picked base")
    pg.evaluate("window.__gsq.go(window.__gsq.S.chrom, 0, window.__gsq.S.n)")
    pg.wait_for_timeout(500)
    # compare
    pg.evaluate("window.__gsq.setTab('compare')")
    pg.click("[data-scope=whole]")
    pg.wait_for_selector("table.data tbody tr", timeout=60000)
    pg.wait_for_timeout(500)
    rows = pg.locator(".pane .block table.data").first.locator("tbody tr").count()
    check(rows == len(names), "Compare: one row per genome (%d)" % rows)
    sites = pg.locator("tr[data-pos]").count()
    check(sites > 0, "Compare: the site table lists %d sites" % sites)
    # rebuild one haplotype, then every haplotype, then the reference
    pg.evaluate("window.__gsq.setTab('rebuild')")
    pg.wait_for_selector("#rb-go", timeout=30000)
    pg.click("#rb-go")
    pg.wait_for_selector(".verdict", timeout=300000)
    check("Identical" in pg.inner_text(".verdict") and "(background thread)" in pg.inner_text("#rb-out"),
          "Rebuild: the haplotype rebuilt in the page (its tree in a worker) has its recorded id")
    pg.click("#rb-all")
    pg.wait_for_function("document.querySelector('#rb-out') && /haplotypes identical to their recorded ids/.test(document.querySelector('#rb-out').innerText)", timeout=900000)
    t = pg.inner_text("#rb-out")
    import re
    m = re.search(r"(\d+) of (\d+) haplotypes identical", t)
    check(m and m.group(1) == m.group(2), "Rebuild: every haplotype identical to its recorded id (%s)" % (m.group(0) if m else t[-200:]))
    pg.click("#rb-ref")
    pg.wait_for_selector(".verdict", timeout=300000)
    pg.wait_for_function("/registered sequence/.test(document.querySelector('.verdict').innerText)", timeout=300000)
    check("is the registered sequence" in pg.inner_text(".verdict"), "Rebuild: the reference rebuilt in the page is the registered sequence")
    # tools
    pg.evaluate("p => { window.__gsq.setTab('browse'); window.__gsq.go(window.__gsq.S.chrom, p, p + 20000); }", max(0, (v or {"pos": 30000})["pos"] - 10000))
    pg.wait_for_function("window.__gsq.S.seq && window.__gsq.S.seqStart === window.__gsq.S.start", timeout=60000)
    pg.evaluate("window.__gsq.setTab('tools')")
    pg.fill("#mt-p", "GATC")
    pg.click("#mt-go")
    pg.wait_for_function("/matches in/.test(document.querySelector('#mt-out').innerText)", timeout=60000)
    check(int(pg.inner_text("#mt-out").split(" ")[0].replace(",", "")) > 0, "Tools: a motif search finds matches")
    with pg.expect_download() as dl:
        pg.click("#ex-proof")
    pg.wait_for_function("/Verified/.test(document.querySelector('#ex-out').innerText)", timeout=60000)
    check(dl.value.suggested_filename.endswith(".proof.json"), "Tools: a range proof of the window, verified, saved")
    pg.evaluate("window.__gsq.setTab('chain')")
    if source.startswith("pack="):
        check(pg.locator("h4", has_text="Upload plan").count() == 1, "Chain: the upload plan is shown")
    else:
        check("GenomeRegistry" in pg.inner_text(".pane"), "Chain: the registry and the store are shown")
    if pg.evaluate("window.__gsq.S.model.hasGenes()"):
        genes_checks(pg, check)
    check(not errors, "no script errors" + ("" if not errors else ": " + "; ".join(errors[:3])))
    pg.close()
    if not tampered:
        return fails
    # a host that forbids workers (one cannot be made, or it cannot start): the tree is built on the page's thread
    for how, script in (("cannot be made", "window.Worker = function () { throw new DOMException('blocked', 'SecurityError'); };"),
                        ("cannot start", "window.Worker = class { constructor() { setTimeout(() => this.onerror && this.onerror({ preventDefault() {} }), 0); }"
                                         " postMessage() {} terminate() {} };")):
        pg = browser.new_page(viewport={"width": 1440, "height": 900})
        errs = []
        pg.on("pageerror", lambda e: errs.append(str(e)))
        pg.add_init_script(script)
        pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?" + source + "&tab=rebuild")
        pg.wait_for_selector("#rb-go", timeout=180000)
        pg.click("#rb-go")
        pg.wait_for_selector(".verdict", timeout=300000)
        txt = pg.inner_text("#rb-out")
        check("Identical" in txt and "this page's thread" in txt and not errs,
              "Rebuild where a worker %s: built on the page's thread, identical to its recorded id" % how)
        pg.close()
    # a pack with a changed byte is refused
    pg = browser.new_page()
    pg.goto(base + "/genome/ui/dist/gl1seq-genome.html?pack=/tampered.gsqpack")
    pg.wait_for_selector(".start .err", timeout=60000)
    pg.wait_for_function("document.querySelector('.start .err') && document.querySelector('.start .err').innerText.length > 0", timeout=60000)
    check("does not hash to its id" in pg.inner_text(".start .err"), "a tampered pack is refused: " + pg.inner_text(".start .err")[:100])
    pg.close()
    return fails
