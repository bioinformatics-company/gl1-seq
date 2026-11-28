#!/usr/bin/env python3
"""Headless check of gl1-seq Studio's certificate flows, on the single-file build (no Node.js).

Builds ui/dist/gl1seq-studio.html, adds a driver script to it, opens it in headless Chromium and
drives the page as a user would, on the example repository it creates on first start:

* History: "Certify" the example edit; the dialog shows the certificate verified, its compact and
  plain binary sizes and what a certificate proves; "Download binary (.gsq3)" saves the compact form;
* Proofs: the certificate verifies, with the same note; an interval lifts through it; the origin of
  an interval around the edit shows the new letter; the chain file's name fields hold the record
  name the repository knows (chr21, on both sides), a name with whitespace is refused inline with the
  port's message, and "Download chain file (.chain)" saves the certified chain with the default and
  with an edited name; the compact form the page saved verifies as
  pasted 0x-hex and as a .gsq3 file, and the plain form as 0x-hex; a compact certificate that
  decodes to more than the symbol budget is refused while decoding; a tampered copy is refused;
* History: "Export verifiable history" of main; it verifies, and lifts an interval of the root;
* Edit: "Certify this change" on previewed edits; Proofs: a range proof still verifies;
* Proofs: artifacts the Python reference wrote (tests/vectors/splice_vectors.json) verify there
  too: a duplication certificate (and its chain file, with the default names), the history of an
  assembly member, a tampered history refused.

The page posts what it did and the artifacts it made; this script prints each step and, when the
Python reference (gl1seq) is importable, checks those artifacts with it: the certificate and the
history verify there too, and the binary forms the page's port wrote (the compact one it saved,
and the plain one) and the chain files it saved are byte for byte the reference's. Exit status 0
when every step passes.

    python3 ui/check.py            # CHROME=/path/to/chrome to choose the browser
"""
import glob
import http.server
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

DRIVER = r"""
<script type="module">
(async function () {
  const steps = [], out = { steps };
  const ok = (name, cond, detail) => steps.push({ name, ok: !!cond, detail: String(detail ?? "").slice(0, 300) });
  const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
  const q = (sel) => document.querySelector("#gl1seq-studio " + sel);
  const until = async (test, what, ms = 30000) => {
    for (let t = 0; t < ms; t += 50) { const v = test(); if (v) return v; await sleep(50); }
    throw new Error("timed out waiting for " + what);
  };
  const el = (sel) => until(() => q(sel), sel);
  const text = (sel) => (q(sel)?.textContent || "").replace(/\s+/g, " ").trim();
  const click = async (sel) => { (await el(sel)).click(); await sleep(30); };
  const set = (sel, v) => { q(sel).value = v; };
  try {
    const G = await import("/ports/js/gsq.mjs");
    await el("dl");
    // 1. History: certify the example substitution
    await click('[data-act="tab"][data-tab="history"]');
    const sub = await until(() => [...document.querySelectorAll("#gl1seq-studio .commit")]
      .find((c) => /substitute base 5,001/.test(c.textContent)), "the example substitution in the history");
    sub.querySelector('[data-act="certify"]').click();
    await sleep(30);
    ok("History: certify the example edit", /Verified here/.test(text("#cert-verdict")), text("#cert-verdict"));
    const certJson = q("#art-json").value, cert = JSON.parse(certJson);
    out.certificate = certJson;
    const NOTE = "A certificate proves integrity: that this sequence is exactly the stated piece table of the input sequences, " +
      "and that its tree is canonical. It does not prove that an edit is biologically right, or that a lifted interval is homologous.";
    const sizes = /binary ([0-9,]+) bytes compact, ([0-9,]+) bytes plain/.exec(text("#cert-size"));
    const num = (s) => Number(s.replace(/,/g, ""));
    ok("History: the dialog shows the compact size next to the plain size",
      sizes && num(sizes[1]) === G.encodeCertificateCompact(cert).length && num(sizes[2]) === G.encodeCertificate(cert).length && num(sizes[1]) < num(sizes[2]),
      text("#cert-size"));
    ok("History: the dialog says what a certificate proves and does not", text("#cert-note") === NOTE, text("#cert-note"));
    // "Download binary (.gsq3)" saves the compact form: the page's links to blobs are caught before the browser saves
    // them, here and for every later download of the run
    const saved = [], blobs = new Map();
    const createURL = URL.createObjectURL.bind(URL), click0 = HTMLAnchorElement.prototype.click;
    URL.createObjectURL = (b) => { const u = createURL(b); blobs.set(u, b); return u; };
    HTMLAnchorElement.prototype.click = function () {
      const b = this.download && blobs.get(this.href);
      if (!b) return click0.call(this);
      b.arrayBuffer().then((buf) => saved.push({ filename: this.download, bytes: new Uint8Array(buf) }));
    };
    await click('[data-act="save-bin"]');
    const file = await until(() => saved[0], "the binary download");
    const canon = (x) => JSON.stringify(x, (k, v) => (v && typeof v === "object" && !Array.isArray(v)
      ? Object.fromEntries(Object.keys(v).sort().map((key) => [key, v[key]])) : typeof v === "bigint" ? String(v) : v));
    const compact = file.bytes;
    out.compact = G.toHex(compact);
    ok("History: \"Download binary (.gsq3)\" saves the compact form (kind 0x03), which decodes to the certificate",
      /\.gsq3$/.test(file.filename) && compact[4] === 3 && G.equalBytes(compact, G.encodeCertificateCompact(cert)) &&
      canon(G.decodeBinary(compact)) === canon(cert), `${file.filename}, ${compact.length} bytes, kind ${compact[4]}`);
    // 2. Proofs: it verifies, lifts and traces
    await click('[data-act="to-proofs"]');
    ok("Proofs: the certificate verifies", /^Valid splice certificate:/.test(text(".msgline.good")), text(".panel .msgline"));
    ok("Proofs: the verdict says what a certificate proves and does not", text("#verdict-note") === NOTE, text("#verdict-note"));
    set("#m-from", "10"); set("#m-to", "20");
    await click('[data-act="map-lift"]');
    ok("Proofs: an interval of the input lifts through the certificate", text("#m-out") === "10–20 in the output", text("#m-out"));
    set("#o-from", "4991"); set("#o-to", "5011");
    await click('[data-act="map-origin"]');
    const rows = [...q("#o-out").querySelectorAll("tr")].slice(1).map((r) => r.textContent.replace(/\s+/g, " ").trim());
    ok("Proofs: the origin around the edit shows the new letter", rows.length === 3 && rows[1].startsWith("5,001–5,001") && /new letters/.test(rows[1]) && /4,991–5,000/.test(rows[0]), rows.join(" | "));
    // its coordinate map as a chain file, named as the user's BED and GFF files name the sequence (its record name)
    ok("Proofs: the chain file's hint (liftOver and CrossMap read it; every block is proven)",
      text("#chain-hint") === "liftOver and CrossMap read it, and every block in it is a piece this certificate proves.", text("#chain-hint"));
    const nameFields = () => [...document.querySelectorAll("#gl1seq-studio [data-chain-name]")];
    const typeName = (k, v) => { const f = nameFields()[k]; f.value = v; f.dispatchEvent(new Event("input", { bubbles: true })); };
    const chained = (k) => until(() => saved.filter((f) => /\.chain$/.test(f.filename))[k], "chain download " + (k + 1));
    const namesIn = (t) => { const h = (t.split("\n").find((l) => l.startsWith("chain ")) || "").split(" "); return [h[2], h[7]]; };
    ok("Proofs: the name fields hold the record name the repository knows, on both sides (chr21, no range text)",
      nameFields().map((f) => f.value).join() === "chr21,chr21", nameFields().map((f) => f.value).join());
    await click('[data-act="save-chain"]');
    const chainText = new TextDecoder().decode((await chained(0)).bytes);
    out.chain = chainText;
    out.chain_names = ["chr21", "chr21"];
    ok("Proofs: \"Download chain file (.chain)\" saves the certified chain, with those names",
      namesIn(chainText).join() === "chr21,chr21" && chainText === G.certifiedChain(cert, { names: out.chain_names }).chain, chainText.slice(0, 300));
    typeName(0, "chr 21");
    ok("Proofs: a name with whitespace is refused inline, with the port's message, as it is typed",
      !q("#chain-error").hidden && text("#chain-error") === "chain names are non-empty and contain no whitespace", text("#chain-error"));
    await click('[data-act="save-chain"]');
    await sleep(300);
    ok("Proofs: and the download refuses it (the message stays, nothing is saved)",
      saved.filter((f) => /\.chain$/.test(f.filename)).length === 1 && text("#chain-error") === "chain names are non-empty and contain no whitespace", text("#chain-error"));
    typeName(0, "chr21");
    typeName(1, "chr21_edited");
    await click('[data-act="save-chain"]');
    const editedText = new TextDecoder().decode((await chained(1)).bytes);
    out.chain_edited = editedText;
    out.chain_edited_names = ["chr21", "chr21_edited"];
    ok("Proofs: an edited name is used, and the inline message is gone",
      q("#chain-error").hidden && namesIn(editedText).join() === "chr21,chr21_edited" &&
      editedText === G.certifiedChain(cert, { names: out.chain_edited_names }).chain, editedText.slice(0, 300));
    // 3. the binary forms: the compact one the page saved, as 0x-hex and as a file, and the plain one
    set("#vp-in", G.toHex(compact));
    await click('[data-act="verify"]');
    ok("Proofs: the compact binary form verifies as 0x-hex", text(".msgline.good").startsWith(`Valid splice certificate (binary form, ${compact.length.toLocaleString("en-US")} bytes)`), text(".panel .msgline"));
    set("#vp-in", "");
    const fileIn = async (bytes, name) => {
      const dt = new DataTransfer();
      dt.items.add(new File([bytes], name, { type: "application/octet-stream" }));
      const fi = q("#vp-file");
      fi.files = dt.files;
      fi.dispatchEvent(new Event("change", { bubbles: true }));
      await until(() => q("main").textContent.includes(name), "the file " + name + " to be read");
    };
    await fileIn(compact, "change.gsq3");
    ok("Proofs: the compact binary form verifies as a .gsq3 file", /^Valid splice certificate \(binary form/.test(text(".msgline.good")), text(".panel .msgline"));
    const bin = G.encodeCertificate(cert);
    out.binary = G.toHex(bin);
    set("#vp-in", G.toHex(bin));
    await click('[data-act="verify"]');
    ok("Proofs: the plain binary form (kind 0x02) verifies as 0x-hex", text(".msgline.good").startsWith(`Valid splice certificate (binary form, ${bin.length.toLocaleString("en-US")} bytes)`), text(".panel .msgline"));
    // a compact certificate that decodes to more bytes than the page's symbol budget is refused while decoding
    {
      const codes = G.normalize("ACGT".repeat(4096), "dna").codes, leaf = G.encodeLeaf("nuc", codes);
      const seg = G.concatBytes(Uint8Array.of(1, 1, 1, 0, 0), G.uvarint(codes.length)), k = 12200;   // 12,200 derived leaves of 4,103 bytes
      const head = G.concatBytes(Uint8Array.of(0x47, 0x53, 0x51, 3, 3, 1, 0, 1, 2), G.uvarint(codes.length), G.uvarint(leaf.length), leaf,
        new Uint8Array(40), Uint8Array.of(0), G.uvarint(k));
      const bomb = new Uint8Array(head.length + k * seg.length);
      bomb.set(head);
      for (let i = 0; i < k; i++) bomb.set(seg, head.length + i * seg.length);
      await fileIn(bomb, "large.gsq3");
      ok(`Proofs: ${bomb.length.toLocaleString("en-US")} bytes that decode to 50 MB are refused while decoding (the symbol budget bounds decoded bytes)`,
        text(".msgline.bad") === "Not valid: decoded certificate larger than the bound of 50000000 bytes", text(".panel .msgline"));
    }
    // 4. a tampered certificate is refused
    const bad = JSON.parse(certJson);
    bad.pieces[1].letters = bad.pieces[1].letters === "A" ? "C" : "A";
    set("#vp-in", JSON.stringify(bad));
    await click('[data-act="verify"]');
    ok("Proofs: a tampered certificate is refused", /^Not valid/.test(text(".msgline.bad")), text(".panel .msgline"));
    // 5. History: export the verifiable history of main, verify it, lift through it
    await click('[data-act="tab"][data-tab="history"]');
    await click('[data-act="export-history"]');
    ok("History: export a verifiable history", /^Verified here: 2 commits, 1 certified change/.test(text("#hist-verdict")), text("#hist-verdict"));
    out.history = q("#art-json").value;
    await click('[data-act="to-proofs"]');
    ok("Proofs: the history verifies", /^Valid history: 2 commits, 1 certified change/.test(text(".msgline.good")), text(".panel .msgline"));
    set("#m-from", "10"); set("#m-to", "20");
    await click('[data-act="map-lift"]');
    ok("Proofs: an interval of the root lifts into the head", text("#m-out") === "10–20 in the head", text("#m-out"));
    set("#m-from", "4995"); set("#m-to", "5005");
    await click('[data-act="map-lift"]');
    ok("Proofs: an interval over the edit has no strict image", /^No image/.test(text("#m-out")), text("#m-out"));
    q("#m-loose").checked = true;
    await click('[data-act="map-lift"]');
    ok("Proofs: loose, it lifts to the parts on either side", text("#m-out") === "4,995–5,000, 5,002–5,005 in the head", text("#m-out"));
    // the history's certified receipt verifies on its own, and maps like the certificate
    set("#vp-in", JSON.stringify(JSON.parse(out.history).entries[1].certified_receipt));
    await click('[data-act="verify"]');
    ok("Proofs: the history's certified receipt verifies", /^Valid certified receipt: .* is the apply of its inputs\./.test(text(".msgline.good")), text(".panel .msgline"));
    const assumed = text(".msgline.good + dl.ids").replace(/^.*assumes canonical\s*/, "");
    ok("Proofs: the receipt says what it assumes canonical (its input)",
      assumed.startsWith(JSON.parse(out.history).entries[1].certified_receipt.inputs[0]), assumed);
    set("#o-from", "5000"); set("#o-to", "5002");
    await click('[data-act="map-origin"]');
    const rrows = [...q("#o-out").querySelectorAll("tr")].slice(1).map((r) => r.textContent.replace(/\s+/g, " ").trim());
    ok("Proofs: the receipt traces the new letter", rrows.length === 3 && /new letters/.test(rrows[1]), rrows.join(" | "));
    // 6. Edit: certify previewed edits before committing
    await click('[data-act="tab"][data-tab="edit"]');
    const row = await el('[data-row="0"]');
    row.querySelector('[data-k="pos"]').value = "100";
    row.querySelector('[data-k="del"]').value = "2";
    row.querySelector('[data-k="ins"]').value = "GATTACA";
    await click('[data-act="preview"]');
    await click('[data-act="certify-preview"]');
    ok("Edit: certify the previewed edits", /Verified here/.test(text("#cert-verdict")), text("#cert-verdict"));
    await click('[data-act="close"]');
    // 7. Proofs: a range proof made here still verifies
    await click('[data-act="tab"][data-tab="proofs"]');
    set("#p-from", "1"); set("#p-to", "50");
    await click('[data-act="prove"]');
    set("#vp-in", q("#p-json").value);
    await click('[data-act="verify"]');
    ok("Proofs: a range proof verifies", /^Valid range proof: symbols 1–50 of/.test(text(".msgline.good")), text(".panel .msgline"));
    set("#vp-in", G.toHex(G.encodeProof(JSON.parse(q("#p-json").value))));
    await click('[data-act="verify"]');
    ok("Proofs: its binary form verifies as 0x-hex", /^Valid range proof \(binary form, [0-9,]+ bytes\): symbols 1–50 of/.test(text(".msgline.good")), text(".panel .msgline"));
    set("#vp-in", "{\"gsq\": 3, \"kind\": \"history\"}");
    await click('[data-act="verify"]');
    ok("Proofs: a malformed history is refused", /^Not valid/.test(text(".msgline.bad")), text(".panel .msgline"));
    set("#vp-in", certJson.replace("{", "{\"gsq\": 3, "));
    await click('[data-act="verify"]');
    ok("Proofs: JSON text with a repeated key is refused (read as strictly as the reference reads it)",
      text(".msgline.bad") === "Not valid: repeated key 'gsq'", text(".panel .msgline"));
    // 8. artifacts the Python reference made (tests/vectors/splice_vectors.json)
    const V = await (await fetch("/tests/vectors/splice_vectors.json")).json();
    const dup = V.certificates.accept.find((c) => c.name === "duplication").certificate;
    set("#vp-in", JSON.stringify(dup));
    await click('[data-act="verify"]');
    ok("Proofs: the reference's duplication certificate verifies", /^Valid splice certificate:/.test(text(".msgline.good")), text(".panel .msgline"));
    set("#m-from", "850001"); set("#m-to", "850100");
    await click('[data-act="map-lift"]');
    ok("Proofs: a duplicated interval lifts to both copies", text("#m-out") === "850,001–850,100, 950,001–950,100 in the output", text("#m-out"));
    ok("Proofs: for sequences this repository does not hold, the name fields hold input0 and output",
      nameFields().map((f) => f.value).join() === "input0,output", nameFields().map((f) => f.value).join());
    await click('[data-act="save-chain"]');
    const dupChain = new TextDecoder().decode((await chained(2)).bytes);
    out.chain_dup = dupChain;
    ok("Proofs: its chain file uses those names (two chains: the duplicate goes back)",
      dupChain === G.certifiedChain(dup).chain && dupChain.split("\n").filter((l) => l.startsWith("chain ")).length === 2 &&
      dupChain.includes(" input0 2287100 + 0 900000 output "), dupChain.slice(0, 300));
    const hv = V.histories.accept[0];
    set("#vp-in", JSON.stringify(hv.bundle));
    await click('[data-act="verify"]');
    ok("Proofs: the reference's history of an assembly member verifies",
      text(".msgline.good") === `Valid history: ${hv.summary.commits} commits, ${hv.summary.changes} certified changes.` &&
      text(".msgline.good + dl.ids").includes(hv.summary.head) && text(".msgline.good + dl.ids").includes(hv.summary.member), text(".msgline.good + dl.ids"));
    set("#m-from", "11"); set("#m-to", "20");
    await click('[data-act="map-lift"]');
    ok("Proofs: an interval of its root lifts into its head", text("#m-out") === "11–20 in the head", text("#m-out"));
    set("#vp-in", JSON.stringify(V.histories.reject[0].bundle));
    await click('[data-act="verify"]');
    ok("Proofs: a tampered history from the vectors is refused", text(".msgline.bad") === "Not valid: " + V.histories.reject[0].error, text(".panel .msgline"));
  } catch (e) {
    ok("driver", false, (e && e.stack) || e);
  }
  fetch("/__report", { method: "POST", body: JSON.stringify(out) });
})();
</script>
"""


def find_chrome():
    """A headless Chromium: $CHROME, a Playwright install, or one on the PATH."""
    if os.environ.get("CHROME"):
        return os.environ["CHROME"]
    for pat in ("/opt/pw-browsers/chromium_headless_shell-*/chrome-headless-shell-linux64/chrome-headless-shell",
                os.path.expanduser("~/.cache/ms-playwright/chromium_headless_shell-*/chrome-headless-shell-linux64/chrome-headless-shell")):
        hits = sorted(glob.glob(pat))
        if hits:
            return hits[-1]
    for name in ("chrome-headless-shell", "chromium", "chromium-browser", "google-chrome", "google-chrome-stable"):
        if shutil.which(name):
            return shutil.which(name)
    for p in ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", "/Applications/Chromium.app/Contents/MacOS/Chromium"):
        if os.path.exists(p):
            return p
    return None


def run_page(html, chrome, timeout=180):
    """Serve the page at / (and the repository's files beside it), open it headless, return what it posts."""
    got = {}

    class Handler(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=ROOT, **k)

        def log_message(self, *a):
            pass

        def do_GET(self):
            if self.path in ("/", "/index.html"):
                body = html.encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
            else:
                super().do_GET()

        def do_POST(self):
            got["report"] = self.rfile.read(int(self.headers.get("Content-Length") or 0)).decode("utf-8")
            self.send_response(204)
            self.end_headers()

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    prof = tempfile.mkdtemp(prefix="gsq-ui-check-")
    b = subprocess.Popen([chrome, "--headless", "--no-sandbox", "--disable-gpu", "--user-data-dir=" + prof,
                          "http://127.0.0.1:%d/" % srv.server_address[1]], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        t0 = time.time()
        while "report" not in got and time.time() - t0 < timeout and b.poll() is None:
            time.sleep(0.1)
    finally:
        b.terminate()                          # by its PID, never by name
        try:
            b.wait(timeout=10)
        except subprocess.TimeoutExpired:
            b.kill()
        srv.shutdown()
        shutil.rmtree(prof, ignore_errors=True)
    return got.get("report")


def cross_check(report):
    """The page's artifacts against the Python reference; a list of (name, ok, detail)."""
    sys.path.insert(0, ROOT)
    try:
        from gl1seq import binary as BIN
        from gl1seq import certify as C
        from gl1seq import history as H
    except Exception as e:                     # the reference is optional here
        return [("the Python reference is not importable; skipped (%s)" % e, True, "")]
    res = []
    cert = json.loads(report["certificate"])
    try:
        s = C.verify_certificate(cert)
        res.append(("reference: the page's certificate verifies", s["output"] == cert["output"]["id"], s["output"]))
    except Exception as e:
        res.append(("reference: the page's certificate verifies", False, e))
    want = "0x" + BIN.encode_certificate_compact(cert).hex()
    res.append(("reference: the compact binary form the page saved is the reference's, byte for byte", report.get("compact") == want, len(want) // 2 - 1))
    want = "0x" + BIN.encode_certificate(cert).hex()
    res.append(("reference: the page's plain binary form is the reference's, byte for byte", report.get("binary") == want, len(want) // 2 - 1))
    try:
        h = json.loads(report["history"])
        v = H.verify_history(h, trusted_root=h["root_sequence"])
        lifted = H.lift_history(h, [[9, 20]])["lifted"]
        res.append(("reference: the page's history verifies and lifts", v["changes"] == 1 and lifted == [[[9, 20]]], v))
    except Exception as e:
        res.append(("reference: the page's history verifies and lifts", False, e))
    from gl1seq.api import verify_certificate
    want = verify_certificate(cert, chain=True, names=report.get("chain_names")).get("chain")
    res.append(("reference: the chain file the page saved is the service's, byte for byte", report.get("chain") == want, (want or "")[:200]))
    want = verify_certificate(cert, chain=True, names=report.get("chain_edited_names")).get("chain")
    res.append(("reference: the chain file with an edited name is the service's, byte for byte", report.get("chain_edited") == want, (want or "")[:200]))
    with open(os.path.join(ROOT, "tests", "vectors", "splice_vectors.json")) as f:
        dup = next(c["certificate"] for c in json.load(f)["certificates"]["accept"] if c["name"] == "duplication")
    want = verify_certificate(dup, chain=True).get("chain")
    res.append(("reference: the duplication certificate's chain file from the page is the service's, byte for byte",
                report.get("chain_dup") == want, (want or "")[:200]))
    return res


def main():
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable, os.path.join(HERE, "build.py")], capture_output=True, text=True, env=env)
    if r.returncode:
        print("build failed:", r.stdout, r.stderr)
        return 1
    chrome = find_chrome()
    if not chrome:
        print("no Chrome or Chromium found; set CHROME=/path/to/chrome")
        return 2
    with open(os.path.join(HERE, "dist", "gl1seq-studio.html"), encoding="utf-8") as f:
        page = f.read()
    t0 = time.time()
    text = run_page(page.replace("</body>", DRIVER + "</body>"), chrome)
    if not text:
        print("the page sent no report")
        return 1
    report = json.loads(text)
    rows = [(s["name"], s["ok"], s["detail"]) for s in report["steps"]]
    if all(ok for _, ok, _ in rows) and "certificate" in report and "history" in report:
        rows += cross_check(report)
    failed = 0
    for name, ok, detail in rows:
        print(("ok    " if ok else "FAIL  ") + name + ("" if ok else "  [%s]" % detail))
        failed += not ok
    print("%d checks, %d failed, %.1f s" % (len(rows), failed, time.time() - t0))
    print("ALL PASS" if not failed else "FAIL %d" % failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
