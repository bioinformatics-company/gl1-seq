"""B8: the same identifiers from four implementations, and how fast each computes them.

Each implementation reads the decompressed hs38DH chr21 FASTA (46.7 Mb with its soft mask) and
computes what `gsq add` computes for it: the sequence id, the leaf-aligned soft-mask layer and the
view id. The ids must be equal; the time is the best of three single-threaded runs, file reading
and FASTA parsing included. Python is the reference (gl1seq), Go and C++ run their command-line
tools (built here from ports/go and ports/cpp), JavaScript runs the port in headless Chromium
(through Playwright, when it is installed). An implementation whose toolchain is missing is
skipped and listed as such.

    GSQ_DATA=/path/to/test-datasets/data python3 bench/b8_ports.py
"""
import gzip
import http.server
import json
import os
import shutil
import socketserver
import subprocess
import sys
import tempfile
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, ROOT, save  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq.fasta import read_fasta  # noqa: E402
from gl1seq.repo import hx, view_id  # noqa: E402

RUNS = 3


def best(fn, runs=RUNS):
    out, ts = None, []
    for _ in range(runs):
        t = time.perf_counter()
        out = fn()
        ts.append(time.perf_counter() - t)
    return out, min(ts)


def python_ids(path):
    """What `gsq add` computes for the file, without storing anything: per record the sequence id,
    the soft-mask layer and the view id, and the id of the assembly over all records."""
    def run():
        res, recs = [], []
        for name, data in read_fasta(path):
            codes, mask = normalize(data, DNA)
            t = build(codes, DNA)
            layer = RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, mask)) if mask else None
            res.append({"name": name, "n": t.n, "seq": hx(t.id), "mask": hx(layer.id) if layer else None,
                        "view": hx(view_id(t.id, [(RC.KIND_MASK, layer.id)])) if layer else None})
            recs.append(RC.assembly_record(name, t.id, t.n, layer.id if layer else None))
        res.append({"assembly": hx(RC.build_rtree(RC.KIND_ASSEMBLY, recs).id)})
        return res
    return best(run)


def parse_json(text):
    """A tool's JSON output: one document, or one object per line."""
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        return [json.loads(line) for line in text.splitlines() if line.strip().startswith("{")]


def tool_ids(cmd):
    def run():
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if r.returncode:
            raise RuntimeError(r.stderr[-2000:])
        return r.stdout
    return best(run)


JS_PAGE = """<!doctype html><meta charset="utf-8"><title>b8</title><pre id="out">running</pre>
<script type="module">
import * as G from "/ports/js/gsq.mjs";
window.b8 = async (url, runs) => {
  const bytes = new Uint8Array(await (await fetch(url)).arrayBuffer());
  const times = [];
  let res;
  for (let r = 0; r < runs; r++) {
    const t0 = performance.now();
    res = G.fastaIds(bytes, "dna", { aliases: false });     // what gsq add computes, as the tools do
    times.push(performance.now() - t0);
  }
  return { res, best: Math.min(...times) / 1000 };
};
document.getElementById("out").textContent = "ready";
</script>"""


def js_ids(path):
    """The JavaScript port in headless Chromium (Playwright), served from the repository; the page
    and the FASTA are served from memory and a temporary file, nothing is written into the tree."""
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        return None, None, "Playwright is not installed"

    class Handler(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=ROOT, **k)

        def log_message(self, *a):
            pass

        def do_GET(self):
            if self.path == "/__b8/page.html":
                body, ctype = JS_PAGE.encode(), "text/html"
            elif self.path == "/__b8/input.fa":
                with open(path, "rb") as f:
                    body, ctype = f.read(), "text/plain"
            else:
                return super().do_GET()
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    with socketserver.TCPServer(("127.0.0.1", 0), Handler) as srv:
        port = srv.server_address[1]
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        try:
            with sync_playwright() as p:
                b = p.chromium.launch()
                pg = b.new_page()
                pg.goto(f"http://127.0.0.1:{port}/__b8/page.html")
                pg.wait_for_function("document.getElementById('out').textContent === 'ready'", timeout=60000)
                out = pg.evaluate("([u, n]) => window.b8(u, n)", [f"http://127.0.0.1:{port}/__b8/input.fa", RUNS])
                b.close()
        finally:
            srv.shutdown()
    return out["res"], out["best"], None


def main():
    work = tempfile.mkdtemp(prefix="gsq-b8-")
    fa = os.path.join(work, "chr21.fa")
    with gzip.open(CHR21, "rb") as src, open(fa, "wb") as dst:
        shutil.copyfileobj(src, dst)
    mb = os.path.getsize(fa) / 1e6
    out = {"input": "hs38DH chr21, decompressed FASTA", "fasta_mb": round(mb, 1), "runs": RUNS, "rows": []}
    ref, t_py = python_ids(fa)
    out["reference"] = ref
    out["rows"].append({"implementation": "Python (reference)", "seconds": round(t_py, 2), "same_ids": True})

    gobin = shutil.which("go") or (os.path.exists("/usr/local/go/bin/go") and "/usr/local/go/bin/go")
    if gobin:
        exe = os.path.join(work, "gsq-id")
        r = subprocess.run([gobin, "build", "-o", exe, "./cmd/gsq-id"], cwd=os.path.join(ROOT, "ports", "go"),
                           capture_output=True, text=True, env=dict(os.environ, GOFLAGS="-mod=mod", GOTOOLCHAIN="local"))
        if r.returncode == 0:
            txt, t = tool_ids([exe, "-json", "-assembly", fa])
            got = parse_json(txt)
            out["rows"].append({"implementation": "Go", "seconds": round(t, 2), "same_ids": ids_match(ref, got)})
        else:
            out["rows"].append({"implementation": "Go", "skipped": "build failed: " + r.stderr[-300:]})
    else:
        out["rows"].append({"implementation": "Go", "skipped": "no Go toolchain"})

    if shutil.which("make") and (shutil.which("g++") or shutil.which("c++")):
        r = subprocess.run(["make", "-s", "gsq_id"], cwd=os.path.join(ROOT, "ports", "cpp"), capture_output=True, text=True)
        exe = os.path.join(ROOT, "ports", "cpp", "gsq_id")
        if r.returncode == 0 and os.path.exists(exe):
            txt, t = tool_ids([exe, "--json", fa])
            got = parse_json(txt)
            out["rows"].append({"implementation": "C++17", "seconds": round(t, 2), "same_ids": ids_match(ref, got)})
        else:
            out["rows"].append({"implementation": "C++17", "skipped": "build failed: " + r.stderr[-300:]})
    else:
        out["rows"].append({"implementation": "C++17", "skipped": "no C++ toolchain"})

    res, t, why = js_ids(fa)
    if why:
        out["rows"].append({"implementation": "JavaScript (Chromium)", "skipped": why})
    else:
        out["rows"].append({"implementation": "JavaScript (Chromium)", "seconds": round(t, 2),
                            "same_ids": ids_match(ref, res)})
    for row in out["rows"]:
        if "seconds" in row:
            row["mb_per_s"] = round(mb / row["seconds"], 1)
    shutil.rmtree(work, ignore_errors=True)
    print(json.dumps(out["rows"], indent=1))
    save("b8_ports", out)


def ids_match(ref, got):
    """True when every reference id (sequences, mask layers, views, assembly) is among the ids the
    implementation printed."""
    want = {v for r in ref for k, v in r.items() if k in ("seq", "mask", "view", "assembly") and v}
    have = set()

    def walk(o):
        if isinstance(o, dict):
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
        elif isinstance(o, str) and o.startswith("0x") and len(o) == 66:
            have.add(o.lower())
    walk(got)
    return want <= have


if __name__ == "__main__":
    main()
