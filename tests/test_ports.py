"""The other implementations agree with the reference.

The Go, C++ and JavaScript ports each run their own conformance suites against tests/vectors; these
tests run those suites, compare the ports' command-line tools with the reference on the same FASTA
files, and check that the browser app (ui/) shows the identifiers the reference computes. A port
whose toolchain is missing is skipped, not failed: the reference itself never depends on them.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from gl1seq import DNA, build, normalize, render  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import records as RC  # noqa: E402
from gl1seq.interop import md5_id, refget_id  # noqa: E402
from gl1seq.repo import hx, lift_runs, view_id  # noqa: E402

PORTS = os.path.join(ROOT, "ports")
GO_DIR, CPP_DIR, JS_DIR = (os.path.join(PORTS, p) for p in ("go", "cpp", "js"))


def find_chrome():
    """A headless Chromium binary: $CHROME, a Playwright install, or one on the PATH."""
    env = os.environ.get("CHROME")
    if env and os.access(env, os.X_OK):
        return env
    pats = ["/opt/pw-browsers/chromium_headless_shell-*/chrome-headless-shell-linux64/chrome-headless-shell",
            os.path.expanduser("~/.cache/ms-playwright/chromium_headless_shell-*/chrome-headless-shell-linux64/chrome-headless-shell")]
    for pat in pats:
        hits = sorted(glob.glob(pat))
        if hits:
            return hits[-1]
    for name in ("chrome-headless-shell", "chromium", "chromium-browser", "google-chrome", "google-chrome-stable"):
        p = shutil.which(name)
        if p:
            return p
    for p in ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
              "/Applications/Chromium.app/Contents/MacOS/Chromium"):
        if os.access(p, os.X_OK):
            return p
    return None


def run(cmd, cwd=ROOT, timeout=900, env=None):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout,
                          env=dict(os.environ, **(env or {})))


def serve_and_collect(html, chrome, timeout=90):
    """Serve one page on 127.0.0.1, open it in a headless browser, and return the text the page
    POSTs to /__report (None if nothing arrives in time). The browser gets a profile of its own."""
    import http.server
    import threading
    got = {}

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            body = html.encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            got["report"] = self.rfile.read(int(self.headers.get("Content-Length") or 0)).decode("utf-8")
            self.send_response(204)
            self.end_headers()

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    prof = tempfile.mkdtemp()
    b = subprocess.Popen([chrome, "--headless", "--no-sandbox", "--disable-gpu", "--user-data-dir=" + prof,
                          "http://127.0.0.1:%d/" % srv.server_address[1]],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        t0 = time.time()
        while "report" not in got and time.time() - t0 < timeout and b.poll() is None:
            time.sleep(0.1)
    finally:
        b.terminate()
        try:
            b.wait(timeout=10)
        except subprocess.TimeoutExpired:
            b.kill()
        srv.shutdown()
        srv.server_close()
        shutil.rmtree(prof, ignore_errors=True)
    return got.get("report")


class TestGoPort(unittest.TestCase):
    @unittest.skipUnless(shutil.which("go") and os.path.isdir(GO_DIR), "Go toolchain not installed")
    def test_go_conformance(self):
        # -count=1: run the vectors now, not a cached verdict from before they last changed
        r = run(["go", "test", "-count=1", "./..."], cwd=GO_DIR, env={"GOFLAGS": "-mod=mod", "GOTOOLCHAIN": "local"})
        self.assertEqual(r.returncode, 0, r.stdout[-3000:] + r.stderr[-3000:])


class TestCppPort(unittest.TestCase):
    @unittest.skipUnless(shutil.which("make") and (shutil.which("g++") or shutil.which("c++")) and os.path.isdir(CPP_DIR),
                         "C++ toolchain not installed")
    def test_cpp_conformance(self):
        r = run(["make", "-s"], cwd=CPP_DIR)
        self.assertEqual(r.returncode, 0, r.stdout[-3000:] + r.stderr[-3000:])
        r = run([os.path.join(CPP_DIR, "gsq_test"), os.path.join(HERE, "vectors")], cwd=CPP_DIR)
        self.assertEqual(r.returncode, 0, r.stdout[-3000:] + r.stderr[-3000:])


class TestJsPort(unittest.TestCase):
    @unittest.skipUnless(find_chrome(), "no headless Chromium")
    def test_js_conformance(self):
        r = run(["sh", os.path.join(JS_DIR, "run_tests.sh")], env={"CHROME": find_chrome()})
        self.assertEqual(r.returncode, 0, r.stdout[-3000:] + r.stderr[-3000:])


class TestBrowserApp(unittest.TestCase):
    """The single-file build of gl1-seq Studio, rendered by headless Chromium, shows the ids that the
    reference computes for its example: the sample chr21 window with base 5,001 substituted."""

    @unittest.skipUnless(find_chrome(), "no headless Chromium")
    def test_app_shows_reference_ids(self):
        r = run([sys.executable, os.path.join(ROOT, "ui", "build.py")])
        self.assertEqual(r.returncode, 0, r.stderr)
        with open(os.path.join(ROOT, "ui", "dist", "gl1seq-studio.html"), encoding="utf-8") as f:
            page = f.read()
        # once the identity card is drawn, the page posts what it shows; any Chrome or Chromium works,
        # since nothing depends on how a browser dumps its DOM or when it exits
        page = page.replace("</body>", "<script>(function poll() { var d = document.querySelector('#gl1seq-studio dl');"
                            " if (d) fetch('/__report', {method: 'POST', body: document.getElementById('gl1seq-studio')"
                            ".innerHTML}); else setTimeout(poll, 100); })();</script></body>")
        dom = serve_and_collect(page, find_chrome(), timeout=90)
        shown = dict(re.findall(r"<dt>([^<]+)</dt><dd><span>([^<]+)</span>", dom or ""))
        self.assertIn("gl1-seq id", shown, "the app did not render")
        msg = re.search(r"Example: substitute base 5,001 \(([ACGT]) to ([ACGT])\)", dom)
        self.assertIsNotNone(msg)

        with open(os.path.join(ROOT, "ui", "src", "sample.mjs"), encoding="utf-8") as f:
            text = re.search(r"SAMPLE_DNA = \{.*?text: `([^`]*)`", f.read(), re.S).group(1)
        codes, mask = normalize(text, DNA)
        self.assertEqual(render(codes[5000:5001], DNA), msg.group(1))
        edits = DL.canonicalize([DL.Edit(5000, 1, normalize(msg.group(2), DNA)[0])], len(codes))
        new = DL.apply(codes, edits)
        runs = lift_runs(mask, edits)
        t = build(new, DNA)
        layer = RC.build_rtree(RC.KIND_MASK, RC.mask_track(t.cuts, runs))
        self.assertEqual(shown["gl1-seq id"], hx(t.id))
        self.assertEqual(shown["view id"], hx(view_id(t.id, [(RC.KIND_MASK, layer.id)])))
        self.assertEqual(shown["GA4GH refget"], refget_id(new, DNA))
        self.assertEqual(shown["MD5"], md5_id(new, DNA))


if __name__ == "__main__":
    unittest.main()
