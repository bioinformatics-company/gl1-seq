#!/bin/sh
# Conformance tests of the JavaScript port in a headless Chrome or Chromium. No Node.js or Bun is
# involved: a small Python server serves the repository root, the browser runs ports/js/test.html,
# the page posts its report back to the server, and this script prints it.
#
#   ports/js/run_tests.sh            # exit status 0 on ALL PASS
#   ports/js/run_tests.sh --bench    # also print bench.html's real-time timings
#
# Environment: CHROME (a Chrome, Chromium or chrome-headless-shell binary; found on the PATH or in
# the usual places when unset), GSQ_TEST_PORT (first port to try, default 18900), GSQ_PIDFILE
# (where the server's PID is kept; default a temporary file).
set -eu
export PYTHONDONTWRITEBYTECODE=1    # the fixture checks leave no __pycache__ behind
BENCH=""
[ "${1:-}" = "--bench" ] && BENCH=1

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
if [ -z "${CHROME:-}" ]; then
  for c in chrome-headless-shell chromium chromium-browser google-chrome google-chrome-stable \
           /opt/pw-browsers/chromium_headless_shell-*/chrome-headless-shell-linux64/chrome-headless-shell \
           "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" \
           "/Applications/Chromium.app/Contents/MacOS/Chromium"; do
    if command -v "$c" >/dev/null 2>&1; then CHROME=$(command -v "$c"); break; fi
    if [ -x "$c" ]; then CHROME=$c; break; fi
  done
fi
[ -n "${CHROME:-}" ] || { echo "no Chrome or Chromium found; set CHROME=/path/to/chrome"; exit 2; }
PORT=${GSQ_TEST_PORT:-18900}
WORK=$(mktemp -d "${TMPDIR:-/tmp}/gsq-js-test.XXXXXX")
PIDFILE=${GSQ_PIDFILE:-$WORK/server.pid}

stop_server() {
  if [ -s "$PIDFILE" ]; then
    kill "$(cat "$PIDFILE")" 2>/dev/null || true
    rm -f "$PIDFILE"
  fi
}
cleanup() {
  stop_server
  rm -rf "$WORK"
}
trap cleanup EXIT INT TERM

# 1. the stored Python fixtures still match the Python reference (when it is importable)
if (cd "$ROOT" && python3 -c "import gl1seq" >/dev/null 2>&1); then
  python3 "$HERE/fixtures/make_crosscheck.py" --check
  python3 "$HERE/fixtures/make_fuzz.py" --check
  python3 "$HERE/fixtures/make_cert_fuzz.py" --check
  python3 "$HERE/fixtures/make_history_fixture.py" --check
else
  echo "note: gl1seq not importable; skipping the fixture check against Python"
fi

# 2. a server for the repository root, on the first free port from $PORT; it also takes the
#    report that test.html (and bench.html) POST when they finish, whatever the browser
cat > "$WORK/server.py" <<'PYEOF'
import http.server, os, sys
root, port, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, **k):
        super().__init__(*a, directory=root, **k)

    def log_message(self, *a):
        pass

    def do_POST(self):
        name = {"/__report": "report.txt", "/__bench": "bench.txt"}.get(self.path)
        body = self.rfile.read(int(self.headers.get("Content-Length") or 0))
        if name:
            with open(os.path.join(out, name + ".part"), "wb") as f:
                f.write(body)
            os.replace(os.path.join(out, name + ".part"), os.path.join(out, name))
        self.send_response(204)
        self.end_headers()


http.server.ThreadingHTTPServer(("127.0.0.1", port), Handler).serve_forever()
PYEOF
cat > "$WORK/ready.py" <<'PYEOF'
import os, sys, time, urllib.request
port, pid = sys.argv[1], int(sys.argv[2])
for _ in range(50):
    try:
        os.kill(pid, 0)
    except OSError:
        sys.exit(1)                       # the server exited: the port is taken
    try:
        urllib.request.urlopen("http://127.0.0.1:%s/ports/js/test.html" % port, timeout=1).read()
        sys.exit(0)
    except Exception:
        time.sleep(0.1)
sys.exit(1)
PYEOF
up=""
for try in 0 1 2 3 4 5 6 7 8 9; do
  python3 "$WORK/server.py" "$ROOT" "$PORT" "$WORK" >/dev/null 2>&1 &
  echo $! > "$PIDFILE"
  if python3 "$WORK/ready.py" "$PORT" "$(cat "$PIDFILE")"; then
    up=1
    break
  fi
  stop_server
  PORT=$((PORT + 1))
done
[ -n "$up" ] || { echo "could not start a local server"; exit 2; }

# 3. a headless browser opens a page and is stopped once the page has posted its result
#    (with a profile of its own, so a Chrome the user has open is not touched)
run_page() {  # page, result file, seconds to wait
  "$CHROME" --headless --no-sandbox --disable-gpu --user-data-dir="$WORK/profile" \
    "http://127.0.0.1:$PORT/ports/js/$1" >> "$WORK/chrome.log" 2>&1 &
  bpid=$!
  ticks=0
  while [ ! -s "$WORK/$2" ] && [ "$ticks" -lt "$(($3 * 4))" ] && kill -0 "$bpid" 2>/dev/null; do
    sleep 0.25
    ticks=$((ticks + 1))
  done
  kill "$bpid" 2>/dev/null || true
  wait "$bpid" 2>/dev/null || true
}
run_page test.html report.txt 300
if [ -n "$BENCH" ]; then
  run_page bench.html bench.txt 300
fi
stop_server
if [ -n "$BENCH" ]; then
  echo "benchmark (real time):"
  if [ -s "$WORK/bench.txt" ]; then sed -e 's/^/  /' "$WORK/bench.txt"; echo; else echo "  (no output)"; fi
fi

# 4. the summary
if [ ! -s "$WORK/report.txt" ]; then
  echo "the test page sent no report; browser log:"
  tail -n 20 "$WORK/chrome.log"
  echo "FAIL 1"
  exit 1
fi
cat "$WORK/report.txt"
echo
tail -n 1 "$WORK/report.txt" | grep -qx "ALL PASS"
