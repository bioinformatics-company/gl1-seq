"""Re-run one gl1-seq arm of a campaign's update with another engine and compare its merged BAM, record
for record, with the full arm's BAM kept aside: a fix's check on the campaign's own real data.

    python3 -I bench/v4/recheck_arm.py --config ~/gsq/v41.json --update rearrange --arm gl1seq.tie-free \
        --full-bam /data/gsq/diag_rearrange/full.bam --out /data/gsq/diag_rearrange/recheck

It reads the arm's logged pipeline (WORK/logs/SAMPLE_UPDATE_ARM_classify+map+merge.cmd: classify,
minimap2, tag, sort, merge, view), replaces the engine with this tree's (or --engine) and the arm's
output paths with --out, runs it, then runs compare-bam against --full-bam and prints the verdict,
the first difference and the re-mapped pairs against the campaign's run. Inputs it reads and never
writes: the reads, the update's plan and prep, the original analysis (BAM, sidecars, footprints, tie
report). The original analysis must still be on disk (a stopped campaign keeps it). Refuses to run
while a campaign runs on this machine (every arm there is timed) unless --force.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hw  # noqa: E402
from progress import lock_holder  # noqa: E402


def rewrite(cmd: str, old_prefix: str, new_prefix: str, engine: str) -> str:
    """The logged pipeline with this engine and the arm's outputs under new_prefix; the sort's
    temporary files keep their folder under another name."""
    m = re.match(r"\s*(\S+/gl1seq) classify ", cmd)
    if not m:
        raise SystemExit("the logged command does not start with gl1seq classify: not a gl1-seq arm's pipeline")
    old_engine = m.group(1)
    if old_prefix not in cmd:
        raise SystemExit("the logged command does not write under %s" % old_prefix)
    out = cmd.replace(old_engine, engine).replace(old_prefix, new_prefix)

    def tmp(mt):
        d, b = os.path.split(mt.group(1))
        return "-T " + os.path.join(d, "recheck." + b)
    out, n = re.subn(r"-T (\S+)", tmp, out)
    if n != 1:
        raise SystemExit("expected one sort -T in the logged command, found %d" % n)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--update", required=True)
    ap.add_argument("--arm", required=True, help="e.g. gl1seq, gl1seq.stationary, gl1seq.tie-free")
    ap.add_argument("--full-bam", help="the full arm's BAM (default: WORK/SAMPLE/UPDATE/full.bam)")
    ap.add_argument("--out", required=True, help="a folder outside the campaign's work folder")
    ap.add_argument("--engine", default=os.path.join(ROOT, "engine", "target", "release", "gl1seq"))
    ap.add_argument("--sample")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--force", action="store_true", help="run even while a campaign runs")
    a = ap.parse_args()
    with open(os.path.expanduser(a.config)) as f:
        C = hw.resolve(json.load(f))  # "auto" settings follow this machine (5.7)
    work = os.path.expanduser(C["work"])
    sample = a.sample or C.get("main_sample", "NA12878")
    threads = a.threads or int(C.get("threads", 20))
    out = os.path.abspath(os.path.expanduser(a.out))
    if os.path.commonpath([out, work]) == work:
        raise SystemExit("--out must be outside the campaign's work folder %s" % work)
    if not os.access(a.engine, os.X_OK):
        raise SystemExit("no engine at %s: build it (cd engine && cargo build --release --offline)" % a.engine)
    h = lock_holder(work)
    if h and not a.force:
        raise SystemExit("a campaign runs in %s (campaign.py PID %s): stop it first, or pass --force" % (work, h[0]))
    upd_dir = os.path.join(work, sample, a.update)
    full_bam = os.path.expanduser(a.full_bam or os.path.join(upd_dir, "full.bam"))
    if not os.path.exists(full_bam):
        raise SystemExit("no full arm BAM at %s (keep one aside before the campaign removes it)" % full_bam)
    cmd_path = os.path.join(work, "logs", "%s_%s_%s_classify+map+merge.cmd" % (sample, a.update, a.arm))
    if not os.path.exists(cmd_path):
        raise SystemExit("no logged pipeline at %s" % cmd_path)
    with open(cmd_path) as f:
        cmd = f.read().strip()
    old_prefix = os.path.join(upd_dir, a.arm)
    new_prefix = os.path.join(out, a.arm)
    new_cmd = rewrite(cmd, old_prefix, new_prefix, a.engine)
    os.makedirs(out, exist_ok=True)
    # one recheck per output folder at a time: a second one would remove the first one's FIFOs
    import fcntl
    lock = open(os.path.join(out, ".recheck.lock"), "a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        raise SystemExit("another recheck runs with --out %s: wait for it, or use another --out" % out)
    cdir, fifo = new_prefix + ".classify", new_prefix + ".fifo"
    for d in (cdir, fifo):
        if os.path.lexists(d):
            if os.path.commonpath([os.path.abspath(d), out]) != out:
                raise SystemExit("refusing to remove %s" % d)
            shutil.rmtree(d)
        os.makedirs(d)
    for x in ("r1.fq", "r2.fq", "ord"):
        os.mkfifo(os.path.join(fifo, x))
    with open(new_prefix + ".pipeline.cmd", "w") as f:
        f.write(new_cmd + "\n")
    log = new_prefix + ".pipeline.log"
    print("[%s] %s %s with %s -> %s (log %s)" % (time.strftime("%H:%M"), a.update, a.arm, a.engine, new_prefix + ".bam", log), flush=True)
    env = dict(os.environ)
    if C.get("pythonpath"):                     # as the campaign's runner gives every step
        env["PYTHONPATH"] = C["pythonpath"] + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    t0 = time.time()
    with open(log, "w") as lf:
        r = subprocess.run(["bash", "-o", "pipefail", "-c", new_cmd], stderr=lf, env=env)
    wall = time.time() - t0
    shutil.rmtree(fifo, ignore_errors=True)
    if r.returncode != 0:
        raise SystemExit("the pipeline failed (exit %d after %.0f s); see %s" % (r.returncode, wall, log))
    print("[%s] pipeline done in %.1f h" % (time.strftime("%H:%M"), wall / 3600), flush=True)
    rep = new_prefix + ".exact_bam.json"
    r = subprocess.run([a.engine, "compare-bam", "--a", full_bam, "--b", new_prefix + ".bam", "--report", rep,
                        "--threads", str(threads)], stdout=subprocess.DEVNULL)
    if r.returncode not in (0, 3):
        raise SystemExit("compare-bam failed (exit %d)" % r.returncode)
    with open(rep) as f:
        b = json.load(f)
    verdict = "EXACT" if b.get("identical_in_order") and b.get("sq_equal") and b.get("rg_equal") else "NOT EXACT"

    def remapped(p):
        try:
            with open(p) as f:
                return json.load(f).get("to_remap")
        except (OSError, ValueError):
            return None
    was, now = remapped(os.path.join(upd_dir, a.arm + ".classify", "classify.json")), remapped(os.path.join(cdir, "classify.json"))
    print("%s %s: %s | records %s / %s | positions differing %s | multisets equal %s" % (
        a.update, a.arm, verdict, b.get("records_a"), b.get("records_b"), b.get("positions_differing"), b.get("multisets_equal")))
    if b.get("first_difference"):
        print("first difference:", json.dumps(b["first_difference"]))
    print("re-mapped pairs: %s in the campaign's run, %s now" % (was, now))
    print("report: %s" % rep)
    return 0 if verdict == "EXACT" else 3


if __name__ == "__main__":
    sys.exit(main())
