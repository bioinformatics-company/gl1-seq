#!/usr/bin/env python3
"""Point a campaign's configuration at this gl1-seq tree and its engine (5.0.1, GO.md B7, C).

`campaign.py init` takes two settings from the tree it runs from: `root` and `tools.gl1seq`. A
campaign resumed with a newer release (unpacked beside the old one) needs both to name the new
tree, or it would run the new campaign code with the old engine. This sets them, after checking
that the new engine is built, and keeps the old file beside the new one (CONFIG.before-VERSION).
5.1: it also sets `tools.minimap2_ht5` when HOME/tools/tools.json has the gsq-ht5 build (setup.sh
builds it), and with --rerun-gl1seq sets `rerun_gl1seq_before_engine` to this engine's version, so
that the campaign runs every gl1-seq arm of an older engine again (full and competitor arms kept;
the earlier results stay in each record under "superseded"). 5.3: --zone-rule RULE sets the gl1-seq
arms' zone rule (`local`: align/minimap2-sr/7; `local8`: /8, engine/DESIGN.md §2.10) and
--replay-max-anchors N /8's cap (0: none). 5.7: --stream-calls has the gl1-seq arms call the tiles of
finished sequences while their merge writes the later ones (`stream_calls`; the same BAM and calls,
engine/DESIGN.md §4.6), and --auto-hw lets the threads, the sort budgets and E4's thread counts
follow the machine the campaign runs on ("auto", bench/v4/hw.py). Nothing else changes.

    python3 -I bench/v4/repoint.py ~/gsq/v50.json [--rerun-gl1seq] [--stream-calls] [--auto-hw] [--zone-rule local8] [--replay-max-anchors N]
"""
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hw  # noqa: E402


def main() -> int:
    argv = sys.argv[1:]
    zone = None
    if "--zone-rule" in argv:
        i = argv.index("--zone-rule")
        if i + 1 >= len(argv) or argv[i + 1] not in ("local", "local8", "local7", "local6", "local5", "vanish", "block"):
            raise SystemExit("--zone-rule takes one of: local, local8, local7, local6, local5, vanish, block")
        zone = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    cap = None
    if "--replay-max-anchors" in argv:
        i = argv.index("--replay-max-anchors")
        if i + 1 >= len(argv) or not argv[i + 1].isdigit():
            raise SystemExit("--replay-max-anchors takes a number (0: no cap)")
        cap = int(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    stream = "--stream-calls" in argv
    auto = "--auto-hw" in argv
    args = [x for x in argv if x not in ("--rerun-gl1seq", "--stream-calls", "--auto-hw")]
    rerun = "--rerun-gl1seq" in argv
    if len(args) != 1:
        print(__doc__.strip().splitlines()[-1].strip())
        return 2
    p = os.path.abspath(os.path.expanduser(args[0]))
    with open(p) as f:
        C = json.load(f)
    eng = os.path.join(ROOT, "engine", "target", "release", "gl1seq")
    if not os.access(eng, os.X_OK):
        raise SystemExit("%s is not built yet (GO.md B7: cargo build --release in %s)" % (eng, os.path.join(ROOT, "engine")))
    ver = subprocess.run([eng, "version"], capture_output=True, text=True, timeout=60).stdout.strip() or "?"
    old_root, old_eng = C.get("root"), (C.get("tools") or {}).get("gl1seq")
    ht5 = ""
    tj = os.path.join(os.path.expanduser(C.get("home", "~/gsq")), "tools", "tools.json")
    try:
        with open(tj) as f:
            ht5 = (json.load(f).get("programs") or {}).get("minimap2_ht5", "")
    except (OSError, ValueError):
        pass
    want_rerun = ver.split()[-1] if rerun and ver != "?" else C.get("rerun_gl1seq_before_engine")
    if old_root == ROOT and old_eng == eng and (C.get("tools") or {}).get("minimap2_ht5", "") == (ht5 or (C.get("tools") or {}).get("minimap2_ht5", "")) \
            and C.get("rerun_gl1seq_before_engine") == want_rerun and (zone is None or C.get("zone_rule", "local") == zone) \
            and (cap is None or int(C.get("replay_max_anchors") or 0) == cap) and (not stream or C.get("stream_calls")) \
            and (not auto or all(C.get(k) == "auto" for k in hw.AUTO_KEYS)):
        print("%s already uses %s (%s)" % (p, ROOT, ver))
        return 0
    old_ver = "?"
    if old_eng and os.access(old_eng, os.X_OK):
        old_ver = subprocess.run([old_eng, "version"], capture_output=True, text=True, timeout=60).stdout.strip() or "?"
    keep = "%s.before-%s" % (p, ver.replace("gl1seq", "").strip().replace(" ", "-") or "new")
    shutil.copy2(p, keep)
    C["root"] = ROOT
    C.setdefault("tools", {})["gl1seq"] = eng
    if ht5:
        C["tools"]["minimap2_ht5"] = ht5
    if want_rerun:
        C["rerun_gl1seq_before_engine"] = want_rerun
    old_zone = C.get("zone_rule", "local")
    if zone:
        C["zone_rule"] = zone
    if cap is not None:
        C["replay_max_anchors"] = cap
    if stream:
        C["stream_calls"] = True
    before = {k: C.get(k) for k in hw.AUTO_KEYS}
    if auto:
        for k in hw.AUTO_KEYS:
            C[k] = "auto"
    with open(p + ".tmp", "w") as f:
        json.dump(C, f, indent=1)
    os.replace(p + ".tmp", p)
    print("root:   %s\n     -> %s\nengine: %s (%s)\n     -> %s (%s)\nthe old file: %s" % (old_root, ROOT, old_eng, old_ver, eng, ver, keep))
    print("minimap2_ht5: %s" % (C["tools"].get("minimap2_ht5") or "(not set: bench/v4/setup.sh builds it)"))
    if want_rerun:
        print("rerun_gl1seq_before_engine: %s (gl1-seq arms of older engines run again; full and competitor arms kept)" % want_rerun)
    print("zone_rule: %s%s" % (C.get("zone_rule", "local"), "" if C.get("zone_rule", "local") == old_zone else " (was %s)" % old_zone))
    if C.get("replay_max_anchors"):
        print("replay_max_anchors: %d (/8 replays only pairs with at most this many anchors)" % int(C["replay_max_anchors"]))
    print("stream_calls: %s" % ("on (calls of finished sequences during the merge)" if C.get("stream_calls") else "off"))
    v = hw.auto_values()
    for k in hw.AUTO_KEYS:
        now = C.get(k)
        print("%s: %s%s" % (k, now, " (on this machine %s)" % (v[k],) if now == "auto" else "")
              + ("" if before[k] == now else " (was %s)" % (before[k],)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
