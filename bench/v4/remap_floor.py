"""What a campaign's re-mapped pairs became, per finished gl1-seq arm (gl1-seq 5.3.0): pairs whose
records changed are needed by any exact rule (their records on the new reference differ from the old
mapping's, translated); the others are all that a sharper rule could save. From each arm's merge
report, which compares every re-mapped pair with its old records, and minimap2's time projected to
the changed pairs from the arm's step record. Reads only small reports: safe while a campaign runs.

    python3 -I bench/v4/remap_floor.py --config ~/gsq/v50.json [--updates fixitfelix] [--sample NA12878]
"""
import argparse
import json
import os
import sys

TOP = 6


def minimap2_projection(work, sample, nm, tag, camp_rem, rem, first, pairs, camp_pairs):
    """The campaign's minimap2 wall time for this arm (its step record) and the same per pair at
    this run's share: only the aligner's part of the re-mapping step, a first estimate."""
    if not camp_rem or not camp_pairs or not pairs:
        return None
    try:
        with open(os.path.join(work, "state", "%s_%s_%s_classify+map+merge.json" % (sample, nm, tag))) as f:
            rec = json.load(f)
        mm = [p for p in rec.get("procs", []) if p.get("name") == "minimap2"][0]
        wall = float(mm["end"]) - float(rec["start"])
    except (OSError, ValueError, KeyError, IndexError, TypeError):
        return None
    share_now = rem / pairs
    share_then = camp_rem / camp_pairs
    return ("minimap2 in the campaign's run: %.0f s at %.3f%% of pairs; at %.3f%%, about %.0f s" %
            (wall, 100 * share_then, 100 * share_now, wall * share_now / share_then) +
            (" (from the first %d pairs)" % first if first else ""))


def campaign_merge(work, sample, nm, tag):
    """The campaign's merge report for this arm (re-mapped and changed pairs per reason): the arm's
    own file, else its record in the results."""
    try:
        with open(os.path.join(work, sample, nm, tag + ".merge.json")) as f:
            return json.load(f)
    except (OSError, ValueError):
        pass
    try:
        with open(os.path.join(work, "results", "update_%s_%s.json" % (sample, nm))) as f:
            return ((json.load(f).get("arms") or {}).get(tag) or {}).get("merge") or {}
    except (OSError, ValueError, AttributeError):
        return {}


def floor_lines(camp, mg):
    """What the campaign's re-mapped pairs became: changed pairs are needed by any exact rule (their
    records differ from the old mapping's, translated); unchanged ones are all a sharper rule can
    save. Per reason, from the merge report's audit of every re-mapped pair."""
    br = mg.get("by_reason") or {}
    pairs = camp.get("pairs") or 0
    rows = [(k, v.get("remapped_pairs", 0), v.get("changed_pairs", 0)) for k, v in br.items()
            if not k.startswith("reused") and isinstance(v, dict)]
    if not rows or not pairs:
        return []
    rem = sum(r for _, r, _ in rows)
    chg = sum(c for _, _, c in rows)
    out = ["campaign's run (%s): re-mapped %.3f%%: changed %.3f%% (needed by any exact rule), unchanged %.3f%% (what a sharper rule can save)" % (
        camp.get("semantics") or "?", 100.0 * rem / pairs, 100.0 * chg / pairs, 100.0 * (rem - chg) / pairs)]
    out.append("  by reason (re-mapped / changed): " + ", ".join(
        "%s %.3f%% / %.3f%%" % (k, 100.0 * r / pairs, 100.0 * c / pairs) for k, r, c in sorted(rows, key=lambda x: -x[1])[:TOP]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--updates", help="comma-separated (default: the campaign's E1 updates)")
    ap.add_argument("--sample")
    a = ap.parse_args()
    with open(os.path.expanduser(a.config)) as f:
        C = json.load(f)
    work = os.path.abspath(os.path.expanduser(C["work"]))
    sample = a.sample or C.get("main_sample", "NA12878")
    names = a.updates.split(",") if a.updates else C.get("e1_updates", [])
    found = 0
    for nm in names:
        for rule in (None, "stationary", "tie-free"):
            tag = "gl1seq" + ("." + rule if rule else "")
            try:
                with open(os.path.join(work, sample, nm, tag + ".classify", "classify.json")) as f:
                    camp = json.load(f)
            except (OSError, ValueError):
                continue
            mg = campaign_merge(work, sample, nm, tag)
            fl = floor_lines(camp, mg)
            if not fl:
                print("%s %s: no merge report yet" % (nm, tag))
                continue
            found += 1
            chg = sum(v.get("changed_pairs", 0) for k, v in (mg.get("by_reason") or {}).items()
                      if not k.startswith("reused") and isinstance(v, dict))
            proj = minimap2_projection(work, sample, nm, tag, camp.get("to_remap"), chg, 0, camp.get("pairs"), camp.get("pairs"))
            print("%s %s, %d pairs" % (nm, tag, camp.get("pairs") or 0))
            for line in fl:
                print("  " + line)
            if proj:
                print("  re-mapping only the changed pairs: " + proj.split("; ", 1)[-1])
    if not found:
        print("no finished gl1-seq arm with a merge report under %s" % os.path.join(work, sample))
    return 0


if __name__ == "__main__":
    sys.exit(main())
