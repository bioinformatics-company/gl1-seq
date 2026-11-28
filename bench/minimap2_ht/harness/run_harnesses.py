"""Regression harnesses for minimap2's tie report (ht3, ht4).

An independent review of minimap2 2.28's source (3.3a4) found decisions that depend on the order of
candidates of equal score and that the ht2 report did not flag. Each harness here calls the
minimap2 function concerned on a small hand-made input, in two orders of the tied candidates (the
order a hash of reference positions, or the place of loci in the reference, gives them), and shows
that the outcome differs. The report is sound for a case only when its bit is set in BOTH orders:
reuse reads the old mapping's report, and the new mapping may be the other order.

  stale_parent_pe.c   pe.c mm_select_sub_multi reads a parent from a slot that in-place compaction
                      overwrote: whether a secondary survives depends on its tied sibling's place (bit 64)
  stale_parent_hit.c  the same in hit.c mm_select_sub, after alignment (bit 64)
  backtrack_order.c   lchain.c mg_chain_backtrack: above 64 chain ends the in-place radix sort leaves
                      ends of equal score in an order set by other loci; the chain and its anchors
                      change (bit 128; only certificates that reorder pieces can change that order)
  pairing_keys.c      pe.c mm_pair: two candidates of one mate with one sort key keep their hash
                      order, which decides last[] and the loop's break: a proper pair or none (bit 256)
  key_overflow.c      pe.c builds the pairing key as rs << 1 in an int: from 2^30 the key loses its
                      sequence (bit 512; gsq also refuses the tie report on sequences that long)

  removal_parent.c    ht4 (4.1): pe.c mm_select_sub_multi when an update removes a candidate the
                      original run dropped: a later child reads another slot as its parent and its
                      fate changes (bit 16384 in the run that has the candidate)
  removal_ends.c      ht4 (4.1): lchain.c mg_chain_backtrack when an update removes a cluster of
                      anchors: tied chain ends that share an anchor can be reordered and their chains
                      change (bit 32768 in every such case); tied ends on separate paths never change
                      (the control: no change, bit 32768 clear)
  tie_groups.c        ht5 (5.1): lchain.c mg_lchain_dp in both orders of two anchors at one position:
                      inside a pair's overlap the order can change the chain; a group alone (nothing
                      within max_dist_x) never changes anything, which is why ht5 reports only the
                      groups that are not alone
  ht5_report.py       ht5 (5.1): the minimap2 binary on hand-made pairs: the reported tie lies at the
                      overlapping locus, not at a later lone copy; no tie without overlap

key_overflow.c prints the packed keys rather than a report: it shows the key losing its sequence above
2^30, which ht3 flags (bit 512) and gsq refuses; the inversion case (bit 1024) is unreachable with
-x sr and has no program.

Usage: python3 run_harnesses.py SRC [--json OUT]   (SRC: a minimap2 2.28 tree patched to ht3-ht5, or to
       ht2 to see the cases fail, and built with make; OUT: the results as JSON)
Exit status 0 when every case is flagged in both orders."""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def build(src, name, out_dir):
    exe = os.path.join(out_dir, name)
    subprocess.run(["cc", "-O2", "-I", src, "-o", exe, os.path.join(HERE, name + ".c"), os.path.join(src, "libminimap2.a"),
                    "-lz", "-lm", "-lpthread"], check=True, stderr=subprocess.DEVNULL)
    return subprocess.run([exe], check=True, capture_output=True, text=True).stdout


def two_orders(text, bit):
    lines = [x for x in text.splitlines() if "ht=" in x]
    hts = [int(re.search(r"ht=(\d+)", x).group(1)) for x in lines]
    outcomes = [re.sub(r"\s*ht=\d+", "", x.split(":", 1)[1]) for x in lines]
    return {"orders": len(lines), "outcomes_differ": len(set(outcomes)) > 1, "flagged_in_every_order":
            bool(hts) and all(h & bit for h in hts), "ht": hts}


def main():
    src = sys.argv[1]
    out_dir = os.path.join(src, "gsq_harness")
    os.makedirs(out_dir, exist_ok=True)
    res = {}
    for name, bit in (("stale_parent_pe", 64), ("stale_parent_hit", 64), ("pairing_keys", 256)):
        res[name] = two_orders(build(src, name, out_dir), bit)
    text = build(src, "backtrack_order", out_dir)
    cases = re.findall(r"L1 first : (.*) ht=(\d+)\n\s+L2 first : (.*) ht=(\d+)", text)
    res["backtrack_order"] = {"cases": len(cases), "outcomes_differ": all(a != c for a, _, c, _ in cases),
                              "flagged_in_every_order": bool(cases) and all(int(b) & 128 and int(d) & 128
                                                                           for _, b, _, d in cases)}
    ver = subprocess.run([os.path.join(src, "minimap2"), "--version"], capture_output=True, text=True).stdout.strip()
    if ver.endswith("gsq-ht5"):
        # ht5: the order of a tie group matters only when the group is not alone
        text = build(src, "tie_groups", out_dir)
        nr = re.search(r"summary near: tried (\d+), orders differ (\d+)", text)
        al = re.search(r"summary alone: tried (\d+), orders differ (\d+)", text)
        res["tie_groups"] = {"near_cases": int(nr.group(1)), "outcomes_differ": int(nr.group(2)) > 0, "near_orders_differ": int(nr.group(2)),
                             "alone_cases": int(al.group(1)), "alone_orders_differ": int(al.group(2)), "control_ok": int(al.group(2)) == 0}
        q = subprocess.run([sys.executable, "-I", os.path.join(HERE, "ht5_report.py"), os.path.join(src, "minimap2")], capture_output=True, text=True)
        res["ht5_report"] = {"control_ok": q.returncode == 0, "detail": (q.stdout or q.stderr)[-3000:]}
    if ver.endswith("gsq-ht4") or ver.endswith("gsq-ht5"):
        # ht4: removing anchors (an update) reorders tied chain ends only when they share an anchor
        text = build(src, "removal_ends", out_dir)
        sh = re.search(r"summary shared: tried (\d+), z-sort ties (\d+), path bit (\d+), chains changed (\d+), flagged (\d+)", text)
        se = re.search(r"summary separate: tried (\d+), z-sort ties (\d+), path bit (\d+), chains changed (\d+), flagged (\d+)", text)
        sh, se = [int(x) for x in sh.groups()], [int(x) for x in se.groups()]
        text = build(src, "removal_parent", out_dir)
        w = re.search(r"with S1\s*: kept(.*) ht=(\d+)", text)
        wo = re.search(r"without S1: kept(.*) ht=(\d+)", text)
        res["removal_parent"] = {"outcomes_differ": w.group(1).split() != wo.group(1).split(),
                                 "flagged_in_every_order": bool(int(w.group(2)) & 16384), "ht": [int(w.group(2)), int(wo.group(2))]}
        res["removal_ends"] = {"cases": sh[0], "outcomes_differ": sh[3] > 0, "chains_changed": sh[3],
                               "flagged_in_every_order": sh[3] == sh[4],
                               "control_separate_paths": {"cases": se[0], "z_sort_ties": se[1], "chains_changed": se[3], "path_bit": se[2]},
                               "control_ok": se[3] == 0 and se[2] == 0}
    keys = re.findall(r"key=([0-9a-f]+)", build(src, "key_overflow", out_dir))
    res["key_overflow"] = {"key_below_2_30": keys[0], "key_above_2_30": keys[1],
                           "rid_lost_above_2_30": keys[1].startswith("ffffffff")}
    ok = all(v.get("flagged_in_every_order", True) and v.get("outcomes_differ", True) and v.get("control_ok", True) for v in res.values())
    for k, v in res.items():
        print(k, v)
    print("all cases flagged in both orders" if ok else "A CASE IS NOT FLAGGED IN EVERY ORDER")
    if "--json" in sys.argv:
        import json
        with open(sys.argv[sys.argv.index("--json") + 1], "w") as f:
            json.dump({"version": ver, "cases": res, "all_flagged_in_both_orders": ok}, f, indent=1)
            f.write("\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
