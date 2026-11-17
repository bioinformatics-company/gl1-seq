"""B26 again, with planner v2 (3.3a4): the same 22 measured cases, decided by the v2 cost model.

B26 ran `gsq reuse-reads --plan auto` on every update of B20, B24 and B25 with each read set and
measured both outcomes: reuse (classify, re-map, merge) and full re-mapping. Planner v1 counted pairs
and left out fixed costs; reuse lost in 20 of the 22 cases and the planner chose reuse in most of
them. Planner v2 (`gl1seq.plan.plan_reads_v2`) adds the aligner's fixed cost, the re-mapped pairs'
difficulty, and the merge step's cost and fixed costs, and decides reuse only when it wins even if
the re-mapped pairs are as hard as the hardest update seen. Its free parameters (map_fixed_per_base,
remap_difficulty and its maximum over the large read sets, merge_cli_per_pair and a merge fixed cost
standing for certificate verification, regressed on the zone symbols) are fitted leaving each case
out and applied to it, so no case is decided with parameters fitted on itself. Regret: the time of the chosen arm minus the faster arm's.
The shipped defaults (plan.DEFAULT_RATES), set from these same measurements, are applied too (in-sample).
No new run: the inputs are results/b26_plan.json. Run: python3 -I b26_replan.py
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import save  # noqa: E402
from gl1seq import plan as PN  # noqa: E402

import numpy as np  # noqa: E402

REF_BASES = {"B20": 46_709_983, "B24": 46_709_983, "B25": 46_709_983 + 50_818_468}


def ref_bases(case):
    return REF_BASES[case["case"].split()[0]]


def fit(cases):
    """Least squares: remap_s = F * ref + d * map_rate * m; merge_s = a + b * n + c * zone_symbols."""
    A = np.array([[ref_bases(c), c["rates"]["map_per_pair"] * c["reuse"]["pairs_remapped"]] for c in cases])
    y = np.array([c["reuse"]["remap_s"] for c in cases])
    (F, d), *_ = np.linalg.lstsq(A, y, rcond=None)
    B = np.array([[1.0, c["pairs"], c["auto"]["zone_symbols"]] for c in cases])
    z = np.array([c["reuse"]["merge_s"] for c in cases])
    (a, b, cz), *_ = np.linalg.lstsq(B, z, rcond=None)
    ratios = [(c["reuse"]["remap_s"] - F * ref_bases(c)) / (c["rates"]["map_per_pair"] * c["reuse"]["pairs_remapped"])
              for c in cases if c["pairs"] >= 1_000_000]   # large read sets: fixed costs do not hide the per-pair time
    return {"map_fixed_per_base": max(0.0, F), "remap_difficulty": max(0.5, d), "remap_difficulty_hi": max(ratios),
            "merge_cli_per_pair": max(0.0, b), "merge_fixed_s": max(0.0, a), "merge_per_zone_symbol": max(0.0, cz)}


def main():
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "b26_plan.json")) as f:
        r = json.load(f)
    cases = r["alignment"]["cases"]
    rows, tot = [], {"v1": 0.0, "v2": 0.0, "oracle": 0.0, "always_reuse": 0.0, "always_recompute": 0.0,
                     "v2_defaults": 0.0}
    for i, c in enumerate(cases):
        prm = fit(cases[:i] + cases[i + 1:])
        rates = dict(c["rates"])
        rates.update({k: prm[k] for k in ("map_fixed_per_base", "remap_difficulty", "remap_difficulty_hi",
                                           "merge_cli_per_pair")})
        rates["step_fixed_s"] = 0.0                       # inside merge_fixed_s here
        frac = (c["auto"].get("sample") or {}).get("fraction")
        if frac is None:
            frac = c["reuse"]["pairs_remapped"] / c["pairs"]
        verify = (prm["merge_fixed_s"] + prm["merge_per_zone_symbol"] * c["auto"]["zone_symbols"]) / 2
        p = PN.plan_reads_v2(c["pairs"], frac, rates, ref_bases(c), verify_s=verify, classified=True)
        # the shipped defaults (plan.DEFAULT_RATES, set from these same measurements: in-sample)
        pd = PN.plan_reads_v2(c["pairs"], frac, dict(c["rates"]), ref_bases(c), verify_s=verify, classified=True)
        reuse_s, full_s = c["reuse_s"], c["full_s"]
        chosen = reuse_s if p["choice"] == "reuse" else full_s + c["auto"]["decision_s"]
        chosen_d = reuse_s if pd["choice"] == "reuse" else full_s + c["auto"]["decision_s"]
        oracle = min(reuse_s, full_s)
        v1 = c["planned_s"]
        rows.append({"case": c["case"], "pairs": c["pairs"], "v2_choice": p["choice"], "reuse_loses": c["reuse_loses"],
                     "v2_predicted_reuse_s": p["reuse_s"], "v2_predicted_full_s": p["full_s"], "reuse_s": reuse_s,
                     "full_s": full_s, "v2_s": chosen, "v1_s": v1, "oracle_s": oracle,
                     "v2_regret_s": chosen - oracle, "v1_regret_s": v1 - oracle, "fitted": prm,
                     "defaults_choice": pd["choice"], "defaults_s": chosen_d})
        tot["v1"] += v1
        tot["v2"] += chosen
        tot["v2_defaults"] += chosen_d
        tot["oracle"] += oracle
        tot["always_reuse"] += reuse_s
        tot["always_recompute"] += full_s
        print("%-40s v2 %-9s loses=%-5s regret v1 %6.1f v2 %6.1f" % (c["case"][:40], p["choice"], c["reuse_loses"],
                                                                    v1 - oracle, chosen - oracle), flush=True)
    right = sum(1 for x in rows if (x["v2_choice"] == "recompute") == x["reuse_loses"])
    res = {"cases": rows, "totals_s": tot, "v2_right_choices": right, "n": len(rows),
           "v2_defaults_right_choices": sum(1 for x in rows if (x["defaults_choice"] == "recompute") == x["reuse_loses"]),
           "v1_right_choices": sum(1 for c in cases if (c["auto"]["choice"] == "recompute") == c["reuse_loses"]),
           "v1_regret_s": tot["v1"] - tot["oracle"], "v2_regret_s": tot["v2"] - tot["oracle"],
           "v1_max_regret_s": max(x["v1_regret_s"] for x in rows), "v2_max_regret_s": max(x["v2_regret_s"] for x in rows)}
    save("b26_replan", res)
    print(json.dumps({k: v for k, v in res.items() if k != "cases"}, indent=1))


if __name__ == "__main__":
    main()
