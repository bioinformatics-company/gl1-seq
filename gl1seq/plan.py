"""Reuse or recompute: choosing by predicted cost.

Certified reuse and full recomputation give the same results: for the proven semantics by theorem,
for the declared ones (align/minimap2-sr, call/bcftools-mpileup) as B20, B24 and B25 test record by
record. Choosing between them is therefore a matter of time alone, and a wrong choice costs time,
never correctness. This module predicts both costs from sizes that are known before the expensive
work (the certificate's touched ranges, the number of read pairs, the pairs a classification or a
sample of it sends to re-mapping, the bases the caller would have to rerun) and from per-unit costs
measured on the machine, and picks the cheaper.

Rates are seconds per unit. `DEFAULT_RATES` come from B20's timings (2 cores, minimap2 -t 2,
bcftools via pysam); a recipient replaces them with its own, e.g. from the original analysis' wall
times (`rates_from_run`). B26 runs `gsq reuse-reads --plan auto` on every update of B20, B24 and
B25 with each of its read sets, rates from the original mapping, and finds where the model fails:
it counts pairs, not the time each takes (the pairs an update sends back to the aligner can take
twice the average time to map), and it leaves out fixed costs (starting the aligner and the merge
step), which decide read sets that map in about a second. uniq/1 is evaluated with rates fitted on
the other updates (leave one out).
"""
from __future__ import annotations

import math
from typing import Dict, Optional, Sequence

# seconds per unit, measured in B20 (GRCh38 chr21, 1,965,868 pairs, 2 cores); see bench/b26_plan.py
DEFAULT_RATES: Dict[str, float] = {
    "map_per_pair": 1.14e-4,             # minimap2 -ax sr -t 2, mapping and writing SAM (223 s / 1.97 M pairs)
    "classify_per_pair": 2.7e-5,         # reads_to_remap, no exemption: FASTQ, k-mer lookups, writing ((54.2 - 1.3) s / 1.97 M)
    "identify_per_base": 1.14e-7,        # building the old sequence's tree to check its id (5.3 s / 46.7 Mb)
    "zone_per_symbol": 1.6e-6,           # building the block set: 1.27 s for B20's 791,154 zone symbols (3.3a3 rc1 had
                                         # an unmeasured 1e-7, 16 times too low: dense updates looked cheap)
    "merge_per_pair": 5.4e-6,            # writing the reused records into the merged SAM (10.7 s)
    "call_per_base": 4.5e-6,             # bcftools mpileup | call over the whole sequence (212 s, ~15x)
    "region_call_per_base": 4.5e-6,      # the same, restricted to regions
    "region_call_per_region": 4.0e-3,    # per region: index seeks, a pileup restart
    "count_per_base": 2.6e-7,            # counting a sequence's canonical k-mers (12.3 s / 46.7 Mb)
    "touched_per_symbol": 1.0e-6,        # touched k-mers and count changes (uniq/1, reuse)
    "check_per_record": 5.0e-5,          # one reuse check (footprint images, k-mer lookups)
    "compute_per_record": 2.0e-5,        # recomputing one record's result from counts
    # planner v2 (3.3a4), from B26's measurements: what v1 left out
    "map_fixed_per_base": 7.5e-9,        # starting the aligner and loading its index: about 0.35 s for chr21 (46.7 Mb)
    "remap_difficulty": 1.5,             # re-mapped pairs over the average pair, time per pair (median of B26's large sets)
    "remap_difficulty_hi": 2.5,          # the hardest update B26 measured (2.45): v2 reuses only if it wins even then
    "step_fixed_s": 0.3,                 # starting one gsq step (interpreter, imports, reading the record)
    "merge_cli_per_pair": 2.5e-5,        # reuse-merge through the command line, every pair (B26: 2.1-2.9e-5 on large sets)
}


def _r(rates: Optional[Dict[str, float]], key: str) -> float:
    return float((rates or {}).get(key, DEFAULT_RATES[key]))


def choice(reuse_s: float, full_s: float) -> dict:
    return {"reuse_s": reuse_s, "full_s": full_s, "choice": "reuse" if reuse_s < full_s else "recompute",
            "predicted_saving_s": full_s - min(reuse_s, full_s)}


def plan_alignment(pairs: int, pairs_to_remap: int, rates: Optional[Dict[str, float]] = None,
                   classified: bool = True, reference_bases: int = 0, zone_symbols: int = 0,
                   audited: int = 0) -> dict:
    """Re-map only `pairs_to_remap` (and an audit sample of `audited` reused pairs) and merge, or
    re-map all `pairs`. With `classified` the classification is already done (its cost is spent
    either way); otherwise it is counted on the reuse side, with identifying the old reference and
    building the block set from the zones around seams and changed ranges (`zone_symbols`, known
    from the certificate: a dense update costs that much whatever the number of reads, which
    decides small read sets)."""
    m = _r(rates, "map_per_pair")
    reuse = m * (pairs_to_remap + audited) + _r(rates, "merge_per_pair") * (pairs - pairs_to_remap)
    if not classified:
        reuse += (_r(rates, "classify_per_pair") * pairs + _r(rates, "identify_per_base") * reference_bases
                  + _r(rates, "zone_per_symbol") * zone_symbols)
    return choice(reuse, m * pairs)


def plan_reads_early(pairs: int, zone_syms: int, rates: Optional[Dict[str, float]] = None,
                     max_reuse: float = 1.0, moved_syms: int = 0, reference_bases: int = 0,
                     verify_s: float = 0.0) -> dict:
    """The first decision of `gsq reuse-reads --plan`, from the certificate and the read count alone,
    before the block set is built or any read classified. Reuse costs at least building the block
    set from the zones (`zone_syms`, plan.zone_symbols) and the moved block (`moved_syms`), looking up
    every pair, re-mapping the share of pairs that `max_reuse` leaves out (the stationary fraction
    under the stationary rule, and the share of the reference outside the zones: a read whose
    sequence lies in a zone is blocked), merging every pair, and the fixed costs of v2 (an aligner run
    on each side, `verify_s` again in reuse-merge and reuse-regions). If that is not below re-mapping
    every pair, recompute without classifying."""
    if reference_bases:
        max_reuse = min(max_reuse, max(0.0, 1.0 - zone_syms / reference_bases))
    map_fixed = _r(rates, "map_fixed_per_base") * reference_bases
    lower = (_r(rates, "zone_per_symbol") * (zone_syms + moved_syms) + _r(rates, "classify_per_pair") * pairs
             + _r(rates, "map_per_pair") * max(0.0, 1.0 - max_reuse) * pairs + map_fixed
             + (_r(rates, "merge_cli_per_pair") * pairs + 2 * (verify_s + _r(rates, "step_fixed_s"))
                if reference_bases else 0.0))
    out = choice(lower, _r(rates, "map_per_pair") * pairs + map_fixed)
    out.update({"stage": "certificate", "classification_lower_s": lower, "max_reuse": max_reuse})
    return out


def plan_reads_sample(pairs: int, fraction_remap: float, rates: Optional[Dict[str, float]] = None) -> dict:
    """The second decision, after the block set is built and a sample classified (time spent either
    way, so not counted): classify every pair, re-map the sampled share and merge the others, or
    re-map every pair."""
    reuse = (_r(rates, "classify_per_pair") * pairs + _r(rates, "map_per_pair") * fraction_remap * pairs
             + _r(rates, "merge_per_pair") * (1 - fraction_remap) * pairs)
    out = choice(reuse, _r(rates, "map_per_pair") * pairs)
    out.update({"stage": "sample", "fraction_remap": fraction_remap})
    return out


def plan_reads_v2(pairs: int, fraction_remap: float, rates: Optional[Dict[str, float]] = None, reference_bases: int = 0,
                  verify_s: float = 0.0, classified: bool = True, zone_syms: int = 0, audited: int = 0) -> dict:
    """Planner v2 (3.3a4): reuse against recomputing every pair, with what B26 showed v1 left out:
    the fixed cost of an aligner run (index loading, proportional to the reference), which both
    sides pay and which decides read sets that map in seconds; the re-mapped pairs' difficulty (they
    lie where the reference changed, often in repeats); the merge step's cost through the command
    line for every pair, with its certificate verification (`verify_s`, measured by reuse-reads on
    its own verification and paid again by reuse-merge and reuse-regions) and the start of each gsq
    step. `classified`: the classification is done (its cost is spent either way)."""
    m = fraction_remap * pairs + audited
    map_fixed = _r(rates, "map_fixed_per_base") * reference_bases

    def reuse_at(difficulty):
        t = (map_fixed + _r(rates, "map_per_pair") * difficulty * m
             + _r(rates, "merge_cli_per_pair") * pairs + 2 * (verify_s + _r(rates, "step_fixed_s")))
        if not classified:
            t += (_r(rates, "classify_per_pair") * pairs + _r(rates, "zone_per_symbol") * zone_syms
                  + verify_s + _r(rates, "step_fixed_s"))
        return t
    full = map_fixed + _r(rates, "map_per_pair") * pairs
    # decided at the hardest difficulty seen: a wrong reuse costs the re-mapping it did not avoid
    out = choice(reuse_at(_r(rates, "remap_difficulty_hi")), full)
    out.update({"stage": "sample" if classified else "certificate", "fraction_remap": fraction_remap, "model": "v2",
                "reuse_typical_s": reuse_at(_r(rates, "remap_difficulty")),
                "fixed_s": map_fixed + 2 * (verify_s + _r(rates, "step_fixed_s"))})
    return out


def plan_calls(total_bases: int, computed_bases: int, regions: int, rates: Optional[Dict[str, float]] = None) -> dict:
    """Run the caller on `regions` covering `computed_bases` (guard bands included), or on all
    `total_bases`."""
    reuse = _r(rates, "region_call_per_base") * computed_bases + _r(rates, "region_call_per_region") * regions
    return choice(reuse, _r(rates, "call_per_base") * total_bases)


def plan_uniq(n: int, touched_symbols: int, records: int, refused: Optional[int] = None,
              rates: Optional[Dict[str, float]] = None) -> dict:
    """uniq/1 after a certified change: compute the touched k-mers (`touched_symbols`, from the
    certificate's touched ranges), check `records` and recompute the refused ones (a quarter of
    them if unknown), or recount the whole new sequence (`n`) and recompute every record."""
    ref = records // 4 if refused is None else refused
    reuse = (_r(rates, "touched_per_symbol") * touched_symbols + _r(rates, "check_per_record") * records
             + _r(rates, "compute_per_record") * ref)
    full = _r(rates, "count_per_base") * n + _r(rates, "compute_per_record") * records
    return choice(reuse, full)


def zone_symbols(change, k: int = 21, window: int = 2000) -> int:
    """Symbols of the old sequence whose k-mers the block set takes (touched ranges and seams
    widened by the window, merged), from the certificate alone: what `seed_reuse_set` will read."""
    from .reuse import change_boundaries
    r_ranges, _ = change.touched_ranges(k)
    zones = [(a - window, b + k - 1 + window) for a, b, _ in r_ranges]
    zones += [(x - window - k, x + window) for x in change_boundaries(change)]
    total, cur_a, cur_b = 0, None, None
    for a, b in sorted((max(0, a), min(change.n, b)) for a, b in zones):
        if b <= a:
            continue
        if cur_b is not None and a <= cur_b:
            cur_b = max(cur_b, b)
        else:
            if cur_b is not None:
                total += cur_b - cur_a
            cur_a, cur_b = a, b
    if cur_b is not None:
        total += cur_b - cur_a
    return total


def touched_symbols(change, k: int) -> int:
    """Symbols `Change.touched` reads for k: known from the certificate alone, before reading any."""
    r_ranges, r2 = change.touched_ranges(k)
    return sum(b - a + k - 1 for a, b, _ in r_ranges) + sum(b - a + k - 1 for a, b in r2)


def sample_fraction(blocked: Sequence[bool]) -> dict:
    """The fraction of pairs to re-map estimated from a classified sample, with a 95% interval
    (Wilson), for deciding before classifying every pair."""
    n = len(blocked)
    if not n:
        return {"n": 0, "fraction": None, "low": 0.0, "high": 1.0}
    x = sum(1 for b in blocked if b)
    p, z = x / n, 1.96
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return {"n": n, "fraction": p, "low": max(0.0, mid - half), "high": min(1.0, mid + half)}


def rates_from_run(pairs: int, map_s: float, total_bases: Optional[int] = None,
                   call_s: Optional[float] = None) -> Dict[str, float]:
    """Rates from the original analysis' own wall times (mapping all pairs; calling all bases):
    the reuse side's rates keep their defaults scaled by the same machine factor."""
    out = dict(DEFAULT_RATES)
    f = (map_s / pairs) / DEFAULT_RATES["map_per_pair"]
    for key in ("map_per_pair", "classify_per_pair", "identify_per_base", "zone_per_symbol", "merge_per_pair",
                "map_fixed_per_base", "step_fixed_s", "merge_cli_per_pair"):
        out[key] = DEFAULT_RATES[key] * f
    if total_bases and call_s:
        g = (call_s / total_bases) / DEFAULT_RATES["call_per_base"]
        for key in ("call_per_base", "region_call_per_base", "region_call_per_region"):
            out[key] = DEFAULT_RATES[key] * g
    return out
