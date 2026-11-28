"""B11: edit locality under the random-anchor model, computed exactly, and checked against data.

THEORY §6 (Theorem 7) reduces the number of leaves an edit re-cuts to the absorption time of a
Markov chain on the offset between the old and the new segmentation. This script

1. computes the expected number of re-cut leaves exactly (no simulation) for the leaf rule of each
   family and for the grouping rule of internal levels, and the geometric decay rate of the tail;
2. checks it against a direct Monte Carlo simulation of the same model (two greedy cut chains
   driven by Bernoulli anchor indicators), which shares no code with the exact computation;
3. measures the real thing: the splice engine (gl1seq.splice) on uniformly random DNA, where the
   model's assumptions hold up to repeated 16-mers. Real chromosomes, where repeats break the
   model, are measured in B6 and B10.

Run: python3 -I b11_locality.py  (no input data; a few minutes on one core)
"""
import os
import random
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import save  # noqa: E402  (also puts the repository on the path)

from gl1seq import DNA, build  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.segment import G_MAX, G_MIN, SEG  # noqa: E402


class Rule:
    """A greedy cut rule: a segment ends after the first item at relative index >= lmin - 1 whose
    indicator is set (probability theta, a function of the last k items), or after lmax items.

    The coupled process of two segmentations that read the same indicators is summarized, between
    cuts, by the *offset* D (older chain's age minus younger's). After a solo cut the chain that cut
    has age 0, so the states right after solo cuts form a Markov chain on D in 1..lmax-1 with an
    absorbing state (both chains cut at the same item, after which they coincide forever)."""

    def __init__(self, name, k, lmin, lmax, theta):
        self.name, self.k, self.lmin, self.lmax, self.theta = name, k, lmin, lmax, theta
        self.q = 1.0 - theta
        a = np.arange(lmax)
        surv = np.where(a < lmin, 1.0, self.q ** np.maximum(a - lmin + 1, 0))   # P(length > a)
        self.mean_len = float(surv.sum())
        self.age = surv / self.mean_len          # age at a uniformly chosen position
        self.cap = float(self.q ** (lmax - lmin))
        self._solve()

    # -- transitions, vectorized over arrays of (older age t0, offset D)
    def _kernel(self, t0, D):
        lmin, lmax, q = self.lmin, self.lmax, self.q
        a2 = np.maximum(t0, lmin - 1)
        b2 = np.minimum(D + lmin - 2, lmax - 2)
        n2 = np.maximum(0, b2 - a2 + 1)
        lo, hi = a2 - D + 1, b2 - D + 1
        a3 = np.maximum(t0, D + lmin - 1)
        n3 = np.where(a3 <= lmax - 1, lmax - a3, 0)
        p_forced = q ** n2 * q ** n3
        p_sync = np.where(a3 <= lmax - 1, q ** n2 * (1 - q ** n3), 0.0)
        return lo, hi, n2, p_sync, p_forced

    def _geo(self, Wf, lo, hi, n2):
        """sum over D' in [lo, hi] of theta q^(D' - lo) f(D'), from Wf = cumsum(q^D' f(D'))."""
        lo_c = np.clip(lo, 1, self.lmax - 1)
        hi_c = np.clip(hi, 1, self.lmax - 1)
        val = self.theta * self.q ** (-lo_c.astype(float)) * (Wf[hi_c] - Wf[lo_c - 1])
        return np.where(n2 > 0, val, 0.0)

    def _cum(self, f):
        L = self.lmax
        w = np.zeros(L + 1)
        Dp = np.arange(1, L)
        w[1:L] = self.q ** Dp.astype(float) * f[1:L]
        return np.cumsum(w)

    def _apply(self, f):
        """(K f)(D) = E[f(D') ; a solo cut happens] from the standard state (older age D, younger 0)."""
        L = self.lmax
        D = np.arange(1, L)
        lo, hi, n2, p_sync, p_forced = self._kernel(D, D)
        out = np.zeros(L)
        out[1:] = self._geo(self._cum(f), lo, hi, n2) + p_forced * f[L - D]
        return out

    def _solve(self, iters=400):
        L = self.lmax
        one = np.zeros(L)
        one[1:] = 1.0
        self.p_cont = self._apply(one)                        # P(at least one more solo cut | D)
        ec = np.zeros(L)
        ef = np.zeros(L)
        for _ in range(iters):                                # E[ceil(S/2)], E[floor(S/2)]
            ec2 = self.p_cont + self._apply(ef)
            ef2 = self._apply(ec)
            done = np.max(np.abs(ec2 - ec)) + np.max(np.abs(ef2 - ef)) < 1e-14
            ec, ef = ec2, ef2
            if done:
                break
        self.ec, self.ef = ec, ef
        self.Wone, self.Wec, self.Wef = self._cum(one), self._cum(ec), self._cum(ef)
        g = one.copy()
        self.tail = [float(np.max(g[1:]))]
        for _ in range(10):
            g = self._apply(g)
            self.tail.append(float(np.max(g[1:])))
        self.rho = float(np.max(self.p_cont[1:]))

    def from_state(self, a_hi, a_lo):
        """Expected solo cuts (by the older chain, by the younger) until the chains coincide, from
        ages a_hi > a_lo at the same item; arrays welcome."""
        a_hi = np.asarray(a_hi)
        a_lo = np.asarray(a_lo)
        D = a_hi - a_lo
        lo, hi, n2, p_sync, p_forced = self._kernel(a_hi, D)
        Df = np.clip(self.lmax - D, 0, self.lmax - 1)
        by_older = self._geo(self.Wone, lo, hi, n2) + self._geo(self.Wef, lo, hi, n2) + p_forced * (1 + self.ef[Df])
        by_younger = self._geo(self.Wec, lo, hi, n2) + p_forced * self.ec[Df]
        return by_older, by_younger

    def p_solo_first(self, a_hi, a_lo):
        lo, hi, n2, p_sync, p_forced = self._kernel(np.asarray(a_hi), np.asarray(a_hi) - np.asarray(a_lo))
        return 1.0 - p_sync

    # -- an edit
    def edit(self, m, d):
        """E[new leaves] for replacing d items by m at a uniformly random position, exactly: sum over
        the age A at the edit and over the first cut of each chain inside the stretch where its
        indicators are fresh (the k - 1 items after the edit see edited items), then the chain."""
        k, lmin, lmax, th, q = self.k, self.lmin, self.lmax, self.theta, self.q
        A = np.arange(lmax)
        wA = self.age
        r_o, r_n = d + k - 1, m + k - 1

        def phase(r):
            """P(first cut at j | A) for j < r, and P(no cut | A)."""
            cut = np.zeros((r, lmax))
            alive = np.ones(lmax)
            for j in range(r):
                age = A + j
                forced = age == lmax - 1
                elig = (age >= lmin - 1) & ~forced
                cut[j] = np.where(forced, alive, np.where(elig, alive * th, 0.0))
                alive = np.where(forced, 0.0, np.where(elig, alive * q, alive))
                alive = np.where(age > lmax - 1, 0.0, alive)
            return cut, alive

        co, no = phase(r_o)
        cn, nn = phase(r_n)
        EN = 0.0
        P1 = 0.0
        # (1) neither chain cuts where its indicators are fresh
        w = wA * no * nn
        a_o, a_n = A + r_o, A + r_n
        if m == d:
            EN += w.sum()
            P1 += w.sum()
        elif a_n[0] > a_o[0]:
            bo, by = self.from_state(a_n, a_o)
            EN += (w * (bo + 1)).sum()
        else:
            bo, by = self.from_state(a_o, a_n)
            EN += (w * (by + 1)).sum()
        # (2) only the old chain cuts (at jo): the new chain is the older one afterwards
        for jo in range(r_o):
            w = wA * co[jo] * nn
            if not w.any():
                continue
            lo_age = r_o - jo - 1
            hi_age = A + r_n
            ok = hi_age > lo_age
            bo, by = self.from_state(np.where(ok, hi_age, lo_age + 1), np.full(lmax, lo_age))
            EN += (w * (bo + 1)).sum()
        # (3) only the new chain cuts (at jn): the old chain is the older one afterwards
        for jn in range(r_n):
            w = wA * no * cn[jn]
            if not w.any():
                continue
            lo_age = r_n - jn - 1
            hi_age = A + r_o
            ok = hi_age > lo_age
            bo, by = self.from_state(np.where(ok, hi_age, lo_age + 1), np.full(lmax, lo_age))
            EN += (w * (1 + by + 1)).sum()
        # (4) both cut: ages no longer depend on A
        for jo in range(r_o):
            for jn in range(r_n):
                w = (wA * co[jo] * cn[jn]).sum()
                if w == 0:
                    continue
                ao, an = r_o - jo - 1, r_n - jn - 1
                if ao == an:
                    # both cut at corresponding places: one new leaf, or two when the cut falls
                    # strictly inside the inserted material (the next leaf starts on edited items)
                    EN += w * (2 if jn < m - 1 else 1)
                elif an > ao:
                    bo, by = self.from_state(an, ao)
                    EN += w * (1 + float(bo) + 1)
                else:
                    bo, by = self.from_state(ao, an)
                    EN += w * (1 + float(by) + 1)
        return float(EN), float(P1)


# ----------------------------------------------------------------------------- Monte Carlo of the model
def greedy_cuts(ind, lmin, lmax):
    out, s, L = [], 0, len(ind)
    pos = np.flatnonzero(ind)
    while s < L:
        lo = s + lmin - 1
        cap = min(s + lmax, L)
        j = np.searchsorted(pos, lo)
        c = int(pos[j]) + 1 if j < len(pos) and pos[j] < cap else cap
        out.append(c)
        s = c
    return out


def mc_model(rule, m, d, trials, rng):
    """Bernoulli indicators for the old sequence, fresh ones where a k-mer sees the edit; both greedy
    segmentations; a new leaf is one that is not an old leaf at the corresponding place."""
    lmin, lmax, th, k = rule.lmin, rule.lmax, rule.theta, rule.k
    span = 10 * lmax
    dist = {}
    for _ in range(trials):
        X = rng.random(2 * span) < th
        p = span + int(rng.integers(0, lmax))
        Xn = np.concatenate([X[:p], rng.random(m + k - 1) < th, X[p + d + k - 1:]])
        delta = m - d
        old, s = set(), 0
        for c in greedy_cuts(X, lmin, lmax):
            old.add((s, c))
            s = c
        new, s = 0, 0
        for c in greedy_cuts(Xn, lmin, lmax):
            if c > p and not (s >= p + m and (s - delta, c - delta) in old):
                if s < 2 * span - 3 * lmax:
                    new += 1
            s = c
        dist[new] = dist.get(new, 0) + 1
    mean = sum(k * v for k, v in dist.items()) / trials
    return mean, dist


# ----------------------------------------------------------------------------- the real engine
def engine_random_dna(n, per_class, seed=7):
    rs = np.random.default_rng(seed)
    codes = np.array([1, 2, 4, 8], dtype=np.uint8)[rs.integers(0, 4, n)].tobytes()
    t = build(codes, DNA)
    T = S.Tree.of(t)
    rng = random.Random(seed)
    out = {"n": n, "leaves": len(t.leaves), "depth": t.depth, "mean_leaf": n / len(t.leaves), "classes": {}}
    for name, m, d in [("snv", 1, 1), ("ins1", 1, 0), ("del1", 0, 1), ("ins20", 20, 0), ("del20", 0, 20)]:
        leaves, nodes, objs, ms = [], [], [], []
        for _ in range(per_class):
            p = rng.randrange(1000, n - 1000)
            if m == 1 and d == 1:
                ins = bytes([rng.choice([c for c in (1, 2, 4, 8) if c != codes[p]])])
            else:
                ins = bytes(rng.choice((1, 2, 4, 8)) for _ in range(m))
            a = time.perf_counter()
            r = S.apply_edits(t.objects.get, T, [(p, d, ins)])
            ms.append(1e3 * (time.perf_counter() - a))
            leaves.append(r.stats["recut_leaves"])
            nodes.append(r.stats.get("new_nodes", 0))
            objs.append(len(r.objects))
        se = float(np.std(leaves) / np.sqrt(len(leaves)))
        out["classes"][name] = {"m": m, "d": d, "edits": per_class, "recut_leaves_mean": float(np.mean(leaves)),
                                "recut_leaves_se": se, "new_nodes_mean": float(np.mean(nodes)),
                                "new_objects_mean": float(np.mean(objs)), "ms_median": float(np.median(ms)),
                                "recut_leaves_dist": {str(v): leaves.count(v) for v in sorted(set(leaves))}}
    return out


def main():
    t0 = time.time()
    res = {"model": {}, "groups": {}, "monte_carlo": {}, "engine": None}
    rules = {fam: Rule(fam, SEG[fam].k, SEG[fam].lmin, SEG[fam].lmax, SEG[fam].tau / 2 ** 64)
             for fam in ("nuc", "aa", "byte")}
    classes = [("snv", 1, 1), ("ins1", 1, 0), ("del1", 0, 1), ("ins5", 5, 0), ("del5", 0, 5),
               ("ins20", 20, 0), ("del20", 0, 20), ("sub20", 20, 20)]
    for fam, rule in rules.items():
        rows = {}
        for name, m, d in classes:
            EN, P1 = rule.edit(m, d)
            rows[name] = {"m": m, "d": d, "E_recut_leaves": EN}
        res["model"][fam] = {"theta": rule.theta, "k": rule.k, "lmin": rule.lmin, "lmax": rule.lmax,
                             "mean_leaf": rule.mean_len, "P_capped": rule.cap,
                             "rho_max_continuation": rule.rho, "tail_max_P_S_ge_j": rule.tail, "edits": rows}
        print(fam, "E[L] %.1f rho %.4f" % (rule.mean_len, rule.rho),
              {k: round(v["E_recut_leaves"], 5) for k, v in rows.items()}, "%.0fs" % (time.time() - t0), flush=True)
    grp = Rule("group", 1, G_MIN, G_MAX, 1 / 16)
    res["groups"] = {"theta": 1 / 16, "g_min": G_MIN, "g_max": G_MAX, "mean_fanout": grp.mean_len,
                     "rho_max_continuation": grp.rho, "tail_max_P_S_ge_j": grp.tail,
                     "E_new_nodes_one_child_replaced": grp.edit(1, 1)[0],
                     "E_new_nodes_one_child_becomes_two": grp.edit(2, 1)[0],
                     "E_new_nodes_two_children_become_one": grp.edit(1, 2)[0]}
    print("groups", res["groups"], flush=True)
    rng = np.random.default_rng(11)
    for fam, name, m, d, trials in [("nuc", "snv", 1, 1, 20000), ("nuc", "ins1", 1, 0, 20000),
                                    ("nuc", "del20", 0, 20, 20000), ("nuc", "ins20", 20, 0, 20000)]:
        mean, dist = mc_model(rules[fam], m, d, trials, rng)
        exact = res["model"][fam]["edits"][name]["E_recut_leaves"]
        se = (sum(v * (k - mean) ** 2 for k, v in dist.items()) / trials) ** 0.5 / trials ** 0.5
        res["monte_carlo"][name] = {"family": fam, "trials": trials, "mean": mean, "se": se, "exact": exact,
                                    "dist": {str(k): v for k, v in sorted(dist.items())}}
        print("MC", name, "%.5f +- %.5f exact %.5f" % (mean, se, exact), flush=True)
    for _ in range(1):
        mean, dist = mc_model(grp, 1, 1, 40000, rng)
        exact = res["groups"]["E_new_nodes_one_child_replaced"]
        se = (sum(v * (k - mean) ** 2 for k, v in dist.items()) / 40000) ** 0.5 / 200
        res["monte_carlo"]["group_replace_one"] = {"trials": 40000, "mean": mean, "se": se, "exact": exact,
                                                   "dist": {str(k): v for k, v in sorted(dist.items())}}
        print("MC groups %.5f +- %.5f exact %.5f" % (mean, se, exact), flush=True)
    res["engine"] = engine_random_dna(int(os.environ.get("B11_N", 32_000_000)), int(os.environ.get("B11_EDITS", 600)))
    for name, c in res["engine"]["classes"].items():
        print("engine", name, "%.4f +- %.4f" % (c["recut_leaves_mean"], c["recut_leaves_se"]),
              "model %.4f" % res["model"]["nuc"]["edits"][name]["E_recut_leaves"],
              "new objects %.2f" % c["new_objects_mean"], flush=True)
    res["seconds"] = time.time() - t0
    save("b11_locality", res)


if __name__ == "__main__":
    main()
