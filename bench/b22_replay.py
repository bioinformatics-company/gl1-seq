"""B22x: executable content-defined competitors — prolly-style trees with a replay prover and verifier.

The fourth review: B22 compared the AMST's implemented certificate with *model estimates* for the
closest content-defined structures (prolly-style windows, PROLLY-w), which "do not establish that a
deployed competitor is faster or smaller"; executable competing verifiers were still missing.

This benchmark implements them. A PROLLY-w tree is built over the AMST's own content-defined leaves
(so leaf-level work is equal) with the AMST's node encoding, G_MIN = 4, G_MAX = 64 and end
probability 1/16; a group ends after a child when it has at least G_MIN children and the hash of its
last w children has the end flag (with w <= G_MIN that window never leaves the group, so the rule is
the window rule of B22's PROLLY-w, w = 2 and 4; w = 1 is the AMST rule). For such a rule every group
end is decided by the group's own children, which is what lets the splice engine reuse runs of an
old tree once the result is "in step" with it (gl1seq.splice; THEORY §5). `splice_w` is that engine
with the window rule in place of the AMST's: it builds the canonical PROLLY-w tree of a piece table
from the old tree's seams, reading old objects through a checked reader, and checked against a
full rebuild on every update.

Replay certificate and verifier (for any w, the AMST's own included): the statement (the piece
table, compact form) and every old object the engine read (its witness). The verifier holds only
the old root; it reruns the engine with the witness as its only store — every object is checked
against the hash that named it, starting from the old root — and accepts if the result's root is
the claimed one. Sizes are charged as B17 charges replay (statement + objects with their lengths).
Beside them: the AMST's compact certificate (a different verifier, which checks the output against
the inputs' frontiers instead of replaying) and B22's model estimate for the same rule.

Workloads: B17's (chr21: single substitution, 1-bp insertion and deletion, 1-kb insertion, 5-Mb
slice, 1-Mb move, 1,000 substitutions), GRCh37 -> GRCh38 chr22 (B16's piece table), and a sample of
B22's stratified point edits.

Run: GSQ_DATA=... B16_GRCH37=... python3 -I b22_replay.py [per_cell]
"""
import os
import random
import statistics
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, CHR22, read_one, save  # noqa: E402

from gl1seq import DNA, build, normalize  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import get_profile  # noqa: E402
from gl1seq.hashing import K  # noqa: E402
from gl1seq.segment import G_MAX, G_MIN, group_flag  # noqa: E402
from gl1seq.tree import encode_node  # noqa: E402

import b17_auth as B17  # noqa: E402
import b22_family as B22  # noqa: E402

RULES = [("AMST", 1), ("PROLLY-2", 2), ("PROLLY-4", 4)]


def ends_group(group, w):
    if len(group) == G_MAX:
        return True
    if len(group) < G_MIN:
        return False
    if w == 1:
        return group_flag(group[-1][0])
    return group_flag(K(b"".join(h for h, _ in group[-w:])))


# ----------------------------------------------------------------------------- canonical trees
def build_rule(leaves, w, prof_id):
    """The canonical tree of a leaf list under the window-w rule: (node objects, Tree)."""
    assert 1 <= w <= G_MIN
    objects, items, level = {}, list(leaves), 0
    n = sum(ln for _, ln in items)
    while len(items) > 1:
        level += 1
        nxt, group = [], []
        for it in items:
            group.append(it)
            if ends_group(group, w):
                enc = encode_node(level, group)
                h = K(enc)
                objects[h] = enc
                nxt.append((h, sum(ln for _, ln in group)))
                group = []
        if group:
            enc = encode_node(level, group)
            h = K(enc)
            objects[h] = enc
            nxt.append((h, sum(ln for _, ln in group)))
        items = nxt
    return objects, S.Tree(prof_id, n, items[0][0])


# ----------------------------------------------------------------------------- the engine
def _group_pass_w(rd, segs, level, objects, stats, w):
    """gl1seq.splice._group_pass with the window-w end rule."""
    out, done, group = [], [], []

    def close():
        node = encode_node(level + 1, group)
        h = K(node)
        objects[h] = node
        done.append((h, sum(ln for _, ln in group)))
        group.clear()
        stats["new_nodes"] = stats.get("new_nodes", 0) + 1

    def push(item):
        group.append(item)
        if ends_group(group, w):
            close()

    for idx, sg in enumerate(segs):
        final = idx == len(segs) - 1
        if isinstance(sg, list):
            for item in sg:
                push(item)
            continue
        t, u, v = sg.tree, sg.u, sg.v
        tl = rd.top_level(t)
        if tl == level:
            push((t.top, t.n))
            continue
        it = S._Peek(S.iter_level(rd, t, tl, level, u))
        x, checked = u, -1
        while x < v:
            nxt = it.peek()
            if nxt is None:
                raise S.SpliceError("stored tree shorter than its length")
            h, ln, s, first = nxt
            if not group and first and checked != x:
                checked = x
                wt = S.jump_target(rd, t, tl, level + 1, v, final)
                if wt > x:
                    S._append_items(out, done)
                    done = []
                    out.append(S.Run(t, level + 1, x, wt))
                    x = checked = wt
                    if x < v:
                        it = S._Peek(S.iter_level(rd, t, tl, level, x))
                    continue
            it.next()
            push((h, ln))
            x += ln
    if group:
        close()
    S._append_items(out, done)
    return out


def splice_w(get, pieces, w, record=False):
    """gl1seq.splice.splice for trees canonical under the window-w rule (w = 1: the AMST)."""
    pieces = [pc for pc in pieces if len(pc)]
    prof = get_profile(pieces[0].tree.profile if isinstance(pieces[0], S.Ref) else DNA)
    rd = S.Reader(get, record)
    objects, stats = {}, {}
    n = sum(len(pc) for pc in pieces)
    segs = S._leaf_pass(rd, pieces, prof.family, objects, stats)
    level = 0
    while True:
        top = S._single(rd, segs, level)
        if top is not None:
            break
        segs = _group_pass_w(rd, segs, level, objects, stats, w)
        level += 1
    stats["objects_read"] = rd.objects_read
    return S.SpliceResult(S.Tree(prof.id, n, top), objects, level, stats, rd.read, None)


# ----------------------------------------------------------------------------- one structure
class Structure:
    def __init__(self, codes, amst_tree=None):
        self.codes = codes
        self.amst = amst_tree or build(codes, DNA)
        self.store = dict(self.amst.objects)
        self.T = S.Tree.of(self.amst)
        self.trees = {"AMST": self.T}
        self.stores = {"AMST": self.store}
        leaves = list(self.amst.leaves)
        for name, w in RULES[1:]:
            nodes, t = build_rule(leaves, w, self.T.profile)
            st = dict(self.store)              # the shared leaves (the AMST's nodes are never asked for)
            st.update(nodes)
            self.trees[name], self.stores[name] = t, st
        # the window-1 rule rebuilt from the leaves is the AMST (a check of the builder)
        assert build_rule(leaves, 1, self.T.profile)[1].top == self.T.top

    def old_shapes(self):
        if not hasattr(self, "_shapes"):
            get = self.store.get
            leaves = list(self.amst.leaves)
            sizes = [len(self.store[h]) for h, _ in leaves]
            self._shapes = {name: B22.shape_of_tree(get, self.T.top, self.T.n, lambda h: len(get(h))) if name == "AMST"
                            else B22.shape_of_rule(leaves, sizes, ("window", w)) for name, w in RULES}
        return self._shapes


def remap_pieces(pieces, T):
    return [S.Ref(T, p.start, p.end) if isinstance(p, S.Ref) else p for p in pieces]


def run_update(st, pieces, model=False):
    """Every rule's replay certificate for one update, its verification, and the checks."""
    row = {}
    amst, tree_amst, cert = B17.amst_row(st.store.get, pieces)
    stc = amst["statement_compact"]
    row["AMST compact certificate"] = amst["compact"]
    row["AMST compact verify_s"] = amst["verify_s"]
    new_leaves = None
    for name, w in RULES:
        T, store = st.trees[name], st.stores[name]
        pcs = remap_pieces(pieces, T)
        t0 = time.perf_counter()
        r = splice_w(store.get, pcs, w, record=True)
        t_prove = time.perf_counter() - t0
        wit = r.witness
        t0 = time.perf_counter()
        r2 = splice_w(wit.get, pcs, w)                     # the verifier: the witness is its only store
        t_ver = time.perf_counter() - t0
        if r2.tree.top != r.tree.top:
            raise AssertionError("%s: replay disagrees" % name)
        if name == "AMST":
            if r.tree.top != tree_amst.top:
                raise AssertionError("AMST engine disagrees with gl1seq.splice")
            # the new leaves, for the rebuild checks of the other rules
            get2 = lambda h: r.objects.get(h) or store.get(h)        # noqa: E731
            new_leaves = B22.shape_of_tree(get2, r.tree.top, r.tree.n, lambda h: len(get2(h))).levels[0]
        else:
            if build_rule(new_leaves, w, T.profile)[1].top != r.tree.top:
                raise AssertionError("%s: engine result is not the canonical tree" % name)
        row[name + " replay"] = stc + B17.objects_bytes(list(wit.values()))
        row[name + " replay objects"] = len(wit)
        row[name + " prove_s"] = t_prove
        row[name + " verify_s"] = t_ver
    if model:
        # B22's model estimate for the same rules, on the same update
        old_shapes = st.old_shapes()
        r = S.splice(st.store.get, pieces, DNA)
        g3 = lambda h: r.objects.get(h) or st.store.get(h)          # noqa: E731
        new_amst = B22.shape_of_tree(g3, r.tree.top, r.tree.n, lambda h: len(g3(h)))
        for name, w in RULES:
            new = new_amst if name == "AMST" else B22.shape_of_rule(new_amst.levels[0], new_amst.size[0], ("window", w))
            row[name + " model"] = B22.model_witness(old_shapes[name], new, pieces, w)["bytes"] + stc + 16
    return row


def med(rows, key):
    return statistics.median(r[key] for r in rows)


def main():
    per_cell = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    _, _, seq = read_one(CHR21)
    codes, _ = normalize(seq, DNA)
    t0 = time.perf_counter()
    st = Structure(codes)
    res = {"n": len(codes), "rules": RULES, "build_s": time.perf_counter() - t0}
    print("built %.1fs" % res["build_s"], flush=True)
    rng = random.Random(22)
    rows = []
    for k, (wl, pieces) in enumerate(B17.workloads(codes, rng, st.T)):
        row = run_update(st, pieces, model=True)
        row["workload"] = wl
        rows.append(row)
    res["workloads"] = {}
    keys = [k for k in rows[0] if k != "workload"]
    for wl in dict.fromkeys(r["workload"] for r in rows):
        sub = [r for r in rows if r["workload"] == wl]
        res["workloads"][wl] = {k: med(sub, k) for k in keys}
        res["workloads"][wl]["trials"] = len(sub)
        print(wl, {k: (round(v) if not k.endswith("_s") else round(v, 4)) for k, v in res["workloads"][wl].items()},
              flush=True)
    g37 = os.environ.get("B16_GRCH37")
    if g37:
        import b16_assembly_sv as B16
        c37 = normalize(read_one(g37)[2], DNA)[0]
        c38 = normalize(read_one(CHR22)[2], DNA)[0]
        s37 = Structure(c37)
        t38 = build(c38, DNA)
        pieces, _ = B16.piece_table_between(c37, s37.amst, c38, t38)
        row = run_update(s37, pieces, model=True)
        res["grch37_to_38"] = row
        print("grch37_to_38", {k: (round(v) if not k.endswith("_s") else round(v, 3)) for k, v in row.items()},
              flush=True)
        del s37
    # a sample of B22's stratified point edits
    srng = random.Random(2022)
    pos = B22.strata_positions(codes, st.amst, srng, per_cell)
    tails = {}
    for stratum, ps in pos.items():
        for kind in B22.KINDS:
            sub = []
            for p in ps[:per_cell]:
                e = B22.edit_of(kind, p, codes, srng)
                sub.append(run_update(st, S.edit_pieces(st.T, [e]), model=True))
            tails["%s / %s" % (stratum, kind)] = {k: med(sub, k) for k in sub[0]}
            print(stratum, kind, {k: round(v) for k, v in tails["%s / %s" % (stratum, kind)].items()
                                  if not k.endswith("_s")}, flush=True)
    res["tails"] = {"per_cell": per_cell, "cells": tails}
    save("b22_replay", res)


if __name__ == "__main__":
    main()
