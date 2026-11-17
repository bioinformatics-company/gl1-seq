#!/usr/bin/env python3
"""B5. Throughput and latency of the reference implementation (Python + numpy, one core) on real
chromosomes, through the same repository API the CLI and the MCP server use: import, random and
soft-masked reads, proofs, incremental edits of an assembly member, commits, diffs, merges,
liftover, export, aliases and repository size on disk. Positions are drawn uniformly over the
whole chromosome, N runs included (edits inside long N runs are the slow tail: see B6)."""
import gzip
import os
import sys
import random
import shutil
import statistics
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # runs under python -I too
from common import CHR21, CHR22, Timer, save
from gl1seq import alphabet as A
from gl1seq import delta as DL
from gl1seq import proof as P
from gl1seq.repo import Repo

R = random.Random(5)


def ms(xs):
    return round(1000 * statistics.median(xs), 2)


def tail(xs):
    return f"mean {1000 * statistics.mean(xs):.1f}, max {1000 * max(xs):.1f}"


def main():
    d = tempfile.mkdtemp()
    out = {}
    try:
        repo = Repo(d)
        with Timer() as ti:
            res = repo.commit_fasta(CHR21, A.DNA, "chr21", t=1)
        with Timer() as ti2:
            repo.add_fasta(CHR22, A.DNA)
        asm = repo.tree_of(res["commit"])
        ent = repo.assembly(asm)[0]
        sid, mask, name = ent["id"], ent["mask"], ent["name"]
        n = ent["n"]
        out["import chr21 (FASTA.gz -> repo, commit) s"] = round(ti.s, 1)
        out["import chr21 Mb/s"] = round(n / 1e6 / ti.s, 2)
        out["import chr22 s"] = round(ti2.s, 1)
        repo.close()

        repo = Repo(d)                                   # cold caches from here on
        with Timer() as tc:
            repo.text(sid, 20_000_000, 20_000_100, mask)
        out["first read after open: 100 bp with soft mask (ms)"] = round(1000 * tc.s, 1)
        reads = []
        for _ in range(200):
            s = R.randrange(0, n - 1000)
            with Timer() as tr:
                repo.text(sid, s, s + 1000, mask)
            reads.append(tr.s)
        out["random 1 kb read with soft mask (ms, median)"] = ms(reads)
        tree = repo.load_tree(sid)
        pv, vv = [], []
        for _ in range(100):
            s = R.randrange(0, n - 1000)
            with Timer() as tp:
                pr = P.prove(tree, s, s + 1000)
            with Timer() as tv:
                P.verify(pr)
            pv.append(tp.s)
            vv.append(tv.s)
        out["prove 1 kb (ms, median)"] = ms(pv)
        out["verify 1 kb proof (ms, median)"] = ms(vv)

        def snv(p):
            b = repo.codes(sid, p, p + 1)[0]
            return DL.Edit(p, 1, bytes([8 if b != 8 else 1]))

        se, ie, ce = [], [], []
        cur, parent = asm, res["commit"]
        n_code = A.normalize("N", A.DNA)[0][0]
        in_n = 0
        for i in range(60):
            e = snv(R.randrange(0, n - 1000)) if i % 2 == 0 else \
                DL.Edit(R.randrange(0, n - 1000), R.randint(0, 20), bytes(R.choice((1, 2, 4, 8)) for _ in range(R.randint(0, 20))))
            in_n += repo.codes(repo.assembly(cur)[0]["id"], e.pos, e.pos + 1) == bytes([n_code])
            with Timer() as te:
                cur = repo.edit_assembly(cur, name, [e])
            (se if i % 2 == 0 else ie).append(te.s)
            with Timer() as tm:
                parent = repo.commit(cur, "edit %d" % i, [parent], meta={"agent": "bench"}, t=10 + i)
            ce.append(tm.s)
        out["edit one SNV in chr21 inside an assembly, soft mask carried (ms, median)"] = ms(se)
        out["edit one SNV, same (ms): mean and max over 30"] = tail(se)
        out["edit one indel <= 20 bp, same (ms, median)"] = ms(ie)
        out["edit one indel, same (ms): mean and max over 30"] = tail(ie)
        out["edits (of 60) at a position inside an N run"] = int(in_n)
        out["commit (ms, median)"] = ms(ce)
        pos = sorted(R.sample(range(0, n - 1000), 1000))
        many = DL.canonicalize([snv(p) for p in pos], n)    # the edits are made before timing
        with Timer() as tb:
            repo.edit_assembly(asm, name, many)
        out["edit 1000 SNVs in one call (s)"] = round(tb.s, 2)
        new = repo.assembly(cur)[0]["id"]
        with Timer() as td:
            dd = repo.diff(sid, new)
        out["diff chr21 before/after 60 edits (ms)"] = round(1000 * td.s, 1)
        out["diff edits found"] = len(dd)
        with Timer() as tda:
            repo.diff_trees(asm, cur)
        out["diff two assemblies, per-sequence report (ms)"] = round(1000 * tda.s, 1)
        with Timer() as tl:
            repo.liftover(sid, new, [(s, s + 2000) for s in range(15_000_000, 40_000_000, 1_000_000)])
        out["liftover 25 intervals (ms)"] = round(1000 * tl.s, 1)
        a = repo.edit(sid, [snv(31_000_000)])
        b = repo.edit(sid, [snv(36_000_000)])
        with Timer() as tg:
            m = repo.merge(sid, a, b)
        out["three-way merge, one edit per side (ms)"] = round(1000 * tg.s, 1)
        out["merge conflicts"] = len(m["conflicts"])
        with Timer() as tx:
            fa = repo.export_fasta(asm)
        out["export chr21 FASTA (s)"] = round(tx.s, 1)
        with Timer() as ta:
            al = repo.aliases(sid)
        out["refget + md5 alias (s)"] = round(ta.s, 1)
        with gzip.open(CHR21, "rt") as f:
            orig = "".join(l.strip() for l in f if not l.startswith(">"))
        out["export round trip equals input"] = fa.split("\n", 1)[1].replace("\n", "") == orig
        repo.close()
        db = os.path.getsize(os.path.join(d, "gsq.db"))
        out["repository bytes on disk (chr21 + chr22 + 1,060 edits, 60 commits)"] = db
        out["input FASTA bytes (chr21 gz + chr22)"] = os.path.getsize(CHR21) + os.path.getsize(CHR22)
        out["refget chr21"] = al["refget"]
    finally:
        shutil.rmtree(d)
    save("b5_speed", out)


if __name__ == "__main__":
    main()
