"""B23: certified reuse against alignment lift-over with selective re-mapping (LevioSAM2's rules).

The third review asked for AirLift and LevioSAM2 as the central prior-art comparisons. LevioSAM2
(Chen et al., Nat. Methods 2024) lifts alignments through a chain file and re-maps the reads that
fail its commit rules. Neither tool could be run in the benchmark environment: building LevioSAM2
needs htslib and SDSL compiled from source, which the environment's policy refused, and AirLift
needs UCSC's BLAT. This benchmark therefore applies LevioSAM2's steps, implemented here from its
source (version 0.5.0, commit 90cebe1c) and checked against it by an independent reading, to
B20's reads:

  lift (src/chain.cpp, ChainMap::lift_segment and lift_aln; no gap allowed, -G 0, the binary's
      default): a record lifts when its aligned span [pos, pos + rlen] lies in one chain block,
      start inclusive and end inclusive as get_num_clipped tests them; its mate lifts when PNEXT
      lies in a block (lift_segment tests only the mate's start). An unliftable record becomes
      unmapped (update_flag_unmap: FLAG 4, proper-pair and reverse bits cleared, MAPQ 0) and is
      placed at its mate if the mate lifts; TLEN becomes 0 unless both ends lift.
  commit (src/leviosam_utils.cpp, WriteDeferred::commit_aln_dest): a lifted record is deferred if
      it is unmapped, or MAPQ < m, AS < a (both pre-lift values) or NM > h (recomputed after the
      lift against the new reference, which inside an unchanged block gives minimap2's NM), when
      those rules are set: the Illumina preset for BWA-MEM is m = 30, a = 100, h = 5.
  collate (src/collate.cpp): a pair is deferred when either primary record is. Deferred
      supplementary records are dropped. A committed supplementary record of a deferred pair is
      kept when both primaries were deferred, and when one was, only if it sorts after the
      committed primary in coordinate order (collate_core removes the name when it meets that
      primary); otherwise it is dropped.
  re-map: LevioSAM2's workflow refuses minimap2 for paired-end reads (only Bowtie2 and BWA-MEM),
      so its steps are applied here by hand with B20's minimap2 command (-ax sr --secondary=no
      -t 2), the aligner of the full re-mapping it is compared with. One run covers the union of
      the deferred pairs of every setting; each pair is checked equal to its records in full
      re-mapping, as B20 found for its own re-mapped pairs.
  reconcile (src/reconcile.cpp, paired-end, MERGE_PE_SUM, score tag NM): for each deferred pair,
      the lifted or the re-mapped primary pair, preferring a nonzero TLEN of read 1, then fewer
      edits (NM summed, an unmapped read INT_MIN / 2), then the higher summed MAPQ. Ties go to the
      re-mapped pair: reconcile shuffles tied candidates with a generator seeded 0 for every pair,
      whose first draw (libstdc++) puts them on the second input, the realigned alignments. Only
      the chosen primary pair is written.

Paired-end runs of LevioSAM2 always reconcile, so the reconciled result is LevioSAM2's; keeping
every re-mapped pair instead (`remapped`) is reported as a diagnostic. The first setting,
re-mapping only unliftable pairs, has no workflow preset (it is `leviosam2 lift` with a threshold
that defers nothing else).

The chain blocks are the certificate's copied pieces (`gsq verify CERT --chain FILE` writes the
same blocks as a UCSC chain file). Each merged result is compared with full re-mapping (B20's
R2.bam) pair by pair, over all records of the pair, on the core fields (FLAG, RNAME, POS, MAPQ,
CIGAR, RNEXT, PNEXT, TLEN) and on placement alone (unmapped, strand, read and supplementary
bits of FLAG, RNAME, POS, CIGAR); tags are ignored, since a lift-over rewrites some. Four commit
settings are swept, from re-mapping only the unliftable pairs to committing only MAPQ 60.

Run after b20_reads.py, with its environment: python3 -I b23_liftover.py; and
python3 -I b23_liftover.py compare OUT.bam compares any final alignments (LevioSAM2's own output,
say) with full re-mapping the same way; python3 -I b23_liftover.py crossmap runs an executable
lift-over tool, CrossMap 0.7.4 (`CrossMap bam`, no re-mapping), through the certificate's chain and
compares its output the same way (needs B19_CROSSMAP_PY).
"""
import json
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RESULTS, save  # noqa: E402

from gl1seq import binary as BIN  # noqa: E402
from gl1seq import reuse as RU  # noqa: E402

WORK = os.path.join(os.environ.get("B19_WORK", "/tmp"), "b20")
TOOLS = os.environ.get("B20_TOOLS", "")
M64 = (1 << 64) - 1
WORST = -(1 << 30)                 # an unmapped read in reconcile's edit score (INT_MIN / 2 there)
LEVIOSAM2 = "0.5.0 (commit 90cebe1c3d323c877e9858e5f359c248c2f3795b)"

SETTINGS = [
    ("lift; re-map unliftable pairs", {"mapq": 0}),
    ("MAPQ >= 10, NM <= 5 (Bowtie2 preset without AS)", {"mapq": 10, "hdist": 5}),
    ("MAPQ >= 30, AS >= 100, NM <= 5 (BWA-MEM preset)", {"mapq": 30, "aln_score": 100, "hdist": 5}),
    ("MAPQ >= 60, NM <= 5", {"mapq": 60, "hdist": 5}),
]

VIEW_PY = r'''
import sys
import pysam
pysam.samtools.view(sys.argv[1], catch_stdout=False)
'''

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def J(*p):
    return os.path.join(WORK, *p)


def sam_lines(path):
    """SAM records (no header) of a SAM or BAM file, as text lines."""
    if path.endswith(".bam"):
        env = dict(os.environ, PYTHONPATH=os.environ["B20_PYSAM"])
        p = subprocess.Popen([sys.executable, "-c", VIEW_PY, path], stdout=subprocess.PIPE, env=env, text=True,
                             bufsize=1 << 20)
        for line in p.stdout:
            yield line
        if p.wait():
            raise SystemExit("samtools view failed on " + path)
    else:
        with open(path) as f:
            for line in f:
                if not line.startswith("@"):
                    yield line


def tag_int(tags, key):
    i = tags.find(key)
    if i < 0:
        return None
    j = tags.find("\t", i + 1)
    return int(tags[i + len(key):j if j >= 0 else None])


class Rec:
    __slots__ = ("name", "flag", "rname", "pos", "mapq", "cigar", "rnext", "pnext", "tlen", "lq", "nm", "aln_score",
                 "rlen")

    def __init__(self, line):
        c = line.rstrip("\n").split("\t", 11)
        self.name = c[0][:-2] if c[0].endswith(("/1", "/2")) else c[0]
        self.flag = int(c[1])
        self.rname = c[2]
        self.pos = int(c[3]) - 1
        self.mapq = int(c[4])
        self.cigar = c[5]
        self.rnext = self.rname if c[6] == "=" else c[6]
        self.pnext = int(c[7]) - 1
        self.tlen = int(c[8])
        self.lq = len(c[9]) if c[9] != "*" else 0
        tags = "\t" + c[11] if len(c) > 11 else ""
        self.nm = tag_int(tags, "\tNM:i:")
        self.aln_score = tag_int(tags, "\tAS:i:")
        self.rlen = sum(int(n) for n, op in CIGAR.findall(self.cigar) if op in "MDN=X") if self.cigar != "*" else 0

    def core(self):
        return (self.flag, self.rname, self.pos, self.mapq, self.cigar, self.rnext, self.pnext, self.tlen)

    def place(self):
        return (self.flag & (4 | 16 | 64 | 128 | 2048), self.rname, self.pos, self.cigar)


def h64(t):
    return hash(t) & M64


def pair_index(fq1):
    idx = {}
    with open(fq1) as f:
        for k, line in enumerate(f):
            if k % 4 == 0:
                name = line[1:].split()[0]
                idx[name[:-2] if name.endswith("/1") else name] = k // 4
    return idx


class Blocks:
    """The chain blocks: input ranges [s, e) copied to the output at offset d."""

    def __init__(self, change):
        own = sorted((s, s + (o1 - o0), o0 - s) for o0, o1, k, s in change.segments if k == change.input)
        self.starts = [x[0] for x in own]
        self.own = own

    def block(self, a, b=None):
        """The block holding [a, b], a inclusive and b inclusive (LevioSAM2's tests), or None; with
        b None, the block holding position a."""
        import bisect
        i = bisect.bisect_right(self.starts, a) - 1
        if i < 0:
            return None
        s, e, d = self.own[i]
        return (s, e, d) if s <= a < e and (b is None or b <= e) else None


def lift(r, blocks):
    """LevioSAM2's lift of one record through the chain (ChainMap::lift_aln with -G 0; offsets
    within a block): the lifted record's core and placement tuples, whether it is mapped after
    lifting, and its TLEN. An unliftable record is unmapped as update_flag_unmap does it (FLAG 4
    set, proper-pair and reverse bits cleared, MAPQ 0, no position), then placed at its mate if
    the mate lifts; an unliftable mate (tested by its start only) sets FLAG 8 and takes the
    record's position."""
    paired = r.flag & 1
    b1 = blocks.block(r.pos, r.pos + r.rlen) if not r.flag & 4 else None
    b2 = blocks.block(r.pnext) if paired and not r.flag & 8 else None
    flag, rname, pos, mapq, cigar = r.flag, r.rname, r.pos, r.mapq, r.cigar
    rnext, pnext = r.rnext, r.pnext
    if b1 is None:
        flag = (flag | 4) & ~2 & ~16
        rname, pos, mapq, cigar = "*", -1, 0, "*"
    else:
        pos = r.pos + b1[2]
    if paired:
        if b2 is None:
            flag = (flag | 8) & ~2 & ~32
        else:
            pnext = r.pnext + b2[2]
        if b1 is None and b2 is not None:
            rname, pos = rnext, pnext
        elif b1 is not None and b2 is None:
            rnext, pnext = rname, pos
        elif r.flag & 4 and r.flag & 8:
            rname, pos, rnext, pnext = "*", -1, "*", -1
    tlen = r.tlen if (b1 is not None and b2 is not None and r.tlen != 0 and rname == rnext) else 0
    core = (flag, rname, pos, mapq, cigar, rnext, pnext, tlen)
    place = (flag & (4 | 16 | 64 | 128 | 2048), rname, pos, cigar)
    return core, place, b1 is not None, tlen


def committed(rule, lifted_mapped, r):
    """commit_aln_dest for a lifted record (MAPQ and AS are the pre-lift values, as there)."""
    if not lifted_mapped:
        return False
    if "mapq" in rule and r.mapq < rule["mapq"]:
        return False
    if "aln_score" in rule and (r.aln_score is None or r.aln_score < rule["aln_score"]):
        return False
    if "hdist" in rule and (r.nm is None or r.nm > rule["hdist"]):
        return False
    return True


def per_pair(path, idx, n, primary_info=False, subset=None):
    """Order-free sums of the core and placement hashes of every record of each pair; with
    primary_info, also reconcile's inputs for the primary pair and its hashes."""
    core, place = [0] * n, [0] * n
    info = {}
    for line in sam_lines(path):
        r = Rec(line)
        i = idx[r.name]
        if subset is not None and i not in subset:
            continue
        core[i] = (core[i] + h64(r.core())) & M64
        place[i] = (place[i] + h64(r.place())) & M64
        if primary_info and not r.flag & (256 | 2048):
            x = info.setdefault(i, [0, 0, 0, 0, 0])        # proper, edit score, mapq sum, core, place
            if r.flag & 64:
                x[0] = int(r.tlen != 0)
            x[1] += WORST if r.flag & 4 or r.nm is None else -r.nm
            x[2] += r.mapq
            x[3] = (x[3] + h64(r.core())) & M64
            x[4] = (x[4] + h64(r.place())) & M64
    return core, place, info


def collect(path, idx, watch):
    """The records of the pairs in `watch`."""
    out = {i: [] for i in watch}
    for line in sam_lines(path):
        r = Rec(line)
        i = idx[r.name]
        if i in out:
            out[i].append(r)
    return out


def compare(path):
    """Any final alignments against full re-mapping, pair by pair."""
    idx = pair_index(J("reads_1.fq"))
    n = len(idx)
    full_core, full_place, _ = per_pair(J("R2.bam"), idx, n)
    core, place, _ = per_pair(path, idx, n)
    d_core = sum(1 for i in range(n) if core[i] != full_core[i])
    d_place = sum(1 for i in range(n) if place[i] != full_place[i])
    out = {"file": path, "pairs": n, "pairs_differing_core": d_core, "pairs_differing_placement": d_place}
    print(json.dumps(out, indent=1))
    return out


def main():
    t_all = time.perf_counter()
    with open(J("correction.gsq"), "rb") as f:
        change = RU.Change.of(BIN.decode(f.read()))
    blocks = Blocks(change)
    idx = pair_index(J("reads_1.fq"))
    n = len(idx)
    out = {"leviosam2_rules_from": LEVIOSAM2, "pairs": n, "chain_blocks": len(blocks.own),
           "settings": [s for s, _ in SETTINGS]}
    S = len(SETTINGS)

    # old alignments (B20's original arm, minimap2 on GRCh38): lift and commit decisions
    t0 = time.perf_counter()
    old_core, old_place = [0] * n, [0] * n
    lp_core, lp_place = [0] * n, [0] * n                 # lifted primary records
    lp_info = [[0, 0, 0] for _ in range(n)]              # proper, edit score, mapq sum (lifted)
    comm = [bytearray(n) for _ in range(S)]              # bit 1: read 1 committed, bit 2: read 2
    pkey = [[None] * n, [None] * n]                      # (pos, reverse) of the lifted primaries
    supp_core = [dict() for _ in range(S)]               # committed supplementary records
    supp_place = [dict() for _ in range(S)]
    supp_recs = {}                                       # pair -> [(sort key, hc, hp, committed per setting)]
    n_records = n_supp = 0
    for line in sam_lines(J("R.bam")):
        r = Rec(line)
        i = idx[r.name]
        n_records += 1
        old_core[i] = (old_core[i] + h64(r.core())) & M64
        old_place[i] = (old_place[i] + h64(r.place())) & M64
        lcore, lplace, lmapped, ltlen = lift(r, blocks)
        hc, hp = h64(lcore), h64(lplace)
        if r.flag & 256:
            continue
        if r.flag & 2048:
            n_supp += 1
            cs = tuple(committed(rule, lmapped, r) for _, rule in SETTINGS)
            for s in range(S):
                if cs[s]:
                    supp_core[s][i] = (supp_core[s].get(i, 0) + hc) & M64
                    supp_place[s][i] = (supp_place[s].get(i, 0) + hp) & M64
            supp_recs.setdefault(i, []).append(((lcore[2], lcore[0] & 16), hc, hp, cs))
            continue
        lp_core[i] = (lp_core[i] + hc) & M64
        lp_place[i] = (lp_place[i] + hp) & M64
        x = lp_info[i]
        if r.flag & 64:
            x[0] = int(ltlen != 0)
        x[1] += -r.nm if (lmapped and r.nm is not None) else WORST
        x[2] += r.mapq if lmapped else 0
        which = 0 if r.flag & 64 else 1
        pkey[which][i] = (lcore[2], lcore[0] & 16)
        for s, (_, rule) in enumerate(SETTINGS):
            if committed(rule, lmapped, r):
                comm[s][i] |= 1 << which
    deferred = [bytearray(int(c != 3) for c in comm[s]) for s in range(S)]
    out["old_records"], out["old_supplementary_records"] = n_records, n_supp
    out["lift_and_commit_s"] = time.perf_counter() - t0
    print("lifted", n_records, "records", flush=True)

    # full re-mapping (B20's ordinary arm on the corrected reference)
    full_core, full_place, _ = per_pair(J("R2.bam"), idx, n)
    changed = [old_core[i] != full_core[i] for i in range(n)]
    changed_place = [old_place[i] != full_place[i] for i in range(n)]
    out["pairs_changed_core"] = sum(changed)
    out["pairs_changed_placement"] = sum(changed_place)

    # re-map the union of the deferred pairs once
    union = {i for i in range(n) if any(d[i] for d in deferred)}
    order = sorted(union)
    fq = [J("b23_deferred_1.fq"), J("b23_deferred_2.fq")]
    t0 = time.perf_counter()
    for src, dst in zip((J("reads_1.fq"), J("reads_2.fq")), fq):
        with open(src) as f, open(dst, "w") as g:
            k = 0
            want = iter(order)
            nxt = next(want, None)
            while nxt is not None:
                rec = [f.readline() for _ in range(4)]
                if not rec[0]:
                    break
                if k == nxt:
                    g.writelines(rec)
                    nxt = next(want, None)
                k += 1
    out["write_deferred_fastq_s"] = time.perf_counter() - t0
    mm2 = os.path.join(TOOLS, "bin", "minimap2")
    sam = J("b23_deferred.sam")
    t0 = time.perf_counter()
    with open(sam, "w") as g:
        subprocess.run([mm2, "-ax", "sr", "-t", "2", "--secondary=no", J("R2.fa")] + fq, check=True, stdout=g,
                       stderr=subprocess.DEVNULL)
    out["remap_union_s"] = time.perf_counter() - t0
    out["remap_union_pairs"] = len(union)
    rm_core, rm_place, rm_info = per_pair(sam, idx, n, primary_info=True, subset=union)
    out["remapped_pairs_differing_from_full_remap"] = sum(1 for i in union if rm_core[i] != full_core[i])
    for p in fq + [sam]:
        os.remove(p)

    # merge, reconcile and compare, per setting
    out["results"] = []
    for s, (label, rule) in enumerate(SETTINGS):
        d = deferred[s]
        nd = sum(d)
        res = {"setting": label, "rule": rule, "pairs_remapped": nd, "fraction_remapped": nd / n}
        for mode in ("reconciled", "remapped"):
            dc = dp = dc_comm = dc_def = stale = ties = lifted_won = supp_kept = 0
            for i in range(n):
                if not d[i]:
                    mc = (lp_core[i] + supp_core[s].get(i, 0)) & M64
                    mp = (lp_place[i] + supp_place[s].get(i, 0)) & M64
                elif mode == "remapped":
                    mc, mp = rm_core[i], rm_place[i]
                else:
                    li = lp_info[i]
                    ri = rm_info[i]
                    a, b = (li[0], li[1], li[2]), (ri[0], ri[1], ri[2])
                    if a == b:
                        ties += 1
                    if a > b:
                        lifted_won += 1
                        mc, mp = lp_core[i], lp_place[i]
                    else:
                        mc, mp = ri[3], ri[4]
                    # collate keeps a committed supplementary record of a deferred pair when both
                    # primaries were deferred, or when it sorts after the committed primary
                    bits = comm[s][i]
                    for key, hc, hp, cs in supp_recs.get(i, ()):
                        if not cs[s]:
                            continue
                        if bits == 0 or (bits in (1, 2) and key > pkey[0 if bits == 1 else 1][i]):
                            supp_kept += 1
                            mc, mp = (mc + hc) & M64, (mp + hp) & M64
                if mc != full_core[i]:
                    dc += 1
                    if d[i]:
                        dc_def += 1
                    else:
                        dc_comm += 1
                if mp != full_place[i]:
                    dp += 1
                if changed[i] and not d[i]:
                    stale += 1
            res[mode] = {"pairs_differing_core": dc, "pairs_differing_placement": dp,
                         "differing_among_committed": dc_comm, "differing_among_remapped": dc_def}
            if mode == "reconciled":
                res[mode]["ties_given_to_remapped"] = ties
                res[mode]["lifted_pair_chosen"] = lifted_won
                res[mode]["supplementary_records_kept_by_collate"] = supp_kept
        res["changed_pairs_committed"] = stale
        res["changed_pairs_committed_placement"] = sum(1 for i in range(n) if changed_place[i] and not d[i])
        out["results"].append(res)
        print(json.dumps(res), flush=True)

    # what differs in the pairs kept without re-mapping
    watch = set()
    for s in range(S):
        d = deferred[s]
        for i in range(n):
            if not d[i] and ((lp_core[i] + supp_core[s].get(i, 0)) & M64) != full_core[i]:
                watch.add(i)
    old_recs, full_recs = collect(J("R.bam"), idx, watch), collect(J("R2.bam"), idx, watch)
    for s, (label, rule) in enumerate(SETTINGS):
        d = deferred[s]
        cats = {"placement": 0, "supplementary alignment lost or gained": 0, "MAPQ only": 0,
                "FLAG or TLEN (MAPQ may differ too)": 0}
        for i in sorted(watch):
            if d[i] or ((lp_core[i] + supp_core[s].get(i, 0)) & M64) == full_core[i]:
                continue
            old, full = old_recs[i], full_recs[i]
            prim = lambda recs, bit: next((r for r in recs if not r.flag & 2048 and r.flag & bit), None)  # noqa: E731
            kept_supp = sorted(r.core() for r in old if r.flag & 2048 and committed(rule, lift(r, blocks)[2], r))
            full_supp = sorted(r.core() for r in full if r.flag & 2048)
            pairs = [(prim(old, 64), prim(full, 64)), (prim(old, 128), prim(full, 128))]
            if any(a is None or b is None or a.place() != b.place() for a, b in pairs):
                cats["placement"] += 1
            elif kept_supp != full_supp:
                cats["supplementary alignment lost or gained"] += 1
            elif all(a.core()[:3] + a.core()[4:] == b.core()[:3] + b.core()[4:] for a, b in pairs):
                cats["MAPQ only"] += 1
            else:
                cats["FLAG or TLEN (MAPQ may differ too)"] += 1
        out["results"][s]["kept_pairs_differing_by_kind"] = cats
        print(label, cats, flush=True)

    b20 = json.load(open(os.path.join(RESULTS, "b20_reads.json")))
    ra = b20["reuse_alignments"]
    out["certified"] = {"pairs_remapped": ra["pairs_remapped"], "fraction_remapped": ra["pairs_remapped"] / ra["pairs"],
                        "pairs_differing": ra["reused_pairs_differing_from_full_remap"] + ra["remapped_pairs_differing_from_full_remap"]}
    # the comparison as `compare` runs it, on the old alignments: it must count the changed pairs
    o2_core, _, _ = per_pair(J("R.bam"), idx, n)
    out["checks"] = {"compare_on_old_alignments": sum(1 for i in range(n) if o2_core[i] != full_core[i]),
                     "equals_pairs_changed": sum(1 for i in range(n) if o2_core[i] != full_core[i]) == out["pairs_changed_core"]}
    out["total_s"] = time.perf_counter() - t_all
    save("b23_liftover", out)


def normalized_compare(path, idx):
    """Pairs differing from full re-mapping when the proper-pair bit (0x2) and TLEN are ignored on
    both sides: CrossMap clears the bit and writes its own TLEN (unsigned, from each record's own
    span, so mates of a read with an indel get different values; positions and CIGARs, which are
    compared, determine the real one). Split into placement (FLAG strand/segment bits, RNAME, POS,
    CIGAR), mapping quality alone, and anything else."""
    n = len(idx)

    def hashes(f):
        a, b, c = [0] * n, [0] * n, [0] * n          # normalized core, placement, core without MAPQ
        for line in sam_lines(f):
            r = Rec(line)
            i = idx[r.name]
            t = (r.flag & ~2, r.rname, r.pos, r.mapq, r.cigar, r.rnext, r.pnext)
            a[i] = (a[i] + h64(t)) & M64
            b[i] = (b[i] + h64(r.place())) & M64
            c[i] = (c[i] + h64(t[:3] + t[4:])) & M64
        return a, b, c
    fa, fb, fc = hashes(J("R2.bam"))
    la, lb, lc = hashes(path)
    out = {"pairs_differing": 0, "placement": 0, "mapq_only": 0, "other": 0}
    other = []
    for i in range(n):
        if la[i] == fa[i]:
            continue
        out["pairs_differing"] += 1
        if lb[i] != fb[i]:
            out["placement"] += 1
        elif lc[i] == fc[i]:
            out["mapq_only"] += 1
        else:
            out["other"] += 1
            if len(other) < 5000:
                other.append(i)
    # what differs in the first 5,000 "other" pairs (same placement, not MAPQ alone)
    a_recs, b_recs = collect(path, idx, set(other)), collect(J("R2.bam"), idx, set(other))
    kinds = {"record count": 0, "TLEN magnitude": 0, "RNEXT/PNEXT": 0, "MAPQ too": 0}
    bits = {}
    ex = []
    for i in other:
        key = lambda r: (r.flag & 0xC0, r.flag & 0x900, r.pos)       # noqa: E731
        ra, rb = sorted(a_recs.get(i, []), key=key), sorted(b_recs.get(i, []), key=key)
        if len(ra) != len(rb):
            kinds["record count"] += 1
        for x, y in zip(ra, rb):
            fx = (x.flag ^ y.flag) & ~2
            for b in range(12):
                if fx >> b & 1:
                    bits[1 << b] = bits.get(1 << b, 0) + 1
            if abs(x.tlen) != abs(y.tlen):
                kinds["TLEN magnitude"] += 1
            if (x.rnext, x.pnext) != (y.rnext, y.pnext):
                kinds["RNEXT/PNEXT"] += 1
            if x.mapq != y.mapq:
                kinds["MAPQ too"] += 1
        if len(ex) < 3:
            ex.append({"crossmap": [r.core() for r in ra], "full_remap": [r.core() for r in rb]})
    out["other_first_5000"] = {"records_with": kinds, "flag_bits_differing": {str(k): v for k, v in sorted(bits.items())},
                               "examples": ex}
    return out


def crossmap_bam():
    """CrossMap (0.7.4), an executable lift-over tool, on the same old alignments: `CrossMap bam`
    lifts every record through the certificate's own chain file (gsq verify --chain), rewriting
    positions, mate fields and template lengths and marking unliftable records unmapped, with no
    re-mapping. Its output is compared with full re-mapping as `compare` does; results are added
    to results/b23_liftover.json under `crossmap_bam`."""
    py = os.environ.get("B19_CROSSMAP_PY")
    if not py:
        raise SystemExit("set B19_CROSSMAP_PY to the directory holding CrossMap and pysam")
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    chain = J("correction_crossmap.chain")
    gsq = [sys.executable, "-I", "-c", "import sys; sys.path.insert(0, sys.argv[1]); from gl1seq.cli import run; "
           "sys.exit(run(sys.argv[2:]))", root]
    subprocess.run(gsq + ["verify", J("correction.gsq"), "--chain", chain, "--names", "chr21,chr21"],
                   check=True, capture_output=True)
    prefix = J("crossmap_lifted")
    env = dict(os.environ, PYTHONPATH=py)
    t0 = time.perf_counter()
    p = subprocess.run([sys.executable, os.path.join(py, "bin", "CrossMap"), "bam", chain, J("R.bam"), prefix],
                       env=env, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    if p.returncode:
        raise SystemExit("CrossMap failed: " + p.stderr[-2000:])
    lifted = prefix + ".bam" if os.path.exists(prefix + ".bam") else prefix + ".sorted.bam"
    res = compare(lifted)
    res.update({"tool": "CrossMap 0.7.4 bam", "wall_s": wall, "pairs_remapped": 0, "log_tail": p.stderr[-600:]})
    # which fields differ, on the first 20,000 pairs, and a few examples
    idx = pair_index(J("reads_1.fq"))
    watch = set(range(20000))
    a_recs, b_recs = collect(lifted, idx, watch), collect(J("R2.bam"), idx, watch)
    fields = ("flag", "rname", "pos", "mapq", "cigar", "rnext", "pnext", "tlen")
    counts = {f: 0 for f in fields}
    examples = []
    for i in sorted(watch):
        key = lambda r: (r.flag & 0xC0, r.flag & 0x900, r.pos)       # noqa: E731
        ra = sorted(a_recs.get(i, []), key=key)
        rb = sorted(b_recs.get(i, []), key=key)
        diff = set()
        for x, y in zip(ra, rb):
            for k, f in enumerate(fields):
                if x.core()[k] != y.core()[k]:
                    diff.add(f)
        if len(ra) != len(rb):
            diff.add("record count")
        for f in diff:
            counts[f] = counts.get(f, 0) + 1
        if diff and len(examples) < 3:
            examples.append({"crossmap": [r.core() for r in ra], "full_remap": [r.core() for r in rb]})
    res["fields_differing_first_20000_pairs"] = counts
    res["examples"] = examples
    # CrossMap 0.7.4 clears the proper-pair bit and writes its own TLEN; compare without them
    res["normalized"] = normalized_compare(lifted, idx)
    with open(os.path.join(RESULTS, "b23_liftover.json")) as f:
        out = json.load(f)
    out["crossmap_bam"] = res
    save("b23_liftover", out)
    for x in os.listdir(WORK):
        if x.startswith("crossmap_lifted") or x.startswith("correction_crossmap"):
            os.remove(J(x))


if __name__ == "__main__":
    if sys.argv[1:2] == ["compare"]:
        compare(sys.argv[2])
    elif sys.argv[1:2] == ["crossmap"]:
        crossmap_bam()
    else:
        main()
