"""AirLift for the campaign (5.11.7): the published pipeline, step by step, for the arm `airlift`.

AirLift (Kim et al., IEEE/ACM Transactions on Computational Biology and Bioinformatics, 2024;
github.com/CMU-SAFARI/AirLift at commit 038a558313cd908414ba5dfe921804517df19dfd, the pipeline
src/run_pipeline.sh, which runs FastRemap) moves reads from an old reference to a new one with an
exact chain file (blocks of identical sequence only: its 1-generate_chain builds one with BLAT at
100% identity, and its run/1_build_exact_chain_file.py of October 2021 cuts UCSC's chains to one).
Reads in the blocks are lifted by FastRemap; reads near the chain's gaps, in the regions of the old
reference similar to them, or in regions with nothing similar in the new reference, are mapped again.

The pipeline's region steps are Python and shell scripts. They are written again here with their
arithmetic kept, quirks included (each function names its script), so that the campaign runs them
on every update without its scripts' layout (one FASTA per chromosome, one folder per chain):

  updated_regions   2-generate_gaps/2_get_updated_regions_bed.py: each gap of a chain on the old
                    reference (inclusive bounds) widened by the read length plus the number of
                    errors allowed, and merged
  faidx_regions     2-generate_gaps/extract_fasta_regions_with_bedfile.sh: the regions as samtools
                    faidx reads them, the BED values written as they are (whole regions)
  similar_regions   4-extract_reads/extract_regions.sh: where `bwa aln -n 0.08` + `samse` placed each
                    region on the old reference (3-align_gaps/align_gaps.sh), grouped by the name's
                    first four "_" fields, merged as mergeBed merges (overlapping or touching), and
                    all of them merged once more
  retired_regions   4-extract_reads/get_retired_regions.py: what neither those regions nor the
                    chain's blocks cover, each of them widened by the read length first
  Selector          4-extract_reads/extract_reads.sh and extract_reads_noprune.sh: a record lying
                    inside one of those regions (its BED start >= start - 1, its end <= end - 1);
                    in a similar region only when its MAPQ is at most 10 or its CIGAR is not
                    "<read length>M"; in a retired region always

What the campaign changes, and why (bench/v4/GO.md, "AirLift"): the chain is the exact one made
from the update's certified plan (`exact_chain`); the number of errors is 4% of the read length
(align_gaps.sh calls its 8% twice the default: bwa aln's default is 4%; the README's example passes
no value, and 2_get_updated_regions_bed.py then exits without writing its regions); FastRemap gets
the library's insert size, as CrossMap does in the campaign (its defaults, 200 +- 30, would leave
most pairs improper, and bcftools mpileup skips improper pairs; GATK, which AirLift's example uses,
does not); a pair is mapped again whole when either mate is chosen (AirLift maps a lone mate as a
single read), with the campaign's minimap2 command (AirLift uses BWA-MEM, the aligner of its old
alignments; the campaign's are minimap2's); the records mapped again replace their lifted records
and keep their names (AirLift renames them and keeps both, for Picard MarkDuplicates to mark); the
reads minimap2 leaves unmapped stay in the BAM, as in every other arm.
"""
import bisect
import json
import os
from typing import Dict, Iterable, Iterator, List, Sequence, Tuple

PIPELINE = "github.com/CMU-SAFARI/AirLift 038a558313cd908414ba5dfe921804517df19dfd (src/run_pipeline.sh)"
FASTREMAP = "fastremap-bio 1.0.0 (bioconda; github.com/CMU-SAFARI/FastRemap)"
GAP_ALN = ["aln", "-n", "0.08"]          # 3-align_gaps/align_gaps.sh
MAPQ_MAX = 10                            # 4-extract_reads/extract_reads.sh: MAPQ <= 10, or a CIGAR that is not <R>M
RULE = ("AirLift's run_pipeline.sh (commit 038a558) on the update's exact chain (blocks of identical sequence from the certified "
        "plan); errors allowed: 4% of the read length; FastRemap with the library's insert size; a pair chosen by either mate "
        "mapped again whole with the campaign's minimap2 command, its records replacing the lifted ones")

Interval = List[int]


# ---------------------------------------------------------------------------- the exact chain
DP_MAX = 5000      # pieces of one sequence beyond which colinear_groups falls back to output order
CHAIN_VERSION = 2  # 5.11.8: chains grouped by colinear_groups (1: output order, 5.11.7); in the paths of the index


def _colinear(group: Sequence[Tuple[int, int, int]]) -> bool:
    return all(b[0] >= a[1] and b[2] >= a[2] + (a[1] - a[0]) for a, b in zip(group, group[1:]))


def colinear_groups(pieces: Sequence[Tuple[int, int, int]]) -> List[List[Tuple[int, int, int]]]:
    """Pieces (output start, output end, source start) grouped into chains as a chaining tool groups
    aligned blocks (axtChain, which AirLift's 1-generate_chain runs): the set of pieces that follow
    each other in both coordinates and hold the most bases first, then the heaviest set of the
    rest, and so on; each set in output order. A sequence whose pieces all follow each other is one
    chain (every update that keeps the order of a sequence). Taking pieces in output order instead
    would hang the rest of a sequence on a moved piece's chain, and the old bases between them would
    become one wide gap of that chain, which AirLift reads as changed (5.11.8). More than DP_MAX
    pieces out of order (no update of the campaign has them): output order."""
    rest = sorted(pieces)
    if _colinear(rest):
        return [rest] if rest else []
    if len(rest) > DP_MAX:
        out: List[List[Tuple[int, int, int]]] = []
        for p in rest:
            if out and _colinear([out[-1][-1], p]):
                out[-1].append(p)
            else:
                out.append([p])
        return out
    groups = []
    while rest:
        n = len(rest)
        best, prev = [0] * n, [-1] * n
        for i, (o0, o1, st) in enumerate(rest):
            best[i] = o1 - o0
            for j in range(i):
                p0, p1, ps = rest[j]
                if p1 <= o0 and ps + (p1 - p0) <= st and best[j] + (o1 - o0) > best[i]:
                    best[i], prev[i] = best[j] + (o1 - o0), j
        i = max(range(n), key=lambda k: (best[k], -k))
        take = []
        while i >= 0:
            take.append(i)
            i = prev[i]
        keep = set(take)
        groups.append([rest[k] for k in sorted(keep)])
        rest = [rest[k] for k in range(n) if k not in keep]
    return groups


def exact_chain(plan: dict, path: str) -> dict:
    """The update's exact chain: every piece of the certified plan (bases copied unchanged) a block,
    every other base a gap. The pieces are grouped into chains as a chaining tool groups them
    (colinear_groups; arms.chain_file, the other lift-over tools' chain, takes them in output order
    and joins same-length replacements into one block); unchanged sequences are one block. This is the chain
    AirLift asks for (1-generate_chain: BLAT at 100% identity, then axtChain), here without BLAT's
    3-kb pieces: every base that did not change is in a block, every changed base in a gap."""
    out: List[str] = []
    cid = blocks = gaps = 0
    for s in plan["sequences"]:
        n, n2, nm = s["old_len"], s["new_len"], s["name"]
        if not s.get("changed"):
            cid += 1
            blocks += 1
            out += ["chain %d %s %d + 0 %d %s %d + 0 %d %d" % (n, nm, n, n, nm, n2, n2, cid), str(n), ""]
            continue
        chains: List[List[List[int]]] = []                  # each: blocks [tStart, qStart, size]
        for group in colinear_groups([(o0, o1, st) for o0, o1, st in s["pieces"] if o1 > o0]):
            blk: List[List[int]] = []
            for o0, o1, st in group:
                size = o1 - o0
                if blk and st == blk[-1][0] + blk[-1][2] and o0 == blk[-1][1] + blk[-1][2]:
                    blk[-1][2] += size                       # touching pieces: one block
                else:
                    blk.append([st, o0, size])
            chains.append(blk)
        for ch in chains:
            cid += 1
            blocks += len(ch)
            gaps += len(ch) - 1
            t0, q0 = ch[0][0], ch[0][1]
            t1, q1 = ch[-1][0] + ch[-1][2], ch[-1][1] + ch[-1][2]
            out.append("chain %d %s %d + %d %d %s %d + %d %d %d" % (sum(b[2] for b in ch), nm, n, t0, t1, nm, n2, q0, q1, cid))
            for i, b in enumerate(ch):
                if i + 1 < len(ch):
                    nb = ch[i + 1]
                    out.append("%d\t%d\t%d" % (b[2], nb[0] - (b[0] + b[2]), nb[1] - (b[1] + b[2])))
                else:
                    out.append("%d" % b[2])
            out.append("")
    with open(path + ".tmp", "w") as f:
        f.write("\n".join(out) + "\n")
    os.replace(path + ".tmp", path)
    return {"chains": cid, "blocks": blocks, "gaps": gaps, "file": path}


# ---------------------------------------------------------------------------- 2-generate_gaps
def _merge_strict(iv: List[Interval]) -> List[Interval]:
    """2_get_updated_regions_bed.py's interval_merge: sorted by start, merged when the next start is
    below the last end (inclusive bounds that share one base stay apart, as there)."""
    out: List[Interval] = []
    for h in sorted(iv, key=lambda t: t[0]):
        if out and h[0] < out[-1][1]:
            out[-1] = [out[-1][0], max(out[-1][1], h[1])]
        else:
            out.append(list(h))
    return out


def _merge_touching(iv: List[Interval]) -> List[Interval]:
    """get_retired_regions.py's interval_merge: merged when the next start is at most the last end."""
    out: List[Interval] = []
    for h in sorted(iv, key=lambda t: t[0]):
        if out and h[0] <= out[-1][1]:
            out[-1] = [out[-1][0], max(out[-1][1], h[1])]
        else:
            out.append(list(h))
    return out


def updated_regions(chain_path: str, read_size: int, max_errors: int) -> Tuple[Dict[str, List[Interval]], Dict[str, int]]:
    """2_get_updated_regions_bed.py <chain> <read size> <max errors> <out>: the gaps of every chain
    on its target (the old reference), [start, end] inclusive (a gap with no target bases is
    [g, g - 1]), each widened by read_size + max_errors within the sequence, then merged. Only the
    gaps inside a chain count, not what lies between chains. Returns (regions by sequence in the
    chain file's order, sequence sizes)."""
    chain: Dict[str, List[Interval]] = {}
    sizes: Dict[str, int] = {}
    name, gap_start = None, 0
    with open(chain_path) as f:
        for line in f:
            fields = line.split()
            if fields and fields[0] == "#":
                continue
            if "chain" in fields:
                _, tname, tsize, _, tstart, _, qname, qsize = fields[1:9]
                sizes.setdefault(tname, int(tsize))
                sizes.setdefault(qname, int(qsize))
                name, gap_start = tname, int(tstart)
                chain.setdefault(name, [])
            elif len(fields) == 3:
                gap_start += int(fields[0])
                chain[name].append([gap_start, gap_start + int(fields[1]) - 1])
                gap_start += int(fields[1])
    w = read_size + max_errors
    for nm, els in chain.items():
        size = sizes[nm]
        for el in els:
            el[0] = el[0] - w if el[0] >= w else 0
            el[1] = el[1] + w if el[1] <= size - 1 - w else size - 1
        chain[nm] = _merge_strict(els)
    return chain, sizes


def faidx_regions(regions: Dict[str, List[Interval]]) -> List[str]:
    """extract_fasta_regions_with_bedfile.sh: `samtools faidx FASTA "chr:start-end"` with the BED
    values as they are (so the region read starts one base before the gap's widened start, and a
    start of 0 is passed as 0). A name with ':' is braced, which samtools needs (the script does not)."""
    out = []
    for nm, els in regions.items():
        q = "{%s}" % nm if ":" in nm else nm
        out += ["%s:%d-%d" % (q, a, b) for a, b in els]
    return out


# ---------------------------------------------------------------------------- 3-align_gaps, 4-extract_reads
def ref_span(cigar: str) -> int:
    """Reference bases of a CIGAR (M, D, N, =, X), as convert2bed computes a record's end."""
    n, num = 0, 0
    for c in cigar:
        if c.isdigit():
            num = num * 10 + ord(c) - 48
        else:
            if c in "MDN=X":
                n += num
            num = 0
    return n


def group_of(name: str) -> str:
    """extract_regions.sh: awk split($4, a, "_"); a[1] "_" a[2] "_" a[3] "_" a[4] (fields past the
    last are empty), the file each region's placements go to."""
    f = name.split("_") + ["", "", ""]
    return "_".join(f[:4])


def _merge_bed(iv: List[Tuple[int, int]]) -> List[Interval]:
    """mergeBed (bedtools merge, distance 0): overlapping or touching BED intervals merged."""
    out: List[Interval] = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def similar_regions(sam_lines: Iterable[str]) -> Tuple[Dict[str, Dict[str, List[Interval]]], Dict[str, List[Interval]], dict]:
    """extract_regions.sh on the aligned regions (`bwa samse | samtools view -F4`): each mapped record
    as convert2bed writes it (start POS-1, end from the CIGAR), in its group's file, each file merged
    (mergeBed), then all files together sorted and merged (run_pipeline.sh: merged_<chr>.bed).
    Returns (groups: group -> sequence -> intervals, merged: sequence -> intervals, counts)."""
    groups: Dict[str, Dict[str, List[Tuple[int, int]]]] = {}
    n = 0
    for line in sam_lines:
        if not line or line.startswith("@"):
            continue
        t = line.rstrip("\n").split("\t")
        if len(t) < 6 or int(t[1]) & 4 or t[2] == "*":
            continue
        s = int(t[3]) - 1
        groups.setdefault(group_of(t[0]), {}).setdefault(t[2], []).append((s, s + ref_span(t[5])))
        n += 1
    g2 = {g: {c: _merge_bed(v) for c, v in by.items()} for g, by in groups.items()}
    allv: Dict[str, List[Tuple[int, int]]] = {}
    for by in g2.values():
        for c, v in by.items():
            allv.setdefault(c, []).extend((a, b) for a, b in v)
    merged = {c: _merge_bed(v) for c, v in allv.items()}
    return g2, merged, {"placements": n, "groups": len(g2), "bases": sum(b - a for v in merged.values() for a, b in v)}


def retired_regions(merged: Dict[str, List[Interval]], chain_path: str, read_size: int) -> Dict[str, List[Interval]]:
    """get_retired_regions.py <read size> <merged similar regions> <chain> <out>: the similar regions
    (their BED values read as inclusive) and the chain's blocks on the old reference ([start,
    start + size - 1]), each widened by read_size within the sequence and merged when touching; the
    holes between them are retired, [start, end] inclusive. As there: the hole after the last
    interval is added only when an earlier hole exists, and a sequence the chain does not name is
    left out (the script stops on it)."""
    m: Dict[str, List[Interval]] = {c: [list(x) for x in v] for c, v in merged.items()}
    sizes: Dict[str, int] = {}
    tname, tstart = None, 0
    with open(chain_path) as f:
        for line in f:
            if line[0] == "#":
                continue
            if "chain" in line:
                w = line.split()
                tname, tstart = w[2], int(w[5])
                sizes.setdefault(tname, int(w[3]))
                m.setdefault(tname, [])
            elif line in ("\n", "\r\n"):
                continue
            else:
                w = line.split()
                m[tname].append([tstart, tstart + int(w[0]) - 1])
                if len(w) == 3:
                    tstart += int(w[0]) + int(w[1])
    retired: Dict[str, List[Interval]] = {}
    for q, els in m.items():
        if q not in sizes:
            continue
        size = sizes[q]
        for el in els:
            el[0] = el[0] - read_size if el[0] >= read_size else 0
            el[1] = el[1] + read_size if el[1] <= size - 1 - read_size else size - 1
        els = _merge_touching(els)
        r: List[Interval] = []
        last_end = 0
        for i, el in enumerate(els):
            if i == 0:
                if el[0] > 0:
                    r.append([0, el[0] - 1])
            elif el[0] - 1 >= last_end + 1:
                r.append([last_end + 1, el[0] - 1])
            last_end = el[1]
        if r and r[-1][1] < size - 1:
            last_block = els[-1][1] if els else -1
            if last_block != -1 and last_block < size - 1:
                r.append([last_block + 1, size - 1])
        retired[q] = r
    return retired


class Inside:
    """Whether a record [start, end) lies inside one of a set of intervals as extract_reads.sh tests
    it: start >= a - 1 and end <= b - 1 for an interval (a, b) of the region file. Intervals of
    different groups may overlap; a record inside any one of them counts."""

    def __init__(self, by_seq: Dict[str, List[Sequence[int]]]):
        self.idx: Dict[str, Tuple[List[int], List[int]]] = {}
        for c, v in by_seq.items():
            v = sorted((int(a), int(b)) for a, b in v)
            if not v:
                continue
            starts, best, top = [], [], None
            for a, b in v:
                starts.append(a)
                top = b if top is None else max(top, b)
                best.append(top)
            self.idx[c] = (starts, best)

    def __contains__(self, rec: Tuple[str, int, int]) -> bool:
        c, s, e = rec
        x = self.idx.get(c)
        if not x:
            return False
        k = bisect.bisect_right(x[0], s + 1) - 1           # intervals with a <= s + 1
        return k >= 0 and x[1][k] >= e + 1                 # one of them with b >= e + 1


def region_bed(path: str, sets: Sequence[Dict[str, List[Sequence[int]]]], order: Sequence[str]) -> int:
    """A BED file of every interval of `sets` (each widened by one base on both sides, so that the
    records Inside can accept are all read: samtools view CHR:a-b reads [a-1, b) and more), sorted
    and merged, in the reference's sequence order. Returns the number of intervals written."""
    by: Dict[str, List[Tuple[int, int]]] = {}
    for st in sets:
        for c, v in st.items():
            by.setdefault(c, []).extend((max(0, int(a) - 1), int(b) + 1) for a, b in v)
    n = 0
    with open(path + ".tmp", "w") as f:
        for c in list(order) + sorted(set(by) - set(order)):
            for a, b in _merge_bed(by.get(c, [])):
                f.write("%s\t%d\t%d\n" % (c, a, b))
                n += 1
    os.replace(path + ".tmp", path)
    return n


class Selector:
    """extract_reads.sh (similar regions: MAPQ <= 10 or CIGAR other than <R>M) and
    extract_reads_noprune.sh (retired regions: every record), over one stream of the old BAM's
    records (convert2bed --input=sam leaves unmapped records out). Names are kept without the .1/.2
    the scripts add: the campaign maps pairs again whole."""

    def __init__(self, similar_groups: Dict[str, Dict[str, List[Interval]]], retired: Dict[str, List[Interval]], read_size: int):
        sim: Dict[str, List[Sequence[int]]] = {}
        for by in similar_groups.values():
            for c, v in by.items():
                sim.setdefault(c, []).extend(v)
        self.similar, self.retired = Inside(sim), Inside(retired)
        self.full = "%dM" % read_size
        self.names: Dict[str, str] = {}
        self.records = {"read": 0, "similar": 0, "retired": 0}

    def add(self, line: str) -> None:
        t = line.split("\t", 6)
        if len(t) < 6 or int(t[1]) & 4 or t[2] == "*":
            return
        self.records["read"] += 1
        s = int(t[3]) - 1
        e = s + ref_span(t[5])
        rec = (t[2], s, e)
        if rec in self.retired:
            self.records["retired"] += 1
            self.names.setdefault(t[0], "retired")
        if rec in self.similar and (int(t[4]) <= MAPQ_MAX or t[5] != self.full):
            self.records["similar"] += 1
            self.names.setdefault(t[0], "similar")

    def result(self) -> dict:
        by = {"similar": 0, "retired": 0}
        for v in self.names.values():
            by[v] += 1
        return {"records": dict(self.records), "pairs": len(self.names), "pairs_by_first_reason": by}


def unlifted_names(paths: Sequence[str]) -> Iterator[str]:
    """The reads FastRemap wrote to its file of reads it did not lift ("chrom start end name[.1|.2]":
    unmapped before, failing QC, or outside every block), without the mate suffix."""
    for p in paths:
        with open(p) as f:
            for line in f:
                t = line.rstrip("\n").split("\t")
                if len(t) >= 4 and t[3]:
                    nm = t[3]
                    yield nm[:-2] if nm.endswith((".1", ".2")) else nm


def write_bed(path: str, regions: Dict[str, List[Interval]]) -> int:
    n = 0
    with open(path + ".tmp", "w") as f:
        for c, v in regions.items():
            for a, b in v:
                f.write("%s\t%d\t%d\n" % (c, a, b))
                n += 1
    os.replace(path + ".tmp", path)
    return n


def read_bed(path: str) -> Dict[str, List[Interval]]:
    out: Dict[str, List[Interval]] = {}
    with open(path) as f:
        for line in f:
            t = line.split()
            if len(t) >= 3:
                out.setdefault(t[0], []).append([int(t[1]), int(t[2])])
    return out


def bases(regions: Dict[str, List[Interval]], inclusive: bool) -> int:
    return sum(b - a + (1 if inclusive else 0) for v in regions.values() for a, b in v)


def save_json(path: str, obj: dict) -> dict:
    with open(path + ".tmp", "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(path + ".tmp", path)
    return obj
