"""Evaluating the arms' outputs (bench/v4): exactness against full recomputation (record sequences
of the BAMs, every field of every VCF record; by content digests once the full arm's files are
gone), accuracy of inexact arms against it (read by read; calls with rtg vcfeval), and accuracy
against the GIAB truth set.
"""
from __future__ import annotations

import json
import os
import re
import shutil
from typing import List, Optional, Tuple

from runner import Proc, StepError


def _json(path: str) -> dict:
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def digests(X, step: str, bam: Optional[str], vcf: Optional[str], out_json: str) -> dict:
    """Content digests of a BAM and a VCF (gl1seq digest): equal ordered digests mean the record
    sequences compare-bam compares are identical; equal header and body digests, the VCFs compare-vcf
    compares. Kept as JSON so later runs can be checked after the files are gone."""
    if os.path.exists(out_json):
        return _json(out_json)
    out = {}
    for kind, path in (("bam", bam), ("vcf", vcf)):
        if path and os.path.exists(path):
            rep = out_json + "." + kind + ".tmp.json"
            X.R.run(step + " digest " + kind, X.eng("digest", "--" + kind, path, "--report", rep, "--threads", X.engine_threads),
                    [rep], force=True)
            out[kind] = _json(rep)
            os.remove(rep)
    with open(out_json + ".tmp", "w") as f:
        json.dump(out, f, indent=1)
    os.replace(out_json + ".tmp", out_json)
    return out


def read_bai(path: str) -> tuple:
    """A BAI file as (per reference: ({bin: chunks}, linear index), n_no_coor)."""
    import struct
    with open(path, "rb") as f:
        b = f.read()
    if b[:4] != b"BAI\x01":
        raise ValueError("%s is not a BAI index" % path)
    o = 4
    (n,) = struct.unpack_from("<i", b, o)
    o += 4
    refs = []
    for _ in range(n):
        (nb,) = struct.unpack_from("<i", b, o)
        o += 4
        bins = {}
        for _ in range(nb):
            bn, nc = struct.unpack_from("<Ii", b, o)
            o += 8
            bins[bn] = [struct.unpack_from("<QQ", b, o + 16 * i) for i in range(nc)]
            o += 16 * nc
        (ni,) = struct.unpack_from("<i", b, o)
        o += 4
        refs.append((bins, list(struct.unpack_from("<%dQ" % ni, b, o))))
        o += 8 * ni
    return refs, (struct.unpack_from("<Q", b, o)[0] if o + 8 <= len(b) else None)


def compare_bai(a: str, b: str) -> dict:
    """Two BAI indexes of one BAM compared as readers use them: the same bins per reference, each
    bin's chunks equal once sorted and joined where they touch in BGZF blocks, the metadata
    pseudo-bin, the linear index and n_no_coor exactly (equal, the criterion); and whether the files
    are the same bytes (bytes_identical: 5.0.1 writes the bins in htslib's hash-table order)."""
    def norm(ch, meta):
        if meta:
            return list(ch)
        out = []
        for u, v in sorted(ch):
            if out and out[-1][1] >> 16 >= u >> 16:
                out[-1] = (out[-1][0], max(out[-1][1], v))
            else:
                out.append((u, v))
        return out
    ra, na = read_bai(a)
    rb, nb = read_bai(b)
    diffs = []
    if len(ra) != len(rb):
        diffs.append("references: %d and %d" % (len(ra), len(rb)))
    for i, ((ba, la), (bb, lb)) in enumerate(zip(ra, rb)):
        if set(ba) != set(bb):
            diffs.append("reference %d: bins %s" % (i, sorted(set(ba) ^ set(bb))[:5]))
            continue
        for k in sorted(ba):
            if norm(ba[k], k == 37450) != norm(bb[k], k == 37450):
                diffs.append("reference %d: bin %d" % (i, k))
                break
        if la != lb:
            diffs.append("reference %d: linear index" % i)
    if na != nb:
        diffs.append("n_no_coor: %s and %s" % (na, nb))
    with open(a, "rb") as fa, open(b, "rb") as fb:
        same = fa.read() == fb.read()
    return {"equal": not diffs, "differences": diffs[:5], "references": len(ra), "bytes_identical": same}


def index_check(X, step: str, bam: str, W: str, tag: str) -> Optional[dict]:
    """5.0: when the arm's merge wrote the BAM and its index itself (merge_bam_output), its index
    against `samtools index` of the same BAM (compare_bai); None when samtools wrote the index."""
    mj = _json(os.path.join(W, tag + ".merge.json"))
    if (mj.get("bam_output") or {}).get("format") != "bam" or not os.path.exists(bam + ".bai"):
        return None
    ref = os.path.join(W, tag + ".samtools.bai")
    X.R.run(step + " samtools index", X.st("index", "-@", X.threads, bam, ref), [ref], force=True)
    try:
        return compare_bai(bam + ".bai", ref)
    finally:
        if os.path.exists(ref):
            os.remove(ref)


def exactness(X, step: str, full_bam: str, bam: str, full_vcf: str, vcf: str, W: str, tag: str,
              full_digests: Optional[str] = None) -> dict:
    """compare-bam (ordered record sequence) and compare-vcf against the full arm's files; when they
    are gone, the arm's digests against the full arm's (full_digests). Differences are results."""
    rb, rv = os.path.join(W, tag + ".exact_bam.json"), os.path.join(W, tag + ".exact_vcf.json")
    out = {}
    if not os.path.exists(full_bam) and full_digests and os.path.exists(full_digests):
        fd = _json(full_digests)
        ad = digests(X, step, bam, vcf, os.path.join(W, tag + ".digest.json"))
        fb, ab = fd.get("bam") or {}, ad.get("bam") or {}
        fv, av = fd.get("vcf") or {}, ad.get("vcf") or {}
        out.update({"by": "digest", "alignments_identical_in_order": bool(fb.get("ordered")) and fb.get("ordered") == ab.get("ordered"),
                    "alignment_multisets_equal": bool(fb.get("multiset")) and fb.get("multiset") == ab.get("multiset"),
                    "alignment_records": ab.get("records"),
                    "calls_equal_every_field": bool(fv.get("body")) and fv.get("body") == av.get("body"),
                    "call_headers_equal": bool(fv.get("header")) and fv.get("header") == av.get("header"),
                    "call_records": av.get("records")})
        out["exact"] = bool(out["alignments_identical_in_order"] and out["calls_equal_every_field"] and out["call_headers_equal"])
        return _with_index_check(X, step, bam, W, tag, out)
    try:
        X.R.run(step + " compare-bam", X.eng("compare-bam", "--a", full_bam, "--b", bam, "--report", rb, "--threads",
                                             X.engine_threads), [rb], ok=(0, 3))
    except StepError as e:
        out["bam_error"] = str(e)[-2000:]
    try:
        X.R.run(step + " compare-vcf", X.eng("compare-vcf", "--a", full_vcf, "--b", vcf, "--report", rv), [rv], ok=(0, 3))
    except StepError as e:
        out["vcf_error"] = str(e)[-2000:]
    b, v = _json(rb), _json(rv)
    if b and not b.get("identical_in_order") and os.path.exists(full_bam) and os.path.exists(bam):
        # 5.9: compare-bam compares record i with record i, so one extra record shifts every later
        # comparison; diff-reads joins the two files by read name and names the reads that differ
        out["reads"] = diff_reads(X, step, full_bam, bam, W, tag)
    out.update({"by": "comparison", "alignments_identical_in_order": b.get("identical_in_order"),
                "alignment_multisets_equal": b.get("multisets_equal"),
                "alignment_records": b.get("records_a"), "alignment_records_arm": b.get("records_b"),
                "alignment_positions_differing": b.get("positions_differing"),
                "sq_equal": b.get("sq_equal"), "rg_equal": b.get("rg_equal"),
                "alignment_first_difference": b.get("first_difference"),
                "calls_equal_every_field": v.get("bodies_equal"), "call_headers_equal": v.get("headers_equal"),
                "call_records": v.get("records_a"), "call_records_arm": v.get("records_b"),
                "call_first_difference": v.get("first_difference"), "call_concordance": v.get("concordance")})
    out["exact"] = bool(out["alignments_identical_in_order"] and out["sq_equal"] and out["rg_equal"]
                        and out["calls_equal_every_field"] and out["call_headers_equal"])
    return _with_index_check(X, step, bam, W, tag, out)


def diff_reads(X, step: str, full_bam: str, bam: str, W: str, tag: str) -> dict:
    """The reads whose records differ between full recomputation's BAM and an arm's, in any order
    (gl1seq diff-reads, 5.9): their number, the records only one file has, the first names, and
    W/TAG.diff_reads.tsv with the records of up to 10,000 of them. A failure is recorded, not raised:
    the exactness verdict stands without it."""
    rep, lst, tmp = (os.path.join(W, tag + ".diff_reads" + x) for x in (".json", ".tsv", ".tmp"))
    try:
        X.R.run(step + " diff-reads", X.eng("diff-reads", "--a", full_bam, "--b", bam, "--tmp", tmp, "--report", rep,
                                            "--list", lst, "--threads", X.engine_threads), [rep], force=True)
    except StepError as e:
        return {"error": str(e)[-1000:]}
    finally:
        if os.path.isdir(tmp):
            shutil.rmtree(tmp, ignore_errors=True)
    r = _json(rep)
    out = {k: r.get(k) for k in ("reads", "reads_differing", "reads_only_a", "reads_only_b", "records_only_a",
                                 "records_only_b", "listed_reads", "examples", "seconds")}
    out["list"] = lst
    return out


def _with_index_check(X, step: str, bam: str, W: str, tag: str, out: dict) -> dict:
    """The arm's own index against samtools' (index_check), whichever way its records and calls were
    compared with full recomputation (5.0.1: also by digest, when the full arm's files are gone, as
    in an arm run again after an engine fix)."""
    try:
        ic = index_check(X, step, bam, W, tag)
    except (StepError, OSError, ValueError) as e:
        # the check could not run (samtools failed, disk full): recorded, not counted either way
        ic = None
        out["index_check_error"] = str(e)[-500:]
    if ic is not None:
        # the engine's index must be samtools' index: a reader of the BAM sees the same records
        out["index_equals_samtools"] = ic["equal"]
        out["index_differences"] = ic["differences"]
        out["index_bytes_identical"] = ic.get("bytes_identical")
        out["exact"] = bool(out["exact"] and ic["equal"])
    return out


def pair_accuracy(X, step: str, full_bam: str, bam: str, W: str, tag: str, cache: Optional[str] = None) -> dict:
    """Reads whose primary records differ from full recomputation, by kind: a mate mapped in one file
    only, placed elsewhere, FLAG (proper pair, mate strand), mate fields or TLEN only, MAPQ only
    (gl1seq compare-pairs: a hash join on disk, no name sorting; the full arm's side is cached for
    the update's other arms)."""
    rep = os.path.join(W, tag + ".pairs.json")
    tmp = os.path.join(W, tag + ".pairs.tmp")
    a = ["compare-pairs", "--a", full_bam, "--b", bam, "--tmp", tmp, "--report", rep, "--threads", X.threads]
    if cache:
        a += ["--a-cache", cache]
    X.R.run(step + " compare-pairs", X.eng(*a), [rep])
    r = _json(rep)
    return {k: r.get(k) for k in ("format", "reads", "reads_in_both", "kinds", "fraction_differing", "fraction_placement_or_mapping",
                                  "proper_pair_differs", "fraction_proper_pair_differs", "seconds")}


def vcf_order_breaks(path: str, limit: int = 3) -> Tuple[int, List[str]]:
    """Records of a plain VCF out of the order an index needs (5.11.12): a record before the
    furthest position already seen on its sequence, or a sequence whose records come back after
    another's. Returns their number and the first `limit` of them as "SEQ:POS after SEQ:POS"."""
    n, ex = 0, []
    seen, cur, last = set(), None, -1
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b"#") or not line.strip():
                continue
            t = line.split(b"\t", 2)
            if len(t) < 2:
                continue
            seq = t[0].decode(errors="replace")
            try:
                pos = int(t[1])
            except ValueError:
                continue
            if seq != cur:
                if seq in seen:
                    n += 1
                    if len(ex) < limit:
                        ex.append("%s:%d after %s:%d" % (seq, pos, cur, last))
                seen.add(seq)
                cur, last = seq, pos
                continue
            if pos < last:
                n += 1
                if len(ex) < limit:
                    ex.append("%s:%d after %s:%d" % (seq, pos, seq, last))
            else:
                last = pos
    return n, ex


def header_contigs(path: str) -> List[str]:
    """The IDs of a VCF's ##contig lines, in the header's order."""
    out = []
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"#"):
                break
            if line.startswith(b"##contig=<ID="):
                rest = line[len(b"##contig=<ID="):]
                end = min([i for i in (rest.find(b","), rest.find(b">")) if i >= 0] or [len(rest)])
                out.append(rest[:end].decode(errors="replace"))
    return out


ORDER_RULE = ("records ordered by sequence as full recomputation's header lists them (then the sequences only "
              "the arm's header lists, in its order, then any other in the order they first appear) and by "
              "position; records at one position kept in the order the tool wrote them; header and records "
              "as written")


def order_as(reference_vcf: str, vcf: str, out: str, limit: int = 3) -> dict:
    """An arm's calls in the order compare-vcf walks them (5.11.18), for the arms that lift the old
    calls. compare-vcf reads both files together, ranks the sequences by the first file's ##contig
    lines (full recomputation's: the new reference's order), then by the second's, and stops at a
    record that goes back. CrossMap writes its ##contig lines in name order (chr1, chr10, chr11,
    chr11_KI270721v1_random, chr12, ...) and bcftools sort follows a file's own header, so in
    campaign v61's pilot no CrossMap arm on the calls (as written or normalised, four updates) was
    compared record by record: "the VCF records are not sorted by position". Only the comparison's
    copy is ordered; the arm's file, its time and its other evaluations are as before.

    When the arm's file is already in that order it is compared as it is and nothing is written.
    Returns {"path": the file to compare, "reordered", "records", "out_of_order", "examples",
    "rule"}; the caller removes `out` after the comparison."""
    rank = {}
    for c in header_contigs(reference_vcf) + header_contigs(vcf):
        rank.setdefault(c, len(rank))
    later = {}                               # sequences in neither header, by first appearance

    def rank_of(seq: str) -> int:
        r = rank.get(seq)
        if r is None:
            r = later.setdefault(seq, 1_000_000 + len(later))
        return r

    n = bad = unread = 0
    ex: List[str] = []
    top, top_txt = (-1, -1), ""
    with open(vcf, "rb") as f:
        for line in f:
            if line.startswith(b"#") or not line.strip():
                continue
            t = line.split(b"\t", 2)
            try:
                seq, pos = t[0].decode(errors="replace"), int(t[1])
            except (IndexError, ValueError):
                unread += 1
                continue
            n += 1
            k = (rank_of(seq), pos)
            if k < top:
                bad += 1
                if len(ex) < limit:
                    ex.append("%s:%d after %s" % (seq, pos, top_txt))
            else:
                top, top_txt = k, "%s:%d" % (seq, pos)
    res = {"records": n, "out_of_order": bad, "examples": ex, "rule": ORDER_RULE}
    if unread:
        # a line without a sequence and a position: compared as written, so that compare-vcf names it
        return dict(res, path=vcf, reordered=False, unread_lines=unread)
    if not bad:
        return dict(res, path=vcf, reordered=False)
    header, groups = [], {}
    later.clear()
    with open(vcf, "rb") as f:
        for line in f:
            if line.startswith(b"#"):
                header.append(line)
                continue
            if not line.strip():
                continue
            t = line.split(b"\t", 2)
            groups.setdefault(rank_of(t[0].decode(errors="replace")), []).append((int(t[1]), line))
    with open(out + ".tmp", "wb") as f:
        f.writelines(header)
        for r in sorted(groups):
            g = groups[r]
            g.sort(key=lambda x: x[0])               # stable: one position keeps the tool's order
            f.writelines(line for _, line in g)
    os.replace(out + ".tmp", out)
    return dict(res, path=out, reordered=True)


def bgzip_index(X, step: str, vcf: str, gz: Optional[str] = None) -> str:
    """A VCF bgzipped and tabix-indexed for rtg (two steps, one after the other: the index reads
    the finished file)."""
    gz = gz or vcf + ".gz"
    X.R.run(step + " bgzip", X.bt("view", "-Oz", "-o", gz, vcf), [gz])
    X.R.run(step + " tabix", X.bt("index", "-t", "-f", gz), [gz + ".tbi"])
    return gz


_GT_SPLIT = re.compile(r"[/|]")


# ---------------------------------------------------------------------------- 5.11.6: the VCF alphabet
# The third review of the paper. HG002's calls hold a record whose REF carries one of the IUPAC
# ambiguity codes of GRCh38 (chr3:16,902,879, REF TGTGBG): bcftools call copies the reference's
# letters into REF, although the VCF specification (4.2 and 4.3, section 1.6.1) allows only A, C, G,
# T and N there. BCFtools/liftover stopped at that record without output, and bcftools norm -c x
# leaves such a record out without naming it. One policy now holds for every method: records whose
# REF or ALT holds another character are set aside before any lift-over tool reads the calls and
# before any call set is scored, counted and listed with their positions, and the intervals they
# cover are left out of every method's evaluable subset (accuracy_detail). Equality of complete
# records (exactness) still compares the files as written, these records included.
ALPHABET_RULE = ("REF or a literal ALT allele holds a character other than A, C, G, T or N (VCF 4.2 and 4.3 allow "
                 "only these in REF and in a literal ALT allele; symbolic (<...>), breakend (with [ or ], or a single "
                 "breakend such as A. or .A), '*' and '.' alleles are not sequence and are not checked): set aside, "
                 "counted and listed")
_ACGTN = frozenset("ACGTNacgtn")
RTG_POLICY = "5.11.6"            # what rtg_input does to a call set; a copy made under another policy is made again


def literal_allele(a: str) -> bool:
    """Whether an ALT allele is literal sequence (VCF 4.3, section 1.6.1), as opposed to '.', '*', a
    symbolic allele (<DEL>, <*>, or C<ctg1> as VCF 4.1 wrote an assembled insertion), a breakend
    (G]17:198982], ]13:123456]T) or a single breakend (C., .C). 5.11.10, for the paper's fifth review:
    the single breakends were taken for letters before; bcftools call writes none of these forms."""
    return not (a in ("", ".", "*") or "<" in a or "[" in a or "]" in a or a.startswith(".") or a.endswith("."))


def outside_alphabet(ref: str, alt: str) -> bool:
    """Whether a record's REF or one of its literal ALT alleles holds a character other than A, C, G,
    T or N (either case); symbolic, breakend, '*' and '.' alleles are not sequence and pass
    (literal_allele)."""
    if not ref or any(c not in _ACGTN for c in ref):
        return True
    for a in alt.split(","):
        if literal_allele(a) and any(c not in _ACGTN for c in a):
            return True
    return False


class _AlphabetTally:
    """The records set aside by the alphabet rule: their number, a few examples and their spans
    (0-based, end-exclusive REF spans; at most `cap` kept)."""

    def __init__(self, limit: int = 20, cap: int = 100000):
        self.n, self.examples, self.spans, self.limit, self.cap = 0, [], [], limit, cap

    def add(self, t: list) -> None:
        self.n += 1
        pos = int(t[1]) - 1
        if len(self.examples) < self.limit:
            self.examples.append("%s:%s %s>%s" % (t[0], t[1], t[3][:30], t[4][:30]))
        if len(self.spans) < self.cap:
            self.spans.append([t[0], pos, pos + max(1, len(t[3]))])

    def result(self) -> dict:
        return {"records": self.n, "examples": self.examples, "spans": self.spans,
                "spans_complete": self.n <= self.cap, "rule": ALPHABET_RULE}


def alphabet_filter(src: str, dst: Optional[str] = None, limit: int = 20) -> dict:
    """Copy a VCF to `dst` without the records outside the VCF alphabet (only counted when `dst` is
    None), and describe what was set aside: records in and out, examples, spans."""
    tally = _AlphabetTally(limit)
    n_in = 0
    w = open(dst + ".tmp", "w") if dst else None
    try:
        with open(src) as f:
            for line in f:
                if line.startswith("#"):
                    if w:
                        w.write(line)
                    continue
                if not line.strip():
                    continue
                n_in += 1
                t = line.split("\t", 5)
                if len(t) > 4 and outside_alphabet(t[3], t[4]):
                    tally.add(t)
                    continue
                if w:
                    w.write(line)
    finally:
        if w:
            w.close()
    if dst:
        os.replace(dst + ".tmp", dst)
    r = tally.result()
    r.update(records_in=n_in, records_out=n_in - r["records"])
    return r


def _valid_for_rtg(src: str, dst: str) -> dict:
    """Copy a VCF, leaving out records whose genotype names an allele the record does not have.
    CrossMap 0.7.x writes such records: lifting a deletion with two ALT alleles, it shortens REF to
    one base, drops an ALT that now equals REF and keeps the genotype (REF CAA, ALT C,CA, GT 1/2
    becomes REF C, ALT CA, GT 1/2), and rtg refuses the whole file. Every arm's VCF goes through
    this same check; the records left out are counted (they are then calls the arm did not make).
    5.11.6: records outside the VCF alphabet are set aside first, counted and listed apart
    (`outside_alphabet`, ALPHABET_RULE)."""
    kept = left = 0
    examples = []
    tally = _AlphabetTally()
    with open(src) as f, open(dst + ".tmp", "w") as w:
        for line in f:
            if line.startswith("#"):
                w.write(line)
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) > 4 and outside_alphabet(t[3], t[4]):
                tally.add(t)
                continue
            if len(t) > 9:
                n_alt = 0 if t[4] == "." else t[4].count(",") + 1
                bad = False
                for smp in t[9:]:
                    for a in _GT_SPLIT.split(smp.split(":", 1)[0]):
                        if a.isdigit() and int(a) > n_alt:
                            bad = True
                if bad:
                    left += 1
                    if len(examples) < 5:
                        examples.append("\t".join(t[:5] + [t[9]])[:200])
                    continue
            kept += 1
            w.write(line)
    os.replace(dst + ".tmp", dst)
    return {"records_kept": kept, "records_left_out": left, "rule": "genotype names an allele the record does not have",
            "examples": examples, "outside_alphabet": tally.result()}


def _sig(path: str) -> list:
    st = os.stat(path)
    return [path, st.st_size, st.st_mtime_ns]


def _data_lines(path: str) -> int:
    """Data lines of an uncompressed VCF."""
    n = 0
    with open(path, "rb") as f:
        for line in f:
            if line[:1] != b"#" and line.strip():
                n += 1
    return n


def _rewritten(before: str, after: str) -> Optional[int]:
    """Records whose position or alleles differ between a VCF and its normalised copy, counted line
    against line (None when the two do not have the same number of records; a record that the
    normalisation moved past a neighbour counts with that neighbour). Used where bcftools norm does
    not print its own count."""
    def rows(path):
        with open(path, "rb") as f:
            for line in f:
                if line[:1] != b"#" and line.strip():
                    yield line.split(b"\t", 5)[:5]
    n = 0
    a, b = rows(before), rows(after)
    while True:
        x, y = next(a, None), next(b, None)
        if x is None or y is None:
            return n if x is None and y is None else None
        if x != y:
            n += 1


_NORM_LINES = re.compile(r"^Lines\s+([A-Za-z_/]+):\s*([\d/]+)\s*$", re.M)


def norm_summary(text: str) -> Optional[dict]:
    """bcftools norm's own count of what it did, from its last line on standard error
    ("Lines   total/split/joined/realigned/mismatch_removed/dup_removed/skipped: 9/0/0/4/0/0/0";
    the names differ between versions, so they are taken from the line)."""
    m = None
    for m in _NORM_LINES.finditer(text or ""):
        pass
    if m is None:
        return None
    names, nums = m.group(1).split("/"), m.group(2).split("/")
    return {k: int(v) for k, v in zip(names, nums)} if len(names) == len(nums) else None


def rtg_input(X, step: str, vcf: str, fa: Optional[str] = None) -> tuple:
    """An arm's VCF as rtg reads it: checked (_valid_for_rtg), normalised against its reference `fa`
    (5.11.2), bgzipped and indexed, redone whenever the VCF changed. Returns the compressed file and
    the report of the check and the normalisation (written last: its presence means the copy is
    complete).

    The normalisation is `bcftools norm -f FA -c x`: indels left-aligned and every allele trimmed to
    its shortest form; multi-allelic records stay as they are; a record whose REF is not the
    reference's is left out and counted. bcftools call writes an indel with the whole repeat it lies
    in as REF (CAAAAAAA to CAAAAAA where norm writes CA to C), and rtg vcfeval takes two records
    whose REF alleles overlap for variants that cannot both lie on one haplotype. A tool that writes
    trimmed alleles (BCFtools/liftover does) was therefore scored above the very calls it had lifted:
    in campaign v60, lifted calls with 99.96% of full recomputation's alleles had F1 0.9902 against
    the truth where full recomputation's had 0.9886. Every call set now goes through the same
    normalisation, so that equal variants get equal scores however a tool writes them. Without `fa`
    the file is scored as written (the report says which). 5.11.6: before both, records outside the
    VCF alphabet are set aside, counted and listed (ALPHABET_RULE), the same for every call set."""
    gz = vcf + ".rtg.vcf.gz"
    rep = gz + ".check.json"
    r = _json(rep)
    if r.get("source") == _sig(vcf) and bool(r.get("normalised")) == bool(fa) and os.path.exists(gz) and os.path.exists(gz + ".tbi") \
            and (not fa or (r.get("norm") or {}).get("reference") == _sig(fa)) and r.get("policy") == RTG_POLICY:
        return gz, r
    plain = vcf + ".rtg.vcf"
    r = X.R.python(step + " rtg check", lambda: _valid_for_rtg(vcf, plain), [plain], force=True)["result"]
    src = plain
    if fa:
        src = vcf + ".rtg.norm.vcf"
        nstep = step + " rtg norm"
        X.R.run(nstep, X.bt("norm", "--no-version", "-f", fa, "-c", "x", "-Ov", "-o", src, plain), [src], force=True)
        out = _data_lines(src)
        lines = norm_summary(X.R.err_text(nstep))
        r = dict(r, normalised=True,
                 norm={"reference": _sig(fa), "records_in": r.get("records_kept"), "records_out": out,
                       "left_out": (r["records_kept"] - out) if r.get("records_kept") is not None else None,
                       "rule": "bcftools norm -f REFERENCE -c x: indels left-aligned, alleles trimmed; a record whose REF is not the reference's is left out",
                       "lines": lines,
                       # bcftools' own count of the records it rewrote, else counted here
                       "rewritten": lines["realigned"] if lines and "realigned" in lines else _rewritten(plain, src)})
    else:
        r = dict(r, normalised=False)
    # 5.11.12: the index needs every sequence's records together and in order. bcftools norm re-sorts
    # only what it moves within its window (1 kb); a record moved further (in v60, a lifted record
    # moved 61.7 kb back) left a file the index refused, and the call set was not scored. Such a file
    # is sorted here and the records that were out of order are counted; none of v60's other call
    # sets needed it.
    n_out, ex_out = vcf_order_breaks(src)
    made = {plain, src}
    if n_out:
        srt = vcf + ".rtg.sorted.vcf"
        X.R.run(step + " rtg sort", X.bt("sort", "-Ov", "-o", srt, src), [srt], force=True)
        made.add(srt)
        src = srt
        r = dict(r, sorted_for_index={"records_out_of_order": n_out, "examples": ex_out})
    X.R.run(step + " bgzip", X.bt("view", "-Oz", "-o", gz, src), [gz], force=True)
    X.R.run(step + " tabix", X.bt("index", "-t", "-f", gz), [gz + ".tbi"], force=True)
    for p in made:
        os.remove(p)
    r = dict(r, source=_sig(vcf), policy=RTG_POLICY)
    with open(rep + ".tmp", "w") as f:
        json.dump(r, f, indent=1)
    os.replace(rep + ".tmp", rep)
    return gz, r


_SUMMARY = re.compile(r"^\s*(None|[\d.]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s*$")


def vcfeval(X, step: str, baseline_gz: str, calls_gz: str, sdf: str, out_dir: str, bed: Optional[str] = None) -> dict:
    """rtg vcfeval; precision, recall and F1 at the best threshold ("None" row when unthresholded)."""
    rtg = X.C.get("competitors", {}).get("rtg")
    if not rtg:
        return {"skipped": "rtg is not installed"}
    sig = [_sig(baseline_gz), _sig(calls_gz)] + ([_sig(bed)] if bed else [])
    sig_file = out_dir + ".inputs.json"
    stale = _json(sig_file).get("inputs") != json.loads(json.dumps(sig))
    summary = os.path.join(out_dir, "summary.txt")
    if stale or not os.path.exists(summary):
        # rtg vcfeval refuses an output folder that exists: one an interrupted run left, or one whose
        # inputs have changed since, goes first
        if os.path.exists(out_dir):
            import shutil
            shutil.rmtree(out_dir)
        args = [rtg, "vcfeval", "-b", baseline_gz, "-c", calls_gz, "-t", sdf, "-o", out_dir, "--threads", X.threads]
        if bed:
            args += ["--bed-regions", bed]
        X.R.run(step + " vcfeval", args, [summary], force=True)
        with open(sig_file, "w") as f:
            json.dump({"inputs": sig}, f)
    # 5.11.12: otherwise the folder holds rtg's evaluation of these very inputs, and it is read as it
    # is. A run that shares its full arm's folder (E2's replicates of an update whose full arm runs
    # once) evaluates full against full there under a step name of its own: 5.11.0 to 5.11.11 ran rtg
    # again into the existing folder, which rtg refuses, and in campaign v60 that evaluation of the
    # rearrangement's replicates failed.
    res = {}
    with open(os.path.join(out_dir, "summary.txt")) as f:
        for line in f:
            m = _SUMMARY.match(line)
            if m:
                res = {"threshold": m.group(1), "tp_baseline": int(m.group(2)), "tp_call": int(m.group(3)),
                       "fp": int(m.group(4)), "fn": int(m.group(5)), "precision": float(m.group(6)),
                       "recall": float(m.group(7)), "f1": float(m.group(8))}
    return res


def sdf_of(X, fa: str) -> Optional[str]:
    """rtg's SDF of a reference, in the campaign's own work folder. (Beside the FASTA, 4.0 left
    folders that every later campaign's `rtg format` refused to write into, so 4.1's and 5.0's
    evaluations against full and the truth did not run.) A folder of this campaign without its
    step's marker is an interrupted format: it is removed and made again."""
    rtg = X.C.get("competitors", {}).get("rtg")
    if not rtg:
        return None
    name = os.path.basename(os.path.dirname(fa) or fa)
    # one step per reference file (5.11: two old references can lie in one folder)
    step = "ref %s sdf" % (name if os.path.basename(fa) in ("new.fa", "old.fa") else "%s %s" % (name, os.path.basename(fa)))
    sdf = os.path.join(X.C["work"], "sdf", "%s.%s.sdf" % (name, os.path.basename(fa)))
    if X.R.done(step, [sdf]) is None and os.path.isdir(sdf):
        import shutil
        shutil.rmtree(sdf)
    os.makedirs(os.path.dirname(sdf), exist_ok=True)
    X.R.run(step, [rtg, "format", "-o", sdf, fa], [sdf])
    return sdf


# ---------------------------------------------------------------------------- intervals (5.11: accuracy strata)
def bed_read(path: str) -> dict:
    """{sequence: sorted, merged [start, end) intervals} of a BED file (plain or gzip)."""
    import gzip
    by: dict = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.split()
            if len(c) >= 3:
                by.setdefault(c[0], []).append((int(c[1]), int(c[2])))
    return {k: bed_merge(v) for k, v in by.items()}


def bed_merge(v) -> list:
    out: list = []
    for a, b in sorted(v):
        if b <= a:
            continue
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def bed_and(x: dict, y: dict) -> dict:
    """The positions in both interval sets."""
    out = {}
    for nm in x:
        a, b, i, j, r = x[nm], y.get(nm, []), 0, 0, []
        while i < len(a) and j < len(b):
            lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
            if lo < hi:
                r.append([lo, hi])
            if a[i][1] < b[j][1]:
                i += 1
            else:
                j += 1
        if r:
            out[nm] = r
    return out


def bed_minus(x: dict, y: dict) -> dict:
    """The positions of x that are not in y."""
    out = {}
    for nm in x:
        cut, j, r = y.get(nm, []), 0, []
        for a, b in x[nm]:
            while j < len(cut) and cut[j][1] <= a:
                j += 1
            k, p = j, a
            while k < len(cut) and cut[k][0] < b:
                if cut[k][0] > p:
                    r.append([p, cut[k][0]])
                p = max(p, cut[k][1])
                k += 1
            if p < b:
                r.append([p, b])
        if r:
            out[nm] = r
    return out


def bed_write(path: str, by: dict, order=None) -> int:
    """Write an interval set as BED (sequences in `order` when given, else sorted); returns its bases.
    A file that already holds these intervals is left as it is, with its time (5.11.1): an
    evaluation is run again when one of its inputs is a newer file (vcfeval's signature), and the
    stratum lists, written anew at every pass over an update, made every stratum's evaluation of
    every arm run again each time a campaign was resumed."""
    n = 0
    lines = []
    for nm in (order or sorted(by)):
        for a, b in by.get(nm, []):
            lines.append("%s\t%d\t%d\n" % (nm, a, b))
            n += b - a
    text = "".join(lines)
    try:
        with open(path) as f:
            if f.read() == text:
                return n
    except OSError:
        pass
    with open(path + ".tmp", "w") as f:
        f.write(text)
    os.replace(path + ".tmp", path)
    return n


def bed_bases(by: dict) -> int:
    return sum(b - a for v in by.values() for a, b in v)


# ---------------------------------------------------------------------------- lifted calls against full recomputation
def _carries_variant(gt: str) -> bool:
    """Whether a genotype holds an ALT allele (a GT field with any allele index above 0)."""
    return any(a.isdigit() and int(a) > 0 for a in _GT_SPLIT.split(gt))


def _norm_records(path: str, counts: Optional[dict] = None) -> dict:
    """{(sequence, position, REF, ALT): genotype as a sorted allele pair of 0/1/.} of a VCF whose
    multi-allelic records were split (bcftools norm -m -any). 5.11.3: only records whose genotype
    holds the ALT allele count as calls. A lift-over tool carries every old record over; where the
    new reference has the sample's allele, it swaps REF and ALT and writes the genotype 0/0, a
    record that states no variant (rtg vcfeval skips it too). Such records are counted in
    `counts["no_variant_genotype"]` and left out."""
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 5 or t[4] in (".", "<*>"):
                continue
            gt = ""
            if len(t) > 9:
                raw = t[9].split(":", 1)[0]
                if not _carries_variant(raw):
                    if counts is not None:
                        counts["no_variant_genotype"] = counts.get("no_variant_genotype", 0) + 1
                    continue
                gt = "/".join(sorted(_GT_SPLIT.split(raw)))
            out[(t[0], t[1], t[3].upper(), t[4].upper())] = gt
    return out


def count_records(path: Optional[str]) -> Optional[int]:
    """Data lines of a VCF or of CrossMap's .unmap file (None when there is no such file)."""
    if not path or not os.path.exists(path):
        return None
    n = 0
    with open(path, errors="replace") as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                n += 1
    return n


def norm_compare(X, step: str, full_vcf: str, vcf: str, fa: str, W: str, tag: str, rejected: Optional[str] = None) -> dict:
    """A lifted VCF against full recomputation's after both went through the same normalisation
    (bcftools norm: multi-allelic records split, indels left-aligned on the new reference, REF
    checked against it: -c x drops a record whose REF is not the reference's, and such records are
    counted): alleles in both with the same genotype, with another genotype, in one only. A lift-over
    tool is not asked for byte equality here, only for the same variants and genotypes. 5.11.6:
    records outside the VCF alphabet are set aside from both files first and counted
    (`outside_alphabet`), so that norm's REF check leaves out only records whose REF is not the
    reference's."""
    outs = {}
    alpha = {}
    for name, src in (("full", full_vcf), (tag, vcf)):
        side = "full" if name == "full" else "arm"
        ok = os.path.join(W, "%s.alphabet.%s.vcf" % (tag, side))
        alpha[side] = X.R.python("%s alphabet %s" % (step, side), lambda s=src, o=ok: alphabet_filter(s, o), [ok],
                                 force=True)["result"]
        dst = os.path.join(W, "%s.norm.%s.vcf" % (tag, side))
        X.R.run("%s norm %s" % (step, side),
                X.bt("norm", "--no-version", "-f", fa, "-c", "x", "-m", "-any", "-Ov", "-o", dst, ok), [dst], force=True)
        os.remove(ok)
        outs[name] = dst
    ca, cb = {}, {}
    a, b = _norm_records(outs["full"], ca), _norm_records(outs[tag], cb)
    both = set(a) & set(b)
    same = sum(1 for k in both if a[k] == b[k])
    res = {"full_alleles": len(a), "arm_alleles": len(b), "same_allele_same_genotype": same,
           "same_allele_other_genotype": len(both) - same, "only_full": len(a) - len(both), "only_arm": len(b) - len(both),
           "arm_records_before_norm": count_records(vcf), "full_records_before_norm": count_records(full_vcf),
           "rejected_by_tool": count_records(rejected),
           # 5.11.3: records left out of both counts because their genotype states no variant
           "no_variant_genotype": {"full": ca.get("no_variant_genotype", 0), "arm": cb.get("no_variant_genotype", 0)},
           # 5.11.6: records outside the VCF alphabet, set aside from both before the normalisation
           "outside_alphabet": {s: {k: v.get(k) for k in ("records", "examples")} for s, v in alpha.items()},
           "identical": len(a) == len(b) == same}
    for p in outs.values():
        os.remove(p)
    with open(os.path.join(W, tag + ".norm_compare.json"), "w") as f:
        json.dump(res, f, indent=1)
    return res


# ---------------------------------------------------------------------------- 5.11.5: what the scores rest on
# The second review of the paper asked for the records the evaluator cannot assess to be named and
# left out of every method's scores alike, and for the accuracy at the partner loci interval by
# interval and gene by gene. Both are read from the files rtg vcfeval already wrote (tp-baseline,
# fn, tp and fp, the default split output): no evaluation is run again.
VCFEVAL_SETS = (("tp_baseline", "tp-baseline.vcf.gz"), ("fn", "fn.vcf.gz"), ("tp_call", "tp.vcf.gz"), ("fp", "fp.vcf.gz"))


def vcf_records_iter(path: str):
    """(sequence, 0-based start, end, REF, ALT, genotype) of each record of a VCF (plain, gzip or BGZF)."""
    import gzip
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t = line.rstrip("\n").split("\t", 10)
            if len(t) < 5:
                continue
            pos = int(t[1]) - 1
            gt = t[9].split(":", 1)[0] if len(t) > 9 else ""
            yield t[0], pos, pos + max(1, len(t[3])), t[3], t[4], gt


def _covers(by: dict, nm: str, a: int, b: int) -> bool:
    """Whether [a, b) meets an interval of a merged interval set."""
    import bisect
    v = by.get(nm)
    if not v:
        return False
    i = bisect.bisect_right(v, [a, float("inf")]) - 1
    for k in (i, i + 1):
        if 0 <= k < len(v) and v[k][0] < b and a < v[k][1]:
            return True
    return False


def unassessable(self_dir: str, calls: str, pad: int = 10, extra_spans: Optional[list] = None) -> dict:
    """The records rtg vcfeval does not match when a call set is compared with itself (`self_dir`,
    the evaluation of full recomputation's calls against themselves: its fn and fp files), described
    by kind and by whether the record overlaps another record of the call set (`calls`, the file
    that evaluation read), and the interval set they cover, each record's REF span widened by `pad`.
    A score left without these intervals is the score on the records the evaluator can assess, and
    rtg's F1 of the calls against themselves there is 1. 5.11.6: `extra_spans` ([sequence, start,
    end], the records any call set of the update had outside the VCF alphabet) are left out too,
    widened by the same pad, and counted apart."""
    keys = set()
    spans: dict = {}
    ex_keys = set()
    for nm, a, b in (extra_spans or []):
        if (nm, a, b) in ex_keys:
            continue
        ex_keys.add((nm, a, b))
        spans.setdefault(nm, []).append((max(0, a - pad), b + pad))
    kinds = {"snv": 0, "indel": 0, "multiallelic": 0, "other": 0}
    per = {}
    for label, name in (("fn", "fn.vcf.gz"), ("fp", "fp.vcf.gz")):
        p = os.path.join(self_dir, name)
        n = 0
        if os.path.exists(p):
            for nm, a, b, ref, alt, gt in vcf_records_iter(p):
                n += 1
                k = (nm, a, ref, alt)
                if k in keys:
                    continue
                keys.add(k)
                spans.setdefault(nm, []).append((max(0, a - pad), b + pad))
                alts = alt.split(",")
                if len(alts) > 1:
                    kinds["multiallelic"] += 1
                elif len(ref) == 1 and len(alts[0]) == 1:
                    kinds["snv"] += 1
                elif alts[0][:1].isalpha() and ref[:1].isalpha():
                    kinds["indel"] += 1
                else:
                    kinds["other"] += 1
        per[label] = n
    # which of them overlap another record of the call set (two records whose REF spans meet: the
    # caller's SNV and indel records at one locus, which no diploid haplotype pair need explain)
    overl = 0
    if keys and calls and os.path.exists(calls):
        prev = None
        marked = set()
        for nm, a, b, ref, alt, gt in vcf_records_iter(calls):
            k = (nm, a, ref, alt)
            if prev is not None and prev[0] == nm and a < prev[2]:
                for kk in (prev[1], k):
                    if kk in keys:
                        marked.add(kk)
            if prev is None or prev[0] != nm or b > prev[2]:
                prev = (nm, k, b)
        overl = len(marked)
    by = {nm: bed_merge(v) for nm, v in spans.items()}
    return {"records": len(keys), "fn": per.get("fn", 0), "fp": per.get("fp", 0), "by_kind": kinds,
            "overlapping_another_record": overl, "outside_alphabet": len(ex_keys), "pad": pad,
            "intervals": sum(len(v) for v in by.values()), "bases": bed_bases(by), "_by": by}


def vcfeval_counts(out_dir: str, exclude: Optional[dict] = None) -> Optional[dict]:
    """TP (baseline and call side), FN and FP of an rtg vcfeval output folder, counting only the
    records outside `exclude` when given; with precision, recall and F1. None without the files."""
    c = {}
    for key, name in VCFEVAL_SETS:
        p = os.path.join(out_dir, name)
        if not os.path.exists(p):
            return None
        n = 0
        for nm, a, b, ref, alt, gt in vcf_records_iter(p):
            if exclude and _covers(exclude, nm, a, b):
                continue
            n += 1
        c[key] = n
    pr = c["tp_call"] / (c["tp_call"] + c["fp"]) if c["tp_call"] + c["fp"] else None
    se = c["tp_baseline"] / (c["tp_baseline"] + c["fn"]) if c["tp_baseline"] + c["fn"] else None
    c.update(precision=pr, recall=se, f1=(2 * pr * se / (pr + se)) if pr and se else None)
    return c


def per_interval_counts(out_dir: str, intervals: list, exclude: Optional[dict] = None) -> Optional[list]:
    """For each interval (sequence, start, end) the TP (baseline and call side), FN and FP records of
    an rtg vcfeval output folder that lie in it (by a record's first base). None without the files.
    5.11.6: with `exclude` (the evaluable subset's exclusion), each row also counts, under
    "excluded", the records of each kind that lie in it, so that the denominators the exclusion
    removes are seen interval by interval (and gene by gene)."""
    import bisect
    rows = [{"tp_baseline": 0, "fn": 0, "tp_call": 0, "fp": 0} for _ in intervals]
    if exclude is not None:
        for r in rows:
            r["excluded"] = {"tp_baseline": 0, "fn": 0, "tp_call": 0, "fp": 0}
    by: dict = {}
    for i, (nm, a, b) in enumerate(intervals):
        by.setdefault(nm, []).append((a, b, i))
    for v in by.values():
        v.sort()
    starts = {nm: [x[0] for x in v] for nm, v in by.items()}
    for key, name in VCFEVAL_SETS:
        p = os.path.join(out_dir, name)
        if not os.path.exists(p):
            return None
        for nm, a, b, ref, alt, gt in vcf_records_iter(p):
            v = by.get(nm)
            if not v:
                continue
            k = bisect.bisect_right(starts[nm], a) - 1
            while k >= 0 and v[k][0] <= a:
                if a < v[k][1]:
                    rows[v[k][2]][key] += 1
                    if exclude is not None and _covers(exclude, nm, a, b):
                        rows[v[k][2]]["excluded"][key] += 1
                    break
                k -= 1
    for r in rows:
        r["recall"] = r["tp_baseline"] / (r["tp_baseline"] + r["fn"]) if r["tp_baseline"] + r["fn"] else None
        r["precision"] = r["tp_call"] / (r["tp_call"] + r["fp"]) if r["tp_call"] + r["fp"] else None
    return rows


def genes_in(gtf: Optional[str], intervals: list, kinds: tuple = ("protein_coding",)) -> list:
    """For each interval (sequence, start, end) the names of the genes of a GTF (GENCODE) that meet
    it, protein-coding ones by default (all kinds when `kinds` is empty); [] for each without a GTF."""
    import gzip
    out = [[] for _ in intervals]
    if not gtf or not os.path.exists(gtf):
        return out
    by: dict = {}
    for i, (nm, a, b) in enumerate(intervals):
        by.setdefault(nm, []).append((a, b, i))
    opener = gzip.open if gtf.endswith(".gz") else open
    rx = re.compile(r'gene_name "([^"]+)"')
    rt = re.compile(r'gene_type "([^"]+)"')
    with opener(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split("\t", 9)
            if len(t) < 9 or t[2] != "gene" or t[0] not in by:
                continue
            a, b = int(t[3]) - 1, int(t[4])
            if kinds:
                m = rt.search(t[8])
                if not m or m.group(1) not in kinds:
                    continue
            m = rx.search(t[8])
            name = m.group(1) if m else "?"
            for x0, x1, i in by[t[0]]:
                if a < x1 and x0 < b and name not in out[i]:
                    out[i].append(name)
    return out
