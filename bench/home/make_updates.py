"""Certificates for the whole-genome reference updates (bench/v4/GO.md), one per changed sequence,
and the new reference FASTA of each update.

Documented updates (5.11): the new reference is a published file, and the update is the difference
between the old reference and that file, sequence by sequence (the same names in the same order,
the same lengths). The difference is checked against the publisher's own list of intervals: every
changed base lies in a listed interval, and every base of a listed interval is N in the new file.
What was compared, the files' SHA-256 and the counts go into the update's record ("documented").
  grc-v2         GRCh38 analysis set -> GIAB's copy with the GRC exclusions masked, second release
                 (the T2T Variants team's 12 intervals: false duplications and contamination)
  grc-v1         the same, first release (NCBI's GRC exclusions); grc-v1+grc-v2 is the second
                 release reached from the first, as a user of the first would have met it
  chm13-maskedY  T2T-CHM13v2.0 -> the analysis set with chrY's pseudoautosomal regions masked
                 (another old reference: WORK_DIR/chm13.fa)

Constructed updates (made here from public data; none is a published reference release):
  major        the 1000 Genomes 30x panel's sites with AF > 0.5 (computed from AC/AN when AF is
               absent), substitutions only ("major-snv", coordinates kept) and with indels ("major",
               coordinates move); a site overlapping the previous one, or whose REF does not match
               the reference, is skipped; the panel is read once (WORK_DIR/panel_af50.tsv.gz)
  rearrange    chr1 (or, in a reference without chr1, its longest sequence): a 200-kb block moved
               30 Mb downstream, a 20-kb deletion and a 5-kb insertion of new sequence (coordinates
               move; positions scale with the sequence when it is shorter than 100 Mb)
  rearrange2   made for rearrange+rearrange2, a move after a move: in the same sequence a 150-kb
               block of the stretch the first update shifted is moved 5 Mb upstream, 10 kb is deleted
               inside the block the first update moved, and 3 kb of new sequence is inserted
  fixitfelix   every interval of FixItFelix's duplicated.bed masked: both members of each of twelve
               pairs, the false copies and the true loci they duplicate. This was the v59 campaign's
               update; it is not a published reference (GIAB and the GRC mask the false copies only)
               and is kept so that v59 can be reproduced. fixitfelix-a (chr21) and fixitfelix-b (the
               rest) are its two halves
  A+B          update B applied to update A's new reference: successive corrections, whose
               certificates take A's sequences as their inputs

Certificates are built sequence by sequence (one canonical tree at a time) with gl1-seq's splice
engine. Each is read back from the file written and verified as a recipient would verify it, holding
nothing but the certificate (the output id it proves, within a raised budget for dense updates);
its size and the build and verification times go into WORK_DIR/updates.json ("stats"). Updates
already listed there are kept, not rebuilt (--force rebuilds the ones named).

Usage: python3 -I make_updates.py DATA_DIR WORK_DIR [UPDATE ...] [--force]
       (default updates: grc-v2 grc-v1 grc-v1+grc-v2 rearrange rearrange+rearrange2 major-snv major)"""
import gzip
import hashlib
import json
import re
import os
import random
import resource
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

from gl1seq import DNA, build  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as CE  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.alphabet import get_profile, normalize  # noqa: E402
from gl1seq.api import verify_certificate  # noqa: E402
from gl1seq.fasta import read_fasta  # noqa: E402

CODE = {"A": 1, "C": 2, "G": 4, "T": 8, "N": 15}
KINDS = ("grc-v1", "grc-v2", "chm13-maskedY", "major", "major-snv", "rearrange", "rearrange2",
         "fixitfelix", "fixitfelix-a", "fixitfelix-b")
DEFAULT = ["grc-v2", "grc-v1", "grc-v1+grc-v2", "rearrange", "rearrange+rearrange2", "major-snv", "major"]
# 5.11: updates whose new reference is a published file. "new": its source in sources.json; "base":
# the source of the old reference (default "reference", GRCh38's analysis set); "manifest": the
# source and file-name ending of the publisher's list of intervals (BED, 0-based starts as bedtools
# reads them); "sequences": the list's rows that this file masks (default all); "optional": built
# from the two FASTA files alone when the list was not fetched
DOCUMENTED = {
    "grc-v1": {"new": "reference_grc_v1", "manifest": ("grc_exclusions_v1", "GRC_exclusions.bed"), "optional": True,
               "what": "GRCh38 no-alt analysis set -> GIAB maskedGRC_exclusions (first release)"},
    "grc-v2": {"new": "reference_grc_v2", "manifest": ("grc_exclusions", "GRC_exclusions_T2Tv2.bed"),
               "what": "GRCh38 no-alt analysis set -> GIAB maskedGRC_exclusions_v2 (false duplications and contamination masked)"},
    "chm13-maskedY": {"base": "chm13", "new": "chm13_maskedY", "manifest": ("chm13_notes", "PAR.bed"), "sequences": ["chrY"],
                      "what": "T2T-CHM13v2.0 -> chm13v2.0_maskedY (chrY's pseudoautosomal regions masked)"},
}
KEEPS_COORDINATES = ("fixitfelix", "fixitfelix-a", "fixitfelix-b", "major-snv") + tuple(DOCUMENTED)
N = 15                                               # the code of N (alphabet DNA)
SPLIT_A = ("chr21",)                                 # fixitfelix-a: these sequences' masks
VERIFY_SYMBOLS, VERIFY_STEPS = 10 ** 10, 10 ** 9


def lock_entries(data, source):
    """The lock's entries of one source that are on disk: [{"url", "path", "sha256", "bytes", ...}]."""
    try:
        with open(os.path.join(data, "sources.lock.json")) as f:
            lock = json.load(f)
    except OSError:
        return []
    return [dict(v, url=u) for u, v in sorted(lock.items()) if v["source"] == source and os.path.exists(v["path"])]


def lock_paths(data, source):
    return [v["path"] for v in lock_entries(data, source)]


def source_file(data, source, ending=""):
    """The one downloaded file of `source` whose name ends in `ending`, as its lock entry."""
    got = [v for v in lock_entries(data, source) if v["path"].endswith(ending)]
    if not got:
        raise SystemExit("no file of source %r%s in %s: python3 -I bench/home/fetch.py %s %s"
                         % (source, " ending in " + ending if ending else "", data, data, source))
    return got[0]


def load_reference(path):
    """(names in file order, {name: codes}); case is dropped (minimap2 ignores soft masking)."""
    names, ref = [], {}
    for nm, raw in read_fasta(path):
        names.append(nm)
        ref[nm] = normalize(raw.upper(), DNA)[0]
    return names, ref


_TABLE = []


def render_fast(codes):
    """Letters of `codes` as bytes (one translate, as gl1seq.alphabet.render without a Python loop)."""
    if not _TABLE:
        t = bytearray(b"N" * 256)
        for i, ch in enumerate(get_profile(DNA).letters):
            t[i] = ord(ch)
        _TABLE.append(bytes(t))
    return bytes(codes).translate(_TABLE[0])


def write_fasta(path, records):
    """FASTA with 80 letters per line, written under a temporary name and renamed when complete."""
    block = 80 * 65536
    with open(path + ".tmp", "wb") as f:
        for name, codes in records:
            f.write(b">" + name.encode() + b"\n")
            t = render_fast(codes)
            for i in range(0, len(t), block):
                b = t[i:i + block]
                f.write(b"\n".join(b[j:j + 80] for j in range(0, len(b), 80)) + b"\n")
    os.replace(path + ".tmp", path)


def certify_pieces(codes, pieces_of):
    tree = build(codes, DNA)
    T = S.Tree.of(tree)
    pieces = pieces_of(T)
    store = dict(tree.objects)
    r = S.splice(store.get, pieces, DNA)
    cert = CE.certify(lambda h: r.objects.get(h) or store.get(h), pieces, r.tree, r.objects)
    _, new = CE.materialize(cert, [codes], max_symbols=VERIFY_SYMBOLS, max_steps=VERIFY_STEPS)
    return cert, new


def verify_file(path):
    """Decode the certificate file and verify it holding nothing else; (valid, seconds, output id)."""
    t0 = time.perf_counter()
    with open(path, "rb") as f:
        raw = f.read()
    pr = BIN.decode(raw, max_bytes=VERIFY_SYMBOLS)
    res = verify_certificate(pr, max_symbols=VERIFY_SYMBOLS, max_steps=VERIFY_STEPS)
    return bool(res.get("valid")), time.perf_counter() - t0, res.get("output")


def pieces_of_edits(edits):
    """Splice pieces for sorted, non-overlapping edits (position, deleted length, inserted codes)."""
    def f(T):
        out, pos = [], 0
        for p, d, ins in edits:
            if p > pos:
                out.append(S.Ref(T, pos, p))
            if ins:
                out.append(S.Lit(bytes(ins)))
            pos = p + d
        out.append(S.Ref(T, pos, T.n))
        return out
    return f


def edits_fixitfelix(data, ref):
    bed = [p for p in lock_paths(data, "fixitfelix") if p.endswith("duplicated.bed")][0]
    by = {}
    with open(bed) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c = line.split()
            by.setdefault(c[0], []).append((int(c[1]), int(c[2])))
    out = {}
    for nm, v in by.items():
        if nm not in ref:
            continue
        merged = []
        for a, b in sorted(v):                       # overlapping or touching intervals become one mask
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[nm] = [(a, b - a, [15] * (b - a)) for a, b in merged]
    return out


def diff_runs(a, b, block=1 << 16):
    """Maximal runs [s, e) of positions where two byte strings of one length differ."""
    if len(a) != len(b):
        raise ValueError("lengths differ")
    runs = []
    if a == b:
        return runs
    for i in range(0, len(a), block):
        x, y = a[i:i + block], b[i:i + block]
        if x == y:
            continue
        j, m = 0, len(x)
        while j < m:
            if x[j] == y[j]:
                j += 1
                continue
            k = j + 1
            while k < m and x[k] != y[k]:
                k += 1
            if runs and runs[-1][1] == i + j:        # a run that crosses a block's edge
                runs[-1][1] = i + k
            else:
                runs.append([i + j, i + k])
            j = k
    return runs


def read_bed(path):
    """{sequence: merged, sorted [start, end) intervals} of a BED file (0-based starts)."""
    by = {}
    with open(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c = line.split()
            by.setdefault(c[0], []).append((int(c[1]), int(c[2])))
    out = {}
    for nm, v in by.items():
        merged = []
        for a, b in sorted(v):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[nm] = merged
    return out


def outside(runs, intervals):
    """How many positions of the sorted runs lie in none of the sorted, merged intervals."""
    n, k = 0, 0
    for s, e in runs:
        x = s
        while k < len(intervals) and intervals[k][1] <= x:
            k += 1
        q = k
        while x < e:
            if q >= len(intervals) or intervals[q][0] >= e:
                n += e - x
                break
            a, b = intervals[q]
            if a > x:
                n += a - x
            x = max(x, b)
            q += 1
    return n


def edits_documented(kind, data, names, base, strict):
    """The edits that turn `base` into the published new reference of a documented update, and the
    record of the comparison. The published file is read sequence by sequence: its names must be
    the base's, in the same order, and its lengths the same (an update that adds, drops, renames or
    resizes a sequence is not one this maker builds). `strict` (the update starts from the old
    reference the publisher started from): a changed base outside the publisher's list, or a
    listed base that is not N in the new file, stops the build."""
    D = DOCUMENTED[kind]
    new = source_file(data, D["new"])
    man = None
    msrc, mend = D["manifest"]
    got = [v for v in lock_entries(data, msrc) if v["path"].endswith(mend)]
    if got:
        man = got[0]
    elif not D.get("optional"):
        source_file(data, msrc, mend)                # stops, naming the fetch command
    listed = read_bed(man["path"]) if man else {}
    applies = set(D.get("sequences") or listed)
    edits, per, seen = {}, {}, []
    tot = {"runs": 0, "bases_changed": 0, "to_N": 0, "from_N": 0, "other": 0, "outside_list": 0, "listed_not_N": 0}
    for i, (nm, raw) in enumerate(read_fasta(new["path"])):
        if i >= len(names) or nm != names[i]:
            raise SystemExit("%s: sequence %d of %s is %r where the old reference has %r: a documented update keeps the "
                             "sequences' names and order" % (kind, i + 1, new["path"], nm, names[i] if i < len(names) else None))
        seen.append(nm)
        b = normalize(raw.upper(), DNA)[0]
        a = base[nm]
        if len(a) != len(b):
            raise SystemExit("%s: %s has %d bases in the old reference and %d in %s: a documented update keeps lengths"
                             % (kind, nm, len(a), len(b), new["path"]))
        runs = diff_runs(a, b)
        iv = listed.get(nm, []) if nm in applies else []
        not_n = sum((y - x) - b.count(bytes([N]), x, y) for x, y in iv if y <= len(b)) + sum(1 for x, y in iv if y > len(b))
        if runs or not_n:
            to_n = sum(b.count(bytes([N]), s, e) for s, e in runs)
            from_n = sum(a.count(bytes([N]), s, e) for s, e in runs)
            changed = sum(e - s for s, e in runs)
            out = outside(runs, iv) if man else 0
            per[nm] = {"runs": len(runs), "bases_changed": changed, "to_N": to_n, "from_N": from_n,
                       "other": changed - to_n - from_n, "outside_list": out, "listed_not_N": not_n,
                       "first": runs[0][0] if runs else None, "last_end": runs[-1][1] if runs else None}
            for k in tot:
                tot[k] += per[nm][k]
        if runs:
            edits[nm] = [(s, e - s, b[s:e]) for s, e in runs]
    if seen != list(names):
        raise SystemExit("%s: %s has %d sequences, the old reference %d" % (kind, new["path"], len(seen), len(names)))
    rec = {"what": D["what"], "new_file": {k: new.get(k) for k in ("url", "sha256", "bytes")},
           "list": ({"url": man["url"], "sha256": man.get("sha256"), "intervals": sum(len(v) for v in listed.values()),
                     "bases": sum(y - x for v in listed.values() for x, y in v),
                     "intervals_applied": sum(len(listed[q]) for q in listed if q in applies),
                     "bases_applied": sum(y - x for q in listed if q in applies for x, y in listed[q]),
                     "sequences_not_in_reference": sorted(q for q in listed if q in applies and q not in base)}
                    if man else None),
           "checked_against_list": bool(man), "strict": bool(strict and man), "difference": tot, "sequences": per}
    if man and strict and (tot["outside_list"] or tot["listed_not_N"] or rec["list"]["sequences_not_in_reference"]):
        raise SystemExit("%s: the published file does not differ from the old reference as its list says: %d changed bases outside "
                         "the listed intervals, %d listed bases not N, listed sequences missing: %s (per sequence: %s)"
                         % (kind, tot["outside_list"], tot["listed_not_N"], rec["list"]["sequences_not_in_reference"],
                            json.dumps({k: v for k, v in per.items() if v["outside_list"] or v["listed_not_N"]})))
    if not edits:
        raise SystemExit("%s: %s equals the old reference" % (kind, new["path"]))
    return edits, rec


_PANEL = {}
_AF = re.compile(r"(?:^|;)AF=([^;]+)")
_AC = re.compile(r"(?:^|;)AC=([^;]+)")
_AN = re.compile(r"(?:^|;)AN=([^;]+)")


def _panel_file(path):
    """The sites of one panel or call-set VCF that the major-allele updates take: FILTER PASS (or
    unset), one ALT, REF and ALT in ACGT, AF > 0.5 (from AC/AN when AF is absent)."""
    out = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 8)
            if c[6] not in ("PASS", "."):
                continue
            r, alt = c[3].upper(), c[4].upper()
            if "," in alt or not set(r + alt) <= set("ACGT"):
                continue
            m = _AF.search(c[7])
            if m:
                af = float(m.group(1))
            else:
                ac, an = _AC.search(c[7]), _AN.search(c[7])
                af = int(ac.group(1)) / max(1, int(an.group(1))) if ac and an else 0.0
            if af > 0.5:
                out.append((c[0], int(c[1]) - 1, r, alt))
    return out


def panel_sites(data, work):
    """The panel's PASS biallelic ACGT sites with AF > 0.5 (from AC/AN when AF is absent), in file
    order: [(sequence, 0-based position, REF, ALT)]. The 3,202-sample files are read once per run, one
    process per file, and the sites are kept in WORK_DIR/panel_af50.tsv.gz under a key made from the
    files' SHA-256, so that a later run reads them from there."""
    if "sites" in _PANEL:
        return _PANEL["sites"]
    with open(os.path.join(data, "sources.lock.json")) as f:
        lock = json.load(f)
    files = sorted((v["path"], v.get("sha256") or "size %d" % os.path.getsize(v["path"]))
                   for v in lock.values() if v["source"] == "panel_sites")
    key = hashlib.sha256(json.dumps([(os.path.basename(p), h) for p, h in files]).encode()).hexdigest()
    cache = os.path.join(work, "panel_af50.tsv.gz")
    sites = []
    if os.path.exists(cache):
        with gzip.open(cache, "rt") as f:
            if f.readline().strip() == "#gsq-panel-af50 key=" + key:
                for line in f:
                    nm, p, r, alt = line.rstrip("\n").split("\t")
                    sites.append((nm, int(p), r, alt))
                _PANEL["sites"] = sites
                return sites
    paths = [p for p, _ in files]
    if len(paths) > 1:                               # one process per file (each a chromosome), in file order
        import multiprocessing
        with multiprocessing.Pool(min(8, len(paths), os.cpu_count() or 1)) as pool:
            for part in pool.map(_panel_file, paths):
                sites += part
    else:
        for path in paths:
            sites += _panel_file(path)
    with gzip.open(cache + ".tmp", "wt") as f:
        f.write("#gsq-panel-af50 key=%s\n" % key)
        f.writelines("%s\t%d\t%s\t%s\n" % x for x in sites)
    os.replace(cache + ".tmp", cache)
    _PANEL["sites"] = sites
    return sites


def edits_major(data, ref, snv_only, work):
    """Edits for the panel's major alleles on the sequences `ref` (substitutions only with
    `snv_only`); a site overlapping the previous one, or whose REF does not match, is skipped."""
    by = {}
    last_end, nm_last = -1, None
    for nm, p, r, alt in panel_sites(data, work):
        if (snv_only and len(r) != len(alt)) or nm not in ref:
            continue
        if nm != nm_last:
            last_end, nm_last = -1, nm
        codes = ref[nm]
        if p <= last_end or codes[p:p + len(r)] != bytes(CODE[x] for x in r):
            continue
        k = 1 if len(r) != len(alt) and r[0] == alt[0] else 0
        by.setdefault(nm, []).append((p + k, len(r) - k, [CODE[x] for x in alt[k:]]))
        last_end = p + len(r) - 1
    return by


def edits_rearrange(ref, seed=1):
    nm = "chr1" if "chr1" in ref else max(ref, key=lambda x: len(ref[x]))
    n = len(ref[nm])
    rng = random.Random(seed)
    a, L, off, cut, gap = rearrange_layout(n)        # a shorter sequence (tests): the same layout, scaled
    b = a + off
    ins = bytes(rng.choice((1, 2, 4, 8)) for _ in range(5000))

    def f(T):
        return [S.Ref(T, 0, a), S.Ref(T, a + L, b), S.Ref(T, a, a + L), S.Ref(T, b, b + cut),
                S.Ref(T, b + cut + gap, b + 4 * cut), S.Lit(ins), S.Ref(T, b + 4 * cut, n)]
    return {nm: f}


def rearrange_layout(n):
    """Where update `rearrange` works in a sequence of n bases: (a, L, off, cut, gap)."""
    if n >= 100_000_000:
        return 50_000_000, 200_000, 30_000_000, 100_000, 20_000
    return n // 5, max(2000, n // 1250), n // 8, max(1000, n // 2500), max(200, n // 12500)


def edits_rearrange2(ref, seed=2):
    """A second rearrangement of the sequence `rearrange` changed (made for rearrange+rearrange2):
    a block of the stretch the first update shifted moved upstream, a deletion inside the block the
    first update moved, and an insertion of new sequence. Positions are the first update's, found
    from the length it left (its 5-kb insertion and its deletion)."""
    nm = "chr1" if "chr1" in ref else max(ref, key=lambda x: len(ref[x]))
    n = len(ref[nm])
    n0 = n - 5000
    for _ in range(8):                               # the length before the first update
        n0 = n - 5000 + rearrange_layout(n0)[4]
    a, L, off, cut, gap = rearrange_layout(n0)
    b = a + off
    rng = random.Random(seed)
    ins = bytes(rng.choice((1, 2, 4, 8)) for _ in range(3000))
    a2, t, L2 = a + off // 3, a + off // 3 - off // 6, 3 * L // 4
    ins_pos, d0, dlen = t - off // 12, b - L // 2, max(100, L // 20)
    if not 0 < ins_pos < t < a2 < a2 + L2 < d0 < d0 + dlen < n:
        raise SystemExit("rearrange2: %s (%d bases) is too short for its layout" % (nm, n))

    def f(T):
        return [S.Ref(T, 0, ins_pos), S.Lit(ins), S.Ref(T, ins_pos, t), S.Ref(T, a2, a2 + L2), S.Ref(T, t, a2),
                S.Ref(T, a2 + L2, d0), S.Ref(T, d0 + dlen, n)]
    return {nm: f}


def per_chromosome(kind, data, base, work):
    if kind in ("fixitfelix", "fixitfelix-a", "fixitfelix-b"):
        e = edits_fixitfelix(data, base)
        if kind == "fixitfelix-a":
            e = {nm: v for nm, v in e.items() if nm in SPLIT_A}
        elif kind == "fixitfelix-b":
            e = {nm: v for nm, v in e.items() if nm not in SPLIT_A}
        return {nm: pieces_of_edits(v) for nm, v in e.items()}
    if kind in ("major", "major-snv"):
        return {nm: pieces_of_edits(e) for nm, e in edits_major(data, base, kind == "major-snv", work).items()}
    if kind == "rearrange":
        return edits_rearrange(base)
    if kind == "rearrange2":
        return edits_rearrange2(base)
    raise SystemExit("unknown update %r (known: %s, and A+B for B applied after A)" % (kind, ", ".join(KINDS)))


def main():
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    force = "--force" in sys.argv[1:]
    if len(args) < 2:
        raise SystemExit(__doc__)
    data, work = args[0], args[1]
    which = args[2:] or list(DEFAULT)
    which = sorted(which, key=lambda u: u.count("+"))   # a base update before the ones built on it
    for u in which:
        for k in u.split("+"):
            if k not in KINDS:
                raise SystemExit("unknown update %r (known: %s, and A+B for B applied after A)" % (k, ", ".join(KINDS)))
    os.makedirs(work, exist_ok=True)
    upath = os.path.join(work, "updates.json")
    known = {"updates": {}}
    if os.path.exists(upath):
        with open(upath) as f:
            known = json.load(f)
    old_fa = os.path.join(work, "old.fa")
    known["old_reference"] = old_fa
    loaded = {}                                      # one old reference in memory at a time: source -> (names, ref, FASTA)

    def old_reference(source):
        """(names, sequences, FASTA) of an old reference: GRCh38's analysis set ("reference", written
        as WORK_DIR/old.fa) or another base (written as WORK_DIR/SOURCE.fa), upper case."""
        if source not in loaded:
            loaded.clear()
            t0 = time.perf_counter()
            names, ref = load_reference(source_file(data, source)["path"])
            fa = old_fa if source == "reference" else os.path.join(work, source + ".fa")
            if not os.path.exists(fa):
                write_fasta(fa, [(nm, ref[nm]) for nm in names])
            known.setdefault("stats", {})["load_%s_s" % source] = time.perf_counter() - t0
            loaded[source] = (names, ref, fa)
        return loaded[source]

    news = {}                                        # new references built in this run, by update

    def base_of(upd):
        """(names, sequences, FASTA) that update `upd` applies to: its old reference, or the result
        of the update before it in a chain."""
        if "+" not in upd:
            return old_reference(DOCUMENTED.get(upd, {}).get("base", "reference"))
        prev = upd.rsplit("+", 1)[0]
        if prev in news:
            return news[prev][0], news[prev][1], known["updates"][prev]["new_reference"]
        if prev not in known["updates"]:
            raise SystemExit("%s needs %s first" % (upd, prev))
        nms, seqs = load_reference(known["updates"][prev]["new_reference"])
        return nms, seqs, known["updates"][prev]["new_reference"]

    for upd in which:
        have = known["updates"].get(upd)
        if have and not force and all(os.path.exists(x) for x in have["certificates"] + [have["new_reference"]]):
            print("have", upd, flush=True)
            continue
        t0 = time.perf_counter()
        names, base, base_fa = base_of(upd)
        kind = upd.rsplit("+", 1)[-1]
        d = os.path.join(work, upd)
        os.makedirs(d, exist_ok=True)
        documented = None
        if kind in DOCUMENTED:
            # checked strictly against the publisher's list when the update starts where the publisher did
            e, documented = edits_documented(kind, data, names, base, strict="+" not in upd)
            per = {nm: pieces_of_edits(v) for nm, v in e.items()}
            print(upd, "differs from its old reference in %d runs, %d bases (%d to N, %d from N, %d other)%s" % (
                documented["difference"]["runs"], documented["difference"]["bases_changed"], documented["difference"]["to_N"],
                documented["difference"]["from_N"], documented["difference"]["other"],
                "; inside the publisher's list" if documented["strict"] else ""), flush=True)
        else:
            per = per_chromosome(kind, data, base, work)
        new = dict(base)
        certs, stats = [], {"chromosomes": {}}
        for nm, pieces_of in sorted(per.items()):
            tb = time.perf_counter()
            cert, codes = certify_pieces(base[nm], pieces_of)
            path = os.path.join(d, nm + ".gsq")
            with open(path + ".tmp", "wb") as f:
                f.write(BIN.encode_certificate_compact(cert))
            os.replace(path + ".tmp", path)
            build_s = time.perf_counter() - tb
            ok, verify_s, out_id = verify_file(path)
            if not ok:
                raise SystemExit("the certificate %s does not verify" % path)
            new[nm] = codes
            certs.append(path)
            stats["chromosomes"][nm] = {"bytes": os.path.getsize(path), "build_s": build_s, "verify_s": verify_s,
                                        "old_length": len(base[nm]), "new_length": len(codes), "output": out_id}
            print(upd, nm, len(codes), "%d bytes, built in %.1f s, verified in %.2f s"
                  % (os.path.getsize(path), build_s, verify_s), flush=True)
        write_fasta(os.path.join(d, "new.fa"), [(nm, new[nm]) for nm in names])
        news[upd] = (names, new)
        c = stats["chromosomes"].values()
        stats.update({"certificates": len(certs), "bytes": sum(x["bytes"] for x in c),
                      "build_s": sum(x["build_s"] for x in c), "verify_s": sum(x["verify_s"] for x in c),
                      "seconds": time.perf_counter() - t0,
                      "coordinates_kept": all(x["old_length"] == x["new_length"] for x in c) and kind in KEEPS_COORDINATES,
                      "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024})
        entry = {"certificates": certs, "new_reference": os.path.join(d, "new.fa"), "stats": stats, "kind": kind,
                 "made": time.strftime("%Y-%m-%dT%H:%M:%S")}
        if documented:
            # the new reference written here equals the published file (upper case, 80 letters a line):
            # the certificates' outputs were materialised from the old sequences and the difference
            entry["documented"] = documented
        if base_fa != old_fa:
            entry["old_reference"] = base_fa
        if "+" in upd:
            entry["after"] = upd.rsplit("+", 1)[0]
        known["updates"][upd] = entry
        with open(upath + ".tmp", "w") as f:            # after every update: hours of work are not lost
            json.dump(known, f, indent=1)
        os.replace(upath + ".tmp", upath)
        if len(news) > 1:                            # keep only what a later update may build on
            for k in list(news):
                if not any(w.startswith(k + "+") for w in which):
                    news.pop(k)
    if not os.path.exists(old_fa):                   # the campaign's old reference, whatever was built
        old_reference("reference")
    with open(upath + ".tmp", "w") as f:
        json.dump(known, f, indent=1)
    os.replace(upath + ".tmp", upath)
    print("wrote", upath)


if __name__ == "__main__":
    main()
