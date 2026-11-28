"""What gl1-seq's classifier and minimap2 see of a few read pairs of a campaign update. Read-only.

    python3 -I pair_facts.py                          # the two pairs at the start of chr1, rearrange
    python3 -I pair_facts.py --map                    # also map each pair with minimap2 on both references
    python3 -I pair_facts.py NAME@chr1:9992 ...       # other pairs (a read's name and where one mate lies)

Per pair: its records in the original analysis's BAM; its ordinal (from the names sidecar); for every
gl1-seq arm of the update, whether classify re-mapped it, audited it, and why (reasons.bin); then each
distinct minimizer hash of the pair (the engine's candidates on minimap2's strands: read 1 as given,
read 2 reverse-complemented) with its count in the old and new minimap2 index, whether prep put it in
the zone set B or the moved set M or exempted it (more than max_occ copies in both indexes), and how
many of its copies lie in a moved piece or a zone of either reference.

Light: it reads a few hundred kB of each index (only the buckets these hashes live in), the names
sidecar once (about 1.5 GB for 379 M pairs, sequentially), a few bytes of each classify file, and a
few records of the BAM. --map loads each minimap2 index once (about 7-8 GB of memory each, one
after the other; refused with less memory available) at the lowest CPU and I/O priority.
"""
import argparse
import bisect
import json
import mmap
import os
import shutil
import struct
import subprocess
import sys
import tempfile

DEFAULT_PAIRS = ["A00296:43:HCLHLDSXX:1:1565:7636:28964@chr1:9992", "A00217:77:HFJWFDSXX:4:2610:23095:27430@chr1:9994"]
REASONS = {0: "reused", 1: "reused_vanish", 2: "many_minimizers", 3: "block", 4: "vanish_absent", 5: "vanish_status",
           6: "vanish_moved", 7: "vanish_tie", 8: "vanish_footprint", 9: "moved", 10: "tie", 11: "selected",
           12: "reused_tie_free", 13: "reused_isolated", 14: "vanish_selection", 15: "reused_local", 16: "local_cluster",
           17: "local_standing", 18: "local_duplicate", 19: "local_long_read", 20: "reused_local_footprint",
           22: "local_seam", 24: "deferred", 25: "deferred_cluster", 26: "deferred_standing"}
M64 = (1 << 64) - 1
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def mix64(z):
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def name_fp(name):
    """engine/src/hash.rs name_fp: the names sidecar's 32-bit fingerprint of a read name."""
    h = 0x9E3779B97F4A7C15 ^ len(name)
    n8 = len(name) // 8
    for i in range(n8):
        h = mix64(h ^ int.from_bytes(name[8 * i:8 * i + 8], "little"))
    r = name[8 * n8:]
    if r:
        h = mix64(h ^ int.from_bytes(r + bytes(8 - len(r)), "little") ^ 0xFF00000000000000)
    return mix64(h) >> 32


def revcomp(s):
    return "".join(COMP.get(c, "N") for c in reversed(s.upper()))


# --------------------------------------------------------------------------- minimap2 index
def mmi_header(f):
    b = f.read(24)
    if b[:4] != b"MMI\x02":
        raise SystemExit("not a minimap2 index (MMI\\2)")
    w, k, bb, n_seq, flag = struct.unpack("<5I", b[4:24])
    names, lens = [], []
    for _ in range(n_seq):
        l = f.read(1)[0]
        names.append(f.read(l).decode())
        lens.append(struct.unpack("<I", f.read(4))[0])
    return {"w": w, "k": k, "b": bb, "flag": flag, "names": names, "lens": lens}


def mmi_lookup(path, hashes):
    """{hash: sorted position words (rid << 32 | last base << 1 | strand)}, reading only the buckets
    that hold these hashes (index.c mm_idx_dump's layout; mm_idx_get's lookup)."""
    out = {h: [] for h in hashes}
    with open(path, "rb", buffering=1 << 16) as f:
        hd = mmi_header(f)
        b = hd["b"]
        mask = (1 << b) - 1
        want = {}
        for h in hashes:
            want.setdefault(h & mask, []).append(h)
        for i in range(1 << b):
            n = struct.unpack("<I", f.read(4))[0]
            pos_at = f.tell()
            f.seek(8 * n, 1)
            size = struct.unpack("<I", f.read(4))[0]
            if i not in want:
                f.seek(16 * size, 1)
                continue
            tab = f.read(16 * size)
            end = f.tell()
            keys = {(h >> b) << 1: h for h in want[i]}
            for j in range(size):
                key, val = struct.unpack_from("<QQ", tab, 16 * j)
                h = keys.get(key & ~1)
                if h is None:
                    continue
                if key & 1:
                    out[h] = [val]
                else:
                    off, cnt = val >> 32, val & 0xFFFFFFFF
                    f.seek(pos_at + 8 * off)
                    out[h] = list(struct.unpack("<%dQ" % cnt, f.read(8 * cnt)))
            f.seek(end)
    return out, hd


# --------------------------------------------------------------------------- gl1seq files
class HSetFile:
    """A prep hash set ("GL1HSET1": u32 key bits, u32, u64 count, sorted u64 keys), searched in place."""

    def __init__(self, path):
        self.f = open(path, "rb")
        self.mm = mmap.mmap(self.f.fileno(), 0, access=mmap.ACCESS_READ)
        if self.mm[:8] != b"GL1HSET1":
            raise SystemExit("%s is not a gl1seq hash set" % path)
        n = struct.unpack("<Q", self.mm[16:24])[0]
        self.keys = memoryview(self.mm)[24:24 + 8 * n].cast("Q")

    def __contains__(self, h):
        i = bisect.bisect_left(self.keys, h)
        return i < len(self.keys) and self.keys[i] == h

    def __len__(self):
        return len(self.keys)


def bit_at(path, o):
    with open(path, "rb") as f:
        if f.read(8) != b"GL1BITS1":
            return None
        n = struct.unpack("<Q", f.read(8))[0]
        if o >= n:
            return None
        f.seek(16 + 8 * (o >> 6))
        return (struct.unpack("<Q", f.read(8))[0] >> (o & 63)) & 1


def reason_at(path, o):
    with open(path, "rb") as f:
        if f.read(8) != b"GL1RSNS1":
            return None
        n = struct.unpack("<Q", f.read(8))[0]
        if o >= n:
            return None
        f.seek(16 + o)
        c = f.read(1)[0]
        return "%s (%d)" % (REASONS.get(c, "unknown"), c)


def ordinals(names_path, fps):
    """{fingerprint: [ordinals]} from one pass over the names sidecar ("GL1NAME1", u64, u32 per ordinal)."""
    out = {fp: [] for fp in fps}
    pats = {fp: struct.pack("<I", fp) for fp in fps}
    with open(names_path, "rb") as f:
        if f.read(8) != b"GL1NAME1":
            raise SystemExit("%s is not a names sidecar" % names_path)
        f.read(8)
        base = 0
        chunk = 1 << 26
        while True:
            b = f.read(chunk)
            if not b:
                break
            for fp, p in pats.items():
                i = b.find(p)
                while i >= 0:
                    if i % 4 == 0:
                        out[fp].append((base + i) // 4)
                    i = b.find(p, i + 1)
            base += len(b)
    return out


def widened(iv, k):
    return [(a, b + k - 1) for a, b in iv]


def in_ivs(ivs, x):
    i = bisect.bisect_right(ivs, (x, float("inf"))) - 1
    return i >= 0 and ivs[i][0] <= x < ivs[i][1]


# --------------------------------------------------------------------------- reading the campaign
def sam_records(samtools, bam, region, name):
    r = subprocess.run([samtools, "view", bam, region], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("samtools view %s %s: %s" % (bam, region, r.stderr.strip()[-300:]))
    return [l.split("\t") for l in r.stdout.splitlines() if l.split("\t", 1)[0] == name]


def pair_records(samtools, bam, name, region):
    recs = sam_records(samtools, bam, region, name)
    seen = {tuple(x[:4]) for x in recs}
    for x in list(recs):
        if x[6] == "*":
            continue
        ref = x[2] if x[6] == "=" else x[6]
        for y in sam_records(samtools, bam, "%s:%s-%s" % (ref, x[7], x[7]), name):
            if tuple(y[:4]) not in seen:
                seen.add(tuple(y[:4]))
                recs.append(y)
    return recs


def original_reads(recs):
    reads = {}
    for x in recs:
        flag = int(x[1])
        if flag & 0x900:
            continue
        seg = 1 if flag & 0x40 else 2
        seq = revcomp(x[9]) if flag & 0x10 else x[9]
        reads[seg] = seq
    return reads.get(1), reads.get(2)


def candidates(engine, s1, s2):
    r = subprocess.run([engine, "debug-candidates", "--w", "11", "--k", "21"], input="%s\n%s\n" % (s1, revcomp(s2)),
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("%s debug-candidates: %s" % (engine, r.stderr.strip()[-300:]))
    a, b = (r.stdout.split("\n") + ["", ""])[:2]
    return [int(x) for x in a.split()], [int(x) for x in b.split()]


def mem_available():
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    return 0


def map_pair(minimap2, index, name, s1, s2, sample):
    low = (["nice", "-n", "19"] if shutil.which("nice") else []) + (["ionice", "-c", "3"] if shutil.which("ionice") else [])
    d = tempfile.mkdtemp(prefix="pair_facts.")
    try:
        for i, s in ((1, s1), (2, s2)):
            with open(os.path.join(d, "r%d.fq" % i), "w") as f:
                f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))
        rg = "@RG\\tID:%s\\tSM:%s" % (sample, sample)
        r = subprocess.run(low + [minimap2, "-ax", "sr", "-t", "1", "--secondary=no", "-R", rg, index,
                                  os.path.join(d, "r1.fq"), os.path.join(d, "r2.fq")], capture_output=True, text=True)
        if r.returncode != 0:
            return ["minimap2 failed: " + r.stderr.strip()[-300:]]
        return [l for l in r.stdout.splitlines() if not l.startswith("@")]
    finally:
        shutil.rmtree(d, ignore_errors=True)


def show_rec(x):
    return "\t".join(x[:9] + [x[9][:24] + "..."] + x[11:])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("pairs", nargs="*", default=DEFAULT_PAIRS, help="NAME@REF:POS (a position where one mate lies)")
    ap.add_argument("--config", default="~/gsq/v50.json",
                    help="the campaign's configuration (default ~/gsq/v50.json, the 5.0 campaign's)")
    ap.add_argument("--update", default="rearrange")
    ap.add_argument("--sample")
    ap.add_argument("--map", action="store_true", help="map each pair with minimap2 on the old and the new reference")
    ap.add_argument("--positions", type=int, default=6, help="positions shown per hash and kind")
    a = ap.parse_args()
    with open(os.path.expanduser(a.config)) as f:
        C = json.load(f)
    work = os.path.expanduser(C["work"])
    sample = a.sample or C.get("main_sample", "NA12878")
    T = C["tools"]
    samtools, engine, minimap2 = T["samtools"], T["gl1seq"], T["minimap2"]
    orig = os.path.join(work, sample, "original")
    bam, names_path = os.path.join(orig, sample + ".old.bam"), os.path.join(orig, sample + ".names")
    with open(os.path.expanduser(C["updates_json"])) as f:
        U = json.load(f)
    new_fa = U["updates"][a.update]["new_reference"]
    old_fa = U["updates"][a.update].get("old_reference") or C["old_reference"]
    sfx = C.get("mmi_suffix", ".v4.mmi")
    old_mmi, new_mmi = old_fa + sfx, new_fa + sfx
    upd = os.path.join(work, "updates", a.update)
    with open(os.path.join(upd, "plan.json")) as f:
        plan = json.load(f)
    with open(os.path.join(upd, "prep", "prep.json")) as f:
        prep = json.load(f)
    k = int(plan["k"])
    max_occ = int(prep.get("max_occ", 5000))
    seqs = {s["name"]: s for s in plan["sequences"]}
    ivs = {}
    for nm, s in seqs.items():
        if s.get("changed"):
            ivs[nm] = {key: sorted(widened([tuple(x) for x in s.get(key) or []], k))
                       for key in ("moved_old", "moved_new", "old_zones", "new_zones")}
    B = HSetFile(os.path.join(upd, "prep", "B.hset"))
    M = HSetFile(os.path.join(upd, "prep", "M.hset"))
    wdir = os.path.join(work, sample, a.update)
    arms = sorted(d[:-len(".classify")] for d in os.listdir(wdir) if d.startswith("gl1seq") and d.endswith(".classify"))
    print("update %s: old %s, new %s" % (a.update, old_mmi, new_mmi))
    print("prep: max_occ %d, zone set B %d hashes, moved set M %d hashes, exempt %s" % (max_occ, len(B), len(M), prep.get("exempt_hashes")))
    for nm, d in sorted(ivs.items()):
        print("  %s moved (old): %s" % (nm, [(x, y - k + 1) for x, y in d["moved_old"]][:8]))

    pairs = []
    for p in a.pairs:
        name, _, where = p.partition("@")
        ref, _, pos = where.partition(":")
        pairs.append((name, "%s:%s-%s" % (ref, pos, pos)))
    fps = {name_fp(n.encode()): n for n, _ in pairs}
    print("\nfinding the pairs' ordinals in %s ..." % names_path, flush=True)
    ords = ordinals(names_path, list(fps))

    for name, region in pairs:
        print("\n" + "=" * 100 + "\n%s" % name)
        recs = pair_records(samtools, bam, name, region)
        if not recs:
            print("  no record of this read at %s in %s" % (region, bam))
            continue
        print("  original analysis (old reference):")
        for x in recs:
            print("    " + show_rec(x))
        s1, s2 = original_reads(recs)
        if not s1 or not s2:
            print("  one mate's primary record was not found; skipping the rest")
            continue
        os_ = ords[name_fp(name.encode())]
        print("  ordinal(s) with this name's fingerprint: %s" % os_)
        for o in os_:
            for arm in arms:
                cd = os.path.join(wdir, arm + ".classify")
                rb = bit_at(os.path.join(cd, "remap.bits"), o) if os.path.exists(os.path.join(cd, "remap.bits")) else None
                ab = bit_at(os.path.join(cd, "audit.bits"), o) if os.path.exists(os.path.join(cd, "audit.bits")) else None
                rs = reason_at(os.path.join(cd, "reasons.bin"), o) if os.path.exists(os.path.join(cd, "reasons.bin")) else None
                print("    %-20s ordinal %d: re-mapped %s, audited %s, reason %s" % (arm, o, rb, ab, rs))
        c1, c2 = candidates(engine, s1, s2)
        hs = sorted(set(c1) | set(c2), key=lambda h: (-(c1.count(h) + c2.count(h)), h))
        old_pos, hd_old = mmi_lookup(old_mmi, hs)
        new_pos, hd_new = mmi_lookup(new_mmi, hs)
        print("  minimizer hashes (read 1 as given, read 2 reverse-complemented, as minimap2 sketches them):")
        print("    %-15s %5s %5s %7s %7s %6s %3s %3s %9s %9s %9s %9s" % ("hash", "in r1", "in r2", "old n", "new n", "exempt", "B", "M",
                                                                      "moved old", "moved new", "zone old", "zone new"))
        details = []
        notes = []
        for h in hs:
            po, pn = old_pos[h], new_pos[h]
            exempt = len(po) > max_occ and len(pn) > max_occ

            def where(ps, hd, mk, zk):
                mv, zn = [], []
                for y in ps:
                    nm = hd["names"][y >> 32]
                    last = (y >> 1) & 0x7FFFFFFF
                    d = ivs.get(nm)
                    if d and in_ivs(d[mk], last):
                        mv.append("%s:%d" % (nm, last + 1))
                    if d and in_ivs(d[zk], last):
                        zn.append("%s:%d" % (nm, last + 1))
                return mv, zn
            mo, zo = where(po, hd_old, "moved_old", "old_zones")
            mn, zn = where(pn, hd_new, "moved_new", "new_zones")
            print("    %-15d %5d %5d %7d %7d %6s %3s %3s %9d %9d %9d %9d" % (h, c1.count(h), c2.count(h), len(po), len(pn),
                                                                         "yes" if exempt else "-", "yes" if h in B else "-",
                                                                         "yes" if h in M else "-", len(mo), len(mn), len(zo), len(zn)))
            if mo or mn or zo or zn:
                details.append((h, mo, mn, zo, zn))
            if (mo or mn) and not exempt and h not in M:
                notes.append("%d has copies in a moved piece and is not exempt, but prep left it out of M" % h)
            if (mo or mn) and exempt:
                notes.append("%d has copies in a moved piece but is exempt (over %d copies in both indexes)" % (h, max_occ))
            if (zo or zn) and not exempt and h not in B:
                notes.append("%d has copies in a zone and is not exempt, but prep left it out of B" % h)
            if h in M:
                notes.append("%d is in M: a pair with it is moved under the stationary rule" % h)
        for h, mo, mn, zo, zn in details:
            n = a.positions
            print("    %d (last base of each copy, 1-based): moved old %s; moved new %s; zone old %s; zone new %s" % (h, mo[:n], mn[:n], zo[:n], zn[:n]))
        for x in notes:
            print("  note: " + x)
        if a.map:
            for label, idx in (("old", old_mmi), ("new", new_mmi)):
                need = os.path.getsize(idx) * 1.3 + (2 << 30)
                if mem_available() < need:
                    print("  minimap2 on the %s reference: skipped, %.1f GB available, %.1f GB needed" % (label, mem_available() / 2**30, need / 2**30))
                    continue
                print("  minimap2 on the %s reference:" % label, flush=True)
                for line in map_pair(minimap2, idx, name, s1, s2, sample):
                    print("    " + show_rec(line.split("\t")) if "\t" in line else "    " + line)


if __name__ == "__main__":
    main()
