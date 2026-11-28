"""A stand-in campaign on one chromosome (bench/v4): every stage of campaign.py on a small reference,
for testing the orchestrator, the engine and every arm before a machine spends days on the real one.

    python3 -I bench/v4/standin.py --work DIR --old chr21.fa --reads R1.fq R2.fq --tools tools.json
        [--truth-from CALLS.vcf]

It builds what the real campaign downloads, in the same layout (DIR/data/data with a
sources.lock.json, as bench/home/fetch.py leaves it), so that bench/home/make_updates.py and the
campaign run on it unchanged:

  reference          chr21 and a 100-kb contig that copies part of it with 1% of its bases changed
                     (a false duplication carried as an unplaced contig)
  reference_grc_v2   that reference with a list of intervals masked, as GIAB's second masked GRCh38:
                     the five chr21 rows of the real list, and the contig from its second base on
  reference_grc_v1   an earlier list: two of those rows and one interval the second list leaves alone
  chm13 / maskedY    "another assembly" (the chromosome with scattered substitutions and indels, and
                     a chrY that carries a 300-kb copy of part of it) and the same with that copy
                     masked, as the pseudoautosomal regions of CHM13's chrY are
  fixitfelix         duplicated.bed with the true loci and the masked copies on chr21
  reads:SIMH         a read set as two plain gzip FASTQ files (two members each) with Illumina-style
                     comments in the read names, as a published FASTQ pair is
  truth_SIM          with --truth-from: a truth set made from a call set (QUAL >= 50) and regions

Then the updates (make_updates.py: the documented ones, the rearrangement and the second one after
it), two constructed updates that stand for the major-allele ones (scattered indels, sparse
substitutions), the reads, and the configuration DIR/standin.json. Tools are given as JSON
(samtools, bcftools, bcftools_gsq, minimap2, minimap2_ht, minimap2_ht5, minimap2_ht3, gl1seq, python,
wgsim, pythonpath; crossmap, crossmap_python, crossmap_sys_path, leviosam2, rtg; bcftools_liftover).
"""
import argparse
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "bench", "home"))

import make_updates as MU  # noqa: E402
from gl1seq import binary as BIN  # noqa: E402

# the chr21 rows of GIAB's GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed (false duplications)
T2T_CHR21 = [(5010000, 5166246), (5966593, 6161371), (6427258, 6580181), (6789085, 6934219), (7743700, 7865746)]
# the chr21 true loci of FixItFelix's duplicated.bed (the partners the masked copies' reads move to)
TRUE_CHR21 = [(13654083, 13799318), (34382940, 34492415), (43043888, 43173753), (43376745, 43571434), (44113420, 44252890)]
CONTIG, CONTIG_FROM, CONTIG_LEN = "chrUn_KI_dup", 30_000_000, 100_000


def bgzf_compress(src: str, dst: str) -> None:
    """Write src as BGZF (blocks of at most 65,280 input bytes, each a gzip member with the BC extra
    field, then the end-of-file block), as the cohort's FASTQ files are; standard library only."""
    import struct
    import zlib
    with open(src, "rb") as f, open(dst + ".tmp", "wb") as w:
        while True:
            data = f.read(65280)
            if not data:
                break
            c = zlib.compressobj(6, zlib.DEFLATED, -15)
            body = c.compress(data) + c.flush()
            w.write(struct.pack("<4BI2BH2BHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(body) + 25))
            w.write(body)
            w.write(struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data)))
        w.write(bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
    os.replace(dst + ".tmp", dst)


def build_update(name, base, nm, pieces_of, out_dir, names):
    """One constructed update of sequence `nm` (the other sequences unchanged): certificate, new FASTA."""
    os.makedirs(out_dir, exist_ok=True)
    cert, codes = MU.certify_pieces(base[nm], pieces_of)
    path = os.path.join(out_dir, nm + ".gsq")
    with open(path, "wb") as f:
        f.write(BIN.encode_certificate_compact(cert))
    ok, _, _ = MU.verify_file(path)
    if not ok:
        raise SystemExit("certificate %s does not verify" % path)
    fa = os.path.join(out_dir, "new.fa")
    MU.write_fasta(fa, [(n, codes if n == nm else base[n]) for n in names])
    print("built", name, len(codes), os.path.getsize(path), "bytes", flush=True)
    return {"certificates": [path], "new_reference": fa, "kind": name}


class Downloads:
    """DIR/data/data as fetch.py leaves it: each file in its own folder, listed in sources.lock.json."""

    def __init__(self, folder):
        self.folder = folder
        os.makedirs(folder, exist_ok=True)
        self.lock_path = os.path.join(folder, "sources.lock.json")
        self.lock = {}
        if os.path.exists(self.lock_path):
            with open(self.lock_path) as f:
                self.lock = json.load(f)

    def have(self, source, sample=None):
        return [v["path"] for v in self.lock.values() if v["source"] == source and v.get("sample") == sample and os.path.exists(v["path"])]

    def add(self, source, name, write, sample=None):
        """Register DIR/SOURCE_k/NAME, made by write(path), unless the lock already has it."""
        url = "standin://%s/%s%s" % (source, (sample + "/") if sample else "", name)
        if url in self.lock and os.path.exists(self.lock[url]["path"]):
            return self.lock[url]["path"]
        d = os.path.join(self.folder, "%s%s_%d" % (source, ("_" + sample) if sample else "", len(self.lock)))
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, name)
        write(path)
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 22), b""):
                h.update(chunk)
        self.lock[url] = {"path": path, "sha256": h.hexdigest(), "bytes": os.path.getsize(path), "source": source,
                          "sample": sample, "fetched": time.strftime("%Y-%m-%dT%H:%M:%S")}
        with open(self.lock_path, "w") as f:
            json.dump(self.lock, f, indent=1)
        return path


def write_fasta_gz(path, records):
    """A FASTA as a published one is: gzip, 60 letters a line, mixed case in places."""
    with gzip.open(path, "wt", compresslevel=3) as f:
        for name, codes in records:
            f.write(">%s  AC:standin  LN:%d\n" % (name, len(codes)))
            t = MU.render_fast(codes).decode()
            t = t[:5_200_000] + t[5_200_000:5_300_000].lower() + t[5_300_000:]      # soft-masked letters, as in the analysis set
            for i in range(0, len(t), 60 * 20000):
                b = t[i:i + 60 * 20000]
                f.write("\n".join(b[j:j + 60] for j in range(0, len(b), 60)) + "\n")


def masked(codes, intervals):
    b = bytearray(codes)
    for x, y in intervals:
        b[x:y] = bytes([15]) * (min(y, len(b)) - x)
    return bytes(b)


def airlift_tools(T: dict) -> dict:
    """5.11.7: AirLift's programs as the tools file gives them, else the stand-ins of
    standin_airlift.py (run by crossmap_python, the Python that imports pysam with pythonpath)."""
    py = shutil.which(T.get("crossmap_python") or "python3") or T.get("crossmap_python") or "python3"
    emu = [py, "-I", os.path.join(HERE, "standin_airlift.py")] + (["--sys-path", T["pythonpath"]] if T.get("pythonpath") else [])
    return {"fastremap": T.get("fastremap") or emu + ["FastRemap"], "bwa": T.get("bwa") or emu + ["bwa"],
            "seqtk": T.get("seqtk") or emu + ["seqtk"]}


def write_text(text):
    def w(path):
        with open(path, "w") as f:
            f.write(text)
    return w


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--work", required=True)
    ap.add_argument("--old", required=True, help="a FASTA whose first sequence is the chromosome (GRCh38 chr21)")
    ap.add_argument("--reads", nargs=2, required=True)
    ap.add_argument("--tools", required=True)
    ap.add_argument("--truth-from", help="a VCF of calls on the old reference: records of QUAL >= 50 become truth_SIM")
    ap.add_argument("--fraction", type=float, default=1.0, help="the main sample: this keyed fraction of the reads given")
    a = ap.parse_args()
    W = os.path.abspath(a.work)
    home, data = os.path.join(W, "home"), os.path.join(W, "data")
    ref = os.path.join(home, "ref")
    os.makedirs(ref, exist_ok=True)
    os.makedirs(os.path.join(data, "reads"), exist_ok=True)
    with open(a.tools) as f:
        T = json.load(f)
    D = Downloads(os.path.join(data, "data"))
    rng = random.Random(60)

    # ---------------------------------------------------------------- the published files
    chrom = None

    def chromosome():
        nonlocal chrom
        if chrom is None:
            names, base = MU.load_reference(a.old)
            chrom = base[names[0]]
        return chrom

    def contig():
        r = random.Random(61)
        c = bytearray(chromosome()[CONTIG_FROM:CONTIG_FROM + CONTIG_LEN])
        for i in r.sample(range(len(c)), len(c) // 100):
            if c[i] in (1, 2, 4, 8):
                c[i] = r.choice([x for x in (1, 2, 4, 8) if x != c[i]])
        return bytes(c)

    v2 = {"chr21": T2T_CHR21, CONTIG: [(1, CONTIG_LEN)]}
    v1 = {"chr21": T2T_CHR21[:2] + [(8_000_000, 8_010_000)]}
    bed = lambda by: "".join("%s\t%d\t%d\n" % (n, x, y) for n in by for x, y in by[n])  # noqa: E731
    if not D.have("reference"):
        D.add("reference", "standin_GRCh38_no_alt_analysis_set.fna.gz",
              lambda p: write_fasta_gz(p, [("chr21", chromosome()), (CONTIG, contig())]))
    if not D.have("reference_grc_v2"):
        D.add("reference_grc_v2", "standin_maskedGRC_exclusions_v2.fasta.gz",
              lambda p: write_fasta_gz(p, [("chr21", masked(chromosome(), v2["chr21"])), (CONTIG, masked(contig(), v2[CONTIG]))]))
    if not D.have("reference_grc_v1"):
        D.add("reference_grc_v1", "standin_maskedGRC_exclusions.fasta.gz",
              lambda p: write_fasta_gz(p, [("chr21", masked(chromosome(), v1["chr21"])), (CONTIG, contig())]))
    D.add("grc_exclusions", "standin_GRC_exclusions_T2Tv2.bed", write_text(bed(v2)))
    D.add("grc_exclusions", "README_standin.md.txt", write_text("stand-in for GIAB's README_GIAB_Mapping_References\n"))
    D.add("grc_exclusions_v1", "standin_GRC_exclusions.bed", write_text(bed(v1)))
    # as FixItFelix's own file is written: the columns separated by spaces, not tabs (5.11.1: the
    # engine's reader takes tabs only, and with a tab-separated stand-in the wide arm's failure on
    # the real file was first seen on the campaign machine)
    D.add("fixitfelix", "duplicated.bed",
          write_text(bed({"chr21": TRUE_CHR21 + [(CONTIG_FROM, CONTIG_FROM + CONTIG_LEN)] + [(x + 1000, y - 1000) for x, y in T2T_CHR21]})
                     .replace("\t", " ")))

    def other_assembly():
        """The chromosome as another assembly has it: a substitution every few kb, an indel every
        few hundred kb; and a chrY carrying a copy of 300 kb of it between new sequence."""
        r = random.Random(62)
        src = chromosome()
        out, pos = [], 0
        for p in sorted(r.sample(range(5_100_000, len(src) - 100_000), 9000)):
            if p < pos or src[p] not in (1, 2, 4, 8):
                continue
            out.append(src[pos:p])
            k = r.random()
            if k < 0.97:
                out.append(bytes([r.choice([x for x in (1, 2, 4, 8) if x != src[p]])]))
                pos = p + 1
            elif k < 0.985:
                pos = p + r.randint(1, 20)                      # a deletion
            else:
                out.append(bytes(r.choice((1, 2, 4, 8)) for _ in range(r.randint(1, 20))))
                pos = p
        out.append(src[pos:])
        y = bytes(r.choice((1, 2, 4, 8)) for _ in range(50_000)) + src[20_000_000:20_300_000] \
            + bytes(r.choice((1, 2, 4, 8)) for _ in range(50_000))
        return b"".join(out), y

    if not D.have("chm13") or not D.have("chm13_maskedY"):
        c21, cy = other_assembly()
        D.add("chm13", "standin_chm13v2.0.fa.gz", lambda p: write_fasta_gz(p, [("chr21", c21), ("chrY", cy)]))
        D.add("chm13_maskedY", "standin_chm13v2.0_maskedY.fa.gz",
              lambda p: write_fasta_gz(p, [("chr21", c21), ("chrY", masked(cy, [(50_000, 350_000)]))]))
    D.add("chm13_notes", "standin_chm13v2.0_PAR.bed", write_text("chrX\t0\t1000\nchrY\t50000\t350000\n"))
    D.add("chm13_notes", "README.txt", write_text("stand-in for the CHM13 analysis set's README\n"))

    # ---------------------------------------------------------------- the updates
    which = ["grc-v2", "grc-v1", "grc-v1+grc-v2", "rearrange", "rearrange+rearrange2", "chm13-maskedY"]
    argv = sys.argv
    sys.argv = ["make_updates.py", D.folder, ref] + which
    try:
        MU.main()
    finally:
        sys.argv = argv
    upath = os.path.join(ref, "updates.json")
    with open(upath) as f:
        U = json.load(f)
    old_fa = U["old_reference"]

    def have(u):
        e = U["updates"].get(u)
        return e and all(os.path.exists(x) for x in e["certificates"] + [e["new_reference"]])

    if not have("indels") or not have("snvs"):
        names, base = MU.load_reference(old_fa)
        n = len(base["chr21"])
        if not have("indels"):
            edits, last = [], -1
            for p in sorted(rng.sample(range(1_000_000, n - 1_000_000), 300)):
                if p <= last + 100 or 15 in base["chr21"][p:p + 40]:
                    continue
                if rng.random() < 0.5:
                    d = rng.randint(1, 30)
                    edits.append((p, d, []))
                    last = p + d
                else:
                    edits.append((p, 0, [rng.choice((1, 2, 4, 8)) for _ in range(rng.randint(1, 30))]))
                    last = p
            U["updates"]["indels"] = build_update("indels", base, "chr21", MU.pieces_of_edits(edits), os.path.join(ref, "indels"), names)
        if not have("snvs"):
            edits = []
            for p in sorted(rng.sample(range(1_000_000, n - 1_000_000), 300)):
                c = base["chr21"][p]
                if c in (1, 2, 4, 8):
                    edits.append((p, 1, [rng.choice([x for x in (1, 2, 4, 8) if x != c])]))
            U["updates"]["snvs"] = build_update("snvs", base, "chr21", MU.pieces_of_edits(edits), os.path.join(ref, "snvs"), names)
        with open(upath, "w") as f:
            json.dump(U, f, indent=1)

    # ---------------------------------------------------------------- the reads
    eng = T["gl1seq"]
    r1, r2 = os.path.join(data, "reads", "SIM_1.fq"), os.path.join(data, "reads", "SIM_2.fq")
    if not (os.path.exists(r1) and os.path.exists(r2)):
        if a.fraction >= 1:
            shutil.copy(a.reads[0], r1)
            shutil.copy(a.reads[1], r2)
        else:
            subprocess.run([eng, "fastq-sample", "--r1", a.reads[0], "--r2", a.reads[1], "--fraction", str(a.fraction),
                            "--key", "5354414e44494e", "--out1", r1, "--out2", r2, "--threads", "2"], check=True)
    # SIM2: a cohort sample whose FASTQ files are already there (as after an earlier campaign)
    c1, c2 = os.path.join(data, "reads", "SIM2_1.fq.gz"), os.path.join(data, "reads", "SIM2_2.fq.gz")
    if not (os.path.exists(c1) and os.path.exists(c2)):
        t1, t2 = c1[:-3], c2[:-3]
        subprocess.run([eng, "fastq-sample", "--r1", r1, "--r2", r2, "--fraction", "0.3", "--key", "53494d32",
                        "--out1", t1, "--out2", t2, "--threads", "2"], check=True)
        for t, c in ((t1, c1), (t2, c2)):
            bgzf_compress(t, c)
            os.remove(t)
    # SIMH: a cohort sample that comes as a published FASTQ pair: plain gzip in two members, names
    # with a comment and no /1 /2
    if len(D.have("reads", "SIMH")) < 2:
        t1, t2 = os.path.join(data, "reads", "SIMH.tmp_1.fq"), os.path.join(data, "reads", "SIMH.tmp_2.fq")
        subprocess.run([eng, "fastq-sample", "--r1", r1, "--r2", r2, "--fraction", "0.4", "--key", "53494d48",
                        "--out1", t1, "--out2", t2, "--threads", "2"], check=True)

        def published(src, mate):
            def w(path):
                with open(src) as f:
                    lines = f.readlines()
                for i in range(0, len(lines), 4):
                    nm = lines[i].split()[0]
                    if nm.endswith(("/1", "/2")):
                        nm = nm[:-2]
                    lines[i] = "%s %d:N:0:ACGTACGT+TGCATGCA\n" % (nm, mate)
                half = (len(lines) // 8) * 4
                with open(path, "wb") as g:
                    for part in (lines[:half], lines[half:]):          # two gzip members
                        g.write(gzip.compress("".join(part).encode(), 4))
            return w
        D.add("reads", "SIMH.novaseq.pcr-free.30x.R1.fastq.gz", published(t1, 1), sample="SIMH")
        D.add("reads", "SIMH.novaseq.pcr-free.30x.R2.fastq.gz", published(t2, 2), sample="SIMH")
        os.remove(t1)
        os.remove(t2)

    # ---------------------------------------------------------------- a truth set from a call set
    truth = {}
    if a.truth_from:
        def tv(path):
            with open(a.truth_from) as f, gzip.open(path, "wt") as g:
                for line in f:
                    if line.startswith("#"):
                        g.write(line)
                        continue
                    t = line.split("\t", 6)
                    if t[5] != "." and float(t[5]) >= 50:
                        g.write(line)
        D.add("truth_SIM", "SIM_truth.vcf.gz", tv)
        D.add("truth_SIM", "SIM_truth.bed", write_text("chr21\t5010000\t46600000\n%s\t0\t%d\n" % (CONTIG, CONTIG_LEN)))
        D.add("truth_SIM_CMRG", "SIM_cmrg.vcf.gz", tv)
        D.add("truth_SIM_CMRG", "SIM_cmrg.bed", write_text(bed({"chr21": [(x - 20000, y + 20000) for x, y in TRUE_CHR21[2:4]]})))
        truth = {"truth": {"SIM": "truth_SIM", "SIMH": "truth_SIM"}, "truth_extra": {"SIMH": {"CMRG": "truth_SIM_CMRG"}, "SIM": {"CMRG": "truth_SIM_CMRG"}}}

    # ---------------------------------------------------------------- the configuration
    C = {"root": ROOT, "home": home, "data": data, "work": os.path.join(W, "v4"), "sort_tmp": os.path.join(W, "sorttmp"), "campaign": "standin",
         "threads": 2, "sort_mem_total_mb": 800, "standalone_sort_mem_total_mb": 800, "crossmap_sort_mem": "200M",
         "tools": {k: T[k] for k in ("samtools", "bcftools", "bcftools_gsq", "minimap2", "minimap2_ht3", "minimap2_ht", "minimap2_ht5",
                                     "bcftools_liftover", "bcftools_plugins", "gl1seq", "python", "wgsim") if T.get(k)},
         "pythonpath": T.get("pythonpath", ""),
         "competitors": dict({"crossmap": T.get("crossmap", ""), "crossmap_python": T.get("crossmap_python", ""),
                              "crossmap_sys_path": T.get("crossmap_sys_path", ""), "leviosam2": T.get("leviosam2", ""),
                              "rtg": T.get("rtg", "")}, **airlift_tools(T)),
         "old_reference": old_fa, "updates_json": upath,
         "e1_updates": ["grc-v2", "rearrange", "snvs", "indels"], "headline_update": "grc-v2",
         "zone_variants": ["block", "vanish", "local8"], "reach_ablation": True,
         "moving_rules": ["stationary", "tie-free"],
         "e6_chain": ["grc-v1", "grc-v1+grc-v2"], "moves_chain": ["rearrange", "rearrange+rearrange2"], "moves_fraction": 0.4,
         "e11": {"update": "chm13-maskedY", "fraction": 0.5},
         "competitor_arms": ["leviosam2", "crossmap_bam", "crossmap_vcf", "bcftools_liftover", "region_remap", "region_remap_wide"],
         "partner_beds": {"grc-v2": "fixitfelix:duplicated.bed", "grc-v1": "fixitfelix:duplicated.bed", "grc-v1+grc-v2": "fixitfelix:duplicated.bed"},
         "region_remap_wide_pad": 5000,
         "samples": {"SIM": [r1, r2]}, "main_sample": "SIM", "cohort": ["SIMH", "SIM2"], "cohort_updates": ["grc-v2"],
         "read_sources": {"SIMH": "reads"},
         "cohort_arms": {"SIMH": ["full", "gl1seq", "crossmap_vcf", "bcftools_liftover", "region_remap", "region_remap_wide"]},
         "truth": truth.get("truth", {}), "truth_extra": truth.get("truth_extra", {}),
         "replicates": 2, "replicate_full_update": "grc-v2", "coverage_fractions": [0.5], "thread_counts": [1, 2],
         "thread_fraction": 0.3, "e10_updates": ["grc-v2"], "planner_pairs": 100000, "planner_fraction": 0.2, "pilot_fraction": 0.2,
         "dense_cutoff": 0.5, "planner_threshold": 0.85, "scaling_update": "grc-v2",
         "audit_fraction": 0.01, "audit_vanish_fraction": 0.05, "call_audit_fraction": 0.1,
         "audit_key": "00112233445566778899aabbccddeeff", "min_free_gb_work": 3, "min_free_gb_sort_tmp": 1,
         "tiles_mean": 25000, "call_batch": True, "stream_calls": True, "zone_rule": "local", "merge_bam_output": True,
         "window": 2000, "pad": 1000, "keep_bams": False, "merge_out_format": "raw",
         "call_reach": True, "reads_check": True, "e7_seeds": 3, "e7_targeted_seeds": 1, "smoke_seeds": 1,
         "smoke_length": 400000, "smoke_pairs": 12000, "e7_length": 600000, "e7_pairs": 20000,
         "call_batch_control": 60, "call_batch_control_deep": 20,
         "disk_settle": True, "fstrim": False, "disk_probe_mb": 64, "disk_min_write_mb_s": 20, "disk_wait_max_s": 30,
         "cool_max_s": 0, "original_control": True, "confirm_inexact": True,
         "copy_to_repo": False}                  # stand-in reports stay in its work folder
    cpath = os.path.join(W, "standin.json")
    with open(cpath, "w") as f:
        json.dump(C, f, indent=1)
    print("wrote", cpath)


if __name__ == "__main__":
    main()
