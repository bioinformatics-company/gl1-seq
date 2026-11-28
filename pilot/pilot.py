#!/usr/bin/env python3
"""A gl1-seq pilot on an institution's own genomes (pilot/README.md).

    python3 -I pilot/pilot.py init   --config P.json --work DIR --tools TOOLS/tools.json --updates UPD/updates.json
                                     --sample CODE=FILE.cram [--sample CODE=R1.fq.gz,R2.fq.gz ...] [--sort-tmp DIR]
    python3 -I pilot/pilot.py run    --config P.json [STAGE ...]
    python3 -I pilot/pilot.py status --config P.json

The pilot runs on the institution's own machine what the paper's campaign measured, with the same
code (bench/v4: the same commands, steps, measurements and checks), and sends nothing anywhere.

Once, before the samples:
  check       the tools and their versions (and the tie-reporting build's harnesses), the inputs,
              free space
  references  faidx, minimap2 index and calling tiles of the old reference and of each update's new
              one; the GA4GH sequence-collection digest of each (how records name a reference)
  plans       each update's certificates verified against both references; the engine's plan
Then for each sample in turn (so that one sample's intermediate files are on disk at a time):
  reads       the read pairs: a CRAM's FASTQ rebuilt (samtools collate | samtools fastq), timed: the
              first step of every re-analysis of a CRAM-only archive; the reads digest of the pairs
  original    the original analysis on the old reference with gl1-seq's recording: minimap2 (the
              tie-reporting build) | gl1seq original-tee | samtools sort, the ordinal sidecar, the
              calls, and the tile control (batched calls compared with tiles called alone); on the
              first sample also the control: stock minimap2 on the same reads, compared record by
              record (the recording changes nothing) and timed (what the recording costs)
  archive     the original BAM as CRAM 3.0 (NM and MD kept), decoded again and compared with the BAM
              record by record; then the BAM is removed: the archive is the CRAM, the sidecars and
              the calls
  update      per update: gl1-seq from the archive's CRAM: decoded, the pairs read from the alignment
              (their reads digest checked), re-mapping, merge, calls, the result written as CRAM
  verify      per update, on the samples to verify (default all): full recomputation on the new
              reference from the same pairs (map, sort, calls, CRAM) and gl1-seq's BAM and VCF
              compared with it, record by record and call by call
And once at the end:
  records     a record of each object (the reads, the original analysis, each update's result) and
              the batch of their salted commitments (pilot/commitments.py): nothing is sent
  report      results/pilot_report.json and PILOT_REPORT.md

Every step is resumable: after a stop, the same command keeps the finished steps and goes on. A
difference from full recomputation is a result: the run records it and goes on.
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import platform
import re
import shutil
import sys
import time
from typing import Dict, List, Optional

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
V4 = os.path.join(ROOT, "bench", "v4")
sys.path[:0] = [V4, ROOT]          # bench/v4 first: its campaign.py, not bench/home's

import arms as A  # noqa: E402
import campaign as CA  # noqa: E402
import evaluate as EV  # noqa: E402
import hw  # noqa: E402
import report60 as R60  # noqa: E402
from runner import CheckFailed, StepError  # noqa: E402

FORMAT = "gl1seq-pilot/1"
SCHEMA = "gl1seq/pilot/1"
SAMPLE_STAGES = ["reads", "original", "archive", "update", "verify"]
STAGES = ["check", "references", "plans"] + SAMPLE_STAGES + ["records", "report"]
CODE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")

# the settings the paper's campaign ran with (bench/v4/campaign.py init), which a pilot keeps
ARM_SETTINGS = {
    "tiles_mean": 5000, "call_batch": True, "stream_calls": True, "call_batch_control": 2000, "call_batch_control_deep": 1000,
    "control_tiles_mean": 0, "zone_rule": "local", "merge_bam_output": True, "window": 2000, "pad": 1000,
    "audit_fraction": 0.0001, "audit_vanish_fraction": 0.001, "call_audit_fraction": 0.01, "dense_cutoff": 0.5,
    "settle": True, "cool_below_c": 60, "cool_max_s": 180, "stall_s": 3600,
}


# ------------------------------------------------------------------------------ configuration
def init(a) -> None:
    if os.path.exists(a.config):
        raise SystemExit("%s exists: edit it, or remove it to start again" % a.config)
    with open(a.tools) as f:
        progs = json.load(f)["programs"]
    with open(a.updates) as f:
        U = json.load(f)
    samples = {}
    for s in a.sample:
        code, _, src = s.partition("=")
        if not CODE.fullmatch(code):
            raise SystemExit("sample code %r: letters, digits, '.', '_' and '-' (the institution's own code, never a name)" % code)
        files = src.split(",")
        samples[code] = {"cram": os.path.abspath(files[0])} if len(files) == 1 else {"r1": os.path.abspath(files[0]),
                                                                                      "r2": os.path.abspath(files[1])}
    work = os.path.abspath(os.path.expanduser(a.work))
    C = {
        "_note": "gl1-seq pilot settings (pilot/README.md). Sample codes are the institution's own; nothing leaves this machine.",
        "format": FORMAT, "institution": a.institution or "", "root": ROOT, "work": work,
        "sort_tmp": os.path.abspath(os.path.expanduser(a.sort_tmp)) if a.sort_tmp else os.path.join(work, "sorttmp"),
        "threads": "auto", "sort_mem_total_mb": "auto", "standalone_sort_mem_total_mb": "auto",
        "tools": {"samtools": progs.get("samtools", "samtools"), "bcftools": progs.get("bcftools", "bcftools"),
                  "bcftools_gsq": progs.get("bcftools_gsq", ""), "minimap2": progs.get("minimap2", "minimap2"),
                  "minimap2_ht5": progs.get("minimap2_ht5", ""),
                  "gl1seq": os.path.join(ROOT, "engine", "target", "release", "gl1seq"), "python": sys.executable},
        "old_reference": U["old_reference"], "updates_json": os.path.abspath(a.updates),
        "updates": a.update or sorted(U.get("updates", {})), "samples": samples,
        "cram_reference": "", "verify": "all", "control": "first", "moving_rule": "stationary",
        "keep_fastq": False, "keep_bams": False, "hash_inputs": True,
        # the disk before each timed arm (bench/v4/disk_probe.py): off here; "disk_settle": true
        # measures the write rate with a short test file and waits while it is below
        # disk_min_write_mb_s, and "fstrim": "auto" also trims (needs sudo for fstrim)
        "disk_settle": False, "fstrim": False,
        "min_free_gb_work": 300, "min_free_gb_sort_tmp": 70,
        "prices": {"currency": "USD", "cpu_hour": [0.013, 0.051], "storage_gb_month_archive": 0.00099,
                   "storage_gb_month_standard": 0.023, "retrieval_gb": 0.0025,
                   "note": "c7a.16xlarge spot to on-demand per vCPU-hour; S3 Glacier Deep Archive, S3 Standard, bulk retrieval "
                           "(us-east-1, October 2026): replace with your own"},
        "cohort_size": 100000,
        "audit_key": os.urandom(16).hex(),
    }
    C.update(ARM_SETTINGS)
    with open(a.config, "w") as f:
        json.dump(C, f, indent=1)
    v = hw.auto_values(hw.machine())
    print("wrote %s: %d samples, updates %s; this machine: %d threads, sort %d MB beside the aligner"
          % (a.config, len(samples), ", ".join(C["updates"]) or "none", v["threads"], v["sort_mem_total_mb"]))


def load(path: str) -> dict:
    with open(path) as f:
        C = json.load(f)
    if C.get("format") != FORMAT:
        raise SystemExit("%s is not a pilot configuration (%s)" % (path, FORMAT))
    for k in ("work", "sort_tmp"):
        C[k] = os.path.abspath(os.path.expanduser(C[k]))
    C["_path"] = os.path.abspath(path)
    for k, v in ARM_SETTINGS.items():
        C.setdefault(k, v)
    return hw.resolve(C)


def updates_of(C: dict) -> Dict[str, dict]:
    U = CA.updates(C)
    return {nm: U[nm] for nm in C.get("updates", []) if nm in U}


def lock(C: dict):
    os.makedirs(C["work"], exist_ok=True)
    lp = os.path.join(C["work"], "pilot.lock")
    f = open(lp, "a+")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        f.seek(0)
        raise SystemExit("another pilot run holds %s (PID %s)" % (lp, f.read().strip() or "?"))
    f.seek(0)
    f.truncate()
    f.write(str(os.getpid()))
    f.flush()
    return f


# ------------------------------------------------------------------------------ results and helpers
def rpath(C: dict, name: str) -> str:
    d = os.path.join(C["work"], "results")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, name + ".json")


def load_res(C: dict, name: str) -> dict:
    try:
        with open(rpath(C, name)) as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def save_res(C: dict, name: str, obj: dict) -> None:
    p = rpath(C, name)
    with open(p + ".tmp", "w") as f:
        json.dump(obj, f, indent=1, default=str)
    os.replace(p + ".tmp", p)


def sha256_file(path: str) -> Optional[str]:
    if not path or not os.path.exists(path):
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def timing(rec: Optional[dict]) -> dict:
    rec = rec or {}
    return {k: rec.get(k) for k in ("wall_s", "cpu_s", "peak_tree_mb", "energy_j") if rec.get(k) is not None}


def sample_dir(C: dict, s: str, *more: str) -> str:
    d = os.path.join(C["work"], "samples", s, *more)
    os.makedirs(d, exist_ok=True)
    return d


def old_of(C: dict, s: str, res: dict) -> dict:
    rd = res.get("reads") or {}
    return CA.old_of(C, s, rd.get("r1"), rd.get("r2"), C["old_reference"], sample_dir(C, s, "original"))


def is_first(C: dict, s: str) -> bool:
    return s == next(iter(C["samples"]))


def wants_control(C: dict, s: str) -> bool:
    c = C.get("control", "first")
    return c == "all" or (c == "first" and is_first(C, s))


def wants_verify(C: dict, s: str) -> bool:
    v = C.get("verify", "all")
    if isinstance(v, list):
        return s in v
    return v == "all" or (v == "first" and is_first(C, s))


def ref_identity(fa: str) -> dict:
    """A reference as GA4GH names it: the sequence-collection digest (seqcol 1.0.0, level 0: names
    and refget ids), and the SHA-256 of the file; kept next to it (FA.gsq-seqcol.json, bound to the
    file's SHA-256)."""
    from gl1seq import DNA
    from gl1seq.alphabet import normalize
    from gl1seq.fasta import read_fasta
    from gl1seq.interop import refget_id, seqcol_digests
    digest = sha256_file(fa)
    cache = fa + ".gsq-seqcol.json"
    try:
        with open(cache) as f:
            c = json.load(f)
        if c.get("fasta_sha256") == digest:
            return c
    except (OSError, ValueError):
        pass
    names, lengths, seqs = [], [], []
    for nm, raw in read_fasta(fa):
        codes = normalize(raw, DNA)[0]
        names.append(nm)
        lengths.append(len(codes))
        seqs.append(refget_id(codes, DNA))
    out = {"fasta_sha256": digest, "sequences": len(names), "bases": sum(lengths)}
    if all(seqs):
        sc = seqcol_digests(names, lengths, seqs)
        out.update({"seqcol": sc["digest"], "seqcol_spec": sc["spec"], "sorted_name_length_pairs": sc["sorted_name_length_pairs"]})
    else:
        out["seqcol"] = None
    try:
        with open(cache + ".tmp", "w") as f:
            json.dump(out, f, indent=1)
        os.replace(cache + ".tmp", cache)
    except OSError:
        pass
    return out


def drop(X, step: str, *paths: str) -> None:
    """Remove files a later step no longer needs, recorded in the step that wrote them."""
    CA.drop_outputs(X, step, [p for p in paths if p])


def disk_problems(C: dict) -> List[str]:
    """Free space for one sample in flight at 30x: the rebuilt FASTQ, the original BAM, the sidecars,
    the CRAM, the decoded and the new BAM, full recomputation's BAM (about 300 GB in the work
    folder at the peak), and samtools sort's scratch (about 70 GB). Folders on one disk share it."""
    need = {"work": float(C.get("min_free_gb_work", 300)), "sort_tmp": float(C.get("min_free_gb_sort_tmp", 70))}
    free, dev = {}, {}
    for k in need:
        os.makedirs(C[k], exist_ok=True)
        free[k] = shutil.disk_usage(C[k]).free / 1e9
        dev[k] = os.stat(C[k]).st_dev
    if dev["work"] == dev["sort_tmp"]:
        total = need["work"] + need["sort_tmp"]
        return [] if free["work"] >= total else [
            "%.0f GB free on the disk of %s and %s; a 30x sample needs about %.0f GB there at its peak (or lower "
            "min_free_gb_work and min_free_gb_sort_tmp for smaller samples)" % (free["work"], C["work"], C["sort_tmp"], total)]
    return ["%.0f GB free for %s (%s); a 30x sample needs about %.0f GB there at its peak (or lower min_free_gb_%s)"
            % (free[k], k, C[k], gb, k) for k, gb in need.items() if free[k] < gb]


# ------------------------------------------------------------------------------ stages before the samples
def st_check(X) -> dict:
    C = X.C
    info = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "host": platform.node(), "python": sys.version.split()[0],
            "hardware": C.get("_machine"), "settings": {k: C.get(k) for k in hw.AUTO_KEYS}, "tools": {},
            "problems": [], "notes": []}
    pr, nt = info["problems"], info["notes"]
    for k in ("samtools", "bcftools", "bcftools_gsq", "minimap2", "minimap2_ht5", "gl1seq"):
        exe = C["tools"].get(k)
        if not exe:
            if k != "bcftools_gsq" or C.get("call_batch"):
                pr.append("tools.%s is not set (pilot/setup.sh builds it)" % k)
            continue
        try:
            info["tools"][k] = CA.tool_version(exe, k)
        except OSError as e:
            pr.append("%s (%s) does not run: %s" % (k, exe, e))
    vh = X.ht_version()
    if not vh.endswith(("gsq-ht5", "gsq-ht4")):
        pr.append("the reporting minimap2 (%s) prints %r, not a gsq-ht5 version (pilot/setup.sh builds it)" % (X.mm2_ht, vh))
    else:
        h = CA.ht4_harnesses(C, X.mm2_ht)
        info["harnesses"] = h
        if h.get("ok") is False:
            pr.append("the reporting minimap2 fails its report's harnesses: %s" % h.get("error", h.get("json")))
        elif h.get("ok") is None:
            nt.append("the reporting build's harnesses were not run here (%s)" % h.get("why"))
    if C.get("call_batch") and "gsq-b1" not in str(info["tools"].get("bcftools_gsq", "")):
        pr.append("call_batch needs bcftools 1.21-gsq-b1 (tools.bcftools_gsq prints %r)" % info["tools"].get("bcftools_gsq"))
    ev = re.search(r"(\d+)\.(\d+)\.(\d+)", str(info["tools"].get("gl1seq", "")))
    if not ev or tuple(map(int, ev.groups())) < (5, 8, 0):
        pr.append("the engine (%s) is older than 5.8.0, which reads the pairs from the alignment" % info["tools"].get("gl1seq"))
    if not os.path.exists(C["old_reference"]):
        pr.append("the old reference %s is missing" % C["old_reference"])
    U = CA.updates(C)
    for nm in C.get("updates", []):
        u = U.get(nm)
        if u is None:
            pr.append("update %s is not in %s (pilot/make_update.py makes it)" % (nm, C["updates_json"]))
            continue
        for p in [u["new_reference"]] + list(u["certificates"]):
            if not os.path.exists(p):
                pr.append("update %s: %s is missing" % (nm, p))
        if os.path.abspath(u["old_reference"]) != os.path.abspath(C["old_reference"]):
            pr.append("update %s applies to %s, not to the pilot's old reference %s" % (nm, u["old_reference"], C["old_reference"]))
    if not C.get("updates"):
        pr.append("no update to run (updates in %s)" % C["_path"])
    if not C.get("samples"):
        pr.append("no sample (samples in %s)" % C["_path"])
    for s, src in C.get("samples", {}).items():
        if not CODE.fullmatch(s):
            pr.append("sample code %r: letters, digits, '.', '_' and '-'" % s)
        for k in ("cram", "r1", "r2"):
            if src.get(k) and not os.path.exists(src[k]):
                pr.append("sample %s: %s is missing" % (s, src[k]))
        if not src.get("cram") and not (src.get("r1") and src.get("r2")):
            pr.append("sample %s: give a CRAM (cram) or both FASTQ files (r1, r2)" % s)
    pr += disk_problems(C)
    from runner import _cpu_zones
    if not _cpu_zones():
        nt.append("no CPU temperature sensor found: arms start without waiting for the CPU to cool")
    info["rapl_readable"] = os.access("/sys/class/powercap/intel-rapl:0/energy_uj", os.R_OK)
    save_res(C, "check", info)
    for n in nt:
        print("note:", n)
    if pr:
        raise SystemExit("check: " + "; ".join(pr))
    return info


def st_references(X) -> dict:
    C = X.C
    out = {"old": {"prepare": {k: timing(v) for k, v in A.prepare_reference(X, C["old_reference"], "old").items()},
                   "identity": ref_identity(C["old_reference"])}}
    for nm, u in updates_of(C).items():
        out[nm] = {"prepare": {k: timing(v) for k, v in A.prepare_reference(X, u["new_reference"], nm).items()},
                   "identity": ref_identity(u["new_reference"])}
    save_res(C, "references", out)
    return out


def st_plans(X) -> dict:
    C = X.C
    out = {}
    for nm, u in updates_of(C).items():
        r = A.update_plan(X, u, u["old_reference"])
        out[nm] = dict(A.plan_info(X, u), export_s=r["export"].get("wall_s"), prep_s=(r.get("prep") or {}).get("wall_s"),
                       certificates=[{"path": c, "sha256": sha256_file(c)} for c in u["certificates"]])
    save_res(C, "plans", out)
    return out


# ------------------------------------------------------------------------------ the stages of a sample
def st_reads(X, s: str, res: dict) -> None:
    C = X.C
    src = C["samples"][s]
    D = sample_dir(C, s, "reads")
    rd = res.get("reads") or {}
    if src.get("cram"):
        r1, r2 = os.path.join(D, s + "_1.fq.gz"), os.path.join(D, s + "_2.fq.gz")
        ref = src.get("cram_reference") or C.get("cram_reference") or C["old_reference"]
        rec = A.fastq_rebuild(X, "%s reads rebuild" % s, src["cram"], ref, r1, r2, X.tmp("%s.collate" % s))
        rd["rebuild"] = timing(rec)
        rd["source"] = {"kind": "cram", "path": src["cram"], "bytes": CA.file_bytes(src["cram"])}
        rd["rebuilt"] = True
    else:
        r1, r2 = src["r1"], src["r2"]
        rd["source"] = {"kind": "fastq", "path": [r1, r2], "bytes": CA.file_bytes(r1, r2)}
        rd["rebuilt"] = False
    rd["r1"], rd["r2"] = r1, r2
    dj = os.path.join(D, s + ".reads.digest.json")
    X.R.run("%s reads digest" % s, X.eng("reads-digest", "--r1", r1, "--r2", r2, "--threads", X.engine_threads), [dj], stdout=dj)
    rd["digest"] = EV._json(dj)
    if not rd["digest"].get("digest"):
        raise SystemExit("%s: no reads digest in %s" % (s, dj))
    if C.get("hash_inputs", True) and not rd["source"].get("sha256"):
        rd["source"]["sha256"] = [sha256_file(p) for p in ([src["cram"]] if src.get("cram") else [r1, r2])]
    if rd.get("fastq_bytes") is None:
        rd["fastq_bytes"] = CA.file_bytes(r1, r2)
    res["reads"] = rd


def st_original(X, s: str, res: dict) -> None:
    C = X.C
    rd = res["reads"]
    W = sample_dir(C, s, "original")
    old = old_of(C, s, res)
    recs = A.original(X, s, rd["r1"], rd["r2"], C["old_reference"], W)
    o = {k: timing(v) for k, v in recs.items() if k != "tile_control"}
    o["tile_control"] = {k: v for k, v in (recs.get("tile_control") or {}).items() if k != "examples"}
    o["total"] = {k: v for k, v in CA.arm_time({k: v for k, v in recs.items() if k != "tile_control"}).items() if k != "steps"}
    o["programs"] = {"aligner": CA.tool_version(X.mm2_ht, "minimap2"), "aligner_args": "-ax sr --secondary=no",
                     "caller": CA.tool_version(X.bcftools_gsq or X.bcftools, "bcftools"), "engine": A.engine_id(X)}
    o["digests"] = EV.digests(X, "%s original" % s, old["bam"], old["vcf"], os.path.join(W, s + ".old.digest.json"))
    o["bytes"] = {"bam": CA.file_bytes(old["bam"]), "vcf": CA.file_bytes(old["vcf"]),
                  "sidecars": {k: CA.file_bytes(p) for k, p in (("gord", old["bam"] + ".gord"), ("names", old["names"]),
                                                                ("ties", old["ties"]), ("foot", old["foot"]))}}
    if wants_control(C, s) and not (res.get("control") or {}).get("compare"):
        c = A.original_control(X, s, rd["r1"], rd["r2"], C["old_reference"], W)
        res["control"] = {"map": timing(c.get("map")), "compare": c.get("compare") or {}, "diff_reads": c.get("diff_reads")}
    cmp_ = (res.get("control") or {}).get("compare") or {}
    if cmp_ and not (cmp_.get("identical_in_order") and cmp_.get("sq_equal") and cmp_.get("rg_equal")):
        res["original"] = o
        raise SystemExit("%s: the tie-reporting build's BAM differs from stock minimap2's on the same reads (first difference "
                         "%s): two runs of the same reads disagree on this machine; see %s" % (s, cmp_.get("first_difference"), W))
    res["original"] = o


def original_digest(res: dict) -> Optional[str]:
    """The ordered digest of the original analysis' BAM (gl1seq digest --bam), which the restore
    step checks every decode of the archive against."""
    return (((res.get("original") or {}).get("digests") or {}).get("bam") or {}).get("ordered")


def reads_record(C: dict, s: str) -> str:
    """The record of a sample's reads (gl1seq reads-digest): the reads digest and how the names end."""
    return os.path.join(sample_dir(C, s, "reads"), s + ".reads.digest.json")


def st_archive(X, s: str, res: dict) -> None:
    C = X.C
    old = old_of(C, s, res)
    W = sample_dir(C, s, "archive")
    cram = os.path.join(W, s + ".old.cram")
    a = res.get("archive") or {}
    if not a.get("done"):
        a["encode"] = timing(A.cram_encode(X, "%s archive encode" % s, old["bam"], C["old_reference"], cram))
        rt = os.path.join(W, s + ".roundtrip.bam")
        # decoded and restored, and checked twice: the ordered digest the restore step reports
        # against the original BAM's (which every later decode of this archive is checked by, the
        # BAM being gone by then), and here once by comparison record for record
        a["roundtrip_decode"] = timing(A.cram_decode(X, "%s archive round trip decode" % s, cram, C["old_reference"], rt,
                                                     header=old.get("header")))
        a["restore"] = EV._json(rt + ".restore.json") or None
        got, want = (a["restore"] or {}).get("ordered"), original_digest(res)
        a["roundtrip_digest_equal"] = (got == want) if got and want else None
        rep = os.path.join(W, "roundtrip.compare.json")
        X.R.run("%s archive round trip compare-bam" % s, X.eng("compare-bam", "--a", old["bam"], "--b", rt, "--report", rep,
                                                              "--threads", X.engine_threads), [rep], ok=(0, 3))
        a["roundtrip"] = EV._json(rep)
        X.consume("%s archive round trip decode" % s, rt)
        if not a["roundtrip"].get("identical_in_order") or a["roundtrip_digest_equal"] is False:
            res["archive"] = a
            raise SystemExit("%s: the CRAM does not give back the original BAM's records in order (first difference %s; "
                             "digests equal: %s); see %s" % (s, a["roundtrip"].get("first_difference"), a["roundtrip_digest_equal"], rep))
        side = {"gord": old["bam"] + ".gord", "names": old["names"], "ties": old["ties"], "foot": old["foot"]}
        # the small records the archive keeps with them: the BAM's header text, the reads record
        # (reads digest, how the names ended) and the digests of the original analysis
        a["records_kept"] = {"header": old.get("header"), "reads_record": reads_record(C, s),
                             "original_digests": os.path.join(sample_dir(C, s, "original"), s + ".old.digest.json")}
        a["bytes"] = {"cram": CA.file_bytes(cram), "vcf": CA.file_bytes(old["vcf"]),
                      "sidecars": {k: CA.file_bytes(p) for k, p in side.items()}}
        a["bytes"]["sidecars_total"] = sum(v for v in a["bytes"]["sidecars"].values() if v)
        a["sha256"] = {"cram": sha256_file(cram), "vcf": sha256_file(old["vcf"]), **{k: sha256_file(p) for k, p in side.items()}}
        a["cram"] = cram
        a["done"] = True
        res["archive"] = a
    if not C.get("keep_bams"):
        # the archive holds the CRAM, the sidecars and the calls; the BAM is made again from the CRAM
        drop(X, "%s original map+sort" % s, old["bam"], old["bam"] + ".bai")


def _arm_tag(info: dict, C: dict) -> tuple:
    rule = None if info["coordinate_preserving"] else C.get("moving_rule", "stationary")
    return rule, "gl1seq" + ("." + rule if rule else "")


def _remap_step(X, s: str, nm: str, tag: str) -> str:
    base = "%s %s %s" % (s, nm, tag)
    for k in (" classify+map+merge+calls", " classify+map+merge"):
        if X.R.done(base + k) is not None:
            return base + k
    return base + " classify+map+merge+calls"


def st_update(X, s: str, res: dict) -> None:
    C = X.C
    old = old_of(C, s, res)
    a = res["archive"]
    digest = (res["reads"].get("digest") or {}).get("digest")
    out = res.setdefault("updates", {})
    for nm, U in updates_of(C).items():
        info = A.plan_info(X, U)
        rule, tag = _arm_tag(info, C)
        r = out.get(nm) or {}
        WU = sample_dir(C, s, nm)
        dense = info["zones_fraction"] > float(C.get("dense_cutoff", 0.5))
        if dense:
            r["gl1seq"] = {"dense": True, "planner": "full recomputation (the update's zones cover %.0f%% of the genome)"
                           % (100 * info["zones_fraction"])}
        elif not CA.finished_arm(r.get("gl1seq")):
            step = "%s %s %s" % (s, nm, tag)
            try:
                st = X.settle([a["cram"], old["names"], old["foot"], old["bam"] + ".gord"])
                rg = A.arm_gl1seq_cram(X, s, U, WU, old, a["cram"], digest, rule, label="", record=reads_record(C, s),
                                       expect=original_digest(res))
                g = CA.arm_time(rg)
                g["settle"] = st
                g["rule"] = rule
                g["engine"] = A.engine_id(X)
                g["classify"] = EV._json(os.path.join(WU, tag + ".classify", "classify.json"))
                g["merge"] = EV._json(os.path.join(WU, tag + ".merge.json"))
                g["restore"] = EV._json(os.path.join(WU, "old.dec.bam.restore.json")) or None
                g["digests"] = EV.digests(X, step, os.path.join(WU, tag + ".bam"), os.path.join(WU, tag + ".vcf"),
                                          os.path.join(WU, tag + ".digest.json"))
                g["cram"] = os.path.join(WU, tag + ".cram")
                g["cram_bytes"] = CA.file_bytes(g["cram"])
                g["sha256"] = {"cram": sha256_file(g["cram"]), "vcf": sha256_file(os.path.join(WU, tag + ".vcf"))}
                r["gl1seq"] = g
            except CheckFailed as e:
                r["gl1seq"] = {"error": str(e)[-3000:], "check_failed": True}
            except StepError as e:
                r["gl1seq"] = {"error": str(e)[-3000:]}
        r["tag"], r["plan"] = tag, info
        out[nm] = r
        if not wants_verify(C, s) and CA.finished_arm(r.get("gl1seq")) and not C.get("keep_bams"):
            drop(X, _remap_step(X, s, nm, tag), *(os.path.join(WU, tag + x) for x in (".bam", ".bam.bai")))


def st_verify(X, s: str, res: dict) -> None:
    C = X.C
    if not wants_verify(C, s):
        return
    rd = res["reads"]
    for nm, U in updates_of(C).items():
        r = (res.get("updates") or {}).get(nm) or {}
        g = r.get("gl1seq") or {}
        if g.get("dense"):
            continue            # the planner's choice is full recomputation itself: nothing to compare
        tag = r.get("tag") or _arm_tag(A.plan_info(X, U), C)[1]
        WU, WV = sample_dir(C, s, nm), sample_dir(C, s, nm + ".full")
        if not CA.finished_arm(r.get("full")):
            step = "%s %s full" % (s, nm)
            try:
                st = X.settle([rd["r1"], rd["r2"]])
                rf = A.arm_full(X, s, rd["r1"], rd["r2"], U, WV)
                rf["encode"] = A.cram_encode(X, step + " encode", os.path.join(WV, "full.bam"), U["new_reference"],
                                             os.path.join(WV, "full.cram"))
                f = CA.arm_time(rf)
                f["settle"] = st
                f["cram_bytes"] = CA.file_bytes(os.path.join(WV, "full.cram"))
                f["digests"] = EV.digests(X, step, os.path.join(WV, "full.bam"), os.path.join(WV, "full.vcf"),
                                          os.path.join(WV, "full.digest.json"))
                r["full"] = f
            except StepError as e:
                r["full"] = {"error": str(e)[-3000:]}
        f = r.get("full") or {}
        if CA.finished_arm(f) and CA.finished_arm(g) and not r.get("exactness"):
            r["exactness"] = EV.exactness(X, "%s %s verify" % (s, nm), os.path.join(WV, "full.bam"), os.path.join(WU, tag + ".bam"),
                                          os.path.join(WV, "full.vcf"), os.path.join(WU, tag + ".vcf"), WU, tag,
                                          full_digests=os.path.join(WV, "full.digest.json"))
        if CA.finished_arm(f):
            reb = rd.get("rebuild") or {}
            r["full_from_archive"] = {"wall_s": f["wall_s"] + (reb.get("wall_s") or 0), "cpu_s": (f.get("cpu_s") or 0) + (reb.get("cpu_s") or 0),
                                      "rebuild_included": bool(reb)}
            if CA.finished_arm(g):
                fa = r["full_from_archive"]
                r["speedup"] = fa["wall_s"] / g["wall_s"] if g["wall_s"] else None
                r["cpu_ratio"] = fa["cpu_s"] / g["cpu_s"] if g.get("cpu_s") else None
        res["updates"][nm] = r
        # identical: both BAMs go (the CRAMs and digests stay); different: both stay, to be looked at
        if (r.get("exactness") or {}).get("exact") and not C.get("keep_bams"):
            drop(X, step_of_full(s, nm), os.path.join(WV, "full.bam"), os.path.join(WV, "full.bam.bai"))
            drop(X, _remap_step(X, s, nm, tag), os.path.join(WU, tag + ".bam"), os.path.join(WU, tag + ".bam.bai"))


def step_of_full(s: str, nm: str) -> str:
    return "%s %s full map+sort" % (s, nm)


def cleanup_fastq(X, s: str, res: dict) -> None:
    """A rebuilt FASTQ is removed once nothing needs it: the original analysis (and its control) and
    every verification of the sample done. FASTQ files the configuration names are never removed."""
    C = X.C
    rd = res.get("reads") or {}
    if not rd.get("rebuilt") or C.get("keep_fastq") or rd.get("fastq_removed"):
        return
    if not res.get("original") or (wants_control(C, s) and not (res.get("control") or {}).get("compare")):
        return
    if not res.get("archive", {}).get("done"):
        return
    ups = res.get("updates") or {}
    for nm in updates_of(C):
        r = ups.get(nm) or {}
        if not (CA.finished_arm(r.get("gl1seq")) or (r.get("gl1seq") or {}).get("dense")):
            return
        if wants_verify(C, s) and not CA.finished_arm(r.get("full")) and not (r.get("gl1seq") or {}).get("dense"):
            return
    drop(X, "%s reads rebuild" % s, rd["r1"], rd["r2"])
    rd["fastq_removed"] = True


def run_sample(X, s: str, want: List[str]) -> dict:
    C = X.C
    res = load_res(C, "sample_" + s)
    res["sample"] = s
    finished = {"reads": lambda: bool(((res.get("reads") or {}).get("digest") or {}).get("digest")),
                "original": lambda: bool(res.get("original")), "archive": lambda: bool((res.get("archive") or {}).get("done")),
                "update": lambda: bool(res.get("updates"))}
    for st in SAMPLE_STAGES:
        if st not in want:
            continue
        need = {"original": "reads", "archive": "original", "update": "archive", "verify": "update"}.get(st)
        if need and not finished[need]():
            raise SystemExit("%s: stage %s needs stage %s first" % (s, st, need))
        print("[%s] %s: %s" % (time.strftime("%H:%M:%S"), s, st), flush=True)
        try:
            {"reads": st_reads, "original": st_original, "archive": st_archive, "update": st_update, "verify": st_verify}[st](X, s, res)
        finally:
            save_res(C, "sample_" + s, res)
        cleanup_fastq(X, s, res)
        save_res(C, "sample_" + s, res)
    return res


# ------------------------------------------------------------------------------ records and commitments
def records(C: dict) -> List[dict]:
    """One record per object: the reads, the original analysis, each update's result. Records carry
    the institution's sample codes and digests only: what a recipient needs to check a file it is
    given, never the data."""
    refs = load_res(C, "references")
    plans = load_res(C, "plans")
    ident = lambda k: {kk: (refs.get(k) or {}).get("identity", {}).get(kk) for kk in ("seqcol", "fasta_sha256")}  # noqa: E731
    from gl1seq.hashing import keccak256
    from gl1seq.repo import canonical_json
    out = []
    for s in C["samples"]:
        res = load_res(C, "sample_" + s)
        rd = res.get("reads") or {}
        if not (rd.get("digest") or {}).get("digest"):
            continue
        dg = rd["digest"]
        reads = {"kind": "reads", "sample": s, "reads_digest": dg["digest"], "method": dg.get("digest_method", "gl1seq-reads/1"),
                 "pairs": dg.get("pairs"), "source": {"kind": rd["source"]["kind"], "sha256": rd["source"].get("sha256")}}
        out.append({"object": s + "/reads", "record": reads})
        o, a = res.get("original") or {}, res.get("archive") or {}
        if not o.get("digests") or not a.get("done"):
            continue
        d = o["digests"]
        prog = o.get("programs") or {}
        orig = {"kind": "original-analysis", "sample": s, "reads_digest": dg["digest"], "reference": ident("old"),
                "programs": {"aligner": prog.get("aligner"), "aligner_args": prog.get("aligner_args"), "caller": prog.get("caller"),
                             "engine": (prog.get("engine") or {}).get("version"), "engine_sha256": (prog.get("engine") or {}).get("sha256")},
                "alignment": {k: (d.get("bam") or {}).get(k) for k in ("ordered", "multiset", "records")},
                "calls": {k: (d.get("vcf") or {}).get(k) for k in ("header", "body", "records")},
                "archive": {"cram_sha256": a["sha256"]["cram"], "vcf_sha256": a["sha256"]["vcf"],
                            "sidecars_sha256": {k: a["sha256"].get(k) for k in ("gord", "names", "ties", "foot")}}}
        cmp_ = (res.get("control") or {}).get("compare") or {}
        if cmp_:
            orig["control"] = {"identical_in_order": bool(cmp_.get("identical_in_order"))}
        out.append({"object": s + "/original", "record": orig})
        orig_hash = keccak256(canonical_json(orig)).hex()
        for nm, r in (res.get("updates") or {}).items():
            g = r.get("gl1seq") or {}
            if not CA.finished_arm(g):
                continue
            ex = r.get("exactness") or {}
            gd = g.get("digests") or {}
            rec = {"kind": "update-result", "sample": s, "original": orig_hash,
                   "update": {"name": nm, "certificates_sha256": sorted(c["sha256"] for c in (plans.get(nm) or {}).get("certificates", [])),
                              "old_reference": ident("old"), "new_reference": ident(nm)},
                   "rule": g.get("rule"), "semantics": {"align": (g.get("classify") or {}).get("semantics"),
                                                        "call": "call/bcftools-mpileup/5" if C.get("call_batch") else "call/bcftools-mpileup/4"},
                   "engine": (g.get("engine") or {}).get("version"), "engine_sha256": (g.get("engine") or {}).get("sha256"),
                   "alignment": {k: (gd.get("bam") or {}).get(k) for k in ("ordered", "multiset", "records")},
                   "calls": {k: (gd.get("vcf") or {}).get(k) for k in ("header", "body", "records")},
                   "cram_sha256": (g.get("sha256") or {}).get("cram"),
                   "verified": ({"against": "full recomputation on the new reference", "exact": bool(ex.get("exact")),
                                 "alignments_identical_in_order": bool(ex.get("alignments_identical_in_order")),
                                 "calls_equal_every_field": bool(ex.get("calls_equal_every_field"))} if ex else None)}
            out.append({"object": "%s/%s" % (s, nm), "record": rec})
    return out


def public_refs(C: dict) -> List[str]:
    """What a batch names publicly: the references by their GA4GH digests, the engine's version."""
    refs = load_res(C, "references")
    out = []
    for k in ["old"] + list(updates_of(C)):
        sc = ((refs.get(k) or {}).get("identity") or {}).get("seqcol")
        if sc:
            out.append("ga4gh-seqcol:" + sc)
    engines = set()
    for s in C["samples"]:
        res = load_res(C, "sample_" + s)
        engines.add((((res.get("original") or {}).get("programs") or {}).get("engine") or {}).get("version"))
        for r in (res.get("updates") or {}).values():
            engines.add(((r.get("gl1seq") or {}).get("engine") or {}).get("version"))
    out += ["gl1seq-engine:" + v for v in sorted(v for v in engines if v)]
    return list(dict.fromkeys(out))[:32]


def batch_folders(D: str) -> List[str]:
    """The record batches in order: batch, batch-2, batch-3, ..."""
    out = []
    for nm in os.listdir(D) if os.path.isdir(D) else []:
        m = re.fullmatch(r"batch(?:-(\d+))?", nm)
        if m and os.path.exists(os.path.join(D, nm, "batch.json")):
            out.append((int(m.group(1) or 1), os.path.join(D, nm)))
    return [p for _, p in sorted(out)]


def st_records(X) -> dict:
    """The records of every object, and a batch of salted commitments to the ones not yet committed.
    A batch on chain (batch.json names its id) is never made again: records new since then, or
    changed (a verification added), go into the next folder, batch-2, ..., which names the last
    committed batch as its parent. A batch not yet committed is made again with new salts. An
    object unlinked in a committed batch (its salt destroyed for erasure) is never committed again."""
    C = X.C
    from gl1seq.hashing import keccak256
    from gl1seq.repo import canonical_json
    from pilot import commitments as CM
    recs = records(C)
    if not recs:
        raise SystemExit("records: no sample has finished its reads stage")
    D = os.path.join(C["work"], "records")
    os.makedirs(D, exist_ok=True)
    os.chmod(D, 0o700)
    rj = os.path.join(D, "records.jsonl")
    fd = os.open(rj + ".tmp", os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w") as f:
        for r in recs:
            f.write(json.dumps(r, sort_keys=True) + "\n")
    os.replace(rj + ".tmp", rj)
    committed, pending = [], None
    for fo in batch_folders(D):
        b, book = CM.load_batch(fo)
        if b.get("batch_id"):
            committed.append((fo, b, book))
        else:
            pending = fo
    have = {(e["object"], e["record_hash"]) for _, _, book in committed for e in book}
    erased = {e["object"] for _, _, book in committed for e in book if e.get("unlinked")}
    new = [r for r in recs if r["object"] not in erased
           and (r["object"], keccak256(canonical_json(r["record"])).hex()) not in have]
    out = {"records": rj, "objects": len(recs), "schema": SCHEMA, "refs": public_refs(C),
           "committed": [{"batch": fo, "batch_id": b["batch_id"], "root": b["root"], "size": b["size"]} for fo, b, _ in committed],
           "left_out_erased": sorted(erased & {r["object"] for r in recs})}
    if not new:
        if pending:
            shutil.rmtree(pending)                 # never committed, and no longer what the records say
        out.update({"batch": None, "new": 0})
        print("records: %d objects, all committed already" % len(recs))
    else:
        fo = pending or os.path.join(D, "batch" if not committed else "batch-%d" % (len(committed) + 1))
        if pending:
            shutil.rmtree(pending)                 # never committed: its salts were never published
        parents = [committed[-1][1]["batch_id"]] if committed else []
        b, _ = CM.build_batch([(r["object"], r["record"]) for r in new], SCHEMA, out["refs"], parents, fo)
        out.update({"batch": fo, "new": len(new), "root": b["root"], "size": b["size"], "parents": parents})
        print("records: %d objects, %d to commit: batch root %s (size %d) in %s%s" % (
            len(recs), len(new), b["root"], b["size"], fo, "; parent batch %d" % parents[0] if parents else ""))
    save_res(C, "records", out)
    return out


# ------------------------------------------------------------------------------ report
def _h(s: Optional[float]) -> str:
    return "-" if s is None else ("%.2f h" % (s / 3600) if s >= 3600 else "%.0f s" % s)


def _gb(b: Optional[int]) -> str:
    return "-" if b is None else "%.2f GB" % (b / 1e9)


def summary(C: dict) -> dict:
    samples, rows, stages = [], [], []
    for s in C["samples"]:
        res = load_res(C, "sample_" + s)
        if not res:
            continue
        o, a, ctl = res.get("original") or {}, res.get("archive") or {}, res.get("control") or {}
        om = (o.get("map") or {})
        e = {"sample": s, "pairs": ((res.get("reads") or {}).get("digest") or {}).get("pairs"),
             "rebuild": (res.get("reads") or {}).get("rebuild"), "original_map": om, "sidecar": o.get("sidecar"),
             "original_calls": o.get("calls"), "control_map": ctl.get("map"),
             "control_identical": (ctl.get("compare") or {}).get("identical_in_order") if ctl else None,
             "bytes": {"bam": (o.get("bytes") or {}).get("bam"), "cram": (a.get("bytes") or {}).get("cram"),
                       "sidecars": (a.get("bytes") or {}).get("sidecars_total"), "vcf": (a.get("bytes") or {}).get("vcf"),
                       "fastq": (res.get("reads") or {}).get("fastq_bytes")},
             "roundtrip_identical": (a.get("roundtrip") or {}).get("identical_in_order")}
        if ctl.get("map") and om.get("cpu_s"):
            rec_cpu = om["cpu_s"] + ((o.get("sidecar") or {}).get("cpu_s") or 0)
            rec_wall = om["wall_s"] + ((o.get("sidecar") or {}).get("wall_s") or 0)
            e["recording_overhead"] = {"cpu": rec_cpu / ctl["map"]["cpu_s"] - 1 if ctl["map"].get("cpu_s") else None,
                                       "wall": rec_wall / ctl["map"]["wall_s"] - 1 if ctl["map"].get("wall_s") else None}
        samples.append(e)
        for nm, r in (res.get("updates") or {}).items():
            g, f, ex = r.get("gl1seq") or {}, r.get("full_from_archive") or {}, r.get("exactness") or {}
            # 5.11.2: what each arm's stage after the aligner waited for (bench/v4/runner.py StageWatch)
            for arm, a in (("gl1seq", g), ("full", r.get("full") or {})):
                for x in (a.get("steps") or {}).values():
                    if isinstance(x, dict) and isinstance(x.get("after_aligner"), dict) and (x["after_aligner"].get("seconds") or 0) >= 1:
                        stages.append(dict({"run": "%s %s" % (s, nm), "arm": arm}, **x["after_aligner"]))
            rows.append({"sample": s, "update": nm, "dense": bool(g.get("dense")), "error": g.get("error") or (r.get("full") or {}).get("error"),
                         "gl1seq": {"wall_s": g.get("wall_s"), "cpu_s": g.get("cpu_s")},
                         "full": {"wall_s": f.get("wall_s"), "cpu_s": f.get("cpu_s"), "rebuild_included": f.get("rebuild_included")},
                         "speedup": r.get("speedup"), "cpu_ratio": r.get("cpu_ratio"),
                         "exact": ex.get("exact") if ex else None, "by": ex.get("by"),
                         "remapped_pairs": (g.get("classify") or {}).get("to_remap"),
                         "pairs": (g.get("classify") or {}).get("pairs"),
                         "semantics": (g.get("classify") or {}).get("semantics"),
                         "reads_digest_checked": ((g.get("classify") or {}).get("reads") or {}).get("digest_checked"),
                         "restore_checked": (g.get("restore") or {}).get("digest_checked")})
    return {"samples": samples, "updates": rows, "stages": stages}


def restore_note(rows: List[dict]) -> str:
    """How many of the updates' decodes were checked against the original BAM's digest."""
    ran = [r for r in rows if not r.get("dense") and not r.get("error") and r.get("pairs")]
    ok = [r for r in ran if r.get("restore_checked")]
    if not ran:
        return "no update has run yet"
    return "%d of %d decodes checked" % (len(ok), len(ran))


def costs(C: dict, rows: List[dict], samples: List[dict]) -> dict:
    P = C.get("prices") or {}
    lo, hi = (P.get("cpu_hour") or [None, None])[:2]
    ex = [r for r in rows if r["gl1seq"].get("cpu_s") and r["full"].get("cpu_s")]
    side = [x["bytes"]["sidecars"] for x in samples if x["bytes"].get("sidecars")]
    out = {"prices": P, "cohort_size": C.get("cohort_size")}
    if ex and lo is not None:
        fc = sum(r["full"]["cpu_s"] for r in ex) / len(ex) / 3600
        gc = sum(r["gl1seq"]["cpu_s"] for r in ex) / len(ex) / 3600
        out.update({"full_cpu_h": fc, "gl1seq_cpu_h": gc,
                    "full_per_genome": [fc * lo, fc * hi], "gl1seq_per_genome": [gc * lo, gc * hi],
                    "saved_per_genome": [(fc - gc) * lo, (fc - gc) * hi]})
    if side:
        gb = sum(side) / len(side) / 1e9
        out["sidecars_gb"] = gb
        if P.get("storage_gb_month_archive") is not None:
            out["sidecars_per_genome_year_archive"] = gb * 12 * P["storage_gb_month_archive"]
        if P.get("storage_gb_month_standard") is not None:
            out["sidecars_per_genome_year_standard"] = gb * 12 * P["storage_gb_month_standard"]
        if P.get("retrieval_gb") is not None:
            out["retrieval_per_update"] = gb * P["retrieval_gb"]
    return out


def st_report(X) -> dict:
    C = X.C
    sm = summary(C)
    rep = {"format": "gl1seq-pilot-report/1", "institution": C.get("institution"), "time": time.strftime("%Y-%m-%d %H:%M:%S"),
           "check": load_res(C, "check"), "references": load_res(C, "references"), "plans": load_res(C, "plans"),
           "summary": sm, "costs": costs(C, sm["updates"], sm["samples"]), "records": load_res(C, "records")}
    save_res(C, "pilot_report", rep)
    md = report_markdown(C, rep)
    p = os.path.join(C["work"], "PILOT_REPORT.md")
    with open(p + ".tmp", "w") as f:
        f.write(md)
    os.replace(p + ".tmp", p)
    print("wrote %s and %s" % (p, rpath(C, "pilot_report")))
    return rep


def report_markdown(C: dict, rep: dict) -> str:
    sm, ck, cs = rep["summary"], rep.get("check") or {}, rep.get("costs") or {}
    hwd = ck.get("hardware") or {}
    tools = ck.get("tools") or {}
    rows = sm["updates"]
    verified = [r for r in rows if r.get("exact") is not None]
    exact = [r for r in verified if r["exact"]]
    L = ["# gl1-seq pilot report" + (": " + C["institution"] if C.get("institution") else ""), "",
         "Written %s by pilot/pilot.py from the results in `%s/results`. Machine: %s, %s threads, %.0f GB. Engine %s; %s; %s; %s." % (
             rep["time"], C["work"], hwd.get("cpu", "?"), hwd.get("threads", "?"), float(hwd.get("memory_gb") or 0),
             tools.get("gl1seq", "?"), tools.get("minimap2_ht5", "?"), tools.get("samtools", "?"), tools.get("bcftools_gsq") or tools.get("bcftools", "?")), ""]
    L += ["## Verdict", ""]
    if verified:
        L.append("gl1-seq's result was compared with full recomputation for %d sample-update pairs: **%d of %d identical**, "
                 "the alignments record for record in the same order and the calls in every field." % (len(verified), len(exact), len(verified)))
    else:
        L.append("No gl1-seq result has been compared with full recomputation yet (stage verify).")
    bad = [r for r in verified if not r["exact"]]
    for r in bad:
        L.append("* %s, %s: **not identical** (see `samples/%s/%s/`)." % (r["sample"], r["update"], r["sample"], r["update"]))
    L.append("")
    L += ["## Time and CPU per update, from the archive to a CRAM", "",
          "gl1-seq: the archive's CRAM decoded, the pairs read from the alignment (reads digest checked), the pairs that "
          "can change re-mapped, the merge, the calls, the result written as CRAM. Full recomputation from the same "
          "archive: the FASTQ rebuilt from the CRAM, alignment of every pair, sorting, calling every tile, CRAM.", "",
          "| Sample | Update | Pairs re-mapped | gl1-seq wall | gl1-seq CPU | Full wall | Full CPU | Speed-up | CPU ratio | Identical |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        if r["dense"]:
            L.append("| %s | %s | the planner chose full recomputation (dense update) | | | | | | | |" % (r["sample"], r["update"]))
            continue
        rm = "%s of %s" % (r["remapped_pairs"], r["pairs"]) if r.get("pairs") else "-"
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            r["sample"], r["update"], rm, _h(r["gl1seq"]["wall_s"]), _h(r["gl1seq"]["cpu_s"]), _h(r["full"]["wall_s"]),
            _h(r["full"]["cpu_s"]), "%.1fx" % r["speedup"] if r.get("speedup") else "-", "%.1fx" % r["cpu_ratio"] if r.get("cpu_ratio") else "-",
            {True: "yes", False: "**no**", None: "not compared"}[r.get("exact")]))
    L += ["", "## The original analysis, once per genome", "",
          "| Sample | Pairs | FASTQ rebuilt | Map and sort, recorded | Sidecar | Calls | Stock minimap2 and sort | Recording costs (CPU) | Same BAM |",
          "|---|---|---|---|---|---|---|---|---|"]
    for x in sm["samples"]:
        ro = x.get("recording_overhead") or {}
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            x["sample"], x.get("pairs") or "-", _h((x.get("rebuild") or {}).get("wall_s")), _h((x.get("original_map") or {}).get("wall_s")),
            _h((x.get("sidecar") or {}).get("wall_s")), _h((x.get("original_calls") or {}).get("wall_s")),
            _h((x.get("control_map") or {}).get("wall_s")), "%+.1f%%" % (100 * ro["cpu"]) if ro.get("cpu") is not None else "-",
            {True: "yes", False: "**no**", None: "-"}[x.get("control_identical")]))
    L += ["", "## What the archive keeps per genome", "",
          "| Sample | CRAM | Sidecars | Calls (VCF) | Archive in all | FASTQ (not kept) | CRAM decoded = BAM |", "|---|---|---|---|---|---|---|"]
    for x in sm["samples"]:
        b = x["bytes"]
        tot = sum(v for v in (b.get("cram"), b.get("sidecars"), b.get("vcf")) if v) or None
        L.append("| %s | %s | %s | %s | %s | %s | %s |" % (x["sample"], _gb(b.get("cram")), _gb(b.get("sidecars")), _gb(b.get("vcf")),
                                                         _gb(tot), _gb(b.get("fastq")), {True: "yes", False: "**no**", None: "-"}[x.get("roundtrip_identical")]))
    st = R60.stage_lines(sm.get("stages") or [], level="##")
    if st:
        L += st + ["", "This is the stage in which this site's storage shows: if its rows say that requests took tens of "
                   "milliseconds and tasks were stalled on I/O for most of the stage, the times above are the storage's, and "
                   "a run on local scratch space will be faster; if they say that one thread was at a whole core, they are "
                   "the programs'."]
    L += ["", "## Cost per genome at the configured prices", ""]
    if cs.get("full_cpu_h") is not None:
        n = int(C.get("cohort_size") or 0)
        cur = (cs.get("prices") or {}).get("currency", "")
        L += ["| Item | Per genome | Per %s genomes |" % format(n, ","), "|---|---|---|",
              "| full recomputation, %.1f CPU-h | %s %.2f to %.2f | %s %.0f to %.0f |" % (cs["full_cpu_h"], cur, *cs["full_per_genome"], cur, *(n * v for v in cs["full_per_genome"])),
              "| gl1-seq, %.1f CPU-h | %s %.2f to %.2f | %s %.0f to %.0f |" % (cs["gl1seq_cpu_h"], cur, *cs["gl1seq_per_genome"], cur, *(n * v for v in cs["gl1seq_per_genome"])),
              "| saved per update | %s %.2f to %.2f | %s %.0f to %.0f |" % (cur, *cs["saved_per_genome"], cur, *(n * v for v in cs["saved_per_genome"]))]
        if cs.get("sidecars_per_genome_year_archive") is not None:
            L.append("| sidecars (%.1f GB) kept a year, archive tier | %s %.2f | %s %.0f |" % (cs["sidecars_gb"], cur, cs["sidecars_per_genome_year_archive"], cur, n * cs["sidecars_per_genome_year_archive"]))
        if cs.get("retrieval_per_update") is not None:
            L.append("| sidecars brought back for an update | %s %.3f | %s %.0f |" % (cur, cs["retrieval_per_update"], cur, n * cs["retrieval_per_update"]))
        L += ["", "CPU-hours are this machine's hardware threads; prices: %s." % ((cs.get("prices") or {}).get("note") or "as configured")]
    else:
        L.append("Needs at least one verified sample-update pair.")
    rc = rep.get("records") or {}
    L += ["", "## Records and commitments", ""]
    if rc.get("objects"):
        L.append("%d records in `%s` (readable by its owner only), schema `%s`." % (rc["objects"], rc["records"], rc["schema"]))
        for b in rc.get("committed") or []:
            L.append("* Committed: batch %s, root `%s`, %d leaves (`%s`)." % (b["batch_id"], b["root"], b["size"], b["batch"]))
        if rc.get("batch"):
            L.append("* To commit: root `%s`, %d leaves (`%s`)%s. Committing puts the root on chain and nothing else "
                     "(pilot/README.md, step 7)." % (rc["root"], rc["size"], rc["batch"],
                                                      ", parent batch %s" % rc["parents"][0] if rc.get("parents") else ""))
        if rc.get("left_out_erased"):
            L.append("* Left out, unlinked for erasure in a committed batch: %d objects." % len(rc["left_out_erased"]))
    else:
        L.append("Not made yet (stage records).")
    L += ["", "## What was checked, and what it rests on", "",
          "* Identical means: `gl1seq compare-bam` finds the same alignment records in the same order (every field, every tag) "
          "and the same header lines, and `gl1seq compare-vcf` the same header and every call in every field.",
          "* The reads gl1-seq read from the archive gave the reads digest of the FASTQ the original analysis read "
          "(`gl1seq reads-digest`, method gl1seq-reads/1: names as the aligner read them, bases, qualities); a difference "
          "stops the run.",
          "* The CRAM, decoded by samtools and restored by `gl1seq bam-restore` (the RG tag's place, the header's @SQ lines), "
          "gave back the original BAM record for record before the BAM was removed; and every later decode was checked by "
          "the restore step against the original BAM's ordered digest (`gl1seq digest --bam`): %s." % restore_note(rows),
          "* Each update's certificates were verified against both references before any arm ran (`gsq engine-export`).",
          "* Reuse rests on the declared semantics of minimap2 -ax sr and bcftools mpileup/call named in each record "
          "(THEORY.md §14); the audits re-map a keyed sample of the reused pairs in every run and stop it on a difference.",
          "* Not covered: other aligners (BWA-MEM, DRAGEN), duplicate marking, base-quality recalibration, joint genotyping "
          "(pilot/BIOBANKS.md §4).", ""]
    return "\n".join(L)


# ------------------------------------------------------------------------------ status, main
def status(C: dict) -> None:
    print("pilot %s: work %s" % (C.get("institution") or "", C["work"]))
    for s in C["samples"]:
        res = load_res(C, "sample_" + s)
        ups = res.get("updates") or {}
        have = {"reads": bool(res.get("reads")), "original": bool(res.get("original")),
                "archive": bool((res.get("archive") or {}).get("done")),
                "update": any(CA.finished_arm(r.get("gl1seq")) or (r.get("gl1seq") or {}).get("dense") for r in ups.values()),
                "verify": any(r.get("exactness") for r in ups.values())}
        done = [st for st in SAMPLE_STAGES if have[st]]
        ex = ", ".join("%s %s" % (nm, "full recomputation by plan" if (r.get("gl1seq") or {}).get("dense") else
                                  {True: "exact", False: "NOT exact", None: "not verified"}[(r.get("exactness") or {}).get("exact")])
                       for nm, r in ups.items())
        print("  %-16s %s%s" % (s, " ".join(done) or "not started", ("; " + ex) if ex else ""))
    for k in ("records", "pilot_report"):
        print("  %-16s %s" % (k, "done" if load_res(C, k) else "-"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("init")
    i.add_argument("--config", required=True)
    i.add_argument("--work", required=True)
    i.add_argument("--sort-tmp")
    i.add_argument("--tools", required=True, help="tools.json written by bench/home/tools.py (pilot/setup.sh)")
    i.add_argument("--updates", required=True, help="updates.json written by pilot/make_update.py")
    i.add_argument("--update", action="append", default=[], help="an update to run (default: every update listed)")
    i.add_argument("--sample", action="append", default=[], required=True, help="CODE=FILE.cram or CODE=R1.fq.gz,R2.fq.gz")
    i.add_argument("--institution")
    r = sub.add_parser("run")
    r.add_argument("--config", required=True)
    r.add_argument("stages", nargs="*")
    t = sub.add_parser("status")
    t.add_argument("--config", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "init":
        init(a)
        return 0
    C = load(a.config)
    if a.cmd == "status":
        status(C)
        return 0
    want = a.stages or STAGES
    for st in want:
        if st not in STAGES:
            raise SystemExit("unknown stage %s (stages: %s)" % (st, " ".join(STAGES)))
    held = lock(C)
    try:
        CA.raise_open_file_limit()
        X = CA.ctx(C)
        t0 = time.time()
        for st in ("check", "references", "plans"):
            if st in want:
                print("=== %s" % st, flush=True)
                {"check": st_check, "references": st_references, "plans": st_plans}[st](X)
        sw = [s for s in SAMPLE_STAGES if s in want]
        if sw:
            for s in C["samples"]:
                print("=== sample %s: %s" % (s, " ".join(sw)), flush=True)
                run_sample(X, s, sw)
        for st in ("records", "report"):
            if st in want:
                print("=== %s" % st, flush=True)
                {"records": st_records, "report": st_report}[st](X)
        print("done in %.0f s" % (time.time() - t0))
    finally:
        held.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
