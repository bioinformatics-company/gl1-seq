"""The gl1-seq benchmark campaign on one machine (bench/v4/README.md, GO.md, engine/DESIGN.md).

  python3 -I bench/v4/campaign.py init --home ~/gsq --data /data/gsq     # writes ~/gsq/v62.json
  python3 -I bench/v4/campaign.py --config ~/gsq/v62.json all             # every stage, in order
  python3 -I bench/v4/campaign.py --config ~/gsq/v62.json e1              # or some stages
  python3 -I bench/v4/campaign.py --config ~/gsq/v62.json status          # with the verdict so far

Stages (in this order for `all`; every step resumes from its marker):
  check       machine, tools, disks (model, file system, trim, write rate); versions recorded
  smoke       two small synthetic updates end to end (original, full, gl1-seq, exactness): minutes;
              the campaign stops here if the machine's tools or the engine do not reproduce full
  references  old and new references: faidx, minimap2 indexes, calling tiles
  plans       per update: gsq engine-export (certificates verified) and gl1seq prep
  pilot       every arm of every E1 update on a 1% keyed subsample, before the days of runs
  original    the main sample's original analysis (old reference), with its reach file and the
              record of its reads
  e9          the planner's estimates for every update and rule: from the first pairs of the input,
              and from a keyed subsample drawn across all of it
  e1          the main sample, every update: full, gl1-seq (rules; on the headline update also the
              earlier alignment rules and the calls without the reach check), competitors;
              exactness, accuracy against the truth sets by stratum
  e2          replicates of the gl1-seq arms (and of one full arm)
  e6          successive documented corrections (grc-v1, then grc-v2 from its merged outputs)
  e5          coverage scaling (keyed subsamples)
  e4          thread scaling (keyed subsample)
  e10         a CRAM-only archive: the original as CRAM 3.0 and 3.1 (sizes, times, the round trip),
              gl1-seq reading the pairs from the alignment and full recomputation from a rebuilt
              FASTQ, each from CRAM to CRAM (e10_updates)
  e12         successive moving updates on a keyed subsample: a rearrangement, then a second one of
              the same sequence from the first's gl1-seq outputs, under each moving rule
  e11         another assembly: the main sample on T2T-CHM13v2.0 and the published change to its
              analysis set (chrY's pseudoautosomal regions masked): original, full, gl1-seq
  e3          the cohort: more genomes (HG002 and HG005 from their FASTQ files, others from their
              CRAM), the headline update, full and gl1-seq; for HG002 also the competitors, scored
              against its benchmark and the medically relevant genes benchmark
  e7          synthetic updates made to break the rules (engine/tests/adversarial.py), and targeted
              cases (engine/tests/targeted.py: indel alleles that reach far along a repeat, seeds at
              the aligner's occurrence filter, chains of moves)
  report      results/v4_campaign.json and results/V4_RESULTS.md
A difference from full recomputation is a result: the run records it and goes on.
"""
from __future__ import annotations

import argparse
import fcntl
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import arms as A  # noqa: E402
import disk_probe as DISK  # noqa: E402
import evaluate as EV  # noqa: E402
import hw  # noqa: E402
from runner import CheckFailed, Proc, Runner, StepError  # noqa: E402

STAGES = ["check", "smoke", "references", "plans", "pilot", "original", "reports", "e9", "e1", "e2", "e6", "e5", "e4", "e10", "e12",
          "e11", "e3", "e7", "report"]
ARMS = ["full", "gl1seq", "leviosam2", "airlift", "crossmap_bam", "crossmap_vcf", "crossmap_vcf_norm", "bcftools_liftover",
        "bcftools_liftover_norm", "region_remap", "region_remap_wide", "region_remap_wide_evidence"]
# arms that lift the old calls and write no alignments
VCF_ONLY = ("crossmap_vcf", "crossmap_vcf_norm", "bcftools_liftover", "bcftools_liftover_norm")
# 5.11.5: arms a configuration written by an earlier release does not name. Each comes after the
# arm it varies wherever that arm is listed (competitor_arms, cohort_arms), unless the configuration
# says "later_arms": false: the lift-over tools on normalised input, and the wide region re-mapping
# with gl1-seq's call planning (the second review of the paper asked for the three)
LATER_ARMS = [("crossmap_vcf", "crossmap_vcf_norm"), ("bcftools_liftover", "bcftools_liftover_norm"),
              ("region_remap_wide", "region_remap_wide_evidence"),
              # 5.11.7: AirLift (the third review of the paper), after LevioSAM2, on the updates in airlift_updates
              ("leviosam2", "airlift")]
# 5.11.7: settings a configuration written by an earlier release does not hold
LATER_DEFAULTS = {"airlift_updates": ["grc-v2", "rearrange"], "airlift_error_rate": 0.04, "airlift_disk_factor": 3.5,
                  "restore_full_bam": True}


def add_later_arms(C: dict) -> dict:
    for k, v in LATER_DEFAULTS.items():
        C.setdefault(k, json.loads(json.dumps(v)))
    comp = C.setdefault("competitors", {})
    env = os.path.join(C.get("home") or os.path.expanduser("~/gsq"), "v4airlift", "bin")
    for k, exe in (("fastremap", "FastRemap"), ("bwa", "bwa"), ("seqtk", "seqtk")):
        comp.setdefault(k, os.path.join(env, exe))
    if C.get("later_arms", True) is False:
        return C
    lists = [C.get("competitor_arms")] + list((C.get("cohort_arms") or {}).values())
    for L in lists:
        if not isinstance(L, list):
            continue
        for base, new in LATER_ARMS:
            if base in L and new not in L:
                L.insert(L.index(base) + 1, new)
    return C


# ----------------------------------------------------------------------------- configuration
CAMPAIGN = "v62"    # 5.11.18: the paper's campaign, run once from the start with the release that
                    # fixed everything v60 and v61 showed (v61, v60, v59 and v50 are left as they are)


def init(home: str, data: str, path: str) -> None:
    home, data = os.path.abspath(os.path.expanduser(home)), os.path.abspath(os.path.expanduser(data))
    # the campaign's name is its configuration's (v62.json: work DATA/v62, sort scratch HOME/sorttmp/v62)
    name = os.path.splitext(os.path.basename(path))[0] or CAMPAIGN
    # 5.7: threads, samtools sort's budgets and E4's thread counts follow the machine the campaign
    # runs on ("auto", resolved at each start by hw.resolve; a number stays a number)
    m = hw.machine()
    try:
        with open(os.path.join(home, "ref", "updates.json")) as f:
            U = json.load(f)
    except OSError:
        U = {"updates": {}}
    tj = os.path.join(home, "tools", "tools.json")
    tools = {}
    if os.path.exists(tj):
        with open(tj) as f:
            tools = json.load(f)["programs"]
    env = os.path.join(home, "v4env")
    C = {
        "_note": "gl1-seq campaign settings (bench/v4/GO.md). Same thread budget for every arm.",
        "root": ROOT, "home": home, "data": data, "work": os.path.join(data, name),
        "sort_tmp": os.path.join(home, "sorttmp", name), "campaign": name,
        "threads": "auto", "sort_mem_total_mb": "auto", "standalone_sort_mem_total_mb": "auto",
        "tools": {"samtools": tools.get("samtools", "samtools"), "bcftools": tools.get("bcftools", "bcftools"),
                  "bcftools_gsq": tools.get("bcftools_gsq", ""),
                  "minimap2": tools.get("minimap2", "minimap2"), "minimap2_ht3": tools.get("minimap2_ht3", ""),
                  "minimap2_ht": tools.get("minimap2_ht") or tools.get("minimap2_ht3", ""),
                  "minimap2_ht5": tools.get("minimap2_ht5", ""),
                  "bcftools_liftover": tools.get("bcftools_liftover", ""), "bcftools_plugins": tools.get("bcftools_plugins", ""),
                  "wgsim": tools.get("wgsim", "wgsim"),
                  "gl1seq": os.path.join(ROOT, "engine", "target", "release", "gl1seq"), "python": sys.executable},
        "competitors": {"leviosam2": os.path.join(env, "bin", "leviosam2"), "crossmap": os.path.join(env, "bin", "CrossMap"),
                        "rtg": os.path.join(env, "bin", "rtg"),
                        # 5.11.7: AirLift's programs, in an environment of their own with AirLift's pinned versions
                        "fastremap": os.path.join(home, "v4airlift", "bin", "FastRemap"),
                        "bwa": os.path.join(home, "v4airlift", "bin", "bwa"), "seqtk": os.path.join(home, "v4airlift", "bin", "seqtk")},
        "old_reference": U.get("old_reference", os.path.join(home, "ref", "old.fa")),
        "updates_json": os.path.join(home, "ref", "updates.json"),
        # 5.11 (v60): the headline update is a published reference (GIAB's GRCh38 with the false
        # duplications and contamination masked, second release), first of E1; the others are constructed
        "e1_updates": ["grc-v2", "rearrange", "major-snv", "major"],
        "headline_update": "grc-v2",
        # on the headline update: gl1-seq under the earlier alignment rules as well (/3 block, /4
        # vanish, /8 local8; zone_rule is the arm named gl1seq), and once without the reach check
        "zone_variants": ["block", "vanish", "local8"], "reach_ablation": True,
        "moving_rules": ["stationary", "tie-free"],
        "e6_chain": ["grc-v1", "grc-v1+grc-v2"],
        "moves_chain": ["rearrange", "rearrange+rearrange2"], "moves_fraction": 0.17,
        "e11": {"update": "chm13-maskedY", "fraction": 1.0},
        "competitor_arms": ["leviosam2", "airlift", "crossmap_bam", "crossmap_vcf", "crossmap_vcf_norm", "bcftools_liftover",
                            "bcftools_liftover_norm", "region_remap", "region_remap_wide", "region_remap_wide_evidence"],
        # 5.11.7: AirLift on the published update and the rearrangement (its exact chain splits at every
        # changed base: the updates of scattered substitutions are outside its design)
        "airlift_updates": ["grc-v2", "rearrange"], "airlift_error_rate": 0.04, "airlift_disk_factor": 3.5,
        "restore_full_bam": True,
        # the loci a changed interval's reads move to (for the masked false duplications, FixItFelix's
        # list names them): region_remap_wide re-maps them too, and accuracy is also given there
        "partner_beds": {"grc-v2": "fixitfelix:duplicated.bed", "grc-v1": "fixitfelix:duplicated.bed",
                         "grc-v1+grc-v2": "fixitfelix:duplicated.bed"},
        "region_remap_wide_pad": 5000,
        "samples": {"NA12878": [os.path.join(data, "reads", "NA12878_1.fq.gz"), os.path.join(data, "reads", "NA12878_2.fq.gz")]},
        "main_sample": "NA12878",
        # unrelated genomes: HG002 and HG005 from Google's PCR-free FASTQ files (fetch.py reads:S),
        # HG00096 and NA19240 from their 1000 Genomes CRAM
        "cohort": ["HG002", "HG005", "HG00096", "NA19240"], "cohort_updates": ["grc-v2"],
        "read_sources": {"HG002": "reads", "HG005": "reads"},
        "cohort_arms": {"HG002": ["full", "gl1seq", "leviosam2", "airlift", "crossmap_vcf", "crossmap_vcf_norm", "bcftools_liftover",
                                  "bcftools_liftover_norm", "region_remap", "region_remap_wide", "region_remap_wide_evidence"]},
        "truth": {"NA12878": "truth_NA12878", "HG002": "truth_HG002", "HG005": "truth_HG005"},
        "truth_extra": {"HG002": {"CMRG": "truth_HG002_CMRG"}},
        "replicates": 3, "replicate_full_update": "grc-v2",
        "coverage_fractions": [0.17, 0.5], "thread_counts": "auto",
        "thread_fraction": 0.067, "e10_updates": ["grc-v2"],
        "planner_pairs": 2000000, "dense_cutoff": 0.5, "planner_threshold": 0.85, "scaling_update": "grc-v2",
        # the disk before every timed arm (bench/v4/disk_probe.py): trimmed when sudo allows
        # fstrim (GO.md B4), its write rate measured, the arm held back while it is below the floor
        "disk_settle": True, "fstrim": "auto", "disk_probe_mb": 2048, "disk_min_write_mb_s": 300, "disk_wait_max_s": 900,
        "call_reach": True, "reads_check": True, "e7_seeds": 200, "e7_targeted_seeds": 10,
        "crossmap_chunks_per_thread": 3, "crossmap_fold": 3.0, "crossmap_sort_mem": "400M", "leviosam2_min_score": 200,
        "audit_fraction": 0.0001, "audit_vanish_fraction": 0.001, "call_audit_fraction": 0.01, "audit_key": os.urandom(16).hex(),
        "tiles_mean": 5000, "call_batch": True, "stream_calls": True, "call_batch_control": 2000, "call_batch_control_deep": 1000, "zone_rule": "local", "merge_bam_output": True, "window": 2000, "pad": 1000,
        "keep_bams": False, "merge_out_format": "raw", "min_free_gb_work": 350, "min_free_gb_sort_tmp": 70,
        "pilot_fraction": 0.01, "original_control": True,
        "confirm_inexact": True, "confirm_rerun_arm": True,
        # 5.11.12: a problem in the pilot (an arm or an evaluation that failed on the 1% subsample, a
        # difference that did not come back) stops the campaign before its days of runs
        "pilot_problems_stop": True,
        # 5.11.13: the check stops the campaign until the whole machine is recorded: the memory
        # modules (HOME/dmidecode-memory.txt), the CPU's energy counter when it has one, its temperature
        "complete_machine_record": True,
        "old_campaign_config": os.path.join(home, "campaign.json") if os.path.exists(os.path.join(home, "campaign.json")) else "",
    }
    if os.path.exists(path):
        raise SystemExit("%s exists: edit it, or remove it to start again" % path)
    with open(path, "w") as f:
        json.dump(C, f, indent=1)
    v = hw.auto_values(m)
    print("wrote", path)
    print("this machine: %s; threads, sort budgets and E4's thread counts are \"auto\": here %d threads, sort %d MB beside the "
          "aligner and %d MB alone, E4 %s" % (hw.describe(m), v["threads"], v["sort_mem_total_mb"], v["standalone_sort_mem_total_mb"],
                                              v["thread_counts"]))


def load(path: str) -> dict:
    with open(path) as f:
        C = json.load(f)
    for k in ("work", "sort_tmp", "home", "data"):
        if k in C:
            C[k] = os.path.abspath(os.path.expanduser(C[k]))
    C["_path"] = os.path.abspath(path)
    return hw.resolve(add_later_arms(C))


def updates(C: dict) -> dict:
    with open(C["updates_json"]) as f:
        U = json.load(f)["updates"]
    out = {}
    for nm, e in U.items():
        out[nm] = {"name": nm, "new_reference": e["new_reference"], "certificates": e["certificates"],
                   "after": e.get("after"), "old_reference": e.get("old_reference") or C["old_reference"],
                   "stats": e.get("stats", {}), "kind": e.get("kind") or nm.rsplit("+", 1)[-1],
                   "documented": e.get("documented")}
        pb = resolve_source_file(C, (C.get("partner_beds") or {}).get(nm))
        if pb:
            out[nm]["partner_bed"] = pb
    return out


def resolve_source_file(C: dict, spec: Optional[str]) -> Optional[str]:
    """A file named in the configuration as a path, or as SOURCE:ENDING (the downloaded file of that
    source of bench/home/sources.json whose name ends so); None when it is not there."""
    if not spec:
        return None
    if os.path.exists(os.path.expanduser(spec)):
        return os.path.abspath(os.path.expanduser(spec))
    src, _, ending = spec.partition(":")
    got = [p for p in lock_paths(C, src) if p.endswith(ending)]
    return got[0] if got else None


def wanted_updates(C: dict) -> List[str]:
    """Every update a stage of this configuration runs, in the order of first use."""
    names = list(C.get("e1_updates") or []) + list(C.get("e6_chain") or []) + list(C.get("cohort_updates") or [])
    names += list(C.get("e10_updates") or []) + list(C.get("moves_chain") or [])
    names += [C[k] for k in ("replicate_full_update", "scaling_update", "headline_update") if C.get(k)]
    if (C.get("e11") or {}).get("update"):
        names.append(C["e11"]["update"])
    return list(dict.fromkeys(names))


def ctx(C: dict) -> A.Ctx:
    W = C["work"]
    os.makedirs(W, exist_ok=True)
    env = dict(os.environ)
    if C.get("pythonpath"):
        env["PYTHONPATH"] = C["pythonpath"]
    R = Runner(os.path.join(W, "state"), os.path.join(W, "logs"), env, stall_s=float(C.get("stall_s", 3600)))
    return A.Ctx(C, R)


def save_result(C: dict, name: str, obj: dict) -> str:
    d = os.path.join(C["work"], "results")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, name + ".json")
    with open(p + ".tmp", "w") as f:
        json.dump(obj, f, indent=1, default=str)
    os.replace(p + ".tmp", p)
    return p


def lock_paths(C: dict, source: str):
    p = os.path.join(C["data"], "data", "sources.lock.json")
    try:
        with open(p) as f:
            lock = json.load(f)
    except OSError:
        return []
    return sorted(v["path"] for v in lock.values() if v.get("source") == source and os.path.exists(v["path"]))


# ----------------------------------------------------------------------------- stages
def release_version() -> str:
    """The gl1-seq release these scripts come from (gl1seq/__init__.py beside them; 5.11.13)."""
    try:
        with open(os.path.join(ROOT, "gl1seq", "__init__.py")) as f:
            for line in f:
                if line.startswith("__version__"):
                    return line.split("=", 1)[1].strip().strip("\"'")
    except OSError:
        pass
    return "?"


def tool_version(exe: str, name: str) -> str:
    """A program's version line: from `--version`, `version` or its usage text, whichever names one."""
    import re
    pat = re.compile(r"(version[: ]+v?\d[\w.\-+]*|\bv?\d+\.\d+[\w.\-+]*)", re.I)
    for args in ([exe, "version"] if name in ("gl1seq", "rtg") else [exe, "--version"], [exe, "version"], [exe]):
        try:
            p = subprocess.run(args, capture_output=True, text=True, timeout=60)
        except subprocess.TimeoutExpired:
            continue
        text = (p.stdout or "") + "\n" + (p.stderr or "")
        if "Traceback" in text:
            continue
        for line in text.splitlines():
            if pat.search(line) and not re.search(r"invalid|unknown|unrecognized|error", line, re.I):
                return line.strip()[:200]
    return "?"


def airlift_version(exe: str, name: str) -> str:
    """bwa and seqtk print their version in their usage text; FastRemap names none (its package's
    version is in the environment's conda-meta)."""
    import glob
    import re
    if name == "fastremap":
        meta = sorted(glob.glob(os.path.join(os.path.dirname(os.path.dirname(exe)), "conda-meta", "fastremap-bio-*.json")))
        return os.path.basename(meta[-1])[:-5] if meta else "FastRemap"
    try:
        p = subprocess.run([exe], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return "?"
    m = re.search(r"Version:\s*(\S+)", (p.stdout or "") + (p.stderr or ""))
    return "%s %s" % (name, m.group(1)) if m else "?"


def st_check(X: A.Ctx) -> dict:
    C = X.C
    info = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "host": platform.node(), "machine": platform.machine(),
            "cores": os.cpu_count(), "python": sys.version.split()[0], "tools": {}, "problems": [], "notes": [],
            "hardware": C.get("_machine"), "settings": {k: C.get(k) for k in hw.AUTO_KEYS}, "auto": C.get("_auto", [])}
    try:
        with open("/proc/meminfo") as f:
            info["memory_gb"] = int(f.readline().split()[1]) / 1024 / 1024
        with open("/proc/cpuinfo") as f:
            info["cpu"] = [l.split(":", 1)[1].strip() for l in f if l.startswith("model name")][0]
    except (OSError, IndexError):
        pass
    for k, v in C["tools"].items():
        if k in ("python", "bcftools_plugins", "bcftools_liftover") or not v:
            continue
        exe = v[0] if isinstance(v, list) else v
        try:
            info["tools"][k] = tool_version(exe, k)
        except (OSError, subprocess.TimeoutExpired) as e:
            info["problems"].append("%s (%s) does not run: %s" % (k, exe, e))
    if "airlift" in set(C.get("competitor_arms") or []) | {a for v in (C.get("cohort_arms") or {}).values() for a in (v or [])}:
        # 5.11.7: AirLift's programs (setup.sh installs them with AirLift's pinned versions)
        miss = A.airlift_missing(X)
        if miss:
            info["notes"].append("AirLift: %s (bash bench/v4/setup.sh installs them): its arm is left out" % miss)
        for k in A.AIRLIFT_TOOLS:
            v = C["competitors"].get(k)
            if v and not isinstance(v, list) and os.path.exists(v):
                info["tools"][k] = airlift_version(v, k)
    for k, v in C.get("competitors", {}).items():
        if k not in ("leviosam2", "crossmap", "rtg"):
            continue
        if not v or not os.path.exists(v):
            info["notes"].append("competitor %s is not installed (%s): its arm is left out" % (k, v))
        else:
            try:
                info["tools"][k] = tool_version(v, k)
            except (OSError, subprocess.TimeoutExpired):
                info["tools"][k] = v
    for k in ("work", "sort_tmp"):
        os.makedirs(C[k], exist_ok=True)
        info["free_gb_" + k] = shutil.disk_usage(C[k]).free / 1e9
    probs, notes = disk_problems(C)
    info["problems"] += probs
    info["notes"] += notes
    # 5.11: what the campaign's disk is and how it writes now (bench/v4/disk_probe.py). v59 ran on a
    # disk trimmed once a week while it wrote and deleted about a terabyte a day
    info["disk"] = {k: DISK.device_info(C[k]) for k in ("work", "sort_tmp")}
    info["disk_temps_c"] = DISK.nvme_temps()
    if C.get("disk_settle", True):
        try:
            info["disk_settle"] = DISK.settle_disk(C, [p for p in dict.fromkeys((C["work"], C["sort_tmp"]))])
        except OSError as e:
            info["disk_settle"] = {"error": str(e)[-300:]}
        ds = info["disk_settle"]
        d0 = info["disk"]["work"]
        if d0.get("takes_trim") and not d0.get("mounted_with_discard") and not (ds.get("trim") or {}).get("allowed"):
            info["notes"].append("the campaign may not trim its disk (%s on %s, mounted without discard; weekly timer %s): a campaign "
                                 "writes and deletes about a terabyte a day, and a disk that is not told which blocks are free "
                                 "writes slowly. One line lets the campaign trim before each arm (GO.md B4): "
                                 "echo \"$USER ALL=(root) NOPASSWD: /usr/sbin/fstrim\" | sudo tee /etc/sudoers.d/gsq-fstrim"
                                 % (d0.get("model") or d0.get("device") or "?", d0.get("mount") or "?", d0.get("fstrim_timer") or "?"))
        if ds.get("below_floor"):
            info["notes"].append("the disk writes at %s MB/s now, below disk_min_write_mb_s (%s): arms wait for it before they start "
                                 "(python3 -I bench/v4/disk_probe.py %s --gb 100 shows its rate over a long write)"
                                 % (ds.get("write_mb_s"), C.get("disk_min_write_mb_s", 300), C["work"]))
        if d0.get("rotational"):
            info["notes"].append("the work folder is on a rotating disk: every arm's time is then mostly the disk's")
    if "bcftools_liftover" in C.get("competitor_arms", []):
        if A.liftover_env(X) is None:
            info["notes"].append("BCFtools/liftover is not built (bench/home/tools.py builds it into TOOLS/bcftools-liftover when its "
                                 "source compiles against bcftools 1.21): its arm is left out")
        else:
            info["tools"]["bcftools_liftover"] = liftover_version(X)
    gov = "/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor"
    if os.path.exists(gov):
        with open(gov) as f:
            info["cpu_governor"] = f.read().strip()
    # 4.1: align/minimap2-sr/4 (the vanish rule) reads the footprints of minimap2-gsq-ht4; 5.1's
    # local rule (/6) also the tie positions of gsq-ht5 when the original analysis has them
    info["zone_rule"] = C.get("zone_rule", "local")
    if info["zone_rule"] in ("vanish", "local", "local5", "local6", "local7", "local8"):
        vh = X.ht_version()
        if not vh.endswith(("gsq-ht4", "gsq-ht5")):
            info["problems"].append("zone_rule is %s but the reporting minimap2 (%s) prints %r, not a gsq-ht4 or gsq-ht5 version: "
                                    "run bench/v4/setup.sh (it builds minimap2-ht5), or set zone_rule to block"
                                    % (info["zone_rule"], X.mm2_ht, vh))
        else:
            h = ht4_harnesses(C, X.mm2_ht)
            info["ht4_harnesses"] = h
            if h.get("ok") is False:
                info["problems"].append("the reporting minimap2 (%s) fails its report's harnesses, on which the vanish rule rests: "
                                        "%s (see %s)" % (X.mm2_ht, h.get("error", "a case is not flagged in every order"), h.get("json")))
            elif h.get("ok") is None:
                info["notes"].append("the ht4 harnesses were not run here (%s); tools.json records them for the build" % h.get("why"))
    # 4.2: batched calls (call/bcftools-mpileup/5) need the gsq-b1 build of bcftools
    info["call_batch"] = bool(C.get("call_batch", False))
    if info["call_batch"]:
        bv = info["tools"].get("bcftools_gsq", "")
        if "gsq-b1" not in str(bv):
            info["problems"].append("call_batch is on but tools.bcftools_gsq (%r) prints %r, not bcftools 1.21-gsq-b1: "
                                    "run bench/v4/setup.sh (bench/home/tools.py builds it), or set call_batch to false"
                                    % (C["tools"].get("bcftools_gsq", ""), bv))
    # one campaign at a time on this machine: every arm is timed (a 4.0 campaign kept to be resumed,
    # the 3.3 data stages, another configuration)
    for lp, holder in other_campaigns(C):
        info["problems"].append("another campaign runs on this machine (%s, %s): every arm is timed, so stop it or "
                                "let it finish first (python3 -I bench/v4/stop_campaign.py ITS_CONFIG stops one)"
                                % (os.path.dirname(lp), holder))
    # 5.7: what the arms' cool-down reads (Intel's package zone, or a Ryzen's k10temp through hwmon)
    from runner import _cpu_zones, max_temp_c
    info["cpu_temperature_inputs"] = _cpu_zones()
    info["cpu_temperature_c"] = max_temp_c()
    if not info["cpu_temperature_inputs"]:
        info["notes"].append("no CPU temperature sensor found (thermal zones, k10temp, coretemp): arms start without waiting "
                             "for the CPU to cool below cool_below_c (sudo modprobe k10temp on AMD, coretemp on Intel)")
    info["rapl_readable"] = os.access("/sys/class/powercap/intel-rapl:0/energy_uj", os.R_OK)
    if not info["rapl_readable"] and not C.get("complete_machine_record"):
        info["notes"].append("RAPL energy is not readable: sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj "
                             "records package energy per step (optional)")
    # 5.11.13: the whole machine for the record (hw.platform_info: board, firmware, system, CPU policy,
    # swap, memory modules) and the release whose scripts run the campaign
    info["platform"] = hw.platform_info(C.get("home"))
    info["gl1seq_release"] = release_version()
    mm = info["platform"].get("memory_modules")
    gaps = []
    if not mm:
        gaps.append("the memory modules are not recorded: save them once with "
                    "sudo dmidecode -t memory > %s (dmidecode needs root; GO.md M0)"
                    % os.path.join(C.get("home") or "~/gsq", hw.MODULES_FILE))
    elif not mm.get("fits_this_machine"):
        gaps.append("the memory modules in %s (%.0f GB, saved %s) do not fit this machine's %.0f GB: save them again "
                    "(sudo dmidecode -t memory > %s)" % (mm["file"], mm.get("total_gb") or 0, mm.get("taken"),
                                                         info.get("memory_gb") or 0, mm["file"]))
    if not info["rapl_readable"] and os.path.exists("/sys/class/powercap/intel-rapl:0/energy_uj"):
        gaps.append("the CPU's energy counter is there but not readable, so no step records its energy: "
                    "sudo chmod a+r /sys/class/powercap/intel-rapl:0/energy_uj (again after every reboot; GO.md M0)")
    if not info["cpu_temperature_inputs"]:
        gaps.append("no CPU temperature sensor: sudo modprobe k10temp (AMD) or coretemp (Intel)")
    # a campaign that is to record its whole machine (5.11.13: every configuration init writes) does
    # not start without these; any other takes them as notes
    if C.get("complete_machine_record"):
        info["problems"] += gaps
    else:
        info["notes"] += [g for g in gaps if g not in info["notes"]]
    print("machine: %s; %s; board %s %s, BIOS %s (%s); %s, kernel %s; CPU %s/%s, boost %s" % (
        hw.describe(C.get("_machine") or hw.machine()), hw.modules_summary(mm),
        info["platform"]["dmi"].get("board_vendor") or "?", info["platform"]["dmi"].get("board_name") or "?",
        info["platform"]["dmi"].get("bios_version") or "?", info["platform"]["dmi"].get("bios_date") or "?",
        info["platform"].get("os") or "?", info["platform"].get("kernel"), info["platform"].get("cpu_driver") or "?",
        info["platform"].get("cpu_governor") or "?", info["platform"].get("cpu_boost") or "?"), flush=True)
    save_result(C, "check", info)
    for n in info["notes"]:
        print("note:", n)
    if info["problems"]:
        raise SystemExit("; ".join(info["problems"]))
    return info


def liftover_version(X: A.Ctx) -> str:
    """The plugin's own version line (`bcftools +liftover --version` prints it with bcftools')."""
    exe = X.C["tools"]["bcftools_liftover"]
    try:
        q = subprocess.run((list(exe) if isinstance(exe, list) else [exe]) + ["+liftover", "--version"], capture_output=True, text=True,
                           timeout=60, env=A.liftover_env(X))
        lines = [x.strip() for x in (q.stdout + "\n" + q.stderr).splitlines() if x.strip()]
        return "; ".join(lines[:2])[:200] if lines else "?"
    except (OSError, subprocess.TimeoutExpired) as e:
        return "does not run: %s" % e


def disk_problems(C: dict) -> Tuple[List[str], List[str]]:
    """Free space against the campaign's peak (bench/v4/GO.md B3): the work folder holds the main
    sample's original analysis all along, and at its peak an E1 update's or a cohort sample's BAM
    files and reads (about 400 GB at 30x); the sort scratch about one 30x BAM while sorting. A step
    that runs out of space fails, and the campaign records it and goes on, losing days: below
    `min_free_gb_work` / `min_free_gb_sort_tmp` (GB) the check stops; below 500 GB it warns. Folders
    on one disk share their free space."""
    need = {"work": float(C.get("min_free_gb_work", 350)), "sort_tmp": float(C.get("min_free_gb_sort_tmp", 70))}
    free, dev = {}, {}
    for k in need:
        os.makedirs(C[k], exist_ok=True)
        free[k] = shutil.disk_usage(C[k]).free / 1e9
        dev[k] = os.stat(C[k]).st_dev
    probs, notes = [], []
    if dev["work"] == dev["sort_tmp"]:
        total = need["work"] + need["sort_tmp"]
        if free["work"] < total:
            probs.append("%.0f GB free on the disk of %s and %s; the campaign needs about %.0f GB there at its peak "
                         "(GO.md B3 says what can be freed; or lower min_free_gb_work and min_free_gb_sort_tmp)"
                         % (free["work"], C["work"], C["sort_tmp"], total))
    else:
        for k, gb in need.items():
            if free[k] < gb:
                probs.append("%.0f GB free for %s (%s); the campaign needs about %.0f GB there at its peak "
                             "(GO.md B3 says what can be freed; or lower min_free_gb_%s)" % (free[k], k, C[k], gb, k))
    if not probs and free["work"] < 500 and need["work"] >= 350:
        notes.append("%.0f GB free for the work folder: enough by the estimate, with little margin" % free["work"])
    return probs, notes


def other_campaigns(C: dict) -> List[Tuple[str, str]]:
    """The campaign locks under the data folder (DATA/*/campaign.lock: v4, v41, v42, the 3.3 campaign's
    work) other than this campaign's, that a running campaign holds: [(lock, what it says)]."""
    import glob
    mine = os.path.realpath(os.path.join(C["work"], "campaign.lock"))
    out = []
    for lp in sorted(glob.glob(os.path.join(os.path.expanduser(C.get("data", "")), "*", "campaign.lock"))):
        if os.path.realpath(lp) == mine:
            continue
        try:
            with open(lp, "a+") as f:
                try:
                    fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    fcntl.flock(f, fcntl.LOCK_UN)
                    continue
                except OSError:
                    f.seek(0)
                    out.append((lp, "campaign.py PID " + (f.read().strip() or "?")))
        except OSError:
            continue
    return out


def ht4_harnesses(C: dict, exe: str) -> dict:
    """bench/minimap2_ht/harness on the very build the original analyses use (its source tree beside
    the binary, as tools.py leaves it): every decision the ht4 report covers is flagged in both
    orders, and removing anchors changes a chain only when the report says it may. The result is
    kept per binary (SHA-256), so a resumed campaign does not run them again."""
    import hashlib
    src = os.path.dirname(os.path.realpath(exe))
    out = os.path.join(C["work"], "check", "harness_ht4.json")
    try:
        with open(exe, "rb") as f:
            digest = hashlib.sha256(f.read()).hexdigest()
    except OSError as e:
        return {"ok": None, "why": "cannot read %s: %s" % (exe, e)}
    try:
        with open(out) as f:
            prev = json.load(f)
        if prev.get("minimap2_sha256") == digest and prev.get("all_flagged_in_both_orders") is not None:
            return {"ok": bool(prev["all_flagged_in_both_orders"]), "json": out, "cached": True}
    except (OSError, ValueError):
        pass
    if not os.path.exists(os.path.join(src, "libminimap2.a")) or not os.path.exists(os.path.join(src, "mmpriv.h")):
        return {"ok": None, "why": "no minimap2 source tree with libminimap2.a beside %s" % exe}
    os.makedirs(os.path.dirname(out), exist_ok=True)
    try:
        q = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "bench", "minimap2_ht", "harness", "run_harnesses.py"),
                            src, "--json", out + ".tmp"], capture_output=True, text=True, timeout=3600)
    except (OSError, subprocess.TimeoutExpired) as e:
        return {"ok": False, "json": out, "error": "the harnesses did not run: %s" % e}
    try:
        with open(out + ".tmp") as f:
            res = json.load(f)
    except (OSError, ValueError):
        return {"ok": False, "json": out, "error": "the harnesses stopped: %s" % (q.stderr.strip().splitlines() or ["?"])[-1][:300]}
    res["minimap2_sha256"] = digest
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    os.remove(out + ".tmp")
    return {"ok": bool(res.get("all_flagged_in_both_orders")) and q.returncode == 0, "json": out}


def st_references(X: A.Ctx) -> dict:
    C = X.C
    U = updates(C)
    out = {"old": A.prepare_reference(X, C["old_reference"], "old")}
    want = [nm for nm in wanted_updates(C) if nm in U]
    for nm in wanted_updates(C):
        if nm not in U:
            print("note: update %s is not built (bench/home/make_updates.py): left out" % nm)
    news = {U[nm]["new_reference"] for nm in want}
    for nm in want:
        # an update of another old reference (5.11, E11: T2T-CHM13) brings that reference with it
        o = U[nm]["old_reference"]
        if o != C["old_reference"] and o not in news and "old " + o not in out:
            out["old " + o] = A.prepare_reference(X, o, "old-" + os.path.splitext(os.path.basename(o))[0])
        out[nm] = A.prepare_reference(X, U[nm]["new_reference"], nm)
    return out


def st_plans(X: A.Ctx) -> dict:
    C = X.C
    U = updates(C)
    out = {}
    for nm in wanted_updates(C):
        if nm not in U:
            continue
        u = U[nm]
        out[nm] = A.update_plan(X, u, u["old_reference"])
        out[nm]["info"] = A.plan_info(X, u)
    # what each update is, with the record of where it came from (documented updates: the published
    # file, the publisher's list and the difference found; bench/home/make_updates.py)
    save_result(C, "plans", {k: {"export_s": v["export"]["wall_s"], "prep_s": v["prep"]["wall_s"], **v["info"],
                                 "kind": U[k].get("kind"), "after": U[k].get("after"), "documented": U[k].get("documented"),
                                 "old_reference": U[k]["old_reference"], "new_reference": U[k]["new_reference"],
                                 "certificates": {"count": len(U[k]["certificates"]),
                                                  "bytes": (U[k].get("stats") or {}).get("bytes"),
                                                  "build_s": (U[k].get("stats") or {}).get("build_s"),
                                                  "verify_s": (U[k].get("stats") or {}).get("verify_s")}}
                             for k, v in out.items()})
    return out


def old_of(C: dict, sample: str, r1: str, r2: str, fa: str, W: str) -> dict:
    P = os.path.join(W, sample)
    return {"bam": P + ".old.bam", "vcf": P + ".old.vcf", "names": P + ".names", "ties": P + ".ties",
            "foot": P + ".foot", "tiles": A.tiles_path_of(C, fa), "r1": r1, "r2": r2, "fa": fa,
            "reach": P + ".old.bam.reach", "reads_json": P + ".reads.json", "header": P + ".old.bam.header"}


def st_original(X: A.Ctx, sample: str) -> dict:
    C = X.C
    r1, r2 = C["samples"][sample]
    W = os.path.join(C["work"], sample, "original")
    recs = A.original(X, sample, r1, r2, C["old_reference"], W)
    res = {k: v for k, v in recs.items()}
    if C.get("original_control", True):
        try:
            res["control"] = A.original_control(X, sample, r1, r2, C["old_reference"], W)
        except StepError as e:
            res["control"] = {"error": str(e)[-2000:]}
    # 5.11: what gl1-seq keeps beside the BAM and the calls to make this analysis updatable (sizes),
    # the reach file's report and the record of the reads
    P = os.path.join(W, sample)
    side = {"names": P + ".names", "ties": P + ".ties", "footprints": P + ".foot", "ordinal sidecar": P + ".old.bam.gord",
            "reach": P + ".old.bam.reach", "reads record": P + ".reads.json", "header": P + ".old.bam.header",
            "calling tiles": A.tiles_path_of(C, C["old_reference"])}
    before = load_result(C, "original_%s" % sample) or {}       # sizes seen earlier stay when a file was removed since
    res["side_files"] = dict(before.get("side_files") or {}, **{k: os.path.getsize(v) for k, v in side.items() if os.path.exists(v)})
    res["outputs"] = dict(before.get("outputs") or {},
                          **{k: os.path.getsize(v) for k, v in (("bam", P + ".old.bam"), ("bai", P + ".old.bam.bai"), ("vcf", P + ".old.vcf"))
                             if os.path.exists(v)})
    res["reach_report"] = EV._json(P + ".old.bam.reach.json") or None
    res["reads_record"] = EV._json(P + ".reads.json") or None
    save_result(C, "original_%s" % sample, res)
    cmp_ = ((res.get("control") or {}).get("compare") or {})
    if cmp_ and not (cmp_.get("identical_in_order") and cmp_.get("sq_equal") and cmp_.get("rg_equal")):
        # every arm starts from this BAM as if stock minimap2 had written it: that premise failed
        dr = (res.get("control") or {}).get("diff_reads") or {}
        raise SystemExit("the tie-reporting build's original BAM differs from stock minimap2's (first difference %s; %s reads "
                         "differ, listed in %s): two runs of the same reads disagree, so the aligner or the machine does not "
                         "reproduce a run; see %s and results/original_%s.json" % (
                             cmp_.get("first_difference"), dr.get("reads_differing", "?"),
                             os.path.join(W, sample + ".control.diff_reads.tsv"), W, sample))
    return old_of(C, sample, r1, r2, C["old_reference"], W)


def st_reports(X: A.Ctx, sample: str, old: dict) -> dict:
    """5.1: gsq-ht5's report (where each chaining pass's ties lie, which align/minimap2-sr/6 reads)
    for an original analysis made with gsq-ht4, checked against it (arms.ht5_reports). Its time is
    the original analysis' mapping again; the BAM, the calls and every arm that started from them
    stay as they are."""
    try:
        recs = A.ht5_reports(X, sample, old)
    except StepError as e:
        res = {"error": str(e)[-3000:]}
        save_result(X.C, "reports_%s" % sample, res)
        raise SystemExit("ht5 reports for %s failed: %s" % (sample, str(e)[-500:]))
    res = {k: (arm_time({"x": v}) if isinstance(v, dict) and "wall_s" in v else v) for k, v in recs.items()}
    save_result(X.C, "reports_%s" % sample, res)
    print("%s: %s" % (sample, json.dumps((recs.get("result") or {}).get("compare") or recs.get("skipped"))), flush=True)
    return res


def _weighted(steps: List[dict], key: str) -> Optional[float]:
    """The mean of a per-step measurement weighted by the steps' wall times (None when no step has it)."""
    have = [(s[key], s.get("wall_s") or 0) for s in steps if s.get(key) is not None]
    w = sum(t for _, t in have)
    return sum(v * t for v, t in have) / w if w > 0 else None


def arm_time(recs: dict) -> dict:
    steps = [v for v in recs.values() if isinstance(v, dict) and "wall_s" in v]
    return {"wall_s": sum(s.get("wall_s", 0) for s in steps), "cpu_s": sum(s.get("cpu_s", 0) or 0 for s in steps),
            "peak_tree_mb": max([s.get("peak_tree_mb", 0) or 0 for s in steps] or [0]),
            "read_bytes": sum(s.get("read_bytes", 0) or 0 for s in steps),
            "write_bytes": sum(s.get("write_bytes", 0) or 0 for s in steps),
            "energy_j": (sum(s.get("energy_j") or 0 for s in steps) if any(s.get("energy_j") for s in steps) else None),
            # 5.11: the hottest the CPU and the disk were during the arm (thermal throttling of either)
            "temp_max_c": max([s.get("temp_max_c") for s in steps if s.get("temp_max_c") is not None] or [None], key=lambda x: x or 0),
            "disk_temp_max_c": max([s.get("disk_temp_max_c") for s in steps if s.get("disk_temp_max_c") is not None] or [None],
                                   key=lambda x: x or 0),
            # 5.11.13: the clocks (weighted by the steps' times), the least free memory, the swapping
            "cpu_mhz_mean": _weighted(steps, "cpu_mhz_mean"), "cpu_mhz_top": _weighted(steps, "cpu_mhz_top"),
            "mem_available_min_mb": min([s["mem_available_min_mb"] for s in steps if s.get("mem_available_min_mb") is not None]
                                        or [None], key=lambda x: x or 0),
            "swap_in_mb": (sum(s.get("swap_in_mb") or 0 for s in steps) if any("swap_in_mb" in s for s in steps) else None),
            "swap_out_mb": (sum(s.get("swap_out_mb") or 0 for s in steps) if any("swap_out_mb" in s for s in steps) else None),
            "steps": {k: dict({"wall_s": v.get("wall_s"), "cpu_s": v.get("cpu_s"), "peak_tree_mb": v.get("peak_tree_mb"),
                               "proc_cpu_s": proc_cpu(v), "after_aligner_s": after_aligner(v),
                               "write_bytes": v.get("write_bytes")},
                              # 5.11.2: what that stage waited for (runner.StageWatch)
                              **({"after_aligner": v["after_aligner"]} if isinstance(v.get("after_aligner"), dict) else {}),
                              **({"with_calls": True} if v.get("side") else {}))
                      for k, v in recs.items() if isinstance(v, dict) and "wall_s" in v}}


def after_aligner(rec: dict) -> Optional[float]:
    """Seconds between the end of a pipeline step's minimap2 and the end of the step (5.11): the
    stage that sorts, merges and writes the BAM. In v59 it took from 197 to 532 s for the same CPU
    time, which was put down to a disk that had not been trimmed; v60 trims the disk before every
    arm and the stage is no shorter (282 s for the work that took 197 s), so from 5.11.2 every step
    also records what the stage waited for (runner.StageWatch, the step's `after_aligner`)."""
    procs = rec.get("procs")
    if not isinstance(procs, list):                  # a step of many jobs records how many processes it ran
        return None
    ends = [p.get("end") for p in procs if isinstance(p, dict) and p.get("name") == "minimap2" and p.get("end")]
    return (rec["end"] - max(ends)) if ends and rec.get("end") else None


def proc_cpu(rec: dict) -> Optional[dict]:
    """CPU seconds (user + system) per program of a pipeline step, summed over its processes."""
    procs = rec.get("procs")
    if not isinstance(procs, list):
        return None
    out: Dict[str, float] = {}
    for p in procs:
        if isinstance(p, dict) and p.get("name"):
            out[p["name"]] = out.get(p["name"], 0.0) + (p.get("utime") or 0) + (p.get("stime") or 0)
    return out or None


def _rm(*paths: str) -> None:
    for p in paths:
        try:
            if os.path.isdir(p) and not os.path.islink(p):
                shutil.rmtree(p)
            elif os.path.lexists(p):
                os.remove(p)
        except OSError:
            pass


def truth_regions(X: A.Ctx, U: dict, bed: str, key: str = "truth") -> str:
    """The truth set's confident regions minus the intervals the update changed (masked or rewritten
    bases, where no arm on the new reference can call the truth's variants), once per update and
    truth set (`key`: 5.11 scores several genomes, each against its own regions)."""
    out = os.path.join(X.C["work"], "updates", U["name"], "truth_eval.%s.bed" % key)
    if os.path.exists(out):
        return out
    with open(os.path.join(X.C["work"], "updates", U["name"], "plan.json")) as f:
        plan = json.load(f)
    import bisect
    cut = {}
    for sq in plan["sequences"]:
        if not sq.get("changed"):
            continue
        merged = []
        for c0, c1 in sorted(tuple(x) for x in sq.get("changed_output", [])):
            if merged and c0 <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], c1)
            else:
                merged.append([c0, c1])
        cut[sq["name"]] = ([m[0] for m in merged], [m[1] for m in merged])
    opener = __import__("gzip").open if bed.endswith(".gz") else open
    with opener(bed, "rt") as f, open(out + ".tmp", "w") as w:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            t = line.split("\t")
            nm, a, b = t[0], int(t[1]), int(t[2])
            starts, ends = cut.get(nm, ([], []))
            k = bisect.bisect_right(ends, a)                  # the first cut ending after a
            x = a
            while k < len(starts) and starts[k] < b:
                if starts[k] > x:
                    w.write("%s\t%d\t%d\n" % (nm, x, starts[k]))
                x = max(x, ends[k])
                k += 1
            if x < b:
                w.write("%s\t%d\t%d\n" % (nm, x, b))
    os.replace(out + ".tmp", out)
    return out


def load_result(C: dict, name: str) -> dict:
    try:
        with open(os.path.join(C["work"], "results", name + ".json")) as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def finished_arm(r) -> bool:
    """An arm whose run and evaluation completed (kept as is when a campaign resumes)."""
    return isinstance(r, dict) and not r.get("error") and not r.get("skipped") and not r.get("dense") and r.get("wall_s") is not None


def version_tuple(v: str) -> Tuple[int, ...]:
    """(5, 1, 0) from "gl1seq 5.1.0" or "5.1.0"; () when there is none."""
    import re
    m = re.search(r"(\d+)\.(\d+)(?:\.(\d+))?", v or "")
    return tuple(int(x or 0) for x in m.groups()) if m else ()


def superseded_by_build(X: A.Ctx, r: dict, run_engine: Optional[dict], zone: Optional[str] = None) -> Optional[str]:
    """Why a finished gl1-seq arm runs again with this engine, or None to keep it: it was made under
    another alignment rule than the configuration's zone rule asks for (5.5: `local8` is /8, `local`
    /7); its result was not exact and came from another engine build than this one (a campaign
    resumed after an engine fix, 5.0.1); or it came from an engine older than the configuration's
    `rerun_gl1seq_before_engine` (5.1: a campaign resumed to measure a newer reuse rule on the same
    full and competitor arms). An exact result of the same rule, or one from this very build (which
    would only repeat itself), is kept."""
    if r.get("dense"):
        return None
    C = getattr(X, "C", None) or {}
    # 5.5: the configuration asks for another rule than the one the result was made under
    # (zone_rule local8 after local, or back)
    # (`zone`, 5.11: the arm's own rule, for the arms that run another rule than the configuration's)
    asked = zone or C.get("zone_rule") or "local"
    want = {"local": "align/minimap2-sr/7", "local7": "align/minimap2-sr/7", "local8": "align/minimap2-sr/8"}.get(asked)
    got = (r.get("classify") or {}).get("semantics")
    if want and got and got.startswith("align/minimap2-sr/") and got != want:
        return "made under %s; zone_rule %s asks for %s" % (got, asked, want)
    eng = r.get("engine") or run_engine or {}
    was = eng.get("sha256")
    if not was or was == A.engine_id(X).get("sha256"):
        return None
    before = version_tuple(str(C.get("rerun_gl1seq_before_engine") or ""))
    if before and version_tuple(eng.get("version", "")) < before:
        return "engine %s is older than %s (rerun_gl1seq_before_engine)" % (eng.get("version", "?"), C["rerun_gl1seq_before_engine"])
    if (r.get("exactness") or {}).get("exact") is True:
        return None
    return "not exact with engine %s" % eng.get("version", "?")


def rerun_reason(C: dict, sample: str, upd: str, label: str, r: dict) -> Optional[str]:
    """5.11.12: why a finished gl1-seq result runs again because the configuration asks for it
    (`rerun_inexact`: {"SAMPLE UPDATE+LABEL": why}, the run as the report names it), or None. Only a
    result that is not exact and is not itself such a rerun runs again, so a request runs once;
    the earlier result stays in the record under "superseded" and in the report."""
    why = (C.get("rerun_inexact") or {}).get("%s %s%s" % (sample, upd, label))
    if not why or r.get("rerun") or (r.get("exactness") or {}).get("exact") is True:
        return None
    return "not exact: %s" % why


SUPERSEDED_REPORTS = (".merge.json", ".digest.json", ".exact_bam.json", ".exact_vcf.json", ".diff_reads.json",
                      ".callplan.tsv.json", ".vcf.assemble.json", ".bam.reach.json", ".regions.bed")


def keep_superseded(X: A.Ctx, W: str, tag: str, step: str) -> str:
    """5.11.12: before a gl1-seq arm runs again, the earlier run's small reports (W/TAG.merge.json and
    the others of SUPERSEDED_REPORTS, W/TAG.classify/*.json) are copied to W/superseded/STAMP/ and its
    steps' logs to logs/superseded/STAMP/, so that the results archive keeps the evidence of the run
    that the new one replaces (pack_results.sh takes both)."""
    import glob as _glob
    stamp = time.strftime("%Y%m%d-%H%M%S")
    dst = os.path.join(W, "superseded", stamp)
    os.makedirs(os.path.join(dst, tag + ".classify"), exist_ok=True)
    srcs = [os.path.join(W, tag + x) for x in SUPERSEDED_REPORTS]
    srcs += _glob.glob(os.path.join(_glob.escape(os.path.join(W, tag + ".classify")), "*.json"))
    for src in srcs:
        if os.path.isfile(src) and os.path.getsize(src) < (20 << 20):
            rel = os.path.relpath(src, W)
            shutil.copy2(src, os.path.join(dst, rel))
    X.R.keep_logs(step + " ", os.path.join(X.R.log_dir, "superseded", stamp))
    return dst


def request_rerun(C: dict, what: Sequence[str]) -> dict:
    """5.11.12: `campaign.py --config CFG request-rerun e12`: E12's first step runs again under both
    rules after the sort fault fixed in 5.11.11 cost v60's two runs records. Adds the request to the
    configuration (`rerun_inexact`), after a copy of it beside it, and says what will run; the stage
    then keeps the earlier results under "superseded" (rerun_reason)."""
    if list(what) != ["e12"]:
        raise SystemExit("request-rerun knows one experiment: e12")
    chain = [u for u in (C.get("moves_chain") or [])]
    if not chain:
        raise SystemExit("the configuration has no moves_chain: E12 does not run")
    smp = "%s.f%g" % (C["main_sample"], float(C.get("moves_fraction", 0.17)))
    run = "%s %s.e12" % (smp, chain[0])
    why = ("lost alignment records in a sort that met an earlier attempt's temporary files "
           "(the pipeline fault fixed in gl1-seq 5.11.11)")
    path = C["_path"]
    with open(path) as f:
        raw = json.load(f)
    req = dict(raw.get("rerun_inexact") or {})
    if req.get(run) == why:
        print("already requested: %s" % run, flush=True)
        return req
    stamp = time.strftime("%Y%m%d-%H%M%S")
    shutil.copy2(path, "%s.before-rerun-%s" % (path, stamp))
    req[run] = why
    raw["rerun_inexact"] = req
    with open(path + ".tmp", "w") as f:
        json.dump(raw, f, indent=1)
    os.replace(path + ".tmp", path)
    C["rerun_inexact"] = req
    print("requested: %s runs again under every moving rule where its result was not exact (%s); the configuration "
          "was copied to %s.before-rerun-%s" % (run, why, path, stamp), flush=True)
    return req


def ensure_original(X: A.Ctx, sample: str, old: dict) -> None:
    """The original BAM and its sidecar again when they were removed after their runs (an arm run
    again after an engine fix starts from them): their steps forgotten and run again. minimap2 and
    samtools sort give the same records; the original's calls are kept."""
    if os.path.exists(old["bam"]) and os.path.exists(old["bam"] + ".gord"):
        return
    for step in ("%s original map+sort" % sample, "%s original sidecar" % sample):
        X.R.forget(step)
    print("%s: the original BAM was removed; mapped again for the arm run again" % sample, flush=True)
    A.original(X, sample, old["r1"], old["r2"], old["fa"], os.path.dirname(old["bam"]))


def result_ok(res: dict) -> bool:
    """No arm of this run failed (inputs that only a failed arm still needs may then be removed)."""
    return not any(isinstance(r, dict) and r.get("error") for r in (res.get("arms") or {}).values())


def drop_outputs(X: A.Ctx, step: str, paths) -> None:
    """Remove an evaluated arm's files, recorded in the step that wrote them (so that a resumed
    campaign knows they were removed on purpose); files of a step without a marker are removed too."""
    for p in paths:
        if X.R.done(step) is not None:
            X.R.consumed(step, p)
        else:
            _rm(p)


RTG_INPUT_KEYS = ("records_kept", "records_left_out", "rule", "examples", "normalised", "norm", "outside_alphabet", "policy")


def scored_as_written(evals) -> bool:
    """Whether a record's evaluations were made of the call sets as the tools wrote them (before
    5.11.2, or with `score_as_written`): none of its arms was normalised first."""
    if not isinstance(evals, dict) or not evals:
        return False
    marks = [(e.get("rtg_input") or {}).get("normalised") for e in evals.values() if isinstance(e, dict) and e.get("rtg_input")]
    return bool(marks) and not any(marks)


def truth_sets(C: dict, sample: str) -> List[Tuple[str, str, str, str]]:
    """[(label, source, VCF, BED)]: a genome's benchmark ("truth") and its further truth sets
    (`truth_extra`: for HG002 the medically relevant genes benchmark, "CMRG"), those downloaded."""
    pairs = [("truth", C["truth"][sample])] if (C.get("truth") or {}).get(sample) else []
    pairs += list(((C.get("truth_extra") or {}).get(sample) or {}).items())
    out = []
    for label, key in pairs:
        tl = lock_paths(C, key)
        tv, tb = [p for p in tl if p.endswith(".vcf.gz")], [p for p in tl if p.endswith(".bed")]
        if tv and tb:
            out.append((label, key, tv[0], tb[0]))
    return out


def strata_of(X: A.Ctx, U: dict, W: str) -> Dict[str, dict]:
    """The strata accuracy is also given in (5.11), as interval sets on the new reference:
    changed_alignments, where full recomputation's records differ from the original's (the regions
    the gl1-seq arm's merge wrote, which equal full recomputation's when the arm is exact), and
    partner_loci, the loci listed as partners of the changed intervals (for masked false
    duplications the true loci their reads move to; the listed intervals that were changed
    themselves drop out with the changed bases)."""
    out: Dict[str, dict] = {}
    reg = os.path.join(W, "gl1seq.regions.bed")
    if os.path.exists(reg):
        out["changed_alignments"] = EV.bed_read(reg)
    if U.get("partner_bed") and os.path.exists(U["partner_bed"]):
        out["partner_loci"] = EV.bed_read(U["partner_bed"])
    return out


# The call sets whose records outside the VCF alphabet are left out of every method's evaluable
# subset: the evaluation's own inputs, the original analysis' calls (the source) and full
# recomputation's (the baseline). 5.11.10, for the paper's fifth review.
COMMON_EXCLUSION_SETS = ("full", "original")


def common_exclusion(evals: dict) -> Tuple[list, dict]:
    """The spans ([sequence, start, end]) of the records outside the VCF alphabet that are left out of
    every method's evaluable subset, and, per call set, what rtg_input set aside. 5.11.6 took the
    spans of every call set of the update; from 5.11.10 they come from the source and the baseline
    alone (COMMON_EXCLUSION_SETS), fixed by the evaluation's policy and not by what a method wrote. A
    method's own records outside the alphabet are set aside from its call set before scoring and
    listed against it ("in_shared_exclusion": false), as its rejected records and those whose REF is
    not the reference's are: a benchmark variant there counts against that method alone."""
    extra: list = []
    by_set: dict = {}
    for arm, e in evals.items():
        oa = ((e or {}).get("rtg_input") or {}).get("outside_alphabet") if isinstance(e, dict) else None
        if not isinstance(oa, dict):
            continue
        shared = arm in COMMON_EXCLUSION_SETS
        by_set[arm] = {"records": oa.get("records"), "examples": oa.get("examples"), "in_shared_exclusion": shared}
        if shared:
            extra += [tuple(x) for x in (oa.get("spans") or [])]
    return extra, by_set


def accuracy_detail(X: A.Ctx, U: dict, W: str, FW: str, truths: list, evals: dict, base_full: str) -> dict:
    """5.11.5, for the paper's second review. (1) The records rtg vcfeval cannot match when full
    recomputation's calls are compared with themselves (FW/full.vcfeval_full), by kind, and the
    intervals they cover, written as W/strata/unassessable.bed. (2) Every method's scores against
    each truth set and stratum counted without those intervals: the evaluable subset, the same for
    every method. (3) The partner loci interval by interval: for each listed partner interval (the
    update's partner list, less the bases it changes), the genes it holds (GENCODE, when fetched:
    source "annotation"), the benchmark's variants there and, per method, TP, FN and FP; the
    intervals actually evaluated (each truth set's confident regions within them) are written as
    W/strata/<truth>.partner_loci.bed and listed."""
    C = X.C
    out: dict = {}
    pad = int(C.get("evaluable_pad", 10))
    # 5.11.6: records outside the VCF alphabet are set aside before scoring (rtg_input); 5.11.10: only
    # those of the evaluation's own inputs, the source and the baseline, are left out of every
    # method's evaluable subset (common_exclusion)
    extra, by_set = common_exclusion(evals)
    un = EV.unassessable(os.path.join(FW, "full.vcfeval_full"), base_full, pad, extra_spans=extra)
    un["outside_alphabet_by_call_set"] = by_set
    excl = un.pop("_by")
    sd = os.path.join(W, "strata")
    os.makedirs(sd, exist_ok=True)
    un["bed"] = os.path.join(sd, "unassessable.bed")
    EV.bed_write(un["bed"], excl)
    out["unassessable"] = un

    def where(arm: str) -> str:
        return FW if arm == "full" else W

    def tag(tlabel: str, key: str, sname: str) -> str:
        return "truth" if (tlabel == "truth" and sname == "all") else "%s_%s" % (key, sname)

    ev: dict = {}
    for arm, e in evals.items():
        if not isinstance(e, dict) or e.get("error") or "truth" not in e:
            continue
        if e.get("identical_to_full"):
            ev[arm] = {"identical_to_full": True}
            continue
        ev[arm] = {}
        for tlabel, key, tgz, beds in truths:
            ev[arm][tlabel] = {}
            for sname in beds:
                d = os.path.join(where(arm), "%s.vcfeval_%s" % (arm, tag(tlabel, key, sname)))
                c = EV.vcfeval_counts(d, excl)
                if c is not None:
                    ev[arm][tlabel][sname] = c
    out["evaluable"] = ev
    # 5.11.6: how much each stratum loses to the exclusion: bases, and the benchmark's variants (full
    # recomputation's TP and FN against the truth set: every benchmark variant evaluated)
    exs: dict = {}
    for tlabel, key, tgz, beds in truths:
        exs[tlabel] = {}
        for sname, bedp in beds.items():
            d = os.path.join(FW, "full.vcfeval_%s" % tag(tlabel, key, sname))
            a_ = EV.vcfeval_counts(d)
            e_ = EV.vcfeval_counts(d, excl)
            sb = EV.bed_read(bedp)
            row = {"bases": EV.bed_bases(sb), "bases_excluded": EV.bed_bases(EV.bed_and(excl, sb))}
            if a_ is not None and e_ is not None:
                row["benchmark_variants"] = a_["tp_baseline"] + a_["fn"]
                row["benchmark_excluded"] = row["benchmark_variants"] - (e_["tp_baseline"] + e_["fn"])
                row["calls_excluded"] = (a_["tp_call"] + a_["fp"]) - (e_["tp_call"] + e_["fp"])
            exs[tlabel][sname] = row
    out["exclusion"] = exs
    # the partner loci, interval by interval
    pb = U.get("partner_bed")
    if pb and os.path.exists(pb):
        upd_plan = os.path.join(C["work"], "updates", U["name"], "plan.json")
        changed: dict = {}
        try:
            with open(upd_plan) as f:
                for q in json.load(f)["sequences"]:
                    if q.get("changed_output"):
                        changed[q["name"]] = EV.bed_merge(q["changed_output"])
        except (OSError, ValueError, KeyError):
            pass
        listed = EV.bed_minus(EV.bed_read(pb), changed)
        ivs = [(nm, a, b) for nm in sorted(listed) for a, b in listed[nm]]
        gtf = resolve_source_file(C, C.get("gene_annotation", "annotation:.gtf.gz"))
        genes = EV.genes_in(gtf, ivs)
        pl = {"intervals": [{"sequence": nm, "start": a, "end": b, "genes": g} for (nm, a, b), g in zip(ivs, genes)],
              "annotation": gtf, "truths": {}}
        for tlabel, key, tgz, beds in truths:
            if "partner_loci" not in beds:
                continue
            ev_bed = EV.bed_read(beds["partner_loci"])
            t = {"evaluated_bed": beds["partner_loci"], "evaluated_bases": EV.bed_bases(ev_bed),
                 "evaluated_intervals": [[nm, a, b] for nm in sorted(ev_bed) for a, b in ev_bed[nm]], "arms": {}}
            for arm, e in evals.items():
                if not isinstance(e, dict) or e.get("error") or "truth" not in e:
                    continue
                src = "full" if e.get("identical_to_full") else arm
                d = os.path.join(where(src), "%s.vcfeval_%s" % (src, tag(tlabel, key, "partner_loci")))
                rows = EV.per_interval_counts(d, ivs, excl)
                if rows is not None:
                    t["arms"][arm] = {"rows": rows, "same_as": "full" if src != arm else None}
            # 5.11.6: per interval, the evaluated bases the exclusion takes out
            t["bases_excluded"] = [EV.bed_bases(EV.bed_and(EV.bed_and(excl, {nm: [[a, b]]}), ev_bed)) for nm, a, b in ivs]
            pl["truths"][tlabel] = t
        out["partner_loci"] = pl
    return out


def ref_mismatches(vcf: str, fa: str, limit: int = 5) -> dict:
    """How many records of a VCF name a REF allele that is not the reference's at that position
    (through the FASTA index; case ignored). A lifted call set can hold such records; one made by
    calling on the reference cannot."""
    fai = {}
    with open(fa + ".fai") as f:
        for line in f:
            t = line.split("\t")
            fai[t[0]] = (int(t[1]), int(t[2]), int(t[3]), int(t[4]))
    n = bad = 0
    examples = []
    with open(fa, "rb") as g, open(vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split("\t", 5)
            if len(t) < 5:
                continue
            n += 1
            e = fai.get(t[0])
            pos, ref = int(t[1]) - 1, t[3].upper()
            ok = False
            if e and 0 <= pos and pos + len(ref) <= e[0]:
                length, off, lb, lw = e
                g.seek(off + pos // lb * lw + pos % lb)
                got = g.read(len(ref) + (len(ref) + pos % lb) // lb * (lw - lb) + 2).replace(b"\n", b"").replace(b"\r", b"")[:len(ref)]
                ok = got.decode("ascii", "replace").upper() == ref
            if not ok:
                bad += 1
                if len(examples) < limit:
                    examples.append("%s:%s %s" % (t[0], t[1], t[3][:40]))
    return {"records": n, "ref_not_reference": bad, "examples": examples}


def lift_input_decision(prev_arm: dict, oa: dict) -> tuple:
    """5.11.6, for a lift-over arm that finished before the alphabet rule: (the record to keep, None)
    when its input, the sample's original calls, held no record outside the VCF alphabet (the rule
    would have given the tool the same input), else (None, why) and the arm runs again."""
    if oa.get("records"):
        return None, ("its input held %d records outside the VCF alphabet, which 5.11.6 sets aside before any tool "
                      "reads the calls" % oa["records"])
    return dict(prev_arm, input_policy={"rule": EV.ALPHABET_RULE, "records_in": oa.get("records_in"), "set_aside": 0,
                                        "examples": [], "policy": "5.11.6", "checked_after_the_run": True}), None


def original_alphabet(X: A.Ctx, sample: str, old: dict) -> dict:
    """5.11.6: the records of a sample's original call set outside the VCF alphabet (counted once,
    kept in the step's marker), for lift-over arms that read the calls before the rule existed."""
    rec = X.R.python("%s original alphabet" % sample, lambda: EV.alphabet_filter(old["vcf"], None), [])
    return rec.get("result") or {}


def run_update(X: A.Ctx, sample: str, U: dict, old: dict, arms, rules, label: str = "", competitors=True,
               full_dir: str = None, keep_gl1seq: bool = False, truth_sample: Optional[str] = None,
               variants: Sequence[str] = ()) -> dict:
    """Every arm of one sample and update, with exactness and accuracy against the full arm.

    Resuming: an arm whose run and evaluation finished in an earlier run of the campaign (its record
    in results/update_*.json has no error) is kept as recorded and not run again; only arms that
    failed or never ran are run. Disk: each arm's BAM is removed once it has been evaluated
    (keep_bams keeps them; keep_gl1seq keeps the gl1-seq arm's outputs, which E6 starts from), and
    the full arm's BAM at the end once every arm has been evaluated without failure; its content
    digests (full.digest.json) stay, and later runs against the same full arm (E2 replicates) are
    checked against them. Before each arm, `settle` gives it the same starting state.

    `variants` (5.11, updates that keep coordinates): further gl1-seq arms, each named gl1seq.V: an
    alignment rule other than the configuration's (block: /3, vanish: /4, local8: /8, local: /7),
    or "noreach", the configuration's rule with the calls' reach check off (call/bcftools-mpileup/5,
    as 5.10 planned calls). Each is compared with the same full arm."""
    C = X.C
    W = os.path.join(C["work"], sample, U["name"] + label)
    os.makedirs(W, exist_ok=True)
    info = A.plan_info(X, U)
    rname = "update_%s_%s%s" % (sample, U["name"], label)
    prev_all = load_result(C, rname)
    prev = prev_all.get("arms") or {}
    res = {"sample": sample, "update": U["name"], "label": label, "plan": info, "arms": {}, "engine": A.engine_id(X)}
    if prev_all.get("superseded"):
        res["superseded"] = prev_all["superseded"]
    if prev_all.get("full_restored"):
        res["full_restored"] = prev_all["full_restored"]       # 5.11.7: full recomputation's BAM made again
    moving = not info["coordinate_preserving"]
    rules_here = list(rules) if moving else [None]
    keep = bool(C.get("keep_bams"))
    inputs = [old["r1"], old["r2"], old["bam"]]
    # full recomputation (or the one given)
    FW = full_dir or W
    full_bam, full_vcf = os.path.join(FW, "full.bam"), os.path.join(FW, "full.vcf")
    full_dig = os.path.join(FW, "full.digest.json")
    if "full" in arms:
        if finished_arm(prev.get("full")) and (prev["full"].get("digests") or {}).get("bam"):
            res["arms"]["full"] = prev["full"]
        else:
            try:
                st = X.settle(inputs)
                rf = A.arm_full(X, sample, old["r1"], old["r2"], U, FW, label)
                res["arms"]["full"] = arm_time(rf)
                res["arms"]["full"]["settle"] = st
                res["arms"]["full"]["digests"] = EV.digests(X, "%s %s%s full" % (sample, U["name"], label), full_bam, full_vcf, full_dig)
            except StepError as e:
                res["arms"]["full"] = {"error": str(e)[-3000:]}
                save_result(C, rname, res)
                return res
    dense = info["zones_fraction"] > float(C.get("dense_cutoff", 0.5)) and not C.get("force_reuse")
    if "gl1seq" in arms and not dense and A.prep_outdated(os.path.join(C["work"], "updates", U["name"], "prep", "prep.json")):
        # 5.1: a prep of an older engine (its zone map lacks what align/minimap2-sr/6 reads) is made
        # again before a gl1-seq arm runs on it (shared preparation, outside every arm's time)
        print("%s: the update's prep was made by an older engine; made again" % U["name"], flush=True)
        A.update_plan(X, U, U.get("old_reference") or C["old_reference"])

    def gl1seq_arm(tag: str, rule: Optional[str], zone: Optional[str] = None, variant: str = "", XA: Optional[A.Ctx] = None) -> None:
        """One gl1-seq arm (the rule of a moving update; a variant of 5.11), run and compared."""
        XA = XA or X
        step = "%s %s%s %s" % (sample, U["name"], label, tag)
        rerun = None
        if finished_arm(prev.get(tag)):
            why = superseded_by_build(X, prev[tag], prev_all.get("engine"), zone)
            if not why:
                # 5.11.12: or the configuration asks for this run again (rerun_inexact)
                why = rerun = rerun_reason(C, sample, U["name"], label, prev[tag])
            if not why:
                # kept: with the build that produced it (the run's engine field is this build's)
                res["arms"][tag] = dict(prev[tag], engine=prev[tag].get("engine") or prev_all.get("engine"))
                return
            # 5.0.1: a gl1-seq result that was not exact, from another engine build (the campaign
            # resumed after a fix); 5.1: a result of an older engine than rerun_gl1seq_before_engine.
            # Kept in the record as it was, and the arm run again from nothing (5.11.12: its reports
            # and logs copied aside first, keep_superseded).
            res.setdefault("superseded", []).append({"arm": tag, "engine": prev[tag].get("engine") or prev_all.get("engine"),
                                                     "at": time.strftime("%Y-%m-%d %H:%M:%S"), "why": why, "result": prev[tag]})
            print("%s: %s; run again with %s" % (step, why, A.engine_id(X).get("version")), flush=True)
            keep_superseded(X, W, tag, step)
            X.R.forget_prefix(step + " ")
            ensure_original(X, sample, old)
        try:
            st = X.settle(inputs)
            rg = A.arm_gl1seq(XA, sample, U, W, old, rule, label, zone=zone, variant=variant)
            r = arm_time(rg)
            r["settle"] = st
            r["engine"] = A.engine_id(X)
            if rerun:
                r["rerun"] = rerun
            if variant:
                r["variant"] = {"name": variant, "zone_rule": XA.zone_rule(old, zone), "call_reach": XA.reach_on()}
            r["classify"] = EV._json(os.path.join(W, tag + ".classify", "classify.json"))
            r["tag"] = EV._json(os.path.join(W, tag + ".classify", "tag.json"))
            r["merge"] = EV._json(os.path.join(W, tag + ".merge.json"))
            r["callplan"] = EV._json(os.path.join(W, tag + ".callplan.tsv.json"))
            r["assemble"] = EV._json(os.path.join(W, tag + ".vcf.assemble.json"))
            r["reach"] = EV._json(os.path.join(W, tag + ".bam.reach.json")) or None
            r["exactness"] = EV.exactness(X, step, full_bam, os.path.join(W, tag + ".bam"),
                                          full_vcf, os.path.join(W, tag + ".vcf"), W, tag, full_digests=full_dig)
            res["arms"][tag] = r
            if (r.get("exactness") or {}).get("exact") is not True and variant != "noreach":
                # 5.9: an arm that is not exact keeps its BAM (and the update keeps the full arm's,
                # below), so that the reads behind the difference can be looked at. (5.11: not the arm
                # that runs without the reach check: a difference there is in the calls, is what the
                # check is for, and is recorded with its first differing record)
                r["kept_for_diagnosis"] = [os.path.join(W, tag + x) for x in (".bam", ".bam.bai", ".bam.gord")]
            elif not (keep or (keep_gl1seq and not variant)):
                drop_outputs(X, step + " classify+map+merge", [os.path.join(W, tag + x) for x in (".bam", ".bam.bai", ".bam.gord")])
        except CheckFailed as e:
            # one of gl1-seq's own checks failed (an audit found a difference, or an invariant
            # broke): an observed failure of exactness, recorded as such
            res["arms"][tag] = {"error": str(e)[-3000:], "check_failed": True, "exactness": {"exact": False, "by": "check"}}
        except StepError as e:
            res["arms"][tag] = {"error": str(e)[-3000:]}
        save_result(C, rname, res)

    for rule in rules_here:
        tag = "gl1seq" + ("." + rule if rule else "")
        if "gl1seq" not in arms:
            continue
        if dense:
            # planned as full recomputation from the plan alone (zones cover most of the genome, so
            # nearly every pair has a stored minimizer near a change): the arm is full recomputation
            res["arms"][tag] = {"planner": "full recomputation (zones cover %.0f%% of the genome)" % (100 * info["zones_fraction"]),
                                "wall_s": (res["arms"].get("full") or {}).get("wall_s"), "exact": True, "dense": True}
            continue
        gl1seq_arm(tag, rule)
    if "gl1seq" in arms and not dense and not moving:
        seen = {X.zone_rule(old)}                # a rule that falls back on one already run is not run twice
        for v in variants:
            if v == "noreach":
                if X.reach_on():                 # the same arm with call/bcftools-mpileup/5's plan
                    gl1seq_arm("gl1seq.noreach", None, None, "noreach", A.Ctx(dict(C, call_reach=False), X.R))
            elif X.zone_rule(old, v) not in seen:
                seen.add(X.zone_rule(old, v))
                gl1seq_arm("gl1seq." + v, None, v, v)
    # 5.9: a gl1-seq arm not exact against full recomputation: is full recomputation reproducible?
    # It runs once more (confirm_inexact, default on), and each such arm is compared with the second
    # run too; the first run's verdict stays the arm's result
    inexact_now = [k for k in gl1seq_inexact(res) if not res["arms"][k].get("check_failed")]
    if inexact_now and C.get("confirm_inexact", True) and full_dir is None and os.path.exists(full_bam):
        res["full_confirm"] = confirm_full(X, sample, old, U, W, label, res, inexact_now, full_bam, full_dig,
                                           prev_all.get("full_confirm"), keep_again=keep_gl1seq)
        save_result(C, rname, res)
    if competitors:
        cache = os.path.join(W, "full.pairs.cache")
        for arm in C.get("competitor_arms", []):
            if arm not in arms:
                continue
            if arm in A.REJECTED and finished_arm(prev.get(arm)) and not prev[arm].get("input_policy"):
                # 5.11.6: a lift-over arm that read the calls before the alphabet rule (records outside
                # the VCF alphabet set aside before any tool reads them). Its input is checked now: if
                # it held none, the result stands as it is; if it held some, the arm runs again on the
                # calls without them and the earlier result is kept beside it.
                kept, why = lift_input_decision(prev[arm], original_alphabet(X, sample, old))
                prev = dict(prev)
                if kept is None:
                    res.setdefault("superseded", []).append({"arm": arm, "at": time.strftime("%Y-%m-%d %H:%M:%S"),
                                                             "result": prev[arm], "why": why})
                    print("%s %s%s %s: %s; run again without them" % (sample, U["name"], label, arm, why), flush=True)
                    X.R.forget_prefix("%s %s%s %s " % (sample, U["name"], label, arm))
                    prev.pop(arm)
                else:
                    prev[arm] = kept
            if finished_arm(prev.get(arm)):
                res["arms"][arm] = prev[arm]
                nz = (prev[arm].get("normalized") or {}) if arm in VCF_ONLY else {}
                if arm in VCF_ONLY and "no_variant_genotype" not in nz and os.path.exists(os.path.join(W, arm + ".vcf")) \
                        and os.path.exists(full_vcf):
                    # 5.11.3: compared again counting only records that state a variant (the arm is not run
                    # again; the comparison of an earlier release stays beside the new one)
                    try:
                        rej = A.rejected_file(W, arm)
                        new = EV.norm_compare(X, "%s %s%s %s" % (sample, U["name"], label, arm), full_vcf,
                                              os.path.join(W, arm + ".vcf"), U["new_reference"], W, arm, rej)
                        res["arms"][arm] = dict(prev[arm], normalized=new, normalized_before_5113=nz)
                    except (StepError, OSError, ValueError) as e:
                        res["arms"][arm] = dict(prev[arm], normalized_error=str(e)[-1000:])
                continue
            key = {"leviosam2": "leviosam2", "crossmap_bam": "crossmap", "crossmap_vcf": "crossmap", "crossmap_vcf_norm": "crossmap"}.get(arm)
            if key and not os.path.exists(C.get("competitors", {}).get(key, "") or ""):
                res["arms"][arm] = {"skipped": "%s is not installed" % key}
                continue
            if arm in ("bcftools_liftover", "bcftools_liftover_norm") and A.liftover_env(X) is None:
                res["arms"][arm] = {"skipped": "BCFtools/liftover is not built"}
                continue
            if arm in ("region_remap_wide", "region_remap_wide_evidence") and (moving or not U.get("partner_bed")):
                res["arms"][arm] = {"skipped": "the update moves coordinates" if moving else "no list of partner loci for this update"}
                continue
            if arm == "airlift":
                # 5.11.7: AirLift where its exact chain fits the update (airlift_updates), when installed
                if U["name"] not in (C.get("airlift_updates") or []):
                    res["arms"][arm] = {"skipped": "AirLift runs on the updates of airlift_updates (%s)" % ", ".join(C.get("airlift_updates") or [])}
                    continue
                miss = A.airlift_missing(X)
                if miss:
                    res["arms"][arm] = {"skipped": "AirLift: %s" % miss}
                    continue
            if arm not in VCF_ONLY and not os.path.exists(full_bam) and "full" in arms and C.get("restore_full_bam", True):
                # 5.11.7: an arm that writes alignments, run after full recomputation's BAM was removed (its
                # update's arms had all finished): full recomputation runs once more, outside the arm's
                # time, so that the arm's records can be compared with it; its digests against the first run's
                try:
                    full_bam, restored = restore_full(X, sample, old, U, W, label, res, prev_all.get("full_restored"))
                    res["full_restored"] = restored
                    save_result(C, rname, res)
                except StepError as e:
                    res["full_restored"] = {"error": str(e)[-2000:]}
            fn = getattr(A, "arm_" + arm)
            step = "%s %s%s %s" % (sample, U["name"], label, arm)
            regional = arm.startswith("region_remap")
            try:
                st = X.settle([old["bam"], old["vcf"]] + ([old["r1"], old["r2"]] if regional or arm == "airlift" else []))
                rc = fn(X, sample, U, W, old, label)
                r = arm_time(rc)
                r["settle"] = st
                if arm not in VCF_ONLY:
                    # 5.0.1/5.11.7: by digest when full recomputation's BAM is not there
                    r["exactness"] = EV.exactness(X, step, full_bam, os.path.join(W, arm + ".bam"), full_vcf,
                                                  os.path.join(W, arm + ".vcf"), W, arm, full_digests=full_dig)
                    if os.path.exists(full_bam):
                        r["pairs"] = EV.pair_accuracy(X, step, full_bam, os.path.join(W, arm + ".bam"), W, arm, cache=cache)
                    else:
                        r["pairs"] = {"skipped": "full recomputation's BAM was removed after its update's arms finished"}
                    if arm == "airlift":
                        r["airlift"] = EV._json(os.path.join(W, "airlift.json")) or None
                    if regional:
                        r["merge"] = EV._json(os.path.join(W, arm + ".merge.json"))
                        r["select"] = EV._json(os.path.join(W, arm + ".select.bits.json"))
                        r["callplan"] = EV._json(os.path.join(W, arm + ".callplan.tsv.json"))
                        r["partners"] = EV._json(os.path.join(W, arm + ".partners.bed.json")) or None
                    if not keep:
                        producer = step + (" classify+map+merge" if regional else " merge")
                        drop_outputs(X, producer, [os.path.join(W, arm + x) for x in (".bam", ".bam.bai", ".bam.gord")])
                else:
                    cmp_err = None
                    rep = os.path.join(W, arm + ".exact_vcf.json")
                    order_rep = os.path.join(W, arm + ".exact_vcf.order.json")
                    copy = os.path.join(W, arm + ".cmp.vcf")
                    try:
                        if X.R.done(step + " compare-vcf", [rep]) is None:
                            # 5.11.18: the lifted calls in the order compare-vcf walks them (full
                            # recomputation's order of sequences: EV.order_as), a copy outside the
                            # arm's time, made in a process of its own (order_calls.py)
                            X.R.run(step + " order for compare-vcf",
                                    [C["tools"].get("python") or sys.executable, "-I", os.path.join(HERE, "order_calls.py"),
                                     full_vcf, os.path.join(W, arm + ".vcf"), copy, order_rep], [order_rep], force=True)
                            X.R.run(step + " compare-vcf", X.eng("compare-vcf", "--a", full_vcf, "--b", EV._json(order_rep)["path"],
                                                                 "--report", rep), [rep], ok=(0, 3), force=True)
                    except (StepError, OSError, ValueError, KeyError) as e:
                        # 5.11.12: kept in the record (5.11.0 to 5.11.11 passed over it, and v60's
                        # record of the unsorted lift-over arm held an empty comparison)
                        cmp_err = str(e)[-1000:]
                    finally:
                        if os.path.exists(copy):
                            os.remove(copy)
                    r["exactness"] = {"calls": EV._json(rep),
                                      "order": {k: v for k, v in EV._json(order_rep).items() if k != "path"} or None}
                    if cmp_err:
                        r["exactness"]["error"] = cmp_err
                    if rc.get("alphabet"):
                        # 5.11.6: the records outside the VCF alphabet set aside before the tool read the calls
                        r["input_policy"] = A.input_policy(rc["alphabet"])
                    # 5.11: the lifted calls against full recomputation's as variants (both normalised
                    # the same way), the records the tool could not lift, and the lifted records whose
                    # REF allele is not the new reference's
                    if arm.endswith("_norm"):
                        # 5.11.5: what the normalisations before and after the lift-over did
                        r["lift_rule"] = A.LIFT_NORM_RULE
                        r["normalize_input"] = (rc.get("normalize_input") or {}).get("norm")
                        r["normalize_output"] = (rc.get("normalize_output") or {}).get("norm")
                    try:
                        rej = A.rejected_file(W, arm)
                        r["ref_check"] = ref_mismatches(os.path.join(W, arm + ".vcf"), U["new_reference"])
                        r["normalized"] = EV.norm_compare(X, step, full_vcf, os.path.join(W, arm + ".vcf"), U["new_reference"], W, arm, rej)
                    except (StepError, OSError, ValueError) as e:
                        r["normalized"] = {"error": str(e)[-1000:]}
                res["arms"][arm] = r
            except StepError as e:
                res["arms"][arm] = {"error": str(e)[-3000:]}
            save_result(C, rname, res)
        if result_ok(res):
            _rm(cache)
    # calls against full recomputation and against the truth (coordinate-preserving updates); each
    # evaluation is a step with a marker, so a resumed campaign reads the finished ones back
    rtg = C.get("competitors", {}).get("rtg")
    if rtg and os.path.exists(rtg) and os.path.exists(full_vcf):
        try:
            sdf = EV.sdf_of(X, U["new_reference"])
            # 5.11.2: every call set is normalised against its own reference before rtg reads it
            # (evaluate.rtg_input): `score_as_written` scores the files as the tools wrote them
            norm_new = None if C.get("score_as_written") else U["new_reference"]
            norm_old = None if C.get("score_as_written") else old["fa"]
            base_full, full_check = EV.rtg_input(X, "%s %s%s full" % (sample, U["name"], label), full_vcf, norm_new)
        except StepError as ex:
            res["calls_accuracy"] = {"error": str(ex)[-2000:]}
            sdf = None
        if sdf:
            ts = truth_sample or sample                       # a subsample is evaluated against its sample's truth
            # 5.11: each of the genome's truth sets, over its confident regions and within each
            # stratum (every region file leaves out the bases the update changed)
            truths = []                                       # (label, bgzipped VCF, {stratum: BED file})
            if info["coordinate_preserving"]:
                td = os.path.join(C["work"], "truth")
                os.makedirs(td, exist_ok=True)
                strata = strata_of(X, U, W)
                res["strata"] = {}
                for tlabel, key, tvcf, tbed in truth_sets(C, ts):
                    try:
                        # an indexed copy of the downloaded truth VCF in the work folder (rtg needs
                        # the index; the download stays as fetched)
                        tgz = EV.bgzip_index(X, "truth %s" % key, tvcf, os.path.join(td, key + ".truth.vcf.gz"))
                        allbed = truth_regions(X, U, tbed, key)
                        beds = {"all": allbed}
                        conf = EV.bed_read(allbed)
                        res["strata"][tlabel] = {"all": EV.bed_bases(conf)}
                        sd = os.path.join(W, "strata")
                        os.makedirs(sd, exist_ok=True)
                        for sname, sset in strata.items():
                            part = EV.bed_and(conf, sset)
                            res["strata"][tlabel][sname] = EV.bed_bases(part)
                            if part:
                                beds[sname] = os.path.join(sd, "%s.%s.bed" % (key, sname))
                                EV.bed_write(beds[sname], part)
                        truths.append((tlabel, key, tgz, beds))
                    except (StepError, OSError, ValueError) as ex:
                        res["truth_error"] = str(ex)[-2000:]

            def against_truth(arm: str, gz: str, use_sdf: str, where: str) -> dict:
                out = {}
                for tlabel, key, tgz, beds in truths:
                    out[tlabel] = {}
                    for sname, bed in beds.items():
                        tag_ = "truth" if (tlabel == "truth" and sname == "all") else "%s_%s" % (key, sname)
                        out[tlabel][sname] = EV.vcfeval(X, "%s %s%s %s vs %s%s" % (sample, U["name"], label, arm, tlabel,
                                                                                    "" if sname == "all" else " in " + sname),
                                                        tgz, gz, use_sdf, os.path.join(where, "%s.vcfeval_%s" % (arm, tag_)), bed)
                return out

            evals = {}
            names = ["full"] + [a for a in res["arms"] if a != "full" and not res["arms"][a].get("error")
                                and not res["arms"][a].get("skipped") and not res["arms"][a].get("dense")]
            for arm in names:
                vcf = full_vcf if arm == "full" else os.path.join(W, arm + ".vcf")
                if not os.path.exists(vcf):
                    continue
                ex_ = (res["arms"][arm].get("exactness") or {}) if arm != "full" else {}
                if arm.startswith("gl1seq") and ex_.get("exact") is True and isinstance(evals.get("full"), dict) \
                        and not evals["full"].get("error"):
                    # the arm's calls are full recomputation's, record for record: its scores are full's
                    evals[arm] = dict(evals["full"], identical_to_full=True)
                    continue
                try:
                    if arm == "full":
                        gz, chk = base_full, full_check
                    else:
                        gz, chk = EV.rtg_input(X, "%s %s%s %s" % (sample, U["name"], label, arm), vcf, norm_new)
                    # every VCF passes the same check before rtg (records it cannot read are left out
                    # and counted); full against itself is rtg's ceiling on these calls
                    e = {"rtg_input": {k: chk.get(k) for k in RTG_INPUT_KEYS}}
                    where = W if arm != "full" else FW
                    e["vs_full"] = EV.vcfeval(X, "%s %s%s %s vs full" % (sample, U["name"], label, arm), base_full, gz, sdf,
                                              os.path.join(where, arm + ".vcfeval_full"))
                    if truths:
                        e["truth"] = against_truth(arm, gz, sdf, where)
                        if "truth" in e["truth"]:
                            e["vs_truth"] = e["truth"]["truth"]["all"]
                    evals[arm] = e
                except StepError as ex:
                    evals[arm] = {"error": str(ex)[-2000:]}
            if truths and os.path.exists(old["vcf"]):
                # 5.11: the analysis the update starts from, scored the same way on its own reference
                # (the coordinates are the same): what the update changes in accuracy, and where
                try:
                    og, ochk = EV.rtg_input(X, "%s %s%s original" % (sample, U["name"], label), old["vcf"], norm_old)
                    e = {"rtg_input": {k: ochk.get(k) for k in RTG_INPUT_KEYS}, "reference": "old"}
                    e["truth"] = against_truth("original", og, EV.sdf_of(X, old["fa"]), W)
                    if "truth" in e["truth"]:
                        e["vs_truth"] = e["truth"]["truth"]["all"]
                    evals["original"] = e
                except StepError as ex:
                    evals["original"] = {"error": str(ex)[-2000:]}
            res["calls_accuracy"] = evals
            if truths:
                # 5.11.5: the records rtg cannot assess, every method's scores without them, and the
                # partner loci interval by interval (read from the evaluations' own files)
                try:
                    res["accuracy_detail"] = accuracy_detail(X, U, W, FW, truths, evals, base_full)
                except (OSError, ValueError, KeyError, StepError) as ex:
                    res["accuracy_detail"] = {"error": "%s: %s" % (type(ex).__name__, str(ex)[-1500:])}
            # 5.11.2: the scores an earlier pass gave the same files as the tools wrote them stay in
            # the record beside the scores of the normalised files (the report shows both)
            was = prev_all.get("calls_accuracy_as_written") or (
                prev_all.get("calls_accuracy") if scored_as_written(prev_all.get("calls_accuracy")) else None)
            if was and not scored_as_written(evals):
                res["calls_accuracy_as_written"] = was
    # the full arm's BAM is not needed once every arm here has been evaluated (its digests stay),
    # unless a gl1-seq arm is not exact (5.9: kept with that arm's BAM, for diff-reads and a look)
    inexact = [k for k in gl1seq_inexact(res) if difference_reproduced(res.get("full_confirm"), k)]
    if inexact and os.path.exists(full_bam):
        res["full_bam_kept_for"] = inexact
    save_result(C, rname, res)
    if "full" in arms and not keep and result_ok(res) and os.path.exists(full_dig) and not inexact:
        fr = res.get("full_restored") or {}
        producer = (fr["step"] + " map+sort") if fr.get("bam") and fr.get("bam") == full_bam else \
            "%s %s%s full map+sort" % (sample, U["name"], label)
        drop_outputs(X, producer, [full_bam, full_bam + ".bai"])
    return res


def restore_full(X: A.Ctx, sample: str, old: dict, U: dict, W: str, label: str, res: dict,
                 prev: Optional[dict]) -> Tuple[str, dict]:
    """5.11.7: full recomputation's BAM made again (W/full_restored/full.bam: the same minimap2 | samtools
    sort as the full arm's map+sort; no calls), for an arm added after the first run's BAM was removed,
    outside every arm's time. Its digest is compared with the first run's: when they are equal, the
    arm is compared with the same records as every earlier arm of the update."""
    RW = os.path.join(W, "full_restored")
    os.makedirs(RW, exist_ok=True)
    bam = os.path.join(RW, "full.bam")
    if prev and not prev.get("error") and os.path.exists(bam) and os.path.exists(bam + ".bai"):
        return bam, prev
    step = "%s %s%s full.restored" % (sample, U["name"], label)
    if not os.path.exists(bam):
        # made and removed by an earlier pass (its marker counts the removed files as done): made again
        X.R.forget(step + " map+sort")
        _rm(os.path.join(RW, "full.digest.json"))
    st = X.settle([old["r1"], old["r2"]])
    m = X.R.pipeline(step + " map+sort", [
        Proc("minimap2", X.mm2_cmd(X.mm2, X.mmi(U["new_reference"]), old["r1"], old["r2"], sample), stdout="next"),
        Proc("sort", X.sort_cmd(bam, X.tmp("%s.%s%s.full.restored" % (sample, U["name"], label))), stdin="prev")], [bam, bam + ".bai"])
    dg = EV.digests(X, step, bam, None, os.path.join(RW, "full.digest.json"))
    first = (((res.get("arms") or {}).get("full") or {}).get("digests") or {}).get("bam") or {}
    mine = (dg or {}).get("bam") or {}
    rec = {"bam": bam, "step": step, "wall_s": m.get("wall_s"), "cpu_s": m.get("cpu_s"), "settle": st, "digests": dg,
           "bam_equal_to_first_run": bool(first.get("ordered")) and first.get("ordered") == mine.get("ordered")}
    print("%s: full recomputation's BAM made again (%s the first run's)" % (
        step, "equal to" if rec["bam_equal_to_first_run"] else "NOT equal to"), flush=True)
    return bam, rec


def confirm_full(X: A.Ctx, sample: str, old: dict, U: dict, W: str, label: str, res: dict, arms: List[str],
                 full_bam: str, full_dig: str, prev: Optional[dict], keep_again: bool = False) -> dict:
    """5.9: a difference counts when it comes back. When a gl1-seq arm is not exact against full
    recomputation, full recomputation runs once more (W/confirm/full.bam and .vcf: the same map+sort
    and calls), its digests are compared with the first run's (and, when the BAMs differ, diff-reads
    names the reads), and each such arm is compared with the second run (`exactness_vs_confirm`).
    An arm that differs from both runs runs once more itself (W/confirm/ARM.bam), and that run is
    compared with the first full run (`exactness_again`) and with the arm's first run (digests).
    Two runs of one arm that differ mean that arm is not reproducible on this machine (the aligner,
    or the machine: memory, heat); a difference that every run repeats is gl1-seq's. Each arm's
    result in the tables stays its first run against the first full run. `keep_again` (5.11.11, the
    first step of a chain: E12) keeps an exact second run's outputs, which the next step starts from."""
    if prev and prev.get("done") and all(k in (prev.get("arms") or {}) for k in arms):
        for k in arms:
            res["arms"][k]["exactness_vs_confirm"] = prev["arms"][k]
            if k in (prev.get("arms_again") or {}):
                res["arms"][k]["exactness_again"] = prev["arms_again"][k]
        return prev
    CW = os.path.join(W, "confirm")
    os.makedirs(CW, exist_ok=True)
    cbam, cvcf, cdig = (os.path.join(CW, "full" + x) for x in (".bam", ".vcf", ".digest.json"))
    step = "%s %s%s full.confirm" % (sample, U["name"], label)
    out: dict = {"why": "not exact against the first run: " + ", ".join(arms), "arms": {}}
    print("%s: %s not exact; full recomputation runs once more" % (step, ", ".join(arms)), flush=True)
    try:
        st = X.settle([old["r1"], old["r2"]])
        rf = A.arm_full(X, sample, old["r1"], old["r2"], U, CW, label + ".confirm")
        out["full"] = arm_time(rf)
        out["full"]["settle"] = st
        d2 = EV.digests(X, step, cbam, cvcf, cdig)
        d1 = EV._json(full_dig) if os.path.exists(full_dig) else {}
        b1, b2 = d1.get("bam") or {}, d2.get("bam") or {}
        v1, v2 = d1.get("vcf") or {}, d2.get("vcf") or {}
        out["bam_same_as_first"] = bool(b1.get("ordered")) and b1.get("ordered") == b2.get("ordered")
        out["vcf_same_as_first"] = bool(v1.get("body")) and v1.get("body") == v2.get("body") and v1.get("header") == v2.get("header")
        out["records"] = (b1.get("records"), b2.get("records"))
        if not out["bam_same_as_first"]:
            out["reads_vs_first"] = EV.diff_reads(X, step, full_bam, cbam, CW, "first_vs_confirm")
        for k in arms:
            ex = EV.exactness(X, "%s %s%s %s vs confirm" % (sample, U["name"], label, k), cbam, os.path.join(W, k + ".bam"),
                              cvcf, os.path.join(W, k + ".vcf"), CW, k)
            out["arms"][k] = ex
            res["arms"][k]["exactness_vs_confirm"] = ex
        again = [k for k in arms if (out["arms"][k] or {}).get("exact") is not True]
        if again and X.C.get("confirm_rerun_arm", True):
            out["arms_again"] = {}
            for k in again:
                rule = k.split(".", 1)[1] if "." in k else None
                astep = "%s %s%s %s.again" % (sample, U["name"], label, k)
                print("%s: %s differs from both full runs; it runs once more" % (astep, k), flush=True)
                st = X.settle([old["r1"], old["r2"], old["bam"]])
                rg = A.arm_gl1seq(X, sample, U, CW, old, rule, label + ".confirm")
                ab = os.path.join(CW, k + ".bam")
                ex = EV.exactness(X, astep, full_bam, ab, os.path.join(W, "full.vcf"), os.path.join(CW, k + ".vcf"), CW, k + ".again")
                a1 = EV.digests(X, astep + " first", os.path.join(W, k + ".bam"), os.path.join(W, k + ".vcf"),
                                os.path.join(W, k + ".digest.json"))
                a2 = EV.digests(X, astep, ab, os.path.join(CW, k + ".vcf"), os.path.join(CW, k + ".digest.json"))
                ex["same_as_first_arm_run"] = bool((a1.get("bam") or {}).get("ordered")) and \
                    (a1.get("bam") or {}).get("ordered") == (a2.get("bam") or {}).get("ordered") and \
                    (a1.get("vcf") or {}).get("body") == (a2.get("vcf") or {}).get("body")
                ex["wall_s"] = arm_time(rg).get("wall_s")
                ex["settle"] = st
                out["arms_again"][k] = ex
                res["arms"][k]["exactness_again"] = ex
        out["done"] = True
        out["reproduced"] = [k for k in arms if difference_reproduced(out, k)]
        confirm_cleanup(X, W, CW, out, arms, keep_again=keep_again)
    except StepError as e:
        out["error"] = str(e)[-3000:]
    return out


def chain_source(W0: str, tag: str, arm: Optional[dict]) -> Optional[str]:
    """The folder a chain's next step starts from for one gl1-seq arm of its first step (5.11.11):
    the arm's own folder when its first run left its outputs; else, when that run was not exact
    and the arm's second run (confirm_full) was, the confirmation's folder; else None."""
    if (arm or {}).get("error"):
        return None
    if os.path.exists(os.path.join(W0, tag + ".bam")):
        return W0
    again = (arm or {}).get("exactness_again") or {}
    CW = os.path.join(W0, "confirm")
    if again.get("exact") is True and os.path.exists(os.path.join(CW, tag + ".bam")):
        return CW
    return None


def difference_reproduced(fc: Optional[dict], k: str) -> bool:
    """Does arm k's difference from full recomputation count as gl1-seq's? Yes without a finished
    confirmation; with one, when the arm also differs from the second full run and, if it ran again,
    its second run also differs from the first full run."""
    if not fc or not fc.get("done"):
        return True
    if ((fc.get("arms") or {}).get(k) or {}).get("exact") is True:
        return False
    again = (fc.get("arms_again") or {}).get(k)
    return again is None or again.get("exact") is not True


def confirm_cleanup(X: A.Ctx, W: str, CW: str, out: dict, arms: List[str], keep_again: bool = False) -> None:
    """After a confirmation: the second runs' BAM files go (their digests, the comparisons and the
    diff-reads lists stay); the first runs' stay only for an arm whose difference came back.
    `keep_again` (5.11.11): an arm's second run that is exact keeps its outputs, for the next step of
    a chain (chain_source). In v60 the first step of E12 lost both: its arms' first runs were not
    exact, their second runs were, and the second step found nothing to start from."""
    if X.C.get("keep_bams"):
        return
    _rm(*[os.path.join(CW, "full.bam" + x) for x in ("", ".bai")])
    for k, ex in (out.get("arms_again") or {}).items():
        if keep_again and (ex or {}).get("exact") is True:
            continue
        _rm(*[os.path.join(CW, k + x) for x in (".bam", ".bam.bai", ".bam.gord")])
    for k in arms:
        if k not in out.get("reproduced", []):
            _rm(*[os.path.join(W, k + x) for x in (".bam", ".bam.bai", ".bam.gord")])


def gl1seq_inexact(res: dict) -> List[str]:
    """The gl1-seq arms of an update's run whose result is not exact (planned dense arms are full
    recomputation and exact by construction; a check that failed counts as not exact)."""
    out = []
    for k, r in (res.get("arms") or {}).items():
        if not k.startswith("gl1seq") or not isinstance(r, dict) or r.get("dense") or r.get("skipped"):
            continue
        if (r.get("variant") or {}).get("name") == "noreach":
            continue                             # 5.11: the arm without the reach check is an ablation, not gl1-seq as released
        if r.get("check_failed") or (not r.get("error") and (r.get("exactness") or {}).get("exact") is not True):
            out.append(k)
    return out


def headline_variants(C: dict, nm: str) -> List[str]:
    """The further gl1-seq arms of the headline update (5.11): the earlier alignment rules, and the
    calls planned without the reach check."""
    if nm != C.get("headline_update"):
        return []
    return list(C.get("zone_variants") or []) + (["noreach"] if C.get("reach_ablation") else [])


def st_e1(X: A.Ctx, old: dict) -> dict:
    C = X.C
    U = updates(C)
    out = {}
    for nm in C.get("e1_updates", []):
        if nm not in U:
            continue
        out[nm] = run_update(X, C["main_sample"], U[nm], old, ARMS, C.get("moving_rules", ["stationary", "tie-free"]),
                             variants=headline_variants(C, nm))
    return out


def file_bytes(*paths: str) -> Optional[int]:
    """The total size of files that exist (None when none does)."""
    s = [os.path.getsize(p) for p in paths if p and os.path.exists(p)]
    return sum(s) if s else None


def st_e10(X: A.Ctx, old: dict) -> dict:
    """5.11: a CRAM-only archive, the alignments kept as CRAM and the FASTQ files gone, as 1000
    Genomes, UK Biobank and All of Us distribute their genomes. On the main sample:

      * the archive: the original BAM as CRAM 3.0 (named in the command; NM and MD kept as they are)
        and as CRAM 3.1, sizes and times to write and to read each; the CRAM 3.0 decoded, restored
        (arms.cram_decode), checked against the BAM's ordered digest and compared with the BAM
        record for record (gl1-seq's sidecars apply to it only if equal); the CRAM 3.1 checked by
        the digest;
      * the FASTQ files' reads record (outside every arm's time): the reads digest that the pairs an
        alignment gives back must have, and how the names ended in the files (/1 and /2, or
        nothing), which a BAM does not hold and minimap2's choice among equal hits depends on;
      * per update of e10_updates (default: the headline update): gl1-seq from the CRAM (decode and
        restore, classify reading the pairs from the alignment with the digest checked, map, merge,
        calls, CRAM) and full recomputation from the CRAM as archives do it (the FASTQ rebuilt with
        samtools collate | samtools fastq, the names with their endings where the record says they
        had them, map, sort, calls, CRAM), both against E1's full arm of the update: by
        comparison while its files are there, else by its content digests (collate hands the pairs
        over in another order, so the records of full recomputation from the CRAM may tie in another
        order: their multiset is what must equal; the calls are compared as they are).

    Each arm's time is its whole path from the CRAM to a CRAM. Results: results/e10_cram.json."""
    C = X.C
    s = C["main_sample"]
    U = updates(C)
    old_fa = C["old_reference"]
    W = os.path.join(C["work"], s, "e10")
    os.makedirs(W, exist_ok=True)
    res = load_result(C, "e10_cram") or {}
    res.update({"sample": s, "samtools": tool_version(X.samtools if isinstance(X.samtools, str) else X.samtools[0], "samtools"),
                "engine": A.engine_id(X)})
    cram = os.path.join(W, s + ".old.cram")
    cram31 = os.path.join(W, s + ".old.v31.cram")
    arch = res.get("archive") or {}
    try:
        if not arch.get("done"):
            arch["encode_3.0"] = A.cram_encode(X, "%s e10 encode cram 3.0" % s, old["bam"], old_fa, cram)
            arch["decode_3.0"] = A.cram_decode_time(X, "%s e10 decode cram 3.0" % s, cram, old_fa)
            if C.get("e10_cram31", True):
                arch["encode_3.1"] = A.cram_encode(X, "%s e10 encode cram 3.1" % s, old["bam"], old_fa, cram31, version="3.1")
                arch["decode_3.1"] = A.cram_decode_time(X, "%s e10 decode cram 3.1" % s, cram31, old_fa)
            sidecars = {k: file_bytes(old[k]) for k in ("names", "ties", "foot")}
            sidecars["gord"] = file_bytes(old["bam"] + ".gord")
            arch["bytes"] = {"bam": file_bytes(old["bam"]), "bai": file_bytes(old["bam"] + ".bai"), "cram_3.0": file_bytes(cram),
                             "cram_3.1": file_bytes(cram31), "fastq": file_bytes(old["r1"], old["r2"]), "sidecars": sidecars,
                             "sidecars_total": sum(v for v in sidecars.values() if v)}
            # what an archive keeps of the BAM it lets go: the ordered digest of its records (32
            # bytes), which every later decode is checked against by the restore step itself
            arch["original_digest"] = (EV.digests(X, "%s e10 original" % s, old["bam"], None, os.path.join(W, s + ".old.digest.json"))
                                       .get("bam") or {})
            # the round trip: the CRAM, decoded and restored (the RG tag's place, the header's @SQ
            # lines: arms.cram_decode), gives back the BAM's records, in order, byte for byte: by
            # the digest the restore step reports (not enforced by it here, so that a BAM that
            # differs stays for the comparison to say where), and by comparison record for record
            rt = os.path.join(W, s + ".roundtrip.bam")
            arch["roundtrip_decode"] = A.cram_decode(X, "%s e10 round trip decode" % s, cram, old_fa, rt, header=old.get("header"))
            arch["restore"] = EV._json(rt + ".restore.json") or None
            got, want = (arch["restore"] or {}).get("ordered"), arch["original_digest"].get("ordered")
            arch["roundtrip_digest_equal"] = (got == want) if got and want else None
            rep = os.path.join(W, "roundtrip.compare.json")
            X.R.run("%s e10 round trip compare-bam" % s, X.eng("compare-bam", "--a", old["bam"], "--b", rt, "--report", rep,
                                                             "--threads", X.engine_threads), [rep], ok=(0, 3))
            arch["roundtrip"] = EV._json(rep)
            X.consume("%s e10 round trip decode" % s, rt)
            if C.get("e10_cram31", True):
                # CRAM 3.1, which archives are moving to: the same records back, by the digest (no
                # BAM is made of it); a difference is recorded and does not stop the 3.0 arms
                r31 = os.path.join(W, s + ".v31.restore.json")
                try:
                    arch["check_3.1"] = A.cram_check(X, "%s e10 check cram 3.1" % s, cram31, old_fa, r31, header=old.get("header"),
                                                     expect=arch["original_digest"].get("ordered"))
                except StepError as e:
                    arch["check_3.1_error"] = str(e)[-1500:]
                arch["restore_3.1"] = EV._json(r31) or None
            X.consume("%s e10 encode cram 3.1" % s, cram31)
            arch["done"] = bool((arch["roundtrip"] or {}).get("identical_in_order")) and arch["roundtrip_digest_equal"] is not False
            arch.pop("error", None)
    except StepError as e:
        arch["error"] = str(e)[-3000:]
    res["archive"] = arch
    res.pop("not_run", None)
    rt = arch.get("roundtrip") or {}
    if arch.get("error"):
        res["not_run"] = "the CRAM archive could not be made or read: %s" % arch["error"][-500:]
    elif not rt.get("identical_in_order") or arch.get("roundtrip_digest_equal") is False:
        # the decoded CRAM is not the original analysis: its sidecars would name other records, and
        # nothing an arm made of it could be called a reuse of this archive
        res["not_run"] = ("the CRAM, decoded and restored, does not give back the original BAM's records in order "
                          "(first difference: %s; digests equal: %s; %s)" % (
                              json.dumps(rt.get("first_difference"))[:600], arch.get("roundtrip_digest_equal"),
                              os.path.join(W, "roundtrip.compare.json")))
    save_result(C, "e10_cram", res)
    if res.get("not_run"):
        # the arms are not run and a later run of the stage tries the archive again (another
        # samtools, a corrected engine); the campaign's other stages do not depend on this one, so
        # it goes on unless e10_required says to stop here
        X.R.forget_prefix("%s e10 round trip" % s)
        print("E10 NOT RUN: %s" % res["not_run"], flush=True)
        if C.get("e10_required"):
            raise SystemExit("E10: %s" % res["not_run"])
        return res
    # the reads digest of the FASTQ files: what classify must get back from the alignment
    dj = os.path.join(W, s + ".reads.digest.json")
    try:
        X.R.run("%s e10 reads digest" % s, X.eng("reads-digest", "--r1", old["r1"], "--r2", old["r2"], "--threads", X.engine_threads),
                [dj], stdout=dj)
        digest = EV._json(dj).get("digest")
    except StepError as e:
        res["reads_digest_error"] = str(e)[-2000:]
        digest = None
    res["reads_digest"] = EV._json(dj)
    out = res.get("updates") or {}
    for nm in (C.get("e10_updates") or [C.get("headline_update", "grc-v2")]):
        if nm not in U:
            continue
        Uu = U[nm]
        info = A.plan_info(X, Uu)
        WU = os.path.join(C["work"], s, nm + ".cram")
        os.makedirs(WU, exist_ok=True)
        E1 = os.path.join(C["work"], s, nm)
        full_bam, full_vcf, full_dig = (os.path.join(E1, x) for x in ("full.bam", "full.vcf", "full.digest.json"))
        r = out.get(nm) or {}
        rule = None if info["coordinate_preserving"] else C.get("moving_rules", ["stationary"])[0]
        tag = "gl1seq" + ("." + rule if rule else "")
        dense = info["zones_fraction"] > float(C.get("dense_cutoff", 0.5)) and not C.get("force_reuse")
        if dense:
            r[tag] = {"planner": "full recomputation (zones cover %.0f%% of the genome)" % (100 * info["zones_fraction"]), "dense": True}
        elif not finished_arm(r.get(tag)):
            step = "%s %s.cram %s" % (s, nm, tag)
            try:
                st = X.settle([cram, old["names"], old["foot"], old["bam"] + ".gord"])
                rg = A.arm_gl1seq_cram(X, s, Uu, WU, old, cram, digest, rule, record=dj,
                                       expect=(arch.get("original_digest") or {}).get("ordered"))
                g = arm_time(rg)
                g["settle"] = st
                g["engine"] = A.engine_id(X)
                g["restore"] = EV._json(os.path.join(WU, "old.dec.bam.restore.json")) or None
                g["classify"] = EV._json(os.path.join(WU, tag + ".classify", "classify.json"))
                g["merge"] = EV._json(os.path.join(WU, tag + ".merge.json"))
                g["cram_bytes"] = file_bytes(os.path.join(WU, tag + ".cram"))
                g["exactness"] = EV.exactness(X, step, full_bam, os.path.join(WU, tag + ".bam"), full_vcf,
                                              os.path.join(WU, tag + ".vcf"), WU, tag, full_digests=full_dig)
                r[tag] = g
                if (g["exactness"] or {}).get("exact") is True and not C.get("keep_bams"):
                    drop_outputs(X, step + " classify+map+merge+calls", [os.path.join(WU, tag + x) for x in (".bam", ".bam.bai", ".bam.gord")])
            except CheckFailed as e:
                r[tag] = {"error": str(e)[-3000:], "check_failed": True, "exactness": {"exact": False, "by": "check"}}
            except StepError as e:
                r[tag] = {"error": str(e)[-3000:]}
            out[nm] = r
            res["updates"] = out
            save_result(C, "e10_cram", res)
        if not finished_arm(r.get("full")):
            step = "%s %s.cram full" % (s, nm)
            try:
                st = X.settle([cram])
                rf = A.arm_full_cram(X, s, Uu, WU, cram, record=dj)
                f = arm_time(rf)
                f["settle"] = st
                f["cram_bytes"] = file_bytes(os.path.join(WU, "full.cram"))
                # collate's order: the records as a multiset; the calls as they are
                f["exactness"] = EV.exactness(X, step, full_bam, os.path.join(WU, "full.bam"), full_vcf,
                                              os.path.join(WU, "full.vcf"), WU, "full", full_digests=full_dig)
                r["full"] = f
                if not C.get("keep_bams"):
                    drop_outputs(X, step + " map+sort", [os.path.join(WU, "full.bam"), os.path.join(WU, "full.bam.bai")])
            except StepError as e:
                r["full"] = {"error": str(e)[-3000:]}
            out[nm] = r
        g, f = r.get(tag) or {}, r.get("full") or {}
        if g.get("wall_s") and f.get("wall_s"):
            r["speedup"] = f["wall_s"] / g["wall_s"]
            if g.get("cpu_s") and f.get("cpu_s"):
                r["cpu_ratio"] = f["cpu_s"] / g["cpu_s"]
        out[nm] = r
        res["updates"] = out
        save_result(C, "e10_cram", res)
    return res


def st_e9(X: A.Ctx, old: dict) -> dict:
    C = X.C
    U = updates(C)
    out = {}
    for nm in C.get("e1_updates", []):
        if nm not in U:
            continue
        info = A.plan_info(X, U[nm])
        W = os.path.join(C["work"], C["main_sample"], nm)
        os.makedirs(W, exist_ok=True)
        rules = C.get("moving_rules", ["stationary", "tie-free"]) if not info["coordinate_preserving"] else [None]
        for rule in rules:
            if info["zones_fraction"] > float(C.get("dense_cutoff", 0.5)):
                out["%s %s" % (nm, rule)] = {"plan": "full recomputation", "zones_fraction": info["zones_fraction"]}
                continue
            r = A.planner_estimate(X, C["main_sample"], U[nm], W, old, rule, int(C.get("planner_pairs", 2000000)))
            est = EV._json(os.path.join(W, "planner" + ("." + rule if rule else ""), "classify.json"))
            out["%s %s" % (nm, rule)] = {"seconds": r["wall_s"], "estimate": est.get("estimate"), "pairs": est.get("pairs"),
                                          "from": "the first pairs of the input"}
    save_result(C, "e9_planner", out)
    # 5.11: the same estimate from pairs drawn across the whole input (the first pairs of a FASTQ
    # file come from one corner of one flow cell): a keyed subsample with its own original analysis'
    # reports, which describe the same pairs as the whole read set's
    f = float(C.get("planner_fraction", C.get("pilot_fraction", 0.01)) or 0)
    if f > 0:
        try:
            r1, r2 = subsample(X, C["main_sample"], f)
            smp = "%s.f%g" % (C["main_sample"], f)
            olds = original_of(X, smp, r1, r2)
            for nm in C.get("e1_updates", []):
                if nm not in U:
                    continue
                info = A.plan_info(X, U[nm])
                if info["zones_fraction"] > float(C.get("dense_cutoff", 0.5)):
                    continue
                W = os.path.join(C["work"], smp, nm + ".planner")
                os.makedirs(W, exist_ok=True)
                for rule in (C.get("moving_rules", ["stationary", "tie-free"]) if not info["coordinate_preserving"] else [None]):
                    r = A.planner_estimate(X, smp, U[nm], W, olds, rule, None, name="planner_spread")
                    est = EV._json(os.path.join(W, "planner_spread" + ("." + rule if rule else ""), "classify.json"))
                    out["%s %s spread" % (nm, rule)] = {"seconds": r["wall_s"], "estimate": est.get("estimate"), "pairs": est.get("pairs"),
                                                         "from": "a keyed subsample of %g of the pairs, drawn across the input" % f,
                                                         "update": nm, "rule": rule}
        except StepError as e:
            out["spread_error"] = str(e)[-2000:]
        save_result(C, "e9_planner", out)
    return out


def st_e6(X: A.Ctx, old: dict) -> dict:
    """Successive corrections: A from the original analysis, then B from A's gl1-seq outputs; B's
    full arm is A+B's. 5.11: the chain is documented history, GIAB's first masked reference and then
    its second (grc-v1, grc-v1+grc-v2), as a user who had adopted the first would have met them."""
    C = X.C
    U = updates(C)
    chain = [u for u in C.get("e6_chain", []) if u in U]
    if len(chain) < 2:
        return {"skipped": "e6_chain updates are not built"}
    s = C["main_sample"]
    res = {}
    cur = old
    dirs = []
    for i, nm in enumerate(chain):
        r = run_update(X, s, U[nm], cur, ["full", "gl1seq"], ["stationary"], label=".e6", competitors=False, keep_gl1seq=True)
        res[nm] = r
        W = os.path.join(C["work"], s, nm + ".e6")
        dirs.append(W)
        keeps = A.plan_info(X, U[nm])["coordinate_preserving"]
        tag = "gl1seq" + (".stationary" if not keeps else "")
        foot, unrep = next_reports(cur, os.path.join(W, tag + ".classify", "remap.bits"), keeps,
                                   os.path.join(W, tag + ".unreported.bits"))
        cur = dict(cur, bam=os.path.join(W, tag + ".bam"), vcf=os.path.join(W, tag + ".vcf"),
                   tiles=X.tiles_path(U[nm]["new_reference"]), fa=U[nm]["new_reference"], foot=foot, unreported=unrep,
                   reach=os.path.join(W, tag + ".bam.reach"))   # 5.11: the step's own reach file, for the next
    save_result(C, "e6_successive", res)
    if not C.get("keep_bams") and all(result_ok(r) for r in res.values()):
        for W in dirs:
            for t in ("gl1seq", "gl1seq.stationary"):
                _rm(*[os.path.join(W, t + x) for x in (".bam", ".bam.bai", ".bam.gord")])
    return res


def next_reports(cur: dict, remap_bits: str, keeps_coordinates: bool, out: str) -> Tuple[Optional[str], Optional[str]]:
    """The footprints and the unreported pairs for the step after one of a chain (E6, DESIGN §2.6).
    The original mapping's reports describe the pairs the step reused (their mapping is the same),
    not those it re-mapped: those join the unreported pairs. The footprints are positions on the
    original reference: they hold on the next reference only when the step kept coordinates, and
    without them (or after a step that re-mapped everything, planned dense) the next step uses /3."""
    foot = cur.get("foot")
    if not os.path.exists(remap_bits):
        return None, None
    # 5.11: the pairs a step re-mapped are unreported after any step; the tie-free rule re-maps them
    # when a later step moves one of their candidates (engine classify.rs tie_bits)
    union_bits([p for p in (cur.get("unreported"), remap_bits) if p], out)
    return (foot if foot and keeps_coordinates else None), out


def union_bits(paths: List[str], out: str) -> None:
    """The union of gl1seq bit sets ("GL1BITS1", u64 n, u64 words), as one bit set."""
    import struct
    n, words = 0, []
    for p in paths:
        with open(p, "rb") as f:
            b = f.read()
        if len(b) < 16 or b[:8] != b"GL1BITS1":
            raise StepError("%s is not a gl1seq bit set" % p)
        m = struct.unpack("<Q", b[8:16])[0]
        w = struct.unpack("<%dQ" % ((m + 63) // 64), b[16:16 + 8 * ((m + 63) // 64)])
        n = max(n, m)
        if len(words) < len(w):
            words += [0] * (len(w) - len(words))
        for i, x in enumerate(w):
            words[i] |= x
    words += [0] * ((n + 63) // 64 - len(words))
    with open(out + ".tmp", "wb") as f:
        f.write(b"GL1BITS1" + struct.pack("<Q", n) + struct.pack("<%dQ" % len(words), *words))
    os.replace(out + ".tmp", out)


def st_e2(X: A.Ctx, old: dict) -> dict:
    """Replicates: every gl1-seq arm again (each checked against its update's full arm, by digest),
    and the full arm of one update again (with its own gl1-seq replicate)."""
    C = X.C
    U = updates(C)
    out = {}
    for rep in range(2, int(C.get("replicates", 3)) + 1):
        for nm in C.get("e1_updates", []):
            if nm not in U or A.plan_info(X, U[nm])["zones_fraction"] > float(C.get("dense_cutoff", 0.5)):
                continue
            arms = ["gl1seq"] + (["full"] if nm == C.get("replicate_full_update") else [])
            full_dir = None if "full" in arms else os.path.join(C["work"], C["main_sample"], nm)
            out["%s rep%d" % (nm, rep)] = run_update(X, C["main_sample"], U[nm], old, arms,
                                                     C.get("moving_rules", ["stationary", "tie-free"]),
                                                     label=".rep%d" % rep, competitors=False, full_dir=full_dir)
    save_result(C, "e2_replicates", out)
    return out


BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf_write(src: str, dst: str, threads: int) -> None:
    """src as BGZF (gzip members of at most 65,280 input bytes with the BC extra field, zlib level 6,
    then the end-of-file block), compressed by `threads` threads (zlib releases the GIL); the
    format of the campaign's FASTQ files, so that subsamples are read as the full read sets are.
    5.11: a source named *.gz is decompressed on the way (a published FASTQ file in plain gzip, which
    can only be read by one thread, written again as BGZF with its content unchanged)."""
    import gzip
    import io
    import struct
    import zlib
    from concurrent.futures import ThreadPoolExecutor
    opener = (lambda p: io.BufferedReader(gzip.GzipFile(p, "rb"), 16 << 20)) if src.endswith(".gz") else (lambda p: open(p, "rb"))

    def member(data: bytes) -> bytes:
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = c.compress(data) + c.flush()
        return (struct.pack("<4BI2BH2BHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(body) + 25) + body
                + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data)))

    with opener(src) as f, open(dst + ".tmp", "wb") as w, ThreadPoolExecutor(max(1, threads)) as ex:
        while True:
            blocks = []
            for _ in range(64 * max(1, threads)):
                b = f.read(65280)
                if not b:
                    break
                blocks.append(b)
            if not blocks:
                break
            for out in ex.map(member, blocks):
                w.write(out)
        w.write(BGZF_EOF)
    os.replace(dst + ".tmp", dst)


def subsample(X: A.Ctx, sample: str, fraction: float) -> tuple:
    """A keyed subsample of a sample's pairs, the same pairs for every arm, written as BGZF FASTQ like
    the full read sets (so that every point of a scaling series reads its input the same way)."""
    C = X.C
    r1, r2 = C["samples"][sample]
    d = os.path.join(C["work"], "subsamples")
    os.makedirs(d, exist_ok=True)
    o1, o2 = os.path.join(d, "%s.f%g_1.fq.gz" % (sample, fraction)), os.path.join(d, "%s.f%g_2.fq.gz" % (sample, fraction))
    step = "subsample %s %g" % (sample, fraction)
    if X.R.done(step, [o1, o2]) is None:
        p1, p2 = o1[:-3], o2[:-3]
        rec = X.R.run(step + " draw", X.eng("fastq-sample", "--r1", r1, "--r2", r2, "--fraction", fraction,
                                            "--key", C.get("audit_key", "00"), "--out1", p1, "--out2", p2,
                                            "--threads", X.engine_threads), [p1, p2], force=True)
        t0 = time.perf_counter()
        for p, o in ((p1, o1), (p2, o2)):
            bgzf_write(p, o, X.threads)
            os.remove(p)
        X.R.save(step, {"step": step, "wall_s": rec.get("wall_s", 0) + time.perf_counter() - t0, "outputs": [o1, o2]})
    return o1, o2


def original_of(X: A.Ctx, sample: str, r1: str, r2: str, old_fa: Optional[str] = None) -> dict:
    """The original analysis of a read set on the old reference (or on `old_fa`), named `sample`
    (its read group, and the name of its steps: one name per read set and reference)."""
    C = X.C
    W = os.path.join(C["work"], sample, "original")
    A.original(X, sample, r1, r2, old_fa or C["old_reference"], W)
    return old_of(C, sample, r1, r2, old_fa or C["old_reference"], W)


def drop_original(X: A.Ctx, sample: str, old: dict) -> None:
    """Remove an original analysis' BAM and sidecar once its runs are done (keep_bams keeps them)."""
    if X.C.get("keep_bams"):
        return
    for step, paths in (("%s original map+sort" % sample, (old["bam"], old["bam"] + ".bai")),
                        ("%s original sidecar" % sample, (old["bam"] + ".gord",))):
        for p in paths:
            if os.path.exists(p):
                X.R.consumed(step, p)


def st_e11(X: A.Ctx) -> dict:
    """5.11: another assembly. The main sample's reads (or a keyed subsample: e11.fraction) mapped to
    T2T-CHM13v2.0, and the published change to that assembly's analysis set, chrY's pseudoautosomal
    regions masked (update chm13-maskedY): the original analysis on CHM13, full recomputation on the
    masked reference, and gl1-seq. The rules, the engine and the tools are the same as on GRCh38;
    only the references differ. No truth set is scored here."""
    C = X.C
    U = updates(C)
    e = C.get("e11") or {}
    nm = e.get("update")
    if not nm or nm not in U:
        res = {"skipped": "e11.update is not set or not built (bench/home/make_updates.py chm13-maskedY)"}
        save_result(C, "e11_assembly", res)
        return res
    u = U[nm]
    s, f = C["main_sample"], float(e.get("fraction", 1.0) or 1.0)
    r1, r2 = C["samples"][s] if f >= 1 else subsample(X, s, f)
    tag = os.path.splitext(os.path.basename(u["old_reference"]))[0]
    smp = "%s%s@%s" % (s, "" if f >= 1 else ".f%g" % f, tag)
    old = original_of(X, smp, r1, r2, u["old_reference"])
    r = run_update(X, smp, u, old, ["full", "gl1seq"], C.get("moving_rules", ["stationary", "tie-free"]), competitors=False)
    res = {"update": nm, "sample": smp, "fraction": f, "old_reference": u["old_reference"], "run": r,
           "original": {"reach": EV._json(old["bam"] + ".reach.json") or None, "reads": EV._json(old["reads_json"]) or None}}
    save_result(C, "e11_assembly", res)
    if result_ok(r):
        drop_original(X, smp, old)
    return res


def st_e12(X: A.Ctx) -> dict:
    """5.11: successive moving updates. On a keyed subsample of the main sample (moves_fraction),
    the rearrangement from the original analysis and then a second rearrangement of the same
    sequence (moves_chain) from the first's gl1-seq outputs, once under each moving rule: the pairs
    the first step re-mapped have no tie report, and under the tie-free rule the second step must
    treat them so (DESIGN §2.6; 5.10 read their stale tie bits). Each step is compared with full
    recomputation on its reference."""
    C = X.C
    U = updates(C)
    chain = [u for u in (C.get("moves_chain") or []) if u in U]
    if len(chain) < 2:
        res = {"skipped": "moves_chain updates are not built"}
        save_result(C, "e12_moves", res)
        return res
    # 5.11.12: E12 run on its own (go.sh --check-e12), before any plans stage: the plans of its two
    # updates are made here. In a whole campaign the plans stage has made them and nothing is redone.
    for nm in chain[:2]:
        if not os.path.exists(os.path.join(C["work"], "updates", nm, "plan.json")):
            A.update_plan(X, U[nm], U[nm]["old_reference"])
    s, f = C["main_sample"], float(C.get("moves_fraction", 0.17))
    r1, r2 = subsample(X, s, f)
    smp = "%s.f%g" % (s, f)
    old = original_of(X, smp, r1, r2)
    rules = [r for r in C.get("moving_rules", ["stationary", "tie-free"])]
    # 5.11.4: E5 analyses the same keyed subsample (coverage_fractions holds moves_fraction) and
    # removes its original BAM when its runs are done; v60's E12 then found the analysis' marker,
    # not its BAM, and both gl1-seq arms failed at the merge. The BAM is mapped again (the same
    # records: minimap2 and samtools sort) when an arm of this stage still has to run from it.
    first_done = load_result(C, "update_%s_%s.e12" % (smp, chain[0])).get("arms") or {}
    if not all(finished_arm(first_done.get(a)) for a in ["full"] + ["gl1seq." + r for r in rules]):
        ensure_original(X, smp, old)
    res: dict = {"sample": smp, "fraction": f, "chain": chain, "steps": {}}
    # the first step: one run, every rule from the same original analysis
    first = run_update(X, smp, U[chain[0]], old, ["full", "gl1seq"], rules, label=".e12", competitors=False, keep_gl1seq=True)
    res["steps"][chain[0]] = first
    W0 = os.path.join(C["work"], smp, chain[0] + ".e12")
    dirs = [W0]
    ok = result_ok(first)
    for nm in chain[1:]:
        keeps = A.plan_info(X, U[nm])["coordinate_preserving"]
        for k, rule in enumerate(rules):
            tag0 = "gl1seq." + rule
            lab = ".e12." + rule
            done_before = load_result(C, "update_%s_%s%s" % (smp, nm, lab))
            if done_before.get("arms") and all(finished_arm(v) for v in done_before["arms"].values()) \
                    and not os.path.exists(os.path.join(W0, tag0 + ".bam")):
                # a stage run again after it finished: the first step's outputs were removed once both
                # steps were done; the second step's record stands (5.11.4)
                res["steps"]["%s %s" % (nm, rule)] = done_before
                dirs.append(os.path.join(C["work"], smp, nm + lab))
                continue
            src = chain_source(W0, tag0, first["arms"].get(tag0))
            if src is None:
                res["steps"]["%s %s" % (nm, rule)] = {"skipped": "the first step's %s arm left no outputs" % tag0}
                continue
            if src != W0:
                # 5.11.11: the arm's first run was not exact and its second run was: the chain goes
                # on from the second run, whose outputs equal full recomputation's
                res["steps"]["%s %s" % (nm, rule)] = {"started_from": "the exact second run of %s (%s)" % (tag0, src)}
            foot, unrep = next_reports(old, os.path.join(src, tag0 + ".classify", "remap.bits"), False,
                                       os.path.join(src, tag0 + ".unreported.bits"))
            cur = dict(old, bam=os.path.join(src, tag0 + ".bam"), vcf=os.path.join(src, tag0 + ".vcf"),
                       tiles=X.tiles_path(U[chain[0]]["new_reference"]), fa=U[chain[0]]["new_reference"], foot=foot,
                       unreported=unrep, reach=os.path.join(src, tag0 + ".bam.reach"))
            fd = None if k == 0 else os.path.join(C["work"], smp, nm + ".e12." + rules[0])
            r = run_update(X, smp, U[nm], cur, ["gl1seq"] + (["full"] if k == 0 else []), [rule] if not keeps else rules[:1],
                           label=lab, competitors=False, full_dir=fd)
            if src != W0:
                r = dict(r, started_from=res["steps"]["%s %s" % (nm, rule)]["started_from"])
            res["steps"]["%s %s" % (nm, rule)] = r
            dirs.append(os.path.join(C["work"], smp, nm + lab))
            ok = ok and result_ok(r)
        break                                        # the chain has two steps
    save_result(C, "e12_moves", res)
    if ok and not C.get("keep_bams"):
        for rule in rules:
            for d in (W0, os.path.join(W0, "confirm")):
                _rm(*[os.path.join(d, "gl1seq." + rule + x) for x in (".bam", ".bam.bai", ".bam.gord")])
        drop_original(X, smp, old)
    return res


def st_e5(X: A.Ctx) -> dict:
    """Coverage: keyed subsamples of the main sample (the full read set is E1)."""
    C = X.C
    U = updates(C)
    out = {}
    nm = C.get("scaling_update") or C.get("headline_update", "grc-v2")
    for f in C.get("coverage_fractions", []):
        r1, r2 = subsample(X, C["main_sample"], f)
        smp = "%s.f%g" % (C["main_sample"], f)
        old = original_of(X, smp, r1, r2)
        out[str(f)] = run_update(X, smp, U[nm], old, ["full", "gl1seq"], C.get("moving_rules", ["stationary"]), competitors=False)
        if result_ok(out[str(f)]):
            drop_original(X, smp, old)
    save_result(C, "e5_coverage", out)
    return out


def st_e4(X: A.Ctx) -> dict:
    """Threads: one keyed subsample, one original analysis, then full and gl1-seq at each thread
    count (every program at that count, sort memory unchanged in total)."""
    C = X.C
    U = updates(C)
    out = {}
    nm = C.get("scaling_update") or C.get("headline_update", "grc-v2")
    f = float(C.get("thread_fraction", 0.067))
    r1, r2 = subsample(X, C["main_sample"], f)
    smp = "%s.f%g" % (C["main_sample"], f)
    old = original_of(X, smp, r1, r2)
    base = {k: v for k, v in C.items() if k not in ("sort_mem", "standalone_sort_mem")}
    for t in C.get("thread_counts", []):
        C2 = dict(base, threads=t, sort_threads=t, call_jobs=t, engine_threads=t, view_threads=t, merge_threads=t)
        X2 = A.Ctx(C2, X.R)
        out[str(t)] = run_update(X2, smp, U[nm], old, ["full", "gl1seq"], C.get("moving_rules", ["stationary"]),
                                 label=".t%d" % t, competitors=False)
    if all(result_ok(r) for r in out.values()):
        drop_original(X, smp, old)
    save_result(C, "e4_threads", out)
    return out


def cohort_reads(X: A.Ctx, s: str) -> tuple:
    """A cohort sample's pairs as two BGZF FASTQ files: the download (1000 Genomes CRAM, through
    bench/home/fetch.py into DATA/data, reused when present) collated and written by samtools
    (secondary, supplementary, singleton and unpaired reads left out; names without /1 /2); or, for a
    sample of `read_sources`, its published FASTQ files written again as BGZF."""
    C = X.C
    r1 = os.path.join(C["data"], "reads", s + "_1.fq.gz")
    r2 = os.path.join(C["data"], "reads", s + "_2.fq.gz")
    step = "%s fastq" % s
    if X.R.done(step, [r1, r2]) is not None or (os.path.exists(r1) and os.path.exists(r2)):
        return r1, r2
    downloads = os.path.join(C["data"], "data")
    src = (C.get("read_sources") or {}).get(s)
    if src:
        # 5.11: a genome whose download is a pair of FASTQ files (GIAB's HG002 and HG005 from Google's
        # PCR-free runs): fetched when missing, and written again as BGZF, content unchanged
        import re
        files = lock_paths_sample(C, src, s)
        if len(files) < 2:
            subprocess.run([sys.executable, "-I", os.path.join(ROOT, "bench", "home", "fetch.py"), downloads, "%s:%s" % (src, s)], check=True)
            files = lock_paths_sample(C, src, s)
        m1 = [p for p in files if re.search(r"(?:[._]R?1)\.f(?:ast)?q(?:\.gz)?$", p)]
        m2 = [p for p in files if re.search(r"(?:[._]R?2)\.f(?:ast)?q(?:\.gz)?$", p)]
        if len(m1) != 1 or len(m2) != 1:
            raise StepError("the download of %s (%s:%s) is not one pair of FASTQ files: %s" % (s, src, s, files))
        os.makedirs(os.path.dirname(r1), exist_ok=True)
        t0 = time.perf_counter()
        for a, b in ((m1[0], r1), (m2[0], r2)):
            print("[%s] %s: %s as BGZF" % (time.strftime("%H:%M:%S"), step, os.path.basename(a)), flush=True)
            bgzf_write(a, b, X.threads)
        X.R.save(step, {"step": step, "wall_s": time.perf_counter() - t0, "from": [m1[0], m2[0]], "outputs": [r1, r2]})
        return r1, r2
    crams = [p for p in lock_paths_sample(C, "sample", s) if p.endswith(".cram")]
    if not crams:
        subprocess.run([sys.executable, "-I", os.path.join(ROOT, "bench", "home", "fetch.py"), downloads, "sample:" + s], check=True)
        crams = [p for p in lock_paths_sample(C, "sample", s) if p.endswith(".cram")]
    refs = lock_paths(C, "sample_reference")
    if not crams or not refs:
        raise StepError("no CRAM of %s or no CRAM reference in %s (bench/home/fetch.py sample:%s sample_reference)" % (s, downloads, s))
    os.makedirs(os.path.dirname(r1), exist_ok=True)
    if not os.path.exists(refs[0] + ".fai"):
        X.R.run("cohort reference faidx", X.st("faidx", refs[0]), [refs[0] + ".fai"])
    parts1, parts2, jobs = [], [], []
    for k, cram in enumerate(crams):
        p1, p2 = r1 + ".part%d.gz" % k, r2 + ".part%d.gz" % k
        parts1.append(p1)
        parts2.append(p2)
        jobs.append([Proc("collate", X.st("collate", "-@", X.threads, "-O", "-u", "--reference", refs[0], cram,
                                          X.tmp("%s.collate.%d" % (s, k))), stdout="next"),
                     Proc("fastq", X.st("fastq", "-@", X.threads, "-n", "-1", p1, "-2", p2, "-0", "/dev/null", "-s", "/dev/null", "-"),
                          stdin="prev")])
    for k, job in enumerate(jobs):
        X.R.pipeline("%s fastq part %d" % (s, k), job, [parts1[k], parts2[k]])
    for parts, out in ((parts1, r1), (parts2, r2)):
        with open(out + ".tmp", "wb") as w:
            for p in parts:
                with open(p, "rb") as f:
                    shutil.copyfileobj(f, w, 16 << 20)          # BGZF members concatenate
        os.replace(out + ".tmp", out)
        for p in parts:
            os.remove(p)
    X.R.save(step, {"wall_s": 0, "crams": crams})
    return r1, r2


def lock_paths_sample(C: dict, source: str, sample: str):
    p = os.path.join(C["data"], "data", "sources.lock.json")
    try:
        with open(p) as f:
            lock = json.load(f)
    except OSError:
        return []
    return sorted(v["path"] for v in lock.values() if v.get("source") == source and v.get("sample") == sample
                  and os.path.exists(v["path"]))


def st_e3(X: A.Ctx) -> dict:
    """The cohort: each sample's reads (from its download), its original analysis, the cohort
    updates (full and gl1-seq); then its BAMs and, unless kept, its FASTQ files are removed."""
    C = X.C
    U = updates(C)
    out = {}
    for s in C.get("cohort", []):
        try:
            r1, r2 = cohort_reads(X, s)
        except (StepError, subprocess.CalledProcessError) as e:
            out[s] = {"error": str(e)[-2000:]}
            save_result(C, "e3_cohort", out)
            continue
        C["samples"][s] = [r1, r2]
        old = original_of(X, s, r1, r2)
        runs = []
        arms = list((C.get("cohort_arms") or {}).get(s) or ["full", "gl1seq"])     # 5.11: HG002 also runs the competitors
        for nm in C.get("cohort_updates", []):
            if nm in U:
                out["%s %s" % (s, nm)] = run_update(X, s, U[nm], old, arms, C.get("moving_rules", ["stationary"]),
                                                    competitors=any(a not in ("full", "gl1seq") for a in arms))
                runs.append(out["%s %s" % (s, nm)])
                save_result(C, "e3_cohort", out)
        if not all(result_ok(r) for r in runs):
            continue                             # a resumed campaign still finds this sample's inputs
        drop_original(X, s, old)
        if not C.get("keep_cohort_fastq"):
            for p in (r1, r2):
                if os.path.exists(p):
                    X.R.consumed("%s fastq" % s, p)
    save_result(C, "e3_cohort", out)
    return out


def reporting_minimap2(C: dict) -> str:
    """The reporting build the campaign's original analyses use (gsq-ht5, else ht4, ht3, stock)."""
    T = C["tools"]
    return T.get("minimap2_ht5") or T.get("minimap2_ht") or T.get("minimap2_ht3") or T["minimap2"]


def targeted(X: A.Ctx, W: str, seeds: int, cases: str = "long_ref,seed_filter,chain_moves") -> dict:
    """engine/tests/targeted.py with the campaign's tools (5.11): cases built to sit where a rule
    could fail, each compared with full recomputation: an indel in a long imperfect repeat whose
    REF allele reaches past the calling tile's pad, with the reference changed inside that reach
    (with the reach check, which must be exact, and without it); seeds at the aligner's occurrence
    filter; and chains in which a move follows a move."""
    C = X.C
    T = C["tools"]
    one = lambda v: v if isinstance(v, str) else v[0]  # noqa: E731
    os.makedirs(W, exist_ok=True)
    X.R.run("targeted %s" % os.path.basename(W), [T["python"], "-I", os.path.join(ROOT, "engine", "tests", "targeted.py"),
                                                 "--root", ROOT, "--work", W, "--seeds", seeds, "--cases", cases,
                                                 "--engine", T["gl1seq"], "--minimap2", T["minimap2"],
                                                 "--minimap2-ht", reporting_minimap2(C),
                                                 "--samtools", one(T["samtools"]), "--bcftools", one(T["bcftools"]),
                                                 *(["--bcftools-gsq", one(T["bcftools_gsq"])] if T.get("bcftools_gsq") else []),
                                                 "--wgsim", T.get("wgsim", "wgsim"), "--python", T["python"],
                                                 "--pythonpath", C.get("pythonpath", ""), "--threads", X.threads],
            [os.path.join(W, "targeted.json")], ok=(0, 3))
    return EV._json(os.path.join(W, "targeted.json"))


def adversarial(X: A.Ctx, W: str, seeds: int, first_seed: int, extra=()) -> dict:
    C = X.C
    T = C["tools"]
    one = lambda v: v if isinstance(v, str) else v[0]  # noqa: E731
    os.makedirs(W, exist_ok=True)
    X.R.run("adversarial %s" % os.path.basename(W), [T["python"], "-I", os.path.join(ROOT, "engine", "tests", "adversarial.py"),
                                                     "--root", ROOT, "--work", W, "--seeds", seeds, "--first-seed", first_seed,
                                                     "--engine", T["gl1seq"], "--minimap2", T["minimap2"],
                                                     "--minimap2-ht", reporting_minimap2(C),
                                                     "--samtools", one(T["samtools"]), "--bcftools", one(T["bcftools"]),
                                                     "--wgsim", T.get("wgsim", "wgsim"), "--python", T["python"],
                                                     "--pythonpath", C.get("pythonpath", ""), "--threads", X.threads, *extra],
            [os.path.join(W, "adversarial.json")], ok=(0, 3))
    return EV._json(os.path.join(W, "adversarial.json"))


def st_smoke(X: A.Ctx) -> dict:
    """Two small adversarial cases end to end on this machine's tools: the original analysis, the
    full arm, the gl1-seq arm under every rule, compared record by record."""
    C = X.C
    res = adversarial(X, os.path.join(C["work"], "smoke"), int(C.get("smoke_seeds", 2)), 9001,
                      ["--length", str(C.get("smoke_length", 1500000)), "--pairs", str(C.get("smoke_pairs", 60000))])
    save_result(C, "smoke", res)
    if not res or res.get("not_exact"):
        bad = [c for c in (res or {}).get("cases_detail", []) if not c.get("exact")]
        raise SystemExit("smoke test failed: %d of %d cases not exact (%s); see %s" % (
            len(bad), (res or {}).get("cases", 0), "; ".join((c.get("error") or "outputs differ")[:200] for c in bad),
            os.path.join(C["work"], "smoke")))
    print("smoke: %d cases exact" % res.get("exact", 0))
    return res


def st_pilot(X: A.Ctx) -> dict:
    """Every arm of every E1 update on a keyed subsample of the main sample (1% by default): the whole
    pipeline, evaluations included, on this machine's tools and data in well under an hour, before
    the days of runs. A gl1-seq arm that is not exact stops the campaign; an arm that fails is
    reported loudly (its E1 runs would fail the same way) and the campaign goes on (a fix and
    `go.sh --resume` re-run only what failed), unless `pilot_problems_stop` is set (5.11.12, in
    every configuration it writes): then any problem stops it too."""
    C = X.C
    U = updates(C)
    f = float(C.get("pilot_fraction", 0.01))
    r1, r2 = subsample(X, C["main_sample"], f)
    smp = "%s.f%g" % (C["main_sample"], f)
    old = original_of(X, smp, r1, r2)
    out, problems, inexact = {}, [], []
    for nm in C.get("e1_updates", []):
        if nm not in U:
            continue
        res = run_update(X, smp, U[nm], old, ARMS, C.get("moving_rules", ["stationary", "tie-free"]), label=".pilot",
                         truth_sample=C["main_sample"], variants=headline_variants(C, nm))
        out[nm] = res
        for arm, r in res["arms"].items():
            if not isinstance(r, dict):
                continue
            if (r.get("variant") or {}).get("name") == "noreach":
                # the arm without the reach check: a failure is a problem to see, a difference a result
                if r.get("error"):
                    problems.append("%s %s: %s" % (nm, arm, r["error"].strip().splitlines()[-1][:300] if r["error"].strip() else "error"))
                elif (r.get("exactness") or {}).get("exact") is not True:
                    print("pilot: %s %s differs from full recomputation: on this subsample the reach check is what makes the "
                          "calls exact (DESIGN §3.2)" % (nm, arm), flush=True)
                continue
            if arm.startswith("gl1seq") and r.get("check_failed"):
                inexact.append("%s %s (a check failed: %s)" % (nm, arm, r["error"].strip().splitlines()[-1][:300] if r["error"].strip() else ""))
            elif r.get("error"):
                problems.append("%s %s: %s" % (nm, arm, r["error"].strip().splitlines()[-1][:300] if r["error"].strip() else "error"))
            elif arm.startswith("gl1seq") and not r.get("dense") and (r.get("exactness") or {}).get("exact") is not True:
                # 5.9: a difference that did not come back (confirm_full) is the machine's or the
                # aligner's, reported loudly; one that did stops the campaign
                if difference_reproduced(res.get("full_confirm"), arm):
                    inexact.append("%s %s" % (nm, arm))
                else:
                    problems.append("%s %s differed from full recomputation, but not when run again (results/pilot.json "
                                    "full_confirm): a run that did not reproduce" % (nm, arm))
        if res.get("truth_error"):
            problems.append("%s truth VCF: %s" % (nm, res["truth_error"].strip().splitlines()[-1][:300]))
        ca = res.get("calls_accuracy") or {}
        if isinstance(ca, dict) and ca.get("error"):
            problems.append("%s calls accuracy (rtg): %s" % (nm, ca["error"].strip().splitlines()[-1][:300]))
        for arm, e in (ca.items() if isinstance(ca, dict) else []):
            if isinstance(e, dict) and e.get("error"):
                problems.append("%s %s vcfeval: %s" % (nm, arm, e["error"].strip().splitlines()[-1][:300]))
    # 5.11.18: and everything the final verdict names in the records so far (final_report.verdict).
    # The rules above read an arm's own error; a comparison or an evaluation that did not finish is
    # kept inside the arm's record, and in v61 the CrossMap arms on the calls passed the pilot that way,
    # so the campaign ran on for a day although it could no longer end perfect
    own = {("%s %s%s %s" % (smp, U[nm]["name"], ".pilot", arm)) for nm, res in out.items() for arm, r in res["arms"].items()
           if isinstance(r, dict) and r.get("error")}
    try:
        import final_report as FR
        # (not what an earlier pilot's record named: that is this pilot's to say again)
        named = [p_ for p_ in FR.verdict(C, final=False)["problems"] if not p_.startswith("pilot: ")]
    except Exception as e:  # noqa: BLE001  (the verdict could not be read: itself a problem)
        named = ["the verdict over the records could not be read: %s" % e]
    for p_ in named:
        if not any(p_.startswith(k + " failed:") for k in own):
            problems.append("verdict: " + p_)
    out["verdict"] = {"inexact": inexact, "problems": problems, "fraction": f}
    save_result(C, "pilot", out)
    if all(result_ok(r) for k, r in out.items() if k != "verdict"):
        drop_original(X, smp, old)
    if inexact:
        raise SystemExit("pilot: gl1-seq is not exact in %s; see %s (results/pilot.json)" % ("; ".join(inexact), C["work"]))
    for p_ in problems:
        print("PILOT WARNING: %s" % p_)
    print("pilot: every gl1-seq arm exact; %d problem(s)%s" % (len(problems), " (above)" if problems else ""))
    if problems and C.get("pilot_problems_stop"):
        # 5.11.12: a campaign that is to run perfectly from the start (v61, v62) stops here, in its first
        # hours: an arm or an evaluation that fails on the 1% subsample fails the same way on the whole
        # genome days later (v60's wide region re-mapping did)
        raise SystemExit("pilot: %d problem(s) (above, and in results/pilot.json); pilot_problems_stop is set, so the campaign "
                         "stops before the days of runs (GO.md M4)" % len(problems))
    return out


def st_e7(X: A.Ctx) -> dict:
    C = X.C
    # e7_length and e7_pairs (optional) set the size of each synthetic case (the harness' own
    # defaults otherwise: 3 Mb, 150,000 pairs); a stand-in on a small machine takes smaller ones
    size = [x for k, flag in (("e7_length", "--length"), ("e7_pairs", "--pairs")) if C.get(k) for x in (flag, str(C[k]))]
    res = adversarial(X, os.path.join(C["work"], "e7"), int(C.get("e7_seeds", 200)), 1, size)
    save_result(C, "e7_adversarial", res)
    n = int(C.get("e7_targeted_seeds", 3) or 0)
    if n > 0:
        try:
            tr = targeted(X, os.path.join(C["work"], "e7_targeted"), n, C.get("e7_targeted_cases", "long_ref,seed_filter,chain_moves"))
        except StepError as e:
            tr = {"error": str(e)[-3000:]}
        save_result(C, "e7_targeted", tr)
        res = {"adversarial": res, "targeted": tr}
    return res


def st_report(X: A.Ctx) -> dict:
    sys.path.insert(0, HERE)
    import report
    return report.build(X.C)


def status(C: dict) -> None:
    """What is done (result files, steps), whether a campaign runs, the end of the log, free disk."""
    W = C["work"]
    d = os.path.join(W, "results")
    print("results in %s:" % d)
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        p = os.path.join(d, f)
        print("  %-40s %s" % (f, time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p)))))
    sd = os.path.join(W, "state")
    n = len(os.listdir(sd)) if os.path.isdir(sd) else 0
    print("finished steps: %d" % n)
    for name in ("smoke", "pilot"):
        try:
            with open(os.path.join(d, name + ".json")) as f:
                r = json.load(f)
        except (OSError, ValueError):
            continue
        if name == "smoke":
            print("smoke: %s of %s cases exact" % (r.get("exact"), r.get("cases")))
        else:
            v = r.get("verdict") or {}
            print("pilot: %s; %d problem(s)" % ("NOT EXACT: " + "; ".join(v["inexact"]) if v.get("inexact") else "every gl1-seq arm exact",
                                                len(v.get("problems") or [])))
            for p_ in v.get("problems") or []:
                print("  PILOT WARNING: " + p_)
    # 5.11.12: the verdict over every record written so far (final_report.verdict): a campaign that
    # is to run perfectly from the start shows at once when it no longer does
    try:
        import final_report as FR
        for i, line in enumerate(FR.verdict_lines(FR.verdict(C, final=False), limit=10)):
            print(("so far: " if i == 0 else "") + line)
    except Exception as e:  # noqa: BLE001  (status prints what it can)
        print("so far: the records could not be read (%s)" % e)
    lockp = os.path.join(W, "campaign.lock")
    held = False
    if os.path.exists(lockp):
        with open(lockp, "a+") as f:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                fcntl.flock(f, fcntl.LOCK_UN)
            except OSError:
                held = True
        if held:
            with open(lockp) as f:
                print("a campaign is running: PID and start %s" % f.read().strip())
    if not held:
        print("no campaign is running")
    log = os.path.join(W, "campaign.log")
    if os.path.exists(log):
        with open(log, "rb") as f:
            f.seek(max(0, os.path.getsize(log) - 4000))
            tail = f.read().decode(errors="replace").splitlines()[-8:]
        print("end of %s:" % log)
        for line in tail:
            print("  " + line)
    for k in ("work", "sort_tmp"):
        if os.path.exists(C[k]):
            print("free on %-8s %6.0f GB (%s)" % (k, shutil.disk_usage(C[k]).free / 1e9, C[k]))


OPEN_FILES_WANTED = 65536
OPEN_FILES_LOW = 4096


def raise_open_file_limit(want: int = OPEN_FILES_WANTED) -> Tuple[int, int, Optional[str]]:
    """5.9.1: the soft limit on open files raised to `want` (or to the hard limit, if that is lower)
    for this process and every step it starts, which inherit it. Engine 5.6.0's vcf-assemble held
    every batch file of an arm's streamed calls open at once, which is thousands on a whole genome
    and more than the usual soft limit of 1,024: the FixItFelix arm's assembly stopped there on v50's
    data. Engine 5.6.1 keeps at most 64 of them open; the higher limit is for every tool a step runs.
    Returns (limit before, limit now, a note when the limit stays below OPEN_FILES_LOW)."""
    import resource
    inf = resource.RLIM_INFINITY
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    before = soft
    target = want if hard == inf else min(want, hard)
    if soft != inf and soft < target:
        try:
            resource.setrlimit(resource.RLIMIT_NOFILE, (target, hard))
        except (ValueError, OSError):
            pass
        soft = resource.getrlimit(resource.RLIMIT_NOFILE)[0]
    note = None
    if soft != inf and soft < OPEN_FILES_LOW:
        note = ("this process may open only %d files (hard limit %s): raise the hard limit (`ulimit -Hn`, "
                "/etc/security/limits.conf) to at least %d" % (soft, "unlimited" if hard == inf else hard, OPEN_FILES_LOW))
    return before, soft, note


def fmt_limit(n: int) -> str:
    import resource
    return "unlimited" if n == resource.RLIM_INFINITY else str(n)


# The stages no other stage builds on. A stage of these that stops on an error nobody planned for (a
# bug, a tool that fails on data the stand-in does not have) is recorded and the campaign goes on to
# the others, which is what a run of several days should do with an experiment that has nothing to
# do with the next; it is run again by name once its cause is fixed. A stage's own stop is another
# thing and still ends the campaign: a gl1-seq arm that is not exact (SystemExit), a failed check
# (CheckFailed).
MAY_FAIL = ["e9", "e2", "e6", "e5", "e4", "e10", "e12", "e11", "e3", "e7"]


def stage_error(C: dict, stage: str, exc: Optional[BaseException]) -> dict:
    """Record a stage's error in results/stage_errors.json (the report lists them), or with `exc`
    None clear the record of a stage that has now run through."""
    import traceback
    errs = load_result(C, "stage_errors") or {}
    if exc is None:
        if stage in errs:
            del errs[stage]
            save_result(C, "stage_errors", errs)
        return errs
    tb = traceback.extract_tb(exc.__traceback__)
    where = ["%s:%d in %s" % (os.path.basename(f.filename), f.lineno, f.name) for f in tb[-4:]]
    errs[stage] = {"at": time.strftime("%Y-%m-%d %H:%M:%S"), "error": "%s: %s" % (type(exc).__name__, str(exc)[-1500:]),
                   "where": where, "traceback": "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))[-6000:]}
    save_result(C, "stage_errors", errs)
    return errs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("stages", nargs="*")
    ap.add_argument("--config")
    ap.add_argument("--home")
    ap.add_argument("--data")
    ap.add_argument("--other-hardware", action="store_true",
                    help="continue a campaign begun on another machine (hw.py: one campaign, one machine)")
    a = ap.parse_args()
    if a.stages[:1] == ["init"]:
        init(a.home or "~/gsq", a.data or "/data/gsq", a.config or os.path.join(os.path.expanduser(a.home or "~/gsq"), CAMPAIGN + ".json"))
        return
    if not a.config:
        raise SystemExit("--config is required (python3 -I bench/v4/campaign.py init writes one)")
    C = load(a.config)
    stages = a.stages or ["all"]
    if stages == ["status"]:
        status(C)
        return
    X = ctx(C)
    lockf = open(os.path.join(C["work"], "campaign.lock"), "a+")
    try:
        fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        raise SystemExit("another campaign.py is running on %s" % C["work"])
    lockf.seek(0)
    lockf.truncate()
    lockf.write("%d %s\n" % (os.getpid(), time.strftime("%Y-%m-%d %H:%M:%S")))
    lockf.flush()
    hw.guard(C["work"], allow_other=a.other_hardware, m=C["_machine"])
    nofile_before, nofile, nofile_note = raise_open_file_limit()
    print("machine: %s; threads %d, sort %d MB beside the aligner, %d MB alone%s; open files %s%s" % (
        hw.describe(C["_machine"]), int(C["threads"]), int(C.get("sort_mem_total_mb", 8192)),
        int(C.get("standalone_sort_mem_total_mb", 16384)),
        " (auto: %s)" % ", ".join(C["_auto"]) if C.get("_auto") else "",
        fmt_limit(nofile), " (raised from %s)" % fmt_limit(nofile_before) if nofile != nofile_before else ""), flush=True)
    if nofile_note:
        print("note: " + nofile_note, flush=True)
    for note in hw.mismatches(C):
        print("note: %s sets %s for another machine (bench/v4/repoint.py --auto-hw lets it follow the machine)" % (C["_path"], note), flush=True)
    if stages[:1] == ["request-rerun"]:
        request_rerun(C, stages[1:])
        return
    if stages == ["all"]:
        stages = STAGES
    old: List[Optional[dict]] = [None]

    def the_original() -> dict:
        if old[0] is None:
            old[0] = st_original(X, C["main_sample"])
        return old[0]

    def run_stage(s: str) -> None:
        if s == "check":
            st_check(X)
        elif s == "smoke":
            st_smoke(X)
        elif s == "references":
            st_references(X)
        elif s == "plans":
            st_plans(X)
        elif s == "pilot":
            st_pilot(X)
        elif s == "original":
            the_original()
        elif s == "reports":
            st_reports(X, C["main_sample"], the_original())
        elif s == "e1":
            st_e1(X, the_original())
        elif s == "e9":
            st_e9(X, the_original())
        elif s == "e6":
            st_e6(X, the_original())
        elif s == "e2":
            st_e2(X, the_original())
        elif s == "e10":
            st_e10(X, the_original())
        elif s == "e5":
            st_e5(X)
        elif s == "e11":
            st_e11(X)
        elif s == "e12":
            st_e12(X)
        elif s == "e4":
            st_e4(X)
        elif s == "e3":
            st_e3(X)
        elif s == "e7":
            st_e7(X)
        elif s == "report":
            st_report(X)
        else:
            raise SystemExit("unknown stage %s (stages: %s)" % (s, " ".join(STAGES)))

    may_fail = set(C.get("stages_may_fail", MAY_FAIL))
    stopped = []
    for s in stages:
        t0 = time.time()
        print("=== stage %s (%s)" % (s, time.strftime("%Y-%m-%d %H:%M:%S")), flush=True)
        try:
            run_stage(s)
        except CheckFailed:         # a check that failed is a finding, never passed over
            raise
        except Exception as e:      # noqa: BLE001  (not SystemExit: a stage's own stop ends the campaign)
            if s not in may_fail:
                raise
            err = stage_error(C, s, e)[s]
            stopped.append(s)
            print("=== stage %s STOPPED ON AN ERROR after %.0f s: %s (%s). No other stage builds on it, so the campaign goes on; "
                  "the error is in results/stage_errors.json and in the report. Once its cause is fixed: "
                  "bash bench/v4/go.sh --stages \"%s report\"" % (s, time.time() - t0, err["error"][-400:], "; ".join(err["where"][-2:]), s),
                  flush=True)
            continue
        if s in may_fail:
            stage_error(C, s, None)
        print("=== stage %s done in %.0f s" % (s, time.time() - t0), flush=True)
    if stopped:
        raise SystemExit("stages that stopped on an error (the others ran): %s; see results/stage_errors.json" % " ".join(stopped))


if __name__ == "__main__":
    main()
