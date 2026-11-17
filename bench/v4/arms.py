"""The arms of the benchmark (engine/DESIGN.md §6) and the analyses they start from.

Every arm runs on the same machine with the same thread budget and the same tool builds, starts from
the same original analysis (old BAM, old VCF, old tiles) and ends with an indexed BAM on the new
reference (except crossmap_vcf) and calls by the same tiled caller (call/bcftools-mpileup/4), so
that all of them can be compared with the full arm record by record and call by call. Steps not
specific to reuse use the same program and options in every arm that has them.
"""
from __future__ import annotations

import json
import math
import os
import shutil
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, List, Optional, Sequence, Tuple

import airlift as AL  # noqa: E402
import disk_probe as DISK  # noqa: E402
import hw  # noqa: E402
from runner import Proc, Runner, StepError, run_job


def tiles_path_of(C: dict, fa: str, mean: Optional[int] = None) -> str:
    """The calling tiles of a reference at the campaign's mean (call/bcftools-mpileup/4), or at `mean`:
    REF.tMEAN.tiles, so that campaigns of different tilings never share one, and a 4.1 campaign never
    writes the 4.0 campaign's REF.tiles (a 4.0 campaign on the same machine can be resumed later)."""
    m = int(mean if mean is not None else C.get("tiles_mean", 25000))
    return fa + ".t%d.tiles" % m


def mmi_reusable(mmi: str, fa: str, k: int = 21, w: int = 11) -> Optional[str]:
    """Why an existing minimap2 index (made by `minimap2 -x sr -d`, as the references stage does)
    cannot stand for a new build of the same reference, or None when it can: it is complete (the
    size its own header and buckets imply, as minimap2 2.28's mm_idx_dump writes them), has -x sr's
    k and w, stores names and sequences, names the reference's sequences with their lengths in
    order (from REF.fai), and is not older than REF. Then the index a new build would write is the
    same file, and a campaign on the same machine (4.0's, kept to be resumed) keeps its own."""
    import struct
    try:
        size = os.path.getsize(mmi)
        if os.path.getmtime(mmi) < os.path.getmtime(fa):
            return "older than the reference"
        seqs = []
        with open(fa + ".fai") as f:
            for line in f:
                p = line.split("\t")
                seqs.append((p[0], int(p[1])))
        with open(mmi, "rb", buffering=0) as f:   # unbuffered: a read per bucket, not 8 kB
            if f.read(4) != b"MMI\x02":
                return "not a minimap2 index"
            iw, ik, ib, n_seq, flag = struct.unpack("<5I", f.read(20))
            if (ik, iw) != (k, w) or flag & 7 or ib > 30:
                return "k %d, w %d, flags %d: not minimap2 -x sr's index" % (ik, iw, flag)
            if n_seq != len(seqs):
                return "%d sequences, the reference has %d" % (n_seq, len(seqs))
            total = 0
            for name, length in seqs:
                n = f.read(1)[0]
                if f.read(n).decode("latin-1") != name or struct.unpack("<I", f.read(4))[0] != length:
                    return "sequence names or lengths differ from the reference"
                total += length
            pos = f.tell()
            for _ in range(1 << ib):
                f.seek(pos)
                b = f.read(4)
                if len(b) < 4:
                    return "truncated"
                pos += 4 + 8 * struct.unpack("<i", b)[0]
                f.seek(pos)
                b = f.read(4)
                if len(b) < 4:
                    return "truncated"
                pos += 4 + 16 * struct.unpack("<I", b)[0]
            if pos + 4 * ((total + 7) // 8) != size:
                return "%d bytes, its contents imply %d" % (size, pos + 4 * ((total + 7) // 8))
    except (OSError, ValueError, IndexError, struct.error) as e:
        return "unreadable: %s" % e
    return None


class Ctx:
    """Configuration, tools and the runner. `C` is the campaign configuration (campaign.py)."""

    def __init__(self, C: dict, R: Runner):
        hw.resolve(C)  # 5.7: settings written "auto" follow this machine (bench/v4/hw.py)
        self.C, self.R = C, R
        T = C["tools"]
        self.samtools, self.bcftools = T["samtools"], T["bcftools"]
        # 4.2 (call/bcftools-mpileup/5): many tiles per mpileup run, with the gsq-b1 build, which
        # calls every region of -R from a new process's state (bench/bcftools_gsq)
        self.bcftools_gsq = T.get("bcftools_gsq") or ""
        self.call_batch = bool(C.get("call_batch", False))
        self.mm2, self.engine = T["minimap2"], T["gl1seq"]
        # the reporting build of minimap2 for the original analysis (bench/minimap2_ht: gsq-ht5 adds
        # where each chaining pass's ties lie, which align/minimap2-sr/6 reads; gsq-ht4 the footprints
        # the vanish and local rules read; gsq-ht3 has the tie bits only)
        self.mm2_ht5 = T.get("minimap2_ht5") or ""
        self.mm2_ht = self.mm2_ht5 or T.get("minimap2_ht") or T.get("minimap2_ht3") or T["minimap2"]
        self.python, self.root = T["python"], C["root"]
        # One rule for every arm (engine/DESIGN.md §6): every program gets all T hardware threads;
        # samtools sort beside an aligner gets sort_mem_total_mb in all (default 8 GB), a sort that
        # runs alone standalone_sort_mem_total_mb (default 16 GB); BAM compression -@ T.
        self.threads = int(C["threads"])
        self.sort_threads = int(C.get("sort_threads") or self.threads)
        self.sort_mem = C.get("sort_mem") or "%dM" % max(100, int(C.get("sort_mem_total_mb", 8192)) // self.sort_threads)
        self.solo_sort_mem = C.get("standalone_sort_mem") or "%dM" % max(100, int(C.get("standalone_sort_mem_total_mb", 16384)) // self.threads)
        self.call_jobs = int(C.get("call_jobs") or self.threads)
        self.engine_threads = int(C.get("engine_threads") or self.threads)
        self.view_threads = int(C.get("view_threads") or self.sort_threads)
        self.merge_threads = int(C.get("merge_threads") or self.threads)

    # ------------------------------------------------------------------ fairness between arms
    def settle(self, inputs: Sequence[str]) -> dict:
        """Before each arm, the same starting state whatever ran before it (outside the arm's time).
        Inputs that together fit in half of the memory are read through once, so that every arm
        starts with them cached; larger inputs (the 30x read sets and BAMs) cannot stay cached from
        one arm to the next, so every arm reads them from disk. Then wait, up to cool_max_s, until
        the hottest thermal zone is below cool_below_c, so that no arm starts on a CPU the previous
        arm left hot. 5.11 (`disk_settle`, default on; bench/v4/disk_probe.py): the file systems of
        the work folder and the sort scratch are trimmed when sudo allows it, the write rate is
        measured with a short test file, and the arm waits while the rate is below
        disk_min_write_mb_s, so that no arm starts on a disk the arms before it left full of
        deleted blocks. Returns what was done, kept with the arm's record."""
        out: dict = {}
        if not self.C.get("settle", True):
            return out
        files = [p for p in dict.fromkeys(inputs) if p and os.path.isfile(p)]
        total = sum(os.path.getsize(p) for p in files)
        try:
            with open("/proc/meminfo") as f:
                mem = int(f.readline().split()[1]) * 1024
        except (OSError, ValueError, IndexError):
            mem = 0
        if files and mem and total < mem // 2:
            t0 = time.perf_counter()
            for p in files:
                with open(p, "rb", buffering=0) as f:
                    while f.readinto(self._buf):
                        pass
            out["warmed_bytes"] = total
            out["warm_s"] = time.perf_counter() - t0
        else:
            out["warmed_bytes"] = 0
        from runner import max_temp_c
        t0, below, cap = time.perf_counter(), float(self.C.get("cool_below_c", 60)), float(self.C.get("cool_max_s", 180))
        t = max_temp_c()
        while t is not None and t > below and time.perf_counter() - t0 < cap:
            time.sleep(5)
            t = max_temp_c()
        out["waited_s"] = time.perf_counter() - t0
        out["start_temp_c"] = t
        if self.C.get("disk_settle", True):
            try:
                out["disk"] = DISK.settle_disk(self.C, [p for p in dict.fromkeys((self.C.get("work"), self.C.get("sort_tmp"))) if p])
            except OSError as e:                     # the probe is a measurement: an arm never fails on it
                out["disk"] = {"error": str(e)[-300:]}
        return out

    _buf = bytearray(8 << 20)

    # ------------------------------------------------------------------ tools
    def st(self, *a) -> List[str]:
        return list(self.samtools) + [str(x) for x in a] if isinstance(self.samtools, list) else [self.samtools] + [str(x) for x in a]

    def bt(self, *a) -> List[str]:
        return list(self.bcftools) + [str(x) for x in a] if isinstance(self.bcftools, list) else [self.bcftools] + [str(x) for x in a]

    def gsq(self, *a) -> List[str]:
        return [self.python, "-I", "-c", "import sys; sys.path.insert(0, sys.argv[1]); from gl1seq.cli import run; "
                "sys.exit(run(sys.argv[2:]))", self.root, "--json"] + [str(x) for x in a]

    def eng(self, *a) -> List[str]:
        return [self.engine] + [str(x) for x in a]

    def mm2_cmd(self, exe: str, index: str, r1: str, r2: str, sample: str, threads: Optional[int] = None) -> List[str]:
        rg = "@RG\\tID:%s\\tSM:%s" % (sample, sample)
        return [exe, "-ax", "sr", "-t", str(threads or self.threads), "--secondary=no", "-R", rg, index, r1, r2]

    def sort_cmd(self, out: str, tmp: str, index: bool = True, uncompressed: bool = False) -> List[str]:
        a = ["sort", "-@", self.sort_threads, "-m", self.sort_mem, "-T", tmp]
        if uncompressed:
            a += ["-u", "-o", "-", "-"]
        else:
            a += (["--write-index", "-o", out + "##idx##" + out + ".bai"] if index else ["-o", out]) + ["-"]
        return self.st(*a)

    def ht_version(self) -> str:
        """The reporting minimap2's version ("2.28-r1209-gsq-ht4" or "-ht5" for footprints)."""
        if not hasattr(self, "_ht_version"):
            import subprocess
            try:
                self._ht_version = subprocess.run([self.mm2_ht, "--version"], capture_output=True, text=True, timeout=60).stdout.strip()
            except (OSError, subprocess.TimeoutExpired):
                self._ht_version = ""
        return self._ht_version

    def zone_rule(self, old: dict, want: Optional[str] = None) -> str:
        """The local rule: align/minimap2-sr/7 with engine 5.2 ("local": /6, and the pairs whose ties
        /6 cannot order replayed from the old index the prep read; "local8" is /8, engine 5.3: every
        pair /6 re-maps for its local reasons replayed through chaining and chain_post; /6 is
        "local6", /5 "local5"; the
        original analysis' footprints, when it has them, let it relax its seed-filter conditions and
        fall back on a footprint case, and gsq-ht5's tie positions its tie condition); /4's vanish
        rule when the original analysis has footprints (gsq-ht4), else /3's block rule."""
        want = want or self.C.get("zone_rule", "local")
        foot = bool(old.get("foot") and os.path.exists(old["foot"]))
        if want in ("local", "local5", "local6", "local7", "local8"):
            return want
        if want == "vanish" and foot:
            return "vanish"
        return "block"

    def ht5_version(self) -> str:
        """The gsq-ht5 build's version ("2.28-r1209-gsq-ht5"), "" when none is set."""
        if not self.mm2_ht5:
            return ""
        import subprocess
        try:
            return subprocess.run([self.mm2_ht5, "--version"], capture_output=True, text=True, timeout=60).stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            return ""

    def zone_args(self, old: dict, want: Optional[str] = None) -> List[str]:
        z = self.zone_rule(old, want)
        if z == "block":
            # 5.11: pairs an earlier update of a chain re-mapped have no tie report either
            return ["--unreported", old["unreported"]] if old.get("unreported") else []
        a = ["--zone-rule", z]
        if z == "local8" and int(self.C.get("replay_max_anchors") or 0) > 0:
            # 5.5: /8 replays only pairs whose original first pass makes at most this many anchors
            a += ["--replay-max-anchors", str(int(self.C["replay_max_anchors"]))]
        if old.get("foot") and os.path.exists(old["foot"]):
            a += ["--foot", old["foot"]]
            if old.get("unreported"):
                a += ["--unreported", old["unreported"]]
        elif old.get("unreported"):
            a += ["--unreported", old["unreported"]]
        return a

    def tiles_mean(self) -> int:
        return int(self.C.get("tiles_mean", 25000))

    def tiles_path(self, fa: str) -> str:
        return tiles_path_of(self.C, fa)

    def mmi(self, fa: str) -> str:
        """The campaign's own minimap2 index of a reference (built by the references stage; an index
        left by another campaign is not used)."""
        return fa + self.C.get("mmi_suffix", ".v4.mmi")

    def reach_on(self) -> bool:
        """call/bcftools-mpileup/6 (5.11, DESIGN §3.2): tile reuse checked against how far the
        caller's indel scans read the reference (`call_reach`, default on)."""
        return bool(self.C.get("call_reach", True))

    def reach_args(self, old: dict) -> List[str]:
        """call-plan's --old-reach: the reach file of the analysis an update starts from."""
        if not self.reach_on():
            return []
        path = old.get("reach") or old["bam"] + ".reach"
        if not os.path.exists(path):
            raise StepError("%s is missing: the analysis the update starts from has no reach file (gl1seq reach; "
                            "an original analysis made before 5.11 gets one from `campaign.py --stages original`)" % path)
        return ["--old-reach", path]

    def reach_step(self, step: str, bam: str, fa: str, old: Optional[dict] = None, callplan: Optional[str] = None) -> dict:
        """The reach file of a BAM (gl1seq reach): from every record, or after an update (`old`,
        `callplan`) from the old analysis' file for reused tiles and, through the index, from the
        records of the tiles called again."""
        out = bam + ".reach"
        a = ["reach", "--bam", bam, "--fasta", fa, "--tiles", self.tiles_path(fa), "--out", out, "--report", out + ".json",
             "--pad", str(int(self.C.get("pad", 1000))), "--threads", self.engine_threads]
        if old is not None and callplan:
            a += ["--bai", bam + ".bai", "--callplan", callplan, "--old-reach", old.get("reach") or old["bam"] + ".reach"]
        return self.R.run(step, self.eng(*a), [out])

    def call_audit_args(self) -> List[str]:
        f = float(self.C.get("call_audit_fraction", 0) or 0)
        return ["--audit-fraction", str(f), "--audit-key", self.C.get("audit_key", "00" * 16)] if f > 0 else []

    def consume(self, step: str, path: str) -> None:
        """Remove an intermediate file that later steps have read (its step stays done)."""
        if not self.C.get("keep_intermediates"):
            self.R.consumed(step, path)

    def tmp(self, label: str) -> str:
        """A temporary-file prefix for samtools sort or collate, or the reads scratch of classify
        (5.11.11): every call makes a new, empty folder under sort_tmp, LABEL.attempt-XXXXXXXX, and
        returns a prefix inside it, after removing what earlier attempts of the same label left (their
        folders, and the LABEL.NNNN.bam files that versions before 5.11.11 wrote directly under
        sort_tmp). samtools sort creates each temporary file exclusively; when one of that name exists,
        left by an interrupted sort with the same prefix, it reports "failed to create", exits 0 and
        merges the old file in place of the block it could not write. In campaign v60 that cost two
        gl1-seq arms of E12 128 and 64 records (Runner.pipeline now fails such a step, and
        _remap_pipeline checks tag's count against merge's). Labels are distinct between the steps
        that run at the same time, so an earlier attempt's folder is never in use."""
        import glob as _glob
        import tempfile
        root = self.C["sort_tmp"]
        os.makedirs(root, exist_ok=True)
        stem = label + ".attempt-"
        for old in _glob.glob(os.path.join(_glob.escape(root), _glob.escape(stem) + "*")):
            rest = os.path.basename(old)[len(stem):]
            if rest and "." not in rest and os.path.isdir(old) and not os.path.islink(old):
                shutil.rmtree(old, ignore_errors=True)
        for old in _glob.glob(os.path.join(_glob.escape(root), _glob.escape(label) + ".[0-9][0-9][0-9][0-9].bam")):
            try:
                os.remove(old)
            except OSError:
                pass
        return os.path.join(tempfile.mkdtemp(prefix=stem, dir=root), "part")

    # ------------------------------------------------------------------ calls
    def tile_list(self, tiles_path: str) -> List[Tuple[str, int, int]]:
        out = []
        with open(tiles_path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                n, s, e = line.rstrip("\n").split("\t")
                out.append((n, int(s), int(e)))
        return out

    def call_jobs_for(self, ref: str, bam: str, parts: str, tiles: List[Tuple[str, int, int]],
                      which: Optional[List[int]] = None) -> List[List[Proc]]:
        """One bcftools mpileup | bcftools call pipeline per tile (call/bcftools-mpileup/4)."""
        os.makedirs(parts, exist_ok=True)
        jobs = []
        sel = None if which is None else set(which)
        for i, (n, s, e) in enumerate(tiles):
            if sel is not None and i not in sel:
                continue
            part = os.path.join(parts, "t%06d.vcf" % i)
            mp = self.bt("mpileup", "-f", ref, "-a", "AD,DP", "-r", "%s:%d-%d" % (n, s + 1, e), "-Ou", bam)
            ca = self.bt("call", "-mv", "-Ov", "-o", part)
            jobs.append([Proc("mpileup", mp, stdout="next"), Proc("call", ca, stdin="prev")])
        return jobs

    def call_batches(self, ntiles: int, which: Optional[List[int]] = None) -> List[List[int]]:
        """The tiles of each mpileup run (call/bcftools-mpileup/5): tiles of one parity in the tile
        list, so that no two tiles of a run touch, consecutive among them, about `call_batch_per_job`
        runs per job slot (so that the slow ones even out), at most `call_batch_max` tiles each."""
        idx = list(range(ntiles)) if which is None else sorted(which)
        per = max(1, self.call_jobs * int(self.C.get("call_batch_per_job", 6)))
        size = max(1, min(int(self.C.get("call_batch_max", 4000)), -(-len(idx) // per)))
        out = []
        for parity in (0, 1):
            cl = [i for i in idx if i % 2 == parity]
            out += [cl[k:k + size] for k in range(0, len(cl), size)]
        return out

    def batch_jobs_for(self, ref: str, bam: str, parts: str, tiles: List[Tuple[str, int, int]],
                       batches: List[List[int]]) -> Tuple[List[List[Proc]], List[str], str]:
        """One gsq-b1 mpileup | call pipeline per batch; returns the jobs, their VCFs and the batch list
        vcf-assemble reads (BATCH.vcf<TAB>tile,tile,...)."""
        os.makedirs(parts, exist_ok=True)
        jobs, vcfs, lines = [], [], []
        for b, tl in enumerate(batches):
            reg = os.path.join(parts, "b%06d.regions" % b)
            with open(reg, "w") as f:
                for i in tl:
                    n, s, e = tiles[i]
                    f.write("%s\t%d\t%d\n" % (n, s + 1, e))
            vcf = os.path.join(parts, "b%06d.vcf" % b)
            mp = self.btg("mpileup", "-f", ref, "-a", "AD,DP", "-R", reg, "-Ou", bam)
            ca = self.btg("call", "-mv", "-Ov", "-o", vcf)
            jobs.append([Proc("mpileup", mp, stdout="next"), Proc("call", ca, stdin="prev")])
            vcfs.append(vcf)
            lines.append("%s\t%s\n" % (os.path.basename(vcf), ",".join(map(str, tl))))
        lst = os.path.join(parts, "batches.tsv")
        with open(lst, "w") as f:
            f.writelines(lines)
        return jobs, vcfs, lst

    def btg(self, *a) -> List[str]:
        if not self.bcftools_gsq:
            raise StepError("call_batch needs tools.bcftools_gsq (bcftools 1.21-gsq-b1, built by bench/home/tools.py)")
        b = self.bcftools_gsq
        return list(b) + [str(x) for x in a] if isinstance(b, list) else [b] + [str(x) for x in a]

    def calls(self, step: str, ref: str, bam: str, tiles_path: str, parts: str, out_vcf: str,
              callplan: Optional[str] = None, old_vcf: Optional[str] = None, old_tiles: Optional[str] = None) -> Dict[str, dict]:
        """Tiled calling and assembly: every tile, or the plan's "call" tiles with the rest reused.
        A tile per bcftools run (call/bcftools-mpileup/4) or, with call_batch, many tiles per run
        (/5, the gsq-b1 build: each tile's records are those it gets alone). The calls step is the
        unit of resumption (an interrupted step calls its tiles again)."""
        recs = {}
        done = self.R.done(step + " assemble", [out_vcf])
        if done is not None:
            recs["calls"] = self.R.done(step + " calls") or {}
            recs["assemble"] = done
            return recs
        tiles = self.tile_list(tiles_path)
        which = None
        if callplan:
            which = []
            with open(callplan) as f:
                for i, line in enumerate(f):
                    if line.split("\t")[3] in ("call", "audit"):    # audited tiles are reused and called
                        which.append(i)
        ncalled = len(tiles) if which is None else len(which)
        if self.call_batch:
            shutil.rmtree(parts, ignore_errors=True)     # an interrupted run's batches are not reused
            batches = self.call_batches(len(tiles), which)
            jobs, outs, lst = self.batch_jobs_for(ref, bam, parts, tiles, batches)
            recs["calls"] = self.R.parallel(step + " calls", jobs, self.call_jobs, outputs=outs,
                                            meta={"tiles": len(tiles), "called": ncalled, "batches": len(batches)})
            a = ["vcf-assemble", "--batches", lst, "--out", out_vcf, "--report", out_vcf + ".assemble.json"]
        else:
            jobs = self.call_jobs_for(ref, bam, parts, tiles, which)
            part_files = [os.path.join(parts, "t%06d.vcf" % i) for i in (which if which is not None else range(len(tiles)))]
            recs["calls"] = self.R.parallel(step + " calls", jobs, self.call_jobs, outputs=part_files,
                                            meta={"tiles": len(tiles), "called": ncalled})
            a = ["vcf-assemble", "--parts", parts, "--out", out_vcf, "--report", out_vcf + ".assemble.json"]
        a += ["--callplan", callplan, "--old-vcf", old_vcf, "--old-tiles", old_tiles] if callplan else ["--tiles", tiles_path]
        recs["assemble"] = self.R.run(step + " assemble", self.eng(*a), [out_vcf])
        if not self.C.get("keep_parts"):
            shutil.rmtree(parts, ignore_errors=True)
        return recs

    def tile_control(self, step: str, ref: str, bam: str, tiles_path: str, vcf: str, W: str) -> dict:
        """With call_batch: a keyed sample of tiles (call_batch_control, default 2,000), and up to
        call_batch_control_deep (1,000) of the tiles with a record of raw depth over 255 (where
        bcftools samples columns with its random generator), called again one per process with stock
        bcftools (call/bcftools-mpileup/4), and each compared with the batched calls' records of the
        tile: they must be the same lines. A difference means the batched calls are not what the
        tiles get alone (the campaign stops)."""
        if not self.call_batch:
            return {}
        n = int(self.C.get("call_batch_control", 2000) or 0)
        out = os.path.join(W, os.path.basename(vcf) + ".tilecontrol.json")
        prev = self.R.done(step + " tile control", [out])
        if prev is not None:
            with open(out) as f:
                return json.load(f)
        import bisect
        import hashlib
        import re
        tiles = self.tile_list(tiles_path)
        key = bytes.fromhex(self.C.get("audit_key", "00" * 16))
        rank = lambda i: hashlib.sha256(key + ("%s:%d-%d" % tiles[i]).encode()).digest()
        ranked = sorted(range(len(tiles)), key=rank)
        sample = set(ranked[:min(n, len(tiles))])
        # and tiles with a record of raw depth over 255, where bcftools samples the column with its
        # random generator (the second state bench/bcftools_gsq resets): up to call_batch_control_deep
        by_seq = {}
        for i, (c, s0, e0) in enumerate(tiles):
            by_seq.setdefault(c, ([], []))
            by_seq[c][0].append(s0)
            by_seq[c][1].append(i)
        deep = set()
        n_deep = int(self.C.get("call_batch_control_deep", 1000) or 0)
        if n_deep:
            dp = re.compile(r"(?:^|;)DP=(\d+)")
            with open(vcf) as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    fl = line.split("\t", 8)
                    m = dp.search(fl[7])
                    if m and int(m.group(1)) > 255 and fl[0] in by_seq:
                        st, ix = by_seq[fl[0]]
                        k = bisect.bisect_right(st, int(fl[1]) - 1) - 1
                        if k >= 0:
                            deep.add(ix[k])
        deep_sample = set(sorted(deep, key=rank)[:n_deep])
        sample = sorted(sample | deep_sample)
        parts = os.path.join(W, os.path.basename(vcf) + ".tilecontrol.parts")
        shutil.rmtree(parts, ignore_errors=True)
        jobs = self.call_jobs_for(ref, bam, parts, tiles, sample)
        rec = self.R.parallel(step + " tile control calls", jobs, self.call_jobs,
                              outputs=[os.path.join(parts, "t%06d.vcf" % i) for i in sample],
                              meta={"tiles": len(sample)})

        def body(p):
            with open(p) as f:
                return [l for l in f if not l.startswith("#")]

        alone = {i: body(os.path.join(parts, "t%06d.vcf" % i)) for i in sample}
        want = {}
        for i in sample:
            want.setdefault(tiles[i][0], []).append((tiles[i][1], tiles[i][2], i))
        for v in want.values():
            v.sort()
        got = {i: [] for i in sample}
        starts = {c: [t[0] for t in v] for c, v in want.items()}
        with open(vcf) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                c, p = line.split("\t", 2)[:2]
                v = want.get(c)
                if not v:
                    continue
                p = int(p) - 1
                k = bisect.bisect_right(starts[c], p) - 1
                if k >= 0 and p < v[k][1]:
                    got[v[k][2]].append(line)
        differ = [i for i in sample if got[i] != alone[i]]
        res = {"tiles": len(sample), "deep_tiles": len(deep_sample), "tiles_with_deep_records": len(deep),
               "records": sum(len(v) for v in alone.values()), "differing_tiles": len(differ),
               "examples": ["%s:%d-%d" % (tiles[i][0], tiles[i][1] + 1, tiles[i][2]) for i in differ[:5]],
               "calls": {k: rec.get(k) for k in ("wall_s", "cpu_s")}}

        def write():
            with open(out + ".tmp", "w") as f:
                json.dump(res, f, indent=1)
            os.replace(out + ".tmp", out)
            return res

        self.R.python(step + " tile control", write, [out])
        shutil.rmtree(parts, ignore_errors=True)
        if differ:
            raise StepError("%s: %d of %d tiles called in batches differ from the same tiles called alone "
                            "(first %s): the batched calls are not call/bcftools-mpileup/4's" % (
                                step, len(differ), len(sample), res["examples"][0]))
        return res


# ---------------------------------------------------------------------------- reference preparation
def prepare_reference(X: Ctx, fa: str, label: str) -> Dict[str, dict]:
    """faidx, minimap2 index and tiles of a reference (shared by every arm and sample)."""
    recs = {}
    if not os.path.exists(fa + ".fai"):
        recs["faidx"] = X.R.run("ref %s faidx" % label, X.st("faidx", fa), [fa + ".fai"])
    mmi, step = X.mmi(fa), "ref %s minimap2 index" % label
    recs["index"] = X.R.done(step, [mmi])
    if recs["index"] is None:
        why = mmi_reusable(mmi, fa) if os.path.exists(mmi) else "none yet"
        if why is None:      # the same index a build would write (4.0's, on the same machine): kept as it is
            recs["index"] = X.R.python(step, lambda: {"reused": mmi, "bytes": os.path.getsize(mmi)}, [mmi])
            print("[%s] %s: the existing %s is complete and current: reused" % (time.strftime("%H:%M:%S"), step, mmi), flush=True)
        else:                # built beside it and renamed, so a cut-off build never leaves a partial index
            recs["index"] = X.R.run(step, [X.mm2, "-x", "sr", "-d", mmi + ".tmp", fa], [mmi + ".tmp"],
                                    meta={"replaces": why}, force=True)
            os.replace(mmi + ".tmp", mmi)
    tiles = X.tiles_path(fa)
    recs["tiles"] = X.R.run("ref %s tiles" % label, X.eng("tiles", "--fasta", fa, "--out", tiles, "--mean", X.tiles_mean()), [tiles])
    return recs


def update_plan(X: Ctx, U: dict, old_fa: str) -> Dict[str, dict]:
    """The engine's plan and its block/moved sets for one update (shared by every sample)."""
    W = os.path.join(X.C["work"], "updates", U["name"])
    os.makedirs(W, exist_ok=True)
    plan = os.path.join(W, "plan.json")
    recs = {"export": X.R.run("update %s plan" % U["name"],
                              X.gsq("engine-export", *U["certificates"], "--old", old_fa, "--new", U["new_reference"],
                                    "-o", plan, "--window", X.C.get("window", 2000), "--pad", X.C.get("pad", 1000)),
                              [plan], stdout=os.path.join(W, "plan.summary.json"))}
    # a dense update (zones over `dense_cutoff` of the genome) is full recomputation by plan: no
    # gl1-seq arm or planner reads its near set and vanish map, which on a genome-wide update would
    # take more memory than the machine has (30 GB of the mini PC's 31 for major-snv); /3's sets only,
    # as in 4.0 (region re-mapping reads those)
    with open(plan) as f:
        zf = float(json.load(f).get("zones_fraction", 0.0))
    dense = zf > float(X.C.get("dense_cutoff", 0.5)) and not X.C.get("force_reuse")
    step = "update %s prep" % U["name"]
    pj = os.path.join(W, "prep", "prep.json")
    if not dense and prep_outdated(pj):
        # 5.1: align/minimap2-sr/6 reads the zone map of prep 5.1.0 (GL1ZMAP2: strands, distances on
        # both sides, unstable positions, divergence predecessors); a prep of an older engine is made again
        X.R.forget(step)
    recs["prep"] = X.R.run(step, X.eng("prep", "--plan", plan, "--old-mmi", X.mmi(old_fa), "--new-mmi",
                                       X.mmi(U["new_reference"]), "--out", os.path.join(W, "prep"), *(["--no-vanish"] if dense else [])),
                           [pj])
    return recs


def prep_outdated(prep_json: str) -> bool:
    """A prep written by an engine older than 5.1.0 (format gl1seq-prep/4 or earlier): its zone map
    lacks what align/minimap2-sr/6 reads."""
    try:
        with open(prep_json) as f:
            return json.load(f).get("format") not in ("gl1seq-prep/5",)
    except (OSError, ValueError):
        return False


def plan_info(X: Ctx, U: dict) -> dict:
    with open(os.path.join(X.C["work"], "updates", U["name"], "plan.json")) as f:
        p = json.load(f)
    return {"coordinate_preserving": p["coordinate_preserving"], "order_preserving": p["order_preserving"],
            "zones_fraction": p["zones_fraction"], "changed": [s["name"] for s in p["sequences"] if s.get("changed")]}


# ---------------------------------------------------------------------------- original analysis
def original(X: Ctx, sample: str, r1: str, r2: str, old_fa: str, W: str) -> Dict[str, dict]:
    """minimap2 (tie-reporting build) | gl1seq original-tee | samtools sort; the ordinal sidecar;
    tiled calls. The BAM equals stock minimap2's (the tee removes the ht tags)."""
    os.makedirs(W, exist_ok=True)
    P = os.path.join(W, sample)
    bam, vcf = P + ".old.bam", P + ".old.vcf"
    recs = {}
    outs = [bam, bam + ".bai", P + ".ties", P + ".names"] + ([P + ".foot"] if X.ht_version().endswith(("gsq-ht4", "gsq-ht5")) else [])
    recs["map"] = X.R.pipeline("%s original map+sort" % sample, [
        Proc("minimap2", X.mm2_cmd(X.mm2_ht, X.mmi(old_fa), r1, r2, sample), stdout="next"),
        Proc("tee", X.eng("original-tee", "--prefix", P), stdin="prev", stdout="next"),
        Proc("sort", X.sort_cmd(bam, X.tmp("%s.orig" % sample)), stdin="prev")], outs)
    recs["sidecar"] = X.R.run("%s original sidecar" % sample,
                              X.eng("sidecar-build", "--keys", P + ".keys", "--names", P + ".names", "--bam", bam,
                                    "--out", bam + ".gord", "--threads", X.engine_threads), [bam + ".gord"])
    shutil.rmtree(P + ".keys", ignore_errors=True)    # the sort keys serve the sidecar only
    if os.path.exists(bam) or X.R.done("%s original header" % sample, [bam + ".header"]) is not None:
        # 5.11: the BAM's header text, kept beside the sidecars: an archive that keeps the analysis
        # as CRAM gets the original header back from it (cram_decode; CRAM adds M5 and UR to @SQ)
        recs["header"] = X.R.run("%s original header" % sample, X.st("view", "-H", "--no-PG", bam), [bam + ".header"],
                                 stdout=bam + ".header")
    if X.reach_on():
        recs["reach"] = X.reach_step("%s original reach" % sample, bam, old_fa)
    if X.C.get("reads_check", True):
        # 5.11: the record of the reads mapped: their reads digest (names, bases, qualities) and
        # each file's own digest, which every update of this analysis checks (classify --expect-reads)
        recs["reads"] = X.R.run("%s original reads digest" % sample,
                                X.eng("reads-digest", "--r1", r1, "--r2", r2, "--report", P + ".reads.json", "--threads", X.engine_threads),
                                [P + ".reads.json"])
    recs.update(X.calls("%s original" % sample, old_fa, bam, X.tiles_path(old_fa), P + ".old.parts", vcf))
    # 4.2: batched calls checked against tiles called alone, on this sample's own reads
    tc = X.tile_control("%s original" % sample, old_fa, bam, X.tiles_path(old_fa), vcf, W)
    if tc:
        recs["tile_control"] = tc
    return recs


def foot_format(path: str) -> str:
    """GL1FOOT2 (gsq-ht5 through engine 5.1), GL1FOOT1 (gsq-ht4), or "" when there is none."""
    try:
        with open(path, "rb") as f:
            return f.read(8).decode("ascii", "replace")
    except OSError:
        return ""


def ht5_reports(X: Ctx, sample: str, old: dict) -> Dict[str, dict]:
    """gsq-ht5's report for an original analysis made with gsq-ht4 (5.1): the reads mapped again on
    the old reference by the ht5 build, its reports kept and its SAM records dropped
    (`original-tee --reports-only`). The ht5 build's records, tags removed, are stock minimap2's, as
    the ht4 build's are, so the BAM stays; `gl1seq foot-compare` checks that the new footprints carry
    the original's report for every pair (bits, the re-chaining test's chain, the kept chains), and the
    name fingerprints and tie bits must be the same bytes. Then the ht4 footprints are kept as
    SAMPLE.ht4.foot and the ht5 ones become SAMPLE.foot. Nothing to do when SAMPLE.foot is already
    GL1FOOT2."""
    P = os.path.join(os.path.dirname(old["bam"]), sample)
    recs: Dict[str, dict] = {}
    if foot_format(old["foot"]) == "GL1FOOT2":
        return {"skipped": "%s already holds gsq-ht5 footprints" % old["foot"]}
    if not X.mm2_ht5:
        raise StepError("tools.minimap2_ht5 is not set: build it (bench/v4/setup.sh) and point the configuration at it (bench/v4/repoint.py)")
    step = "%s original ht5 reports" % sample
    Q = P + ".ht5"
    recs["map"] = X.R.pipeline(step, [
        Proc("minimap2", X.mm2_cmd(X.mm2_ht5, X.mmi(old["fa"]), old["r1"], old["r2"], sample), stdout="next"),
        Proc("tee", X.eng("original-tee", "--prefix", Q, "--reports-only"), stdin="prev")],
        [Q + ".foot", Q + ".names", Q + ".ties", Q + ".tee.json"])
    rep = Q + ".compare.json"
    recs["compare"] = X.R.run(step + " compare", X.eng("foot-compare", "--old", old["foot"], "--new", Q + ".foot", "--report", rep), [rep])
    import filecmp
    for k in ("names", "ties"):
        if not filecmp.cmp(P + "." + k, Q + "." + k, shallow=False):
            raise StepError("the ht5 mapping's %s differ from the original analysis' (%s, %s): not the same mapping" % (k, P + "." + k, Q + "." + k))
    with open(rep) as f:
        cmp_ = json.load(f)
    if cmp_.get("differing_pairs") != 0 or cmp_.get("new_format") != "GL1FOOT2":
        raise StepError("the ht5 footprints do not carry the original's report: %s" % rep)
    os.replace(old["foot"], P + ".ht4.foot")
    os.replace(Q + ".foot", old["foot"])
    for k in ("names", "ties"):
        os.remove(Q + "." + k)
    recs["result"] = {"compare": cmp_, "foot": old["foot"], "ht4_foot": P + ".ht4.foot", "version": X.ht5_version()}
    return recs


def original_control(X: Ctx, sample: str, r1: str, r2: str, old_fa: str, W: str) -> Dict[str, dict]:
    """The original analysis as it is run without gl1-seq: stock minimap2 | samtools sort, the same
    command and resources. Its time is the baseline for what gl1-seq adds to the original analysis
    (the tie-reporting build, the tee, the sidecar), and its BAM must equal the tee'd original's
    record for record (compare-bam): the tie-reporting build changes nothing but its tags, checked on
    the sample's own reads. The control BAM is removed once compared.

    Then the tiling control: the original BAM called once more at coarse tiles (`control_tiles_mean`,
    4.0's 250 kb), timed. Every arm calls at the campaign's tiles (25 kb), which costs an arm that
    calls every tile (the full arm) more process starts; the report states that cost and gl1-seq's
    speedups against a full arm calling at the coarse tiles."""
    P = os.path.join(W, sample)
    bam = P + ".control.bam"
    rep = P + ".control.compare.json"
    recs = {}
    step = "%s original control" % sample
    if X.R.done(step + " compare-bam", [rep]) is None:
        recs["map"] = X.R.pipeline(step + " map+sort", [
            Proc("minimap2", X.mm2_cmd(X.mm2, X.mmi(old_fa), r1, r2, sample), stdout="next"),
            Proc("sort", X.sort_cmd(bam, X.tmp("%s.control" % sample)), stdin="prev")], [bam, bam + ".bai"])
        X.R.run(step + " compare-bam", X.eng("compare-bam", "--a", bam, "--b", P + ".old.bam", "--report", rep,
                                             "--threads", X.engine_threads), [rep], ok=(0, 3))
        try:
            with open(rep) as f:
                same = bool(json.load(f).get("identical_in_order"))
        except (OSError, ValueError):
            same = False
        if not same:
            # 5.9: two runs of the same reads that differ: the reads behind it (the control BAM stays)
            lst, drep, tmp = P + ".control.diff_reads.tsv", P + ".control.diff_reads.json", P + ".control.diff_reads.tmp"
            try:
                X.R.run(step + " diff-reads", X.eng("diff-reads", "--a", bam, "--b", P + ".old.bam", "--tmp", tmp, "--report", drep,
                                                    "--list", lst, "--threads", X.engine_threads), [drep], force=True)
            except StepError:
                pass
            shutil.rmtree(tmp, ignore_errors=True)
        elif not X.C.get("keep_bams"):
            for p in (bam, bam + ".bai"):
                if os.path.exists(p):
                    X.R.consumed(step + " map+sort", p)
    else:
        recs["map"] = X.R.done(step + " map+sort") or {}
    try:
        with open(rep) as f:
            recs["compare"] = json.load(f)
    except (OSError, ValueError):
        recs["compare"] = {}
    try:
        with open(P + ".control.diff_reads.json") as f:
            recs["diff_reads"] = json.load(f)
    except (OSError, ValueError):
        pass
    coarse = int(X.C.get("control_tiles_mean", 250000) or 0)
    if coarse and coarse != X.tiles_mean():
        ct = tiles_path_of(X.C, old_fa, coarse)
        X.R.run("ref old tiles t%d" % coarse, X.eng("tiles", "--fasta", old_fa, "--out", ct, "--mean", coarse), [ct])
        cvcf = P + ".control.t%d.vcf" % coarse
        cs = "%s t%d" % (step, coarse)
        c = X.calls(cs, old_fa, P + ".old.bam", ct, P + ".control.parts", cvcf)
        recs["tiles"] = {"mean": coarse, "tiles": len(X.tile_list(ct)), "calls": c.get("calls") or {},
                         "assemble": c.get("assemble") or {}}
        # how the records differ between the two tilings (records near a tile start can carry
        # bcftools' leftover bias scores, bench/bcftools_gsq): every field, call by call
        crep = P + ".control.t%d.compare.json" % coarse
        if os.path.exists(cvcf) and os.path.exists(P + ".old.vcf"):
            X.R.run(cs + " compare-vcf", X.eng("compare-vcf", "--a", P + ".old.vcf", "--b", cvcf, "--report", crep), [crep], ok=(0, 3))
        try:
            with open(crep) as f:
                recs["tiles"]["compare"] = json.load(f)
        except (OSError, ValueError):
            pass
        if os.path.exists(cvcf) and not X.C.get("keep_bams"):
            X.R.consumed(cs + " assemble", cvcf)
    return recs


_ENGINE_ID: Dict[str, dict] = {}


def engine_id(X: Ctx) -> dict:
    """The engine build that produced a result: its version and the SHA-256 of the binary (a
    campaign resumed after an engine fix mixes builds, and the report says so)."""
    exe = X.engine
    if exe not in _ENGINE_ID:
        import hashlib
        import subprocess
        h = hashlib.sha256()
        try:
            with open(exe, "rb") as f:
                for b in iter(lambda: f.read(1 << 20), b""):
                    h.update(b)
            v = subprocess.run([exe, "version"], capture_output=True, text=True, timeout=60).stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            v = "?"
        _ENGINE_ID[exe] = {"version": v, "sha256": h.hexdigest()}
    return _ENGINE_ID[exe]


# ---------------------------------------------------------------------------- arms
def arm_full(X: Ctx, sample: str, r1: str, r2: str, U: dict, W: str, label: str = "") -> Dict[str, dict]:
    """Full recomputation: minimap2 | samtools sort; every tile called."""
    new_fa = U["new_reference"]
    bam, vcf = os.path.join(W, "full.bam"), os.path.join(W, "full.vcf")
    step = "%s %s%s full" % (sample, U["name"], label)
    recs = {"map": X.R.pipeline(step + " map+sort", [
        Proc("minimap2", X.mm2_cmd(X.mm2, X.mmi(new_fa), r1, r2, sample), stdout="next"),
        Proc("sort", X.sort_cmd(bam, X.tmp("%s.%s%s.full" % (sample, U["name"], label))), stdin="prev")], [bam, bam + ".bai"])}
    recs.update(X.calls(step, new_fa, bam, X.tiles_path(new_fa), os.path.join(W, "full.parts"), vcf))
    return recs


class StreamCalls:
    """5.7 (`stream_calls`): the call plan and the calls of an arm's finished sequences while its
    merge still writes the later ones, as side work of the classify+map+merge step.

    merge --ready DIR writes each sequence's regions when its output passes the sequence, and
    announces in DIR/ready.json the sequences whose records are all in the file, with a link to the
    BAM and the index of those sequences (engine bamout.rs `Ready`). For newly announced sequences,
    `call-plan --seqs` decides their tiles from their regions (a tile's decision reads only its
    sequence and the regions on it, so the parts in sequence order are the plan made at once), and
    their called tiles go to bcftools-gsq in batches (tiles of one parity, as `call_batches`), each
    run reading the announced BAM with its index: the same records in the same order as the final
    BAM gives, so the same calls. At the end the parts are the arm's call plan and the batches its
    batch list, for vcf-assemble as before."""

    def __init__(self, X: "Ctx", step: str, ready: str, plan: str, old_tiles: str, new_tiles: str, ref: str,
                 parts: str, callplan: str, regions: Optional[str] = None, audits: bool = True,
                 reach: Sequence[str] = ()):
        """`regions`: a BED file of fixed call regions (the region re-mapping competitor's) instead of
        the regions the merge writes per sequence; `audits`: the call audit's tiles (none for a
        competitor)."""
        self.X, self.step, self.ready, self.plan, self.old_tiles, self.new_tiles = X, step, ready, plan, old_tiles, new_tiles
        self.ref, self.parts, self.callplan = ref, parts, callplan
        self.fixed: Optional[Dict[str, List[str]]] = None
        if regions is not None:
            self.fixed = {}
            with open(regions) as f:
                for line in f:
                    if line.strip():
                        self.fixed.setdefault(line.split("\t", 1)[0], []).append(line if line.endswith("\n") else line + "\n")
        self.audits = audits
        self.reach = list(reach)             # call-plan's --old-reach (5.11)
        self.tiles = X.tile_list(new_tiles)
        self.order: List[str] = []           # sequences in the tiles' (and the plan's) order
        self.first: Dict[str, int] = {}
        for i, (n, _, _) in enumerate(self.tiles):
            if n not in self.first:
                self.first[n] = i
                self.order.append(n)
        with open(plan) as f:
            names = [q["name"] for q in json.load(f)["sequences"]]
        if names != self.order:
            raise StepError("stream_calls: the tiles of %s do not list the plan's sequences in its order" % new_tiles)
        self.lock = threading.Lock()
        self.records: List[dict] = []
        self.errors: List[str] = []
        self.futures: list = []
        self.part_files: List[str] = []
        self.part_reports: List[dict] = []
        self.batches: List[Tuple[str, List[int]]] = []
        self.halt = threading.Event()
        self.ended = threading.Event()        # the step's processes have exited
        self.thread: Optional[threading.Thread] = None
        self.pool: Optional[ThreadPoolExecutor] = None
        self.announced = 0
        self.t_first_call: Optional[float] = None
        # below the merge's own threads (its main loop and writer are serial): the calls take the
        # cores the merge leaves idle (stream_calls_nice, default 10; 0 for none)
        n = int(X.C.get("stream_calls_nice", 10))
        self.nice = ["nice", "-n", str(n)] if n > 0 and shutil.which("nice") else []

    # the side-work interface of Runner.pipeline
    def start(self, env: dict, stall_s: float) -> None:
        self.env, self.stall_s = env, stall_s
        shutil.rmtree(self.parts, ignore_errors=True)
        os.makedirs(self.parts)
        self.pool = ThreadPoolExecutor(max(1, self.X.call_jobs))
        self.t0 = time.time()
        self.thread = threading.Thread(target=self._loop, daemon=True)
        self.thread.start()

    def finish(self, ok: bool) -> List[dict]:
        self.ended.set()
        if not ok:
            self.halt.set()
        if self.thread is not None:
            self.thread.join()
        if self.pool is not None:
            self.pool.shutdown(wait=True)
        if self.errors:
            raise StepError("step %s, its calls: %d failed; first: %s" % (self.step, len(self.errors), self.errors[0][-4000:]))
        if ok:
            self._write_outputs()
        return self.records

    def summary(self, res: List[dict]) -> dict:
        return {"kind": "stream_calls", "announcements": self.announced, "plan_parts": len(self.part_files),
                "batches": len(self.batches), "called_tiles": sum(len(t) for _, t in self.batches),
                "cpu_s": sum(r["utime"] + r["stime"] for r in res), "processes": len(res),
                "first_call_after_s": (self.t_first_call - self.t0) if self.t_first_call else None}

    # ------------------------------------------------------------------
    def _job(self, job: List[Proc], label: str) -> None:
        res, errs = run_job(job, self.env, self.stall_s)
        with self.lock:
            self.records.extend(res)
            bad = [(r, e) for r, e, p in zip(res, errs, job) if r["exit"] not in p.ok or r.get("stalled")]
            if bad:
                self.errors.append("%s: %s" % (label, "; ".join("%s exit %d: %s" % (r["name"], r["exit"], e.decode(errors="replace")[-1500:])
                                                               for r, e in bad)))

    def _read_ready(self) -> Optional[dict]:
        try:
            with open(os.path.join(self.ready, "ready.json")) as f:
                return json.load(f)
        except (OSError, ValueError):
            return None

    def _loop(self) -> None:
        try:
            done = -1                         # the last sequence planned
            pending: List[int] = []           # called tiles not yet in a batch
            # 5.10: about stream_calls_per_job batches per job slot and announcement (default 1;
            # 5.7-5.9 made call_batch_per_job's 6, which on a whole genome was 2,597 batches of about
            # 21 tiles for FixItFelix's 54,717)
            per = max(1, self.X.call_jobs * int(self.X.C.get("stream_calls_per_job", 1)))
            flush_at = max(1, self.X.call_jobs * 4)
            poll = float(self.X.C.get("stream_calls_poll_s", 0.2))
            last = len(self.order) - 1
            while not self.halt.is_set():
                ended = self.ended.is_set()   # read before the file: an ended merge has written its last word
                st = self._read_ready()
                through = int(st.get("through", -1)) if st else -1
                is_final = bool(st and st.get("final"))
                # the final announcement may repeat the last sequence: every sequence closes when the
                # unmapped records begin, and the end of the file comes after them
                if through <= done and not is_final:
                    if ended:
                        raise StepError("the merge ended with sequences %d.. not announced (%s)" % (done + 1, self.ready))
                    time.sleep(poll)
                    continue
                if through > done:
                    self.announced += 1
                    t1 = min(through, last)
                    pending += self._plan(done + 1, t1)
                    done = t1
                if is_final and done != last:
                    raise StepError("the merge's final announcement names sequences through %d of %d" % (through, last + 1))
                if pending and (len(pending) >= flush_at or is_final):
                    self._submit(pending, os.path.join(self.ready, st["bam"]), per)
                    pending = []
                if is_final or self.errors:
                    return
        except Exception as e:                # the step fails with the reason
            with self.lock:
                self.errors.append("stream_calls: %s: %s" % (type(e).__name__, e))

    def _plan(self, a: int, b: int) -> List[int]:
        """call-plan for sequences a..b (their regions are written); their called tiles."""
        k = len(self.part_files)
        names = self.order[a:b + 1]
        reg = os.path.join(self.parts, "regions.%d.bed" % k)
        with open(reg, "w") as w:
            for t in range(a, b + 1):
                if self.fixed is not None:
                    w.write("".join(self.fixed.get(self.order[t], [])))
                    continue
                with open(os.path.join(self.ready, "regions.%d.bed" % t)) as f:
                    w.write(f.read())
        part = os.path.join(self.parts, "callplan.%d.tsv" % k)
        argv = self.nice + self.X.eng("call-plan", "--plan", self.plan, "--old-tiles", self.old_tiles, "--new-tiles", self.new_tiles,
                          "--regions", reg, "--seqs", ",".join(names), "--out", part, "--report", part + ".json",
                          *self.reach, *(self.X.call_audit_args() if self.audits else []))
        self._job([Proc("call-plan", argv)], "call-plan of %s..%s" % (names[0], names[-1]))
        if self.errors:
            return []
        with open(part + ".json") as f:
            self.part_reports.append(json.load(f))
        self.part_files.append(part)
        lo = self.first[self.order[a]]
        hi = self.first[self.order[b + 1]] if b + 1 < len(self.order) else len(self.tiles)
        called: List[int] = []
        with open(part) as f:
            lines = f.read().splitlines()
        if len(lines) != hi - lo:
            raise StepError("call-plan of %s..%s: %d lines for %d tiles" % (names[0], names[-1], len(lines), hi - lo))
        for i, line in zip(range(lo, hi), lines):
            n, s0, e0, what = line.split("\t")[:4]
            if (n, int(s0), int(e0)) != self.tiles[i]:
                raise StepError("call-plan of %s..%s: line %d is %s, the tile %s" % (names[0], names[-1], i - lo + 1, line, self.tiles[i]))
            if what in ("call", "audit"):
                called.append(i)
        return called

    def _submit(self, tiles: List[int], bam: str, per: int) -> None:
        """Batches of `tiles` (one parity each, consecutive, as call_batches), on the pool: about
        `per` of them, each of at least stream_calls_batch_min tiles (default 32, 5.7-5.9 16) when
        there are that many. The announcements come a sequence or a few contigs at a time, so the
        batches of one announcement are what the job slots get while the merge goes on (the next
        announcement brings more), and every batch costs a bcftools start (the reference and the BAM's
        index read again) and a pass over its first tile's preceding blocks."""
        size = self.batch_size(len(tiles), per)
        for parity in (0, 1):
            cl = [i for i in tiles if i % 2 == parity]
            for k in range(0, len(cl), size):
                tl = cl[k:k + size]
                b = len(self.batches)
                reg = os.path.join(self.parts, "b%06d.regions" % b)
                with open(reg, "w") as f:
                    for i in tl:
                        n, s0, e0 = self.tiles[i]
                        f.write("%s\t%d\t%d\n" % (n, s0 + 1, e0))
                vcf = os.path.join(self.parts, "b%06d.vcf" % b)
                mp = self.nice + self.X.btg("mpileup", "-f", self.ref, "-a", "AD,DP", "-R", reg, "-Ou", bam)
                ca = self.nice + self.X.btg("call", "-mv", "-Ov", "-o", vcf)
                self.batches.append((vcf, tl))
                if self.t_first_call is None:
                    self.t_first_call = time.time()
                self.futures.append(self.pool.submit(self._job, [Proc("mpileup", mp, stdout="next"), Proc("call", ca, stdin="prev")],
                                                     "batch %d" % b))

    def batch_size(self, n: int, per: int) -> int:
        """The tiles in each of the batches `_submit` makes of `n` called tiles (both parities)."""
        mn = max(1, int(self.X.C.get("stream_calls_batch_min", 32)))
        return max(1, min(int(self.X.C.get("call_batch_max", 4000)), max(mn, math.ceil(n / per))))

    def _write_outputs(self) -> None:
        for fu in self.futures:
            fu.result()
        if self.errors:
            raise StepError("step %s, its calls: %s" % (self.step, self.errors[0][-4000:]))
        tmp = self.callplan + ".tmp"
        with open(tmp, "w") as w:
            for p in self.part_files:
                with open(p) as f:
                    w.write(f.read())
        os.replace(tmp, self.callplan)
        keys_sum = ("tiles", "reused_tiles", "called_tiles", "reused_bases", "called_bases", "called_for_regions",
                    "called_without_old_image", "audited_tiles")
        rep = dict(self.part_reports[0]) if self.part_reports else {}
        for k in keys_sum:
            rep[k] = sum(int(r.get(k, 0)) for r in self.part_reports)
        rep["fraction_reused_bases"] = rep.get("reused_bases", 0) / max(1, rep.get("reused_bases", 0) + rep.get("called_bases", 0))
        rep["seconds"] = sum(float(r.get("seconds", 0)) for r in self.part_reports)
        rep["parts"] = len(self.part_reports)
        rep["streamed"] = True
        with open(self.callplan + ".json", "w") as f:
            json.dump(rep, f, indent=1)
        with open(os.path.join(self.parts, "batches.tsv"), "w") as f:
            for vcf, tl in self.batches:
                f.write("%s\t%s\n" % (os.path.basename(vcf), ",".join(map(str, tl))))


def reads_args(old: dict, reads: Optional[dict]) -> List[str]:
    """classify's pairs: the FASTQ files, or (5.11, `reads`) the alignment and its ordinal sidecar,
    with the bucket folder of the first pass and what the pairs given back are checked by: the
    record of the reads the alignment was made from (`record`, gl1seq reads-digest's report: the
    reads digest, and how the names ended in the FASTQ files, which the alignment does not hold and
    the aligner's choice among equal hits depends on), or the digest alone (`digest`, with `suffix`
    as in "/1,/2" where the names had endings)."""
    rj = old.get("reads_json")
    expect = ["--expect-reads", rj] if rj and os.path.exists(rj) else []
    if not reads:
        return ["--r1", old["r1"], "--r2", old["r2"]] + expect
    a = ["--reads-bam", reads["bam"], "--reads-ord", reads["ord"], "--reads-tmp", reads["tmp"]]
    if reads.get("record") and os.path.exists(reads["record"]):
        return a + ["--expect-reads", reads["record"]]
    if reads.get("digest"):
        return a + ["--reads-digest", reads["digest"]] + (["--reads-suffix", reads["suffix"]] if reads.get("suffix") else [])
    return a + expect


def _remap_pipeline(X: Ctx, step: str, sample: str, U: dict, W: str, tag: str, classify_args: List[str],
                    old: dict, label: str = "", ready: Optional[str] = None, side=None, more_outputs: Sequence[str] = (),
                    reads: Optional[dict] = None) -> dict:
    """classify -> FIFOs -> minimap2 -> tag -> samtools sort -u (re-mapped records) -> merge, which
    writes the BAM and its index itself (5.0, merge_bam_output, default on: old BGZF blocks whose
    records come out unchanged are copied, DESIGN §4.5), or -> samtools view -b as before 5.0.

    classify writes the pairs to re-map to two FIFOs that minimap2 reads, and their ordinals with
    name fingerprints, ahead of the reads, to a third that tag reads; merge waits for classify.json
    (written before classify closes its streams), so its old-side work overlaps the end of the
    re-mapping and the sort. One step: an interrupted run starts again from nothing."""
    new_fa = U["new_reference"]
    cdir = os.path.join(W, tag + ".classify")
    bam = os.path.join(W, tag + ".bam")
    outputs = [bam, bam + ".bai", bam + ".gord", os.path.join(cdir, "classify.json")] + list(more_outputs)
    m = X.R.done(step, outputs)
    if m is not None:
        return m
    shutil.rmtree(cdir, ignore_errors=True)            # merge waits for classify.json: no leftovers
    os.makedirs(cdir)
    fifo = os.path.join(W, tag + ".fifo")
    shutil.rmtree(fifo, ignore_errors=True)
    os.makedirs(fifo)
    f1, f2, f3 = (os.path.join(fifo, x) for x in ("r1.fq", "r2.fq", "ord"))
    for f in (f1, f2, f3):
        os.mkfifo(f)
    plan = os.path.join(X.C["work"], "updates", U["name"], "plan.json")
    # 4.2 diagnostics (reason_stats, default on): the classifier's reason per pair, and merge's tally
    # of the re-mapped pairs that changed, per reason (where a sharper rule would save work)
    rs = ["--reasons", os.path.join(cdir, "reasons.bin")] if X.C.get("reason_stats", True) else []
    bam_out = bool(X.C.get("merge_bam_output", True))
    out_args = (["--out", bam, "--out-format", "bam", "--index", bam + ".bai"] if bam_out
                else ["--out", "-", "--out-format", X.C.get("merge_out_format", "raw")])
    merge = X.eng("merge", "--plan", plan, "--old-bam", old["bam"], "--old-ord", old["bam"] + ".gord", "--names", old["names"],
                  "--remap-bam", "-", "--classify", cdir, "--wait-classify", *out_args, "--out-ord", bam + ".gord",
                  "--regions", os.path.join(W, tag + ".regions.bed"), "--report", os.path.join(W, tag + ".merge.json"),
                  "--threads", X.merge_threads, "--pg", "gl1seq merge (%s)" % tag, *rs,
                  *(["--ready", ready] if ready else []))
    procs = [
        Proc("classify", X.eng("classify", *classify_args, *reads_args(old, reads), "--out", cdir,
                               "--fifo1", f1, "--fifo2", f2, "--ord-fifo", f3, "--names", old["names"],
                               "--threads", X.engine_threads, *rs)),
        Proc("minimap2", X.mm2_cmd(X.mm2, X.mmi(new_fa), f1, f2, sample), stdout="next"),
        Proc("tag", X.eng("tag", "--ord-stream", f3, "--report", os.path.join(cdir, "tag.json")), stdin="prev", stdout="next"),
        Proc("sort", X.sort_cmd("-", X.tmp("%s.%s%s.%s" % (sample, U["name"], label, tag)), uncompressed=True), stdin="prev", stdout="next"),
        Proc("merge", merge, stdin="prev", stdout=None if bam_out else "next")]
    if not bam_out:
        procs.append(Proc("view", X.st("view", "-@", X.view_threads, "-b", "--no-PG", "-o", bam + "##idx##" + bam + ".bai",
                                       "--write-index", "-"), stdin="prev"))
    if ready:
        shutil.rmtree(ready, ignore_errors=True)

    def records_check() -> dict:
        """5.11.11: every record tag passed to the sort reached merge, as a re-mapped or an audited
        record (tag.json `records` = merge's remapped_records + audit_records). The two counts agreed
        in 652 of campaign v60's 654 runs; the other two (E12) had lost 128 and 64 records in a
        sort that merged an interrupted attempt's temporary files."""
        with open(os.path.join(cdir, "tag.json")) as f:
            sent = int(json.load(f)["records"])
        with open(os.path.join(W, tag + ".merge.json")) as f:
            m = json.load(f)
        remapped, audited = int(m.get("remapped_records", 0)), int(m.get("audit_records", 0))
        if sent != remapped + audited:
            diff = remapped + audited - sent
            raise StepError("step %s: tag passed %d records to the sort and merge took %d (%d re-mapped, %d audited): "
                            "%d records %s between them; the step is not done"
                            % (step, sent, remapped + audited, remapped, audited, abs(diff), "lost" if diff < 0 else "added"))
        return {"tag_records": sent, "merge_records": remapped + audited}

    rec = X.R.pipeline(step, procs, outputs, force=True, side=side, check=records_check)
    shutil.rmtree(fifo, ignore_errors=True)
    if ready:
        shutil.rmtree(ready, ignore_errors=True)       # the announced links and indexes
    return rec


def arm_gl1seq(X: Ctx, sample: str, U: dict, W: str, old: dict, rule: Optional[str], label: str = "",
               zone: Optional[str] = None, variant: str = "", reads: Optional[dict] = None) -> Dict[str, dict]:
    """gl1-seq: classify (align/minimap2-sr/4, or /3 without footprints) and stream to minimap2,
    merge, call-plan, the called tiles, assembly with reused tiles (call/bcftools-mpileup/4).
    `reads` (5.11): classify reads the pairs from the alignment (reads_args), not the FASTQ."""
    new_fa = U["new_reference"]
    tag = "gl1seq" + ("." + rule if rule else "") + ("." + variant if variant else "")
    upd = os.path.join(X.C["work"], "updates", U["name"])
    args = ["--plan", os.path.join(upd, "plan.json"), "--prep", os.path.join(upd, "prep")] + X.zone_args(old, zone)
    if rule:
        args += ["--rule", rule]
        if rule == "tie-free":
            args += ["--ties", old["ties"]]
    av = X.C.get("audit_vanish_fraction") if X.zone_rule(old, zone) in ("vanish", "local", "local5", "local6", "local7", "local8") else None
    if X.C.get("audit_fraction") or av:
        args += ["--audit-fraction", X.C.get("audit_fraction") or 0, "--audit-key", X.C.get("audit_key", "00" * 16)]
        if av:
            # pairs the vanish rule reuses are audited at their own rate (align/minimap2-sr/4 is new)
            args += ["--audit-vanish-fraction", av]
    step = "%s %s%s %s" % (sample, U["name"], label, tag)
    bam = os.path.join(W, tag + ".bam")
    cp = os.path.join(W, tag + ".callplan.tsv")
    if X.C.get("stream_calls") and X.call_batch and X.C.get("merge_bam_output", True):
        # 5.7: the calls of finished sequences run while the merge writes the later ones
        out_vcf = os.path.join(W, tag + ".vcf")
        parts = os.path.join(W, tag + ".parts")
        sc = StreamCalls(X, step + " classify+map+merge+calls", os.path.join(W, tag + ".ready"), os.path.join(upd, "plan.json"),
                         old["tiles"], X.tiles_path(new_fa), new_fa, parts, cp, reach=X.reach_args(old))
        done = X.R.done(step + " assemble", [out_vcf])
        recs = {"remap": _remap_pipeline(X, step + " classify+map+merge+calls", sample, U, W, tag, args, old, label,
                                         ready=os.path.join(W, tag + ".ready"), side=None if done else sc,
                                         more_outputs=[cp, os.path.join(parts, "batches.tsv")] if not done else [],
                                         reads=reads)}
        if done is not None:
            recs["assemble"] = done
        else:
            a = ["vcf-assemble", "--batches", os.path.join(parts, "batches.tsv"), "--out", out_vcf, "--report", out_vcf + ".assemble.json",
                 "--callplan", cp, "--old-vcf", old["vcf"], "--old-tiles", old["tiles"]]
            recs["assemble"] = X.R.run(step + " assemble", X.eng(*a), [out_vcf])
            if not X.C.get("keep_parts"):
                shutil.rmtree(parts, ignore_errors=True)
        if X.reach_on() and os.path.exists(bam) and os.path.exists(bam + ".bai"):
            # the updated analysis' own reach file, for the update after this one
            recs["reach"] = X.reach_step(step + " reach", bam, new_fa, old, cp)
        return recs
    recs = {"remap": _remap_pipeline(X, step + " classify+map+merge", sample, U, W, tag, args, old, label, reads=reads)}
    recs["callplan"] = X.R.run(step + " call-plan", X.eng("call-plan", "--plan", os.path.join(upd, "plan.json"),
                                                         "--old-tiles", old["tiles"], "--new-tiles", X.tiles_path(new_fa),
                                                         "--regions", os.path.join(W, tag + ".regions.bed"), "--out", cp,
                                                         "--report", cp + ".json", *X.reach_args(old), *X.call_audit_args()), [cp])
    recs.update(X.calls(step, new_fa, bam, X.tiles_path(new_fa), os.path.join(W, tag + ".parts"), os.path.join(W, tag + ".vcf"),
                        callplan=cp, old_vcf=old["vcf"], old_tiles=old["tiles"]))
    if X.reach_on() and os.path.exists(bam) and os.path.exists(bam + ".bai"):
        recs["reach"] = X.reach_step(step + " reach", bam, new_fa, old, cp)
    return recs


# ---------------------------------------------------------------------------- CRAM archives (E10)
def cram_encode(X: Ctx, step: str, bam: str, fa: str, out: str, version: Optional[str] = "3.0") -> dict:
    """A BAM as CRAM (5.11, E10): version 3.0 unless `version` names another (named in the command,
    because samtools' own default differs between its releases: 3.0 in samtools 1.21, 3.1 in the
    1.24 the stand-in ran with; None leaves it to samtools), with NM and MD stored as they are
    (store_nm, store_md): htslib otherwise leaves out the tags it can recompute and writes them
    back at the end of the record on decoding, which changes the record's bytes. No @PG line, so
    that a decoded copy has the original's header."""
    fmt = "cram" + (",version=" + version if version else "")
    return X.R.run(step, X.st("view", "-@", X.view_threads, "-T", fa, "--no-PG", "--output-fmt", fmt,
                              "--output-fmt-option", "store_nm=1", "--output-fmt-option", "store_md=1", "-o", out, bam), [out])


def cram_decode(X: Ctx, step: str, cram: str, fa: str, out_bam: str, header: Optional[str] = None,
                expect: Optional[str] = None) -> dict:
    """A CRAM decoded back to the BAM it was made from: samtools decodes it (uncompressed, no @PG
    line, no MD or NM made up on the way), and `gl1seq bam-restore` puts back the two things CRAM
    does not keep as a BAM has them: the RG tag's place among a record's tags (htslib writes it last
    when it decodes; minimap2 writes it first) and the header's @SQ lines (samtools adds M5 and UR
    when it writes a CRAM). `header` is the original BAM's header text (arms.original keeps it as
    BAM.header); without it M5 and UR are dropped. `expect` is the original BAM's ordered digest
    (gl1seq digest --bam: its @SQ and @RG lines and every record's bytes in order): bam-restore
    computes the digest of what it writes, and a result with another digest is removed and fails
    the step, so that a decode is known to be the original analysis' records with no BAM left to
    compare with. The engine compresses the result in BGZF blocks that a merge copies. Found on the
    stand-in campaign with real samtools, before any release: without the restore step every reused
    record would differ from full recomputation's in the place of one tag, and `samtools view -l`
    (which the first version passed as a level) selects a library and writes nothing."""
    hdr = ["--header", header] if header and os.path.exists(header) else []
    exp = ["--expect-digest", expect] if expect else []
    return X.R.pipeline(step, [
        Proc("view", X.st("view", "-@", X.view_threads, "-T", fa, "--no-PG", "-u", "--input-fmt-option", "decode_md=0", cram), stdout="next"),
        Proc("restore", X.eng("bam-restore", "--in", "-", "--out", out_bam, "--threads", X.merge_threads,
                              "--report", out_bam + ".restore.json", *hdr, *exp), stdin="prev")], [out_bam])


def cram_check(X: Ctx, step: str, cram: str, fa: str, report: str, header: Optional[str] = None, expect: Optional[str] = None) -> dict:
    """A CRAM checked against the original BAM without making a BAM of it: decoded and restored as
    cram_decode does, the ordered digest of the restored records computed and, with `expect`,
    compared (`gl1seq bam-restore --check-only`; a difference fails the step with exit 3). The
    report, written either way, holds the digest found."""
    hdr = ["--header", header] if header and os.path.exists(header) else []
    exp = ["--expect-digest", expect] if expect else []
    return X.R.pipeline(step, [
        Proc("view", X.st("view", "-@", X.view_threads, "-T", fa, "--no-PG", "-u", "--input-fmt-option", "decode_md=0", cram), stdout="next"),
        Proc("restore", X.eng("bam-restore", "--in", "-", "--check-only", "--threads", X.merge_threads, "--report", report, *hdr, *exp),
             stdin="prev")], [report])


def cram_decode_time(X: Ctx, step: str, cram: str, fa: str) -> dict:
    """Decoding alone: every record of the CRAM decoded and written as uncompressed BAM to /dev/null."""
    return X.R.run(step, X.st("view", "-@", X.view_threads, "-T", fa, "-u", "-o", "/dev/null", cram))


def names_had_endings(record: Optional[str]) -> bool:
    """Whether the reads record (gl1seq reads-digest's report) says that the names of the first
    file ended in /1 and those of the second in /2."""
    try:
        with open(record or "") as f:
            ns = json.load(f).get("name_suffix") or {}
    except (OSError, ValueError):
        return False
    return ns.get("r1") == "/1" and ns.get("r2") == "/2"


def fastq_rebuild(X: Ctx, step: str, cram: str, fa: str, r1: str, r2: str, tmp: str, record: Optional[str] = None) -> dict:
    """The FASTQ of a CRAM-only archive, rebuilt as archives rebuild it (and as the data stage made
    the campaign's FASTQ from 1000 Genomes' CRAM): samtools collate | samtools fastq, the pairs in
    collate's order (not the aligner's: tied records of a mapping of them may sit in another order).
    The names as they are in the alignment (-n), or, where the reads record says that the FASTQ
    files' names ended in /1 and /2, with those endings (-N): minimap2 draws its choice among equal
    hits from the first read's name as it stands, so a rebuild that drops the endings is mapped
    to other places wherever two are equally good."""
    names = "-N" if names_had_endings(record) else "-n"
    return X.R.pipeline(step, [
        Proc("collate", X.st("collate", "-@", X.threads, "-O", "-u", "--reference", fa, cram, tmp), stdout="next"),
        Proc("fastq", X.st("fastq", "-@", X.threads, names, "-1", r1, "-2", r2, "-0", "/dev/null", "-s", "/dev/null", "-"), stdin="prev")],
        [r1, r2])


def arm_gl1seq_cram(X: Ctx, sample: str, U: dict, W: str, old: dict, cram: str, digest: Optional[str],
                    rule: Optional[str] = None, label: str = ".cram", record: Optional[str] = None,
                    expect: Optional[str] = None) -> Dict[str, dict]:
    """gl1-seq on a CRAM-only archive (5.11, E10): the CRAM decoded and restored to the original BAM
    (cram_decode; written by the engine in BGZF blocks that the merge copies), classify reading the pairs from that BAM in
    the aligner's order (alnreads.rs; `record`, the record of the reads the original analysis was
    made from, gives the reads digest that is checked and the endings of the names; `digest`
    alone where there is no record), the gl1-seq arm as in E1, and its BAM written as CRAM. Timed
    together: decode, arm, encode. The decoded BAM holds the original's records in the original's
    order, so the original's ordinal sidecar applies to it: `expect`, the original BAM's ordered
    digest, is checked by the decode itself on every run (E10 also compares the round trip record
    for record, once)."""
    old_fa = U.get("old_reference") or X.C["old_reference"]
    tag = "gl1seq" + ("." + rule if rule else "")
    step = "%s %s%s %s" % (sample, U["name"], label, tag)
    dec = os.path.join(W, "old.dec.bam")
    if not os.path.exists(dec) and X.R.done(step + " decode") is not None and X.R.done(step + " assemble") is None:
        X.R.forget_prefix(step + " decode")   # resumed after the arm failed: its input again
    recs = {"decode": cram_decode(X, step + " decode", cram, old_fa, dec, header=old.get("header") or old["bam"] + ".header",
                                  expect=expect)}
    gord = dec + ".gord"
    if not os.path.lexists(gord):
        os.symlink(os.path.abspath(old["bam"] + ".gord"), gord)
    reads = {"bam": dec, "ord": gord, "tmp": X.tmp("%s.%s%s.%s.reads" % (sample, U["name"], label, tag)), "digest": digest,
             "record": record}
    recs.update(arm_gl1seq(X, sample, U, W, dict(old, bam=dec), rule, label, reads=reads))
    out = os.path.join(W, tag + ".cram")
    recs["encode"] = cram_encode(X, step + " encode", os.path.join(W, tag + ".bam"), U["new_reference"], out)
    X.consume(step + " decode", dec)
    return recs


def arm_full_cram(X: Ctx, sample: str, U: dict, W: str, cram: str, label: str = ".cram", record: Optional[str] = None) -> Dict[str, dict]:
    """Full recomputation on a CRAM-only archive as archives do it (5.11, E10): the FASTQ rebuilt
    (fastq_rebuild; `record`: the reads record, for the names' endings), the full arm on it, its BAM
    written as CRAM. Timed together."""
    old_fa = U.get("old_reference") or X.C["old_reference"]
    step = "%s %s%s full" % (sample, U["name"], label)
    r1, r2 = os.path.join(W, "rebuilt_1.fq.gz"), os.path.join(W, "rebuilt_2.fq.gz")
    if not os.path.exists(r1) and X.R.done(step + " rebuild") is not None and X.R.done(step + " map+sort") is None:
        X.R.forget_prefix(step + " rebuild")  # resumed after the mapping failed: its input again
    recs = {"rebuild": fastq_rebuild(X, step + " rebuild", cram, old_fa, r1, r2, X.tmp("%s.%s%s.collate" % (sample, U["name"], label)),
                                     record=record)}
    recs.update(arm_full(X, sample, r1, r2, U, W, label))
    recs["encode"] = cram_encode(X, step + " encode", os.path.join(W, "full.bam"), U["new_reference"], os.path.join(W, "full.cram"))
    for f in (r1, r2):
        X.consume(step + " rebuild", f)
    return recs


def planner_estimate(X: Ctx, sample: str, U: dict, W: str, old: dict, rule: Optional[str], pairs: Optional[int],
                     name: str = "planner") -> dict:
    """The planner's estimate (E9): classify the first `pairs` pairs of a read set (a prefix), or,
    with `pairs` None, every pair of it (5.11: a keyed subsample drawn across the whole input, with
    the reports of its own original analysis); nothing is written but the estimate."""
    upd = os.path.join(X.C["work"], "updates", U["name"])
    cdir = os.path.join(W, name + ("." + rule if rule else ""))
    args = ["classify", "--plan", os.path.join(upd, "plan.json"), "--prep", os.path.join(upd, "prep"), "--r1", old["r1"],
            "--r2", old["r2"], "--out", cdir, "--threads", X.engine_threads] + X.zone_args(old)
    if pairs is not None:
        args += ["--first", pairs]
    else:
        args += ["--no-output"]
    if rule:
        args += ["--rule", rule] + (["--ties", old["ties"]] if rule == "tie-free" else [])
    return X.R.run("%s %s %s%s" % (sample, U["name"], name, " " + rule if rule else ""), X.eng(*args),
                   [os.path.join(cdir, "classify.json")])


def chain_file(X: Ctx, U: dict) -> str:
    """A UCSC chain over the whole reference from the plan's pieces: blocks join across same-length
    replacements (substitutions, masks), gaps for length changes, a new chain where order breaks;
    identity chains for unchanged sequences. Lift-over tools get the most favourable standard map."""
    upd = os.path.join(X.C["work"], "updates", U["name"])
    path = os.path.join(upd, "genome.chain")
    if os.path.exists(path):
        return path
    with open(os.path.join(upd, "plan.json")) as f:
        plan = json.load(f)
    out, cid = [], 0
    for s in plan["sequences"]:
        n, n2, nm = s["old_len"], s["new_len"], s["name"]
        if not s.get("changed"):
            cid += 1
            out += ["chain %d %s %d + 0 %d %s %d + 0 %d %d" % (n, nm, n, n, nm, n2, n2, cid), str(n), ""]
            continue
        pieces = sorted(s["pieces"])                       # [o0, o1, s] by output
        chains: List[List[List[int]]] = []                  # each: blocks [tStart, qStart, size]
        for o0, o1, st in pieces:
            size = o1 - o0
            if chains:
                last = chains[-1][-1]
                t_end, q_end = last[0] + last[2], last[1] + last[2]
                if st >= t_end and o0 >= q_end:
                    dt, dq = st - t_end, o0 - q_end
                    if dt == dq:                            # a same-length replacement: one aligned block
                        last[2] += dt + size
                    else:
                        chains[-1].append([st, o0, size])
                    continue
            chains.append([[st, o0, size]])
        for ch in chains:
            cid += 1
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
    return path


def arm_leviosam2(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    """LevioSAM2's paired-end workflow (its workflow/leviosam2.py, Illumina preset) with the same
    minimap2 command as every other arm for the deferred pairs. The preset's alignment-score cut
    (100 for bwa-mem, match score 1) is scaled to minimap2's sr scoring (match score 2): 200.
    Intermediate files are removed as soon as the next step has read them."""
    lv = X.C["competitors"]["leviosam2"]
    new_fa = U["new_reference"]
    upd = os.path.join(X.C["work"], "updates", U["name"])
    chain = chain_file(X, U)
    idx = os.path.join(upd, "leviosam2")
    # the chain index is per update, shared by every sample (like gl1-seq's plan and prep): reported
    # with the per-update preparation, not in the sample's time
    X.R.run("update %s leviosam2 index" % U["name"], [lv, "index", "-c", chain, "-p", idx, "-F", new_fa + ".fai"], [idx + ".clft"])
    recs = {}
    P = os.path.join(W, "lv")
    step = "%s %s%s leviosam2" % (sample, U["name"], label)
    tmp = lambda t: X.tmp("%s.%s%s.lv.%s" % (sample, U["name"], label, t))  # noqa: E731
    bam = os.path.join(W, "leviosam2.bam")
    if X.R.done(step + " merge", [bam, bam + ".bai"]) is None:
        lift = [lv, "lift", "-C", idx + ".clft", "-O", "bam", "-a", old["bam"], "-p", P, "-t", X.threads, "-m", "-f", new_fa,
                "-S", "mapq:30", "-S", "aln_score:%d" % int(X.C.get("leviosam2_min_score", 200)), "-S", "hdist:5", "-G", "0"]
        recs["lift"] = X.R.run(step + " lift", lift, [P + "-committed.bam", P + "-deferred.bam"])
        recs["sort_committed"] = X.R.run(step + " sort committed", X.st("sort", "-@", X.threads, "-m", X.solo_sort_mem, "-T", tmp("c"),
                                                                        "-o", P + "-committed-sorted.bam", P + "-committed.bam"),
                                         [P + "-committed-sorted.bam"])
        X.consume(step + " lift", P + "-committed.bam")
        recs["collate"] = X.R.run(step + " collate", [lv, "collate", "-a", P + "-committed-sorted.bam", "-b", P + "-deferred.bam",
                                                      "-p", P + "-paired"],
                                  [P + "-paired-deferred-R1.fq.gz", P + "-paired-deferred-R2.fq.gz", P + "-paired-committed.bam",
                                   P + "-paired-deferred.bam"])
        X.consume(step + " sort committed", P + "-committed-sorted.bam")
        X.consume(step + " lift", P + "-deferred.bam")
        recs["realign"] = X.R.pipeline(step + " realign", [
            Proc("minimap2", X.mm2_cmd(X.mm2, X.mmi(new_fa), P + "-paired-deferred-R1.fq.gz", P + "-paired-deferred-R2.fq.gz",
                                       sample), stdout="next"),
            Proc("view", X.st("view", "-@", X.sort_threads, "-b", "-o", P + "-realigned.bam", "-"), stdin="prev")],
            [P + "-realigned.bam"])
        for f in ("-paired-deferred-R1.fq.gz", "-paired-deferred-R2.fq.gz"):
            X.consume(step + " collate", P + f)
        recs["sortn1"] = X.R.run(step + " sort -n realigned", X.st("sort", "-n", "-@", X.threads, "-m", X.solo_sort_mem, "-T", tmp("n1"),
                                                                 "-o", P + "-realigned-sortn.bam", P + "-realigned.bam"),
                                 [P + "-realigned-sortn.bam"])
        X.consume(step + " realign", P + "-realigned.bam")
        recs["sortn2"] = X.R.run(step + " sort -n deferred", X.st("sort", "-n", "-@", X.threads, "-m", X.solo_sort_mem, "-T", tmp("n2"),
                                                                "-o", P + "-paired-deferred-sortn.bam", P + "-paired-deferred.bam"),
                                 [P + "-paired-deferred-sortn.bam"])
        X.consume(step + " collate", P + "-paired-deferred.bam")
        recs["reconcile"] = X.R.pipeline(step + " reconcile", [
            Proc("reconcile", [lv, "reconcile", "-s", "source:" + P + "-paired-deferred-sortn.bam",
                               "-s", "target:" + P + "-realigned-sortn.bam", "-m", "-o", "-"], stdout="next"),
            Proc("sort", X.st("sort", "-@", X.threads, "-m", X.solo_sort_mem, "-T", tmp("r"), "-o", P + "-reconciled.bam", "-"),
                 stdin="prev")], [P + "-reconciled.bam"])
        for st_, f in (("sort -n realigned", "-realigned-sortn.bam"), ("sort -n deferred", "-paired-deferred-sortn.bam")):
            X.consume(step + " " + st_, P + f)
        recs["merge"] = X.R.run(step + " merge", X.st("merge", "-f", "-@", X.threads, "--write-index", "-o",
                                                      bam + "##idx##" + bam + ".bai", P + "-paired-committed.bam",
                                                      P + "-reconciled.bam"), [bam, bam + ".bai"])
        X.consume(step + " collate", P + "-paired-committed.bam")
        X.consume(step + " reconcile", P + "-reconciled.bam")
    else:
        for k, st_ in (("lift", "lift"), ("sort_committed", "sort committed"), ("collate", "collate"), ("realign", "realign"),
                       ("sortn1", "sort -n realigned"), ("sortn2", "sort -n deferred"), ("reconcile", "reconcile"),
                       ("merge", "merge")):
            recs[k] = X.R.done(step + " " + st_) or {}
    recs.update(X.calls(step, new_fa, bam, X.tiles_path(new_fa), os.path.join(W, "leviosam2.parts"), os.path.join(W, "leviosam2.vcf")))
    return recs


def insert_size(X: Ctx, old: dict, n: int = 2000000) -> dict:
    """Mean and standard deviation of |TLEN| over the first `n` properly paired primary first mates
    of the old BAM (both mates mapped): the library's insert size, which CrossMap needs (-m, -s) to
    set the proper-pair flag of lifted pairs (bcftools mpileup skips improper pairs). Cached beside
    the BAM; measured once per sample, outside every arm's time."""
    path = old["bam"] + ".isize.json"
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        pass
    import math
    import subprocess
    p = subprocess.Popen(X.st("view", "-f", "67", "-F", "2316", old["bam"]), stdout=subprocess.PIPE, text=True,
                         env=X.R.env)
    k, s1, s2 = 0, 0.0, 0.0
    try:
        for line in p.stdout:
            t = abs(int(line.split("\t", 9)[8]))
            if t == 0:
                continue
            k += 1
            s1 += t
            s2 += t * t
            if k >= n:
                break
    finally:
        p.stdout.close()
        if p.poll() is None:
            p.terminate()                                  # by this Popen's own PID
        p.wait()
    if k < 100:
        raise StepError("insert size: only %d properly paired first mates in %s" % (k, old["bam"]))
    mean = s1 / k
    r = {"mean": mean, "sd": math.sqrt(max(0.0, s2 / k - mean * mean)), "pairs": k}
    with open(path + ".tmp", "w") as f:
        json.dump(r, f)
    os.replace(path + ".tmp", path)
    return r


def crossmap_chunks(fai: str, n: int) -> List[Tuple[List[str], int]]:
    """About `n` chunks of the old reference of about equal length: (regions, first position). A
    long sequence is cut into ranges, each chunk taking the records that start in its range
    (samtools view REGION -e 'pos >= START'); short sequences are grouped whole; the unplaced
    unmapped records ('*') are a chunk of their own. Every record is in exactly one chunk."""
    seqs = []
    with open(fai) as f:
        for line in f:
            t = line.split("\t")
            if len(t) >= 2:
                seqs.append((t[0], int(t[1])))
    total = sum(l for _, l in seqs)
    L = max(1, -(-total // max(1, n)))

    def q(name: str) -> str:
        return "{%s}" % name if ":" in name else name

    chunks: List[Tuple[List[str], int]] = []
    group, glen = [], 0
    for name, ln in seqs:
        if ln > L:
            k = -(-ln // L)
            step = -(-ln // k)
            for a in range(0, ln, step):
                chunks.append((["%s:%d-%d" % (q(name), a + 1, min(ln, a + step))], a + 1))
            continue
        group.append(q(name))
        glen += ln
        if glen >= L:
            chunks.append((group, 1))
            group, glen = [], 0
    if group:
        chunks.append((group, 1))
    chunks.append((["*"], 1))
    return chunks


def arm_crossmap_bam(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    """CrossMap's BAM lift-over, made parallel: the old BAM in about 3x threads chunks, each lifted by
    one CrossMap process (crossmap_stream.py) and sorted, as many at a time as there are threads;
    then one samtools merge with the same compression threads as every other BAM writer."""
    cm = X.C["competitors"]["crossmap"]
    cm_py = X.C["competitors"].get("crossmap_python") or os.path.join(os.path.dirname(cm), "python")
    cm_path = X.C["competitors"].get("crossmap_sys_path")
    new_fa = U["new_reference"]
    chain = chain_file(X, U)
    step = "%s %s%s crossmap_bam" % (sample, U["name"], label)
    bam = os.path.join(W, "crossmap_bam.bam")
    cdir = os.path.join(W, "crossmap.chunks")
    recs = {}
    if X.R.done(step + " merge", [bam, bam + ".bai"]) is None:
        isz = insert_size(X, old)
        fold = float(X.C.get("crossmap_fold", 3.0))
        os.makedirs(cdir, exist_ok=True)
        link = os.path.join(cdir, "stdin.bam")             # CrossMap wants a name ending in .bam
        if not os.path.islink(link):
            os.symlink("/dev/stdin", link)
        chunks = crossmap_chunks(old["fa"] + ".fai", int(X.C.get("crossmap_chunks_per_thread", 3)) * X.threads)
        jobs, outs = [], []
        for i, (regions, start) in enumerate(chunks):
            out = os.path.join(cdir, "c%04d.bam" % i)
            outs.append(out)
            view = X.st("view", "-u", *(["-e", "pos>=%d" % start] if start > 1 else []), old["bam"], *regions)
            drv = [cm_py, "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)), "crossmap_stream.py"), chain, link,
                   "%.3f" % isz["mean"], "%.3f" % isz["sd"], "%g" % fold] + (["--sys-path", cm_path] if cm_path else [])
            srt = X.st("sort", "-l", "1", "-m", X.C.get("crossmap_sort_mem", "400M"), "-T", X.tmp("%s.cm.%04d" % (sample, i)),
                       "-o", out, "-")
            jobs.append([Proc("view", view, stdout="next"), Proc("crossmap", drv, stdin="prev", stdout="next"),
                         Proc("sort", srt, stdin="prev")])
        recs["lift"] = X.R.parallel(step + " lift", jobs, X.threads, outputs=outs,
                                    meta={"chunks": len(chunks), "insert_size": isz, "fold": fold})
        recs["merge"] = X.R.run(step + " merge", X.st("merge", "-f", "-@", X.threads, "--write-index",
                                                      "-o", bam + "##idx##" + bam + ".bai", *outs), [bam, bam + ".bai"])
        shutil.rmtree(cdir, ignore_errors=True)
    else:
        recs["lift"] = X.R.done(step + " lift") or {}
        recs["merge"] = X.R.done(step + " merge")
    recs.update(X.calls(step, new_fa, bam, X.tiles_path(new_fa), os.path.join(W, "crossmap_bam.parts"), os.path.join(W, "crossmap_bam.vcf")))
    return recs


def alphabet_input(X: Ctx, step: str, src: str, dst: str) -> dict:
    """5.11.6: the calls a lift-over tool reads, less the records outside the VCF alphabet (REF or ALT
    with a character other than A, C, G, T or N: bcftools call copies GRCh38's IUPAC codes into REF),
    which are counted and listed in the step's record (evaluate.ALPHABET_RULE). The same rule sets
    them aside before every call set is scored."""
    import evaluate as EV
    return X.R.python(step, lambda: EV.alphabet_filter(src, dst), [dst])


def input_policy(rec: dict) -> dict:
    """What alphabet_input set aside, for the arm's record."""
    r = (rec or {}).get("result") or {}
    return {"rule": r.get("rule"), "records_in": r.get("records_in"), "set_aside": r.get("records"),
            "examples": r.get("examples"), "policy": "5.11.6"}


def arm_crossmap_vcf(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    cm = X.C["competitors"]["crossmap"]
    new_fa = U["new_reference"]
    chain = chain_file(X, U)
    step = "%s %s%s crossmap_vcf" % (sample, U["name"], label)
    src = os.path.join(W, "crossmap_vcf.input.vcf")
    recs = {"alphabet": alphabet_input(X, step + " alphabet", old["vcf"], src)}
    lifted = os.path.join(W, "crossmap_vcf.lifted.vcf")
    recs["lift"] = X.R.run(step + " lift", [cm, "vcf", chain, src, new_fa, lifted], [lifted])
    vcf = os.path.join(W, "crossmap_vcf.vcf")
    recs["sort"] = X.R.run(step + " sort", X.bt("sort", "-Ov", "-o", vcf, lifted), [vcf])
    X.consume(step + " alphabet", src)              # read by the lift-over
    return recs


# 5.11.5: the lift-over tools also get their input in normalised form. The second review of the
# paper asked for it, and it matters: bcftools call writes an indel with the whole repeat it lies in
# as its REF allele (CAAAAAA to CAAAAA for one A deleted), and CrossMap 0.7.3 (mapvcf.py, as 0.7.4)
# rebuilds REF from the first base alone and ALT as that base and ALT[1:], so that the deletion
# becomes C to CAAAAA, an insertion of five, an insertion in a repeat changes its length, and a
# deletion written in its shortest form (CA to C) is rejected as REF equal to ALT. Each *_norm arm
# runs, in this order: normalisation on the old reference (left-aligned, trimmed, multi-allelic
# records split; a record whose REF is not the old reference's is left out and counted), the
# lift-over, a sort, and normalisation on the new reference (a record whose REF is not the new
# reference's is kept with a warning, as the raw arms keep it, and counted by ref_check). The raw
# arms stay, to show what each tool does with the calls as bcftools wrote them.
# 5.11.12: and a sort after that normalisation. bcftools norm re-sorts only the records it moves
# within its window (1 kb), and on grc-v2 it moved one lifted record 61.7 kb back (chr22, to
# 6,377,258), in NA12878's calls and in HG002's: the arm's file was out of order, compare-vcf and
# the index for rtg refused it, and in campaign v60 the arm was never scored on that update.
LIFT_NORM_RULE = ("bcftools norm -f OLD -c x -m -any on the old calls; the lift-over; bcftools sort; "
                  "bcftools norm -f NEW -c w -m -any on the lifted calls; bcftools sort")


def _sort_normalised(X: Ctx, step: str, normed: str, out: str) -> dict:
    """The lifted calls after their normalisation on the new reference, sorted (5.11.12,
    LIFT_NORM_RULE); records out of order before the sort are counted (EV.vcf_order_breaks)."""
    from evaluate import vcf_order_breaks
    rec = X.R.run(step, X.bt("sort", "-Ov", "-o", out, normed), [out])
    if "out_of_order" not in rec:
        n, ex = vcf_order_breaks(normed)
        rec = dict(rec, out_of_order={"records": n, "examples": ex})
        X.R.save(step, rec)
    return rec


def _norm_step(X: Ctx, step: str, src: str, fa: str, out: str, check: str) -> dict:
    """One bcftools norm (left-align and trim on `fa`, multi-allelic records split, REF check
    `check`), with the records in and out counted."""
    rec = X.R.run(step, X.bt("norm", "--no-version", "-f", fa, "-c", check, "-m", "-any", "-Ov", "-o", out, src), [out])
    if "norm" not in rec:
        # counted once, when the step ran, and kept in its marker (the input may be removed later)
        rec = dict(rec, norm={"records_in": _vcf_records(src), "records_out": _vcf_records(out), "reference": fa,
                              "check": check, "lines": _norm_lines(X.R.err_text(step))})
        X.R.save(step, rec)
    return rec


def _vcf_records(path: str) -> Optional[int]:
    if not path or not os.path.exists(path):
        return None
    n = 0
    with open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"#") and line.strip():
                n += 1
    return n


def _norm_lines(text: str) -> Optional[dict]:
    """bcftools norm's closing line ("Lines   total/split/joined/realigned/removed/skipped: a/b/c/d/e/f")."""
    import re
    m = re.search(r"Lines\s+([a-z/]+):\s+([\d/]+)", text or "")
    if not m:
        return None
    keys, vals = m.group(1).split("/"), m.group(2).split("/")
    return {k: int(v) for k, v in zip(keys, vals) if v.isdigit()}


def arm_crossmap_vcf_norm(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    """CrossMap on the old calls normalised on the old reference, the lifted calls normalised on the
    new one (5.11.5, LIFT_NORM_RULE). Records CrossMap cannot convert go to
    crossmap_vcf_norm.lifted.vcf.unmap and are counted."""
    cm = X.C["competitors"]["crossmap"]
    new_fa = U["new_reference"]
    chain = chain_file(X, U)
    step = "%s %s%s crossmap_vcf_norm" % (sample, U["name"], label)
    alpha = os.path.join(W, "crossmap_vcf_norm.alphabet.vcf")
    recs = {"alphabet": alphabet_input(X, step + " alphabet", old["vcf"], alpha)}
    src = os.path.join(W, "crossmap_vcf_norm.input.vcf")
    recs["normalize_input"] = _norm_step(X, step + " normalize input", alpha, old["fa"], src, "x")
    X.consume(step + " alphabet", alpha)            # read by the normalisation on the old reference
    lifted = os.path.join(W, "crossmap_vcf_norm.lifted.vcf")
    recs["lift"] = X.R.run(step + " lift", [cm, "vcf", chain, src, new_fa, lifted], [lifted])
    srt = os.path.join(W, "crossmap_vcf_norm.sorted.vcf")
    recs["sort"] = X.R.run(step + " sort", X.bt("sort", "-Ov", "-o", srt, lifted), [srt])
    normed = os.path.join(W, "crossmap_vcf_norm.normed.vcf")
    recs["normalize_output"] = _norm_step(X, step + " normalize output", srt, new_fa, normed, "w")
    vcf = os.path.join(W, "crossmap_vcf_norm.vcf")
    recs["sort_output"] = _sort_normalised(X, step + " sort normalised", normed, vcf)
    X.consume(step + " normalize input", src)       # read by the lift-over
    X.consume(step + " sort", srt)                   # read by the normalisation on the new reference
    X.consume(step + " normalize output", normed)    # read by the sort after it
    return recs


def arm_bcftools_liftover_norm(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    """BCFtools/liftover on the old calls normalised on the old reference, the lifted calls
    normalised on the new one (5.11.5, LIFT_NORM_RULE); rejected records go to
    bcftools_liftover_norm.rejected.vcf and are counted."""
    T = X.C["tools"]
    exe = T.get("bcftools_liftover")
    env = liftover_env(X)
    if env is None:
        raise StepError("BCFtools/liftover is not built (bench/home/tools.py)")
    new_fa = U["new_reference"]
    chain = chain_file(X, U)
    step = "%s %s%s bcftools_liftover_norm" % (sample, U["name"], label)
    alpha = os.path.join(W, "bcftools_liftover_norm.alphabet.vcf")
    recs = {"alphabet": alphabet_input(X, step + " alphabet", old["vcf"], alpha)}
    src = os.path.join(W, "bcftools_liftover_norm.input.vcf")
    recs["normalize_input"] = _norm_step(X, step + " normalize input", alpha, old["fa"], src, "x")
    X.consume(step + " alphabet", alpha)            # read by the normalisation on the old reference
    lifted, rej =os.path.join(W, "bcftools_liftover_norm.lifted.vcf"), os.path.join(W, "bcftools_liftover_norm.rejected.vcf")
    cmd = (list(exe) if isinstance(exe, list) else [exe]) + ["+liftover", "--no-version", "-Ov", "-o", lifted, src, "--",
                                                             "-s", old["fa"], "-f", new_fa, "-c", chain, "--reject", rej, "--reject-type", "v"]
    recs["lift"] = X.R.pipeline(step + " lift", [Proc("liftover", cmd, env=env)], [lifted])
    srt = os.path.join(W, "bcftools_liftover_norm.sorted.vcf")
    recs["sort"] = X.R.run(step + " sort", X.bt("sort", "-Ov", "-o", srt, lifted), [srt])
    normed = os.path.join(W, "bcftools_liftover_norm.normed.vcf")
    recs["normalize_output"] = _norm_step(X, step + " normalize output", srt, new_fa, normed, "w")
    vcf = os.path.join(W, "bcftools_liftover_norm.vcf")
    recs["sort_output"] = _sort_normalised(X, step + " sort normalised", normed, vcf)
    X.consume(step + " normalize input", src)       # read by the lift-over
    X.consume(step + " sort", srt)                   # read by the normalisation on the new reference
    X.consume(step + " normalize output", normed)    # read by the sort after it
    return recs


REJECTED = {"crossmap_vcf": "crossmap_vcf.lifted.vcf.unmap", "crossmap_vcf_norm": "crossmap_vcf_norm.lifted.vcf.unmap",
            "bcftools_liftover": "bcftools_liftover.rejected.vcf", "bcftools_liftover_norm": "bcftools_liftover_norm.rejected.vcf"}


def rejected_file(W: str, arm: str) -> Optional[str]:
    """The file of records a lift-over arm could not lift (None for other arms)."""
    f = REJECTED.get(arm)
    return os.path.join(W, f) if f else None


def bed_for_engine(src: str, out: str, lens: Dict[str, int]) -> dict:
    """A list of intervals as the engine reads one (callplan.rs `read_bed`: three columns separated
    by tabs), made of a list as people publish them: the columns of `src` separated by any blanks,
    comment and header lines left out, the intervals of the reference's sequences (`lens`) clipped
    to them, sorted and merged, written to `out` in the reference's order. Returns what was read.

    5.11.1: FixItFelix's own duplicated.bed separates its columns with spaces. The engine refused
    it ("bad BED line chr11 1944210 2040431"), and the wide region re-mapping arm, which hands it
    the list of partner loci, first failed in the pilot stage of campaign v60 on real data; the
    stand-in's list had been written with tabs. The engine's reader stays as strict as it was (a
    campaign keeps one engine build); the list is put in its form here."""
    by: Dict[str, List[Tuple[int, int]]] = {}
    lines = other = 0
    with open(src) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.split()
            try:
                a, b = int(c[1]), int(c[2])
            except (IndexError, ValueError):
                raise StepError("%s: not a line of a BED file: %r" % (src, line.rstrip("\r\n")[:120]))
            lines += 1
            if c[0] not in lens:
                other += 1
                continue
            a, b = max(0, a), min(lens[c[0]], b)
            if b > a:
                by.setdefault(c[0], []).append((a, b))
    n = bases = 0
    with open(out + ".tmp", "w") as g:
        for name in lens:
            merged: List[List[int]] = []
            for a, b in sorted(by.get(name, [])):
                if merged and a <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], b)
                else:
                    merged.append([a, b])
            for a, b in merged:
                g.write("%s\t%d\t%d\n" % (name, a, b))
                n += 1
                bases += b - a
    os.replace(out + ".tmp", out)
    rec = {"source": src, "file": out, "lines": lines, "intervals": n, "bases": bases, "on_other_sequences": other}
    with open(out + ".json", "w") as g:
        json.dump(rec, g, indent=1)
    return rec


def arm_region_remap(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "", wide: bool = False,
                     evidence: bool = False) -> Dict[str, dict]:
    """FixItFelix-style: pairs with an old record in a changed interval (+- pad) re-mapped with the same
    minimap2 command and merged by the engine; calls recomputed in tiles meeting those intervals.
    `wide` (5.11, the arm region_remap_wide): what a user who knows the biology does. The intervals
    are the changed ones and the loci listed as their partners (`partner_bed` of the update: for the
    masked false duplications, the true loci the reads move to), each widened by
    region_remap_wide_pad (default 5,000) on both sides, for the re-mapping and for the calls.
    `evidence` (5.11.5, the arm region_remap_wide_evidence, with `wide`): the same re-mapping, and
    the calls planned as gl1-seq plans its own: every tile within the pad of a record that changed
    as the caller reads it, or of a changed base, and every tile whose indel reach meets a change
    (call/bcftools-mpileup/6), without audits. The second review of the paper asked for it: the two
    arms then differ from gl1-seq only in which pairs they re-map."""
    upd = os.path.join(X.C["work"], "updates", U["name"])
    plan = os.path.join(upd, "plan.json")
    arm = ("region_remap_wide_evidence" if evidence else "region_remap_wide") if wide else "region_remap"
    step = "%s %s%s %s" % (sample, U["name"], label, arm)
    sel = os.path.join(W, arm + ".select.bits")
    extra = U.get("partner_bed") if wide else U.get("region_bed")
    if wide and not (extra and os.path.exists(extra)):
        raise StepError("no list of partner loci for update %s (partner_beds in the configuration)" % U["name"])
    pad = int(X.C.get("region_remap_wide_pad", 5000)) if wide else int(X.C.get("pad", 1000))
    with open(plan) as f:
        p = json.load(f)
    lens = {s["name"]: s["new_len"] for s in p["sequences"]}
    if extra:
        # the list in the form the engine reads (5.11.1): a published list need not be tab-separated.
        # Its coordinates hold on both references (the wide arm runs on updates that keep them)
        extra = bed_for_engine(extra, os.path.join(W, arm + ".partners.bed"), lens)["file"]
    recs = {"select": X.R.run(step + " select", X.eng("select-regions", "--plan", plan, "--old-bam", old["bam"], "--old-ord",
                                                     old["bam"] + ".gord", "--out", sel, "--pad", pad,
                                                     "--report", sel + ".json", "--threads", X.engine_threads,
                                                     *(["--extra-bed", extra] if extra else [])), [sel])}
    # positional call regions: changed intervals of the new reference (+- pad), written as the regions file
    reg = os.path.join(W, arm + ".calls.bed")
    with open(reg, "w") as f:
        for s in p["sequences"]:
            for a, b in s.get("changed_output", []):
                f.write("%s\t%d\t%d\n" % (s["name"], max(0, a - pad), min(s["new_len"], b + pad)))
        if wide:
            with open(extra) as g:
                for line in g:
                    c = line.split("\t")
                    f.write("%s\t%d\t%d\n" % (c[0], max(0, int(c[1]) - pad), min(lens[c[0]], int(c[2]) + pad)))
    cp = os.path.join(W, arm + ".callplan.tsv")
    new_fa = U["new_reference"]
    if X.C.get("stream_calls") and X.call_batch and X.C.get("merge_bam_output", True):
        # 5.7: the same calls during the merge as the gl1-seq arm (its regions are fixed; no audits)
        out_vcf = os.path.join(W, arm + ".vcf")
        parts = os.path.join(W, arm + ".parts")
        ready = os.path.join(W, arm + ".ready")
        sc = StreamCalls(X, step + " classify+map+merge+calls", ready, plan, old["tiles"], X.tiles_path(new_fa), new_fa, parts, cp,
                         regions=None if evidence else reg, audits=False, reach=X.reach_args(old) if evidence else ())
        done = X.R.done(step + " assemble", [out_vcf])
        recs["remap"] = _remap_pipeline(X, step + " classify+map+merge+calls", sample, U, W, arm, ["--select", sel], old,
                                        label, ready=ready, side=None if done else sc,
                                        more_outputs=[cp, os.path.join(parts, "batches.tsv")] if not done else [])
        if done is not None:
            recs["assemble"] = done
            return recs
        a = ["vcf-assemble", "--batches", os.path.join(parts, "batches.tsv"), "--out", out_vcf, "--report", out_vcf + ".assemble.json",
             "--callplan", cp, "--old-vcf", old["vcf"], "--old-tiles", old["tiles"]]
        recs["assemble"] = X.R.run(step + " assemble", X.eng(*a), [out_vcf])
        if not X.C.get("keep_parts"):
            shutil.rmtree(parts, ignore_errors=True)
        return recs
    recs["remap"] = _remap_pipeline(X, step + " classify+map+merge", sample, U, W, arm, ["--select", sel], old, label)
    # no audits: a competitor. The evidence variant plans from the merge's own regions, with the reach check
    creg = os.path.join(W, arm + ".regions.bed") if evidence else reg
    recs["callplan"] = X.R.run(step + " call-plan", X.eng("call-plan", "--plan", plan, "--old-tiles", old["tiles"],
                                                         "--new-tiles", X.tiles_path(new_fa), "--regions", creg, "--out", cp,
                                                         "--report", cp + ".json", *(X.reach_args(old) if evidence else [])), [cp])
    recs.update(X.calls(step, new_fa, os.path.join(W, arm + ".bam"), X.tiles_path(new_fa),
                        os.path.join(W, arm + ".parts"), os.path.join(W, arm + ".vcf"),
                        callplan=cp, old_vcf=old["vcf"], old_tiles=old["tiles"]))
    return recs


def arm_region_remap_wide(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    return arm_region_remap(X, sample, U, W, old, label, wide=True)


def arm_region_remap_wide_evidence(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    return arm_region_remap(X, sample, U, W, old, label, wide=True, evidence=True)


def liftover_env(X: Ctx) -> Optional[dict]:
    """The environment in which `bcftools +liftover` finds its plugin (BCFtools/liftover, built by
    bench/home/tools.py into its own bcftools prefix), None when it is not built."""
    T = X.C.get("tools", {})
    exe, plugins = T.get("bcftools_liftover") or "", T.get("bcftools_plugins") or ""
    if not exe or not os.path.exists(exe if isinstance(exe, str) else exe[0]):
        return None
    env = dict(X.R.env)
    if plugins:
        env["BCFTOOLS_PLUGINS"] = plugins
    return env


def arm_bcftools_liftover(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    """BCFtools/liftover (Genovese et al. 2024) on the old calls, with the chain made from the
    update's plan and both references, so that it checks and left-aligns alleles on the new one;
    records it cannot lift go to bcftools_liftover.rejected.vcf and are counted."""
    T = X.C["tools"]
    exe = T.get("bcftools_liftover")
    env = liftover_env(X)
    if env is None:
        raise StepError("BCFtools/liftover is not built (bench/home/tools.py)")
    new_fa = U["new_reference"]
    chain = chain_file(X, U)
    step = "%s %s%s bcftools_liftover" % (sample, U["name"], label)
    src = os.path.join(W, "bcftools_liftover.input.vcf")
    recs = {"alphabet": alphabet_input(X, step + " alphabet", old["vcf"], src)}
    lifted, rej = os.path.join(W, "bcftools_liftover.lifted.vcf"), os.path.join(W, "bcftools_liftover.rejected.vcf")
    cmd = (list(exe) if isinstance(exe, list) else [exe]) + ["+liftover", "--no-version", "-Ov", "-o", lifted, src, "--",
                                                             "-s", old["fa"], "-f", new_fa, "-c", chain, "--reject", rej, "--reject-type", "v"]
    recs["lift"] = X.R.pipeline(step + " lift", [Proc("liftover", cmd, env=env)], [lifted])
    vcf = os.path.join(W, "bcftools_liftover.vcf")
    recs["sort"] = X.R.run(step + " sort", X.bt("sort", "-Ov", "-o", vcf, lifted), [vcf])
    X.consume(step + " alphabet", src)              # read by the lift-over
    return recs


# ---------------------------------------------------------------------------- 5.11.7: AirLift
AIRLIFT_TOOLS = ("fastremap", "bwa", "seqtk")


def tool_cmd(v) -> List[str]:
    """A program given as a path or as an argument list (the stand-in's emulations)."""
    return [str(x) for x in v] if isinstance(v, list) else [str(v)]


def airlift_missing(X: Ctx) -> Optional[str]:
    """None when FastRemap, bwa and seqtk are installed (setup.sh: AirLift's environment, with its
    pinned versions), else which of them is not."""
    c = X.C.get("competitors", {})
    miss = []
    for k in AIRLIFT_TOOLS:
        v = c.get(k)
        exe = (v[0] if isinstance(v, list) and v else v) or ""
        if not exe or not (os.path.exists(str(exe)) or shutil.which(str(exe))):
            miss.append(k)
    return (", ".join(miss) + " not installed") if miss else None


def fai_lengths(fa: str) -> List[Tuple[str, int]]:
    out = []
    with open(fa + ".fai") as f:
        for line in f:
            t = line.split("\t")
            if len(t) >= 2:
                out.append((t[0], int(t[1])))
    return out


def read_length(X: Ctx, old: dict, n: int = 1000000) -> dict:
    """The library's read length (AirLift's READSIZE): the most common SEQ length among the first `n`
    primary records of the old BAM. Cached beside the BAM; measured once per sample, outside every
    arm's time (as the insert size)."""
    path = old["bam"] + ".readlen.json"
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        pass
    import subprocess
    p = subprocess.Popen(X.st("view", "-F", "0x904", old["bam"]), stdout=subprocess.PIPE, text=True, env=X.R.env)
    counts: Dict[int, int] = {}
    k = 0
    try:
        for line in p.stdout:
            t = line.split("\t", 10)
            if len(t) > 9 and t[9] != "*":
                counts[len(t[9])] = counts.get(len(t[9]), 0) + 1
                k += 1
                if k >= n:
                    break
    finally:
        p.stdout.close()
        if p.poll() is None:
            p.terminate()                                  # by this Popen's own PID
        p.wait()
    if k < 100:
        raise StepError("read length: only %d primary records in %s" % (k, old["bam"]))
    mode = max(counts, key=lambda L: (counts[L], L))
    r = {"read_length": mode, "records": k, "share": counts[mode] / k, "longest": max(counts), "shortest": min(counts)}
    with open(path + ".tmp", "w") as f:
        json.dump(r, f)
    os.replace(path + ".tmp", path)
    return r


def airlift_dir(X: Ctx, U: dict, R: int, E: int) -> str:
    """The update's AirLift index for one read length, under the chain's version (a folder and steps
    of their own, so that an index made from an earlier chain is not read again)."""
    return os.path.join(X.C["work"], "updates", U["name"], "airlift", "c%d" % AL.CHAIN_VERSION, "r%de%d" % (R, E))


def airlift_prepare(X: Ctx, U: dict, R: int, E: int) -> dict:
    """AirLift's index of an update for one read length (shared by every sample with that read length,
    and reported apart from each sample's time, as LevioSAM2's chain index): the exact chain
    (airlift.exact_chain), the regions around its gaps (2_get_updated_regions_bed.py), their sequence
    on the old reference (samtools faidx), placed on the old reference by bwa aln -n 0.08 and samse
    (3-align_gaps/align_gaps.sh; bwa's index of the old reference is made once per reference), the
    similar regions (extract_regions.sh) and the retired regions (get_retired_regions.py)."""
    upd = os.path.join(X.C["work"], "updates", U["name"])
    d = airlift_dir(X, U, R, E)
    os.makedirs(d, exist_ok=True)
    old_fa = U.get("old_reference") or X.C["old_reference"]
    chain = os.path.join(os.path.dirname(d), "exact.chain")
    tag = "update %s airlift c%d r%de%d" % (U["name"], AL.CHAIN_VERSION, R, E)
    recs: Dict[str, dict] = {}

    def make_chain():
        with open(os.path.join(upd, "plan.json")) as f:
            return AL.exact_chain(json.load(f), chain)

    recs["chain"] = X.R.python("update %s airlift c%d chain" % (U["name"], AL.CHAIN_VERSION), make_chain, [chain])
    ubed, utxt = os.path.join(d, "updated.bed"), os.path.join(d, "updated.regions")

    def make_updated():
        regions, _ = AL.updated_regions(chain, R, E)
        n = AL.write_bed(ubed, regions)
        with open(utxt + ".tmp", "w") as f:
            f.write("".join(x + "\n" for x in AL.faidx_regions(regions)))
        os.replace(utxt + ".tmp", utxt)
        return {"regions": n, "bases": AL.bases(regions, True)}

    recs["updated"] = X.R.python(tag + " updated regions", make_updated, [ubed, utxt])
    aligned = os.path.join(d, "aligned_gaps.sam")
    if (recs["updated"].get("result") or {}).get("regions"):
        gaps, sai = os.path.join(d, "gaps.fa"), os.path.join(d, "gaps.sai")
        bwa = tool_cmd(X.C["competitors"]["bwa"])
        idx = old_fa + ".bwa"
        recs["extract"] = X.R.run(tag + " extract", X.st("faidx", "-r", utxt, "-o", gaps, old_fa), [gaps])
        recs["bwa_index"] = X.R.run("reference %s airlift bwa index" % os.path.basename(old_fa), bwa + ["index", "-p", idx, old_fa],
                                    [idx + x for x in (".amb", ".ann", ".bwt", ".pac", ".sa")])
        try:
            recs["aln"] = X.R.run(tag + " bwa aln", bwa + AL.GAP_ALN + ["-t", str(X.threads), idx, gaps], [sai], stdout=sai)
            recs["samse"] = X.R.pipeline(tag + " bwa samse", [Proc("samse", bwa + ["samse", idx, sai, gaps], stdout="next"),
                                                              Proc("view", X.st("view", "-F", "4", "-o", aligned, "-"), stdin="prev")],
                                         [aligned])
        except StepError as e:
            # bwa aln is a short-read aligner and the regions are whole (up to hundreds of kb): should it
            # fail on them, the pipeline goes on without their placements, as run_pipeline.sh does (it
            # checks no exit status); the failure is recorded and reported
            recs["aln_failed"] = {"error": str(e)[-1500:]}
            with open(aligned, "w"):
                pass
    elif not os.path.exists(aligned):
        open(aligned, "w").close()
    gtsv, sbed, rbed = (os.path.join(d, x) for x in ("similar.groups.tsv", "similar.bed", "retired.bed"))

    def make_regions():
        with open(aligned) as f:
            groups, merged, cnt = AL.similar_regions(f)
        retired = AL.retired_regions(merged, chain, R)
        with open(gtsv + ".tmp", "w") as f:
            for g, by in groups.items():
                for cc, v in by.items():
                    f.writelines("%s\t%s\t%d\t%d\n" % (g, cc, a, b) for a, b in v)
        os.replace(gtsv + ".tmp", gtsv)
        AL.write_bed(sbed, merged)
        AL.write_bed(rbed, retired)
        return dict(cnt, retired_regions=sum(len(v) for v in retired.values()), retired_bases=AL.bases(retired, True))

    # made again on every call (a few seconds): the placements it reads may have changed since
    recs["regions"] = X.R.python(tag + " similar and retired regions", make_regions, [gtsv, sbed, rbed], force=True)
    return recs


def _read_groups(path: str) -> Dict[str, Dict[str, List[List[int]]]]:
    out: Dict[str, Dict[str, List[List[int]]]] = {}
    with open(path) as f:
        for line in f:
            g, cc, a, b = line.rstrip("\n").split("\t")
            out.setdefault(g, {}).setdefault(cc, []).append([int(a), int(b)])
    return out


def _fastq_pairs(f1: str, f2: str) -> dict:
    """The two FASTQ files seqtk wrote hold the same reads in the same order (names up to the first
    blank, without /1 and /2): their number."""
    import itertools

    def names(p):
        with open(p) as f:
            for i, line in enumerate(f):
                if i % 4 == 0:
                    n = line[1:].split(None, 1)[0] if len(line) > 1 else ""
                    yield n[:-2] if n.endswith(("/1", "/2")) else n

    k = 0
    for a, b in itertools.zip_longest(names(f1), names(f2)):
        if a != b:
            raise StepError("the reads taken from the two FASTQ files differ at pair %d (%s, %s)" % (k + 1, a, b))
        k += 1
    return {"pairs": k}


def arm_airlift(X: Ctx, sample: str, U: dict, W: str, old: dict, label: str = "") -> Dict[str, dict]:
    """AirLift (5.11.7; bench/v4/airlift.py says what is AirLift's and what the campaign changes). Per
    sample: the reads of the similar and retired regions (extract_reads.sh, extract_reads_noprune.sh);
    FastRemap through the exact chain, in chunks as CrossMap runs (airlift_chunk.py); the pairs to map
    again (chosen by region, or with a mate FastRemap did not lift) taken from the FASTQ files with
    seqtk subseq (extract_sequence.sh) and mapped with the campaign's minimap2 command; FastRemap's
    records of the other reads, under the new reference's header; one BAM; the calls of every tile,
    as every BAM arm. The update's preparation (airlift_prepare) is kept apart from the arm's time,
    in W/airlift.json with what the arm chose."""
    import subprocess
    c = X.C["competitors"]
    seqtk = tool_cmd(c["seqtk"])
    new_fa = U["new_reference"]
    rl = read_length(X, old)
    R = int(rl["read_length"])
    rate = float(X.C.get("airlift_error_rate", 0.04))
    E = int(math.ceil(rate * R))
    prep = airlift_prepare(X, U, R, E)
    d = airlift_dir(X, U, R, E)
    chain = os.path.join(os.path.dirname(d), "exact.chain")
    step = "%s %s%s airlift" % (sample, U["name"], label)
    bam = os.path.join(W, "airlift.bam")
    adir = os.path.join(W, "airlift.chunks")
    sel, names = os.path.join(W, "airlift.select.names"), os.path.join(W, "airlift.names")
    f1, f2 = os.path.join(W, "airlift_1.fq"), os.path.join(W, "airlift_2.fq")
    rb = os.path.join(W, "airlift.realigned.bam")
    recs: Dict[str, dict] = {}
    isz = insert_size(X, old)
    fold = float(X.C.get("crossmap_fold", 3.0))
    keys = (("select", "select"), ("lift", "lift"), ("pairs", "pairs"), ("extract", "extract"), ("check", "check pairs"),
            ("realign", "realign"), ("filter", "filter"), ("merge", "merge"))
    if X.R.done(step + " merge", [bam, bam + ".bai"]) is None:
        factor = float(X.C.get("airlift_disk_factor", 3.5))
        need, free = factor * os.path.getsize(old["bam"]), shutil.disk_usage(W).free
        if free < need and X.R.done(step + " lift") is None:
            raise StepError("AirLift needs about %.0f GB free in %s (%.1f times the old BAM) and %.0f GB are free" % (
                need / 1e9, W, factor, free / 1e9))
        os.makedirs(adir, exist_ok=True)
        groups = _read_groups(os.path.join(d, "similar.groups.tsv"))
        retired = AL.read_bed(os.path.join(d, "retired.bed"))
        order = [n for n, _ in fai_lengths(old["fa"])]

        def select():
            S = AL.Selector(groups, retired, R)
            bed = os.path.join(W, "airlift.select.bed")
            sim: Dict[str, List[List[int]]] = {}
            for by in groups.values():
                for cc, v in by.items():
                    sim.setdefault(cc, []).extend(v)
            if AL.region_bed(bed, [sim, retired], order):
                p = subprocess.Popen(X.st("view", "-M", "-L", bed, old["bam"]), stdout=subprocess.PIPE, text=True, env=X.R.env)
                for line in p.stdout:
                    S.add(line)
                if p.wait() != 0:
                    raise StepError("samtools view -M -L %s %s exited %d" % (bed, old["bam"], p.returncode))
            with open(sel + ".tmp", "w") as f:
                f.writelines(n + "\n" for n in sorted(S.names))
            os.replace(sel + ".tmp", sel)
            return S.result()

        recs["select"] = X.R.python(step + " select", select, [sel])
        # FastRemap in chunks of the old reference (the CrossMap arm's), as many at a time as threads
        hdr = os.path.join(W, "airlift.header.sam")
        h = subprocess.run(X.st("view", "-H", old["bam"]), capture_output=True, text=True, env=X.R.env).stdout
        newsq = fai_lengths(new_fa)
        with open(hdr, "w") as f:
            f.write("@HD\tVN:1.6\tSO:unsorted\n")
            f.writelines("@SQ\tSN:%s\tLN:%d\n" % x for x in newsq)
            f.writelines(line + "\n" for line in h.splitlines() if line.startswith(("@RG", "@PG", "@CO")))
            f.write("@PG\tID:FastRemap\tPN:FastRemap\tVN:1.0.0\tCL:FastRemap -f bam -c exact.chain\n")
        chunks = crossmap_chunks(old["fa"] + ".fai", int(X.C.get("crossmap_chunks_per_thread", 3)) * X.threads)
        jobs, frs, ums = [], [], []
        here = os.path.dirname(os.path.abspath(__file__))
        for i, (regions, start) in enumerate(chunks):
            P = os.path.join(adir, "c%04d" % i)
            J = {"samtools": X.st(), "fastremap": tool_cmd(c["fastremap"]), "old_bam": old["bam"], "regions": regions, "start": start,
                 "chain": chain, "prefix": P, "unmapped": P + ".unmapped", "insert": {"mean": isz["mean"], "sd": isz["sd"], "fold": fold},
                 "header": hdr}
            with open(P + ".json", "w") as f:
                json.dump(J, f)
            jobs.append([Proc("airlift_chunk", [X.python, "-I", os.path.join(here, "airlift_chunk.py"), P + ".json"])])
            frs.append(P + ".fr.bam")
            ums.append(P + ".unmapped")
        recs["lift"] = X.R.parallel(step + " lift", jobs, X.threads, outputs=frs + ums,
                                    meta={"chunks": len(chunks), "insert_size": isz, "fold": fold})

        def pairs():
            with open(sel) as f:
                chosen = set(f.read().split())
            un, records = set(), 0
            for n in AL.unlifted_names(ums):
                un.add(n)
                records += 1
            every = chosen | un
            with open(names + ".tmp", "w") as f:
                f.writelines(n + "\n" for n in sorted(every))
            os.replace(names + ".tmp", names)
            return {"pairs": len(every), "chosen_by_region": len(chosen), "with_unlifted_records": len(un),
                    "unlifted_only": len(un - chosen), "unlifted_records": records}

        recs["pairs"] = X.R.python(step + " pairs", pairs, [names])
        want = (recs["pairs"].get("result") or {}).get("pairs") or 0
        # both mates from the FASTQ files (extract_sequence.sh: seqtk subseq), named as the files name them
        suffix = {"r1": "", "r2": ""}
        try:
            with open(old.get("reads_json") or "") as f:
                suffix.update(json.load(f).get("name_suffix") or {})
        except (OSError, ValueError):
            pass
        lists = {}
        for k in ("r1", "r2"):
            lists[k] = names
            if suffix.get(k):
                lists[k] = names + "." + k
                with open(names) as g, open(lists[k], "w") as h2:
                    h2.writelines(line.rstrip("\n") + suffix[k] + "\n" for line in g)
        recs["extract"] = X.R.parallel(step + " extract", [[Proc("seqtk", seqtk + ["subseq", old["r1"], lists["r1"]], stdout=f1)],
                                                            [Proc("seqtk", seqtk + ["subseq", old["r2"], lists["r2"]], stdout=f2)]],
                                       2, outputs=[f1, f2])

        def check():
            r = _fastq_pairs(f1, f2)
            if r["pairs"] != want:
                raise StepError("seqtk found %d of the %d pairs to map again in %s and %s" % (r["pairs"], want, old["r1"], old["r2"]))
            return r

        recs["check"] = X.R.python(step + " check pairs", check)
        recs["realign"] = X.R.pipeline(step + " realign", [
            Proc("minimap2", X.mm2_cmd(X.mm2, X.mmi(new_fa), f1, f2, sample), stdout="next"),
            Proc("sort", X.st("sort", "-@", X.sort_threads, "-m", X.sort_mem, "-T", X.tmp("%s.%s%s.airlift" % (sample, U["name"], label)),
                              "-o", rb, "-"), stdin="prev")], [rb])
        for p in (f1, f2):
            X.consume(step + " extract", p)
        # FastRemap's records of the other reads, under the new reference's header: written as SAM
        # text after it (airlift_chunk.py emit), so that each record's sequence is read by its name
        # whatever the order of the old and new sequence lists (FastRemap keeps the old BAM's header)
        jobs, kept = [], []
        for i, fr in enumerate(frs):
            out = fr[:-len(".fr.bam")] + ".kept.bam"
            kept.append(out)
            jobs.append([Proc("emit", [X.python, "-I", os.path.join(here, "airlift_chunk.py"), "emit", fr[:-len(".fr.bam")] + ".json"],
                              stdout="next"),
                         Proc("view", X.st("view", "-u", "-N", names, "-o", "/dev/null", "-U", "/dev/stdout", "-"), stdin="prev",
                              stdout="next"),
                         Proc("sort", X.st("sort", "-l", "1", "-m", X.C.get("crossmap_sort_mem", "400M"),
                                           "-T", X.tmp("%s.%s%s.al.%04d" % (sample, U["name"], label, i)), "-o", out, "-"), stdin="prev")])
        recs["filter"] = X.R.parallel(step + " filter", jobs, X.threads, outputs=kept)
        for fr in frs:
            X.consume(step + " lift", fr)
        # -c -p: the read group and the programs both sides name are one each (samtools merge would
        # otherwise give the second copy of the read group another ID, and rewrite its records' RG)
        recs["merge"] = X.R.run(step + " merge", X.st("merge", "-f", "-c", "-p", "-@", X.threads, "--write-index",
                                                      "-o", bam + "##idx##" + bam + ".bai", rb, *kept), [bam, bam + ".bai"])
        X.consume(step + " realign", rb)
        shutil.rmtree(adir, ignore_errors=True)
    else:
        for k, s in keys:
            recs[k] = X.R.done(step + " " + s) or {}
    info = {"rule": AL.RULE, "pipeline": AL.PIPELINE, "fastremap": AL.FASTREMAP, "chain_version": AL.CHAIN_VERSION,
            "read_length": rl, "max_errors": E,
            "error_rate": rate, "insert_size": isz, "fold": fold,
            "preparation": {"wall_s": sum((v or {}).get("wall_s") or 0 for k, v in prep.items() if k != "bwa_index"),
                            "bwa_index_s": (prep.get("bwa_index") or {}).get("wall_s"),
                            "steps": {k: dict({"wall_s": (v or {}).get("wall_s"), "cpu_s": (v or {}).get("cpu_s"),
                                               "result": (v or {}).get("result")},
                                              **({"error": v["error"]} if (v or {}).get("error") else {})) for k, v in prep.items()}},
            "selection": (recs.get("select") or {}).get("result"), "pairs": (recs.get("pairs") or {}).get("result"),
            "extracted": (recs.get("check") or {}).get("result"),
            "chunks": ((recs.get("lift") or {}).get("meta") or {}).get("chunks")}
    AL.save_json(os.path.join(W, "airlift.json"), info)
    recs.update(X.calls(step, new_fa, bam, X.tiles_path(new_fa), os.path.join(W, "airlift.parts"), os.path.join(W, "airlift.vcf")))
    return recs
