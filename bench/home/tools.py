"""Build the outside programs of the whole-genome runs into one folder, from their published sources:
samtools and bcftools 1.21 (each with its bundled htslib), bcftools 1.21-gsq-b1 (4.2: every region of
a regions file called from a new process's state, bench/bcftools_gsq), minimap2 2.28 stock and with gsq's tie
report (ht3, and ht4 with the footprints of 4.1, bench/minimap2_ht; the harnesses are run on both
builds), and wgsim; with --bwa,
BWA-MEM 0.7.19 stock and name-keyed (nk1, bench/bwa_nk). These programs are tools the benchmarks
call, not gl1-seq dependencies.

5.11: bcftools 1.21 with the BCFtools/liftover plugin (Genovese et al. 2024, the plugin's one source
file from github.com/freeseek/score) in its own prefix, TOOLS/bcftools-liftover: a competitor of the
v60 campaign. Where its source does not download or does not compile against bcftools 1.21, the
build is left out with a note in tools.json, and the campaign skips that arm; nothing else changes.

Each download goes into its own new directory under TOOLS/src; its SHA-256 is recorded the first
time (TOOLS/tools.lock.json) and a different file is refused later. Archives are unpacked with
tarfile's data filter (no absolute paths, links or device files), then built with their own
Makefiles. Needs (Ubuntu package names): build-essential zlib1g-dev libbz2-dev liblzma-dev
libcurl4-openssl-dev libncurses-dev, and libdeflate-dev (optional: faster BAM compression).

Usage: python3 -I tools.py TOOLS [--bwa] [--jobs N]
Writes TOOLS/tools.json: each program's path and the version it prints. TOOLS/local/bin then holds
samtools, bcftools, wgsim and a link to the stock minimap2 (B28 reads them from there)."""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.dirname(HERE)

SOURCES = {
    "samtools": "https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
    "bcftools": "https://github.com/samtools/bcftools/releases/download/1.21/bcftools-1.21.tar.bz2",
    "minimap2": "https://github.com/lh3/minimap2/archive/refs/tags/v2.28.tar.gz",
    "wgsim": "https://github.com/lh3/wgsim/archive/refs/heads/master.tar.gz",
    "bwa": "https://github.com/lh3/bwa/archive/refs/tags/v0.7.19.tar.gz",
    "liftover": "https://raw.githubusercontent.com/freeseek/score/master/liftover.c",
}
# the plugin's source as read when this release was made (its version line says 2026-02-06); a later
# file is built too, and tools.json records that it is another one
LIFTOVER_SHA256 = "20f639008efed00cba85550446da505f45b189e74f6c30219459d53e5ac06e49"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def fetch(tools, name, lock):
    """The archive of `name`, downloaded once into its own directory and checked against the lock."""
    url = SOURCES[name]
    if url in lock and os.path.exists(lock[url]["path"]):
        return lock[url]["path"]
    dest = os.path.join(tools, "src", "%s-download-%d" % (name, int(time.time())))
    os.makedirs(dest, exist_ok=False)
    path = os.path.join(dest, url.rsplit("/", 1)[-1])
    h = hashlib.sha256()
    log("download", url)
    with urllib.request.urlopen(url, timeout=300) as r, open(path, "wb") as f:
        for chunk in iter(lambda: r.read(1 << 20), b""):
            f.write(chunk)
            h.update(chunk)
    sha = h.hexdigest()
    if url in lock and lock[url]["sha256"] != sha:
        raise SystemExit("%s changed since it was first fetched (%s, now %s): refused" % (url, lock[url]["sha256"], sha))
    lock[url] = {"path": path, "sha256": sha}
    with open(os.path.join(tools, "tools.lock.json"), "w") as f:
        json.dump(lock, f, indent=1)
    return path


def unpack(archive, into):
    """Unpack into a new directory; returns the archive's single top directory."""
    os.makedirs(into, exist_ok=False)
    with tarfile.open(archive) as t:
        if hasattr(tarfile, "data_filter"):
            t.extractall(into, filter="data")
        else:                                        # older Python: refuse anything outside `into`
            for m in t.getmembers():
                p = os.path.realpath(os.path.join(into, m.name))
                if not p.startswith(os.path.realpath(into) + os.sep) or m.issym() or m.islnk() or m.isdev():
                    raise SystemExit("%s: unsafe member %s" % (archive, m.name))
            t.extractall(into)
    tops = [x for x in os.listdir(into) if not x.startswith(".")]
    if len(tops) != 1:
        raise SystemExit("%s: expected one top directory, found %s" % (archive, tops))
    return os.path.join(into, tops[0])


def run(cmd, cwd, logf):
    log("  $", " ".join(cmd), "(in %s)" % cwd)
    with open(logf, "a") as f:
        p = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    if p.returncode:
        raise SystemExit("failed: %s (see %s)" % (" ".join(cmd), logf))


def version(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    text = (p.stdout + p.stderr).strip().splitlines()
    return text[0] if text else ""


def prerequisites():
    """Stop early, with the apt line, when the compiler or a header the builds need is missing."""
    missing = [x for x in ("cc", "make") if shutil.which(x) is None]
    heads = {"zlib.h": "zlib1g-dev", "bzlib.h": "libbz2-dev", "lzma.h": "liblzma-dev",
             "curl/curl.h": "libcurl4-openssl-dev", "ncurses.h": "libncurses-dev"}
    inc = ["/usr/include", "/usr/local/include", "/usr/include/x86_64-linux-gnu", "/usr/include/aarch64-linux-gnu"]
    pk = [pkg for h, pkg in heads.items() if not any(os.path.exists(os.path.join(d, h)) for d in inc)]
    if missing or pk:
        raise SystemExit("missing %s: sudo apt install build-essential zlib1g-dev libbz2-dev liblzma-dev "
                         "libcurl4-openssl-dev libncurses-dev libdeflate-dev" % ", ".join(missing + pk))
    if not any(os.path.exists(os.path.join(d, "libdeflate.h")) for d in inc):
        log("note: libdeflate-dev is not installed; htslib builds without it (slower BAM compression)")


def build_htslib_tool(tools, name, lock, jobs):
    prefix = os.path.join(tools, "local")
    exe = os.path.join(prefix, "bin", name)
    if os.path.exists(exe):
        return exe
    src = unpack(fetch(tools, name, lock), os.path.join(tools, "build", "%s-%d" % (name, int(time.time()))))
    logf = os.path.join(tools, "logs", name + ".log")
    run(["./configure", "--prefix=" + prefix], src, logf)
    run(["make", "-j", str(jobs)], src, logf)
    run(["make", "install"], src, logf)
    return exe


def build_bcftools_gsq(tools, lock, jobs):
    """bcftools 1.21 with bench/bcftools_gsq's batch patch (gsq-b1), in its own prefix, so that the
    stock bcftools stays as it is (the per-tile control calls tiles alone with it)."""
    prefix = os.path.join(tools, "bcftools-gsq")
    exe = os.path.join(prefix, "bin", "bcftools")
    if os.path.exists(exe):
        return exe
    src = unpack(fetch(tools, "bcftools", lock), os.path.join(tools, "build", "bcftools-gsq-%d" % int(time.time())))
    logf = os.path.join(tools, "logs", "bcftools-gsq.log")
    run([sys.executable, "-I", os.path.join(BENCH, "bcftools_gsq", "apply_batch_patch.py"), src], src, logf)
    run(["./configure", "--prefix=" + prefix], src, logf)
    run(["make", "-j", str(jobs)], src, logf)
    run(["make", "install"], src, logf)
    return exe


def build_bcftools_liftover(tools, lock, jobs):
    """(bcftools, its plugin folder, notes) of bcftools 1.21 built with plugins/liftover.c beside
    its own plugins (its Makefile compiles every plugins/*.c), installed into TOOLS/bcftools-liftover;
    ("", "", [why]) when the source cannot be fetched or built. Never stops tools.py."""
    prefix = os.path.join(tools, "bcftools-liftover")
    exe, plug = os.path.join(prefix, "bin", "bcftools"), os.path.join(prefix, "libexec", "bcftools")
    notes = []
    env = dict(os.environ, BCFTOOLS_PLUGINS=plug)

    def works():
        try:
            q = subprocess.run([exe, "+liftover", "--version"], capture_output=True, text=True, timeout=60, env=env)
        except (OSError, subprocess.TimeoutExpired):
            return False
        return q.returncode == 0
    if os.path.exists(exe) and os.path.exists(os.path.join(plug, "liftover.so")) and works():
        return exe, plug, notes
    try:
        c = fetch(tools, "liftover", lock)
        with open(c, "rb") as f:
            sha = hashlib.sha256(f.read()).hexdigest()
        if sha != LIFTOVER_SHA256:
            notes.append("liftover.c is not the file this release was written against (sha256 %s, expected %s)" % (sha, LIFTOVER_SHA256))
        src = unpack(fetch(tools, "bcftools", lock), os.path.join(tools, "build", "bcftools-liftover-%d" % int(time.time())))
        shutil.copy(c, os.path.join(src, "plugins", "liftover.c"))
        logf = os.path.join(tools, "logs", "bcftools-liftover.log")
        run(["./configure", "--prefix=" + prefix], src, logf)
        run(["make", "-j", str(jobs)], src, logf)
        run(["make", "install"], src, logf)
    except (SystemExit, OSError, tarfile.TarError, urllib.error.URLError) as e:
        return "", "", notes + ["BCFtools/liftover was not built: %s" % e]
    if not (os.path.exists(os.path.join(plug, "liftover.so")) and works()):
        return "", "", notes + ["BCFtools/liftover was built but `bcftools +liftover --version` does not run (%s)" % plug]
    return exe, plug, notes


def build_minimap2(tools, lock, jobs):
    out = {}
    for flavour in ("stock", "ht3", "ht4", "ht5"):
        exe = os.path.join(tools, "minimap2-" + flavour, "minimap2")
        if not os.path.exists(exe):
            src = unpack(fetch(tools, "minimap2", lock), os.path.join(tools, "build", "minimap2-%s-%d" % (flavour, time.time())))
            logf = os.path.join(tools, "logs", "minimap2-%s.log" % flavour)
            if flavour in ("ht3", "ht4", "ht5"):
                run([sys.executable, "-I", os.path.join(BENCH, "minimap2_ht", "apply_ht_patch.py")]
                    + ({"ht3": ["--ht3"], "ht4": ["--ht4"]}.get(flavour, [])) + [src], src, logf)
            # 64-bit ARM: minimap2's NEON build (its SSE code through sse2neon), as its README says
            arm = ["arm_neon=1", "aarch64=1"] if platform.machine().lower() in ("aarch64", "arm64") else []
            run(["make", "-j", str(jobs)] + arm, src, logf)
            if os.path.exists(os.path.dirname(exe)):
                shutil.rmtree(os.path.dirname(exe))
            shutil.copytree(src, os.path.dirname(exe))
        out[flavour] = exe
    return out


def build_wgsim(tools, lock):
    exe = os.path.join(tools, "local", "bin", "wgsim")
    if os.path.exists(exe):
        return exe
    src = unpack(fetch(tools, "wgsim", lock), os.path.join(tools, "build", "wgsim-%d" % time.time()))
    run(["gcc", "-g", "-O2", "-Wall", "-o", "wgsim", "wgsim.c", "-lz", "-lm"], src, os.path.join(tools, "logs", "wgsim.log"))
    os.makedirs(os.path.dirname(exe), exist_ok=True)
    shutil.copy(os.path.join(src, "wgsim"), exe)
    return exe


def build_bwa(tools, lock, jobs):
    out = {}
    for flavour in ("stock", "nk1"):
        exe = os.path.join(tools, "bwa-" + flavour, "bwa")
        if not os.path.exists(exe):
            src = unpack(fetch(tools, "bwa", lock), os.path.join(tools, "build", "bwa-%s-%d" % (flavour, time.time())))
            logf = os.path.join(tools, "logs", "bwa-%s.log" % flavour)
            if flavour == "nk1":
                run([sys.executable, "-I", os.path.join(BENCH, "bwa_nk", "apply_nk_patch.py"), src], src, logf)
            run(["make", "-j", str(jobs)], src, logf)
            os.makedirs(os.path.dirname(exe), exist_ok=True)
            shutil.copy(os.path.join(src, "bwa"), exe)
        out[flavour] = exe
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("tools")
    ap.add_argument("--bwa", action="store_true")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    a = ap.parse_args()
    prerequisites()
    tools = os.path.abspath(os.path.expanduser(a.tools))
    for d in ("src", "build", "logs"):
        os.makedirs(os.path.join(tools, d), exist_ok=True)
    lock_path = os.path.join(tools, "tools.lock.json")
    lock = {}
    if os.path.exists(lock_path):
        with open(lock_path) as f:
            lock = json.load(f)
    res = {"samtools": build_htslib_tool(tools, "samtools", lock, a.jobs),
           "bcftools": build_htslib_tool(tools, "bcftools", lock, a.jobs),
           "bcftools_gsq": build_bcftools_gsq(tools, lock, a.jobs)}
    mm = build_minimap2(tools, lock, a.jobs)
    # ht3: the 3.3 benchmarks' tie report; ht4: the same bits plus the footprints of 4.1's vanish rule;
    # ht5 (5.1): ht4's report and where each chaining pass's ties lie (align/minimap2-sr/6)
    res["minimap2"], res["minimap2_ht3"], res["minimap2_ht"], res["minimap2_ht5"] = mm["stock"], mm["ht3"], mm["ht4"], mm["ht5"]
    link = os.path.join(tools, "local", "bin", "minimap2")     # B28 identity: B20_TOOLS/bin/minimap2 is stock
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(os.path.relpath(mm["stock"], os.path.dirname(link)), link)
    res["wgsim"] = build_wgsim(tools, lock)
    if a.bwa:
        bw = build_bwa(tools, lock, a.jobs)
        res["bwa"], res["bwa_nk1"] = bw["stock"], bw["nk1"]
    res["bcftools_liftover"], res["bcftools_plugins"], lift_notes = build_bcftools_liftover(tools, lock, a.jobs)
    for n in lift_notes:
        log("note:", n)
    versions = {"samtools": version([res["samtools"], "--version"]), "bcftools": version([res["bcftools"], "--version"]),
                "bcftools_gsq": version([res["bcftools_gsq"], "--version"]),
                "minimap2": version([res["minimap2"], "--version"]), "minimap2_ht3": version([res["minimap2_ht3"], "--version"]),
                "minimap2_ht": version([res["minimap2_ht"], "--version"]), "minimap2_ht5": version([res["minimap2_ht5"], "--version"])}
    if res["bcftools_liftover"]:
        q = subprocess.run([res["bcftools_liftover"], "+liftover", "--version"], capture_output=True, text=True,
                           env=dict(os.environ, BCFTOOLS_PLUGINS=res["bcftools_plugins"]))
        versions["bcftools_liftover"] = "; ".join(x.strip() for x in (q.stdout + q.stderr).splitlines() if x.strip())[:300]
    versions["bcftools_liftover_notes"] = lift_notes
    if "1.21-gsq-b1" not in versions["bcftools_gsq"]:
        raise SystemExit("the batch build of bcftools prints %r, not 1.21-gsq-b1" % versions["bcftools_gsq"])
    if not versions["minimap2_ht3"].endswith("gsq-ht3"):
        raise SystemExit("the ht3 build prints %r, not a gsq-ht3 version" % versions["minimap2_ht3"])
    if not versions["minimap2_ht"].endswith("gsq-ht4"):
        raise SystemExit("the ht4 build prints %r, not a gsq-ht4 version" % versions["minimap2_ht"])
    if not versions["minimap2_ht5"].endswith("gsq-ht5"):
        raise SystemExit("the ht5 build prints %r, not a gsq-ht5 version" % versions["minimap2_ht5"])
    # the tie report's harnesses on both builds: every known order-dependent decision flagged in both
    # orders; on ht4 also the footprint harnesses (a removal that changes a chain is flagged)
    p = None
    for fl in ("ht3", "ht4", "ht5"):
        hj = os.path.join(tools, "logs", "harness_%s.json" % fl)
        q = subprocess.run([sys.executable, "-I", os.path.join(BENCH, "minimap2_ht", "harness", "run_harnesses.py"),
                            os.path.dirname(mm[fl]), "--json", hj], capture_output=True, text=True)
        versions["%s_harnesses" % fl] = "all flagged in both orders" if q.returncode == 0 else "FAILED (see %s)" % hj
        p = q if q.returncode else (p or q)
    out = {"programs": res, "versions": versions, "lock": lock_path}
    with open(os.path.join(tools, "tools.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    if p.returncode:
        raise SystemExit("the tie-report harnesses failed: do not use these builds for reuse")


if __name__ == "__main__":
    main()
