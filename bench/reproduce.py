"""Reproduce the read-reuse results from public inputs: fetch, check, rerun, compare.

The fourth review asked for independent reproduction. This script is the entry point for it:

  python3 -I bench/reproduce.py fetch DIR
      every pinned input of results/data_manifest.json, each fetched from its GitHub repository
      (nf-core/test-datasets, CrossMap) into its own new directory under DIR and refused unless its
      SHA-256 is the manifest's; writes DIR/env.sh with the variables the benchmarks read.
  python3 -I bench/reproduce.py tools
      the versions of the outside programs (minimap2, wgsim, pysam with samtools and bcftools,
      CrossMap): the declared semantics name minimap2's short-read preset, and timings depend on them.
  python3 -I bench/reproduce.py quick [WORK]
      the unit tests, then B24 and B25 on the real read sets (NA12878, NA19401; minutes) and, when
      B27_MM2_HT names minimap2 built with bench/minimap2_ht/minimap2-2.28-gsq-ht2.patch (the report
      the recorded B27 results were made with; ht3 flags more pairs, so its counts differ by design),
      B27 on its real read sets (those two and HG00349, HG00350, HG00351, HG00358), and a comparison with the recorded results: every decision count, every difference count (all
      zero) and every exactness flag of the recorded real-read tests must be present and equal (a
      missing test or field fails, and so does an empty comparison or a failing unit test); times
      are reported, not compared.
  python3 -I bench/reproduce.py compare NEW.json RECORDED.json
      the same comparison for any rerun benchmark (exit status 0 only when every exact field of
      RECORDED.json is in NEW.json with the same value) (the full tier: b20_reads.py, b20_timing.py,
      b23_liftover.py, b24_heldout.py, b25_assembly.py, b22_replay.py; hours, 8 GB of memory).

Downloads are untrusted data: each lands in a new directory, nothing is executed from it, and the
benchmarks read it with `python3 -I`. Outside programs are not dependencies of gl1-seq; install
minimap2 2.28, wgsim and pysam 0.24.1 (with its bundled samtools and bcftools 1.24) and point B20_TOOLS
(bin/minimap2, bin/wgsim) and B20_PYSAM (a directory holding pysam) at them.
"""
import hashlib
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(HERE, "results")
sys.path.insert(0, HERE)

# the environment variable each pinned file feeds, and where under DIR it goes
ENV_OF = {"CHR21": ("CHR21_FILE", "chr21"), "CHR22": ("CHR22_FILE", "chr22"), "GNOMAD21": ("GNOMAD21_FILE", "gnomad"),
          "B24_REAL/NA12878": ("B24_REAL", "real"), "B24_REAL/NA19401": ("B24_REAL", "real")}
# exact fields compared between a rerun and the recorded results (any key with these names, anywhere)
EXACT = ("pairs", "pairs_reused", "pairs_remapped", "reused_pairs_differing_from_full_remap",
         "remapped_pairs_differing_from_full_remap", "pairs_whose_alignment_changed", "merged_equals_full_every_field",
         "lines_differing_every_field", "lines_differing_without_z_scores", "records_full", "records_kept",
         "records_recomputed", "regions", "region_bases", "reused_pairs_whose_translation_was_refused",
         "tied_pairs_whose_translation_would_differ", "tied_pairs_forced", "block_set", "pairs_moved",
         "moved_pairs_differing_from_full_remap", "pairs_allowed_by_kmers", "pairs_blocked_by_kmers", "tied_pairs",
         "tied_pairs_hash_only", "not_unique_pairs", "allowed_pairs_differing", "every_differing_pair_reported_a_tie",
         "differing_pairs_without_a_hash_tie", "identical_without_ht")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git_fetch(repo, branch, commit, path, out_dir):
    """One file of a GitHub repository at a pinned commit (else the branch head) into out_dir, a new
    directory; nothing in it is executed."""
    os.makedirs(out_dir, exist_ok=False)
    tmp = tempfile.mkdtemp(prefix=".clone.", dir=out_dir)
    try:
        if commit:
            subprocess.run(["git", "init", "-q", tmp], check=True)
            subprocess.run(["git", "-C", tmp, "remote", "add", "origin", repo], check=True)
            subprocess.run(["git", "-C", tmp, "fetch", "-q", "--filter=blob:none", "--depth", "1", "origin", commit],
                           check=True)
            ref = "FETCH_HEAD"
        else:
            subprocess.run(["git", "clone", "-q", "--filter=blob:none", "--no-checkout", "--depth", "1", "--single-branch",
                            "-b", branch, repo, tmp], check=True)
            ref = "HEAD"
        dst = os.path.join(out_dir, os.path.basename(path))
        with open(dst, "wb") as f:
            subprocess.run(["git", "-C", tmp, "show", "%s:%s" % (ref, path)], check=True, stdout=f)
        rev = subprocess.run(["git", "-C", tmp, "rev-parse", ref], check=True, capture_output=True, text=True).stdout
        return dst, rev.strip()
    finally:
        subprocess.run(["rm", "-rf", tmp], check=True)


def fetch(base):
    with open(os.path.join(RESULTS, "data_manifest.json")) as f:
        rows = json.load(f)["files"]
    os.makedirs(base, exist_ok=True)
    env, lists = {}, {}
    for k, r in enumerate(rows):
        if not r.get("repository"):
            print("skip (no public source recorded):", r["file"])
            continue
        out_dir = os.path.join(base, "%02d_%s" % (k, r["file"].replace("/", "_")))
        if os.path.exists(out_dir):
            dst = os.path.join(out_dir, os.path.basename(r["path"]))
        else:
            dst, rev = git_fetch(r["repository"], r["branch"], r.get("commit"), r["path"], out_dir)
            print("fetched", r["file"], rev[:12], flush=True)
        got = sha256(dst)
        if got != r["sha256"]:
            raise SystemExit("%s: SHA-256 %s, the manifest says %s (fetched from %s %s)"
                             % (r["file"], got, r["sha256"], r["repository"], r.get("commit") or r["branch"]))
        var = r["variable"]
        if var.startswith(("B27_1KG/", "B27_SYN_NORMAL/", "B27_SYN_TUMOR/")):
            lists.setdefault(var.split("/")[0], []).append((var, dst))
        elif var.startswith("B24_REAL/"):
            env["B24_REAL"] = out_dir                     # both BAMs must share a directory: link them
            real = os.path.join(base, "real")
            os.makedirs(real, exist_ok=True)
            link = os.path.join(real, os.path.basename(dst))
            if not os.path.exists(link):
                os.symlink(dst, link)
            env["B24_REAL"] = real
        elif var in ("CHR21", "CHR22", "GNOMAD21"):
            env["GSQ_" + var] = dst
        else:
            env[var] = dst
    for k, items in lists.items():                     # colon-separated, in the manifest's order
        env[k] = ":".join(dst for _, dst in sorted(items))
    with open(os.path.join(base, "env.sh"), "w") as f:
        for k, v in sorted(env.items()):
            f.write("export %s=%s\n" % (k, v))
    print("all inputs match the manifest; source %s" % os.path.join(base, "env.sh"))


def tools():
    out = {}
    t = os.environ.get("B20_TOOLS", "")
    for name, args in (("minimap2", ["--version"]), ("wgsim", [])):
        exe = os.path.join(t, "bin", name)
        if os.path.exists(exe):
            p = subprocess.run([exe] + args, capture_output=True, text=True)
            txt = (p.stdout + p.stderr).strip().splitlines()
            out[name] = next((x for x in txt if "ersion" in x or x[:1].isdigit()), txt[0] if txt else "")
        else:
            out[name] = None
    ht = os.environ.get("B27_MM2_HT")
    if ht and os.path.exists(ht):
        out["minimap2 with the tie report (B27_MM2_HT)"] = subprocess.run([ht, "--version"], capture_output=True,
                                                                          text=True).stdout.strip()
    py = os.environ.get("B20_PYSAM")
    if py:
        # pysam exports __version__ and __samtools_version__; the bcftools version is in pysam.version
        code = ("from pysam import version as v; print(v.__version__, getattr(v, '__samtools_version__', '?'), "
                "getattr(v, '__bcftools_version__', '?'))")
        p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                           env=dict(os.environ, PYTHONPATH=py))
        out["pysam (samtools, bcftools)"] = p.stdout.strip() or p.stderr.strip()[-200:]
    cm = os.environ.get("B19_CROSSMAP_PY")
    if cm:
        p = subprocess.run([sys.executable, "-c", "import importlib.metadata as m; print(m.version('CrossMap'))"],
                           capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=cm))
        out["CrossMap"] = p.stdout.strip()
    print(json.dumps(out, indent=1))
    return out


def walk(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from walk(v, path + "/" + str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from walk(v, path + "/%d" % i)
    else:
        yield path, x


def compare(new, old, only=None):
    """Every exact field of the recorded results `old` (restricted to paths that contain one of
    `only`) must be in `new` with the same value: a missing case or field is a failure, not a
    skip, and so is a comparison with no field at all."""
    a = dict(walk(new))
    b = dict(walk(old))
    expected = [p for p in b if p.rsplit("/", 1)[-1] in EXACT and (not only or any(o in p for o in only))]
    same, diff, missing = 0, [], []
    for p in expected:
        if p not in a:
            missing.append(p)
        elif a[p] == b[p]:
            same += 1
        else:
            diff.append((p, a[p], b[p]))
    return {"fields_expected": len(expected), "fields_equal": same, "fields_differing": diff,
            "fields_missing": len(missing), "missing_examples": missing[:20],
            "reproduced": bool(expected) and not diff and not missing}


def quick(work):
    os.makedirs(work, exist_ok=True)
    env = dict(os.environ, B19_WORK=work, B24_ONLY_REAL="1", B24_SKIP_B20_ABLATION="1", B25_ONLY_REAL="1",
               B24_OUT="reproduce_b24", B25_OUT="reproduce_b25")
    print("unit tests ...", flush=True)
    t = subprocess.run([sys.executable, "-m", "unittest", "discover", "-s", os.path.join(ROOT, "tests")],
                       cwd=ROOT, capture_output=True, text=True)
    last = (t.stderr.strip().splitlines() or ["(no output)"])[-1]
    print(last, flush=True)
    report = {"unit_tests": last, "unit_tests_passed": t.returncode == 0}
    runs = [("b24_heldout.py", "reproduce_b24", "b24_heldout", ("NA12878", "NA19401")),
            ("b25_assembly.py", "reproduce_b25", "b25_assembly", ("NA12878", "NA19401"))]
    if os.environ.get("B27_MM2_HT"):                   # minimap2 built with bench/minimap2_ht
        env.update(B27_ONLY_REAL="1", B27_OUT="reproduce_b27")
        runs.append(("b27_ties.py", "reproduce_b27", "b27_ties", ("NA12878", "NA19401", "HG00349", "HG00350", "HG00351",
                                                                  "HG00358")))
    else:
        report["b27_ties.py"] = "skipped: set B27_MM2_HT to minimap2 built with bench/minimap2_ht"
    for script, out, recorded, sets in runs:
        print(script, "on the real read sets ...", flush=True)
        p = subprocess.run([sys.executable, "-I", os.path.join(HERE, script)], env=env, cwd=HERE)
        if p.returncode:
            report[script] = "failed"
            continue
        with open(os.path.join(RESULTS, out + ".json")) as f:
            new = json.load(f)
        with open(os.path.join(RESULTS, recorded + ".json")) as f:
            old = json.load(f)
        report[script] = compare(new, old, only=sets)
        print(json.dumps(report[script])[:2000], flush=True)
    with open(os.path.join(RESULTS, "reproduce_quick.json"), "w") as f:
        json.dump(report, f, indent=1)
    bad = [k for k, v in report.items() if isinstance(v, dict) and not v["reproduced"]] + \
          [k for k, v in report.items() if v == "failed"] + ([] if report["unit_tests_passed"] else ["unit tests"])
    print("reproduced" if not bad else "differences in: " + ", ".join(bad))
    return not bad


def main():
    cmd = sys.argv[1:2]
    if cmd == ["fetch"]:
        fetch(sys.argv[2])
    elif cmd == ["tools"]:
        tools()
    elif cmd == ["quick"]:
        sys.exit(0 if quick(sys.argv[2] if len(sys.argv) > 2 else os.path.join(tempfile.gettempdir(), "gsq_repro"))
                 else 1)
    elif cmd == ["compare"]:
        with open(sys.argv[2]) as f:
            new = json.load(f)
        with open(sys.argv[3]) as f:
            old = json.load(f)
        r = compare(new, old)
        print(json.dumps(r, indent=1))
        sys.exit(0 if r["reproduced"] else 1)
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main()
