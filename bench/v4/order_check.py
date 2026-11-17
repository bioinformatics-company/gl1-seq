"""5.11.18: the comparison of the lift-over arms' calls, checked on a campaign's own files (GO.md N2).

    python3 -I bench/v4/order_check.py WORK ENGINE
    python3 -I bench/v4/order_check.py /data/gsq/v61 ~/gsq/gl1seq/gl1-seq-5.11.13/engine/target/release/gl1seq

For every update run under WORK whose full recomputation's calls (full.vcf) are still there, and for
every lift-over arm's calls beside them (CrossMap and BCFtools/liftover, as written and normalised):
how many of the arm's records are out of the order compare-vcf walks (evaluate.order_as), and what
compare-vcf says on the copy that order gives. A line ends in "compared" when the comparison ran.
The copies go to a temporary folder and are removed; nothing under WORK is written."""
import glob
import json
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as EV  # noqa: E402

ARMS = ("crossmap_vcf", "crossmap_vcf_norm", "bcftools_liftover", "bcftools_liftover_norm")


def check(work: str, engine: str) -> int:
    """Prints one line per arm's calls; returns how many comparisons did not run."""
    failed = seen = 0
    for full in sorted(glob.glob(os.path.join(work, "*", "*", "full.vcf"))):
        W = os.path.dirname(full)
        run = os.path.relpath(W, work)
        for arm in ARMS:
            vcf = os.path.join(W, arm + ".vcf")
            if not os.path.exists(vcf):
                continue
            seen += 1
            with tempfile.TemporaryDirectory(prefix="gsq-order-") as t:
                o = EV.order_as(full, vcf, os.path.join(t, "copy.vcf"))
                rep = os.path.join(t, "compare.json")
                p = subprocess.run([engine, "compare-vcf", "--a", full, "--b", o["path"], "--report", rep],
                                   capture_output=True, text=True)
                head = "%-34s %-24s %9d records, %7d out of order%s" % (
                    run, arm, o["records"], o["out_of_order"], " (ordered copy)" if o["reordered"] else "")
                if p.returncode in (0, 3) and os.path.exists(rep):
                    with open(rep) as f:
                        r = json.load(f)
                    print("%s; compare-vcf: %s of %s records, every field equal: %s; compared"
                          % (head, r.get("records_b"), r.get("records_a"), r.get("bodies_equal")), flush=True)
                else:
                    failed += 1
                    print("%s; compare-vcf exit %d: %s" % (head, p.returncode, (p.stderr or "").strip()[-200:]), flush=True)
    if not seen:
        print("no lift-over arm's calls beside a full.vcf under %s" % work)
    return failed


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    work, engine = os.path.expanduser(sys.argv[1]), os.path.expanduser(sys.argv[2])
    if not os.path.isdir(work):
        raise SystemExit("no folder %s" % work)
    if not os.access(engine, os.X_OK):
        raise SystemExit("no engine %s" % engine)
    sys.exit(1 if check(work, engine) else 0)


if __name__ == "__main__":
    main()
