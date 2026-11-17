"""5.11.18: a lift-over arm's calls in the order compare-vcf walks them (evaluate.order_as), for the
campaign's comparison with full recomputation's calls. It runs in a process of its own, because a
whole genome's calls are held in memory to be ordered and the campaign's own process should not keep
that memory for the days after; what it did goes to REPORT (with "path": the file to compare, the
arm's own when it was already in order, else COPY).

    python3 -I bench/v4/order_calls.py FULL_VCF ARM_VCF COPY REPORT
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as EV  # noqa: E402


def main() -> None:
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    full, vcf, copy, rep = sys.argv[1:]
    r = EV.order_as(full, vcf, copy)
    with open(rep + ".tmp", "w") as f:
        json.dump(r, f, indent=1)
    os.replace(rep + ".tmp", rep)
    print("%d records, %d out of order%s" % (r["records"], r["out_of_order"], "; ordered copy " + copy if r["reordered"] else ""))


if __name__ == "__main__":
    main()
