"""CrossMap's BAM lift-over as a stream: BAM in (a path ending in .bam, such as a link to /dev/stdin),
BAM out on standard output (bench/v4/arms.py, arm_crossmap_bam).

  python -I crossmap_stream.py CHAIN IN.bam INSERT_MEAN INSERT_SD FOLD [--sys-path DIR]

This calls the function CrossMap's own `bam` command calls (cmmodule.mapbam.crossmap_bam_file, no
tags appended, chromosome names as is) with the same arguments. The command itself cannot write
BAM to standard output usefully: it prints messages there too, before and after the records. Here
those messages go to standard error. One process lifts one chunk of the old BAM; the arm runs as
many chunks at a time as the machine has threads (CrossMap itself is single-threaded).
"""
import sys


def main() -> int:
    a = sys.argv[1:]
    if "--sys-path" in a:
        i = a.index("--sys-path")
        sys.path.insert(0, a[i + 1])
        del a[i:i + 2]
    if len(a) != 5:
        sys.stderr.write(__doc__)
        return 2
    chain, inp, mean, sd, fold = a[0], a[1], float(a[2]), float(a[3]), float(a[4])
    sys.stdout.flush()
    sys.stdout = sys.stderr          # the records go to file descriptor 1 through htslib; messages here
    from cmmodule.utils import read_chain_file
    from cmmodule.mapbam import crossmap_bam_file
    mapping, target_sizes, _ = read_chain_file(chain)
    crossmap_bam_file(mapping=mapping, chainfile=chain, infile=inp, outfile_prefix=None, chrom_size=target_sizes,
                      IS_size=mean, IS_std=sd, fold=fold, addtag=False, cstyle="a")
    return 0


if __name__ == "__main__":
    sys.exit(main())
