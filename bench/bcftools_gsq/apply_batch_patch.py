"""Make bcftools 1.21's mpileup call every region of a regions file (-R) as a new process calls it
(gsq-b1), so that tiles can be called many to a process with exactly the records each tile gets
when called alone (call/bcftools-mpileup/5).

Why: mpileup keeps one bcf_call_t for the whole run. bcf_call_combine returns before computing the
bias z-scores (RPBZ, MQBZ, BQBZ, MQSBZ, SCBZ, VDB, SGB) at a site without an alternate allele, and
for an indel it never computes BQBZ and MQSBZ, yet bcf_call2bcf prints both. An indel record
therefore carries the BQBZ and MQSBZ of the last earlier site that had an alternate allele, in this
run. Called alone, a tile starts from the zeroed state of a new process, so an indel before the
tile's first such site prints BQBZ=0 and MQSBZ=0; called after other regions, it prints the previous
region's values. On the chr21 stand-in, 4 of about 1,250 tiles differed this way, and with those
two fields set aside about 3,200 tiles were identical (bench/bcftools_gsq/README.md). And a column
of more than 255 bases is sampled (htslib errmod_cal, ks_shuffle) with hts_drand48, seeded once when
mpileup starts: a region called after others draws where they stopped.

The patch resets those scalars to their initial value (zero: the configuration is zeroed when
mpileup starts) and seeds hts_drand48 again with mpileup's seed (0, or --seed) before each region,
and sets the version to 1.21-gsq-b1. Nothing else changes:
called one region per process, the output is byte for byte bcftools 1.21's, and called several
regions per process, each region's records are the records it gets alone (checked on real data in
every original analysis of a campaign, against tiles called alone with stock bcftools). The stale values themselves
are left as bcftools prints them (they are bcftools' output, and fixing them would change it).

Usage: python3 -I apply_batch_patch.py SOURCE_DIR (a pristine bcftools-1.21 tree; edits it in place).
"""
import os
import sys

B = sys.argv[1]


def edit(fn, old, new, count=1):
    p = os.path.join(B, fn)
    with open(p) as f:
        s = f.read()
    if s.count(old) != count:
        raise SystemExit("%s: expected %d occurrence(s) of %r, found %d: not a pristine bcftools 1.21 tree"
                         % (fn, count, old[:70], s.count(old)))
    s = s.replace(old, new)
    with open(p, "w") as f:
        f.write(s)


edit("Makefile", "PACKAGE_VERSION = 1.21\n", "PACKAGE_VERSION = 1.21-gsq-b1\n")
vh = os.path.join(B, "version.h")
if os.path.exists(vh):
    os.remove(vh)          # the release's version.h says 1.21; make writes it again from the Makefile

edit("mpileup.c", "static int mpileup_reg(mplp_conf_t *conf, uint32_t beg, uint32_t end)\n{",
     """// gsq-b1: the state a new process calls its first region from. bcf_call_combine leaves these
// scalars as they were at a site without an alternate allele, and an indel record prints BQBZ and
// MQSBZ without computing them, so a region would otherwise inherit the previous region's values;
// and errmod_cal (htslib) samples a column of more than 255 bases with hts_drand48, whose state
// main() seeds once (hts_srand48(0), or --seed), so a region would otherwise draw where the
// previous region stopped.
static long gsq_seed = 0;
static void gsq_reset_call_state(bcf_call_t *bc)
{
    bc->vdb = 0;
    bc->mwu_pos = bc->mwu_mq = bc->mwu_bq = bc->mwu_mqs = bc->mwu_sc = 0;
    bc->nm[0] = bc->nm[1] = 0;
    bc->seg_bias = 0;
    bc->strand_bias = 0;
    hts_srand48(gsq_seed);
}

static int mpileup_reg(mplp_conf_t *conf, uint32_t beg, uint32_t end)
{""")

edit("mpileup.c", """            ret = mpileup_reg(conf,conf->reg_itr->beg,conf->reg_itr->end);
            if ( ret<0 ) break;
        }
        while ( regitr_loop(conf->reg_itr) );""",
     """            gsq_reset_call_state(&conf->bc);    // gsq-b1: each region as if alone
            ret = mpileup_reg(conf,conf->reg_itr->beg,conf->reg_itr->end);
            if ( ret<0 ) break;
        }
        while ( regitr_loop(conf->reg_itr) );""")
edit("mpileup.c", "        case 13: hts_srand48(atoi(optarg)); break;",
     "        case 13: gsq_seed = atoi(optarg); hts_srand48(gsq_seed); break;   // gsq-b1: kept for every region")
print("bcftools source patched: gsq-b1 (each region of -R called from a new process's state)")
