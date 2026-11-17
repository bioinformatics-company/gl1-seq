"""Make BWA-MEM 0.7.19's tie-breaking independent of a read's place in the input (gsq-nk1).

bwa mem breaks ties among alignments of equal score with hash_64(id + i), and among pairs of equal
score with hash_64(y ^ id << 8), where id is the read's (pair's) ordinal in the input stream
(bwamem.c mem_mark_primary_se; bwamem_pair.c mem_pair). Re-mapping a subset of the reads gives them
other ordinals, so a re-mapped read can be placed differently from where mapping every read would
place it, with no change of reference at all (B29). This patch keys both on a 64-bit FNV-1a hash
of the read name instead (the first mate's name for a pair), and changes nothing else; the version
becomes 0.7.19-r1273-gsq-nk1. Insert-size statistics, which bwa mem estimates from each batch of
reads, are the other dependence between reads: fix them with -I.
Usage: python3 apply_nk_patch.py SOURCE_DIR (a pristine bwa 0.7.19 tree; edited in place)."""
import os
import sys

B = sys.argv[1]


def edit(fn, old, new, count=1):
    p = os.path.join(B, fn)
    with open(p) as f:
        s = f.read()
    assert s.count(old) == count, (fn, old[:60], s.count(old))
    with open(p, "w") as f:
        f.write(s.replace(old, new))


edit("main.c", '#define PACKAGE_VERSION "0.7.19-r1273"', '#define PACKAGE_VERSION "0.7.19-r1273-gsq-nk1"')
edit("bwamem.c", """static void worker2(void *data, long i, int tid)
{""", """static inline int64_t gsq_name_id(const char *s) // gsq-nk1: a read's identity for tie-breaking, from its name
{
	uint64_t h = 1469598103934665603ULL;
	for (; *s; ++s) h = (h ^ (uint8_t)*s) * 1099511628211ULL;
	return (int64_t)(h >> 9); // room for the shifts mem_sam_pe and mem_pair apply
}

static void worker2(void *data, long i, int tid)
{""")
edit("bwamem.c", """		mem_mark_primary_se(w->opt, w->regs[i].n, w->regs[i].a, w->n_processed + i);""",
     """		mem_mark_primary_se(w->opt, w->regs[i].n, w->regs[i].a, gsq_name_id(w->seqs[i].name)); // gsq-nk1""")
edit("bwamem.c", """		mem_sam_pe(w->opt, w->bns, w->pac, w->pes, (w->n_processed>>1) + i, &w->seqs[i<<1], &w->regs[i<<1]);""",
     """		mem_sam_pe(w->opt, w->bns, w->pac, w->pes, gsq_name_id(w->seqs[i<<1].name), &w->seqs[i<<1], &w->regs[i<<1]); // gsq-nk1""")
print("patched", B)
