// mm_pair (pe.c) with two equal-dp_max secondaries of mate 1 starting at the same position (equal
// sort keys, so their order is the coordinate-hash order from mm_hit_sort) but ending differently.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "mmpriv.h"
static void mk(mm_reg1_t *r, int dp, int score, int qs, int qe, int rs, int re, char tag)
{
	memset(r, 0, sizeof(*r));
	r->score = r->score0 = score; r->qs = qs; r->qe = qe; r->rid = 0; r->rs = rs; r->re = re;
	r->cnt = 5; r->mlen = tag; r->hash = (uint32_t)tag * 2654435761u; r->parent = -1; r->mapq = 30;
	r->p = (mm_extra_t*)calloc(1, sizeof(mm_extra_t)); r->p->dp_max = dp;
}
static void run(const char *label, int swap)
{
	int n_regs[2] = {3, 1}, qlens[2] = {150, 150}, s, i;
	mm_reg1_t *regs[2];
	regs[0] = (mm_reg1_t*)calloc(3, sizeof(mm_reg1_t)); regs[1] = (mm_reg1_t*)calloc(1, sizeof(mm_reg1_t));
	mk(&regs[0][0], 120, 100, 0, 150, 1000000, 1000150, 'P');          // mate 1 primary, far away
	mk(&regs[0][swap? 2 : 1], 100, 60, 0, 100, 20000, 20100, 'A');     // mate 1 secondary, ends at 20100
	mk(&regs[0][swap? 1 : 2], 100, 60, 0, 150, 20000, 20150, 'B');     // mate 1 secondary, same start, ends at 20150
	mk(&regs[1][0], 120, 100, 0, 150, 20610, 20760, 'R');              // mate 2 primary
	mm_ht_flag = 0;
	for (s = 0; s < 2; ++s) { mm_set_parent(0, 0.5f, 1<<30, n_regs[s], regs[s], 12, 0, 0.15f); mm_set_sam_pri(n_regs[s], regs[s]); }
	mm_pair(0, 500, 33, 12, 2, qlens, n_regs, regs);
	printf("%s:", label);
	for (s = 0; s < 2; ++s) for (i = 0; i < n_regs[s]; ++i) {
		mm_reg1_t *r = &regs[s][i];
		printf(" %c%s%s", (char)r->mlen, r->id == r->parent? "(pri)" : "", r->proper_frag? "(proper)" : "");
	}
	printf("   ht=%u\n", mm_ht_flag);
}
int main(void) { run("mate-1 order P,A,B", 0); run("mate-1 order P,B,A", 1); return 0; }
