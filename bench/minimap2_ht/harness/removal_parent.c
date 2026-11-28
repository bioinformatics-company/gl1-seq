// ht4 (4.1): mm_select_sub_multi (pe.c) reads r[parent] after in-place compaction, so removing a
// candidate the original run dropped (a chain of anchors an update removes) changes which slot a
// later child reads as its parent, and so whether that child is kept. Run with and without the
// dropped candidate S1; bit 16384 must be set in the run that has it.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "mmpriv.h"

static void mk(mm_reg1_t *r, int score, int qs, int qe, int rid, int rs, char tag)
{
	memset(r, 0, sizeof(*r));
	r->score = r->score0 = score; r->qs = qs; r->qe = qe; r->rid = rid; r->rs = rs; r->re = rs + (qe - qs);
	r->cnt = 5; r->hash = (uint32_t)tag; r->parent = -1;
}

static void run(const char *label, int with_s1)
{
	mm_reg1_t r[5];
	int qlens[2] = {150, 150}, n = 0, i;
	mk(&r[n++], 140,   0, 150, 0, 10000, 'P');            // P0: mate-1 chain
	if (with_s1) mk(&r[n++], 69, 0, 150, 0, 50000, 'S');  // S1: child of P0, dropped (69 < 0.5*140): the removed chain
	mk(&r[n++],  68, 150, 300, 0, 30000, 'Q');            // P2: mate-2 chain, second primary
	mk(&r[n++],  25, 150, 300, 0, 30200, 'A');            // A: child of P2, close to it -> kept (>= 0.2*68)
	mk(&r[n++],  25, 150, 300, 0, 90000, 'B');            // B: child of P2, far -> dropped against P2 (25 < 34, 25+42 < 68)
	mm_ht_flag = 0; mm_set_parent(0, 0.5f, 1<<30, n, r, 2*2+8, 0, 0.15f);
	mm_select_sub_multi(0, 0.5f, 0.2f, 0.7f, 500, 42, 20, 2, qlens, &n, r);
	printf("%s: kept", label);
	for (i = 0; i < n; ++i) if ((char)r[i].hash != 'S') printf(" %c", (char)r[i].hash);
	printf(" ht=%u\n", mm_ht_flag);
}

int main(void)
{
	run("with S1   ", 1);
	run("without S1", 0);
	return 0;
}
