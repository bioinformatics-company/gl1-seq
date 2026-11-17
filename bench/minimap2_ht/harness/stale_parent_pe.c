// Demonstrates that mm_select_sub_multi (pe.c) reads r[parent] after in-place compaction,
// so a secondary's fate depends on the order of two equal-score siblings (hash order).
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

static void run(const char *label, int swap)
{
	mm_reg1_t r[5];
	int qlens[2] = {150, 150}, n = 5, i;
	mk(&r[0], 140,   0, 150, 0, 10000, 'P');  // P0: mate-1 chain
	mk(&r[1],  69,   0, 150, 0, 50000, 'S');  // S1: child of P0, dropped (69 < 0.5*140)
	mk(&r[2],  68, 150, 300, 0, 30000, 'Q');  // P2: mate-2 chain, second primary
	mk(&r[swap? 4 : 3], 25, 150, 300, 0, 30200, 'A'); // A: child of P2, close to it -> kept (>= 0.2*68)
	mk(&r[swap? 3 : 4], 25, 150, 300, 0, 90000, 'B'); // B: child of P2, far -> dropped against P2 (25 < 34, 25+42 < 68)
	mm_ht_flag = 0; mm_set_parent(0, 0.5f, 1<<30, n, r, 2*2+8, 0, 0.15f);
	printf("%s parents:", label);
	for (i = 0; i < n; ++i) printf(" %c->%d", (char)r[i].hash, r[i].parent);
	mm_select_sub_multi(0, 0.5f, 0.2f, 0.7f, 500, 42, 20, 2, qlens, &n, r);
	printf("   kept:");
	for (i = 0; i < n; ++i) printf(" %c", (char)r[i].hash);
	printf("   ht=%u\n", mm_ht_flag);
}

int main(void)
{
	run("order A,B", 0);
	run("order B,A", 1);
	return 0;
}
