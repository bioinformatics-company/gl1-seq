// Post-alignment variant: mm_select_sub (hit.c) after mm_set_parent, regs sorted by dp_max.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "mmpriv.h"
static void mk(mm_reg1_t *r, int dp, int score, int qs, int qe, int rs, char tag)
{
	memset(r, 0, sizeof(*r));
	r->score = r->score0 = score; r->qs = qs; r->qe = qe; r->rid = 0; r->rs = rs; r->re = rs + (qe - qs);
	r->cnt = 5; r->hash = (uint32_t)tag; r->parent = -1;
	r->p = (mm_extra_t*)calloc(1, sizeof(mm_extra_t)); r->p->dp_max = dp; r->p->capacity = 0;
}
static void run(const char *label, int swap)
{
	mm_reg1_t r[5]; int n = 5, i;
	mk(&r[0], 140, 140,   0, 100, 10000, 'P');  // primary, read part [0,100)
	mk(&r[1], 120,  40,   0, 100, 50000, 'S');  // child of P, dropped (40 < 70, 82 < 140)
	mk(&r[2], 110, 100, 100, 150, 20000, 'Q');  // second primary, read part [100,150)
	mk(&r[swap? 4 : 3], 90, 50, 100, 150, 30000, 'A'); // child of Q, kept (50 >= 0.5*100)
	mk(&r[swap? 3 : 4], 90, 45, 100, 150, 40000, 'B'); // child of Q, dropped against Q (45 < 50, 87 < 100)
	mm_ht_flag = 0;
	mm_set_parent(0, 0.5f, 1<<30, n, r, 2*2+8, 0, 0.15f);
	printf("%s parents:", label);
	for (i = 0; i < n; ++i) printf(" %c->%d", (char)r[i].hash, r[i].parent);
	mm_select_sub(0, 0.5f, 42, 20, 0, 80, &n, r);
	printf("   kept:");
	for (i = 0; i < n; ++i) printf(" %c", (char)r[i].hash);
	printf("   ht=%u\n", mm_ht_flag);
}
int main(void) { run("order A,B", 0); run("order B,A", 1); return 0; }
