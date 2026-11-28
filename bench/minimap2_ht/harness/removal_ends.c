// mg_lchain_dp with anchors an update removes (4.1, align/minimap2-sr/4): L1 holds two chain ends of
// equal score that share a prefix (as in backtrack_order.c), L2 is filler, and L3 is a cluster of
// anchors at another locus, which the new run no longer has. Above 64 chain ends the in-place radix
// sort orders ends of equal score by the whole array, so removing L3 can reorder L1's tied ends and
// change its chains. Prints every case where L1's chains differ with and without L3, with the
// report bits of the run that has L3: bit 32768 must be set in each (tied ends sharing an anchor).
// Then the control: L1's two tied ends on separate paths never change, whatever is removed, and bit
// 32768 stays clear.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "mmpriv.h"
#include "kalloc.h"

static int add(mm128_t *a, int n, int64_t base, int q, int r) {
	a[n].x = (uint64_t)(base + r); a[n].y = (uint64_t)21 << 32 | (uint32_t)q; return n + 1;
}
static int cmp(const void *p, const void *q) {
	const mm128_t *x = p, *y = q; return x->x < y->x? -1 : x->x > y->x? 1 : 0;
}
static int build(mm128_t *a, int shared, int with_l3, int64_t b1, int64_t b2, int64_t b3, int nf, int step, int n3, int s3) {
	int n = 0, q;
	if (shared) {
		for (q = 0; q <= 100; q += 10) n = add(a, n, b1, q, q);       // shared prefix, diagonal 0
		n = add(a, n, b1, 130, 130); n = add(a, n, b1, 160, 160);      // branch A: a1, e1
		n = add(a, n, b1, 130, 190); n = add(a, n, b1, 160, 220); n = add(a, n, b1, 173, 233); // branch B: b1, b2, e2
	} else { // two chains of the same shape on separate paths (1,000 bp apart: never in one window)
		for (q = 0; q <= 160; q += 10) n = add(a, n, b1, q, q);
		for (q = 0; q <= 160; q += 10) n = add(a, n, b1 + 1000, q, q);
	}
	for (q = 0; q < nf; ++q) n = add(a, n, b2, q * step, q * step);   // filler locus L2
	if (with_l3)
		for (q = 0; q < n3; ++q) n = add(a, n, b3, q * s3, q * s3); // the removed cluster L3
	qsort(a, n, sizeof(mm128_t), cmp);
	return n;
}
static uint32_t last_ht;
static void chains(int shared, int with_l3, int64_t b1, int64_t b2, int64_t b3, int nf, int step, int n3, int s3, char *out) {
	mm128_t *a = (mm128_t*)malloc(600 * sizeof(mm128_t)), *b;
	uint64_t *u; int n_u, i, j, k = 0, n = build(a, shared, with_l3, b1, b2, b3, nf, step, n3, s3);
	out[0] = 0;
	mm_ht_flag = 0;
	b = mg_lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168f, 0.0f, 0, 2, n, a, &n_u, &u, 0);
	last_ht = mm_ht_flag;
	for (i = 0; i < n_u; ++i) {
		int cnt = (int32_t)u[i], sc = u[i] >> 32;
		int64_t x0 = (int64_t)(uint32_t)b[k].x;
		if (x0 >= b1 && x0 < b1 + 2000) { // a chain of L1
			char buf[512]; int l = sprintf(buf, "[sc=%d n=%d:", sc, cnt);
			for (j = 0; j < cnt; ++j) l += sprintf(buf + l, " %d/%lld", (int32_t)b[k+j].y, (long long)((uint32_t)b[k+j].x - b1));
			strcat(buf, "] "); strcat(out, buf);
		}
		k += cnt;
	}
	free(b); free(u);
}
int main(void) {
	int shared, nf, step, n3, s3, where, found[2] = {0, 0}, flagged[2] = {0, 0}, tried[2] = {0, 0}, z128[2] = {0, 0}, zp[2] = {0, 0};
	for (shared = 1; shared >= 0; --shared)
		for (where = 0; where < 3; ++where)
			for (step = 3; step <= 9; step += 2)
				for (nf = 20; nf <= 90; nf += 7) {
					if ((nf - 1) * step > 290) break;
					for (n3 = 4; n3 <= 40; n3 += 4)
						for (s3 = 5; s3 <= 9; s3 += 2) {
							char o1[4096], o2[4096];
							uint32_t h1;
							int64_t b1 = 100000, b2 = 200000, b3 = where == 0? 20000 : where == 1? 150000 : 300000;
							chains(shared, 1, b1, b2, b3, nf, step, n3, s3, o1); h1 = last_ht;  // the original run: L3 present
							chains(shared, 0, b1, b2, b3, nf, step, n3, s3, o2);               // the new run: L3 removed
							++tried[shared];
							if (h1 & 128) ++z128[shared];
							if (h1 & 32768) ++zp[shared];
							if (strcmp(o1, o2) != 0) {
								if (found[shared] < 20)
									printf("%s L3 %d anchors (step %d, at %lld), filler %d (step %d)\n  with L3   : %s ht=%u\n  without L3: %s\n",
										   shared? "shared" : "separate", n3, s3, (long long)b3, nf, step, o1, h1, o2);
								++found[shared];
								if (h1 & 32768) ++flagged[shared];
							}
						}
				}
	printf("summary shared: tried %d, z-sort ties %d, path bit %d, chains changed %d, flagged %d\n", tried[1], z128[1], zp[1], found[1], flagged[1]);
	printf("summary separate: tried %d, z-sort ties %d, path bit %d, chains changed %d, flagged %d\n", tried[0], z128[0], zp[0], found[0], flagged[0]);
	return 0;
}
