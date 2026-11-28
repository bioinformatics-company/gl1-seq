// mg_lchain_dp on two loci, L1 (with two chain ends of equal score sharing a prefix) and L2 (filler),
// in both coordinate orders. Prints L1's chains relative to its base. Searches filler sizes for a case
// where the in-place radix sort of chain ends (lchain.c:41) orders the tied ends differently.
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
static int build(mm128_t *a, int64_t b1, int64_t b2, int nf, int step) {
	int n = 0, q;
	for (q = 0; q <= 100; q += 10) n = add(a, n, b1, q, q);           // shared prefix, diagonal 0
	n = add(a, n, b1, 130, 130); n = add(a, n, b1, 160, 160);          // branch A: a1, e1
	n = add(a, n, b1, 130, 190); n = add(a, n, b1, 160, 220); n = add(a, n, b1, 173, 233); // branch B: b1, b2, e2
	for (q = 0; q < nf; ++q) n = add(a, n, b2, q * step, q * step);    // filler locus L2
	qsort(a, n, sizeof(mm128_t), cmp);
	return n;
}
static uint32_t last_ht;
static void chains(int64_t b1, int64_t b2, int nf, int step, char *out) {
	mm128_t *a = (mm128_t*)malloc(400 * sizeof(mm128_t)), *b;
	uint64_t *u; int n_u, i, j, k = 0, n = build(a, b1, b2, nf, step);
	out[0] = 0;
	mm_ht_flag = 0;
	b = mg_lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.168f, 0.0f, 0, 2, n, a, &n_u, &u, 0);
	last_ht = mm_ht_flag;
	for (i = 0; i < n_u; ++i) {
		int cnt = (int32_t)u[i], sc = u[i] >> 32;
		int64_t x0 = (int64_t)(uint32_t)b[k].x;
		if (x0 >= b1 && x0 < b1 + 1000) { // a chain of L1
			char buf[256]; int l = sprintf(buf, "[sc=%d n=%d:", sc, cnt);
			for (j = 0; j < cnt; ++j) if ((int32_t)b[k+j].y >= 130) l += sprintf(buf + l, " %d/%lld", (int32_t)b[k+j].y, (long long)((uint32_t)b[k+j].x - b1));
			strcat(buf, "] "); strcat(out, buf);
		}
		k += cnt;
	}
	free(b); free(u);
}
int main(void) {
	int nf, step, found = 0;
	for (step = 3; step <= 9 && found < 1000; ++step)
		for (nf = 10; nf <= 90 && found < 1000; ++nf) {
			char o1[1024], o2[1024];
			if ((nf - 1) * step > 290) break;
			uint32_t h1, h2;
			chains(10000, 50000, nf, step, o1); h1 = last_ht;   // L1 before L2
			chains(60000, 10000, nf, step, o2); h2 = last_ht;   // L2 before L1 (L1 translated, order of loci swapped)
			if (strcmp(o1, o2) != 0) {
				printf("filler %d anchors, step %d\n  L1 first : %s ht=%u\n  L2 first : %s ht=%u\n", nf, step, o1, h1, o2, h2);
				++found;
			}
		}
	if (!found) printf("no difference found\n");
	return 0;
}
