// gsq-ht5 (gl1-seq 5.1, engine/DESIGN.md §2.8): anchors at one reference position (a "tie group",
// two mates' anchors of one minimizer when the mates overlap) reach mg_lchain_dp in the order
// minimap2's heap pops them, which a changed occurrence list elsewhere can change. ht5 reports the
// last group that has another anchor of its strand within max_dist_x, and leaves out groups alone:
// a group alone links only within itself (across segments, score 1), so it scores at most k + 1,
// below min_chain_score, and holds no window of another anchor.
//
// This harness runs mg_lchain_dp in both orders of a group's two anchors:
//   near : the group inside a locus where both mates' anchors chain (the overlap of a pair): the
//          two orders give different chains for some configurations (the order matters)
//   alone: the same group far from every other anchor, with the locus elsewhere: the two orders
//          give the same chains in every configuration (the order cannot matter)
// and prints one line per configuration and a summary.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "mmpriv.h"
#include "kalloc.h"

#define SEG1 ((uint64_t)1 << MM_SEED_SEG_SHIFT)

static int add(mm128_t *a, int n, int64_t x, int32_t y, int seg) {
	a[n].x = (uint64_t)x; a[n].y = (uint64_t)21 << 32 | (uint32_t)y | (seg? SEG1 : 0); return n + 1;
}
static int cmp(const void *p, const void *q) {
	const mm128_t *x = p, *y = q; return x->x < y->x? -1 : x->x > y->x? 1 : 0;
}

// a pair at locus x0: read 1 (segment 0, query 0..150) on diagonal x0, read 2 reverse-complemented
// (segment 1, query 150..300) on diagonal x0 + ins - 300; minimizers every `step` query bases
// (offset `off`); the group is (seg0 at query g, seg1 at query 150 + g - (ins - 150)) at x0 + g
static int locus(mm128_t *a, int n, int64_t x0, int ins, int step, int off) {
	int q;
	for (q = 20 + off; q < 150; q += step) n = add(a, n, x0 + q, q, 0);
	for (q = 150 + 20 + off; q < 300; q += step) n = add(a, n, x0 + (ins - 300) + q, q, 1);
	return n;
}

static void chains(mm128_t *a0, int n, int swap_at, char *out) {
	mm128_t *a = (mm128_t*)malloc(n * sizeof(mm128_t)), *b;
	uint64_t *u; int n_u, i, j, k = 0;
	memcpy(a, a0, n * sizeof(mm128_t));
	if (swap_at >= 0) { mm128_t t = a[swap_at]; a[swap_at] = a[swap_at + 1]; a[swap_at + 1] = t; }
	out[0] = 0;
	b = mg_lchain_dp(500, 300, 100, 25, 5000, 2, 25, 0.21f, 0.0f, 0, 2, n, a, &n_u, &u, 0);
	for (i = 0; i < n_u; ++i) {
		int cnt = (int32_t)u[i], sc = u[i] >> 32, l = (int)strlen(out);
		l += sprintf(out + l, "[sc=%d n=%d:", sc, cnt);
		for (j = 0; j < cnt; ++j) l += sprintf(out + l, " %d@%lld", (int32_t)b[k+j].y, (long long)(uint32_t)b[k+j].x);
		strcat(out, "]");
		k += cnt;
	}
	if (b) free(b);
	if (u) free(u);
}

// the index of the first of two anchors at one position, -1 if none
static int group_at(const mm128_t *a, int n) {
	int i;
	for (i = 1; i < n; ++i) if (a[i].x == a[i-1].x) return i - 1;
	return -1;
}

int main(void) {
	int ins, step, off, near_tried = 0, near_differ = 0, alone_tried = 0, alone_differ = 0;
	static char o1[1 << 16], o2[1 << 16];
	mm128_t *a = (mm128_t*)malloc(1000 * sizeof(mm128_t));
	for (ins = 160; ins <= 290; ins += 3)
		for (step = 5; step <= 13; ++step)
			for (off = 0; off < step; ++off) {
				int n = 0, g, g2;
				// near: one locus whose mates overlap (the first group's two anchors swapped)
				n = locus(a, n, 100000, ins, step, off);
				qsort(a, n, sizeof(mm128_t), cmp);
				g = group_at(a, n);
				if (g >= 0) {
					++near_tried;
					chains(a, n, -1, o1); chains(a, n, g, o2);
					if (strcmp(o1, o2) != 0) {
						if (near_differ < 3) printf("near  ins %d step %d off %d\n  one order  : %s\n  other order: %s\n", ins, step, off, o1, o2);
						++near_differ;
					}
				}
				// alone: a pair without overlap at one locus, and a lone group (the two mates'
				// anchors of one minimizer, nothing else within 500) 20 kb away, before or after it
				for (g2 = 0; g2 < 2; ++g2) {
					int64_t gx = g2? 150000 : 60000;
					n = locus(a, 0, 100000, 400, step, off);
					n = add(a, n, gx, 120, 0);
					n = add(a, n, gx, 170, 1);
					qsort(a, n, sizeof(mm128_t), cmp);
					g = group_at(a, n);
					if (g < 0) continue;
					++alone_tried;
					chains(a, n, -1, o1); chains(a, n, g, o2);
					if (strcmp(o1, o2) != 0) {
						printf("alone ins %d step %d off %d DIFFERS\n  one order  : %s\n  other order: %s\n", ins, step, off, o1, o2);
						++alone_differ;
					}
				}
			}
	printf("summary near: tried %d, orders differ %d\n", near_tried, near_differ);
	printf("summary alone: tried %d, orders differ %d\n", alone_tried, alone_differ);
	free(a);
	return 0;
}
