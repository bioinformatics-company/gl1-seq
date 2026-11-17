"""Apply gsq's tie-report instrumentation (ht tag) to a pristine minimap2 2.28 source tree.

minimap2 orders candidates of equal score by a hash of reference positions (hit.c mm_gen_regs,
mm_hit_sort; pe.c mm_pair), and by the order of anchors in the reference. Whether such an order
decided anything is checked where the order is consumed, not where it is made:

  1   chains (before alignment): mm_set_parent met a tie that decides a parent, a primary, or the
      first primary: the first two candidates have equal score; or two candidates of equal score
      overlap on the query and one of them became primary; or a child had two primaries of equal
      score that would both have taken it.
  2   the same after alignment (scores are DP scores).
  4   pairing: the best pair score was reached by more than one pair (pe.c mm_pair).
  8   rechaining: the best chain score was reached by more than one chain (map.c mm_map_frag).
  16  a cap on secondary hits dropped a candidate that qualified (mm_select_sub, best_n), or two
      printed records of a read have equal score (their order, and the SA tag, follow the hash).
  32  two anchors at one reference position (map.c, after collecting seed hits): the heap that
      merges the minimizers' occurrence lists compares positions only, so their order depends on
      where other loci lie, which only an update that reorders pieces of the reference can change.

ht3 (3.3a4) adds the order-dependent decisions an independent source review found unflagged in ht2,
each flagged under any order of the tied candidates, so that the old mapping's report covers the
new mapping's:

  64   a parent read after in-place compaction may have overwritten its slot (hit.c mm_select_sub,
       pe.c mm_select_sub_multi): a candidate dropped, a child of a primary other than the first,
       and two candidates of equal sort score.
  128  chain ends of equal score above 64 ends, which the in-place radix sort leaves in an order that
       depends on where other loci lie (lchain.c mg_chain_backtrack); matters only when a
       certificate reorders pieces.
  256  pairing candidates with one sort key (rid, start, orientation), which keep the hash order
       that decides last[] and the loop's break (pe.c mm_pair).
  512  a pairing key built from a start of 2^30 or more, where rs << 1 overflows (pe.c mm_pair).
  1024 an inversion's MAPQ taken from its neighbours in coordinate order (hit.c mm_set_inv_mapq;
       not reachable with -x sr, whose z-drop test never marks inversions).

Every mapped record gets ht:i:<bits of its fragment>, and (ht4, 4.1) the first record of every
fragment hf:B:I,<report> (the footprints, below). Nothing else changes: with the tags removed the
output is byte for byte minimap2 2.28's, except the version string (2.28-r1209-gsq-ht5; with --ht4,
the 4.1 instrumentation and 2.28-r1209-gsq-ht4; with --ht3, the 3.3a4 instrumentation and
2.28-r1209-gsq-ht3; with --ht2, the 3.3a3 instrumentation and 2.28-r1209-gsq-ht2, which reproduces
B27 as recorded).

ht5 (gl1-seq 5.1, engine/DESIGN.md §2.8) adds to the hf report where each chaining pass's last tie
lies: the largest reference position (sequence id, position) at which two anchors met (bit 32), for
the first pass and for the re-chaining pass, so that align/minimap2-sr/6 can tell whether minimap2's
heap, which orders such anchors by its own state, orders them as in the original run.
Usage: python3 apply_ht_patch.py [--ht2|--ht3|--ht4] SOURCE_DIR (edits it in place)."""
import os
import sys

HT2_ONLY = "--ht2" in sys.argv[1:]
HT3_ONLY = "--ht3" in sys.argv[1:]
HT4_ONLY = "--ht4" in sys.argv[1:]
B = [x for x in sys.argv[1:] if x not in ("--ht2", "--ht3", "--ht4")][0]


def edit(fn, old, new, count=1):
    p = os.path.join(B, fn)
    with open(p) as f:
        s = f.read()
    assert s.count(old) == count, (fn, old[:60], s.count(old))
    s = s.replace(old, new)
    with open(p, "w") as f:
        f.write(s)


edit("minimap.h", '#define MM_VERSION "2.28-r1209"', '#define MM_VERSION "2.28-r1209-gsq-ht2"')
edit("minimap.h", "\tuint32_t hash;\n\tfloat div;\n", "\tuint32_t hash;\n\tuint32_t ht;            // gsq tie report (bits; see mmpriv.h)\n\tfloat div;\n")
edit("mmpriv.h", '#ifdef __cplusplus\nextern "C" {\n#endif\n', '''#ifdef __cplusplus
extern "C" {
#endif

// gsq-ht: ties whose order decided something while mapping the current fragment (thread-local;
// bits: 1 chains, 2 alignments, 4 pairing, 8 rechaining, 16 caps and printed order, 32 anchors at
// one reference position)
extern __thread uint32_t mm_ht_flag;
''')

# ---------------------------------------------------------------- hit.c: mm_set_parent
edit("hit.c", "static inline uint64_t hash64(uint64_t key)\n", '''__thread uint32_t mm_ht_flag = 0;

static inline int32_t mm_ht_key(const mm_reg1_t *r) // the score the preceding sort ordered by
{
	return r->p? r->p->dp_max : r->score;
}

static inline int mm_ht_child(const mm_reg1_t *ri, const mm_reg1_t *rp, int uncov_len, float mask_level, int mask_len)
{ // mm_set_parent's test whether ri is a secondary hit of the primary rp
	int si = ri->qs, ei = ri->qe, sj = rp->qs, ej = rp->qe, min, max, ol;
	if (ej <= si || sj >= ei) return 0;
	min = ej - sj < ei - si? ej - sj : ei - si;
	max = ej - sj > ei - si? ej - sj : ei - si;
	ol = si < sj? (ei < sj? 0 : ei < ej? ei - sj : ej - sj) : (ej < si? 0 : ej < ei? ej - si : ei - si);
	return ((float)ol / min - (float)uncov_len / max > mask_level && uncov_len <= mask_len);
}

static inline uint64_t hash64(uint64_t key)
''')
edit("hit.c", """			if ((float)ol / min - (float)uncov_len / max > mask_level && uncov_len <= mask_len) { // then this is a secondary hit
				int cnt_sub = 0, sci = ri->score;
""", """			if ((float)ol / min - (float)uncov_len / max > mask_level && uncov_len <= mask_len) { // then this is a secondary hit
				int cnt_sub = 0, sci = ri->score, j2;
				for (j2 = j + 1; j2 < k; ++j2) // gsq-ht: another primary of equal score would take it too
					if (mm_ht_key(&r[w[j2]]) == mm_ht_key(rp) && mm_ht_child(ri, &r[w[j2]], uncov_len, mask_level, mask_len))
						mm_ht_flag |= rp->p? 2 : 1;
""")
edit("hit.c", """set_parent_test:
		if (j == k) w[k++] = i, ri->parent = i, ri->n_sub = 0;
	}
	kfree(km, cov);
	kfree(km, w);
}
""", """set_parent_test:
		if (j == k) w[k++] = i, ri->parent = i, ri->n_sub = 0;
	}
	{ // gsq-ht: ties whose order decided a primary
		int bit = r[0].p? 2 : 1, i0, i1, a, b;
		if (n >= 2 && mm_ht_key(&r[0]) == mm_ht_key(&r[1])) mm_ht_flag |= bit;
		for (i0 = 0; i0 < n; i0 = i1) {
			for (i1 = i0 + 1; i1 < n && mm_ht_key(&r[i1]) == mm_ht_key(&r[i0]); ++i1);
			if (i1 - i0 < 2) continue;
			for (a = i0; a < i1; ++a) {
				if (r[a].parent != a) continue;
				for (b = i0; b < i1; ++b)
					if (b != a && !(r[a].qe <= r[b].qs || r[b].qe <= r[a].qs)) mm_ht_flag |= bit;
			}
		}
	}
	kfree(km, cov);
	kfree(km, w);
}
""")
# ---------------------------------------------------------------- hit.c: mm_select_sub
edit("hit.c", """		for (i = k = 0; i < n; ++i) {
			int p = r[i].parent;
			if (p == i || r[i].inv) { // primary or inversion
				r[k++] = r[i];
			} else if ((r[i].score >= r[p].score * pri_ratio || r[i].score + min_diff >= r[p].score) && n_2nd < best_n) {
""", """		for (i = k = 0; i < n; ++i) {
			int p = r[i].parent;
			if (p != i && !r[i].inv && n_2nd >= best_n && (r[i].score >= r[p].score * pri_ratio || r[i].score + min_diff >= r[p].score
					|| (check_strand && r[i].score > min_strand_sc && r[i].rev != r[p].rev)))
				mm_ht_flag |= 16; // gsq-ht: the cap on secondary hits decides which are kept
			if (p == i || r[i].inv) { // primary or inversion
				r[k++] = r[i];
			} else if ((r[i].score >= r[p].score * pri_ratio || r[i].score + min_diff >= r[p].score) && n_2nd < best_n) {
""")
# ---------------------------------------------------------------- pe.c
edit("pe.c", """			if (to_keep && r[i].parent != i) {
				if (n_2nd++ >= best_n) to_keep = 0; // don't keep if there are too many secondary hits
			}
""", """			if (to_keep && r[i].parent != i) {
				if (n_2nd++ >= best_n) to_keep = 0, mm_ht_flag |= 16; // don't keep if there are too many secondary hits
			}
""")
edit("pe.c", """	int i, j, s, n, last[2], dp_thres, segs = 0, max_idx[2];
	int64_t max;
""", """	int i, j, s, n, last[2], dp_thres, segs = 0, max_idx[2];
	int32_t max_dp = -1, n_max_dp = 0; // gsq-ht: pairs of the best score
	int64_t max;
""")
edit("pe.c", """				if (r->p->dp_max + q->p->dp_max < dp_thres) continue;
				score = (int64_t)(r->p->dp_max + q->p->dp_max) << 32 | (r->hash + q->hash);
""", """				if (r->p->dp_max + q->p->dp_max < dp_thres) continue;
				if (r->p->dp_max + q->p->dp_max > max_dp) max_dp = r->p->dp_max + q->p->dp_max, n_max_dp = 1;
				else if (r->p->dp_max + q->p->dp_max == max_dp) ++n_max_dp;
				score = (int64_t)(r->p->dp_max + q->p->dp_max) << 32 | (r->hash + q->hash);
""")
edit("pe.c", """	if (sc.n > 0 && max > 0) { // found at least one pair
		int n_sub = 0, mapq_pe;
		mm_reg1_t *r[2];
""", """	if (sc.n > 0 && max > 0) { // found at least one pair
		int n_sub = 0, mapq_pe;
		mm_reg1_t *r[2];
		if (n_max_dp > 1) mm_ht_flag |= 4; // gsq-ht: pairs of equal score are ordered by a hash of positions
""")
# ---------------------------------------------------------------- map.c
edit("map.c", """	hash  = __ac_Wang_hash(hash);

	collect_minimizers(b->km, opt, mi, n_segs, qlens, seqs, &mv);
""", """	hash  = __ac_Wang_hash(hash);
	mm_ht_flag = 0;

	collect_minimizers(b->km, opt, mi, n_segs, qlens, seqs, &mv);
""")
edit("map.c", """void mm_map_frag(const mm_idx_t *mi, int n_segs, const int *qlens, const char **seqs, int *n_regs, mm_reg1_t **regs, mm_tbuf_t *b, const mm_mapopt_t *opt, const char *qname)
{""", """static inline void mm_ht_anchors(const mm128_t *a, int64_t n)
{ // gsq-ht: anchors at one reference position leave the merge of occurrence lists in an order that depends on other loci
	int64_t i;
	for (i = 1; i < n; ++i)
		if (a[i].x == a[i-1].x) { mm_ht_flag |= 32; return; }
}

void mm_map_frag(const mm_idx_t *mi, int n_segs, const int *qlens, const char **seqs, int *n_regs, mm_reg1_t **regs, mm_tbuf_t *b, const mm_mapopt_t *opt, const char *qname)
{""")
edit("map.c", """	else a = collect_seed_hits(b->km, opt, opt->mid_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
""", """	else a = collect_seed_hits(b->km, opt, opt->mid_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
	mm_ht_anchors(a, n_a);
""")
edit("map.c", """			else a = collect_seed_hits(b->km, opt, opt->max_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
""", """			else a = collect_seed_hits(b->km, opt, opt->max_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
			mm_ht_anchors(a, n_a);
""")
edit("map.c", """			for (i = 0; i < n_regs0; ++i) { // find the best chain
				if (max < (int)(u[i]>>32)) max = u[i]>>32, max_i = i, max_off = off;
				off += (uint32_t)u[i];
			}
""", """			for (i = 0; i < n_regs0; ++i) { // find the best chain
				if (max < (int)(u[i]>>32)) max = u[i]>>32, max_i = i, max_off = off;
				off += (uint32_t)u[i];
			}
			for (i = 0, j = 0; i < n_regs0; ++i) // gsq-ht: the first of equal best chains decides
				if ((int)(u[i]>>32) == max) ++j;
			if (j > 1) mm_ht_flag |= 8;
""")
edit("map.c", """	kfree(b->km, mv.a);
	kfree(b->km, a);
	kfree(b->km, u);
	kfree(b->km, mini_pos);

	if (b->km) {
""", """	for (i = 0; i < n_segs; ++i) { // gsq-ht: printed records of equal score follow the hash; then report
		int32_t last = -1, kk;
		for (kk = 0; kk < n_regs[i]; ++kk) {
			const mm_reg1_t *q = &regs[i][kk];
			int32_t key = q->p? q->p->dp_max : q->score;
			if (q->id != q->parent) continue;
			if (last >= 0 && key == last) mm_ht_flag |= 16;
			last = key;
		}
	}
	for (i = 0; i < n_segs; ++i)
		for (j = 0; j < n_regs[i]; ++j)
			regs[i][j].ht = mm_ht_flag;

	kfree(b->km, mv.a);
	kfree(b->km, a);
	kfree(b->km, u);
	kfree(b->km, mini_pos);

	if (b->km) {
""")
edit("format.c", """	if (rep_len >= 0) mm_sprintf_lite(s, "\\trl:i:%d", rep_len);

	if ((opt_flag & MM_F_COPY_COMMENT) && t->comment)
		mm_sprintf_lite(s, "\\t%s", t->comment);

	s->s[s->l] = 0; // we always have room for an extra byte (see str_enlarge)
}

void mm_write_sam2(""", """	if (rep_len >= 0) mm_sprintf_lite(s, "\\trl:i:%d", rep_len);
	if (r) mm_sprintf_lite(s, "\\tht:i:%d", r->ht); // gsq-ht

	if ((opt_flag & MM_F_COPY_COMMENT) && t->comment)
		mm_sprintf_lite(s, "\\t%s", t->comment);

	s->s[s->l] = 0; // we always have room for an extra byte (see str_enlarge)
}

void mm_write_sam2(""")


def ht3_edit(fn, old, new, count=1):
    """An edit of the ht3 layer (3.3a4), applied on top of ht2 unless --ht2 is given."""
    if not HT2_ONLY:
        edit(fn, old, new, count)


ht3_edit("minimap.h", '#define MM_VERSION "2.28-r1209-gsq-ht2"', '#define MM_VERSION "2.28-r1209-gsq-ht3"')
ht3_edit("mmpriv.h", """// gsq-ht: ties whose order decided something while mapping the current fragment (thread-local;
// bits: 1 chains, 2 alignments, 4 pairing, 8 rechaining, 16 caps and printed order, 32 anchors at
// one reference position)""", """// gsq-ht: ties whose order decided something while mapping the current fragment (thread-local;
// bits: 1 chains, 2 alignments, 4 pairing, 8 rechaining, 16 caps and printed order, 32 anchors at
// one reference position; ht3: 64 a parent read after compaction overwrote it, 128 chain ends of
// equal score under an unstable sort, 256 pairing keys that tie, 512 a pairing key that overflows,
// 1024 an inversion's MAPQ taken from its neighbours in coordinate order)""")

# A. mm_select_sub (hit.c) and mm_select_sub_multi (pe.c) read r[p] after `r[k++] = r[i]` may have
# overwritten slot p with a later candidate; which one follows the order of equal scores, so the
# outcome can change with that order even in a run where no stale read happens. Flagged whenever it
# could happen under some order of equal scores: a candidate is dropped, a primary other than the
# first has a child, and two candidates tie in the sort order (conditions an order does not change).
ht3_edit("hit.c", """		int i, k, n = *n_, n_2nd = 0;
		for (i = k = 0; i < n; ++i) {
			int p = r[i].parent;
			if (p != i && !r[i].inv && n_2nd >= best_n""", """		int i, k, n = *n_, n_2nd = 0, ht_tie = 0, ht_child = 0;
		for (i = 0; i < n; ++i) { // gsq-ht3: ties in the sort order; a child of a primary other than the first
			if (i > 0 && mm_ht_key(&r[i]) == mm_ht_key(&r[i-1])) ht_tie = 1;
			if (r[i].parent > 0 && r[i].parent != i && !r[i].inv) ht_child = 1;
		}
		for (i = k = 0; i < n; ++i) {
			int p = r[i].parent;
			if (p != i && !r[i].inv && n_2nd >= best_n""")
ht3_edit("hit.c", """			} else if (r[i].p) free(r[i].p);
		}
		if (k != n) mm_sync_regs(km, k, r); // removing hits requires sync()
		*n_ = k;
	}
}

int mm_filter_strand_retained""", """			} else if (r[i].p) free(r[i].p);
		}
		if (k != n && ht_tie && ht_child) mm_ht_flag |= 64; // gsq-ht3: a drop moved later candidates into slots that children read as parents
		if (k != n) mm_sync_regs(km, k, r); // removing hits requires sync()
		*n_ = k;
	}
}

int mm_filter_strand_retained""")
ht3_edit("pe.c", """		int i, k, n = *n_, n_2nd = 0;
		int max_dist = n_segs == 2? qlens[0] + qlens[1] + max_gap_ref : 0;
		for (i = k = 0; i < n; ++i) {""", """		int i, k, n = *n_, n_2nd = 0, ht_tie = 0, ht_child = 0;
		int max_dist = n_segs == 2? qlens[0] + qlens[1] + max_gap_ref : 0;
		for (i = 0; i < n; ++i) { // gsq-ht3: ties in the sort order; a child of a primary other than the first
			if (i > 0 && (r[i].p? r[i].p->dp_max : r[i].score) == (r[i-1].p? r[i-1].p->dp_max : r[i-1].score)) ht_tie = 1;
			if (r[i].parent > 0 && r[i].parent != i) ht_child = 1;
		}
		for (i = k = 0; i < n; ++i) {""")
ht3_edit("pe.c", """			if (to_keep) r[k++] = r[i];
			else if (r[i].p) free(r[i].p);
		}
		if (k != n) mm_sync_regs(km, k, r); // removing hits requires sync()""", """			if (to_keep) r[k++] = r[i];
			else if (r[i].p) free(r[i].p);
		}
		if (k != n && ht_tie && ht_child) mm_ht_flag |= 64; // gsq-ht3: a drop moved later candidates into slots that children read as parents
		if (k != n) mm_sync_regs(km, k, r); // removing hits requires sync()""")
# B. mg_chain_backtrack (lchain.c): ends of equal score; above RS_MIN_SIZE the in-place MSD sort is unstable
ht3_edit("lchain.c", """		if (f[i] >= min_sc) z[k].x = f[i], z[k++].y = i;
	radix_sort_128x(z, z + n_z);
""", """		if (f[i] >= min_sc) z[k].x = f[i], z[k++].y = i;
	radix_sort_128x(z, z + n_z);
	if (n_z > 64) // gsq-ht3: the in-place radix sort leaves ends of equal score in an order that depends on other loci
		for (k = 1; k < n_z; ++k)
			if (z[k].x == z[k-1].x) { mm_ht_flag |= 128; break; }
""")
# C, D. mm_pair (pe.c): keys that tie keep the hash order; rs << 1 overflows from 2^30
ht3_edit("pe.c", """			a[n].key = (uint64_t)a[n].r->rid << 32 | a[n].r->rs<<1 | (s^a[n].rev);""",
     """			a[n].key = (uint64_t)a[n].r->rid << 32 | a[n].r->rs<<1 | (s^a[n].rev);
			if (a[n].r->rs >= 1<<30) mm_ht_flag |= 512; // gsq-ht3: rs<<1 overflows int; the key loses its rid""")
ht3_edit("pe.c", """	radix_sort_pair(a, a + n);
""", """	radix_sort_pair(a, a + n);
	for (i = 1; i < n; ++i) // gsq-ht3: candidates with one key keep the order of a hash of positions (last[], break)
		if (a[i].key == a[i-1].key) { mm_ht_flag |= 256; break; }
""")
# E. mm_set_inv_mapq (hit.c): MAPQ of an inversion from its neighbours in coordinate order
ht3_edit("hit.c", """			inv->mapq = l->mapq < r->mapq? l->mapq : r->mapq;""",
     """			inv->mapq = l->mapq < r->mapq? l->mapq : r->mapq;
			mm_ht_flag |= 1024; // gsq-ht3: the neighbours in coordinate order depend on where other loci lie""")

# ---------------------------------------------------------------- ht4 (4.1): footprints
# align/minimap2-sr/4 (engine/DESIGN.md §2.5) reuses a pair when an update only removes anchors that
# lie in old zones, if those anchors cannot have mattered. ht4 reports, per fragment, what that
# argument reads from the original mapping, on the fragment's first SAM record:
#   hf:B:I,bits,flags,rid,rs,re,...
# bits: mm_ht_flag (ht2/ht3 bits and):
#   2048  the re-chaining pass ran (map.c)
#   4096  the first pass's seed selection ranked frequent seeds by count: a streak with
#         max_high_occ > 0 (seed.c mm_seed_select)
#   8192  mm_gen_regs sorted more than 64 chains with two of one key (unstable in-place radix sort)
#   16384 mm_select_sub_multi dropped a candidate while a child had a primary other than the first
#         (which slot a child reads as its parent depends on which candidates were dropped before it)
#   32768 two of the chain ends that 128 reports share an anchor on their backtracking paths (only
#         then can their order change a chain)
# flags: the number of intervals; 1 << 16 the first interval is the chain the re-chaining test read
# (the best chain of the first pass); 1 << 17 the test ran on no chain. Then one (sequence id, start,
# end) per interval: the test's chain, then every chain that chain_post kept (the candidates that go
# on to alignment).
def ht4_edit(fn, old, new, count=1):
    """An edit of the ht4 layer (4.1), applied on top of ht3 unless --ht2 or --ht3 is given."""
    if not HT2_ONLY and not HT3_ONLY:
        edit(fn, old, new, count)


ht4_edit("minimap.h", '#define MM_VERSION "2.28-r1209-gsq-ht3"', '#define MM_VERSION "2.28-r1209-gsq-ht4"')
ht4_edit("minimap.h", """struct mm_tbuf_s {
	void *km;
	int rep_len, frag_gap;
};""", """struct mm_tbuf_s {
	void *km;
	int rep_len, frag_gap;
	uint32_t *ht_rep; // gsq-ht4: the fragment's report: bits, flags, then (rid, rs, re) per footprint interval
	int ht_n, ht_m;
};""")
ht4_edit("mmpriv.h", """// 1024 an inversion's MAPQ taken from its neighbours in coordinate order)
extern __thread uint32_t mm_ht_flag;""", """// 1024 an inversion's MAPQ taken from its neighbours in coordinate order; ht4: 2048 the re-chaining
// pass ran, 4096 the first pass's seed selection kept frequent seeds by count (a streak with
// max_high_occ > 0), 8192 more than 64 chains with two of one sort key in mm_gen_regs, 16384
// mm_select_sub_multi dropped a candidate while a child had a primary other than the first, 32768
// two of the chain ends that 128 reports share an anchor on their backtracking paths)
extern __thread uint32_t mm_ht_flag;
void mm_ht_rep_reset(mm_tbuf_t *b);
void mm_ht_write_rep(kstring_t *str, const uint32_t *rep, int n);
void mm_ht_rep_push(mm_tbuf_t *b, uint32_t v);""")
ht4_edit("seed.c", """				int32_t max_high_occ = (int32_t)((double)(pe - ps) / dist + .499);
				if (max_high_occ > 0) {""", """				int32_t max_high_occ = (int32_t)((double)(pe - ps) / dist + .499);
				if (max_high_occ > 0) mm_ht_flag |= 4096; // gsq-ht4: which frequent seeds are kept depends on their counts
				if (max_high_occ > 0) {""")
ht4_edit("hit.c", """	radix_sort_128x(z, z + n_u);
	for (i = 0; i < n_u>>1; ++i) // reverse, s.t. larger score first""", """	radix_sort_128x(z, z + n_u);
	if (n_u > 64) // gsq-ht4: the in-place radix sort leaves chains of one key in an order that depends on other chains
		for (i = 1; i < n_u; ++i)
			if (z[i].x == z[i-1].x) { mm_ht_flag |= 8192; break; }
	for (i = 0; i < n_u>>1; ++i) // reverse, s.t. larger score first""")
ht4_edit("hit.c", """__thread uint32_t mm_ht_flag = 0;
""", """__thread uint32_t mm_ht_flag = 0;

void mm_ht_rep_reset(mm_tbuf_t *b) { b->ht_n = 0; }

void mm_ht_rep_push(mm_tbuf_t *b, uint32_t v)
{
	if (b->ht_n == b->ht_m) {
		b->ht_m = b->ht_m? b->ht_m << 1 : 64;
		b->ht_rep = (uint32_t*)realloc(b->ht_rep, b->ht_m * sizeof(uint32_t));
	}
	b->ht_rep[b->ht_n++] = v;
}
""")
ht4_edit("pe.c", """		if (k != n && ht_tie && ht_child) mm_ht_flag |= 64; // gsq-ht3: a drop moved later candidates into slots that children read as parents
		if (k != n) mm_sync_regs(km, k, r); // removing hits requires sync()
		*n_ = k;
	}
}""", """		if (k != n && ht_tie && ht_child) mm_ht_flag |= 64; // gsq-ht3: a drop moved later candidates into slots that children read as parents
		if (k != n && ht_child) mm_ht_flag |= 16384; // gsq-ht4: which candidate a child reads as its parent depends on which were dropped before it
		if (k != n) mm_sync_regs(km, k, r); // removing hits requires sync()
		*n_ = k;
	}
}""")
ht4_edit("lchain.c", """	if (n_z > 64) // gsq-ht3: the in-place radix sort leaves ends of equal score in an order that depends on other loci
		for (k = 1; k < n_z; ++k)
			if (z[k].x == z[k-1].x) { mm_ht_flag |= 128; break; }
""", """	if (n_z > 64) // gsq-ht3: the in-place radix sort leaves ends of equal score in an order that depends on other loci
		for (k = 1; k < n_z; ++k)
			if (z[k].x == z[k-1].x) { mm_ht_flag |= 128; break; }
	if (n_z > 64 && (mm_ht_flag & 128)) { // gsq-ht4: ...and that order decides something only if two such ends share an anchor on their backtracking paths
		// p[] makes a forest (p[i] < i): two paths share an anchor iff they reach the same root
		int64_t *root = Kmalloc(km, int64_t, n), k0, k1;
		int32_t *stamp = Kcalloc(km, int32_t, n), g = 0;
		for (i = 0; i < n; ++i) root[i] = p[i] < 0? i : root[p[i]];
		for (k0 = 0; k0 < n_z && !(mm_ht_flag & 32768); k0 = k1) {
			for (k1 = k0 + 1; k1 < n_z && z[k1].x == z[k0].x; ++k1);
			if (k1 - k0 < 2) continue;
			++g;
			for (k = k0; k < k1; ++k) {
				int64_t r = root[z[k].y];
				if (stamp[r] == g) { mm_ht_flag |= 32768; break; }
				stamp[r] = g;
			}
		}
		kfree(km, stamp); kfree(km, root);
	}
""")
ht4_edit("map.c", """	hash  = __ac_Wang_hash(hash);
	mm_ht_flag = 0;
""", """	hash  = __ac_Wang_hash(hash);
	mm_ht_flag = 0;
	mm_ht_rep_reset(b); // gsq-ht4: [0] bits, [1] flags, then (rid, rs, re) per interval
	mm_ht_rep_push(b, 0);
	mm_ht_rep_push(b, 0);
""")
ht4_edit("map.c", """			for (i = 1; i < (int32_t)u[max_i]; ++i) // count the number of segments in the best chain
				if ((a[max_off+i].y&MM_SEED_SEG_MASK) != (a[max_off+i-1].y&MM_SEED_SEG_MASK))
					++n_chained_segs;
			if (n_chained_segs < n_segs)
				rechain = 1;
		} else rechain = 1;
		if (rechain) { // redo chaining with a higher max_occ threshold""", """			for (i = 1; i < (int32_t)u[max_i]; ++i) // count the number of segments in the best chain
				if ((a[max_off+i].y&MM_SEED_SEG_MASK) != (a[max_off+i-1].y&MM_SEED_SEG_MASK))
					++n_chained_segs;
			if (n_chained_segs < n_segs)
				rechain = 1;
			{ // gsq-ht4: where the chain that decided the re-chaining test lies
				const mm128_t *a0 = &a[max_off], *a1 = &a[max_off + (int32_t)u[max_i] - 1];
				int32_t span = a0->y>>32&0xff, rs = (int32_t)a0->x + 1 > span? (int32_t)a0->x + 1 - span : 0;
				mm_ht_rep_push(b, (uint32_t)(a0->x<<1>>33));
				mm_ht_rep_push(b, (uint32_t)rs);
				mm_ht_rep_push(b, (uint32_t)((int32_t)a1->x + 1));
				b->ht_rep[1] |= 1U<<16;
			}
		} else rechain = 1, b->ht_rep[1] |= 1U<<17; // gsq-ht4: the test ran on no chain
		if (rechain) mm_ht_flag |= 2048; // gsq-ht4
		if (rechain) { // redo chaining with a higher max_occ threshold""")
ht4_edit("map.c", """	chain_post(opt, max_chain_gap_ref, mi, b->km, qlen_sum, n_segs, qlens, &n_regs0, regs0, a);
	if (!is_sr && !(opt->flag&MM_F_QSTRAND)) {""", """	chain_post(opt, max_chain_gap_ref, mi, b->km, qlen_sum, n_segs, qlens, &n_regs0, regs0, a);
	for (i = 0; i < n_regs0; ++i) { // gsq-ht4: where every candidate that goes on to alignment lies
		mm_ht_rep_push(b, (uint32_t)regs0[i].rid);
		mm_ht_rep_push(b, (uint32_t)regs0[i].rs);
		mm_ht_rep_push(b, (uint32_t)regs0[i].re);
	}
	if (!is_sr && !(opt->flag&MM_F_QSTRAND)) {""")
ht4_edit("map.c", """	for (i = 0; i < n_segs; ++i)
		for (j = 0; j < n_regs[i]; ++j)
			regs[i][j].ht = mm_ht_flag;
""", """	for (i = 0; i < n_segs; ++i)
		for (j = 0; j < n_regs[i]; ++j)
			regs[i][j].ht = mm_ht_flag;
	b->ht_rep[0] = mm_ht_flag; // gsq-ht4
	b->ht_rep[1] |= (uint32_t)((b->ht_n - 2) / 3);
""")
ht4_edit("map.c", """	int *n_reg, *seg_off, *n_seg, *rep_len, *frag_gap;
	mm_reg1_t **reg;
	mm_tbuf_t **buf;
} step_t;""", """	int *n_reg, *seg_off, *n_seg, *rep_len, *frag_gap;
	mm_reg1_t **reg;
	mm_tbuf_t **buf;
	uint32_t **ht_rep; // gsq-ht4: per fragment, the report written on its first record
	int *ht_n;
} step_t;""")
ht4_edit("map.c", """	} else {
		mm_map_frag(s->p->mi, s->n_seg[i], qlens, qseqs, &s->n_reg[off], &s->reg[off], b, s->p->opt, s->seq[off].name);
		for (j = 0; j < s->n_seg[i]; ++j) {
			s->rep_len[off + j] = b->rep_len;
			s->frag_gap[off + j] = b->frag_gap;
		}
	}""", """	} else {
		b->ht_n = 0;
		mm_map_frag(s->p->mi, s->n_seg[i], qlens, qseqs, &s->n_reg[off], &s->reg[off], b, s->p->opt, s->seq[off].name);
		for (j = 0; j < s->n_seg[i]; ++j) {
			s->rep_len[off + j] = b->rep_len;
			s->frag_gap[off + j] = b->frag_gap;
		}
		if (b->ht_n > 0 && s->ht_rep) { // gsq-ht4
			s->ht_rep[i] = (uint32_t*)malloc(b->ht_n * sizeof(uint32_t));
			memcpy(s->ht_rep[i], b->ht_rep, b->ht_n * sizeof(uint32_t));
			s->ht_n[i] = b->ht_n;
		}
	}""")
ht4_edit("map.c", """			s->reg = (mm_reg1_t**)calloc(s->n_seq, sizeof(mm_reg1_t*));
			for (i = 1, j = 0; i <= s->n_seq; ++i)""", """			s->reg = (mm_reg1_t**)calloc(s->n_seq, sizeof(mm_reg1_t*));
			s->ht_rep = (uint32_t**)calloc(s->n_seq, sizeof(uint32_t*)); // gsq-ht4: at most one per fragment
			s->ht_n = (int*)calloc(s->n_seq, sizeof(int));
			for (i = 1, j = 0; i <= s->n_seq; ++i)""")
ht4_edit("map.c", """		for (k = 0; k < s->n_frag; ++k) {
			int seg_st = s->seg_off[k], seg_en = s->seg_off[k] + s->n_seg[k];
			for (i = seg_st; i < seg_en; ++i) {""", """		for (k = 0; k < s->n_frag; ++k) {
			int seg_st = s->seg_off[k], seg_en = s->seg_off[k] + s->n_seg[k], ht_done = 0; // gsq-ht4
			for (i = seg_st; i < seg_en; ++i) {""")
ht4_edit("map.c", """						if (p->opt->flag & MM_F_OUT_SAM)
							mm_write_sam3(&p->str, mi, t, i - seg_st, j, s->n_seg[k], &s->n_reg[seg_st], (const mm_reg1_t*const*)&s->reg[seg_st], km, p->opt->flag, s->rep_len[i]);
						else
							mm_write_paf3(&p->str, mi, t, r, km, p->opt->flag, s->rep_len[i]);
						mm_err_puts(p->str.s);""", """						if (p->opt->flag & MM_F_OUT_SAM)
							mm_write_sam3(&p->str, mi, t, i - seg_st, j, s->n_seg[k], &s->n_reg[seg_st], (const mm_reg1_t*const*)&s->reg[seg_st], km, p->opt->flag, s->rep_len[i]);
						else
							mm_write_paf3(&p->str, mi, t, r, km, p->opt->flag, s->rep_len[i]);
						if (!ht_done && (p->opt->flag & MM_F_OUT_SAM)) mm_ht_write_rep(&p->str, s->ht_rep[k], s->ht_n[k]), ht_done = 1;
						mm_err_puts(p->str.s);""")
ht4_edit("map.c", """					if (p->opt->flag & MM_F_OUT_SAM)
						mm_write_sam3(&p->str, mi, t, i - seg_st, -1, s->n_seg[k], &s->n_reg[seg_st], (const mm_reg1_t*const*)&s->reg[seg_st], km, p->opt->flag, s->rep_len[i]);
					else
						mm_write_paf3(&p->str, mi, t, 0, 0, p->opt->flag, s->rep_len[i]);
					mm_err_puts(p->str.s);""", """					if (p->opt->flag & MM_F_OUT_SAM)
						mm_write_sam3(&p->str, mi, t, i - seg_st, -1, s->n_seg[k], &s->n_reg[seg_st], (const mm_reg1_t*const*)&s->reg[seg_st], km, p->opt->flag, s->rep_len[i]);
					else
						mm_write_paf3(&p->str, mi, t, 0, 0, p->opt->flag, s->rep_len[i]);
					if (!ht_done && (p->opt->flag & MM_F_OUT_SAM)) mm_ht_write_rep(&p->str, s->ht_rep[k], s->ht_n[k]), ht_done = 1;
					mm_err_puts(p->str.s);""")
ht4_edit("map.c", """			for (i = seg_st; i < seg_en; ++i) {
				for (j = 0; j < s->n_reg[i]; ++j) free(s->reg[i][j].p);
				free(s->reg[i]);""", """			free(s->ht_rep[k]); // gsq-ht4
			for (i = seg_st; i < seg_en; ++i) {
				for (j = 0; j < s->n_reg[i]; ++j) free(s->reg[i][j].p);
				free(s->reg[i]);""")
ht4_edit("map.c", """		free(s->reg); free(s->n_reg); free(s->seq); // seg_off, n_seg, rep_len and frag_gap were allocated with reg; no memory leak here""", """		free(s->reg); free(s->n_reg); free(s->seq); // seg_off, n_seg, rep_len and frag_gap were allocated with reg; no memory leak here
		free(s->ht_rep); free(s->ht_n); // gsq-ht4""")
ht4_edit("map.c", """void mm_tbuf_destroy(mm_tbuf_t *b)
{
	if (b == 0) return;
	km_destroy(b->km);
	free(b);
}""", """void mm_tbuf_destroy(mm_tbuf_t *b)
{
	if (b == 0) return;
	km_destroy(b->km);
	free(b->ht_rep); // gsq-ht4
	free(b);
}""")
ht4_edit("format.c", """static void mm_sprintf_lite(kstring_t *s, const char *fmt, ...)
{""", """static void mm_sprintf_lite(kstring_t *s, const char *fmt, ...);

void mm_ht_write_rep(kstring_t *str, const uint32_t *rep, int n) // gsq-ht4: hf:B:I,bits,flags,rid,rs,re,...
{
	int i;
	if (rep == 0 || n < 2) return;
	mm_sprintf_lite(str, "\\thf:B:I");
	for (i = 0; i < n; ++i) mm_sprintf_lite(str, ",%u", rep[i]);
}

static void mm_sprintf_lite(kstring_t *s, const char *fmt, ...)
{""")

# ---------------------------------------------------------------- ht5 (5.1): where ties lie
# align/minimap2-sr/6 (engine/DESIGN.md §2.8) reuses a pair whose minimizers' occurrence lists change
# while two of its anchors meet at one reference position (bit 32), if minimap2's heap orders them as
# in the original run: the heap of collect_seed_hits_heap compares positions only, and both runs make
# the same moves until the heap pops the predecessor of a changed list's first difference. A group of
# anchors at one position with no other anchor of its strand and sequence within mg_lchain_dp's
# max_dist_x cannot matter in any order: its anchors link only to each other, across segments with
# score 1, so the group scores at most k + 1 < min_chain_score, holds no window of another anchor and
# leaves no max_ii behind it. ht5 adds to the hf report, after the intervals, per chaining pass (the
# first, then the re-chaining pass) the sequence id and position of the largest position at which a
# group that is not alone lies (0xffffffff, 0 when there is none or the pass did not run), and sets
# 1 << 18 in flags. Bit 32 still reports every group.
def ht5_edit(fn, old, new, count=1):
    """An edit of the ht5 layer (5.1), applied on top of ht4 unless --ht2, --ht3 or --ht4 is given."""
    if not HT2_ONLY and not HT3_ONLY and not HT4_ONLY:
        edit(fn, old, new, count)


ht5_edit("minimap.h", '#define MM_VERSION "2.28-r1209-gsq-ht4"', '#define MM_VERSION "2.28-r1209-gsq-ht5"')
ht5_edit("map.c", """static inline void mm_ht_anchors(const mm128_t *a, int64_t n)
{ // gsq-ht: anchors at one reference position leave the merge of occurrence lists in an order that depends on other loci
	int64_t i;
	for (i = 1; i < n; ++i)
		if (a[i].x == a[i-1].x) { mm_ht_flag |= 32; return; }
}""", """static inline uint64_t mm_ht_anchors(const mm128_t *a, int64_t n, int64_t max_dist_x)
{ // gsq-ht: anchors at one reference position leave the merge of occurrence lists in an order that depends on other loci
  // gsq-ht5: returns the largest position (rid << 32 | pos) of such a group with another anchor of its
  // strand and sequence within max_dist_x, UINT64_MAX when there is none (a group alone scores at most
  // k + 1 < min_chain_score whatever its order)
	int64_t i, j;
	uint64_t last = UINT64_MAX;
	for (i = 1; i < n; ++i) {
		int near = 0;
		if (a[i].x != a[i-1].x) continue;
		mm_ht_flag |= 32;
		for (j = i + 1; j < n && a[j].x == a[i].x; ++j) {}
		if (i >= 2 && a[i-2].x>>32 == a[i].x>>32 && a[i].x - a[i-2].x <= (uint64_t)max_dist_x) near = 1;
		if (j < n && a[j].x>>32 == a[i].x>>32 && a[j].x - a[i].x <= (uint64_t)max_dist_x) near = 1;
		if (near) {
			uint64_t x = a[i].x << 1 >> 1; // without the strand
			if (last == UINT64_MAX || x > last) last = x;
		}
		i = j - 1; // the next group starts at j or later
	}
	return last;
}""")
ht5_edit("map.c", """	int i, j, rep_len, qlen_sum, n_regs0, n_mini_pos;
""", """	int i, j, rep_len, qlen_sum, n_regs0, n_mini_pos;
	uint64_t ht_tie[2] = { UINT64_MAX, UINT64_MAX }; // gsq-ht5: per chaining pass, its last group of anchors at one position that is not alone
""")
# the first pass's groups are found where mg_lchain_dp's max_dist_x is known, just before chaining
ht5_edit("map.c", """	else a = collect_seed_hits(b->km, opt, opt->mid_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
	mm_ht_anchors(a, n_a);
""", """	else a = collect_seed_hits(b->km, opt, opt->mid_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
""")
ht5_edit("map.c", """	chn_pen_gap  = opt->chain_gap_scale * 0.01 * mi->k;
	chn_pen_skip = opt->chain_skip_scale * 0.01 * mi->k;
""", """	chn_pen_gap  = opt->chain_gap_scale * 0.01 * mi->k;
	chn_pen_skip = opt->chain_skip_scale * 0.01 * mi->k;
	ht_tie[0] = mm_ht_anchors(a, n_a, max_chain_gap_ref > opt->bw? max_chain_gap_ref : opt->bw); // gsq-ht5: mg_lchain_dp's max_dist_x
""")
ht5_edit("map.c", """			else a = collect_seed_hits(b->km, opt, opt->max_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
			mm_ht_anchors(a, n_a);
""", """			else a = collect_seed_hits(b->km, opt, opt->max_occ, mi, qname, &mv, qlen_sum, &n_a, &rep_len, &n_mini_pos, &mini_pos);
			ht_tie[1] = mm_ht_anchors(a, n_a, max_chain_gap_ref > opt->bw? max_chain_gap_ref : opt->bw); // gsq-ht5
""")
ht5_edit("map.c", """	b->ht_rep[0] = mm_ht_flag; // gsq-ht4
	b->ht_rep[1] |= (uint32_t)((b->ht_n - 2) / 3);
""", """	b->ht_rep[0] = mm_ht_flag; // gsq-ht4
	b->ht_rep[1] |= (uint32_t)((b->ht_n - 2) / 3);
	b->ht_rep[1] |= 1U<<18; // gsq-ht5: then per chaining pass where its last group not alone lies (rid, pos; rid 0xffffffff: none)
	for (i = 0; i < 2; ++i) {
		mm_ht_rep_push(b, ht_tie[i] == UINT64_MAX? 0xffffffffU : (uint32_t)(ht_tie[i] >> 32));
		mm_ht_rep_push(b, ht_tie[i] == UINT64_MAX? 0U : (uint32_t)ht_tie[i]);
	}
""")

print("patched", B, "(ht2)" if HT2_ONLY else "(ht3)" if HT3_ONLY else "(ht4)" if HT4_ONLY else "(ht5)")
