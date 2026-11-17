package gsq

import (
	"bytes"
	"encoding/binary"
	"encoding/json"
	"strings"
	"testing"
	"time"
)

// Property and rejection tests. The vector files contain only valid proofs and canonical trees,
// so these tests exercise the rejection paths of the verifiers and of CheckTree directly.

func newPropTally(t *testing.T, name string) *tally { return newTallyIn(t, secProp, name) }

// splitmix is the SplitMix64 generator (Mix64 is its finalizer): test data for the property tests.
type splitmix struct{ s uint64 }

func (r *splitmix) next() uint64 {
	r.s += 0x9E3779B97F4A7C15
	return Mix64(r.s)
}

func randomDNA(seed uint64, n int) []byte {
	r := &splitmix{seed}
	codes := make([]byte, n)
	for i := range codes {
		codes[i] = from2bit[r.next()&3]
	}
	return codes
}

func TestPropVerifyRangeRejectsTampering(t *testing.T) {
	c := newPropTally(t, "p:range_verify")
	defer c.done()
	codes := randomDNA(1, 120000)
	for i := 50000; i < 70000; i++ {
		codes[i] = 15 // an N run: repeated identical leaves
	}
	tr, err := Build(codes, DNA)
	if err != nil {
		t.Fatal(err)
	}
	base, err := Prove(tr, 40000, 90000)
	if err != nil {
		t.Fatal(err)
	}
	clone := func() *RangeProof {
		p := *base
		p.Nodes = append([]HexBytes(nil), base.Nodes...)
		p.Leaves = append([]HexBytes(nil), base.Leaves...)
		return &p
	}
	flip := func(x HexBytes, i int) HexBytes {
		y := append(HexBytes(nil), x...)
		y[i] ^= 1
		return y
	}
	cases := []struct {
		name  string
		valid bool
		f     func(p *RangeProof)
	}{
		{"untouched", true, func(p *RangeProof) {}},
		{"empty range", true, func(p *RangeProof) { p.Start, p.End = 7, 7 }},
		{"leaves duplicated", true, func(p *RangeProof) { p.Leaves = append(p.Leaves, p.Leaves...) }},
		{"leaf byte flipped", false, func(p *RangeProof) { p.Leaves[0] = flip(p.Leaves[0], 40) }},
		{"leaf length field", false, func(p *RangeProof) { p.Leaves[1] = flip(p.Leaves[1], 4) }},
		{"node byte flipped", false, func(p *RangeProof) { p.Nodes[0] = flip(p.Nodes[0], 50) }},
		{"leaf dropped", false, func(p *RangeProof) { p.Leaves = p.Leaves[:len(p.Leaves)-1] }},
		{"node dropped", false, func(p *RangeProof) { p.Nodes = p.Nodes[:len(p.Nodes)-1] }},
		{"n changed", false, func(p *RangeProof) { p.N++ }},
		{"profile changed", false, func(p *RangeProof) { p.Profile = RNA }},
		{"undefined profile", false, func(p *RangeProof) { p.Profile = 9 }},
		{"top changed", false, func(p *RangeProof) { p.Top = Hash{} }},
		{"id changed", false, func(p *RangeProof) { p.ID[0] ^= 1 }},
		{"end beyond n", false, func(p *RangeProof) { p.End = p.N + 1 }},
		{"start after end", false, func(p *RangeProof) { p.Start = p.End + 1 }},
		{"range outside the proof", false, func(p *RangeProof) { p.Start, p.End = 0, 10 }},
	}
	for _, cs := range cases {
		p := clone()
		cs.f(p)
		_, err := VerifyRange(p)
		c.vector()
		c.check((err == nil) == cs.valid, "%s: valid=%v, err=%v", cs.name, cs.valid, err)
	}
	// a node at the wrong level: a level-3 top over a level-1 node
	leafA, _ := EncodeLeaf(Nuc, codes[:1000])
	leafB, _ := EncodeLeaf(Nuc, codes[1000:2000])
	n1, _ := EncodeNode(1, []Item{{LeafHash(leafA), 1000}, {LeafHash(leafB), 1000}})
	top, _ := EncodeNode(3, []Item{{K(n1), 2000}, {K(n1), 2000}})
	p := &RangeProof{ID: SeqID(DNA, 4000, K(top)), Profile: DNA, N: 4000, Top: K(top), Start: 0, End: 10,
		Nodes: []HexBytes{top, n1}, Leaves: []HexBytes{leafA, leafB}}
	_, err = VerifyRange(p)
	c.vector()
	c.check(err != nil, "a child node one level too low must be rejected")
	// a path whose node levels do not count down to the leaf
	pth := &PathProof{Pos: 5, Nodes: []HexBytes{top, n1}, Leaf: leafA}
	_, _, err = VerifyPath(SeqID(DNA, 4000, K(top)), DNA, 4000, K(top), pth)
	c.vector()
	c.check(err != nil, "a path that skips a level")
	// a leaf under a level-2 node
	top2, _ := EncodeNode(2, []Item{{LeafHash(leafA), 1000}, {LeafHash(leafB), 1000}})
	p = &RangeProof{ID: SeqID(DNA, 2000, K(top2)), Profile: DNA, N: 2000, Top: K(top2), Start: 0, End: 10,
		Nodes: []HexBytes{top2}, Leaves: []HexBytes{leafA}}
	_, err = VerifyRange(p)
	c.vector()
	c.check(err != nil, "a leaf at an internal level must be rejected")
	// a protein leaf in a DNA proof
	pl, _ := EncodeLeaf(AA, []byte{1, 2, 3})
	p = &RangeProof{ID: SeqID(DNA, 3, LeafHash(pl)), Profile: DNA, N: 3, Top: LeafHash(pl), Start: 0, End: 3,
		Leaves: []HexBytes{pl}}
	_, err = VerifyRange(p)
	c.vector()
	c.check(err != nil, "a leaf of another family must be rejected")

	// path proofs
	pp, _ := ProvePath(tr, 60000)
	_, _, err = VerifyPath(tr.ID(), DNA, tr.N, tr.Top(), pp)
	c.vector()
	c.check(err == nil, "path proof: %v", err)
	bad := *pp
	bad.Nodes = append([]HexBytes(nil), pp.Nodes...)
	bad.Nodes[len(bad.Nodes)-1] = flip(bad.Nodes[len(bad.Nodes)-1], 30)
	_, _, err = VerifyPath(tr.ID(), DNA, tr.N, tr.Top(), &bad)
	c.vector()
	c.check(err != nil, "path proof with a flipped node byte")
	bad = *pp
	bad.Pos = tr.N
	_, _, err = VerifyPath(tr.ID(), DNA, tr.N, tr.Top(), &bad)
	c.vector()
	c.check(err != nil, "path proof beyond n")
	bad = *pp
	bad.Nodes = pp.Nodes[1:]
	_, _, err = VerifyPath(tr.ID(), DNA, tr.N, tr.Top(), &bad)
	c.vector()
	c.check(err != nil, "path proof without its top node")
	other, _ := Build(randomDNA(2, 1000), DNA)
	_, _, err = VerifyPath(other.ID(), DNA, tr.N, tr.Top(), pp)
	c.vector()
	c.check(err != nil, "path proof checked against the id of another sequence")
}

func TestPropCheckTreeRejects(t *testing.T) {
	c := newPropTally(t, "p:check_tree")
	defer c.done()
	codes := randomDNA(2, 60000)
	tr, err := Build(codes, DNA)
	if err != nil {
		t.Fatal(err)
	}
	objs := map[Hash][]byte{}
	for h, b := range tr.Objects {
		objs[h] = b
	}
	get := func(h Hash) []byte { return objs[h] }
	_, err = CheckTree(DNA, tr.N, tr.Top(), get)
	c.vector()
	c.check(err == nil, "canonical tree: %v", err)
	_, err = CheckTree(PROTEIN, tr.N, tr.Top(), get)
	c.vector()
	c.check(err != nil, "leaves of another family")
	_, err = CheckTree(DNA, tr.N+1, tr.Top(), get)
	c.vector()
	c.check(err != nil, "wrong length")

	rebuild := func(leaves []Item) Hash {
		levels, err := BuildLevels(leaves, objs, 0)
		if err != nil {
			t.Fatal(err)
		}
		return levels[len(levels)-1][0].Hash
	}
	// re-cut the first leaf one symbol early: hashes are consistent but the cut is illegal
	c0, c1 := tr.Cuts[0], tr.Cuts[1]
	l1, _ := EncodeLeaf(Nuc, codes[:c0-1])
	l2, _ := EncodeLeaf(Nuc, codes[c0-1:c1])
	objs[LeafHash(l1)], objs[LeafHash(l2)] = l1, l2
	leaves := append([]Item{{LeafHash(l1), uint64(c0 - 1)}, {LeafHash(l2), uint64(c1 - c0 + 1)}}, tr.Leaves()[2:]...)
	_, err = CheckTree(DNA, tr.N, rebuild(leaves), get)
	c.vector()
	c.check(err != nil, "a leaf cut one symbol early")

	// a top node with a single child above the canonical top
	wrap, _ := EncodeNode(tr.Depth()+1, []Item{{tr.Top(), tr.N}})
	objs[K(wrap)] = wrap
	_, err = CheckTree(DNA, tr.N, K(wrap), get)
	c.vector()
	c.check(err != nil, "a top node with one child")

	// the canonical leaves plus an empty trailing leaf. Take a prefix that ends at a canonical cut,
	// so its last leaf is valid as non-last too: then every other local check passes (THEORY
	// Theorem 2) and only the rule that no child is empty rejects the tree. The node is encoded by
	// hand, since EncodeNode refuses an empty child.
	prefix := codes[:tr.Cuts[2]]
	pt, _ := Build(prefix, DNA)
	for h, b := range pt.Objects {
		objs[h] = b
	}
	empty, _ := EncodeLeaf(Nuc, nil)
	objs[LeafHash(empty)] = empty
	pl := pt.Leaves()
	node := []byte{DNode, 1, byte(len(pl) + 1)}
	for _, it := range pl {
		node = binary.BigEndian.AppendUint64(node, it.Len)
		node = append(node, it.Hash[:]...)
	}
	node = binary.BigEndian.AppendUint64(node, 0)
	eh := LeafHash(empty)
	node = append(node, eh[:]...)
	objs[K(node)] = node
	_, err = CheckTree(DNA, pt.N, pt.Top(), get)
	c.vector()
	c.check(err == nil && len(pl) == 3, "prefix tree: %v", err)
	_, err = CheckTree(DNA, pt.N, K(node), get)
	c.vector()
	c.check(err != nil, "an empty trailing leaf")
	lv := tr.Leaves()

	// a non-canonical grouping: the leaves in pairs (the last group takes the remainder), every node
	// at level 1 and the levels above built canonically, so that only the grouping rule is broken
	var pairs []Item
	for i := 0; i < len(lv); {
		j := i + 2
		if len(lv)-j < 2 {
			j = len(lv)
		}
		nd, _ := EncodeNode(1, lv[i:j])
		objs[K(nd)] = nd
		var span uint64
		for _, it := range lv[i:j] {
			span += it.Len
		}
		pairs = append(pairs, Item{K(nd), span})
		i = j
	}
	upper, err := BuildLevels(pairs, objs, 1)
	if err != nil {
		t.Fatal(err)
	}
	_, err = CheckTree(DNA, tr.N, upper[len(upper)-1][0].Hash, get)
	c.vector()
	c.check(len(lv) >= 6 && err != nil, "a grouping that ignores the flags (%v)", err)

	// node encoding rules
	_, _, err = DecodeNode(append([]byte{DNode, 1, 65}, make([]byte, 40*65)...))
	c.vector()
	c.check(err != nil, "a node of 65 children")
	_, _, err = DecodeNode([]byte{DNode, 0, 1})
	c.vector()
	c.check(err != nil, "a node at level 0")
}

func TestPropLookupRejects(t *testing.T) {
	c := newPropTally(t, "p:lookup_verify")
	defer c.done()
	var recs [][]byte
	for i := 0; i < 300; i++ {
		k := []byte{'K', byte('0' + i/100), byte('0' + i/10%10), byte('0' + i%10)}
		r, _ := MapRecord(k, []byte{byte(i)})
		recs = append(recs, r)
	}
	mp, err := BuildRTree(KindMap, recs, true)
	if err != nil {
		t.Fatal(err)
	}
	res, _ := mp.Lookup([]byte("K1005")) // between K100 and K101
	_, found, err := VerifyLookup(res, []byte("K1005"))
	c.vector()
	c.check(err == nil && !found, "absence: %v", err)
	far := *res
	far.Right, _ = mp.ProveIndex(res.Right.Index + 1)
	_, _, err = VerifyLookup(&far, []byte("K1005"))
	c.vector()
	c.check(err != nil, "brackets that are not adjacent")
	_, _, err = VerifyLookup(res, []byte("K1010"))
	c.vector()
	c.check(err != nil, "a key outside its brackets")
	pres, _ := mp.Lookup([]byte("K123"))
	_, _, err = VerifyLookup(pres, []byte("K124"))
	c.vector()
	c.check(err != nil, "a present record under another key")
	only := LookupResult{Left: res.Left, Key: res.Key}
	_, _, err = VerifyLookup(&only, []byte("K1005"))
	c.vector()
	c.check(err != nil, "a left bracket that is not the last record")
	rp, _ := mp.ProveIndex(17)
	rp.Index = 18
	rec, err := VerifyIndex(rp)
	c.vector()
	// the page of record 17 proves its neighbours on the same page too, never another record
	c.check(err != nil || bytes.Equal(rec, recs[18]), "an inclusion proof read at a neighbouring index")
	rp.Index = mp.Count
	_, err = VerifyIndex(rp)
	c.check(err != nil, "an index beyond the count")
	// a record proof whose node levels do not count down to the page
	p1, _ := EncodePage(recs[:3])
	p2, _ := EncodePage(recs[3:6])
	n1, _ := EncodeNode(1, []Item{{PageHash(p1), 3}, {PageHash(p2), 3}})
	top, _ := EncodeNode(3, []Item{{K(n1), 6}, {K(n1), 6}})
	skip := &RecordProof{RTree: RTreeID(KindList, 12, K(top)), RKind: KindList, Count: 12, Top: K(top),
		Index: 1, Nodes: []HexBytes{top, n1}, Page: p1}
	_, err = VerifyIndex(skip)
	c.vector()
	c.check(err != nil, "a record proof that skips a level")
	rp, _ = mp.ProveIndex(17)
	rp.Page = append(HexBytes(nil), rp.Page...)
	rp.Page[10] ^= 1
	_, err = VerifyIndex(rp)
	c.vector()
	c.check(err != nil, "a flipped page byte")
}

func TestPropLeafBijection(t *testing.T) {
	c := newPropTally(t, "p:leaf_bijection")
	defer c.done()
	r := &splitmix{9}
	for i := 0; i < 24; i++ {
		var fam Family
		var codes []byte
		n := int(r.next() % 400)
		switch i % 3 {
		case 0:
			fam = Nuc
			codes = make([]byte, n)
			for j := range codes {
				codes[j] = from2bit[r.next()&3]
				if r.next()%40 == 0 {
					codes[j] = byte(r.next() % 16)
				}
			}
		case 1:
			fam = AA
			codes = make([]byte, n)
			for j := range codes {
				codes[j] = byte(r.next() % 28)
			}
		default:
			fam = Byte
			codes = make([]byte, n)
			for j := range codes {
				codes[j] = byte(0x21 + r.next()%94)
			}
		}
		leaf, err := EncodeLeaf(fam, codes)
		if err != nil {
			t.Fatal(err)
		}
		f2, c2, err := DecodeLeaf(leaf)
		c.vector()
		c.check(err == nil && f2 == fam && bytes.Equal(c2, codes), "round trip %d", i)
		ok := true
		for b := 0; b < len(leaf); b++ {
			for bit := 0; bit < 8; bit++ {
				m := append([]byte(nil), leaf...)
				m[b] ^= 1 << bit
				f3, c3, err := DecodeLeaf(m)
				if err != nil {
					continue
				}
				// a flip may give another valid leaf, never a second encoding of the same codes
				re, _ := EncodeLeaf(f3, c3)
				ok = ok && bytes.Equal(re, m) && !(f3 == fam && bytes.Equal(c3, codes))
			}
		}
		c.check(ok, "single-bit flips of leaf %d", i)
	}
}

func TestPropDeltaScripts(t *testing.T) {
	c := newPropTally(t, "p:delta_scripts")
	defer c.done()
	rec := func(pos, del uint64, shift int64, ins []byte) []byte {
		r, _ := EncodeDeltaRecord(pos, del, shift, byte(len(ins)), ins)
		return r
	}
	cases := []struct {
		name  string
		recs  [][]byte
		valid bool
	}{
		{"canonical", [][]byte{rec(5, 1, 0, []byte{8}), rec(10, 0, 0, []byte{1, 2})}, true},
		{"touching edits", [][]byte{rec(5, 1, 0, []byte{8}), rec(6, 1, 0, []byte{1})}, false},
		{"overlapping edits", [][]byte{rec(5, 3, 0, nil), rec(6, 1, -3, []byte{1})}, false},
		{"unsorted", [][]byte{rec(10, 1, 0, []byte{8}), rec(5, 1, 0, []byte{1})}, false},
		{"no-op", [][]byte{rec(5, 0, 0, nil)}, false},
		{"wrong running shift", [][]byte{rec(5, 1, 0, []byte{8, 8}), rec(10, 0, 0, []byte{1})}, false},
		{"code outside the alphabet", [][]byte{rec(5, 1, 0, []byte{16})}, false},
	}
	for _, cs := range cases {
		_, err := FromRecords(cs.recs, nil, Nuc)
		c.vector()
		c.check((err == nil) == cs.valid, "%s: %v", cs.name, err)
	}
	_, err := Apply(make([]byte, 10), []Edit{{8, 3, nil}})
	c.vector()
	c.check(err != nil, "an edit beyond the base")
	_, err = Canonicalize([]Edit{{2, 4, nil}, {3, 1, []byte{1}}}, 10)
	c.vector()
	c.check(err != nil, "overlapping edits")
	got, err := Canonicalize([]Edit{{5, 0, []byte{1}}, {5, 0, []byte{2}}, {3, 2, []byte{4}}, {9, 0, nil}}, 10)
	c.vector()
	c.check(err == nil && editsEqual(got, []Edit{{3, 2, []byte{4, 1, 2}}}), "touching edits merge in order: %v", got)
}

// Bounding the work (SPEC §6). A header with a huge n hashes to its own id like any other:
// verification must fail on the missing objects instead of allocating the claimed range. A forged
// id over a tree that repeats one subtree is even a valid proof of a huge range, which only the
// caller's bound (VerifyRangeMax) refuses before the work.
func TestPropVerifyRangeHugeHeader(t *testing.T) {
	c := newPropTally(t, "p:huge_header")
	defer c.done()
	leaf, _ := EncodeLeaf(Nuc, []byte{1, 2, 4, 8})
	top := LeafHash(leaf)
	n := uint64(1) << 62
	p := &RangeProof{ID: SeqID(DNA, n, top), Profile: DNA, N: n, Top: top, Start: 0, End: n,
		Leaves: []HexBytes{leaf}}
	_, err := VerifyRange(p)
	c.vector()
	c.check(err != nil, "a header claiming 2^62 symbols over a 4-symbol leaf")

	// four levels of 64 copies of one node over one 1000-symbol leaf: 64^4 * 1000 (about 1.7e10)
	// symbols in five objects
	leaf = mustEncodeLeaf(t, randomDNA(7, 1000))
	h, span := LeafHash(leaf), uint64(1000)
	var nodes []HexBytes
	for lvl := 1; lvl <= 4; lvl++ {
		kids := make([]Item, GMax)
		for i := range kids {
			kids[i] = Item{h, span}
		}
		nd, err := EncodeNode(lvl, kids)
		if err != nil {
			t.Fatal(err)
		}
		nodes = append([]HexBytes{nd}, nodes...)
		h, span = K(nd), span*GMax
	}
	forged := func(start, end uint64) *RangeProof {
		return &RangeProof{ID: SeqID(DNA, span, h), Profile: DNA, N: span, Top: h, Start: start, End: end,
			Nodes: nodes, Leaves: []HexBytes{leaf}}
	}
	codes, err := VerifyRangeMax(forged(span-1500, span-500), 1000)
	c.vector()
	c.check(err == nil && len(codes) == 1000, "a range of exactly the bound verifies: %v", err)
	_, err = VerifyRangeMax(forged(span-1500, span-499), 1000)
	c.vector()
	if c.check(err != nil, "a claim one symbol above the bound is refused") {
		// only once the bound holds: without it, this walk would rebuild 1.7e10 symbols
		t0 := time.Now()
		_, err = VerifyRangeMax(forged(0, span), 300_000_000)
		c.vector()
		c.check(err != nil && time.Since(t0) < time.Second, "a claim of %d symbols is refused at once", span)
	}

	// a real proof: the bound is on end - start
	tr, err := Build(randomDNA(8, 50000), DNA)
	if err != nil {
		t.Fatal(err)
	}
	pr, _ := Prove(tr, 1000, 41000)
	_, err = VerifyRangeMax(pr, 40000)
	c.vector()
	c.check(err == nil, "a bound equal to end - start: %v", err)
	_, err = VerifyRangeMax(pr, 39999)
	c.vector()
	c.check(err != nil, "a bound one below end - start")
}

func mustEncodeLeaf(t *testing.T, codes []byte) []byte {
	t.Helper()
	leaf, err := EncodeLeaf(Nuc, codes)
	if err != nil {
		t.Fatal(err)
	}
	return leaf
}

// Where the port follows SPEC rather than the published Python reference (see README, "Notes on
// the reference and the spec"), and the one place where the vectors decide the other way.
func TestPropSpecRules(t *testing.T) {
	c := newPropTally(t, "p:spec_rules")
	defer c.done()
	norm := func(s string, p Profile) []byte {
		codes, _, err := Normalize([]byte(s), p)
		if err != nil {
			t.Fatal(err)
		}
		return codes
	}
	// a leaf one symbol longer than its family's Lmax, every other rule kept, is rejected (§3, §4,
	// §14: no tree can hold it); at exactly Lmax it decodes
	for _, x := range []struct {
		f    Family
		over []byte
	}{{Nuc, norm(strings.Repeat("NR", 8192)+"N", DNA)}, {AA, norm(strings.Repeat("A", 8193), PROTEIN)},
		{Byte, norm(strings.Repeat("A", 16385), TEXT)}} {
		leaf, err := EncodeLeaf(x.f, x.over)
		if err != nil {
			t.Fatal(err)
		}
		_, _, err = DecodeLeaf(leaf)
		c.vector()
		c.check(err != nil, "%s leaf of Lmax+1 symbols", x.f)
		at, _ := EncodeLeaf(x.f, x.over[:len(x.over)-1])
		_, _, err = DecodeLeaf(at)
		c.check(err == nil, "%s leaf of Lmax symbols: %v", x.f, err)
	}
	// a page holds at most R_MAX records (§7)
	recs := make([][]byte, 65)
	for i := range recs {
		recs[i] = []byte{byte(i)}
	}
	page, _ := EncodePage(recs)
	_, err := DecodePage(page)
	c.vector()
	c.check(err != nil, "a page of 65 records")
	page, _ = EncodePage(recs[:64])
	_, err = DecodePage(page)
	c.check(err == nil, "a page of 64 records: %v", err)
	// derivation parameters (§9): exact lengths, one input except CONCAT, frames 0..2, tables 1
	// and 11, CONVERT between DNA and RNA only
	x := norm("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", DNA)
	dna, rna := Input{DNA, x}, Input{RNA, x}
	for _, d := range []struct {
		name   string
		op     int
		inputs []Input
		params []byte
		ok     bool
	}{
		{"slice", OpSlice, []Input{dna}, SliceParams(3, 9), true},
		{"slice with 15 parameter bytes", OpSlice, []Input{dna}, SliceParams(3, 9)[:15], false},
		{"slice with 17 parameter bytes", OpSlice, []Input{dna}, append(SliceParams(3, 9), 0), false},
		{"slice of two inputs", OpSlice, []Input{dna, dna}, SliceParams(3, 9), false},
		{"concat of three inputs", OpConcat, []Input{dna, dna, dna}, nil, true},
		{"concat with a parameter byte", OpConcat, []Input{dna, dna}, []byte{0}, false},
		{"concat of no input", OpConcat, nil, nil, false},
		{"concat of DNA and RNA", OpConcat, []Input{dna, rna}, nil, false},
		{"revcomp with a parameter byte", OpRevcomp, []Input{dna}, []byte{0}, false},
		{"translate frame 2", OpTranslate, []Input{dna}, TranslateParams(2, 11, true), true},
		{"translate frame 3", OpTranslate, []Input{dna}, TranslateParams(3, 1, false), false},
		{"translate table 2", OpTranslate, []Input{dna}, TranslateParams(0, 2, false), false},
		{"translate with 4 parameter bytes", OpTranslate, []Input{dna}, []byte{0, 1, 0, 0}, false},
		{"translate to_stop 2", OpTranslate, []Input{dna}, []byte{0, 1, 2}, false},
		{"translate of a protein", OpTranslate, []Input{{PROTEIN, []byte{1, 2, 3}}}, TranslateParams(0, 1, false), false},
		{"convert DNA to RNA", OpConvert, []Input{dna}, []byte{byte(RNA)}, true},
		{"convert RNA to DNA", OpConvert, []Input{rna}, []byte{byte(DNA)}, true},
		{"convert DNA to DNA", OpConvert, []Input{dna}, []byte{byte(DNA)}, false},
		{"convert RNA to RNA", OpConvert, []Input{rna}, []byte{byte(RNA)}, false},
		{"convert DNA to protein", OpConvert, []Input{dna}, []byte{byte(PROTEIN)}, false},
		{"apply with 31 parameter bytes", OpApply, []Input{dna}, make([]byte, 31), false},
		{"op 7", 7, []Input{dna}, nil, false},
	} {
		_, _, err := RunOp(d.op, d.inputs, d.params, nil)
		c.vector()
		c.check((err == nil) == d.ok, "%s: ok=%v, err=%v", d.name, d.ok, err)
	}
	// the member names of an assembly are distinct (§7): a writer refuses a repeated name
	asm := func(names ...string) [][]byte {
		var out [][]byte
		for i, nm := range names {
			r, err := AssemblyRecord(nm, K([]byte{byte(i)}), uint64(100+i), nil)
			if err != nil {
				t.Fatal(err)
			}
			out = append(out, r)
		}
		return out
	}
	_, err = BuildRTree(KindAssembly, asm("chr1", "chr2", "chr3", "chr2", "chr1"), true)
	c.vector()
	c.check(err != nil && strings.Contains(err.Error(), "assembly member names must be unique ('chr1' repeats)"),
		"an assembly that repeats a name is refused, naming the first repeated name: %v", err)
	_, err = BuildRTree(KindAssembly, asm("chr1", "chr2", "chr3"), true)
	c.check(err == nil, "an assembly of distinct names: %v", err)
	// a record proof's kind is 1 to 255 (records.verify_index): a tree of kind 0 proves nothing
	zt, _ := BuildRTree(0, [][]byte{[]byte("a"), []byte("b")}, false)
	zp, _ := zt.ProveIndex(1)
	_, err = VerifyIndex(zp)
	c.vector()
	c.check(err != nil && strings.Contains(err.Error(), "rkind and count are integers (u8, u64)"), "a record proof of kind 0: %v", err)
	var zj RecordProof
	c.check(json.Unmarshal(toJSON(t, zp), &zj) != nil, "a record proof of kind 0 is refused when read")
	zt, _ = BuildRTree(KindList, [][]byte{[]byte("a"), []byte("b")}, false)
	zp, _ = zt.ProveIndex(1)
	err = json.Unmarshal(toJSON(t, zp), &zj)
	if err == nil {
		_, err = VerifyIndex(&zj)
	}
	c.check(err == nil, "a record proof of kind 6 reads back and verifies: %v", err)
	// at most 8 parents (§10.1)
	_, err = CommitID(Hash{}, make([]Hash, 9), [20]byte{}, 0, Hash{})
	c.vector()
	c.check(err != nil, "a commit with 9 parents")
	_, err = CommitID(Hash{}, make([]Hash, 8), [20]byte{}, 0, Hash{})
	c.check(err == nil, "a commit with 8 parents")
	// refget: every symbol must render as A-Z (§11)
	for _, s := range []string{"Hello", "abc", "ACGT1"} {
		_, ok := RefgetID(norm(s, TEXT), TEXT)
		c.vector()
		c.check(!ok, "TEXT %q has no refget alias", s)
	}
	_, ok := RefgetID(norm("HELLOWORLD", TEXT), TEXT)
	c.check(ok, "TEXT HELLOWORLD has a refget alias")
	// a record index is unsigned and below count: "index": -1 is refused
	var rp RecordProof
	err = json.Unmarshal([]byte(`{"rtree":"0x`+strings.Repeat("00", 32)+`","rkind":6,"count":3,"top":"0x`+
		strings.Repeat("00", 32)+`","index":-1,"nodes":[],"page":"0x10000000"}`), &rp)
	c.vector()
	c.check(err != nil, "a record proof with index -1")
	// the vectors decide the empty leaf: valid as last (as the lone top of an empty sequence), while
	// SPEC §4 words "valid as last" with 1 <= L
	c.vector()
	c.check(LeafIsValid(nil, Nuc, true) && !LeafIsValid(nil, Nuc, false), "the empty leaf")
}

// Canonical metadata JSON (SPEC §10.1) beyond the vectors: both entry points, every refusal, and a
// surrogate pair whose low half has its bit 9 set.
func TestPropCanonicalJSON(t *testing.T) {
	c := newPropTally(t, "p:canonical_json")
	defer c.done()
	for _, x := range []struct{ in, want string }{
		{`{"e":"\ud83d\ude00 \ud834\udd1e"}`, `{"e":"\ud83d\ude00 \ud834\udd1e"}`},
		{"[\"\u00e9\u20ac\U0001f600\"]", `["\u00e9\u20ac\ud83d\ude00"]`},
		{`{"b":[-0,0,-9007199254740991],"a":"\u0000\u001f\u007f/\u00ff"}`, `{"a":"\u0000\u001f\u007f/\u00ff","b":[0,0,-9007199254740991]}`},
		{` { "x" : [ true , false , null ] } `, `{"x":[true,false,null]}`},
	} {
		c.vector()
		got, err := CanonicalJSONText([]byte(x.in))
		c.check(err == nil && string(got) == x.want, "%s: got %s (%v), want %s", x.in, got, err, x.want)
	}
	for _, in := range []string{
		`{"x":"\ud800zzdc00"}`,     // a high surrogate not followed by \u
		`{"x":"\ud800\u0041"}`,     // a high surrogate followed by a non-surrogate
		`{"x":"\udc00"}`,           // a lone low surrogate
		"{\"x\":\"a\x01b\"}",       // a raw control character
		"{\"x\":\"\xff\"}",         // invalid UTF-8
		"{\"x\":\"\xed\xa0\x80\"}", // a surrogate encoded in UTF-8
		`{"a":1,"a":2}`,            // a repeated key (keys are distinct)
		`{"x":1e3}`, `{"x":1.0}`, `{"x":-0.0}`, `[01]`, `[+1]`, `[NaN]`, `[Infinity]`,
		`{"x":1} {}`, `{"x":1`, `[1,]`, `{"x" 1}`, `"\x"`,
	} {
		c.vector()
		_, err := CanonicalJSONText([]byte(in))
		c.check(err != nil, "%q must be refused", in)
	}
	// texts: UTF-8 without a byte-order mark (a BOM inside a string is a character like any other)
	for _, x := range []struct {
		in string
		ok bool
	}{
		{"\xef\xbb\xbf{}", false}, {" \xef\xbb\xbf{}", false}, {"{}\xef\xbb\xbf", false}, {"[\"\xef\xbb\xbf\"]", true},
		{"[\"\xc3\"]", false}, {"[\"\xf4\x90\x80\x80\"]", false}, {"[\"\xe0\x80\xaf\"]", false},
	} {
		c.vector()
		_, err := ParseMetadataJSON([]byte(x.in))
		c.check((err == nil) == x.ok, "%q: ok=%v, err=%v", x.in, x.ok, err)
	}
	// nesting: at most 32 arrays and objects deep ("[[]]" is two deep), in values and in texts
	// alike; deep(d) is a value d deep, alternating arrays and objects, and its canonical text
	deep := func(d int) (any, string) {
		var v any = []any{}
		s := "[]"
		for i := 1; i < d; i++ {
			if i%2 == 0 {
				v, s = []any{v}, "["+s+"]"
			} else {
				v, s = map[string]any{"k": v}, `{"k":`+s+"}"
			}
		}
		return v, s
	}
	for _, d := range []int{1, 2, 31, 32, 33, 34} {
		v, s := deep(d)
		got, err := CanonicalJSON(v)
		c.vector()
		if d <= MaxJSONDepth {
			c.check(err == nil && string(got) == s, "a value %d deep: %s (%v)", d, got, err)
		} else {
			c.check(err != nil, "a value %d deep must be refused", d)
		}
		got, err = CanonicalJSONText([]byte(s))
		c.vector()
		c.check((err == nil && string(got) == s) == (d <= MaxJSONDepth), "a text %d deep: %v", d, err)
	}
	for _, x := range []struct {
		text  string
		depth int
		ok    bool
	}{
		{strings.Repeat(`{"a":`, 32) + "1" + strings.Repeat("}", 32), 32, true},
		{strings.Repeat(`{"a":`, 33) + "1" + strings.Repeat("}", 33), 33, false},
		{strings.Repeat("[", 33) + strings.Repeat("]", 33), 33, false},
		{strings.Repeat("[", 100000), 100000, false}, // refused at depth 33, long before the end
	} {
		c.vector()
		_, err := CanonicalJSONText([]byte(x.text))
		c.check((err == nil) == x.ok, "a text %d deep: ok=%v, err=%v", x.depth, x.ok, err)
	}
	// the value entry point checks the same rules
	for _, x := range []struct {
		name string
		v    any
	}{
		{"a non-ASCII key", map[string]any{"\u043a\u043b\u044e\u0447": 1}},
		{"an integer above 2^53 - 1", map[string]any{"x": int64(1) << 53}},
		{"a uint64", uint64(1) << 60},
		{"a float", 7.0},
		{"invalid UTF-8", "a\xffb"},
		{"a non-integral json.Number", json.Number("1.5")},
		{"an unsupported type", struct{}{}},
	} {
		c.vector()
		_, err := CanonicalJSON(x.v)
		c.check(err != nil, "CanonicalJSON(%s) must be refused", x.name)
	}
	_, err := ParseMetadataJSON([]byte(`{"\u043a\u043b\u044e\u0447": 1}`))
	c.vector()
	c.check(err != nil, "ParseMetadataJSON of a non-ASCII key must be refused")
	got, err := CanonicalJSON(map[string]any{"n": json.Number("9007199254740991"), "s": []string{"\u00e9"}})
	c.vector()
	c.check(err == nil && string(got) == `{"n":9007199254740991,"s":["\u00e9"]}`, "value entry point: %s %v", got, err)
}
