package gsq

import (
	"bytes"
	"encoding/binary"
	"encoding/json"
	"fmt"
	"os"
	"path/filepath"
	"reflect"
	"sort"
	"strconv"
	"strings"
	"sync"
	"testing"
	"time"
)

// Conformance tests: every value of tests/vectors/core_vectors.json, layer_vectors.json,
// extra_vectors.json (extra_test.go) and splice_vectors.json (splice_test.go), counted per file,
// plus the port's own property tests (properties_test.go, splice_test.go, maps_test.go,
// compact_test.go).

// vectorDir is the repository's vector directory; GSQ_VECTORS overrides it.
func vectorDir() string {
	if d := os.Getenv("GSQ_VECTORS"); d != "" {
		return d
	}
	return "../../tests/vectors"
}

// ---------------------------------------------------------------------------- tallies

const (
	secCore = iota
	secLayer
	secExtra
	secSplice
	secProp
)

var sectionTitles = []string{
	"tests/vectors/core_vectors.json",
	"tests/vectors/layer_vectors.json",
	"tests/vectors/extra_vectors.json",
	"tests/vectors/splice_vectors.json",
	"port-local property and rejection tests (properties_test.go, splice_test.go, maps_test.go, compact_test.go)",
}

type groupCount struct {
	name        string
	vectors     int
	pass, total int
	section     int
}

var (
	tallyMu sync.Mutex
	tallies []*groupCount
)

type tally struct {
	t *testing.T
	g *groupCount
}

func newTallyIn(t *testing.T, section int, name string) *tally {
	g := &groupCount{name: name, section: section}
	tallyMu.Lock()
	tallies = append(tallies, g)
	tallyMu.Unlock()
	return &tally{t, g}
}

func newCoreTally(t *testing.T, name string) *tally  { return newTallyIn(t, secCore, name) }
func newLayerTally(t *testing.T, name string) *tally { return newTallyIn(t, secLayer, name) }

// vector counts one vector (one case of the group).
func (c *tally) vector() { c.g.vectors++ }

// check counts one compared value.
func (c *tally) check(ok bool, format string, a ...any) bool {
	c.t.Helper()
	c.g.total++
	if ok {
		c.g.pass++
	} else {
		c.t.Errorf("%s: %s", c.g.name, fmt.Sprintf(format, a...))
	}
	return ok
}

func (c *tally) eqHex(got []byte, want string, what string) bool {
	c.t.Helper()
	g := Hex(got)
	return c.check(g == want, "%s: got %.80s want %.80s", what, g, want)
}

func (c *tally) done() {
	c.t.Logf("%-20s %4d vectors  %5d/%d checks passed", c.g.name, c.g.vectors, c.g.pass, c.g.total)
}

func TestMain(m *testing.M) {
	code := m.Run()
	if len(tallies) > 0 {
		var b strings.Builder
		for sec, title := range sectionTitles {
			var tv, tp, tt int
			first := true
			for _, g := range tallies {
				if g.section != sec {
					continue
				}
				if first {
					fmt.Fprintf(&b, "\n%s\n%-20s %8s %16s\n", title, "group", "vectors", "checks passed")
					first = false
				}
				mark := ""
				if g.pass != g.total {
					mark = "  FAIL"
				}
				fmt.Fprintf(&b, "%-20s %8d %10d/%-5d%s\n", g.name, g.vectors, g.pass, g.total, mark)
				tv, tp, tt = tv+g.vectors, tp+g.pass, tt+g.total
			}
			if !first {
				fmt.Fprintf(&b, "%-20s %8d %10d/%-5d\n", "total", tv, tp, tt)
			}
		}
		fmt.Print(b.String())
	}
	os.Exit(code)
}

// ---------------------------------------------------------------------------- loading

var (
	loadMu   sync.Mutex
	vecFiles = map[string]map[string]json.RawMessage{}
)

func vectorFile(t testing.TB, name string) map[string]json.RawMessage {
	t.Helper()
	loadMu.Lock()
	defer loadMu.Unlock()
	if f, ok := vecFiles[name]; ok {
		return f
	}
	b, err := os.ReadFile(filepath.Join(vectorDir(), name))
	if err != nil {
		t.Fatalf("loading vectors: %v", err)
	}
	var f map[string]json.RawMessage
	if err := json.Unmarshal(b, &f); err != nil {
		t.Fatalf("loading vectors: %s: %v", name, err)
	}
	vecFiles[name] = f
	return f
}

func group(t testing.TB, raw map[string]json.RawMessage, name string, dst any) {
	t.Helper()
	r, ok := raw[name]
	if !ok {
		t.Fatalf("vector group %q missing", name)
	}
	d := json.NewDecoder(bytes.NewReader(r))
	d.UseNumber()
	if err := d.Decode(dst); err != nil {
		t.Fatalf("decoding group %q: %v", name, err)
	}
}

func core(t testing.TB, name string, dst any) {
	group(t, vectorFile(t, "core_vectors.json"), name, dst)
}
func layer(t testing.TB, name string, dst any) {
	group(t, vectorFile(t, "layer_vectors.json"), name, dst)
}

func mustHex(t testing.TB, s string) []byte {
	t.Helper()
	b, err := ParseHex(s)
	if err != nil {
		t.Fatalf("bad hex %q: %v", s, err)
	}
	return b
}

func mustHash(t *testing.T, s string) Hash {
	t.Helper()
	h, err := ParseHash(s)
	if err != nil {
		t.Fatalf("bad hash %q: %v", s, err)
	}
	return h
}

func mustNorm(t testing.TB, s string, p Profile) []byte {
	t.Helper()
	c, _, err := Normalize([]byte(s), p)
	if err != nil {
		t.Fatal(err)
	}
	return c
}

func atoi(t testing.TB, v any) int {
	t.Helper()
	n, err := strconv.Atoi(string(v.(json.Number)))
	if err != nil {
		t.Fatal(err)
	}
	return n
}

// jsonEqual compares two JSON documents structurally (numbers compared exactly).
func jsonEqual(a, b []byte) bool {
	parse := func(x []byte) any {
		d := json.NewDecoder(bytes.NewReader(x))
		d.UseNumber()
		var v any
		if err := d.Decode(&v); err != nil {
			return err.Error()
		}
		return v
	}
	return reflect.DeepEqual(parse(a), parse(b))
}

func toJSON(t *testing.T, v any) []byte {
	t.Helper()
	b, err := json.Marshal(v)
	if err != nil {
		t.Fatal(err)
	}
	return b
}

func hexList(t *testing.T, xs []string) [][]byte {
	out := make([][]byte, len(xs))
	for i, x := range xs {
		out[i] = mustHex(t, x)
	}
	return out
}

func hexStrings(xs [][]byte) []string {
	out := make([]string, len(xs))
	for i, x := range xs {
		out[i] = Hex(x)
	}
	return out
}

// ---------------------------------------------------------------------------- recipes (SPEC §13)

// vecStream is the byte stream of the vector recipes: K("gl1-seq vectors" | u64(seed) | u64(j))
// for j = 0, 1, 2, ..., truncated to n bytes.
func vecStream(seed uint64, n int) []byte {
	out := make([]byte, 0, n+32)
	var hdr [16]byte
	binary.BigEndian.PutUint64(hdr[:8], seed)
	for j := uint64(0); len(out) < n; j++ {
		binary.BigEndian.PutUint64(hdr[8:], j)
		h := K([]byte("gl1-seq vectors"), hdr[:])
		out = append(out, h[:]...)
	}
	return out[:n]
}

// recipe returns the letters of ["rnd", seed, alphabet, n], ["lit", letters] and
// ["rep", letter, n] pieces.
func recipe(t testing.TB, pieces [][]any) string {
	t.Helper()
	var b strings.Builder
	for _, p := range pieces {
		switch p[0].(string) {
		case "rnd":
			alpha := p[2].(string)
			for _, x := range vecStream(uint64(atoi(t, p[1])), atoi(t, p[3])) {
				b.WriteByte(alpha[int(x)%len(alpha)])
			}
		case "lit":
			b.WriteString(p[1].(string))
		case "rep":
			b.WriteString(strings.Repeat(p[1].(string), atoi(t, p[2])))
		default:
			t.Fatalf("unknown recipe piece %v", p[0])
		}
	}
	return b.String()
}

// ============================================================================ core vectors

func TestCoreKeccak256(t *testing.T) {
	var v []struct{ In, Out string }
	core(t, "keccak256", &v)
	c := newCoreTally(t, "keccak256")
	defer c.done()
	for _, x := range v {
		c.vector()
		h := K(mustHex(t, x.In))
		c.check(h.Hex() == x.Out, "K(%.20s) = %s want %s", x.In, h.Hex(), x.Out)
	}
	// the streaming hasher at every split of a 600-byte message (rate boundaries included)
	msg := make([]byte, 600)
	for i := range msg {
		msg[i] = byte(i * 7)
	}
	want := K(msg)
	ok := true
	for split := 0; split <= len(msg); split++ {
		var k Keccak
		k.Write(msg[:split])
		k.Write(msg[split:])
		ok = ok && k.Sum() == want
	}
	c.check(ok, "streaming Keccak differs from one-shot")
}

func TestCoreMix64(t *testing.T) {
	var v []struct{ In, Out string }
	core(t, "mix64", &v)
	c := newCoreTally(t, "mix64")
	defer c.done()
	for _, x := range v {
		c.vector()
		in, err1 := strconv.ParseUint(x.In, 10, 64)
		out, err2 := strconv.ParseUint(x.Out, 10, 64)
		if err1 != nil || err2 != nil {
			t.Fatal("bad mix64 vector")
		}
		c.check(Mix64(in) == out, "mix64(%d) = %d want %d", in, Mix64(in), out)
	}
}

func TestCoreSeeds(t *testing.T) {
	var v map[string]string
	core(t, "seeds", &v)
	c := newCoreTally(t, "seeds")
	defer c.done()
	got := map[string]uint64{"anchor/nuc": Seg(Nuc).Sigma, "anchor/aa": Seg(AA).Sigma,
		"anchor/byte": Seg(Byte).Sigma, "group": GroupSeed()}
	for label, want := range v {
		c.vector()
		w, _ := strconv.ParseUint(want, 10, 64)
		c.check(Seed(label) == w, "seed(%s) = %d want %d", label, Seed(label), w)
		g, ok := got[label]
		c.check(ok && g == w, "parameter seed %s", label)
	}
}

func TestCoreNormalize(t *testing.T) {
	var v struct {
		Valid []struct {
			Profile Profile
			In      string
			Codes   string
			Mask    [][2]int
		}
		Invalid []struct {
			Profile Profile
			In      string
		}
	}
	core(t, "normalize", &v)
	c := newCoreTally(t, "normalize")
	defer c.done()
	for _, x := range v.Valid {
		c.vector()
		codes, mask, err := Normalize([]byte(x.In), x.Profile)
		if !c.check(err == nil, "normalize %q: %v", x.In, err) {
			continue
		}
		c.eqHex(codes, x.Codes, "codes of "+strconv.Quote(x.In))
		gm := make([][2]int, len(mask))
		for i, r := range mask {
			gm[i] = [2]int{r.Start, r.Len}
		}
		c.check(reflect.DeepEqual(gm, x.Mask) || (len(gm) == 0 && len(x.Mask) == 0),
			"mask of %q: got %v want %v", x.In, gm, x.Mask)
		letters := strings.Map(func(r rune) rune {
			if r == ' ' || r == '\n' || r == '\t' || r == '\r' {
				return -1
			}
			return r
		}, x.In)
		if x.Profile != TEXT {
			letters = strings.ToUpper(letters)
		}
		c.check(Render(codes, x.Profile) == letters, "render of %q: %q", x.In, Render(codes, x.Profile))
	}
	for _, x := range v.Invalid {
		c.vector()
		_, _, err := Normalize([]byte(x.In), x.Profile)
		c.check(err != nil, "normalize %q must fail", x.In)
	}
}

func TestCoreLeaves(t *testing.T) {
	var v []struct {
		Profile      Profile
		Codes        string
		Leaf         string
		LeafHash     string `json:"leaf_hash"`
		ValidLast    bool   `json:"valid_last"`
		ValidNonlast bool   `json:"valid_nonlast"`
	}
	core(t, "leaves", &v)
	c := newCoreTally(t, "leaves")
	defer c.done()
	for i, x := range v {
		c.vector()
		codes := mustHex(t, x.Codes)
		fam := x.Profile.Family()
		leaf, err := EncodeLeaf(fam, codes)
		if !c.check(err == nil, "encode leaf %d: %v", i, err) {
			continue
		}
		c.eqHex(leaf, x.Leaf, fmt.Sprintf("leaf %d", i))
		c.check(LeafHash(leaf).Hex() == x.LeafHash, "leaf hash %d", i)
		f2, c2, err := DecodeLeaf(mustHex(t, x.Leaf))
		c.check(err == nil && f2 == fam && bytes.Equal(c2, codes), "strict decode of leaf %d: %v", i, err)
		c.check(LeafIsValid(codes, fam, true) == x.ValidLast, "valid_last of leaf %d", i)
		c.check(LeafIsValid(codes, fam, false) == x.ValidNonlast, "valid_nonlast of leaf %d", i)
		ok := true
		for j := range codes {
			s, err := LeafSymbol(leaf, j)
			ok = ok && err == nil && s == codes[j]
		}
		c.check(ok, "random access into leaf %d", i)
	}
}

func TestCoreRejectLeaves(t *testing.T) {
	var v []string
	core(t, "reject_leaves", &v)
	c := newCoreTally(t, "reject_leaves")
	defer c.done()
	for i, x := range v {
		c.vector()
		_, _, err := DecodeLeaf(mustHex(t, x))
		c.check(err != nil, "reject_leaves[%d] (%.24s...) was accepted", i, x)
	}
}

type seqVector struct {
	Profile     Profile
	N           uint64
	CodesKeccak string `json:"codes_keccak"`
	Cuts        []int
	LeafHashes  []string `json:"leaf_hashes"`
	Nodes       []string
	Top         string
	ID          string
	Depth       int
	RangeProof  json.RawMessage `json:"range_proof"`
	PathProof   json.RawMessage `json:"path_proof"`
	Codes       *string
	Pieces      [][]any
}

func TestCoreSequences(t *testing.T) {
	var v []seqVector
	core(t, "sequences", &v)
	c := newCoreTally(t, "sequences")
	defer c.done()
	for i, x := range v {
		c.vector()
		name := fmt.Sprintf("sequence %d (%s, n=%d)", i, x.Profile, x.N)
		var codes []byte
		switch {
		case x.Codes != nil:
			codes = mustHex(t, *x.Codes)
		case x.Pieces != nil:
			codes = mustNorm(t, recipe(t, x.Pieces), x.Profile)
		default:
			t.Fatalf("%s: neither codes nor pieces", name)
		}
		c.check(K(codes).Hex() == x.CodesKeccak, "%s: keccak of codes", name)

		t0 := time.Now()
		tr, err := Build(codes, x.Profile)
		dt := time.Since(t0)
		if !c.check(err == nil, "%s: build: %v", name, err) {
			continue
		}
		if x.N >= 100000 {
			t.Logf("built the tree of %s in %v", name, dt)
			c.check(dt < time.Second, "%s: build took %v", name, dt)
		}
		c.check(reflect.DeepEqual(tr.Cuts, x.Cuts), "%s: cuts", name)
		lh := make([]string, len(tr.Leaves()))
		for j, it := range tr.Leaves() {
			lh[j] = it.Hash.Hex()
		}
		c.check(reflect.DeepEqual(lh, x.LeafHashes), "%s: leaf hashes", name)
		nodes := make([]string, 0)
		for _, nd := range tr.Nodes() {
			nodes = append(nodes, Hex(nd))
		}
		c.check(reflect.DeepEqual(nodes, x.Nodes) || (len(nodes) == 0 && len(x.Nodes) == 0), "%s: nodes", name)
		c.check(tr.Top().Hex() == x.Top, "%s: top", name)
		c.check(tr.ID().Hex() == x.ID, "%s: id %s want %s", name, tr.ID().Hex(), x.ID)
		c.check(tr.Depth() == x.Depth, "%s: depth", name)
		_, err = CheckTree(x.Profile, tr.N, tr.Top(), func(h Hash) []byte { return tr.Objects[h] })
		c.check(err == nil, "%s: local checks of the built tree: %v", name, err)

		// range proof: verify the published one, and produce an identical one
		pr, err := ParseRangeProof(x.RangeProof)
		if c.check(err == nil, "%s: parse range proof: %v", name, err) {
			got, err := VerifyRange(pr)
			c.check(err == nil && bytes.Equal(got, codes[pr.Start:pr.End]),
				"%s: verify published range proof: %v", name, err)
			mine, err := Prove(tr, pr.Start, pr.End)
			c.check(err == nil && jsonEqual(toJSON(t, mine), x.RangeProof),
				"%s: produced range proof differs from the published one", name)
		}
		// path proof (EVM form)
		var pv struct {
			Pos        uint64
			Nodes      []HexBytes
			Leaf       HexBytes
			LeafOffset uint64 `json:"leaf_offset"`
			Symbol     *int
		}
		if err := json.Unmarshal(x.PathProof, &pv); err != nil {
			t.Fatal(err)
		}
		pp := &PathProof{Pos: pv.Pos, Nodes: pv.Nodes, Leaf: pv.Leaf, LeafOffset: pv.LeafOffset}
		sym, off, err := VerifyPath(tr.ID(), x.Profile, tr.N, tr.Top(), pp)
		if pv.Symbol != nil {
			c.check(err == nil && int(sym) == *pv.Symbol && off == pv.LeafOffset,
				"%s: verify published path proof: %v", name, err)
		} else {
			c.check(err != nil, "%s: a path proof into an empty sequence has no symbol", name)
		}
		mp, err := ProvePath(tr, pv.Pos)
		c.check(err == nil && reflect.DeepEqual(mp.Nodes, pp.Nodes) && bytes.Equal(mp.Leaf, pp.Leaf) &&
			mp.LeafOffset == pp.LeafOffset, "%s: produced path proof differs: %v", name, err)
	}
}

// ============================================================================ layer vectors

func TestLayerRecordFlags(t *testing.T) {
	var v []struct {
		Record string
		Flag   bool
	}
	layer(t, "record_flags", &v)
	c := newLayerTally(t, "record_flags")
	defer c.done()
	for i, x := range v {
		c.vector()
		c.check(RecordFlag(mustHex(t, x.Record)) == x.Flag, "record_flags[%d]", i)
	}
}

func checkPagesValid(c *tally, recs [][]byte, ends []int, what string) {
	s, ok := 0, true
	for k, e := range ends {
		last := k == len(ends)-1
		ok = ok && PageIsValid(recs[s:e], last) && (last || PageIsValid(recs[s:e], false))
		page, err := EncodePage(recs[s:e])
		if err == nil {
			got, err := DecodePage(page)
			ok = ok && err == nil && reflect.DeepEqual(got, recs[s:e])
		} else {
			ok = false
		}
		s = e
	}
	c.check(ok, "%s: local validity and round trip of the pages", what)
}

func TestLayerListTree(t *testing.T) {
	var v struct {
		Records  []string
		PageEnds []int `json:"page_ends"`
		Top, ID  string
		Pages    []string
		Nodes    []string
		Proof17  json.RawMessage `json:"proof_17"`
	}
	layer(t, "list_tree", &v)
	c := newLayerTally(t, "list_tree")
	defer c.done()
	c.vector()
	recs := hexList(t, v.Records)
	rt, err := BuildRTree(KindList, recs, true)
	if !c.check(err == nil, "build: %v", err) {
		return
	}
	c.check(reflect.DeepEqual(rt.PageEnds, v.PageEnds), "page_ends: got %v want %v", rt.PageEnds, v.PageEnds)
	c.check(reflect.DeepEqual(hexStrings(rt.Pages()), v.Pages), "pages")
	c.check(reflect.DeepEqual(hexStrings(rt.Nodes()), v.Nodes), "nodes")
	c.check(rt.Top().Hex() == v.Top, "top")
	c.check(rt.ID().Hex() == v.ID, "id")
	checkPagesValid(c, recs, rt.PageEnds, "list_tree")
	mine, err := rt.ProveIndex(17)
	c.check(err == nil && jsonEqual(toJSON(t, mine), v.Proof17), "produced proof_17 differs: %v", err)
	var pub RecordProof
	if err := json.Unmarshal(v.Proof17, &pub); err != nil {
		t.Fatal(err)
	}
	rec, err := VerifyIndex(&pub)
	c.check(err == nil && bytes.Equal(rec, recs[17]), "verify published proof_17: %v", err)
	// the generator also checks that index -1 is refused; an unsigned index cannot even hold it
	var neg map[string]any
	_ = json.Unmarshal(v.Proof17, &neg)
	neg["index"] = -1
	b, _ := json.Marshal(neg)
	var bad RecordProof
	c.check(json.Unmarshal(b, &bad) != nil, "proof_17 with index -1 must be refused")
}

func TestLayerListTreeBcap(t *testing.T) {
	var v struct {
		Records  [][2]int
		PageEnds []int `json:"page_ends"`
		Top, ID  string
	}
	layer(t, "list_tree_bcap", &v)
	c := newLayerTally(t, "list_tree_bcap")
	defer c.done()
	c.vector()
	var recs [][]byte
	for _, r := range v.Records {
		recs = append(recs, bytes.Repeat([]byte{byte(r[0])}, r[1]))
	}
	rt, err := BuildRTree(KindList, recs, true)
	if !c.check(err == nil, "build: %v", err) {
		return
	}
	c.check(reflect.DeepEqual(rt.PageEnds, v.PageEnds), "page_ends: got %v want %v", rt.PageEnds, v.PageEnds)
	c.check(rt.Top().Hex() == v.Top, "top")
	c.check(rt.ID().Hex() == v.ID, "id")
	checkPagesValid(c, recs, rt.PageEnds, "list_tree_bcap")
}

func TestLayerPageReject(t *testing.T) {
	var v []struct{ Page, Why string }
	layer(t, "page_reject", &v)
	c := newLayerTally(t, "page_reject")
	defer c.done()
	for _, x := range v {
		c.vector()
		_, err := DecodePage(mustHex(t, x.Page))
		c.check(err != nil, "page with %s was accepted", x.Why)
	}
}

// assembly records every reader must refuse (SPEC §7: names of 1 to 255 bytes 0x21..0x7E, exact length)
func TestLayerAssemblyReject(t *testing.T) {
	var v []struct{ Record, Why string }
	layer(t, "assembly_reject", &v)
	c := newLayerTally(t, "assembly_reject")
	defer c.done()
	for _, x := range v {
		c.vector()
		_, _, _, _, err := ParseAssemblyRecord(mustHex(t, x.Record))
		c.check(err != nil, "assembly record with %s was accepted", x.Why)
	}
}

func TestLayerMapTree(t *testing.T) {
	var v struct {
		Keys         []string
		ID, Top      string
		AbsentLookup json.RawMessage `json:"absent_lookup"`
	}
	layer(t, "map_tree", &v)
	c := newLayerTally(t, "map_tree")
	defer c.done()
	c.vector()
	var recs [][]byte
	for _, k := range v.Keys {
		rev := []byte(k)
		for i, j := 0, len(rev)-1; i < j; i, j = i+1, j-1 {
			rev[i], rev[j] = rev[j], rev[i]
		}
		r, err := MapRecord([]byte(k), rev)
		if err != nil {
			t.Fatal(err)
		}
		recs = append(recs, r)
	}
	mp, err := BuildRTree(KindMap, recs, true)
	if !c.check(err == nil, "build: %v", err) {
		return
	}
	c.check(mp.ID().Hex() == v.ID, "id")
	c.check(mp.Top().Hex() == v.Top, "top")
	res, err := mp.Lookup([]byte("K00000x"))
	c.check(err == nil && jsonEqual(toJSON(t, res), v.AbsentLookup), "produced absent_lookup differs: %v", err)
	var pub LookupResult
	if err := json.Unmarshal(v.AbsentLookup, &pub); err != nil {
		t.Fatal(err)
	}
	_, found, err := VerifyLookup(&pub, []byte("K00000x"))
	c.check(err == nil && !found, "verify published absent_lookup: %v", err)
	pres, err := mp.Lookup([]byte(v.Keys[57]))
	if err == nil {
		rec, found, err := VerifyLookup(pres, []byte(v.Keys[57]))
		c.check(err == nil && found && bytes.Equal(rec, recs[57]), "present-key lookup: %v", err)
	}
}

func TestLayerAssemblyTree(t *testing.T) {
	var v struct {
		Records []string
		ID      string
	}
	layer(t, "assembly_tree", &v)
	c := newLayerTally(t, "assembly_tree")
	defer c.done()
	c.vector()
	h := func(b byte) Hash {
		var x Hash
		for i := range x {
			x[i] = b
		}
		return x
	}
	m := h(0x33)
	r1, err1 := AssemblyRecord("chr1", h(0x11), 1000, nil)
	r2, err2 := AssemblyRecord("chrM", h(0x22), 16569, &m)
	if err1 != nil || err2 != nil {
		t.Fatal(err1, err2)
	}
	c.check(reflect.DeepEqual(hexStrings([][]byte{r1, r2}), v.Records), "records")
	at, err := BuildRTree(KindAssembly, [][]byte{r1, r2}, true)
	c.check(err == nil && at.ID().Hex() == v.ID, "id")
	name, sid, n, mask, err := ParseAssemblyRecord(mustHex(t, v.Records[1]))
	c.check(err == nil && name == "chrM" && sid == h(0x22) && n == 16569 && mask != nil && *mask == m,
		"parse assembly record")
}

func TestLayerEmptyTrees(t *testing.T) {
	var v map[string]string
	layer(t, "empty_trees", &v)
	c := newLayerTally(t, "empty_trees")
	defer c.done()
	for kind, name := range KindNames {
		want, ok := v[name]
		if !ok {
			continue
		}
		c.vector()
		rt, err := BuildRTree(kind, nil, true)
		c.check(err == nil && rt.ID().Hex() == want, "empty %s tree", name)
	}
	c.check(len(v) == len(KindNames), "kinds covered")
}

func TestLayerVarints(t *testing.T) {
	var v []struct {
		Value   json.Number
		Uvarint string
	}
	layer(t, "varints", &v)
	c := newLayerTally(t, "varints")
	defer c.done()
	for _, x := range v {
		c.vector()
		val, err := strconv.ParseUint(string(x.Value), 10, 64)
		if err != nil {
			t.Fatal(err)
		}
		c.eqHex(Uvarint(val), x.Uvarint, "uvarint("+string(x.Value)+")")
		got, end, err := ReadUvarint(mustHex(t, x.Uvarint), 0)
		c.check(err == nil && got == val && end == len(mustHex(t, x.Uvarint)), "read uvarint %s", x.Uvarint)
	}
}

func TestLayerZigzag(t *testing.T) {
	var v []struct {
		Shift  int64
		Zigzag uint64
	}
	layer(t, "zigzag", &v)
	c := newLayerTally(t, "zigzag")
	defer c.done()
	for _, x := range v {
		c.vector()
		c.check(Zigzag(x.Shift) == x.Zigzag, "zigzag(%d) = %d want %d", x.Shift, Zigzag(x.Shift), x.Zigzag)
		c.check(Unzigzag(x.Zigzag) == x.Shift, "unzigzag(%d)", x.Zigzag)
	}
}

type jsonEdit struct {
	Pos int
	Del int
	Ins string
}

func jsonEdits(t *testing.T, xs []jsonEdit) []Edit {
	var out []Edit
	for _, e := range xs {
		out = append(out, Edit{e.Pos, e.Del, mustHex(t, e.Ins)})
	}
	return out
}

// checkDelta checks one delta: its records and id, that the records decode to the edits, and
// that the edits give result_id on base.
func checkDelta(t *testing.T, c *tally, what string, p Profile, base []byte, edits []Edit, records []string, id, resultID string) {
	fam := p.Family()
	recs, err := ToRecords(edits, fam, nil)
	c.check(err == nil && reflect.DeepEqual(hexStrings(recs), records), "%s: records (%v)", what, err)
	dt, err := BuildDelta(edits, fam, nil)
	c.check(err == nil && dt.ID().Hex() == id, "%s: delta id (%v)", what, err)
	back, err := FromRecords(hexList(t, records), nil, fam)
	c.check(err == nil && editsEqual(back, edits), "%s: records decode to the edits: %v", what, err)
	res, err := Apply(base, edits)
	if !c.check(err == nil, "%s: apply: %v", what, err) {
		return
	}
	rt, err := Build(res, p)
	c.check(err == nil && rt.ID().Hex() == resultID, "%s: result id", what)
	// the same result through the APPLY derivation, resolving the delta by its records
	resolve := func(h Hash, f Family) ([]Edit, error) {
		if dt == nil || h != dt.ID() {
			return nil, fmt.Errorf("unknown delta")
		}
		return FromRecords(dt.Records, nil, f)
	}
	if dt != nil {
		did := dt.ID()
		prof, out, err := RunOp(OpApply, []Input{{p, base}}, did[:], resolve)
		c.check(err == nil && prof == p && bytes.Equal(out, res), "%s: APPLY derivation: %v", what, err)
	}
}

func TestLayerDelta(t *testing.T) {
	var v struct {
		BasePieces [][]any `json:"base_pieces"`
		BaseKeccak string  `json:"base_keccak_codes"`
		Edits      []jsonEdit
		Records    []string
		ID         string
		ResultID   string `json:"result_id"`
	}
	layer(t, "delta", &v)
	c := newLayerTally(t, "delta")
	defer c.done()
	c.vector()
	base := mustNorm(t, recipe(t, v.BasePieces), DNA)
	c.check(K(base).Hex() == v.BaseKeccak, "keccak of the base recipe")
	checkDelta(t, c, "delta", DNA, base, jsonEdits(t, v.Edits), v.Records, v.ID, v.ResultID)
}

func TestLayerDeltaFamilies(t *testing.T) {
	var v []struct {
		Profile  Profile
		Base     string
		Edits    []jsonEdit
		Records  []string
		ID       string
		ResultID string `json:"result_id"`
	}
	layer(t, "delta_families", &v)
	c := newLayerTally(t, "delta_families")
	defer c.done()
	for _, x := range v {
		c.vector()
		checkDelta(t, c, x.Profile.Name(), x.Profile, mustHex(t, x.Base), jsonEdits(t, x.Edits), x.Records, x.ID, x.ResultID)
	}
}

func TestLayerDeltaReject(t *testing.T) {
	var v []string
	layer(t, "delta_reject", &v)
	c := newLayerTally(t, "delta_reject")
	defer c.done()
	for i, x := range v {
		c.vector()
		_, err := FromRecords([][]byte{mustHex(t, x)}, nil, Nuc)
		c.check(err != nil, "delta_reject[%d] %s was accepted", i, x)
	}
}

func edits3(t *testing.T, xs [][3]any) []Edit {
	if xs == nil {
		return nil
	}
	out := []Edit{}
	for _, a := range xs {
		out = append(out, Edit{atoi(t, a[0]), atoi(t, a[1]), mustHex(t, a[2].(string))})
	}
	return out
}

func TestLayerNormalizeEdit(t *testing.T) {
	var v struct {
		Base  string
		Cases []struct{ In, Out [3]any }
	}
	layer(t, "normalize_edit", &v)
	c := newLayerTally(t, "normalize_edit")
	defer c.done()
	base := mustHex(t, v.Base)
	for i, x := range v.Cases {
		c.vector()
		in, want := edits3(t, [][3]any{x.In})[0], edits3(t, [][3]any{x.Out})[0]
		got, err := NormalizeEdit(base, in, 0)
		c.check(err == nil && editsEqual([]Edit{got}, []Edit{want}), "case %d: got %v want %v (%v)", i, got, want, err)
	}
}

func TestLayerMerge3(t *testing.T) {
	var v struct {
		Base  string
		Cases []struct {
			Ours, Theirs [][3]any
			Prefer       string
			Merged       *[][3]any
			Conflicts    int
		}
	}
	layer(t, "merge3", &v)
	c := newLayerTally(t, "merge3")
	defer c.done()
	base := mustHex(t, v.Base)
	for i, x := range v.Cases {
		c.vector()
		merged, conflicts, err := Merge3(base, edits3(t, x.Ours), edits3(t, x.Theirs), x.Prefer)
		if !c.check(err == nil, "case %d: %v", i, err) {
			continue
		}
		c.check(len(conflicts) == x.Conflicts, "case %d: %d conflicts, want %d", i, len(conflicts), x.Conflicts)
		if x.Merged == nil {
			c.check(merged == nil, "case %d: expected no merge", i)
		} else {
			c.check(editsEqual(merged, edits3(t, *x.Merged)), "case %d (prefer %q): merged %v", i, x.Prefer, merged)
		}
	}
}

func TestLayerLiftover(t *testing.T) {
	var v struct {
		Edits [][3]any
		Cases []struct {
			In     [2]int
			Strict *[2]int
			Loose  *[2]int
		}
	}
	layer(t, "liftover", &v)
	c := newLayerTally(t, "liftover")
	defer c.done()
	lf, err := NewLifter(edits3(t, v.Edits))
	if err != nil {
		t.Fatal(err)
	}
	for _, x := range v.Cases {
		c.vector()
		for _, mode := range []struct {
			strict bool
			want   *[2]int
		}{{true, x.Strict}, {false, x.Loose}} {
			a, b, ok := lf.Interval(x.In[0], x.In[1], mode.strict)
			if mode.want == nil {
				c.check(!ok, "%v strict=%v: expected no image, got [%d, %d)", x.In, mode.strict, a, b)
			} else {
				c.check(ok && a == mode.want[0] && b == mode.want[1], "%v strict=%v: got [%d, %d) %v want %v",
					x.In, mode.strict, a, b, ok, *mode.want)
			}
		}
	}
}

func opIDs() map[string]int {
	ops := map[string]int{}
	for id, name := range OpNames {
		ops[name] = id
	}
	return ops
}

func TestLayerReceipts(t *testing.T) {
	var v struct {
		InputCodes string `json:"input_codes"`
		Cases      []struct {
			Op           string
			Inputs       []string
			Params       string
			Output       string
			Receipt      string
			DeltaRecords []string `json:"delta_records"`
		}
		Reject []struct {
			Op      string
			NInputs int `json:"n_inputs"`
			Params  string
			Why     string
		}
	}
	layer(t, "receipts", &v)
	c := newLayerTally(t, "receipts")
	defer c.done()
	x := mustHex(t, v.InputCodes)
	xt, err := Build(x, DNA)
	if err != nil {
		t.Fatal(err)
	}
	ops := opIDs()
	for _, cs := range v.Cases {
		c.vector()
		op, ok := ops[cs.Op]
		if !c.check(ok, "unknown op %s", cs.Op) {
			continue
		}
		params := mustHex(t, cs.Params)
		c.check(len(cs.Inputs) == 1 && cs.Inputs[0] == xt.ID().Hex(), "%s: input id", cs.Op)
		var resolve DeltaResolver
		if cs.DeltaRecords != nil {
			recs := hexList(t, cs.DeltaRecords)
			dt, err := BuildRTree(KindDelta, recs, true)
			c.check(err == nil && dt.ID().Hex() == cs.Params, "%s: the delta records hash to params (%v)", cs.Op, err)
			resolve = func(h Hash, f Family) ([]Edit, error) {
				if dt == nil || h != dt.ID() {
					return nil, fmt.Errorf("unknown delta %s", h.Hex())
				}
				return FromRecords(recs, nil, f)
			}
		}
		prof, out, err := RunOp(op, []Input{{DNA, x}}, params, resolve)
		if !c.check(err == nil, "%s: run: %v", cs.Op, err) {
			continue
		}
		ot, err := Build(out, prof)
		if !c.check(err == nil && ot.ID().Hex() == cs.Output, "%s: output id", cs.Op) {
			continue
		}
		rid, err := ReceiptID(op, []Hash{xt.ID()}, params, ot.ID())
		c.check(err == nil && rid.Hex() == cs.Receipt, "%s: receipt id", cs.Op)
	}
	for _, r := range v.Reject {
		c.vector()
		op, ok := ops[r.Op]
		if !c.check(ok, "unknown op %s", r.Op) {
			continue
		}
		inputs := make([]Input, r.NInputs)
		for i := range inputs {
			inputs[i] = Input{DNA, x}
		}
		_, _, err := RunOp(op, inputs, mustHex(t, r.Params), nil)
		c.check(err != nil, "%s (%s) must be refused", r.Op, r.Why)
	}
}

func TestLayerCommits(t *testing.T) {
	var v struct {
		MetaJSON      string `json:"meta_json"`
		MetaDigest    string `json:"meta_digest"`
		C1, C2, C8    string
		C8Parents     []string `json:"c8_parents"`
		RejectParents int      `json:"reject_parents"`
	}
	layer(t, "commits", &v)
	c := newLayerTally(t, "commits")
	defer c.done()
	c.vector()
	meta := map[string]any{"agent": "vector-gen", "message": "first", "tool": "gl1seq/3.0.0", "n": 7}
	cj, err := CanonicalJSON(meta)
	c.check(err == nil && string(cj) == v.MetaJSON, "canonical JSON: %s", cj)
	rt, err := CanonicalJSONText([]byte(v.MetaJSON))
	c.check(err == nil && string(rt) == v.MetaJSON, "canonical JSON round trip")
	md, err := MetaDigest(meta)
	c.check(err == nil && md.Hex() == v.MetaDigest, "meta digest")
	x := mustNorm(t, "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", DNA)
	xt, _ := Build(x, DNA)
	author := func(b byte) (a [20]byte) {
		for i := range a {
			a[i] = b
		}
		return a
	}
	var seven Hash
	for i := range seven {
		seven[i] = 7
	}
	c1, err := CommitID(xt.ID(), nil, author(1), 1700000000, md)
	c.check(err == nil && c1.Hex() == v.C1, "c1")
	c2, err := CommitID(xt.ID(), []Hash{c1, seven}, author(2), 1700000100, md)
	c.check(err == nil && c2.Hex() == v.C2, "c2")
	var ps []Hash
	for _, p := range v.C8Parents {
		ps = append(ps, mustHash(t, p))
	}
	c8, err := CommitID(xt.ID(), ps, author(3), 1700000200, md)
	c.check(err == nil && len(ps) == 8 && c8.Hex() == v.C8, "c8 (8 parents)")
	c.vector()
	many := make([]Hash, v.RejectParents)
	copy(many, ps)
	_, err = CommitID(xt.ID(), many, author(3), 1700000200, md)
	c.check(v.RejectParents == 9 && err != nil, "a commit with %d parents must be refused", v.RejectParents)
}

func TestLayerCanonicalJSON(t *testing.T) {
	var v struct {
		Accept []struct {
			Meta   json.RawMessage
			JSON   string
			Digest string
		}
		Reject      []struct{ JSON, Why string }
		RejectBytes []struct{ Hex, Why string } `json:"reject_bytes"`
		TextAccept  []struct {
			Text, JSON, Digest string
		} `json:"text_accept"`
	}
	layer(t, "canonical_json", &v)
	c := newLayerTally(t, "canonical_json")
	defer c.done()
	if len(v.RejectBytes) == 0 || len(v.TextAccept) == 0 {
		t.Fatal("canonical_json: reject_bytes or text_accept missing")
	}
	for _, x := range v.Accept {
		c.vector()
		got, err := CanonicalJSONText(x.Meta) // the strict parser
		c.check(err == nil && string(got) == x.JSON, "canonical text of %.50s: %s (%v)", x.Meta, got, err)
		d := json.NewDecoder(bytes.NewReader(x.Meta)) // a value built by encoding/json
		d.UseNumber()
		var val any
		if err := d.Decode(&val); err != nil {
			t.Fatal(err)
		}
		md, err := MetaDigest(val)
		c.check(err == nil && md.Hex() == x.Digest, "digest of %.50s (%v)", x.Meta, err)
		again, err := CanonicalJSONText([]byte(x.JSON))
		c.check(err == nil && string(again) == x.JSON, "canonical text is a fixed point: %.50s", x.JSON)
	}
	for _, x := range v.Reject {
		c.vector()
		_, err := CanonicalJSONText([]byte(x.JSON))
		c.check(err != nil, "%s (%s) must be refused", x.JSON, x.Why)
	}
	// metadata texts that are not UTF-8, or start with a byte-order mark (SPEC §10.1)
	for _, x := range v.RejectBytes {
		c.vector()
		_, err := CanonicalJSONText(mustHex(t, x.Hex))
		c.check(err != nil, "%s (%s) must be refused", x.Hex, x.Why)
	}
	// texts a reader accepts, with what it reads them as
	for _, x := range v.TextAccept {
		c.vector()
		got, err := CanonicalJSONText([]byte(x.Text))
		c.check(err == nil && string(got) == x.JSON, "canonical text of %q: %s (%v)", x.Text, got, err)
		c.check(K([]byte{DMeta}, got).Hex() == x.Digest, "digest of %q", x.Text)
	}
}

func TestLayerViews(t *testing.T) {
	var v struct{ Seq, Mask, ID string }
	layer(t, "views", &v)
	c := newLayerTally(t, "views")
	defer c.done()
	c.vector()
	id, err := ViewID(mustHash(t, v.Seq), []Layer{{KindMask, mustHash(t, v.Mask)}})
	c.check(err == nil && id.Hex() == v.ID, "view id")
}

func TestLayerAliases(t *testing.T) {
	var v []struct {
		Letters string
		Profile Profile
		Refget  *string
		MD5     *string
	}
	layer(t, "aliases", &v)
	c := newLayerTally(t, "aliases")
	defer c.done()
	for _, x := range v {
		c.vector()
		codes := mustNorm(t, x.Letters, x.Profile)
		rg, ok1 := RefgetID(codes, x.Profile)
		md, ok2 := MD5ID(codes, x.Profile)
		if x.Refget == nil {
			c.check(!ok1, "%s: refget must be undefined", x.Letters)
		} else {
			c.check(ok1 && rg == *x.Refget, "%s: refget %s want %s", x.Letters, rg, *x.Refget)
		}
		if x.MD5 == nil {
			c.check(!ok2, "%s: md5 must be undefined", x.Letters)
		} else {
			c.check(ok2 && md == *x.MD5, "%s: md5 %s want %s", x.Letters, md, *x.MD5)
		}
	}
}

func TestLayerMaskLayer(t *testing.T) {
	var v struct {
		Pieces      [][]any
		CodesKeccak string `json:"codes_keccak"`
		SeqID       string `json:"seq_id"`
		Cuts        []int
		Runs        [][2]int
		Records     []string
		ID          string
	}
	layer(t, "mask_layer", &v)
	c := newLayerTally(t, "mask_layer")
	defer c.done()
	c.vector()
	ms := mustNorm(t, recipe(t, v.Pieces), DNA)
	c.check(K(ms).Hex() == v.CodesKeccak, "keccak of the recipe's codes")
	mt, err := Build(ms, DNA)
	if !c.check(err == nil, "build: %v", err) {
		return
	}
	c.check(mt.ID().Hex() == v.SeqID, "seq id")
	c.check(reflect.DeepEqual(mt.Cuts, v.Cuts), "cuts")
	var runs []Run
	for _, r := range v.Runs {
		runs = append(runs, Run{r[0], r[1]})
	}
	recs := MaskTrack(v.Cuts, runs, 0)
	c.check(reflect.DeepEqual(hexStrings(recs), v.Records), "records: %v", hexStrings(recs))
	mk, err := BuildRTree(KindMask, recs, true)
	c.check(err == nil && mk.ID().Hex() == v.ID, "mask layer id")
	back, err := MaskTrackRuns(v.Cuts, hexList(t, v.Records), 0)
	c.check(err == nil && reflect.DeepEqual(back, MergeRuns(runs)), "runs read back: %v", back)
}

func TestLayerMaskBitmap(t *testing.T) {
	var v struct {
		SeqID        string `json:"seq_id"`
		Cuts         []int
		Runs         int
		RecordBytes  int    `json:"record_bytes"`
		RecordKeccak string `json:"record_keccak"`
		ID           string
	}
	layer(t, "mask_bitmap", &v)
	c := newLayerTally(t, "mask_bitmap")
	defer c.done()
	c.vector()
	codes, mask, err := Normalize([]byte(strings.Repeat("nN", 8192)), DNA)
	if err != nil {
		t.Fatal(err)
	}
	bt, err := Build(codes, DNA)
	if !c.check(err == nil, "build: %v", err) {
		return
	}
	c.check(bt.ID().Hex() == v.SeqID, "seq id")
	c.check(reflect.DeepEqual(bt.Cuts, v.Cuts), "cuts")
	c.check(len(mask) == v.Runs, "runs")
	recs := MaskTrack(bt.Cuts, mask, 0)
	c.check(len(recs[0]) == v.RecordBytes && recs[0][0] == MaskBitmap, "record size %d", len(recs[0]))
	c.check(K(recs[0]).Hex() == v.RecordKeccak, "record keccak")
	bk, err := BuildRTree(KindMask, recs, true)
	c.check(err == nil && bk.ID().Hex() == v.ID, "id")
	mk, err := BuildMask(bt, mask)
	c.check(err == nil && mk.ID().Hex() == v.ID, "id through BuildMask")
	back, err := MaskTrackRuns(bt.Cuts, recs, 0)
	c.check(err == nil && reflect.DeepEqual(back, mask), "runs read back")
}

func TestLayerMaskRecords(t *testing.T) {
	var v struct {
		Accept []struct {
			LeafLen int `json:"leaf_len"`
			Runs    [][2]int
			Record  string
		}
		Reject []struct {
			LeafLen int `json:"leaf_len"`
			Record  string
			Why     string
		}
	}
	layer(t, "mask_records", &v)
	c := newLayerTally(t, "mask_records")
	defer c.done()
	for _, x := range v.Accept {
		c.vector()
		var runs []Run
		for _, r := range x.Runs {
			runs = append(runs, Run{r[0], r[1]})
		}
		got, err := ParseMaskRecord(mustHex(t, x.Record), x.LeafLen)
		c.check(err == nil && reflect.DeepEqual(got, runs), "accept %.20s: %v", x.Record, err)
		c.eqHex(MaskRecord(runs, x.LeafLen), x.Record, "mask record")
	}
	for _, x := range v.Reject {
		c.vector()
		_, err := ParseMaskRecord(mustHex(t, x.Record), x.LeafLen)
		c.check(err != nil, "reject (%s) was accepted", x.Why)
	}
}

// sortedSlices returns consecutive slices of data of the given sizes, sorted when asked.
func sortedSlices(data []byte, sizes []int, sorted bool) [][]byte {
	var out [][]byte
	o := 0
	for _, sz := range sizes {
		out = append(out, data[o:o+sz])
		o += sz
	}
	if sorted {
		sort.Slice(out, func(i, j int) bool { return bytes.Compare(out[i], out[j]) < 0 })
	}
	return out
}
