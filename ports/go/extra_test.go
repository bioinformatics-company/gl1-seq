package gsq

import (
	"bytes"
	"encoding/json"
	"fmt"
	"reflect"
	"strconv"
	"testing"
)

// tests/vectors/extra_vectors.json: the rules that examples on random data rarely reach (anchors at
// and one before the cut boundary, segments and nodes valid as non-last, 64-child nodes, long
// anchor-free runs and their proofs, B_CAP pages, the mask-form tie), the strict decoders fed
// mutated input, and randomized normalization, liftover, merge, translation, receipt, metadata,
// alias and CID cases. One tally per JSON group.

func extra(t *testing.T, name string, dst any) {
	group(t, vectorFile(t, "extra_vectors.json"), name, dst)
}

func newExtraTally(t *testing.T, name string) *tally { return newTallyIn(t, secExtra, name) }

type treeSummary struct {
	N                uint64
	ID, Top          string
	Depth            int
	Leaves           int
	Cuts             []int
	LeafHashesKeccak string `json:"leaf_hashes_keccak"`
	NodesKeccak      string `json:"nodes_keccak"`
	NodeCount        int    `json:"node_count"`
	MaxChildren      int    `json:"max_children"`
}

func summarize(tr *SeqTree) treeSummary {
	var lh, nb bytes.Buffer
	for _, it := range tr.Leaves() {
		lh.Write(it.Hash[:])
	}
	nodes := tr.Nodes()
	maxc := 0
	for _, nd := range nodes {
		nb.Write(nd)
		maxc = max(maxc, int(nd[2]))
	}
	return treeSummary{tr.N, tr.ID().Hex(), tr.Top().Hex(), tr.Depth(), len(tr.Leaves()), tr.Cuts,
		K(lh.Bytes()).Hex(), K(nb.Bytes()).Hex(), len(nodes), maxc}
}

func TestExtraSegmentation(t *testing.T) {
	var v []struct {
		Profile  Profile
		Pieces   [][]any
		Anchors  []int
		Tree     treeSummary
		Segments []struct {
			Start, End   int
			ValidLast    bool `json:"valid_last"`
			ValidNonlast bool `json:"valid_nonlast"`
		}
	}
	extra(t, "segmentation", &v)
	c := newExtraTally(t, "segmentation")
	defer c.done()
	for _, x := range v {
		c.vector()
		codes := mustNorm(t, recipe(t, x.Pieces), x.Profile)
		tr, err := Build(codes, x.Profile)
		if !c.check(err == nil, "build: %v", err) {
			continue
		}
		c.check(reflect.DeepEqual(summarize(tr), x.Tree), "%s tree: got %+v want %+v", x.Profile, summarize(tr), x.Tree)
		anchors := map[int]bool{}
		for _, a := range Anchors(codes, x.Profile.Family()) {
			anchors[a] = true
		}
		for _, a := range x.Anchors {
			c.check(anchors[a], "%s: position %d is an anchor", x.Profile, a)
		}
		for _, s := range x.Segments {
			seg := codes[s.Start:s.End]
			c.check(LeafIsValid(seg, x.Profile.Family(), true) == s.ValidLast, "%s [%d,%d) valid_last", x.Profile, s.Start, s.End)
			c.check(LeafIsValid(seg, x.Profile.Family(), false) == s.ValidNonlast, "%s [%d,%d) valid_nonlast", x.Profile, s.Start, s.End)
		}
	}
}

func TestExtraBigTrees(t *testing.T) {
	var v []struct {
		Profile     Profile
		Pieces      [][]any
		Tree        treeSummary
		RangeProofs []json.RawMessage `json:"range_proofs"`
		PathProofs  []struct {
			Pos        uint64
			Nodes      []HexBytes
			Leaf       HexBytes
			LeafOffset uint64 `json:"leaf_offset"`
			Symbol     int
		} `json:"path_proofs"`
	}
	extra(t, "big_trees", &v)
	c := newExtraTally(t, "big_trees")
	defer c.done()
	for _, x := range v {
		c.vector()
		codes := mustNorm(t, recipe(t, x.Pieces), x.Profile)
		tr, err := Build(codes, x.Profile)
		if !c.check(err == nil, "build: %v", err) {
			continue
		}
		c.check(reflect.DeepEqual(summarize(tr), x.Tree), "%s n=%d tree summary", x.Profile, tr.N)
		_, err = CheckTree(x.Profile, tr.N, tr.Top(), func(h Hash) []byte { return tr.Objects[h] })
		c.check(err == nil, "local checks: %v", err)
		for _, raw := range x.RangeProofs {
			pr, err := ParseRangeProof(raw)
			if err != nil {
				t.Fatal(err)
			}
			got, err := VerifyRange(pr)
			c.check(err == nil && bytes.Equal(got, codes[pr.Start:pr.End]), "verify range [%d,%d): %v", pr.Start, pr.End, err)
			mine, err := Prove(tr, pr.Start, pr.End)
			c.check(err == nil && jsonEqual(toJSON(t, mine), raw), "produced range proof [%d,%d) differs", pr.Start, pr.End)
		}
		for _, pv := range x.PathProofs {
			pp := &PathProof{Pos: pv.Pos, Nodes: pv.Nodes, Leaf: pv.Leaf, LeafOffset: pv.LeafOffset}
			sym, off, err := VerifyPath(tr.ID(), x.Profile, tr.N, tr.Top(), pp)
			c.check(err == nil && int(sym) == pv.Symbol && off == pv.LeafOffset, "verify path proof at %d: %v", pv.Pos, err)
			mp, err := ProvePath(tr, pv.Pos)
			c.check(err == nil && reflect.DeepEqual(mp.Nodes, pp.Nodes) && bytes.Equal(mp.Leaf, pp.Leaf), "produced path proof at %d", pv.Pos)
		}
	}
}

func TestExtraPages(t *testing.T) {
	var v []struct {
		Kind     int
		Seed     uint64
		Sizes    []int
		Sorted   bool
		Records  []string
		PageEnds []int `json:"page_ends"`
		ID       string
		Valid    bool
	}
	extra(t, "pages", &v)
	c := newExtraTally(t, "pages")
	defer c.done()
	for _, x := range v {
		c.vector()
		var recs [][]byte
		if x.Records != nil {
			recs = hexList(t, x.Records)
		} else {
			total := 0
			for _, sz := range x.Sizes {
				total += sz
			}
			recs = sortedSlices(vecStream(x.Seed, total), x.Sizes, x.Sorted)
		}
		rt, err := BuildRTree(x.Kind, recs, true)
		if !x.Valid {
			c.check(err != nil, "kind %d list must be rejected", x.Kind)
			continue
		}
		if !c.check(err == nil, "build: %v", err) {
			continue
		}
		c.check(reflect.DeepEqual(rt.PageEnds, x.PageEnds), "kind %d page ends %v want %v", x.Kind, rt.PageEnds, x.PageEnds)
		c.check(rt.ID().Hex() == x.ID, "kind %d id", x.Kind)
		s, ok := 0, true
		for k, e := range rt.PageEnds {
			last := k == len(rt.PageEnds)-1
			ok = ok && PageIsValid(recs[s:e], last) && (last || PageIsValid(recs[s:e], false))
			if e-s > 1 { // a page cut one record early is never valid as non-last
				ok = ok && !PageIsValid(recs[s:e-1], false)
			}
			s = e
		}
		c.check(ok, "kind %d local page validity", x.Kind)
	}
}

func TestExtraLeafDecode(t *testing.T) {
	var v []struct {
		Leaf   string
		OK     bool
		Family string
		Codes  string
	}
	extra(t, "leaf_decode", &v)
	c := newExtraTally(t, "leaf_decode")
	defer c.done()
	for _, x := range v {
		c.vector()
		leaf := mustHex(t, x.Leaf)
		fam, codes, err := DecodeLeaf(leaf)
		if !x.OK {
			c.check(err != nil, "leaf %.40s must be rejected", x.Leaf)
			continue
		}
		if c.check(err == nil && fam.String() == x.Family && Hex(codes) == x.Codes, "leaf %.40s: %v", x.Leaf, err) {
			re, err := EncodeLeaf(fam, codes)
			c.check(err == nil && bytes.Equal(re, leaf), "re-encoding %.40s", x.Leaf)
		}
	}
}

func runsOf(xs [][2]int) []Run {
	var out []Run
	for _, r := range xs {
		out = append(out, Run{r[0], r[1]})
	}
	return out
}

func TestExtraMaskParse(t *testing.T) {
	var v []struct {
		Record  string
		LeafLen *int `json:"leaf_len"`
		OK      bool
		Runs    [][2]int
	}
	extra(t, "mask_parse", &v)
	c := newExtraTally(t, "mask_parse")
	defer c.done()
	for _, x := range v {
		c.vector()
		L := -1
		if x.LeafLen != nil {
			L = *x.LeafLen
		}
		runs, err := ParseMaskRecord(mustHex(t, x.Record), L)
		if x.OK {
			c.check(err == nil && reflect.DeepEqual(runs, runsOf(x.Runs)), "parse %s (L=%d): %v %v", x.Record, L, runs, err)
		} else {
			c.check(err != nil, "parse %s (L=%d) must fail", x.Record, L)
		}
	}
}

func TestExtraMaskForms(t *testing.T) {
	var v []struct {
		LeafLen int `json:"leaf_len"`
		Runs    [][2]int
		Record  string
	}
	extra(t, "mask_forms", &v)
	c := newExtraTally(t, "mask_forms")
	defer c.done()
	for _, x := range v {
		c.vector()
		runs := runsOf(x.Runs)
		c.eqHex(MaskRecord(runs, x.LeafLen), x.Record, fmt.Sprintf("form of %d runs in %d", len(runs), x.LeafLen))
		got, err := ParseMaskRecord(mustHex(t, x.Record), x.LeafLen)
		c.check(err == nil && reflect.DeepEqual(got, runs), "parse back form L=%d", x.LeafLen)
	}
}

func TestExtraDeltaRecords(t *testing.T) {
	var v []struct {
		Record string
		OK     bool
		Pos    uint64
		Del    uint64
		Shift  int64
		Ins    string
	}
	extra(t, "delta_records", &v)
	c := newExtraTally(t, "delta_records")
	defer c.done()
	for _, x := range v {
		c.vector()
		d, err := DecodeDeltaRecord(mustHex(t, x.Record), Nuc, nil)
		if !x.OK {
			c.check(err != nil, "record %.40s must be rejected", x.Record)
			continue
		}
		c.check(err == nil && d.Pos == x.Pos && d.Del == x.Del && d.Shift == x.Shift && Hex(d.Ins) == x.Ins,
			"record %.40s: %+v %v", x.Record, d, err)
	}
}

func TestExtraUvarintDecode(t *testing.T) {
	var v []struct {
		Bytes string
		OK    bool
		Value string
		End   int
	}
	extra(t, "uvarint_decode", &v)
	c := newExtraTally(t, "uvarint_decode")
	defer c.done()
	for _, x := range v {
		c.vector()
		val, end, err := ReadUvarint(mustHex(t, x.Bytes), 0)
		if !x.OK {
			c.check(err != nil, "uvarint %s must be rejected", x.Bytes)
			continue
		}
		c.check(err == nil && strconv.FormatUint(val, 10) == x.Value && end == x.End, "uvarint %s: %d %d %v", x.Bytes, val, end, err)
	}
}

func TestExtraNormalizeEdits(t *testing.T) {
	var v []struct {
		Base       string
		Edits      [][3]any
		Normalized [][3]any
		Single     [][][3]any
	}
	extra(t, "normalize_edits", &v)
	c := newExtraTally(t, "normalize_edits")
	defer c.done()
	los := []int{0, 3, 7, 100}
	for i, x := range v {
		c.vector()
		base := mustHex(t, x.Base)
		es := edits3(t, x.Edits)
		got, err := NormalizeEdits(base, es)
		c.check(err == nil && editsEqual(got, edits3(t, x.Normalized)), "case %d: got %v want %v", i, got, x.Normalized)
		for k, want := range x.Single {
			ne, err := NormalizeEdit(base, es[k], los[k])
			c.check(err == nil && editsEqual([]Edit{ne}, edits3(t, want)), "case %d edit %d lo=%d", i, k, los[k])
		}
	}
}

func TestExtraLiftover(t *testing.T) {
	var v []struct {
		Edits     [][3]any
		Intervals []struct {
			In     [2]int
			Strict *[2]int
			Loose  *[2]int
		}
		Points [][2]*int
	}
	extra(t, "liftover", &v)
	c := newExtraTally(t, "liftover")
	defer c.done()
	for _, x := range v {
		c.vector()
		lf, err := NewLifter(edits3(t, x.Edits))
		if err != nil {
			t.Fatal(err)
		}
		for _, q := range x.Intervals {
			for _, m := range []struct {
				strict bool
				want   *[2]int
			}{{true, q.Strict}, {false, q.Loose}} {
				a, b, ok := lf.Interval(q.In[0], q.In[1], m.strict)
				if m.want == nil {
					c.check(!ok, "%v strict=%v: no image expected", q.In, m.strict)
				} else {
					c.check(ok && a == m.want[0] && b == m.want[1], "%v strict=%v: [%d,%d)", q.In, m.strict, a, b)
				}
			}
		}
		for _, p := range x.Points {
			y, ok := lf.Point(*p[0])
			if p[1] == nil {
				c.check(!ok, "point %d deleted", *p[0])
			} else {
				c.check(ok && y == *p[1], "point %d -> %d", *p[0], y)
			}
		}
	}
}

func TestExtraMerge3(t *testing.T) {
	var v []struct {
		Base         string
		Ours, Theirs [][3]any
		Results      map[string]struct {
			Merged    *[][3]any
			Conflicts int
		}
	}
	extra(t, "merge3", &v)
	c := newExtraTally(t, "merge3")
	defer c.done()
	for i, x := range v {
		c.vector()
		base := mustHex(t, x.Base)
		for name, prefer := range map[string]string{"none": "", "ours": "ours", "theirs": "theirs"} {
			want := x.Results[name]
			m, conf, err := Merge3(base, edits3(t, x.Ours), edits3(t, x.Theirs), prefer)
			if !c.check(err == nil, "case %d: %v", i, err) {
				continue
			}
			if want.Merged == nil {
				c.check(m == nil && len(conf) == want.Conflicts, "case %d prefer=%s: conflicts %d want %d", i, name, len(conf), want.Conflicts)
			} else {
				c.check(len(conf) == 0 && editsEqual(m, edits3(t, *want.Merged)), "case %d prefer=%s: merged %v", i, name, m)
			}
		}
	}
}

func TestExtraDerivations(t *testing.T) {
	var v struct {
		CodonTable string `json:"codon_table"`
		X, Y       string
		DeltaEdits [][3]any `json:"delta_edits"`
		DeltaID    string   `json:"delta_id"`
		Cases      []struct {
			Op            int
			Inputs        [][2]any
			InputIDs      []string `json:"input_ids"`
			Params        string
			OutputProfile Profile `json:"output_profile"`
			OutputKeccak  string  `json:"output_codes_keccak"`
			Output        string
			Receipt       string
		}
	}
	extra(t, "derivations", &v)
	c := newExtraTally(t, "derivations")
	defer c.done()
	c.vector()
	var table []byte
	for a := byte(0); a < 16; a++ {
		for b := byte(0); b < 16; b++ {
			for d := byte(0); d < 16; d++ {
				table = append(table, TranslateCodon(a, b, d))
			}
		}
	}
	c.check(Render(table, PROTEIN) == v.CodonTable, "IUPAC codon table (4096 codons)")
	codes := map[string][]byte{"x": mustNorm(t, v.X, DNA), "y": mustNorm(t, v.Y, DNA)}
	dt, err := BuildDelta(edits3(t, v.DeltaEdits), Nuc, nil)
	c.check(err == nil && dt.ID().Hex() == v.DeltaID, "delta id")
	resolve := func(id Hash, fam Family) ([]Edit, error) {
		if dt == nil || id != dt.ID() {
			return nil, fmt.Errorf("unknown delta %s", id.Hex())
		}
		return FromRecords(dt.Records, nil, fam)
	}
	for _, x := range v.Cases {
		c.vector()
		var inputs []Input
		var ids []Hash
		for k, in := range x.Inputs {
			p := Profile(atoi(t, in[1]))
			cs := codes[in[0].(string)]
			inputs = append(inputs, Input{p, cs})
			tr, _ := Build(cs, p)
			ids = append(ids, tr.ID())
			c.check(tr.ID().Hex() == x.InputIDs[k], "op %d input %d id", x.Op, k)
		}
		prof, out, err := RunOp(x.Op, inputs, mustHex(t, x.Params), resolve)
		if !c.check(err == nil && prof == x.OutputProfile && K(out).Hex() == x.OutputKeccak, "op %d run: %v", x.Op, err) {
			continue
		}
		ot, _ := Build(out, prof)
		c.check(ot.ID().Hex() == x.Output, "op %d output id", x.Op)
		rid, err := ReceiptID(x.Op, ids, mustHex(t, x.Params), ot.ID())
		c.check(err == nil && rid.Hex() == x.Receipt, "op %d receipt", x.Op)
	}
}

func TestExtraMetadata(t *testing.T) {
	var v struct {
		Canonical   []struct{ Input, Canonical, Digest string }
		Rejects     []string
		RejectsUTF8 []string `json:"rejects_utf8"`
		TextAccept  []struct {
			Text, Canonical, Digest string
		} `json:"text_accept"`
		Commits []struct {
			Parents        []string
			Author         string
			Time           uint64
			Meta, Tree, ID string
		}
		Views []struct {
			Seq    string
			Layers [][2]any
			ID     string
		}
	}
	extra(t, "metadata", &v)
	c := newExtraTally(t, "metadata")
	defer c.done()
	for _, x := range v.Canonical {
		c.vector()
		got, err := CanonicalJSONText([]byte(x.Input))
		c.check(err == nil && string(got) == x.Canonical, "canonical JSON of %.40s: %s (%v)", x.Input, got, err)
		c.check(K([]byte{DMeta}, got).Hex() == x.Digest, "digest of %.40s", x.Input)
	}
	for _, x := range v.Rejects {
		c.vector()
		_, err := CanonicalJSONText([]byte(x))
		c.check(err != nil, "%s must be rejected", x)
	}
	if len(v.RejectsUTF8) == 0 || len(v.TextAccept) == 0 {
		t.Fatal("metadata: rejects_utf8 or text_accept missing")
	}
	for _, x := range v.RejectsUTF8 { // byte strings: invalid UTF-8, or a byte-order mark
		c.vector()
		_, err := ParseMetadataJSON(mustHex(t, x))
		c.check(err != nil, "%s must be rejected", x)
	}
	for _, x := range v.TextAccept {
		c.vector()
		got, err := CanonicalJSONText([]byte(x.Text))
		c.check(err == nil && string(got) == x.Canonical, "canonical JSON of %q: %s (%v)", x.Text, got, err)
		c.check(K([]byte{DMeta}, got).Hex() == x.Digest, "digest of %q", x.Text)
	}
	for _, x := range v.Commits {
		c.vector()
		var ps []Hash
		for _, p := range x.Parents {
			ps = append(ps, mustHash(t, p))
		}
		var author [20]byte
		copy(author[:], mustHex(t, x.Author))
		id, err := CommitID(mustHash(t, x.Tree), ps, author, x.Time, mustHash(t, x.Meta))
		c.check(err == nil && id.Hex() == x.ID, "commit with %d parents", len(ps))
	}
	for _, x := range v.Views {
		c.vector()
		var ls []Layer
		for _, l := range x.Layers {
			ls = append(ls, Layer{atoi(t, l[0]), mustHash(t, l[1].(string))})
		}
		id, err := ViewID(mustHash(t, x.Seq), ls)
		c.check(err == nil && id.Hex() == x.ID, "view with %d layers", len(ls))
	}
}

func TestExtraAliases(t *testing.T) {
	var v []struct {
		Letters string
		Profile Profile
		Refget  *string
		MD5     *string
	}
	extra(t, "aliases", &v)
	c := newExtraTally(t, "aliases")
	defer c.done()
	for _, x := range v {
		c.vector()
		codes := mustNorm(t, x.Letters, x.Profile)
		rg, ok1 := RefgetID(codes, x.Profile)
		md, ok2 := MD5ID(codes, x.Profile)
		c.check((x.Refget == nil && !ok1) || (x.Refget != nil && ok1 && rg == *x.Refget), "%q refget %s", x.Letters, rg)
		c.check((x.MD5 == nil && !ok2) || (x.MD5 != nil && ok2 && md == *x.MD5), "%q md5 %s", x.Letters, md)
	}
}

func TestExtraCIDs(t *testing.T) {
	var v []struct {
		Object string
		Leaf   bool
		CID    string
	}
	extra(t, "cids", &v)
	c := newExtraTally(t, "cids")
	defer c.done()
	for _, x := range v {
		c.vector()
		obj := mustHex(t, x.Object)
		got := NodeCID(obj)
		if x.Leaf {
			got = LeafCID(obj)
		}
		c.check(got == x.CID, "cid %s want %s", got, x.CID)
	}
}

// consensus rebuilds the valid proof that a kind of proof_reject cases was made from: each case
// changes one thing in it, so in every field the value most cases share is the original one.
func consensus[T any](cases []T) T {
	var out T
	ov := reflect.ValueOf(&out).Elem()
	for f := 0; f < ov.NumField(); f++ {
		counts, best := map[string]int{}, 0
		for _, x := range cases {
			fv := reflect.ValueOf(x).Field(f)
			k := fmt.Sprint(fv.Interface())
			if counts[k]++; counts[k] > best {
				best = counts[k]
				ov.Field(f).Set(fv)
			}
		}
	}
	return out
}

// proof_reject (SPEC §6): valid range, path, record and lookup proofs with one thing changed,
// which every verifier must refuse. As a control, the proof each kind was made from is rebuilt
// from its cases (consensus) and must verify, so that every refusal comes from the verifier and
// not from reading the case wrongly.
func TestExtraProofReject(t *testing.T) {
	type pathCase struct {
		Why, ID string
		Profile Profile
		N       uint64
		Top     string
		Nodes   []string
		Leaf    string
		Pos     uint64
	}
	var v struct {
		Range []struct {
			Why   string
			Proof json.RawMessage
		}
		Path   []pathCase
		Record []struct {
			Why   string
			Proof json.RawMessage
		}
		Lookup []struct {
			Why, Key string
			Result   json.RawMessage
		}
	}
	extra(t, "proof_reject", &v)
	if len(v.Range) == 0 || len(v.Path) == 0 || len(v.Record) == 0 || len(v.Lookup) == 0 {
		t.Fatal("proof_reject: a kind of proof is missing")
	}

	cr := newExtraTally(t, "proof_reject.range")
	defer cr.done()
	var ranges []RangeProof
	for _, x := range v.Range {
		cr.vector()
		pr, err := ParseRangeProof(x.Proof)
		if err == nil {
			ranges = append(ranges, *pr)
			_, err = VerifyRange(pr)
		}
		cr.check(err != nil, "a range proof with %s must be refused", x.Why)
	}
	good := consensus(ranges)
	codes, err := VerifyRange(&good)
	cr.check(err == nil && uint64(len(codes)) == good.End-good.Start, "control: the original range proof verifies: %v", err)

	cp := newExtraTally(t, "proof_reject.path")
	defer cp.done()
	verifyPath := func(x pathCase) error {
		pp := &PathProof{Pos: x.Pos, Nodes: make([]HexBytes, len(x.Nodes)), Leaf: mustHex(t, x.Leaf)}
		for i, s := range x.Nodes {
			pp.Nodes[i] = mustHex(t, s)
		}
		_, _, err := VerifyPath(mustHash(t, x.ID), x.Profile, x.N, mustHash(t, x.Top), pp)
		return err
	}
	for _, x := range v.Path {
		cp.vector()
		cp.check(verifyPath(x) != nil, "a path proof with %s must be refused", x.Why)
	}
	err = verifyPath(consensus(v.Path))
	cp.check(err == nil, "control: the original path proof verifies: %v", err)

	cx := newExtraTally(t, "proof_reject.record")
	defer cx.done()
	var recs []RecordProof
	for _, x := range v.Record {
		cx.vector()
		var pr RecordProof
		err := json.Unmarshal(x.Proof, &pr) // an index is a u64: "index": -1 is refused here
		if err == nil {
			recs = append(recs, pr)
			_, err = VerifyIndex(&pr)
		}
		cx.check(err != nil, "a record proof with %s must be refused", x.Why)
	}
	goodRec := consensus(recs)
	_, err = VerifyIndex(&goodRec)
	cx.check(err == nil, "control: the original record proof verifies: %v", err)

	cl := newExtraTally(t, "proof_reject.lookup")
	defer cl.done()
	for _, x := range v.Lookup {
		cl.vector()
		var res LookupResult
		err := json.Unmarshal(x.Result, &res)
		if err == nil {
			_, _, err = VerifyLookup(&res, mustHex(t, x.Key))
		}
		cl.check(err != nil, "a lookup with %s must be refused", x.Why)
	}
}
