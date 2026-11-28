package gsq

import (
	"bytes"
	"encoding/json"
	"errors"
	"regexp"
	"sort"
	"strconv"
	"strings"
	"testing"
)

// Port-local tests of coordinate maps (SPEC §9.1) and verifiable histories (SPEC §10.4), beyond
// the maps and histories groups of splice_vectors.json.

// bruteLift is Lift by its definition, over every copied segment (Lift prunes with a search).
func bruteLift(segs []Segment, iv Interval, input int, strict bool) []Interval {
	a, b := iv[0], iv[1]
	out := []Interval{}
	for _, sg := range segs {
		if input < 0 || sg.Input != input {
			continue
		}
		s, e, o := sg.From, sg.From+(sg.End-sg.Start), sg.Start
		if strict {
			if s <= a && b <= e && (a < b || s < e) {
				out = append(out, Interval{o + a - s, o + b - s})
			}
		} else if lo, hi := max(a, s), min(b, e); lo < hi {
			out = append(out, Interval{o + lo - s, o + hi - s})
		}
	}
	sort.Slice(out, func(i, j int) bool { return intervalLess(out[i], out[j]) })
	return out
}

func bruteOrigin(segs []Segment, iv Interval) []Segment {
	out := []Segment{}
	for _, sg := range segs {
		if lo, hi := max(iv[0], sg.Start), min(iv[1], sg.End); lo < hi {
			from := uint64(0)
			if sg.Input >= 0 {
				from = sg.From + lo - sg.Start
			}
			out = append(out, Segment{lo, hi, sg.Input, from})
		}
	}
	return out
}

// spliceOutput builds the codes of a splice case's piece table.
func spliceOutput(t *testing.T, x spliceCase) []byte {
	in := spliceInputs(t)
	var out []byte
	for _, p := range x.Pieces {
		if p.Codes != nil {
			out = append(out, mustHex(t, *p.Codes)...)
		} else {
			out = append(out, in[*p.Input].codes[p.Start:p.End]...)
		}
	}
	return out
}

// Lift and Origin against their definition on the maps of every accepted certificate and on random
// piece tables, and the symbols of every image against the sequences themselves.
func TestPropCoordinateMaps(t *testing.T) {
	c := newPropTally(t, "p:coordinate_maps")
	defer c.done()
	var cases []spliceCase
	var ids map[string]string
	spliceVec(t, "splice", &cases)
	spliceVec(t, "input_ids", &ids)
	byID := map[string]string{}
	for name, id := range ids {
		byID[id] = name
	}
	in := spliceInputs(t)
	acc := spliceAccepted(t)
	rng := &splitmix{17}
	for _, x := range cases {
		c.vector()
		cert := mustCert(t, acc[x.Name])
		_, segs, err := CoordinateMap(cert)
		if !c.check(err == nil, "%s: %v", x.Name, err) {
			continue
		}
		var o uint64
		ok := true
		for _, sg := range segs {
			ok = ok && sg.Start == o && sg.End > sg.Start
			o = sg.End
		}
		c.check(ok && o == x.Output.N, "%s: the segments tile the output", x.Name)
		out := spliceOutput(t, x)
		okDef, okSym := true, true
		for k, h := range cert.Inputs {
			src := in[byID[SeqID(cert.Profile, h.N, h.Top).Hex()]].codes
			for q := 0; q < 40; q++ {
				a := rng.next() % (h.N + 1)
				b := a + rng.next()%min(h.N-a+1, 30000)
				if q%5 == 0 {
					b = a
				}
				for _, strict := range []bool{true, false} {
					got, err := Lift(segs, []Interval{{a, b}}, k, strict)
					if err != nil || !jsonEqual(toJSON(t, got[0]), toJSON(t, bruteLift(segs, Interval{a, b}, k, strict))) {
						okDef = false
						continue
					}
					for _, img := range got[0] {
						if strict { // a whole image holds the interval's symbols
							okSym = okSym && img[1]-img[0] == b-a && bytes.Equal(out[img[0]:img[1]], src[a:b])
							continue
						}
						parts, _ := Origin(segs, []Interval{img}) // a loose image is one copied part of [a, b)
						okSym = okSym && len(parts[0]) == 1 && parts[0][0].Input == k && parts[0][0].From >= a &&
							parts[0][0].From+img[1]-img[0] <= b &&
							bytes.Equal(out[img[0]:img[1]], src[parts[0][0].From:parts[0][0].From+img[1]-img[0]])
					}
				}
			}
		}
		for q := 0; q < 40 && x.Output.N > 0; q++ {
			a := rng.next() % (x.Output.N + 1)
			b := a + rng.next()%min(x.Output.N-a+1, 30000)
			got, err := Origin(segs, []Interval{{a, b}})
			okDef = okDef && err == nil && jsonEqual(toJSON(t, got[0]), toJSON(t, bruteOrigin(segs, Interval{a, b})))
		}
		c.check(okDef, "%s: Lift and Origin agree with their definition", x.Name)
		c.check(okSym, "%s: every image holds the symbols of its source", x.Name)
	}
	// random piece tables over three inputs, with literal pieces, repeats and empty intervals
	c.vector()
	okDef := true
	for round := 0; round < 200; round++ {
		var segs []Segment
		var o uint64
		for p := 0; p < 1+int(rng.next()%12); p++ {
			ln := 1 + rng.next()%300
			if rng.next()%4 == 0 {
				segs = append(segs, Segment{o, o + ln, -1, 0})
			} else {
				segs = append(segs, Segment{o, o + ln, int(rng.next() % 3), rng.next() % 1000})
			}
			o += ln
		}
		for q := 0; q < 30; q++ {
			a := rng.next() % 1400
			b := a + rng.next()%400
			if q%4 == 0 {
				b = a
			}
			k := int(rng.next()%4) - 1
			for _, strict := range []bool{true, false} {
				got, err := Lift(segs, []Interval{{a, b}}, k, strict)
				okDef = okDef && err == nil && jsonEqual(toJSON(t, got[0]), toJSON(t, bruteLift(segs, Interval{a, b}, k, strict)))
			}
			got, err := Origin(segs, []Interval{{a % (o + 1), min(b, o)}})
			okDef = okDef && err == nil && (a%(o+1) > min(b, o) ||
				jsonEqual(toJSON(t, got[0]), toJSON(t, bruteOrigin(segs, Interval{a % (o + 1), min(b, o)}))))
		}
	}
	c.check(okDef, "200 random piece tables: Lift and Origin agree with their definition")
	c.vector()
	cert := mustCert(t, acc["insert_at_start"])
	_, want, _ := CoordinateMap(cert)
	cert.Pieces = append([]CertPiece{{Literal: true, Letters: ""}}, append(cert.Pieces, CertPiece{Input: 0, Start: 9, End: 9})...)
	_, got, err := CoordinateMap(cert)
	c.check(err == nil && jsonEqual(toJSON(t, got), toJSON(t, want)), "empty pieces have no segment: %s", toJSON(t, got))
	_, err = Lift(nil, []Interval{{5, 4}}, 0, true)
	_, err2 := Origin(nil, []Interval{{5, 4}})
	c.check(err != nil && err2 != nil, "an interval that ends before it starts is refused")
}

// ---------------------------------------------------------------------------- histories

func historyVector(t *testing.T) (map[string]any, Hash) {
	var v struct {
		Accept []struct {
			TrustedRoot string `json:"trusted_root"`
			Bundle      json.RawMessage
		}
	}
	spliceVec(t, "histories", &v)
	return decodeAny(t, v.Accept[0].Bundle), mustHash(t, v.Accept[0].TrustedRoot)
}

func decodeAny(t *testing.T, raw []byte) map[string]any {
	t.Helper()
	d := json.NewDecoder(bytes.NewReader(raw))
	d.UseNumber()
	var m map[string]any
	if err := d.Decode(&m); err != nil {
		t.Fatal(err)
	}
	return m
}

func entriesOf(b map[string]any) []map[string]any {
	var out []map[string]any
	for _, e := range b["entries"].([]any) {
		out = append(out, e.(map[string]any))
	}
	return out
}

// rehash recomputes every commit id of a bundle and the first parents that follow, as a forger
// who changed an entry would.
func rehash(t *testing.T, b map[string]any) {
	t.Helper()
	var prev *Hash
	for _, e := range entriesOf(b) {
		ps := e["parents"].([]any)
		if prev != nil {
			ps[0] = prev.Hex()
		}
		parents := make([]Hash, len(ps))
		for i, p := range ps {
			parents[i] = mustHash(t, p.(string))
		}
		md, err := MetaDigest(e["meta"])
		if err != nil {
			t.Fatal(err)
		}
		var author [20]byte
		copy(author[:], mustHex(t, e["author"].(string)))
		tm, err := strconv.ParseUint(string(e["time"].(json.Number)), 10, 64)
		if err != nil {
			t.Fatal(err)
		}
		cid, err := CommitID(mustHash(t, e["tree"].(string)), parents, author, tm, md)
		if err != nil {
			t.Fatal(err)
		}
		e["commit"] = cid.Hex()
		prev = &cid
	}
}

func historyVerdict(t *testing.T, b map[string]any, root *Hash) error {
	t.Helper()
	raw, err := json.Marshal(b)
	if err != nil {
		t.Fatal(err)
	}
	hb, err := ParseHistoryBundle(raw)
	if err == nil {
		_, err = VerifyHistory(hb, root)
	}
	return err
}

// single-leaf certificates made by hand: out is the concatenation of the inputs' sequences and of
// letters
func handCertificate(t *testing.T, out *SeqTree, inputs []*SeqTree, pieces []CertPiece) map[string]any {
	t.Helper()
	c := &Certificate{Gsq: 3, Kind: "splice", Profile: out.Profile, Pieces: pieces,
		Output: SeqHeader{N: out.N, Top: out.Top()}, Leaves: []HexBytes{out.Objects[out.Top()]}}
	for _, in := range inputs {
		id := in.ID()
		c.Inputs = append(c.Inputs, SeqHeader{ID: &id, N: in.N, Top: in.Top()})
		c.Leaves = append(c.Leaves, in.Objects[in.Top()])
	}
	if _, err := VerifyCertificate(c); err != nil {
		t.Fatalf("hand-made certificate: %v", err)
	}
	return decodeAny(t, toJSON(t, c))
}

func TestPropHistories(t *testing.T) {
	c := newPropTally(t, "p:histories")
	defer c.done()
	reason := func(err error, want string) bool { return err != nil && strings.Contains(err.Error(), want) }

	// the vector branch, changed and re-hashed by a forger: only the rule at stake refuses it
	c.vector()
	b, root := historyVector(t)
	rehash(t, b)
	c.check(historyVerdict(t, b, &root) == nil, "control: re-hashing an unchanged bundle keeps it valid")
	for _, x := range []struct {
		what   string
		rehash bool // re-hash the chain after the change, so that only the rule at stake fails
		f      func(b map[string]any)
		want   string
	}{
		// a receipt certifies the edit script the commit records, and nothing else
		{"another member in the edit script", true, func(b map[string]any) {
			entriesOf(b)[1]["meta"].(map[string]any)["edit_script"].(map[string]any)["member"] = "chrX"
		}, "entry 1: a certified receipt for an edit script the commit does not record"},
		{"another base in the edit script", true, func(b map[string]any) {
			entriesOf(b)[1]["meta"].(map[string]any)["edit_script"].(map[string]any)["base"] = "0x" + strings.Repeat("11", 32)
		}, "entry 1: a certified receipt for an edit script the commit does not record"},
		{"another delta in the edit script", true, func(b map[string]any) {
			entriesOf(b)[2]["meta"].(map[string]any)["edit_script"].(map[string]any)["delta"] = "0x" + strings.Repeat("22", 32)
		}, "entry 2: the receipt is not the edit the commit records"},
		{"a delta of 31 bytes in the edit script", true, func(b map[string]any) {
			entriesOf(b)[2]["meta"].(map[string]any)["edit_script"].(map[string]any)["delta"] = "0x" + strings.Repeat("22", 31)
		}, "entry 2: expected 32 bytes, got 31"},
		{"no edit script", true, func(b map[string]any) {
			delete(entriesOf(b)[1]["meta"].(map[string]any), "edit_script")
		}, "entry 1: a certified receipt for an edit script the commit does not record"},
		{"a certified receipt on the merge, whose commit records no edit script", false, func(b map[string]any) {
			e := entriesOf(b)
			e[3]["certified_receipt"] = e[2]["certified_receipt"]
			delete(e[3], "certificate")
		}, "entry 3: a certified receipt for an edit script the commit does not record"},
		// ...and a recorded edit script needs its receipt
		{"the merge's certificate given to the edit", false, func(b map[string]any) {
			e := entriesOf(b)
			e[1]["certificate"] = e[3]["certificate"]
			delete(e[1], "certified_receipt")
		}, "entry 1: the commit records an edit script but carries no certified receipt"},
		{"the inserted sequence's certificate removed from the receipt", false, func(b map[string]any) {
			delete(entriesOf(b)[2]["certified_receipt"].(map[string]any), "input_certificates")
		}, "entry 2: inserted sequence 0x"},
		{"input certificates that are not an object", false, func(b map[string]any) { entriesOf(b)[3]["input_certificates"] = []any{1, 2} },
			"entry 3: input_certificates must be an object"},
		{"a member history entry without its member proof", false, func(b map[string]any) {
			delete(entriesOf(b)[0], "member_proof")
		}, "entry 0: a member history needs a member proof"},
		{"the bundle's root_sequence malformed", false, func(b map[string]any) { b["root_sequence"] = "nonsense" },
			"root_sequence: malformed hex string"},
		{"the bundle's root_sequence another sequence", false, func(b map[string]any) {
			b["root_sequence"] = entriesOf(b)[3]["sequence"]
		}, "root_sequence is not the first entry's sequence"},
		{"the bundle's head another commit", false, func(b map[string]any) { b["head"] = entriesOf(b)[2]["commit"] },
			"head is not the last entry's commit"},
		{"the bundle's head null", false, func(b map[string]any) { b["head"] = nil }, "head: expected a hex string"},
		{"an author of 21 bytes", false, func(b map[string]any) { entriesOf(b)[1]["author"] = "0x" + strings.Repeat("ab", 21) },
			"entry 1: expected 20 bytes, got 21"},
		{"the bundle's member null", false, func(b map[string]any) { b["member"] = nil }, "entry 0: the proof shows member 'chrH'"},
		{"the bundle's member another name", false, func(b map[string]any) { b["member"] = "chrX" }, "entry 0: the proof shows member 'chrH'"},
		{"a member proof of another index", false, func(b map[string]any) {
			entriesOf(b)[0]["member_proof"].(map[string]any)["index"] = json.Number("1")
		}, "entry 0: member proof"},
		{"a member proof whose index is a string", false, func(b map[string]any) {
			entriesOf(b)[0]["member_proof"].(map[string]any)["index"] = "0"
		}, "entry 0: member proof"},
		{"nine parents", false, func(b map[string]any) {
			e := entriesOf(b)[3]
			for len(e["parents"].([]any)) < 9 {
				e["parents"] = append(e["parents"].([]any), "0x"+strings.Repeat("33", 32))
			}
		}, "entry 3: a commit has at most 8 parents"},
		{"metadata with a float", false, func(b map[string]any) {
			entriesOf(b)[3]["meta"].(map[string]any)["score"] = json.Number("1.5")
		}, "json: numbers are integers, not 1.5"},
		{"a commit time of 2^64", false, func(b map[string]any) { entriesOf(b)[1]["time"] = json.Number("18446744073709551616") },
			"entry 1: commit time must be below 2^64"},
		{"a commit time true", false, func(b map[string]any) { entriesOf(b)[1]["time"] = true },
			"entry 1: commit time must be an integer"},
		{"no metadata", false, func(b map[string]any) { entriesOf(b)[2]["meta"] = nil }, "entry 2: commit without metadata"},
	} {
		b, _ := historyVector(t)
		x.f(b)
		if x.rehash {
			rehash(t, b)
		}
		err := historyVerdict(t, b, &root)
		c.check(reason(err, x.want), "%s: refused with %q, got %v", x.what, x.want, err)
	}
	// what the reference does not read is not read (certificates of entries that change nothing,
	// unknown fields), what it accepts is accepted (digit strings for integers, input certificates
	// that Python counts as false, the v3.1.0 place of a receipt's input certificates)
	c.vector()
	for _, x := range []struct {
		what string
		f    func(b map[string]any)
	}{
		{"a junk certificate on the root entry", func(b map[string]any) { entriesOf(b)[0]["certificate"] = "junk" }},
		{"an unknown field", func(b map[string]any) { entriesOf(b)[1]["comment"] = []any{1, 2} }},
		{"input certificates false", func(b map[string]any) { entriesOf(b)[1]["input_certificates"] = false }},
		{"a commit time as a string of digits", func(b map[string]any) {
			e := entriesOf(b)[2]
			e["time"] = string(e["time"].(json.Number))
		}},
		{"no head and no root_sequence", func(b map[string]any) {
			delete(b, "head")
			delete(b, "root_sequence")
		}},
		{"the receipt's input certificates on the entry (v3.1.0)", func(b map[string]any) {
			e := entriesOf(b)[2]
			r := e["certified_receipt"].(map[string]any)
			e["input_certificates"] = r["input_certificates"]
			delete(r, "input_certificates")
		}},
	} {
		b, _ := historyVector(t)
		x.f(b)
		err := historyVerdict(t, b, &root)
		c.check(err == nil, "%s: accepted as by the reference (%v)", x.what, err)
	}
	// a change certified by letters alone does not start from the previous sequence: refused (SPEC
	// §10.4; the reference accepted it before 3.1's review and then failed to lift through it)
	c.vector()
	b, _ = historyVector(t)
	small := spliceInputs(t)["dna_small"].codes
	merged, err := Apply(small[:60000], []Edit{{1000, 1, mustNorm(t, "G", DNA)}, {30000, 0, mustNorm(t, strings.Repeat("ACGT", 1250), DNA)},
		{50000, 30, nil}})
	if err != nil {
		t.Fatal(err)
	}
	mt, _ := Build(merged, DNA)
	e3 := entriesOf(b)[3]
	if c.check(mt.ID().Hex() == e3["sequence"], "the merged sequence is rebuilt from the root and the three edits") {
		lc := &Certificate{Gsq: 3, Kind: "splice", Profile: DNA, Pieces: []CertPiece{{Literal: true, Letters: Render(merged, DNA)}},
			Output: SeqHeader{N: mt.N, Top: mt.Top()}}
		for _, x := range mt.Nodes() { // by position: an N2R leaf also starts with 0x01
			lc.Nodes = append(lc.Nodes, x)
		}
		for _, it := range mt.Leaves() {
			lc.Leaves = append(lc.Leaves, mt.Objects[it.Hash])
		}
		e3["certificate"] = decodeAny(t, toJSON(t, lc))
		raw, _ := json.Marshal(b)
		hb, _ := ParseHistoryBundle(raw)
		_, err := VerifyHistory(hb, &root)
		_, _, err2 := LiftHistory(hb, []Interval{{10, 20}}, true, nil)
		const want = "entry 3: the certificate's first input must be the previous sequence"
		c.check(reason(err, want) && reason(err2, want), "a change built from letters alone is refused (%v; %v)", err, err2)
	}
	// histories of sequence and view trees, made by hand
	c.vector()
	x := mustNorm(t, "ATGGCCATTGTAATGGGCCGC", DNA)
	y := mustNorm(t, "TGAAAGGGTGCCCGATAG", DNA)
	tx, _ := Build(x, DNA)
	ty, _ := Build(y, DNA)
	txy, _ := Build(append(append([]byte(nil), x...), y...), DNA)
	cat := handCertificate(t, txy, []*SeqTree{tx, ty}, []CertPiece{{Input: 0, Start: 0, End: tx.N}, {Input: 1, Start: 0, End: ty.N}})
	letters := handCertificate(t, ty, nil, []CertPiece{{Literal: true, Letters: Render(y, DNA)}})
	zero := "0x" + strings.Repeat("00", 20)
	mk := func(tree1 string, extra map[string]any) map[string]any {
		e0 := map[string]any{"tree": tx.ID().Hex(), "sequence": tx.ID().Hex(), "parents": []any{}, "author": zero,
			"time": json.Number("1761264000"), "meta": map[string]any{"message": "root"}}
		e1 := map[string]any{"tree": tree1, "sequence": txy.ID().Hex(), "parents": []any{"0x00"}, "author": zero,
			"time": json.Number("1761264060"), "meta": map[string]any{"message": "append"}, "certificate": cat,
			"input_certificates": map[string]any{ty.ID().Hex(): letters}}
		for k, v := range extra {
			e1[k] = v
		}
		b := map[string]any{"gsq": 3, "kind": "history", "member": nil, "entries": []any{e0, e1}}
		rehash(t, b)
		return b
	}
	seqRoot := tx.ID()
	sb := mk(txy.ID().Hex(), nil)
	raw, _ := json.Marshal(sb)
	hb, _ := ParseHistoryBundle(raw)
	s, err := VerifyHistory(hb, &seqRoot)
	_, lifted, err2 := LiftHistory(hb, []Interval{{0, 5}, {15, 21}, {21, 21}}, true, nil)
	c.check(err == nil && s.Changes == 1 && s.Member == nil && s.Sequence == txy.ID() && err2 == nil &&
		string(toJSON(t, lifted)) == "[[[0,5]],[[15,21]],[[21,21]]]",
		"a sequence-tree history verifies and lifts (%+v, %v, %s, %v)", s, err, toJSON(t, lifted), err2)
	mask := K([]byte("a mask layer"))
	vid, _ := ViewID(txy.ID(), []Layer{{KindMask, mask}})
	view := map[string]any{"seq": txy.ID().Hex(), "layers": []any{[]any{json.Number("4"), mask.Hex()}}}
	c.check(historyVerdict(t, mk(vid.Hex(), map[string]any{"view": view}), &seqRoot) == nil, "a view-tree history verifies")
	badView := map[string]any{"seq": txy.ID().Hex(), "layers": []any{[]any{json.Number("5"), mask.Hex()}}}
	c.check(reason(historyVerdict(t, mk(vid.Hex(), map[string]any{"view": badView}), &seqRoot), "entry 1: view id mismatch"),
		"a view whose layers do not hash to the tree is refused")
	noLayers := map[string]any{"seq": txy.ID().Hex()}
	vid0, _ := ViewID(txy.ID(), nil)
	c.check(historyVerdict(t, mk(vid0.Hex(), map[string]any{"view": noLayers}), &seqRoot) != nil,
		"a view without layers is refused (the reference reads them)")
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), map[string]any{"input_certificates": map[string]any{}}), &seqRoot),
		"is neither the previous sequence nor certified"), "an inserted sequence without its certificate is refused")
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), map[string]any{"input_certificates": map[string]any{ty.ID().Hex(): cat}}),
		&seqRoot), "must be built from letters alone"), "an inserted sequence certified by a splice of others is refused")
	same := handCertificate(t, ty, []*SeqTree{ty}, []CertPiece{{Input: 0, Start: 0, End: ty.N}})
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), map[string]any{"input_certificates": map[string]any{ty.ID().Hex(): same}}),
		&seqRoot), "must be built from letters alone"), "an inserted sequence certified as a copy of itself is refused")
	// the certificate must prove the commit's sequence: a valid certificate of another output (here
	// the previous sequence copied whole) is refused
	selfCopy := handCertificate(t, tx, []*SeqTree{tx}, []CertPiece{{Input: 0, Start: 0, End: tx.N}})
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), map[string]any{"certificate": selfCopy}), &seqRoot),
		"entry 1: the certificate's output is not the commit's sequence"), "a certificate of another output is refused")
	// the previous sequence must be the certificate's first input (listed second, the first input
	// would go unchecked)
	swapped := handCertificate(t, txy, []*SeqTree{ty, tx}, []CertPiece{{Input: 1, Start: 0, End: tx.N}, {Input: 0, Start: 0, End: ty.N}})
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), map[string]any{"certificate": swapped, "input_certificates": map[string]any{}}),
		&seqRoot), "entry 1: the certificate's first input must be the previous sequence"),
		"a certificate whose previous sequence is its second input is refused")

	// images composed along a history are listed in output order (lift_history sorts them): a
	// duplication, then the copies swapped around a new letter
	c.vector()
	r := mustNorm(t, "AAAAACCCCC", DNA)
	tr, _ := Build(r, DNA)
	d1 := append(append([]byte(nil), r...), r...)
	t1, _ := Build(d1, DNA)
	d2 := append(append(append([]byte(nil), d1[10:]...), mustNorm(t, "G", DNA)...), d1[:10]...)
	t2, _ := Build(d2, DNA)
	c1 := handCertificate(t, t1, []*SeqTree{tr}, []CertPiece{{Input: 0, Start: 0, End: 10}, {Input: 0, Start: 0, End: 10}})
	c2 := handCertificate(t, t2, []*SeqTree{t1}, []CertPiece{{Input: 0, Start: 10, End: 20}, {Literal: true, Letters: "G"},
		{Input: 0, Start: 0, End: 10}})
	entry := func(tree *SeqTree, msg string, tm int, cert map[string]any) map[string]any {
		e := map[string]any{"tree": tree.ID().Hex(), "sequence": tree.ID().Hex(), "parents": []any{"0x00"}, "author": zero,
			"time": json.Number(strconv.Itoa(tm)), "meta": map[string]any{"message": msg}}
		if cert != nil {
			e["certificate"] = cert
		} else {
			e["parents"] = []any{}
		}
		return e
	}
	hist := map[string]any{"gsq": 3, "kind": "history", "member": nil, "entries": []any{entry(tr, "root", 1761264000, nil),
		entry(t1, "duplicate", 1761264060, c1), entry(t2, "swap", 1761264120, c2)}}
	rehash(t, hist)
	raw, _ = json.Marshal(hist)
	hb, _ = ParseHistoryBundle(raw)
	trRoot := tr.ID()
	_, lifted, err = LiftHistory(hb, []Interval{{0, 10}, {2, 4}}, true, &trRoot)
	c.check(err == nil && string(toJSON(t, lifted)) == "[[[0,10],[11,21]],[[2,4],[13,15]]]",
		"lifted through a duplication and a swap: %s (%v)", toJSON(t, lifted), err)

	// a refusal inside a nested certificate names the entry, then the certificate's own text
	c.vector()
	b, _ = historyVector(t)
	mc := entriesOf(b)[3]["certificate"].(map[string]any)
	mc["leaves"] = mc["leaves"].([]any)[1:]
	err = historyVerdict(t, b, &root)
	c.check(err != nil && errors.Is(err, ErrHistory) && errors.Is(err, ErrCert) &&
		regexp.MustCompile(`^gsq: history: entry 3: missing (output|input) (leaf|top) 0x`).MatchString(err.Error()),
		"a nested certificate's refusal reads \"entry 3: <its text>\": %v", err)
	// a change carries one proof: with a certified receipt besides its certificate (whose
	// certificate, never verified, would move the images) it is refused
	c.vector()
	b, _ = historyVector(t)
	e3 = entriesOf(b)[3]
	bogus := decodeAny(t, toJSON(t, e3["certificate"]))
	p0 := bogus["pieces"].([]any)[0].(map[string]any)
	for _, key := range []string{"start", "end"} {
		v, _ := strconv.Atoi(string(p0[key].(json.Number)))
		p0[key] = json.Number(strconv.Itoa(v + 7))
	}
	e3["certified_receipt"] = map[string]any{"certificate": bogus}
	raw, _ = json.Marshal(b)
	hb, _ = ParseHistoryBundle(raw)
	_, _, err = LiftHistory(hb, []Interval{{10, 20}, {100, 200}}, true, nil)
	c.check(reason(err, "entry 3: a change carries one proof, a certified receipt or a certificate"),
		"a change with a certificate and a certified receipt is refused: %v", err)
	// an entry's input certificates are keyed by ids, read strictly (any hex spelling of 32 bytes)
	c.vector()
	icKey := func(key string) map[string]any {
		return map[string]any{"input_certificates": map[string]any{key: letters}}
	}
	c.check(historyVerdict(t, mk(txy.ID().Hex(), icKey(strings.ToUpper(ty.ID().Hex()[2:]))), &seqRoot) == nil,
		"an input certificate keyed by its id in uppercase without 0x counts")
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), icKey(ty.ID().Hex()[:64])), &seqRoot), "entry 1: expected 32 bytes, got 31"),
		"an input certificate keyed by 31 bytes is refused")
	c.check(reason(historyVerdict(t, mk(txy.ID().Hex(), icKey("0x"+strings.Repeat("g", 64))), &seqRoot), "entry 1: malformed hex string"),
		"an input certificate keyed by a string that is not hex is refused")
	// "gsq" is the JSON integer 3, a member proof is read as verify_index reads it
	c.vector()
	b, _ = historyVector(t)
	b["gsq"] = true
	c.check(reason(historyVerdict(t, b, &root), "not a gl1-seq history bundle"), "gsq true is refused")
	b, _ = historyVector(t)
	mp := entriesOf(b)[0]["member_proof"].(map[string]any)
	mp["page"] = strings.TrimPrefix(mp["page"].(string), "0x")
	c.check(reason(historyVerdict(t, b, &root), "entry 0: member proof: page: malformed hex string"),
		"a member proof whose page lacks its 0x is refused")
	b, _ = historyVector(t)
	entriesOf(b)[0]["member_proof"].(map[string]any)["rkind"] = true
	c.check(reason(historyVerdict(t, b, &root), "entry 0: the member proof is not for the commit's assembly"),
		"a member proof whose rkind is true is refused")
	// a member proof from another assembly, in a history of the root commit alone
	c.vector()
	b, _ = historyVector(t)
	b["entries"] = b["entries"].([]any)[:1]
	fake := K([]byte("another chrH"))
	rec, _ := AssemblyRecord("chrH", fake, 100, nil)
	other, _ := BuildRTree(KindAssembly, [][]byte{rec}, true)
	pr, _ := other.ProveIndex(0)
	e0 := entriesOf(b)[0]
	e0["member_proof"], e0["sequence"] = decodeAny(t, toJSON(t, pr)), fake.Hex()
	c.check(reason(historyVerdict(t, b, nil), "entry 0: the member proof is not for the commit's assembly"),
		"a member proof from another assembly is refused")
	b, _ = historyVector(t)
	b["entries"] = b["entries"].([]any)[:1]
	c.check(reason(historyVerdict(t, b, &root), "head is not the last entry's commit"),
		"the root commit alone, under the full history's head, is refused")
	delete(b, "head")
	c.check(historyVerdict(t, b, &root) == nil, "control: the root commit alone is a valid history")
}
