package gsq

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"sort"
	"strings"
	"sync"
	"testing"
	"time"
)

// tests/vectors/splice_vectors.json (SPEC 3.1, and 3.2 for the compact binary certificates): piece
// tables over recipe inputs and the ids of their canonical trees, splice certificates to accept and
// to refuse, certified receipts, and the binary encodings of SPEC §6.1. One tally per JSON group;
// the port's own tests of the new code follow (section "port-local"; those of the compact form are
// in compact_test.go).

func spliceVec(t testing.TB, name string, dst any) {
	group(t, vectorFile(t, "splice_vectors.json"), name, dst)
}

func newSpliceTally(t *testing.T, name string) *tally { return newTallyIn(t, secSplice, name) }

type spliceInput struct {
	profile Profile
	codes   []byte
	tree    *SeqTree
}

var (
	spliceInputsOnce sync.Once
	spliceInputsMap  map[string]*spliceInput
)

// spliceInputs decodes and builds the recipe inputs of the file once (SPEC §13).
func spliceInputs(t *testing.T) map[string]*spliceInput {
	t.Helper()
	spliceInputsOnce.Do(func() {
		var v map[string]struct {
			Profile Profile
			Recipe  [][]any
		}
		spliceVec(t, "inputs", &v)
		m := map[string]*spliceInput{}
		for name, x := range v {
			codes := mustNorm(t, recipe(t, x.Recipe), x.Profile)
			tr, err := Build(codes, x.Profile)
			if err != nil {
				t.Fatalf("input %s: %v", name, err)
			}
			m[name] = &spliceInput{x.Profile, codes, tr}
		}
		spliceInputsMap = m
	})
	if spliceInputsMap == nil {
		t.Fatal("splice inputs failed to load")
	}
	return spliceInputsMap
}

func TestSpliceInputs(t *testing.T) {
	var ids map[string]string
	var depths map[string]int
	spliceVec(t, "input_ids", &ids)
	spliceVec(t, "input_depths", &depths)
	t0 := time.Now()
	in := spliceInputs(t)
	t.Logf("decoded and built the %d recipe inputs in %v", len(in), time.Since(t0))
	c := newSpliceTally(t, "inputs")
	defer c.done()
	names := make([]string, 0, len(in))
	for name := range in {
		names = append(names, name)
	}
	sort.Strings(names)
	for _, name := range names {
		c.vector()
		x := in[name]
		c.check(x.tree.ID().Hex() == ids[name], "input %s: id %s want %s", name, x.tree.ID().Hex(), ids[name])
		c.check(x.tree.Depth() == depths[name], "input %s: depth %d want %d", name, x.tree.Depth(), depths[name])
	}
	c.check(len(in) == len(ids) && len(ids) == len(depths), "every input has an id and a depth")
}

type spliceCase struct {
	Name    string
	Profile Profile
	Pieces  []struct {
		Input      *string
		Start, End uint64
		Codes      *string
	}
	Output struct {
		N       uint64
		Top, ID string
	}
}

func TestSpliceSplice(t *testing.T) {
	var v []spliceCase
	spliceVec(t, "splice", &v)
	in := spliceInputs(t)
	c := newSpliceTally(t, "splice")
	defer c.done()
	for _, x := range v {
		c.vector()
		var codes []byte
		ok := true
		for _, p := range x.Pieces {
			if p.Codes != nil {
				codes = append(codes, mustHex(t, *p.Codes)...)
				continue
			}
			src, found := in[*p.Input]
			if !found || src.profile != x.Profile || p.Start > p.End || p.End > src.tree.N {
				ok = false
				break
			}
			codes = append(codes, src.codes[p.Start:p.End]...)
		}
		if !c.check(ok, "%s: a piece names a missing input, another profile or a range outside it", x.Name) {
			continue
		}
		tr, err := Build(codes, x.Profile)
		if !c.check(err == nil, "%s: build: %v", x.Name, err) {
			continue
		}
		c.check(tr.N == x.Output.N, "%s: n %d want %d", x.Name, tr.N, x.Output.N)
		c.check(tr.Top().Hex() == x.Output.Top, "%s: top %s want %s", x.Name, tr.Top().Hex(), x.Output.Top)
		c.check(tr.ID().Hex() == x.Output.ID, "%s: id %s want %s", x.Name, tr.ID().Hex(), x.Output.ID)
	}
}

// sameStatement reports whether a certificate states the piece table of a splice case.
func sameStatement(t *testing.T, cert *Certificate, x spliceCase, ids map[string]string) bool {
	if len(cert.Pieces) != len(x.Pieces) || cert.Profile != x.Profile || cert.Output.N != x.Output.N ||
		cert.Output.Top.Hex() != x.Output.Top {
		return false
	}
	for i, p := range cert.Pieces {
		q := x.Pieces[i]
		if p.Literal {
			codes, err := letterCodes(p.Letters, cert.Profile)
			if err != nil || q.Codes == nil || !bytes.Equal(codes, mustHex(t, *q.Codes)) {
				return false
			}
			continue
		}
		if q.Input == nil || p.Input >= uint64(len(cert.Inputs)) || p.Start != q.Start || p.End != q.End {
			return false
		}
		h := cert.Inputs[p.Input]
		if SeqID(cert.Profile, h.N, h.Top).Hex() != ids[*q.Input] {
			return false
		}
	}
	return true
}

func TestSpliceCertificates(t *testing.T) {
	var v struct {
		Accept []struct {
			Name        string
			Certificate json.RawMessage
			Walk        *struct { // the reference's counts (SPEC §9.1, work bounds)
				Steps           uint64
				SymbolsCompared uint64 `json:"symbols_compared"`
			}
		}
		Reject []struct {
			Name, Why, Error string
			Certificate      json.RawMessage
		}
	}
	var cases []spliceCase
	var ids map[string]string
	spliceVec(t, "certificates", &v)
	spliceVec(t, "splice", &cases)
	spliceVec(t, "input_ids", &ids)
	byName := map[string]spliceCase{}
	for _, x := range cases {
		byName[x.Name] = x
	}

	ca := newSpliceTally(t, "certificates.accept")
	defer ca.done()
	for _, x := range v.Accept {
		ca.vector()
		cert, err := ParseCertificate(x.Certificate)
		if !ca.check(err == nil, "%s: parse: %v", x.Name, err) {
			continue
		}
		s, err := VerifyCertificate(cert)
		if !ca.check(err == nil, "%s: verify: %v", x.Name, err) {
			continue
		}
		sc, found := byName[x.Name]
		ca.check(found && s.Output.Hex() == sc.Output.ID && s.N == sc.Output.N && sameStatement(t, cert, sc, ids),
			"%s: the certificate states the splice case of the same name", x.Name)
		ca.check(jsonEqual(toJSON(t, cert), x.Certificate), "%s: the JSON form reads back unchanged", x.Name)
		bin, err := EncodeCertificate(cert)
		if ca.check(err == nil, "%s: binary encoding: %v", x.Name, err) {
			back, err := DecodeCertificate(bin)
			ok := err == nil && jsonEqual(toJSON(t, back), x.Certificate)
			if ok {
				_, err = VerifyCertificate(back)
			}
			ca.check(ok && err == nil, "%s: binary round trip (%d bytes) and verification: %v", x.Name, len(bin), err)
		}
		// the walk counts the reference's steps and symbols, and the bounds apply to them: exactly
		// the symbols and the steps the walk needs suffice, one fewer does not
		if ca.check(x.Walk != nil, "%s: the vector gives the reference's walk", x.Name) {
			ca.check(s.Steps == x.Walk.Steps && s.SymbolsCompared == x.Walk.SymbolsCompared,
				"%s: %d steps and %d symbols compared, the reference %d and %d", x.Name, s.Steps, s.SymbolsCompared,
				x.Walk.Steps, x.Walk.SymbolsCompared)
		}
		_, err = VerifyCertificateMax(cert, Limits{s.SymbolsCompared, s.Steps})
		ok := err == nil
		if s.SymbolsCompared > 0 {
			_, err2 := VerifyCertificateMax(cert, Limits{s.SymbolsCompared - 1, s.Steps})
			ok = ok && err2 != nil && strings.Contains(err2.Error(), "symbols compared")
		}
		if s.Steps > 0 {
			_, err2 := VerifyCertificateMax(cert, Limits{s.SymbolsCompared, s.Steps - 1})
			ok = ok && err2 != nil && strings.Contains(err2.Error(), "walk steps")
		}
		ca.check(ok, "%s: bounds of %d symbols and %d steps: %v", x.Name, s.SymbolsCompared, s.Steps, err)
	}

	cr := newSpliceTally(t, "certificates.reject")
	defer cr.done()
	for _, x := range v.Reject {
		cr.vector()
		cert, err := ParseCertificate(x.Certificate)
		if err == nil {
			_, err = VerifyCertificate(cert)
		}
		if cr.check(err != nil, "%s (%s) must be refused", x.Name, x.Why) {
			cr.check(errors.Is(err, ErrCert) && strings.Contains(err.Error(), x.Error),
				"%s: refused (%v) at another check than the reference (%s)", x.Name, err, x.Error)
		}
	}
	// control: the certificate most rejected cases were made from verifies
	var bin struct {
		Certificates []struct{ JSON json.RawMessage }
	}
	spliceVec(t, "binary", &bin)
	base, err := ParseCertificate(bin.Certificates[0].JSON)
	if err == nil {
		_, err = VerifyCertificate(base)
	}
	cr.check(err == nil, "control: the certificate the edited cases come from verifies: %v", err)
}

func TestSpliceReceipts(t *testing.T) {
	var v struct {
		Accept []struct {
			Name             string
			Bundle           json.RawMessage
			AssumesCanonical json.RawMessage `json:"assumes_canonical"`
		}
		Reject []struct {
			Name, Why, Error string
			Bundle           json.RawMessage
		}
	}
	spliceVec(t, "receipts", &v)
	ca := newSpliceTally(t, "receipts.accept")
	defer ca.done()
	for _, x := range v.Accept {
		ca.vector()
		b, err := ParseReceiptBundle(x.Bundle)
		if !ca.check(err == nil, "%s: parse: %v", x.Name, err) {
			continue
		}
		s, err := VerifyReceiptBundle(b)
		if !ca.check(err == nil, "%s: verify: %v", x.Name, err) {
			continue
		}
		want := Hash{}
		if b.Certificate != nil {
			want = SeqID(b.Certificate.Profile, b.Certificate.Output.N, b.Certificate.Output.Top)
		} else if b.Recompute != nil {
			want = b.Recompute.Output.ID
		}
		ca.check(s.Receipt == b.Receipt && s.Output == want && s.Op == b.Op, "%s: summary %+v", x.Name, s)
		ca.check(jsonEqual(toJSON(t, s.AssumesCanonical), x.AssumesCanonical), "%s: assumes_canonical %s want %s",
			x.Name, toJSON(t, s.AssumesCanonical), x.AssumesCanonical)
		var certified []Hash // the sequences the bundle certifies from letters: its input certificates
		if b.InputCertificates != nil {
			var ic map[string]json.RawMessage
			if err := json.Unmarshal(b.InputCertificates, &ic); err != nil {
				t.Fatal(err)
			}
			for _, k := range sortedKeys(ic) {
				certified = append(certified, mustHash(t, k))
			}
		}
		ca.check(len(s.CertifiedInputs) == len(certified) && jsonEqual(toJSON(t, s.CertifiedInputs), toJSON(t, append([]Hash{}, certified...))),
			"%s: certified_inputs %s", x.Name, toJSON(t, s.CertifiedInputs))
		ca.check(jsonEqual(toJSON(t, b), x.Bundle), "%s: the JSON form reads back unchanged", x.Name)
	}
	cr := newSpliceTally(t, "receipts.reject")
	defer cr.done()
	for _, x := range v.Reject {
		cr.vector()
		b, err := ParseReceiptBundle(x.Bundle)
		if err == nil {
			_, err = VerifyReceiptBundle(b)
		}
		if cr.check(err != nil, "%s (%s) must be refused", x.Name, x.Why) {
			cr.check(errors.Is(err, ErrCert) && strings.Contains(err.Error(), x.Error),
				"%s: refused (%v) at another check than the reference (%s)", x.Name, err, x.Error)
		}
	}
}

func TestSpliceBinary(t *testing.T) {
	var v struct {
		Proofs []struct {
			JSON json.RawMessage
			Hex  string
		}
		Certificates []struct {
			JSON json.RawMessage
			Hex  string
		}
		Reject []struct{ Name, Hex string }
	}
	spliceVec(t, "binary", &v)
	if len(v.Proofs) == 0 || len(v.Certificates) == 0 || len(v.Reject) == 0 {
		t.Fatal("binary: a group is missing")
	}
	cp := newSpliceTally(t, "binary.proofs")
	defer cp.done()
	for i, x := range v.Proofs {
		cp.vector()
		pr, err := ParseRangeProof(x.JSON)
		if !cp.check(err == nil, "proof %d: parse: %v", i, err) {
			continue
		}
		enc, err := EncodeProof(pr)
		cp.check(err == nil && Hex(enc) == x.Hex, "proof %d: encoding %.60s want %.60s (%v)", i, Hex(enc), x.Hex, err)
		back, err := DecodeProof(mustHex(t, x.Hex))
		cp.check(err == nil && jsonEqual(toJSON(t, back), x.JSON), "proof %d: decodes to the JSON form: %v", i, err)
		if err == nil {
			a, err1 := VerifyRange(pr)
			b, err2 := VerifyRange(back)
			cp.check(err1 == nil && err2 == nil && bytes.Equal(a, b) && uint64(len(a)) == pr.End-pr.Start,
				"proof %d: both forms verify to the same codes (%v, %v)", i, err1, err2)
		}
		any, err := DecodeBinary(mustHex(t, x.Hex))
		_, isProof := any.(*RangeProof)
		cp.check(err == nil && isProof, "proof %d: DecodeBinary gives a range proof: %v", i, err)
	}
	cc := newSpliceTally(t, "binary.certificates")
	defer cc.done()
	for i, x := range v.Certificates {
		cc.vector()
		cert, err := ParseCertificate(x.JSON)
		if !cc.check(err == nil, "certificate %d: parse: %v", i, err) {
			continue
		}
		enc, err := EncodeCertificate(cert)
		cc.check(err == nil && Hex(enc) == x.Hex, "certificate %d: encoding %.60s want %.60s (%v)", i, Hex(enc), x.Hex, err)
		back, err := DecodeCertificate(mustHex(t, x.Hex))
		cc.check(err == nil && jsonEqual(toJSON(t, back), x.JSON), "certificate %d: decodes to the JSON form: %v", i, err)
		if err == nil {
			_, err = VerifyCertificate(back)
			cc.check(err == nil, "certificate %d: the decoded certificate verifies: %v", i, err)
		}
		any, err := DecodeBinary(mustHex(t, x.Hex))
		_, isCert := any.(*Certificate)
		cc.check(err == nil && isCert, "certificate %d: DecodeBinary gives a certificate: %v", i, err)
	}
	cr := newSpliceTally(t, "binary.reject")
	defer cr.done()
	for _, x := range v.Reject {
		cr.vector()
		data := mustHex(t, x.Hex)
		_, err := DecodeBinary(data)
		cr.check(err != nil && errors.Is(err, ErrBinary), "%s must be refused (%v)", x.Name, err)
		if len(data) > 4 && data[4] == BinaryKindRange {
			_, err = DecodeProof(data)
		} else {
			_, err = DecodeCertificate(data)
		}
		cr.check(err != nil, "%s must be refused by the decoder of its kind", x.Name)
	}
}

// binary.compact and binary.compact_reject (SPEC 3.2, kind 0x03): every compact certificate decodes to
// exactly the accepted certificate of its name, which verifies with that certificate's walk, through
// DecodeBinary too, and has a plain form of the given size; every refused byte string is refused, at
// the reference's check (its error text).
func TestSpliceCompact(t *testing.T) {
	compact, reject := compactVectors(t)
	var acc struct {
		Accept []struct {
			Name        string
			Certificate json.RawMessage
			Walk        struct {
				Steps           uint64
				SymbolsCompared uint64 `json:"symbols_compared"`
			}
		}
	}
	spliceVec(t, "certificates", &acc)
	byName := map[string]int{}
	for i, x := range acc.Accept {
		byName[x.Name] = i
	}

	cc := newSpliceTally(t, "binary.compact")
	defer cc.done()
	for _, x := range compact {
		cc.vector()
		data := mustHex(t, x.Hex)
		cc.check(len(data) == x.Bytes && len(data) > 4 && data[4] == BinaryKindSpliceCompact,
			"%s: %d bytes of kind 0x03 (the vector says %d bytes)", x.Name, len(data), x.Bytes)
		i, found := byName[x.Name]
		if !cc.check(found, "%s: no accepted certificate of that name", x.Name) {
			continue
		}
		want := acc.Accept[i]
		cert, err := DecodeCertificateCompact(data)
		if !cc.check(err == nil, "%s: decoding: %v", x.Name, err) {
			continue
		}
		cc.check(jsonEqual(toJSON(t, cert), want.Certificate), "%s: decodes to exactly the accepted certificate of that name", x.Name)
		s, err := VerifyCertificate(cert)
		cc.check(err == nil && s.Steps == want.Walk.Steps && s.SymbolsCompared == want.Walk.SymbolsCompared,
			"%s: the decoded certificate verifies, with the walk of the accepted one: %v", x.Name, err)
		obj, err := DecodeBinary(data)
		bc, isCert := obj.(*Certificate)
		cc.check(err == nil && isCert && jsonEqual(toJSON(t, bc), want.Certificate), "%s: DecodeBinary gives the same certificate: %v", x.Name, err)
		plain, err := EncodeCertificate(cert)
		cc.check(err == nil && len(plain) == x.PlainBytes, "%s: the plain form (kind 0x02) has %d bytes, the vector says %d (%v)",
			x.Name, len(plain), x.PlainBytes, err)
		_, err1 := DecodeCertificate(data)
		_, err2 := DecodeCertificateCompact(plain)
		cc.check(err1 != nil && err2 != nil, "%s: the decoder of each kind refuses the other kind", x.Name)
	}

	cr := newSpliceTally(t, "binary.compact_reject")
	defer cr.done()
	for _, x := range reject {
		cr.vector()
		data := mustHex(t, x.Hex)
		_, err := DecodeBinary(data)
		if cr.check(err != nil && errors.Is(err, ErrBinary), "%s must be refused (%v)", x.Name, err) {
			cr.check(strings.Contains(err.Error(), x.Error), "%s: refused (%v) at another check than the reference (%s)", x.Name, err, x.Error)
		}
		_, err = DecodeCertificateCompact(data)
		cr.check(err != nil, "%s must be refused by DecodeCertificateCompact", x.Name)
	}
	// control: the compact certificates the cases were edited from decode
	for _, x := range compact {
		if x.Name == "three_edits" || x.Name == "long_literal" {
			_, err := DecodeCertificateCompact(mustHex(t, x.Hex))
			cr.check(err == nil, "control: %s, which cases were edited from, decodes: %v", x.Name, err)
		}
	}
}

// maps (SPEC §9.1, coordinate map): the segments of six accepted certificates, intervals of their
// inputs lifted strictly and loosely, and the origin of output intervals.
func TestSpliceMaps(t *testing.T) {
	var v []struct {
		Certificate string
		Segments    json.RawMessage
		Lift        []struct {
			Input         int
			Intervals     []Interval
			Strict, Loose json.RawMessage
		}
		Origin struct {
			Intervals []Interval
			Parts     json.RawMessage
		}
	}
	spliceVec(t, "maps", &v)
	if len(v) == 0 {
		t.Fatal("maps: no vectors")
	}
	acc := spliceAccepted(t)
	c := newSpliceTally(t, "maps")
	defer c.done()
	for _, x := range v {
		c.vector()
		raw, ok := acc[x.Certificate]
		if !c.check(ok, "map of %s: no such accepted certificate", x.Certificate) {
			continue
		}
		_, segs, err := CoordinateMap(mustCert(t, raw))
		if !c.check(err == nil, "%s: coordinate map: %v", x.Certificate, err) {
			continue
		}
		c.check(jsonEqual(toJSON(t, segs), x.Segments), "%s: segments %s want %s", x.Certificate, toJSON(t, segs), x.Segments)
		for _, l := range x.Lift {
			for _, m := range []struct {
				strict bool
				want   json.RawMessage
			}{{true, l.Strict}, {false, l.Loose}} {
				got, err := Lift(segs, l.Intervals, l.Input, m.strict)
				c.check(err == nil && jsonEqual(toJSON(t, got), m.want), "%s: lift of input %d (strict %v): %s want %s (%v)",
					x.Certificate, l.Input, m.strict, toJSON(t, got), m.want, err)
			}
		}
		got, err := Origin(segs, x.Origin.Intervals)
		c.check(err == nil && jsonEqual(toJSON(t, got), x.Origin.Parts), "%s: origin %s want %s (%v)",
			x.Certificate, toJSON(t, got), x.Origin.Parts, err)
	}
}

// histories (SPEC §10.4): a curated branch (an edit, an insertion by reference, a merge) whose
// summary and lifted intervals must be reproduced, and seven tampered bundles to refuse.
func TestSpliceHistories(t *testing.T) {
	var v struct {
		Accept []struct {
			Name        string
			TrustedRoot string `json:"trusted_root"`
			Bundle      json.RawMessage
			Summary     json.RawMessage
			Lift        struct {
				Intervals     []Interval
				Strict, Loose json.RawMessage
			}
		}
		Reject []struct {
			Name, Why, Error string
			TrustedRoot      string `json:"trusted_root"`
			Bundle           json.RawMessage
		}
	}
	spliceVec(t, "histories", &v)
	if len(v.Accept) == 0 || len(v.Reject) == 0 {
		t.Fatal("histories: a group is missing")
	}
	ca := newSpliceTally(t, "histories.accept")
	defer ca.done()
	for _, x := range v.Accept {
		ca.vector()
		b, err := ParseHistoryBundle(x.Bundle)
		if !ca.check(err == nil, "%s: parse: %v", x.Name, err) {
			continue
		}
		root := mustHash(t, x.TrustedRoot)
		s, err := VerifyHistory(b, &root)
		ca.check(err == nil && jsonEqual(toJSON(t, s), x.Summary), "%s: summary %s want %s (%v)", x.Name, toJSON(t, s), x.Summary, err)
		s, err = VerifyHistory(b, nil)
		ca.check(err == nil && jsonEqual(toJSON(t, s), x.Summary), "%s: summary without a trusted root (%v)", x.Name, err)
		for _, m := range []struct {
			strict bool
			want   json.RawMessage
		}{{true, x.Lift.Strict}, {false, x.Lift.Loose}} {
			_, got, err := LiftHistory(b, x.Lift.Intervals, m.strict, nil)
			ca.check(err == nil && jsonEqual(toJSON(t, got), m.want), "%s: lifted (strict %v) %s want %s (%v)",
				x.Name, m.strict, toJSON(t, got), m.want, err)
		}
		other := root
		other[31] ^= 1
		_, err = VerifyHistory(b, &other)
		ca.check(err != nil, "%s: another trusted root is refused", x.Name)
	}
	cr := newSpliceTally(t, "histories.reject")
	defer cr.done()
	for _, x := range v.Reject {
		cr.vector()
		b, err := ParseHistoryBundle(x.Bundle)
		if err == nil {
			root := mustHash(t, x.TrustedRoot)
			_, err = VerifyHistory(b, &root)
		}
		if cr.check(err != nil, "%s (%s) must be refused", x.Name, x.Why) {
			cr.check(errors.Is(err, ErrHistory) && strings.Contains(err.Error(), x.Error),
				"%s: refused (%v) at another check than the reference (%s)", x.Name, err, x.Error)
		}
	}
}

// ============================================================================ port-local tests

func spliceAccepted(t *testing.T) map[string]json.RawMessage {
	var v struct {
		Accept []struct {
			Name        string
			Certificate json.RawMessage
		}
	}
	spliceVec(t, "certificates", &v)
	out := map[string]json.RawMessage{}
	for _, x := range v.Accept {
		out[x.Name] = x.Certificate
	}
	return out
}

func mustCert(t *testing.T, raw json.RawMessage) *Certificate {
	t.Helper()
	c, err := ParseCertificate(raw)
	if err != nil {
		t.Fatal(err)
	}
	return c
}

func cloneCert(c *Certificate) *Certificate {
	d := *c
	d.Inputs = append([]SeqHeader(nil), c.Inputs...)
	d.Pieces = append([]CertPiece(nil), c.Pieces...)
	d.Nodes = append([]HexBytes(nil), c.Nodes...)
	d.Leaves = append([]HexBytes(nil), c.Leaves...)
	return &d
}

func sortedKeys[V any](m map[string]V) []string {
	out := make([]string, 0, len(m))
	for k := range m {
		out = append(out, k)
	}
	sort.Strings(out)
	return out
}

// Every object of every accepted certificate is needed (the reference's certificates carry
// exactly the objects the procedure opens), a duplicated object is harmless, and changing any
// piece bound, the output length or one byte of any object is refused.
func TestPropCertificateMutations(t *testing.T) {
	c := newPropTally(t, "p:certificates")
	defer c.done()
	acc := spliceAccepted(t)
	for _, name := range sortedKeys(acc) {
		c.vector()
		cert := mustCert(t, acc[name])
		allNeeded, flipsRefused := true, true
		for _, kind := range []string{"nodes", "leaves"} {
			list := &cert.Nodes
			if kind == "leaves" {
				list = &cert.Leaves
			}
			for i := range *list {
				d := cloneCert(cert)
				dl := &d.Nodes
				if kind == "leaves" {
					dl = &d.Leaves
				}
				*dl = append(append([]HexBytes(nil), (*dl)[:i]...), (*dl)[i+1:]...)
				if _, err := VerifyCertificate(d); err == nil {
					allNeeded = false
					t.Errorf("%s: the certificate verifies without %s[%d]", name, kind, i)
				}
				d = cloneCert(cert)
				dl = &d.Nodes
				if kind == "leaves" {
					dl = &d.Leaves
				}
				obj := append(HexBytes(nil), (*dl)[i]...)
				obj[len(obj)/2] ^= 0x10
				(*dl)[i] = obj
				if _, err := VerifyCertificate(d); err == nil {
					flipsRefused = false
					t.Errorf("%s: the certificate verifies with a byte of %s[%d] flipped", name, kind, i)
				}
			}
		}
		c.check(allNeeded, "%s: every object is needed", name)
		c.check(flipsRefused, "%s: a flipped byte in any object is refused", name)
		d := cloneCert(cert)
		d.Nodes = append(d.Nodes, d.Nodes...)
		d.Leaves = append(d.Leaves, d.Leaves...)
		_, err := VerifyCertificate(d)
		c.check(err == nil, "%s: duplicated objects are harmless: %v", name, err)
		d = cloneCert(cert)
		lo, _ := d.Profile.Family().codeRange()
		d.Pieces = append(d.Pieces, CertPiece{Literal: true, Letters: Render([]byte{lo}, d.Profile)})
		_, err = VerifyCertificate(d)
		c.check(err != nil && strings.Contains(err.Error(), "shorter than the pieces"),
			"%s: a literal appended after the last piece is refused: %v", name, err)
		boundsRefused := true
		for i, p := range cert.Pieces {
			if p.Literal {
				continue
			}
			for _, delta := range []struct{ ds, de int64 }{{1, 0}, {0, -1}, {0, 1}, {-1, 0}} {
				d := cloneCert(cert)
				q := &d.Pieces[i]
				if (delta.ds < 0 && q.Start == 0) || (delta.de < 0 && q.End == 0) {
					continue
				}
				q.Start, q.End = uint64(int64(q.Start)+delta.ds), uint64(int64(q.End)+delta.de)
				if _, err := VerifyCertificate(d); err == nil {
					boundsRefused = false
					t.Errorf("%s: piece %d moved by %v still verifies", name, i, delta)
				}
			}
		}
		c.check(boundsRefused, "%s: a piece bound moved by one is refused", name)
		lengthRefused := true
		for _, dn := range []int64{1, -1} {
			if cert.Output.N == 0 && dn < 0 {
				continue
			}
			d := cloneCert(cert)
			d.Output.ID, d.Output.N = nil, uint64(int64(d.Output.N)+dn)
			if _, err := VerifyCertificate(d); err == nil {
				lengthRefused = false
			}
		}
		c.check(lengthRefused, "%s: an output length off by one is refused", name)
	}
}

// Outputs with the right content that are not canonical, beyond the vectors' three: a grouping
// that ignores the flags, and empty outputs.
func TestPropCertificateForged(t *testing.T) {
	c := newPropTally(t, "p:certificate_forged")
	defer c.done()
	c.vector()
	tr := spliceInputs(t)["dna_small"].tree
	objects := map[Hash][]byte{}
	var lvl1 []Item
	invalid := false
	leaves := tr.Leaves()
	for s := 0; s < len(leaves); s += 4 { // groups of four leaves, whatever their flags
		e := min(s+4, len(leaves))
		node, err := EncodeNode(1, leaves[s:e])
		if err != nil {
			t.Fatal(err)
		}
		objects[K(node)] = node
		var span uint64
		hs := make([]Hash, 0, 4)
		for _, it := range leaves[s:e] {
			span += it.Len
			hs = append(hs, it.Hash)
		}
		invalid = invalid || !NodeIsValid(hs, e == len(leaves))
		lvl1 = append(lvl1, Item{K(node), span})
	}
	levels, err := BuildLevels(lvl1, objects, 1)
	if err != nil || !invalid {
		t.Fatalf("forging the grouping failed (%v, %v)", err, invalid)
	}
	cert := &Certificate{Gsq: 3, Kind: "splice", Profile: DNA, Inputs: []SeqHeader{{N: tr.N, Top: tr.Top()}},
		Pieces: []CertPiece{{Input: 0, Start: 0, End: tr.N}},
		Output: SeqHeader{N: tr.N, Top: levels[len(levels)-1][0].Hash}}
	for _, x := range tr.Nodes() { // by position: an N2R leaf also starts with 0x01
		objects[K(x)] = x
	}
	for _, it := range tr.Leaves() {
		cert.Leaves = append(cert.Leaves, tr.Objects[it.Hash])
	}
	for _, h := range sortedHashes(objects) {
		cert.Nodes = append(cert.Nodes, objects[h])
	}
	_, err = VerifyCertificate(cert)
	c.check(err != nil && strings.Contains(err.Error(), "grouping rule"),
		"the same leaves grouped by fours, ignoring the flags, are refused: %v", err)
	cert.Output.Top = tr.Top()
	_, err = VerifyCertificate(cert)
	c.check(err == nil, "control: with the canonical top it verifies (extra objects are harmless): %v", err)
	// empty outputs: the top must be the empty leaf, and the pieces must contribute nothing
	c.vector()
	emptyLeaf, _ := EncodeLeaf(Nuc, nil)
	empty := &Certificate{Gsq: 3, Kind: "splice", Profile: DNA, Output: SeqHeader{N: 0, Top: LeafHash(emptyLeaf)}}
	_, err = VerifyCertificate(empty)
	c.check(err == nil, "an empty output with the empty leaf as top verifies: %v", err)
	empty.Output.Top = K([]byte("not a tree"))
	_, err = VerifyCertificate(empty)
	c.check(err != nil, "an empty output with another top is refused")
	empty.Output.Top = LeafHash(emptyLeaf)
	empty.Pieces = []CertPiece{{Literal: true, Letters: ""}, {Literal: true, Letters: "A"}}
	_, err = VerifyCertificate(empty)
	c.check(err != nil, "an empty output of a non-empty piece is refused")
	empty.Pieces = empty.Pieces[:1]
	_, err = VerifyCertificate(empty)
	c.check(err == nil, "an empty output of an empty literal verifies (pieces that contribute nothing): %v", err)
}

// The binary decoders, beyond the vectors: truncations, trailing bytes, the envelope, varints,
// counts, object sizes, piece tags and literal codes.
func TestPropBinaryStrict(t *testing.T) {
	c := newPropTally(t, "p:binary")
	defer c.done()
	var v struct {
		Proofs       []struct{ Hex string }
		Certificates []struct{ Hex string }
	}
	spliceVec(t, "binary", &v)
	refused := func(b []byte) bool {
		_, err := DecodeBinary(b)
		return err != nil
	}
	for i, x := range append(v.Proofs, v.Certificates...) {
		c.vector()
		good := mustHex(t, x.Hex)
		c.check(!refused(good), "blob %d decodes", i)
		ok := true
		for k := 0; k < len(good); k++ {
			if k < 300 || k > len(good)-300 || k%41 == 0 {
				ok = ok && refused(good[:k])
			}
		}
		c.check(ok, "blob %d: every truncation is refused", i)
		ok = true
		for _, b := range []byte{0x00, 0x01, 0x80, 0xFF} {
			ok = ok && refused(append(append([]byte(nil), good...), b))
		}
		c.check(ok, "blob %d: a trailing byte is refused", i)
		ok = true
		for b := 0; b < 256; b++ {
			for _, at := range []int{0, 1, 2, 3, 4} {
				mod := append([]byte(nil), good...)
				if mod[at] == byte(b) || (at == 4 && (b == BinaryKindRange || b == BinaryKindSplice)) {
					continue
				}
				mod[at] = byte(b)
				ok = ok && refused(mod)
			}
		}
		c.check(ok, "blob %d: any other magic, version or kind is refused", i)
		ok = true
		for p := 0; p < 256; p++ {
			if Profile(p).Valid() {
				continue
			}
			mod := append([]byte(nil), good...)
			mod[5] = byte(p)
			ok = ok && refused(mod)
		}
		c.check(ok, "blob %d: an unknown profile is refused", i)
	}
	// a proof built by hand: objects of exactly the largest size decode, one byte more does not
	c.vector()
	head := append([]byte(BinaryMagic), BinaryKindRange, byte(DNA))
	head = append(head, make([]byte, 8+32+16)...)
	obj := func(nodes, leaves []int) []byte {
		b := append([]byte(nil), head...)
		for _, part := range [][]int{nodes, leaves} {
			b = append(b, Uvarint(uint64(len(part)))...)
			for _, n := range part {
				b = append(b, Uvarint(uint64(n))...)
				b = append(b, bytes.Repeat([]byte{0x01}, n)...)
			}
		}
		return b
	}
	c.check(!refused(obj([]int{MaxNodeBytes}, []int{MaxLeafBytes})), "objects of 2,563 and 16,389 bytes decode")
	c.check(refused(obj([]int{MaxNodeBytes + 1}, nil)), "a node of 2,564 bytes is refused")
	c.check(refused(obj(nil, []int{MaxLeafBytes + 1})), "a leaf of 16,390 bytes is refused")
	empty := obj(nil, nil)
	c.check(!refused(empty), "a proof with no objects decodes")
	c.check(refused(append(append([]byte(nil), head...), 0x80, 0x00, 0x00)), "a non-minimal count is refused")
	c.check(refused(append(append([]byte(nil), head...), 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x7F, 0x00)),
		"a varint of 2^70 is refused")
	c.check(refused(append(append([]byte(nil), head...), bytes.Repeat([]byte{0x80}, 10)...)), "an 11-byte varint is refused")
	c.check(refused(append(append([]byte(nil), head...), 0xE8, 0x07, 0x00)), "a count of 1,000 objects in 1 byte is refused")
	// the reference's rule: a count of k objects needs 2k bytes left, even for empty objects
	c.check(refused(append(append([]byte(nil), head...), 0x02, 0x00, 0x00, 0x00)), "two empty nodes are refused (as gl1seq.binary)")
	// certificates: piece tags and literal codes of each family
	c.vector()
	certHead := func(p Profile) []byte {
		return append([]byte(BinaryMagic), BinaryKindSplice, byte(p), 0x00) // no inputs
	}
	certWith := func(p Profile, piece []byte) []byte {
		b := append(certHead(p), 0x01)
		b = append(b, piece...)
		b = append(b, make([]byte, 40)...) // output header
		return append(b, 0x00, 0x00)
	}
	for _, x := range []struct {
		p      Profile
		lo, hi byte
	}{{DNA, 0, 15}, {RNA, 0, 15}, {PROTEIN, 0, 27}, {TEXT, 0x21, 0x7E}} {
		ok := true
		for code := 0; code < 256; code++ {
			bad := refused(certWith(x.p, []byte{0x01, 0x01, byte(code)}))
			ok = ok && bad == (byte(code) < x.lo || byte(code) > x.hi)
		}
		c.check(ok, "%s: exactly the literal codes outside the family are refused", x.p)
	}
	ok := true
	for tag := 2; tag < 256; tag++ {
		ok = ok && refused(certWith(DNA, []byte{byte(tag), 0x00, 0x00, 0x00}))
	}
	c.check(ok, "piece tags other than 0 and 1 are refused")
	c.check(!refused(certWith(DNA, []byte{0x00, 0x05, 0x00, 0x00})), "a range piece naming a missing input decodes (the verifier refuses it)")
	c.check(refused(certWith(DNA, []byte{0x00, 0x05, 0x00})), "a truncated range piece is refused")
	maxStart := append([]byte{0x00, 0x00}, bytes.Repeat([]byte{0xFF}, 9)...) // start = 2^64 - 1 in ten bytes
	c.check(!refused(certWith(DNA, append(append([]byte(nil), maxStart...), 0x01, 0x00))), "a piece start of 2^64 - 1 decodes")
	c.check(refused(certWith(DNA, append(append([]byte(nil), maxStart...), 0x02, 0x00))), "a piece start of 2^64 or more is refused")
	// the encoders refuse what the binary form cannot carry (the reference's write it: lowercase
	// letters become uppercase codes, a wrong id is dropped, and the result verifies)
	c.vector()
	var rej struct {
		Reject []struct {
			Name        string
			Certificate json.RawMessage
		}
	}
	spliceVec(t, "certificates", &rej)
	for _, x := range rej.Reject {
		if x.Name == "lowercase_letters" || x.Name == "output_id_mismatch" {
			_, err := EncodeCertificate(mustCert(t, x.Certificate))
			c.check(err != nil, "the certificate %s has no binary form: %v", x.Name, err)
		}
	}
	var bp struct {
		Proofs []struct{ JSON json.RawMessage }
	}
	spliceVec(t, "binary", &bp)
	pr, err := ParseRangeProof(bp.Proofs[0].JSON)
	if err != nil {
		t.Fatal(err)
	}
	pr.ID[0] ^= 1
	_, err = EncodeProof(pr)
	c.check(err != nil, "a range proof whose id does not hash from its header has no binary form: %v", err)
	// ...nor anything else the verifier's reading refuses (SPEC §6.1): gsq other than 3, a piece
	// naming a missing input
	pr, _ = ParseRangeProof(bp.Proofs[0].JSON)
	pr.Gsq = 2
	_, err = EncodeProof(pr)
	c.check(err != nil && strings.Contains(err.Error(), "not a gl1-seq range proof"), "a range proof of gsq 2 has no binary form: %v", err)
	cert := mustCert(t, spliceAccepted(t)["snv"])
	cert.Gsq = 2
	_, err = EncodeCertificate(cert)
	c.check(err != nil && strings.Contains(err.Error(), "not a gl1-seq splice certificate"), "a certificate of gsq 2 has no binary form: %v", err)
	cert = mustCert(t, spliceAccepted(t)["snv"])
	for i := range cert.Pieces {
		if !cert.Pieces[i].Literal {
			cert.Pieces[i].Input = uint64(len(cert.Inputs))
			break
		}
	}
	_, err = EncodeCertificate(cert)
	c.check(err != nil && strings.Contains(err.Error(), "piece names a missing input"), "a piece naming a missing input has no binary form: %v", err)
	// no object is empty (SPEC §6.1, §9.1): the verifiers and the encoders refuse one
	cert = mustCert(t, spliceAccepted(t)["snv"])
	cert.Nodes = append(cert.Nodes, HexBytes{})
	_, err = EncodeCertificate(cert)
	_, errv := VerifyCertificate(cert)
	c.check(err != nil && errv != nil && strings.Contains(err.Error(), "objects are never empty") &&
		strings.Contains(errv.Error(), "objects are never empty"), "a certificate with an empty node is refused: %v; %v", err, errv)
	pr, _ = ParseRangeProof(bp.Proofs[0].JSON)
	pr.Leaves = append(pr.Leaves, HexBytes{})
	_, err = EncodeProof(pr)
	_, errv = VerifyRange(pr)
	c.check(err != nil && errv != nil && strings.Contains(err.Error(), "objects are never empty") &&
		strings.Contains(errv.Error(), "objects are never empty"), "a range proof with an empty leaf is refused: %v; %v", err, errv)
	pr, _ = ParseRangeProof(bp.Proofs[0].JSON)
	pr.Nodes = append([]HexBytes{{}}, pr.Nodes...)
	_, err = EncodeProof(pr)
	_, errv = VerifyRange(pr)
	c.check(err != nil && errv != nil && strings.Contains(err.Error(), "objects are never empty") &&
		strings.Contains(errv.Error(), "objects are never empty"), "a range proof with an empty node is refused: %v; %v", err, errv)
	// ...nor longer than the largest valid node or leaf, as the decoder refuses (SPEC §6, §6.1, §9.1)
	const tooLarge = "object larger than any valid object"
	pr, _ = ParseRangeProof(bp.Proofs[0].JSON)
	pr.Leaves = append(pr.Leaves, make(HexBytes, MaxLeafBytes+1))
	_, err = EncodeProof(pr)
	_, errv = VerifyRange(pr)
	c.check(err != nil && errv != nil && strings.Contains(err.Error(), tooLarge) && strings.Contains(errv.Error(), tooLarge),
		"a range proof with a leaf of %d bytes is refused: %v; %v", MaxLeafBytes+1, err, errv)
	pr, _ = ParseRangeProof(bp.Proofs[0].JSON)
	pr.Nodes = append(pr.Nodes, append(HexBytes{DNode}, make(HexBytes, MaxNodeBytes)...))
	_, errv = VerifyRange(pr)
	c.check(errv != nil && strings.Contains(errv.Error(), tooLarge), "a range proof with a node of %d bytes is refused: %v", MaxNodeBytes+1, errv)
	cert = mustCert(t, spliceAccepted(t)["snv"])
	cert.Leaves = append(cert.Leaves, make(HexBytes, MaxLeafBytes+1))
	_, err = EncodeCertificate(cert)
	_, errv = VerifyCertificate(cert)
	c.check(err != nil && errv != nil && strings.Contains(err.Error(), tooLarge) && strings.Contains(errv.Error(), tooLarge),
		"a certificate with a leaf of %d bytes is refused: %v; %v", MaxLeafBytes+1, err, errv)
	cert = mustCert(t, spliceAccepted(t)["snv"])
	cert.Nodes = append(cert.Nodes, make(HexBytes, MaxNodeBytes))
	_, errv = VerifyCertificate(cert)
	c.check(errv == nil, "a certificate with an extra node of exactly %d bytes verifies: %v", MaxNodeBytes, errv)
	// a certificate without a "pieces" field (no pieces, an empty output) encodes and decodes
	var m map[string]any
	if err := json.Unmarshal(spliceAccepted(t)["empty"], &m); err != nil {
		t.Fatal(err)
	}
	delete(m, "pieces")
	raw, _ := json.Marshal(m)
	cert, err = ParseCertificate(raw)
	var enc []byte
	if err == nil {
		enc, err = EncodeCertificate(cert)
	}
	if err == nil {
		cert, err = DecodeCertificate(enc)
	}
	if err == nil {
		_, err = VerifyCertificate(cert)
	}
	c.check(err == nil && len(cert.Pieces) == 0, "a certificate without pieces goes through the binary form and verifies: %v", err)
}

// The JSON readers: nulls and wrongly typed fields are refused, absent optional fields are not.
func TestPropCertificateJSON(t *testing.T) {
	c := newPropTally(t, "p:certificate_json")
	defer c.done()
	acc := spliceAccepted(t)
	raw := acc["insert_at_start"]
	edit := func(f func(m map[string]any)) []byte {
		var m map[string]any
		d := json.NewDecoder(bytes.NewReader(raw))
		d.UseNumber()
		if err := d.Decode(&m); err != nil {
			t.Fatal(err)
		}
		f(m)
		b, _ := json.Marshal(m)
		return b
	}
	verdict := func(b []byte) error {
		cert, err := ParseCertificate(b)
		if err == nil {
			_, err = VerifyCertificate(cert)
		}
		return err
	}
	for _, x := range []struct {
		what   string
		accept bool
		f      func(m map[string]any)
	}{
		{"unchanged", true, func(m map[string]any) {}},
		{"gsq written 3.0", false, func(m map[string]any) { m["gsq"] = json.Number("3.0") }},
		{"a fraction in a field no one reads", false, func(m map[string]any) { m["comment"] = json.Number("1.5") }},
		{"an exponent in a field no one reads", false, func(m map[string]any) { m["comment"] = json.Number("1e2") }},
		{"-0 in a field no one reads", true, func(m map[string]any) { m["comment"] = json.Number("-0") }},
		{"a length as 20 digits", true, func(m map[string]any) {
			m["output"].(map[string]any)["n"] = fmt.Sprintf("%020d", 2287104)
		}},
		{"a length as 21 digits", false, func(m map[string]any) {
			m["output"].(map[string]any)["n"] = fmt.Sprintf("%021d", 2287104)
		}},
		{"no input ids", true, func(m map[string]any) {
			for _, in := range m["inputs"].([]any) {
				delete(in.(map[string]any), "id")
			}
		}},
		{"no output id", true, func(m map[string]any) { delete(m["output"].(map[string]any), "id") }},
		{"an unknown field", true, func(m map[string]any) { m["comment"] = "kept out of the statement" }},
		{"an input id of another sequence", false, func(m map[string]any) {
			in := m["inputs"].([]any)[0].(map[string]any)
			in["id"] = "0x" + strings.Repeat("ab", 32)
		}},
		{"gsq 2", false, func(m map[string]any) { m["gsq"] = 2 }},
		{"gsq missing", false, func(m map[string]any) { delete(m, "gsq") }},
		{"kind range", false, func(m map[string]any) { m["kind"] = "range" }},
		{"profile 5", false, func(m map[string]any) { m["profile"] = 5 }},
		{"profile null", false, func(m map[string]any) { m["profile"] = nil }},
		{"profile as a string of digits (SPEC §9.1)", true, func(m map[string]any) { m["profile"] = "1" }},
		{"lengths and bounds as strings of digits", true, func(m map[string]any) {
			m["output"].(map[string]any)["n"] = "02287104"
			m["pieces"].([]any)[1].(map[string]any)["end"] = "2287100"
		}},
		{"profile as a signed string", false, func(m map[string]any) { m["profile"] = "+1" }},
		{"profile as an empty string", false, func(m map[string]any) { m["profile"] = "" }},
		{"profile true", false, func(m map[string]any) { m["profile"] = true }},
		{"a hex string of odd length", false, func(m map[string]any) {
			m["nodes"] = append(m["nodes"].([]any), "0x012")
		}},
		{"a hex string with a space", false, func(m map[string]any) {
			m["nodes"] = append(m["nodes"].([]any), "0x01 02")
		}},
		{"hex digits in upper case", true, func(m map[string]any) {
			o := m["output"].(map[string]any)
			o["top"] = strings.ToUpper(o["top"].(string)[2:])
		}},
		{"inputs null", false, func(m map[string]any) { m["inputs"] = nil }},
		{"pieces null", false, func(m map[string]any) { m["pieces"] = nil }},
		{"nodes null", false, func(m map[string]any) { m["nodes"] = nil }},
		{"a null node", false, func(m map[string]any) { m["nodes"] = append(m["nodes"].([]any), nil) }},
		{"output null", false, func(m map[string]any) { m["output"] = nil }},
		{"output missing", false, func(m map[string]any) { delete(m, "output") }},
		{"output n null", false, func(m map[string]any) { m["output"].(map[string]any)["n"] = nil }},
		{"output n 1.0e6", false, func(m map[string]any) { m["output"].(map[string]any)["n"] = json.Number("1.0e6") }},
		{"output id null", false, func(m map[string]any) { m["output"].(map[string]any)["id"] = nil }},
		{"an input n negative", false, func(m map[string]any) { m["inputs"].([]any)[0].(map[string]any)["n"] = -1 }},
		{"a piece start null", false, func(m map[string]any) { m["pieces"].([]any)[1].(map[string]any)["start"] = nil }},
		{"letters null", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": nil} }},
		{"letters with a space", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": "CC CC"} }},
		{"letters with a newline", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": "CC\nCC"} }},
		{"letters lowercase", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": "cccc"} }},
		{"letters not ASCII", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": "CCÇC"} }},
		{"letters as codes", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": []int{2, 2, 2, 2}} }},
		{"other letters", false, func(m map[string]any) { m["pieces"].([]any)[0] = map[string]any{"letters": "CCCA"} }},
		{"a range piece without end", false, func(m map[string]any) { delete(m["pieces"].([]any)[1].(map[string]any), "end") }},
		{"an empty literal and an empty range added", true, func(m map[string]any) {
			m["pieces"] = append(m["pieces"].([]any), map[string]any{"letters": ""},
				map[string]any{"input": 0, "start": 7, "end": 7})
		}},
	} {
		c.vector()
		err := verdict(edit(x.f))
		c.check((err == nil) == x.accept, "%s: accept %v, got %v", x.what, x.accept, err)
	}
	// JSON text (gl1seq.certify.loads, SPEC §10.1 rules): what a plain parser would resolve
	// silently is refused wherever it occurs
	c.vector()
	for _, x := range []struct {
		what, want string
		text       []byte
	}{
		{"a repeated key", "repeated key 'gsq'", bytes.Replace(raw, []byte(`"gsq"`), []byte(`"gsq": 3, "gsq"`), 1)},
		{"a repeated key in a piece", "repeated key 'letters'",
			bytes.Replace(raw, []byte(`"letters"`), []byte(`"letters": "C", "letters"`), 1)},
		{"a byte-order mark", "byte-order mark", append([]byte("\xef\xbb\xbf"), raw...)},
		{"invalid UTF-8 in a string", "UTF-8", bytes.Replace(raw, []byte(`"kind"`), []byte("\"c\": \"\xff\", \"kind\""), 1)},
		{"NaN", "not JSON", bytes.Replace(raw, []byte(`"gsq": 3`), []byte(`"gsq": NaN`), 1)},
		{"a second value after the object", "not JSON", append(append([]byte(nil), raw...), []byte(" {}")...)},
	} {
		err := verdict(x.text)
		c.check(err != nil && errors.Is(err, ErrJSON) && strings.Contains(err.Error(), x.want), "%s: refused (%v)", x.what, err)
	}
	// U and T are one code (SPEC §2), but letters are spelled as the profile renders them (§9.1):
	// U in DNA letters is refused, by the verifier and by the encoder
	c.vector()
	cert := mustCert(t, acc["literal_only"])
	cert.Pieces[0].Letters = strings.ReplaceAll(cert.Pieces[0].Letters, "T", "U")
	_, err := VerifyCertificate(cert)
	_, errb := EncodeCertificate(cert)
	const spelling = "letters must be the profile's spelling of their codes"
	c.check(strings.Contains(cert.Pieces[0].Letters, "U") && err != nil && strings.Contains(err.Error(), spelling) &&
		errb != nil && strings.Contains(errb.Error(), spelling), "U in a DNA certificate's letters is refused: %v; %v", err, errb)
	// ParseRangeProof refuses nulls as the reference does
	c.vector()
	var bp struct {
		Proofs []struct{ JSON json.RawMessage }
	}
	spliceVec(t, "binary", &bp)
	for _, key := range []string{"n", "top", "start", "nodes"} {
		var m map[string]any
		_ = json.Unmarshal(bp.Proofs[0].JSON, &m)
		m[key] = nil
		b, _ := json.Marshal(m)
		_, err := ParseRangeProof(b)
		c.check(err != nil, "a range proof with %q null is refused", key)
	}
}

// Certified receipts beyond the vectors.
func TestPropReceipts(t *testing.T) {
	c := newPropTally(t, "p:receipts")
	defer c.done()
	var v struct {
		Accept []struct {
			Name   string
			Bundle json.RawMessage
		}
	}
	spliceVec(t, "receipts", &v)
	bundles := map[string]json.RawMessage{}
	for _, x := range v.Accept {
		bundles[strings.SplitN(x.Name, "_", 2)[0]] = x.Bundle
	}
	parse := func(name string) *ReceiptBundle {
		b, err := ParseReceiptBundle(bundles[name])
		if err != nil {
			t.Fatal(err)
		}
		return b
	}
	verdict := func(b *ReceiptBundle) error {
		_, err := VerifyReceiptBundle(b)
		return err
	}
	// APPLY cannot be recomputed: the form carries no delta records (the reference fails with a
	// TypeError here)
	c.vector()
	b := parse("translate")
	b.Op, b.Params = "apply", parse("apply").Params
	err := verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "APPLY is certified by its piece table, not by recomputation"),
		"apply in the recompute form is refused (SPEC §9.1): %v", err)
	// the recompute form needs the proofs of the inputs in order, whole
	c.vector()
	b = parse("translate")
	b.Recompute.Output.ID[0] ^= 1
	c.check(verdict(b) != nil, "a recompute bundle whose output id differs is refused")
	b = parse("translate")
	b.Recompute.Proofs = nil
	c.check(verdict(b) != nil, "a recompute bundle without proofs is refused")
	// the certificate form: only SLICE, CONCAT and APPLY have piece tables
	c.vector()
	b = parse("slice")
	b.Op = "revcomp"
	c.check(verdict(b) != nil, "a certificate for revcomp is refused")
	// adjacent literals are joined and empty pieces dropped, adjacent ranges are not joined
	c.vector()
	b = parse("apply")
	var split []CertPiece
	for _, p := range b.Certificate.Pieces {
		if p.Literal && len(p.Letters) > 1 {
			split = append(split, CertPiece{Literal: true, Letters: p.Letters[:3]}, CertPiece{Literal: true, Letters: ""},
				CertPiece{Literal: true, Letters: p.Letters[3:]})
			continue
		}
		split = append(split, p)
	}
	b.Certificate.Pieces = append(split, CertPiece{Input: 0, Start: 5, End: 5})
	c.check(verdict(b) == nil, "apply: a literal split in two with empty pieces around it verifies: %v", verdict(b))
	b = parse("slice")
	p := b.Certificate.Pieces[0]
	mid := (p.Start + p.End) / 2
	b.Certificate.Pieces = []CertPiece{{Input: p.Input, Start: p.Start, End: mid}, {Input: p.Input, Start: mid, End: p.End}}
	err = verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "the certificate's pieces are not the op's"),
		"slice: the range split in two is not the op's piece table (adjacent ranges are not joined): %v", err)
	// a valid certificate of the same output, with the receipt id right, whose pieces are not the
	// op's (part of the slice given as letters): only the piece-table rule refuses it
	b = parse("slice")
	p = b.Certificate.Pieces[0]
	small := spliceInputs(t)["dna_small"]
	b.Certificate.Pieces = []CertPiece{{Literal: true, Letters: Render(small.codes[p.Start:p.Start+10], DNA)},
		{Input: p.Input, Start: p.Start + 10, End: p.End}}
	_, errc := VerifyCertificate(b.Certificate)
	err = verdict(b)
	c.check(errc == nil && err != nil && strings.Contains(err.Error(), "the certificate's pieces are not the op's"),
		"slice: ten symbols as letters make a valid certificate (%v) but not the op's piece table: %v", errc, err)
	// delta records that do not rebuild params, with the receipt id computed for those params:
	// only the rebuild rule refuses it
	b = parse("apply")
	b.Params = append(HexBytes(nil), b.Params...)
	b.Params[31] ^= 1
	out := SeqID(b.Certificate.Profile, b.Certificate.Output.N, b.Certificate.Output.Top)
	b.Receipt, _ = ReceiptID(OpApply, b.Inputs, b.Params, out)
	err = verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "do not hash to the delta id"),
		"apply: records that do not rebuild params are refused: %v", err)
	// delta records: present but empty, or out of order
	c.vector()
	b = parse("apply")
	b.DeltaRecords = []HexBytes{}
	c.check(verdict(b) != nil, "apply with an empty delta record list is refused")
	b = parse("apply")
	b.DeltaRecords[0], b.DeltaRecords[1] = b.DeltaRecords[1], b.DeltaRecords[0]
	c.check(verdict(b) != nil, "apply with delta records out of order is refused")
	b = parse("apply")
	b.DeltaRecords = nil
	c.check(verdict(b) != nil, "apply without delta records is refused")
	// the receipt's inputs must be the certificate's, by id
	c.vector()
	b = parse("concat")
	b.Inputs = b.Inputs[:1]
	c.check(verdict(b) != nil, "concat naming one of its two inputs is refused")
	b = parse("slice")
	b.Inputs[0][5] ^= 1
	c.check(verdict(b) != nil, "a receipt input the certificate does not have is refused")
	// the symbol bound covers the range proofs of the recompute form together (one budget)
	c.vector()
	symbols := func(n uint64) Limits { return Limits{n, Unbounded.MaxSteps} }
	b = parse("translate")
	_, err = VerifyReceiptBundleMax(b, symbols(3000))
	_, err2 := VerifyReceiptBundleMax(b, symbols(2999))
	c.check(err == nil && err2 != nil, "recompute: a bound of 3000 symbols suffices, 2999 does not (%v, %v)", err, err2)
	cds := spliceInputs(t)["cds"].tree
	whole, err := Prove(cds, 0, cds.N)
	if err != nil {
		t.Fatal(err)
	}
	both := append(append([]byte(nil), spliceInputs(t)["cds"].codes...), spliceInputs(t)["cds"].codes...)
	ot, _ := Build(both, DNA)
	rid, _ := ReceiptID(OpConcat, []Hash{cds.ID(), cds.ID()}, nil, ot.ID())
	cc := &ReceiptBundle{Gsq: 3, Kind: "certified_receipt", Op: "concat", Inputs: []Hash{cds.ID(), cds.ID()},
		Params: HexBytes{}, Receipt: rid, Recompute: &Recompute{Proofs: []*RangeProof{whole, whole},
			Output: RecomputeOutput{ID: ot.ID(), Profile: DNA, N: ot.N}}}
	s, err := VerifyReceiptBundleMax(cc, symbols(6000))
	_, err2 = VerifyReceiptBundleMax(cc, symbols(5999))
	c.check(err == nil && s.RecomputedSymbols == 6000 && err2 != nil && len(s.AssumesCanonical) == 1,
		"recompute: concat of a 3,000-symbol input with itself needs a bound of 6,000, the input assumed once (%v, %v)", err, err2)

	// input certificates (SPEC §9.1): keys are ids in any hex spelling, for by-reference
	// insertions only; each must verify and build its sequence from letters alone
	c.vector()
	var vb struct {
		Accept []struct {
			Name   string
			Bundle json.RawMessage
		}
	}
	spliceVec(t, "receipts", &vb)
	var withIC json.RawMessage
	for _, x := range vb.Accept {
		if x.Name == "apply_raw_inline_and_by_reference" {
			withIC = x.Bundle
		}
	}
	icBundle := func(edit func(ic map[string]any)) *ReceiptBundle {
		var m map[string]any
		if err := json.Unmarshal(withIC, &m); err != nil {
			t.Fatal(err)
		}
		edit(m["input_certificates"].(map[string]any))
		raw, _ := json.Marshal(m)
		b, err := ParseReceiptBundle(raw)
		if err != nil {
			t.Fatal(err)
		}
		return b
	}
	onlyKey := func(ic map[string]any) string {
		for k := range ic {
			return k
		}
		return ""
	}
	b = icBundle(func(ic map[string]any) {
		k := onlyKey(ic)
		ic[strings.ToUpper(k[2:])] = ic[k]
		delete(ic, k)
	})
	s, err = VerifyReceiptBundle(b)
	c.check(err == nil && len(s.CertifiedInputs) == 1 && len(s.AssumesCanonical) == 1,
		"an input certificate keyed by its id in uppercase without 0x counts (%v)", err)
	b = icBundle(func(ic map[string]any) { ic["0xzz"] = ic[onlyKey(ic)] })
	err = verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "malformed hex string"), "a key that is not hex is refused: %v", err)
	b = icBundle(func(ic map[string]any) {
		k := onlyKey(ic)
		cert := ic[k].(map[string]any)
		leaves := cert["leaves"].([]any)
		leaf := leaves[0].(string)
		last := leaf[len(leaf)-1]
		repl := byte('0')
		if last == '0' {
			repl = '1'
		}
		leaves[0] = leaf[:len(leaf)-1] + string(repl)
	})
	err = verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "missing output"), "an input certificate that does not verify is refused: %v", err)
	b = parse("apply")
	b.InputCertificates = json.RawMessage("null")
	err = verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "input_certificates must map sequence ids to certificates"),
		"input_certificates null is refused: %v", err)
	b = parse("apply")
	b.InputCertificates = json.RawMessage("{}")
	s, err = VerifyReceiptBundle(b)
	c.check(err == nil && len(s.CertifiedInputs) == 0 && len(s.AssumesCanonical) == 2,
		"no input certificates: the by-reference sequence is assumed canonical (%v)", err)
	// the only canonical id of length 0 has the empty leaf as its top: another top is refused, the
	// empty sequence itself is an input like any other (refused unused, accepted named)
	c.vector()
	emptyTop := emptyLeafHash(Nuc)
	for _, x := range []struct {
		what  string
		top   Hash
		named bool
		want  string
	}{
		{"an extra input of length 0 with another top", K([]byte("not a tree")), true, "an empty input's top must be the empty leaf"},
		{"the empty sequence as an unused input", emptyTop, false, "the certificate has inputs the derivation does not use"},
		{"the empty sequence as a named input", emptyTop, true, ""},
	} {
		b = parse("concat")
		b.Certificate.Inputs = append(b.Certificate.Inputs, SeqHeader{N: 0, Top: x.top})
		if x.named {
			b.Inputs = append(b.Inputs, SeqID(DNA, 0, x.top))
			b.Receipt, _ = ReceiptID(OpConcat, b.Inputs, nil, SeqID(DNA, b.Certificate.Output.N, b.Certificate.Output.Top))
		}
		s, err = VerifyReceiptBundle(b)
		if x.want == "" {
			c.check(err == nil && len(s.AssumesCanonical) == 3, "concat: %s is accepted and assumed canonical (%v)", x.what, err)
		} else {
			c.check(err != nil && strings.Contains(err.Error(), x.want), "concat: %s is refused: %v", x.what, err)
		}
	}
	// ...and a recompute bundle naming an id of length 0 with another top is refused
	b = parse("translate")
	fake := &RangeProof{Gsq: 3, Kind: "range", ID: SeqID(DNA, 0, K([]byte("not a tree"))), Profile: DNA, Top: K([]byte("not a tree"))}
	empty, _ := Build(nil, DNA)
	b.Op, b.Inputs, b.Params, b.Recompute.Proofs = "revcomp", []Hash{fake.ID}, HexBytes{}, []*RangeProof{fake}
	b.Recompute.Output = RecomputeOutput{ID: empty.ID(), Profile: DNA}
	b.Receipt, _ = ReceiptID(OpRevcomp, b.Inputs, nil, empty.ID())
	err = verdict(b)
	c.check(err != nil && strings.Contains(err.Error(), "an empty sequence's top must be the empty leaf"),
		"revcomp of an id of length 0 with another top is refused: %v", err)
}

// repeatedTree returns the top and depth of the canonical tree over m copies of one leaf item,
// built level by level as runs of equal items (equal items have equal flags, so groups inside a
// run repeat), storing every node in objects.
func repeatedTree(leaf Item, m uint64, objects map[Hash][]byte) (Hash, int) {
	type run struct {
		it    Item
		count uint64
	}
	push := func(out []run, it Item, k uint64) []run {
		if n := len(out); n > 0 && out[n-1].it == it {
			out[n-1].count += k
			return out
		}
		return append(out, run{it, k})
	}
	node := func(lvl int, kids []Item) Item {
		b, err := EncodeNode(lvl, kids)
		if err != nil {
			panic(err)
		}
		h := K(b)
		objects[h] = b
		var span uint64
		for _, k := range kids {
			span += k.Len
		}
		return Item{h, span}
	}
	level := []run{{leaf, m}}
	depth := 0
	for len(level) > 1 || level[0].count > 1 {
		depth++
		var next []run
		ri, off := 0, uint64(0)
		for ri < len(level) {
			r := level[ri]
			g := uint64(GMax)
			if GroupFlag(r.it.Hash) {
				g = GMin
			}
			if rem := r.count - off; rem >= g { // whole groups inside the run
				kids := make([]Item, g)
				for i := range kids {
					kids[i] = r.it
				}
				q := rem / g
				next = push(next, node(depth, kids), q)
				if off += q * g; off == r.count {
					ri, off = ri+1, 0
				}
				continue
			}
			var kids []Item // a group that reaches into the next run, or ends the level
			for len(kids) < GMax && ri < len(level) {
				it := level[ri].it
				kids = append(kids, it)
				if off++; off == level[ri].count {
					ri, off = ri+1, 0
				}
				if len(kids) >= GMin && GroupFlag(it.Hash) {
					break
				}
			}
			next = push(next, node(depth, kids), 1)
		}
		level = next
	}
	return level[0].it.Hash, depth
}

// forgedPairs is a valid certificate whose input groups the leaves of a homopolymer in pairs at
// every level (inputs are not checked for canonicality) and whose output is the canonical tree of
// the same 2^k leaves: the walk matches the leaves one by one and decodes no symbol.
func forgedPairs(t *testing.T, k int) *Certificate {
	t.Helper()
	codes := bytes.Repeat([]byte{1}, Seg(Nuc).LMax)
	if !LeafIsValid(codes, Nuc, false) {
		t.Skip("the poly-A leaf is not valid as non-last")
	}
	leaf, _ := EncodeLeaf(Nuc, codes)
	objects := map[Hash][]byte{}
	m := uint64(1) << k
	outTop, _ := repeatedTree(Item{LeafHash(leaf), uint64(len(codes))}, m, objects)
	it := Item{LeafHash(leaf), uint64(len(codes))}
	for lvl := 1; lvl <= k; lvl++ {
		b, _ := EncodeNode(lvl, []Item{it, it})
		objects[K(b)] = b
		it = Item{K(b), 2 * it.Len}
	}
	n := m * uint64(len(codes))
	c := &Certificate{Gsq: 3, Kind: "splice", Profile: DNA, Inputs: []SeqHeader{{N: n, Top: it.Hash}},
		Pieces: []CertPiece{{Input: 0, Start: 0, End: n}}, Output: SeqHeader{N: n, Top: outTop},
		Leaves: []HexBytes{leaf}}
	for _, h := range sortedHashes(objects) {
		c.Nodes = append(c.Nodes, objects[h])
	}
	return c
}

func sortedHashes(m map[Hash][]byte) []Hash {
	out := make([]Hash, 0, len(m))
	for h := range m {
		out = append(out, h)
	}
	sort.Slice(out, func(i, j int) bool { return bytes.Compare(out[i][:], out[j][:]) < 0 })
	return out
}

// treeCertificate is a certificate of out as the pieces over the inputs, carrying every node and
// leaf of the trees (more objects than the walk opens, which is harmless).
func treeCertificate(out *SeqTree, inputs []*SeqTree, pieces []CertPiece) *Certificate {
	c := &Certificate{Gsq: 3, Kind: "splice", Profile: out.Profile, Pieces: pieces, Output: SeqHeader{N: out.N, Top: out.Top()}}
	nodes, leaves := map[Hash][]byte{}, map[Hash][]byte{}
	for _, t := range append([]*SeqTree{out}, inputs...) {
		for _, x := range t.Nodes() {
			nodes[K(x)] = x
		}
		for _, it := range t.Leaves() {
			leaves[it.Hash] = t.Objects[it.Hash]
		}
	}
	for _, t := range inputs {
		c.Inputs = append(c.Inputs, SeqHeader{N: t.N, Top: t.Top()})
	}
	for _, h := range sortedHashes(nodes) {
		c.Nodes = append(c.Nodes, nodes[h])
	}
	for _, h := range sortedHashes(leaves) {
		c.Leaves = append(c.Leaves, leaves[h])
	}
	return c
}

// Work bounds (SPEC §9.1): in a run of identical items two segmentations that are out of step
// never meet again, so the walk matches the run item by item; neither the certificate's size nor
// the symbols it decodes bound its work, and the caller's step bound does.
func TestPropCertificateWork(t *testing.T) {
	c := newPropTally(t, "p:certificate_work")
	defer c.done()
	// the canonical tree of 512 identical leaves, sliced after its first leaf: a true statement
	// over canonical trees
	c.vector()
	lmax := Seg(Nuc).LMax
	codes := bytes.Repeat([]byte{1}, 512*lmax)
	in, err := Build(codes, DNA)
	if err != nil {
		t.Fatal(err)
	}
	out, _ := Build(codes[lmax:], DNA)
	if len(in.Leaves()) != 512 {
		t.Fatalf("the homopolymer has %d leaves", len(in.Leaves()))
	}
	slice := treeCertificate(out, []*SeqTree{in}, []CertPiece{{Input: 0, Start: uint64(lmax), End: in.N}})
	s, err := VerifyCertificate(slice)
	if err == nil {
		t.Logf("A^(512 x %d) sliced after its first leaf: %d steps, %d matched, %d symbols compared",
			lmax, s.Steps, s.MatchedSubtrees, s.SymbolsCompared)
	}
	// the reference's counts for this statement (gl1seq.certify.verify_certificate of the
	// certificate gl1seq.certify.certify makes): 528 steps, 511 matches, 9 + 9 nodes expanded
	c.check(err == nil && s.SymbolsCompared == 0 && s.Steps == 528 && s.MatchedSubtrees == 511 &&
		s.ExpandedOutput == 9 && s.ExpandedInput == 9,
		"A^(512 x %d) sliced after its first leaf: valid without decoding a symbol, in the reference's 528 steps (%+v, %v)", lmax, s, err)
	_, err = VerifyCertificateMax(slice, Limits{Unbounded.MaxSymbols, 256})
	c.check(err != nil && strings.Contains(err.Error(), "certificate needs more than 256 walk steps"),
		"... refused with a bound of 256 steps: %v", err)
	_, err = VerifyCertificateMax(slice, Limits{0, s.Steps})
	c.check(err == nil, "... accepted with no symbol and exactly its %d steps: %v", s.Steps, err)
	// an input that groups the leaves of a homopolymer in pairs (inputs need not be canonical)
	c.vector()
	small := forgedPairs(t, 12)
	s, err = VerifyCertificate(small)
	c.check(err == nil && s.SymbolsCompared == 0 && s.MatchedSubtrees == 4096 && s.Steps > 4096,
		"2^12 leaves grouped in pairs: valid, matched leaf by leaf without decoding (%+v, %v)", s, err)
	_, err = VerifyCertificateMax(small, Limits{0, s.Steps})
	c.check(err == nil, "... and accepted with a bound of 0 symbols and its steps: %v", err)
	c.vector()
	big := forgedPairs(t, 46) // n = 2^60
	t0 := time.Now()
	done := make(chan error, 1)
	go func() { // unbounded, this walk would take 2^47 steps: fail at a deadline instead
		_, err := VerifyCertificateMax(big, DefaultLimits)
		done <- err
	}()
	select {
	case err = <-done:
	case <-time.After(60 * time.Second):
		err = errors.New("still walking after 60 s")
	}
	t.Logf("a certificate of %d objects claiming 2^60 symbols, refused after %d steps in %v",
		len(big.Nodes)+len(big.Leaves), DefaultLimits.MaxSteps, time.Since(t0))
	c.check(err != nil && strings.Contains(err.Error(), "certificate needs more than 4000000 walk steps"),
		"2^46 leaves (n = 2^60) refused by the default step bound: %v", err)
}
