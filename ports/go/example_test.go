package gsq_test

import (
	"encoding/json"
	"fmt"

	gsq "github.com/bioinformatics-company/gl1-seq/ports/go"
)

// The 10-symbol DNA sequence of the conformance vectors, its id, a range proof and a delta.
func Example() {
	codes, mask, _ := gsq.Normalize([]byte("CCCGTCACTc"), gsq.DNA)
	t, _ := gsq.Build(codes, gsq.DNA)
	fmt.Println(t.ID().Hex()) // tests/vectors/core_vectors.json, sequences[1].id

	pr, _ := gsq.Prove(t, 2, 6)
	js, _ := json.Marshal(pr) // the JSON of gl1seq.proof.prove
	parsed, _ := gsq.ParseRangeProof(js)
	got, err := gsq.VerifyRange(parsed)
	fmt.Println(gsq.Render(got, gsq.DNA), err)

	mt, _ := gsq.BuildMask(t, mask) // the soft-masked final 'c' as a leaf-aligned layer
	vid, _ := gsq.ViewID(t.ID(), []gsq.Layer{{Kind: gsq.KindMask, ID: mt.ID()}})
	fmt.Println(len(mt.Records), vid.Hex()[:10])

	edits := []gsq.Edit{{Pos: 1, Del: 2, Ins: []byte{8}}} // CCC -> CT
	dt, _ := gsq.BuildDelta(edits, gsq.Nuc, nil)
	script, _ := gsq.FromRecords(dt.Records, nil, gsq.Nuc)
	out, _ := gsq.Apply(codes, script)
	ot, _ := gsq.Build(out, gsq.DNA)
	did := dt.ID()
	rid, _ := gsq.ReceiptID(gsq.OpApply, []gsq.Hash{t.ID()}, did[:], ot.ID())
	fmt.Println(gsq.Render(out, gsq.DNA), rid.Hex()[:10])

	lf, _ := gsq.NewLifter(edits)
	a, b, ok := lf.Interval(3, 10, true)
	fmt.Println(a, b, ok)
	// Output:
	// 0xcd275258a60e7eb2ae750ccf9775dbc962c042cd2b3241512fff10e868384886
	// CGTC <nil>
	// 1 0xc5570651
	// CTGTCACTC 0x7635bf56
	// 2 9 true
}

// A splice certificate (SPEC §9.1) that a sequence is the concatenation of two others, checked
// from the objects it carries, as JSON and in its binary encoding (§6.1), and the CONCAT receipt
// it certifies.
func Example_certificate() {
	x, _, _ := gsq.Normalize([]byte("ATGGCCATTGTAATGGGCCGC"), gsq.DNA)
	y, _, _ := gsq.Normalize([]byte("TGAAAGGGTGCCCGATAG"), gsq.DNA)
	tx, _ := gsq.Build(x, gsq.DNA)
	ty, _ := gsq.Build(y, gsq.DNA)
	txy, _ := gsq.Build(append(append([]byte(nil), x...), y...), gsq.DNA)
	cert := &gsq.Certificate{Gsq: 3, Kind: "splice", Profile: gsq.DNA,
		Inputs: []gsq.SeqHeader{{N: tx.N, Top: tx.Top()}, {N: ty.N, Top: ty.Top()}},
		Pieces: []gsq.CertPiece{{Input: 0, Start: 0, End: tx.N}, {Input: 1, Start: 0, End: ty.N}},
		Output: gsq.SeqHeader{N: txy.N, Top: txy.Top()},
		// three one-leaf sequences: the walk decodes the leaves and compares them
		Leaves: []gsq.HexBytes{txy.Objects[txy.Top()], tx.Objects[tx.Top()], ty.Objects[ty.Top()]}}
	s, err := gsq.VerifyCertificate(cert)
	fmt.Println(s.Output == txy.ID(), s.SymbolsCompared, err)

	bin, _ := gsq.EncodeCertificate(cert)
	back, _ := gsq.DecodeCertificate(bin)
	js, _ := json.Marshal(back) // the JSON form, ids recomputed from the headers
	again, _ := gsq.ParseCertificate(js)
	_, err = gsq.VerifyCertificate(again)
	fmt.Println(len(bin), len(js), err)

	cert.Pieces[1].End-- // a piece that does not match the output
	_, err = gsq.VerifyCertificate(cert)
	fmt.Println(err)
	cert.Pieces[1].End++

	rid, _ := gsq.ReceiptID(gsq.OpConcat, []gsq.Hash{tx.ID(), ty.ID()}, nil, txy.ID())
	bundle := &gsq.ReceiptBundle{Gsq: 3, Kind: "certified_receipt", Op: "concat",
		Inputs: []gsq.Hash{tx.ID(), ty.ID()}, Receipt: rid, Certificate: cert}
	rs, err := gsq.VerifyReceiptBundle(bundle)
	fmt.Println(rs.Receipt == rid, err)
	// Output:
	// true 78 <nil>
	// 183 725 <nil>
	// gsq: certificate: output is longer than the pieces
	// true <nil>
}
