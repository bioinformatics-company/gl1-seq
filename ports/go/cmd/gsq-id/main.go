// Command gsq-id prints the gl1-seq v3 id of every record of FASTA files, verifies range proofs,
// splice certificates, certified receipts and history bundles, and writes range proofs.
//
//	gsq-id [-profile dna|rna|protein|text] [-json] [-assembly] FASTA...
//	gsq-id [-max-range N] [-max-symbols N] [-max-steps N] [-lift S-E,...] [-input K] [-loose]
//	       [-origin S-E,...] [-trusted-root ID] -verify FILE
//	gsq-id [the same options] -verify-cert FILE
//	gsq-id [-profile ...] -prove START-END [-record NAME] [-o OUT] FASTA
//
// FASTA records are read as gl1seq.fasta.read_fasta_full reads them, and ids are computed as
// gl1seq.repo.Repo.add_fasta computes them (normalization, soft-mask layer, assembly). -verify
// reads what `gsq verify` reads: a range proof, a splice certificate, a certified receipt or a
// history bundle, as JSON or in the binary encoding of SPEC §6.1, and answers as it does.
package main

import (
	"bufio"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	gsq "github.com/bioinformatics-company/gl1-seq/ports/go"
)

const usage = `gsq-id: gl1-seq v3 ids, proofs, certificates and histories

  gsq-id [-profile dna|rna|protein|text] [-json] [-assembly] FASTA...
        print "<id>  <name>" for every record (FASTA may be "-" for stdin; .gz is decompressed)
  gsq-id [-max-range N] [-max-symbols N] [-max-steps N] [-lift S-E,...] [-input K] [-loose]
         [-origin S-E,...] [-trusted-root ID] -verify FILE
        verify what "gsq verify" verifies, JSON or binary (SPEC 6.1): a range proof against its
        id, refusing claims longer than -max-range symbols (default 300,000,000); a splice
        certificate or certified receipt (SPEC 9.1), or a history bundle (SPEC 10.4), refusing
        what needs more than -max-symbols symbols compared (default 50,000,000; also the bound on
        the bytes a compact binary certificate decodes to) or -max-steps steps of the walk
        (default 4,000,000). With -lift, also the images of intervals of input
        K (of the root, for a history) through the coordinate map (strict unless -loose); with
        -origin, where output intervals come from; with -trusted-root, a history must start at
        that sequence id
  gsq-id [the same options] -verify-cert FILE
        the same for a splice certificate, certified receipt or history bundle only
  gsq-id [-profile ...] -prove START-END [-record NAME] [-o OUT] FASTA
        write the range proof of [START, END) of a record (the first one by default)

Flags:
`

func main() {
	os.Exit(run(os.Args[1:], os.Stdout, os.Stderr))
}

func run(args []string, stdout, stderr io.Writer) int {
	fs := flag.NewFlagSet("gsq-id", flag.ContinueOnError)
	fs.SetOutput(stderr)
	profName := fs.String("profile", "dna", "sequence profile: dna, rna, protein or text")
	asJSON := fs.Bool("json", false, "print one JSON object per record (the fields of gsq add)")
	asm := fs.Bool("assembly", false, "also print the id of the assembly record tree of each file")
	verify := fs.String("verify", "", "verify the range proof, splice certificate, certified receipt or history bundle in this file (JSON or binary)")
	verifyCert := fs.String("verify-cert", "", "verify the splice certificate, certified receipt or history bundle in this file (JSON or binary)")
	var vo verifyOptions
	fs.Uint64Var(&vo.maxSymbols, "max-symbols", 50_000_000, "with -verify or -verify-cert: refuse a certificate, receipt or history needing more symbols compared, or a compact binary certificate decoding to more bytes (as gsq verify does)")
	fs.Uint64Var(&vo.maxSteps, "max-steps", 4_000_000, "with -verify or -verify-cert: refuse a certificate, receipt or history whose walk needs more steps (as gsq verify does)")
	fs.StringVar(&vo.lift, "lift", "", "with -verify: also lift intervals START-END[,START-END...] of an input (of the root, for a history)")
	fs.IntVar(&vo.input, "input", 0, "with -lift: the input the intervals refer to")
	fs.BoolVar(&vo.loose, "loose", false, "with -lift: also return the parts of split intervals")
	fs.StringVar(&vo.origin, "origin", "", "with -verify: where output intervals START-END[,...] come from (input ranges or letters)")
	fs.StringVar(&vo.trustedRoot, "trusted-root", "", "with -verify: a history must start at this sequence id")
	prove := fs.String("prove", "", "write the range proof of START-END (0-based, end-exclusive)")
	record := fs.String("record", "", "record to prove (default: the first record)")
	outPath := fs.String("o", "", "with -prove: write the proof to this file instead of stdout")
	maxRange := fs.Uint64("max-range", 300_000_000, "with -verify: refuse a proof claiming more symbols (as gsq verify does)")
	fs.Usage = func() {
		fmt.Fprint(stderr, usage)
		fs.PrintDefaults()
	}
	if err := fs.Parse(args); err != nil {
		if errors.Is(err, flag.ErrHelp) {
			return 0
		}
		return 2
	}
	vo.maxRange = *maxRange
	if *verify != "" {
		return runVerify(*verify, vo, stdout, stderr)
	}
	if *verifyCert != "" {
		vo.certOnly = true
		return runVerify(*verifyCert, vo, stdout, stderr)
	}
	prof, err := gsq.ProfileByName(*profName)
	if err != nil {
		fmt.Fprintln(stderr, "gsq-id:", err)
		return 2
	}
	if fs.NArg() == 0 {
		fs.Usage()
		return 2
	}
	if *prove != "" {
		if fs.NArg() != 1 {
			fmt.Fprintln(stderr, "gsq-id: -prove takes exactly one FASTA file")
			return 2
		}
		return runProve(fs.Arg(0), prof, *prove, *record, *outPath, stdout, stderr)
	}
	w := bufio.NewWriter(stdout)
	defer w.Flush()
	status := 0
	for _, path := range fs.Args() {
		if err := printIDs(w, path, prof, *asJSON, *asm); err != nil {
			w.Flush()
			fmt.Fprintf(stderr, "gsq-id: %s: %v\n", path, err)
			status = 1
		}
	}
	return status
}

func printIDs(w *bufio.Writer, path string, prof gsq.Profile, asJSON, asm bool) error {
	f, err := gsq.OpenFASTA(path)
	if err != nil {
		return err
	}
	defer f.Close()
	recs, err := gsq.FastaIDs(f, prof, func(r *gsq.FastaRecord) error {
		if asJSON {
			m := map[string]any{"name": r.Name, "id": r.ID.Hex(), "n": r.N, "profile": int(r.Profile),
				"leaves": r.Leaves, "depth": r.Depth}
			if r.Mask != nil {
				m["mask_id"], m["view_id"], m["mask_runs"] = r.Mask.Hex(), r.View.Hex(), r.Runs
			}
			b, _ := json.Marshal(m)
			w.Write(b)
			w.WriteByte('\n')
		} else {
			fmt.Fprintf(w, "%s  %s\n", r.ID.Hex(), r.Name)
		}
		return w.Flush()
	})
	if err != nil {
		return err
	}
	if asm {
		aid, err := gsq.AssemblyID(recs)
		if err != nil {
			return fmt.Errorf("assembly: %w", err)
		}
		if asJSON {
			b, _ := json.Marshal(map[string]any{"assembly_id": aid.Hex(), "file": path})
			w.Write(b)
			w.WriteByte('\n')
		} else {
			fmt.Fprintf(w, "%s  (assembly of %s)\n", aid.Hex(), path)
		}
	}
	return nil
}

// verifyOptions are the options of -verify and -verify-cert.
type verifyOptions struct {
	maxRange, maxSymbols, maxSteps uint64
	lift, origin                   string
	input                          int
	loose, certOnly                bool
	trustedRoot                    string
}

// maxIntervals is the most intervals one call may lift or trace (gl1seq.api.MAX_INTERVALS).
const maxIntervals = 100_000

// parseIntervals reads START-END[,START-END...] as gsq verify does; "" gives nil.
func parseIntervals(text string) ([]gsq.Interval, error) {
	if text == "" {
		return nil, nil
	}
	bad := errors.New("intervals are START-END[,START-END...]")
	var out []gsq.Interval
	for _, part := range strings.Split(text, ",") {
		xs := strings.Split(part, "-")
		if len(xs) != 2 {
			return nil, bad
		}
		var iv gsq.Interval
		for i, x := range xs {
			x = strings.TrimSpace(x)
			v, err := strconv.ParseUint(x, 10, 64)
			if x == "" || strings.Trim(x, "0123456789") != "" || err != nil {
				return nil, bad
			}
			iv[i] = v
		}
		out = append(out, iv)
	}
	if len(out) > maxIntervals {
		return nil, fmt.Errorf("at most %d intervals", maxIntervals)
	}
	return out, nil
}

// originPart is one part of an -origin answer, as gsq verify writes it.
type originPart struct {
	Start      uint64  `json:"start"`
	End        uint64  `json:"end"`
	Input      *int    `json:"input,omitempty"`
	InputStart *uint64 `json:"input_start,omitempty"`
	Letters    bool    `json:"letters,omitempty"`
}

func originParts(parts [][]gsq.Segment) [][]originPart {
	out := make([][]originPart, len(parts))
	for i, ps := range parts {
		out[i] = []originPart{}
		for _, p := range ps {
			op := originPart{Start: p.Start, End: p.End, Letters: p.Input < 0}
			if p.Input >= 0 {
				in, from := p.Input, p.From
				op.Input, op.InputStart = &in, &from
			}
			out[i] = append(out[i], op)
		}
	}
	return out
}

// readVerifiable reads a range proof, a splice certificate, a certified receipt or a history
// bundle, as JSON or in a binary encoding (SPEC §6.1), dispatching on "kind" as gsq verify does:
// JSON text is read as gl1seq.certify.loads reads it (gsq.CheckJSONText), and an object of any
// other kind is read as a splice certificate, which it then is not. A compact binary certificate
// may decode to at most maxBytes bytes (gsq verify passes its --max-symbols).
func readVerifiable(data []byte, maxBytes uint64) (any, error) {
	if gsq.IsBinary(data) {
		return gsq.DecodeBinaryMax(data, maxBytes)
	}
	if err := gsq.CheckJSONText(data); err != nil {
		return nil, fmt.Errorf("not a gl1-seq proof, certificate or receipt (JSON or binary): %s",
			strings.TrimPrefix(err.Error(), "gsq: json: "))
	}
	var head map[string]json.RawMessage
	if json.Unmarshal(data, &head) != nil {
		return nil, errors.New("not a gl1-seq proof, certificate or receipt")
	}
	var kind string
	_ = json.Unmarshal(head["kind"], &kind)
	switch kind {
	case "range":
		return gsq.ParseRangeProof(data)
	case "certified_receipt":
		return gsq.ParseReceiptBundle(data)
	case "history":
		return gsq.ParseHistoryBundle(data)
	}
	var gsqVersion int
	if json.Unmarshal(head["gsq"], &gsqVersion) != nil || gsqVersion != 3 || kind != "splice" {
		return nil, errors.New("gsq: certificate: not a gl1-seq splice certificate")
	}
	return gsq.ParseCertificate(data)
}

// withKind writes {"valid": true, "kind": kind, ...the fields of summary, ...extra (key, value)}.
func withKind(kind string, summary any, extra ...any) string {
	b, _ := json.Marshal(summary)
	out := `{"valid":true,"kind":"` + kind + `",` + string(b[1:len(b)-1])
	for i := 0; i+1 < len(extra); i += 2 {
		v, _ := json.Marshal(extra[i+1])
		out += `,"` + extra[i].(string) + `":` + string(v)
	}
	return out + "}"
}

func runVerify(path string, o verifyOptions, stdout, stderr io.Writer) int {
	data, err := os.ReadFile(path)
	if err != nil {
		fmt.Fprintln(stderr, "gsq-id:", err)
		return 2
	}
	var trusted *gsq.Hash
	if o.trustedRoot != "" {
		h, err := gsq.ParseHash(o.trustedRoot)
		if err != nil {
			fmt.Fprintln(stderr, "gsq-id: -trusted-root:", err)
			return 2
		}
		trusted = &h
	}
	fail := func(err error) int {
		b, _ := json.Marshal(map[string]any{"valid": false, "error": err.Error()})
		fmt.Fprintln(stdout, string(b))
		return 1
	}
	obj, err := readVerifiable(data, o.maxSymbols)
	if err != nil {
		return fail(err)
	}
	if pr, ok := obj.(*gsq.RangeProof); ok {
		if o.certOnly {
			return fail(errors.New("not a splice certificate, certified receipt or history (-verify reads range proofs)"))
		}
		return verifyRange(pr, o.maxRange, stdout, fail)
	}
	lift, err := parseIntervals(o.lift)
	if err != nil {
		return fail(err)
	}
	origin, err := parseIntervals(o.origin)
	if err != nil {
		return fail(err)
	}
	lim := gsq.Limits{MaxSymbols: o.maxSymbols, MaxSteps: o.maxSteps}
	// the answers drawn from a coordinate map (gl1seq.api.verify_certificate)
	mapped := func(kind string, summary any, segs []gsq.Segment) int {
		var extra []any
		if lift != nil {
			imgs, err := gsq.Lift(segs, lift, o.input, !o.loose)
			if err != nil {
				return fail(err)
			}
			extra = append(extra, "lifted", imgs)
		}
		if origin != nil {
			parts, err := gsq.Origin(segs, origin)
			if err != nil {
				return fail(err)
			}
			extra = append(extra, "origin", originParts(parts))
		}
		fmt.Fprintln(stdout, withKind(kind, summary, extra...))
		return 0
	}
	wantMap := lift != nil || origin != nil
	switch x := obj.(type) {
	case *gsq.Certificate:
		s, segs, err := gsq.CoordinateMapMax(x, lim)
		if err != nil {
			return fail(err)
		}
		return mapped("splice", s, segs)
	case *gsq.ReceiptBundle:
		s, err := gsq.VerifyReceiptBundleMax(x, lim)
		if err != nil {
			return fail(err)
		}
		var segs []gsq.Segment
		if wantMap {
			if x.Certificate == nil {
				return fail(errors.New("a receipt certified by recomputation has no coordinate map"))
			}
			if _, segs, err = gsq.CoordinateMapMax(x.Certificate, lim); err != nil {
				return fail(err)
			}
		}
		return mapped("certified_receipt", s, segs)
	case *gsq.HistoryBundle:
		if origin != nil {
			return fail(errors.New("origin is answered by the certificate of one change, not a history"))
		}
		if lift != nil {
			s, imgs, err := gsq.LiftHistoryMax(x, lift, !o.loose, trusted, lim)
			if err != nil {
				return fail(err)
			}
			fmt.Fprintln(stdout, withKind("history", s, "lifted", imgs))
			return 0
		}
		s, err := gsq.VerifyHistoryMax(x, trusted, lim)
		if err != nil {
			return fail(err)
		}
		fmt.Fprintln(stdout, withKind("history", s))
		return 0
	}
	return fail(errors.New("not a gl1-seq proof, certificate or receipt"))
}

// verifyRange verifies a range proof as gsq verify does and prints its answer.
func verifyRange(pr *gsq.RangeProof, maxRange uint64, stdout io.Writer, fail func(error) int) int {
	codes, err := gsq.VerifyRangeMax(pr, maxRange)
	if err != nil {
		return fail(err)
	}
	text := gsq.Render(codes, pr.Profile)
	if len(text) > 10000 {
		text = text[:10000] + "..."
	}
	b, _ := json.Marshal(struct {
		Valid    bool     `json:"valid"`
		Kind     string   `json:"kind"`
		ID       gsq.Hash `json:"id"`
		Start    uint64   `json:"start"`
		End      uint64   `json:"end"`
		Sequence string   `json:"sequence"`
	}{true, "range", pr.ID, pr.Start, pr.End, text})
	fmt.Fprintln(stdout, string(b))
	return 0
}

func runProve(path string, prof gsq.Profile, rng, record, outPath string, stdout, stderr io.Writer) int {
	a, b, ok := strings.Cut(rng, "-")
	start, err1 := strconv.ParseUint(a, 10, 64)
	end, err2 := strconv.ParseUint(b, 10, 64)
	if !ok || err1 != nil || err2 != nil {
		fmt.Fprintln(stderr, "gsq-id: -prove takes START-END, for example 1000-1100")
		return 2
	}
	f, err := gsq.OpenFASTA(path)
	if err != nil {
		fmt.Fprintln(stderr, "gsq-id:", err)
		return 2
	}
	defer f.Close()
	var tree *gsq.SeqTree
	errFound := errors.New("found")
	err = gsq.ReadFASTA(f, func(name, _ string, raw []byte) error {
		if record != "" && name != record {
			return nil
		}
		codes, _, err := gsq.Normalize(raw, prof)
		if err != nil {
			return fmt.Errorf("record %q: %w", name, err)
		}
		if tree, err = gsq.Build(codes, prof); err != nil {
			return err
		}
		return errFound
	})
	if err != nil && !errors.Is(err, errFound) {
		fmt.Fprintln(stderr, "gsq-id:", err)
		return 2
	}
	if tree == nil {
		fmt.Fprintln(stderr, "gsq-id: no such record")
		return 2
	}
	pr, err := gsq.Prove(tree, start, end)
	if err != nil {
		fmt.Fprintln(stderr, "gsq-id:", err)
		return 2
	}
	out := pythonProofJSON(pr)
	if outPath != "" {
		if err := os.WriteFile(outPath, []byte(out), 0o644); err != nil {
			fmt.Fprintln(stderr, "gsq-id:", err)
			return 2
		}
		return 0
	}
	fmt.Fprintln(stdout, out)
	return 0
}

// pythonProofJSON writes a proof exactly as "gsq prove -o" does (Python's json.dump with its
// default separators, the proof's key order and the "bytes" field), so files can be compared.
func pythonProofJSON(pr *gsq.RangeProof) string {
	list := func(xs []gsq.HexBytes) string {
		parts := make([]string, len(xs))
		for i, x := range xs {
			parts[i] = `"` + gsq.Hex(x) + `"`
		}
		return "[" + strings.Join(parts, ", ") + "]"
	}
	return fmt.Sprintf(`{"gsq": %d, "kind": "%s", "id": "%s", "profile": %d, "n": %d, "top": "%s", `+
		`"start": %d, "end": %d, "nodes": %s, "leaves": %s, "bytes": %d}`,
		pr.Gsq, pr.Kind, pr.ID.Hex(), pr.Profile, pr.N, pr.Top.Hex(), pr.Start, pr.End,
		list(pr.Nodes), list(pr.Leaves), gsq.ProofSize(pr))
}
