package gsq

import (
	"bytes"
	"encoding/json"
	"fmt"
	"io"
	"strconv"
	"strings"
	"unicode/utf8"
)

// JSON forms of splice certificates and certified receipts (SPEC §9.1), and the strict field
// reader they share with ParseRangeProof and the history reader. A field the verifier reads must be
// present and of its type (integers as JSON integers or strings of decimal digits, hex strings as
// an optional 0x and an even number of hex digits, hashes 32 bytes), and no field may be null: the
// reference refuses such input too, if only by failing on it (encoding/json would read a null as
// zero). Fields the reference does not read for verification ("gsq" and "kind" of a range proof,
// "profile" and "n" of a recomputed output) are kept when well formed and otherwise ignored.

// ---------------------------------------------------------------------------- the strict reader

// CheckJSONText checks that data is one JSON text a gl1-seq reader may accept, as the reference's
// gl1seq.certify.loads (which `gsq verify` reads files with) does: UTF-8 without a byte-order mark,
// and none of what a plain parser would resolve silently, a key repeated within an object (two
// readers could keep different values), NaN or an infinity, a number with a fraction or an
// exponent (SPEC §10.1). ParseRangeProof, ParseCertificate, ParseReceiptBundle and
// ParseHistoryBundle apply it.
func CheckJSONText(data []byte) error {
	if bytes.HasPrefix(data, []byte("\xef\xbb\xbf")) {
		return errf(ErrJSON, "JSON text must not start with a byte-order mark")
	}
	if !utf8.Valid(data) {
		i := 0
		for i < len(data) {
			r, size := utf8.DecodeRune(data[i:])
			if r == utf8.RuneError && size == 1 {
				break
			}
			i += size
		}
		return errf(ErrJSON, "JSON text must be UTF-8: invalid byte 0x%02x at position %d", data[i], i)
	}
	type object struct {
		keys    map[string]bool
		wantKey bool
	}
	dec := json.NewDecoder(bytes.NewReader(data))
	dec.UseNumber()
	var stack []*object // open containers; nil for an array
	for {
		t, err := dec.Token()
		if err != nil {
			if err == io.EOF {
				err = io.ErrUnexpectedEOF
			}
			return errf(ErrJSON, "not JSON: %v", err)
		}
		var top *object
		if len(stack) > 0 {
			top = stack[len(stack)-1]
		}
		switch x := t.(type) {
		case json.Delim:
			if x == '}' || x == ']' {
				stack = stack[:len(stack)-1]
				if len(stack) > 0 && stack[len(stack)-1] != nil {
					stack[len(stack)-1].wantKey = true // the value is complete
				}
			} else {
				if top != nil {
					top.wantKey = true
				}
				if x == '{' {
					stack = append(stack, &object{keys: map[string]bool{}, wantKey: true})
				} else {
					stack = append(stack, nil)
				}
			}
		case string:
			if top != nil && top.wantKey {
				if top.keys[x] {
					return errf(ErrJSON, "repeated key %s", pyRepr(x))
				}
				top.keys[x], top.wantKey = true, false
				continue
			}
			if top != nil {
				top.wantKey = true
			}
		case json.Number:
			if strings.ContainsAny(string(x), ".eE") {
				return errf(ErrJSON, "numbers are integers, not %s", x)
			}
			if top != nil {
				top.wantKey = true
			}
		default: // true, false, null
			if top != nil {
				top.wantKey = true
			}
		}
		if len(stack) == 0 { // one complete value: nothing may follow it
			if _, err := dec.Token(); err != io.EOF {
				return errf(ErrJSON, "not JSON: extra data after the value")
			}
			return nil
		}
	}
}

type jsonFields map[string]json.RawMessage

func readFields(data []byte) (jsonFields, error) {
	data = bytes.TrimSpace(data)
	if len(data) == 0 || data[0] != '{' {
		return nil, fmt.Errorf("not a JSON object")
	}
	var f jsonFields
	if err := json.Unmarshal(data, &f); err != nil {
		return nil, err
	}
	return f, nil
}

func isNull(v json.RawMessage) bool { return bytes.Equal(bytes.TrimSpace(v), []byte("null")) }

// opt returns the value of key, nil when the key is absent; a null value is an error.
func (f jsonFields) opt(key string) (json.RawMessage, error) {
	v, ok := f[key]
	if !ok {
		return nil, nil
	}
	if isNull(v) {
		return nil, fmt.Errorf("field %q is null", key)
	}
	return v, nil
}

// req returns the value of key, which must be present and not null.
func (f jsonFields) req(key string) (json.RawMessage, error) {
	v, err := f.opt(key)
	if err == nil && v == nil {
		err = fmt.Errorf("missing field %q", key)
	}
	return v, err
}

func (f jsonFields) uint(key string, dst *uint64) error {
	v, err := f.req(key)
	if err != nil {
		return err
	}
	if *dst, err = jsonUint(v); err != nil {
		return fmt.Errorf("field %q: %v", key, err)
	}
	return nil
}

// jsonUint reads a non-negative integer written as a JSON integer or as a string of decimal
// digits (SPEC §9.1; the reference's _uint), never a fraction, an exponent or a boolean.
func jsonUint(v json.RawMessage) (uint64, error) {
	v = bytes.TrimSpace(v)
	if len(v) > 0 && v[0] == '"' {
		var s string
		if err := json.Unmarshal(v, &s); err != nil {
			return 0, err
		}
		if s == "" || len(s) > 20 || strings.Trim(s, "0123456789") != "" { // (20 digits, as the reference)
			return 0, fmt.Errorf("%q is not a string of at most 20 decimal digits", s)
		}
		return strconv.ParseUint(s, 10, 64)
	}
	var x uint64
	if err := json.Unmarshal(v, &x); err != nil {
		return 0, err
	}
	return x, nil
}

func (f jsonFields) byteValue(key string, dst *uint8) error {
	var x uint64
	if err := f.uint(key, &x); err != nil {
		return err
	}
	if x > 255 {
		return fmt.Errorf("field %q: %d does not fit a byte", key, x)
	}
	*dst = uint8(x)
	return nil
}

// hash reads a 32-byte hex string; with required false an absent key gives nil.
func (f jsonFields) hash(key string, required bool) (*Hash, error) {
	v, err := f.opt(key)
	if err != nil {
		return nil, err
	}
	if v == nil {
		if required {
			return nil, fmt.Errorf("missing field %q", key)
		}
		return nil, nil
	}
	var h Hash
	if err := json.Unmarshal(v, &h); err != nil {
		return nil, fmt.Errorf("field %q: %v", key, err)
	}
	return &h, nil
}

func jsonHex(v json.RawMessage) (HexBytes, error) {
	if isNull(v) {
		return nil, fmt.Errorf("null where a hex string is expected")
	}
	var b HexBytes
	if err := json.Unmarshal(v, &b); err != nil {
		return nil, err
	}
	if b == nil {
		b = HexBytes{}
	}
	return b, nil
}

// list reads an array; an absent key gives nil and ok false.
func (f jsonFields) list(key string) ([]json.RawMessage, bool, error) {
	v, err := f.opt(key)
	if err != nil || v == nil {
		return nil, false, err
	}
	var xs []json.RawMessage
	if err := json.Unmarshal(v, &xs); err != nil {
		return nil, false, fmt.Errorf("field %q: %v", key, err)
	}
	return xs, true, nil
}

// hexList reads an optional array of hex strings (an empty list when absent).
func (f jsonFields) hexList(key string) ([]HexBytes, error) {
	xs, _, err := f.list(key)
	if err != nil {
		return nil, err
	}
	out := make([]HexBytes, len(xs))
	for i, x := range xs {
		if out[i], err = jsonHex(x); err != nil {
			return nil, fmt.Errorf("%s[%d]: %v", key, i, err)
		}
	}
	return out, nil
}

// lenientString is the value of a field the verifier only compares with a constant ("kind",
// "op"): "" unless it is a JSON string.
func lenientString(v json.RawMessage) string {
	var s string
	if v == nil || isNull(v) || json.Unmarshal(v, &s) != nil {
		return ""
	}
	return s
}

// lenientInt is the value of a numeric field the verifier only compares with a constant ("gsq"):
// a JSON integer as written, 0 for anything else (the reference's `"gsq": 3` is exactly the JSON
// integer 3: neither 3.0 nor true).
func lenientInt(v json.RawMessage) int {
	s := string(bytes.TrimSpace(v))
	if s == "" || (s[0] != '-' && (s[0] < '0' || s[0] > '9')) {
		return 0
	}
	if i, err := strconv.ParseInt(s, 10, 64); err == nil && int64(int(i)) == i {
		return int(i)
	}
	return 0
}

// readRangeProof reads the fields of a range proof that verification uses (gl1seq.proof.verify).
func readRangeProof(f jsonFields) (*RangeProof, error) {
	pr := &RangeProof{Gsq: lenientInt(f["gsq"]), Kind: lenientString(f["kind"])}
	id, err := f.hash("id", true)
	if err != nil {
		return nil, err
	}
	pr.ID = *id
	var p uint8
	if err := f.byteValue("profile", &p); err != nil {
		return nil, err
	}
	pr.Profile = Profile(p)
	if err := f.uint("n", &pr.N); err != nil {
		return nil, err
	}
	top, err := f.hash("top", true)
	if err != nil {
		return nil, err
	}
	pr.Top = *top
	if err := f.uint("start", &pr.Start); err != nil {
		return nil, err
	}
	if err := f.uint("end", &pr.End); err != nil {
		return nil, err
	}
	if pr.Nodes, err = f.hexList("nodes"); err != nil {
		return nil, err
	}
	if pr.Leaves, err = f.hexList("leaves"); err != nil {
		return nil, err
	}
	return pr, nil
}

// ---------------------------------------------------------------------------- splice certificates

// SeqHeader is a sequence header in a certificate: length, top and, optionally, the id, which
// must then equal K(0x02 | profile | 0x03 | n | top).
type SeqHeader struct {
	ID  *Hash  `json:"id,omitempty"`
	N   uint64 `json:"n"`
	Top Hash   `json:"top"`
}

// UnmarshalJSON reads {"id"?, "n", "top"} strictly.
func (h *SeqHeader) UnmarshalJSON(data []byte) error {
	f, err := readFields(data)
	if err != nil {
		return err
	}
	var out SeqHeader
	if err := f.uint("n", &out.N); err != nil {
		return err
	}
	top, err := f.hash("top", true)
	if err != nil {
		return err
	}
	out.Top = *top
	if out.ID, err = f.hash("id", false); err != nil {
		return err
	}
	*h = out
	return nil
}

// CertPiece is one piece of a splice certificate: the range [Start, End) of input number Input,
// or, when Literal is set, the symbols Letters (letters of the profile, uppercase for nucleotides
// and proteins, without whitespace).
type CertPiece struct {
	Literal bool
	Letters string
	Input   uint64
	Start   uint64
	End     uint64
}

// MarshalJSON writes {"input", "start", "end"} or {"letters"}.
func (p CertPiece) MarshalJSON() ([]byte, error) {
	if p.Literal {
		return json.Marshal(struct {
			Letters string `json:"letters"`
		}{p.Letters})
	}
	return json.Marshal(struct {
		Input uint64 `json:"input"`
		Start uint64 `json:"start"`
		End   uint64 `json:"end"`
	}{p.Input, p.Start, p.End})
}

// UnmarshalJSON reads a piece strictly: a piece with "letters" is a literal (as in the reference).
func (p *CertPiece) UnmarshalJSON(data []byte) error {
	f, err := readFields(data)
	if err != nil {
		return err
	}
	if _, ok := f["letters"]; ok {
		v, err := f.req("letters")
		if err != nil {
			return err
		}
		var s string
		if err := json.Unmarshal(v, &s); err != nil {
			return fmt.Errorf("letters: %v", err)
		}
		*p = CertPiece{Literal: true, Letters: s}
		return nil
	}
	var q CertPiece
	for _, x := range []struct {
		key string
		dst *uint64
	}{{"input", &q.Input}, {"start", &q.Start}, {"end", &q.End}} {
		if err := f.uint(x.key, x.dst); err != nil {
			return err
		}
	}
	*p = q
	return nil
}

// Certificate is the JSON splice certificate of SPEC §9.1, field for field as
// gl1seq.certify.certify writes it.
type Certificate struct {
	Gsq     int         `json:"gsq"`
	Kind    string      `json:"kind"`
	Profile Profile     `json:"profile"`
	Inputs  []SeqHeader `json:"inputs"`
	Pieces  []CertPiece `json:"pieces"`
	Output  SeqHeader   `json:"output"`
	Nodes   []HexBytes  `json:"nodes"`
	Leaves  []HexBytes  `json:"leaves"`
}

// MarshalJSON writes the certificate with empty lists rather than nulls.
func (c Certificate) MarshalJSON() ([]byte, error) {
	type plain Certificate
	p := plain(c)
	if p.Inputs == nil {
		p.Inputs = []SeqHeader{}
	}
	if p.Pieces == nil {
		p.Pieces = []CertPiece{}
	}
	if p.Nodes == nil {
		p.Nodes = []HexBytes{}
	}
	if p.Leaves == nil {
		p.Leaves = []HexBytes{}
	}
	return json.Marshal(p)
}

// UnmarshalJSON reads a certificate strictly. It checks the structure and the types; the rules of
// SPEC §9.1 (gsq and kind, ids, letters, input indices) are checked by VerifyCertificate.
func (c *Certificate) UnmarshalJSON(data []byte) error {
	f, err := readFields(data)
	if err != nil {
		return err
	}
	out := Certificate{Gsq: lenientInt(f["gsq"]), Kind: lenientString(f["kind"])}
	var p uint8
	if err := f.byteValue("profile", &p); err != nil {
		return fmt.Errorf("bad profile: %v", err)
	}
	out.Profile = Profile(p)
	xs, _, err := f.list("inputs")
	if err != nil {
		return err
	}
	out.Inputs = make([]SeqHeader, len(xs))
	for i, x := range xs {
		if err := out.Inputs[i].UnmarshalJSON(x); err != nil {
			return fmt.Errorf("inputs[%d]: %v", i, err)
		}
	}
	if xs, _, err = f.list("pieces"); err != nil {
		return err
	}
	out.Pieces = make([]CertPiece, len(xs))
	for i, x := range xs {
		if err := out.Pieces[i].UnmarshalJSON(x); err != nil {
			return fmt.Errorf("pieces[%d]: %v", i, err)
		}
	}
	v, err := f.req("output")
	if err != nil {
		return err
	}
	if err := out.Output.UnmarshalJSON(v); err != nil {
		return fmt.Errorf("output: %v", err)
	}
	if out.Nodes, err = f.hexList("nodes"); err != nil {
		return err
	}
	if out.Leaves, err = f.hexList("leaves"); err != nil {
		return err
	}
	*c = out
	return nil
}

// ParseCertificate reads a JSON splice certificate (strictly: a JSON text CheckJSONText accepts,
// read as Certificate.UnmarshalJSON reads it).
func ParseCertificate(data []byte) (*Certificate, error) {
	if err := CheckJSONText(data); err != nil {
		return nil, wrapf(ErrCert, err, "")
	}
	var c Certificate
	if err := c.UnmarshalJSON(data); err != nil {
		return nil, wrapf(ErrCert, err, "bad certificate JSON")
	}
	return &c, nil
}

// ---------------------------------------------------------------------------- certified receipts

// RecomputeOutput is the output a recomputation must reach; only ID is checked (as by the
// reference), Profile and N are informative.
type RecomputeOutput struct {
	ID      Hash    `json:"id"`
	Profile Profile `json:"profile"`
	N       uint64  `json:"n"`
}

// Recompute is the "recompute" form of a certified receipt: whole range proofs of every input.
type Recompute struct {
	Proofs []*RangeProof   `json:"proofs"`
	Output RecomputeOutput `json:"output"`
}

// UnmarshalJSON reads the recompute form strictly.
func (r *Recompute) UnmarshalJSON(data []byte) error {
	f, err := readFields(data)
	if err != nil {
		return err
	}
	xs, ok, err := f.list("proofs")
	if err != nil {
		return err
	}
	if !ok {
		return fmt.Errorf("missing field %q", "proofs")
	}
	var out Recompute
	out.Proofs = make([]*RangeProof, len(xs))
	for i, x := range xs {
		pf, err := readFields(x)
		if err == nil {
			out.Proofs[i], err = readRangeProof(pf)
		}
		if err != nil {
			return fmt.Errorf("proofs[%d]: %v", i, err)
		}
	}
	v, err := f.req("output")
	if err != nil {
		return err
	}
	of, err := readFields(v)
	if err != nil {
		return fmt.Errorf("output: %v", err)
	}
	id, err := of.hash("id", true)
	if err != nil {
		return fmt.Errorf("output: %v", err)
	}
	out.Output.ID = *id
	var p uint8
	if of.byteValue("profile", &p) == nil {
		out.Output.Profile = Profile(p)
	}
	_ = of.uint("n", &out.Output.N)
	*r = out
	return nil
}

// ReceiptBundle is a certified receipt (SPEC §9.1): a receipt with the certificate of its piece
// table (SLICE, CONCAT, APPLY), or with whole range proofs of its inputs to recompute it.
// DeltaRecords is nil when the bundle has no "delta_records". InputCertificates is the bundle's
// "input_certificates" as written (nil when absent): for sequences an APPLY delta inserts by
// reference, certificates that build them from letters, read when the receipt is verified.
type ReceiptBundle struct {
	Gsq               int             `json:"gsq"`
	Kind              string          `json:"kind"`
	Op                string          `json:"op"`
	Inputs            []Hash          `json:"inputs"`
	Params            HexBytes        `json:"params"`
	Receipt           Hash            `json:"receipt"`
	DeltaRecords      []HexBytes      `json:"delta_records,omitempty"`
	Certificate       *Certificate    `json:"certificate,omitempty"`
	Recompute         *Recompute      `json:"recompute,omitempty"`
	InputCertificates json.RawMessage `json:"input_certificates,omitempty"`
}

// MarshalJSON writes the bundle; "delta_records" appears whenever DeltaRecords is not nil.
func (b ReceiptBundle) MarshalJSON() ([]byte, error) {
	type plain ReceiptBundle
	p := plain(b)
	if p.Inputs == nil {
		p.Inputs = []Hash{}
	}
	if p.Params == nil {
		p.Params = HexBytes{}
	}
	out, err := json.Marshal(p)
	if err != nil || b.DeltaRecords == nil || len(b.DeltaRecords) > 0 {
		return out, err
	}
	// an empty, non-nil list: omitempty dropped it
	return append(out[:len(out)-1], []byte(`,"delta_records":[]}`)...), nil
}

// UnmarshalJSON reads a bundle strictly, the parts the reference reads: with a "certificate", the
// certificate, "delta_records" and "input_certificates" (a "recompute" is then ignored);
// otherwise "recompute".
func (b *ReceiptBundle) UnmarshalJSON(data []byte) error {
	f, err := readFields(data)
	if err != nil {
		return err
	}
	out := ReceiptBundle{Gsq: lenientInt(f["gsq"]), Kind: lenientString(f["kind"]), Op: lenientString(f["op"])}
	xs, _, err := f.list("inputs")
	if err != nil {
		return err
	}
	out.Inputs = make([]Hash, len(xs))
	for i, x := range xs {
		if isNull(x) {
			return fmt.Errorf("inputs[%d] is null", i)
		}
		if err := json.Unmarshal(x, &out.Inputs[i]); err != nil {
			return fmt.Errorf("inputs[%d]: %v", i, err)
		}
	}
	out.Params = HexBytes{}
	if v, err := f.opt("params"); err != nil {
		return err
	} else if v != nil {
		if out.Params, err = jsonHex(v); err != nil {
			return fmt.Errorf("params: %v", err)
		}
	}
	if _, ok := f["certificate"]; ok {
		v, err := f.req("certificate")
		if err != nil {
			return err
		}
		out.Certificate = new(Certificate)
		if err := out.Certificate.UnmarshalJSON(v); err != nil {
			return fmt.Errorf("certificate: %v", err)
		}
		if _, ok := f["delta_records"]; ok {
			if out.DeltaRecords, err = f.hexList("delta_records"); err != nil {
				return err
			}
		}
		if v, ok := f["input_certificates"]; ok {
			out.InputCertificates = append(json.RawMessage(nil), bytes.TrimSpace(v)...)
		}
	} else if _, ok := f["recompute"]; ok {
		v, err := f.req("recompute")
		if err != nil {
			return err
		}
		out.Recompute = new(Recompute)
		if err := out.Recompute.UnmarshalJSON(v); err != nil {
			return fmt.Errorf("recompute: %v", err)
		}
	}
	rc, err := f.hash("receipt", true)
	if err != nil {
		return err
	}
	out.Receipt = *rc
	*b = out
	return nil
}

// ParseReceiptBundle reads a JSON certified receipt (strictly: a JSON text CheckJSONText accepts,
// read as ReceiptBundle.UnmarshalJSON reads it).
func ParseReceiptBundle(data []byte) (*ReceiptBundle, error) {
	if err := CheckJSONText(data); err != nil {
		return nil, wrapf(ErrCert, err, "")
	}
	var b ReceiptBundle
	if err := b.UnmarshalJSON(data); err != nil {
		return nil, wrapf(ErrCert, err, "bad certified receipt JSON")
	}
	return &b, nil
}
