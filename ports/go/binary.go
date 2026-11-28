package gsq

import (
	"bytes"
	"encoding/binary"
	"math"
)

// Binary encodings of range proofs and splice certificates (SPEC §6.1). They carry the content of
// the JSON forms with only lengths around the objects; ids are recomputed from the headers, never
// transmitted.
//
//	envelope   = "GSQ" | 0x03 | kind:u8 | body                 (nothing may follow the body)
//	kind 0x01  range proof:  profile:u8 | n:u64 | top:32 | start:u64 | end:u64 | objects
//	kind 0x02  splice certificate:
//	           profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
//	           | uvarint(#pieces) | pieces | n:u64 | top:32 | objects
//	piece      = 0x00 | uvarint(input index) | uvarint(start) | uvarint(end)
//	           | 0x01 | uvarint(len) | len codes, one byte each (codes of the profile's family)
//	objects    = uvarint(#nodes) | #nodes x (uvarint(len) | node)
//	           | uvarint(#leaves) | #leaves x (uvarint(len) | leaf)
//
// The decoders refuse what SPEC §6.1 lists, as gl1seq.binary does: a wrong magic, version or kind,
// a non-minimal or overlong varint, a count or length running past the end (a count of k objects or
// pieces needs 2k bytes left, k inputs 40k), an object over 2,563 bytes (nodes) or 16,389 bytes
// (leaves), a literal code outside the family, an unknown profile or piece tag, and trailing bytes.
// The encoders write the objects in the order of the JSON form, so the encoding is a function of
// the JSON form; they refuse what the binary form cannot carry faithfully (an id that does not hash
// from its header, letters that are not symbols of the profile, an object the decoder would
// refuse), which the reference's encoders write regardless.
//
// Kind 0x03, the compact splice certificate of SPEC 3.2, is decoded by DecodeCertificateCompact
// (compact.go) into the same JSON certificate as kind 0x02; this port does not write it.

// Binary kinds and object size limits (SPEC §6.1).
const (
	BinaryKindRange         = 0x01
	BinaryKindSplice        = 0x02
	BinaryKindSpliceCompact = 0x03        // SPEC 3.2 (compact.go)
	MaxNodeBytes            = 3 + 40*GMax // 2,563
	MaxLeafBytes            = 5 + 16384   // 16,389
)

// BinaryMagic opens every binary encoding: "GSQ" and the version byte 3.
const BinaryMagic = "GSQ\x03"

// IsBinary reports whether data starts with BinaryMagic.
func IsBinary(data []byte) bool { return bytes.HasPrefix(data, []byte(BinaryMagic)) }

func appendObjects(out []byte, nodes, leaves []HexBytes) ([]byte, error) {
	for _, part := range []struct {
		objs []HexBytes
		max  int
	}{{nodes, MaxNodeBytes}, {leaves, MaxLeafBytes}} {
		out = binary.AppendUvarint(out, uint64(len(part.objs)))
		for _, x := range part.objs {
			if len(x) == 0 {
				return nil, errf(ErrBinary, "objects are never empty")
			}
			if len(x) > part.max {
				return nil, errf(ErrBinary, "object larger than any valid object")
			}
			out = binary.AppendUvarint(out, uint64(len(x)))
			out = append(out, x...)
		}
	}
	return out, nil
}

func binaryHeader(kind byte, p Profile) []byte {
	out := make([]byte, 0, 256)
	out = append(out, BinaryMagic...)
	return append(out, kind, byte(p))
}

// EncodeProof returns the binary form of a range proof (kind 0x01). It refuses a proof whose
// header the JSON verifier would refuse (SPEC §6.1): the binary form drops the id, which the
// decoder recomputes.
func EncodeProof(pr *RangeProof) ([]byte, error) {
	if pr.Gsq != 3 || pr.Kind != "range" {
		return nil, errf(ErrBinary, "not a gl1-seq range proof")
	}
	if !pr.Profile.Valid() {
		return nil, errf(ErrBinary, "unknown profile %d", uint8(pr.Profile))
	}
	if SeqID(pr.Profile, pr.N, pr.Top) != pr.ID {
		return nil, errf(ErrBinary, "the header does not hash to the id")
	}
	out := binaryHeader(BinaryKindRange, pr.Profile)
	out = binary.BigEndian.AppendUint64(out, pr.N)
	out = append(out, pr.Top[:]...)
	out = binary.BigEndian.AppendUint64(out, pr.Start)
	out = binary.BigEndian.AppendUint64(out, pr.End)
	return appendObjects(out, pr.Nodes, pr.Leaves)
}

// EncodeCertificate returns the binary form of a splice certificate (kind 0x02). Like the
// reference's encoder, it first reads the certificate as the verifier does (parseCert: gsq 3,
// kind, profile, ids that hash from their headers, letters of the profile in uppercase without
// whitespace, pieces inside their inputs' numbering) and refuses what that refuses (SPEC §6.1).
func EncodeCertificate(c *Certificate) ([]byte, error) {
	pc, err := parseCert(c)
	if err != nil {
		return nil, wrapf(ErrBinary, err, "")
	}
	out := binaryHeader(BinaryKindSplice, c.Profile)
	out = binary.AppendUvarint(out, uint64(len(c.Inputs)))
	for _, h := range c.Inputs {
		out = binary.BigEndian.AppendUint64(out, h.N)
		out = append(out, h.Top[:]...)
	}
	out = binary.AppendUvarint(out, uint64(len(c.Pieces)))
	for i, p := range c.Pieces {
		if p.Literal {
			codes := pc.pieces[i].codes
			out = append(out, 0x01)
			out = binary.AppendUvarint(out, uint64(len(codes)))
			out = append(out, codes...)
		} else {
			out = append(out, 0x00)
			out = binary.AppendUvarint(out, p.Input)
			out = binary.AppendUvarint(out, p.Start)
			out = binary.AppendUvarint(out, p.End)
		}
	}
	out = binary.BigEndian.AppendUint64(out, c.Output.N)
	out = append(out, c.Output.Top[:]...)
	return appendObjects(out, c.Nodes, c.Leaves)
}

// binReader reads a binary encoding, refusing what SPEC §6.1 lists.
type binReader struct {
	b []byte
	i int
}

func (r *binReader) take(k uint64) ([]byte, error) {
	if k > uint64(len(r.b)-r.i) {
		return nil, errf(ErrBinary, "truncated")
	}
	x := r.b[r.i : r.i+int(k)]
	r.i += int(k)
	return x, nil
}

func (r *binReader) u8() (byte, error) {
	x, err := r.take(1)
	if err != nil {
		return 0, err
	}
	return x[0], nil
}

func (r *binReader) u64() (uint64, error) {
	x, err := r.take(8)
	if err != nil {
		return 0, err
	}
	return binary.BigEndian.Uint64(x), nil
}

func (r *binReader) hash() (Hash, error) {
	var h Hash
	x, err := r.take(32)
	copy(h[:], x)
	return h, err
}

// uv reads a minimal LEB128 value below 2^64 of at most 10 bytes.
func (r *binReader) uv() (uint64, error) {
	var x uint64
	over := false
	for j := 0; j < 10; j++ {
		c, err := r.u8()
		if err != nil {
			return 0, err
		}
		if j == 9 && c&0x7F > 1 {
			over = true
		}
		x |= uint64(c&0x7F) << (7 * j)
		if c&0x80 == 0 {
			if j > 0 && c == 0 {
				return 0, errf(ErrBinary, "non-minimal varint")
			}
			if over {
				return 0, errf(ErrBinary, "varint out of range")
			}
			return x, nil
		}
	}
	return 0, errf(ErrBinary, "overlong varint")
}

// count reads a count of items of at least unit bytes each, which must fit in what is left.
func (r *binReader) count(unit uint64) (uint64, error) {
	k, err := r.uv()
	if err != nil {
		return 0, err
	}
	if k > uint64(len(r.b)-r.i)/unit {
		return 0, errf(ErrBinary, "count runs past the end")
	}
	return k, nil
}

// envelope reads the magic, the kind byte, which must be kind, and the profile byte; what names the
// form in the refusal ("not a gl1-seq <what>", the reference's texts).
func (r *binReader) envelope(kind byte, what string) (Profile, error) {
	m, err := r.take(4)
	if err != nil {
		return 0, err
	}
	k, err := r.u8()
	if err != nil {
		return 0, err
	}
	if string(m) != BinaryMagic || k != kind {
		return 0, errf(ErrBinary, "not a gl1-seq %s", what)
	}
	p, err := r.u8()
	if err != nil {
		return 0, err
	}
	if !Profile(p).Valid() {
		return 0, errf(ErrBinary, "unknown profile %d", p)
	}
	return Profile(p), nil
}

func (r *binReader) objects() ([]HexBytes, []HexBytes, error) {
	var res [2][]HexBytes
	for t, limit := range [2]uint64{MaxNodeBytes, MaxLeafBytes} {
		k, err := r.count(2)
		if err != nil {
			return nil, nil, err
		}
		lst := make([]HexBytes, 0, k)
		for ; k > 0; k-- {
			ln, err := r.uv()
			if err != nil {
				return nil, nil, err
			}
			if ln > limit {
				return nil, nil, errf(ErrBinary, "object larger than any valid object")
			}
			x, err := r.take(ln)
			if err != nil {
				return nil, nil, err
			}
			lst = append(lst, HexBytes(bytes.Clone(x)))
		}
		res[t] = lst
	}
	return res[0], res[1], nil
}

func (r *binReader) end() error {
	if r.i != len(r.b) {
		return errf(ErrBinary, "trailing bytes")
	}
	return nil
}

// seqHeader reads n:u64 | top:32 of a certificate's input or output and recomputes its id.
func (r *binReader) seqHeader(p Profile) (SeqHeader, error) {
	var h SeqHeader
	var err error
	if h.N, err = r.u64(); err != nil {
		return h, err
	}
	if h.Top, err = r.hash(); err != nil {
		return h, err
	}
	id := SeqID(p, h.N, h.Top)
	h.ID = &id
	return h, nil
}

// certInputs reads uvarint(#inputs) | #inputs x (n:u64 | top:32) (kinds 0x02 and 0x03).
func (r *binReader) certInputs(p Profile) ([]SeqHeader, error) {
	k, err := r.count(40)
	if err != nil {
		return nil, err
	}
	inputs := make([]SeqHeader, 0, k)
	for ; k > 0; k-- {
		h, err := r.seqHeader(p)
		if err != nil {
			return nil, err
		}
		inputs = append(inputs, h)
	}
	return inputs, nil
}

// rangePiece reads the body of a piece of tag 0x00: uvarint(input) | uvarint(start) | uvarint(end).
func (r *binReader) rangePiece() (CertPiece, error) {
	var pc CertPiece
	var err error
	for _, dst := range []*uint64{&pc.Input, &pc.Start, &pc.End} {
		if *dst, err = r.uv(); err != nil {
			return pc, err
		}
	}
	return pc, nil
}

// literalCodes reads the body of a piece of tag 0x01: uvarint(len) | len codes, one byte each,
// every one in [lo, hi] (the family's codes). The codes alias the input.
func (r *binReader) literalCodes(lo, hi byte) ([]byte, error) {
	ln, err := r.uv()
	if err != nil {
		return nil, err
	}
	codes, err := r.take(ln)
	if err != nil {
		return nil, err
	}
	for _, x := range codes {
		if x < lo || x > hi {
			return nil, errf(ErrBinary, "literal code outside the profile's alphabet")
		}
	}
	return codes, nil
}

// DecodeProof decodes the binary form of a range proof into its JSON form (the id recomputed).
func DecodeProof(data []byte) (*RangeProof, error) {
	r := &binReader{b: data}
	p, err := r.envelope(BinaryKindRange, "binary range proof")
	if err != nil {
		return nil, err
	}
	pr := &RangeProof{Gsq: 3, Kind: "range", Profile: p}
	if pr.N, err = r.u64(); err != nil {
		return nil, err
	}
	if pr.Top, err = r.hash(); err != nil {
		return nil, err
	}
	if pr.Start, err = r.u64(); err != nil {
		return nil, err
	}
	if pr.End, err = r.u64(); err != nil {
		return nil, err
	}
	if pr.Nodes, pr.Leaves, err = r.objects(); err != nil {
		return nil, err
	}
	if err := r.end(); err != nil {
		return nil, err
	}
	pr.ID = SeqID(p, pr.N, pr.Top)
	return pr, nil
}

// DecodeCertificate decodes the binary form of a splice certificate into its JSON form (ids
// recomputed, literal codes rendered as letters).
func DecodeCertificate(data []byte) (*Certificate, error) {
	r := &binReader{b: data}
	p, err := r.envelope(BinaryKindSplice, "binary splice certificate")
	if err != nil {
		return nil, err
	}
	c := &Certificate{Gsq: 3, Kind: "splice", Profile: p}
	if c.Inputs, err = r.certInputs(p); err != nil {
		return nil, err
	}
	k, err := r.count(2)
	if err != nil {
		return nil, err
	}
	lo, hi := p.Family().codeRange()
	c.Pieces = make([]CertPiece, 0, k)
	for ; k > 0; k-- {
		tag, err := r.u8()
		if err != nil {
			return nil, err
		}
		switch tag {
		case 0x00:
			pc, err := r.rangePiece()
			if err != nil {
				return nil, err
			}
			c.Pieces = append(c.Pieces, pc)
		case 0x01:
			codes, err := r.literalCodes(lo, hi)
			if err != nil {
				return nil, err
			}
			c.Pieces = append(c.Pieces, CertPiece{Literal: true, Letters: Render(codes, p)})
		default:
			return nil, errf(ErrBinary, "unknown piece tag")
		}
	}
	if c.Output, err = r.seqHeader(p); err != nil {
		return nil, err
	}
	if c.Nodes, c.Leaves, err = r.objects(); err != nil {
		return nil, err
	}
	if err := r.end(); err != nil {
		return nil, err
	}
	return c, nil
}

// DecodeBinary decodes any binary form, dispatching on the kind byte as gl1seq.binary.decode does:
// a *RangeProof (kind 0x01), a *Certificate from a compact certificate (kind 0x03,
// DecodeCertificateCompact), and otherwise a *Certificate (kind 0x02; DecodeCertificate refuses
// any other kind byte). It sets no bound on what a compact certificate decodes to; see
// DecodeBinaryMax.
func DecodeBinary(data []byte) (any, error) { return DecodeBinaryMax(data, math.MaxUint64) }

// DecodeBinaryMax is DecodeBinary that refuses a compact certificate whose letters and objects come
// to more than maxBytes bytes (DecodeCertificateCompactMax; decode(b, max_bytes)). The other kinds
// decode to no more than their own size and take no bound.
func DecodeBinaryMax(data []byte, maxBytes uint64) (any, error) {
	if len(data) < 5 || !IsBinary(data) {
		return nil, errf(ErrBinary, "not a gl1-seq binary object")
	}
	switch data[4] {
	case BinaryKindRange:
		return DecodeProof(data)
	case BinaryKindSpliceCompact:
		return DecodeCertificateCompactMax(data, maxBytes)
	}
	return DecodeCertificate(data)
}
