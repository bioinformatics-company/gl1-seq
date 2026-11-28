package gsq

import (
	"bytes"
	"math"
	"strings"
)

// Compact splice certificates (SPEC §6.1, kind 0x03, version 3.2): the JSON certificate of kind
// 0x02 with literal letters packed by the leaf codec, and objects that the certificate's own
// literal objects and letters determine written as derivations instead of bytes.
//
//	kind 0x03  profile:u8 | uvarint(#inputs) | #inputs x (n:u64 | top:32)
//	           | uvarint(#pieces) | cpieces | n:u64 | top:32 | cobjects
//	cpiece     = 0x00 | uvarint(input index) | uvarint(start) | uvarint(end)
//	           | 0x01 | uvarint(len) | len codes, one byte each (as in kind 0x02)
//	           | 0x02 | uvarint(len) | ceil(len / Lmax) x (uvarint(b) | b bytes)
//	cobjects   = uvarint(#nodes) | #nodes x cnode | uvarint(#leaves) | #leaves x cleaf
//	cnode      = 0x00 | uvarint(len) | node                       a node as is
//	           | 0x01 | uvarint(base) | level:u8 | uvarint(#ops) | ops
//	op         = 0x00 | uvarint(i) | uvarint(j)                   children [i, j) of node `base`
//	           | 0x01 | hash:32 | uvarint(len)                    one more child
//	cleaf      = 0x00 | uvarint(len) | leaf                       a leaf as is
//	           | 0x01 | uvarint(#segs) | segs
//	seg        = 0x00 | uvarint(leaf) | uvarint(a) | uvarint(b)   codes [a, b) of leaf entry `leaf`
//	           | 0x01 | uvarint(piece) | uvarint(a) | uvarint(b)  codes [a, b) of a letters piece
//
// Lmax is the family's (16,384 for nucleotides and bytes, 8,192 for proteins). Chunk j of a tag-0x02
// piece must be the canonical leaf (§3), in the profile's family, of codes [j Lmax, min((j + 1) Lmax,
// len)). A derived node is EncodeNode(level, the ops' children in order); a derived leaf is the
// canonical leaf of the segments' codes, concatenated.
//
// DecodeCertificateCompact refuses what gl1seq.binary.decode_certificate_compact refuses, with the
// reference's texts: besides the rules of kind 0x02, a letters chunk that is not that canonical leaf
// (or longer than any leaf), an empty or oversized object written as is, an unknown object tag or
// node op, a range that is empty or reversed (i < j, a < b are required) or outside its source, a
// new child of length 0, a derivation without ops or segments, a base or source leaf that is
// missing, derived, or does not decode (strictly, and in the profile's family for a leaf), a segment
// naming a piece that is not letters, a derived node that is not a node shape (1 to 64 children,
// level at least 1), and a derived leaf of more than Lmax codes. Counts need at least 2 bytes per
// piece or object entry, 3 per op and 4 per segment. Every entry is read before any derivation is
// resolved, so trailing bytes are refused before a bad reference, nodes are resolved before leaves,
// and entries in list order, as in the reference. A derived node's ranges are all checked and its
// children counted, and a derived leaf's codes counted, before anything is copied.
//
// DecodeCertificateCompactMax also takes the caller's bound on the bytes it builds (the reference's
// max_bytes): the codes of each letters piece, counted as the piece is read, then the bytes of every
// node and every leaf, as is or derived, in list order; it refuses a certificate whose count exceeds
// the bound. A derivation of a few bytes can stand for a 16-kB leaf and decoding precedes the walk,
// so a caller that decodes bytes it did not make passes a bound (gsq-id passes -max-symbols, as gsq
// verify and the reference's service pass their symbol budget).

// decodeBudget counts the bytes a decoder builds against the caller's bound.
type decodeBudget struct{ built, max uint64 }

func (b *decodeBudget) grow(k uint64) error {
	if b.built > math.MaxUint64-k {
		b.built = math.MaxUint64
	} else {
		b.built += k
	}
	if b.built > b.max {
		return errf(ErrBinary, "decoded certificate larger than the bound of %d bytes", b.max)
	}
	return nil
}

// compactNode is one entry of the node list: a node as is, or a derivation from a base node.
type compactNode struct {
	derived bool
	lit     []byte // the node as is (aliases the input)
	base    uint64
	level   byte
	ops     []compactOp
}

// compactOp copies children [i, j) of the base node, or adds one child.
type compactOp struct {
	copy  bool
	i, j  uint64
	child Item
}

// compactLeaf is one entry of the leaf list: a leaf as is, or a derivation from code ranges.
type compactLeaf struct {
	derived bool
	lit     []byte // the leaf as is (aliases the input)
	segs    []compactSeg
}

// compactSeg is codes [a, b) of leaf entry src, or of piece src when fromLetters.
type compactSeg struct {
	fromLetters bool
	src, a, b   uint64
}

// causeError is a decoding error caused by an object that does not decode or encode: it reads
// "gsq: binary: <what>: <the cause's text>", as the reference's messages do ("letters chunk: leaf
// too short"), and matches ErrBinary and the cause's class.
type causeError struct {
	what  string
	cause error
}

func (e *causeError) Error() string {
	msg := e.cause.Error()
	if ge, ok := e.cause.(*gsqError); ok { // the cause's text without its "gsq: <class>: "
		msg = strings.TrimPrefix(msg, "gsq: "+ge.class.Error()+": ")
	}
	return "gsq: " + ErrBinary.Error() + ": " + e.what + ": " + msg
}

func (e *causeError) Unwrap() []error { return []error{ErrBinary, e.cause} }

// DecodeCertificateCompact decodes a compact splice certificate (kind 0x03) into its JSON form:
// exactly the certificate the kind 0x02 encoding of the same certificate decodes to (ids
// recomputed, letters rendered, every object's bytes in its list position), which
// VerifyCertificate then checks as any certificate. It never trusts a derivation: it only builds
// byte strings, which the verifier binds to the hashes it reaches them by.
//
// It sets no bound on what it builds, which can be some 2,000 times the size of data (a derived
// leaf of Lmax codes costs about 8 bytes); a caller that decodes certificates it did not make
// should use DecodeCertificateCompactMax.
func DecodeCertificateCompact(data []byte) (*Certificate, error) {
	return DecodeCertificateCompactMax(data, math.MaxUint64)
}

// DecodeCertificateCompactMax is DecodeCertificateCompact that refuses a certificate whose letters
// and objects come to more than maxBytes bytes ("decoded certificate larger than the bound of
// maxBytes bytes"; decode_certificate_compact(b, max_bytes)).
func DecodeCertificateCompactMax(data []byte, maxBytes uint64) (*Certificate, error) {
	budget := &decodeBudget{max: maxBytes}
	r := &binReader{b: data}
	p, err := r.envelope(BinaryKindSpliceCompact, "compact splice certificate")
	if err != nil {
		return nil, err
	}
	fam := p.Family()
	lmax := Seg(fam).LMax
	c := &Certificate{Gsq: 3, Kind: "splice", Profile: p}
	if c.Inputs, err = r.certInputs(p); err != nil {
		return nil, err
	}
	k, err := r.count(2)
	if err != nil {
		return nil, err
	}
	lo, hi := fam.codeRange()
	c.Pieces = make([]CertPiece, 0, k)
	letters := map[uint64][]byte{} // the codes of each letters piece, by piece index
	for ; k > 0; k-- {
		tag, err := r.u8()
		if err != nil {
			return nil, err
		}
		var codes []byte
		switch tag {
		case 0x00:
			pc, err := r.rangePiece()
			if err != nil {
				return nil, err
			}
			c.Pieces = append(c.Pieces, pc)
			continue
		case 0x01:
			codes, err = r.literalCodes(lo, hi)
		case 0x02:
			codes, err = r.packedLetters(fam, lmax)
		default:
			return nil, errf(ErrBinary, "unknown piece tag")
		}
		if err != nil {
			return nil, err
		}
		if err := budget.grow(uint64(len(codes))); err != nil {
			return nil, err
		}
		letters[uint64(len(c.Pieces))] = codes
		c.Pieces = append(c.Pieces, CertPiece{Literal: true, Letters: Render(codes, p)})
	}
	if c.Output, err = r.seqHeader(p); err != nil {
		return nil, err
	}
	nodes, err := r.compactNodes()
	if err != nil {
		return nil, err
	}
	leaves, err := r.compactLeaves()
	if err != nil {
		return nil, err
	}
	if err := r.end(); err != nil {
		return nil, err
	}
	if c.Nodes, err = resolveNodes(nodes, budget); err != nil {
		return nil, err
	}
	if c.Leaves, err = resolveLeaves(leaves, letters, fam, lmax, budget); err != nil {
		return nil, err
	}
	return c, nil
}

// packedLetters reads the body of a piece of tag 0x02: uvarint(len), then the chunks, each
// uvarint(b) | b bytes, chunk j the canonical leaf of codes [j Lmax, min((j + 1) Lmax, len)) in the
// family (gl1seq.binary._read_letters).
func (r *binReader) packedLetters(fam Family, lmax int) ([]byte, error) {
	total, err := r.uv()
	if err != nil {
		return nil, err
	}
	// a chunk of b bytes holds fewer than 8b codes (the reference's early refusal)
	if n := uint64(len(r.b)); n <= math.MaxUint64/8 && total > 8*n {
		return nil, errf(ErrBinary, "letters run past the end")
	}
	codes := make([]byte, 0, min(total, uint64(lmax)))
	for uint64(len(codes)) < total {
		ln, err := r.uv()
		if err != nil {
			return nil, err
		}
		if ln > MaxLeafBytes {
			return nil, errf(ErrBinary, "letters chunk larger than any leaf")
		}
		chunk, err := r.take(ln)
		if err != nil {
			return nil, err
		}
		f, part, err := DecodeLeaf(chunk)
		if err != nil {
			return nil, &causeError{"letters chunk", err}
		}
		if f != fam {
			return nil, errf(ErrBinary, "letters of another family")
		}
		if uint64(len(part)) != min(uint64(lmax), total-uint64(len(codes))) {
			return nil, errf(ErrBinary, "letters chunk of the wrong length")
		}
		if again, err := EncodeLeaf(fam, part); err != nil || !bytes.Equal(again, chunk) {
			return nil, errf(ErrBinary, "letters chunk of the wrong length")
		}
		codes = append(codes, part...)
	}
	return codes, nil
}

// asIs reads uvarint(len) | len bytes, an object written as is: never empty, never longer than
// limit (the input's bytes, not a copy).
func (r *binReader) asIs(limit uint64) ([]byte, error) {
	ln, err := r.uv()
	if err != nil {
		return nil, err
	}
	if ln == 0 {
		return nil, errf(ErrBinary, "objects are never empty")
	}
	if ln > limit {
		return nil, errf(ErrBinary, "object larger than any valid object")
	}
	return r.take(ln)
}

// compactNodes reads uvarint(#nodes) | #nodes x cnode.
func (r *binReader) compactNodes() ([]compactNode, error) {
	k, err := r.count(2)
	if err != nil {
		return nil, err
	}
	out := make([]compactNode, 0, k)
	for ; k > 0; k-- {
		tag, err := r.u8()
		if err != nil {
			return nil, err
		}
		var x compactNode
		switch tag {
		case 0x00:
			x.lit, err = r.asIs(MaxNodeBytes)
		case 0x01:
			x, err = r.derivedNode()
		default:
			return nil, errf(ErrBinary, "unknown object tag")
		}
		if err != nil {
			return nil, err
		}
		out = append(out, x)
	}
	return out, nil
}

// derivedNode reads uvarint(base) | level:u8 | uvarint(#ops) | ops.
func (r *binReader) derivedNode() (compactNode, error) {
	x := compactNode{derived: true}
	var err error
	if x.base, err = r.uv(); err != nil {
		return x, err
	}
	if x.level, err = r.u8(); err != nil {
		return x, err
	}
	k, err := r.count(3)
	if err != nil {
		return x, err
	}
	x.ops = make([]compactOp, 0, k)
	for ; k > 0; k-- {
		tag, err := r.u8()
		if err != nil {
			return x, err
		}
		var op compactOp
		switch tag {
		case 0x00:
			op.copy = true
			if op.i, err = r.uv(); err != nil {
				return x, err
			}
			if op.j, err = r.uv(); err != nil {
				return x, err
			}
			if op.i >= op.j {
				return x, errf(ErrBinary, "empty or reversed child range")
			}
		case 0x01:
			if op.child.Hash, err = r.hash(); err != nil {
				return x, err
			}
			if op.child.Len, err = r.uv(); err != nil {
				return x, err
			}
			if op.child.Len < 1 {
				return x, errf(ErrBinary, "a node child spans at least one symbol")
			}
		default:
			return x, errf(ErrBinary, "unknown node op")
		}
		x.ops = append(x.ops, op)
	}
	if len(x.ops) == 0 {
		return x, errf(ErrBinary, "a derived node has children")
	}
	return x, nil
}

// compactLeaves reads uvarint(#leaves) | #leaves x cleaf.
func (r *binReader) compactLeaves() ([]compactLeaf, error) {
	k, err := r.count(2)
	if err != nil {
		return nil, err
	}
	out := make([]compactLeaf, 0, k)
	for ; k > 0; k-- {
		tag, err := r.u8()
		if err != nil {
			return nil, err
		}
		var x compactLeaf
		switch tag {
		case 0x00:
			x.lit, err = r.asIs(MaxLeafBytes)
		case 0x01:
			x, err = r.derivedLeaf()
		default:
			return nil, errf(ErrBinary, "unknown object tag")
		}
		if err != nil {
			return nil, err
		}
		out = append(out, x)
	}
	return out, nil
}

// derivedLeaf reads uvarint(#segs) | segs; a segment's four fields are read before it is checked.
func (r *binReader) derivedLeaf() (compactLeaf, error) {
	x := compactLeaf{derived: true}
	k, err := r.count(4)
	if err != nil {
		return x, err
	}
	x.segs = make([]compactSeg, 0, k)
	for ; k > 0; k-- {
		kind, err := r.u8()
		if err != nil {
			return x, err
		}
		var s compactSeg
		for _, dst := range []*uint64{&s.src, &s.a, &s.b} {
			if *dst, err = r.uv(); err != nil {
				return x, err
			}
		}
		if kind > 1 || s.a >= s.b {
			return x, errf(ErrBinary, "bad leaf segment")
		}
		s.fromLetters = kind == 1
		x.segs = append(x.segs, s)
	}
	if len(x.segs) == 0 {
		return x, errf(ErrBinary, "a derived leaf has segments")
	}
	return x, nil
}

// resolveNodes returns the bytes of every node entry, in list order: a node as is (copied), or
// EncodeNode of a derivation's children, taken from a base written as is; each counts against the
// budget once built.
func resolveNodes(entries []compactNode, budget *decodeBudget) ([]HexBytes, error) {
	out := make([]HexBytes, len(entries))
	baseKids := map[uint64][]Item{} // the decoded children of each base used
	for i, x := range entries {
		if !x.derived {
			if err := budget.grow(uint64(len(x.lit))); err != nil {
				return nil, err
			}
			out[i] = HexBytes(bytes.Clone(x.lit))
			continue
		}
		if x.base >= uint64(len(entries)) || entries[x.base].derived {
			return nil, errf(ErrBinary, "a derived node names a missing or derived base")
		}
		bk, ok := baseKids[x.base]
		if !ok {
			_, kids, err := DecodeNode(entries[x.base].lit)
			if err != nil {
				return nil, &causeError{"base node", err}
			}
			bk = kids
			baseKids[x.base] = kids
		}
		// every range first, and the number of children, before anything is copied: a few bytes
		// per op could otherwise name 64 children each
		var count uint64
		for _, op := range x.ops {
			if !op.copy {
				count++
				continue
			}
			if op.j > uint64(len(bk)) {
				return nil, errf(ErrBinary, "child range outside the base node")
			}
			count += op.j - op.i // op.i < op.j <= len(bk) <= GMax
		}
		if count > GMax {
			return nil, &causeError{"derived node", errf(ErrNode, "bad node shape")}
		}
		kids := make([]Item, 0, count)
		for _, op := range x.ops {
			if op.copy {
				kids = append(kids, bk[op.i:op.j]...)
			} else {
				kids = append(kids, op.child)
			}
		}
		node, err := EncodeNode(int(x.level), kids)
		if err != nil {
			return nil, &causeError{"derived node", err}
		}
		if err := budget.grow(uint64(len(node))); err != nil {
			return nil, err
		}
		out[i] = node
	}
	return out, nil
}

// resolveLeaves returns the bytes of every leaf entry, in list order: a leaf as is (copied), or the
// canonical leaf of a derivation's codes, taken from leaves written as is and from letters pieces;
// each counts against the budget once built.
func resolveLeaves(entries []compactLeaf, letters map[uint64][]byte, fam Family, lmax int, budget *decodeBudget) ([]HexBytes, error) {
	out := make([]HexBytes, len(entries))
	srcCodes := map[uint64][]byte{} // the decoded codes of each source leaf used
	for i, x := range entries {
		if !x.derived {
			if err := budget.grow(uint64(len(x.lit))); err != nil {
				return nil, err
			}
			out[i] = HexBytes(bytes.Clone(x.lit))
			continue
		}
		var acc []byte
		for _, s := range x.segs {
			var src []byte
			if s.fromLetters {
				c, ok := letters[s.src]
				if !ok {
					return nil, errf(ErrBinary, "a derived leaf names a missing letters piece")
				}
				src = c
			} else {
				if s.src >= uint64(len(entries)) || entries[s.src].derived {
					return nil, errf(ErrBinary, "a derived leaf names a missing or derived leaf")
				}
				c, ok := srcCodes[s.src]
				if !ok {
					f, codes, err := DecodeLeaf(entries[s.src].lit)
					if err != nil {
						return nil, &causeError{"source leaf", err}
					}
					if f != fam {
						return nil, errf(ErrBinary, "source leaf of another family")
					}
					c = codes
					srcCodes[s.src] = c
				}
				src = c
			}
			if s.b > uint64(len(src)) {
				return nil, errf(ErrBinary, "leaf segment outside its source")
			}
			if uint64(len(acc))+(s.b-s.a) > uint64(lmax) { // s.a < s.b <= len(src)
				return nil, errf(ErrBinary, "derived leaf longer than Lmax")
			}
			acc = append(acc, src[s.a:s.b]...)
		}
		leaf, err := EncodeLeaf(fam, acc)
		if err != nil {
			return nil, &causeError{"derived leaf", err}
		}
		if err := budget.grow(uint64(len(leaf))); err != nil {
			return nil, err
		}
		out[i] = leaf
	}
	return out, nil
}
