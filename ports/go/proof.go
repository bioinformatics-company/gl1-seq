package gsq

import "math"

// RangeProof is the JSON range proof of SPEC §6, field for field as gl1seq.proof.prove writes it.
type RangeProof struct {
	Gsq     int        `json:"gsq"`
	Kind    string     `json:"kind"`
	ID      Hash       `json:"id"`
	Profile Profile    `json:"profile"`
	N       uint64     `json:"n"`
	Top     Hash       `json:"top"`
	Start   uint64     `json:"start"`
	End     uint64     `json:"end"`
	Nodes   []HexBytes `json:"nodes"`
	Leaves  []HexBytes `json:"leaves"`
}

// Prove returns the range proof of [start, end): the header and the node and leaf preimages on
// the paths from the top to every leaf overlapping the range, each object once, in the order of
// a depth-first walk (the order gl1seq.proof.prove produces).
func Prove(t *SeqTree, start, end uint64) (*RangeProof, error) {
	if start > end || end > t.N {
		return nil, errf(ErrProof, "range out of bounds")
	}
	pr := &RangeProof{Gsq: 3, Kind: "range", ID: t.ID(), Profile: t.Profile, N: t.N, Top: t.Top(),
		Start: start, End: end, Nodes: []HexBytes{}, Leaves: []HexBytes{}}
	seen := map[Hash]bool{}
	var walk func(h Hash, level int, off uint64) error
	walk = func(h Hash, level int, off uint64) error {
		obj, ok := t.Objects[h]
		if !ok {
			return errf(ErrProof, "missing object %s", h.Hex())
		}
		if level == 0 {
			if !seen[h] {
				seen[h] = true
				pr.Leaves = append(pr.Leaves, HexBytes(obj))
			}
			return nil
		}
		if !seen[h] {
			seen[h] = true
			pr.Nodes = append(pr.Nodes, HexBytes(obj))
		}
		_, kids, err := DecodeNode(obj)
		if err != nil {
			return err
		}
		o := off
		for _, k := range kids {
			if o < end && o+k.Len > start {
				if err := walk(k.Hash, level-1, o); err != nil {
					return err
				}
			}
			o += k.Len
		}
		return nil
	}
	if start < end {
		if err := walk(t.Top(), t.Depth(), 0); err != nil {
			return nil, err
		}
	}
	return pr, nil
}

// ParseRangeProof decodes a range proof JSON object (a JSON text CheckJSONText accepts). The
// fields read by verification (id, profile, n, top, start, end) must be present and none may be
// null (gl1seq.proof.verify fails on a null); nodes and leaves may be omitted. "gsq" and "kind",
// which verification does not read, are kept when well formed and otherwise ignored.
func ParseRangeProof(data []byte) (*RangeProof, error) {
	if err := CheckJSONText(data); err != nil {
		return nil, wrapf(ErrProof, err, "")
	}
	f, err := readFields(data)
	if err != nil {
		return nil, wrapf(ErrProof, err, "bad JSON")
	}
	pr, err := readRangeProof(f)
	if err != nil {
		return nil, wrapf(ErrProof, err, "bad proof")
	}
	return pr, nil
}

// emptyLeafHash is the top of the canonical tree of the empty sequence of a family, the only top
// an id of length 0 may have (SPEC §4).
func emptyLeafHash(f Family) Hash {
	leaf, _ := EncodeLeaf(f, nil)
	return LeafHash(leaf)
}

// VerifyRange verifies a range proof against its id alone (SPEC §6) and returns the codes of
// [start, end). It sets no bound on end - start; a caller that verifies proofs it did not make
// should use VerifyRangeMax.
func VerifyRange(pr *RangeProof) ([]byte, error) { return VerifyRangeMax(pr, math.MaxUint64) }

// VerifyRangeMax is VerifyRange that refuses a proof claiming more than maxRange symbols (SPEC §6:
// a small proof over repeated leaves, or over a forged id, can claim up to 2^64 symbols, and the
// work and the output grow with end - start). Nothing is allocated for the claimed range before
// the objects are checked.
func VerifyRangeMax(pr *RangeProof, maxRange uint64) ([]byte, error) {
	if !pr.Profile.Valid() {
		return nil, errf(ErrProof, "unknown profile %d", uint8(pr.Profile))
	}
	if SeqID(pr.Profile, pr.N, pr.Top) != pr.ID {
		return nil, errf(ErrProof, "header does not hash to id")
	}
	start, end := pr.Start, pr.End
	if start > end || end > pr.N {
		return nil, errf(ErrProof, "range out of bounds")
	}
	fam := pr.Profile.Family()
	if pr.N == 0 && pr.Top != emptyLeafHash(fam) { // the only canonical id of length 0 (SPEC §4, §6)
		return nil, errf(ErrProof, "an empty sequence's top must be the empty leaf")
	}
	if end-start > maxRange {
		return nil, errf(ErrProof, "the proof claims %d symbols, more than the %d allowed", end-start, maxRange)
	}
	nodeMap := make(map[Hash][]byte, len(pr.Nodes))
	for _, x := range pr.Nodes {
		if len(x) == 0 { // no valid object is, and the binary form could not carry one
			return nil, errf(ErrProof, "objects are never empty")
		}
		if len(x) > MaxNodeBytes {
			return nil, errf(ErrProof, "object larger than any valid object")
		}
		if x[0] == DNode {
			nodeMap[K(x)] = x
		}
	}
	for _, x := range pr.Leaves { // (all leaves for emptiness first, as the reference)
		if len(x) == 0 {
			return nil, errf(ErrProof, "objects are never empty")
		}
	}
	leafMap := make(map[Hash][]byte, len(pr.Leaves))
	leafBytes := uint64(0)
	for _, x := range pr.Leaves {
		if len(x) > MaxLeafBytes {
			return nil, errf(ErrProof, "object larger than any valid object")
		}
		leafMap[LeafHash(x)] = x
		leafBytes += uint64(len(x))
	}
	// the header is not trusted yet (anyone can hash any n): size the buffer by what the supplied
	// leaves can decode to, at most four symbols per byte, not by end - start
	out := make([]byte, 0, min(end-start, 4*leafBytes))
	var walk func(h Hash, span, off uint64, wantLevel int) error // wantLevel -1: any (the top)
	walk = func(h Hash, span, off uint64, wantLevel int) error {
		if node, ok := nodeMap[h]; ok && wantLevel != 0 {
			lvl, kids, err := DecodeNode(node)
			if err != nil {
				return wrapf(ErrProof, err, "")
			}
			if wantLevel >= 0 && lvl != wantLevel {
				return errf(ErrProof, "level mismatch")
			}
			if sum, ok := sumLens(kids); !ok || sum != span {
				return errf(ErrProof, "length mismatch")
			}
			o := off
			for _, k := range kids {
				if o < end && o+k.Len > start {
					if err := walk(k.Hash, k.Len, o, lvl-1); err != nil {
						return err
					}
				}
				o += k.Len
			}
			return nil
		}
		leaf, ok := leafMap[h]
		if wantLevel > 0 || !ok {
			return errf(ErrProof, "missing object for hash %s", h.Hex())
		}
		lfam, codes, err := DecodeLeaf(leaf)
		if err != nil {
			return wrapf(ErrProof, err, "")
		}
		if lfam != fam || uint64(len(codes)) != span {
			return errf(ErrProof, "leaf family/length mismatch")
		}
		a, b := max(start, off)-off, min(end, off+span)-off
		out = append(out, codes[a:b]...)
		return nil
	}
	if start < end {
		if err := walk(pr.Top, pr.N, 0, -1); err != nil {
			return nil, err
		}
	}
	if uint64(len(out)) != end-start {
		return nil, errf(ErrProof, "incomplete proof")
	}
	return out, nil
}

// ProofSize is the number of object bytes in a range proof (the "bytes" field of `gsq prove`).
func ProofSize(pr *RangeProof) int {
	s := 0
	for _, x := range pr.Nodes {
		s += len(x)
	}
	for _, x := range pr.Leaves {
		s += len(x)
	}
	return s
}

// PathProof is the EVM form of a proof (GsqCodec.verify_symbol): the ordered node preimages from
// the top and the one leaf holding a position.
type PathProof struct {
	Pos        uint64     `json:"pos"`
	Nodes      []HexBytes `json:"nodes"`
	Leaf       HexBytes   `json:"leaf"`
	LeafOffset uint64     `json:"leaf_offset"`
}

// ProvePath returns the path proof of position pos. For the empty sequence it returns the lone
// empty leaf (pos must then be 0).
func ProvePath(t *SeqTree, pos uint64) (*PathProof, error) {
	if pos >= t.N && !(t.N == 0 && pos == 0) {
		return nil, errf(ErrProof, "position out of range")
	}
	pp := &PathProof{Pos: pos, Nodes: []HexBytes{}}
	h := t.Top()
	var off uint64
	for level := t.Depth(); level > 0; level-- {
		node := t.Objects[h]
		pp.Nodes = append(pp.Nodes, HexBytes(node))
		_, kids, err := DecodeNode(node)
		if err != nil {
			return nil, err
		}
		for _, k := range kids {
			if pos < off+k.Len {
				h = k.Hash
				break
			}
			off += k.Len
		}
	}
	pp.Leaf = HexBytes(t.Objects[h])
	pp.LeafOffset = off
	return pp, nil
}

// VerifyPath checks a path proof against a sequence header and returns the code at pos and the
// offset of its leaf. It makes the checks SPEC §6 requires of path proofs (as
// gl1seq.proof.verify_path and GsqCodec.verify_symbol do): the header hashes to id, pos < n, and
// each node hashes to the expected item, is well formed (1 to G_MAX children, none empty), has
// the level equal to its height in the path and children whose lengths add up to its span; the
// leaf hashes to the last item and has its length. It also decodes the leaf strictly and
// requires the profile's family, which SPEC allows and the contract skips.
func VerifyPath(id Hash, p Profile, n uint64, top Hash, pp *PathProof) (byte, uint64, error) {
	if !p.Valid() {
		return 0, 0, errf(ErrProof, "unknown profile %d", uint8(p))
	}
	if SeqID(p, n, top) != id {
		return 0, 0, errf(ErrProof, "id mismatch")
	}
	pos := pp.Pos
	if pos >= n {
		return 0, 0, errf(ErrProof, "path: pos")
	}
	h, span, off := top, n, uint64(0)
	depth := len(pp.Nodes)
	for d, node := range pp.Nodes {
		if K(node) != h {
			return 0, 0, errf(ErrProof, "path: node hash")
		}
		lvl, kids, err := DecodeNode(node)
		if err != nil {
			return 0, 0, wrapf(ErrProof, err, "path")
		}
		if lvl != depth-d {
			return 0, 0, errf(ErrProof, "path: node level")
		}
		total, ok := sumLens(kids)
		if !ok || total != span {
			return 0, 0, errf(ErrProof, "path: child lengths")
		}
		var acc, nspan uint64
		found := false
		var next Hash
		for _, k := range kids {
			if pos < off+acc+k.Len {
				next, nspan, found = k.Hash, k.Len, true
				break
			}
			acc += k.Len
		}
		if !found {
			return 0, 0, errf(ErrProof, "path: child lengths")
		}
		h, span, off = next, nspan, off+acc
	}
	if LeafHash(pp.Leaf) != h {
		return 0, 0, errf(ErrProof, "path: leaf hash")
	}
	fam, codes, err := DecodeLeaf(pp.Leaf)
	if err != nil {
		return 0, 0, wrapf(ErrProof, err, "path")
	}
	if fam != p.Family() || uint64(len(codes)) != span {
		return 0, 0, errf(ErrProof, "path: leaf family/length")
	}
	return codes[pos-off], off, nil
}
