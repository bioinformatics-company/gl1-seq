package gsq

import "encoding/binary"

// Item is one entry of a tree level: the hash of a leaf, page or node and the number of symbols
// (or records) under it.
type Item struct {
	Hash Hash
	Len  uint64
}

// EncodeNode returns 0x01 | level:u8 | m:u8 | m x (len:u64 | child_hash:32) (SPEC §5).
func EncodeNode(level int, children []Item) ([]byte, error) {
	if level < 1 || level > 255 || len(children) < 1 || len(children) > GMax {
		return nil, errf(ErrNode, "bad node shape")
	}
	out := make([]byte, 3, 3+40*len(children))
	out[0], out[1], out[2] = DNode, byte(level), byte(len(children))
	for _, c := range children {
		if c.Len < 1 {
			return nil, errf(ErrNode, "a node child must span at least one symbol or record")
		}
		out = binary.BigEndian.AppendUint64(out, c.Len)
		out = append(out, c.Hash[:]...)
	}
	return out, nil
}

// DecodeNode parses a node and checks its shape: level >= 1, 1 <= m <= 64, exact length, and no
// empty child.
func DecodeNode(node []byte) (int, []Item, error) {
	if len(node) < 3 || node[0] != DNode {
		return 0, nil, errf(ErrNode, "not a node")
	}
	level, m := int(node[1]), int(node[2])
	if level < 1 || m < 1 || m > GMax || len(node) != 3+40*m {
		return 0, nil, errf(ErrNode, "bad node encoding")
	}
	kids := make([]Item, m)
	for i := range kids {
		p := 3 + 40*i
		kids[i].Len = rd64(node[p : p+8])
		if kids[i].Len < 1 {
			return 0, nil, errf(ErrNode, "bad node encoding: empty child")
		}
		copy(kids[i].Hash[:], node[p+8:p+40])
	}
	return level, kids, nil
}

// sumLens adds the children's lengths; ok is false on overflow (which the reference, with
// unbounded integers, reports as a length mismatch).
func sumLens(kids []Item) (uint64, bool) {
	var s uint64
	for _, k := range kids {
		s += k.Len
		if s < k.Len {
			return 0, false
		}
	}
	return s, true
}

// NodeHash is K(node).
func NodeHash(node []byte) Hash { return K(node) }

// SeqID is K(0x02 | profile:u8 | 0x03 | n:u64 | top:32).
func SeqID(p Profile, n uint64, top Hash) Hash {
	return K([]byte{DSeq, byte(p), SpecVersion}, u64be(n), top[:])
}

// SeqTree is the canonical tree of a sequence (an Anchored Merkle Sequence Tree).
type SeqTree struct {
	Profile Profile
	N       uint64
	Cuts    []int           // exclusive leaf ends; Cuts[len-1] == N
	Levels  [][]Item        // Levels[0] are the leaves, the last level holds the top
	Objects map[Hash][]byte // hash -> leaf or node bytes
}

// Top is the hash of the single item of the highest level.
func (t *SeqTree) Top() Hash { return t.Levels[len(t.Levels)-1][0].Hash }

// ID is the sequence id.
func (t *SeqTree) ID() Hash { return SeqID(t.Profile, t.N, t.Top()) }

// Depth is the number of internal levels (0 when the tree is a single leaf).
func (t *SeqTree) Depth() int { return len(t.Levels) - 1 }

// Leaves returns the level-0 items.
func (t *SeqTree) Leaves() []Item { return t.Levels[0] }

// Nodes returns the node preimages level by level, left to right (bottom level first).
func (t *SeqTree) Nodes() [][]byte {
	var out [][]byte
	for _, lvl := range t.Levels[1:] {
		for _, it := range lvl {
			out = append(out, t.Objects[it.Hash])
		}
	}
	return out
}

// Build returns the canonical tree of codes under profile p. The codes must be valid for p.
func Build(codes []byte, p Profile) (*SeqTree, error) {
	if !p.Valid() {
		return nil, errf(ErrTree, "unknown profile %d", uint8(p))
	}
	fam := p.Family()
	cuts := Cuts(codes, fam)
	objects := make(map[Hash][]byte, len(cuts)+len(cuts)/8+2)
	leaves := make([]Item, 0, len(cuts))
	s := 0
	for _, c := range cuts {
		leaf, err := EncodeLeaf(fam, codes[s:c])
		if err != nil {
			return nil, err
		}
		h := LeafHash(leaf)
		objects[h] = leaf
		leaves = append(leaves, Item{h, uint64(c - s)})
		s = c
	}
	levels, err := BuildLevels(leaves, objects, 0)
	if err != nil {
		return nil, err
	}
	return &SeqTree{p, uint64(len(codes)), cuts, levels, objects}, nil
}

// BuildLevels groups items (at level base) level by level until one remains, storing every node
// in objects. It returns the list of levels starting with the given items.
func BuildLevels(items []Item, objects map[Hash][]byte, base int) ([][]Item, error) {
	levels := [][]Item{items}
	for len(levels[len(levels)-1]) > 1 {
		cur := levels[len(levels)-1]
		lvl := base + len(levels)
		hashes := make([]Hash, len(cur))
		for i, it := range cur {
			hashes[i] = it.Hash
		}
		var next []Item
		s := 0
		for _, e := range GroupEnds(hashes) {
			kids := cur[s:e]
			node, err := EncodeNode(lvl, kids)
			if err != nil {
				return nil, err
			}
			h := K(node)
			objects[h] = node
			var span uint64
			for _, k := range kids {
				span += k.Len
			}
			next = append(next, Item{h, span})
			s = e
		}
		levels = append(levels, next)
	}
	return levels, nil
}

// CheckTree verifies that (profile, n, top) is the canonical tree of some sequence using only
// local checks (SPEC §4-§5, THEORY Theorem 2), the checks an EVM store performs on write.
// get returns the stored bytes of a hash, or nil. It returns the number of objects checked.
func CheckTree(p Profile, n uint64, top Hash, get func(Hash) []byte) (int, error) {
	if !p.Valid() {
		return 0, errf(ErrTree, "unknown profile %d", uint8(p))
	}
	fam := p.Family()
	count := 0
	asNode := func(h Hash, obj []byte) bool {
		return obj != nil && len(obj) > 0 && obj[0] == DNode && K(obj) == h
	}
	var walk func(h Hash, span uint64, isLast bool, wantLevel int) error // wantLevel -1: any
	walk = func(h Hash, span uint64, isLast bool, wantLevel int) error {
		count++
		obj := get(h)
		if wantLevel != 0 && asNode(h, obj) {
			lvl, kids, err := DecodeNode(obj)
			if err != nil {
				return wrapf(ErrTree, err, "")
			}
			if wantLevel >= 0 && lvl != wantLevel {
				return errf(ErrTree, "level mismatch")
			}
			if sum, ok := sumLens(kids); !ok || sum != span {
				return errf(ErrTree, "length mismatch")
			}
			hs := make([]Hash, len(kids))
			for i, k := range kids {
				hs[i] = k.Hash
			}
			if !NodeIsValid(hs, isLast) {
				return errf(ErrTree, "grouping rule violated")
			}
			for i, k := range kids {
				if err := walk(k.Hash, k.Len, isLast && i == len(kids)-1, lvl-1); err != nil {
					return err
				}
			}
			return nil
		}
		if obj == nil || LeafHash(obj) != h {
			return errf(ErrTree, "missing or mismatched object %s", h.Hex())
		}
		if wantLevel > 0 {
			return errf(ErrTree, "leaf at internal level")
		}
		lfam, codes, err := DecodeLeaf(obj)
		if err != nil {
			return wrapf(ErrTree, err, "non-canonical leaf")
		}
		if lfam != fam || uint64(len(codes)) != span {
			return errf(ErrTree, "leaf family/length mismatch")
		}
		if !LeafIsValid(codes, fam, isLast) {
			return errf(ErrTree, "segmentation rule violated")
		}
		return nil
	}
	if obj := get(top); asNode(top, obj) {
		_, kids, err := DecodeNode(obj)
		if err != nil {
			return 0, wrapf(ErrTree, err, "")
		}
		if len(kids) < 2 {
			return 0, errf(ErrTree, "top node must have at least two children")
		}
	}
	if err := walk(top, n, true, -1); err != nil {
		return count, err
	}
	return count, nil
}
