package gsq

import (
	"bytes"
	"encoding/binary"
	"encoding/json"
	"errors"
	"fmt"
	"os"
	"reflect"
	"runtime"
	"runtime/debug"
	"sort"
	"strconv"
	"strings"
	"testing"
	"time"
)

// SPEC 3.2, compact splice certificates (kind 0x03), the port's own tests of the decoder (the vector
// groups binary.compact and binary.compact_reject are TestSpliceCompact, in splice_test.go): its
// rules and boundaries on byte strings written by hand (p:compact), random corruptions of the
// vectors, each refused or judged by the verifier without a panic (p:compact_mutations), and a fuzz
// target seeded with every binary vector (FuzzDecodeBinary).

type compactVector struct {
	Name       string
	Hex        string
	Bytes      int
	PlainBytes int `json:"plain_bytes"`
}

type compactRejectVector struct{ Name, Error, Hex string }

func compactVectors(t testing.TB) ([]compactVector, []compactRejectVector) {
	t.Helper()
	var v struct {
		Compact       []compactVector
		CompactReject []compactRejectVector `json:"compact_reject"`
	}
	spliceVec(t, "binary", &v)
	if len(v.Compact) == 0 || len(v.CompactReject) == 0 {
		t.Fatal("binary: the groups compact and compact_reject are missing")
	}
	return v.Compact, v.CompactReject
}

// ---------------------------------------------------------------------------- byte strings by hand

// compactBlob writes a kind 0x03 byte string by hand, in the layout of SPEC §6.1 (the port has no
// compact encoder): the header, every piece, node and leaf entry as given, then tail.
type compactBlob struct {
	profile Profile
	inputs  []SeqHeader
	pieces  [][]byte
	output  SeqHeader
	nodes   [][]byte
	leaves  [][]byte
	tail    []byte
}

func (b compactBlob) bytes() []byte {
	out := append([]byte(BinaryMagic), BinaryKindSpliceCompact, byte(b.profile))
	out = append(out, Uvarint(uint64(len(b.inputs)))...)
	for _, h := range b.inputs {
		out = binary.BigEndian.AppendUint64(out, h.N)
		out = append(out, h.Top[:]...)
	}
	out = append(out, Uvarint(uint64(len(b.pieces)))...)
	for _, x := range b.pieces {
		out = append(out, x...)
	}
	out = binary.BigEndian.AppendUint64(out, b.output.N)
	out = append(out, b.output.Top[:]...)
	for _, list := range [][][]byte{b.nodes, b.leaves} {
		out = append(out, Uvarint(uint64(len(list)))...)
		for _, x := range list {
			out = append(out, x...)
		}
	}
	return append(out, b.tail...)
}

func cjoin(parts ...[]byte) []byte { return bytes.Join(parts, nil) }

// The entries of a compact certificate (SPEC §6.1, kind 0x03).
func cAsIs(obj []byte) []byte { return cjoin([]byte{0x00}, Uvarint(uint64(len(obj))), obj) }
func cNode(base uint64, level byte, ops ...[]byte) []byte {
	return cjoin([]byte{0x01}, Uvarint(base), []byte{level}, Uvarint(uint64(len(ops))), cjoin(ops...))
}
func cCopy(i, j uint64) []byte        { return cjoin([]byte{0x00}, Uvarint(i), Uvarint(j)) }
func cChild(h Hash, ln uint64) []byte { return cjoin([]byte{0x01}, h[:], Uvarint(ln)) }
func cLeaf(segs ...[]byte) []byte {
	return cjoin([]byte{0x01}, Uvarint(uint64(len(segs))), cjoin(segs...))
}
func cSeg(kind byte, src, a, b uint64) []byte {
	return cjoin([]byte{kind}, Uvarint(src), Uvarint(a), Uvarint(b))
}
func cRange(input, start, end uint64) []byte {
	return cjoin([]byte{0x00}, Uvarint(input), Uvarint(start), Uvarint(end))
}
func cPlain(codes []byte) []byte { return cjoin([]byte{0x01}, Uvarint(uint64(len(codes))), codes) }

// cPacked writes a piece of tag 0x02 of total codes with the given chunks (leaf bytes) as they are.
func cPacked(total uint64, chunks ...[]byte) []byte {
	out := cjoin([]byte{0x02}, Uvarint(total))
	for _, ch := range chunks {
		out = cjoin(out, Uvarint(uint64(len(ch))), ch)
	}
	return out
}

func cRepeat(x []byte, k int) [][]byte {
	out := make([][]byte, k)
	for i := range out {
		out[i] = x
	}
	return out
}

func catItems(parts ...[]Item) []Item {
	var out []Item
	for _, p := range parts {
		out = append(out, p...)
	}
	return out
}

// compactCase is a byte string written by hand: refused with ErrBinary and a text containing err,
// or, when err is "", decoded to a certificate that ok (when not nil) accepts.
type compactCase struct {
	what string
	blob []byte
	err  string
	ok   func(*Certificate) bool
}

// compactCases are the decoder's rules and boundaries, each on a byte string written by hand, with
// the base certificate the node and leaf cases edit.
func compactCases(t testing.TB) ([]compactCase, []byte) {
	t.Helper()
	leafOf := func(f Family, codes []byte) []byte {
		t.Helper()
		leaf, err := EncodeLeaf(f, codes)
		if err != nil {
			t.Fatal(err)
		}
		return leaf
	}
	nodeOf := func(level int, kids []Item) []byte {
		t.Helper()
		node, err := EncodeNode(level, kids)
		if err != nil {
			t.Fatal(err)
		}
		return node
	}
	// packed writes codes as a piece of tag 0x02 whose chunks hold sizes codes each (Lmax by default)
	packed := func(f Family, codes []byte, sizes ...int) []byte {
		t.Helper()
		lm := Seg(f).LMax
		if sizes == nil {
			for i := 0; i < len(codes); i += lm {
				sizes = append(sizes, min(lm, len(codes)-i))
			}
		}
		var chunks [][]byte
		at := 0
		for _, n := range sizes {
			chunks = append(chunks, leafOf(f, codes[at:at+n]))
			at += n
		}
		return cPacked(uint64(len(codes)), chunks...)
	}
	lmN, lmA := Seg(Nuc).LMax, Seg(AA).LMax
	dna := randomDNA(32, lmN+400)
	prot := make([]byte, lmA+1)
	text := make([]byte, lmN+1)
	for i, x := range vecStream(33, len(text)) {
		text[i] = 0x21 + x%94
		if i < len(prot) {
			prot[i] = 1 + x%20
		}
	}
	leaf0 := leafOf(Nuc, dna[:lmN]) // a leaf of Lmax codes, written as is
	lit := dna[lmN : lmN+300]       // the codes of piece 0
	var kids []Item
	for i := 0; i < GMax; i++ {
		kids = append(kids, Item{K([]byte("child"), []byte{byte(i)}), uint64(1 + i)})
	}
	node0 := nodeOf(1, kids) // a node of 64 children, written as is
	h := K([]byte("a new child"))
	emptyChild := nodeOf(1, kids[:2])
	clear(emptyChild[3+40 : 3+40+8]) // the second child's length: 0
	n4 := leafHeader(TagN4, 8, 4)    // ACGTACGT as N4, where N2R is canonical
	n4 = append(n4, 0x12, 0x48, 0x12, 0x48)
	base := compactBlob{profile: DNA, pieces: [][]byte{cPlain(lit), cRange(0, 0, 0)},
		nodes: [][]byte{cAsIs(node0)}, leaves: [][]byte{cAsIs(leaf0)}}
	withNodes := func(entries ...[]byte) []byte {
		b := base
		b.nodes = append([][]byte{cAsIs(node0)}, entries...)
		return b.bytes()
	}
	onlyNodes := func(entries ...[]byte) []byte {
		b := base
		b.nodes = entries
		return b.bytes()
	}
	withLeaves := func(entries ...[]byte) []byte {
		b := base
		b.leaves = append([][]byte{cAsIs(leaf0)}, entries...)
		return b.bytes()
	}
	onlyLeaves := func(entries ...[]byte) []byte {
		b := base
		b.leaves = entries
		return b.bytes()
	}
	certOf := func(p Profile, pieces, leaves [][]byte) []byte {
		return compactBlob{profile: p, pieces: pieces, leaves: leaves}.bytes()
	}
	nodeIs := func(i int, want []byte) func(*Certificate) bool {
		return func(c *Certificate) bool { return len(c.Nodes) > i && bytes.Equal(c.Nodes[i], want) }
	}
	leafIs := func(i int, want []byte) func(*Certificate) bool {
		return func(c *Certificate) bool { return len(c.Leaves) > i && bytes.Equal(c.Leaves[i], want) }
	}
	lettersAre := func(i int, want string) func(*Certificate) bool {
		return func(c *Certificate) bool {
			return len(c.Pieces) > i && c.Pieces[i].Literal && c.Pieces[i].Letters == want
		}
	}
	trimmed := func(b []byte, k int) []byte { return b[:len(b)-k] } // without its last k bytes
	noObjects := base
	noObjects.nodes, noObjects.leaves = nil, nil
	maxVarint := cjoin(bytes.Repeat([]byte{0xFF}, 9), []byte{0x01}) // 2^64 - 1

	cases := []compactCase{
		{"the base certificate", base.bytes(), "", func(c *Certificate) bool {
			return len(c.Pieces) == 2 && c.Pieces[0].Letters == Render(lit, DNA) && !c.Pieces[1].Literal &&
				len(c.Nodes) == 1 && bytes.Equal(c.Nodes[0], node0) && len(c.Leaves) == 1 && bytes.Equal(c.Leaves[0], leaf0)
		}},
		// derived nodes
		{"a node of all 64 children of its base", withNodes(cNode(0, 1, cCopy(0, GMax))), "", nodeIs(1, node0)},
		{"a node of copied ranges and a new child", withNodes(cNode(0, 7, cCopy(0, 10), cChild(h, 5), cCopy(20, 64))), "",
			nodeIs(1, nodeOf(7, catItems(kids[:10], []Item{{h, 5}}, kids[20:])))},
		{"a node at level 255", withNodes(cNode(0, 255, cCopy(3, 4))), "", nodeIs(1, nodeOf(255, kids[3:4]))},
		{"a node of one new child of length 2^64 - 1", withNodes(cNode(0, 1, cChild(h, 1<<64-1))), "",
			nodeIs(1, nodeOf(1, []Item{{h, 1<<64 - 1}}))},
		{"a node naming its base twice", withNodes(cNode(0, 1, cCopy(0, 1)), cNode(0, 2, cCopy(1, 2))), "", func(c *Certificate) bool {
			return nodeIs(1, nodeOf(1, kids[:1]))(c) && nodeIs(2, nodeOf(2, kids[1:2]))(c)
		}},
		{"65 children", withNodes(cNode(0, 1, cCopy(0, 64), cChild(h, 1))), "derived node: bad node shape", nil},
		{"65 children, the new one first", withNodes(cNode(0, 1, cChild(h, 1), cCopy(0, 64))), "derived node: bad node shape", nil},
		{"64,000 children in 1,000 ranges", withNodes(cNode(0, 1, cRepeat(cCopy(0, 64), 1000)...)), "derived node: bad node shape", nil},
		{"1,000 ranges of 64 children, then one outside the base (every range is checked first)",
			withNodes(cNode(0, 1, append(cRepeat(cCopy(0, 64), 1000), cCopy(0, 65))...)), "child range outside the base node", nil},
		{"a node at level 0", withNodes(cNode(0, 0, cCopy(0, 1))), "derived node: bad node shape", nil},
		{"a range past the base's children", withNodes(cNode(0, 1, cCopy(63, 65))), "child range outside the base node", nil},
		{"an empty range", withNodes(cNode(0, 1, cCopy(5, 5))), "empty or reversed child range", nil},
		{"a reversed range", withNodes(cNode(0, 1, cCopy(6, 5))), "empty or reversed child range", nil},
		{"a new child of length 0", withNodes(cNode(0, 1, cChild(h, 0))), "a node child spans at least one symbol", nil},
		{"a derived node without ops", withNodes(cNode(0, 1)), "a derived node has children", nil},
		{"an unknown node op", withNodes([]byte{0x01, 0x00, 0x01, 0x01, 0x02, 0x00, 0x00}), "unknown node op", nil},
		{"a base that is a derivation", withNodes(cNode(0, 1, cCopy(0, 1)), cNode(1, 1, cCopy(0, 1))),
			"a derived node names a missing or derived base", nil},
		{"a derivation as its own base", withNodes(cNode(1, 1, cCopy(0, 1))), "a derived node names a missing or derived base", nil},
		{"a base past the list", withNodes(cNode(2, 1, cCopy(0, 1))), "a derived node names a missing or derived base", nil},
		{"a base of index 2^64 - 1", withNodes(cjoin([]byte{0x01}, maxVarint, []byte{0x01, 0x01}, cCopy(0, 1))),
			"a derived node names a missing or derived base", nil},
		{"a base that is not a node", onlyNodes(cAsIs(leafOf(AA, []byte{1, 2, 3})), cNode(0, 1, cCopy(0, 1))), "base node: not a node", nil},
		{"a base one byte short", onlyNodes(cAsIs(node0[:len(node0)-1]), cNode(0, 1, cCopy(0, 1))), "base node: bad node encoding", nil},
		{"a base with an empty child", onlyNodes(cAsIs(emptyChild), cNode(0, 1, cCopy(0, 1))), "base node: bad node encoding: empty child", nil},
		{"an N2R leaf as a base (it starts with the node tag, at level 0)", onlyNodes(cAsIs(leafOf(Nuc, dna[:100])), cNode(0, 1, cCopy(0, 1))),
			"base node: bad node encoding", nil},
		{"a node as is that is no node and no base", withNodes(cAsIs([]byte{0x07})), "", nodeIs(1, []byte{0x07})},
		{"a node as is of 2,563 bytes", withNodes(cAsIs(bytes.Repeat([]byte{1}, MaxNodeBytes))), "",
			nodeIs(1, bytes.Repeat([]byte{1}, MaxNodeBytes))},
		{"a node as is of 2,564 bytes", withNodes(cAsIs(bytes.Repeat([]byte{1}, MaxNodeBytes+1))), "object larger than any valid object", nil},
		{"an empty node as is", withNodes(cAsIs(nil)), "objects are never empty", nil},
		{"an unknown node entry tag", withNodes([]byte{0x02, 0x01, 0x01}), "unknown object tag", nil},
		// derived leaves
		{"a leaf of Lmax codes of one leaf", withLeaves(cLeaf(cSeg(0, 0, 0, uint64(lmN)))), "", leafIs(1, leaf0)},
		{"a leaf of Lmax codes of a leaf and letters", withLeaves(cLeaf(cSeg(0, 0, 300, uint64(lmN)), cSeg(1, 0, 0, 300))), "",
			leafIs(1, leafOf(Nuc, cjoin(dna[300:lmN], lit)))},
		{"a leaf of one letter", withLeaves(cLeaf(cSeg(1, 0, 7, 8))), "", leafIs(1, leafOf(Nuc, lit[7:8]))},
		{"a leaf naming its source twice", withLeaves(cLeaf(cSeg(0, 0, 9, 10), cSeg(0, 0, 0, 3)), cLeaf(cSeg(0, 0, 5, 6))), "",
			func(c *Certificate) bool {
				return leafIs(1, leafOf(Nuc, cjoin(dna[9:10], dna[:3])))(c) && leafIs(2, leafOf(Nuc, dna[5:6]))(c)
			}},
		{"Lmax + 1 codes", withLeaves(cLeaf(cSeg(0, 0, 0, uint64(lmN)), cSeg(1, 0, 0, 1))), "derived leaf longer than Lmax", nil},
		{"Lmax + 1 codes in 16,385 segments", withLeaves(cLeaf(cRepeat(cSeg(1, 0, 0, 1), lmN+1)...)), "derived leaf longer than Lmax", nil},
		{"a segment past its leaf", withLeaves(cLeaf(cSeg(0, 0, 0, uint64(lmN)+1))), "leaf segment outside its source", nil},
		{"a segment past its letters", withLeaves(cLeaf(cSeg(1, 0, 0, 301))), "leaf segment outside its source", nil},
		{"a segment ending at 2^64 - 1", withLeaves(cjoin([]byte{0x01, 0x01, 0x00, 0x00, 0x00}, maxVarint)),
			"leaf segment outside its source", nil},
		{"an empty segment", withLeaves(cLeaf(cSeg(0, 0, 5, 5))), "bad leaf segment", nil},
		{"a reversed segment", withLeaves(cLeaf(cSeg(0, 0, 6, 5))), "bad leaf segment", nil},
		{"a segment of kind 2", withLeaves(cLeaf(cSeg(2, 0, 0, 1))), "bad leaf segment", nil},
		{"a derived leaf without segments", withLeaves(cLeaf()), "a derived leaf has segments", nil},
		{"a segment of a range piece", withLeaves(cLeaf(cSeg(1, 1, 0, 1))), "a derived leaf names a missing letters piece", nil},
		{"a segment of a missing piece", withLeaves(cLeaf(cSeg(1, 2, 0, 1))), "a derived leaf names a missing letters piece", nil},
		{"a segment of empty letters", certOf(DNA, [][]byte{cPlain(nil)}, [][]byte{cLeaf(cSeg(1, 0, 0, 1))}),
			"leaf segment outside its source", nil},
		{"a segment of empty packed letters", certOf(DNA, [][]byte{cPacked(0)}, [][]byte{cLeaf(cSeg(1, 0, 0, 1))}),
			"leaf segment outside its source", nil},
		{"a source that is a derivation", withLeaves(cLeaf(cSeg(0, 0, 0, 1)), cLeaf(cSeg(0, 1, 0, 1))),
			"a derived leaf names a missing or derived leaf", nil},
		{"a source past the list", withLeaves(cLeaf(cSeg(0, 2, 0, 1))), "a derived leaf names a missing or derived leaf", nil},
		{"a source that does not decode", onlyLeaves(cAsIs([]byte{0x01, 0x00}), cLeaf(cSeg(0, 0, 0, 1))), "source leaf: leaf too short", nil},
		{"a source that is not canonical", onlyLeaves(cAsIs(n4), cLeaf(cSeg(0, 0, 0, 1))),
			"source leaf: non-canonical: N2R is required for this segment", nil},
		{"a source of another family", onlyLeaves(cAsIs(leafOf(AA, []byte{1, 2, 3})), cLeaf(cSeg(0, 0, 0, 1))),
			"source leaf of another family", nil},
		{"a leaf as is that does not decode and is no source", withLeaves(cAsIs([]byte{0x09})), "", leafIs(1, []byte{0x09})},
		{"a leaf as is of 16,389 bytes", withLeaves(cAsIs(bytes.Repeat([]byte{4}, MaxLeafBytes))), "",
			leafIs(1, bytes.Repeat([]byte{4}, MaxLeafBytes))},
		{"a leaf as is of 16,390 bytes", withLeaves(cAsIs(bytes.Repeat([]byte{4}, MaxLeafBytes+1))), "object larger than any valid object", nil},
		{"an empty leaf as is", withLeaves(cAsIs(nil)), "objects are never empty", nil},
		{"an unknown leaf entry tag", withLeaves([]byte{0x02, 0x01, 0x01}), "unknown object tag", nil},
		{"protein: a leaf of Lmax codes", certOf(PROTEIN, [][]byte{cPlain(prot)}, [][]byte{cLeaf(cSeg(1, 0, 1, uint64(lmA)+1))}), "",
			leafIs(0, leafOf(AA, prot[1:]))},
		{"protein: Lmax + 1 codes", certOf(PROTEIN, [][]byte{cPlain(prot)}, [][]byte{cLeaf(cSeg(1, 0, 0, uint64(lmA)+1))}),
			"derived leaf longer than Lmax", nil},
		{"text: a leaf of Lmax codes", certOf(TEXT, [][]byte{cPlain(text)}, [][]byte{cLeaf(cSeg(1, 0, 0, uint64(lmN)))}), "",
			leafIs(0, leafOf(Byte, text[:lmN]))},
		{"text: Lmax + 1 codes", certOf(TEXT, [][]byte{cPlain(text)}, [][]byte{cLeaf(cSeg(1, 0, 0, uint64(lmN)+1))}),
			"derived leaf longer than Lmax", nil},
		// letters
		{"packed letters of no codes", certOf(DNA, [][]byte{cPacked(0)}, nil), "", lettersAre(0, "")},
		{"Lmax packed codes in one chunk", certOf(DNA, [][]byte{packed(Nuc, dna[:lmN])}, nil), "", lettersAre(0, Render(dna[:lmN], DNA))},
		{"Lmax + 1 packed codes in two chunks", certOf(DNA, [][]byte{packed(Nuc, dna[:lmN+1])}, nil), "", lettersAre(0, Render(dna[:lmN+1], DNA))},
		{"Lmax + 1 packed codes in one chunk", certOf(DNA, [][]byte{packed(Nuc, dna[:lmN+1], lmN+1)}, nil),
			"letters chunk: leaf longer than its family's Lmax", nil},
		{"packed codes in a short first chunk", certOf(DNA, [][]byte{packed(Nuc, dna[:lmN+1], 1, lmN)}, nil), "letters chunk of the wrong length", nil},
		{"fewer packed codes than their count", certOf(DNA, [][]byte{cPacked(5, leafOf(Nuc, dna[:4]))}, nil), "letters chunk of the wrong length", nil},
		{"more packed codes than their count", certOf(DNA, [][]byte{cPacked(3, leafOf(Nuc, dna[:4]))}, nil), "letters chunk of the wrong length", nil},
		{"an empty chunk", certOf(DNA, [][]byte{cPacked(1, leafOf(Nuc, nil))}, nil), "letters chunk of the wrong length", nil},
		{"a chunk of another family", certOf(DNA, [][]byte{cPacked(3, leafOf(AA, []byte{1, 1, 1}))}, nil), "letters of another family", nil},
		{"a chunk that is not canonical", certOf(DNA, [][]byte{cPacked(8, n4)}, nil),
			"letters chunk: non-canonical: N2R is required for this segment", nil},
		{"a chunk longer than any leaf", certOf(DNA, [][]byte{cjoin([]byte{0x02}, Uvarint(1), Uvarint(MaxLeafBytes+1), make([]byte, MaxLeafBytes+1))}, nil),
			"letters chunk larger than any leaf", nil},
		{"more packed codes than 8 per byte of the input", certOf(DNA, [][]byte{cjoin([]byte{0x02}, Uvarint(1<<40))}, nil), "letters run past the end", nil},
		{"a truncated chunk", certOf(DNA, [][]byte{cjoin([]byte{0x02}, Uvarint(4), Uvarint(200))}, nil), "truncated", nil},
		{"protein: Lmax + 1 packed codes in two chunks", certOf(PROTEIN, [][]byte{packed(AA, prot)}, nil), "", lettersAre(0, Render(prot, PROTEIN))},
		{"protein: Lmax + 1 packed codes in one chunk", certOf(PROTEIN, [][]byte{packed(AA, prot, lmA+1)}, nil),
			"letters chunk: leaf longer than its family's Lmax", nil},
		{"text: Lmax + 1 packed codes in two chunks", certOf(TEXT, [][]byte{packed(Byte, text)}, nil), "", lettersAre(0, string(text))},
		{"RNA: packed letters render U", certOf(RNA, [][]byte{packed(Nuc, []byte{8, 8, 1, 15})}, nil), "", lettersAre(0, "UUAN")},
		{"a leaf of packed letters", certOf(DNA, [][]byte{cRange(0, 0, 0), packed(Nuc, dna[:lmN+1])},
			[][]byte{cLeaf(cSeg(1, 1, uint64(lmN-5), uint64(lmN+1)))}), "", leafIs(0, leafOf(Nuc, dna[lmN-5:lmN+1]))},
		{"plain letters outside the family", certOf(DNA, [][]byte{cPlain([]byte{2, 16})}, nil), "literal code outside the profile's alphabet", nil},
		{"text: plain letters outside the family", certOf(TEXT, [][]byte{cPlain([]byte{0x20})}, nil), "literal code outside the profile's alphabet", nil},
		{"an unknown piece tag", certOf(DNA, [][]byte{{0x03, 0x00}}, nil), "unknown piece tag", nil},
		// counts, order, varints
		{"ops past the end", func() []byte {
			b := base
			b.nodes, b.leaves = [][]byte{{0x01, 0x00, 0x01, 0x01}}, nil
			return b.bytes()
		}(),
			"count runs past the end", nil},
		{"segments past the end", func() []byte { b := base; b.leaves = [][]byte{{0x01, 0x01}}; return b.bytes() }(),
			"count runs past the end", nil},
		{"nodes past the end", cjoin(trimmed(noObjects.bytes(), 2), Uvarint(100), make([]byte, 199)), "count runs past the end", nil},
		{"100 nodes in 200 bytes", cjoin(trimmed(noObjects.bytes(), 2), Uvarint(100), bytes.Repeat(cAsIs([]byte{1}), 66), []byte{0x00, 0x05}),
			"truncated", nil},
		{"leaves past the end", cjoin(trimmed(noObjects.bytes(), 1), Uvarint(3), make([]byte, 5)), "count runs past the end", nil},
		{"trailing bytes before a bad base", func() []byte {
			b := base
			b.nodes, b.tail = [][]byte{cNode(9, 1, cCopy(0, 1))}, []byte{0x00}
			return b.bytes()
		}(), "trailing bytes", nil},
		{"nodes before leaves", func() []byte {
			b := base
			b.nodes, b.leaves = [][]byte{cNode(9, 1, cCopy(0, 1))}, [][]byte{cLeaf(cSeg(0, 9, 0, 1))}
			return b.bytes()
		}(), "a derived node names a missing or derived base", nil},
		{"entries in list order", withLeaves(cLeaf(cSeg(1, 9, 0, 1)), cLeaf(cSeg(0, 9, 0, 1))), "a derived leaf names a missing letters piece", nil},
		{"a non-minimal base", withNodes([]byte{0x01, 0x80, 0x00, 0x01, 0x01, 0x00, 0x00, 0x01}), "non-minimal varint", nil},
		{"a segment end of 2^64", withLeaves(cjoin([]byte{0x01, 0x01, 0x00, 0x00, 0x00}, bytes.Repeat([]byte{0xFF}, 9), []byte{0x02})),
			"varint out of range", nil},
		{"a child range of 11 varint bytes", withNodes(cjoin([]byte{0x01, 0x00, 0x01, 0x01, 0x00}, bytes.Repeat([]byte{0x80}, 10), []byte{0x00, 0x01})),
			"overlong varint", nil},
		{"a profile byte of 0", func() []byte { b := base.bytes(); b[5] = 0; return b }(), "unknown profile", nil},
		{"a profile byte of 5", func() []byte { b := base.bytes(); b[5] = 5; return b }(), "unknown profile", nil},
	}
	return cases, base.bytes()
}

// The decoder's rules and boundaries (compactCases): what decodes gives the objects it derives, what
// is refused is refused with ErrBinary and the reference's text; then every vector's truncations,
// trailing bytes, kind and profile bytes.
func TestPropCompactStrict(t *testing.T) {
	c := newPropTally(t, "p:compact")
	defer c.done()
	cases, blob := compactCases(t)
	byWhat := map[string][]byte{}
	for _, x := range cases {
		c.vector()
		byWhat[x.what] = x.blob
		cert, err := DecodeCertificateCompact(x.blob)
		if x.err != "" {
			c.check(err != nil && errors.Is(err, ErrBinary) && strings.Contains(err.Error(), x.err), "%s: refused with %q, got %v", x.what, x.err, err)
			continue
		}
		c.check(err == nil && (x.ok == nil || x.ok(cert)), "%s: decodes to what it derives (%v)", x.what, err)
	}
	// the cause of an object that does not decode is kept
	_, err := DecodeCertificateCompact(byWhat["a chunk that is not canonical"])
	c.check(errors.Is(err, ErrBinary) && errors.Is(err, ErrLeaf), "a letters chunk that does not decode is a binary error caused by a leaf error: %v", err)
	_, err = DecodeCertificateCompact(byWhat["a node at level 0"])
	c.check(errors.Is(err, ErrBinary) && errors.Is(err, ErrNode), "a derived node that is not a node is a binary error caused by a node error: %v", err)
	// each decoder refuses the other kinds
	c.vector()
	_, err1 := DecodeCertificate(blob)
	_, err2 := DecodeProof(blob)
	relabelled := append([]byte(nil), blob...)
	relabelled[4] = BinaryKindSplice
	_, err3 := DecodeCertificateCompact(relabelled)
	c.check(err1 != nil && strings.Contains(err1.Error(), "not a gl1-seq binary splice certificate") &&
		err2 != nil && strings.Contains(err2.Error(), "not a gl1-seq binary range proof") &&
		err3 != nil && strings.Contains(err3.Error(), "not a gl1-seq compact splice certificate"),
		"each decoder refuses another kind: %v; %v; %v", err1, err2, err3)
	// the decoded certificate does not alias the byte string
	cert, err := DecodeCertificateCompact(blob)
	if err == nil {
		want := toJSON(t, cert)
		for i := range blob {
			blob[i] ^= 0xFF
		}
		c.check(bytes.Equal(toJSON(t, cert), want), "the decoded certificate does not change with the byte string it came from")
	}

	// every vector: truncations, a trailing byte, other kinds, unknown profiles
	compact, _ := compactVectors(t)
	for _, x := range compact {
		c.vector()
		good := mustHex(t, x.Hex)
		refused := func(b []byte) bool {
			_, err := DecodeBinary(b)
			return err != nil && errors.Is(err, ErrBinary)
		}
		ok := true
		for k := 0; k < len(good); k++ {
			if k < 300 || k > len(good)-300 || k%41 == 0 {
				ok = ok && refused(good[:k])
			}
		}
		c.check(ok, "%s: every truncation is refused", x.Name)
		ok = true
		for _, b := range []byte{0x00, 0x01, 0x80, 0xFF} {
			ok = ok && refused(append(append([]byte(nil), good...), b))
		}
		c.check(ok, "%s: a trailing byte is refused", x.Name)
		ok = true
		for k := 0; k < 256; k++ {
			if k == BinaryKindRange || k == BinaryKindSplice || k == BinaryKindSpliceCompact {
				continue // the empty certificate's compact and plain forms differ in the kind byte only
			}
			mod := append([]byte(nil), good...)
			mod[4] = byte(k)
			ok = ok && refused(mod)
		}
		c.check(ok, "%s: any other kind byte is refused", x.Name)
		ok = true
		for p := 0; p < 256; p++ {
			if !Profile(p).Valid() {
				mod := append([]byte(nil), good...)
				mod[5] = byte(p)
				ok = ok && refused(mod)
			}
		}
		c.check(ok, "%s: an unknown profile is refused", x.Name)
	}
}

// decodedSize is what a decoder builds for a certificate, as DecodeCertificateCompactMax counts it:
// the codes of every letters piece and the bytes of every node and leaf.
func decodedSize(c *Certificate) uint64 {
	var n uint64
	for _, p := range c.Pieces {
		if p.Literal {
			n += uint64(len(p.Letters)) // one byte per code
		}
	}
	for _, objs := range [][]HexBytes{c.Nodes, c.Leaves} {
		for _, x := range objs {
			n += uint64(len(x))
		}
	}
	return n
}

// refusedOver reports whether err is the refusal of a certificate decoding to more than max bytes.
func refusedOver(err error, max uint64) bool {
	return err != nil && errors.Is(err, ErrBinary) &&
		strings.Contains(err.Error(), fmt.Sprintf("decoded certificate larger than the bound of %d bytes", max))
}

// The caller's bound on what a compact certificate decodes to (DecodeCertificateCompactMax, the
// reference's max_bytes): the codes of a letters piece count as it is read, then every node and
// leaf, as is or derived, in list order once built; a derivation's children are counted before any
// is copied.
func TestPropCompactBound(t *testing.T) {
	c := newPropTally(t, "p:compact_bound")
	defer c.done()
	codes := randomDNA(9, Seg(Nuc).LMax)
	leaf, err := EncodeLeaf(Nuc, codes)
	if err != nil {
		t.Fatal(err)
	}
	// 300 derived leaves of one packed letters piece of 16,384 codes: about 1.2 MB from 2.8 kB
	c.vector()
	blob := compactBlob{profile: DNA, pieces: [][]byte{cPacked(uint64(len(codes)), leaf)},
		leaves: cRepeat(cLeaf(cSeg(1, 0, 0, uint64(len(codes)))), 300)}.bytes()
	cert, err := DecodeCertificateCompact(blob)
	total := uint64(len(codes)) + 300*uint64(len(leaf))
	c.check(err == nil && len(blob) < 10000 && len(cert.Leaves) == 300 && bytes.Equal(cert.Leaves[299], leaf) && decodedSize(cert) == total,
		"300 derived leaves in %d bytes decode, unbounded, to %d bytes: %v", len(blob), total, err)
	_, err = DecodeCertificateCompactMax(blob, 1_000_000)
	_, err2 := DecodeBinaryMax(blob, 1_000_000)
	c.check(refusedOver(err, 1_000_000) && refusedOver(err2, 1_000_000), "they are refused under a bound of 1,000,000 bytes: %v; %v", err, err2)
	_, err = DecodeCertificateCompactMax(blob, total)
	_, err2 = DecodeCertificateCompactMax(blob, total-1)
	c.check(err == nil && refusedOver(err2, total-1), "they decode under a bound of exactly %d bytes and are refused under one fewer: %v; %v", total, err, err2)
	// letters count as they are read, before anything after them is read; range pieces count nothing
	c.vector()
	b := compactBlob{profile: DNA, pieces: [][]byte{cPacked(uint64(len(codes)), leaf)}, tail: []byte{0x00}}.bytes()
	_, err = DecodeCertificateCompactMax(b, uint64(len(codes))-1)
	_, err2 = DecodeCertificateCompactMax(b, uint64(len(codes)))
	c.check(refusedOver(err, uint64(len(codes))-1) && err2 != nil && strings.Contains(err2.Error(), "trailing bytes"),
		"packed letters over the bound are refused before the trailing byte is: %v; %v", err, err2)
	b = compactBlob{profile: DNA, pieces: [][]byte{cPlain(codes[:100]), cRange(0, 5, 9), cPlain(codes[:100])}}.bytes()
	_, err = DecodeCertificateCompactMax(b, 199)
	_, err2 = DecodeCertificateCompactMax(b, 200)
	c.check(refusedOver(err, 199) && err2 == nil, "plain letters count, range pieces do not: %v; %v", err, err2)
	// objects count in list order once built
	c.vector()
	var kids []Item
	for i := 0; i < GMax; i++ {
		kids = append(kids, Item{K([]byte{byte(i)}), 1})
	}
	node64, err := EncodeNode(1, kids)
	if err != nil {
		t.Fatal(err)
	}
	b = compactBlob{profile: DNA, nodes: [][]byte{cAsIs(node64), cNode(9, 1, cCopy(0, 1))}}.bytes()
	_, err = DecodeCertificateCompactMax(b, 1000)
	_, err2 = DecodeCertificateCompactMax(b, 3000)
	c.check(refusedOver(err, 1000) && err2 != nil && strings.Contains(err2.Error(), "a derived node names a missing or derived base"),
		"a node as is counts before the next entry is resolved: %v; %v", err, err2)
	b = compactBlob{profile: DNA, nodes: [][]byte{cNode(1, 1, cCopy(0, GMax)), cAsIs(node64)}, leaves: [][]byte{cAsIs(leaf)}}.bytes()
	all := 2*uint64(len(node64)) + uint64(len(leaf))
	_, err = DecodeCertificateCompactMax(b, all)
	_, err2 = DecodeCertificateCompactMax(b, all-1)
	c.check(err == nil && refusedOver(err2, all-1), "a derived node, a node and a leaf as is all count (%d bytes): %v; %v", all, err, err2)
	b = compactBlob{profile: DNA, nodes: [][]byte{cNode(1, 1, cCopy(0, GMax), cChild(K(nil), 1)), cAsIs(node64)}}.bytes()
	_, err = DecodeCertificateCompactMax(b, 0)
	c.check(err != nil && strings.Contains(err.Error(), "derived node: bad node shape"), "a derivation is checked before it counts: %v", err)
	// the other kinds decode to no more than their size and take no bound
	c.vector()
	var bv struct{ Proofs, Certificates []struct{ Hex string } }
	spliceVec(t, "binary", &bv)
	ok := true
	for _, x := range append(bv.Proofs, bv.Certificates...) {
		_, err := DecodeBinaryMax(mustHex(t, x.Hex), 0)
		ok = ok && err == nil
	}
	c.check(ok, "range proofs and plain certificates decode under a bound of 0")
	// every compact vector decodes under a bound of its own decoded size, and not under one fewer
	compact, _ := compactVectors(t)
	for _, x := range compact {
		c.vector()
		data := mustHex(t, x.Hex)
		cert, err := DecodeCertificateCompact(data)
		if !c.check(err == nil, "%s: decodes: %v", x.Name, err) {
			continue
		}
		size := decodedSize(cert)
		_, err = DecodeBinaryMax(data, size)
		ok := err == nil
		if size > 0 {
			_, err2 := DecodeBinaryMax(data, size-1)
			ok = ok && refusedOver(err2, size-1)
		}
		c.check(ok, "%s: decodes under a bound of its %d bytes, and not under one fewer: %v", x.Name, size, err)
	}
	// a derived node's children are counted before any is copied: 20,000 ranges of 64 children
	c.vector()
	b = compactBlob{profile: DNA, nodes: [][]byte{cAsIs(node64), cNode(0, 1, cRepeat(cCopy(0, GMax), 20000)...)}}.bytes()
	var before, after runtime.MemStats
	runtime.GC()
	runtime.ReadMemStats(&before)
	t0 := time.Now()
	_, err = DecodeCertificateCompact(b)
	elapsed := time.Since(t0)
	runtime.ReadMemStats(&after)
	alloc := after.TotalAlloc - before.TotalAlloc // copying the 1,280,000 children would take 51 MB
	c.check(err != nil && strings.Contains(err.Error(), "derived node: bad node shape") && elapsed < 2*time.Second && alloc < 16<<20,
		"20,000 ranges of 64 children are refused before any is copied (in %v, %.1f MB allocated): %v", elapsed, float64(alloc)/(1<<20), err)
	t.Logf("20,000 ranges of 64 children (%d bytes): refused in %v, %.2f MB allocated", len(b), elapsed, float64(alloc)/(1<<20))
	b = compactBlob{profile: DNA, nodes: [][]byte{cAsIs(node64), cNode(0, 1, cCopy(0, GMax), cCopy(0, GMax), cCopy(0, GMax+1))}}.bytes()
	_, err = DecodeCertificateCompact(b)
	c.check(err != nil && strings.Contains(err.Error(), "child range outside the base node"),
		"128 children, then a range outside the base: the range is refused (every range is checked before the count): %v", err)
}

// ---------------------------------------------------------------------------- corruptions

// judgement is what became of a byte string: refused by the decoder, or decoded and judged by the
// verifier (the verdict also reached through the certificate's JSON form), or a panic.
type judgement struct {
	decodeErr, verifyErr error
	mismatch             string // a bound or the JSON form changes the outcome where it must not
	panicked             string
}

// checkBound is "" when a byte string decodes under a bound of exactly the size of what it decodes
// to, and is refused under one fewer, or "" for a refused one that a bound of 0 refuses too.
func checkBound(b []byte, decoded *Certificate) string {
	if decoded == nil {
		if _, err := DecodeBinaryMax(b, 0); err == nil {
			return "refused without a bound, decoded under a bound of 0"
		}
		return ""
	}
	size := decodedSize(decoded)
	if back, err := DecodeBinaryMax(b, size); err != nil || !reflect.DeepEqual(back, decoded) {
		return fmt.Sprintf("decoded otherwise under a bound of its own %d bytes: %v", size, err)
	}
	if size > 0 {
		if _, err := DecodeBinaryMax(b, size-1); !refusedOver(err, size-1) {
			return fmt.Sprintf("not refused under a bound of %d bytes, one fewer than its size: %v", size-1, err)
		}
	}
	return ""
}

func judgeBinary(b []byte, lim Limits) (j judgement) {
	defer func() {
		if p := recover(); p != nil {
			j.panicked = fmt.Sprintf("%v\n%s", p, debug.Stack())
		}
	}()
	obj, err := DecodeBinary(b)
	if err != nil {
		j.decodeErr = err
		j.mismatch = checkBound(b, nil)
		return
	}
	switch x := obj.(type) {
	case *RangeProof:
		_, j.verifyErr = VerifyRangeMax(x, lim.MaxSymbols)
	case *Certificate:
		if b[4] == BinaryKindSpliceCompact {
			if j.mismatch = checkBound(b, x); j.mismatch != "" {
				return
			}
		}
		_, j.verifyErr = VerifyCertificateMax(x, lim)
		raw, err := json.Marshal(x)
		if err != nil {
			j.mismatch = "the certificate has no JSON form: " + err.Error()
			return
		}
		back, err := ParseCertificate(raw)
		if err != nil {
			j.mismatch = "the JSON form does not read back: " + err.Error()
			return
		}
		_, err = VerifyCertificateMax(back, lim)
		if (err == nil) != (j.verifyErr == nil) || (err != nil && err.Error() != j.verifyErr.Error()) {
			j.mismatch = fmt.Sprintf("the JSON form gets another verdict: %v, not %v", err, j.verifyErr)
		}
	default:
		j.mismatch = fmt.Sprintf("DecodeBinary returned a %T", obj)
	}
	return
}

// corrupt returns a copy of good with one to four bytes replaced, a truncation after the kind byte,
// or one to three bytes inserted after it (the corruptions of the reference's test_compact), or
// with one to four bytes nudged (by one, or to a small value or a varint edge), which keeps more
// corrupted indices and ranges readable, so that more of them reach the derivations.
func corrupt(rng *splitmix, good []byte) []byte {
	b := append([]byte(nil), good...)
	switch m := rng.next() % 6; {
	case m < 2:
		for k := 1 + rng.next()%4; k > 0; k-- {
			b[rng.next()%uint64(len(b))] = byte(rng.next())
		}
	case m == 2:
		b = b[:5+rng.next()%uint64(len(b)-5)]
	case m == 3:
		at := 5 + rng.next()%uint64(len(b)-5)
		ins := make([]byte, 1+rng.next()%3)
		for i := range ins {
			ins[i] = byte(rng.next())
		}
		b = append(b[:at], append(ins, b[at:]...)...)
	default:
		small := []byte{0x00, 0x01, 0x02, 0x03, 0x3F, 0x40, 0x7F, 0x80, 0xFF}
		for k := 1 + rng.next()%4; k > 0; k-- {
			at := 5 + rng.next()%uint64(len(b)-5)
			switch rng.next() % 3 {
			case 0:
				b[at]++
			case 1:
				b[at]--
			default:
				b[at] = small[rng.next()%uint64(len(small))]
			}
		}
	}
	return b
}

// Random corruptions of the compact vectors: each is refused with ErrBinary (also under a decoding
// bound), or decodes to a certificate that a bound of exactly its decoded size gives back and one
// byte less refuses, that the verifier judges (under bounds) without a panic, and whose JSON form
// reads back to the same verdict. GSQ_COMPACT_MUTATIONS sets the number (default 3,000; 300 with
// -short).
func TestPropCompactMutations(t *testing.T) {
	c := newPropTally(t, "p:compact_mutations")
	defer c.done()
	compact, _ := compactVectors(t)
	var blobs [][]byte
	for _, x := range compact {
		blobs = append(blobs, mustHex(t, x.Hex))
	}
	n := 3000
	if s := os.Getenv("GSQ_COMPACT_MUTATIONS"); s != "" {
		v, err := strconv.Atoi(s)
		if err != nil {
			t.Fatalf("GSQ_COMPACT_MUTATIONS: %v", err)
		}
		n = v
	} else if testing.Short() {
		n = 300
	}
	rng := &splitmix{0x67_73_71_03}
	lim := Limits{MaxSymbols: 5_000_000, MaxSteps: 200_000}
	reasons := map[string]int{}
	var decoded, valid int
	noPanic, classified, consistent := true, true, true
	c.vector() // one case: the n corruptions
	for i := 0; i < n; i++ {
		b := corrupt(rng, blobs[rng.next()%uint64(len(blobs))])
		j := judgeBinary(b, lim)
		if j.panicked != "" {
			if noPanic {
				t.Errorf("corruption %d (%s) panics: %s", i, Hex(b), j.panicked)
			}
			noPanic = false
			continue
		}
		if j.mismatch != "" {
			consistent = false
			t.Errorf("corruption %d: %s", i, j.mismatch)
		}
		if j.decodeErr != nil {
			if !errors.Is(j.decodeErr, ErrBinary) {
				classified = false
				t.Errorf("corruption %d refused without ErrBinary: %v", i, j.decodeErr)
			}
			reasons[strings.TrimPrefix(j.decodeErr.Error(), "gsq: binary: ")]++
		} else {
			decoded++
			if j.verifyErr == nil {
				valid++
			}
		}
	}
	c.check(noPanic, "%d corruptions: no panic", n)
	c.check(classified, "%d corruptions: every refusal is a binary error", n)
	c.check(consistent, "%d corruptions: a bound of its own decoded size, and the JSON form, change nothing; one byte less refuses", n)
	keys := make([]string, 0, len(reasons))
	for k := range reasons {
		keys = append(keys, k)
	}
	sort.Slice(keys, func(a, b int) bool { return reasons[keys[a]] > reasons[keys[b]] })
	var sb strings.Builder
	for _, k := range keys {
		fmt.Fprintf(&sb, "\n  %5d  %s", reasons[k], k)
	}
	t.Logf("%d corruptions: %d refused by the decoder, %d decoded (%d of them valid); refusals:%s", n, n-decoded, decoded, valid, sb.String())
}

// FuzzDecodeBinary: any byte string is refused with ErrBinary (also under a decoding bound), or
// decodes to a range proof or a certificate that the verifiers judge without a panic; a compact
// certificate decodes the same under a bound of exactly its decoded size and is refused under one
// byte less; a decoded certificate that has a kind 0x02 form (EncodeCertificate) decodes from it to
// the same certificate. go test runs the seeds (every binary vector); go test -run '^$' -fuzz
// FuzzDecodeBinary fuzzes.
func FuzzDecodeBinary(f *testing.F) {
	var v struct {
		Proofs, Certificates, Reject, Compact []struct{ Hex string }
		CompactReject                         []struct{ Hex string } `json:"compact_reject"`
	}
	spliceVec(f, "binary", &v)
	for _, group := range [][]struct{ Hex string }{v.Proofs, v.Certificates, v.Reject, v.Compact, v.CompactReject} {
		for _, x := range group {
			f.Add(mustHex(f, x.Hex))
		}
	}
	f.Fuzz(func(t *testing.T, data []byte) {
		obj, err := DecodeBinary(data)
		if err != nil {
			if !errors.Is(err, ErrBinary) {
				t.Fatalf("refused without ErrBinary: %v", err)
			}
			if m := checkBound(data, nil); m != "" {
				t.Fatal(m)
			}
			return
		}
		switch x := obj.(type) {
		case *RangeProof:
			_, _ = VerifyRangeMax(x, 1<<16)
		case *Certificate:
			if data[4] == BinaryKindSpliceCompact {
				if m := checkBound(data, x); m != "" {
					t.Fatal(m)
				}
			}
			_, _ = VerifyCertificateMax(x, Limits{MaxSymbols: 1 << 20, MaxSteps: 1 << 14})
			if enc, err := EncodeCertificate(x); err == nil {
				back, err := DecodeCertificate(enc)
				if err != nil || !reflect.DeepEqual(back, x) {
					t.Fatalf("the kind 0x02 form of a decoded certificate decodes otherwise: %v", err)
				}
			}
		default:
			t.Fatalf("DecodeBinary returned a %T", obj)
		}
	})
}
