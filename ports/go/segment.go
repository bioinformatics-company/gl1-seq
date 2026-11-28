package gsq

import "math/bits"

// SegParams are the content-defined segmentation parameters of one family (SPEC §4).
type SegParams struct {
	Family Family
	Bits   uint   // bits per code in a k-mer integer
	K      int    // k-mer length
	LMin   int    // minimum segment length (except the last)
	LMax   int    // maximum segment length
	Tau    uint64 // anchor threshold
	Sigma  uint64 // anchor seed
	mask   uint64 // (1 << Bits*K) - 1
}

// Internal levels (sequences and record trees alike).
const (
	GMin = 4
	GMax = 64
	gTau = uint64(1) << 60 // group flag probability 1/16
)

var (
	segNuc, segAA, segByte SegParams
	gSigma                 uint64
)

func init() {
	tau3072, _ := bits.Div64(1, 0, 3072) // floor(2^64 / 3072)
	segNuc = SegParams{Nuc, 4, 16, 1024, 16384, tau3072, Seed("anchor/nuc"), ^uint64(0)}
	segAA = SegParams{AA, 5, 12, 2048, 8192, uint64(1) << 53, Seed("anchor/aa"), uint64(1)<<60 - 1}
	segByte = SegParams{Byte, 8, 8, 1024, 16384, tau3072, Seed("anchor/byte"), ^uint64(0)}
	gSigma = Seed("group")
}

// Seg returns the segmentation parameters of a family.
func Seg(f Family) SegParams {
	switch f {
	case Nuc:
		return segNuc
	case AA:
		return segAA
	case Byte:
		return segByte
	}
	panic("gsq: unknown family")
}

// GroupSeed is seed("group"), the sigma of the grouping flag.
func GroupSeed() uint64 { return gSigma }

func (p *SegParams) anchor(kmer uint64) bool { return Mix64(kmer^p.Sigma) < p.Tau }

// Anchors returns every anchor position of codes: the positions p >= k-1 with
// mix64(kmer(p) XOR sigma) < tau.
func Anchors(codes []byte, f Family) []int {
	p := Seg(f)
	var out []int
	var km uint64
	for i, c := range codes {
		km = (km<<p.Bits | uint64(c)) & p.mask
		if i >= p.K-1 && p.anchor(km) {
			out = append(out, i)
		}
	}
	return out
}

// Cuts returns the greedy segment ends (exclusive) of codes: from s, a segment ends after the
// first anchor p >= s+Lmin-1, at s+Lmax, or at n, whichever comes first. An empty sequence has
// the single cut [0].
func Cuts(codes []byte, f Family) []int {
	p := Seg(f)
	n := len(codes)
	if n == 0 {
		return []int{0}
	}
	cuts := make([]int, 0, n/(p.LMin+1)+2)
	var km uint64
	s := 0
	for i, c := range codes {
		km = (km<<p.Bits | uint64(c)) & p.mask
		if i+1-s == p.LMax || (i >= s+p.LMin-1 && p.anchor(km)) {
			cuts = append(cuts, i+1)
			s = i + 1
		}
	}
	if s < n {
		cuts = append(cuts, n)
	}
	return cuts
}

// LeafIsValid reports whether a segment satisfies the local segmentation predicate (SPEC §4):
// valid as last iff 1 <= L <= Lmax and no anchor at a relative position in [Lmin-1, L-2]; valid as
// non-last iff also L = Lmax or (L >= Lmin and position L-1 is an anchor). The empty segment is
// valid only as the lone top of an empty sequence (isLast).
func LeafIsValid(codes []byte, f Family, isLast bool) bool {
	p := Seg(f)
	L := len(codes)
	if L == 0 {
		return isLast
	}
	if L > p.LMax {
		return false
	}
	var km uint64
	endAnchor := false
	for i, c := range codes {
		km = (km<<p.Bits | uint64(c)) & p.mask
		if i >= p.LMin-1 {
			a := p.anchor(km)
			if a && i < L-1 {
				return false // an earlier cut was mandatory
			}
			if i == L-1 {
				endAnchor = a
			}
		}
	}
	if isLast {
		return true
	}
	return (L >= p.LMin && endAnchor) || L == p.LMax
}

// GroupFlag is the grouping flag of an item hash: mix64(be64(h) XOR seed("group")) < 2^60.
func GroupFlag(h Hash) bool { return Mix64(be64(&h)^gSigma) < gTau }

// GroupEnds returns the greedy group ends (exclusive) over a level's item hashes.
func GroupEnds(hashes []Hash) []int {
	var ends []int
	n := len(hashes)
	for s := 0; s < n; {
		e := min(s+GMax, n)
		for j := s + GMin - 1; j < e; j++ {
			if GroupFlag(hashes[j]) {
				e = j + 1
				break
			}
		}
		ends = append(ends, e)
		s = e
	}
	return ends
}

// NodeIsValid checks the grouping predicate of a node's children (SPEC §5).
func NodeIsValid(children []Hash, isLast bool) bool {
	m := len(children)
	if m == 0 || m > GMax {
		return false
	}
	for j := GMin - 1; j < m-1; j++ {
		if GroupFlag(children[j]) {
			return false
		}
	}
	if isLast {
		return true
	}
	return (m >= GMin && GroupFlag(children[m-1])) || m == GMax
}
