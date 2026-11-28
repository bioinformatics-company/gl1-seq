package gsq

// Canonical leaf codecs (SPEC §3). Every segment has exactly one encoding, and DecodeLeaf
// rejects every other byte string.
//
//	N2R  0x01 | L:u32 | R:u16 | track[ceil(L/4)] | R x (off:u16 | len:u16 | code:u8)
//	N4   0x02 | L:u32 | nibbles[ceil(L/2)]          (high nibble first)
//	P5   0x03 | L:u32 | 5-bit codes, MSB first, ceil(5L/8) bytes
//	B8   0x04 | L:u32 | L bytes, each 0x21..0x7E
//
// A nucleotide segment uses N2R iff 7 + ceil(L/4) + 5R <= 5 + ceil(L/2). Padding bits are zero.

const (
	TagN2R  = 0x01
	TagN4   = 0x02
	TagP5   = 0x03
	TagB8   = 0x04
	TagPage = 0x10 // record pages (records.go)
)

var to2bit = [16]byte{1: 0, 2: 1, 4: 2, 8: 3} // nuc code -> 2-bit track value (non-ACGT -> 0)
var from2bit = [4]byte{1, 2, 4, 8}            // 2-bit track value -> nuc code

var acgt = [256]bool{1: true, 2: true, 4: true, 8: true}

func isACGT(c byte) bool { return acgt[c] }

type nucRun struct {
	off, ln int
	code    byte
}

// nucRuns lists the maximal runs (off, len, code) of identical non-ACGT codes.
func nucRuns(codes []byte) []nucRun {
	var runs []nucRun
	n := len(codes)
	for i := 0; i < n; {
		for i < n && acgt[codes[i]] {
			i++
		}
		if i == n {
			break
		}
		c := codes[i]
		j := i + 1
		for j < n && codes[j] == c {
			j++
		}
		runs = append(runs, nucRun{i, j - i, c})
		i = j
	}
	return runs
}

func countNucRuns(codes []byte) int {
	r := 0
	n := len(codes)
	for i := 0; i < n; {
		for i < n && acgt[codes[i]] {
			i++
		}
		if i == n {
			break
		}
		c := codes[i]
		j := i + 1
		for j < n && codes[j] == c {
			j++
		}
		r++
		i = j
	}
	return r
}

func leafHeader(tag byte, L int, extra int) []byte {
	out := make([]byte, 5, 5+extra)
	out[0] = tag
	out[1], out[2], out[3], out[4] = byte(L>>24), byte(L>>16), byte(L>>8), byte(L)
	return out
}

// EncodeLeaf returns the canonical leaf of a segment of codes of the given family.
func EncodeLeaf(f Family, codes []byte) ([]byte, error) {
	L := len(codes)
	if uint64(L) > 0xFFFFFFFF {
		return nil, errf(ErrLeaf, "segment too long")
	}
	lo, hi := f.codeRange()
	for i, c := range codes {
		if c < lo || c > hi {
			return nil, errf(ErrLeaf, "code %d at %d is outside the %s family", c, i, f)
		}
	}
	switch f {
	case Nuc:
		runs := nucRuns(codes)
		tl := ceilDiv(L, 4)
		if 7+tl+5*len(runs) <= 5+ceilDiv(L, 2) {
			out := leafHeader(TagN2R, L, 2+tl+5*len(runs))
			out = append(out, byte(len(runs)>>8), byte(len(runs)))
			if len(runs) > 0xFFFF {
				return nil, errf(ErrLeaf, "too many runs for N2R")
			}
			track := make([]byte, tl)
			q := 0
			for ; q+4 <= L; q += 4 {
				c := codes[q : q+4 : q+4]
				track[q>>2] = to2bit[c[0]]<<6 | to2bit[c[1]]<<4 | to2bit[c[2]]<<2 | to2bit[c[3]]
			}
			for j := q; j < L; j++ {
				track[j>>2] |= to2bit[codes[j]] << (6 - 2*(j&3))
			}
			out = append(out, track...)
			for _, r := range runs {
				if r.off > 0xFFFF || r.ln > 0xFFFF {
					return nil, errf(ErrLeaf, "N2R run does not fit u16 fields")
				}
				out = append(out, byte(r.off>>8), byte(r.off), byte(r.ln>>8), byte(r.ln), r.code)
			}
			return out, nil
		}
		out := leafHeader(TagN4, L, ceilDiv(L, 2))
		data := make([]byte, ceilDiv(L, 2))
		for j, c := range codes {
			if j&1 == 0 {
				data[j>>1] = c << 4
			} else {
				data[j>>1] |= c
			}
		}
		return append(out, data...), nil
	case AA:
		out := leafHeader(TagP5, L, ceilDiv(5*L, 8))
		var acc uint32
		bits := 0
		for _, c := range codes {
			acc = acc<<5 | uint32(c)
			bits += 5
			for bits >= 8 {
				bits -= 8
				out = append(out, byte(acc>>bits))
			}
			acc &= 1<<bits - 1
		}
		if bits > 0 {
			out = append(out, byte(acc<<(8-bits)))
		}
		return out, nil
	case Byte:
		out := leafHeader(TagB8, L, L)
		return append(out, codes...), nil
	}
	return nil, errf(ErrLeaf, "unknown family %d", f)
}

// LeafHash is K(0x00 | leaf).
func LeafHash(leaf []byte) Hash { return K([]byte{DLeaf}, leaf) }

// LeafFamily returns the family a leaf tag belongs to (FamilyNone for an unknown tag).
func LeafFamily(tag byte) Family {
	switch tag {
	case TagN2R, TagN4:
		return Nuc
	case TagP5:
		return AA
	case TagB8:
		return Byte
	}
	return FamilyNone
}

// DecodeLeaf strictly decodes a canonical leaf and returns its family and codes. Any byte string
// that is not the canonical encoding of some segment is rejected, and so is a segment longer than
// its family's Lmax, which no tree can hold.
func DecodeLeaf(leaf []byte) (Family, []byte, error) {
	if len(leaf) < 5 {
		return 0, nil, errf(ErrLeaf, "leaf too short")
	}
	tag := leaf[0]
	L64 := uint64(rd32(leaf[1:5]))
	if f := LeafFamily(tag); f != FamilyNone && L64 > uint64(Seg(f).LMax) {
		return 0, nil, errf(ErrLeaf, "leaf longer than its family's Lmax") // no tree can hold it
	}
	switch tag {
	case TagN2R:
		if len(leaf) < 7 {
			return 0, nil, errf(ErrLeaf, "N2R header truncated")
		}
		R := rd16(leaf[5:7])
		tl64 := (L64 + 3) / 4
		if uint64(len(leaf)) != 7+tl64+5*uint64(R) {
			return 0, nil, errf(ErrLeaf, "N2R length mismatch")
		}
		L, tl := int(L64), int(tl64)
		track := leaf[7 : 7+tl]
		if L%4 != 0 && track[tl-1]&(1<<(2*(4-L%4))-1) != 0 {
			return 0, nil, errf(ErrLeaf, "N2R padding bits not zero")
		}
		codes := make([]byte, L)
		for j := 0; j < L; j++ {
			codes[j] = from2bit[(track[j>>2]>>(6-2*(j&3)))&3]
		}
		prevEnd, prevCode := -1, -1
		p := 7 + tl
		for k := 0; k < R; k++ {
			off := rd16(leaf[p : p+2])
			ln := rd16(leaf[p+2 : p+4])
			c := leaf[p+4]
			p += 5
			if ln == 0 || off+ln > L || c > 15 || isACGT(c) {
				return 0, nil, errf(ErrLeaf, "N2R invalid run")
			}
			if off < prevEnd || (off == prevEnd && int(c) == prevCode) {
				return 0, nil, errf(ErrLeaf, "N2R runs not sorted, disjoint and maximal")
			}
			for i := off; i < off+ln; i++ {
				if codes[i] != 1 { // placeholder bits must be 00, which decode as A (code 1)
					return 0, nil, errf(ErrLeaf, "N2R placeholder bits not zero")
				}
				codes[i] = c
			}
			prevEnd, prevCode = off+ln, int(c)
		}
		if 7+tl+5*R > 5+ceilDiv(L, 2) {
			return 0, nil, errf(ErrLeaf, "non-canonical: N4 is required for this segment")
		}
		return Nuc, codes, nil
	case TagN4:
		if uint64(len(leaf)) != 5+(L64+1)/2 {
			return 0, nil, errf(ErrLeaf, "N4 length mismatch")
		}
		L := int(L64)
		data := leaf[5:]
		if L%2 == 1 && data[len(data)-1]&0x0F != 0 {
			return 0, nil, errf(ErrLeaf, "N4 padding nibble not zero")
		}
		codes := make([]byte, L)
		for j := 0; j < L; j++ {
			if j&1 == 0 {
				codes[j] = data[j>>1] >> 4
			} else {
				codes[j] = data[j>>1] & 15
			}
		}
		R := countNucRuns(codes)
		if 7+ceilDiv(L, 4)+5*R <= 5+ceilDiv(L, 2) {
			return 0, nil, errf(ErrLeaf, "non-canonical: N2R is required for this segment")
		}
		return Nuc, codes, nil
	case TagP5:
		nb := (5*L64 + 7) / 8
		if uint64(len(leaf)) != 5+nb {
			return 0, nil, errf(ErrLeaf, "P5 length mismatch")
		}
		L := int(L64)
		data := leaf[5:]
		if rem := (5 * L) % 8; rem != 0 && data[len(data)-1]&(1<<(8-rem)-1) != 0 {
			return 0, nil, errf(ErrLeaf, "P5 padding bits not zero")
		}
		codes := make([]byte, L)
		var acc uint32
		bits, j := 0, 0
		for k := 0; k < L; k++ {
			for bits < 5 {
				acc = acc<<8 | uint32(data[j])
				j++
				bits += 8
			}
			bits -= 5
			c := byte(acc>>bits) & 31
			acc &= 1<<bits - 1
			if c > 27 {
				return 0, nil, errf(ErrLeaf, "P5 code out of range")
			}
			codes[k] = c
		}
		return AA, codes, nil
	case TagB8:
		if uint64(len(leaf)) != 5+L64 {
			return 0, nil, errf(ErrLeaf, "B8 length mismatch")
		}
		data := leaf[5:]
		for _, b := range data {
			if b < 0x21 || b > 0x7E {
				return 0, nil, errf(ErrLeaf, "B8 byte out of range")
			}
		}
		codes := make([]byte, len(data))
		copy(codes, data)
		return Byte, codes, nil
	}
	return 0, nil, errf(ErrLeaf, "unknown leaf tag 0x%02x", tag)
}

// LeafLength returns the symbol count L recorded in a leaf header (0 if the leaf is too short).
func LeafLength(leaf []byte) uint32 {
	if len(leaf) < 5 {
		return 0
	}
	return rd32(leaf[1:5])
}

// LeafSymbol returns code i of a leaf by random access, without decoding the whole leaf. The
// leaf is assumed valid; out-of-range reads are reported as errors instead of panics.
func LeafSymbol(leaf []byte, i int) (byte, error) {
	if len(leaf) < 5 {
		return 0, errf(ErrLeaf, "leaf too short")
	}
	L := int(rd32(leaf[1:5]))
	if i < 0 || i >= L {
		return 0, errf(ErrLeaf, "symbol index %d out of range", i)
	}
	at := func(k int) (byte, error) {
		if k >= len(leaf) {
			return 0, errf(ErrLeaf, "leaf truncated")
		}
		return leaf[k], nil
	}
	switch leaf[0] {
	case TagN2R:
		if len(leaf) < 7 {
			return 0, errf(ErrLeaf, "leaf truncated")
		}
		R := rd16(leaf[5:7])
		base := 7 + ceilDiv(L, 4)
		if len(leaf) < base+5*R {
			return 0, errf(ErrLeaf, "leaf truncated")
		}
		lo, hi := 0, R
		for lo < hi {
			mid := (lo + hi) / 2
			if rd16(leaf[base+5*mid:]) <= i {
				lo = mid + 1
			} else {
				hi = mid
			}
		}
		if lo > 0 {
			p := base + 5*(lo-1)
			if i < rd16(leaf[p:])+rd16(leaf[p+2:]) {
				return leaf[p+4], nil
			}
		}
		b, err := at(7 + i>>2)
		return from2bit[(b>>(6-2*(i&3)))&3], err
	case TagN4:
		b, err := at(5 + i>>1)
		if i&1 == 0 {
			return b >> 4, err
		}
		return b & 15, err
	case TagP5:
		bit := 5 * i
		b0, err := at(5 + bit>>3)
		if err != nil {
			return 0, err
		}
		var b1 byte
		if 6+bit>>3 < len(leaf) {
			b1 = leaf[6+bit>>3]
		}
		w := int(b0)<<8 | int(b1)
		return byte(w>>(11-(bit&7))) & 31, nil
	case TagB8:
		return at(5 + i)
	}
	return 0, errf(ErrLeaf, "unknown leaf tag 0x%02x", leaf[0])
}
