package gsq

import (
	"bytes"
	"sort"
)

// Edit replaces base[Pos : Pos+Del] by the codes Ins.
type Edit struct {
	Pos int
	Del int
	Ins []byte
}

func (e Edit) noop() bool { return e.Del == 0 && len(e.Ins) == 0 }

// Canonicalize returns the canonical edit script of edits (SPEC §8): no-ops dropped, sorted by
// (pos, del) (stably), touching edits merged and overlapping edits rejected. With baseLen >= 0
// every edit must lie inside the base.
func Canonicalize(edits []Edit, baseLen int) ([]Edit, error) {
	es := make([]Edit, 0, len(edits))
	for _, e := range edits {
		if !e.noop() {
			es = append(es, e)
		}
	}
	sort.SliceStable(es, func(i, j int) bool {
		if es[i].Pos != es[j].Pos {
			return es[i].Pos < es[j].Pos
		}
		return es[i].Del < es[j].Del
	})
	out := make([]Edit, 0, len(es))
	for _, e := range es {
		if e.Pos < 0 || e.Del < 0 || (baseLen >= 0 && e.Pos+e.Del > baseLen) {
			return nil, errf(ErrDelta, "edit out of range")
		}
		if n := len(out); n > 0 && e.Pos <= out[n-1].Pos+out[n-1].Del {
			p := out[n-1]
			if e.Pos < p.Pos+p.Del {
				return nil, errf(ErrDelta, "overlapping edits at %d and %d", p.Pos, e.Pos)
			}
			ins := make([]byte, 0, len(p.Ins)+len(e.Ins))
			ins = append(append(ins, p.Ins...), e.Ins...)
			out[n-1] = Edit{p.Pos, p.Del + e.Del, ins} // touching: merge
		} else {
			out = append(out, e)
		}
	}
	return out, nil
}

// IsCanonical reports whether edits already are a canonical script: no no-op, and every edit
// starts after the end of the previous one.
func IsCanonical(edits []Edit) bool {
	for k, e := range edits {
		if e.noop() || e.Pos < 0 || e.Del < 0 {
			return false
		}
		if k > 0 && e.Pos <= edits[k-1].Pos+edits[k-1].Del {
			return false
		}
	}
	return true
}

// Apply returns base with the edits applied (the script is canonicalized against len(base)).
func Apply(base []byte, edits []Edit) ([]byte, error) {
	es, err := Canonicalize(edits, len(base))
	if err != nil {
		return nil, err
	}
	n := len(base)
	for _, e := range es {
		n += len(e.Ins) - e.Del
	}
	out := make([]byte, 0, n)
	last := 0
	for _, e := range es {
		out = append(out, base[last:e.Pos]...)
		out = append(out, e.Ins...)
		last = e.Pos + e.Del
	}
	return append(out, base[last:]...), nil
}

// ResultLength is len(base) after a script: baseLen + sum(|ins| - del).
func ResultLength(baseLen int, edits []Edit) int {
	for _, e := range edits {
		baseLen += len(e.Ins) - e.Del
	}
	return baseLen
}

// ---------------------------------------------------------------------------- normalization

func allSame(b []byte) bool {
	for _, c := range b {
		if c != b[0] {
			return false
		}
	}
	return true
}

// runStart is the start of the run of code c that ends at pos, not before lo.
func runStart(base []byte, pos int, c byte, lo int) int {
	for pos > lo && base[pos-1] == c {
		pos--
	}
	return pos
}

// NormalizeEdit trims the common suffix and prefix of the deleted and inserted codes, then
// left-aligns a pure insertion or deletion inside a repeat (the VCF convention), never moving left
// of lo (SPEC §8.2, informative).
func NormalizeEdit(base []byte, e Edit, lo int) (Edit, error) {
	if e.Pos < 0 || e.Del < 0 || e.Pos+e.Del > len(base) {
		return Edit{}, errf(ErrDelta, "edit out of range")
	}
	ref := base[e.Pos : e.Pos+e.Del]
	alt := e.Ins
	pos := e.Pos
	for len(ref) > 0 && len(alt) > 0 && ref[len(ref)-1] == alt[len(alt)-1] {
		ref, alt = ref[:len(ref)-1], alt[:len(alt)-1]
	}
	for len(ref) > 0 && len(alt) > 0 && ref[0] == alt[0] {
		ref, alt, pos = ref[1:], alt[1:], pos+1
	}
	out := append([]byte(nil), alt...)
	switch {
	case len(ref) == 0 && len(alt) > 0: // insertion: rotate left while the last inserted code repeats
		if allSame(out) {
			if pos > lo {
				pos = runStart(base, pos, out[0], lo)
			}
		} else {
			for pos > lo && base[pos-1] == out[len(out)-1] {
				copy(out[1:], out[:len(out)-1])
				out[0] = base[pos-1]
				pos--
			}
		}
	case len(ref) > 0 && len(alt) == 0: // deletion
		d := len(ref)
		if allSame(ref) {
			if pos > lo {
				pos = runStart(base, pos, ref[0], lo)
			}
		} else {
			for pos > lo && base[pos-1] == base[pos+d-1] {
				pos--
			}
		}
	}
	return Edit{pos, len(ref), out}, nil
}

// NormalizeEdits normalizes every edit of a script; an edit never slides into (or next to) the
// previous one.
func NormalizeEdits(base []byte, edits []Edit) ([]Edit, error) {
	es, err := Canonicalize(edits, len(base))
	if err != nil {
		return nil, err
	}
	var out []Edit
	for _, e := range es {
		lo := 0
		if n := len(out); n > 0 {
			lo = out[n-1].Pos + out[n-1].Del + 1
		}
		ne, err := NormalizeEdit(base, e, min(lo, e.Pos))
		if err != nil {
			return nil, err
		}
		if !ne.noop() {
			out = append(out, ne)
		}
	}
	return Canonicalize(out, len(base))
}

// ---------------------------------------------------------------------------- varints

// Uvarint is the minimal unsigned LEB128 encoding of x.
func Uvarint(x uint64) []byte {
	var out []byte
	for {
		b := byte(x & 0x7F)
		x >>= 7
		if x != 0 {
			out = append(out, b|0x80)
		} else {
			return append(out, b)
		}
	}
}

// ReadUvarint strictly reads a minimal LEB128 value (at most 10 bytes, < 2^64) at b[i:] and
// returns it with the index after it.
func ReadUvarint(b []byte, i int) (uint64, int, error) {
	var v uint64
	for k := 0; k < 10; k++ {
		if i+k >= len(b) {
			return 0, 0, errf(ErrDelta, "truncated varint")
		}
		c := b[i+k]
		if k == 9 && c&0x7F > 1 {
			return 0, 0, errf(ErrDelta, "varint out of range")
		}
		v |= uint64(c&0x7F) << (7 * k)
		if c < 0x80 {
			if k > 0 && c == 0 {
				return 0, 0, errf(ErrDelta, "non-minimal varint")
			}
			return v, i + k + 1, nil
		}
	}
	return 0, 0, errf(ErrDelta, "varint too long")
}

// Zigzag maps a signed shift to an unsigned integer: 2s for s >= 0, -2s-1 for s < 0.
func Zigzag(s int64) uint64 { return uint64(s<<1) ^ uint64(s>>63) }

// Unzigzag inverts Zigzag.
func Unzigzag(v uint64) int64 { return int64(v>>1) ^ -int64(v&1) }

// ---------------------------------------------------------------------------- delta records
//
//	record = pos:u40 | uvarint(del) | zvarint(shift_before) | tag:u8 | payload
//	  tag 0..127  that many inserted codes follow, one byte each (0 = pure deletion)
//	  tag 128     a canonical leaf of the inserted codes follows (128..4000 codes)
//	  tag 129     the 32-byte id of a registered sequence follows, inserted whole (> 4000 codes)

const (
	RawMax  = 127
	LeafMax = 4000
	PosMax  = uint64(1) << 40
	TagLeaf = 128
	TagRef  = 129
)

// Resolver returns the family and codes of a registered sequence, for by-reference insertions.
type Resolver func(id Hash) (Family, []byte, error)

// EncodeDeltaRecord builds one record.
func EncodeDeltaRecord(pos uint64, del uint64, shift int64, tag byte, payload []byte) ([]byte, error) {
	if pos >= PosMax {
		return nil, errf(ErrDelta, "position out of range")
	}
	out := []byte{byte(pos >> 32), byte(pos >> 24), byte(pos >> 16), byte(pos >> 8), byte(pos)}
	out = append(out, Uvarint(del)...)
	out = append(out, Uvarint(Zigzag(shift))...)
	out = append(out, tag)
	return append(out, payload...), nil
}

// DeltaRecord is a parsed delta record.
type DeltaRecord struct {
	Pos   uint64
	Del   uint64
	Shift int64 // shift_before
	Ins   []byte
}

// DecodeDeltaRecord strictly parses one record. With fam != FamilyNone, raw codes must belong to
// the family's alphabet and an inline leaf or a referenced sequence must be of that family.
// resolve is needed only for by-reference records.
func DecodeDeltaRecord(r []byte, fam Family, resolve Resolver) (*DeltaRecord, error) {
	if len(r) < 8 {
		return nil, errf(ErrDelta, "short delta record")
	}
	pos := uint64(r[0])<<32 | uint64(r[1])<<24 | uint64(r[2])<<16 | uint64(r[3])<<8 | uint64(r[4])
	dl, i, err := ReadUvarint(r, 5)
	if err != nil {
		return nil, err
	}
	z, i, err := ReadUvarint(r, i)
	if err != nil {
		return nil, err
	}
	if i >= len(r) {
		return nil, errf(ErrDelta, "missing tag")
	}
	tag := r[i]
	body := r[i+1:]
	var ins []byte
	switch {
	case tag <= RawMax:
		if len(body) != int(tag) {
			return nil, errf(ErrDelta, "raw insertion length")
		}
		if fam != FamilyNone {
			lo, hi := fam.codeRange()
			for _, c := range body {
				if c < lo || c > hi {
					return nil, errf(ErrDelta, "inserted code outside the alphabet")
				}
			}
		}
		ins = append([]byte(nil), body...)
	case tag == TagLeaf:
		lf, codes, err := DecodeLeaf(body)
		if err != nil {
			return nil, wrapf(ErrDelta, err, "non-canonical insertion leaf")
		}
		if len(codes) <= RawMax || len(codes) > LeafMax || (fam != FamilyNone && lf != fam) {
			return nil, errf(ErrDelta, "insertion leaf length or family")
		}
		ins = codes
	case tag == TagRef:
		if len(body) != 32 {
			return nil, errf(ErrDelta, "bad by-reference record")
		}
		if resolve == nil {
			return nil, errf(ErrDelta, "by-reference insertion needs a resolver")
		}
		var id Hash
		copy(id[:], body)
		rf, codes, err := resolve(id)
		if err != nil {
			return nil, err
		}
		if fam != FamilyNone && rf != FamilyNone && rf != fam {
			return nil, errf(ErrDelta, "by-reference insertion of another family")
		}
		if len(codes) <= LeafMax {
			return nil, errf(ErrDelta, "by-reference insertion must be longer than 4000 codes")
		}
		ins = codes
	default:
		return nil, errf(ErrDelta, "unknown insertion tag")
	}
	return &DeltaRecord{pos, dl, Unzigzag(z), ins}, nil
}

// ToRecords encodes a script (canonicalized first) as delta records. byRef registers an
// insertion longer than 4000 codes and returns its sequence id.
func ToRecords(edits []Edit, fam Family, byRef func(ins []byte) (Hash, error)) ([][]byte, error) {
	es, err := Canonicalize(edits, -1)
	if err != nil {
		return nil, err
	}
	recs := make([][]byte, 0, len(es))
	var shift int64
	for _, e := range es {
		n := len(e.Ins)
		var tag byte
		var payload []byte
		switch {
		case n <= RawMax:
			tag, payload = byte(n), e.Ins
		case n <= LeafMax:
			tag = TagLeaf
			if payload, err = EncodeLeaf(fam, e.Ins); err != nil {
				return nil, err
			}
		default:
			if byRef == nil {
				return nil, errf(ErrDelta, "insertion longer than 4000 codes: register it and pass byRef")
			}
			id, err := byRef(e.Ins)
			if err != nil {
				return nil, err
			}
			tag, payload = TagRef, id[:]
		}
		r, err := EncodeDeltaRecord(uint64(e.Pos), uint64(e.Del), shift, tag, payload)
		if err != nil {
			return nil, err
		}
		recs = append(recs, r)
		shift += int64(n) - int64(e.Del)
	}
	return recs, nil
}

// FromRecords decodes delta records into a script, checking every record, the running shift and
// that the script is canonical.
func FromRecords(records [][]byte, resolve Resolver, fam Family) ([]Edit, error) {
	out := make([]Edit, 0, len(records))
	var shift int64
	for _, r := range records {
		d, err := DecodeDeltaRecord(r, fam, resolve)
		if err != nil {
			return nil, err
		}
		if d.Shift != shift {
			return nil, errf(ErrDelta, "inconsistent shift_before")
		}
		if d.Del > uint64(int(^uint(0)>>1)) {
			return nil, errf(ErrDelta, "deletion too long")
		}
		out = append(out, Edit{int(d.Pos), int(d.Del), d.Ins})
		shift += int64(len(d.Ins)) - int64(d.Del)
	}
	if !IsCanonical(out) {
		return nil, errf(ErrDelta, "delta records are not canonical")
	}
	return out, nil
}

// BuildDelta is the DELTA record tree of a script.
func BuildDelta(edits []Edit, fam Family, byRef func(ins []byte) (Hash, error)) (*RTree, error) {
	recs, err := ToRecords(edits, fam, byRef)
	if err != nil {
		return nil, err
	}
	return BuildRTree(KindDelta, recs, true)
}

// ---------------------------------------------------------------------------- liftover

// Lifter maps coordinates through a canonical edit script (SPEC §10.3).
type Lifter struct {
	edits  []Edit
	starts []int
	shift  []int // shift[k] = sum over edits[:k] of |ins| - del
}

// NewLifter canonicalizes edits and prepares the mapping.
func NewLifter(edits []Edit) (*Lifter, error) {
	es, err := Canonicalize(edits, -1)
	if err != nil {
		return nil, err
	}
	l := &Lifter{edits: es, starts: make([]int, len(es)), shift: make([]int, len(es)+1)}
	for k, e := range es {
		l.starts[k] = e.Pos
		l.shift[k+1] = l.shift[k] + len(e.Ins) - e.Del
	}
	return l, nil
}

func (l *Lifter) bisectRight(x int) int {
	return sort.Search(len(l.starts), func(i int) bool { return l.starts[i] > x })
}
func (l *Lifter) bisectLeft(x int) int {
	return sort.Search(len(l.starts), func(i int) bool { return l.starts[i] >= x })
}

// Point returns the new coordinate of base symbol x, or false if x was deleted or replaced.
func (l *Lifter) Point(x int) (int, bool) {
	k := l.bisectRight(x)
	if k > 0 && x < l.edits[k-1].Pos+l.edits[k-1].Del {
		return 0, false
	}
	return x + l.shift[k], true
}

// touching lists the edits that change the interior of [start, end) (insertions exactly at a
// boundary do not).
func (l *Lifter) touching(start, end int) []int {
	lo, hi := l.bisectLeft(start), l.bisectLeft(end)
	var out []int
	if lo > 0 && l.edits[lo-1].Pos+l.edits[lo-1].Del > start {
		out = append(out, lo-1)
	}
	for i := lo; i < hi; i++ {
		if e := l.edits[i]; !(e.Pos == start && e.Del == 0) {
			out = append(out, i)
		}
	}
	return out
}

func (l *Lifter) left(x int) int {
	k := l.bisectRight(x)
	if k > 0 && l.edits[k-1].Pos < x && x < l.edits[k-1].Pos+l.edits[k-1].Del {
		return l.edits[k-1].Pos + l.shift[k-1] // inside an edit: include it
	}
	kk := l.bisectLeft(x)
	y := x + l.shift[kk]
	if kk < len(l.edits) && l.edits[kk].Pos == x && l.edits[kk].Del == 0 {
		y += len(l.edits[kk].Ins) // boundary insertion: exclude
	}
	return y
}

func (l *Lifter) right(x int) int {
	k := l.bisectRight(x)
	if k > 0 && l.edits[k-1].Pos < x && x < l.edits[k-1].Pos+l.edits[k-1].Del {
		e := l.edits[k-1]
		return e.Pos + l.shift[k-1] + len(e.Ins)
	}
	return x + l.shift[l.bisectLeft(x)]
}

// Interval maps base interval [start, end). Strict: no image if any edit changes its interior.
// Loose: the image of the interval, edited material inside it included; an interval entirely
// deleted has no image.
func (l *Lifter) Interval(start, end int, strict bool) (int, int, bool) {
	if end <= start || (strict && len(l.touching(start, end)) > 0) {
		return 0, 0, false
	}
	ns, ne := l.left(start), l.right(end)
	if ne > ns {
		return ns, ne, true
	}
	return 0, 0, false
}

// LiftRuns lifts soft-mask runs through a script (loose mode) and merges them, as an edited
// masked sequence carries its mask (SPEC §8.3).
func LiftRuns(runs []Run, edits []Edit) ([]Run, error) {
	lf, err := NewLifter(edits)
	if err != nil {
		return nil, err
	}
	var out []Run
	for _, r := range runs {
		if a, b, ok := lf.Interval(r.Start, r.Start+r.Len, false); ok {
			out = append(out, Run{a, b - a})
		}
	}
	return MergeRuns(out), nil
}

// MapPosition maps a result coordinate y of a canonical script to the base ("base", x) or to an
// insertion (edit index, offset).
func MapPosition(edits []Edit, y int) (inBase bool, x int, edit int, offset int) {
	shift := 0
	for k, e := range edits {
		startB := e.Pos + shift
		if y < startB {
			return true, y - shift, -1, 0
		}
		if y < startB+len(e.Ins) {
			return false, 0, k, y - startB
		}
		shift += len(e.Ins) - e.Del
	}
	return true, y - shift, -1, 0
}

func editsEqual(a, b []Edit) bool {
	if len(a) != len(b) {
		return false
	}
	for i := range a {
		if a[i].Pos != b[i].Pos || a[i].Del != b[i].Del || !bytes.Equal(a[i].Ins, b[i].Ins) {
			return false
		}
	}
	return true
}
