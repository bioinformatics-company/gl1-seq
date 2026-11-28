package gsq

import (
	"bytes"
	"encoding/json"
	"fmt"
	"sort"
	"strconv"
	"strings"
)

// Record trees (SPEC §7): ordered lists of records under the same internal nodes as sequences,
// with pages as leaves.
//
//	page     = 0x10 | count:u16 | count x (len:u16 | record)     page hash = K(0x00 | page)
//	rtree id = K(0x03 | kind:u8 | 0x03 | count:u64 | top:32)

const (
	RMin      = 4
	RMax      = 64
	BCap      = 8192
	MaxRecord = 4096
	pTau      = uint64(1) << 60
)

// Record-tree kinds.
const (
	KindAssembly = 1
	KindMap      = 2
	KindSet      = 3
	KindMask     = 4
	KindDelta    = 5
	KindList     = 6
)

// KindNames maps each kind to its name.
var KindNames = map[int]string{KindAssembly: "assembly", KindMap: "map", KindSet: "set",
	KindMask: "mask", KindDelta: "delta", KindList: "list"}

// SortedKind reports whether records of a kind must be strictly ascending by sort key.
func SortedKind(kind int) bool { return kind == KindMap || kind == KindSet || kind == KindDelta }

var pSigma = Seed("page")

// RecordFlag is the page-boundary flag of a record: mix64(be64(K(0x07 | r)) XOR seed("page")) < 2^60.
func RecordFlag(rec []byte) bool {
	h := K([]byte{DRecFlag}, rec)
	return Mix64(be64(&h)^pSigma) < pTau
}

// PageNextEnd returns the end (exclusive) of the page that starts at record s.
func PageNextEnd(records [][]byte, s int) int {
	tot := 0
	for i := s; i < len(records); i++ {
		tot += len(records[i])
		j := i - s
		if (j >= RMin-1 && RecordFlag(records[i])) || j+1 == RMax || tot >= BCap {
			return i + 1
		}
	}
	return len(records)
}

// PageEnds returns the page ends (exclusive) of a record list (empty for an empty list).
func PageEnds(records [][]byte) []int {
	var ends []int
	for s := 0; s < len(records); {
		s = PageNextEnd(records, s)
		ends = append(ends, s)
	}
	return ends
}

// PageIsValid checks the page cut rule locally (mirrors LeafIsValid).
func PageIsValid(records [][]byte, isLast bool) bool {
	m := len(records)
	if m == 0 {
		return isLast
	}
	tot := 0
	for j, r := range records {
		if len(r) > MaxRecord {
			return false
		}
		tot += len(r)
		cut := (j >= RMin-1 && RecordFlag(r)) || j+1 == RMax || tot >= BCap
		if cut && j < m-1 {
			return false
		}
		if j == m-1 {
			return isLast || cut
		}
	}
	return true
}

// EncodePage returns 0x10 | count:u16 | count x (len:u16 | record).
func EncodePage(records [][]byte) ([]byte, error) {
	if len(records) > 0xFFFF {
		return nil, errf(ErrRecord, "too many records for one page")
	}
	n := 3
	for _, r := range records {
		if len(r) > MaxRecord {
			return nil, errf(ErrRecord, "record too large")
		}
		n += 2 + len(r)
	}
	out := make([]byte, 0, n)
	out = append(out, TagPage, byte(len(records)>>8), byte(len(records)))
	for _, r := range records {
		out = append(out, byte(len(r)>>8), byte(len(r)))
		out = append(out, r...)
	}
	return out, nil
}

// DecodePage parses a page strictly: at most R_MAX records of at most 4096 bytes, no trailing
// bytes.
func DecodePage(page []byte) ([][]byte, error) {
	if len(page) < 3 || page[0] != TagPage {
		return nil, errf(ErrRecord, "not a page")
	}
	m := rd16(page[1:3])
	if m > RMax {
		return nil, errf(ErrRecord, "a page holds at most R_MAX records")
	}
	out := make([][]byte, 0, m)
	p := 3
	for k := 0; k < m; k++ {
		if p+2 > len(page) {
			return nil, errf(ErrRecord, "bad page")
		}
		ln := rd16(page[p : p+2])
		if ln > MaxRecord || p+2+ln > len(page) {
			return nil, errf(ErrRecord, "bad page")
		}
		out = append(out, page[p+2:p+2+ln])
		p += 2 + ln
	}
	if p != len(page) {
		return nil, errf(ErrRecord, "trailing bytes in page")
	}
	return out, nil
}

// PageHash is K(0x00 | page).
func PageHash(page []byte) Hash { return K([]byte{DLeaf}, page) }

// RTreeID is K(0x03 | kind:u8 | 0x03 | count:u64 | top:32).
func RTreeID(kind int, count uint64, top Hash) Hash {
	return K([]byte{DRTree, byte(kind), SpecVersion}, u64be(count), top[:])
}

// SortKey is the first 32 bytes of a record, right-padded with zeros (an EVM uint256).
func SortKey(rec []byte) [32]byte {
	var k [32]byte
	copy(k[:], rec)
	return k
}

// CheckRecords applies the kind rules the reference checks when building a tree: strict order for
// sorted kinds, well-formed MASK records, 32-byte SET records, and well-formed ASSEMBLY records
// with distinct member names (SPEC §7: a name must resolve to one record).
func CheckRecords(kind int, records [][]byte) error {
	if kind == KindAssembly && len(records) > 0 {
		names := make([]string, len(records))
		count := map[string]int{}
		for i, r := range records {
			name, _, _, _, err := ParseAssemblyRecord(r)
			if err != nil {
				return err
			}
			names[i] = name
			count[name]++
		}
		for _, name := range names { // the first name, in record order, that repeats
			if count[name] > 1 {
				return errf(ErrRecord, "assembly member names must be unique (%s repeats)", pyRepr(name))
			}
		}
	}
	if SortedKind(kind) {
		for i := 1; i < len(records); i++ {
			a, b := SortKey(records[i-1]), SortKey(records[i])
			if bytes.Compare(a[:], b[:]) >= 0 {
				return errf(ErrRecord, "records of a sorted kind must be strictly ascending")
			}
		}
	}
	if kind == KindMask {
		for _, r := range records {
			if _, err := ParseMaskRecord(r, -1); err != nil {
				return err
			}
		}
	}
	if kind == KindSet {
		for _, r := range records {
			if len(r) != 32 {
				return errf(ErrRecord, "set records are 32-byte ids")
			}
		}
	}
	return nil
}

// RTree is the canonical tree of a record list.
type RTree struct {
	Kind     int
	Count    uint64
	PageEnds []int
	Levels   [][]Item
	Objects  map[Hash][]byte
	Records  [][]byte
}

// Top is the hash of the single item of the highest level.
func (t *RTree) Top() Hash { return t.Levels[len(t.Levels)-1][0].Hash }

// ID is the record-tree id.
func (t *RTree) ID() Hash { return RTreeID(t.Kind, t.Count, t.Top()) }

// Depth is the number of internal levels.
func (t *RTree) Depth() int { return len(t.Levels) - 1 }

// Pages returns the page preimages in order.
func (t *RTree) Pages() [][]byte {
	out := make([][]byte, len(t.Levels[0]))
	for i, it := range t.Levels[0] {
		out[i] = t.Objects[it.Hash]
	}
	return out
}

// Nodes returns the node preimages level by level, left to right.
func (t *RTree) Nodes() [][]byte {
	var out [][]byte
	for _, lvl := range t.Levels[1:] {
		for _, it := range lvl {
			out = append(out, t.Objects[it.Hash])
		}
	}
	return out
}

// BuildRTree returns the canonical record tree of a kind and record list. With check, the kind
// rules of CheckRecords are enforced first.
func BuildRTree(kind int, records [][]byte, check bool) (*RTree, error) {
	if kind < 0 || kind > 255 {
		return nil, errf(ErrRecord, "kind out of range")
	}
	if check {
		if err := CheckRecords(kind, records); err != nil {
			return nil, err
		}
	}
	ends := PageEnds(records)
	if len(records) == 0 {
		ends = []int{0}
	}
	objects := map[Hash][]byte{}
	pages := make([]Item, 0, len(ends))
	s := 0
	for _, e := range ends {
		page, err := EncodePage(records[s:e])
		if err != nil {
			return nil, err
		}
		h := PageHash(page)
		objects[h] = page
		pages = append(pages, Item{h, uint64(e - s)})
		s = e
	}
	levels, err := BuildLevels(pages, objects, 0)
	if err != nil {
		return nil, err
	}
	recs := make([][]byte, len(records))
	copy(recs, records)
	return &RTree{kind, uint64(len(records)), PageEnds(records), levels, objects, recs}, nil
}

// RecordProof is the inclusion proof of one record (gl1seq.records.prove_index).
type RecordProof struct {
	Gsq        int        `json:"gsq"`
	Kind       string     `json:"kind"`
	RTree      Hash       `json:"rtree"`
	RKind      int        `json:"rkind"`
	Count      uint64     `json:"count"`
	Top        Hash       `json:"top"`
	Index      uint64     `json:"index"`
	Nodes      []HexBytes `json:"nodes"`
	Page       HexBytes   `json:"page"`
	PageOffset uint64     `json:"page_offset"`
}

// UnmarshalJSON reads a record proof as gl1seq.records.verify_index reads it: hex strings with
// their "0x" (top and rtree of 32 bytes), rkind (1 to 255), count and index as JSON integers;
// "gsq", "kind" and "page_offset", which verification does not read, are kept when well formed.
func (p *RecordProof) UnmarshalJSON(data []byte) error {
	f, err := readFields(data)
	if err != nil {
		return err
	}
	hex0x := func(raw json.RawMessage, what string) ([]byte, error) {
		var s string
		if raw == nil || isNull(raw) || json.Unmarshal(raw, &s) != nil || !strings.HasPrefix(s, "0x") {
			return nil, fmt.Errorf("%s: malformed hex string", what)
		}
		b, err := ParseHex(s)
		if err != nil {
			return nil, fmt.Errorf("%s: malformed hex string", what)
		}
		return b, nil
	}
	integer := func(key string) (uint64, error) {
		raw, err := f.req(key)
		if err != nil {
			return 0, err
		}
		t := string(bytes.TrimSpace(raw))
		x, err := strconv.ParseUint(t, 10, 64)
		if err != nil {
			return 0, fmt.Errorf("%s is an integer below 2^64", key)
		}
		return x, nil
	}
	out := RecordProof{Gsq: lenientInt(f["gsq"]), Kind: lenientString(f["kind"])}
	for _, x := range []struct {
		key string
		dst *Hash
	}{{"top", &out.Top}, {"rtree", &out.RTree}} {
		b, err := hex0x(f[x.key], x.key)
		if err != nil {
			return err
		}
		if len(b) != 32 {
			return fmt.Errorf("%s: a hash has 32 bytes", x.key)
		}
		copy(x.dst[:], b)
	}
	kind, err := integer("rkind")
	if err != nil || kind < 1 || kind > 255 {
		return fmt.Errorf("rkind and count are integers (u8, u64)")
	}
	out.RKind = int(kind)
	if out.Count, err = integer("count"); err != nil {
		return fmt.Errorf("rkind and count are integers (u8, u64)")
	}
	if out.Index, err = integer("index"); err != nil {
		return fmt.Errorf("index out of range")
	}
	xs, ok, err := f.list("nodes")
	if err == nil && !ok {
		err = fmt.Errorf("missing field %q", "nodes")
	}
	if err != nil {
		return err
	}
	out.Nodes = make([]HexBytes, len(xs))
	for i, x := range xs {
		if out.Nodes[i], err = hex0x(x, "a node"); err != nil {
			return err
		}
	}
	if out.Page, err = hex0x(f["page"], "page"); err != nil {
		return err
	}
	if v, ok := f["page_offset"]; ok {
		_ = json.Unmarshal(v, &out.PageOffset)
	}
	*p = out
	return nil
}

// ProveIndex returns the inclusion proof of record i: the top-down node preimages and its page.
func (t *RTree) ProveIndex(i uint64) (*RecordProof, error) {
	if i >= t.Count {
		return nil, errf(ErrRecord, "record index out of range")
	}
	pr := &RecordProof{Gsq: 3, Kind: "record", RTree: t.ID(), RKind: t.Kind, Count: t.Count,
		Top: t.Top(), Index: i, Nodes: []HexBytes{}}
	h := t.Top()
	var off uint64
	for level := t.Depth(); level > 0; level-- {
		node := t.Objects[h]
		pr.Nodes = append(pr.Nodes, HexBytes(node))
		_, kids, err := DecodeNode(node)
		if err != nil {
			return nil, err
		}
		for _, k := range kids {
			if i < off+k.Len {
				h = k.Hash
				break
			}
			off += k.Len
		}
	}
	pr.Page = HexBytes(t.Objects[h])
	pr.PageOffset = off
	return pr, nil
}

// VerifyIndex verifies an inclusion proof and returns the record bytes.
func VerifyIndex(pr *RecordProof) ([]byte, error) {
	if pr.RKind < 1 || pr.RKind > 255 { // a u8, and no kind is 0
		return nil, errf(ErrRecord, "rkind and count are integers (u8, u64)")
	}
	if RTreeID(pr.RKind, pr.Count, pr.Top) != pr.RTree {
		return nil, errf(ErrRecord, "header does not hash to rtree id")
	}
	i, h, span, off := pr.Index, pr.Top, pr.Count, uint64(0)
	if i >= span {
		return nil, errf(ErrRecord, "index out of range")
	}
	for d, node := range pr.Nodes {
		if K(node) != h {
			return nil, errf(ErrRecord, "node hash")
		}
		lvl, kids, err := DecodeNode(node)
		if err != nil {
			return nil, wrapf(ErrRecord, err, "")
		}
		if sum, ok := sumLens(kids); !ok || lvl != len(pr.Nodes)-d || sum != span {
			return nil, errf(ErrRecord, "node level/length")
		}
		found := false
		for _, k := range kids {
			if i < off+k.Len {
				h, span, found = k.Hash, k.Len, true
				break
			}
			off += k.Len
		}
		if !found {
			return nil, errf(ErrRecord, "index outside the tree")
		}
	}
	if PageHash(pr.Page) != h {
		return nil, errf(ErrRecord, "page hash")
	}
	recs, err := DecodePage(pr.Page)
	if err != nil {
		return nil, err
	}
	if uint64(len(recs)) != span {
		return nil, errf(ErrRecord, "page length")
	}
	if i < off || i-off >= span {
		return nil, errf(ErrRecord, "index outside the page")
	}
	return recs[i-off], nil
}

// LookupResult is the result of a key lookup in a sorted record tree: an inclusion proof, or the
// adjacent records that bracket an absent key (either may be nil at the ends).
type LookupResult struct {
	Found bool
	Proof *RecordProof
	Left  *RecordProof
	Right *RecordProof
	Key   [32]byte
}

// MarshalJSON writes {"found": true, "proof": ...} or {"found": false, "left", "right", "key"},
// the shape of gl1seq.records.lookup.
func (r LookupResult) MarshalJSON() ([]byte, error) {
	if r.Found {
		return json.Marshal(struct {
			Found bool         `json:"found"`
			Proof *RecordProof `json:"proof"`
		}{true, r.Proof})
	}
	return json.Marshal(struct {
		Found bool         `json:"found"`
		Left  *RecordProof `json:"left"`
		Right *RecordProof `json:"right"`
		Key   HexBytes     `json:"key"`
	}{false, r.Left, r.Right, HexBytes(r.Key[:])})
}

// UnmarshalJSON reads either shape.
func (r *LookupResult) UnmarshalJSON(b []byte) error {
	var v struct {
		Found bool         `json:"found"`
		Proof *RecordProof `json:"proof"`
		Left  *RecordProof `json:"left"`
		Right *RecordProof `json:"right"`
		Key   HexBytes     `json:"key"`
	}
	if err := json.Unmarshal(b, &v); err != nil {
		return err
	}
	*r = LookupResult{Found: v.Found, Proof: v.Proof, Left: v.Left, Right: v.Right}
	copy(r.Key[:], v.Key)
	return nil
}

func keyOf(key []byte) [32]byte { return SortKey(key) }

// Lookup returns an inclusion proof of the record whose sort key equals key (padded to 32
// bytes), or the two adjacent records that bracket it.
func (t *RTree) Lookup(key []byte) (*LookupResult, error) {
	k := keyOf(key)
	n := len(t.Records)
	lo := sort.Search(n, func(i int) bool {
		s := SortKey(t.Records[i])
		return bytes.Compare(s[:], k[:]) >= 0
	})
	if lo < n && SortKey(t.Records[lo]) == k {
		pr, err := t.ProveIndex(uint64(lo))
		if err != nil {
			return nil, err
		}
		return &LookupResult{Found: true, Proof: pr}, nil
	}
	res := &LookupResult{Key: k}
	var err error
	if lo > 0 {
		if res.Left, err = t.ProveIndex(uint64(lo - 1)); err != nil {
			return nil, err
		}
	}
	if lo < n {
		if res.Right, err = t.ProveIndex(uint64(lo)); err != nil {
			return nil, err
		}
	}
	return res, nil
}

// VerifyLookup verifies a lookup result. It returns the record and true if present, nil and
// false if provably absent.
func VerifyLookup(res *LookupResult, key []byte) ([]byte, bool, error) {
	k := keyOf(key)
	if res.Found {
		if res.Proof == nil {
			return nil, false, errf(ErrRecord, "missing proof")
		}
		rec, err := VerifyIndex(res.Proof)
		if err != nil {
			return nil, false, err
		}
		if SortKey(rec) != k {
			return nil, false, errf(ErrRecord, "wrong record")
		}
		return rec, true, nil
	}
	left, right := res.Left, res.Right
	if left == nil && right == nil {
		return nil, false, errf(ErrRecord, "absence needs at least one bracketing record")
	}
	if left != nil {
		rec, err := VerifyIndex(left)
		if err != nil {
			return nil, false, err
		}
		if s := SortKey(rec); bytes.Compare(s[:], k[:]) >= 0 {
			return nil, false, errf(ErrRecord, "left bracket is not below the key")
		}
	}
	if right != nil {
		rec, err := VerifyIndex(right)
		if err != nil {
			return nil, false, err
		}
		if s := SortKey(rec); bytes.Compare(k[:], s[:]) >= 0 {
			return nil, false, errf(ErrRecord, "right bracket is not above the key")
		}
	}
	switch {
	case left != nil && right != nil:
		if left.RTree != right.RTree || right.Index != left.Index+1 {
			return nil, false, errf(ErrRecord, "brackets are not adjacent records of one tree")
		}
	case left != nil:
		if left.Index != left.Count-1 {
			return nil, false, errf(ErrRecord, "left bracket must be the last record")
		}
	default:
		if right.Index != 0 {
			return nil, false, errf(ErrRecord, "right bracket must be the first record")
		}
	}
	return nil, false, nil
}

// ---------------------------------------------------------------------------- record formats

func printable(b []byte) bool {
	for _, c := range b {
		if c < 0x21 || c > 0x7E {
			return false
		}
	}
	return true
}

// AssemblyRecord is name_len:u8 | name | seq id:32 | n:u64 [| soft-mask rtree id:32].
func AssemblyRecord(name string, sid Hash, n uint64, mask *Hash) ([]byte, error) {
	nb := []byte(name)
	if len(nb) < 1 || len(nb) > 255 || !printable(nb) {
		return nil, errf(ErrRecord, "assembly names are 1..255 printable ASCII bytes")
	}
	out := append([]byte{byte(len(nb))}, nb...)
	out = append(out, sid[:]...)
	out = append(out, u64be(n)...)
	if mask != nil {
		out = append(out, mask[:]...)
	}
	return out, nil
}

// ParseAssemblyRecord parses an ASSEMBLY record, enforcing the name rule of SPEC §7.
func ParseAssemblyRecord(rec []byte) (name string, sid Hash, n uint64, mask *Hash, err error) {
	if len(rec) < 1 {
		return "", sid, 0, nil, errf(ErrRecord, "bad assembly record")
	}
	nl := int(rec[0])
	if len(rec) != 41+nl && len(rec) != 73+nl {
		return "", sid, 0, nil, errf(ErrRecord, "bad assembly record")
	}
	if nl < 1 || !printable(rec[1:1+nl]) {
		return "", sid, 0, nil, errf(ErrRecord, "assembly names are 1..255 printable ASCII bytes")
	}
	copy(sid[:], rec[1+nl:33+nl])
	n = rd64(rec[33+nl : 41+nl])
	if len(rec) == 73+nl {
		var m Hash
		copy(m[:], rec[41+nl:73+nl])
		mask = &m
	}
	return string(rec[1 : 1+nl]), sid, n, mask, nil
}

// MapRecord is key (1..32 printable bytes, right-padded with zeros to 32) | value.
func MapRecord(key, value []byte) ([]byte, error) {
	if len(key) < 1 || len(key) > 32 || !printable(key) {
		return nil, errf(ErrRecord, "map keys are 1..32 printable ASCII bytes")
	}
	out := make([]byte, 32, 32+len(value))
	copy(out, key)
	return append(out, value...), nil
}

// MaskBitmap is the first byte of a bitmap mask record (a run list starts below 0x40).
const MaskBitmap = 0xFF

func bitmapBytes(leafLen int) int { return (leafLen + 7) / 8 }

// ParseMaskRecord returns the runs (offset, length) of one leaf-aligned soft-mask record: a run
// list (offset:u16 | length:u16)* ascending, disjoint, non-adjacent, lengths >= 1, or a bitmap
// 0xFF | one bit per symbol (MSB first, padding bits zero), the bitmap exactly when
// 1 + ceil(L/8) < 4 x runs. With leafLen >= 0, offsets are checked against the leaf and the choice
// of form against its size; leafLen < 0 means the leaf length is unknown.
func ParseMaskRecord(rec []byte, leafLen int) ([]Run, error) {
	if len(rec) > 0 && rec[0] == MaskBitmap {
		bits := rec[1:]
		if leafLen < 0 {
			if len(bits) == 0 {
				return nil, errf(ErrRecord, "empty mask bitmap")
			}
			leafLen = 8 * len(bits)
		} else if len(bits) != bitmapBytes(leafLen) {
			return nil, errf(ErrRecord, "a mask bitmap has one bit per symbol of its leaf")
		}
		bit := func(i int) bool { return bits[i>>3]&(0x80>>(i&7)) != 0 }
		for i := leafLen; i < 8*len(bits); i++ {
			if bit(i) {
				return nil, errf(ErrRecord, "mask bitmap padding bits must be zero")
			}
		}
		var out []Run
		for i := 0; i < leafLen; {
			if !bit(i) {
				i++
				continue
			}
			j := i + 1
			for j < leafLen && bit(j) {
				j++
			}
			out = append(out, Run{i, j - i})
			i = j
		}
		if 4*len(out) <= 1+len(bits) {
			return nil, errf(ErrRecord, "non-canonical mask record: a run list is required here")
		}
		return out, nil
	}
	if len(rec)%4 != 0 {
		return nil, errf(ErrRecord, "mask records are (offset:u16 | length:u16) pairs or a 0xFF bitmap")
	}
	var out []Run
	end := -1
	for i := 0; i < len(rec); i += 4 {
		off, ln := rd16(rec[i:i+2]), rd16(rec[i+2:i+4])
		if ln == 0 || off <= end {
			return nil, errf(ErrRecord, "mask runs must be ascending, disjoint, non-adjacent and non-empty")
		}
		out = append(out, Run{off, ln})
		end = off + ln
	}
	if leafLen >= 0 {
		if len(out) > 0 && end > leafLen {
			return nil, errf(ErrRecord, "mask run beyond its leaf")
		}
		if len(rec) > 1+bitmapBytes(leafLen) {
			return nil, errf(ErrRecord, "non-canonical mask record: a bitmap is required here")
		}
	}
	return out, nil
}

// MaskRecord returns the canonical record of a leaf's runs (leaf-relative, sorted, merged).
func MaskRecord(runs []Run, leafLen int) []byte {
	if 4*len(runs) <= 1+bitmapBytes(leafLen) {
		out := make([]byte, 0, 4*len(runs))
		for _, r := range runs {
			out = append(out, byte(r.Start>>8), byte(r.Start), byte(r.Len>>8), byte(r.Len))
		}
		return out
	}
	out := make([]byte, 1+bitmapBytes(leafLen))
	out[0] = MaskBitmap
	for _, r := range runs {
		for i := r.Start; i < r.Start+r.Len && i < 8*bitmapBytes(leafLen); i++ {
			out[1+i>>3] |= 0x80 >> (i & 7)
		}
	}
	return out
}

// MaskTrack returns the leaf-aligned soft-mask records for leaves ending at cuts (the first one
// starting at start): record j lists the parts of the (sorted, merged) runs inside leaf j,
// relative to it.
func MaskTrack(cuts []int, runs []Run, start int) [][]byte {
	out := make([][]byte, 0, len(cuts))
	ri, s := 0, start
	for _, c := range cuts {
		for ri < len(runs) && runs[ri].Start+runs[ri].Len <= s {
			ri++
		}
		var inside []Run
		for k := ri; k < len(runs) && runs[k].Start < c; k++ {
			a, b := max(runs[k].Start, s), min(runs[k].Start+runs[k].Len, c)
			if a < b {
				inside = append(inside, Run{a - s, b - a})
			}
		}
		out = append(out, MaskRecord(inside, c-s))
		s = c
	}
	return out
}

// MaskTrackRuns returns the absolute runs of a leaf-aligned soft mask; runs split at leaf
// boundaries are joined again.
func MaskTrackRuns(cuts []int, records [][]byte, start int) ([]Run, error) {
	if len(cuts) != len(records) {
		return nil, errf(ErrRecord, "a leaf-aligned layer has one record per leaf")
	}
	var runs []Run
	s := start
	for j, c := range cuts {
		rs, err := ParseMaskRecord(records[j], c-s)
		if err != nil {
			return nil, err
		}
		for _, r := range rs {
			a := s + r.Start
			if len(runs) > 0 && runs[len(runs)-1].Start+runs[len(runs)-1].Len == a {
				runs[len(runs)-1].Len += r.Len
			} else {
				runs = append(runs, Run{a, r.Len})
			}
		}
		s = c
	}
	return runs, nil
}

// MergeRuns sorts runs and merges overlapping or adjacent ones (dropping empty runs).
func MergeRuns(runs []Run) []Run {
	rs := make([]Run, 0, len(runs))
	for _, r := range runs {
		if r.Len > 0 {
			rs = append(rs, r)
		}
	}
	sort.Slice(rs, func(i, j int) bool {
		if rs[i].Start != rs[j].Start {
			return rs[i].Start < rs[j].Start
		}
		return rs[i].Len < rs[j].Len
	})
	var out []Run
	for _, r := range rs {
		if n := len(out); n > 0 && r.Start <= out[n-1].Start+out[n-1].Len {
			out[n-1].Len = max(out[n-1].Len, r.Start+r.Len-out[n-1].Start)
		} else {
			out = append(out, r)
		}
	}
	return out
}

// BuildMask returns the leaf-aligned MASK record tree of a sequence's soft-mask runs (merged
// first), or nil if nothing is masked; this is gl1seq.repo.Repo.put_mask.
func BuildMask(t *SeqTree, runs []Run) (*RTree, error) {
	runs = MergeRuns(runs)
	if len(runs) == 0 {
		return nil, nil
	}
	last := runs[len(runs)-1]
	if uint64(last.Start+last.Len) > t.N {
		return nil, errf(ErrRecord, "soft-mask run beyond the end of the sequence")
	}
	return BuildRTree(KindMask, MaskTrack(t.Cuts, runs, 0), true)
}
