package gsq

import (
	"bytes"
	"encoding/json"
	"math"
	"math/big"
	"sort"
)

// Splice certificates and certified receipts (SPEC §9.1).
//
// A certificate states that the sequence `output` is the concatenation of `pieces` (ranges of
// input sequences and literal letters) and carries the node and leaf preimages a verifier needs.
// VerifyCertificate walks the output tree and the inputs' frontiers side by side from the left, as
// gl1seq.certify._Walk does: equal items (hash, length, level; an input's rightmost item only where
// the output ends) are skipped whole, other items are expanded, leaves are decoded strictly and
// compared symbol by symbol, and every output node or leaf the walk opens is checked against the
// grouping rule (§5) or the cut rule (§4) at its position. Error texts are the reference's.

// CertSummary is what VerifyCertificate reports about an accepted certificate (the fields of
// gl1seq.certify.verify_certificate).
type CertSummary struct {
	Output          Hash   `json:"output"`
	N               uint64 `json:"n"`
	Inputs          []Hash `json:"inputs"`
	Pieces          int    `json:"pieces"`
	Nodes           int    `json:"nodes"`
	Leaves          int    `json:"leaves"`
	Bytes           int    `json:"bytes"`
	SymbolsCompared uint64 `json:"symbols_compared"`
	MatchedSubtrees int    `json:"matched_subtrees"`
	ExpandedOutput  int    `json:"expanded_output"`
	ExpandedInput   int    `json:"expanded_input"`
	Steps           uint64 `json:"steps"`
}

// Limits bounds the work of verifying a certificate (SPEC §9.1): MaxSymbols the symbols decoded
// from leaves and compared, MaxSteps the steps of the walk (its iterations, plus the input nodes
// opened to build the input list), both counted as gl1seq.certify counts "symbols_compared" and
// "steps". Decoded symbols alone do not bound the work: in a run of identical items two
// segmentations that are out of step never meet again, so the walk matches the run item by item,
// and a certificate of a few kilobytes can stand for an astronomical number of matches.
type Limits struct {
	MaxSymbols uint64
	MaxSteps   uint64
}

var (
	// Unbounded sets no bound, for certificates you made yourself.
	Unbounded = Limits{math.MaxUint64, math.MaxUint64}
	// DefaultLimits are the bounds of `gsq verify` and of the reference's service: 50,000,000
	// symbols and 4,000,000 steps.
	DefaultLimits = Limits{50_000_000, 4_000_000}
)

// certTree is a sequence of the certificate: its length and top (the profile is the
// certificate's).
type certTree struct {
	n   uint64
	top Hash
}

// certPiece is a piece with its input resolved and its letters decoded.
type certPiece struct {
	lit        bool
	codes      []byte
	t          certTree
	start, end uint64
}

// parsedCert is a certificate whose header rules hold (gl1seq.certify._parse).
type parsedCert struct {
	profile Profile
	inputs  []certTree
	ids     []Hash
	pieces  []certPiece
	out     certTree
	outID   Hash
}

// letterCodes returns the codes of a literal piece: symbols of the profile (SPEC §2), uppercase
// for nucleotides and proteins, without whitespace, and spelled as the profile renders their codes
// (§9.1: no U in DNA letters, no T in RNA letters, so that the JSON form is canonical).
func letterCodes(letters string, p Profile) ([]byte, error) {
	lut := &luts[p]
	fold := p.Family() != Byte
	for i := 0; i < len(letters); i++ {
		c := letters[i]
		if isWS(c) || c == 0x0B || c == 0x0C || (c >= 0x1C && c <= 0x1F) || (fold && c >= 'a' && c <= 'z') {
			return nil, errf(ErrCert, "letters must be symbols of the profile, uppercase, without whitespace")
		}
	}
	codes := make([]byte, len(letters))
	for i := 0; i < len(letters); i++ {
		c := letters[i]
		if lut[c] == 0xFF {
			return nil, errf(ErrCert, "letters: byte 0x%02x at position %d is not in the %s alphabet", c, i, p.Name())
		}
		codes[i] = lut[c]
	}
	if Render(codes, p) != letters {
		return nil, errf(ErrCert, "letters must be the profile's spelling of their codes")
	}
	return codes, nil
}

func parseCert(c *Certificate) (*parsedCert, error) {
	if c.Gsq != 3 || c.Kind != "splice" {
		return nil, errf(ErrCert, "not a gl1-seq splice certificate")
	}
	if !c.Profile.Valid() {
		return nil, errf(ErrCert, "bad profile: %d", uint8(c.Profile))
	}
	pc := &parsedCert{profile: c.Profile}
	for _, h := range c.Inputs {
		id := SeqID(c.Profile, h.N, h.Top)
		if h.ID != nil && *h.ID != id {
			return nil, errf(ErrCert, "input header does not hash to its id")
		}
		if h.N == 0 && h.Top != emptyLeafHash(c.Profile.Family()) { // another id for the empty sequence
			return nil, errf(ErrCert, "an empty input's top must be the empty leaf")
		}
		pc.inputs = append(pc.inputs, certTree{h.N, h.Top})
		pc.ids = append(pc.ids, id)
	}
	for _, p := range c.Pieces {
		if p.Literal {
			codes, err := letterCodes(p.Letters, c.Profile)
			if err != nil {
				return nil, err
			}
			pc.pieces = append(pc.pieces, certPiece{lit: true, codes: codes})
			continue
		}
		if p.Input >= uint64(len(pc.inputs)) {
			return nil, errf(ErrCert, "piece names a missing input")
		}
		pc.pieces = append(pc.pieces, certPiece{t: pc.inputs[p.Input], start: p.Start, end: p.End})
	}
	pc.out = certTree{c.Output.N, c.Output.Top}
	pc.outID = SeqID(c.Profile, c.Output.N, c.Output.Top)
	if c.Output.ID != nil && *c.Output.ID != pc.outID {
		return nil, errf(ErrCert, "output header does not hash to its id")
	}
	for _, objs := range [][]HexBytes{c.Nodes, c.Leaves} {
		for _, x := range objs {
			if len(x) == 0 { // no valid object is, and the binary form could not carry one
				return nil, errf(ErrCert, "objects are never empty")
			}
		}
	}
	for i, objs := range [][]HexBytes{c.Nodes, c.Leaves} {
		limit := []int{MaxNodeBytes, MaxLeafBytes}[i]
		for _, x := range objs {
			if len(x) > limit { // as the binary decoder refuses it
				return nil, errf(ErrCert, "object larger than any valid object")
			}
		}
	}
	return pc, nil
}

// VerifyCertificate checks a splice certificate (SPEC §9.1) and returns its summary. It sets no
// bound on the work; a caller that verifies certificates it did not make should use
// VerifyCertificateMax.
func VerifyCertificate(c *Certificate) (*CertSummary, error) {
	return VerifyCertificateMax(c, Unbounded)
}

// VerifyCertificateMax is VerifyCertificate that refuses a certificate whose check needs more
// symbols compared or more steps of the walk than lim allows (verify_certificate(cert,
// max_symbols, max_steps)).
func VerifyCertificateMax(c *Certificate, lim Limits) (*CertSummary, error) {
	pc, err := parseCert(c)
	if err != nil {
		return nil, err
	}
	return verifyParsed(c, pc, lim)
}

func verifyParsed(c *Certificate, pc *parsedCert, lim Limits) (*CertSummary, error) {
	w := newWalker(c.Nodes, c.Leaves, pc.profile.Family(), lim)
	inp, err := w.inputList(pc.pieces)
	if err != nil {
		return nil, err
	}
	if err := w.run(pc.out, inp); err != nil {
		return nil, err
	}
	s := &CertSummary{Output: pc.outID, N: pc.out.n, Inputs: append([]Hash{}, pc.ids...), Pieces: len(c.Pieces),
		Nodes: len(c.Nodes), Leaves: len(c.Leaves), SymbolsCompared: w.compared, MatchedSubtrees: w.matched,
		ExpandedOutput: w.expandedOut, ExpandedInput: w.expandedIn, Steps: w.steps}
	for _, x := range c.Nodes {
		s.Bytes += len(x)
	}
	for _, x := range c.Leaves {
		s.Bytes += len(x)
	}
	return s, nil
}

// ---------------------------------------------------------------------------- the walk

// witem is an entry of the output or input list: an item (hash, length, level, whether it ends at
// its tree's length) or, with level -1, decoded codes.
type witem struct {
	h     Hash
	span  uint64
	level int
	right bool
	codes []byte
}

type decodedNode struct {
	level  int
	kids   []Item
	hashes []Hash
}

type leafRole struct {
	h    Hash
	last bool
}

type walker struct {
	nodes, leaves map[Hash][]byte
	fam           Family
	maxSymbols    uint64
	maxSteps      uint64
	steps         uint64
	compared      uint64
	matched       int
	expandedOut   int
	expandedIn    int
	nodeCache     map[Hash]*decodedNode
	codeCache     map[Hash][]byte // decoded leaves (identical leaves recur in runs)
	valid         map[leafRole]bool
}

func newWalker(nodes, leaves []HexBytes, fam Family, lim Limits) *walker {
	w := &walker{nodes: make(map[Hash][]byte, len(nodes)), leaves: make(map[Hash][]byte, len(leaves)), fam: fam,
		maxSymbols: lim.MaxSymbols, maxSteps: lim.MaxSteps, nodeCache: map[Hash]*decodedNode{},
		codeCache: map[Hash][]byte{}, valid: map[leafRole]bool{}}
	for _, x := range nodes {
		if len(x) > 0 && x[0] == DNode { // objects are looked up by hash: a node by K(node)
			w.nodes[K(x)] = x
		}
	}
	for _, x := range leaves { // a leaf by K(0x00 | leaf)
		w.leaves[LeafHash(x)] = x
	}
	return w
}

func (w *walker) node(h Hash, what string) (*decodedNode, error) {
	if d, ok := w.nodeCache[h]; ok {
		return d, nil
	}
	x, ok := w.nodes[h]
	if !ok {
		return nil, errf(ErrCert, "missing %s node %s", what, h.Hex())
	}
	lv, kids, err := DecodeNode(x)
	if err != nil {
		return nil, wrapf(ErrCert, err, "%s node", what)
	}
	d := &decodedNode{level: lv, kids: kids, hashes: make([]Hash, len(kids))}
	for i, k := range kids {
		d.hashes[i] = k.Hash
	}
	w.nodeCache[h] = d
	return d, nil
}

func (w *walker) leaf(h Hash, what string) ([]byte, error) {
	if c, ok := w.codeCache[h]; ok {
		return c, nil
	}
	x, ok := w.leaves[h]
	if !ok {
		return nil, errf(ErrCert, "missing %s leaf %s", what, h.Hex())
	}
	fam, codes, err := DecodeLeaf(x)
	if err != nil {
		return nil, wrapf(ErrCert, err, "%s leaf", what)
	}
	if fam != w.fam {
		return nil, errf(ErrCert, "%s leaf of another family", what)
	}
	if len(w.codeCache) >= 256 {
		clear(w.codeCache)
	}
	w.codeCache[h] = codes
	return codes, nil
}

// topLevel is the level of a tree's top: its own level if it is a node, 0 if it is a leaf.
func (w *walker) topLevel(top Hash, n uint64, what string) (int, error) {
	if n == 0 {
		return 0, nil
	}
	if _, ok := w.nodes[top]; ok {
		d, err := w.node(top, what)
		if err != nil {
			return 0, err
		}
		return d.level, nil
	}
	if _, ok := w.leaves[top]; ok {
		return 0, nil
	}
	return 0, errf(ErrCert, "missing %s top %s", what, top.Hex())
}

// count adds decoded symbols to the bound.
func (w *walker) count(k uint64) error {
	if w.compared > math.MaxUint64-k {
		w.compared = math.MaxUint64
	} else {
		w.compared += k
	}
	if w.compared > w.maxSymbols {
		return errf(ErrCert, "certificate needs more than %d symbols compared", w.maxSymbols)
	}
	return nil
}

// step counts one step of the walk against the bound.
func (w *walker) step() error {
	w.steps++
	if w.steps > w.maxSteps {
		return errf(ErrCert, "certificate needs more than %d walk steps", w.maxSteps)
	}
	return nil
}

// inputList builds the input list from the pieces, in order (head last: the list is a stack).
func (w *walker) inputList(pieces []certPiece) ([]witem, error) {
	var list []witem
	for _, pc := range pieces {
		if pc.lit {
			if len(pc.codes) > 0 {
				list = append(list, witem{level: -1, codes: pc.codes})
			}
			continue
		}
		if pc.start > pc.end || pc.end > pc.t.n {
			return nil, errf(ErrCert, "piece outside its input")
		}
		if pc.end > pc.start {
			if err := w.frontier(pc.t, pc.start, pc.end, &list); err != nil {
				return nil, err
			}
		}
	}
	for i, j := 0, len(list)-1; i < j; i, j = i+1, j-1 {
		list[i], list[j] = list[j], list[i]
	}
	return list, nil
}

// frontier appends the maximal subtrees of t inside [a, b), and the parts of the leaves that
// straddle a or b as codes.
func (w *walker) frontier(t certTree, a, b uint64, out *[]witem) error {
	tl, err := w.topLevel(t.top, t.n, "input")
	if err != nil {
		return err
	}
	if tl == 0 {
		if a == 0 && b == t.n {
			*out = append(*out, witem{h: t.top, span: t.n, level: 0, right: true})
			return nil
		}
		codes, err := w.leaf(t.top, "input")
		if err != nil {
			return err
		}
		if uint64(len(codes)) != t.n {
			return errf(ErrCert, "input leaf length")
		}
		if err := w.count(b - a); err != nil {
			return err
		}
		*out = append(*out, witem{level: -1, codes: codes[a:b]})
		return nil
	}
	return w.rangeItems(t, t.top, tl, 0, t.n, a, b, out)
}

func (w *walker) rangeItems(t certTree, h Hash, level int, start, span, a, b uint64, out *[]witem) error {
	end := start + span // within t.n: the children's lengths are checked to add up
	if end <= a || start >= b {
		return nil
	}
	if a <= start && end <= b {
		*out = append(*out, witem{h: h, span: span, level: level, right: end == t.n})
		return nil
	}
	if level == 0 {
		codes, err := w.leaf(h, "input")
		if err != nil {
			return err
		}
		if uint64(len(codes)) != span {
			return errf(ErrCert, "input leaf length")
		}
		lo, hi := max(a, start)-start, min(b, end)-start
		if err := w.count(hi - lo); err != nil {
			return err
		}
		*out = append(*out, witem{level: -1, codes: codes[lo:hi]})
		return nil
	}
	if err := w.step(); err != nil { // an input node opened for the frontier is a step
		return err
	}
	d, err := w.node(h, "input")
	if err != nil {
		return err
	}
	if sum, ok := sumLens(d.kids); d.level != level || !ok || sum != span {
		return errf(ErrCert, "input node does not fit its parent")
	}
	w.expandedIn++
	s := start
	for _, k := range d.kids {
		if err := w.rangeItems(t, k.Hash, level-1, s, k.Len, a, b, out); err != nil {
			return err
		}
		s += k.Len
	}
	return nil
}

// expandIn replaces the head input item (a node) by its children; the last inherits rightmost.
func (w *walker) expandIn(inp *[]witem) error {
	s := *inp
	it := s[len(s)-1]
	s = s[:len(s)-1]
	d, err := w.node(it.h, "input")
	if err != nil {
		return err
	}
	if sum, ok := sumLens(d.kids); d.level != it.level || !ok || sum != it.span {
		return errf(ErrCert, "input node does not fit its parent")
	}
	w.expandedIn++
	last := len(d.kids) - 1
	for j := last; j >= 0; j-- {
		s = append(s, witem{h: d.kids[j].Hash, span: d.kids[j].Len, level: it.level - 1, right: it.right && j == last})
	}
	*inp = s
	return nil
}

// expandOut replaces the head output item (a node) by its children, after checking that it is
// well formed, at its level, with children adding up to its span, and grouped as §5 requires at
// its position (last when it ends at n).
func (w *walker) expandOut(out *[]witem) error {
	s := *out
	it := s[len(s)-1]
	s = s[:len(s)-1]
	d, err := w.node(it.h, "output")
	if err != nil {
		return err
	}
	if d.level != it.level {
		return errf(ErrCert, "output node at the wrong level")
	}
	if sum, ok := sumLens(d.kids); !ok || sum != it.span {
		return errf(ErrCert, "output node lengths do not add up")
	}
	if !NodeIsValid(d.hashes, it.right) {
		return errf(ErrCert, "output node breaks the grouping rule")
	}
	w.expandedOut++
	last := len(d.kids) - 1
	for j := last; j >= 0; j-- {
		s = append(s, witem{h: d.kids[j].Hash, span: d.kids[j].Len, level: it.level - 1, right: it.right && j == last})
	}
	*out = s
	return nil
}

// openOutLeaf replaces the head output item (a leaf) by its codes, after checking strict decoding,
// family, the cut rule of §4 at its position, and its length.
func (w *walker) openOutLeaf(out *[]witem) error {
	s := *out
	it := s[len(s)-1]
	s = s[:len(s)-1]
	codes, err := w.leaf(it.h, "output")
	if err != nil {
		return err
	}
	role := leafRole{it.h, it.right}
	if !w.valid[role] {
		if !LeafIsValid(codes, w.fam, it.right) {
			return errf(ErrCert, "output leaf breaks the cut rule")
		}
		w.valid[role] = true
	}
	if uint64(len(codes)) != it.span {
		return errf(ErrCert, "output leaf length")
	}
	w.expandedOut++
	if err := w.count(it.span); err != nil {
		return err
	}
	*out = append(s, witem{level: -1, codes: codes})
	return nil
}

// openInLeaf replaces the head input item (a leaf) by its codes.
func (w *walker) openInLeaf(inp *[]witem) error {
	s := *inp
	it := s[len(s)-1]
	s = s[:len(s)-1]
	codes, err := w.leaf(it.h, "input")
	if err != nil {
		return err
	}
	if uint64(len(codes)) != it.span {
		return errf(ErrCert, "input leaf length")
	}
	if err := w.count(it.span); err != nil {
		return err
	}
	*inp = append(s, witem{level: -1, codes: codes})
	return nil
}

// run is the procedure of SPEC §9.1 over the output tree and the input list.
func (w *walker) run(out certTree, inp []witem) error {
	n := out.n
	if n == 0 {
		if out.top != emptyLeafHash(w.fam) {
			return errf(ErrCert, "an empty output must be the empty leaf")
		}
		if len(inp) > 0 {
			return errf(ErrCert, "output is shorter than the pieces")
		}
		return nil
	}
	tl, err := w.topLevel(out.top, n, "output")
	if err != nil {
		return err
	}
	var o []witem
	if tl == 0 {
		o = append(o, witem{h: out.top, span: n, level: 0, right: true})
	} else {
		d, err := w.node(out.top, "output")
		if err != nil {
			return err
		}
		if len(d.kids) < 2 {
			return errf(ErrCert, "output top has fewer than two children")
		}
		o = append(o, witem{h: out.top, span: n, level: tl, right: true})
		if err := w.expandOut(&o); err != nil {
			return err
		}
	}
	for len(o) > 0 {
		if len(inp) == 0 {
			return errf(ErrCert, "output is longer than the pieces")
		}
		if err := w.step(); err != nil {
			return err
		}
		oh, ih := o[len(o)-1], inp[len(inp)-1]
		if oh.level >= 0 { // the output head is an item
			switch {
			case ih.level >= 0 && ih.h == oh.h && ih.span == oh.span && ih.level == oh.level && (!ih.right || oh.right):
				o, inp = o[:len(o)-1], inp[:len(inp)-1] // 1. equal items: drop both
				w.matched++
			case ih.level > oh.level: // 2. an input item above the output's level
				err = w.expandIn(&inp)
			case oh.level > 0: // 3. an output node
				err = w.expandOut(&o)
			default: // 4. an output leaf
				err = w.openOutLeaf(&o)
			}
			if err != nil {
				return err
			}
			continue
		}
		if ih.level >= 0 { // 2. codes count as level -1: open the input item
			if ih.level > 0 {
				err = w.expandIn(&inp)
			} else {
				err = w.openInLeaf(&inp)
			}
			if err != nil {
				return err
			}
			continue
		}
		oc, ic := oh.codes, ih.codes // 5. both are codes
		k := min(len(oc), len(ic))
		if !bytes.Equal(oc[:k], ic[:k]) {
			return errf(ErrCert, "output content differs from the pieces")
		}
		o, inp = o[:len(o)-1], inp[:len(inp)-1]
		if len(oc) > k {
			o = append(o, witem{level: -1, codes: oc[k:]})
		}
		if len(ic) > k {
			inp = append(inp, witem{level: -1, codes: ic[k:]})
		}
	}
	if len(inp) > 0 {
		return errf(ErrCert, "output is shorter than the pieces")
	}
	return nil
}

// ---------------------------------------------------------------------------- certified receipts

// ReceiptSummary is what VerifyReceiptBundle reports about an accepted certified receipt: the
// certificate's summary (certificate form) or the number of symbols recomputed, and what the
// statement rests on. The output is the canonical tree of op(inputs) whenever every sequence in
// AssumesCanonical is a canonical tree: the receipt's inputs, and each sequence an APPLY delta
// inserts by reference for which the bundle carries no certificate from letters
// (input_certificates); those it does carry are CertifiedInputs.
type ReceiptSummary struct {
	Receipt           Hash
	Op                string
	Output            Hash
	N                 uint64
	Certificate       *CertSummary
	RecomputedSymbols uint64
	AssumesCanonical  []Hash
	CertifiedInputs   []Hash
}

// MarshalJSON writes the summary flat, as gl1seq.certify.verify_receipt_bundle returns it.
func (s ReceiptSummary) MarshalJSON() ([]byte, error) {
	assumed, certified := s.AssumesCanonical, s.CertifiedInputs
	if assumed == nil {
		assumed = []Hash{}
	}
	if certified == nil {
		certified = []Hash{}
	}
	if s.Certificate != nil {
		type certForm struct {
			CertSummary
			Receipt          Hash   `json:"receipt"`
			Op               string `json:"op"`
			AssumesCanonical []Hash `json:"assumes_canonical"`
			CertifiedInputs  []Hash `json:"certified_inputs"`
		}
		return json.Marshal(certForm{*s.Certificate, s.Receipt, s.Op, assumed, certified})
	}
	return json.Marshal(struct {
		Output            Hash   `json:"output"`
		N                 uint64 `json:"n"`
		RecomputedSymbols uint64 `json:"recomputed_symbols"`
		Receipt           Hash   `json:"receipt"`
		Op                string `json:"op"`
		AssumesCanonical  []Hash `json:"assumes_canonical"`
		CertifiedInputs   []Hash `json:"certified_inputs"`
	}{s.Output, s.N, s.RecomputedSymbols, s.Receipt, s.Op, assumed, certified})
}

// VerifyReceiptBundle checks a certified receipt (SPEC §9.1) and returns its summary. It sets no
// bound on the work; use VerifyReceiptBundleMax for bundles you did not make.
func VerifyReceiptBundle(b *ReceiptBundle) (*ReceiptSummary, error) {
	return VerifyReceiptBundleMax(b, Unbounded)
}

// VerifyReceiptBundleMax is VerifyReceiptBundle with bounds on the work: those of
// VerifyCertificateMax for each certificate, and lim.MaxSymbols on all the range proofs of the
// recompute form together (as verify_receipt_bundle(bundle, max_symbols, max_steps) bounds them).
//
// Certificate form (SLICE, CONCAT, APPLY): the certificate must cover the receipt's inputs (by
// id) and have no other inputs than those and the sequences the delta inserts by reference; its
// pieces must be the op's piece table once empty pieces are dropped and adjacent literals joined
// (for APPLY, read from DeltaRecords, which must rebuild the DELTA record tree named by params and
// form a canonical script of the base; a by-reference insertion is a whole input of the
// certificate); every certificate in input_certificates must build one of the inserted sequences
// from letters alone; and the certificate must verify. Recompute form (any op but APPLY, whose
// delta is not among the proven inputs): whole range proofs of every input, in order, from which
// the op and its output id are recomputed. In both forms the receipt id must be
// K(0x05 | op | n | inputs | K(params) | output id).
func VerifyReceiptBundleMax(b *ReceiptBundle, lim Limits) (*ReceiptSummary, error) {
	if b.Gsq != 3 || b.Kind != "certified_receipt" {
		return nil, errf(ErrCert, "not a certified receipt")
	}
	op := -1
	for id, name := range OpNames {
		if name == b.Op {
			op = id
		}
	}
	if op < 0 {
		return nil, errf(ErrCert, "unknown op")
	}
	sum := &ReceiptSummary{Receipt: b.Receipt, Op: b.Op, AssumesCanonical: []Hash{}, CertifiedInputs: []Hash{}}
	inSet := make(map[Hash]bool, len(b.Inputs))
	for _, id := range b.Inputs { // the receipt's inputs, each once, in order
		if !inSet[id] {
			inSet[id] = true
			sum.AssumesCanonical = append(sum.AssumesCanonical, id)
		}
	}
	switch {
	case b.Certificate != nil:
		pc, err := parseCert(b.Certificate)
		if err != nil {
			return nil, err
		}
		byID := make(map[Hash]certTree, len(pc.inputs))
		idOf := make(map[certTree]Hash, len(pc.inputs))
		for k, t := range pc.inputs {
			byID[pc.ids[k]], idOf[t] = t, pc.ids[k]
		}
		inputs := make([]certTree, len(b.Inputs))
		for k, id := range b.Inputs {
			t, ok := byID[id]
			if !ok {
				return nil, errf(ErrCert, "the certificate does not cover the receipt's inputs")
			}
			inputs[k] = t
		}
		want, err := receiptPieces(op, inputs, b.Params, b.DeltaRecords, byID, pc.profile)
		if err != nil {
			return nil, err
		}
		byRef := map[Hash]bool{} // the sequences the delta inserts by reference that are not receipt inputs
		for _, p := range want {
			if id := idOf[p.t]; !p.lit && !inSet[id] {
				byRef[id] = true
			}
		}
		got, err := normPieces(pc.pieces)
		if err != nil {
			return nil, err
		}
		want, _ = normPieces(want)
		if !piecesEqual(want, got) {
			return nil, errf(ErrCert, "the certificate's pieces are not the op's")
		}
		for id := range byID { // (receipt inputs and byRef are inputs of the certificate by construction)
			if !inSet[id] && !byRef[id] {
				return nil, errf(ErrCert, "the certificate has inputs the derivation does not use")
			}
		}
		known, err := inputCertificates(b.InputCertificates)
		if err != nil {
			return nil, err
		}
		for id := range known {
			if len(id) != len(Hash{}) || !byRef[Hash([]byte(id))] {
				return nil, errf(ErrCert, "input_certificates for a sequence the delta does not insert by reference")
			}
		}
		for _, rid := range sortedHashSet(byRef) {
			raw, ok := known[string(rid[:])]
			if !ok {
				sum.AssumesCanonical = append(sum.AssumesCanonical, rid)
				continue
			}
			ic, err := ParseCertificate(raw)
			if err != nil {
				return nil, err
			}
			si, err := VerifyCertificateMax(ic, lim)
			if err != nil {
				return nil, err
			}
			if si.Output != rid || len(si.Inputs) > 0 {
				return nil, errf(ErrCert, "an input certificate must build its sequence from letters alone")
			}
			sum.CertifiedInputs = append(sum.CertifiedInputs, rid)
		}
		cs, err := verifyParsed(b.Certificate, pc, lim)
		if err != nil {
			return nil, err
		}
		sum.Certificate, sum.Output, sum.N = cs, pc.outID, pc.out.n
	case b.Recompute != nil:
		if op == OpApply { // the delta is not among the proven inputs (SPEC §9.1)
			return nil, errf(ErrCert, "APPLY is certified by its piece table, not by recomputation")
		}
		proofs := b.Recompute.Proofs
		if len(proofs) != len(b.Inputs) {
			return nil, errf(ErrCert, "the proofs do not cover the receipt's inputs")
		}
		for k, p := range proofs {
			if p == nil || p.ID != b.Inputs[k] {
				return nil, errf(ErrCert, "the proofs do not cover the receipt's inputs")
			}
		}
		ins := make([]Input, 0, len(proofs))
		budget := lim.MaxSymbols // one budget for all the proofs together
		for _, p := range proofs {
			if p.Start != 0 || p.End != p.N {
				return nil, errf(ErrCert, "recomputation needs whole-sequence proofs")
			}
			codes, err := VerifyRangeMax(p, budget)
			if err != nil {
				return nil, wrapf(ErrCert, err, "")
			}
			budget -= uint64(len(codes)) // (at most budget: VerifyRangeMax refuses a longer claim)
			sum.RecomputedSymbols += uint64(len(codes))
			ins = append(ins, Input{p.Profile, codes})
		}
		prof, codes, err := RunOp(op, ins, b.Params, nil)
		if err != nil {
			return nil, wrapf(ErrCert, err, "derivation")
		}
		tr, err := Build(codes, prof)
		if err != nil {
			return nil, wrapf(ErrCert, err, "derivation")
		}
		if b.Recompute.Output.ID != tr.ID() {
			return nil, errf(ErrCert, "recomputed output differs")
		}
		sum.Output, sum.N = tr.ID(), tr.N
	default:
		return nil, errf(ErrCert, "nothing to verify")
	}
	rid, err := ReceiptID(op, b.Inputs, b.Params, sum.Output)
	if err != nil || rid != b.Receipt {
		return nil, errf(ErrCert, "receipt id does not match")
	}
	return sum, nil
}

// inputCertificates reads a bundle's "input_certificates" (none when absent): an object from
// sequence ids, as hex strings, to certificates, kept as JSON. Of two keys that spell one id, the
// later counts, as in the reference's dict.
func inputCertificates(raw json.RawMessage) (map[string]json.RawMessage, error) {
	out := map[string]json.RawMessage{}
	if raw == nil {
		return out, nil
	}
	bad := errf(ErrCert, "input_certificates must map sequence ids to certificates")
	dec := json.NewDecoder(bytes.NewReader(raw))
	if t, err := dec.Token(); err != nil || t != json.Delim('{') {
		return nil, bad
	}
	for dec.More() {
		t, err := dec.Token()
		if err != nil {
			return nil, bad
		}
		var v json.RawMessage
		if err := dec.Decode(&v); err != nil {
			return nil, bad
		}
		id, err := ParseHex(t.(string))
		if err != nil {
			return nil, errf(ErrCert, "malformed hex string")
		}
		out[string(id)] = v
	}
	return out, nil
}

// sortedHashSet lists the hashes of a set in byte order.
func sortedHashSet(set map[Hash]bool) []Hash {
	out := make([]Hash, 0, len(set))
	for h := range set {
		out = append(out, h)
	}
	sort.Slice(out, func(i, j int) bool { return bytes.Compare(out[i][:], out[j][:]) < 0 })
	return out
}

// receiptPieces is the piece table of a SLICE, CONCAT or APPLY derivation
// (gl1seq.certify.receipt_pieces); records is nil when the bundle carries no delta records.
func receiptPieces(op int, inputs []certTree, params []byte, records []HexBytes, refs map[Hash]certTree,
	p Profile) ([]certPiece, error) {
	switch op {
	case OpSlice:
		if len(params) != 16 || len(inputs) != 1 {
			return nil, errf(ErrCert, "slice takes one input and 16 parameter bytes")
		}
		s, e := rd64(params[:8]), rd64(params[8:])
		if s > e || e > inputs[0].n {
			return nil, errf(ErrCert, "slice out of range")
		}
		return []certPiece{{t: inputs[0], start: s, end: e}}, nil
	case OpConcat:
		if len(params) != 0 || len(inputs) == 0 { // the certificate's inputs share one profile
			return nil, errf(ErrCert, "concat takes one or more inputs of one profile and no parameters")
		}
		out := make([]certPiece, len(inputs))
		for k, t := range inputs {
			out[k] = certPiece{t: t, start: 0, end: t.n}
		}
		return out, nil
	case OpApply:
		if len(params) != 32 || len(inputs) != 1 {
			return nil, errf(ErrCert, "apply takes one input and a delta id")
		}
		if records == nil {
			return nil, errf(ErrCert, "the delta records do not hash to the delta id")
		}
		recs := make([][]byte, len(records))
		for i, r := range records {
			recs[i] = r
		}
		dt, err := BuildRTree(KindDelta, recs, true)
		if err != nil {
			return nil, wrapf(ErrCert, err, "delta records")
		}
		if id := dt.ID(); !bytes.Equal(id[:], params) {
			return nil, errf(ErrCert, "the delta records do not hash to the delta id")
		}
		return deltaPieces(inputs[0], recs, refs, p.Family())
	}
	return nil, errf(ErrCert, "only slice, concat and apply have piece tables")
}

// deltaPieces is the piece table of a delta's records over base (gl1seq.certify._delta_pieces):
// the base ranges between the edits, each insertion as a literal or, by reference, as a whole
// input of the certificate. The records must form a canonical script of the base (SPEC §8.1).
func deltaPieces(base certTree, records [][]byte, refs map[Hash]certTree, fam Family) ([]certPiece, error) {
	var out []certPiece
	var last, prevEnd uint64
	first := true
	shift := new(big.Int) // the running sum of |ins| - del (exact: a forged base may be 2^64 - 1 long)
	for _, r := range records {
		if len(r) < 8 {
			return nil, errf(ErrCert, "short delta record")
		}
		pos := uint64(r[0])<<32 | uint64(r[1])<<24 | uint64(r[2])<<16 | uint64(r[3])<<8 | uint64(r[4])
		var z uint64
		dl, i, err := ReadUvarint(r, 5)
		if err == nil {
			z, i, err = ReadUvarint(r, i)
		}
		if err != nil {
			return nil, wrapf(ErrCert, err, "delta record")
		}
		sb := Unzigzag(z)
		var ins certPiece
		var nIns uint64
		if i < len(r) && r[i] == TagRef {
			body := r[i+1:]
			var t certTree
			ok := false
			if len(body) == 32 {
				t, ok = refs[Hash(body)]
			}
			if !ok {
				return nil, errf(ErrCert, "by-reference insertion of a sequence the bundle does not carry")
			}
			if t.n <= LeafMax { // every input of the certificate has its profile
				return nil, errf(ErrCert, "by-reference insertion of another profile or too short")
			}
			ins, nIns = certPiece{t: t, start: 0, end: t.n}, t.n
		} else {
			d, err := DecodeDeltaRecord(r, fam, nil)
			if err != nil {
				return nil, wrapf(ErrCert, err, "delta record")
			}
			ins, nIns = certPiece{lit: true, codes: d.Ins}, uint64(len(d.Ins))
		}
		if big.NewInt(sb).Cmp(shift) != 0 {
			return nil, errf(ErrCert, "delta records: inconsistent shift_before")
		}
		if (!first && pos <= prevEnd) || (dl == 0 && nIns == 0) || dl > base.n || pos > base.n-dl {
			return nil, errf(ErrCert, "delta records are not a canonical script of the base")
		}
		if pos > last {
			out = append(out, certPiece{t: base, start: last, end: pos})
		}
		if nIns > 0 {
			out = append(out, ins)
		}
		last, prevEnd, first = pos+dl, pos+dl, false
		shift.Add(shift, new(big.Int).SetUint64(nIns))
		shift.Sub(shift, new(big.Int).SetUint64(dl))
	}
	if last < base.n {
		out = append(out, certPiece{t: base, start: last, end: base.n})
	}
	return out, nil
}

// normPieces drops empty pieces and joins adjacent literals (gl1seq.certify._norm). A range that
// ends before it starts has no length (the reference fails on it too).
func normPieces(pieces []certPiece) ([]certPiece, error) {
	var out []certPiece
	for _, p := range pieces {
		if !p.lit && p.start > p.end {
			return nil, errf(ErrCert, "piece outside its input")
		}
		if (p.lit && len(p.codes) == 0) || (!p.lit && p.start == p.end) {
			continue
		}
		if n := len(out); p.lit && n > 0 && out[n-1].lit {
			joined := make([]byte, 0, len(out[n-1].codes)+len(p.codes))
			out[n-1].codes = append(append(joined, out[n-1].codes...), p.codes...)
			continue
		}
		out = append(out, p)
	}
	return out, nil
}

// piecesEqual compares piece tables by value: a range by its input's header and its bounds, a
// literal by its codes.
func piecesEqual(a, b []certPiece) bool {
	if len(a) != len(b) {
		return false
	}
	for i := range a {
		x, y := a[i], b[i]
		if x.lit != y.lit {
			return false
		}
		if x.lit {
			if !bytes.Equal(x.codes, y.codes) {
				return false
			}
		} else if x.t != y.t || x.start != y.start || x.end != y.end {
			return false
		}
	}
	return true
}
