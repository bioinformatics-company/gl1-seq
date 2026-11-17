package gsq

import (
	"bytes"
	"encoding/json"
	"fmt"
	"sort"
	"strconv"
	"strings"
)

// Verifiable histories (SPEC §10.4). A history bundle is a branch's first-parent chain with a
// certificate for every change of one sequence:
//
//	{"gsq": 3, "kind": "history", "member": "chr21", "root_sequence": "0x..", "head": "0x..",
//	 "entries": [{"commit", "tree", "parents", "author", "time", "meta", "sequence",
//	              "member_proof": {...} | "view": {"seq", "layers"},
//	              "certified_receipt": {...} | "certificate": {...} + "input_certificates": {...}}]}
//
// VerifyHistory makes the checks of gl1seq.history.verify_history, in its order: every commit id
// recomputes from its fields (with the canonical metadata of SPEC §10.1) and every first parent is
// the previous commit; the stated sequence is the commit's (through a record proof of the ASSEMBLY
// member, through the view id, or the tree itself; a member history needs a member proof in every
// entry); every change of the sequence is certified: by a certified receipt for APPLY of the
// recorded delta to the previous sequence, assuming no other sequence canonical, when the commit's
// metadata records the edit script of this member from the previous sequence, and otherwise by a
// splice certificate whose first input is the previous sequence and whose other inputs are
// certified in input_certificates by certificates made of letters alone; the bundle's
// root_sequence and head, when present, are its first sequence and last commit; and the first
// sequence is the trusted root, when one is given. Hex fields are strict and sized. Error texts
// are the reference's.

// HistoryBundle is a history bundle, kept as JSON and read the way the verifier reads it.
type HistoryBundle struct {
	raw json.RawMessage
	f   jsonFields
}

// ParseHistoryBundle reads a JSON history bundle (a JSON text CheckJSONText accepts); its fields
// are read and checked by VerifyHistory.
func ParseHistoryBundle(data []byte) (*HistoryBundle, error) {
	if err := CheckJSONText(data); err != nil {
		return nil, wrapf(ErrHistory, err, "")
	}
	f, err := readFields(data)
	if err != nil {
		return nil, wrapf(ErrHistory, err, "bad history JSON")
	}
	return &HistoryBundle{append(json.RawMessage(nil), data...), f}, nil
}

// MarshalJSON writes the bundle as it was read.
func (b HistoryBundle) MarshalJSON() ([]byte, error) { return b.raw, nil }

// HistorySummary is what VerifyHistory reports (the fields of verify_history): the head commit,
// the root sequence, the head's sequence, the number of commits and of changes, and the member
// (nil for a history of a sequence or view tree).
type HistorySummary struct {
	Head     Hash    `json:"head"`
	Root     Hash    `json:"root"`
	Sequence Hash    `json:"sequence"`
	Commits  int     `json:"commits"`
	Changes  int     `json:"changes"`
	Member   *string `json:"member"`
}

// historyChange is a verified change: the certificate that proves it and the sequence before it.
type historyChange struct {
	cert *Certificate
	prev Hash
}

func herr(format string, a ...any) error { return errf(ErrHistory, format, a...) }

// entryError is an error met in entry k of a history, in a part of it (what) or in a nested
// certificate or receipt: it reads "gsq: history: entry k: [what: ]<the cause's text>", as the
// reference's messages do, and matches ErrHistory and the cause's class.
type entryError struct {
	k     int
	what  string
	cause error
}

func (e *entryError) Error() string {
	msg := e.cause.Error()
	if ge, ok := e.cause.(*gsqError); ok { // the cause's text without its "gsq: <class>: "
		msg = strings.TrimPrefix(msg, "gsq: "+ge.class.Error()+": ")
	}
	if e.what != "" {
		msg = e.what + ": " + msg
	}
	return fmt.Sprintf("gsq: history: entry %d: %s", e.k, msg)
}

func (e *entryError) Unwrap() []error { return []error{ErrHistory, e.cause} }

// entryErr is an error met in entry k.
func entryErr(k int, err error) error { return &entryError{k: k, cause: err} }

// VerifyHistory checks a history bundle (SPEC §10.4); trustedRoot, when not nil, is the root
// sequence id the client trusts. It sets no bound on the work; see VerifyHistoryMax.
func VerifyHistory(b *HistoryBundle, trustedRoot *Hash) (*HistorySummary, error) {
	return VerifyHistoryMax(b, trustedRoot, Unbounded)
}

// VerifyHistoryMax is VerifyHistory with the bounds of VerifyCertificateMax on each certificate
// and certified receipt.
func VerifyHistoryMax(b *HistoryBundle, trustedRoot *Hash, lim Limits) (*HistorySummary, error) {
	s, _, err := verifyHistory(b, trustedRoot, lim)
	return s, err
}

// LiftHistory verifies a history bundle, then carries intervals [a, b) of the root sequence
// through every certified change to the head (gl1seq.history.lift_history): for each interval, its
// images in the head's coordinates, in order (none if no change copies it whole, strict, or at
// all, loose). The images hold the same symbols as the root; no image is not a proof that the
// symbols are absent from the head. Each change is lifted through the certificate that verified
// it, from the previous sequence as its first input.
func LiftHistory(b *HistoryBundle, intervals []Interval, strict bool, trustedRoot *Hash) (*HistorySummary, [][]Interval, error) {
	return LiftHistoryMax(b, intervals, strict, trustedRoot, Unbounded)
}

// LiftHistoryMax is LiftHistory with the bounds of VerifyHistoryMax.
func LiftHistoryMax(b *HistoryBundle, intervals []Interval, strict bool, trustedRoot *Hash,
	lim Limits) (*HistorySummary, [][]Interval, error) {
	s, changes, err := verifyHistory(b, trustedRoot, lim)
	if err != nil {
		return nil, nil, err
	}
	for _, iv := range intervals {
		if iv[0] > iv[1] {
			return nil, nil, herr("intervals are [start, end) with start <= end")
		}
	}
	cur := make([][]Interval, len(intervals))
	for i, iv := range intervals {
		cur[i] = []Interval{iv}
	}
	for _, ch := range changes {
		pc, err := parseCert(ch.cert)
		if err != nil {
			return nil, nil, wrapf(ErrHistory, err, "")
		}
		k := -1 // the previous sequence's place among the inputs (verified to be the first)
		for i, id := range pc.ids {
			if id == ch.prev {
				k = i
				break
			}
		}
		segs := segmentsOf(ch.cert, pc)
		for i, imgs := range cur {
			next := []Interval{}
			if k >= 0 {
				for _, iv := range imgs {
					r, err := Lift(segs, []Interval{iv}, k, strict)
					if err != nil {
						return nil, nil, wrapf(ErrHistory, err, "")
					}
					next = append(next, r[0]...)
				}
				sort.Slice(next, func(a, b int) bool { return intervalLess(next[a], next[b]) })
			}
			cur[i] = next
		}
	}
	return s, cur, nil
}

// optString reads a field that is absent, null or a string (nil for the first two).
func optString(v json.RawMessage) (*string, bool) {
	if v == nil || isNull(v) {
		return nil, true
	}
	var s string
	if json.Unmarshal(v, &s) != nil {
		return nil, false
	}
	return &s, true
}

func sameString(a, b *string) bool { return (a == nil) == (b == nil) && (a == nil || *a == *b) }

// pyRepr is Python's repr of a string of printable ASCII characters, as the reference's messages
// write member names.
func pyRepr(s string) string {
	if q := strconv.Quote(s); len(q) == len(s)+2 && !containsByte(s, '\'') {
		return "'" + s + "'"
	}
	return strconv.Quote(s)
}

func containsByte(s string, c byte) bool {
	for i := 0; i < len(s); i++ {
		if s[i] == c {
			return true
		}
	}
	return false
}

// hexField reads a hex string as the reference's history reader does (_b: an optional 0x and an
// even number of hex digits), of exactly size bytes unless size is negative.
func hexField(raw json.RawMessage, size int) ([]byte, error) {
	var s string
	if raw == nil || isNull(raw) || json.Unmarshal(raw, &s) != nil {
		return nil, fmt.Errorf("expected a hex string")
	}
	b, err := ParseHex(s)
	if err != nil {
		return nil, fmt.Errorf("malformed hex string")
	}
	if size >= 0 && len(b) != size {
		return nil, fmt.Errorf("expected %d bytes, got %d", size, len(b))
	}
	return b, nil
}

// pyUint reads an integer as the reference's _uint does, with its messages: a JSON integer, or a
// string of at most 20 decimal digits, below 2^64; never a boolean or a fraction.
func pyUint(raw json.RawMessage, what string) (uint64, error) {
	t := string(bytes.TrimSpace(raw))
	if t == "true" || t == "false" {
		return 0, fmt.Errorf("%s must be an integer", what)
	}
	if t != "" && (t[0] == '-' || (t[0] >= '0' && t[0] <= '9')) && !strings.ContainsAny(t, ".eE") {
		if t[0] == '-' {
			if strings.Trim(t[1:], "0") == "" { // -0 is the integer 0
				return 0, nil
			}
			return 0, fmt.Errorf("%s must not be negative", what)
		}
		x, err := strconv.ParseUint(t, 10, 64)
		if err != nil {
			return 0, fmt.Errorf("%s must be below 2^64", what)
		}
		return x, nil
	}
	var s string
	if t != "" && t[0] == '"' && json.Unmarshal([]byte(t), &s) == nil && s != "" && len(s) <= 20 &&
		strings.Trim(s, "0123456789") == "" {
		x, err := strconv.ParseUint(s, 10, 64)
		if err != nil {
			return 0, fmt.Errorf("%s must be below 2^64", what)
		}
		return x, nil
	}
	return 0, fmt.Errorf("%s must be an integer below 2^64", what)
}

// jsonIntIs reports whether raw is the JSON integer want.
func jsonIntIs(raw json.RawMessage, want int64) bool {
	t := string(bytes.TrimSpace(raw))
	if t == "" || !(t[0] == '-' || (t[0] >= '0' && t[0] <= '9')) || strings.ContainsAny(t, ".eE") {
		return false
	}
	x, err := strconv.ParseInt(t, 10, 64)
	return err == nil && x == want
}

// entryCommit recomputes an entry's commit id from its fields (the try block of verify_history),
// in the reference's order: metadata, parents, tree, author, time.
func entryCommit(e jsonFields) (cid, tree Hash, parents []Hash, err error) {
	metaRaw, ok := e["meta"]
	if !ok {
		return cid, tree, nil, fmt.Errorf("missing field %q", "meta")
	}
	if isNull(metaRaw) {
		return cid, tree, nil, fmt.Errorf("commit without metadata")
	}
	canon, err := CanonicalJSONText(metaRaw)
	if err != nil {
		return cid, tree, nil, err
	}
	md := K([]byte{DMeta}, canon)
	praw, ok := e["parents"]
	if !ok {
		return cid, tree, nil, fmt.Errorf("missing field %q", "parents")
	}
	var plist []json.RawMessage
	if isNull(praw) || json.Unmarshal(praw, &plist) != nil {
		return cid, tree, nil, fmt.Errorf("parents must be a list")
	}
	t, err := hexField(e["tree"], 32)
	if err != nil {
		return cid, tree, nil, err
	}
	copy(tree[:], t)
	parents = make([]Hash, len(plist))
	for i, x := range plist {
		p, err := hexField(x, 32)
		if err != nil {
			return cid, tree, nil, err
		}
		copy(parents[i][:], p)
	}
	ab, err := hexField(e["author"], 20)
	if err != nil {
		return cid, tree, nil, err
	}
	var author [20]byte
	copy(author[:], ab)
	t64, err := pyUint(e["time"], "commit time")
	if err != nil {
		return cid, tree, nil, err
	}
	cid, err = CommitID(tree, parents, author, t64, md)
	if err != nil {
		return cid, tree, nil, fmt.Errorf("a commit has at most 8 parents")
	}
	return cid, tree, parents, nil
}

// editScript returns the "edit_script" object of an entry's metadata, nil when there is none.
func editScript(meta json.RawMessage) jsonFields {
	m, err := readFields(meta)
	if err != nil {
		return nil
	}
	es, err := readFields(m["edit_script"])
	if err != nil {
		return nil
	}
	return es
}

// recordsScript reports whether commit metadata records the edit script of member from the
// sequence prev (gl1seq.history._records_script).
func recordsScript(meta json.RawMessage, member *string, prev Hash) bool {
	es := editScript(meta)
	if es == nil {
		return false
	}
	if m, ok := optString(es["member"]); !ok || !sameString(m, member) {
		return false
	}
	base, err := hexField(es["base"], -1)
	return err == nil && bytes.Equal(base, prev[:])
}

// entryInputCertificates reads an entry's "input_certificates" as the reference does
// (e.get("input_certificates") or {}, keys read as 32-byte ids): absent, or a value Python counts
// as false, is empty; any other value must be an object. Of two keys that spell one id, the later
// counts. ok is false when the value is not an object; err reports a key that is not an id.
func entryInputCertificates(raw json.RawMessage) (certs map[Hash]json.RawMessage, ok bool, err error) {
	certs = map[Hash]json.RawMessage{}
	if raw == nil {
		return certs, true, nil
	}
	var v any
	dec := json.NewDecoder(bytes.NewReader(raw))
	dec.UseNumber()
	if dec.Decode(&v) != nil {
		return nil, false, nil
	}
	switch x := v.(type) {
	case nil:
		return certs, true, nil
	case bool:
		return certs, !x, nil
	case string:
		return certs, x == "", nil
	case json.Number:
		i, err := x.Int64()
		return certs, err == nil && i == 0, nil
	case []any:
		return certs, len(x) == 0, nil
	}
	dec = json.NewDecoder(bytes.NewReader(raw)) // an object: its keys in order
	if t, err := dec.Token(); err != nil || t != json.Delim('{') {
		return nil, false, nil
	}
	for dec.More() {
		t, err := dec.Token()
		if err != nil {
			return nil, false, nil
		}
		var cert json.RawMessage
		if err := dec.Decode(&cert); err != nil {
			return nil, false, nil
		}
		key, _ := json.Marshal(t.(string))
		id, err := hexField(key, 32)
		if err != nil {
			return nil, true, err
		}
		certs[Hash(id)] = cert
	}
	return certs, true, nil
}

func verifyHistory(b *HistoryBundle, trusted *Hash, lim Limits) (*HistorySummary, []historyChange, error) {
	f := b.f
	if lenientInt(f["gsq"]) != 3 || lenientString(f["kind"]) != "history" {
		return nil, nil, herr("not a gl1-seq history bundle")
	}
	member, ok := optString(f["member"])
	if !ok {
		return nil, nil, herr("member must be a name or null")
	}
	var entries []json.RawMessage
	if v := f["entries"]; v == nil || json.Unmarshal(v, &entries) != nil || len(entries) == 0 {
		return nil, nil, herr("empty history")
	}
	var prevCommit, prevSid, root Hash
	changes := []historyChange{}
	for k, raw := range entries {
		e, err := readFields(raw)
		if err != nil {
			return nil, nil, herr("entry %d is not an object", k)
		}
		cid, tree, parents, err := entryCommit(e)
		if err != nil {
			return nil, nil, entryErr(k, err)
		}
		commit, err := hexField(e["commit"], 32)
		if err != nil {
			return nil, nil, entryErr(k, err)
		}
		if !bytes.Equal(cid[:], commit) {
			return nil, nil, herr("entry %d: commit id does not hash from its fields", k)
		}
		if k > 0 && (len(parents) == 0 || parents[0] != prevCommit) {
			return nil, nil, herr("entry %d: first parent is not the previous commit", k)
		}
		var sid Hash
		if v, ok := e["member_proof"]; ok {
			pf, err := readFields(v)
			if err != nil {
				return nil, nil, &entryError{k, "member proof", err}
			}
			rt, err := hexField(pf["rtree"], 32)
			if err != nil {
				return nil, nil, entryErr(k, err)
			}
			if !bytes.Equal(rt, tree[:]) || !jsonIntIs(pf["rkind"], KindAssembly) {
				return nil, nil, herr("entry %d: the member proof is not for the commit's assembly", k)
			}
			p := new(RecordProof) // read as records.verify_index reads it
			if err := p.UnmarshalJSON(v); err != nil {
				return nil, nil, &entryError{k, "member proof", err}
			}
			rec, err := VerifyIndex(p)
			if err != nil {
				return nil, nil, &entryError{k, "member proof", err}
			}
			name, s, _, _, err := ParseAssemblyRecord(rec)
			if err != nil {
				return nil, nil, &entryError{k, "member proof", err}
			}
			if member == nil || name != *member {
				return nil, nil, herr("entry %d: the proof shows member %s", k, pyRepr(name))
			}
			sid = s
		} else if v, ok := e["view"]; ok {
			vf, err := readFields(v)
			if err != nil {
				return nil, nil, &entryError{k, "view", err}
			}
			seq, err := hexField(vf["seq"], 32)
			if err != nil {
				return nil, nil, entryErr(k, err)
			}
			copy(sid[:], seq)
			var xs []json.RawMessage
			if lr, ok := vf["layers"]; !ok || isNull(lr) || json.Unmarshal(lr, &xs) != nil {
				return nil, nil, herr("entry %d: view: the layers are a list of [kind, id]", k)
			}
			layers := make([]Layer, len(xs))
			for i, x := range xs {
				var pair []json.RawMessage
				if json.Unmarshal(x, &pair) != nil || len(pair) != 2 {
					return nil, nil, herr("entry %d: view: a layer is [kind, id]", k)
				}
				kind, err := pyUint(pair[0], "layer kind")
				if err != nil {
					return nil, nil, entryErr(k, err)
				}
				if kind > 255 {
					return nil, nil, herr("entry %d: view: a layer kind is a byte", k)
				}
				id, err := hexField(pair[1], 32)
				if err != nil {
					return nil, nil, entryErr(k, err)
				}
				layers[i].Kind = int(kind)
				copy(layers[i].ID[:], id)
			}
			vid, err := ViewID(sid, layers)
			if err != nil {
				return nil, nil, &entryError{k, "view", err}
			}
			if vid != tree {
				return nil, nil, herr("entry %d: view id mismatch", k)
			}
		} else {
			if member != nil {
				return nil, nil, herr("entry %d: a member history needs a member proof", k)
			}
			sid = tree
		}
		stated, err := hexField(e["sequence"], 32)
		if err != nil {
			return nil, nil, entryErr(k, err)
		}
		if !bytes.Equal(stated, sid[:]) {
			return nil, nil, herr("entry %d: stated sequence differs from the tree's", k)
		}
		if k == 0 {
			root = sid
		} else if sid != prevSid {
			ch, err := verifyChange(k, e, member, prevSid, sid, lim)
			if err != nil {
				return nil, nil, err
			}
			changes = append(changes, ch)
		}
		prevCommit, prevSid = cid, sid
	}
	if v, ok := f["root_sequence"]; ok {
		rs, err := hexField(v, 32)
		if err != nil {
			return nil, nil, herr("root_sequence: %v", err)
		}
		if !bytes.Equal(rs, root[:]) {
			return nil, nil, herr("root_sequence is not the first entry's sequence")
		}
	}
	if v, ok := f["head"]; ok {
		hd, err := hexField(v, 32)
		if err != nil {
			return nil, nil, herr("head: %v", err)
		}
		if !bytes.Equal(hd, prevCommit[:]) {
			return nil, nil, herr("head is not the last entry's commit")
		}
	}
	if trusted != nil && root != *trusted {
		return nil, nil, herr("the history does not start at the trusted root")
	}
	return &HistorySummary{Head: prevCommit, Root: root, Sequence: prevSid, Commits: len(entries),
		Changes: len(changes), Member: member}, changes, nil
}

// verifyChange checks the certificate of entry k's change from prev to sid.
func verifyChange(k int, e jsonFields, member *string, prev, sid Hash, lim Limits) (historyChange, error) {
	ch := historyChange{prev: prev}
	extra, ok, err := entryInputCertificates(e["input_certificates"])
	if !ok {
		return ch, herr("entry %d: input_certificates must be an object", k)
	}
	if err != nil {
		return ch, entryErr(k, err)
	}
	_, hasCert := e["certificate"]
	_, hasReceipt := e["certified_receipt"]
	if hasCert && hasReceipt { // one proof per change, so that the verified one is the one lifted through
		return ch, herr("entry %d: a change carries one proof, a certified receipt or a certificate", k)
	}
	switch {
	case recordsScript(e["meta"], member, prev):
		// the commit names its edit script: only a certified receipt for exactly that script
		// certifies it (a plain certificate would prove some piece table, not this one)
		v := e["certified_receipt"]
		rf, err := readFields(v)
		if err != nil {
			return ch, herr("entry %d: the commit records an edit script but carries no certified receipt", k)
		}
		applies := lenientString(rf["op"]) == "apply"
		if applies {
			var ins []json.RawMessage
			if raw, ok := rf["inputs"]; ok && (isNull(raw) || json.Unmarshal(raw, &ins) != nil) {
				return ch, herr("entry %d: the receipt's inputs are a list", k)
			}
			ids := make([][]byte, len(ins))
			for i, x := range ins {
				if ids[i], err = hexField(x, 32); err != nil {
					return ch, entryErr(k, err)
				}
			}
			applies = len(ids) == 1 && bytes.Equal(ids[0], prev[:])
		}
		if !applies {
			return ch, herr("entry %d: the receipt does not apply a delta to the previous sequence", k)
		}
		delta, err := hexField(editScript(e["meta"])["delta"], 32)
		if err != nil {
			return ch, entryErr(k, err)
		}
		params, err := hexField(rf["params"], 32)
		if err != nil {
			return ch, entryErr(k, err)
		}
		if !bytes.Equal(delta, params) {
			return ch, herr("entry %d: the receipt is not the edit the commit records", k)
		}
		rb, err := ParseReceiptBundle(v)
		if err != nil {
			return ch, entryErr(k, err)
		}
		if len(extra) > 0 && rb.InputCertificates == nil { // bundles of v3.1.0 kept them on the entry
			rb.InputCertificates = e["input_certificates"]
		}
		s, err := VerifyReceiptBundleMax(rb, lim)
		if err != nil {
			return ch, entryErr(k, err)
		}
		if s.Output != sid {
			return ch, herr("entry %d: the receipt's output is not the commit's sequence", k)
		}
		for _, x := range s.AssumesCanonical {
			if x != prev {
				return ch, herr("entry %d: inserted sequence %s is not certified from its letters", k, x.Hex())
			}
		}
		if rb.Certificate == nil { // (an APPLY receipt is certified by its piece table only)
			return ch, herr("entry %d: the receipt carries no certificate", k)
		}
		ch.cert = rb.Certificate
	case hasCert:
		c, err := ParseCertificate(e["certificate"])
		if err != nil {
			return ch, entryErr(k, err)
		}
		s, err := VerifyCertificateMax(c, lim)
		if err != nil {
			return ch, entryErr(k, err)
		}
		if s.Output != sid {
			return ch, herr("entry %d: the certificate's output is not the commit's sequence", k)
		}
		if len(s.Inputs) == 0 || s.Inputs[0] != prev {
			return ch, herr("entry %d: the certificate's first input must be the previous sequence", k)
		}
		seen := map[Hash]bool{prev: true}
		for _, x := range s.Inputs[1:] {
			if seen[x] {
				continue
			}
			seen[x] = true
			raw, ok := extra[x]
			if !ok || isNull(raw) {
				return ch, herr("entry %d: input %s is neither the previous sequence nor certified", k, x.Hex())
			}
			ic, err := ParseCertificate(raw)
			if err != nil {
				return ch, entryErr(k, err)
			}
			si, err := VerifyCertificateMax(ic, lim)
			if err != nil {
				return ch, entryErr(k, err)
			}
			if si.Output != x || len(si.Inputs) > 0 {
				return ch, herr("entry %d: inserted sequence must be built from letters alone", k)
			}
		}
		ch.cert = c
	case hasReceipt:
		return ch, herr("entry %d: a certified receipt for an edit script the commit does not record", k)
	default:
		return ch, herr("entry %d: an uncertified change", k)
	}
	return ch, nil
}
