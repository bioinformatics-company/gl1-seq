package gsq

// Derivation receipts (SPEC §9):
//
//	receipt id = K(0x05 | op:u8 | n_inputs:u8 | inputs (32 bytes each) | K(params) | output id:32)

const (
	OpSlice     = 1 // params = start:u64 | end:u64
	OpConcat    = 2 // params = (empty)
	OpRevcomp   = 3 // params = (empty)
	OpTranslate = 4 // params = frame:u8 | table:u8 | to_stop:u8
	OpApply     = 5 // params = delta rtree id:32
	OpConvert   = 6 // params = to_profile:u8
)

// OpNames maps op ids to their names.
var OpNames = map[int]string{OpSlice: "slice", OpConcat: "concat", OpRevcomp: "revcomp",
	OpTranslate: "translate", OpApply: "apply", OpConvert: "convert"}

// ReceiptID is K(0x05 | op | n | inputs | K(params) | output).
func ReceiptID(op int, inputs []Hash, params []byte, output Hash) (Hash, error) {
	if op < 0 || op > 255 || len(inputs) > 255 {
		return Hash{}, errf(ErrDerive, "op or input count out of range")
	}
	var k Keccak
	k.Write([]byte{DDeriv, byte(op), byte(len(inputs))})
	for _, in := range inputs {
		k.Write(in[:])
	}
	ph := K(params)
	k.Write(ph[:])
	k.Write(output[:])
	return k.Sum(), nil
}

// SliceParams is start:u64 | end:u64.
func SliceParams(start, end uint64) []byte { return append(u64be(start), u64be(end)...) }

// TranslateParams is frame:u8 | table:u8 | to_stop:u8.
func TranslateParams(frame, table int, toStop bool) []byte {
	ts := byte(0)
	if toStop {
		ts = 1
	}
	return []byte{byte(frame), byte(table), ts}
}

// RevComp reverses nucleotide codes and complements each one.
func RevComp(codes []byte) []byte {
	out := make([]byte, len(codes))
	for i, c := range codes {
		out[len(codes)-1-i] = ComplementCode(c)
	}
	return out
}

// NCBI standard code (table 1) in TCAG order; table 11 has the same amino acids.
const aaTable1 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

var (
	codonAA  [16][16][16]byte // nuc codes of an unambiguous codon -> protein code
	aaCode   [256]byte
	xCode    byte
	stopCode byte
)

func init() {
	for i := 0; i < len(AALetters); i++ {
		aaCode[AALetters[i]] = byte(i)
	}
	xCode, stopCode = aaCode['X'], aaCode['*']
	bit := map[byte]byte{'T': 8, 'C': 2, 'A': 1, 'G': 4}
	order := "TCAG"
	i := 0
	for a := 0; a < 4; a++ {
		for b := 0; b < 4; b++ {
			for c := 0; c < 4; c++ {
				codonAA[bit[order[a]]][bit[order[b]]][bit[order[c]]] = aaCode[aaTable1[i]]
				i++
			}
		}
	}
}

// TranslateCodon translates one codon of nucleotide codes: an ambiguous codon translates to the
// one residue all of its expansions share, else X; a codon with a gap code is X.
func TranslateCodon(c1, c2, c3 byte) byte {
	if c1 == 0 || c2 == 0 || c3 == 0 || c1 > 15 || c2 > 15 || c3 > 15 {
		return xCode
	}
	res := -1
	for _, a := range [4]byte{1, 2, 4, 8} {
		if c1&a == 0 {
			continue
		}
		for _, b := range [4]byte{1, 2, 4, 8} {
			if c2&b == 0 {
				continue
			}
			for _, c := range [4]byte{1, 2, 4, 8} {
				if c3&c == 0 {
					continue
				}
				aa := int(codonAA[a][b][c])
				if res >= 0 && res != aa {
					return xCode
				}
				res = aa
			}
		}
	}
	return byte(res)
}

// Translate translates nucleotide codes from frame (0..2) with NCBI table 1 or 11. With toStop
// the output ends before the first stop codon; otherwise stops appear as '*'.
func Translate(codes []byte, frame, table int, toStop bool) ([]byte, error) {
	if table != 1 && table != 11 {
		return nil, errf(ErrDerive, "supported genetic codes: 1, 11")
	}
	var out []byte
	for i := frame; i+2 < len(codes); i += 3 {
		aa := TranslateCodon(codes[i], codes[i+1], codes[i+2])
		if toStop && aa == stopCode {
			break
		}
		out = append(out, aa)
	}
	if out == nil {
		out = []byte{}
	}
	return out, nil
}

// Input is one derivation input.
type Input struct {
	Profile Profile
	Codes   []byte
}

// DeltaResolver returns the edit script of a DELTA record tree, with every record checked against
// the base family (FromRecords).
type DeltaResolver func(delta Hash, fam Family) ([]Edit, error)

// paramLen is the exact parameter length of each op.
var paramLen = map[int]int{OpSlice: 16, OpConcat: 0, OpRevcomp: 0, OpTranslate: 3, OpApply: 32, OpConvert: 1}

// RunOp evaluates a derivation and returns the output profile and codes. It applies the rules of
// SPEC §9, as GsqOps.output_length_ok does: exact parameter lengths, one input except for CONCAT
// (one or more), TRANSLATE frames 0..2, tables 1 and 11 and to_stop 0 or 1, CONVERT between DNA and
// RNA only. (The published gl1seq.derive.run checked less; see README, "Notes on the reference and
// the spec".)
func RunOp(op int, inputs []Input, params []byte, resolveDelta DeltaResolver) (Profile, []byte, error) {
	want, ok := paramLen[op]
	if !ok {
		return 0, nil, errf(ErrDerive, "unknown op %d", op)
	}
	if len(params) != want {
		return 0, nil, errf(ErrDerive, "%s takes %d parameter bytes, not %d", OpNames[op], want, len(params))
	}
	if len(inputs) == 0 || (op != OpConcat && len(inputs) != 1) {
		return 0, nil, errf(ErrDerive, "%s takes one input (concat: one or more)", OpNames[op])
	}
	in := inputs[0]
	switch op {
	case OpSlice:
		s, e := rd64(params[:8]), rd64(params[8:16])
		if s > e || e > uint64(len(in.Codes)) {
			return 0, nil, errf(ErrDerive, "slice out of range")
		}
		return in.Profile, append([]byte(nil), in.Codes[s:e]...), nil
	case OpConcat:
		var out []byte
		for _, x := range inputs {
			if x.Profile != in.Profile {
				return 0, nil, errf(ErrDerive, "concat needs one profile")
			}
			out = append(out, x.Codes...)
		}
		return in.Profile, out, nil
	case OpRevcomp:
		if in.Profile.Family() != Nuc {
			return 0, nil, errf(ErrDerive, "revcomp needs a nucleotide profile")
		}
		return in.Profile, RevComp(in.Codes), nil
	case OpTranslate:
		if in.Profile.Family() != Nuc {
			return 0, nil, errf(ErrDerive, "translate needs a nucleotide profile")
		}
		if params[0] > 2 {
			return 0, nil, errf(ErrDerive, "translate frames are 0, 1 and 2")
		}
		if params[2] > 1 { // one receipt id per derivation
			return 0, nil, errf(ErrDerive, "translate to_stop is 0 or 1")
		}
		out, err := Translate(in.Codes, int(params[0]), int(params[1]), params[2] == 1)
		return PROTEIN, out, err
	case OpApply:
		if resolveDelta == nil {
			return 0, nil, errf(ErrDerive, "apply needs a delta resolver")
		}
		var id Hash
		copy(id[:], params)
		edits, err := resolveDelta(id, in.Profile.Family()) // alphabet and family checked
		if err != nil {
			return 0, nil, err
		}
		out, err := Apply(in.Codes, edits) // every edit inside the base
		return in.Profile, out, err
	}
	to := Profile(params[0]) // OpConvert
	if !(in.Profile == DNA && to == RNA) && !(in.Profile == RNA && to == DNA) {
		return 0, nil, errf(ErrDerive, "convert turns DNA into RNA or RNA into DNA")
	}
	return to, in.Codes, nil
}
