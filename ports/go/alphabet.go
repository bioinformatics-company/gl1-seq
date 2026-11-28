package gsq

import (
	"fmt"
	"strings"
)

// Family groups profiles that share every encoding (SPEC §2).
type Family uint8

const (
	FamilyNone Family = iota // "any family" where a function accepts an optional family
	Nuc                      // nucleotides: codes 0..15, IUPAC bit mask
	AA                       // amino acids: codes 0..27
	Byte                     // text: codes 0x21..0x7E
)

func (f Family) String() string {
	switch f {
	case Nuc:
		return "nuc"
	case AA:
		return "aa"
	case Byte:
		return "byte"
	}
	return "none"
}

// codeRange is the inclusive range of codes a family admits.
func (f Family) codeRange() (lo, hi byte) {
	switch f {
	case Nuc:
		return 0, 15
	case AA:
		return 0, 27
	case Byte:
		return 0x21, 0x7E
	}
	return 1, 0
}

// Profile is a sequence profile id (SPEC §2).
type Profile uint8

const (
	DNA     Profile = 1
	RNA     Profile = 2
	PROTEIN Profile = 3
	TEXT    Profile = 4
)

const (
	// NucLetters renders nucleotide codes (NCBI4na order); RNA renders code 8 as U.
	NucLetters = "-ACMGRSVTWYHKDBN"
	rnaLetters = "-ACMGRSVUWYHKDBN"
	// AALetters renders protein codes: gap, the 20 standard residues, B Z J U O X and stop.
	AALetters = "-ACDEFGHIKLMNPQRSTVWYBZJUOX*"
)

// Valid reports whether p is one of the four defined profiles.
func (p Profile) Valid() bool { return p >= DNA && p <= TEXT }

// Family returns the profile's family (FamilyNone for an undefined profile).
func (p Profile) Family() Family {
	switch p {
	case DNA, RNA:
		return Nuc
	case PROTEIN:
		return AA
	case TEXT:
		return Byte
	}
	return FamilyNone
}

// Name returns "dna", "rna", "protein" or "text".
func (p Profile) Name() string {
	switch p {
	case DNA:
		return "dna"
	case RNA:
		return "rna"
	case PROTEIN:
		return "protein"
	case TEXT:
		return "text"
	}
	return fmt.Sprintf("profile(%d)", uint8(p))
}

func (p Profile) String() string { return p.Name() }

// Letters returns the render table (code -> letter); empty for TEXT, which renders bytes as
// themselves.
func (p Profile) Letters() string {
	switch p {
	case DNA:
		return NucLetters
	case RNA:
		return rnaLetters
	case PROTEIN:
		return AALetters
	}
	return ""
}

// ProfileByName resolves "dna", "rna", "protein" or "text" (case-insensitive).
func ProfileByName(name string) (Profile, error) {
	switch strings.ToLower(name) {
	case "dna":
		return DNA, nil
	case "rna":
		return RNA, nil
	case "protein":
		return PROTEIN, nil
	case "text":
		return TEXT, nil
	}
	return 0, fmt.Errorf("gsq: unknown profile %q", name)
}

var luts [5][256]byte // per profile: byte -> code, 0xFF when unmapped

func init() {
	for p := DNA; p <= TEXT; p++ {
		lut := &luts[p]
		for i := range lut {
			lut[i] = 0xFF
		}
		switch p.Family() {
		case Nuc:
			for c := 0; c < len(NucLetters); c++ {
				lut[NucLetters[c]] = byte(c)
			}
			lut['U'] = 8 // U and T share code 8; the profile decides how it renders
		case AA:
			for c := 0; c < len(AALetters); c++ {
				lut[AALetters[c]] = byte(c)
			}
		case Byte:
			for b := 0x21; b < 0x7F; b++ {
				lut[b] = byte(b)
			}
		}
	}
}

// Run is a half-open run [Start, Start+Len) of symbols, used for soft masks.
type Run struct {
	Start int
	Len   int
}

func isWS(c byte) bool { return c == ' ' || c == '\t' || c == '\n' || c == '\r' }

// Normalize turns input bytes into codes plus the soft-mask runs of lowercase letters (SPEC §2):
// remove the whitespace bytes 0x20 0x09 0x0A 0x0D; for nucleotide and protein profiles record
// every maximal run of a-z and fold it to A-Z; map every byte through the profile table and
// reject any byte without a code. TEXT is case-sensitive and has no mask.
func Normalize(data []byte, p Profile) ([]byte, []Run, error) {
	if !p.Valid() {
		return nil, nil, errf(ErrNormalize, "unknown profile %d", uint8(p))
	}
	lut := &luts[p]
	fold := p.Family() != Byte
	codes := make([]byte, 0, len(data))
	var mask []Run
	inLower := false
	for _, c := range data {
		if isWS(c) {
			continue
		}
		pos := len(codes)
		if fold && c >= 'a' && c <= 'z' {
			if inLower {
				mask[len(mask)-1].Len++
			} else {
				mask = append(mask, Run{pos, 1})
				inLower = true
			}
			c -= 'a' - 'A'
		} else {
			inLower = false
		}
		v := lut[c]
		if v == 0xFF {
			return nil, nil, errf(ErrNormalize, "byte 0x%02x at position %d is not in the %s alphabet", c, pos, p.Name())
		}
		codes = append(codes, v)
	}
	return codes, mask, nil
}

// Render returns the letters of codes under profile p (codes must be valid for p).
func Render(codes []byte, p Profile) string { return string(RenderBytes(codes, p)) }

// RenderBytes is Render returning bytes.
func RenderBytes(codes []byte, p Profile) []byte {
	out := make([]byte, len(codes))
	if p.Family() == Byte {
		copy(out, codes)
		return out
	}
	letters := p.Letters()
	for i, c := range codes {
		if int(c) < len(letters) {
			out[i] = letters[c]
		} else {
			out[i] = '?'
		}
	}
	return out
}

// ComplementCode complements a nucleotide code: the bit permutation A<->T, C<->G.
func ComplementCode(c byte) byte {
	return (c&1)<<3 | (c&8)>>3 | (c&2)<<1 | (c&4)>>1
}
