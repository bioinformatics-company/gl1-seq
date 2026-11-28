package gsq

import (
	"encoding/binary"
	"encoding/hex"
	"errors"
	"fmt"
	"strings"
)

// SpecVersion is the version byte inside sequence and record-tree ids.
const SpecVersion = 3

// Domain tags: the first byte of every hashed preimage (SPEC §1.1).
const (
	DLeaf    = 0x00 // sequence leaf or record page: K(0x00 | leaf)
	DNode    = 0x01 // internal node (its bytes start with 0x01)
	DSeq     = 0x02 // sequence id
	DRTree   = 0x03 // record-tree id
	DView    = 0x04 // sequence + annotation layers
	DDeriv   = 0x05 // derivation receipt
	DCommit  = 0x06 // commit
	DRecFlag = 0x07 // per-record hash used only for page boundaries
	DMeta    = 0x08 // metadata digest
	DAlias   = 0x09 // reserved: external alias claims
)

// Hash is a 32-byte Keccak-256 digest. It marshals to and from "0x"-prefixed hex.
type Hash [32]byte

// K is Keccak-256 of the concatenation of its arguments.
func K(parts ...[]byte) Hash { return Keccak256(parts...) }

// Hex returns "0x" followed by 64 lowercase hex digits.
func (h Hash) Hex() string { return "0x" + hex.EncodeToString(h[:]) }

func (h Hash) String() string { return h.Hex() }

// MarshalText implements encoding.TextMarshaler.
func (h Hash) MarshalText() ([]byte, error) { return []byte(h.Hex()), nil }

// UnmarshalText implements encoding.TextUnmarshaler ("0x" prefix optional).
func (h *Hash) UnmarshalText(b []byte) error {
	v, err := ParseHex(string(b))
	if err != nil {
		return err
	}
	if len(v) != 32 {
		return fmt.Errorf("gsq: expected 32 bytes, got %d", len(v))
	}
	copy(h[:], v)
	return nil
}

// ParseHash parses a 32-byte hex string ("0x" prefix optional).
func ParseHash(s string) (Hash, error) {
	var h Hash
	err := h.UnmarshalText([]byte(s))
	return h, err
}

// HexBytes is a byte string that marshals to and from "0x"-prefixed hex.
type HexBytes []byte

// MarshalText implements encoding.TextMarshaler.
func (b HexBytes) MarshalText() ([]byte, error) { return []byte(Hex(b)), nil }

// UnmarshalText implements encoding.TextUnmarshaler ("0x" prefix optional).
func (b *HexBytes) UnmarshalText(t []byte) error {
	v, err := ParseHex(string(t))
	if err != nil {
		return err
	}
	*b = v
	return nil
}

// Hex returns "0x" followed by the lowercase hex digits of b.
func Hex(b []byte) string { return "0x" + hex.EncodeToString(b) }

// ParseHex decodes hex digits with an optional "0x" prefix.
func ParseHex(s string) ([]byte, error) {
	s = strings.TrimPrefix(s, "0x")
	v, err := hex.DecodeString(s)
	if err != nil {
		return nil, fmt.Errorf("gsq: bad hex: %w", err)
	}
	return v, nil
}

// Mix64 is the SplitMix64 finalizer, a bijection on 64-bit words.
func Mix64(z uint64) uint64 {
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9
	z = (z ^ (z >> 27)) * 0x94D049BB133111EB
	return z ^ (z >> 31)
}

// Seed returns the public 64-bit seed of a label: the first 8 bytes of K("gl1seq/v3/" | label).
func Seed(label string) uint64 {
	h := K([]byte("gl1seq/v3/" + label))
	return binary.BigEndian.Uint64(h[:8])
}

// be64 reads the first 8 bytes of a hash as a big-endian u64.
func be64(h *Hash) uint64 { return binary.BigEndian.Uint64(h[:8]) }

func u16be(x int) []byte {
	return []byte{byte(x >> 8), byte(x)}
}

func u64be(x uint64) []byte {
	var b [8]byte
	binary.BigEndian.PutUint64(b[:], x)
	return b[:]
}

func rd16(b []byte) int    { return int(b[0])<<8 | int(b[1]) }
func rd32(b []byte) uint32 { return binary.BigEndian.Uint32(b) }
func rd64(b []byte) uint64 { return binary.BigEndian.Uint64(b) }
func ceilDiv(a, b int) int { return (a + b - 1) / b }

// Error classes. Every error returned by this package matches one of these with errors.Is and
// reads "gsq: <class>: <detail>"; an error caused by another one also matches (and shows) it.
var (
	ErrNormalize = errors.New("normalization")
	ErrLeaf      = errors.New("leaf")
	ErrNode      = errors.New("node")
	ErrTree      = errors.New("tree")
	ErrProof     = errors.New("proof")
	ErrRecord    = errors.New("record")
	ErrDelta     = errors.New("delta")
	ErrDerive    = errors.New("derive")
	ErrMeta      = errors.New("metadata")
	ErrBinary    = errors.New("binary")      // binary encodings (SPEC §6.1)
	ErrCert      = errors.New("certificate") // splice certificates and certified receipts (SPEC §9.1)
	ErrHistory   = errors.New("history")     // verifiable histories (SPEC §10.4)
	ErrJSON      = errors.New("json")        // JSON text a gl1-seq reader refuses (CheckJSONText)
)

type gsqError struct {
	class  error
	detail string
	inner  error
}

func (e *gsqError) Error() string {
	var b strings.Builder
	b.WriteString("gsq: ")
	b.WriteString(e.class.Error())
	if e.detail != "" {
		b.WriteString(": ")
		b.WriteString(e.detail)
	}
	if e.inner != nil {
		in := strings.TrimPrefix(e.inner.Error(), "gsq: ")
		b.WriteString(": ")
		b.WriteString(strings.TrimPrefix(in, e.class.Error()+": "))
	}
	return b.String()
}

func (e *gsqError) Unwrap() []error {
	if e.inner == nil {
		return []error{e.class}
	}
	return []error{e.class, e.inner}
}

func errf(class error, format string, a ...any) error {
	return &gsqError{class: class, detail: fmt.Sprintf(format, a...)}
}

// wrapf is errf for an error caused by inner.
func wrapf(class, inner error, format string, a ...any) error {
	return &gsqError{class: class, detail: fmt.Sprintf(format, a...), inner: inner}
}
