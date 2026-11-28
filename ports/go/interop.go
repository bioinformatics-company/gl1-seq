package gsq

import (
	"crypto/md5"
	"crypto/sha512"
	"encoding/base64"
	"encoding/hex"
)

// Interoperability aliases (SPEC §11): GA4GH refget, MD5 (refget v1, CRAM M5) and CIDs.

// RefgetText returns the letters a refget digest covers, and false when the sequence has no
// refget digest: every symbol must render as a letter A-Z (no gap, stop, digit or lower-case TEXT
// byte), as GsqAlias checks on chain. The empty sequence has the digest of the empty string.
func RefgetText(codes []byte, p Profile) ([]byte, bool) {
	txt := RenderBytes(codes, p)
	for _, c := range txt {
		if c < 'A' || c > 'Z' {
			return nil, false
		}
	}
	return txt, true
}

// SHA512t24u is base64url(SHA-512(data)[0:24]) without padding.
func SHA512t24u(data []byte) string {
	d := sha512.Sum512(data)
	return base64.RawURLEncoding.EncodeToString(d[:24])
}

// RefgetID is the GA4GH refget v2 identifier "SQ." + sha512t24u(letters).
func RefgetID(codes []byte, p Profile) (string, bool) {
	t, ok := RefgetText(codes, p)
	if !ok {
		return "", false
	}
	return "SQ." + SHA512t24u(t), true
}

// MD5ID is the lowercase hex MD5 of the same letters (refget v1, CRAM M5).
func MD5ID(codes []byte, p Profile) (string, bool) {
	t, ok := RefgetText(codes, p)
	if !ok {
		return "", false
	}
	d := md5.Sum(t)
	return hex.EncodeToString(d[:]), true
}

const base32Lower = "abcdefghijklmnopqrstuvwxyz234567"

func base32NoPad(b []byte) string {
	var out []byte
	var val uint32
	bits := 0
	for _, c := range b {
		val = val<<8 | uint32(c)
		bits += 8
		for bits >= 5 {
			bits -= 5
			out = append(out, base32Lower[(val>>bits)&31])
		}
		val &= 1<<bits - 1
	}
	if bits > 0 {
		out = append(out, base32Lower[(val<<(5-bits))&31])
	}
	return string(out)
}

// CIDRawKeccak is "b" + base32lower(0x01 | 0x55 | 0x1B | 0x20 | K(preimage)): a CIDv1 with the raw
// codec and a keccak-256 multihash of the given preimage.
func CIDRawKeccak(preimage []byte) string {
	d := K(preimage)
	return "b" + base32NoPad(append([]byte{0x01, 0x55, 0x1B, 0x20}, d[:]...))
}

// LeafCID is the CID of a leaf or page: its preimage is 0x00 | leaf, so the multihash equals the
// leaf hash.
func LeafCID(leaf []byte) string { return CIDRawKeccak(append([]byte{DLeaf}, leaf...)) }

// NodeCID is the CID of a node (its preimage is the node bytes).
func NodeCID(node []byte) string { return CIDRawKeccak(node) }
