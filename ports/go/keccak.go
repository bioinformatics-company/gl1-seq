package gsq

import "encoding/binary"

// Keccak-256 as used by the EVM KECCAK256 opcode: Keccak-f[1600], rate 136 bytes, the original
// Keccak padding (domain byte 0x01 ... 0x80), not the NIST SHA3-256 padding (0x06).

var keccakRC = [24]uint64{
	0x0000000000000001, 0x0000000000008082, 0x800000000000808A, 0x8000000080008000,
	0x000000000000808B, 0x0000000080000001, 0x8000000080008081, 0x8000000000008009,
	0x000000000000008A, 0x0000000000000088, 0x0000000080008009, 0x000000008000000A,
	0x000000008000808B, 0x800000000000008B, 0x8000000000008089, 0x8000000000008003,
	0x8000000000008002, 0x8000000000000080, 0x000000000000800A, 0x800000008000000A,
	0x8000000080008081, 0x8000000000008080, 0x0000000080000001, 0x8000000080008008,
}

// keccakF1600 applies the 24-round permutation to the state; lane (x, y) is a[x+5y].
func keccakF1600(a *[25]uint64) {
	var bc0, bc1, bc2, bc3, bc4, d0, d1, d2, d3, d4 uint64
	for r := 0; r < 24; r++ {
		// theta
		bc0 = a[0] ^ a[5] ^ a[10] ^ a[15] ^ a[20]
		bc1 = a[1] ^ a[6] ^ a[11] ^ a[16] ^ a[21]
		bc2 = a[2] ^ a[7] ^ a[12] ^ a[17] ^ a[22]
		bc3 = a[3] ^ a[8] ^ a[13] ^ a[18] ^ a[23]
		bc4 = a[4] ^ a[9] ^ a[14] ^ a[19] ^ a[24]
		d0 = bc4 ^ (bc1<<1 | bc1>>63)
		d1 = bc0 ^ (bc2<<1 | bc2>>63)
		d2 = bc1 ^ (bc3<<1 | bc3>>63)
		d3 = bc2 ^ (bc4<<1 | bc4>>63)
		d4 = bc3 ^ (bc0<<1 | bc0>>63)
		for j := 0; j < 25; j += 5 {
			a[j] ^= d0
			a[j+1] ^= d1
			a[j+2] ^= d2
			a[j+3] ^= d3
			a[j+4] ^= d4
		}
		// rho and pi: b[y, 2x+3y] = rot(a[x, y], r[x, y])
		var b [25]uint64
		b[0] = a[0]
		b[10] = a[1]<<1 | a[1]>>63
		b[20] = a[2]<<62 | a[2]>>2
		b[5] = a[3]<<28 | a[3]>>36
		b[15] = a[4]<<27 | a[4]>>37
		b[16] = a[5]<<36 | a[5]>>28
		b[1] = a[6]<<44 | a[6]>>20
		b[11] = a[7]<<6 | a[7]>>58
		b[21] = a[8]<<55 | a[8]>>9
		b[6] = a[9]<<20 | a[9]>>44
		b[7] = a[10]<<3 | a[10]>>61
		b[17] = a[11]<<10 | a[11]>>54
		b[2] = a[12]<<43 | a[12]>>21
		b[12] = a[13]<<25 | a[13]>>39
		b[22] = a[14]<<39 | a[14]>>25
		b[23] = a[15]<<41 | a[15]>>23
		b[8] = a[16]<<45 | a[16]>>19
		b[18] = a[17]<<15 | a[17]>>49
		b[3] = a[18]<<21 | a[18]>>43
		b[13] = a[19]<<8 | a[19]>>56
		b[14] = a[20]<<18 | a[20]>>46
		b[24] = a[21]<<2 | a[21]>>62
		b[9] = a[22]<<61 | a[22]>>3
		b[19] = a[23]<<56 | a[23]>>8
		b[4] = a[24]<<14 | a[24]>>50
		// chi
		for j := 0; j < 25; j += 5 {
			a[j] = b[j] ^ (^b[j+1] & b[j+2])
			a[j+1] = b[j+1] ^ (^b[j+2] & b[j+3])
			a[j+2] = b[j+2] ^ (^b[j+3] & b[j+4])
			a[j+3] = b[j+3] ^ (^b[j+4] & b[j])
			a[j+4] = b[j+4] ^ (^b[j] & b[j+1])
		}
		// iota
		a[0] ^= keccakRC[r]
	}
}

const keccakRate = 136

// Keccak is a streaming Keccak-256 hasher. The zero value is ready to use.
type Keccak struct {
	st  [25]uint64
	buf [keccakRate]byte
	n   int
}

func (k *Keccak) absorb(block []byte) {
	for i := 0; i < keccakRate/8; i++ {
		k.st[i] ^= binary.LittleEndian.Uint64(block[8*i:])
	}
	keccakF1600(&k.st)
}

// Write absorbs p. It never fails.
func (k *Keccak) Write(p []byte) (int, error) {
	total := len(p)
	if k.n > 0 {
		c := copy(k.buf[k.n:], p)
		k.n += c
		p = p[c:]
		if k.n < keccakRate {
			return total, nil
		}
		k.absorb(k.buf[:])
		k.n = 0
	}
	for len(p) >= keccakRate {
		k.absorb(p[:keccakRate])
		p = p[keccakRate:]
	}
	k.n = copy(k.buf[:], p)
	return total, nil
}

// WriteByte absorbs one byte.
func (k *Keccak) WriteByte(c byte) error {
	k.buf[k.n] = c
	k.n++
	if k.n == keccakRate {
		k.absorb(k.buf[:])
		k.n = 0
	}
	return nil
}

// Sum returns the digest of everything written so far without changing the hasher's state.
func (k *Keccak) Sum() Hash {
	st := k.st
	var block [keccakRate]byte
	copy(block[:], k.buf[:k.n])
	block[k.n] = 0x01
	block[keccakRate-1] |= 0x80
	for i := 0; i < keccakRate/8; i++ {
		st[i] ^= binary.LittleEndian.Uint64(block[8*i:])
	}
	keccakF1600(&st)
	var h Hash
	for i := 0; i < 4; i++ {
		binary.LittleEndian.PutUint64(h[8*i:], st[i])
	}
	return h
}

// Reset returns the hasher to its initial state.
func (k *Keccak) Reset() { *k = Keccak{} }

// Keccak256 hashes the concatenation of its arguments.
func Keccak256(parts ...[]byte) Hash {
	var k Keccak
	for _, p := range parts {
		k.Write(p)
	}
	return k.Sum()
}
