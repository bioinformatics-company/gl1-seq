// Hash primitives (Keccak-256, SHA-512, MD5), mix64/seed and byte-string encodings.
#include <algorithm>
#include <cstring>

#include "../gsq.hpp"

namespace gsq {

// ============================================================================ Keccak-256
namespace {

const uint64_t KECCAK_RC[24] = {
    0x0000000000000001ULL, 0x0000000000008082ULL, 0x800000000000808AULL, 0x8000000080008000ULL,
    0x000000000000808BULL, 0x0000000080000001ULL, 0x8000000080008081ULL, 0x8000000000008009ULL,
    0x000000000000008AULL, 0x0000000000000088ULL, 0x0000000080008009ULL, 0x000000008000000AULL,
    0x000000008000808BULL, 0x800000000000008BULL, 0x8000000000008089ULL, 0x8000000000008003ULL,
    0x8000000000008002ULL, 0x8000000000000080ULL, 0x000000000000800AULL, 0x800000008000000AULL,
    0x8000000080008081ULL, 0x8000000000008080ULL, 0x0000000080000001ULL, 0x8000000080008008ULL};
// rho offsets and pi lane order, walking the lanes of the pi permutation from lane 1
const unsigned KECCAK_ROTC[24] = {1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 2, 14,
                                  27, 41, 56, 8, 25, 43, 62, 18, 39, 61, 20, 44};
const unsigned KECCAK_PILN[24] = {10, 7, 11, 17, 18, 3, 5, 16, 8, 21, 24, 4,
                                  15, 23, 19, 13, 12, 2, 20, 14, 22, 9, 6, 1};

inline uint64_t rol64(uint64_t x, unsigned n) { return (x << n) | (x >> ((64 - n) & 63)); }

void keccak_f1600(uint64_t st[25]) {  // lane (x, y) lives at st[x + 5y]
    uint64_t bc[5];
    for (int round = 0; round < 24; ++round) {
        for (int i = 0; i < 5; ++i) bc[i] = st[i] ^ st[i + 5] ^ st[i + 10] ^ st[i + 15] ^ st[i + 20];
        for (int i = 0; i < 5; ++i) {
            uint64_t t = bc[(i + 4) % 5] ^ rol64(bc[(i + 1) % 5], 1);
            for (int j = 0; j < 25; j += 5) st[j + i] ^= t;
        }
        uint64_t t = st[1];
        for (int i = 0; i < 24; ++i) {
            unsigned j = KECCAK_PILN[i];
            uint64_t tmp = st[j];
            st[j] = rol64(t, KECCAK_ROTC[i]);
            t = tmp;
        }
        for (int j = 0; j < 25; j += 5) {
            for (int i = 0; i < 5; ++i) bc[i] = st[j + i];
            for (int i = 0; i < 5; ++i) st[j + i] ^= (~bc[(i + 1) % 5]) & bc[(i + 2) % 5];
        }
        st[0] ^= KECCAK_RC[round];
    }
}

inline uint64_t load64_le(const uint8_t* p) {
    uint64_t v = 0;
    for (int i = 7; i >= 0; --i) v = (v << 8) | p[i];
    return v;
}

inline void absorb_block(uint64_t st[25], const uint8_t* block) {
    for (int i = 0; i < 17; ++i) st[i] ^= load64_le(block + 8 * i);
    keccak_f1600(st);
}

}  // namespace

Keccak256::Keccak256() : st_{}, buf_{}, fill_(0), done_(false) {}

Keccak256& Keccak256::update(const void* data, size_t n) {
    if (done_) throw Error("Keccak256: update after digest");
    if (n == 0) return *this;           // data may be null (an empty vector): never pass it to memcpy
    const uint8_t* p = static_cast<const uint8_t*>(data);
    if (fill_) {
        size_t take = std::min(n, sizeof buf_ - fill_);
        std::memcpy(buf_ + fill_, p, take);
        fill_ += take;
        p += take;
        n -= take;
        if (fill_ == sizeof buf_) {
            absorb_block(st_, buf_);
            fill_ = 0;
        }
    }
    while (n >= sizeof buf_) {
        absorb_block(st_, p);
        p += sizeof buf_;
        n -= sizeof buf_;
    }
    if (n) {
        std::memcpy(buf_, p, n);
        fill_ = n;
    }
    return *this;
}

Hash Keccak256::digest() {
    if (done_) throw Error("Keccak256: digest called twice");
    done_ = true;
    std::memset(buf_ + fill_, 0, sizeof buf_ - fill_);
    buf_[fill_] ^= 0x01;              // Keccak padding (the EVM variant), not SHA3's 0x06
    buf_[sizeof buf_ - 1] ^= 0x80;
    absorb_block(st_, buf_);
    Hash out;
    for (size_t i = 0; i < 4; ++i)
        for (size_t b = 0; b < 8; ++b) out[8 * i + b] = static_cast<uint8_t>(st_[i] >> (8 * b));
    return out;
}

Hash keccak256(const void* data, size_t n) {
    Keccak256 k;
    k.update(data, n);
    return k.digest();
}

// ============================================================================ SHA-512 (FIPS 180-4)
namespace {

const uint64_t SHA512_K[80] = {
    0x428a2f98d728ae22ULL, 0x7137449123ef65cdULL, 0xb5c0fbcfec4d3b2fULL, 0xe9b5dba58189dbbcULL,
    0x3956c25bf348b538ULL, 0x59f111f1b605d019ULL, 0x923f82a4af194f9bULL, 0xab1c5ed5da6d8118ULL,
    0xd807aa98a3030242ULL, 0x12835b0145706fbeULL, 0x243185be4ee4b28cULL, 0x550c7dc3d5ffb4e2ULL,
    0x72be5d74f27b896fULL, 0x80deb1fe3b1696b1ULL, 0x9bdc06a725c71235ULL, 0xc19bf174cf692694ULL,
    0xe49b69c19ef14ad2ULL, 0xefbe4786384f25e3ULL, 0x0fc19dc68b8cd5b5ULL, 0x240ca1cc77ac9c65ULL,
    0x2de92c6f592b0275ULL, 0x4a7484aa6ea6e483ULL, 0x5cb0a9dcbd41fbd4ULL, 0x76f988da831153b5ULL,
    0x983e5152ee66dfabULL, 0xa831c66d2db43210ULL, 0xb00327c898fb213fULL, 0xbf597fc7beef0ee4ULL,
    0xc6e00bf33da88fc2ULL, 0xd5a79147930aa725ULL, 0x06ca6351e003826fULL, 0x142929670a0e6e70ULL,
    0x27b70a8546d22ffcULL, 0x2e1b21385c26c926ULL, 0x4d2c6dfc5ac42aedULL, 0x53380d139d95b3dfULL,
    0x650a73548baf63deULL, 0x766a0abb3c77b2a8ULL, 0x81c2c92e47edaee6ULL, 0x92722c851482353bULL,
    0xa2bfe8a14cf10364ULL, 0xa81a664bbc423001ULL, 0xc24b8b70d0f89791ULL, 0xc76c51a30654be30ULL,
    0xd192e819d6ef5218ULL, 0xd69906245565a910ULL, 0xf40e35855771202aULL, 0x106aa07032bbd1b8ULL,
    0x19a4c116b8d2d0c8ULL, 0x1e376c085141ab53ULL, 0x2748774cdf8eeb99ULL, 0x34b0bcb5e19b48a8ULL,
    0x391c0cb3c5c95a63ULL, 0x4ed8aa4ae3418acbULL, 0x5b9cca4f7763e373ULL, 0x682e6ff3d6b2b8a3ULL,
    0x748f82ee5defb2fcULL, 0x78a5636f43172f60ULL, 0x84c87814a1f0ab72ULL, 0x8cc702081a6439ecULL,
    0x90befffa23631e28ULL, 0xa4506cebde82bde9ULL, 0xbef9a3f7b2c67915ULL, 0xc67178f2e372532bULL,
    0xca273eceea26619cULL, 0xd186b8c721c0c207ULL, 0xeada7dd6cde0eb1eULL, 0xf57d4f7fee6ed178ULL,
    0x06f067aa72176fbaULL, 0x0a637dc5a2c898a6ULL, 0x113f9804bef90daeULL, 0x1b710b35131c471bULL,
    0x28db77f523047d84ULL, 0x32caab7b40c72493ULL, 0x3c9ebe0a15c9bebcULL, 0x431d67c49c100d4cULL,
    0x4cc5d4becb3e42b6ULL, 0x597f299cfc657e2aULL, 0x5fcb6fab3ad6faecULL, 0x6c44198c4a475817ULL};

inline uint64_t ror64(uint64_t x, unsigned n) { return (x >> n) | (x << (64 - n)); }

void sha512_block(uint64_t h[8], const uint8_t* p) {
    uint64_t w[80];
    for (int i = 0; i < 16; ++i) w[i] = be64(p + 8 * i);
    for (int i = 16; i < 80; ++i) {
        uint64_t s0 = ror64(w[i - 15], 1) ^ ror64(w[i - 15], 8) ^ (w[i - 15] >> 7);
        uint64_t s1 = ror64(w[i - 2], 19) ^ ror64(w[i - 2], 61) ^ (w[i - 2] >> 6);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint64_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
    for (int i = 0; i < 80; ++i) {
        uint64_t S1 = ror64(e, 14) ^ ror64(e, 18) ^ ror64(e, 41);
        uint64_t ch = (e & f) ^ (~e & g);
        uint64_t t1 = hh + S1 + ch + SHA512_K[i] + w[i];
        uint64_t S0 = ror64(a, 28) ^ ror64(a, 34) ^ ror64(a, 39);
        uint64_t mj = (a & b) ^ (a & c) ^ (b & c);
        uint64_t t2 = S0 + mj;
        hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
}

}  // namespace

std::array<uint8_t, 64> sha512(const void* data, size_t n) {
    uint64_t h[8] = {0x6a09e667f3bcc908ULL, 0xbb67ae8584caa73bULL, 0x3c6ef372fe94f82bULL,
                     0xa54ff53a5f1d36f1ULL, 0x510e527fade682d1ULL, 0x9b05688c2b3e6c1fULL,
                     0x1f83d9abfb41bd6bULL, 0x5be0cd19137e2179ULL};
    const uint8_t* p = static_cast<const uint8_t*>(data);
    size_t full = n / 128;
    for (size_t i = 0; i < full; ++i) sha512_block(h, p + 128 * i);
    uint8_t tail[256] = {0};
    size_t rem = n - 128 * full;
    if (rem) std::memcpy(tail, p + 128 * full, rem);
    tail[rem] = 0x80;
    size_t tl = (rem + 1 + 16 <= 128) ? 128 : 256;
    uint64_t bits_lo = static_cast<uint64_t>(n) << 3, bits_hi = static_cast<uint64_t>(n) >> 61;
    for (size_t i = 0; i < 8; ++i) {
        tail[tl - 16 + i] = static_cast<uint8_t>(bits_hi >> (56 - 8 * i));
        tail[tl - 8 + i] = static_cast<uint8_t>(bits_lo >> (56 - 8 * i));
    }
    for (size_t off = 0; off < tl; off += 128) sha512_block(h, tail + off);
    std::array<uint8_t, 64> out;
    for (size_t i = 0; i < 8; ++i)
        for (size_t b = 0; b < 8; ++b) out[8 * i + b] = static_cast<uint8_t>(h[i] >> (56 - 8 * b));
    return out;
}

// ============================================================================ MD5 (RFC 1321)
namespace {

const uint32_t MD5_K[64] = {
    0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
    0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
    0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
    0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
    0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
    0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
    0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
    0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391};
const unsigned MD5_S[64] = {7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22,
                            5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20,
                            4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23,
                            6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21};

inline uint32_t rol32(uint32_t x, unsigned n) { return (x << n) | (x >> (32 - n)); }

void md5_block(uint32_t s[4], const uint8_t* p) {
    uint32_t m[16];
    for (int i = 0; i < 16; ++i)
        m[i] = static_cast<uint32_t>(p[4 * i]) | (static_cast<uint32_t>(p[4 * i + 1]) << 8) |
               (static_cast<uint32_t>(p[4 * i + 2]) << 16) | (static_cast<uint32_t>(p[4 * i + 3]) << 24);
    uint32_t a = s[0], b = s[1], c = s[2], d = s[3];
    for (unsigned i = 0; i < 64; ++i) {
        uint32_t f;
        unsigned g;
        if (i < 16) { f = (b & c) | (~b & d); g = i; }
        else if (i < 32) { f = (d & b) | (~d & c); g = (5 * i + 1) % 16; }
        else if (i < 48) { f = b ^ c ^ d; g = (3 * i + 5) % 16; }
        else { f = c ^ (b | ~d); g = (7 * i) % 16; }
        uint32_t t = d;
        d = c;
        c = b;
        b = b + rol32(a + f + MD5_K[i] + m[g], MD5_S[i]);
        a = t;
    }
    s[0] += a; s[1] += b; s[2] += c; s[3] += d;
}

}  // namespace

std::array<uint8_t, 16> md5(const void* data, size_t n) {
    uint32_t s[4] = {0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476};
    const uint8_t* p = static_cast<const uint8_t*>(data);
    size_t full = n / 64;
    for (size_t i = 0; i < full; ++i) md5_block(s, p + 64 * i);
    uint8_t tail[128] = {0};
    size_t rem = n - 64 * full;
    if (rem) std::memcpy(tail, p + 64 * full, rem);
    tail[rem] = 0x80;
    size_t tl = (rem + 1 + 8 <= 64) ? 64 : 128;
    uint64_t bits = static_cast<uint64_t>(n) << 3;
    for (size_t i = 0; i < 8; ++i) tail[tl - 8 + i] = static_cast<uint8_t>(bits >> (8 * i));
    for (size_t off = 0; off < tl; off += 64) md5_block(s, tail + off);
    std::array<uint8_t, 16> out;
    for (size_t i = 0; i < 4; ++i)
        for (size_t b = 0; b < 4; ++b) out[4 * i + b] = static_cast<uint8_t>(s[i] >> (8 * b));
    return out;
}

// ============================================================================ mix64, seeds
uint64_t mix64(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

uint64_t be64(const uint8_t* p) {
    uint64_t v = 0;
    for (int i = 0; i < 8; ++i) v = (v << 8) | p[i];
    return v;
}

uint64_t seed(const std::string& label) {
    std::string s = "gl1seq/v3/" + label;
    for (char c : s)
        if (static_cast<unsigned char>(c) >= 0x80) throw Error("seed labels are ASCII");
    Hash h = keccak256(s.data(), s.size());
    return be64(h.data());
}

// ============================================================================ encodings
std::string hex(const uint8_t* p, size_t n, bool prefix) {
    static const char* digits = "0123456789abcdef";
    std::string s;
    s.reserve(2 * n + 2);
    if (prefix) s = "0x";
    for (size_t i = 0; i < n; ++i) {
        s.push_back(digits[p[i] >> 4]);
        s.push_back(digits[p[i] & 15]);
    }
    return s;
}

namespace {
int hexval(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}
}  // namespace

Bytes unhex(const std::string& s) {
    size_t i = (s.size() >= 2 && s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) ? 2 : 0;
    if ((s.size() - i) % 2) throw Error("hex string of odd length");
    Bytes out;
    out.reserve((s.size() - i) / 2);
    for (; i < s.size(); i += 2) {
        int hi = hexval(s[i]), lo = hexval(s[i + 1]);
        if (hi < 0 || lo < 0) throw Error("invalid hex digit");
        out.push_back(static_cast<uint8_t>(hi * 16 + lo));
    }
    return out;
}

Hash hash_at(const uint8_t* p) {
    Hash h;
    std::memcpy(h.data(), p, 32);
    return h;
}

Hash hash_from_hex(const std::string& s) {
    Bytes b = unhex(s);
    if (b.size() != 32) throw Error("expected a 32-byte hash");
    return hash_at(b.data());
}

std::string base64url_nopad(const uint8_t* p, size_t n) {
    static const char* tbl = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";
    std::string out;
    size_t i = 0;
    for (; i + 3 <= n; i += 3) {
        uint32_t v = (static_cast<uint32_t>(p[i]) << 16) | (static_cast<uint32_t>(p[i + 1]) << 8) | p[i + 2];
        out.push_back(tbl[(v >> 18) & 63]);
        out.push_back(tbl[(v >> 12) & 63]);
        out.push_back(tbl[(v >> 6) & 63]);
        out.push_back(tbl[v & 63]);
    }
    if (n - i == 1) {
        uint32_t v = static_cast<uint32_t>(p[i]) << 16;
        out.push_back(tbl[(v >> 18) & 63]);
        out.push_back(tbl[(v >> 12) & 63]);
    } else if (n - i == 2) {
        uint32_t v = (static_cast<uint32_t>(p[i]) << 16) | (static_cast<uint32_t>(p[i + 1]) << 8);
        out.push_back(tbl[(v >> 18) & 63]);
        out.push_back(tbl[(v >> 12) & 63]);
        out.push_back(tbl[(v >> 6) & 63]);
    }
    return out;
}

std::string base32_lower_nopad(const uint8_t* p, size_t n) {
    static const char* tbl = "abcdefghijklmnopqrstuvwxyz234567";
    std::string out;
    uint32_t val = 0;
    int bits = 0;
    for (size_t i = 0; i < n; ++i) {
        val = ((val << 8) | p[i]) & 0xFFFF;
        bits += 8;
        while (bits >= 5) {
            bits -= 5;
            out.push_back(tbl[(val >> bits) & 31]);
        }
    }
    if (bits) out.push_back(tbl[(val << (5 - bits)) & 31]);
    return out;
}

size_t HashHasher::operator()(const Hash& h) const noexcept {
    uint64_t v;
    std::memcpy(&v, h.data(), sizeof v);
    return static_cast<size_t>(v);
}

}  // namespace gsq
