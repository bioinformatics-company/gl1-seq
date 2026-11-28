// Core of gl1-seq v3: profiles and normalization (§2), leaves (§3), segmentation (§4), nodes,
// trees and sequence ids (§5), range and path proofs (§6).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <unordered_set>

#include "../gsq.hpp"

namespace gsq {

namespace {

inline uint64_t ceil_div(uint64_t a, uint64_t b) { return a / b + (a % b != 0); }

inline void put_u16(Bytes& o, uint64_t v) {
    o.push_back(static_cast<uint8_t>(v >> 8));
    o.push_back(static_cast<uint8_t>(v));
}
inline void put_u32(Bytes& o, uint64_t v) {
    for (int s = 24; s >= 0; s -= 8) o.push_back(static_cast<uint8_t>(v >> s));
}
inline void put_u64(Bytes& o, uint64_t v) {
    for (int s = 56; s >= 0; s -= 8) o.push_back(static_cast<uint8_t>(v >> s));
}
inline uint64_t rd_be(const uint8_t* p, unsigned n) {
    uint64_t v = 0;
    for (unsigned i = 0; i < n; ++i) v = (v << 8) | p[i];
    return v;
}

const char NUC_LETTERS[] = "-ACMGRSVTWYHKDBN";
const char RNA_LETTERS[] = "-ACMGRSVUWYHKDBN";
const char AA_LETTERS[] = "-ACDEFGHIKLMNPQRSTVWYBZJUOX*";

inline bool is_acgt(uint8_t c) { return c == 1 || c == 2 || c == 4 || c == 8; }
// NUC code -> 2-bit track value (A=00 C=01 G=10 T=11, anything else 00) and back
const uint8_t TO2[16] = {0, 0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0};
const uint8_t FROM2[4] = {1, 2, 4, 8};

struct Luts {
    uint8_t nuc[256], aa[256], byte[256];
    Luts() {
        std::memset(nuc, 0xFF, sizeof nuc);
        std::memset(aa, 0xFF, sizeof aa);
        std::memset(byte, 0xFF, sizeof byte);
        for (int c = 0; c < 16; ++c) nuc[static_cast<uint8_t>(NUC_LETTERS[c])] = static_cast<uint8_t>(c);
        nuc[static_cast<uint8_t>('U')] = 8;            // U and T share code 8
        for (int c = 0; c < 28; ++c) aa[static_cast<uint8_t>(AA_LETTERS[c])] = static_cast<uint8_t>(c);
        for (int b = 0x21; b <= 0x7E; ++b) byte[b] = static_cast<uint8_t>(b);
    }
};
const Luts& luts() {
    static const Luts L;
    return L;
}

}  // namespace

// ============================================================================ profiles (§2)
Family family_of(int profile) {
    switch (profile) {
        case DNA:
        case RNA: return Family::Nuc;
        case PROTEIN: return Family::Aa;
        case TEXT: return Family::Byte;
        default: throw Error("unknown profile " + std::to_string(profile));
    }
}

const char* family_name(Family f) {
    switch (f) {
        case Family::Nuc: return "nuc";
        case Family::Aa: return "aa";
        case Family::Byte: return "byte";
    }
    return "?";
}

const char* profile_name(int profile) {
    switch (profile) {
        case DNA: return "dna";
        case RNA: return "rna";
        case PROTEIN: return "protein";
        case TEXT: return "text";
        default: throw Error("unknown profile " + std::to_string(profile));
    }
}

int profile_from_name(const std::string& name) {
    std::string s;
    for (char c : name) s.push_back(static_cast<char>((c >= 'A' && c <= 'Z') ? c + 32 : c));
    if (s == "dna") return DNA;
    if (s == "rna") return RNA;
    if (s == "protein") return PROTEIN;
    if (s == "text") return TEXT;
    throw Error("unknown profile '" + name + "'");
}

Bytes normalize(const void* data, size_t n, int profile, std::vector<Run>* soft_mask) {
    const Family fam = family_of(profile);
    const uint8_t* lut = fam == Family::Nuc ? luts().nuc : fam == Family::Aa ? luts().aa : luts().byte;
    const uint8_t* p = static_cast<const uint8_t*>(data);
    Bytes codes;
    codes.reserve(n);
    std::vector<Run> runs;
    bool in_run = false;
    uint64_t run_start = 0;
    for (size_t i = 0; i < n; ++i) {
        uint8_t c = p[i];
        if (c == 0x20 || c == 0x09 || c == 0x0A || c == 0x0D) continue;
        const uint64_t pos = codes.size();              // position after whitespace removal
        if (fam != Family::Byte) {
            if (c >= 'a' && c <= 'z') {
                if (!in_run) {
                    in_run = true;
                    run_start = pos;
                }
                c = static_cast<uint8_t>(c - 32);
            } else if (in_run) {
                runs.push_back({run_start, pos - run_start});
                in_run = false;
            }
        }
        const uint8_t code = lut[c];
        if (code == 0xFF) {                              // in gl1seq.alphabet's words: the byte and its repr()
            std::string r;
            if (c == '\'') r = "\"'\"";
            else if (c == '\\') r = "'\\\\'";
            else if (c >= 0x20 && c < 0x7F) r = std::string("'") + static_cast<char>(c) + "'";
            else if (c >= 0xA1 && c != 0xAD) r = std::string("'") + static_cast<char>(0xC0 | (c >> 6)) + static_cast<char>(0x80 | (c & 0x3F)) + "'";
            else {
                char hx[8];
                std::snprintf(hx, sizeof hx, "'\\x%02x'", c);
                r = hx;
            }
            char buf[160];
            std::snprintf(buf, sizeof buf, "byte 0x%02x (%s) at position %llu is not in the %s alphabet", c, r.c_str(),
                          static_cast<unsigned long long>(pos), profile_name(profile));
            throw NormalizationError(buf);
        }
        codes.push_back(code);
    }
    if (in_run) runs.push_back({run_start, codes.size() - run_start});
    if (soft_mask) *soft_mask = std::move(runs);
    return codes;
}

Bytes normalize_text(const std::string& text, int profile, std::vector<Run>* soft_mask) {
    size_t chars = 0;                                    // the index, in characters, of the first non-ASCII one
    for (size_t i = 0; i < text.size(); ++i) {
        const unsigned char c = static_cast<unsigned char>(text[i]);
        if (c >= 0x80) throw NormalizationError("non-ASCII character at index " + std::to_string(chars));
        ++chars;
    }
    return normalize(text, profile, soft_mask);
}

std::string render(const uint8_t* codes, size_t n, int profile) {
    const Family fam = family_of(profile);
    std::string out(n, '?');
    if (fam == Family::Byte) {
        if (n) std::memcpy(&out[0], codes, n);
        return out;
    }
    const char* table = fam == Family::Aa ? AA_LETTERS : profile == RNA ? RNA_LETTERS : NUC_LETTERS;
    const unsigned limit = fam == Family::Aa ? 28 : 16;
    for (size_t i = 0; i < n; ++i) {
        if (codes[i] >= limit) throw Error("code out of range for the profile");
        out[i] = table[codes[i]];
    }
    return out;
}

uint8_t complement_code(uint8_t c) {
    return static_cast<uint8_t>(((c & 1) << 3) | ((c & 8) >> 3) | ((c & 2) << 1) | ((c & 4) >> 1));
}

// ============================================================================ leaves (§3)
namespace {

struct NucRun {
    uint64_t off, len;
    uint8_t code;
};

std::vector<NucRun> nuc_runs(const uint8_t* c, size_t n) {
    std::vector<NucRun> runs;
    size_t i = 0;
    while (i < n) {
        if (is_acgt(c[i])) {
            ++i;
            continue;
        }
        size_t j = i + 1;
        while (j < n && c[j] == c[i]) ++j;
        runs.push_back({i, j - i, c[i]});
        i = j;
    }
    return runs;
}

size_t count_nuc_runs(const uint8_t* c, size_t n) {
    size_t r = 0;
    for (size_t i = 0; i < n; ++i)
        if (!is_acgt(c[i]) && (i == 0 || c[i - 1] != c[i])) ++r;
    return r;
}

}  // namespace

Bytes encode_leaf(Family f, const uint8_t* c, size_t L) {
    if (L > 0xFFFFFFFFull) throw LeafError("leaf longer than 2^32 - 1 symbols");
    Bytes out;
    if (f == Family::Nuc) {
        for (size_t i = 0; i < L; ++i)
            if (c[i] > 15) throw LeafError("nucleotide code out of range");
        std::vector<NucRun> runs = nuc_runs(c, L);
        const uint64_t size2 = 7 + ceil_div(L, 4) + 5 * runs.size();
        const uint64_t size4 = 5 + ceil_div(L, 2);
        if (size2 <= size4) {
            if (runs.size() > 0xFFFF) throw LeafError("too many runs for an N2R leaf");
            out.reserve(size2);
            out.push_back(TAG_N2R);
            put_u32(out, L);
            put_u16(out, runs.size());
            const size_t base = out.size();
            out.resize(base + ceil_div(L, 4), 0);
            for (size_t j = 0; j < L; ++j)
                out[base + (j >> 2)] |= static_cast<uint8_t>(TO2[c[j]] << (6 - 2 * (j & 3)));
            for (const NucRun& r : runs) {
                if (r.off > 0xFFFF || r.len > 0xFFFF) throw LeafError("run offset or length beyond u16");
                put_u16(out, r.off);
                put_u16(out, r.len);
                out.push_back(r.code);
            }
            return out;
        }
        out.reserve(size4);
        out.push_back(TAG_N4);
        put_u32(out, L);
        const size_t base = out.size();
        out.resize(base + ceil_div(L, 2), 0);
        for (size_t j = 0; j < L; ++j) out[base + (j >> 1)] |= static_cast<uint8_t>(c[j] << ((j & 1) ? 0 : 4));
        return out;
    }
    if (f == Family::Aa) {
        out.reserve(5 + ceil_div(5 * static_cast<uint64_t>(L), 8));
        out.push_back(TAG_P5);
        put_u32(out, L);
        uint32_t acc = 0;
        unsigned bits = 0;
        for (size_t j = 0; j < L; ++j) {
            if (c[j] > 27) throw LeafError("protein code out of range");
            acc = (acc << 5) | c[j];
            bits += 5;
            while (bits >= 8) {
                bits -= 8;
                out.push_back(static_cast<uint8_t>(acc >> bits));
            }
            acc &= (1u << bits) - 1;
        }
        if (bits) out.push_back(static_cast<uint8_t>(acc << (8 - bits)));
        return out;
    }
    out.reserve(5 + L);
    out.push_back(TAG_B8);
    put_u32(out, L);
    for (size_t j = 0; j < L; ++j) {
        if (c[j] < 0x21 || c[j] > 0x7E) throw LeafError("text byte out of range");
        out.push_back(c[j]);
    }
    return out;
}

Hash leaf_hash(const uint8_t* leaf, size_t nb) {
    Keccak256 k;
    k.byte(D_LEAF).update(leaf, nb);
    return k.digest();
}

uint32_t leaf_length(const Bytes& leaf) {
    if (leaf.size() < 5) throw LeafError("leaf too short");
    return static_cast<uint32_t>(rd_be(leaf.data() + 1, 4));
}

Family decode_leaf(const uint8_t* leaf, size_t nb, Bytes& codes) {
    if (nb < 5) throw LeafError("leaf too short");
    const uint8_t tag = leaf[0];
    const uint64_t L = rd_be(leaf + 1, 4);
    // SPEC §3: a length above the family's Lmax (§4) is rejected, as no tree can hold such a leaf
    const uint64_t lmax = tag == TAG_P5 ? seg_params(Family::Aa).lmax
                        : (tag == TAG_N2R || tag == TAG_N4) ? seg_params(Family::Nuc).lmax
                        : tag == TAG_B8 ? seg_params(Family::Byte).lmax : UINT64_MAX;
    if (L > lmax) throw LeafError("leaf longer than its family's Lmax");
    if (tag == TAG_N2R) {
        if (nb < 7) throw LeafError("N2R header truncated");
        const uint64_t R = rd_be(leaf + 5, 2);
        const uint64_t tl = ceil_div(L, 4);
        if (nb != 7 + tl + 5 * R) throw LeafError("N2R length mismatch");
        const uint8_t* track = leaf + 7;
        if (L % 4 && (track[tl - 1] & ((1u << (2 * (4 - L % 4))) - 1))) throw LeafError("N2R padding bits not zero");
        codes.resize(L);
        for (uint64_t j = 0; j < L; ++j) codes[j] = FROM2[(track[j >> 2] >> (6 - 2 * (j & 3))) & 3];
        uint64_t prev_end = 0;
        int prev_code = -1;
        const uint8_t* rp = leaf + 7 + tl;
        for (uint64_t r = 0; r < R; ++r, rp += 5) {
            const uint64_t off = rd_be(rp, 2), ln = rd_be(rp + 2, 2);
            const uint8_t c = rp[4];
            if (ln == 0 || off + ln > L || c > 15 || is_acgt(c)) throw LeafError("N2R invalid run");
            if ((r > 0 && off < prev_end) || (r > 0 && off == prev_end && c == prev_code))
                throw LeafError("N2R runs not sorted, disjoint and maximal");
            for (uint64_t j = off; j < off + ln; ++j) {
                if (codes[j] != 1) throw LeafError("N2R placeholder bits not zero");   // 00 decodes as A
                codes[j] = c;
            }
            prev_end = off + ln;
            prev_code = c;
        }
        if (7 + tl + 5 * R > 5 + ceil_div(L, 2)) throw LeafError("non-canonical: N4 is required for this segment");
        return Family::Nuc;
    }
    if (tag == TAG_N4) {
        if (nb != 5 + ceil_div(L, 2)) throw LeafError("N4 length mismatch");
        const uint8_t* d = leaf + 5;
        if (L % 2 && (d[nb - 6] & 0x0F)) throw LeafError("N4 padding nibble not zero");
        codes.resize(L);
        for (uint64_t j = 0; j < L; ++j) codes[j] = (d[j >> 1] >> ((j & 1) ? 0 : 4)) & 15;
        const uint64_t R = count_nuc_runs(codes.data(), L);
        if (7 + ceil_div(L, 4) + 5 * R <= 5 + ceil_div(L, 2))
            throw LeafError("non-canonical: N2R is required for this segment");
        return Family::Nuc;
    }
    if (tag == TAG_P5) {
        const uint64_t nbytes = ceil_div(5 * L, 8);
        if (nb != 5 + nbytes) throw LeafError("P5 length mismatch");
        const uint8_t* d = leaf + 5;
        const unsigned rem = static_cast<unsigned>((5 * L) % 8);
        if (rem && (d[nbytes - 1] & ((1u << (8 - rem)) - 1))) throw LeafError("P5 padding bits not zero");
        codes.resize(L);
        uint32_t acc = 0;
        unsigned bits = 0;
        size_t j = 0;
        for (uint64_t k = 0; k < L; ++k) {
            while (bits < 5) {
                acc = (acc << 8) | d[j++];
                bits += 8;
            }
            bits -= 5;
            codes[k] = static_cast<uint8_t>((acc >> bits) & 31);
            acc &= (1u << bits) - 1;
        }
        for (uint64_t k = 0; k < L; ++k)
            if (codes[k] > 27) throw LeafError("P5 code out of range");
        return Family::Aa;
    }
    if (tag == TAG_B8) {
        if (nb != 5 + L) throw LeafError("B8 length mismatch");
        codes.assign(leaf + 5, leaf + nb);
        for (uint8_t b : codes)
            if (b < 0x21 || b > 0x7E) throw LeafError("B8 byte out of range");
        return Family::Byte;
    }
    char buf[48];
    std::snprintf(buf, sizeof buf, "unknown leaf tag 0x%02x", tag);
    throw LeafError(buf);
}

uint8_t leaf_symbol(const Bytes& leaf, uint64_t i) {
    const uint64_t L = leaf_length(leaf);
    if (i >= L) throw LeafError("symbol index out of range");
    const uint8_t tag = leaf[0];
    auto need = [&](uint64_t nbytes) {
        if (leaf.size() < nbytes) throw LeafError("leaf truncated");
    };
    if (tag == TAG_N2R) {
        need(7);
        const uint64_t R = rd_be(leaf.data() + 5, 2), base = 7 + ceil_div(L, 4);
        need(base + 5 * R);
        uint64_t lo = 0, hi = R;                         // binary search over the sorted runs
        while (lo < hi) {
            const uint64_t mid = (lo + hi) / 2;
            if (rd_be(leaf.data() + base + 5 * mid, 2) <= i) lo = mid + 1;
            else hi = mid;
        }
        if (lo) {
            const uint8_t* rp = leaf.data() + base + 5 * (lo - 1);
            if (i < rd_be(rp, 2) + rd_be(rp + 2, 2)) return rp[4];
        }
        return FROM2[(leaf[7 + (i >> 2)] >> (6 - 2 * (i & 3))) & 3];
    }
    if (tag == TAG_N4) {
        need(5 + ceil_div(L, 2));
        return (leaf[5 + (i >> 1)] >> ((i & 1) ? 0 : 4)) & 15;
    }
    if (tag == TAG_P5) {
        need(5 + ceil_div(5 * L, 8));
        const uint64_t bit = 5 * i;
        const uint64_t p = 5 + (bit >> 3);
        const unsigned w = (static_cast<unsigned>(leaf[p]) << 8) | (p + 1 < leaf.size() ? leaf[p + 1] : 0);
        return static_cast<uint8_t>((w >> (11 - (bit & 7))) & 31);
    }
    if (tag == TAG_B8) {
        need(5 + L);
        return leaf[5 + i];
    }
    throw LeafError("unknown leaf tag");
}

// ============================================================================ segmentation (§4)
const SegParams& seg_params(Family f) {
    // tau = floor(2^64 / 3072) for nuc and byte, 2^53 for aa
    static const SegParams nuc{Family::Nuc, 4, 16, 1024, 16384, 6004799503160661ULL, seed("anchor/nuc")};
    static const SegParams aa{Family::Aa, 5, 12, 2048, 8192, 1ULL << 53, seed("anchor/aa")};
    static const SegParams byt{Family::Byte, 8, 8, 1024, 16384, 6004799503160661ULL, seed("anchor/byte")};
    return f == Family::Nuc ? nuc : f == Family::Aa ? aa : byt;
}

namespace {
inline uint64_t kmer_mask(const SegParams& p) {
    const unsigned w = p.bits * p.k;
    return w >= 64 ? ~0ULL : ((1ULL << w) - 1);
}
}  // namespace

std::vector<uint64_t> anchors(const uint8_t* codes, size_t n, const SegParams& p) {
    std::vector<uint64_t> out;
    const uint64_t mask = kmer_mask(p);
    uint64_t km = 0;
    for (size_t i = 0; i < n; ++i) {
        km = ((km << p.bits) | codes[i]) & mask;
        if (i + 1 >= p.k && mix64(km ^ p.sigma) < p.tau) out.push_back(i);
    }
    return out;
}

std::vector<uint64_t> cuts_from_anchors(uint64_t n, const std::vector<uint64_t>& A, const SegParams& p) {
    std::vector<uint64_t> cuts;
    if (n == 0) return {0};
    uint64_t b = 0;
    while (b < n) {
        const uint64_t lo = b + p.lmin - 1;
        const uint64_t cap = std::min(b + p.lmax, n);
        auto it = std::lower_bound(A.begin(), A.end(), lo);
        const uint64_t c = (it != A.end() && *it < cap) ? *it + 1 : cap;
        cuts.push_back(c);
        b = c;
    }
    return cuts;
}

std::vector<uint64_t> segment(const uint8_t* codes, size_t n, Family f) {
    const SegParams& p = seg_params(f);
    return cuts_from_anchors(n, anchors(codes, n, p), p);
}

bool leaf_is_valid(const uint8_t* codes, size_t L, Family f, bool is_last) {
    const SegParams& p = seg_params(f);
    if (L == 0) return is_last;
    if (L > p.lmax) return false;
    const uint64_t mask = kmer_mask(p);
    uint64_t km = 0;
    bool end_anchor = false;
    for (size_t i = 0; i < L; ++i) {
        km = ((km << p.bits) | codes[i]) & mask;
        if (i + 1 >= p.lmin) {
            const bool a = mix64(km ^ p.sigma) < p.tau;
            if (a && i < L - 1) return false;            // an earlier cut was mandatory
            if (i == L - 1) end_anchor = a;
        }
    }
    if (is_last) return true;
    return (L >= p.lmin && end_anchor) || L == p.lmax;
}

// ============================================================================ grouping and nodes (§5)
namespace {
uint64_t group_sigma() {
    static const uint64_t s = seed("group");
    return s;
}
}  // namespace

bool group_flag(const Hash& h) { return mix64(be64(h.data()) ^ group_sigma()) < (1ULL << 60); }

std::vector<size_t> group_ends(const std::vector<Hash>& hashes) {
    std::vector<size_t> ends;
    const size_t n = hashes.size();
    size_t s = 0;
    while (s < n) {
        const size_t cap = std::min(s + G_MAX, n);
        size_t e = cap;
        for (size_t j = s + G_MIN - 1; j < cap; ++j)
            if (group_flag(hashes[j])) {
                e = j + 1;
                break;
            }
        ends.push_back(e);
        s = e;
    }
    return ends;
}

bool node_is_valid(const std::vector<Hash>& kids, bool is_last) {
    const size_t m = kids.size();
    if (m == 0 || m > G_MAX) return false;
    for (size_t j = G_MIN - 1; j + 1 < m; ++j)
        if (group_flag(kids[j])) return false;
    if (is_last) return true;
    return (m >= G_MIN && group_flag(kids[m - 1])) || m == G_MAX;
}

Bytes encode_node(unsigned level, const Item* kids, size_t m) {
    if (level < 1 || level > 255 || m < 1 || m > G_MAX) throw TreeError("bad node shape");
    Bytes out;
    out.reserve(3 + 40 * m);
    out.push_back(D_NODE);
    out.push_back(static_cast<uint8_t>(level));
    out.push_back(static_cast<uint8_t>(m));
    for (size_t i = 0; i < m; ++i) {
        if (kids[i].len < 1) throw TreeError("a node child must span at least one symbol or record");
        put_u64(out, kids[i].len);
        out.insert(out.end(), kids[i].hash.begin(), kids[i].hash.end());
    }
    return out;
}

unsigned decode_node(const uint8_t* node, size_t nb, std::vector<Item>& kids) {
    if (nb < 3 || node[0] != D_NODE) throw TreeError("not a node");
    const unsigned level = node[1], m = node[2];
    if (level < 1 || m < 1 || m > G_MAX || nb != 3 + 40 * static_cast<size_t>(m)) throw TreeError("bad node encoding");
    kids.clear();
    kids.reserve(m);
    for (unsigned i = 0; i < m; ++i) {
        const uint8_t* p = node + 3 + 40 * i;
        Item it;
        it.len = rd_be(p, 8);
        if (it.len < 1) throw TreeError("bad node encoding: empty child");
        it.hash = hash_at(p + 8);
        kids.push_back(it);
    }
    return level;
}

std::optional<uint64_t> span_of(const std::vector<Item>& kids) {
    uint64_t sum = 0;
    for (const Item& k : kids) {
        if (k.len > UINT64_MAX - sum) return std::nullopt;
        sum += k.len;
    }
    return sum;
}

Hash seq_id(int profile, uint64_t n, const Hash& top) {
    if (profile < 0 || profile > 255) throw Error("profile out of range");
    uint8_t hdr[11] = {D_SEQ, static_cast<uint8_t>(profile), SPEC_VERSION};
    for (int i = 0; i < 8; ++i) hdr[3 + i] = static_cast<uint8_t>(n >> (56 - 8 * i));
    Keccak256 k;
    k.update(hdr, sizeof hdr).update(top);
    return k.digest();
}

void build_levels(std::vector<std::vector<Item>>& levels, ObjectStore& objects) {
    if (levels.empty() || levels[0].empty()) throw TreeError("build_levels needs a non-empty level 0");
    std::vector<Hash> hs;
    while (levels.back().size() > 1) {
        const unsigned lvl = static_cast<unsigned>(levels.size());
        std::vector<Item> nxt;
        {
            const std::vector<Item>& items = levels.back();
            hs.clear();
            for (const Item& it : items) hs.push_back(it.hash);
            size_t s = 0;
            for (size_t e : group_ends(hs)) {
                Bytes node = encode_node(lvl, items.data() + s, e - s);
                Item up;
                up.hash = keccak256(node);
                for (size_t j = s; j < e; ++j) up.len += items[j].len;
                objects[up.hash] = std::move(node);
                nxt.push_back(up);
                s = e;
            }
        }
        levels.push_back(std::move(nxt));
    }
}

std::vector<Bytes> SeqTree::node_list() const {
    std::vector<Bytes> out;
    for (size_t l = 1; l < levels.size(); ++l)
        for (const Item& it : levels[l]) out.push_back(objects.at(it.hash));
    return out;
}

SeqTree build(const uint8_t* codes, size_t n, int profile) {
    const Family fam = family_of(profile);
    SeqTree t;
    t.profile = profile;
    t.n = n;
    t.cuts = segment(codes, n, fam);
    t.levels.emplace_back();
    t.levels[0].reserve(t.cuts.size());
    uint64_t s = 0;
    for (uint64_t c : t.cuts) {
        Bytes leaf = encode_leaf(fam, codes + s, c - s);
        Item it;
        it.hash = leaf_hash(leaf);
        it.len = c - s;
        t.objects[it.hash] = std::move(leaf);
        t.levels[0].push_back(it);
        s = c;
    }
    build_levels(t.levels, t.objects);
    return t;
}

// ============================================================================ local validation
size_t check_tree(int profile, uint64_t n, const Hash& top, const ObjectGetter& get) {
    const Family fam = family_of(profile);
    size_t count = 0;
    std::vector<Item> kids;
    // want_level < 0: unknown (the top); 0: must be a leaf
    std::function<void(const Hash&, uint64_t, bool, int)> walk = [&](const Hash& h, uint64_t span, bool is_last,
                                                                      int want_level) {
        ++count;
        const Bytes* obj = get(h);
        if (want_level != 0 && obj && !obj->empty() && (*obj)[0] == D_NODE && keccak256(*obj) == h) {
            std::vector<Item> ks;
            unsigned lvl = decode_node(*obj, ks);
            if (want_level > 0 && static_cast<int>(lvl) != want_level) throw TreeError("level mismatch");
            std::vector<Hash> hs;
            for (const Item& k : ks) hs.push_back(k.hash);
            if (span_of(ks) != span) throw TreeError("length mismatch");
            if (!node_is_valid(hs, is_last)) throw TreeError("grouping rule violated");
            for (size_t i = 0; i < ks.size(); ++i)
                walk(ks[i].hash, ks[i].len, is_last && i + 1 == ks.size(), static_cast<int>(lvl) - 1);
            return;
        }
        if (!obj || leaf_hash(*obj) != h) throw TreeError("missing or mismatched object");
        if (want_level > 0) throw TreeError("leaf at internal level");
        Bytes codes;
        Family lf;
        try {
            lf = decode_leaf(*obj, codes);
        } catch (const LeafError& e) {
            throw TreeError(std::string("non-canonical leaf: ") + e.what());
        }
        if (lf != fam || codes.size() != span) throw TreeError("leaf family/length mismatch");
        if (!leaf_is_valid(codes.data(), codes.size(), fam, is_last)) throw TreeError("segmentation rule violated");
    };
    const Bytes* t = get(top);
    if (t && !t->empty() && (*t)[0] == D_NODE && keccak256(*t) == top) {
        decode_node(*t, kids);
        if (kids.size() < 2) throw TreeError("top node must have at least two children");
    }
    walk(top, n, true, -1);
    return count;
}

// ============================================================================ range proofs (§6)
RangeProof prove(const SeqTree& t, uint64_t start, uint64_t end) {
    if (!(start <= end && end <= t.n)) throw ProofError("range out of bounds");
    RangeProof p;
    p.id = t.id();
    p.profile = t.profile;
    p.n = t.n;
    p.top = t.top();
    p.start = start;
    p.end = end;
    std::unordered_set<Hash, HashHasher> seen;
    // identical subtrees can occur at several offsets: include each object once, always descend
    std::function<void(const Hash&, size_t, uint64_t)> walk = [&](const Hash& h, size_t level, uint64_t off) {
        const Bytes& obj = t.objects.at(h);
        const bool fresh = seen.insert(h).second;
        if (level == 0) {
            if (fresh) p.leaves.push_back(obj);
            return;
        }
        if (fresh) p.nodes.push_back(obj);
        std::vector<Item> kids;
        decode_node(obj, kids);
        uint64_t o = off;
        for (const Item& k : kids) {
            if (o < end && o + k.len > start) walk(k.hash, level - 1, o);
            o += k.len;
        }
    };
    if (start < end) walk(t.top(), t.depth(), 0);
    return p;
}

Bytes verify(const RangeProof& p, uint64_t max_codes) {
    if (seq_id(p.profile, p.n, p.top) != p.id) throw ProofError("header does not hash to id");
    if (!(p.start <= p.end && p.end <= p.n)) throw ProofError("range out of bounds");
    // the canonical tree of the empty sequence is the empty leaf: any other top is a second id for it
    if (p.n == 0 && p.top != leaf_hash(encode_leaf(family_of(p.profile), nullptr, 0)))
        throw ProofError("an empty sequence's top must be the empty leaf");
    // Anyone can compute a valid id for any n, so end - start is not evidence of anything: no buffer
    // is sized from it. Codes are appended only as checked leaves supply them; a caller that verifies
    // untrusted proofs can bound the range (every visited leaf supplies at least one code, so this
    // also bounds the walk over deduplicated subtrees).
    if (p.end - p.start > max_codes) {                   // in gl1seq.proof's words: "1,234" grouping
        auto grouped = [](uint64_t v) {
            std::string d = std::to_string(v), out;
            for (size_t i = 0; i < d.size(); ++i) {
                if (i && (d.size() - i) % 3 == 0) out.push_back(',');
                out.push_back(d[i]);
            }
            return out;
        };
        throw ProofError("the proof claims " + grouped(p.end - p.start) + " symbols, more than the " + grouped(max_codes) + " allowed");
    }
    const Family fam = family_of(p.profile);
    ObjectStore node_map, leaf_map;
    for (const Bytes& b : p.nodes) {
        if (b.empty()) throw ProofError("objects are never empty");
        if (b.size() > MAX_NODE_BYTES) throw ProofError("object larger than any valid object");
        if (b[0] == D_NODE) node_map[keccak256(b)] = b;
    }
    for (const Bytes& b : p.leaves)
        if (b.empty()) throw ProofError("objects are never empty");
    for (const Bytes& b : p.leaves)
        if (b.size() > MAX_LEAF_BYTES) throw ProofError("object larger than any valid object");
    for (const Bytes& b : p.leaves) leaf_map[leaf_hash(b)] = b;
    Bytes out;
    std::function<void(const Hash&, uint64_t, uint64_t, int)> walk = [&](const Hash& h, uint64_t span, uint64_t off,
                                                                         int want_level) {
        auto nit = want_level != 0 ? node_map.find(h) : node_map.end();
        if (nit != node_map.end()) {
            std::vector<Item> kids;
            const unsigned lvl = decode_node(nit->second, kids);
            if (want_level > 0 && static_cast<int>(lvl) != want_level) throw ProofError("level mismatch");
            if (span_of(kids) != span) throw ProofError("length mismatch");   // no sum modulo 2^64
            uint64_t o = off;
            for (const Item& k : kids) {
                if (o < p.end && o + k.len > p.start) walk(k.hash, k.len, o, static_cast<int>(lvl) - 1);
                o += k.len;
            }
            return;
        }
        auto lit = leaf_map.find(h);
        if (want_level > 0 || lit == leaf_map.end()) throw ProofError("missing object for hash " + hex(h));
        Bytes codes;
        const Family lf = decode_leaf(lit->second, codes);
        if (lf != fam || codes.size() != span) throw ProofError("leaf family/length mismatch");
        const uint64_t a = std::max(p.start, off) - off, b = std::min(p.end, off + span) - off;
        out.insert(out.end(), codes.begin() + static_cast<std::ptrdiff_t>(a), codes.begin() + static_cast<std::ptrdiff_t>(b));
    };
    try {
        if (p.start < p.end) walk(p.top, p.n, 0, -1);
    } catch (const ProofError&) {
        throw;
    } catch (const Error& e) {               // malformed node or leaf inside the proof
        throw ProofError(e.what());
    }
    if (out.size() != p.end - p.start) throw ProofError("incomplete proof");
    return out;
}

size_t proof_size(const RangeProof& p) {
    size_t s = 0;
    for (const Bytes& b : p.nodes) s += b.size();
    for (const Bytes& b : p.leaves) s += b.size();
    return s;
}

json::Value to_json_value(const RangeProof& p) {
    using json::Value;
    Value v = Value::object();
    v.set("gsq", Value::integer(3));
    v.set("kind", Value::string("range"));
    v.set("id", Value::string(hex(p.id)));
    v.set("profile", Value::integer(p.profile));
    v.set("n", Value::uinteger(p.n));
    v.set("top", Value::string(hex(p.top)));
    v.set("start", Value::uinteger(p.start));
    v.set("end", Value::uinteger(p.end));
    Value nodes = Value::array(), leaves = Value::array();
    for (const Bytes& b : p.nodes) nodes.push(Value::string(hex(b)));
    for (const Bytes& b : p.leaves) leaves.push(Value::string(hex(b)));
    v.set("nodes", std::move(nodes));
    v.set("leaves", std::move(leaves));
    return v;
}

std::string to_json(const RangeProof& p) { return json::dumps(to_json_value(p)); }

RangeProof range_proof_from_json(const json::Value& v) {
    RangeProof p;
    const int64_t profile = v.at("profile").as_i64();   // a byte of the id header: no truncation to int
    if (profile < 0 || profile > 255) throw ProofError("profile out of range");
    p.profile = static_cast<int>(profile);
    p.n = v.at("n").as_u64();
    p.top = hash_from_hex(v.at("top").as_str());
    p.id = hash_from_hex(v.at("id").as_str());
    p.start = v.at("start").as_u64();
    p.end = v.at("end").as_u64();
    if (const json::Value* a = v.find("nodes"))
        for (const json::Value& x : a->arr) p.nodes.push_back(unhex(x.as_str()));
    if (const json::Value* a = v.find("leaves"))
        for (const json::Value& x : a->arr) p.leaves.push_back(unhex(x.as_str()));
    return p;
}

// ============================================================================ path proofs (EVM form)
PathProof path_proof(const SeqTree& t, uint64_t pos) {
    if (pos >= t.n) throw ProofError("position out of range");
    PathProof pp;
    Hash h = t.top();
    uint64_t off = 0;
    std::vector<Item> kids;
    for (size_t level = t.depth(); level > 0; --level) {
        const Bytes& node = t.objects.at(h);
        pp.nodes.push_back(node);
        decode_node(node, kids);
        for (const Item& k : kids) {
            if (pos < off + k.len) {
                h = k.hash;
                break;
            }
            off += k.len;
        }
    }
    pp.leaf = t.objects.at(h);
    pp.leaf_offset = off;
    return pp;
}

uint8_t verify_symbol(const Hash& sid, int profile, uint64_t n, const Hash& top, const std::vector<Bytes>& nodes,
                      const Bytes& leaf, uint64_t pos, uint64_t* leaf_offset) {
    if (seq_id(profile, n, top) != sid) throw ProofError("id mismatch");
    if (pos >= n) throw ProofError("path: pos");
    Hash h = top;
    uint64_t span = n, off = 0;
    const size_t depth = nodes.size();
    std::vector<Item> kids;
    for (size_t d = 0; d < depth; ++d) {
        const Bytes& node = nodes[d];
        if (keccak256(node) != h) throw ProofError("path: node hash");
        unsigned lvl;
        try {
            lvl = decode_node(node, kids);
        } catch (const TreeError& e) {
            throw ProofError(std::string("path: ") + e.what());
        }
        if (lvl != depth - d) throw ProofError("path: node level");
        if (span_of(kids) != span) throw ProofError("path: child lengths");    // no sum modulo 2^64
        uint64_t acc = 0, nspan = 0;
        bool found = false;
        Hash nxt{};
        for (const Item& k : kids) {
            if (pos < off + acc + k.len) {
                nxt = k.hash;
                nspan = k.len;
                found = true;
                break;
            }
            acc += k.len;
        }
        if (!found) throw ProofError("path: child lengths");
        h = nxt;
        span = nspan;
        off += acc;
    }
    if (leaf_hash(leaf) != h) throw ProofError("path: leaf hash");
    Bytes codes;
    try {
        decode_leaf(leaf, codes);
    } catch (const LeafError& e) {
        throw ProofError(std::string("path: ") + e.what());
    }
    if (codes.size() != span) throw ProofError("path: leaf length");
    if (family_of(profile) != (leaf[0] == TAG_P5 ? Family::Aa : leaf[0] == TAG_B8 ? Family::Byte : Family::Nuc))
        throw ProofError("path: leaf family");
    if (leaf_offset) *leaf_offset = off;
    return codes[pos - off];
}

}  // namespace gsq
