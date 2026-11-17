// Splice certificates and certified receipts (§9.1), and the binary encodings of range proofs and
// splice certificates (§6.1), as gl1seq.certify and gl1seq.binary.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <functional>
#include <memory>
#include <set>
#include <unordered_set>

#include "../gsq.hpp"

namespace gsq {

namespace {

inline void put_u64(Bytes& o, uint64_t v) {
    for (int s = 56; s >= 0; s -= 8) o.push_back(static_cast<uint8_t>(v >> s));
}
inline void put_uv(Bytes& o, uint64_t x) {
    const Bytes b = uvarint(x);
    o.insert(o.end(), b.begin(), b.end());
}
inline uint64_t rd_be(const uint8_t* p, unsigned n) {
    uint64_t v = 0;
    for (unsigned i = 0; i < n; ++i) v = (v << 8) | p[i];
    return v;
}

// the codes a literal may hold (SPEC §2): nuc 0..15, aa 0..27, byte 0x21..0x7E
inline bool code_ok(Family f, uint8_t c) {
    return f == Family::Nuc ? c <= 15 : f == Family::Aa ? c <= 27 : (c >= 0x21 && c <= 0x7E);
}

const uint8_t MAGIC[4] = {'G', 'S', 'Q', 0x03};

// ---------------------------------------------------------------------------- binary reader
struct Reader {
    const uint8_t* b;
    size_t n, i = 0;
    Reader(const uint8_t* p, size_t len) : b(p), n(len) {}

    const uint8_t* take(uint64_t k) {
        if (k > n - i) throw BinaryError("truncated");
        const uint8_t* p = b + i;
        i += static_cast<size_t>(k);
        return p;
    }
    uint8_t u8() { return *take(1); }
    uint64_t u64() { return rd_be(take(8), 8); }
    uint64_t uv() {                                      // minimal LEB128 below 2^64 (§1)
        try {
            return read_uvarint(b, n, i);
        } catch (const DeltaError& e) {                  // in gl1seq.binary's words
            const std::string w = e.what();
            throw BinaryError(w == "truncated varint" ? "truncated" : w == "varint too long" ? "overlong varint" : w);
        }
    }
    // a count of items that take at least `unit` bytes each (gl1seq.binary._Reader.count)
    uint64_t count(uint64_t unit) {
        const uint64_t k = uv();
        if (k > (n - i) / unit) throw BinaryError("count runs past the end");
        return k;
    }
    void envelope(uint8_t kind, const char* what) {
        if (std::memcmp(take(4), MAGIC, 4) != 0 || u8() != kind) throw BinaryError(std::string("not a gl1-seq binary ") + what);
    }
    int profile() {
        const int p = u8();
        try {
            family_of(p);
        } catch (const Error&) {
            throw BinaryError("unknown profile " + std::to_string(p));
        }
        return p;
    }
    void end() const {
        if (i != n) throw BinaryError("trailing bytes");
    }
};

void put_objects(Bytes& out, const std::vector<Bytes>& nodes, const std::vector<Bytes>& leaves) {
    for (int list = 0; list < 2; ++list) {
        const std::vector<Bytes>& objs = list ? leaves : nodes;
        const size_t cap = list ? MAX_LEAF_BYTES : MAX_NODE_BYTES;
        put_uv(out, objs.size());
        for (const Bytes& x : objs) {
            if (x.empty()) throw BinaryError("objects are never empty");
            if (x.size() > cap) throw BinaryError("object larger than any valid object");
            put_uv(out, x.size());
            out.insert(out.end(), x.begin(), x.end());
        }
    }
}

void read_objects(Reader& r, std::vector<Bytes>& nodes, std::vector<Bytes>& leaves) {
    for (int list = 0; list < 2; ++list) {
        std::vector<Bytes>& objs = list ? leaves : nodes;
        const size_t cap = list ? MAX_LEAF_BYTES : MAX_NODE_BYTES;
        const uint64_t k = r.count(2);
        objs.clear();
        objs.reserve(static_cast<size_t>(k));
        for (uint64_t j = 0; j < k; ++j) {
            const uint64_t ln = r.uv();
            if (ln > cap) throw BinaryError("object larger than any valid object");
            const uint8_t* p = r.take(ln);
            objs.emplace_back(p, p + ln);
        }
    }
}

Family family_for_encoding(int profile) {
    try {
        return family_of(profile);
    } catch (const Error&) {
        throw BinaryError("unknown profile " + std::to_string(profile));
    }
}

}  // namespace

// ============================================================================ binary encodings (§6.1)
bool is_binary(const uint8_t* b, size_t n) { return n >= 4 && std::memcmp(b, MAGIC, 4) == 0; }

uint8_t binary_kind(const uint8_t* b, size_t n) {
    if (n < 5 || !is_binary(b, n)) throw BinaryError("not a gl1-seq binary object");
    return b[4];
}

Bytes encode_proof(const RangeProof& p) {
    family_for_encoding(p.profile);
    Bytes out(MAGIC, MAGIC + 4);
    out.push_back(BIN_KIND_RANGE);
    out.push_back(static_cast<uint8_t>(p.profile));
    put_u64(out, p.n);
    out.insert(out.end(), p.top.begin(), p.top.end());
    put_u64(out, p.start);
    put_u64(out, p.end);
    put_objects(out, p.nodes, p.leaves);
    return out;
}

RangeProof decode_proof(const uint8_t* b, size_t n) {
    Reader r(b, n);
    r.envelope(BIN_KIND_RANGE, "range proof");
    RangeProof p;
    p.profile = r.profile();
    p.n = r.u64();
    p.top = hash_at(r.take(32));
    p.start = r.u64();
    p.end = r.u64();
    read_objects(r, p.nodes, p.leaves);
    r.end();
    p.id = seq_id(p.profile, p.n, p.top);
    return p;
}

Bytes encode_certificate(const SpliceCertificate& c) {
    const Family fam = family_for_encoding(c.profile);
    Bytes out(MAGIC, MAGIC + 4);
    out.push_back(BIN_KIND_SPLICE);
    out.push_back(static_cast<uint8_t>(c.profile));
    put_uv(out, c.inputs.size());
    for (const SeqHeader& h : c.inputs) {
        put_u64(out, h.n);
        out.insert(out.end(), h.top.begin(), h.top.end());
    }
    put_uv(out, c.pieces.size());
    for (const SplicePiece& pc : c.pieces) {
        if (pc.literal) {
            for (uint8_t x : pc.codes)
                if (!code_ok(fam, x)) throw BinaryError("literal code outside the profile's alphabet");
            out.push_back(0x01);
            put_uv(out, pc.codes.size());
            out.insert(out.end(), pc.codes.begin(), pc.codes.end());
        } else {
            out.push_back(0x00);
            put_uv(out, pc.input);
            put_uv(out, pc.start);
            put_uv(out, pc.end);
        }
    }
    put_u64(out, c.output.n);
    out.insert(out.end(), c.output.top.begin(), c.output.top.end());
    put_objects(out, c.nodes, c.leaves);
    return out;
}

SpliceCertificate decode_certificate(const uint8_t* b, size_t n) {
    Reader r(b, n);
    r.envelope(BIN_KIND_SPLICE, "splice certificate");
    SpliceCertificate c;
    c.profile = r.profile();
    const Family fam = family_of(c.profile);
    for (uint64_t k = r.count(40); k > 0; --k) {
        SeqHeader h;
        h.n = r.u64();
        h.top = hash_at(r.take(32));
        c.inputs.push_back(h);
    }
    for (uint64_t k = r.count(2); k > 0; --k) {
        SplicePiece pc;
        const uint8_t tag = r.u8();
        if (tag == 0x00) {
            pc.input = r.uv();
            pc.start = r.uv();
            pc.end = r.uv();
        } else if (tag == 0x01) {
            const uint64_t len = r.uv();
            const uint8_t* p = r.take(len);
            pc.literal = true;
            pc.codes.assign(p, p + len);
            for (uint8_t x : pc.codes)
                if (!code_ok(fam, x)) throw BinaryError("literal code outside the profile's alphabet");
        } else {
            throw BinaryError("unknown piece tag");
        }
        c.pieces.push_back(std::move(pc));
    }
    c.output.n = r.u64();
    c.output.top = hash_at(r.take(32));
    read_objects(r, c.nodes, c.leaves);
    r.end();
    return c;
}

// ---------------------------------------------------------------------------- compact certificates (3.2)
namespace {

// A letters piece of tag 0x02 (gl1seq.binary._read_letters): uvarint(total), then chunks
// uvarint(b) | b bytes, chunk j the canonical leaf of codes [j Lmax, min((j + 1) Lmax, total)).
void read_letters(Reader& r, Family fam, uint64_t lmax, Bytes& codes) {
    const uint64_t total = r.uv();
    // a chunk of b bytes holds fewer than 8 b codes (bounded by the whole input, as the reference does)
    if (r.n < (UINT64_MAX >> 3) && total > (static_cast<uint64_t>(r.n) << 3)) throw BinaryError("letters run past the end");
    codes.clear();                                       // grows with checked chunks only, never by `total`
    Bytes c;
    while (codes.size() < total) {
        const uint64_t ln = r.uv();
        if (ln > MAX_LEAF_BYTES) throw BinaryError("letters chunk larger than any leaf");
        const uint8_t* raw = r.take(ln);
        Family f;
        try {
            f = decode_leaf(raw, static_cast<size_t>(ln), c);
        } catch (const LeafError& e) {
            throw BinaryError(std::string("letters chunk: ") + e.what());
        }
        if (f != fam) throw BinaryError("letters of another family");
        bool ok = c.size() == std::min<uint64_t>(lmax, total - codes.size());
        if (ok) {                                        // the strict decoder is a bijection; checked anyway, as the reference does
            const Bytes again = encode_leaf(fam, c);
            ok = again.size() == ln && std::equal(again.begin(), again.end(), raw);
        }
        if (!ok) throw BinaryError("letters chunk of the wrong length");
        codes.insert(codes.end(), c.begin(), c.end());
    }
}

Bytes read_literal_object(Reader& r, size_t cap) {      // tag 0x00: uvarint(len) | len bytes, 1 <= len <= cap
    const uint64_t ln = r.uv();
    if (ln == 0) throw BinaryError("objects are never empty");
    if (ln > cap) throw BinaryError("object larger than any valid object");
    const uint8_t* p = r.take(ln);
    return Bytes(p, p + ln);
}

struct CompactOp {                                       // children [i, j) of the base, or one new child
    bool copy = false;
    uint64_t i = 0, j = 0;                               // copy: i < j (checked against the base later)
    const uint8_t* hash = nullptr;                       // new child: 32 bytes of the input, and its length >= 1
    uint64_t len = 0;
};
struct CompactNode {                                     // a derived node at list position `entry`
    size_t entry = 0;
    uint64_t base = 0;
    unsigned level = 0;
    std::vector<CompactOp> ops;
};
struct CompactSeg {                                      // codes [a, b) of leaf entry (kind 0) or piece (kind 1) `src`
    uint8_t kind = 0;
    uint64_t src = 0, a = 0, b = 0;
};
struct CompactLeaf {                                     // a derived leaf at list position `entry`
    size_t entry = 0;
    std::vector<CompactSeg> segs;
};

}  // namespace

SpliceCertificate decode_certificate_compact(const uint8_t* b, size_t n, uint64_t max_bytes, bool bound_below_zero) {
    uint64_t built = 0;                                  // bytes of letters and objects built so far
    auto grow = [&](uint64_t k) {
        built = k > UINT64_MAX - built ? UINT64_MAX : built + k;
        if (bound_below_zero || built > max_bytes)
            throw BinaryError("decoded certificate larger than the bound of " + std::to_string(bound_below_zero ? 0 : max_bytes) + " bytes");
    };
    Reader r(b, n);
    if (std::memcmp(r.take(4), MAGIC, 4) != 0 || r.u8() != BIN_KIND_SPLICE_COMPACT)
        throw BinaryError("not a gl1-seq compact splice certificate");
    SpliceCertificate c;
    c.profile = r.profile();
    const Family fam = family_of(c.profile);
    const uint64_t lmax = seg_params(fam).lmax;          // 16,384 nucleotides or bytes, 8,192 residues
    for (uint64_t k = r.count(40); k > 0; --k) {
        SeqHeader h;
        h.n = r.u64();
        h.top = hash_at(r.take(32));
        c.inputs.push_back(h);
    }
    for (uint64_t k = r.count(2); k > 0; --k) {
        SplicePiece pc;
        const uint8_t tag = r.u8();
        if (tag == 0x00) {
            pc.input = r.uv();
            pc.start = r.uv();
            pc.end = r.uv();
        } else if (tag == 0x01) {                        // one byte per code, as kind 0x02
            const uint64_t len = r.uv();
            const uint8_t* p = r.take(len);
            pc.literal = true;
            pc.codes.assign(p, p + len);
            for (uint8_t x : pc.codes)
                if (!code_ok(fam, x)) throw BinaryError("literal code outside the profile's alphabet");
            grow(pc.codes.size());
        } else if (tag == 0x02) {                        // packed by the leaf codec
            pc.literal = true;
            read_letters(r, fam, lmax, pc.codes);
            grow(pc.codes.size());
        } else {
            throw BinaryError("unknown piece tag");
        }
        c.pieces.push_back(std::move(pc));
    }
    c.output.n = r.u64();
    c.output.top = hash_at(r.take(32));

    // the object lists, syntax only: literal entries go to their list positions, derivations wait
    // until every byte has been read (gl1seq.binary refuses trailing bytes before building anything)
    std::vector<uint8_t> node_literal, leaf_literal;
    std::vector<CompactNode> derived_nodes;
    std::vector<CompactLeaf> derived_leaves;
    for (uint64_t e = 0, k = r.count(2); e < k; ++e) {
        const uint8_t tag = r.u8();
        if (tag == 0x00) {
            c.nodes.push_back(read_literal_object(r, MAX_NODE_BYTES));
            node_literal.push_back(1);
        } else if (tag == 0x01) {
            CompactNode d;
            d.entry = c.nodes.size();
            d.base = r.uv();
            d.level = r.u8();
            for (uint64_t m = r.count(3); m > 0; --m) {
                CompactOp op;
                const uint8_t t = r.u8();
                if (t == 0x00) {
                    op.copy = true;
                    op.i = r.uv();
                    op.j = r.uv();
                    if (!(op.i < op.j)) throw BinaryError("empty or reversed child range");
                } else if (t == 0x01) {
                    op.hash = r.take(32);
                    op.len = r.uv();
                    if (op.len < 1) throw BinaryError("a node child spans at least one symbol");
                } else {
                    throw BinaryError("unknown node op");
                }
                d.ops.push_back(op);
            }
            if (d.ops.empty()) throw BinaryError("a derived node has children");
            c.nodes.emplace_back();
            node_literal.push_back(0);
            derived_nodes.push_back(std::move(d));
        } else {
            throw BinaryError("unknown object tag");
        }
    }
    for (uint64_t e = 0, k = r.count(2); e < k; ++e) {
        const uint8_t tag = r.u8();
        if (tag == 0x00) {
            c.leaves.push_back(read_literal_object(r, MAX_LEAF_BYTES));
            leaf_literal.push_back(1);
        } else if (tag == 0x01) {
            CompactLeaf d;
            d.entry = c.leaves.size();
            for (uint64_t m = r.count(4); m > 0; --m) {
                CompactSeg s;
                s.kind = r.u8();
                s.src = r.uv();
                s.a = r.uv();
                s.b = r.uv();
                if (s.kind > 1 || !(s.a < s.b)) throw BinaryError("bad leaf segment");
                d.segs.push_back(s);
            }
            if (d.segs.empty()) throw BinaryError("a derived leaf has segments");
            c.leaves.emplace_back();
            leaf_literal.push_back(0);
            derived_leaves.push_back(std::move(d));
        } else {
            throw BinaryError("unknown object tag");
        }
    }
    r.end();

    // the nodes, in list order: a literal is counted; a derived node is encode_node(level, children),
    // the children taken from a literal base (decoded once) and given new, its shape checked once every
    // range is (nothing is copied before), then counted
    std::unordered_map<uint64_t, std::vector<Item>> base_kids;
    std::vector<Item> kids;
    size_t next_derived = 0;
    for (size_t e = 0; e < c.nodes.size(); ++e) {
        if (node_literal[e]) {
            grow(c.nodes[e].size());
            continue;
        }
        const CompactNode& d = derived_nodes[next_derived++];
        if (d.base >= c.nodes.size() || !node_literal[static_cast<size_t>(d.base)])
            throw BinaryError("a derived node names a missing or derived base");
        auto it = base_kids.find(d.base);
        if (it == base_kids.end()) {
            std::vector<Item> bk;
            try {
                decode_node(c.nodes[static_cast<size_t>(d.base)], bk);
            } catch (const TreeError& ex) {
                throw BinaryError(std::string("base node: ") + ex.what());
            }
            it = base_kids.emplace(d.base, std::move(bk)).first;
        }
        const std::vector<Item>& bk = it->second;
        uint64_t m = 0;                                  // children, counted up to G_MAX + 1
        for (const CompactOp& op : d.ops) {
            if (op.copy && op.j > bk.size()) throw BinaryError("child range outside the base node");
            m = std::min<uint64_t>(m + (op.copy ? op.j - op.i : 1), G_MAX + 1);
        }
        if (d.level < 1 || m < 1 || m > G_MAX) throw BinaryError("derived node: bad node shape");
        kids.clear();
        for (const CompactOp& op : d.ops) {
            if (op.copy) {
                kids.insert(kids.end(), bk.begin() + static_cast<std::ptrdiff_t>(op.i), bk.begin() + static_cast<std::ptrdiff_t>(op.j));
            } else {
                Item x;
                x.hash = hash_at(op.hash);
                x.len = op.len;
                kids.push_back(x);
            }
        }
        try {
            c.nodes[d.entry] = encode_node(d.level, kids);
        } catch (const TreeError& ex) {                  // not reached: the shape and lengths are checked above
            throw BinaryError(std::string("derived node: ") + ex.what());
        }
        grow(c.nodes[d.entry].size());
    }

    // the leaves, in list order: a literal is counted; a derived leaf is the canonical leaf of the
    // segments' codes, from literal leaves of the family (decoded once) and letters pieces, at most
    // Lmax codes (counted before each copy), then counted
    std::unordered_map<uint64_t, Bytes> source_codes;
    Bytes acc;
    next_derived = 0;
    for (size_t e = 0; e < c.leaves.size(); ++e) {
        if (leaf_literal[e]) {
            grow(c.leaves[e].size());
            continue;
        }
        const CompactLeaf& d = derived_leaves[next_derived++];
        acc.clear();
        for (const CompactSeg& s : d.segs) {
            const Bytes* src = nullptr;
            if (s.kind == 0) {
                if (s.src >= c.leaves.size() || !leaf_literal[static_cast<size_t>(s.src)])
                    throw BinaryError("a derived leaf names a missing or derived leaf");
                auto it = source_codes.find(s.src);
                if (it == source_codes.end()) {
                    Bytes codes;
                    Family f;
                    try {
                        f = decode_leaf(c.leaves[static_cast<size_t>(s.src)], codes);
                    } catch (const LeafError& ex) {
                        throw BinaryError(std::string("source leaf: ") + ex.what());
                    }
                    if (f != fam) throw BinaryError("source leaf of another family");
                    it = source_codes.emplace(s.src, std::move(codes)).first;
                }
                src = &it->second;
            } else {
                if (s.src >= c.pieces.size() || !c.pieces[static_cast<size_t>(s.src)].literal)
                    throw BinaryError("a derived leaf names a missing letters piece");
                src = &c.pieces[static_cast<size_t>(s.src)].codes;
            }
            if (s.b > src->size()) throw BinaryError("leaf segment outside its source");
            // len(acc) + b - a > Lmax, counted before the copy as the reference counts it
            if (s.b - s.a > lmax - acc.size()) throw BinaryError("derived leaf longer than Lmax");
            acc.insert(acc.end(), src->begin() + static_cast<std::ptrdiff_t>(s.a), src->begin() + static_cast<std::ptrdiff_t>(s.b));
        }
        try {
            c.leaves[d.entry] = encode_leaf(fam, acc);
        } catch (const LeafError& ex) {                  // not reached: every code comes from the family
            throw BinaryError(std::string("derived leaf: ") + ex.what());
        }
        grow(c.leaves[d.entry].size());
    }
    return c;
}

SpliceCertificate decode_any_certificate(const uint8_t* b, size_t n, uint64_t max_bytes, bool bound_below_zero) {
    if (n >= 5 && is_binary(b, n) && b[4] == BIN_KIND_SPLICE_COMPACT)
        return decode_certificate_compact(b, n, max_bytes, bound_below_zero);
    return decode_certificate(b, n);
}

// ============================================================================ the JSON form (§9.1)
// The reference reads documents as Python objects: a field of the wrong JSON type raises a Python
// exception (KeyError, TypeError, ...) that its readers report as "malformed <document>: <type>
// <message>". These helpers give the same exceptions with the same messages.
namespace py {

struct Exc : Error {                                     // a Python built-in exception
    std::string type;
    Exc(std::string t, const std::string& msg) : Error(msg), type(std::move(t)) {}
};

std::string type_name(const json::Value& v) {
    using T = json::Value::Type;
    switch (v.type) {
        case T::Null: return "NoneType";
        case T::Bool: return "bool";
        case T::Int: return "int";
        case T::Float: return "float";
        case T::String: return "str";
        case T::Array: return "list";
        case T::Object: return "dict";
    }
    return "object";
}

const json::Value* lookup(const json::Value& obj, const char* key) {
    const json::Value* x = nullptr;
    for (const auto& kv : obj.obj)
        if (kv.first == key) x = &kv.second;             // the last of a repeated key, as json.loads
    return x;
}

// obj[key]
const json::Value& sub(const json::Value& obj, const char* key) {
    using T = json::Value::Type;
    if (obj.type == T::Array) throw Exc("TypeError", "list indices must be integers or slices, not str");
    if (obj.type == T::String) throw Exc("TypeError", "string indices must be integers, not 'str'");
    if (obj.type != T::Object) throw Exc("TypeError", "'" + type_name(obj) + "' object is not subscriptable");
    const json::Value* x = lookup(obj, key);
    if (!x) throw Exc("KeyError", std::string("'") + key + "'");
    return *x;
}

// obj.get(key), nullptr for None
const json::Value* get(const json::Value& obj, const char* key) {
    if (!obj.is_object()) throw Exc("AttributeError", "'" + type_name(obj) + "' object has no attribute 'get'");
    return lookup(obj, key);
}

// key in obj
bool contains(const json::Value& obj, const char* key) {
    using T = json::Value::Type;
    switch (obj.type) {
        case T::Object: return lookup(obj, key) != nullptr;
        case T::Array:
            for (const json::Value& x : obj.arr)
                if (x.is_string() && x.text == key) return true;
            return false;
        case T::String: return obj.text.find(key) != std::string::npos;
        default: throw Exc("TypeError", "argument of type '" + type_name(obj) + "' is not iterable");
    }
}

// for x in v: an array's items, a string's characters, an object's keys
std::vector<json::Value> iter(const json::Value& v) {
    using T = json::Value::Type;
    if (v.type == T::Array) return v.arr;
    std::vector<json::Value> out;
    if (v.type == T::Object) {
        for (const auto& kv : v.obj)
            if (std::none_of(out.begin(), out.end(), [&](const json::Value& k) { return k.text == kv.first; }))
                out.push_back(json::Value::string(kv.first));
        return out;
    }
    if (v.type != T::String) throw Exc("TypeError", "'" + type_name(v) + "' object is not iterable");
    for (size_t i = 0; i < v.text.size();) {             // code points of UTF-8
        const unsigned char c = static_cast<unsigned char>(v.text[i]);
        const size_t k = c >= 0xF0 ? 4 : c >= 0xE0 ? 3 : c >= 0xC0 ? 2 : 1;
        out.push_back(json::Value::string(v.text.substr(i, k)));
        i += k;
    }
    return out;
}

// a, b = v
std::pair<json::Value, json::Value> unpack2(const json::Value& v) {
    using T = json::Value::Type;
    if (v.type != T::Array && v.type != T::Object && v.type != T::String)
        throw Exc("TypeError", "cannot unpack non-iterable " + type_name(v) + " object");
    const std::vector<json::Value> xs = iter(v);
    if (xs.size() < 2) throw Exc("ValueError", "not enough values to unpack (expected 2, got " + std::to_string(xs.size()) + ")");
    if (xs.size() > 2) throw Exc("ValueError", "too many values to unpack (expected 2)");
    return {xs[0], xs[1]};
}

// bool(v)
bool truthy(const json::Value& v) {
    using T = json::Value::Type;
    switch (v.type) {
        case T::Null: return false;
        case T::Bool: return v.b;
        case T::String: return !v.text.empty();
        case T::Array: return !v.arr.empty();
        case T::Object: return !v.obj.empty();
        case T::Int:
        case T::Float:                                   // zero: no non-zero digit before an exponent
            for (char c : v.text) {
                if (c == 'e' || c == 'E') break;
                if (c >= '1' && c <= '9') return true;
            }
            return false;
    }
    return false;
}

// a == b: numbers by value (True == 1 == 1.0), objects whatever their key order
bool eq(const json::Value& x, const json::Value& y) {
    using T = json::Value::Type;
    auto numeric = [](const json::Value& v) { return v.type == T::Bool || v.type == T::Int || v.type == T::Float; };
    if (numeric(x) && numeric(y)) {
        auto int_text = [](const json::Value& v) -> std::string {   // exact integer text, "" for a fraction
            if (v.type == T::Bool) return v.b ? "1" : "0";
            std::string t = v.text;
            if (v.type == T::Float) {
                const double d = std::strtod(t.c_str(), nullptr);
                if (!(d == std::floor(d))) return "";
                char buf[400];
                std::snprintf(buf, sizeof buf, "%.0f", d);
                t = buf;
            }
            if (t == "-0") t = "0";
            return t;
        };
        if (x.type == T::Float && y.type == T::Float) return std::strtod(x.text.c_str(), nullptr) == std::strtod(y.text.c_str(), nullptr);
        const std::string a = int_text(x), b = int_text(y);
        return !a.empty() && a == b;
    }
    if (x.type != y.type) return false;
    switch (x.type) {
        case T::Null: return true;
        case T::String: return x.text == y.text;
        case T::Array:
            if (x.arr.size() != y.arr.size()) return false;
            for (size_t i = 0; i < x.arr.size(); ++i)
                if (!eq(x.arr[i], y.arr[i])) return false;
            return true;
        case T::Object: {
            const std::vector<json::Value> kx = iter(x), ky = iter(y);
            if (kx.size() != ky.size()) return false;
            for (const json::Value& k : kx) {
                const json::Value* b = lookup(y, k.text.c_str());
                if (!b || !eq(*lookup(x, k.text.c_str()), *b)) return false;
            }
            return true;
        }
        default: return false;
    }
}

bool eq(const json::Value* x, const json::Value& y) { return eq(x ? *x : json::Value::null(), y); }

// x in d for a dict d with str keys: refuses what Python cannot hash
void hashable(const json::Value& v) {
    if (v.is_array() || v.is_object()) throw Exc("TypeError", "unhashable type: '" + type_name(v) + "'");
}

}  // namespace py

namespace {

// 1234567 -> "1,234,567" (Python's format spec ",")
std::string grouped(uint64_t v) {
    std::string d = std::to_string(v), out;
    for (size_t i = 0; i < d.size(); ++i) {
        if (i && (d.size() - i) % 3 == 0) out.push_back(',');
        out.push_back(d[i]);
    }
    return out;
}

// gl1seq.certify._hx: an optional 0x, then an even number of hex digits
Bytes strict_hex(const json::Value& v) {
    if (!v.is_string()) throw CertError("expected a hex string");
    const std::string& s = v.text;
    const size_t at = s.size() >= 2 && s[0] == '0' && s[1] == 'x' ? 2 : 0;
    if ((s.size() - at) % 2) throw CertError("malformed hex string");
    for (size_t i = at; i < s.size(); ++i) {
        const char c = s[i];
        if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F'))) throw CertError("malformed hex string");
    }
    return unhex(s.substr(at));
}

bool same_bytes(const Bytes& b, const Hash& h) { return b.size() == h.size() && std::equal(b.begin(), b.end(), h.begin()); }

// gl1seq.certify._uint: a u64 given as a JSON integer or a string of at most 20 decimal digits
uint64_t cert_uint(const json::Value& v, const std::string& what) {
    if (v.is_bool()) throw CertError(what + " must be an integer");
    const bool digits = v.is_string() && !v.text.empty() && v.text.size() <= 20 &&
                        std::all_of(v.text.begin(), v.text.end(), [](char c) { return c >= '0' && c <= '9'; });
    if (!v.is_int() && !digits) throw CertError(what + " must be an integer below 2^64");
    std::string t = v.text;
    if (t[0] == '-') {
        if (t.find_first_not_of("0", 1) != std::string::npos) throw CertError(what + " must not be negative");
        return 0;                                        // -0
    }
    uint64_t x = 0;
    for (char c : t) {
        const uint64_t d = static_cast<uint64_t>(c - '0');
        if (x > (UINT64_MAX - d) / 10) throw CertError(what + " must be below 2^64");
        x = x * 10 + d;
    }
    return x;
}

// a sequence header {"n", "top", "id"?} (gl1seq.certify._parse_fields)
SeqHeader header_from_json(const json::Value& d, int profile, const char* what) {
    SeqHeader h;
    h.n = cert_uint(py::sub(d, "n"), std::string(what) + " length");
    const Bytes top = strict_hex(py::sub(d, "top"));
    if (top.size() != 32) throw CertError(std::string("bad ") + what + " header");
    h.top = hash_at(top.data());
    if (py::contains(d, "id") && !same_bytes(strict_hex(py::sub(d, "id")), h.id(profile)))
        throw CertError(std::string(what) + " header does not hash to its id");
    return h;
}

json::Value header_json(const SeqHeader& h, int profile) {
    json::Value o = json::Value::object();
    o.set("id", json::Value::string(hex(h.id(profile))));
    o.set("n", json::Value::uinteger(h.n));
    o.set("top", json::Value::string(hex(h.top)));
    return o;
}

#include "unicode_lower.inc"

// the code point of the UTF-8 sequence of `len` bytes at s[i]
uint32_t code_point_at(const std::string& s, size_t i, size_t len) {
    const unsigned char c = static_cast<unsigned char>(s[i]);
    uint32_t cp = len == 1 ? c : len == 2 ? (c & 0x1Fu) : len == 3 ? (c & 0x0Fu) : (c & 0x07u);
    for (size_t j = 1; j < len && i + j < s.size(); ++j) cp = (cp << 6) | (static_cast<unsigned char>(s[i + j]) & 0x3Fu);
    return cp;
}

bool py_isspace(uint32_t cp) {                           // str.isspace()
    return cp == ' ' || (cp >= 0x09 && cp <= 0x0D) || (cp >= 0x1C && cp <= 0x1F) || cp == 0x85 || cp == 0xA0 || cp == 0x1680 ||
           (cp >= 0x2000 && cp <= 0x200A) || cp == 0x2028 || cp == 0x2029 || cp == 0x202F || cp == 0x205F || cp == 0x3000;
}

bool py_islower(uint32_t cp) {                           // str.islower() of one character
    if (cp < 0x80) return cp >= 'a' && cp <= 'z';
    size_t lo = 0, hi = sizeof PY_LOWER_RANGES / sizeof PY_LOWER_RANGES[0];
    while (lo < hi) {                                    // the last range starting at or before cp
        const size_t mid = (lo + hi) / 2;
        if (PY_LOWER_RANGES[mid][0] <= cp) lo = mid + 1;
        else hi = mid;
    }
    return lo > 0 && cp <= PY_LOWER_RANGES[lo - 1][1];
}

SpliceCertificate certificate_fields(const json::Value& v) {
    SpliceCertificate c;
    try {                                                // bad profile: KeyError, ValueError, TypeError
        const uint64_t p = cert_uint(py::sub(v, "profile"), "profile");
        if (p < DNA || p > TEXT) throw CertError(std::to_string(p));   // get_profile: KeyError(p)
        c.profile = static_cast<int>(p);
    } catch (const py::Exc& e) {
        throw CertError(std::string("bad profile: ") + e.what());
    } catch (const CertError& e) {
        throw CertError(std::string("bad profile: ") + e.what());
    }
    const Family fam = family_of(c.profile);
    for (const char* name : {"inputs", "pieces", "nodes", "leaves"}) {
        const json::Value* x = py::lookup(v, name);
        if (x && !x->is_array()) throw CertError(std::string(name) + " must be a list");
    }
    static const json::Value none = json::Value::array();
    auto list = [&](const char* name) -> const json::Value& {
        const json::Value* x = py::lookup(v, name);
        return x ? *x : none;
    };
    for (const json::Value& d : list("inputs").arr) {
        c.inputs.push_back(header_from_json(d, c.profile, "input"));
        // the canonical tree of the empty sequence is the empty leaf: any other top is a second id
        // for it (§4)
        if (c.inputs.back().n == 0 && c.inputs.back().top != leaf_hash(encode_leaf(fam, nullptr, 0)))
            throw CertError("an empty input's top must be the empty leaf");
    }
    for (const json::Value& d : list("pieces").arr) {
        SplicePiece pc;
        if (py::contains(d, "letters")) {
            // §9.1: symbols of the profile, uppercase for nucleotides and proteins, no whitespace
            // (normalization would drop whitespace and fold case silently: refuse them here)
            const json::Value& l = py::sub(d, "letters");
            bool ok = l.is_string();
            for (size_t i = 0; ok && i < l.text.size();) {
                const unsigned char ch = static_cast<unsigned char>(l.text[i]);
                const size_t k = ch >= 0xF0 ? 4 : ch >= 0xE0 ? 3 : ch >= 0xC0 ? 2 : 1;
                const uint32_t cp = code_point_at(l.text, i, k);
                if (py_isspace(cp) || (fam != Family::Byte && py_islower(cp))) ok = false;
                i += k;
            }
            if (!ok) throw CertError("letters must be symbols of the profile, uppercase, without whitespace");
            try {
                pc.codes = normalize_text(l.text, c.profile);
            } catch (const NormalizationError& e) {
                throw CertError(std::string("letters: ") + e.what());
            }
            // one spelling per literal (U only in RNA, T only in DNA): the JSON form is canonical,
            // and decoding its binary form gives it back
            if (render(pc.codes, c.profile) != l.text) throw CertError("letters must be the profile's spelling of their codes");
            pc.literal = true;
        } else {
            pc.input = cert_uint(py::sub(d, "input"), "piece input");
            if (pc.input >= c.inputs.size()) throw CertError("piece names a missing input");
            pc.start = cert_uint(py::sub(d, "start"), "piece start");
            pc.end = cert_uint(py::sub(d, "end"), "piece end");
        }
        c.pieces.push_back(std::move(pc));
    }
    c.output = header_from_json(py::sub(v, "output"), c.profile, "output");
    for (const json::Value& x : list("nodes").arr) c.nodes.push_back(strict_hex(x));
    for (const json::Value& x : list("leaves").arr) c.leaves.push_back(strict_hex(x));
    for (const std::vector<Bytes>* objs : {&c.nodes, &c.leaves})
        for (const Bytes& x : *objs)
            if (x.empty()) throw CertError("objects are never empty");   // and the binary form could not carry one
    for (const Bytes& x : c.nodes)                       // as the binary decoder refuses them
        if (x.size() > MAX_NODE_BYTES) throw CertError("object larger than any valid object");
    for (const Bytes& x : c.leaves)
        if (x.size() > MAX_LEAF_BYTES) throw CertError("object larger than any valid object");
    return c;
}

// "gsq": 3 exactly, a JSON integer (gl1seq.certify._is_gsq3: 3.0 or true would pass a plain ==)
bool is_gsq3(const json::Value& doc) {
    const json::Value* g = py::lookup(doc, "gsq");
    return g && g->is_int() && g->text == "3";
}

}  // namespace

SpliceCertificate certificate_from_json(const json::Value& v) {
    if (!v.is_object() || !is_gsq3(v) || !py::eq(py::lookup(v, "kind"), json::Value::string("splice")))
        throw CertError("not a gl1-seq splice certificate");
    try {
        return certificate_fields(v);
    } catch (const py::Exc& e) {                         // KeyError, TypeError, AttributeError, ValueError
        throw CertError("malformed certificate: " + e.type + " " + e.what());
    }
}

json::Value to_json_value(const SpliceCertificate& c) {
    using json::Value;
    const Family fam = family_of(c.profile);
    Value v = Value::object();
    v.set("gsq", Value::integer(3));
    v.set("kind", Value::string("splice"));
    v.set("profile", Value::integer(c.profile));
    Value ins = Value::array();
    for (const SeqHeader& h : c.inputs) ins.push(header_json(h, c.profile));
    v.set("inputs", std::move(ins));
    Value ps = Value::array();
    for (const SplicePiece& pc : c.pieces) {
        Value o = Value::object();
        if (pc.literal) {
            for (uint8_t x : pc.codes)
                if (!code_ok(fam, x)) throw CertError("literal code outside the profile's alphabet");
            o.set("letters", Value::string(render(pc.codes, c.profile)));
        } else {
            o.set("input", Value::uinteger(pc.input));
            o.set("start", Value::uinteger(pc.start));
            o.set("end", Value::uinteger(pc.end));
        }
        ps.push(std::move(o));
    }
    v.set("pieces", std::move(ps));
    v.set("output", header_json(c.output, c.profile));
    Value nodes = Value::array(), leaves = Value::array();
    for (const Bytes& b : c.nodes) nodes.push(Value::string(hex(b)));
    for (const Bytes& b : c.leaves) leaves.push(Value::string(hex(b)));
    v.set("nodes", std::move(nodes));
    v.set("leaves", std::move(leaves));
    return v;
}

json::Value to_json_value(const CertSummary& s) {
    using json::Value;
    Value v = Value::object();
    v.set("output", Value::string(hex(s.output)));
    v.set("n", Value::uinteger(s.n));
    Value ins = Value::array();
    for (const Hash& h : s.inputs) ins.push(Value::string(hex(h)));
    v.set("inputs", std::move(ins));
    v.set("pieces", Value::uinteger(s.pieces));
    v.set("nodes", Value::uinteger(s.nodes));
    v.set("leaves", Value::uinteger(s.leaves));
    v.set("bytes", Value::uinteger(s.bytes));
    v.set("symbols_compared", Value::uinteger(s.symbols_compared));
    v.set("matched_subtrees", Value::uinteger(s.matched_subtrees));
    v.set("expanded_output", Value::uinteger(s.expanded_output));
    v.set("expanded_input", Value::uinteger(s.expanded_input));
    v.set("steps", Value::uinteger(s.steps));
    return v;
}

json::Value to_json_value(const ReceiptSummary& s) {
    using json::Value;
    Value v;
    if (s.recomputed) {
        v = Value::object();
        v.set("output", Value::string(hex(s.output)));
        v.set("n", Value::uinteger(s.n));
        v.set("recomputed_symbols", Value::uinteger(s.recomputed_symbols));
    } else {
        v = to_json_value(s.certificate);
    }
    // as given (the reference echoes them), or as computed when built without a bundle
    v.set("receipt", s.receipt_given.is_null() ? Value::string(hex(s.receipt)) : s.receipt_given);
    v.set("op", s.op_given.is_null() ? Value::string(op_name(s.op)) : s.op_given);
    Value assumed = Value::array(), certified = Value::array();
    for (const Hash& h : s.assumes_canonical) assumed.push(Value::string(hex(h)));
    for (const Hash& h : s.certified_inputs) certified.push(Value::string(hex(h)));
    v.set("assumes_canonical", std::move(assumed));
    v.set("certified_inputs", std::move(certified));
    return v;
}

// ============================================================================ JSON text (gl1seq.certify.loads)
// A gl1-seq document read from text as the reference reads it: UTF-8 without a byte-order mark,
// then Python's json scanner (its order of checks, messages and positions in code points) with a
// repeated key, NaN and infinities, and numbers with a fraction or an exponent refused (§10.1).
namespace {

void check_utf8_text(const std::string& s) {             // the first error, as UnicodeDecodeError words it
    const size_t n = s.size();
    auto byte = [&](size_t k) { return static_cast<unsigned char>(s[k]); };
    auto cont = [&](size_t k) { return k < n && (byte(k) & 0xC0) == 0x80; };
    auto fail = [&](size_t a, size_t b, const char* why) {
        char buf[200];
        if (b == a + 1)
            std::snprintf(buf, sizeof buf, "'utf-8' codec can't decode byte 0x%02x in position %zu: %s", byte(a), a, why);
        else
            std::snprintf(buf, sizeof buf, "'utf-8' codec can't decode bytes in position %zu-%zu: %s", a, b - 1, why);
        throw CertError(std::string("JSON text must be UTF-8: ") + buf);
    };
    for (size_t i = 0; i < n;) {
        const unsigned char c = byte(i);
        if (c < 0x80) {
            ++i;
        } else if (c < 0xC2) {
            fail(i, i + 1, "invalid start byte");
        } else if (c < 0xE0) {
            if (n - i < 2) fail(i, n, "unexpected end of data");
            if (!cont(i + 1)) fail(i, i + 1, "invalid continuation byte");
            i += 2;
        } else if (c < 0xF0) {
            auto bad2 = [&](unsigned char c2) { return (c2 & 0xC0) != 0x80 || (c == 0xE0 && c2 < 0xA0) || (c == 0xED && c2 >= 0xA0); };
            if (n - i < 2) fail(i, n, "unexpected end of data");
            if (bad2(byte(i + 1))) fail(i, i + 1, "invalid continuation byte");
            if (n - i < 3) fail(i, n, "unexpected end of data");
            if (!cont(i + 2)) fail(i, i + 2, "invalid continuation byte");
            i += 3;
        } else if (c < 0xF5) {
            auto bad2 = [&](unsigned char c2) { return (c2 & 0xC0) != 0x80 || (c == 0xF0 && c2 < 0x90) || (c == 0xF4 && c2 >= 0x90); };
            if (n - i < 2) fail(i, n, "unexpected end of data");
            if (bad2(byte(i + 1))) fail(i, i + 1, "invalid continuation byte");
            if (n - i < 3) fail(i, n, "unexpected end of data");
            if (!cont(i + 2)) fail(i, i + 2, "invalid continuation byte");
            if (n - i < 4) fail(i, n, "unexpected end of data");
            if (!cont(i + 3)) fail(i, i + 3, "invalid continuation byte");
            i += 4;
        } else {
            fail(i, i + 1, "invalid start byte");
        }
    }
}

// repr() of a str holding any code points (the reference quotes a repeated key so)
std::string py_repr_text(const std::string& s) {
    std::vector<uint32_t> cps;
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        const size_t k = c >= 0xF0 ? 4 : c >= 0xE0 ? 3 : c >= 0xC0 ? 2 : 1;
        uint32_t cp = k == 1 ? c : k == 2 ? (c & 0x1Fu) : k == 3 ? (c & 0x0Fu) : (c & 0x07u);
        for (size_t j = 1; j < k && i + j < s.size(); ++j) cp = (cp << 6) | (static_cast<unsigned char>(s[i + j]) & 0x3Fu);
        cps.push_back(cp);
        i += k;
    }
    bool sq = false, dq = false;
    for (uint32_t cp : cps) {
        sq = sq || cp == '\'';
        dq = dq || cp == '"';
    }
    const char q = sq && !dq ? '"' : '\'';
    std::string out(1, q);
    char buf[16];
    for (uint32_t cp : cps) {
        if (cp == '\\' || cp == static_cast<uint32_t>(q)) {
            out.push_back('\\');
            out.push_back(static_cast<char>(cp));
        } else if (cp == '\t') {
            out += "\\t";
        } else if (cp == '\n') {
            out += "\\n";
        } else if (cp == '\r') {
            out += "\\r";
        } else if (cp < 0x20 || (cp >= 0x7F && cp <= 0xA0) || cp == 0xAD) {
            std::snprintf(buf, sizeof buf, "\\x%02x", static_cast<unsigned>(cp));
            out += buf;
        } else if ((cp >= 0xD800 && cp <= 0xDFFF) || (cp >= 0x2028 && cp <= 0x202F && cp != 0x202F) || (cp >= 0x200B && cp <= 0x200F) ||
                   cp == 0xFEFF || cp == 0x2060 || cp == 0xFFFE || cp == 0xFFFF) {
            std::snprintf(buf, sizeof buf, "\\u%04x", static_cast<unsigned>(cp));
            out += buf;
        } else if (cp < 0x80) {
            out.push_back(static_cast<char>(cp));
        } else {                                         // printable: as UTF-8
            if (cp < 0x800) {
                out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
            } else if (cp < 0x10000) {
                out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
                out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            } else {
                out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
                out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
                out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
            }
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        }
    }
    out.push_back(q);
    return out;
}

void put_utf8(std::string& out, uint32_t cp) {           // surrogates kept as their 3-byte forms
    if (cp < 0x80) {
        out.push_back(static_cast<char>(cp));
    } else if (cp < 0x800) {
        out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
        out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
    } else if (cp < 0x10000) {
        out.push_back(static_cast<char>(0xE0 | (cp >> 12)));
        out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
        out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
    } else {
        out.push_back(static_cast<char>(0xF0 | (cp >> 18)));
        out.push_back(static_cast<char>(0x80 | ((cp >> 12) & 0x3F)));
        out.push_back(static_cast<char>(0x80 | ((cp >> 6) & 0x3F)));
        out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
    }
}

class PyJsonScanner {                                    // CPython's Modules/_json.c scanner
public:
    explicit PyJsonScanner(const std::string& s) : s_(s), n_(s.size()) {}

    json::Value document() {
        try {
            size_t i = ws(0);
            json::Value v = value(i, i, 0);
            i = ws(i);
            if (i != n_) fail("Extra data", i);
            return v;
        } catch (const Stop& st) {                       // StopIteration: no value where one must be
            fail("Expecting value", st.pos);
        }
    }

private:
    struct Stop {
        size_t pos;
    };
    // Nesting deeper than this is refused cleanly (in the reference's words); the depth at which
    // CPython's scanner gives up (about 10,000) is an artifact, not part of the format, and gl1-seq
    // documents nest a few levels deep (commit metadata at most 32, §10.1)
    static constexpr int MAX_DEPTH = 1000;
    const std::string& s_;
    size_t n_;

    size_t ws(size_t i) const {
        while (i < n_ && (s_[i] == ' ' || s_[i] == '\t' || s_[i] == '\n' || s_[i] == '\r')) ++i;
        return i;
    }
    bool at(size_t i, char c) const { return i < n_ && s_[i] == c; }
    bool digit(size_t i) const { return i < n_ && s_[i] >= '0' && s_[i] <= '9'; }

    [[noreturn]] void fail(const char* msg, size_t bpos) const {
        size_t pos = 0, line = 1, last_nl = 0;
        bool nl = false;
        for (size_t k = 0; k < bpos && k < n_; ++k) {
            const unsigned char c = static_cast<unsigned char>(s_[k]);
            if ((c & 0xC0) == 0x80) continue;           // code points, not bytes
            if (c == '\n') {
                ++line;
                last_nl = pos;
                nl = true;
            }
            ++pos;
        }
        const size_t col = nl ? pos - last_nl : pos + 1;
        throw CertError("not JSON: " + std::string(msg) + ": line " + std::to_string(line) + " column " + std::to_string(col) +
                        " (char " + std::to_string(pos) + ")");
    }

    json::Value value(size_t idx, size_t& next, int depth) {
        if (idx >= n_) throw Stop{idx};
        auto word = [&](const char* w) {
            const size_t k = std::strlen(w);
            return idx + k < n_ && s_.compare(idx + 1, k, w) == 0;
        };
        switch (s_[idx]) {
            case '"': return json::Value::string(str(idx + 1, next));
            case '{':
                if (depth + 1 > MAX_DEPTH) throw CertError("not JSON: maximum recursion depth exceeded while decoding a JSON object from a unicode string");
                return object(idx + 1, next, depth + 1);
            case '[':
                if (depth + 1 > MAX_DEPTH) throw CertError("not JSON: maximum recursion depth exceeded while decoding a JSON array from a unicode string");
                return array(idx + 1, next, depth + 1);
            case 'n':
                if (word("ull")) {
                    next = idx + 4;
                    return json::Value::null();
                }
                break;
            case 't':
                if (word("rue")) {
                    next = idx + 4;
                    return json::Value::boolean(true);
                }
                break;
            case 'f':
                if (word("alse")) {
                    next = idx + 5;
                    return json::Value::boolean(false);
                }
                break;
            case 'N':
                if (word("aN")) throw CertError("NaN is not JSON");
                break;
            case 'I':
                if (word("nfinity")) throw CertError("Infinity is not JSON");
                break;
            case '-':
                if (word("Infinity")) throw CertError("-Infinity is not JSON");
                break;
            default: break;
        }
        return number(idx, next);
    }

    json::Value number(size_t start, size_t& next) {
        size_t idx = start;
        if (s_[idx] == '-') {
            ++idx;
            if (idx >= n_) throw Stop{start};
        }
        if (s_[idx] >= '1' && s_[idx] <= '9') {
            ++idx;
            while (digit(idx)) ++idx;
        } else if (s_[idx] == '0') {
            ++idx;
        } else {
            throw Stop{start};
        }
        bool is_float = false;
        if (idx + 1 < n_ && s_[idx] == '.' && digit(idx + 1)) {
            is_float = true;
            idx += 2;
            while (digit(idx)) ++idx;
        }
        if (idx + 1 < n_ && (s_[idx] == 'e' || s_[idx] == 'E')) {
            const size_t e_start = idx++;
            if (idx + 1 < n_ && (s_[idx] == '-' || s_[idx] == '+')) ++idx;
            while (digit(idx)) ++idx;
            if (s_[idx - 1] >= '0' && s_[idx - 1] <= '9') is_float = true;
            else idx = e_start;
        }
        const std::string text = s_.substr(start, idx - start);
        next = idx;
        if (is_float) throw CertError("numbers are integers, not " + text);
        const size_t digits = text.size() - (text[0] == '-' ? 1 : 0);
        if (digits > 4300)
            throw CertError("not JSON: Exceeds the limit (4300 digits) for integer string conversion: value has " + std::to_string(digits) +
                            " digits; use sys.set_int_max_str_digits() to increase the limit");
        json::Value v;
        v.type = json::Value::Type::Int;
        v.text = text == "-0" ? "0" : text;
        return v;
    }

    std::string str(size_t end, size_t& next_end) {
        const size_t begin = end - 1;
        std::string out;
        auto hex4 = [&](size_t from, size_t err_at) {
            uint32_t c = 0;
            for (size_t k = from; k < from + 4; ++k) {
                const char d = s_[k];
                c <<= 4;
                if (d >= '0' && d <= '9') c |= static_cast<uint32_t>(d - '0');
                else if (d >= 'a' && d <= 'f') c |= static_cast<uint32_t>(d - 'a' + 10);
                else if (d >= 'A' && d <= 'F') c |= static_cast<uint32_t>(d - 'A' + 10);
                else fail("Invalid \\uXXXX escape", err_at);
            }
            return c;
        };
        for (;;) {
            size_t next = end;
            char c = 0;
            for (; next < n_; ++next) {
                c = s_[next];
                if (c == '"' || c == '\\') break;
                if (static_cast<unsigned char>(c) <= 0x1F) fail("Invalid control character at", next);
            }
            if (next >= n_ || (c != '"' && c != '\\')) fail("Unterminated string starting at", begin);
            out.append(s_, end, next - end);
            ++next;
            if (c == '"') {
                next_end = next;
                return out;
            }
            if (next == n_) fail("Unterminated string starting at", begin);
            c = s_[next];
            if (c != 'u') {
                end = next + 1;
                switch (c) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    default: fail("Invalid \\escape", end - 2);
                }
                continue;
            }
            ++next;
            end = next + 4;
            if (end >= n_) fail("Invalid \\uXXXX escape", next - 1);
            uint32_t cp = hex4(next, end - 5);
            if (cp >= 0xD800 && cp <= 0xDBFF && end + 6 < n_ && s_[end] == '\\' && s_[end + 1] == 'u') {
                const uint32_t c2 = hex4(end + 2, end + 1);
                if (c2 >= 0xDC00 && c2 <= 0xDFFF) {
                    cp = 0x10000 + ((cp - 0xD800) << 10) + (c2 - 0xDC00);
                    end += 6;
                }
            }
            put_utf8(out, cp);
        }
    }

    json::Value object(size_t idx, size_t& next, int depth) {
        std::vector<std::pair<std::string, json::Value>> pairs;
        idx = ws(idx);
        if (!at(idx, '}')) {
            for (;;) {
                if (!at(idx, '"')) fail("Expecting property name enclosed in double quotes", idx);
                std::string key = str(idx + 1, idx);
                idx = ws(idx);
                if (!at(idx, ':')) fail("Expecting ':' delimiter", idx);
                idx = ws(idx + 1);
                json::Value v = value(idx, idx, depth);
                pairs.emplace_back(std::move(key), std::move(v));
                idx = ws(idx);
                if (at(idx, '}')) break;
                if (!at(idx, ',')) fail("Expecting ',' delimiter", idx);
                const size_t comma = idx;
                idx = ws(idx + 1);
                if (at(idx, '}')) fail("Illegal trailing comma before end of object", comma);
            }
        }
        next = idx + 1;
        json::Value o = json::Value::object();          // the reference's object_pairs_hook

        std::unordered_set<std::string> seen;
        for (auto& kv : pairs) {
            if (!seen.insert(kv.first).second) throw CertError("repeated key " + py_repr_text(kv.first));
            o.obj.emplace_back(std::move(kv.first), std::move(kv.second));
        }
        return o;
    }

    json::Value array(size_t idx, size_t& next, int depth) {
        json::Value a = json::Value::array();
        idx = ws(idx);
        if (!at(idx, ']')) {
            for (;;) {
                a.arr.push_back(value(idx, idx, depth));
                idx = ws(idx);
                if (at(idx, ']')) break;
                if (!at(idx, ',')) fail("Expecting ',' delimiter", idx);
                const size_t comma = idx;
                idx = ws(idx + 1);
                if (at(idx, ']')) fail("Illegal trailing comma before end of array", comma);
            }
        }
        next = idx + 1;
        return a;
    }
};

}  // namespace

json::Value loads(const std::string& text) {
    if (text.compare(0, 3, "\xEF\xBB\xBF") == 0) throw CertError("JSON text must not start with a byte-order mark");
    check_utf8_text(text);
    return PyJsonScanner(text).document();
}

// ============================================================================ range proofs in JSON (§6)
namespace {

uint64_t proof_u64(const json::Value& v, const char* what) {   // gl1seq.proof._u64
    try {
        if (!v.is_bool()) return cert_uint(v, what);
    } catch (const CertError&) {
    }
    throw ProofError(std::string(what) + " must be an integer below 2^64");
}

Bytes proof_hex(const json::Value& v) {                  // gl1seq.proof._hx
    try {
        return strict_hex(v);
    } catch (const CertError& e) {
        throw ProofError(e.what());
    }
}

}  // namespace

namespace {

// gl1seq.proof.verify; `below_zero`: a max_range below zero (every claim is refused)
Bytes verify_range_impl(const json::Value& p, uint64_t max_range, bool below_zero, int* profile_out) {
    uint64_t profile = 0, n = 0, start = 0, end = 0;
    Bytes top;
    try {
        profile = proof_u64(py::sub(p, "profile"), "profile");
        n = proof_u64(py::sub(p, "n"), "n");
        top = proof_hex(py::sub(p, "top"));
        start = proof_u64(py::sub(p, "start"), "start");
        end = proof_u64(py::sub(p, "end"), "end");
        if (profile < DNA || profile > TEXT) throw ProofError("unknown profile " + std::to_string(profile));
        if (top.size() != 32) throw ProofError("a top hash has 32 bytes");
        const json::Value* nl = py::get(p, "nodes");
        const json::Value* ll = py::get(p, "leaves");
        if ((nl && !nl->is_array()) || (ll && !ll->is_array())) throw ProofError("nodes and leaves are lists");
    } catch (const py::Exc& e) {
        if (e.type == "KeyError") throw ProofError(std::string("missing field ") + e.what());
        if (e.type == "TypeError" || e.type == "AttributeError") throw ProofError(std::string("malformed proof: ") + e.what());
        throw ProofError(e.what());
    }
    const Hash th = hash_at(top.data());
    if (!same_bytes(proof_hex(py::sub(p, "id")), seq_id(static_cast<int>(profile), n, th))) throw ProofError("header does not hash to id");
    if (!(start <= end && end <= n)) throw ProofError("range out of bounds");
    const Family fam = family_of(static_cast<int>(profile));
    if (n == 0 && th != leaf_hash(encode_leaf(fam, nullptr, 0))) throw ProofError("an empty sequence's top must be the empty leaf");
    if (below_zero || end - start > max_range)
        throw ProofError("the proof claims " + grouped(end - start) + " symbols, more than the " +
                         grouped(below_zero ? 0 : max_range) + " allowed");
    std::unordered_map<Hash, Bytes, HashHasher> node_map, leaf_map;
    if (const json::Value* ns = py::lookup(p, "nodes"))
        for (const json::Value& x : ns->arr) {
            Bytes b = proof_hex(x);
            if (b.empty()) throw ProofError("objects are never empty");
            if (b.size() > MAX_NODE_BYTES) throw ProofError("object larger than any valid object");
            if (b[0] == D_NODE) node_map[keccak256(b)] = std::move(b);
        }
    std::vector<Bytes> leaf_list;                        // all read, then checked
    if (const json::Value* ls = py::lookup(p, "leaves"))
        for (const json::Value& x : ls->arr) leaf_list.push_back(proof_hex(x));
    for (const Bytes& b : leaf_list)
        if (b.empty()) throw ProofError("objects are never empty");
    for (const Bytes& b : leaf_list)
        if (b.size() > MAX_LEAF_BYTES) throw ProofError("object larger than any valid object");
    for (Bytes& b : leaf_list) {
        const Hash lh = leaf_hash(b);
        leaf_map[lh] = std::move(b);
    }
    Bytes out;
    std::function<void(const Hash&, uint64_t, uint64_t, int)> walk = [&](const Hash& h, uint64_t span, uint64_t off, int want) {
        const auto nit = want != 0 ? node_map.find(h) : node_map.end();
        if (nit != node_map.end()) {
            std::vector<Item> kids;
            unsigned lvl;
            try {
                lvl = decode_node(nit->second, kids);
            } catch (const Error& e) {
                throw py::Exc("ValueError", e.what());
            }
            if (want > 0 && static_cast<int>(lvl) != want) throw ProofError("level mismatch");
            if (span_of(kids) != span) throw ProofError("length mismatch");
            uint64_t o = off;
            for (const Item& kd : kids) {
                if (o < end && o + kd.len > start) walk(kd.hash, kd.len, o, static_cast<int>(lvl) - 1);
                o += kd.len;
            }
            return;
        }
        const auto lit = leaf_map.find(h);
        if (want > 0 || lit == leaf_map.end()) throw ProofError("missing object for hash " + hex(h));
        Bytes codes;
        Family lf;
        try {
            lf = decode_leaf(lit->second, codes);
        } catch (const Error& e) {
            throw py::Exc("LeafError", e.what());
        }
        if (lf != fam || codes.size() != span) throw ProofError("leaf family/length mismatch");
        const uint64_t a = std::max(start, off) - off, b = std::min(end, off + span) - off;
        out.insert(out.end(), codes.begin() + static_cast<std::ptrdiff_t>(a), codes.begin() + static_cast<std::ptrdiff_t>(b));
    };
    if (start < end) walk(th, n, 0, -1);
    if (out.size() != end - start) throw ProofError("incomplete proof");
    if (profile_out) *profile_out = static_cast<int>(profile);
    return out;
}

}  // namespace

Bytes verify_range_json(const json::Value& p, uint64_t max_range, int* profile_out) {
    return verify_range_impl(p, max_range, false, profile_out);
}

// ============================================================================ encoding JSON documents (§6.1)
namespace {

// gl1seq.binary._hx: an optional 0x, an even number of hex digits; anything else "malformed"
Bytes binary_hex(const json::Value& v) {
    if (!v.is_string()) throw BinaryError("malformed hex string");
    try {
        return strict_hex(v);
    } catch (const CertError&) {
        throw BinaryError("malformed hex string");
    }
}

uint64_t binary_u64(const json::Value& v, const char* what) {   // the verifier's integer rule
    try {
        return cert_uint(v, what);
    } catch (const CertError& e) {
        throw BinaryError(e.what());
    }
}

const json::Value& binary_field(const json::Value& p, const char* key) {   // p[key]: "missing field 'key'"
    const json::Value* x = py::lookup(p, key);
    if (!x) throw BinaryError(std::string("missing field '") + key + "'");
    return *x;
}

}  // namespace

Bytes encode_proof_json(const json::Value& p) {
    if (!p.is_object() || !is_gsq3(p) || !py::eq(py::lookup(p, "kind"), json::Value::string("range")))
        throw BinaryError("not a gl1-seq range proof");
    RangeProof r;
    const uint64_t profile = binary_u64(binary_field(p, "profile"), "profile");
    if (profile < DNA || profile > TEXT) throw BinaryError("unknown profile " + std::to_string(profile));
    r.profile = static_cast<int>(profile);
    r.n = binary_u64(binary_field(p, "n"), "n");
    const Bytes top = binary_hex(binary_field(p, "top"));
    if (top.size() != 32) throw BinaryError("a top hash has 32 bytes");
    r.top = hash_at(top.data());
    r.start = binary_u64(binary_field(p, "start"), "start");
    r.end = binary_u64(binary_field(p, "end"), "end");
    r.id = seq_id(r.profile, r.n, r.top);
    if (const json::Value* id = py::lookup(p, "id"))
        if (!same_bytes(binary_hex(*id), r.id)) throw BinaryError("the header does not hash to the id");
    const json::Value* nodes = py::lookup(p, "nodes");
    const json::Value* leaves = py::lookup(p, "leaves");
    if ((nodes && !nodes->is_array()) || (leaves && !leaves->is_array())) throw BinaryError("nodes and leaves are lists");
    for (int list = 0; list < 2; ++list) {               // binary._objects: nodes, then leaves, one by one
        const json::Value* objs = list ? leaves : nodes;
        if (objs)
            for (const json::Value& x : objs->arr) {
                Bytes b = binary_hex(x);
                if (b.empty()) throw BinaryError("objects are never empty");
                if (b.size() > (list ? MAX_LEAF_BYTES : MAX_NODE_BYTES)) throw BinaryError("object larger than any valid object");
                (list ? r.leaves : r.nodes).push_back(std::move(b));
            }
    }
    return encode_proof(r);
}

Bytes encode_certificate_json(const json::Value& c) {
    SpliceCertificate sc;
    try {
        sc = certificate_from_json(c);
    } catch (const CertError& e) {
        throw BinaryError(e.what());
    }
    return encode_certificate(sc);
}

// ============================================================================ the verification walk (§9.1)
namespace {

using CodesPtr = std::shared_ptr<const Bytes>;

// A head of one of the two lists: an item (hash, length, level, and for an input item whether it
// ends at its input's length, for an output item where it ends in the output) or decoded codes.
struct Tok {
    bool codes = false;
    Hash h{};
    uint64_t span = 0;
    int level = 0;
    bool rightmost = false;
    uint64_t end = 0;
    CodesPtr data;
    size_t off = 0, len = 0;

    static Tok item_in(const Hash& h, uint64_t span, int level, bool rightmost) {
        Tok t;
        t.h = h;
        t.span = span;
        t.level = level;
        t.rightmost = rightmost;
        return t;
    }
    static Tok item_out(const Hash& h, uint64_t span, int level, uint64_t end) {
        Tok t;
        t.h = h;
        t.span = span;
        t.level = level;
        t.end = end;
        return t;
    }
    static Tok text(CodesPtr d, size_t off, size_t len) {
        Tok t;
        t.codes = true;
        t.data = std::move(d);
        t.off = off;
        t.len = len;
        return t;
    }
};

// gl1seq.certify._Walk over the objects of one certificate. The checks, their order and the symbol
// count follow the reference, so that verdicts, messages and counters agree.
class Walk {
public:
    Walk(const std::vector<Bytes>& nodes, const std::vector<Bytes>& leaves, Family fam, uint64_t max_symbols, uint64_t max_steps)
        : fam_(fam), max_(max_symbols), max_steps_(max_steps) {
        for (const Bytes& x : nodes)
            if (!x.empty() && x[0] == D_NODE) nodes_.emplace(keccak256(x), &x);
        for (const Bytes& x : leaves) leaves_.emplace(leaf_hash(x), &x);
    }

    uint64_t compared = 0, expanded_out = 0, expanded_in = 0, matched = 0;
    uint64_t steps = 0;                                  // iterations, plus input nodes opened for the input list

    // The input list: literal codes, and for each range of an input the maximal subtrees inside it
    // and the parts of the leaves it cuts (gl1seq.certify._input_deque).
    void input_list(const SpliceCertificate& c, std::deque<Tok>& inp) {
        for (const SplicePiece& pc : c.pieces) {
            if (pc.literal) {
                if (!pc.codes.empty()) inp.push_back(Tok::text(std::make_shared<const Bytes>(pc.codes), 0, pc.codes.size()));
                continue;
            }
            const SeqHeader& t = c.inputs.at(static_cast<size_t>(pc.input));
            if (!(pc.start <= pc.end && pc.end <= t.n)) throw CertError("piece outside its input");
            if (pc.end > pc.start) frontier(t, pc.start, pc.end, inp);
        }
    }

    void run(const SeqHeader& ot, std::deque<Tok>& inp) {
        const uint64_t n = ot.n;
        auto leftover = [&] {
            for (const Tok& t : inp)
                if (t.codes ? t.len > 0 : t.span > 0) return true;
            return false;
        };
        if (n == 0) {
            if (ot.top != leaf_hash(encode_leaf(fam_, nullptr, 0))) throw CertError("an empty output must be the empty leaf");
            if (leftover()) throw CertError("output is shorter than the pieces");
            return;
        }
        const int tl = top_level(ot.top, n, "output");
        std::deque<Tok> out;
        if (tl == 0) {
            out.push_back(Tok::item_out(ot.top, n, 0, n));
        } else {
            std::vector<Item> kids;
            const unsigned lv = node(ot.top, "output", kids);
            if (kids.size() < 2) throw CertError("output top has fewer than two children");
            out.push_back(Tok::item_out(ot.top, n, static_cast<int>(lv), n));
            expand_out(out, n);
        }
        while (!out.empty()) {
            if (inp.empty()) throw CertError("output is longer than the pieces");
            step();
            Tok& o = out.front();
            Tok& i = inp.front();
            if (!o.codes) {
                if (!i.codes && i.h == o.h && i.span == o.span && i.level == o.level && (!i.rightmost || o.end == n)) {
                    out.pop_front();                       // step 1: equal items, rightmost rule
                    inp.pop_front();
                    ++matched;
                } else if (!i.codes && i.level > o.level) {
                    expand_in(inp);                        // step 2
                } else if (o.level > 0) {
                    expand_out(out, n);                    // step 3
                } else {
                    open_out_leaf(out, n);                 // step 4
                }
                continue;
            }
            if (!i.codes) {                                // step 2 against codes (level -1)
                if (i.level > 0) {
                    expand_in(inp);
                } else {
                    const Tok it = i;
                    inp.pop_front();
                    CodesPtr codes = leaf(it.h, "input");
                    if (codes->size() != it.span) throw CertError("input leaf length");
                    count(it.span);
                    inp.push_front(Tok::text(codes, 0, codes->size()));
                }
                continue;
            }
            const size_t k = std::min(o.len, i.len);       // step 5: the common prefix must agree
            if (std::memcmp(o.data->data() + o.off, i.data->data() + i.off, k) != 0)
                throw CertError("output content differs from the pieces");
            o.off += k;
            o.len -= k;
            i.off += k;
            i.len -= k;
            if (o.len == 0) out.pop_front();
            if (i.len == 0) inp.pop_front();
        }
        if (leftover()) throw CertError("output is shorter than the pieces");
    }

private:
    std::unordered_map<Hash, const Bytes*, HashHasher> nodes_, leaves_;
    Family fam_;
    uint64_t max_, max_steps_;
    std::unordered_map<Hash, CodesPtr, HashHasher> codes_;               // decoded leaves (runs repeat leaves)
    std::unordered_set<Hash, HashHasher> valid_last_, valid_inner_;      // output leaves checked, by role

    unsigned node(const Hash& h, const char* what, std::vector<Item>& kids) {
        const auto it = nodes_.find(h);
        if (it == nodes_.end()) throw CertError(std::string("missing ") + what + " node " + hex(h));
        try {
            return decode_node(*it->second, kids);
        } catch (const TreeError& e) {
            throw CertError(std::string(what) + " node: " + e.what());
        }
    }

    CodesPtr leaf(const Hash& h, const char* what) {
        const auto c = codes_.find(h);
        if (c != codes_.end()) return c->second;
        const auto it = leaves_.find(h);
        if (it == leaves_.end()) throw CertError(std::string("missing ") + what + " leaf " + hex(h));
        auto codes = std::make_shared<Bytes>();
        Family f;
        try {
            f = decode_leaf(*it->second, *codes);
        } catch (const LeafError& e) {
            throw CertError(std::string(what) + " leaf: " + e.what());
        }
        if (f != fam_) throw CertError(std::string(what) + " leaf of another family");
        if (codes_.size() > 256) codes_.clear();
        codes_.emplace(h, codes);
        return codes;
    }

    // the level of a top: a node's own level byte, 0 for a leaf; the object must be supplied
    int top_level(const Hash& top, uint64_t n, const char* what) {
        if (n == 0) return 0;
        if (nodes_.count(top)) {
            std::vector<Item> kids;
            return static_cast<int>(node(top, what, kids));
        }
        if (leaves_.count(top)) return 0;
        throw CertError(std::string("missing ") + what + " top " + hex(top));
    }

    void count(uint64_t k) {                               // the bound on decoded symbols
        if (k > max_ - compared)
            throw CertError("certificate needs more than " + std::to_string(max_) + " symbols compared");
        compared += k;
    }

    // The work bound of §9.1: in a run of identical items two segmentations out of step never meet
    // again, so a small certificate can stand for an astronomical number of steps
    void step() {
        if (steps >= max_steps_) throw CertError("certificate needs more than " + std::to_string(max_steps_) + " walk steps");
        ++steps;
    }

    void frontier(const SeqHeader& t, uint64_t a, uint64_t b, std::deque<Tok>& out) {
        const int tl = top_level(t.top, t.n, "input");
        if (tl == 0) {
            if (a == 0 && b == t.n) {
                out.push_back(Tok::item_in(t.top, t.n, 0, true));
                return;
            }
            CodesPtr codes = leaf(t.top, "input");
            if (codes->size() != t.n) throw CertError("input leaf length");
            count(b - a);
            out.push_back(Tok::text(codes, static_cast<size_t>(a), static_cast<size_t>(b - a)));
            return;
        }
        range(t, t.top, tl, 0, t.n, a, b, out);
    }

    void range(const SeqHeader& t, const Hash& h, int level, uint64_t start, uint64_t span, uint64_t a, uint64_t b,
               std::deque<Tok>& out) {
        const uint64_t end = start + span;                 // <= t.n: children add up to their parent's span
        if (end <= a || start >= b) return;
        if (a <= start && end <= b) {
            out.push_back(Tok::item_in(h, span, level, end == t.n));
            return;
        }
        if (level == 0) {
            CodesPtr codes = leaf(h, "input");
            if (codes->size() != span) throw CertError("input leaf length");
            const uint64_t lo = std::max(a, start) - start, hi = std::min(b, end) - start;
            count(hi - lo);
            out.push_back(Tok::text(codes, static_cast<size_t>(lo), static_cast<size_t>(hi - lo)));
            return;
        }
        step();
        std::vector<Item> kids;
        const unsigned lv = node(h, "input", kids);
        if (static_cast<int>(lv) != level || span_of(kids) != span) throw CertError("input node does not fit its parent");
        ++expanded_in;
        uint64_t s = start;
        for (const Item& k : kids) {
            range(t, k.hash, level - 1, s, k.len, a, b, out);
            s += k.len;
        }
    }

    void expand_in(std::deque<Tok>& inp) {
        const Tok i = inp.front();
        inp.pop_front();
        std::vector<Item> kids;
        const unsigned lv = node(i.h, "input", kids);
        if (static_cast<int>(lv) != i.level || span_of(kids) != i.span) throw CertError("input node does not fit its parent");
        ++expanded_in;
        for (size_t j = kids.size(); j-- > 0;)             // the last child inherits rightmost
            inp.push_front(Tok::item_in(kids[j].hash, kids[j].len, i.level - 1, i.rightmost && j + 1 == kids.size()));
    }

    void expand_out(std::deque<Tok>& out, uint64_t n) {
        const Tok o = out.front();
        out.pop_front();
        std::vector<Item> kids;
        const unsigned lv = node(o.h, "output", kids);
        if (static_cast<int>(lv) != o.level) throw CertError("output node at the wrong level");
        if (span_of(kids) != o.span) throw CertError("output node lengths do not add up");
        std::vector<Hash> hs;
        hs.reserve(kids.size());
        for (const Item& k : kids) hs.push_back(k.hash);
        if (!node_is_valid(hs, o.end == n)) throw CertError("output node breaks the grouping rule");
        ++expanded_out;
        uint64_t e = o.end;
        for (size_t j = kids.size(); j-- > 0;) {
            out.push_front(Tok::item_out(kids[j].hash, kids[j].len, o.level - 1, e));
            e -= kids[j].len;
        }
    }

    void open_out_leaf(std::deque<Tok>& out, uint64_t n) {
        const Tok o = out.front();
        out.pop_front();
        const bool last = o.end == n;
        std::unordered_set<Hash, HashHasher>& checked = last ? valid_last_ : valid_inner_;
        CodesPtr codes = leaf(o.h, "output");
        if (!checked.count(o.h)) {
            if (!leaf_is_valid(codes->data(), codes->size(), fam_, last)) throw CertError("output leaf breaks the cut rule");
            checked.insert(o.h);
        }
        if (codes->size() != o.span) throw CertError("output leaf length");
        ++expanded_out;
        count(o.span);
        out.push_front(Tok::text(codes, 0, codes->size()));
    }
};

}  // namespace

CertSummary verify_certificate(const SpliceCertificate& c, uint64_t max_symbols, uint64_t max_steps) {
    Family fam;
    try {
        fam = family_of(c.profile);
    } catch (const Error& e) {
        throw CertError(std::string("bad profile: ") + e.what());
    }
    // What certificate_from_json refuses and a structure from a binary form can still hold, in the
    // reader's order (the reference parses every decoded binary form with gl1seq.certify._parse):
    // inputs, pieces, then objects.
    const Hash empty_top = leaf_hash(encode_leaf(fam, nullptr, 0));
    for (const SeqHeader& h : c.inputs)
        if (h.n == 0 && h.top != empty_top) throw CertError("an empty input's top must be the empty leaf");
    for (const SplicePiece& pc : c.pieces) {
        if (pc.literal) {
            for (uint8_t x : pc.codes)
                if (!code_ok(fam, x)) throw CertError("letters: a code outside the profile's alphabet");
        } else if (pc.input >= c.inputs.size()) {
            throw CertError("piece names a missing input");
        }
    }
    for (const std::vector<Bytes>* objs : {&c.nodes, &c.leaves})
        for (const Bytes& x : *objs)
            if (x.empty()) throw CertError("objects are never empty");
    for (const Bytes& x : c.nodes)
        if (x.size() > MAX_NODE_BYTES) throw CertError("object larger than any valid object");
    for (const Bytes& x : c.leaves)
        if (x.size() > MAX_LEAF_BYTES) throw CertError("object larger than any valid object");
    Walk w(c.nodes, c.leaves, fam, max_symbols, max_steps);
    std::deque<Tok> inp;
    w.input_list(c, inp);
    w.run(c.output, inp);
    CertSummary s;
    s.output = c.output.id(c.profile);
    s.n = c.output.n;
    for (const SeqHeader& h : c.inputs) s.inputs.push_back(h.id(c.profile));
    s.pieces = c.pieces.size();
    s.nodes = c.nodes.size();
    s.leaves = c.leaves.size();
    for (const Bytes& b : c.nodes) s.bytes += b.size();
    for (const Bytes& b : c.leaves) s.bytes += b.size();
    s.symbols_compared = w.compared;
    s.matched_subtrees = w.matched;
    s.expanded_output = w.expanded_out;
    s.expanded_input = w.expanded_in;
    s.steps = w.steps;
    return s;
}

// ============================================================================ certified receipts (§9.1)
namespace {

struct TPiece {                                            // gl1seq.splice.Ref (a tree's range) or Lit
    bool literal = false;
    SeqHeader tree;
    uint64_t start = 0, end = 0;
    Bytes codes;
};

TPiece ref_piece(const SeqHeader& t, uint64_t s, uint64_t e) {
    TPiece p;
    p.tree = t;
    p.start = s;
    p.end = e;
    return p;
}

TPiece lit_piece(Bytes codes) {
    TPiece p;
    p.literal = true;
    p.codes = std::move(codes);
    return p;
}

bool same_piece(const TPiece& a, const TPiece& b) {
    if (a.literal != b.literal) return false;
    return a.literal ? a.codes == b.codes : (a.tree == b.tree && a.start == b.start && a.end == b.end);
}

// s + plus - minus; false when the result leaves int64 (the reference's integers are unbounded, so a
// running shift out of that range can never equal a record's shift_before)
bool shift_add(int64_t& s, uint64_t plus, uint64_t minus) {
    const uint64_t u = static_cast<uint64_t>(s);
    if (plus >= minus) {
        const uint64_t d = plus - minus;
        const uint64_t room = s >= 0 ? static_cast<uint64_t>(INT64_MAX - s) : static_cast<uint64_t>(INT64_MAX) + (0 - u);
        if (d > room) return false;
        s = static_cast<int64_t>(u + d);
    } else {
        const uint64_t d = minus - plus;
        const uint64_t room = s >= 0 ? u + (static_cast<uint64_t>(INT64_MAX) + 1) : static_cast<uint64_t>(s - INT64_MIN);
        if (d > room) return false;
        s = static_cast<int64_t>(u - d);
    }
    return true;
}

using RefMap = std::unordered_map<Hash, SeqHeader, HashHasher>;

// gl1seq.certify._delta_pieces: the base ranges between the edits of the delta's records, each
// insertion a literal (raw codes or an inline leaf) or a whole input named by id; the records must
// form a canonical script of the base (§8.1).
std::vector<TPiece> delta_pieces(const SeqHeader& base, int profile, const std::vector<Bytes>& records, const RefMap& refs) {
    const Family fam = family_of(profile);
    std::vector<TPiece> out;
    uint64_t last = 0, prev_end = 0;
    int64_t shift = 0;
    bool first = true, shift_ok = true;
    for (const Bytes& r : records) {
        if (r.size() < 8) throw CertError("short delta record");
        size_t i = 5;
        uint64_t dl, z;
        try {
            dl = read_uvarint(r.data(), r.size(), i);
            z = read_uvarint(r.data(), r.size(), i);
        } catch (const DeltaError& e) {
            throw CertError(std::string("delta record: ") + e.what());
        }
        uint64_t pos = rd_be(r.data(), 5);
        int64_t sb = unzigzag(z);
        TPiece ins;
        uint64_t n_ins;
        if (i < r.size() && r[i] == TAG_INS_REF) {
            const auto it = r.size() - i - 1 == 32 ? refs.find(hash_at(r.data() + i + 1)) : refs.end();
            if (it == refs.end()) throw CertError("by-reference insertion of a sequence the bundle does not carry");
            if (it->second.n <= LEAF_MAX) throw CertError("by-reference insertion of another profile or too short");
            ins = ref_piece(it->second, 0, it->second.n);
            n_ins = it->second.n;
        } else {
            DeltaRecord d;
            try {
                d = decode_delta_record(r, fam);
            } catch (const DeltaError& e) {
                throw CertError(std::string("delta record: ") + e.what());
            }
            pos = d.pos;
            dl = d.del;
            sb = d.shift;
            n_ins = d.ins.size();
            ins = lit_piece(std::move(d.ins));
        }
        if (!shift_ok || sb != shift) throw CertError("delta records: inconsistent shift_before");
        if ((!first && pos <= prev_end) || (dl == 0 && n_ins == 0) || dl > base.n || pos > base.n - dl)
            throw CertError("delta records are not a canonical script of the base");
        if (pos > last) out.push_back(ref_piece(base, last, pos));
        if (n_ins) out.push_back(std::move(ins));
        last = prev_end = pos + dl;
        first = false;
        shift_ok = shift_add(shift, n_ins, dl);
    }
    if (last < base.n) out.push_back(ref_piece(base, last, base.n));
    return out;
}

// gl1seq.certify.receipt_pieces: the piece table of a SLICE, CONCAT or APPLY derivation (§9)
std::vector<TPiece> receipt_pieces(int op, int profile, const std::vector<SeqHeader>& inputs, const Bytes& params,
                                   const std::vector<Bytes>* records, const RefMap& refs) {
    if (op == OP_SLICE) {
        if (params.size() != 16 || inputs.size() != 1) throw CertError("slice takes one input and 16 parameter bytes");
        const uint64_t s = rd_be(params.data(), 8), e = rd_be(params.data() + 8, 8);
        if (!(s <= e && e <= inputs[0].n)) throw CertError("slice out of range");
        return {ref_piece(inputs[0], s, e)};
    }
    if (op == OP_CONCAT) {
        if (!params.empty() || inputs.empty())
            throw CertError("concat takes one or more inputs of one profile and no parameters");
        std::vector<TPiece> out;
        for (const SeqHeader& t : inputs) out.push_back(ref_piece(t, 0, t.n));
        return out;
    }
    if (op == OP_APPLY) {
        if (params.size() != 32 || inputs.size() != 1) throw CertError("apply takes one input and a delta id");
        if (!records || build_rtree(KIND_DELTA, *records).id() != hash_at(params.data()))
            throw CertError("the delta records do not hash to the delta id");
        return delta_pieces(inputs[0], profile, *records, refs);
    }
    throw CertError("only slice, concat and apply have piece tables");
}

// gl1seq.certify._norm: empty pieces dropped, adjacent literals joined (len() of a range that ends
// before it starts is a ValueError in Python)
std::vector<TPiece> norm_pieces(const std::vector<TPiece>& ps) {
    std::vector<TPiece> out;
    for (const TPiece& p : ps) {
        if (!p.literal && p.end < p.start) throw py::Exc("ValueError", "__len__() should return >= 0");
        if (p.literal ? p.codes.empty() : p.end == p.start) continue;
        if (p.literal && !out.empty() && out.back().literal)
            out.back().codes.insert(out.back().codes.end(), p.codes.begin(), p.codes.end());
        else
            out.push_back(p);
    }
    return out;
}

// repr() of a str: the reference's messages quote values so
std::string py_repr(const std::string& s) {
    const char q = s.find('\'') != std::string::npos && s.find('"') == std::string::npos ? '"' : '\'';
    std::string out(1, q);
    for (char ch : s) {
        const unsigned char c = static_cast<unsigned char>(ch);
        if (c == '\\' || c == static_cast<unsigned char>(q)) {
            out.push_back('\\');
            out.push_back(ch);
        } else if (c == '\t') {
            out += "\\t";
        } else if (c == '\n') {
            out += "\\n";
        } else if (c == '\r') {
            out += "\\r";
        } else if (c < 0x20 || c == 0x7F) {
            char buf[8];
            std::snprintf(buf, sizeof buf, "\\x%02x", c);
            out += buf;
        } else {
            out.push_back(ch);
        }
    }
    out.push_back(q);
    return out;
}

ReceiptSummary receipt_fields(const json::Value& b, uint64_t max_symbols, uint64_t max_steps, bool below_zero) {
    ReceiptSummary s;
    const json::Value* opv = py::lookup(b, "op");
    if (opv) py::hashable(*opv);                         // `op not in names` hashes it
    s.op = -1;
    if (opv && opv->is_string()) try {
            s.op = op_from_name(opv->text);
        } catch (const Error&) {
        }
    if (s.op < 0) throw CertError("unknown op");
    const json::Value* inv = py::lookup(b, "inputs");
    if (inv && !inv->is_array()) throw CertError("inputs must be a list");
    std::vector<Bytes> in_ids;
    if (inv)
        for (const json::Value& x : inv->arr) in_ids.push_back(strict_hex(x));
    const json::Value* pv = py::lookup(b, "params");
    const Bytes params = pv ? strict_hex(*pv) : Bytes{};
    std::vector<Bytes> assumed;                          // the receipt's inputs, once each, in order
    for (const Bytes& id : in_ids)
        if (std::find(assumed.begin(), assumed.end(), id) == assumed.end()) assumed.push_back(id);
    std::vector<Hash> certified;
    if (const json::Value* cv = py::lookup(b, "certificate")) {
        const SpliceCertificate c = certificate_from_json(*cv);
        RefMap by_id;
        for (const SeqHeader& t : c.inputs) by_id[t.id(c.profile)] = t;
        std::vector<SeqHeader> inputs;
        for (const Bytes& id : in_ids) {
            const auto it = id.size() == 32 ? by_id.find(hash_at(id.data())) : by_id.end();
            if (it == by_id.end()) throw CertError("the certificate does not cover the receipt's inputs");
            inputs.push_back(it->second);
        }
        std::vector<Bytes> recs;
        const json::Value* dr = py::lookup(b, "delta_records");
        if (dr)
            for (const json::Value& x : py::iter(*dr)) recs.push_back(strict_hex(x));
        std::vector<TPiece> want;
        try {
            want = receipt_pieces(s.op, c.profile, inputs, params, dr ? &recs : nullptr, by_id);
        } catch (const RecordError& e) {                 // building the delta's record tree
            throw py::Exc("RecordError", e.what());
        }
        std::vector<TPiece> have;
        for (const SplicePiece& pc : c.pieces)
            have.push_back(pc.literal ? lit_piece(pc.codes) : ref_piece(c.inputs[static_cast<size_t>(pc.input)], pc.start, pc.end));
        const std::vector<TPiece> nw = norm_pieces(want), nh = norm_pieces(have);
        bool equal = nw.size() == nh.size();
        for (size_t j = 0; equal && j < nw.size(); ++j) equal = same_piece(nw[j], nh[j]);
        if (!equal) throw CertError("the certificate's pieces are not the op's");
        // every input of the certificate is a receipt input or a sequence the delta inserts by reference
        std::set<Hash> receipt_set, by_ref, cert_set;
        for (const Bytes& id : in_ids) receipt_set.insert(hash_at(id.data()));
        for (const TPiece& pc : want)
            if (!pc.literal && !receipt_set.count(pc.tree.id(c.profile))) by_ref.insert(pc.tree.id(c.profile));
        for (const auto& kv : by_id) cert_set.insert(kv.first);
        std::set<Hash> allowed = receipt_set;
        allowed.insert(by_ref.begin(), by_ref.end());
        if (cert_set != allowed) throw CertError("the certificate has inputs the derivation does not use");
        const json::Value* icv = py::lookup(b, "input_certificates");
        if (icv && !icv->is_object()) throw CertError("input_certificates must map sequence ids to certificates");
        std::vector<std::pair<Bytes, const json::Value*>> known;   // keys read as hex; a later equal key wins
        if (icv)
            for (const auto& kv : icv->obj) {
                const Bytes key = strict_hex(json::Value::string(kv.first));
                auto it = std::find_if(known.begin(), known.end(), [&](const std::pair<Bytes, const json::Value*>& x) { return x.first == key; });
                if (it != known.end()) it->second = &kv.second;
                else known.push_back({key, &kv.second});
            }
        for (const auto& kv : known)
            if (kv.first.size() != 32 || !by_ref.count(hash_at(kv.first.data())))
                throw CertError("input_certificates for a sequence the delta does not insert by reference");
        for (const Hash& rid : by_ref) {                 // sorted by id bytes
            const auto it = std::find_if(known.begin(), known.end(),
                                         [&](const std::pair<Bytes, const json::Value*>& x) { return same_bytes(x.first, rid); });
            if (it == known.end()) {
                assumed.push_back(Bytes(rid.begin(), rid.end()));
                continue;
            }
            const CertSummary si = verify_certificate(certificate_from_json(*it->second), max_symbols, max_steps);
            if (si.output != rid || !si.inputs.empty()) throw CertError("an input certificate must build its sequence from letters alone");
            certified.push_back(rid);
        }
        s.certificate = verify_certificate(c, max_symbols, max_steps);
        s.output = s.certificate.output;
        s.n = s.certificate.n;
    } else if (const json::Value* rv = py::lookup(b, "recompute")) {
        // APPLY has a piece table (and its delta's records are not part of this form)
        if (s.op == OP_APPLY) throw CertError("APPLY is certified by its piece table, not by recomputation");
        const std::vector<json::Value> proofs = py::iter(py::sub(*rv, "proofs"));
        std::vector<Bytes> ids;
        for (const json::Value& pj : proofs) ids.push_back(strict_hex(py::sub(pj, "id")));
        if (ids != in_ids) throw CertError("the proofs do not cover the receipt's inputs");
        std::vector<SeqValue> ins;
        uint64_t budget = max_symbols;                   // one budget for all the inputs together
        for (const json::Value& pj : proofs) {
            bool whole = cert_uint(py::sub(pj, "start"), "proof start") == 0;
            if (whole) {                                 // end, then n (Python's operand order)
                const uint64_t pe = cert_uint(py::sub(pj, "end"), "proof end");
                whole = pe == cert_uint(py::sub(pj, "n"), "proof length");
            }
            if (!whole) throw CertError("recomputation needs whole-sequence proofs");
            Bytes codes;
            try {
                codes = verify_range_impl(pj, budget, below_zero, nullptr);
            } catch (const ProofError& e) {
                throw py::Exc("ProofError", e.what());
            }
            if (budget != UINT64_MAX) budget -= codes.size();   // never below 0: the proof fit the budget
            const uint64_t strict_prof = cert_uint(py::sub(pj, "profile"), "proof profile");
            ins.push_back(SeqValue{static_cast<int>(strict_prof), std::move(codes)});
            s.recomputed_symbols += ins.back().codes.size();
        }
        SeqValue out;
        try {
            out = run_op(s.op, ins, params);
        } catch (const Error& e) {
            throw CertError(std::string("derivation: ") + e.what());
        }
        const SeqTree t = build(out.codes, out.profile);
        if (!same_bytes(strict_hex(py::sub(py::sub(*rv, "output"), "id")), t.id())) throw CertError("recomputed output differs");
        s.recomputed = true;
        s.output = t.id();
        s.n = t.n;
    } else {
        throw CertError("nothing to verify");
    }
    // the inputs matched certificate inputs or verified proofs, so each is a 32-byte id here
    std::vector<Hash> ids;
    for (const Bytes& id : in_ids) {
        if (id.size() != 32) throw CertError("receipt id does not match");
        ids.push_back(hash_at(id.data()));
    }
    s.receipt = receipt_id(s.op, ids, params, s.output);
    s.receipt_given = py::sub(b, "receipt");
    if (!same_bytes(strict_hex(s.receipt_given), s.receipt)) throw CertError("receipt id does not match");
    s.op_given = *opv;
    for (const Bytes& id : assumed) s.assumes_canonical.push_back(hash_at(id.data()));
    s.certified_inputs = certified;
    return s;
}

}  // namespace

ReceiptSummary verify_receipt_bundle(const json::Value& b, uint64_t max_symbols, uint64_t max_steps, bool symbols_below_zero) {
    if (!b.is_object() || !is_gsq3(b) || !py::eq(py::lookup(b, "kind"), json::Value::string("certified_receipt")))
        throw CertError("not a certified receipt");
    try {
        return receipt_fields(b, symbols_below_zero ? 0 : max_symbols, max_steps, symbols_below_zero);
    } catch (const py::Exc& e) {                         // KeyError, TypeError, AttributeError, ValueError
        throw CertError("malformed certified receipt: " + e.type + " " + e.what());
    }
}

ReceiptSummary verify_receipt_bundle(const json::Value& b, uint64_t max_symbols, uint64_t max_steps) {
    return verify_receipt_bundle(b, max_symbols, max_steps, false);
}

// ============================================================================ coordinate maps (§9.1, informative)
namespace {

void check_intervals(const std::vector<Interval>& intervals) {        // gl1seq.certify._check_intervals
    for (const Interval& iv : intervals)
        if (iv.first > iv.second) throw CertError("intervals are [start, end) with start <= end");
}

}  // namespace

std::vector<MapSegment> map_segments(const SpliceCertificate& c) {
    std::vector<MapSegment> segs;
    uint64_t o = 0;
    for (const SplicePiece& pc : c.pieces) {
        if (!pc.literal && pc.end < pc.start) throw CertError("piece outside its input");
        const uint64_t ln = pc.literal ? pc.codes.size() : pc.end - pc.start;
        if (ln) {
            MapSegment g;
            g.out_start = o;
            g.out_end = o + ln;
            g.literal = pc.literal;
            if (!pc.literal) {
                g.input = pc.input;
                g.in_start = pc.start;
            }
            segs.push_back(g);
        }
        o += ln;
    }
    return segs;
}

std::vector<MapSegment> coordinate_map(const SpliceCertificate& c, uint64_t max_symbols, uint64_t max_steps, CertSummary* summary) {
    const CertSummary s = verify_certificate(c, max_symbols, max_steps);
    if (summary) *summary = s;
    return map_segments(c);
}

std::vector<std::vector<Interval>> lift(const std::vector<MapSegment>& segs, const std::vector<Interval>& intervals,
                                        uint64_t input, bool strict) {
    struct Own {                                         // a piece copied from `input`: [s, e) to o0
        uint64_t s, e, o0;
        bool operator<(const Own& x) const { return s != x.s ? s < x.s : e != x.e ? e < x.e : o0 < x.o0; }
    };
    std::vector<Own> own;
    for (const MapSegment& g : segs)
        if (!g.literal && g.input == input) own.push_back({g.in_start, g.in_start + (g.out_end - g.out_start), g.out_start});
    std::sort(own.begin(), own.end());
    std::vector<uint64_t> reach(own.size());              // the furthest input end so far
    for (size_t j = 0; j < own.size(); ++j) reach[j] = j ? std::max(reach[j - 1], own[j].e) : own[j].e;
    check_intervals(intervals);
    std::vector<std::vector<Interval>> res;
    for (const Interval& iv : intervals) {
        const uint64_t a = iv.first, b = iv.second;
        std::vector<Interval> imgs;
        // candidates start at or before a (strict) or before b (loose); walk back while they reach a
        const uint64_t key = strict ? a : (b > a ? b - 1 : a);
        size_t j = static_cast<size_t>(std::upper_bound(own.begin(), own.end(), key, [](uint64_t k, const Own& x) { return k < x.s; }) -
                                       own.begin());
        while (j-- > 0 && (a == b ? reach[j] >= a : reach[j] > a)) {
            const Own& g = own[j];
            if (strict) {
                if (g.s <= a && b <= g.e && (a < b || g.s < g.e)) imgs.push_back({g.o0 + (a - g.s), g.o0 + (b - g.s)});
            } else {
                const uint64_t x = std::max(a, g.s), y = std::min(b, g.e);
                if (x < y) imgs.push_back({g.o0 + (x - g.s), g.o0 + (y - g.s)});
            }
        }
        std::sort(imgs.begin(), imgs.end());
        res.push_back(std::move(imgs));
    }
    return res;
}

std::vector<std::vector<MapSegment>> origin(const std::vector<MapSegment>& segs, const std::vector<Interval>& intervals) {
    check_intervals(intervals);
    std::vector<std::vector<MapSegment>> res;
    for (const Interval& iv : intervals) {
        const uint64_t a = iv.first, b = iv.second;
        std::vector<MapSegment> parts;
        size_t j = static_cast<size_t>(std::upper_bound(segs.begin(), segs.end(), a,
                                                        [](uint64_t k, const MapSegment& g) { return k < g.out_start; }) -
                                       segs.begin());
        for (j = j ? j - 1 : 0; j < segs.size() && segs[j].out_start < b; ++j) {
            const MapSegment& g = segs[j];
            const uint64_t x = std::max(a, g.out_start), y = std::min(b, g.out_end);
            if (x < y) {
                MapSegment p = g;
                p.out_start = x;
                p.out_end = y;
                p.in_start = g.literal ? 0 : g.in_start + (x - g.out_start);
                parts.push_back(p);
            }
        }
        res.push_back(std::move(parts));
    }
    return res;
}

// ============================================================================ verifiable histories (§10.4)
namespace {

// gl1seq.history._b: a strict hex string (certify._hx), of `size` bytes when given; its errors are
// the history's own
Bytes hist_hex(const json::Value& v, size_t size = 0) {
    Bytes b;
    try {
        b = strict_hex(v);
    } catch (const CertError& e) {
        throw HistoryError(e.what());
    }
    if (size && b.size() != size) throw HistoryError("expected " + std::to_string(size) + " bytes, got " + std::to_string(b.size()));
    return b;
}

Hash hist_id(const json::Value& v) { return hash_at(hist_hex(v, 32).data()); }

// gl1seq.history._records_script: the commit's metadata records the edit script of `member` from
// the sequence `prev`
bool records_script(const json::Value& meta, const json::Value& member, const std::optional<Hash>& prev) {
    const json::Value* es = meta.is_object() ? py::get(meta, "edit_script") : nullptr;
    if (!es || !es->is_object() || !py::eq(py::get(*es, "member"), member) || !prev) return false;
    const json::Value* base = py::get(*es, "base");
    try {
        return same_bytes(strict_hex(base ? *base : json::Value::null()), *prev);
    } catch (const CertError&) {
        return false;
    }
}

// gl1seq.records._strict_hex: 0x, then an even number of hex digits
Bytes record_hex(const json::Value& v) {
    if (!v.is_string() || v.text.compare(0, 2, "0x") != 0) throw RecordError("malformed hex string");
    try {
        return strict_hex(v);
    } catch (const CertError&) {
        throw RecordError("malformed hex string");
    }
}

// gl1seq.records.verify_index over a member proof, with its checks, order and messages; a missing
// field or one of the wrong JSON type raises what Python raises (KeyError, TypeError)
Bytes verify_index_py(const json::Value& p) {
    const Bytes top = record_hex(py::sub(p, "top"));
    const json::Value& kv = py::sub(p, "rkind");
    const json::Value& cv = py::sub(p, "count");
    auto json_u64 = [](const json::Value& v, uint64_t& out) {   // type(v) is int and 0 <= v < 2^64
        if (!v.is_int()) return false;
        if (v.text == "-0") {
            out = 0;
            return true;
        }
        if (v.text[0] == '-') return false;
        try {
            out = cert_uint(v, "x");
        } catch (const CertError&) {
            return false;
        }
        return true;
    };
    uint64_t kind = 0, count = 0;
    if (!json_u64(kv, kind) || kind == 0 || kind > 255 || !json_u64(cv, count)) throw RecordError("rkind and count are integers (u8, u64)");
    if (top.size() != 32) throw RecordError("a top hash has 32 bytes");
    if (!same_bytes(record_hex(py::sub(p, "rtree")), rtree_id(static_cast<int>(kind), count, hash_at(top.data()))))
        throw RecordError("header does not hash to rtree id");
    uint64_t i = 0;
    if (!json_u64(py::sub(p, "index"), i) || i >= count) throw RecordError("index out of range");
    Hash h = hash_at(top.data());
    uint64_t span = count, off = 0;
    std::vector<Bytes> nodes;
    for (const json::Value& x : py::iter(py::sub(p, "nodes"))) nodes.push_back(record_hex(x));
    for (size_t d = 0; d < nodes.size(); ++d) {
        if (keccak256(nodes[d]) != h) throw RecordError("node hash");
        std::vector<Item> kids;
        unsigned lvl;
        try {
            lvl = decode_node(nodes[d], kids);
        } catch (const Error& e) {
            throw py::Exc("ValueError", e.what());
        }
        uint64_t sum = 0;
        bool sum_ok = true;
        for (const Item& kd : kids) {
            if (kd.len > UINT64_MAX - sum) sum_ok = false;
            sum += kd.len;
        }
        if (lvl != nodes.size() - d || !sum_ok || sum != span) throw RecordError("node level/length");
        for (const Item& kd : kids) {
            if (i < off + kd.len) {
                h = kd.hash;
                span = kd.len;
                break;
            }
            off += kd.len;
        }
    }
    const Bytes page = record_hex(py::sub(p, "page"));
    Bytes pre(1, D_LEAF);
    pre.insert(pre.end(), page.begin(), page.end());
    if (keccak256(pre) != h) throw RecordError("page hash");
    const std::vector<Bytes> recs = decode_page(page.data(), page.size());
    if (recs.size() != span) throw RecordError("page length");
    return recs[static_cast<size_t>(i - off)];
}

struct HistoryRun {
    HistorySummary summary;
    std::vector<const json::Value*> certs;               // per entry: the certificate its change was verified by
};

// gl1seq.history._entry: a nested certificate or receipt refused names its entry
template <class F>
auto in_entry(const std::string& at, F&& f) -> decltype(f()) {
    try {
        return f();
    } catch (const CertError& x) {
        throw HistoryError(at + x.what());
    }
}

HistoryRun history_fields(const json::Value& bundle, const std::optional<Hash>& trusted_root, uint64_t max_symbols, uint64_t max_steps) {
    HistoryRun run;
    const json::Value* mp = py::get(bundle, "member");
    const json::Value member = mp ? *mp : json::Value::null();
    if (!member.is_null() && !member.is_string()) throw HistoryError("member must be a name or null");
    const json::Value* ep = py::get(bundle, "entries");
    if (!ep || !ep->is_array() || ep->arr.empty()) throw HistoryError("empty history");
    const std::vector<json::Value>& entries = ep->arr;
    run.certs.assign(entries.size(), nullptr);
    std::optional<Hash> prev_commit, prev_sid;
    size_t changes = 0;
    for (size_t k = 0; k < entries.size(); ++k) {
        const json::Value& e = entries[k];
        const std::string at = "entry " + std::to_string(k) + ": ";
        if (!e.is_object()) throw HistoryError("entry " + std::to_string(k) + " is not an object");
        // the commit id from its fields and canonical metadata (§10.1)
        Hash cid;
        std::vector<Hash> parents;
        try {
            const json::Value& meta = py::sub(e, "meta");
            if (meta.is_null()) throw HistoryError("commit without metadata");
            const Hash md = meta_digest(meta);
            const json::Value& ps = py::sub(e, "parents");
            if (!ps.is_array()) throw HistoryError("parents must be a list");
            const Hash tree = hist_id(py::sub(e, "tree"));
            for (const json::Value& x : ps.arr) parents.push_back(hist_id(x));
            const Bytes author = hist_hex(py::sub(e, "author"), 20);
            const uint64_t time = cert_uint(py::sub(e, "time"), "commit time");
            if (parents.size() > 8) throw HistoryError("a commit has at most 8 parents");
            Address au;
            std::copy(author.begin(), author.end(), au.begin());
            cid = commit_id(tree, parents, au, time, md);
        } catch (const py::Exc& x) {                      // KeyError, ValueError, TypeError
            throw HistoryError(at + x.what());
        } catch (const Error& x) {                       // HistoryError, CertError, metadata errors
            throw HistoryError(at + x.what());
        }
        if (!same_bytes(hist_hex(py::sub(e, "commit"), 32), cid)) throw HistoryError(at + "commit id does not hash from its fields");
        if (prev_commit && (parents.empty() || parents[0] != *prev_commit)) throw HistoryError(at + "first parent is not the previous commit");
        const Hash tree = hist_id(py::sub(e, "tree"));
        // the stated sequence is the member of the tree
        Hash sid;
        if (py::contains(e, "member_proof")) {
            const json::Value& p = py::sub(e, "member_proof");
            bool for_assembly = hist_id(py::sub(p, "rtree")) == tree;
            if (for_assembly) {                          // type(p.get("rkind")) is int and == 1
                const json::Value* rk = py::get(p, "rkind");
                for_assembly = rk && rk->is_int() && rk->text == "1";
            }
            if (!for_assembly) throw HistoryError(at + "the member proof is not for the commit's assembly");
            AssemblyEntry a;
            try {
                a = parse_assembly_record(verify_index_py(p));
            } catch (const py::Exc& x) {                  // RecordError, ValueError, KeyError, TypeError
                if (x.type == "AttributeError" || x.type == "IndexError") throw;
                throw HistoryError(at + "member proof: " + x.what());
            } catch (const RecordError& x) {
                throw HistoryError(at + "member proof: " + x.what());
            } catch (const Error& x) {                    // a page that does not decode (RecordError)
                throw HistoryError(at + "member proof: " + x.what());
            }
            if (!py::eq(json::Value::string(a.name), member)) throw HistoryError(at + "the proof shows member " + py_repr(a.name));
            sid = a.id;
        } else if (py::contains(e, "view")) {
            const json::Value& v = py::sub(e, "view");
            sid = hist_id(py::sub(v, "seq"));
            std::vector<std::pair<uint64_t, Hash>> layers;
            for (const json::Value& l : py::iter(py::sub(v, "layers"))) {
                const std::pair<json::Value, json::Value> kx = py::unpack2(l);
                const uint64_t kind = cert_uint(kx.first, "layer kind");
                layers.push_back({kind, hist_id(kx.second)});
            }
            // view id = K(0x04 | seq | n | (kind | rtree id)*), §8.3
            if (layers.size() > 255) throw py::Exc("ValueError", "bytes must be in range(0, 256)");
            Keccak256 kh;
            kh.byte(D_VIEW).update(sid).byte(static_cast<uint8_t>(layers.size()));
            for (const auto& l : layers) {
                if (l.first > 255) throw py::Exc("ValueError", "bytes must be in range(0, 256)");
                kh.byte(static_cast<uint8_t>(l.first)).update(l.second);
            }
            if (kh.digest() != tree) throw HistoryError(at + "view id mismatch");
        } else {
            if (!member.is_null()) throw HistoryError(at + "a member history needs a member proof");
            sid = tree;
        }
        if (hist_id(py::sub(e, "sequence")) != sid) throw HistoryError(at + "stated sequence differs from the tree's");
        // every change of the sequence is certified
        if (prev_sid && sid != *prev_sid) {
            ++changes;
            const json::Value* icv = py::get(e, "input_certificates");
            const json::Value* extra = icv && py::truthy(*icv) ? icv : nullptr;   // `or {}`
            if (extra && !extra->is_object()) throw HistoryError(at + "input_certificates must be an object");
            std::vector<std::pair<Hash, const json::Value*>> extra_by_id;   // keys read as 32-byte ids
            if (extra)
                for (const auto& kv : extra->obj) {
                    const Hash key = hist_id(json::Value::string(kv.first));
                    auto it = std::find_if(extra_by_id.begin(), extra_by_id.end(), [&](const std::pair<Hash, const json::Value*>& x) { return x.first == key; });
                    if (it != extra_by_id.end()) it->second = &kv.second;
                    else extra_by_id.push_back({key, &kv.second});
                }
            if (py::contains(e, "certified_receipt") && py::contains(e, "certificate"))
                throw HistoryError(at + "a change carries one proof, a certified receipt or a certificate");
            if (records_script(py::sub(e, "meta"), member, prev_sid)) {
                // the commit names its edit script: only a certified receipt for exactly that script
                // certifies it (a plain certificate would prove some piece table, not this one)
                const json::Value* rb = py::get(e, "certified_receipt");
                if (!rb || !rb->is_object()) throw HistoryError(at + "the commit records an edit script but carries no certified receipt");
                const json::Value& es = py::sub(py::sub(e, "meta"), "edit_script");
                const json::Value* op = py::get(*rb, "op");
                bool applies = op && op->is_string() && op->text == "apply";
                if (applies) {
                    std::vector<Hash> ins;
                    const json::Value* ri = py::get(*rb, "inputs");
                    if (ri)
                        for (const json::Value& x : py::iter(*ri)) ins.push_back(hist_id(x));
                    applies = ins.size() == 1 && ins[0] == *prev_sid;
                }
                if (!applies) throw HistoryError(at + "the receipt does not apply a delta to the previous sequence");
                const json::Value* dv = py::get(es, "delta");
                const json::Value* pv = py::get(*rb, "params");
                const Hash delta = hist_id(dv ? *dv : json::Value::null());
                if (delta != hist_id(pv ? *pv : json::Value::null())) throw HistoryError(at + "the receipt is not the edit the commit records");
                json::Value merged;
                const json::Value* bp = rb;
                if (extra && !py::contains(*rb, "input_certificates")) {   // bundles of v3.1.0 kept them on the entry
                    merged = *rb;
                    merged.set("input_certificates", *extra);
                    bp = &merged;
                }
                const ReceiptSummary s = in_entry(at, [&] { return verify_receipt_bundle(*bp, max_symbols, max_steps); });
                if (s.output != sid) throw HistoryError(at + "the receipt's output is not the commit's sequence");
                for (const Hash& x : s.assumes_canonical)
                    if (x != *prev_sid) throw HistoryError(at + "inserted sequence " + hex(x) + " is not certified from its letters");
                run.certs[k] = &py::sub(*rb, "certificate");
            } else if (py::contains(e, "certificate")) {
                const json::Value& cj = py::sub(e, "certificate");
                const CertSummary s = in_entry(at, [&] { return verify_certificate(certificate_from_json(cj), max_symbols, max_steps); });
                if (s.output != sid) throw HistoryError(at + "the certificate's output is not the commit's sequence");
                if (s.inputs.empty() || s.inputs[0] != *prev_sid)
                    throw HistoryError(at + "the certificate's first input must be the previous sequence");
                std::vector<Hash> seen;
                for (size_t j = 1; j < s.inputs.size(); ++j) {
                    const Hash& x = s.inputs[j];
                    if (x == *prev_sid || std::find(seen.begin(), seen.end(), x) != seen.end()) continue;
                    seen.push_back(x);
                    const auto found = std::find_if(extra_by_id.begin(), extra_by_id.end(),
                                                    [&](const std::pair<Hash, const json::Value*>& y) { return y.first == x; });
                    const json::Value* ic = found == extra_by_id.end() ? nullptr : found->second;
                    if (!ic || ic->is_null()) throw HistoryError(at + "input " + hex(x) + " is neither the previous sequence nor certified");
                    const CertSummary si = in_entry(at, [&] { return verify_certificate(certificate_from_json(*ic), max_symbols, max_steps); });
                    if (si.output != x || !si.inputs.empty()) throw HistoryError(at + "inserted sequence must be built from letters alone");
                }
                run.certs[k] = &cj;
            } else if (py::contains(e, "certified_receipt")) {
                throw HistoryError(at + "a certified receipt for an edit script the commit does not record");
            } else {
                throw HistoryError(at + "an uncertified change");
            }
        }
        prev_commit = cid;
        prev_sid = sid;
    }
    const Hash root = hist_id(py::sub(entries[0], "sequence"));
    if (py::contains(bundle, "root_sequence") && hist_id(py::sub(bundle, "root_sequence")) != root)
        throw HistoryError("root_sequence is not the first entry's sequence");
    if (py::contains(bundle, "head") && hist_id(py::sub(bundle, "head")) != *prev_commit)
        throw HistoryError("head is not the last entry's commit");
    if (trusted_root && root != *trusted_root) throw HistoryError("the history does not start at the trusted root");
    run.summary.head = *prev_commit;
    run.summary.root = root;
    run.summary.sequence = *prev_sid;
    run.summary.commits = entries.size();
    run.summary.changes = changes;
    run.summary.member = member;
    return run;
}

HistoryRun history_run(const json::Value& b, const std::optional<Hash>& trusted_root, uint64_t max_symbols, uint64_t max_steps) {
    if (!b.is_object() || !is_gsq3(b) || !py::eq(py::lookup(b, "kind"), json::Value::string("history")))
        throw HistoryError("not a gl1-seq history bundle");
    try {
        return history_fields(b, trusted_root, max_symbols, max_steps);
    } catch (const HistoryError&) {
        throw;
    } catch (const CertError& e) {
        throw HistoryError(e.what());
    } catch (const py::Exc& e) {                         // KeyError, TypeError, AttributeError, IndexError, ValueError
        throw HistoryError("malformed history bundle: " + e.type + " " + e.what());
    }
}

}  // namespace

json::Value to_json_value(const HistorySummary& s) {
    using json::Value;
    Value v = Value::object();
    v.set("head", Value::string(hex(s.head)));
    v.set("root", Value::string(hex(s.root)));
    v.set("sequence", Value::string(hex(s.sequence)));
    v.set("commits", Value::uinteger(s.commits));
    v.set("changes", Value::uinteger(s.changes));
    v.set("member", s.member);
    return v;
}

HistorySummary verify_history(const json::Value& b, const std::optional<Hash>& trusted_root, uint64_t max_symbols, uint64_t max_steps) {
    return history_run(b, trusted_root, max_symbols, max_steps).summary;
}

std::vector<std::vector<Interval>> lift_history(const json::Value& bundle, const std::vector<Interval>& intervals, bool strict,
                                                const std::optional<Hash>& trusted_root, uint64_t max_symbols, uint64_t max_steps,
                                                HistorySummary* summary) {
    const HistoryRun run = history_run(bundle, trusted_root, max_symbols, max_steps);
    try {
        check_intervals(intervals);
    } catch (const CertError& e) {
        throw HistoryError(e.what());
    }
    std::vector<std::vector<Interval>> cur;
    for (const Interval& iv : intervals) cur.push_back({iv});
    const std::vector<json::Value>& entries = bundle["entries"].arr;
    for (size_t k = 0; k < entries.size(); ++k) {
        if (!run.certs[k]) continue;                     // no change here
        // the previous sequence is the certificate's first input (verified), or for a receipt an
        // input of its certificate; images through it, sorted
        const SpliceCertificate c = certificate_from_json(*run.certs[k]);
        const Hash prev = hist_id(py::sub(entries[k - 1], "sequence"));
        std::optional<uint64_t> in;
        for (size_t i = 0; i < c.inputs.size() && !in; ++i)
            if (c.inputs[i].id(c.profile) == prev) in = i;
        const std::vector<MapSegment> segs = map_segments(c);
        for (std::vector<Interval>& imgs : cur) {
            std::vector<Interval> next;
            if (in)
                for (const Interval& iv : imgs) {
                    const std::vector<std::vector<Interval>> lifted = lift(segs, {iv}, *in, strict);
                    next.insert(next.end(), lifted[0].begin(), lifted[0].end());
                }
            std::sort(next.begin(), next.end());
            imgs = std::move(next);
        }
    }
    if (summary) *summary = run.summary;
    return cur;
}

}  // namespace gsq
