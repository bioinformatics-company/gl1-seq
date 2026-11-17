// Layers above the core: record trees (§7), deltas, liftover and merges (§8, §10), derivation
// receipts (§9), commits, metadata and views (§10.1), interoperability aliases (§11).
#include <algorithm>
#include <cstring>
#include <numeric>

#include "../gsq.hpp"

namespace gsq {

namespace {

inline void put_u16(Bytes& o, uint64_t v) {
    o.push_back(static_cast<uint8_t>(v >> 8));
    o.push_back(static_cast<uint8_t>(v));
}
inline void put_u64(Bytes& o, uint64_t v) {
    for (int s = 56; s >= 0; s -= 8) o.push_back(static_cast<uint8_t>(v >> s));
}
inline uint64_t rd_be(const uint8_t* p, unsigned n) {
    uint64_t v = 0;
    for (unsigned i = 0; i < n; ++i) v = (v << 8) | p[i];
    return v;
}
inline uint64_t ceil8(uint64_t n) { return n / 8 + (n % 8 != 0); }

uint64_t page_sigma() {
    static const uint64_t s = seed("page");
    return s;
}

}  // namespace

// ============================================================================ record trees (§7)
const char* kind_name(int kind) {
    switch (kind) {
        case KIND_ASSEMBLY: return "assembly";
        case KIND_MAP: return "map";
        case KIND_SET: return "set";
        case KIND_MASK: return "mask";
        case KIND_DELTA: return "delta";
        case KIND_LIST: return "list";
        default: throw Error("unknown record kind " + std::to_string(kind));
    }
}

int kind_from_name(const std::string& name) {
    for (int k = KIND_ASSEMBLY; k <= KIND_LIST; ++k)
        if (name == kind_name(k)) return k;
    throw Error("unknown record kind '" + name + "'");
}

bool is_sorted_kind(int kind) { return kind == KIND_MAP || kind == KIND_SET || kind == KIND_DELTA; }

bool record_flag(const Bytes& rec) {
    Keccak256 k;
    k.byte(D_RECFLAG).update(rec);
    Hash h = k.digest();
    return mix64(be64(h.data()) ^ page_sigma()) < (1ULL << 60);
}

size_t page_next_end(const std::vector<Bytes>& records, size_t s) {
    const size_t n = records.size();
    uint64_t tot = 0;
    for (size_t i = s; i < n; ++i) {
        tot += records[i].size();
        const size_t j = i - s;
        if ((j >= R_MIN - 1 && record_flag(records[i])) || j + 1 == R_MAX || tot >= B_CAP) return i + 1;
    }
    return n;
}

std::vector<uint64_t> page_ends(const std::vector<Bytes>& records) {
    std::vector<uint64_t> ends;
    size_t s = 0;
    while (s < records.size()) {
        s = page_next_end(records, s);
        ends.push_back(s);
    }
    return ends;
}

bool page_is_valid(const std::vector<Bytes>& records, bool is_last) {
    const size_t m = records.size();
    if (m == 0) return is_last;
    uint64_t tot = 0;
    for (size_t j = 0; j < m; ++j) {
        const Bytes& r = records[j];
        if (r.size() > MAX_RECORD) return false;
        tot += r.size();
        const bool cut = (j >= R_MIN - 1 && record_flag(r)) || j + 1 == R_MAX || tot >= B_CAP;
        if (cut && j + 1 < m) return false;
        if (j + 1 == m) return is_last ? true : cut;
    }
    return true;
}

Bytes encode_page(const Bytes* records, size_t count) {
    if (count > 0xFFFF) throw RecordError("too many records for one page");
    Bytes out;
    out.push_back(TAG_PAGE);
    put_u16(out, count);
    for (size_t i = 0; i < count; ++i) {
        if (records[i].size() > MAX_RECORD) throw RecordError("record too large");
        put_u16(out, records[i].size());
        out.insert(out.end(), records[i].begin(), records[i].end());
    }
    return out;
}

std::vector<Bytes> decode_page(const uint8_t* page, size_t nb) {
    if (nb < 3 || page[0] != TAG_PAGE) throw RecordError("not a page");
    const uint64_t m = rd_be(page + 1, 2);
    if (m > R_MAX) throw RecordError("a page holds at most R_MAX records");   // SPEC §7
    std::vector<Bytes> out;
    size_t p = 3;
    for (uint64_t k = 0; k < m; ++k) {
        if (p + 2 > nb) throw RecordError("bad page");
        const uint64_t ln = rd_be(page + p, 2);
        if (ln > MAX_RECORD || p + 2 + ln > nb) throw RecordError("bad page");
        out.emplace_back(page + p + 2, page + p + 2 + ln);
        p += 2 + ln;
    }
    if (p != nb) throw RecordError("trailing bytes in page");
    return out;
}

Hash page_hash(const Bytes& page) { return leaf_hash(page); }

Hash rtree_id(int kind, uint64_t count, const Hash& top) {
    if (kind < 0 || kind > 255) throw RecordError("record kind out of range");
    uint8_t hdr[11] = {D_RTREE, static_cast<uint8_t>(kind), SPEC_VERSION};
    for (int i = 0; i < 8; ++i) hdr[3 + i] = static_cast<uint8_t>(count >> (56 - 8 * i));
    Keccak256 k;
    k.update(hdr, sizeof hdr).update(top);
    return k.digest();
}

int compare_sort_keys(const Bytes& a, const Bytes& b) {
    for (size_t i = 0; i < 32; ++i) {
        const uint8_t x = i < a.size() ? a[i] : 0, y = i < b.size() ? b[i] : 0;
        if (x != y) return x < y ? -1 : 1;
    }
    return 0;
}

void check_records(int kind, const std::vector<Bytes>& records) {
    if (is_sorted_kind(kind))
        for (size_t i = 1; i < records.size(); ++i)
            if (compare_sort_keys(records[i - 1], records[i]) >= 0)
                throw RecordError("records of a sorted kind must be strictly ascending");
    if (kind == KIND_MASK)
        for (const Bytes& r : records) parse_mask_record(r);
    if (kind == KIND_SET)
        for (const Bytes& r : records)
            if (r.size() != 32) throw RecordError("set records are 32-byte ids");
    if (kind == KIND_ASSEMBLY && !records.empty()) {     // a name must resolve to one record (§7)
        std::vector<std::string> names;
        for (const Bytes& r : records) names.push_back(parse_assembly_record(r).name);
        std::vector<std::string> sorted = names;
        std::sort(sorted.begin(), sorted.end());
        if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
            for (const std::string& nm : names)          // the first name that repeats, as the reference names it
                if (std::count(names.begin(), names.end(), nm) > 1) {
                    const char q = nm.find('\'') != std::string::npos && nm.find('"') == std::string::npos ? '"' : '\'';
                    std::string r(1, q);
                    for (char c : nm) {
                        if (c == '\\' || c == q) r.push_back('\\');
                        r.push_back(c);
                    }
                    r.push_back(q);
                    throw RecordError("assembly member names must be unique (" + r + " repeats)");
                }
    }
}

std::vector<Bytes> RTree::page_list() const {
    std::vector<Bytes> out;
    for (const Item& it : levels[0]) out.push_back(objects.at(it.hash));
    return out;
}

std::vector<Bytes> RTree::node_list() const {
    std::vector<Bytes> out;
    for (size_t l = 1; l < levels.size(); ++l)
        for (const Item& it : levels[l]) out.push_back(objects.at(it.hash));
    return out;
}

RTree build_rtree(int kind, std::vector<Bytes> records, bool check) {
    if (kind < 0 || kind > 255) throw RecordError("record kind out of range");
    if (check) check_records(kind, records);
    RTree t;
    t.kind = kind;
    t.count = records.size();
    t.page_ends = records.empty() ? std::vector<uint64_t>{0} : page_ends(records);
    t.levels.emplace_back();
    size_t s = 0;
    for (uint64_t e : t.page_ends) {
        Bytes page = encode_page(records.data() + s, e - s);
        Item it;
        it.hash = page_hash(page);
        it.len = e - s;
        t.objects[it.hash] = std::move(page);
        t.levels[0].push_back(it);
        s = e;
    }
    // an empty list is one empty page (length 0), which is the whole tree: no node is built
    build_levels(t.levels, t.objects);
    t.records = std::move(records);
    return t;
}

RecordProof prove_index(const RTree& t, uint64_t i) {
    if (i >= t.count) throw RecordError("record index out of range");
    RecordProof p;
    p.rtree = t.id();
    p.rkind = t.kind;
    p.count = t.count;
    p.top = t.top();
    p.index = i;
    Hash h = t.top();
    uint64_t off = 0;
    std::vector<Item> kids;
    for (size_t level = t.depth(); level > 0; --level) {
        const Bytes& node = t.objects.at(h);
        p.nodes.push_back(node);
        decode_node(node, kids);
        for (const Item& k : kids) {
            if (i < off + k.len) {
                h = k.hash;
                break;
            }
            off += k.len;
        }
    }
    p.page = t.objects.at(h);
    p.page_offset = off;
    return p;
}

Bytes verify_index(const RecordProof& p) {
    if (rtree_id(p.rkind, p.count, p.top) != p.rtree) throw RecordError("header does not hash to rtree id");
    if (p.index >= p.count) throw RecordError("record index out of range");
    Hash h = p.top;
    uint64_t span = p.count, off = 0;
    std::vector<Item> kids;
    for (size_t d = 0; d < p.nodes.size(); ++d) {
        const Bytes& node = p.nodes[d];
        if (keccak256(node) != h) throw RecordError("node hash");
        unsigned lvl;
        try {
            lvl = decode_node(node, kids);
        } catch (const TreeError& e) {
            throw RecordError(e.what());
        }
        if (lvl != p.nodes.size() - d || span_of(kids) != span) throw RecordError("node level/length");
        for (const Item& k : kids) {
            if (p.index < off + k.len) {
                h = k.hash;
                span = k.len;
                break;
            }
            off += k.len;
        }
    }
    if (page_hash(p.page) != h) throw RecordError("page hash");
    std::vector<Bytes> recs = decode_page(p.page);
    if (recs.size() != span) throw RecordError("page length");
    if (p.index < off || p.index - off >= recs.size()) throw RecordError("record index outside its page");
    return recs[p.index - off];
}

json::Value to_json_value(const RecordProof& p) {
    using json::Value;
    Value v = Value::object();
    v.set("gsq", Value::integer(3));
    v.set("kind", Value::string("record"));
    v.set("rtree", Value::string(hex(p.rtree)));
    v.set("rkind", Value::integer(p.rkind));
    v.set("count", Value::uinteger(p.count));
    v.set("top", Value::string(hex(p.top)));
    v.set("index", Value::uinteger(p.index));
    Value nodes = Value::array();
    for (const Bytes& b : p.nodes) nodes.push(Value::string(hex(b)));
    v.set("nodes", std::move(nodes));
    v.set("page", Value::string(hex(p.page)));
    v.set("page_offset", Value::uinteger(p.page_offset));
    return v;
}

RecordProof record_proof_from_json(const json::Value& v) {
    RecordProof p;
    p.rtree = hash_from_hex(v.at("rtree").as_str());
    const int64_t rkind = v.at("rkind").as_i64();        // a byte of the id header: no truncation to int
    if (rkind < 0 || rkind > 255) throw RecordError("record kind out of range");
    p.rkind = static_cast<int>(rkind);
    p.count = v.at("count").as_u64();
    p.top = hash_from_hex(v.at("top").as_str());
    p.index = v.at("index").as_u64();
    for (const json::Value& x : v.at("nodes").arr) p.nodes.push_back(unhex(x.as_str()));
    p.page = unhex(v.at("page").as_str());
    if (const json::Value* o = v.find("page_offset")) p.page_offset = o->as_u64();
    return p;
}

namespace {
Bytes pad_key(const Bytes& key) {
    Bytes k(key.begin(), key.begin() + static_cast<std::ptrdiff_t>(std::min<size_t>(key.size(), 32)));
    k.resize(32, 0);
    return k;
}
}  // namespace

Lookup lookup(const RTree& t, const Bytes& key) {
    Lookup res;
    res.key = pad_key(key);
    uint64_t lo = 0, hi = t.count;
    while (lo < hi) {
        const uint64_t mid = (lo + hi) / 2;
        if (compare_sort_keys(t.records[mid], res.key) < 0) lo = mid + 1;
        else hi = mid;
    }
    if (lo < t.count && compare_sort_keys(t.records[lo], res.key) == 0) {
        res.found = true;
        res.proof = prove_index(t, lo);
        return res;
    }
    if (lo > 0) res.left = prove_index(t, lo - 1);
    if (lo < t.count) res.right = prove_index(t, lo);
    return res;
}

std::optional<Bytes> verify_lookup(const Lookup& res, const Bytes& key) {
    const Bytes k = pad_key(key);
    if (res.found) {
        if (!res.proof) throw RecordError("missing inclusion proof");
        Bytes rec = verify_index(*res.proof);
        if (compare_sort_keys(rec, k) != 0) throw RecordError("wrong record");
        return rec;
    }
    const auto& L = res.left;
    const auto& R = res.right;
    if (!L && !R) throw RecordError("absence needs at least one bracketing record");
    if (L && !(compare_sort_keys(verify_index(*L), k) < 0)) throw RecordError("left bracket is not below the key");
    if (R && !(compare_sort_keys(k, verify_index(*R)) < 0)) throw RecordError("right bracket is not above the key");
    if (L && R) {
        if (L->rtree != R->rtree || R->index != L->index + 1)
            throw RecordError("brackets are not adjacent records of one tree");
    } else if (L) {
        if (L->index + 1 != L->count) throw RecordError("left bracket must be the last record");
    } else if (R->index != 0) {
        throw RecordError("right bracket must be the first record");
    }
    return std::nullopt;
}

json::Value to_json_value(const Lookup& l) {
    using json::Value;
    Value v = Value::object();
    if (l.found) {
        v.set("found", Value::boolean(true));
        v.set("proof", to_json_value(*l.proof));
        return v;
    }
    v.set("found", Value::boolean(false));
    v.set("left", l.left ? to_json_value(*l.left) : Value::null());
    v.set("right", l.right ? to_json_value(*l.right) : Value::null());
    v.set("key", Value::string(hex(l.key)));
    return v;
}

Lookup lookup_from_json(const json::Value& v) {
    Lookup l;
    l.found = v.at("found").as_bool();
    if (l.found) {
        l.proof = record_proof_from_json(v.at("proof"));
        return l;
    }
    const json::Value* a = v.find("left");
    const json::Value* b = v.find("right");
    if (a && !a->is_null()) l.left = record_proof_from_json(*a);
    if (b && !b->is_null()) l.right = record_proof_from_json(*b);
    if (const json::Value* k = v.find("key")) l.key = unhex(k->as_str());
    return l;
}

// ---------------------------------------------------------------------------- record formats
Bytes assembly_record(const std::string& name, const Hash& sid, uint64_t n, const Hash* mask) {
    if (name.empty() || name.size() > 255) throw RecordError("assembly names are 1..255 printable ASCII bytes");
    for (char c : name)
        if (c < 0x21 || c > 0x7E) throw RecordError("assembly names are 1..255 printable ASCII bytes");
    Bytes out;
    out.push_back(static_cast<uint8_t>(name.size()));
    out.insert(out.end(), name.begin(), name.end());
    out.insert(out.end(), sid.begin(), sid.end());
    put_u64(out, n);
    if (mask) out.insert(out.end(), mask->begin(), mask->end());
    return out;
}

AssemblyEntry parse_assembly_record(const Bytes& rec) {
    // SPEC §7: name_len:u8 | name (1..255 bytes 0x21..0x7E) | seq id:32 | n:u64 [| mask rtree id:32]
    if (rec.empty() || rec[0] == 0) throw RecordError("bad assembly record");
    const size_t n = rec[0];
    if (rec.size() != 41 + n && rec.size() != 73 + n) throw RecordError("bad assembly record");
    AssemblyEntry e;
    for (size_t i = 1; i <= n; ++i)
        if (rec[i] < 0x21 || rec[i] > 0x7E) throw RecordError("bad assembly record: names are bytes 0x21..0x7E");
    e.name.assign(rec.begin() + 1, rec.begin() + 1 + static_cast<std::ptrdiff_t>(n));
    e.id = hash_at(rec.data() + 1 + n);
    e.n = rd_be(rec.data() + 33 + n, 8);
    if (rec.size() == 73 + n) e.mask = hash_at(rec.data() + 41 + n);
    return e;
}

Bytes map_record(const std::string& key, const Bytes& value) {
    if (key.empty() || key.size() > 32) throw RecordError("map keys are 1..32 printable ASCII bytes");
    for (char c : key)
        if (c < 0x21 || c > 0x7E) throw RecordError("map keys are 1..32 printable ASCII bytes");
    Bytes out(key.begin(), key.end());
    out.resize(32, 0);
    out.insert(out.end(), value.begin(), value.end());
    return out;
}

Bytes mask_record(const std::vector<Run>& runs, uint64_t leaf_len) {
    const uint64_t nbytes = ceil8(leaf_len);
    Bytes out;
    if (4 * runs.size() <= 1 + nbytes) {
        for (const Run& r : runs) {
            if (r.start > 0xFFFF || r.length > 0xFFFF) throw RecordError("mask run beyond u16");
            put_u16(out, r.start);
            put_u16(out, r.length);
        }
        return out;
    }
    out.assign(1 + nbytes, 0);
    out[0] = MASK_BITMAP;
    for (const Run& r : runs) {
        if (r.start + r.length > leaf_len) throw RecordError("mask run beyond its leaf");
        for (uint64_t i = r.start; i < r.start + r.length; ++i) out[1 + i / 8] |= static_cast<uint8_t>(0x80 >> (i % 8));
    }
    return out;
}

std::vector<Run> parse_mask_record(const Bytes& rec, std::optional<uint64_t> leaf_len) {
    std::vector<Run> out;
    if (!rec.empty() && rec[0] == MASK_BITMAP) {
        const uint64_t nbits_bytes = rec.size() - 1;
        uint64_t L;
        if (!leaf_len) {
            if (nbits_bytes == 0) throw RecordError("empty mask bitmap");
            L = 8 * nbits_bytes;
        } else {
            L = *leaf_len;
            if (nbits_bytes != ceil8(L)) throw RecordError("a mask bitmap has one bit per symbol of its leaf");
        }
        auto bit = [&](uint64_t i) { return (rec[1 + i / 8] >> (7 - i % 8)) & 1; };
        for (uint64_t i = L; i < 8 * nbits_bytes; ++i)
            if (bit(i)) throw RecordError("mask bitmap padding bits must be zero");
        uint64_t i = 0;
        while (i < L) {
            if (!bit(i)) {
                ++i;
                continue;
            }
            uint64_t j = i;
            while (j < L && bit(j)) ++j;
            out.push_back({i, j - i});
            i = j;
        }
        if (4 * out.size() <= 1 + nbits_bytes) throw RecordError("non-canonical mask record: a run list is required here");
        return out;
    }
    if (rec.size() % 4) throw RecordError("mask records are (offset:u16 | length:u16) pairs or a 0xFF bitmap");
    uint64_t end = 0;
    bool any = false;
    for (size_t i = 0; i < rec.size(); i += 4) {
        const uint64_t off = rd_be(rec.data() + i, 2), ln = rd_be(rec.data() + i + 2, 2);
        if (ln == 0 || (any && off <= end))
            throw RecordError("mask runs must be ascending, disjoint, non-adjacent and non-empty");
        out.push_back({off, ln});
        end = off + ln;
        any = true;
    }
    if (leaf_len) {
        if (any && end > *leaf_len) throw RecordError("mask run beyond its leaf");
        if (rec.size() > 1 + ceil8(*leaf_len)) throw RecordError("non-canonical mask record: a bitmap is required here");
    }
    return out;
}

std::vector<Bytes> mask_track(const std::vector<uint64_t>& cuts, const std::vector<Run>& runs, uint64_t start) {
    std::vector<Bytes> out;
    size_t ri = 0;
    uint64_t s = start;
    for (uint64_t c : cuts) {
        while (ri < runs.size() && runs[ri].start + runs[ri].length <= s) ++ri;
        std::vector<Run> inside;
        for (size_t k = ri; k < runs.size() && runs[k].start < c; ++k) {
            const uint64_t a = std::max(runs[k].start, s), b = std::min(runs[k].start + runs[k].length, c);
            if (a < b) inside.push_back({a - s, b - a});
        }
        out.push_back(mask_record(inside, c - s));
        s = c;
    }
    return out;
}

std::vector<Run> mask_track_runs(const std::vector<uint64_t>& cuts, const std::vector<Bytes>& records, uint64_t start) {
    if (cuts.size() != records.size()) throw RecordError("a leaf-aligned layer has one record per leaf");
    std::vector<Run> runs;
    uint64_t s = start;
    for (size_t j = 0; j < cuts.size(); ++j) {
        for (const Run& r : parse_mask_record(records[j], cuts[j] - s)) {
            const uint64_t a = s + r.start;
            if (!runs.empty() && runs.back().start + runs.back().length == a) runs.back().length += r.length;
            else runs.push_back({a, r.length});
        }
        s = cuts[j];
    }
    return runs;
}

std::vector<Run> merge_runs(std::vector<Run> runs) {
    runs.erase(std::remove_if(runs.begin(), runs.end(), [](const Run& r) { return r.length == 0; }), runs.end());
    std::sort(runs.begin(), runs.end(),
              [](const Run& a, const Run& b) { return a.start != b.start ? a.start < b.start : a.length < b.length; });
    std::vector<Run> out;
    for (const Run& r : runs) {
        if (!out.empty() && r.start <= out.back().start + out.back().length)
            out.back().length = std::max(out.back().length, r.start + r.length - out.back().start);
        else
            out.push_back(r);
    }
    return out;
}

// ============================================================================ deltas (§8)
std::vector<Edit> canonicalize(std::vector<Edit> edits, std::optional<uint64_t> base_len) {
    edits.erase(std::remove_if(edits.begin(), edits.end(), [](const Edit& e) { return e.del == 0 && e.ins.empty(); }),
                edits.end());
    std::stable_sort(edits.begin(), edits.end(),
                     [](const Edit& a, const Edit& b) { return a.pos != b.pos ? a.pos < b.pos : a.del < b.del; });
    std::vector<Edit> out;
    for (Edit& e : edits) {
        if (base_len && (e.del > *base_len || e.pos > *base_len - e.del)) throw DeltaError("edit out of range");
        // sorted by pos, so e.pos >= out.back().pos: compare offsets to avoid overflow
        if (!out.empty() && e.pos - out.back().pos <= out.back().del) {
            Edit& p = out.back();
            if (e.pos - p.pos < p.del)
                throw DeltaError("overlapping edits at " + std::to_string(p.pos) + " and " + std::to_string(e.pos));
            p.del += e.del;                                     // adjacent: merge
            p.ins.insert(p.ins.end(), e.ins.begin(), e.ins.end());
        } else {
            out.push_back(std::move(e));
        }
    }
    return out;
}

Bytes apply_edits(const Bytes& base, const std::vector<Edit>& edits) {
    const std::vector<Edit> es = canonicalize(edits, base.size());
    Bytes out;
    uint64_t last = 0, grow = 0;
    for (const Edit& e : es) grow += e.ins.size();
    out.reserve(base.size() + grow);
    for (const Edit& e : es) {
        out.insert(out.end(), base.begin() + static_cast<std::ptrdiff_t>(last), base.begin() + static_cast<std::ptrdiff_t>(e.pos));
        out.insert(out.end(), e.ins.begin(), e.ins.end());
        last = e.pos + e.del;
    }
    out.insert(out.end(), base.begin() + static_cast<std::ptrdiff_t>(last), base.end());
    return out;
}

namespace {
// Start of the run of code c that ends at pos (pos itself if base[pos-1] != c), not before lo.
uint64_t run_start(const Bytes& base, uint64_t pos, uint8_t c, uint64_t lo) {
    while (pos > lo && base[pos - 1] == c) --pos;
    return pos;
}
}  // namespace

Edit normalize_edit(const Bytes& base, const Edit& e, uint64_t lo) {
    if (e.del > base.size() || e.pos > base.size() - e.del) throw DeltaError("edit out of range");
    // ref = base[rb:re], alt = ins[ab:ae]
    uint64_t rb = e.pos, re = e.pos + e.del, ab = 0, ae = e.ins.size();
    uint64_t pos = e.pos;
    while (re > rb && ae > ab && base[re - 1] == e.ins[ae - 1]) {
        --re;
        --ae;
    }
    while (re > rb && ae > ab && base[rb] == e.ins[ab]) {
        ++rb;
        ++ab;
        ++pos;
    }
    Bytes alt(e.ins.begin() + static_cast<std::ptrdiff_t>(ab), e.ins.begin() + static_cast<std::ptrdiff_t>(ae));
    const uint64_t d = re - rb;
    if (d == 0 && !alt.empty()) {                           // insertion
        if (std::all_of(alt.begin(), alt.end(), [&](uint8_t x) { return x == alt[0]; })) {
            if (pos > lo) pos = run_start(base, pos, alt[0], lo);    // a homopolymer: jump to the run's start
        } else {
            while (pos > lo && base[pos - 1] == alt.back()) {        // rotate left
                alt.pop_back();
                alt.insert(alt.begin(), base[pos - 1]);
                --pos;
            }
        }
    } else if (d > 0 && alt.empty()) {                      // deletion
        const uint8_t c0 = base[rb];
        if (std::all_of(base.begin() + static_cast<std::ptrdiff_t>(rb), base.begin() + static_cast<std::ptrdiff_t>(re),
                        [&](uint8_t x) { return x == c0; })) {
            if (pos > lo) pos = run_start(base, pos, c0, lo);
        } else {
            while (pos > lo && base[pos - 1] == base[pos + d - 1]) --pos;
        }
    }
    Edit out;
    out.pos = pos;
    out.del = d;
    out.ins = std::move(alt);
    return out;
}

std::vector<Edit> normalize_edits(const Bytes& base, const std::vector<Edit>& edits) {
    std::vector<Edit> out;
    for (const Edit& e : canonicalize(edits, base.size())) {
        const uint64_t lo = out.empty() ? 0 : out.back().pos + out.back().del + 1;
        Edit n = normalize_edit(base, e, std::min(lo, e.pos));
        if (n.del || !n.ins.empty()) out.push_back(std::move(n));
    }
    return canonicalize(out, base.size());
}

Bytes uvarint(uint64_t x) {
    Bytes out;
    for (;;) {
        const uint8_t b = x & 0x7F;
        x >>= 7;
        if (x) {
            out.push_back(b | 0x80);
        } else {
            out.push_back(b);
            return out;
        }
    }
}

uint64_t read_uvarint(const uint8_t* p, size_t n, size_t& i) {
    uint64_t v = 0;
    for (unsigned k = 0; k < 10; ++k) {
        if (i + k >= n) throw DeltaError("truncated varint");
        const uint8_t c = p[i + k];
        v |= static_cast<uint64_t>(c & 0x7F) << (7 * k);   // the tenth byte keeps only bit 63 here
        if (c < 0x80) {
            if (k > 0 && c == 0) throw DeltaError("non-minimal varint");
            // bit 64 or above; checked where the reference checks it, so that a tenth byte with its
            // continuation bit set is "varint too long" whatever its other bits
            if (k == 9 && c > 1) throw DeltaError("varint out of range");
            i += k + 1;
            return v;
        }
    }
    throw DeltaError("varint too long");
}

uint64_t zigzag(int64_t s) {
    return s >= 0 ? static_cast<uint64_t>(s) << 1 : (static_cast<uint64_t>(-(s + 1)) << 1) + 1;
}

int64_t unzigzag(uint64_t v) {
    return (v & 1) ? -static_cast<int64_t>(v >> 1) - 1 : static_cast<int64_t>(v >> 1);
}

Bytes encode_delta_record(uint64_t pos, uint64_t del, int64_t shift, uint8_t tag, const Bytes& payload) {
    if (pos >= (1ULL << 40)) throw DeltaError("position out of range");
    Bytes out;
    for (int s = 32; s >= 0; s -= 8) out.push_back(static_cast<uint8_t>(pos >> s));
    Bytes a = uvarint(del), b = uvarint(zigzag(shift));
    out.insert(out.end(), a.begin(), a.end());
    out.insert(out.end(), b.begin(), b.end());
    out.push_back(tag);
    out.insert(out.end(), payload.begin(), payload.end());
    return out;
}

namespace {
void check_codes(const Bytes& ins, Family f) {
    const uint8_t lo = f == Family::Byte ? 33 : 0, hi = f == Family::Nuc ? 15 : f == Family::Aa ? 27 : 126;
    for (uint8_t c : ins)
        if (c < lo || c > hi) throw DeltaError("inserted code outside the alphabet");
}
}  // namespace

DeltaRecord decode_delta_record(const Bytes& r, std::optional<Family> family, const SeqResolver& resolve) {
    if (r.size() < 8) throw DeltaError("short delta record");
    DeltaRecord d;
    d.pos = rd_be(r.data(), 5);
    size_t i = 5;
    d.del = read_uvarint(r.data(), r.size(), i);
    d.shift = unzigzag(read_uvarint(r.data(), r.size(), i));
    if (i >= r.size()) throw DeltaError("missing tag");
    d.tag = r[i];
    Bytes body(r.begin() + static_cast<std::ptrdiff_t>(i) + 1, r.end());
    if (d.tag <= RAW_MAX) {
        if (body.size() != d.tag) throw DeltaError("raw insertion length");
        if (family) check_codes(body, *family);
        d.ins = std::move(body);
    } else if (d.tag == TAG_INS_LEAF) {
        Family f;
        try {
            f = decode_leaf(body, d.ins);
        } catch (const LeafError& e) {
            throw DeltaError(std::string("non-canonical insertion leaf: ") + e.what());
        }
        if (!(d.ins.size() > RAW_MAX && d.ins.size() <= LEAF_MAX) || (family && f != *family))
            throw DeltaError("insertion leaf length or family");
    } else if (d.tag == TAG_INS_REF) {
        if (body.size() != 32) throw DeltaError("bad by-reference record");
        if (!resolve) throw DeltaError("by-reference insertion needs a resolver");
        std::pair<Family, Bytes> got = resolve(hash_at(body.data()));
        if (family && got.first != *family) throw DeltaError("by-reference insertion of another family");
        if (got.second.size() <= LEAF_MAX) throw DeltaError("by-reference insertion must be longer than 4000 codes");
        d.ins = std::move(got.second);
    } else {
        throw DeltaError("unknown insertion tag");
    }
    return d;
}

std::vector<Bytes> to_records(const std::vector<Edit>& edits, Family family, const ByRef& by_ref) {
    std::vector<Bytes> recs;
    int64_t shift = 0;
    for (const Edit& e : canonicalize(edits)) {
        const size_t n = e.ins.size();
        if (n <= RAW_MAX) {
            recs.push_back(encode_delta_record(e.pos, e.del, shift, static_cast<uint8_t>(n), e.ins));
        } else if (n <= LEAF_MAX) {
            recs.push_back(encode_delta_record(e.pos, e.del, shift, TAG_INS_LEAF, encode_leaf(family, e.ins)));
        } else {
            if (!by_ref) throw DeltaError("insertion longer than 4000 codes: register it and pass by_ref");
            const Hash h = by_ref(e.ins);
            recs.push_back(encode_delta_record(e.pos, e.del, shift, TAG_INS_REF, Bytes(h.begin(), h.end())));
        }
        shift += static_cast<int64_t>(n) - static_cast<int64_t>(e.del);
    }
    return recs;
}

std::vector<Edit> from_records(const std::vector<Bytes>& records, std::optional<Family> family, const SeqResolver& resolve) {
    std::vector<Edit> out;
    int64_t shift = 0;
    for (const Bytes& r : records) {
        DeltaRecord d = decode_delta_record(r, family, resolve);
        if (d.shift != shift) throw DeltaError("inconsistent shift_before");
        shift += static_cast<int64_t>(d.ins.size()) - static_cast<int64_t>(d.del);
        Edit e;
        e.pos = d.pos;
        e.del = d.del;
        e.ins = std::move(d.ins);
        out.push_back(std::move(e));
    }
    if (canonicalize(out) != out) throw DeltaError("delta records are not canonical");
    return out;
}

RTree build_delta(const std::vector<Edit>& edits, Family family, const ByRef& by_ref) {
    return build_rtree(KIND_DELTA, to_records(edits, family, by_ref));
}

// ---------------------------------------------------------------------------- liftover (§10.3)
Lifter::Lifter(const std::vector<Edit>& edits) : edits_(canonicalize(edits)) {
    shift_.push_back(0);
    for (const Edit& e : edits_) {
        starts_.push_back(e.pos);
        shift_.push_back(shift_.back() + static_cast<int64_t>(e.ins.size()) - static_cast<int64_t>(e.del));
    }
}

std::optional<int64_t> Lifter::point(uint64_t x) const {
    const size_t k = static_cast<size_t>(std::upper_bound(starts_.begin(), starts_.end(), x) - starts_.begin());
    if (k && x < edits_[k - 1].pos + edits_[k - 1].del) return std::nullopt;
    return static_cast<int64_t>(x) + shift_[k];
}

std::vector<size_t> Lifter::touching(uint64_t start, uint64_t end) const {
    const size_t lo = static_cast<size_t>(std::lower_bound(starts_.begin(), starts_.end(), start) - starts_.begin());
    const size_t hi = static_cast<size_t>(std::lower_bound(starts_.begin(), starts_.end(), end) - starts_.begin());
    std::vector<size_t> out;
    if (lo > 0 && edits_[lo - 1].pos + edits_[lo - 1].del > start) out.push_back(lo - 1);
    for (size_t i = lo; i < hi; ++i)
        if (!(edits_[i].pos == start && edits_[i].del == 0)) out.push_back(i);
    return out;
}

int64_t Lifter::left(uint64_t x) const {
    const size_t k = static_cast<size_t>(std::upper_bound(starts_.begin(), starts_.end(), x) - starts_.begin());
    if (k && edits_[k - 1].pos < x && x < edits_[k - 1].pos + edits_[k - 1].del)
        return static_cast<int64_t>(edits_[k - 1].pos) + shift_[k - 1];        // inside an edit: include it
    const size_t kk = static_cast<size_t>(std::lower_bound(starts_.begin(), starts_.end(), x) - starts_.begin());
    int64_t y = static_cast<int64_t>(x) + shift_[kk];
    if (kk < edits_.size() && edits_[kk].pos == x && edits_[kk].del == 0)
        y += static_cast<int64_t>(edits_[kk].ins.size());                      // boundary insertion: exclude
    return y;
}

int64_t Lifter::right(uint64_t x) const {
    const size_t k = static_cast<size_t>(std::upper_bound(starts_.begin(), starts_.end(), x) - starts_.begin());
    if (k && edits_[k - 1].pos < x && x < edits_[k - 1].pos + edits_[k - 1].del) {
        const Edit& e = edits_[k - 1];
        return static_cast<int64_t>(e.pos) + shift_[k - 1] + static_cast<int64_t>(e.ins.size());
    }
    const size_t kk = static_cast<size_t>(std::lower_bound(starts_.begin(), starts_.end(), x) - starts_.begin());
    return static_cast<int64_t>(x) + shift_[kk];
}

std::optional<std::pair<int64_t, int64_t>> Lifter::interval(uint64_t start, uint64_t end, bool strict) const {
    if (end <= start || (strict && !touching(start, end).empty())) return std::nullopt;
    const int64_t ns = left(start), ne = right(end);
    if (ne > ns) return std::make_pair(ns, ne);
    return std::nullopt;
}

// ---------------------------------------------------------------------------- three-way merge (§10.2)
bool interacts(const Edit& x, const Edit& y) {
    const uint64_t xs = x.pos, xe = x.pos + x.del, ys = y.pos, ye = y.pos + y.del;
    if (x.del && y.del && xs < ye && ys < xe) return true;                   // overlapping replaced spans
    if ((!x.del && ys < xs && xs < ye) || (!y.del && xs < ys && ys < xe)) return true;   // insertion inside
    return !x.ins.empty() && !y.ins.empty() && std::max(xs, ys) <= std::min(xe, ye);    // touching, both insert
}

MergeResult merge3(const Bytes& base, const std::vector<Edit>& ours, const std::vector<Edit>& theirs, Prefer prefer) {
    struct It {
        Edit e;
        int side;
    };
    std::vector<It> items;
    for (Edit& e : canonicalize(ours, base.size())) items.push_back({std::move(e), 0});
    for (Edit& e : canonicalize(theirs, base.size())) items.push_back({std::move(e), 1});
    std::stable_sort(items.begin(), items.end(), [](const It& a, const It& b) {
        if (a.e.pos != b.e.pos) return a.e.pos < b.e.pos;
        if (a.e.pos + a.e.del != b.e.pos + b.e.del) return a.e.pos + a.e.del < b.e.pos + b.e.del;
        return a.side < b.side;
    });
    std::vector<size_t> parent(items.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    for (size_t i = 0; i < items.size(); ++i) {
        const uint64_t end_i = items[i].e.pos + items[i].e.del;
        for (size_t j = i + 1; j < items.size() && items[j].e.pos <= end_i; ++j)
            if (items[j].side != items[i].side && interacts(items[i].e, items[j].e)) parent[find(j)] = find(i);
    }
    // clusters in order of first appearance (a Python dict), then sorted by their first member
    std::vector<size_t> roots;
    std::vector<std::vector<size_t>> members_of;
    std::unordered_map<size_t, size_t> slot;
    for (size_t i = 0; i < items.size(); ++i) {
        const size_t r = find(i);
        auto it = slot.find(r);
        if (it == slot.end()) {
            slot[r] = members_of.size();
            members_of.push_back({i});
        } else {
            members_of[it->second].push_back(i);
        }
    }
    std::stable_sort(members_of.begin(), members_of.end(), [&](const std::vector<size_t>& a, const std::vector<size_t>& b) {
        const Edit& x = items[a[0]].e;
        const Edit& y = items[b[0]].e;
        return x.pos != y.pos ? x.pos < y.pos : x.del < y.del;
    });
    MergeResult res;
    std::vector<Edit> result;
    for (const auto& ms : members_of) {
        bool side0 = false, side1 = false;
        for (size_t i : ms) (items[i].side ? side1 : side0) = true;
        if (!(side0 && side1)) {
            for (size_t i : ms) result.push_back(items[i].e);
            continue;
        }
        uint64_t S = UINT64_MAX, E = 0;
        for (size_t i : ms) {
            S = std::min(S, items[i].e.pos);
            E = std::max(E, items[i].e.pos + items[i].e.del);
        }
        const Bytes base_r(base.begin() + static_cast<std::ptrdiff_t>(S), base.begin() + static_cast<std::ptrdiff_t>(E));
        std::vector<Edit> mine, other, mine_r, other_r;
        for (size_t i : ms) {
            Edit shifted = items[i].e;
            shifted.pos -= S;
            (items[i].side ? other : mine).push_back(items[i].e);
            (items[i].side ? other_r : mine_r).push_back(std::move(shifted));
        }
        const Bytes o_r = apply_edits(base_r, mine_r), t_r = apply_edits(base_r, other_r);
        if (o_r == t_r) {
            result.insert(result.end(), mine.begin(), mine.end());
            continue;
        }
        if (base_r.size() == o_r.size() && o_r.size() == t_r.size()) {
            Bytes merged = base_r;
            std::vector<uint64_t> bad;
            for (size_t k = 0; k < base_r.size(); ++k) {
                const uint8_t b_ = base_r[k], o_ = o_r[k], t_ = t_r[k];
                if (o_ == t_ || t_ == b_) {
                    merged[k] = o_;
                } else if (o_ == b_) {
                    merged[k] = t_;
                } else {
                    bad.push_back(k);
                    merged[k] = prefer != Prefer::Theirs ? o_ : t_;
                }
            }
            if (!bad.empty() && prefer == Prefer::None) {
                MergeConflict c{S, E, base_r, o_r, t_r, {}};
                for (uint64_t k : bad) c.positions.push_back(S + k);
                res.conflicts.push_back(std::move(c));
                continue;
            }
            for (size_t k = 0; k < base_r.size(); ++k)
                if (merged[k] != base_r[k]) result.push_back(Edit{S + k, 1, Bytes{merged[k]}});
            continue;
        }
        if (prefer == Prefer::Ours) {
            result.insert(result.end(), mine.begin(), mine.end());
        } else if (prefer == Prefer::Theirs) {
            result.insert(result.end(), other.begin(), other.end());
        } else {
            res.conflicts.push_back(MergeConflict{S, E, base_r, o_r, t_r, {}});
        }
    }
    if (!res.conflicts.empty()) return res;
    res.ok = true;
    res.merged = canonicalize(result, base.size());
    return res;
}

// ============================================================================ derivations (§9)
const char* op_name(int op) {
    switch (op) {
        case OP_SLICE: return "slice";
        case OP_CONCAT: return "concat";
        case OP_REVCOMP: return "revcomp";
        case OP_TRANSLATE: return "translate";
        case OP_APPLY: return "apply";
        case OP_CONVERT: return "convert";
        default: throw Error("unknown op " + std::to_string(op));
    }
}

int op_from_name(const std::string& name) {
    for (int op = OP_SLICE; op <= OP_CONVERT; ++op)
        if (name == op_name(op)) return op;
    throw Error("unknown op '" + name + "'");
}

Hash receipt_id(int op, const std::vector<Hash>& inputs, const Bytes& params, const Hash& output) {
    if (op < 0 || op > 255 || inputs.size() > 255) throw Error("receipt header out of range");
    Keccak256 k;
    k.byte(D_DERIV).byte(static_cast<uint8_t>(op)).byte(static_cast<uint8_t>(inputs.size()));
    for (const Hash& h : inputs) k.update(h);
    k.update(keccak256(params)).update(output);
    return k.digest();
}

namespace {
// NCBI table 1 over codons in TCAG order; table 11 has the same amino acids.
const char AA1[] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
inline int tcag_index(uint8_t bit) { return bit == 8 ? 0 : bit == 2 ? 1 : bit == 1 ? 2 : 3; }
uint8_t aa_code(char ch) {
    static const char* letters = "-ACDEFGHIKLMNPQRSTVWYBZJUOX*";
    return static_cast<uint8_t>(std::strchr(letters, ch) - letters);
}
}  // namespace

uint8_t translate_codon(uint8_t c1, uint8_t c2, uint8_t c3) {
    static const uint8_t X = aa_code('X');
    if (c1 == 0 || c2 == 0 || c3 == 0) return X;
    int found = -1;
    for (uint8_t a = 1; a <= 8; a <<= 1) {
        if (!(c1 & a)) continue;
        for (uint8_t b = 1; b <= 8; b <<= 1) {
            if (!(c2 & b)) continue;
            for (uint8_t c = 1; c <= 8; c <<= 1) {
                if (!(c3 & c)) continue;
                const int aa = aa_code(AA1[16 * tcag_index(a) + 4 * tcag_index(b) + tcag_index(c)]);
                if (found >= 0 && found != aa) return X;
                found = aa;
            }
        }
    }
    return found >= 0 ? static_cast<uint8_t>(found) : X;
}

Bytes translate(const Bytes& codes, unsigned frame, unsigned table, bool to_stop) {
    if (table != 1 && table != 11) throw Error("supported genetic codes: 1, 11");
    static const uint8_t STOP = aa_code('*');
    Bytes out;
    for (size_t i = frame; i + 2 < codes.size(); i += 3) {
        const uint8_t aa = translate_codon(codes[i], codes[i + 1], codes[i + 2]);
        if (to_stop && aa == STOP) break;
        out.push_back(aa);
    }
    return out;
}

Bytes revcomp(const Bytes& codes) {
    Bytes out(codes.rbegin(), codes.rend());
    for (uint8_t& c : out) {
        if (c > 15) throw Error("revcomp of a non-nucleotide code");
        c = complement_code(c);
    }
    return out;
}

Bytes slice_params(uint64_t start, uint64_t end) {
    Bytes p;
    put_u64(p, start);
    put_u64(p, end);
    return p;
}

Bytes translate_params(unsigned frame, unsigned table, bool to_stop) {
    if (frame > 255 || table > 255) throw Error("translate parameters out of range");
    return Bytes{static_cast<uint8_t>(frame), static_cast<uint8_t>(table), static_cast<uint8_t>(to_stop ? 1 : 0)};
}

SeqValue run_op(int op, const std::vector<SeqValue>& inputs, const Bytes& params, const DeltaResolver& resolve_delta) {
    // The checks of gl1seq.derive.run (and GsqOps.output_length_ok), in its order and words: exact
    // parameter lengths, one input except for CONCAT, TRANSLATE frames 0..2, tables 1 and 11 and
    // to_stop 0 or 1, CONVERT between DNA and RNA only.
    size_t want;
    switch (op) {
        case OP_SLICE: want = 16; break;
        case OP_CONCAT: case OP_REVCOMP: want = 0; break;
        case OP_TRANSLATE: want = 3; break;
        case OP_APPLY: want = 32; break;
        case OP_CONVERT: want = 1; break;
        default: throw Error("unknown op");
    }
    const std::string name = op_name(op);
    if (params.size() != want)
        throw Error(name + " takes " + std::to_string(want) + " parameter bytes, not " + std::to_string(params.size()));
    if (inputs.empty() || (op != OP_CONCAT && inputs.size() != 1))
        throw Error(name + " takes " + (op == OP_CONCAT ? "one or more inputs" : "one input"));
    const SeqValue& x = inputs[0];
    switch (op) {
        case OP_SLICE: {
            const uint64_t s = rd_be(params.data(), 8), e = rd_be(params.data() + 8, 8);
            if (!(s <= e && e <= x.codes.size())) throw Error("slice out of range");
            return SeqValue{x.profile, Bytes(x.codes.begin() + static_cast<std::ptrdiff_t>(s),
                                             x.codes.begin() + static_cast<std::ptrdiff_t>(e))};
        }
        case OP_CONCAT: {
            SeqValue out{x.profile, {}};
            for (const SeqValue& y : inputs)
                if (y.profile != out.profile) throw Error("concat needs one profile");
            for (const SeqValue& y : inputs) out.codes.insert(out.codes.end(), y.codes.begin(), y.codes.end());
            return out;
        }
        case OP_REVCOMP:
            if (family_of(x.profile) != Family::Nuc) throw Error("revcomp needs a nucleotide profile");
            return SeqValue{x.profile, revcomp(x.codes)};
        case OP_TRANSLATE:
            if (family_of(x.profile) != Family::Nuc) throw Error("translate needs a nucleotide profile");
            if (params[0] > 2) throw Error("translate frames are 0, 1 and 2");
            if (params[2] > 1) throw Error("translate to_stop is 0 or 1");   // one receipt id per derivation
            return SeqValue{PROTEIN, translate(x.codes, params[0], params[1], params[2] == 1)};
        case OP_APPLY: {
            if (!resolve_delta) throw Error("apply needs a delta resolver");
            std::vector<Edit> edits = resolve_delta(hash_at(params.data()), family_of(x.profile));
            return SeqValue{x.profile, apply_edits(x.codes, edits)};
        }
        default: {                                       // OP_CONVERT
            const int to = params[0];
            if (!((x.profile == DNA && to == RNA) || (x.profile == RNA && to == DNA)))
                throw Error("convert turns DNA into RNA or RNA into DNA");
            return SeqValue{to, x.codes};
        }
    }
}

// ============================================================================ version control (§10.1)
namespace {
// Well-formed UTF-8 of Unicode scalar values: no overlong form, no surrogate (U+D800..U+DFFF, which
// is also how json::parse keeps an unpaired \u escape), nothing above U+10FFFF, no truncation.
bool scalar_utf8(const std::string& s) {
    size_t i = 0;
    while (i < s.size()) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        if (c < 0x80) {
            ++i;
            continue;
        }
        size_t len;
        uint32_t cp, lo;
        if ((c & 0xE0) == 0xC0) { len = 2; cp = c & 0x1Fu; lo = 0x80; }
        else if ((c & 0xF0) == 0xE0) { len = 3; cp = c & 0x0Fu; lo = 0x800; }
        else if ((c & 0xF8) == 0xF0) { len = 4; cp = c & 0x07u; lo = 0x10000; }
        else return false;
        if (i + len > s.size()) return false;
        for (size_t k = 1; k < len; ++k) {
            const unsigned char d = static_cast<unsigned char>(s[i + k]);
            if ((d & 0xC0) != 0x80) return false;
            cp = (cp << 6) | (d & 0x3Fu);
        }
        if (cp < lo || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) return false;
        i += len;
    }
    return true;
}

constexpr int MAX_META_DEPTH = 32;   // arrays and objects nested at most this deep ([[]] is two deep)

void check_canonical(const json::Value& v, int depth) {
    using T = json::Value::Type;
    if ((v.type == T::Array || v.type == T::Object) && depth >= MAX_META_DEPTH)
        throw Error("metadata nests arrays and objects at most 32 deep");
    switch (v.type) {
        case T::Float: throw Error("metadata numbers must be integers");
        case T::Int: {
            // within +-(2^53 - 1): at most 16 digits, then compare (JSON has no leading zeros)
            const std::string digits = v.text[0] == '-' ? v.text.substr(1) : v.text;
            if (digits.size() > 16 || std::stoull(digits) > 9007199254740991ULL)
                throw Error("metadata integers must lie within +-(2^53 - 1)");
            break;
        }
        case T::String:
            if (!scalar_utf8(v.text)) throw Error("metadata strings must hold Unicode scalar values (valid UTF-8, no surrogates)");
            break;
        case T::Array:
            for (const auto& x : v.arr) check_canonical(x, depth + 1);
            break;
        case T::Object:
            for (const auto& kv : v.obj) {
                for (char c : kv.first)
                    if (static_cast<unsigned char>(c) >= 0x80) throw Error("metadata keys must be ASCII");
                check_canonical(kv.second, depth + 1);
            }
            break;
        default: break;
    }
}
}  // namespace

std::string canonical_json(const json::Value& v) {
    check_canonical(v, 0);
    return json::dumps(v, true, ",", ":");
}

json::Value parse_metadata_json(const std::string& text) {
    if (text.size() >= 3 && static_cast<unsigned char>(text[0]) == 0xEF && static_cast<unsigned char>(text[1]) == 0xBB &&
        static_cast<unsigned char>(text[2]) == 0xBF)
        throw Error("metadata text must not start with a byte-order mark");
    if (!scalar_utf8(text)) throw Error("metadata text must be UTF-8 (Unicode scalar values only)");
    json::ParseOptions o;
    o.max_depth = MAX_META_DEPTH;
    o.unique_keys = true;
    o.integers_only = true;
    json::Value v = json::parse(text, o);
    check_canonical(v, 0);       // integers in range, no unpaired surrogate escapes, ASCII keys
    return v;
}

Hash meta_digest(const json::Value& v) {
    const std::string c = canonical_json(v);
    Keccak256 k;
    k.byte(D_META).update(c.data(), c.size());
    return k.digest();
}

Hash commit_id(const Hash& tree, const std::vector<Hash>& parents, const Address& author, uint64_t time, const Hash& meta) {
    if (parents.size() > 8) throw Error("a commit has at most 8 parents");
    Hash pd{};
    for (const Hash& p : parents) {
        Keccak256 k;
        k.update(pd).update(p);
        pd = k.digest();
    }
    Keccak256 k;
    k.byte(D_COMMIT).update(tree).byte(static_cast<uint8_t>(parents.size())).update(pd).update(author.data(), author.size());
    uint8_t t[8];
    for (int i = 0; i < 8; ++i) t[i] = static_cast<uint8_t>(time >> (56 - 8 * i));
    k.update(t, 8).update(meta);
    return k.digest();
}

Hash view_id(const Hash& seq, const std::vector<std::pair<int, Hash>>& layers) {
    if (layers.size() > 255) throw Error("too many layers");
    Keccak256 k;
    k.byte(D_VIEW).update(seq).byte(static_cast<uint8_t>(layers.size()));
    for (const auto& l : layers) {
        if (l.first < 0 || l.first > 255) throw Error("layer kind out of range");
        k.byte(static_cast<uint8_t>(l.first)).update(l.second);
    }
    return k.digest();
}

// ============================================================================ aliases (§11)
std::optional<std::string> refget_text(const Bytes& codes, int profile) {
    std::string txt = render(codes, profile);
    // SPEC §11 and GsqAlias: every symbol must render as a letter A-Z. (gl1seq.interop uses
    // bytes.isalpha(), which also admits a-z: it differs only for TEXT sequences with lowercase.)
    for (char c : txt)
        if (c < 'A' || c > 'Z') return std::nullopt;
    return txt;
}

std::string sha512t24u(const void* data, size_t n) {
    const auto d = sha512(data, n);
    return base64url_nopad(d.data(), 24);
}

std::optional<std::string> refget_id(const Bytes& codes, int profile) {
    auto t = refget_text(codes, profile);
    if (!t) return std::nullopt;
    return "SQ." + sha512t24u(t->data(), t->size());
}

std::optional<std::string> md5_id(const Bytes& codes, int profile) {
    auto t = refget_text(codes, profile);
    if (!t) return std::nullopt;
    const auto d = md5(t->data(), t->size());
    return hex(d.data(), d.size(), false);
}

std::string cid_raw_keccak(const Bytes& preimage) {
    Bytes b{0x01, 0x55, 0x1B, 0x20};
    const Hash h = keccak256(preimage);
    b.insert(b.end(), h.begin(), h.end());
    return "b" + base32_lower_nopad(b.data(), b.size());
}

}  // namespace gsq
