// gl1-seq v3 (GSQ) -- independent C++17 port of the normative core.
//
// Section numbers refer to SPEC.md. Every function reproduces the Python reference (gl1seq/)
// byte for byte; tools/gsq_test.cpp checks this against tests/vectors/*.json.
// Standard library only. All errors are reported by throwing gsq::Error (or a subclass).
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace gsq {

using Bytes = std::vector<uint8_t>;
using Hash = std::array<uint8_t, 32>;
using Address = std::array<uint8_t, 20>;

// ============================================================================ errors
struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct NormalizationError : Error { using Error::Error; };
struct LeafError : Error { using Error::Error; };
struct TreeError : Error { using Error::Error; };
struct ProofError : Error { using Error::Error; };
struct RecordError : Error { using Error::Error; };
struct DeltaError : Error { using Error::Error; };
struct JsonError : Error { using Error::Error; };

// ============================================================================ minimal JSON
// Enough JSON for the conformance vectors, range proofs and canonical metadata (§10.1).
// Integers keep their decimal text, so values of any size survive a round trip.
namespace json {

struct Value {
    enum class Type { Null, Bool, Int, Float, String, Array, Object };
    Type type = Type::Null;
    bool b = false;
    std::string text;                                   // Int/Float: number text; String: UTF-8
    std::vector<Value> arr;
    std::vector<std::pair<std::string, Value>> obj;     // insertion order kept

    bool is_null() const { return type == Type::Null; }
    bool is_bool() const { return type == Type::Bool; }
    bool is_int() const { return type == Type::Int; }
    bool is_string() const { return type == Type::String; }
    bool is_array() const { return type == Type::Array; }
    bool is_object() const { return type == Type::Object; }

    const Value* find(const std::string& key) const;    // nullptr if absent (or not an object)
    const Value& at(const std::string& key) const;      // throws JsonError if absent
    const Value& operator[](const std::string& key) const { return at(key); }
    const Value& operator[](size_t i) const;
    size_t size() const;

    bool as_bool() const;
    uint64_t as_u64() const;                             // throws unless an integer in range
    int64_t as_i64() const;
    const std::string& as_str() const;

    static Value null();
    static Value boolean(bool v);
    static Value integer(int64_t v);
    static Value uinteger(uint64_t v);
    static Value string(std::string s);
    static Value array();
    static Value object();
    Value& push(Value v);                                // arrays
    Value& set(const std::string& key, Value v);         // objects: replace or append

    bool operator==(const Value& o) const;               // order-sensitive deep equality
    bool operator!=(const Value& o) const { return !(*this == o); }
};

struct ParseOptions {
    int max_depth = 1000;          // arrays and objects nested at most this deep ([[]] is two deep)
    bool unique_keys = false;      // refuse a key repeated within one object (otherwise the last wins)
    bool integers_only = false;    // refuse numbers written with a fraction or an exponent
};
// Strict RFC 8259 (no NaN, comments, trailing commas, raw control characters, leading zeros).
Value parse(const std::string& text, const ParseOptions& opt = ParseOptions());
// Python json.dumps(v, ensure_ascii=True, sort_keys=..., separators=(item_sep, key_sep)).
std::string dumps(const Value& v, bool sort_keys = false, const char* item_sep = ", ",
                  const char* key_sep = ": ");

}  // namespace json

// ============================================================================ hashing (§1)
constexpr int SPEC_VERSION = 3;
enum Domain : uint8_t {
    D_LEAF = 0x00, D_NODE = 0x01, D_SEQ = 0x02, D_RTREE = 0x03, D_VIEW = 0x04,
    D_DERIV = 0x05, D_COMMIT = 0x06, D_RECFLAG = 0x07, D_META = 0x08, D_ALIAS = 0x09
};

// Keccak-256 as in the EVM (original Keccak padding 0x01, not SHA3's 0x06).
class Keccak256 {
public:
    Keccak256();
    Keccak256& update(const void* data, size_t n);
    Keccak256& update(const Bytes& b) { return update(b.data(), b.size()); }
    Keccak256& update(const Hash& h) { return update(h.data(), h.size()); }
    Keccak256& byte(uint8_t v) { return update(&v, 1); }
    Hash digest();                                      // finalizes the object

private:
    uint64_t st_[25];
    uint8_t buf_[136];
    size_t fill_;
    bool done_;
};
Hash keccak256(const void* data, size_t n);
inline Hash keccak256(const Bytes& b) { return keccak256(b.data(), b.size()); }
std::array<uint8_t, 64> sha512(const void* data, size_t n);
std::array<uint8_t, 16> md5(const void* data, size_t n);

uint64_t mix64(uint64_t z);                             // SplitMix64 finalizer
uint64_t seed(const std::string& label);                // u64 of K("gl1seq/v3/" | label)[0:8]
uint64_t be64(const uint8_t* p);                        // first 8 bytes, big-endian

std::string hex(const uint8_t* p, size_t n, bool prefix = true);
inline std::string hex(const Bytes& b, bool prefix = true) { return hex(b.data(), b.size(), prefix); }
inline std::string hex(const Hash& h, bool prefix = true) { return hex(h.data(), h.size(), prefix); }
Bytes unhex(const std::string& s);                      // optional 0x prefix; throws Error
Hash hash_from_hex(const std::string& s);               // exactly 32 bytes
Hash hash_at(const uint8_t* p);                         // copy 32 bytes
std::string base64url_nopad(const uint8_t* p, size_t n);
std::string base32_lower_nopad(const uint8_t* p, size_t n);

struct HashHasher {
    size_t operator()(const Hash& h) const noexcept;
};
using ObjectStore = std::unordered_map<Hash, Bytes, HashHasher>;

// ============================================================================ profiles (§2)
enum ProfileId : int { DNA = 1, RNA = 2, PROTEIN = 3, TEXT = 4 };
enum class Family : uint8_t { Nuc, Aa, Byte };

Family family_of(int profile);                          // throws Error for an unknown profile
const char* family_name(Family f);                      // "nuc", "aa", "byte"
const char* profile_name(int profile);                  // "dna", "rna", "protein", "text"
int profile_from_name(const std::string& name);         // case-insensitive; throws Error

struct Run {                                            // a soft-masked run (start, length)
    uint64_t start = 0;
    uint64_t length = 0;
    bool operator==(const Run& o) const { return start == o.start && length == o.length; }
    bool operator!=(const Run& o) const { return !(*this == o); }
};

// Strict byte-level normalization: drop 0x20 0x09 0x0A 0x0D, record a-z runs as a soft mask and
// fold them (nuc/aa only), map through the profile table; any other byte throws.
Bytes normalize(const void* data, size_t n, int profile, std::vector<Run>* soft_mask = nullptr);
inline Bytes normalize(const std::string& s, int profile, std::vector<Run>* soft_mask = nullptr) {
    return normalize(s.data(), s.size(), profile, soft_mask);
}
// The same for text (gl1seq.alphabet.normalize of a str): UTF-8 text with a character above U+007F
// is refused first ("non-ASCII character at index N", counted in characters), as Python's ASCII
// encoding of the str refuses it.
Bytes normalize_text(const std::string& text, int profile, std::vector<Run>* soft_mask = nullptr);
std::string render(const uint8_t* codes, size_t n, int profile);
inline std::string render(const Bytes& codes, int profile) { return render(codes.data(), codes.size(), profile); }
uint8_t complement_code(uint8_t c);                     // A<->T, C<->G bit permutation

// ============================================================================ leaves (§3)
enum Tag : uint8_t { TAG_N2R = 0x01, TAG_N4 = 0x02, TAG_P5 = 0x03, TAG_B8 = 0x04, TAG_PAGE = 0x10 };

Bytes encode_leaf(Family f, const uint8_t* codes, size_t n);   // the canonical encoding
inline Bytes encode_leaf(Family f, const Bytes& codes) { return encode_leaf(f, codes.data(), codes.size()); }
// Strict decoder: returns the family and fills `codes`; throws LeafError for every byte string
// that is not the canonical encoding of some segment.
Family decode_leaf(const uint8_t* leaf, size_t nb, Bytes& codes);
inline Family decode_leaf(const Bytes& leaf, Bytes& codes) { return decode_leaf(leaf.data(), leaf.size(), codes); }
Hash leaf_hash(const uint8_t* leaf, size_t nb);         // K(0x00 | leaf)
inline Hash leaf_hash(const Bytes& leaf) { return leaf_hash(leaf.data(), leaf.size()); }
uint32_t leaf_length(const Bytes& leaf);                // the L field (leaf assumed well formed)
uint8_t leaf_symbol(const Bytes& leaf, uint64_t i);     // random access into a valid leaf

// ============================================================================ segmentation (§4)
struct SegParams {
    Family family;
    unsigned bits;
    unsigned k;
    uint64_t lmin, lmax, tau, sigma;
};
const SegParams& seg_params(Family f);
std::vector<uint64_t> anchors(const uint8_t* codes, size_t n, const SegParams& p);
std::vector<uint64_t> cuts_from_anchors(uint64_t n, const std::vector<uint64_t>& anchor_pos, const SegParams& p);
std::vector<uint64_t> segment(const uint8_t* codes, size_t n, Family f);   // exclusive leaf ends
// Local validity of one leaf's boundaries. As in the reference (and the contracts) the empty
// leaf is valid as last; it is kept out of trees by the rule that no child is empty (§5).
bool leaf_is_valid(const uint8_t* codes, size_t n, Family f, bool is_last);

// ============================================================================ nodes and ids (§5)
constexpr unsigned G_MIN = 4, G_MAX = 64;

struct Item {                                           // (hash, number of symbols or records)
    Hash hash{};
    uint64_t len = 0;
};

bool group_flag(const Hash& h);
std::vector<size_t> group_ends(const std::vector<Hash>& hashes);  // exclusive group ends
bool node_is_valid(const std::vector<Hash>& child_hashes, bool is_last);
Bytes encode_node(unsigned level, const Item* kids, size_t m);
inline Bytes encode_node(unsigned level, const std::vector<Item>& kids) { return encode_node(level, kids.data(), kids.size()); }
unsigned decode_node(const uint8_t* node, size_t nb, std::vector<Item>& kids);   // strict; returns level
inline unsigned decode_node(const Bytes& node, std::vector<Item>& kids) { return decode_node(node.data(), node.size(), kids); }
// The sum of the children's lengths, or nullopt when it exceeds 2^64 - 1. Verifiers compare it with
// the parent's span: a sum taken modulo 2^64 would let forged lengths wrap around to the span.
std::optional<uint64_t> span_of(const std::vector<Item>& kids);
Hash seq_id(int profile, uint64_t n, const Hash& top);

// Groups items level by level until one remains (levels[0] must be filled). Nodes go to `objects`.
void build_levels(std::vector<std::vector<Item>>& levels, ObjectStore& objects);

struct SeqTree {
    int profile = DNA;
    uint64_t n = 0;
    std::vector<uint64_t> cuts;                         // exclusive leaf ends; cuts.back() == n
    std::vector<std::vector<Item>> levels;              // levels[0] = leaves
    ObjectStore objects;                                // hash -> leaf bytes | node bytes

    const Hash& top() const { return levels.back()[0].hash; }
    Hash id() const { return seq_id(profile, n, top()); }
    size_t depth() const { return levels.size() - 1; }
    std::vector<Bytes> node_list() const;               // node bytes, level 1 first, left to right
};
SeqTree build(const uint8_t* codes, size_t n, int profile);
inline SeqTree build(const Bytes& codes, int profile) { return build(codes.data(), codes.size(), profile); }

// Local validation of a claimed tree (THEORY.md, Theorem 2): every object decodes strictly and is
// valid at its position. `get` returns the stored bytes of a hash (a leaf or a node) or nullptr.
using ObjectGetter = std::function<const Bytes*(const Hash&)>;
size_t check_tree(int profile, uint64_t n, const Hash& top, const ObjectGetter& get);

// ============================================================================ range and path proofs (§6)
struct RangeProof {
    Hash id{};
    int profile = DNA;
    uint64_t n = 0;
    Hash top{};
    uint64_t start = 0, end = 0;
    std::vector<Bytes> nodes, leaves;
};
RangeProof prove(const SeqTree& t, uint64_t start, uint64_t end);
// The codes of [start, end); throws ProofError. Nothing is allocated from the claimed range before
// the objects that supply it are checked; max_codes refuses longer ranges (untrusted input).
Bytes verify(const RangeProof& p, uint64_t max_codes = UINT64_MAX);
size_t proof_size(const RangeProof& p);                 // bytes of node and leaf preimages
json::Value to_json_value(const RangeProof& p);
std::string to_json(const RangeProof& p);               // Python json.dumps layout, same key order
RangeProof range_proof_from_json(const json::Value& v);

struct PathProof {
    std::vector<Bytes> nodes;                           // top-down
    Bytes leaf;
    uint64_t leaf_offset = 0;
};
PathProof path_proof(const SeqTree& t, uint64_t pos);
// GsqCodec.verify_symbol: checks the id and the path, returns the code at `pos`.
uint8_t verify_symbol(const Hash& sid, int profile, uint64_t n, const Hash& top,
                      const std::vector<Bytes>& nodes, const Bytes& leaf, uint64_t pos,
                      uint64_t* leaf_offset = nullptr);

// ============================================================================ record trees (§7)
enum RecordKind : int { KIND_ASSEMBLY = 1, KIND_MAP = 2, KIND_SET = 3, KIND_MASK = 4, KIND_DELTA = 5, KIND_LIST = 6 };
constexpr unsigned R_MIN = 4, R_MAX = 64;
constexpr uint64_t B_CAP = 8192, MAX_RECORD = 4096;
const char* kind_name(int kind);                        // "assembly", ... ; throws for unknown kinds
int kind_from_name(const std::string& name);
bool is_sorted_kind(int kind);

bool record_flag(const Bytes& rec);
size_t page_next_end(const std::vector<Bytes>& records, size_t s);
std::vector<uint64_t> page_ends(const std::vector<Bytes>& records);
bool page_is_valid(const std::vector<Bytes>& records, bool is_last);
Bytes encode_page(const Bytes* records, size_t count);
inline Bytes encode_page(const std::vector<Bytes>& records) { return encode_page(records.data(), records.size()); }
std::vector<Bytes> decode_page(const uint8_t* page, size_t nb);
inline std::vector<Bytes> decode_page(const Bytes& page) { return decode_page(page.data(), page.size()); }
Hash page_hash(const Bytes& page);                      // K(0x00 | page)
Hash rtree_id(int kind, uint64_t count, const Hash& top);
int compare_sort_keys(const Bytes& a, const Bytes& b);  // first 32 bytes, zero-padded, big-endian
void check_records(int kind, const std::vector<Bytes>& records);

struct RTree {
    int kind = KIND_LIST;
    uint64_t count = 0;
    std::vector<uint64_t> page_ends;
    std::vector<std::vector<Item>> levels;              // levels[0] = pages
    ObjectStore objects;
    std::vector<Bytes> records;

    const Hash& top() const { return levels.back()[0].hash; }
    Hash id() const { return rtree_id(kind, count, top()); }
    size_t depth() const { return levels.size() - 1; }
    std::vector<Bytes> page_list() const;
    std::vector<Bytes> node_list() const;
};
RTree build_rtree(int kind, std::vector<Bytes> records, bool check = true);

struct RecordProof {
    Hash rtree{};
    int rkind = 0;
    uint64_t count = 0;
    Hash top{};
    uint64_t index = 0;
    std::vector<Bytes> nodes;
    Bytes page;
    uint64_t page_offset = 0;
};
RecordProof prove_index(const RTree& t, uint64_t i);
Bytes verify_index(const RecordProof& p);               // the record; throws RecordError
json::Value to_json_value(const RecordProof& p);
RecordProof record_proof_from_json(const json::Value& v);

struct Lookup {                                         // records.lookup
    bool found = false;
    std::optional<RecordProof> proof;                   // when found
    std::optional<RecordProof> left, right;             // when absent (either may be missing)
    Bytes key;                                          // the 32-byte padded key
};
Lookup lookup(const RTree& t, const Bytes& key);
std::optional<Bytes> verify_lookup(const Lookup& res, const Bytes& key);   // nullopt = proven absent
json::Value to_json_value(const Lookup& l);
Lookup lookup_from_json(const json::Value& v);

// record formats
Bytes assembly_record(const std::string& name, const Hash& sid, uint64_t n, const Hash* mask = nullptr);
struct AssemblyEntry {
    std::string name;
    Hash id{};
    uint64_t n = 0;
    std::optional<Hash> mask;
};
AssemblyEntry parse_assembly_record(const Bytes& rec);
Bytes map_record(const std::string& key, const Bytes& value);
constexpr uint8_t MASK_BITMAP = 0xFF;
Bytes mask_record(const std::vector<Run>& runs, uint64_t leaf_len);           // runs leaf-relative, sorted, merged
std::vector<Run> parse_mask_record(const Bytes& rec, std::optional<uint64_t> leaf_len = std::nullopt);
std::vector<Bytes> mask_track(const std::vector<uint64_t>& cuts, const std::vector<Run>& runs, uint64_t start = 0);
std::vector<Run> mask_track_runs(const std::vector<uint64_t>& cuts, const std::vector<Bytes>& records, uint64_t start = 0);
std::vector<Run> merge_runs(std::vector<Run> runs);    // sort, merge overlapping or adjacent runs

// ============================================================================ deltas (§8)
struct Edit {                                           // replace base[pos : pos + del] by ins
    uint64_t pos = 0;
    uint64_t del = 0;
    Bytes ins;
    bool operator==(const Edit& o) const { return pos == o.pos && del == o.del && ins == o.ins; }
    bool operator!=(const Edit& o) const { return !(*this == o); }
};
std::vector<Edit> canonicalize(std::vector<Edit> edits, std::optional<uint64_t> base_len = std::nullopt);
// apply(base, E) of §8 (named apply_edits so that ADL never picks std::apply).
Bytes apply_edits(const Bytes& base, const std::vector<Edit>& edits);
Edit normalize_edit(const Bytes& base, const Edit& e, uint64_t lo = 0);      // §8.2 (VCF convention)
std::vector<Edit> normalize_edits(const Bytes& base, const std::vector<Edit>& edits);

Bytes uvarint(uint64_t x);
uint64_t read_uvarint(const uint8_t* p, size_t n, size_t& i);   // strict: minimal, < 2^64
uint64_t zigzag(int64_t s);
int64_t unzigzag(uint64_t v);

constexpr unsigned RAW_MAX = 127, LEAF_MAX = 4000;
constexpr uint8_t TAG_INS_LEAF = 128, TAG_INS_REF = 129;
Bytes encode_delta_record(uint64_t pos, uint64_t del, int64_t shift, uint8_t tag, const Bytes& payload);
struct DeltaRecord {
    uint64_t pos = 0;
    uint64_t del = 0;
    int64_t shift = 0;
    uint8_t tag = 0;
    Bytes ins;
};
// Resolves a by-reference insertion (tag 129) to (family, codes) of the registered sequence.
using SeqResolver = std::function<std::pair<Family, Bytes>(const Hash& sid)>;
// Registers a long insertion (> 4000 codes) and returns its sequence id.
using ByRef = std::function<Hash(const Bytes& ins)>;
DeltaRecord decode_delta_record(const Bytes& rec, std::optional<Family> family = std::nullopt,
                                const SeqResolver& resolve = nullptr);
std::vector<Bytes> to_records(const std::vector<Edit>& edits, Family family, const ByRef& by_ref = nullptr);
std::vector<Edit> from_records(const std::vector<Bytes>& records, std::optional<Family> family = std::nullopt,
                               const SeqResolver& resolve = nullptr);
RTree build_delta(const std::vector<Edit>& edits, Family family, const ByRef& by_ref = nullptr);

// Liftover through a canonical script (§10.3).
class Lifter {
public:
    explicit Lifter(const std::vector<Edit>& edits);
    std::optional<int64_t> point(uint64_t x) const;
    std::vector<size_t> touching(uint64_t start, uint64_t end) const;
    std::optional<std::pair<int64_t, int64_t>> interval(uint64_t start, uint64_t end, bool strict = true) const;
    const std::vector<Edit>& edits() const { return edits_; }

private:
    int64_t left(uint64_t x) const;
    int64_t right(uint64_t x) const;
    std::vector<Edit> edits_;
    std::vector<uint64_t> starts_;
    std::vector<int64_t> shift_;
};

// Three-way merge (informative, §10.2), as gl1seq.delta.merge3.
enum class Prefer { None, Ours, Theirs };
struct MergeConflict {
    uint64_t start = 0, end = 0;
    Bytes base, ours, theirs;
    std::vector<uint64_t> positions;                    // set for equal-length rewrites
};
struct MergeResult {
    bool ok = false;                                    // false: see conflicts
    std::vector<Edit> merged;
    std::vector<MergeConflict> conflicts;
};
bool interacts(const Edit& x, const Edit& y);
MergeResult merge3(const Bytes& base, const std::vector<Edit>& ours, const std::vector<Edit>& theirs,
                   Prefer prefer = Prefer::None);

// ============================================================================ derivations (§9)
enum Op : int { OP_SLICE = 1, OP_CONCAT = 2, OP_REVCOMP = 3, OP_TRANSLATE = 4, OP_APPLY = 5, OP_CONVERT = 6 };
const char* op_name(int op);
int op_from_name(const std::string& name);
Hash receipt_id(int op, const std::vector<Hash>& inputs, const Bytes& params, const Hash& output);
uint8_t translate_codon(uint8_t c1, uint8_t c2, uint8_t c3);
Bytes translate(const Bytes& codes, unsigned frame = 0, unsigned table = 1, bool to_stop = false);
Bytes revcomp(const Bytes& codes);
Bytes slice_params(uint64_t start, uint64_t end);
Bytes translate_params(unsigned frame = 0, unsigned table = 1, bool to_stop = false);
struct SeqValue {
    int profile = DNA;
    Bytes codes;
};
using DeltaResolver = std::function<std::vector<Edit>(const Hash& delta_id, Family family)>;
SeqValue run_op(int op, const std::vector<SeqValue>& inputs, const Bytes& params,
                const DeltaResolver& resolve_delta = nullptr);

// ============================================================================ splice certificates (§9.1)
struct CertError : Error { using Error::Error; };

// A sequence named by its header; its id under a profile is seq_id(profile, n, top).
struct SeqHeader {
    uint64_t n = 0;
    Hash top{};
    Hash id(int profile) const { return seq_id(profile, n, top); }
    bool operator==(const SeqHeader& o) const { return n == o.n && top == o.top; }
    bool operator!=(const SeqHeader& o) const { return !(*this == o); }
};
struct SplicePiece {                                    // inputs[input][start, end), or literal codes
    bool literal = false;
    uint64_t input = 0, start = 0, end = 0;
    Bytes codes;                                        // a literal: codes of the profile's family
};
struct SpliceCertificate {
    int profile = DNA;
    std::vector<SeqHeader> inputs;
    std::vector<SplicePiece> pieces;
    SeqHeader output;
    std::vector<Bytes> nodes, leaves;                   // object preimages, in the order of the JSON form
};
// The JSON form, read exactly as gl1seq.certify._parse reads it: an object with "gsq": 3 and
// "kind": "splice" (compared as Python compares JSON values), a known profile, "inputs", "pieces",
// "nodes" and "leaves" lists where present, every integer a u64 given as a JSON integer or a string
// of at most 20 decimal digits, hex strings of an optional 0x and an even number of hex digits, ids
// (where present) equal to K(0x02 | profile | 0x03 | n | top), letters that are symbols of the
// profile, uppercase for nucleotides and proteins, without whitespace, and pieces naming inputs that
// exist. A missing field or a value of the wrong JSON type is "malformed certificate: <Python
// exception> <message>", as the reference words it. Ids are not kept: they follow from the headers.
// Throws CertError with the reference's messages.
SpliceCertificate certificate_from_json(const json::Value& v);
json::Value to_json_value(const SpliceCertificate& c);  // the layout gl1seq.certify.certify writes

struct CertSummary {                                    // gl1seq.certify.verify_certificate's summary
    Hash output{};
    uint64_t n = 0;
    std::vector<Hash> inputs;                           // ids of the certificate's inputs
    size_t pieces = 0, nodes = 0, leaves = 0;           // entries as given
    uint64_t bytes = 0;                                 // bytes of the node and leaf entries
    uint64_t symbols_compared = 0, matched_subtrees = 0, expanded_output = 0, expanded_input = 0;
    uint64_t steps = 0;                                 // iterations, plus input nodes opened for the input list
};
json::Value to_json_value(const CertSummary& s);
// The verification procedure of §9.1, step by step, over the certificate's own objects (a node is
// found by K(node), a leaf by K(0x00 | leaf)): the input list of the pieces, the output list from the
// top (a node with at least two children, valid as last; or a leaf; or, for n = 0, the empty leaf),
// then matching, expanding and comparing heads with the rightmost rule and the local validity of
// every expanded output node and opened output leaf. An output item above level 0 must be a node and
// one at level 0 a leaf; the output top, when n > 0, must be among the objects. The work bounds of
// §9.1: decoding more than max_symbols symbols (input leaves cut by a piece or compared, output
// leaves opened), or more than max_steps steps (iterations of the loop, plus input nodes opened to
// build the input list), is refused; a verifier of untrusted certificates sets both (the reference
// service: 50,000,000 and 4,000,000). Accepted: the output's content is the pieces' concatenation
// and, for canonical inputs, the output is its canonical tree (THEORY, Theorem 6). Before the walk,
// the rules of the JSON reader that a certificate given as a structure (a binary form) can still
// break are applied in the reader's order (gl1seq.certify._parse, which the reference runs on every
// decoded binary form): an empty input's top must be the empty leaf; letters are codes of the family
// and pieces name inputs that exist; no object is empty or larger than any valid object. Throws CertError.
CertSummary verify_certificate(const SpliceCertificate& c, uint64_t max_symbols = UINT64_MAX,
                               uint64_t max_steps = UINT64_MAX);

// gl1seq.proof.verify on the JSON form of a range proof (§6), check by check: profile, n, start
// and end u64s (JSON integers or strings of at most 20 digits), hex strict, a 32-byte top, a known
// profile, lists of objects, the id from the header, the range inside the sequence and at most
// max_range symbols, then the walk. Returns the proven codes. Throws ProofError with the reference's
// messages (and, as the reference, a node or leaf that does not decode raises its own error).
Bytes verify_range_json(const json::Value& proof, uint64_t max_range = UINT64_MAX, int* profile = nullptr);

// A gl1-seq JSON document (certificate, receipt, history, proof) read from text as
// gl1seq.certify.loads reads it: UTF-8 without a byte-order mark, standard JSON, no repeated key, no
// NaN or infinity, every number an integer written without a fraction or exponent (§10.1). The
// messages, and the positions of syntax errors (line, column, code point), are the reference's.
// Throws CertError.
json::Value loads(const std::string& text);

// Certified receipts (§9.1): {"gsq": 3, "kind": "certified_receipt", "op", "inputs", "params",
// "receipt", ["delta_records"], ["input_certificates"], "certificate" | "recompute"}, checked as
// gl1seq.certify.verify_receipt_bundle does, check by check. Certificate form (SLICE, CONCAT,
// APPLY): every receipt input is an input of the certificate; the certificate's pieces equal the
// op's piece table once empty pieces are dropped and adjacent literals joined (APPLY: from
// delta_records, which must rebuild the DELTA record tree named by params and form a canonical
// script of the base; a by-reference insertion is the whole certificate input of that id); the
// certificate's inputs are exactly the receipt's and the by-reference sequences; every input
// certificate given (only for by-reference sequences) builds its sequence from letters alone; then
// the certificate verifies. Recompute form (any op but APPLY): whole-range proofs of every input, in
// order; the op is recomputed and the output id compared. Both: the receipt id equals
// K(0x05 | op | n | inputs | K(params) | output id). What the guarantee assumes canonical is
// reported: the receipt's inputs, and each by-reference sequence without an input certificate.
struct ReceiptSummary {
    Hash receipt{};
    int op = 0;
    bool recomputed = false;                            // the "recompute" form (else the certificate form)
    Hash output{};
    uint64_t n = 0;
    CertSummary certificate;                            // the certificate form's summary
    uint64_t recomputed_symbols = 0;                    // the recompute form: symbols of the inputs
    json::Value receipt_given, op_given;                // "receipt" and "op" as the bundle gives them
    std::vector<Hash> assumes_canonical;                // the receipt's inputs, then uncertified by-reference ones
    std::vector<Hash> certified_inputs;                 // by-reference sequences certified from their letters
};
json::Value to_json_value(const ReceiptSummary& s);    // as gl1seq.certify.verify_receipt_bundle returns it
// max_symbols is one budget for all the recompute proofs together (each takes what it decodes) and,
// separately, the budget of each certificate walk.
ReceiptSummary verify_receipt_bundle(const json::Value& bundle, uint64_t max_symbols = UINT64_MAX,
                                     uint64_t max_steps = UINT64_MAX);
// The same with a symbol budget below zero, which gl1seq.cli passes on as given (argparse reads any
// integer): the walks take it as 0, and a recompute proof is refused even if it claims 0 symbols,
// with "more than the 0 allowed" in the message for the caller to restate the budget. (gsq_id.)
ReceiptSummary verify_receipt_bundle(const json::Value& bundle, uint64_t max_symbols, uint64_t max_steps,
                                     bool symbols_below_zero);

// Coordinate maps (§9.1, informative; THEORY Cor 6.2): a valid certificate proves its piece table
// position by position, so intervals can be lifted from an input to the output, and output
// intervals traced to their origin, with the certificate's guarantee (gl1seq.certify). Only the
// positive answers are proven: no image is not a proof of absence.
using Interval = std::pair<uint64_t, uint64_t>;         // [start, end)
struct MapSegment {                                     // output [out_start, out_end) holds
    uint64_t out_start = 0, out_end = 0;
    bool literal = false;                               // new letters (the reference's input None),
    uint64_t input = 0, in_start = 0;                   // or input `input` from in_start on
};
// The non-empty pieces of a certificate as output intervals, in order (gl1seq.certify._segments).
// Meant for a verified certificate; throws CertError for a range with start > end.
std::vector<MapSegment> map_segments(const SpliceCertificate& c);
// verify_certificate, then map_segments (gl1seq.certify.coordinate_map).
std::vector<MapSegment> coordinate_map(const SpliceCertificate& c, uint64_t max_symbols = UINT64_MAX,
                                       uint64_t max_steps = UINT64_MAX, CertSummary* summary = nullptr);
// Images in the output of intervals of input `input`, one sorted list per interval
// (gl1seq.certify.lift). Strict: whole images only, of an interval inside one copied piece (an
// empty interval has an empty image where it lies inside or at an end of a non-empty piece); loose:
// every copied part, clipped. Throws CertError if an interval has start > end.
std::vector<std::vector<Interval>> lift(const std::vector<MapSegment>& segs, const std::vector<Interval>& intervals,
                                        uint64_t input = 0, bool strict = true);
// Where the output symbols of each interval come from: the segments' parts inside it, clipped, in
// output order; a copied part's in_start is where it starts in its input (gl1seq.certify.origin).
std::vector<std::vector<MapSegment>> origin(const std::vector<MapSegment>& segs, const std::vector<Interval>& intervals);

// ============================================================================ verifiable histories (§10.4)
// {"gsq": 3, "kind": "history", "member", "root_sequence", "head", "entries": [{"commit", "tree",
// "parents", "author", "time", "meta", "sequence", "member_proof" | "view", "certified_receipt" |
// "certificate", "input_certificates"}]}, root commit first, along first parents.
struct HistoryError : Error { using Error::Error; };
struct HistorySummary {                                 // gl1seq.history.verify_history's summary
    Hash head{};                                        // the last entry's commit id
    Hash root{};                                        // the first entry's sequence
    Hash sequence{};                                    // the head's sequence
    size_t commits = 0, changes = 0;
    json::Value member;                                 // an assembly member name, or null
};
json::Value to_json_value(const HistorySummary& s);
// As gl1seq.history.verify_history, check by check and with its messages: every commit id from its
// fields and canonical metadata, first-parent linkage, the stated sequence through the member's
// record proof in the commit's assembly, the view id, or the tree itself (a member history needs
// member proofs), and every change of the sequence certified: a commit whose metadata records the
// edit script of the member from the previous sequence needs a certified receipt for APPLY of
// exactly that delta to the previous sequence that assumes nothing else canonical; any other change
// a splice certificate whose output is the new sequence and whose first input is the previous one,
// its other inputs certified from letters alone in input_certificates. Then "root_sequence" and
// "head", where present, and the root against trusted_root. Hex is read strictly, ids at 32 bytes.
// A missing field or a value of the wrong JSON type is "malformed history bundle: <Python
// exception> <message>", as the reference words it. Throws HistoryError.
HistorySummary verify_history(const json::Value& bundle, const std::optional<Hash>& trusted_root = std::nullopt,
                              uint64_t max_symbols = UINT64_MAX, uint64_t max_steps = UINT64_MAX);
// verify_history, then intervals of the root carried through every certified change to the head
// (gl1seq.history.lift_history): each interval's images in the head's coordinates, sorted, each
// change lifted through the one certificate verify_history checked for it. Throws HistoryError.
std::vector<std::vector<Interval>> lift_history(const json::Value& bundle, const std::vector<Interval>& intervals,
                                                bool strict = true, const std::optional<Hash>& trusted_root = std::nullopt,
                                                uint64_t max_symbols = UINT64_MAX, uint64_t max_steps = UINT64_MAX,
                                                HistorySummary* summary = nullptr);

// ============================================================================ binary encodings (§6.1)
// envelope = "GSQ" | 0x03 | kind:u8 | body; kind 0x01 a range proof, 0x02 a splice certificate, 0x03 a
// compact splice certificate (3.2). Ids are not transmitted: decoders recompute them from the headers.
struct BinaryError : Error { using Error::Error; };
constexpr uint8_t BIN_KIND_RANGE = 0x01, BIN_KIND_SPLICE = 0x02, BIN_KIND_SPLICE_COMPACT = 0x03;
constexpr size_t MAX_NODE_BYTES = 3 + 40 * G_MAX;      // 2,563
constexpr size_t MAX_LEAF_BYTES = 5 + 16384;           // 16,389
// Encoders write objects in the order of the JSON form and refuse what no decoder accepts (an
// unknown profile, an object over the size limits, a literal code outside the family).
Bytes encode_proof(const RangeProof& p);
Bytes encode_certificate(const SpliceCertificate& c);
// The binary form of a JSON document, refusing every form the verifier refuses at parsing (§6.1;
// gl1seq.binary.encode_proof / encode_certificate, with their messages): a range proof's header is
// read with the strict integer rule, a 32-byte top, an id (if given) that hashes from the header
// and lists of strict hex objects; a certificate is read by certificate_from_json. Since the binary
// form drops the ids, an encoder that coerced a field would turn a refused document into an
// accepted one. Throws BinaryError.
Bytes encode_proof_json(const json::Value& p);
Bytes encode_certificate_json(const json::Value& c);
// Strict decoders (as gl1seq.binary): they refuse a wrong magic, version or kind, an unknown profile,
// a non-minimal, overlong or out-of-range varint, a count or length running past the end (counts of
// objects and pieces at 2 bytes each, inputs at 40), an object over 2,563 (nodes) or 16,389 (leaves)
// bytes, an unknown piece tag, a literal code outside the family, and trailing bytes. Throws BinaryError.
RangeProof decode_proof(const uint8_t* b, size_t n);
inline RangeProof decode_proof(const Bytes& b) { return decode_proof(b.data(), b.size()); }
SpliceCertificate decode_certificate(const uint8_t* b, size_t n);
inline SpliceCertificate decode_certificate(const Bytes& b) { return decode_certificate(b.data(), b.size()); }
// The compact form (kind 0x03, gl1seq.binary.decode_certificate_compact, with its messages): pieces of
// tag 0x02 hold letters packed as chunks that MUST be the canonical leaves (§3, in the profile's family)
// of codes [j Lmax, min((j + 1) Lmax, len)); an object entry is a literal (tag 0x00, 1 to 2,563 or
// 16,389 bytes) or a derivation (tag 0x01) from literal entries of the same list: a node from child
// ranges [i, j) of a base node and new children (hash, length >= 1), a leaf from code ranges [a, b) of
// leaf entries and of letters pieces. Refused, besides what decode_certificate refuses: an unknown
// object tag or node op, a base or source that is missing, derived or does not decode (a source leaf
// also when of another family), a segment naming a piece without letters, an empty, reversed or outside
// range, a derived node of 0 or more than 64 children or of level 0, a derived leaf over Lmax codes, a
// letters chunk of another family, not canonical or of the wrong length, an empty literal object.
// Counts run past the end at 2 bytes per piece or object entry, 3 per op, 4 per segment, 40 per input.
// Syntax is read first (in byte order, then trailing bytes), then the nodes, then the leaves, in list
// order, as the reference does, so that messages agree. The result is the certificate
// decode_certificate would give for its kind 0x02 form (every object in its list position), for
// verify_certificate to judge.
// A derivation of a few bytes can stand for a 16-kB leaf, and decoding comes before the walk's work
// bounds, so a caller decoding untrusted bytes passes max_bytes (gl1seq.binary's max_bytes; gsq verify
// passes its symbol budget): the bytes built are counted, the codes of each letters piece as it is
// read, then each object, literal or derived, in list order, nodes first, and a count above max_bytes
// is refused, "decoded certificate larger than the bound of N bytes". A derived node's children and a
// derived leaf's codes are counted before anything is copied. bound_below_zero stands for a bound
// below zero (gsq verify passes any integer): then every count, even of 0 bytes, is refused, with 0 in
// the message for the caller to restate. Throws BinaryError.
SpliceCertificate decode_certificate_compact(const uint8_t* b, size_t n, uint64_t max_bytes = UINT64_MAX,
                                             bool bound_below_zero = false);
inline SpliceCertificate decode_certificate_compact(const Bytes& b, uint64_t max_bytes = UINT64_MAX,
                                                    bool bound_below_zero = false) {
    return decode_certificate_compact(b.data(), b.size(), max_bytes, bound_below_zero);
}
// A certificate in either binary form, by its kind byte (gl1seq.binary.decode for what is not a range
// proof): kind 0x03 to decode_certificate_compact (with the bound), anything else to
// decode_certificate, which refuses all but kind 0x02 and decodes to no more than its own size.
// Throws BinaryError.
SpliceCertificate decode_any_certificate(const uint8_t* b, size_t n, uint64_t max_bytes = UINT64_MAX,
                                         bool bound_below_zero = false);
inline SpliceCertificate decode_any_certificate(const Bytes& b, uint64_t max_bytes = UINT64_MAX,
                                                bool bound_below_zero = false) {
    return decode_any_certificate(b.data(), b.size(), max_bytes, bound_below_zero);
}
bool is_binary(const uint8_t* b, size_t n);             // starts with "GSQ" | 0x03
// The kind byte after a valid magic and version, as gl1seq.binary.decode dispatches (anything but
// BIN_KIND_RANGE goes to decode_any_certificate).
uint8_t binary_kind(const uint8_t* b, size_t n);

// ============================================================================ version control (§10)
// SPEC §10.1: null, booleans, integers within +-(2^53 - 1), strings of Unicode scalar values,
// arrays, objects with ASCII keys, nested at most 32 deep; sorted keys, no whitespace, non-ASCII
// escaped as \uxxxx (UTF-16 surrogate pairs above U+FFFF): Python's json.dumps(sort_keys=True,
// separators=(",", ":")). Throws Error on anything else (fractions, larger integers, surrogates...).
std::string canonical_json(const json::Value& v);
Hash meta_digest(const json::Value& v);                 // K(0x08 | canonical JSON)
// SPEC §10.1 reader of metadata given as JSON text (bytes): refuses text that is not UTF-8 or starts
// with a byte-order mark, anything outside RFC 8259, a key repeated within one object, any number
// written with a fraction or exponent (1.0, 1e2, -0.0; -0 is the integer 0), and every value
// canonical_json refuses (arrays and objects nest at most 32 deep). As gl1seq.repo.parse_metadata_json.
json::Value parse_metadata_json(const std::string& text);
Hash commit_id(const Hash& tree, const std::vector<Hash>& parents, const Address& author,
               uint64_t time, const Hash& meta);
Hash view_id(const Hash& seq, const std::vector<std::pair<int, Hash>>& layers);

// ============================================================================ aliases (§11)
std::optional<std::string> refget_text(const Bytes& codes, int profile);
std::string sha512t24u(const void* data, size_t n);
std::optional<std::string> refget_id(const Bytes& codes, int profile);
std::optional<std::string> md5_id(const Bytes& codes, int profile);
std::string cid_raw_keccak(const Bytes& preimage);      // "b" + base32(0x01 0x55 0x1B 0x20 | K(preimage))

}  // namespace gsq
