// Conformance runner for the C++ port of gl1-seq v3.
//
//   gsq_test [-v] [VECTORS_DIR]     every group of core_vectors.json, layer_vectors.json,
//                                   extra_vectors.json and splice_vectors.json (default:
//                                   ../../tests/vectors), then this port's own checks (self checks,
//                                   certificate checks, decoder fuzzing)
//   gsq_test --xcheck FILE          differential cases written by tools/xcheck_gen.py
//
// Prints per-group and per-file pass counts and exits non-zero on any failure. Long inputs in the
// vectors are recipes (SPEC §13): ["rnd", seed, alphabet, n], ["lit", letters], ["rep", letter, n],
// where "rnd" draws from the byte stream K("gl1-seq vectors" | u64(seed) | u64(j)), j = 0, 1, ...
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

#include "../gsq.hpp"

using namespace gsq;
using json::Value;

// ============================================================================ harness
struct Group {
    std::string file, name;
    int pass = 0, fail = 0, vectors = 0;
};
static std::vector<Group> g_groups;
static Group* g_cur = nullptr;
static bool g_verbose = false;

static void group(const std::string& file, const std::string& name) {
    g_groups.push_back(Group{file, name, 0, 0, 0});
    g_cur = &g_groups.back();
}
static std::string trunc(const std::string& s, size_t n = 120) {
    return s.size() <= n ? s : s.substr(0, n) + "...(" + std::to_string(s.size()) + ")";
}
static void check(bool ok, const std::string& what, const std::string& detail = "") {
    if (ok) {
        ++g_cur->pass;
        if (g_verbose) std::printf("    ok   %s/%s\n", g_cur->name.c_str(), what.c_str());
    } else {
        ++g_cur->fail;
        std::printf("    FAIL %s/%s %s\n", g_cur->name.c_str(), what.c_str(), trunc(detail, 400).c_str());
    }
}
static void check_eq(const std::string& got, const std::string& want, const std::string& what) {
    check(got == want, what, "\n      got:  " + trunc(got) + "\n      want: " + trunc(want));
}
template <class F>
static void check_throws(F&& f, const std::string& what) {
    try {
        f();
    } catch (const gsq::Error&) {
        check(true, what);
        return;
    } catch (const std::exception& e) {
        check(false, what, std::string("threw a non-gsq exception: ") + e.what());
        return;
    }
    check(false, what, "accepted, but must be rejected");
}
template <class F>
static void guard(const std::string& what, F&& f) {   // an exception inside a check counts as a failure
    try {
        f();
    } catch (const std::exception& e) {
        check(false, what, std::string("exception: ") + e.what());
    }
}
// accepted (true) or refused with gsq::Error (false); any other exception propagates to guard()
template <class F>
static bool accepts(F&& f) {
    try {
        f();
        return true;
    } catch (const gsq::Error&) {
        return false;
    }
}
// the message of a refusal with gsq::Error, nullopt when accepted; other exceptions propagate
template <class F>
static std::optional<std::string> refusal(F&& f) {
    try {
        f();
    } catch (const gsq::Error& e) {
        return std::string(e.what());
    }
    return std::nullopt;
}

static std::string slurp(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

static std::vector<std::string> hexes(const std::vector<Bytes>& v) {
    std::vector<std::string> out;
    for (const Bytes& b : v) out.push_back(hex(b));
    return out;
}
static std::vector<std::string> strs(const Value& arr) {
    std::vector<std::string> out;
    for (const Value& x : arr.arr) out.push_back(x.as_str());
    return out;
}
static std::string join(const std::vector<std::string>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + v[i];
    return s + "]";
}
static std::string join_u64(const std::vector<uint64_t>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + std::to_string(v[i]);
    return s + "]";
}
static std::vector<uint64_t> u64s(const Value& arr) {
    std::vector<uint64_t> out;
    for (const Value& x : arr.arr) out.push_back(x.as_u64());
    return out;
}
static std::string runs_str(const std::vector<Run>& r) {
    std::string s = "[";
    for (size_t i = 0; i < r.size(); ++i)
        s += (i ? "," : "") + std::string("[") + std::to_string(r[i].start) + "," + std::to_string(r[i].length) + "]";
    return s + "]";
}
static std::vector<Run> runs_of(const Value& arr) {
    std::vector<Run> out;
    for (const Value& x : arr.arr) out.push_back({x[0].as_u64(), x[1].as_u64()});
    return out;
}
static Bytes bytes_of(const std::string& s) { return Bytes(s.begin(), s.end()); }
static std::string py(const Value& v) { return json::dumps(v); }   // Python json.dumps layout
static Edit edit_of(const Value& t) {                               // [pos, del, "0x.."]
    return Edit{t[0].as_u64(), t[1].as_u64(), unhex(t[2].as_str())};
}
static std::vector<Edit> edits_of(const Value& arr) {
    std::vector<Edit> out;
    for (const Value& e : arr.arr) out.push_back(edit_of(e));
    return out;
}
static std::vector<Edit> edit_objs(const Value& arr) {              // [{"pos", "del", "ins"}]
    std::vector<Edit> out;
    for (const Value& e : arr.arr) out.push_back(Edit{e["pos"].as_u64(), e["del"].as_u64(), unhex(e["ins"].as_str())});
    return out;
}
static std::string edits_str(const std::vector<Edit>& es) {
    std::string s = "[";
    for (size_t i = 0; i < es.size(); ++i)
        s += (i ? "," : "") + std::string("[") + std::to_string(es[i].pos) + "," + std::to_string(es[i].del) + "," +
             hex(es[i].ins) + "]";
    return s + "]";
}
static std::string opt_str(const std::optional<std::string>& o) { return o ? *o : std::string("null"); }
static std::string val_str(const Value& v) { return v.is_null() ? std::string("null") : v.as_str(); }
static std::string merged_str(const MergeResult& m) { return m.ok ? edits_str(m.merged) : std::string("null"); }
static std::string want_merged(const Value& v) { return v.is_null() ? std::string("null") : edits_str(edits_of(v)); }
static Prefer prefer_of(const std::string& s) { return s == "ours" ? Prefer::Ours : s == "theirs" ? Prefer::Theirs : Prefer::None; }
static std::string iv_str(const std::optional<std::pair<int64_t, int64_t>>& r) {
    return r ? "[" + std::to_string(r->first) + "," + std::to_string(r->second) + "]" : std::string("null");
}
static std::string iv_want(const Value& x) { return x.is_null() ? std::string("null") : "[" + x[0].text + "," + x[1].text + "]"; }
static Bytes slice(const Bytes& b, uint64_t s, uint64_t e) {
    return Bytes(b.begin() + static_cast<std::ptrdiff_t>(s), b.begin() + static_cast<std::ptrdiff_t>(e));
}

// ============================================================================ recipes (SPEC §13)
static Bytes stream(uint64_t seed, size_t n) {
    Bytes out;
    out.reserve(n + 32);
    uint8_t pre[31];
    std::memcpy(pre, "gl1-seq vectors", 15);
    for (int i = 0; i < 8; ++i) pre[15 + i] = static_cast<uint8_t>(seed >> (56 - 8 * i));
    for (uint64_t j = 0; out.size() < n; ++j) {
        for (int i = 0; i < 8; ++i) pre[23 + i] = static_cast<uint8_t>(j >> (56 - 8 * i));
        const Hash h = keccak256(pre, sizeof pre);
        out.insert(out.end(), h.begin(), h.end());
    }
    out.resize(n);
    return out;
}

static std::string recipe(const Value& pieces) {
    std::string out;
    for (const Value& p : pieces.arr) {
        const std::string kind = p[0].as_str();
        if (kind == "rnd") {
            const std::string& alpha = p[2].as_str();
            for (uint8_t b : stream(p[1].as_u64(), p[3].as_u64())) out.push_back(alpha[b % alpha.size()]);
        } else if (kind == "lit") {
            out += p[1].as_str();
        } else if (kind == "rep") {
            for (uint64_t i = p[2].as_u64(); i > 0; --i) out += p[1].as_str();
        } else {
            throw Error("unknown recipe piece " + kind);
        }
    }
    return out;
}

// tree_summary() of make_extra_vectors.py
static void check_summary(const SeqTree& t, const Value& s, const std::string& tag) {
    const std::vector<Bytes> nodes = t.node_list();
    Keccak256 kl, kn;
    for (const Item& it : t.levels[0]) kl.update(it.hash);
    uint64_t maxc = 0;
    for (const Bytes& b : nodes) {
        kn.update(b);
        maxc = std::max<uint64_t>(maxc, b[2]);
    }
    check(t.n == s["n"].as_u64() && hex(t.id()) == s["id"].as_str() && hex(t.top()) == s["top"].as_str(), tag + " n, id, top");
    check(t.depth() == s["depth"].as_u64() && t.levels[0].size() == s["leaves"].as_u64() && nodes.size() == s["node_count"].as_u64() &&
              maxc == s["max_children"].as_u64(),
          tag + " depth, leaves, nodes, max children");
    check_eq(join_u64(t.cuts), join_u64(u64s(s["cuts"])), tag + " cuts");
    check_eq(hex(kl.digest()), s["leaf_hashes_keccak"].as_str(), tag + " leaf hashes");
    check_eq(hex(kn.digest()), s["nodes_keccak"].as_str(), tag + " node bytes");
}

// the published range proof verifies to the right codes and ours is byte-identical
static void check_range_proof(const SeqTree& t, const Bytes& codes, const Value& rp, const std::string& tag) {
    const RangeProof pub = range_proof_from_json(rp);
    check(verify(pub) == slice(codes, pub.start, pub.end), tag + " range proof [" + std::to_string(pub.start) + "," +
                                                               std::to_string(pub.end) + ") verifies to the right codes");
    check_eq(to_json(prove(t, pub.start, pub.end)), py(rp), tag + " range proof byte-identical");
}

// the published path proof verifies through verify_symbol and ours is identical
static void check_path_proof(const SeqTree& t, const Value& pp, const std::string& tag) {
    const uint64_t pos = pp["pos"].as_u64();
    std::vector<Bytes> pnodes;
    for (const Value& x : pp["nodes"].arr) pnodes.push_back(unhex(x.as_str()));
    uint64_t off = 0;
    const uint8_t sym = verify_symbol(t.id(), t.profile, t.n, t.top(), pnodes, unhex(pp["leaf"].as_str()), pos, &off);
    check(sym == pp["symbol"].as_u64() && off == pp["leaf_offset"].as_u64(), tag + " path proof verifies (symbol, offset)");
    const PathProof mine = path_proof(t, pos);
    check(hexes(mine.nodes) == strs(pp["nodes"]) && hex(mine.leaf) == pp["leaf"].as_str() && mine.leaf_offset == pp["leaf_offset"].as_u64(),
          tag + " path proof byte-identical");
}

// ============================================================================ core_vectors.json
static double g_build_ms = -1;

static void run_core(const Value& V, std::vector<SeqTree>& trees) {
    const std::string F = "core";

    group(F, "keccak256");
    for (const Value& v : V["keccak256"].arr) {
        ++g_cur->vectors;
        guard("keccak", [&] { check_eq(hex(keccak256(unhex(v["in"].as_str()))), v["out"].as_str(), "keccak(" + trunc(v["in"].as_str(), 20) + ")"); });
    }

    group(F, "mix64");
    for (const Value& v : V["mix64"].arr) {
        ++g_cur->vectors;
        guard("mix64", [&] { check_eq(std::to_string(mix64(std::stoull(v["in"].as_str()))), v["out"].as_str(), "mix64(" + v["in"].as_str() + ")"); });
    }

    group(F, "seeds");
    for (const auto& kv : V["seeds"].obj) {
        ++g_cur->vectors;
        guard(kv.first, [&] { check_eq(std::to_string(seed(kv.first)), kv.second.as_str(), "seed(" + kv.first + ")"); });
    }
    guard("seg sigma", [&] {
        check(seg_params(Family::Nuc).sigma == std::stoull(V["seeds"]["anchor/nuc"].as_str()) &&
                  seg_params(Family::Aa).sigma == std::stoull(V["seeds"]["anchor/aa"].as_str()) &&
                  seg_params(Family::Byte).sigma == std::stoull(V["seeds"]["anchor/byte"].as_str()),
              "segmentation parameters use the published seeds");
    });

    group(F, "normalize");
    for (const Value& v : V["normalize"]["valid"].arr) {
        ++g_cur->vectors;
        guard("valid", [&] {
            std::vector<Run> mask;
            const int prof = static_cast<int>(v["profile"].as_i64());
            const Bytes codes = normalize(v["in"].as_str(), prof, &mask);
            check_eq(hex(codes), v["codes"].as_str(), "valid codes p" + std::to_string(prof));
            check_eq(runs_str(mask), runs_str(runs_of(v["mask"])), "valid mask p" + std::to_string(prof));
        });
    }
    for (const Value& v : V["normalize"]["invalid"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        check_throws([&] { normalize(v["in"].as_str(), prof); }, "invalid input rejected: " + hex(bytes_of(v["in"].as_str())));
    }

    group(F, "leaves");
    int li = 0;
    for (const Value& v : V["leaves"].arr) {
        ++g_cur->vectors;
        const std::string tag = "leaf[" + std::to_string(li++) + "]";
        guard(tag, [&] {
            const int prof = static_cast<int>(v["profile"].as_i64());
            const Family fam = family_of(prof);
            const Bytes codes = unhex(v["codes"].as_str()), leaf = unhex(v["leaf"].as_str());
            check_eq(hex(encode_leaf(fam, codes)), v["leaf"].as_str(), tag + " canonical encoding");
            check_eq(hex(leaf_hash(leaf)), v["leaf_hash"].as_str(), tag + " leaf hash");
            Bytes dec;
            const Family df = decode_leaf(leaf, dec);
            check(df == fam && dec == codes, tag + " strict decode");
            check(leaf_is_valid(codes.data(), codes.size(), fam, true) == v["valid_last"].as_bool(), tag + " valid as last");
            check(leaf_is_valid(codes.data(), codes.size(), fam, false) == v["valid_nonlast"].as_bool(), tag + " valid as non-last");
            bool sym_ok = true;
            for (size_t i = 0; i < codes.size(); ++i) sym_ok = sym_ok && leaf_symbol(leaf, i) == codes[i];
            check(sym_ok, tag + " random access (leaf_symbol)");
        });
    }

    group(F, "reject_leaves");
    int ri = 0;
    for (const Value& v : V["reject_leaves"].arr) {
        ++g_cur->vectors;
        const Bytes leaf = unhex(v.as_str());
        Bytes codes;
        check_throws([&] { decode_leaf(leaf, codes); }, "reject[" + std::to_string(ri++) + "] " + trunc(v.as_str(), 16));
    }

    group(F, "sequences");
    for (const Value& v : V["sequences"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        const uint64_t n = v["n"].as_u64();
        const std::string tag = std::string(profile_name(prof)) + "/" + std::to_string(n);
        guard(tag, [&] {
            const Value* pieces = v.find("pieces");
            const Bytes codes = (pieces && !pieces->is_null()) ? normalize(recipe(*pieces), prof) : unhex(v["codes"].as_str());
            check_eq(hex(keccak256(codes)), v["codes_keccak"].as_str(), tag + " codes (keccak)");
            const auto t0 = std::chrono::steady_clock::now();
            SeqTree t = build(codes, prof);
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (n == 150000) g_build_ms = ms;
            check_eq(join_u64(t.cuts), join_u64(u64s(v["cuts"])), tag + " cuts");
            std::vector<std::string> lh;
            for (const Item& it : t.levels[0]) lh.push_back(hex(it.hash));
            check_eq(join(lh), join(strs(v["leaf_hashes"])), tag + " leaf hashes");
            check_eq(join(hexes(t.node_list())), join(strs(v["nodes"])), tag + " nodes");
            check_eq(hex(t.top()), v["top"].as_str(), tag + " top");
            check_eq(hex(t.id()), v["id"].as_str(), tag + " id");
            check(t.depth() == v["depth"].as_u64(), tag + " depth");
            check_range_proof(t, codes, v["range_proof"], tag);
            const Value& pp = v["path_proof"];
            if (n > 0) {
                check_path_proof(t, pp, tag);
            } else {   // n = 0: no position exists; the vector carries the lone empty leaf
                const Bytes pleaf = unhex(pp["leaf"].as_str());
                Bytes c;
                check(leaf_hash(pleaf) == t.top() && decode_leaf(pleaf, c) == family_of(prof) && c.empty() && pp["symbol"].is_null(),
                      tag + " empty-sequence path proof (the lone empty leaf is the top)");
                check(t.objects.at(t.top()) == pleaf && pp["leaf_offset"].as_u64() == 0, tag + " empty-sequence leaf byte-identical");
            }
            trees.push_back(std::move(t));
        });
    }
}

// ============================================================================ layer_vectors.json
static void run_layers(const Value& V) {
    const std::string F = "layer";

    group(F, "record_flags");
    for (const Value& v : V["record_flags"].arr) {
        ++g_cur->vectors;
        guard("flag", [&] { check(record_flag(unhex(v["record"].as_str())) == v["flag"].as_bool(), "flag " + trunc(v["record"].as_str(), 18)); });
    }

    group(F, "list_tree");
    {
        const Value& v = V["list_tree"];
        g_cur->vectors = 1;
        guard("list", [&] {
            std::vector<Bytes> recs;
            for (const Value& x : v["records"].arr) recs.push_back(unhex(x.as_str()));
            const RTree rt = build_rtree(KIND_LIST, recs);
            check_eq(join_u64(rt.page_ends), join_u64(u64s(v["page_ends"])), "page_ends");
            check_eq(join(hexes(rt.page_list())), join(strs(v["pages"])), "pages");
            check_eq(join(hexes(rt.node_list())), join(strs(v["nodes"])), "nodes");
            check_eq(hex(rt.top()), v["top"].as_str(), "top");
            check_eq(hex(rt.id()), v["id"].as_str(), "id");
            check_eq(py(to_json_value(prove_index(rt, 17))), py(v["proof_17"]), "proof_17 byte-identical");
            check(verify_index(record_proof_from_json(v["proof_17"])) == recs[17], "proof_17 verifies to record 17");
        });
    }

    group(F, "map_tree");
    {
        const Value& v = V["map_tree"];
        g_cur->vectors = 1;
        guard("map", [&] {
            std::vector<Bytes> recs;
            for (const Value& k : v["keys"].arr) {
                const std::string key = k.as_str(), rev(key.rbegin(), key.rend());
                recs.push_back(map_record(key, bytes_of(rev)));
            }
            const RTree mp = build_rtree(KIND_MAP, recs);
            check_eq(hex(mp.id()), v["id"].as_str(), "id");
            check_eq(hex(mp.top()), v["top"].as_str(), "top");
            check_eq(py(to_json_value(lookup(mp, bytes_of("K00000x")))), py(v["absent_lookup"]), "absent_lookup byte-identical");
            check(!verify_lookup(lookup_from_json(v["absent_lookup"]), bytes_of("K00000x")).has_value(),
                  "absent_lookup verifies (the key is proven absent)");
        });
    }

    group(F, "assembly_tree");
    {
        const Value& v = V["assembly_tree"];
        g_cur->vectors = 1;
        guard("assembly", [&] {
            Hash a, b, m;
            a.fill(0x11);
            b.fill(0x22);
            m.fill(0x33);
            const std::vector<Bytes> recs = {assembly_record("chr1", a, 1000), assembly_record("chrM", b, 16569, &m)};
            check_eq(join(hexes(recs)), join(strs(v["records"])), "records");
            check_eq(hex(build_rtree(KIND_ASSEMBLY, recs).id()), v["id"].as_str(), "id");
            const AssemblyEntry e0 = parse_assembly_record(recs[0]), e1 = parse_assembly_record(recs[1]);
            check(e0.name == "chr1" && e0.id == a && e0.n == 1000 && !e0.mask && e1.name == "chrM" && e1.id == b &&
                      e1.n == 16569 && e1.mask && *e1.mask == m,
                  "records parse back");
        });
    }

    group(F, "empty_trees");
    for (const auto& kv : V["empty_trees"].obj) {
        ++g_cur->vectors;
        guard(kv.first, [&] { check_eq(hex(build_rtree(kind_from_name(kv.first), {}).id()), kv.second.as_str(), kv.first); });
    }

    group(F, "list_tree_bcap");
    {
        const Value& v = V["list_tree_bcap"];
        g_cur->vectors = 1;
        guard("bcap", [&] {
            std::vector<Bytes> recs;
            for (const Value& r : v["records"].arr) recs.push_back(Bytes(r[1].as_u64(), static_cast<uint8_t>(r[0].as_u64())));
            const RTree rt = build_rtree(KIND_LIST, recs);
            check_eq(join_u64(rt.page_ends), join_u64(u64s(v["page_ends"])), "page_ends (pages cut by B_CAP)");
            check_eq(hex(rt.top()), v["top"].as_str(), "top");
            check_eq(hex(rt.id()), v["id"].as_str(), "id");
        });
    }

    group(F, "page_reject");
    for (const Value& v : V["page_reject"].arr) {
        ++g_cur->vectors;
        const Bytes page = unhex(v["page"].as_str());
        check_throws([&] { decode_page(page); }, "reject: " + v["why"].as_str());
    }

    group(F, "assembly_reject");
    for (const Value& v : V["assembly_reject"].arr) {
        ++g_cur->vectors;
        const Bytes rec = unhex(v["record"].as_str());
        check_throws([&] { parse_assembly_record(rec); }, "reject: " + v["why"].as_str());
    }

    group(F, "varints");
    for (const Value& v : V["varints"].arr) {
        ++g_cur->vectors;
        guard("varint", [&] {
            const uint64_t x = v["value"].as_u64();
            check_eq(hex(uvarint(x)), v["uvarint"].as_str(), "uvarint(" + std::to_string(x) + ")");
            const Bytes b = unhex(v["uvarint"].as_str());
            size_t i = 0;
            const uint64_t back = read_uvarint(b.data(), b.size(), i);
            check(back == x && i == b.size(), "read_uvarint(" + v["uvarint"].as_str() + ")");
        });
    }

    group(F, "zigzag");
    for (const Value& v : V["zigzag"].arr) {
        ++g_cur->vectors;
        guard("zigzag", [&] {
            const int64_t s = v["shift"].as_i64();
            check(zigzag(s) == v["zigzag"].as_u64(), "zigzag(" + std::to_string(s) + ")");
            check(unzigzag(v["zigzag"].as_u64()) == s, "unzigzag(" + v["zigzag"].text + ")");
        });
    }

    group(F, "delta");
    {
        const Value& v = V["delta"];
        g_cur->vectors = 1;
        guard("delta", [&] {
            const Bytes base = normalize(recipe(v["base_pieces"]), DNA);
            check_eq(hex(keccak256(base)), v["base_keccak_codes"].as_str(), "base codes (keccak)");
            const std::vector<Edit> edits = edit_objs(v["edits"]);
            check_eq(join(hexes(to_records(edits, Family::Nuc))), join(strs(v["records"])), "records");
            check_eq(hex(build_delta(edits, Family::Nuc).id()), v["id"].as_str(), "id");
            std::vector<Bytes> recs;
            for (const Value& r : v["records"].arr) recs.push_back(unhex(r.as_str()));
            check(from_records(recs, Family::Nuc) == edits, "records decode to the edits");
            check_eq(hex(build(apply_edits(base, edits), DNA).id()), v["result_id"].as_str(), "apply -> result_id");
        });
    }

    group(F, "delta_reject");
    int di = 0;
    for (const Value& v : V["delta_reject"].arr) {
        ++g_cur->vectors;
        const Bytes r = unhex(v.as_str());
        check_throws([&] { from_records({r}, Family::Nuc); }, "reject[" + std::to_string(di++) + "] " + v.as_str());
    }

    group(F, "delta_families");
    for (const Value& v : V["delta_families"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        const std::string tag = profile_name(prof);
        guard(tag, [&] {
            const Family fam = family_of(prof);
            const Bytes base = unhex(v["base"].as_str());
            const std::vector<Edit> edits = edit_objs(v["edits"]);
            check_eq(join(hexes(to_records(edits, fam))), join(strs(v["records"])), tag + " records");
            check_eq(hex(build_delta(edits, fam).id()), v["id"].as_str(), tag + " delta id");
            std::vector<Bytes> recs;
            for (const Value& r : v["records"].arr) recs.push_back(unhex(r.as_str()));
            check(from_records(recs, fam) == edits, tag + " records decode to the edits");
            check_eq(hex(build(apply_edits(base, edits), prof).id()), v["result_id"].as_str(), tag + " apply -> result_id");
        });
    }

    group(F, "normalize_edit");
    {
        const Bytes base = unhex(V["normalize_edit"]["base"].as_str());
        for (const Value& c : V["normalize_edit"]["cases"].arr) {
            ++g_cur->vectors;
            guard("case", [&] {
                const Edit in = edit_of(c["in"]);
                check_eq(edits_str({normalize_edit(base, in)}), edits_str({edit_of(c["out"])}), "normalize_edit" + edits_str({in}));
            });
        }
    }

    group(F, "merge3");
    {
        const Bytes base = unhex(V["merge3"]["base"].as_str());
        for (const Value& c : V["merge3"]["cases"].arr) {
            ++g_cur->vectors;
            guard("merge3", [&] {
                const std::vector<Edit> o = edits_of(c["ours"]), t = edits_of(c["theirs"]);
                const Value* pf = c.find("prefer");
                const std::string prefer = pf && !pf->is_null() ? pf->as_str() : "";
                const MergeResult m = merge3(base, o, t, prefer_of(prefer));
                const std::string tag = edits_str(o) + " + " + edits_str(t) + (prefer.empty() ? "" : " prefer " + prefer);
                check_eq(merged_str(m), want_merged(c["merged"]), "merged " + tag);
                check(m.conflicts.size() == c["conflicts"].as_u64(), "conflicts " + tag);
            });
        }
    }

    group(F, "liftover");
    {
        const Lifter lf(edits_of(V["liftover"]["edits"]));
        for (const Value& c : V["liftover"]["cases"].arr) {
            ++g_cur->vectors;
            guard("case", [&] {
                const uint64_t a = c["in"][0].as_u64(), b = c["in"][1].as_u64();
                const std::string iv = "[" + std::to_string(a) + "," + std::to_string(b) + ")";
                check_eq(iv_str(lf.interval(a, b, true)), iv_want(c["strict"]), "strict " + iv);
                check_eq(iv_str(lf.interval(a, b, false)), iv_want(c["loose"]), "loose " + iv);
            });
        }
    }

    group(F, "receipts");
    {
        const Value& v = V["receipts"];
        const Bytes x = unhex(v["input_codes"].as_str());
        const Hash xid = build(x, DNA).id();
        for (const Value& c : v["cases"].arr) {
            ++g_cur->vectors;
            const std::string tag = c["op"].as_str();
            guard(tag, [&] {
                const int op = op_from_name(c["op"].as_str());
                const Bytes params = unhex(c["params"].as_str());
                check_eq(hex(xid), c["inputs"][0].as_str(), tag + " input id");
                // APPLY: the delta named by the parameter, read from its records (which must hash to it)
                DeltaResolver resolve = [&](const Hash& rid, Family fam) {
                    std::vector<Bytes> recs;
                    for (const Value& r : c.at("delta_records").arr) recs.push_back(unhex(r.as_str()));
                    if (build_rtree(KIND_DELTA, recs).id() != rid) throw Error("unknown delta");
                    return from_records(recs, fam);
                };
                const SeqValue out = run_op(op, {SeqValue{DNA, x}}, params, resolve);
                const Hash oid = build(out.codes, out.profile).id();
                check_eq(hex(oid), c["output"].as_str(), tag + " output id");
                check_eq(hex(receipt_id(op, {xid}, params, oid)), c["receipt"].as_str(), tag + " receipt id");
            });
        }
        for (const Value& r : v["reject"].arr) {
            ++g_cur->vectors;
            const int op = op_from_name(r["op"].as_str());
            const std::vector<SeqValue> ins(r["n_inputs"].as_u64(), SeqValue{DNA, x});
            const Bytes params = unhex(r["params"].as_str());
            check_throws([&] { run_op(op, ins, params); }, "refused: " + r["op"].as_str() + ", " + r["why"].as_str());
        }
    }

    group(F, "commits");
    {
        const Value& v = V["commits"];
        g_cur->vectors = 1;
        guard("commits", [&] {
            const std::string mj = v["meta_json"].as_str();
            check_eq(canonical_json(parse_metadata_json(mj)), mj, "canonical JSON of the published metadata");
            Value meta = Value::object();
            meta.set("agent", Value::string("vector-gen"));
            meta.set("message", Value::string("first"));
            meta.set("tool", Value::string("gl1seq/3.0.0"));
            meta.set("n", Value::integer(7));
            check_eq(canonical_json(meta), mj, "canonical JSON of the metadata object");
            const Hash md = meta_digest(meta);
            check_eq(hex(md), v["meta_digest"].as_str(), "meta digest");
            const Hash xid = build(unhex(V["receipts"]["input_codes"].as_str()), DNA).id();
            Address a1, a2, a3;
            a1.fill(0x01);
            a2.fill(0x02);
            a3.fill(0x03);
            Hash p2;
            p2.fill(0x07);
            const Hash c1 = commit_id(xid, {}, a1, 1700000000, md);
            check_eq(hex(c1), v["c1"].as_str(), "c1 (no parent)");
            check_eq(hex(commit_id(xid, {c1, p2}, a2, 1700000100, md)), v["c2"].as_str(), "c2 (two parents)");
            std::vector<Hash> parents;
            for (const Value& p : v["c8_parents"].arr) parents.push_back(hash_from_hex(p.as_str()));
            check_eq(hex(commit_id(xid, parents, a3, 1700000200, md)), v["c8"].as_str(), "c8 (eight parents)");
            std::vector<Hash> too_many;
            for (uint64_t i = 1; i <= v["reject_parents"].as_u64(); ++i) {
                Hash p;
                p.fill(static_cast<uint8_t>(i));
                too_many.push_back(p);
            }
            check_throws([&] { commit_id(xid, too_many, a3, 1700000200, md); }, std::to_string(too_many.size()) + " parents refused");
        });
    }

    group(F, "canonical_json");
    {
        const Value& v = V["canonical_json"];
        for (const Value& a : v["accept"].arr) {
            ++g_cur->vectors;
            guard("accept", [&] {
                const std::string want = a["json"].as_str();
                check_eq(canonical_json(a["meta"]), want, "canonical text of " + trunc(py(a["meta"]), 50));
                check_eq(hex(meta_digest(a["meta"])), a["digest"].as_str(), "digest of " + trunc(want, 50));
                check_eq(canonical_json(parse_metadata_json(want)), want, "canonical text read back is a fixed point: " + trunc(want, 50));
            });
        }
        for (const Value& r : v["reject"].arr) {
            ++g_cur->vectors;
            const std::string text = r["json"].as_str();
            check_throws([&] { parse_metadata_json(text); }, "refused text: " + r["why"].as_str());
        }
        for (const Value& r : v["reject_bytes"].arr) {
            ++g_cur->vectors;
            const Bytes b = unhex(r["hex"].as_str());
            check_throws([&] { parse_metadata_json(std::string(b.begin(), b.end())); }, "refused bytes: " + r["why"].as_str());
        }
        for (const Value& a : v["text_accept"].arr) {
            ++g_cur->vectors;
            const std::string text = a["text"].as_str();
            guard(text, [&] {
                const Value meta = parse_metadata_json(text);
                check_eq(canonical_json(meta), a["json"].as_str(), "text read as metadata: " + trunc(text, 50));
                check_eq(hex(meta_digest(meta)), a["digest"].as_str(), "digest of the text " + trunc(text, 50));
            });
        }
    }

    group(F, "views");
    {
        const Value& v = V["views"];
        g_cur->vectors = 1;
        guard("view", [&] {
            check_eq(hex(view_id(hash_from_hex(v["seq"].as_str()), {{KIND_MASK, hash_from_hex(v["mask"].as_str())}})), v["id"].as_str(), "view id");
        });
    }

    group(F, "aliases");
    for (const Value& v : V["aliases"].arr) {
        ++g_cur->vectors;
        guard("alias", [&] {
            const int prof = static_cast<int>(v["profile"].as_i64());
            const Bytes codes = normalize(v["letters"].as_str(), prof);
            const std::string tag = v["letters"].as_str() + " (" + profile_name(prof) + ")";
            check_eq(opt_str(refget_id(codes, prof)), val_str(v["refget"]), "refget " + tag);
            check_eq(opt_str(md5_id(codes, prof)), val_str(v["md5"]), "md5 " + tag);
        });
    }

    group(F, "mask_layer");
    {
        const Value& v = V["mask_layer"];
        g_cur->vectors = 1;
        guard("mask_layer", [&] {
            const Bytes ms = normalize(recipe(v["pieces"]), DNA);
            check_eq(hex(keccak256(ms)), v["codes_keccak"].as_str(), "codes (keccak)");
            const SeqTree t = build(ms, DNA);
            check_eq(hex(t.id()), v["seq_id"].as_str(), "seq id");
            check_eq(join_u64(t.cuts), join_u64(u64s(v["cuts"])), "cuts");
            const std::vector<Run> runs = runs_of(v["runs"]);
            const std::vector<Bytes> recs = mask_track(t.cuts, runs);
            check_eq(join(hexes(recs)), join(strs(v["records"])), "records");
            check_eq(hex(build_rtree(KIND_MASK, recs).id()), v["id"].as_str(), "id");
            check_eq(runs_str(mask_track_runs(t.cuts, recs)), runs_str(runs), "records read back as the runs");
        });
    }

    group(F, "mask_bitmap");
    {
        const Value& v = V["mask_bitmap"];
        g_cur->vectors = 1;
        guard("mask_bitmap", [&] {
            std::string letters;
            for (int i = 0; i < 8192; ++i) letters += "nN";
            std::vector<Run> mask;
            const Bytes codes = normalize(letters, DNA, &mask);
            const SeqTree t = build(codes, DNA);
            check_eq(hex(t.id()), v["seq_id"].as_str(), "seq id");
            check_eq(join_u64(t.cuts), join_u64(u64s(v["cuts"])), "cuts");
            check(mask.size() == v["runs"].as_u64(), "runs");
            const std::vector<Bytes> recs = mask_track(t.cuts, mask);
            check(recs.size() == 1 && recs[0].size() == v["record_bytes"].as_u64() && recs[0].size() <= MAX_RECORD, "record bytes");
            check_eq(hex(keccak256(recs[0])), v["record_keccak"].as_str(), "record keccak");
            check_eq(hex(build_rtree(KIND_MASK, recs).id()), v["id"].as_str(), "id");
            check(parse_mask_record(recs[0], t.cuts[0]) == mask, "bitmap reads back as the runs");
        });
    }

    group(F, "mask_records");
    {
        const Value& v = V["mask_records"];
        for (const Value& a : v["accept"].arr) {
            ++g_cur->vectors;
            guard("accept", [&] {
                const uint64_t L = a["leaf_len"].as_u64();
                const Bytes rec = unhex(a["record"].as_str());
                const std::vector<Run> runs = runs_of(a["runs"]);
                check_eq(runs_str(parse_mask_record(rec, L)), runs_str(runs), "accept parse " + trunc(a["record"].as_str(), 18));
                check_eq(hex(mask_record(runs, L)), a["record"].as_str(), "accept encode " + std::to_string(runs.size()) + " runs");
            });
        }
        for (const Value& r : v["reject"].arr) {
            ++g_cur->vectors;
            const Bytes rec = unhex(r["record"].as_str());
            const uint64_t L = r["leaf_len"].as_u64();
            check_throws([&] { parse_mask_record(rec, L); }, "reject: " + r["why"].as_str());
        }
    }
}

// ============================================================================ extra_vectors.json
static void run_extra(const Value& V) {
    const std::string F = "extra";

    group(F, "segmentation");
    for (const Value& v : V["segmentation"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        const std::string tag = profile_name(prof);
        guard(tag, [&] {
            const Family fam = family_of(prof);
            const Bytes c = normalize(recipe(v["pieces"]), prof);
            const std::vector<uint64_t> an = anchors(c.data(), c.size(), seg_params(fam));
            bool planted = true;
            for (const Value& a : v["anchors"].arr) planted = planted && std::binary_search(an.begin(), an.end(), a.as_u64());
            check(planted, tag + " anchors at Lmin-1 and at 2 Lmin-2");
            check_summary(build(c, prof), v["tree"], tag);
            for (const Value& s : v["segments"].arr) {
                const uint64_t a = s["start"].as_u64(), b = s["end"].as_u64();
                const std::string seg = tag + " segment [" + std::to_string(a) + "," + std::to_string(b) + ")";
                check(leaf_is_valid(c.data() + a, b - a, fam, true) == s["valid_last"].as_bool() &&
                          leaf_is_valid(c.data() + a, b - a, fam, false) == s["valid_nonlast"].as_bool(),
                      seg + " validity as last and non-last");
            }
        });
    }

    group(F, "big_trees");
    for (const Value& v : V["big_trees"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        const std::string tag = std::string(profile_name(prof)) + "/" + v["tree"]["n"].text;
        guard(tag, [&] {
            const Bytes c = normalize(recipe(v["pieces"]), prof);
            const SeqTree t = build(c, prof);
            check_summary(t, v["tree"], tag);
            for (const Value& rp : v["range_proofs"].arr) check_range_proof(t, c, rp, tag);
            for (const Value& pp : v["path_proofs"].arr) check_path_proof(t, pp, tag);
        });
    }

    group(F, "pages");
    for (const Value& v : V["pages"].arr) {
        ++g_cur->vectors;
        const int kind = static_cast<int>(v["kind"].as_i64());
        if (v["valid"].as_bool()) {
            const std::string tag = std::string(kind_name(kind)) + " seed " + v["seed"].text;
            guard(tag, [&] {
                const std::vector<uint64_t> sizes = u64s(v["sizes"]);
                uint64_t total = 0;
                for (uint64_t s : sizes) total += s;
                const Bytes data = stream(v["seed"].as_u64(), total);
                std::vector<Bytes> recs;
                uint64_t off = 0;
                for (uint64_t s : sizes) {
                    recs.push_back(slice(data, off, off + s));
                    off += s;
                }
                const Value* sorted = v.find("sorted");
                if (sorted && sorted->as_bool()) std::sort(recs.begin(), recs.end());
                const RTree rt = build_rtree(kind, recs);
                check_eq(join_u64(rt.page_ends), join_u64(u64s(v["page_ends"])), tag + " page ends");
                check_eq(hex(rt.id()), v["id"].as_str(), tag + " id");
            });
        } else {
            std::vector<Bytes> recs;
            for (const Value& r : v["records"].arr) recs.push_back(unhex(r.as_str()));
            check_throws([&] { build_rtree(kind, recs); }, std::string(kind_name(kind)) + " records refused");
        }
    }

    group(F, "leaf_decode");
    int ld = 0;
    for (const Value& v : V["leaf_decode"].arr) {
        ++g_cur->vectors;
        const std::string tag = "leaf[" + std::to_string(ld++) + "] " + trunc(v["leaf"].as_str(), 24);
        guard(tag, [&] {
            const Bytes leaf = unhex(v["leaf"].as_str());
            Bytes codes;
            Family f = Family::Nuc;
            const bool ok = accepts([&] { f = decode_leaf(leaf, codes); });
            if (!v["ok"].as_bool()) {
                check(!ok, tag + " rejected");
            } else {
                check(ok && family_name(f) == v["family"].as_str() && hex(codes) == v["codes"].as_str(), tag + " decoded");
            }
        });
    }

    group(F, "mask_parse");
    int mp = 0;
    for (const Value& v : V["mask_parse"].arr) {
        ++g_cur->vectors;
        const std::string tag = "record[" + std::to_string(mp++) + "] " + trunc(v["record"].as_str(), 24) + " L=" + v["leaf_len"].text;
        guard(tag, [&] {
            const Bytes rec = unhex(v["record"].as_str());
            const std::optional<uint64_t> L = v["leaf_len"].is_null() ? std::nullopt : std::optional<uint64_t>(v["leaf_len"].as_u64());
            std::vector<Run> runs;
            const bool ok = accepts([&] { runs = parse_mask_record(rec, L); });
            if (!v["ok"].as_bool()) check(!ok, tag + " rejected");
            else check(ok && runs_str(runs) == runs_str(runs_of(v["runs"])), tag + " parsed");
        });
    }

    group(F, "mask_forms");
    for (const Value& v : V["mask_forms"].arr) {
        ++g_cur->vectors;
        const uint64_t L = v["leaf_len"].as_u64();
        const std::vector<Run> runs = runs_of(v["runs"]);
        const std::string tag = "L=" + std::to_string(L) + ", " + std::to_string(runs.size()) + " runs";
        guard(tag, [&] {
            check_eq(hex(mask_record(runs, L)), v["record"].as_str(), tag + " form chosen");
            check(parse_mask_record(unhex(v["record"].as_str()), L) == runs, tag + " reads back");
        });
    }

    group(F, "delta_records");
    int dr = 0;
    for (const Value& v : V["delta_records"].arr) {
        ++g_cur->vectors;
        const std::string tag = "record[" + std::to_string(dr++) + "] " + trunc(v["record"].as_str(), 24);
        guard(tag, [&] {
            const Bytes rec = unhex(v["record"].as_str());
            DeltaRecord d;
            const bool ok = accepts([&] { d = decode_delta_record(rec, Family::Nuc); });
            if (!v["ok"].as_bool()) {
                check(!ok, tag + " rejected");
            } else {
                check(ok && d.pos == v["pos"].as_u64() && d.del == v["del"].as_u64() && d.shift == v["shift"].as_i64() &&
                          hex(d.ins) == v["ins"].as_str(),
                      tag + " decoded");
            }
        });
    }

    group(F, "uvarint_decode");
    for (const Value& v : V["uvarint_decode"].arr) {
        ++g_cur->vectors;
        const std::string tag = v["bytes"].as_str();
        guard(tag, [&] {
            const Bytes b = unhex(v["bytes"].as_str());
            size_t i = 0;
            uint64_t x = 0;
            const bool ok = accepts([&] { x = read_uvarint(b.data(), b.size(), i); });
            if (!v["ok"].as_bool()) check(!ok, tag + " rejected");
            else check(ok && std::to_string(x) == v["value"].as_str() && i == v["end"].as_u64(), tag + " decoded");
        });
    }

    group(F, "normalize_edits");
    for (const Value& v : V["normalize_edits"].arr) {
        ++g_cur->vectors;
        const Bytes base = unhex(v["base"].as_str());
        const std::vector<Edit> es = edits_of(v["edits"]);
        const std::string tag = hex(base) + " " + edits_str(es);
        guard(tag, [&] {
            check_eq(edits_str(normalize_edits(base, es)), edits_str(edits_of(v["normalized"])), "script " + tag);
            const uint64_t los[4] = {0, 3, 7, 100};
            const Value& single = v["single"];
            bool ok = single.size() == std::min<size_t>(es.size(), 4);
            for (size_t k = 0; ok && k < single.size(); ++k)
                ok = edits_str({normalize_edit(base, es[k], los[k])}) == edits_str(edits_of(single[k]));
            check(ok, "single edits (lo = 0, 3, 7, 100) " + tag);
        });
    }

    group(F, "liftover");
    for (const Value& v : V["liftover"].arr) {
        ++g_cur->vectors;
        const std::vector<Edit> es = edits_of(v["edits"]);
        const std::string tag = trunc(edits_str(es), 60);
        guard(tag, [&] {
            const Lifter lf(es);
            bool ok = true;
            std::string bad;
            for (const Value& q : v["intervals"].arr) {
                const uint64_t a = q["in"][0].as_u64(), b = q["in"][1].as_u64();
                if (iv_str(lf.interval(a, b, true)) != iv_want(q["strict"]) || iv_str(lf.interval(a, b, false)) != iv_want(q["loose"])) {
                    ok = false;
                    bad = "[" + std::to_string(a) + "," + std::to_string(b) + ")";
                }
            }
            check(ok, "intervals through " + tag, bad);
            bool pts = true;
            for (const Value& p : v["points"].arr) {
                const std::optional<int64_t> y = lf.point(p[0].as_u64());
                pts = pts && (p[1].is_null() ? !y.has_value() : (y.has_value() && *y == p[1].as_i64()));
            }
            check(pts, "points through " + tag);
        });
    }

    group(F, "merge3");
    for (const Value& v : V["merge3"].arr) {
        ++g_cur->vectors;
        const Bytes base = unhex(v["base"].as_str());
        const std::vector<Edit> o = edits_of(v["ours"]), t = edits_of(v["theirs"]);
        const std::string tag = hex(base) + " " + edits_str(o) + " + " + edits_str(t);
        guard(tag, [&] {
            for (const char* pf : {"none", "ours", "theirs"}) {
                const Value& want = v["results"][pf];
                const MergeResult m = merge3(base, o, t, prefer_of(pf));
                check(merged_str(m) == want_merged(want["merged"]) && m.conflicts.size() == want["conflicts"].as_u64(),
                      std::string("prefer ") + pf + ": " + tag, "got " + merged_str(m));
            }
        });
    }

    group(F, "derivations");
    {
        const Value& v = V["derivations"];
        guard("codon table", [&] {
            ++g_cur->vectors;
            Bytes table;
            for (uint8_t a = 0; a < 16; ++a)
                for (uint8_t b = 0; b < 16; ++b)
                    for (uint8_t c = 0; c < 16; ++c) table.push_back(translate_codon(a, b, c));
            check_eq(render(table, PROTEIN), v["codon_table"].as_str(), "translation of all 4,096 IUPAC codons");
        });
        const Bytes x = normalize(v["x"].as_str(), DNA), y = normalize(v["y"].as_str(), DNA);
        const std::vector<Edit> delta_edits = edits_of(v["delta_edits"]);
        guard("delta", [&] { check_eq(hex(build_delta(delta_edits, Family::Nuc).id()), v["delta_id"].as_str(), "delta id"); });
        for (const Value& c : v["cases"].arr) {
            ++g_cur->vectors;
            const int op = static_cast<int>(c["op"].as_i64());
            const std::string tag = std::string(op_name(op)) + " " + c["params"].as_str();
            guard(tag, [&] {
                std::vector<SeqValue> ins;
                std::vector<std::string> ids;
                std::vector<Hash> idh;
                for (const Value& in : c["inputs"].arr) {
                    ins.push_back(SeqValue{static_cast<int>(in[1].as_i64()), in[0].as_str() == "x" ? x : y});
                    idh.push_back(build(ins.back().codes, ins.back().profile).id());
                    ids.push_back(hex(idh.back()));
                }
                check(ids == strs(c["input_ids"]), tag + " input ids");
                DeltaResolver resolve = [&](const Hash& rid, Family fam) {
                    const RTree dt = build_delta(delta_edits, fam);
                    if (dt.id() != rid) throw Error("unknown delta");
                    return from_records(dt.records, fam);
                };
                const Bytes params = unhex(c["params"].as_str());
                const SeqValue out = run_op(op, ins, params, resolve);
                const Hash oid = build(out.codes, out.profile).id();
                check(out.profile == c["output_profile"].as_i64() && hex(keccak256(out.codes)) == c["output_codes_keccak"].as_str(),
                      tag + " output profile and codes");
                check_eq(hex(oid), c["output"].as_str(), tag + " output id");
                check_eq(hex(receipt_id(op, idh, params, oid)), c["receipt"].as_str(), tag + " receipt id");
            });
        }
    }

    group(F, "metadata");
    {
        const Value& v = V["metadata"];
        for (const Value& c : v["canonical"].arr) {
            ++g_cur->vectors;
            const std::string tag = trunc(c["input"].as_str(), 50);
            guard(tag, [&] {
                const Value meta = parse_metadata_json(c["input"].as_str());
                check_eq(canonical_json(meta), c["canonical"].as_str(), "canonical text of " + tag);
                check_eq(hex(meta_digest(meta)), c["digest"].as_str(), "digest of " + tag);
            });
        }
        for (const Value& r : v["rejects"].arr) {
            ++g_cur->vectors;
            const std::string text = r.as_str();
            check_throws([&] { parse_metadata_json(text); }, "refused text: " + trunc(text, 60));
        }
        for (const Value& r : v["rejects_utf8"].arr) {
            ++g_cur->vectors;
            const Bytes b = unhex(r.as_str());
            check_throws([&] { parse_metadata_json(std::string(b.begin(), b.end())); }, "refused bytes: " + r.as_str());
        }
        for (const Value& a : v["text_accept"].arr) {
            ++g_cur->vectors;
            const std::string text = a["text"].as_str();
            guard(text, [&] {
                const Value meta = parse_metadata_json(text);
                check_eq(canonical_json(meta), a["canonical"].as_str(), "text read as metadata: " + trunc(text, 50));
                check_eq(hex(meta_digest(meta)), a["digest"].as_str(), "digest of the text " + trunc(text, 50));
            });
        }
        for (const Value& c : v["commits"].arr) {
            ++g_cur->vectors;
            guard("commit", [&] {
                std::vector<Hash> parents;
                for (const Value& p : c["parents"].arr) parents.push_back(hash_from_hex(p.as_str()));
                Address author;
                const Bytes ab = unhex(c["author"].as_str());
                if (ab.size() != author.size()) throw Error("author is 20 bytes");
                std::copy(ab.begin(), ab.end(), author.begin());
                check_eq(hex(commit_id(hash_from_hex(c["tree"].as_str()), parents, author, c["time"].as_u64(), hash_from_hex(c["meta"].as_str()))),
                         c["id"].as_str(), "commit with " + std::to_string(parents.size()) + " parents");
            });
        }
        for (const Value& c : v["views"].arr) {
            ++g_cur->vectors;
            guard("view", [&] {
                std::vector<std::pair<int, Hash>> layers;
                for (const Value& l : c["layers"].arr) layers.push_back({static_cast<int>(l[0].as_i64()), hash_from_hex(l[1].as_str())});
                check_eq(hex(view_id(hash_from_hex(c["seq"].as_str()), layers)), c["id"].as_str(),
                         "view with " + std::to_string(layers.size()) + " layers");
            });
        }
    }

    group(F, "aliases");
    for (const Value& v : V["aliases"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        const std::string tag = "'" + v["letters"].as_str() + "' (" + profile_name(prof) + ")";
        guard(tag, [&] {
            const Bytes codes = normalize(v["letters"].as_str(), prof);
            check(opt_str(refget_id(codes, prof)) == val_str(v["refget"]) && opt_str(md5_id(codes, prof)) == val_str(v["md5"]),
                  "refget and md5 of " + tag);
        });
    }

    group(F, "cids");
    for (const Value& v : V["cids"].arr) {
        ++g_cur->vectors;
        guard("cid", [&] {
            Bytes pre = unhex(v["object"].as_str());
            if (v["leaf"].as_bool()) pre.insert(pre.begin(), D_LEAF);
            check_eq(cid_raw_keccak(pre), v["cid"].as_str(), std::string("CID of a ") + (v["leaf"].as_bool() ? "leaf" : "node"));
        });
    }

    group(F, "proof_reject");
    {
        const Value& v = V["proof_reject"];
        for (const Value& c : v["range"].arr) {
            ++g_cur->vectors;
            check_throws([&] { verify(range_proof_from_json(c["proof"])); }, "range proof refused: " + c["why"].as_str());
            check_throws([&] { verify_range_json(c["proof"]); }, "range proof refused by the strict JSON reader: " + c["why"].as_str());
        }
        for (const Value& c : v["path"].arr) {
            ++g_cur->vectors;
            check_throws([&] {
                std::vector<Bytes> nodes;
                for (const Value& x : c["nodes"].arr) nodes.push_back(unhex(x.as_str()));
                verify_symbol(hash_from_hex(c["id"].as_str()), static_cast<int>(c["profile"].as_i64()), c["n"].as_u64(),
                              hash_from_hex(c["top"].as_str()), nodes, unhex(c["leaf"].as_str()), c["pos"].as_u64());
            }, "path proof refused: " + c["why"].as_str());
        }
        for (const Value& c : v["record"].arr) {
            ++g_cur->vectors;
            check_throws([&] { verify_index(record_proof_from_json(c["proof"])); }, "record proof refused: " + c["why"].as_str());
        }
        for (const Value& c : v["lookup"].arr) {
            ++g_cur->vectors;
            check_throws([&] { verify_lookup(lookup_from_json(c["result"]), unhex(c["key"].as_str())); },
                         "lookup refused: " + c["why"].as_str());
        }
    }
}

// ============================================================================ splice_vectors.json (SPEC 3.1)
struct SpliceInput {
    int profile = DNA;
    Bytes codes;
    SeqTree tree;
};

static std::string sorted_json(const Value& v) { return json::dumps(v, true); }

static void binary_decode(const Bytes& b) {   // gl1seq.binary.decode: dispatch on the kind byte
    if (binary_kind(b.data(), b.size()) == BIN_KIND_RANGE) decode_proof(b);
    else decode_any_certificate(b);           // kind 0x03 compact, anything else kind 0x02
}

static const Value* named(const Value& arr, const std::string& name) {
    for (const Value& x : arr.arr)
        if (x["name"].as_str() == name) return &x;
    return nullptr;
}
static const Value& named_at(const Value& arr, const std::string& name) {
    const Value* x = named(arr, name);
    if (!x) throw JsonError("no vector named " + name);
    return *x;
}

static void run_cert_selfchecks(const Value& V, const std::map<std::string, SpliceInput>& inputs);
static void run_spec31_selfchecks(const Value& V, const std::map<std::string, SpliceInput>& inputs);

// coordinate maps and lifted intervals in the vectors' layout
static Value segment_json(const MapSegment& g) {      // [out start, out end, input or null, input start]
    Value v = Value::array();
    v.push(Value::uinteger(g.out_start));
    v.push(Value::uinteger(g.out_end));
    v.push(g.literal ? Value::null() : Value::uinteger(g.input));
    v.push(Value::uinteger(g.in_start));
    return v;
}
static Value lifted_json(const std::vector<std::vector<Interval>>& lists) {
    Value v = Value::array();
    for (const std::vector<Interval>& l : lists) {
        Value x = Value::array();
        for (const Interval& iv : l) {
            Value p = Value::array();
            p.push(Value::uinteger(iv.first));
            p.push(Value::uinteger(iv.second));
            x.push(std::move(p));
        }
        v.push(std::move(x));
    }
    return v;
}
static std::vector<Interval> intervals_of(const Value& arr) {
    std::vector<Interval> out;
    for (const Value& x : arr.arr) out.push_back({x[0].as_u64(), x[1].as_u64()});
    return out;
}

static void run_splice(const Value& V) {
    const std::string F = "splice";
    std::map<std::string, SpliceInput> inputs;

    group(F, "inputs");
    for (const auto& kv : V["inputs"].obj) {
        ++g_cur->vectors;
        guard(kv.first, [&] {
            SpliceInput in;
            in.profile = static_cast<int>(kv.second["profile"].as_i64());
            in.codes = normalize(recipe(kv.second["recipe"]), in.profile);
            in.tree = build(in.codes, in.profile);
            check_eq(hex(in.tree.id()), V["input_ids"][kv.first].as_str(), kv.first + " id (recipe built)");
            check(in.tree.depth() == V["input_depths"][kv.first].as_u64(), kv.first + " depth");
            inputs[kv.first] = std::move(in);
        });
    }

    // the canonical tree of each piece table, built from the concatenation (the splice engine is
    // an optimization the port does not need)
    group(F, "splice");
    for (const Value& c : V["splice"].arr) {
        ++g_cur->vectors;
        const std::string name = c["name"].as_str();
        guard(name, [&] {
            const int prof = static_cast<int>(c["profile"].as_i64());
            Bytes value;
            for (const Value& p : c["pieces"].arr) {
                if (const Value* x = p.find("codes")) {
                    const Bytes lit = unhex(x->as_str());
                    value.insert(value.end(), lit.begin(), lit.end());
                    continue;
                }
                const SpliceInput& in = inputs.at(p["input"].as_str());
                const uint64_t s = p["start"].as_u64(), e = p["end"].as_u64();
                if (in.profile != prof || s > e || e > in.codes.size()) throw Error("piece outside its input");
                value.insert(value.end(), in.codes.begin() + static_cast<std::ptrdiff_t>(s), in.codes.begin() + static_cast<std::ptrdiff_t>(e));
            }
            const SeqTree t = build(value, prof);
            const Value& o = c["output"];
            check(t.n == o["n"].as_u64(), name + " n");
            check_eq(hex(t.top()), o["top"].as_str(), name + " top");
            check_eq(hex(t.id()), o["id"].as_str(), name + " id");
        });
    }

    group(F, "certificates");
    for (const Value& a : V["certificates"]["accept"].arr) {
        ++g_cur->vectors;
        const std::string name = a["name"].as_str();
        guard(name, [&] {
            const Value& cj = a["certificate"];
            const SpliceCertificate c = certificate_from_json(cj);
            const CertSummary s = verify_certificate(c);
            check_eq(hex(s.output), cj["output"]["id"].as_str(), "accepted: " + name);
            const Value* sp = named(V["splice"], name);
            check(sp && hex(s.output) == (*sp)["output"]["id"].as_str() && s.n == (*sp)["output"]["n"].as_u64(),
                  name + ": the certified output is the splice of the same name");
            // the work of the walk (§9.1 work bounds): the reference's counts, and a step budget of
            // exactly that many steps suffices while one fewer does not
            if (const Value* w = a.find("walk")) {
                check(s.steps == (*w)["steps"].as_u64() && s.symbols_compared == (*w)["symbols_compared"].as_u64(),
                      name + ": " + std::to_string(s.steps) + " steps and " + std::to_string(s.symbols_compared) +
                          " symbols compared, as the reference counts them",
                      "reference: " + py(*w));
                if (s.steps)
                    check_eq(refusal([&] { verify_certificate(c, UINT64_MAX, s.steps - 1); }).value_or("(accepted)"),
                             "certificate needs more than " + std::to_string(s.steps - 1) + " walk steps",
                             name + ": refused with a budget of one step fewer");
                check(accepts([&] { verify_certificate(c, UINT64_MAX, s.steps); }), name + ": accepted with a budget of exactly its steps");
            }
        });
    }
    for (const Value& r : V["certificates"]["reject"].arr) {
        ++g_cur->vectors;
        const std::string name = r["name"].as_str();
        guard(name, [&] {
            const std::optional<std::string> why = refusal([&] { verify_certificate(certificate_from_json(r["certificate"])); });
            check(why.has_value(), "refused: " + name + " (" + r["why"].as_str() + ")");
            check_eq(why.value_or("(accepted)"), r["error"].as_str(), name + ": refused at the reference's step (same error)");
        });
    }

    group(F, "receipts");
    for (const Value& a : V["receipts"]["accept"].arr) {
        ++g_cur->vectors;
        const std::string name = a["name"].as_str();
        guard(name, [&] {
            const ReceiptSummary s = verify_receipt_bundle(a["bundle"]);
            check_eq(hex(s.receipt), a["bundle"]["receipt"].as_str(), "accepted: " + name);
            if (const Value* ac = a.find("assumes_canonical"))
                check_eq(py(to_json_value(s)["assumes_canonical"]), py(*ac), name + ": assumes canonical exactly the sequences the reference lists");
        });
    }
    for (const Value& r : V["receipts"]["reject"].arr) {
        ++g_cur->vectors;
        const std::string name = r["name"].as_str();
        guard(name, [&] {
            const std::optional<std::string> why = refusal([&] { verify_receipt_bundle(r["bundle"]); });
            check(why.has_value(), "refused: " + name + " (" + r["why"].as_str() + ")");
            check_eq(why.value_or("(accepted)"), r["error"].as_str(), name + ": refused at the reference's step (same error)");
        });
    }

    group(F, "binary");
    for (const Value& d : V["binary"]["proofs"].arr) {
        ++g_cur->vectors;
        guard("proof", [&] {
            const RangeProof p = range_proof_from_json(d["json"]);
            const std::string tag = "range proof [" + std::to_string(p.start) + "," + std::to_string(p.end) + ")";
            check_eq(hex(encode_proof(p)), d["hex"].as_str(), tag + ": the published bytes");
            const RangeProof back = decode_proof(unhex(d["hex"].as_str()));
            check_eq(sorted_json(to_json_value(back)), sorted_json(d["json"]), tag + ": decodes to its JSON form");
            check(verify(back) == verify(p), tag + ": the decoded proof verifies");
        });
    }
    for (const Value& d : V["binary"]["certificates"].arr) {
        ++g_cur->vectors;
        guard("certificate", [&] {
            const SpliceCertificate c = certificate_from_json(d["json"]);
            const std::string tag = std::string("certificate (") + profile_name(c.profile) + ", " + std::to_string(c.pieces.size()) + " pieces)";
            check_eq(hex(encode_certificate(c)), d["hex"].as_str(), tag + ": the published bytes");
            const SpliceCertificate back = decode_certificate(unhex(d["hex"].as_str()));
            check_eq(sorted_json(to_json_value(back)), sorted_json(d["json"]), tag + ": decodes to its JSON form");
            check(accepts([&] { verify_certificate(back); }), tag + ": the decoded certificate verifies");
        });
    }
    for (const Value& r : V["binary"]["reject"].arr) {
        ++g_cur->vectors;
        const std::string name = r["name"].as_str();
        guard(name, [&] {
            const Bytes b = unhex(r["hex"].as_str());
            check(!accepts([&] { binary_decode(b); }), "refused: " + name);
            check(!accepts([&] { decode_proof(b); }) && !accepts([&] { decode_certificate(b); }) &&
                      !accepts([&] { decode_certificate_compact(b); }),
                  name + ": refused by every decoder");
        });
    }

    // compact certificates (kind 0x03, SPEC 3.2): each decodes to the accepted certificate of the same
    // name exactly, whose plain form has the stated size and which verifies as its JSON form does; and
    // byte strings every decoder refuses, refused with BinaryError and the reference's message
    group(F, "compact");
    for (const Value& d : V["binary"]["compact"].arr) {
        ++g_cur->vectors;
        const std::string name = d["name"].as_str();
        guard(name, [&] {
            const Bytes b = unhex(d["hex"].as_str());
            const Value& want = named_at(V["certificates"]["accept"], name)["certificate"];
            check(b.size() == d["bytes"].as_u64() && binary_kind(b.data(), b.size()) == BIN_KIND_SPLICE_COMPACT,
                  name + ": " + std::to_string(b.size()) + " bytes of kind 0x03");
            const SpliceCertificate c = decode_certificate_compact(b);
            check_eq(sorted_json(to_json_value(c)), sorted_json(want), name + ": decodes to the accepted certificate of the same name, exactly");
            check(sorted_json(to_json_value(decode_any_certificate(b))) == sorted_json(want) && accepts([&] { binary_decode(b); }),
                  name + ": the same through the decoder that dispatches on the kind byte");
            const Bytes plain = encode_certificate(c);
            check(plain.size() == d["plain_bytes"].as_u64() && sorted_json(to_json_value(decode_certificate(plain))) == sorted_json(want),
                  name + ": its plain form (kind 0x02) has the reference's " + d["plain_bytes"].text + " bytes and decodes to it too");
            const CertSummary s = verify_certificate(c);
            check(hex(s.output) == want["output"]["id"].as_str() &&
                      sorted_json(to_json_value(s)) == sorted_json(to_json_value(verify_certificate(certificate_from_json(want)))),
                  name + ": the decoded certificate verifies, with the summary of its JSON form");
            check(!accepts([&] { decode_certificate(b); }), name + ": refused by the kind 0x02 decoder");
        });
    }
    for (const Value& r : V["binary"]["compact_reject"].arr) {
        ++g_cur->vectors;
        const std::string name = r["name"].as_str();
        guard(name, [&] {
            const Bytes b = unhex(r["hex"].as_str());
            std::optional<std::string> why;
            try {
                decode_certificate_compact(b);
            } catch (const BinaryError& e) {             // any other exception is a failure (guard)
                why = e.what();
            }
            check(why.has_value(), "refused: " + name);
            check_eq(why.value_or("(accepted)"), r["error"].as_str(), name + ": refused with the reference's message");
            check(!accepts([&] { binary_decode(b); }), name + ": refused by the decoder that dispatches on the kind byte");
        });
    }

    // coordinate maps of accepted certificates (§9.1, informative): segments, lifts, origins
    group(F, "maps");
    for (const Value& m : V["maps"].arr) {
        ++g_cur->vectors;
        const std::string name = m["certificate"].as_str();
        guard(name, [&] {
            const std::vector<MapSegment> segs = coordinate_map(certificate_from_json(named_at(V["certificates"]["accept"], name)["certificate"]));
            Value sj = Value::array();
            for (const MapSegment& g : segs) sj.push(segment_json(g));
            check_eq(py(sj), py(m["segments"]), name + ": the coordinate map's segments");
            for (const Value& l : m["lift"].arr) {
                const uint64_t k = l["input"].as_u64();
                const std::vector<Interval> ivs = intervals_of(l["intervals"]);
                const std::string tag = name + ": " + std::to_string(ivs.size()) + " intervals of input " + std::to_string(k) + " lifted";
                check_eq(py(lifted_json(lift(segs, ivs, k, true))), py(l["strict"]), tag + ", strict");
                check_eq(py(lifted_json(lift(segs, ivs, k, false))), py(l["loose"]), tag + ", loose");
            }
            const Value& o = m["origin"];
            Value oj = Value::array();
            for (const std::vector<MapSegment>& parts : origin(segs, intervals_of(o["intervals"]))) {
                Value pj = Value::array();
                for (const MapSegment& p : parts) pj.push(segment_json(p));
                oj.push(std::move(pj));
            }
            check_eq(py(oj), py(o["parts"]), name + ": origins of " + std::to_string(o["intervals"].size()) + " output intervals");
        });
    }

    // verifiable histories (§10.4): the accepted bundle's summary and lifts, and the refused copies
    group(F, "histories");
    for (const Value& a : V["histories"]["accept"].arr) {
        ++g_cur->vectors;
        const std::string name = a["name"].as_str();
        guard(name, [&] {
            const Hash root = hash_from_hex(a["trusted_root"].as_str());
            check_eq(sorted_json(to_json_value(verify_history(a["bundle"], root))), sorted_json(a["summary"]),
                     name + ": accepted from the trusted root, with the reference's summary");
            const std::vector<Interval> ivs = intervals_of(a["lift"]["intervals"]);
            check_eq(py(lifted_json(lift_history(a["bundle"], ivs, true, root))), py(a["lift"]["strict"]),
                     name + ": " + std::to_string(ivs.size()) + " intervals lifted from root to head, strict");
            check_eq(py(lifted_json(lift_history(a["bundle"], ivs, false, root))), py(a["lift"]["loose"]),
                     name + ": " + std::to_string(ivs.size()) + " intervals lifted from root to head, loose");
        });
    }
    for (const Value& r : V["histories"]["reject"].arr) {
        ++g_cur->vectors;
        const std::string name = r["name"].as_str();
        guard(name, [&] {
            const Value& tr = r["trusted_root"];
            const std::optional<Hash> root = tr.is_null() ? std::nullopt : std::optional<Hash>(hash_from_hex(tr.as_str()));
            const std::optional<std::string> why = refusal([&] { verify_history(r["bundle"], root); });
            check(why.has_value(), "refused: " + name + " (" + r["why"].as_str() + ")");
            check_eq(why.value_or("(accepted)"), r["error"].as_str(), name + ": refused at the reference's step (same error)");
        });
    }

    run_cert_selfchecks(V, inputs);
    run_spec31_selfchecks(V, inputs);
}

// this port's checks of the certificate code: binary round trips, the objects each certificate
// needs, the symbol bound, the procedure's corner cases, certified receipts it builds itself, and
// the binary decoders' refusals
static void run_cert_selfchecks(const Value& V, const std::map<std::string, SpliceInput>& inputs) {
    group("self", "certify");
    const Value& accept = V["certificates"]["accept"];
    for (const Value& a : accept.arr) {
        ++g_cur->vectors;
        const std::string name = a["name"].as_str();
        guard(name, [&] {
            const SpliceCertificate c = certificate_from_json(a["certificate"]);
            const SpliceCertificate back = decode_certificate(encode_certificate(c));
            check(sorted_json(to_json_value(back)) == sorted_json(a["certificate"]) && accepts([&] { verify_certificate(back); }),
                  name + ": binary round trip, and the decoded certificate verifies");
            // every object of an honest certificate is one the procedure opens: without it, refused
            size_t needed = 0, total = c.nodes.size() + c.leaves.size();
            for (int list = 0; list < 2; ++list)
                for (size_t j = 0; j < (list ? c.leaves.size() : c.nodes.size()); ++j) {
                    SpliceCertificate d = c;
                    std::vector<Bytes>& objs = list ? d.leaves : d.nodes;
                    objs.erase(objs.begin() + static_cast<std::ptrdiff_t>(j));
                    needed += !accepts([&] { verify_certificate(d); });
                }
            check(needed == total, name + ": each of its " + std::to_string(total) + " objects is needed",
                  std::to_string(total - needed) + " could be dropped");
        });
    }

    ++g_cur->vectors;
    guard("symbol bound", [&] {
        const SpliceCertificate c = certificate_from_json(named_at(accept, "literal_only")["certificate"]);
        const CertSummary s = verify_certificate(c, 3000);
        check(s.symbols_compared == 3000, "literal_only: 3,000 output symbols decoded, within a bound of 3,000");
        check_throws([&] { verify_certificate(c, 2999); }, "literal_only: refused under a bound of 2,999 symbols");
        const SpliceCertificate big = certificate_from_json(named_at(accept, "slice_random")["certificate"]);
        check_throws([&] { verify_certificate(big, 1000); }, "slice_random: refused under a bound of 1,000 symbols");
    });

    // SPEC 3.1 §9.1: integers are JSON integers or strings of decimal digits, hex strings an optional
    // 0x and an even number of hex digits (gl1seq.certify._uint, _hx): verdicts and messages as the
    // reference gives them
    ++g_cur->vectors;
    guard("JSON form", [&] {
        const Value* basep = &named_at(accept, "snv").at("certificate");
        const Value& base = *basep;
        const std::string ok_id = base["output"]["id"].as_str(), node0 = base["nodes"][0].as_str();
        auto num = [](const char* text, Value::Type t) {
            Value x;
            x.type = t;
            x.text = text;
            return x;
        };
        auto out_set = [](Value& c, const char* key, Value x) {
            Value o = c["output"];
            o.set(key, std::move(x));
            c.set("output", std::move(o));
        };
        auto piece_set = [](Value& c, const char* key, Value x) {
            Value ps = c["pieces"];
            ps.arr[0].set(key, std::move(x));
            c.set("pieces", std::move(ps));
        };
        auto node_set = [](Value& c, Value x) {
            Value ns = c["nodes"];
            ns.arr[0] = std::move(x);
            c.set("nodes", std::move(ns));
        };
        auto lit_set = [](Value& c, const char* text) {    // the certificate's literal piece
            Value ps = c["pieces"];
            for (Value& pc : ps.arr)
                if (pc.find("letters")) pc.set("letters", Value::string(text));
            c.set("pieces", std::move(ps));
        };
        std::string upper = node0;
        for (size_t i = 2; i < upper.size(); ++i) upper[i] = static_cast<char>(std::toupper(static_cast<unsigned char>(upper[i])));
        const Value::Type I = Value::Type::Int;
        const std::vector<std::tuple<std::string, std::function<void(Value&)>, std::string>> cases = {
            {"every integer as a string of decimal digits", [&](Value& c) {
                 c.set("profile", Value::string(c["profile"].text));
                 Value ins = c["inputs"];
                 for (Value& h : ins.arr) h.set("n", Value::string(h["n"].text));
                 c.set("inputs", std::move(ins));
                 Value ps = c["pieces"];
                 for (Value& p : ps.arr)
                     for (const char* k : {"input", "start", "end"})
                         if (const Value* x = p.find(k)) p.set(k, Value::string(x->text));
                 c.set("pieces", std::move(ps));
                 out_set(c, "n", Value::string(c["output"]["n"].text));
             }, ""},
            {"a length with leading zeros", [&](Value& c) { out_set(c, "n", Value::string("00" + c["output"]["n"].text)); }, ""},
            {"a length true", [&](Value& c) { out_set(c, "n", Value::boolean(true)); }, "output length must be an integer"},
            {"a length 1.0", [&](Value& c) { out_set(c, "n", num("1.0", Value::Type::Float)); }, "output length must be an integer below 2^64"},
            {"a start -1", [&](Value& c) { piece_set(c, "start", num("-1", I)); }, "piece start must not be negative"},
            {"a start \"-1\"", [&](Value& c) { piece_set(c, "start", Value::string("-1")); }, "piece start must be an integer below 2^64"},
            {"a start \"\"", [&](Value& c) { piece_set(c, "start", Value::string("")); }, "piece start must be an integer below 2^64"},
            {"a start \" 0\"", [&](Value& c) { piece_set(c, "start", Value::string(" 0")); }, "piece start must be an integer below 2^64"},
            {"a start of 2^64", [&](Value& c) { piece_set(c, "start", num("18446744073709551616", I)); }, "piece start must be below 2^64"},
            {"an input index of 2^64", [&](Value& c) { piece_set(c, "input", num("18446744073709551616", I)); }, "piece input must be below 2^64"},
            {"an output length of 2^64", [&](Value& c) { out_set(c, "n", num("18446744073709551616", I)); }, "output length must be below 2^64"},
            {"a length of 21 digits", [&](Value& c) { out_set(c, "n", Value::string(std::string(21, '0'))); }, "output length must be an integer below 2^64"},
            {"\"gsq\": 3.0", [&](Value& c) { c.set("gsq", num("3.0", Value::Type::Float)); }, "not a gl1-seq splice certificate"},
            {"\"gsq\": true", [&](Value& c) { c.set("gsq", Value::boolean(true)); }, "not a gl1-seq splice certificate"},
            {"inputs as an object", [&](Value& c) { c.set("inputs", Value::object()); }, "inputs must be a list"},
            {"leaves null", [&](Value& c) { c.set("leaves", Value::null()); }, "leaves must be a list"},
            {"an input without n", [&](Value& c) {
                 Value ins = c["inputs"];
                 Value h = Value::object();
                 for (const auto& kv : ins.arr[0].obj)
                     if (kv.first != "n") h.set(kv.first, kv.second);
                 ins.arr[0] = h;
                 c.set("inputs", std::move(ins));
             }, "malformed certificate: KeyError 'n'"},
            {"an input given as a list", [&](Value& c) {
                 Value ins = c["inputs"];
                 ins.arr[0] = Value::array();
                 c.set("inputs", std::move(ins));
             }, "malformed certificate: TypeError list indices must be integers or slices, not str"},
            {"a piece given as a number", [&](Value& c) {
                 Value ps = c["pieces"];
                 ps.arr[0] = num("5", I);
                 c.set("pieces", std::move(ps));
             }, "malformed certificate: TypeError argument of type 'int' is not iterable"},
            {"a piece given as the string \"letters\"", [&](Value& c) {
                 Value ps = c["pieces"];
                 ps.arr[0] = Value::string("letters");
                 c.set("pieces", std::move(ps));
             }, "malformed certificate: TypeError string indices must be integers, not 'str'"},
            {"no output", [&](Value& c) {
                 Value d = Value::object();
                 for (const auto& kv : c.obj)
                     if (kv.first != "output") d.set(kv.first, kv.second);
                 c = std::move(d);
             }, "malformed certificate: KeyError 'output'"},
            {"letters spelling T as U", [&](Value& c) { lit_set(c, "U"); }, "letters must be the profile's spelling of their codes"},
            {"lowercase letters", [&](Value& c) { lit_set(c, "a"); }, "letters must be symbols of the profile, uppercase, without whitespace"},
            {"letters with a no-break space", [&](Value& c) { lit_set(c, "A\xC2\xA0"); }, "letters must be symbols of the profile, uppercase, without whitespace"},
            {"letters given as a number", [&](Value& c) {
                 Value ps = c["pieces"];
                 for (Value& pc : ps.arr)
                     if (pc.find("letters")) pc.set("letters", num("5", I));
                 c.set("pieces", std::move(ps));
             }, "letters must be symbols of the profile, uppercase, without whitespace"},
            {"a node in uppercase hex", [&](Value& c) { node_set(c, Value::string(upper)); }, ""},
            {"a node without 0x", [&](Value& c) { node_set(c, Value::string(node0.substr(2))); }, ""},
            {"a node with 0X", [&](Value& c) { node_set(c, Value::string("0X" + node0.substr(2))); }, "malformed hex string"},
            {"a node of odd length", [&](Value& c) { node_set(c, Value::string(node0 + "0")); }, "malformed hex string"},
            {"a node with a space", [&](Value& c) { node_set(c, Value::string(node0.substr(0, 10) + " " + node0.substr(11))); }, "malformed hex string"},
            {"a node given as a number", [&](Value& c) { node_set(c, num("7", I)); }, "expected a hex string"},
            {"a top of 31 bytes", [&](Value& c) { out_set(c, "top", Value::string(c["output"]["top"].as_str().substr(0, 64))); }, "bad output header"},
            {"an id of 31 bytes", [&](Value& c) { out_set(c, "id", Value::string(ok_id.substr(0, 64))); }, "output header does not hash to its id"},
            {"a profile \"1\"", [&](Value& c) { c.set("profile", Value::string("1")); }, ""},
            {"a profile \"dna\"", [&](Value& c) { c.set("profile", Value::string("dna")); }, "bad profile: profile must be an integer below 2^64"},
            {"a profile of 2^64", [&](Value& c) { c.set("profile", num("18446744073709551616", I)); }, "bad profile: profile must be below 2^64"},
            {"a profile 9", [&](Value& c) { c.set("profile", num("9", I)); }, "bad profile: 9"},
            {"a profile true", [&](Value& c) { c.set("profile", Value::boolean(true)); }, "bad profile: profile must be an integer"},
            {"no profile", [&](Value& c) {
                 Value d = Value::object();
                 for (const auto& kv : c.obj)
                     if (kv.first != "profile") d.set(kv.first, kv.second);
                 c = std::move(d);
             }, "bad profile: 'profile'"},
        };
        for (const auto& t : cases) {
            Value c = base;
            std::get<1>(t)(c);
            CertSummary s;
            const std::optional<std::string> why = refusal([&] { s = verify_certificate(certificate_from_json(c)); });
            const std::string& want = std::get<2>(t);
            check(want.empty() ? (!why && hex(s.output) == ok_id) : why == want,
                  "certificate with " + std::get<0>(t) + ": " + (want.empty() ? "accepted" : "refused, \"" + want + "\""), why.value_or("(accepted)"));
        }
        const Value* slicep = &named_at(V["receipts"]["accept"], "slice").at("bundle");
        const Value& slice = *slicep;
        const std::string params = slice["params"].as_str(), receipt = slice["receipt"].as_str(), input = slice["inputs"][0].as_str();
        std::string receipt_upper = receipt;
        for (size_t i = 2; i < receipt_upper.size(); ++i)
            receipt_upper[i] = static_cast<char>(std::toupper(static_cast<unsigned char>(receipt_upper[i])));
        auto ins_set = [](Value& b, Value x) {
            Value ins = b["inputs"];
            ins.arr[0] = std::move(x);
            b.set("inputs", std::move(ins));
        };
        const std::vector<std::tuple<std::string, std::function<void(Value&)>, std::string>> rcases = {
            {"params without 0x", [&](Value& b) { b.set("params", Value::string(params.substr(2))); }, ""},
            {"params with 0X", [&](Value& b) { b.set("params", Value::string("0X" + params.substr(2))); }, "malformed hex string"},
            {"params given as a number", [&](Value& b) { b.set("params", num("5", I)); }, "expected a hex string"},
            {"a receipt in uppercase hex", [&](Value& b) { b.set("receipt", Value::string(receipt_upper)); }, ""},
            {"a receipt of 31 bytes", [&](Value& b) { b.set("receipt", Value::string(receipt.substr(0, 64))); }, "receipt id does not match"},
            {"an input of odd length", [&](Value& b) { ins_set(b, Value::string(input + "0")); }, "malformed hex string"},
            {"an input of 31 bytes", [&](Value& b) { ins_set(b, Value::string(input.substr(0, 64))); }, "the certificate does not cover the receipt's inputs"},
        };
        for (const auto& t : rcases) {
            Value b = slice;
            std::get<1>(t)(b);
            const std::optional<std::string> why = refusal([&] { verify_receipt_bundle(b); });
            const std::string& want = std::get<2>(t);
            check(want.empty() ? !why : why == want,
                  "certified receipt with " + std::get<0>(t) + ": " + (want.empty() ? "accepted" : "refused, \"" + want + "\""), why.value_or("(accepted)"));
        }
    });

    const SpliceInput& small = inputs.at("dna_small");
    const SeqTree& T = small.tree;
    auto obj = [&](const Hash& h) { return T.objects.at(h); };
    ++g_cur->vectors;
    guard("corner cases", [&] {
        // (a) an output that is one inner leaf of an input: the reference requires the top's leaf to
        // be supplied, although step 1 would match it whole against the input's item
        SpliceCertificate a;
        a.profile = DNA;
        a.inputs = {SeqHeader{T.n, T.top()}};
        SplicePiece pc;
        pc.start = T.cuts[4];
        pc.end = T.cuts[5];
        a.pieces = {pc};
        a.output = SeqHeader{pc.end - pc.start, T.levels[0][5].hash};
        a.nodes = T.node_list();
        a.leaves = {obj(T.levels[0][5].hash)};
        check(accepts([&] { verify_certificate(a); }), "one inner leaf of an input as the output: accepted with its leaf");
        a.leaves.clear();
        check_eq(refusal([&] { verify_certificate(a); }).value_or("(accepted)"), "missing output top " + hex(T.levels[0][5].hash),
                 "the same without the output top's leaf: refused, as by the reference");
        // (b) the leaves of the first level-1 node of an input regrouped under a level-2 top: right
        // content, leaves at level 1; an output item above level 0 must be a node
        const Item n1 = T.levels[1][0];
        std::vector<Item> kids;
        decode_node(obj(n1.hash), kids);
        const Bytes top2 = encode_node(2, kids);
        SpliceCertificate b;
        b.profile = DNA;
        b.inputs = {SeqHeader{T.n, T.top()}};
        SplicePiece pb;
        pb.end = n1.len;
        b.pieces = {pb};
        b.output = SeqHeader{n1.len, keccak256(top2)};
        b.nodes = {top2, obj(T.top()), obj(n1.hash)};
        for (const Item& k : kids) b.leaves.push_back(obj(k.hash));
        check_eq(refusal([&] { verify_certificate(b); }).value_or("(accepted)"), "missing output node " + hex(kids[0].hash),
                 "leaves under a level-2 top (every leaf supplied): refused, an item above level 0 must be a node");
        b.output = SeqHeader{n1.len, n1.hash};          // the canonical tree of that content is the node itself
        b.nodes = {obj(T.top()), obj(n1.hash)};
        b.leaves.clear();
        check(accepts([&] { verify_certificate(b); }), "the canonical tree of the same content: accepted with two nodes");
        // (c) empty outputs (the input list is built first, so the objects of T's first leaf are given)
        SpliceCertificate e;
        e.profile = DNA;
        e.inputs = {SeqHeader{T.n, T.top()}};
        e.nodes = T.node_list();
        e.leaves = {obj(T.levels[0][0].hash)};
        SplicePiece lit;
        lit.literal = true;
        SplicePiece none;
        none.start = none.end = 7;
        e.pieces = {lit, none};
        e.output = SeqHeader{0, leaf_hash(encode_leaf(Family::Nuc, Bytes{}))};
        check(accepts([&] { verify_certificate(e); }), "n = 0 with empty pieces (a literal and a range): accepted, as by the reference");
        e.pieces.back().end = 8;
        check_eq(refusal([&] { verify_certificate(e); }).value_or("(accepted)"), "output is shorter than the pieces", "n = 0 with a symbol in the pieces: refused");
        e.pieces.pop_back();
        e.output.top = T.levels[0][0].hash;
        check_eq(refusal([&] { verify_certificate(e); }).value_or("(accepted)"), "an empty output must be the empty leaf", "n = 0 with another top: refused");
        // (d) an output node whose child lengths add up to n only modulo 2^64
        const Bytes leaf12 = encode_leaf(Family::Nuc, normalize("ACGTACGTACGT", DNA));
        const Bytes wtop = encode_node(2, std::vector<Item>{{T.levels[1][0].hash, UINT64_MAX - 2}, {leaf_hash(leaf12), 8}});
        SpliceCertificate w;
        w.profile = DNA;
        SplicePiece five;
        five.literal = true;
        five.codes = normalize("ACGTA", DNA);
        w.pieces = {five};
        w.output = SeqHeader{5, keccak256(wtop)};
        w.nodes = {wtop};
        w.leaves = {leaf12};
        check_eq(refusal([&] { verify_certificate(w); }).value_or("(accepted)"), "output node lengths do not add up",
                 "output child lengths adding up only modulo 2^64: refused");
        // a piece past its input, and a piece naming a missing input
        SpliceCertificate p = a;
        p.pieces[0].end = T.n + 1;
        check_eq(refusal([&] { verify_certificate(p); }).value_or("(accepted)"), "piece outside its input", "a range past its input's end: refused");
        p.pieces[0].input = 1;
        check_eq(refusal([&] { verify_certificate(p); }).value_or("(accepted)"), "piece names a missing input", "a piece naming a missing input: refused");
    });

    // certified receipts this port builds: by recomputation from whole-range proofs
    const SpliceInput& cds = inputs.at("cds");
    auto bundle_of = [&](int op, const Bytes& params, const SeqTree& out_tree, int out_profile) {
        Value b = Value::object();
        b.set("gsq", Value::integer(3));
        b.set("kind", Value::string("certified_receipt"));
        b.set("op", Value::string(op_name(op)));
        Value ins = Value::array();
        ins.push(Value::string(hex(cds.tree.id())));
        b.set("inputs", std::move(ins));
        b.set("params", Value::string(hex(params)));
        b.set("receipt", Value::string(hex(receipt_id(op, {cds.tree.id()}, params, out_tree.id()))));
        Value rc = Value::object(), proofs = Value::array(), o = Value::object();
        proofs.push(to_json_value(prove(cds.tree, 0, cds.tree.n)));
        rc.set("proofs", std::move(proofs));
        o.set("id", Value::string(hex(out_tree.id())));
        o.set("profile", Value::integer(out_profile));
        o.set("n", Value::uinteger(out_tree.n));
        rc.set("output", std::move(o));
        b.set("recompute", std::move(rc));
        return b;
    };
    ++g_cur->vectors;
    guard("recompute", [&] {
        const std::vector<std::pair<int, Bytes>> ops = {
            {OP_REVCOMP, Bytes{}}, {OP_CONVERT, Bytes{RNA}}, {OP_TRANSLATE, translate_params(1, 11, true)}, {OP_SLICE, slice_params(17, 2900)}};
        for (const auto& op : ops) {
            const SeqValue out = run_op(op.first, {SeqValue{cds.profile, cds.codes}}, op.second);
            const Value b = bundle_of(op.first, op.second, build(out.codes, out.profile), out.profile);
            const std::optional<std::string> why = refusal([&] { verify_receipt_bundle(b); });
            check(!why, std::string(op_name(op.first)) + " by recomputation: accepted", why.value_or(""));
            Value bad = b;
            bad.set("params", Value::string(hex(op.first == OP_CONVERT ? Bytes{DNA} : op.first == OP_SLICE ? slice_params(17, 2901) : Bytes{0, 1, 0})));
            check(!accepts([&] { verify_receipt_bundle(bad); }), std::string(op_name(op.first)) + " by recomputation with other parameters: refused");
        }
        // APPLY is certified by its piece table: refused by recomputation, as by the reference
        const std::vector<Edit> edits = {Edit{100, 1, Bytes{2}}};
        const RTree delta = build_delta(edits, Family::Nuc);
        const Hash did = delta.id();
        const Bytes params(did.begin(), did.end());
        Value ap = bundle_of(OP_APPLY, params, build(apply_edits(cds.codes, edits), DNA), DNA);
        Value recs = Value::array();
        for (const Bytes& r : delta.records) recs.push(Value::string(hex(r)));
        ap.set("delta_records", std::move(recs));
        check_eq(refusal([&] { verify_receipt_bundle(ap); }).value_or("(accepted)"), "APPLY is certified by its piece table, not by recomputation",
                 "apply by recomputation: refused");
    });

    // APPLY in the certificate form with records that rebuild their delta id but break §8.1
    ++g_cur->vectors;
    guard("delta records", [&] {
        const Value* tmpl = &named_at(V["receipts"]["accept"], "apply_raw_inline_and_by_reference").at("bundle");
        auto with_records = [&](const std::vector<Bytes>& recs, bool add_cds_input) {
            Value b = *tmpl;
            Value arr = Value::array();
            for (const Bytes& r : recs) arr.push(Value::string(hex(r)));
            b.set("delta_records", std::move(arr));
            const Hash id = build_rtree(KIND_DELTA, recs).id();
            b.set("params", Value::string(hex(id)));
            if (add_cds_input) {
                Value cert = b["certificate"];
                Value ins = cert["inputs"];
                Value h = Value::object();
                h.set("id", Value::string(hex(cds.tree.id())));
                h.set("n", Value::uinteger(cds.tree.n));
                h.set("top", Value::string(hex(cds.tree.top())));
                ins.push(std::move(h));
                cert.set("inputs", std::move(ins));
                b.set("certificate", std::move(cert));
            }
            return b;
        };
        const Bytes none;
        Bytes far(32, 0x42);
        const Hash cid = cds.tree.id();
        const std::vector<std::tuple<std::string, std::vector<Bytes>, bool, std::string>> cases = {
            {"touching edits", {encode_delta_record(100, 5, 0, 0, none), encode_delta_record(105, 1, -5, 0, none)}, false,
             "delta records are not a canonical script of the base"},
            {"a wrong shift_before", {encode_delta_record(100, 5, 0, 0, none), encode_delta_record(200, 1, 0, 0, none)}, false,
             "delta records: inconsistent shift_before"},
            {"an edit past the base", {encode_delta_record(small.tree.n, 1, 0, 0, none)}, false,
             "delta records are not a canonical script of the base"},
            {"a no-op record", {encode_delta_record(100, 0, 0, 0, none)}, false, "delta records are not a canonical script of the base"},
            {"a raw code outside the alphabet", {encode_delta_record(100, 0, 0, 1, Bytes{16})}, false,
             "delta record: inserted code outside the alphabet"},
            {"a by-reference insertion of an id the certificate lacks", {encode_delta_record(100, 0, 0, TAG_INS_REF, far)}, false,
             "by-reference insertion of a sequence the bundle does not carry"},
            {"a by-reference insertion of 3,000 symbols", {encode_delta_record(100, 0, 0, TAG_INS_REF, Bytes(cid.begin(), cid.end()))}, true,
             "by-reference insertion of another profile or too short"},
        };
        for (const auto& c : cases)
            check_eq(refusal([&] { verify_receipt_bundle(with_records(std::get<1>(c), std::get<2>(c))); }).value_or("(accepted)"),
                     std::get<3>(c), "apply with " + std::get<0>(c) + ": refused");
        Value b = *tmpl;
        b.set("op", Value::string("revcomp"));
        check_eq(refusal([&] { verify_receipt_bundle(b); }).value_or("(accepted)"), "only slice, concat and apply have piece tables",
                 "a certificate for revcomp: refused");
    });

    // binary decoders and encoders
    ++g_cur->vectors;
    guard("binary", [&] {
        const Bytes good = encode_proof(range_proof_from_json(V["binary"]["proofs"][0]["json"]));
        Bytes b9 = good;
        b9[5] = 9;
        check_throws([&] { decode_proof(b9); }, "binary proof with profile 9: refused");
        SpliceCertificate one;                          // MAGIC | 02 | 01 | 00 | 01 | 01 01 01 | n | top | 00 | 00
        one.profile = DNA;
        SplicePiece a;
        a.literal = true;
        a.codes = Bytes{1};
        one.pieces = {a};
        one.output = SeqHeader{1, leaf_hash(encode_leaf(Family::Nuc, Bytes{1}))};
        const Bytes enc = encode_certificate(one);
        check(enc.size() == 4 + 1 + 1 + 1 + 1 + 3 + 8 + 32 + 2 && enc[8] == 0x01 && enc[9] == 0x01 && enc[10] == 0x01,
              "certificate layout: profile, counts, a literal piece, header, objects");
        check(sorted_json(to_json_value(decode_certificate(enc))) == sorted_json(to_json_value(one)), "certificate round trip");
        auto refused = [&](Bytes x, const std::string& what) { check_throws([&] { decode_certificate(x); }, what); };
        Bytes x = enc;
        x[5] = 0;
        refused(x, "binary certificate with profile 0: refused");
        x = enc;
        x[8] = 0x02;
        refused(x, "unknown piece tag: refused");
        x = enc;
        x[6] = 0x05;
        refused(x, "five inputs of 40 bytes in the bytes left: refused");
        auto with_count = [&](const Bytes& varint) {       // the piece count replaced by `varint`
            Bytes y(enc.begin(), enc.begin() + 7);
            y.insert(y.end(), varint.begin(), varint.end());
            y.insert(y.end(), enc.begin() + 8, enc.end());
            return y;
        };
        refused(with_count(Bytes{0x81, 0x00}), "non-minimal piece count: refused");
        refused(with_count(Bytes{0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x01}), "11-byte varint: refused");
        refused(with_count(Bytes{0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x02}), "varint of 2^64 or more: refused");
        check(accepts([&] { decode_certificate(with_count(Bytes{0x01})); }), "the same bytes rebuilt with a one-byte count: decoded");
        SpliceCertificate bad = one;
        bad.pieces[0].codes = Bytes{16};
        check_throws([&] { encode_certificate(bad); }, "encoding a literal code outside the family: refused");
        RangeProof p = range_proof_from_json(V["binary"]["proofs"][0]["json"]);
        p.nodes.push_back(Bytes(MAX_NODE_BYTES, 0x01));
        p.leaves.push_back(Bytes(MAX_LEAF_BYTES, 0x04));
        const Bytes cap = encode_proof(p);
        check(decode_proof(cap).nodes.back().size() == MAX_NODE_BYTES && decode_proof(cap).leaves.back().size() == MAX_LEAF_BYTES,
              "objects of exactly 2,563 and 16,389 bytes: encoded and decoded (objects are opaque to the codec)");
        p.nodes.back().push_back(0);
        check_throws([&] { encode_proof(p); }, "encoding a 2,564-byte node: refused");
        p.nodes.pop_back();
        p.leaves.back().push_back(0);
        check_throws([&] { encode_proof(p); }, "encoding a 16,390-byte leaf: refused");
        RangeProof e = range_proof_from_json(V["binary"]["proofs"][0]["json"]);
        e.nodes.clear();
        e.leaves = {Bytes{}};
        check_throws([&] { decode_proof(encode_proof(e)); }, "one empty leaf at the end: refused (counts take 2 bytes per object, as the reference)");
    });

    // A binary form is judged as the reference judges it: decoded to its JSON form, which
    // gl1seq.certify._parse reads before the walk. What the reader refuses and a binary form can
    // still carry (an empty input whose top is not the empty leaf; in kind 0x02, an empty object) is
    // refused by verify_certificate with the reader's message.
    ++g_cur->vectors;
    guard("binary forms judged as their JSON forms", [&] {
        const SpliceCertificate base = certificate_from_json(V["binary"]["certificates"][0]["json"]);
        Hash junk{};
        for (size_t k = 0; k < junk.size(); ++k) junk[k] = static_cast<uint8_t>(k);
        SpliceCertificate ei = base;
        ei.inputs.push_back(SeqHeader{0, junk});
        const SpliceCertificate back = decode_certificate(encode_certificate(ei));
        check_eq(refusal([&] { verify_certificate(back); }).value_or("(accepted)"), "an empty input's top must be the empty leaf",
                 "kind 0x02 with an extra empty input whose top is not the empty leaf: decoded, refused by the verifier");
        SpliceCertificate bare = base;                   // the encoding up to the object lists
        bare.nodes.clear();
        bare.leaves.clear();
        const Bytes head = encode_certificate(bare), full = encode_certificate(base);
        const size_t at = head.size() - 2, count_len = uvarint(base.nodes.size()).size();
        Bytes eo(full.begin(), full.begin() + static_cast<std::ptrdiff_t>(at));
        const Bytes cnt = uvarint(base.nodes.size() + 1);
        eo.insert(eo.end(), cnt.begin(), cnt.end());
        eo.push_back(0x00);                              // an empty node first
        eo.insert(eo.end(), full.begin() + static_cast<std::ptrdiff_t>(at + count_len), full.end());
        const SpliceCertificate withempty = decode_certificate(eo);
        check(withempty.nodes.size() == base.nodes.size() + 1 && withempty.nodes[0].empty() &&
                  refusal([&] { verify_certificate(withempty); }).value_or("(accepted)") == "objects are never empty",
              "kind 0x02 with an empty object entry: decoded (as the reference's decoder does), refused by the verifier");
        Bytes cx = unhex(named_at(V["binary"]["compact"], "snv")["hex"].as_str());
        const uint8_t k = cx[6];                         // one-byte input count, then 40 bytes per input
        if (k >= 0x7F) throw Error("unexpected input count");
        Bytes extra(8, 0);
        extra.insert(extra.end(), junk.begin(), junk.end());
        cx.insert(cx.begin() + 7 + 40 * k, extra.begin(), extra.end());
        cx[6] = static_cast<uint8_t>(k + 1);
        const SpliceCertificate cc = decode_certificate_compact(cx);
        check(cc.inputs.size() == k + 1u && refusal([&] { verify_certificate(cc); }).value_or("(accepted)") == "an empty input's top must be the empty leaf",
              "kind 0x03 with an extra empty input whose top is not the empty leaf: decoded, refused by the verifier");
    });

    // ten-byte varints, refused in the reference's words: a tenth byte with its continuation bit set
    // is too long whatever its other bits (gl1seq.delta.read_uvarint, gl1seq.binary._Reader.uv); one
    // that ends the varint above 1 is out of range
    ++g_cur->vectors;
    guard("ten-byte varints", [&] {
        const Bytes empty = unhex(named_at(V["binary"]["compact"], "empty")["hex"].as_str());   // its piece count is byte 7
        const SpliceCertificate one = certificate_from_json(V["binary"]["certificates"][0]["json"]);
        const Bytes plain = encode_certificate(one);
        const size_t pc = 7 + 40 * one.inputs.size();    // the plain form's piece count (one-byte input count)
        struct Case { uint8_t last; const char* delta; const char* binary; };
        for (const Case& t : {Case{0x82, "varint too long", "overlong varint"}, Case{0xFF, "varint too long", "overlong varint"},
                              Case{0x81, "varint too long", "overlong varint"}, Case{0x02, "varint out of range", "varint out of range"}}) {
            Bytes v(9, 0xFF);
            v.push_back(t.last);
            const std::string tag = "ff x 9 then " + hex(&t.last, 1, false);
            Bytes d = v;
            d.push_back(0x00);
            size_t i = 0;
            check_eq(refusal([&] { read_uvarint(d.data(), d.size(), i); }).value_or("(accepted)"), t.delta, tag + ": read_uvarint");
            Bytes c3(empty.begin(), empty.begin() + 7);
            c3.insert(c3.end(), v.begin(), v.end());
            c3.insert(c3.end(), empty.begin() + 8, empty.end());
            check_eq(refusal([&] { decode_certificate_compact(c3); }).value_or("(accepted)"), t.binary, tag + ": as a compact piece count");
            Bytes c2(plain.begin(), plain.begin() + static_cast<std::ptrdiff_t>(pc));
            c2.insert(c2.end(), v.begin(), v.end());
            c2.insert(c2.end(), plain.begin() + static_cast<std::ptrdiff_t>(pc + uvarint(one.pieces.size()).size()), plain.end());
            check_eq(refusal([&] { decode_certificate(c2); }).value_or("(accepted)"), t.binary, tag + ": as a kind 0x02 piece count");
        }
    });
}

// SPEC 3.1 after review: strict JSON text, the walk's step budget, encoders that refuse what the
// verifier refuses, coordinate maps and verifiable histories (verdicts and messages as the reference
// gives them)
static Value with(const Value& base, const std::function<void(Value&)>& f) {
    Value v = base;
    f(v);
    return v;
}

// every commit id recomputed along the chain (first parents relinked), and "head"
static void reseal(Value& b) {
    Value entries = b["entries"];
    std::optional<Hash> prev;
    for (Value& e : entries.arr) {
        Value ps = e["parents"];
        if (prev) ps.arr[0] = Value::string(hex(*prev));
        e.set("parents", ps);
        std::vector<Hash> parents;
        for (const Value& x : ps.arr) parents.push_back(hash_from_hex(x.as_str()));
        const Bytes au = unhex(e["author"].as_str());
        Address a{};
        std::copy(au.begin(), au.end(), a.begin());
        const Hash cid = commit_id(hash_from_hex(e["tree"].as_str()), parents, a, e["time"].as_u64(), meta_digest(e["meta"]));
        e.set("commit", Value::string(hex(cid)));
        prev = cid;
    }
    b.set("entries", std::move(entries));
    b.set("head", Value::string(hex(*prev)));
}

static Value entry_set(const Value& b, size_t k, const char* key, const Value& x) {
    Value v = b;
    Value entries = v["entries"];
    entries.arr[k].set(key, x);
    v.set("entries", std::move(entries));
    return v;
}

static Value without(const Value& o, const char* key) {
    Value d = Value::object();
    for (const auto& kv : o.obj)
        if (kv.first != key) d.set(kv.first, kv.second);
    return d;
}

// a certificate built by supplying every object of its inputs and output (valid, not minimal)
static SpliceCertificate full_certificate(int profile, const std::vector<const SeqTree*>& ins, const std::vector<SplicePiece>& pieces,
                                          const SeqTree& out) {
    SpliceCertificate c;
    c.profile = profile;
    std::set<Hash> seen;
    auto add = [&](const SeqTree& t) {
        for (const Bytes& nd : t.node_list())
            if (seen.insert(keccak256(nd)).second) c.nodes.push_back(nd);
        for (const Item& it : t.levels[0])
            if (seen.insert(it.hash).second) c.leaves.push_back(t.objects.at(it.hash));
    };
    for (const SeqTree* t : ins) {
        c.inputs.push_back(SeqHeader{t->n, t->top()});
        add(*t);
    }
    c.pieces = pieces;
    c.output = SeqHeader{out.n, out.top()};
    add(out);
    return c;
}

static void run_spec31_selfchecks(const Value& V, const std::map<std::string, SpliceInput>&) {
    // ---- JSON text as gl1seq.certify.loads reads it (§10.1 rules for every document)
    group("self", "strict_json");
    const std::vector<std::pair<std::string, std::string>> texts = {
        {"{\"a\": 1, \"a\": 2}", "repeated key 'a'"},
        {"[1.5]", "numbers are integers, not 1.5"},
        {"[1e3]", "numbers are integers, not 1e3"},
        {"[NaN]", "NaN is not JSON"},
        {"[-Infinity]", "-Infinity is not JSON"},
        {"\xEF\xBB\xBF{}", "JSON text must not start with a byte-order mark"},
        {"\xFF", "JSON text must be UTF-8: 'utf-8' codec can't decode byte 0xff in position 0: invalid start byte"},
        {"\xE2\x82", "JSON text must be UTF-8: 'utf-8' codec can't decode bytes in position 0-1: unexpected end of data"},
        {"\xED\xA0\x80", "JSON text must be UTF-8: 'utf-8' codec can't decode byte 0xed in position 0: invalid continuation byte"},
        {"{\"a\"", "not JSON: Expecting ':' delimiter: line 1 column 5 (char 4)"},
        {"[1,]", "not JSON: Illegal trailing comma before end of array: line 1 column 3 (char 2)"},
        {"{\"a\":1,}", "not JSON: Illegal trailing comma before end of object: line 1 column 7 (char 6)"},
        {"\"\\x\"", "not JSON: Invalid \\escape: line 1 column 2 (char 1)"},
        {"\"\\u12\"", "not JSON: Invalid \\uXXXX escape: line 1 column 3 (char 2)"},
        {"1 2", "not JSON: Extra data: line 1 column 3 (char 2)"},
        {"-", "not JSON: Expecting value: line 1 column 1 (char 0)"},
        {"01", "not JSON: Extra data: line 1 column 2 (char 1)"},
        {"\"abc", "not JSON: Unterminated string starting at: line 1 column 1 (char 0)"},
        {"\"a\x01" "b\"", "not JSON: Invalid control character at: line 1 column 3 (char 2)"},
        {"{1:2}", "not JSON: Expecting property name enclosed in double quotes: line 1 column 2 (char 1)"},
        {"[1 2]", "not JSON: Expecting ',' delimiter: line 1 column 4 (char 3)"},
        {"[\"\xC3\xA9\", tru]", "not JSON: Expecting value: line 1 column 7 (char 6)"},
        {"{\"\xC3\xA9\": 1, \"\xC3\xA9\": 2}", "repeated key '\xC3\xA9'"},
        {"{\"it's\": 1, \"it's\": 2}", "repeated key \"it's\""},
        {"[\n1,\n  x]", "not JSON: Expecting value: line 3 column 3 (char 7)"},
        {"   ", "not JSON: Expecting value: line 1 column 4 (char 3)"},
        {"{\"a\": [-0, 18446744073709551616, \"\\ud83d\\ude00\"]}", ""},
    };
    for (const auto& t : texts) {
        ++g_cur->vectors;
        guard(trunc(t.first, 30), [&] {
            const std::optional<std::string> why = refusal([&] { loads(t.first); });
            check(t.second.empty() ? !why : why == t.second,
                  "JSON text " + trunc(py(Value::string(t.first)), 40) + ": " + (t.second.empty() ? "read" : "refused, \"" + t.second + "\""),
                  why.value_or("(read)"));
        });
    }
    ++g_cur->vectors;
    guard("values", [&] {
        const Value v = loads("{\"a\": [-0, 18446744073709551616, \"\\ud83d\\ude00\"], \"b\": {\"c\": null}}");
        check(py(v) == "{\"a\": [0, 18446744073709551616, \"\\ud83d\\ude00\"], \"b\": {\"c\": null}}", "values read as the reference reads them (-0 is 0)", py(v));
        std::string deep(1001, '[');
        deep += std::string(1001, ']');
        check(refusal([&] { loads(deep); }).value_or("") ==
                  "not JSON: maximum recursion depth exceeded while decoding a JSON array from a unicode string",
              "nesting beyond 1,000 levels: refused cleanly");
        std::string ok(64, '[');
        ok += std::string(64, ']');
        check(accepts([&] { loads(ok); }), "64 levels of nesting: read");
    });

    // ---- the walk's step budget (§9.1 work bounds; THEORY Prop 8.1): a run of identical leaves
    group("self", "work_bounds");
    ++g_cur->vectors;
    guard("A^(512 x 16384) sliced", [&] {
        const uint64_t L = 16384, n = 512 * L;
        const SeqTree big = build(Bytes(n, 1), DNA), out = build(Bytes(n - L, 1), DNA);
        SplicePiece pc;
        pc.start = L;
        pc.end = n;
        const SpliceCertificate c = full_certificate(DNA, {&big}, {pc}, out);
        CertSummary s;
        const std::optional<std::string> why = refusal([&] { s = verify_certificate(c); });
        check(!why && s.symbols_compared == 0 && s.steps >= 511,
              "SLICE [16384, n) of A^(512 x 16384): accepted with 0 symbols compared and " + std::to_string(s.steps) + " steps (>= 511)",
              why.value_or(""));
        check_eq(refusal([&] { verify_certificate(c, UINT64_MAX, 256); }).value_or("(accepted)"), "certificate needs more than 256 walk steps",
                 "the same with a budget of 256 steps: refused");
        check(accepts([&] { verify_certificate(c, UINT64_MAX, s.steps); }), "the same with a budget of exactly its steps: accepted");
        check_eq(refusal([&] { verify_certificate(c, 0, UINT64_MAX); }).value_or("(accepted)"), "(accepted)",
                 "a symbol budget of 0 suffices: nothing is decoded");
    });
    // a recompute receipt's max_symbols is one budget for all its proofs together
    ++g_cur->vectors;
    guard("CONCAT by recomputation", [&] {
        auto recompute = [](const std::vector<Bytes>& seqs) {   // a CONCAT receipt certified by recomputation
            Bytes all;
            std::vector<Hash> ids;
            Value bundle = Value::object(), ins = Value::array(), proofs = Value::array(), rc = Value::object(), o = Value::object();
            for (const Bytes& x : seqs) {
                const SeqTree t = build(x, DNA);
                all.insert(all.end(), x.begin(), x.end());
                ids.push_back(t.id());
                ins.push(Value::string(hex(t.id())));
                proofs.push(to_json_value(prove(t, 0, t.n)));
            }
            const SeqTree tout = build(all, DNA);
            bundle.set("gsq", Value::integer(3));
            bundle.set("kind", Value::string("certified_receipt"));
            bundle.set("op", Value::string("concat"));
            bundle.set("inputs", ins);
            bundle.set("params", Value::string("0x"));
            bundle.set("receipt", Value::string(hex(receipt_id(OP_CONCAT, ids, Bytes{}, tout.id()))));
            rc.set("proofs", proofs);
            o.set("id", Value::string(hex(tout.id())));
            o.set("profile", Value::integer(DNA));
            o.set("n", Value::uinteger(tout.n));
            rc.set("output", o);
            bundle.set("recompute", rc);
            return bundle;
        };
        Bytes a(300), b(500);
        for (size_t j = 0; j < a.size(); ++j) a[j] = static_cast<uint8_t>(1u << (j % 4));
        for (size_t j = 0; j < b.size(); ++j) b[j] = static_cast<uint8_t>(1u << ((j * 7 + 1) % 4));
        const Value bundle = recompute({a, b});
        ReceiptSummary s;
        const std::optional<std::string> why = refusal([&] { s = verify_receipt_bundle(bundle, 800); });
        check(!why && s.recomputed && s.recomputed_symbols == 800 && s.n == 800,
              "300 + 500 symbols with a budget of 800: accepted, 800 symbols recomputed", why.value_or(""));
        check_eq(refusal([&] { verify_receipt_bundle(bundle, 799); }).value_or("(accepted)"),
                 "malformed certified receipt: ProofError the proof claims 500 symbols, more than the 499 allowed",
                 "a budget of 799: the second proof is refused with what the first left");
        check_eq(refusal([&] { verify_receipt_bundle(bundle, 500); }).value_or("(accepted)"),
                 "malformed certified receipt: ProofError the proof claims 500 symbols, more than the 200 allowed",
                 "a budget of 500, enough for each proof alone: refused");
        check_eq(refusal([&] { verify_receipt_bundle(bundle, 299); }).value_or("(accepted)"),
                 "malformed certified receipt: ProofError the proof claims 300 symbols, more than the 299 allowed",
                 "a budget of 299: the first proof is refused");
        // a budget below zero (gl1seq.cli passes --max-symbols on as given): even a proof of 0 symbols is refused
        const Value empty_first = recompute({Bytes{}, a});
        check(accepts([&] { verify_receipt_bundle(empty_first, 300); }), "an empty input, then 300 symbols, with a budget of 300: accepted");
        check_eq(refusal([&] { verify_receipt_bundle(empty_first, 0, UINT64_MAX, true); }).value_or("(accepted)"),
                 "malformed certified receipt: ProofError the proof claims 0 symbols, more than the 0 allowed",
                 "the same with a budget below zero: the empty input's proof is refused");
        check_eq(refusal([&] { verify_receipt_bundle(recompute({Bytes{}}), 0); }).value_or("(accepted)"), "(accepted)",
                 "CONCAT of one empty input with a budget of 0: accepted");
    });

    // ---- encoders refuse what the verifier refuses at parsing (§6.1)
    group("self", "encoders");
    const Value& proof0 = V["binary"]["proofs"][0]["json"];
    auto num = [](const char* text, Value::Type t) {
        Value x;
        x.type = t;
        x.text = text;
        return x;
    };
    const std::vector<std::tuple<std::string, std::function<void(Value&)>, std::string>> pcases = {
        {"n as \"00\" + digits", [&](Value& p) { p.set("n", Value::string("00" + p["n"].text)); }, ""},
        {"n true", [&](Value& p) { p.set("n", Value::boolean(true)); }, "n must be an integer"},
        {"gsq 2", [&](Value& p) { p.set("gsq", Value::integer(2)); }, "not a gl1-seq range proof"},
        {"an id that does not hash from the header", [&](Value& p) { p.set("id", Value::string("0x" + std::string(64, '0'))); }, "the header does not hash to the id"},
        {"no id", [&](Value& p) { p = without(p, "id"); }, ""},
        {"a top of 31 bytes", [&](Value& p) { p.set("top", Value::string(p["top"].as_str().substr(0, 64))); }, "a top hash has 32 bytes"},
        {"a top given as a number", [&](Value& p) { p.set("top", Value::integer(5)); }, "malformed hex string"},
        {"profile 9", [&](Value& p) { p.set("profile", Value::integer(9)); }, "unknown profile 9"},
        {"no start", [&](Value& p) { p = without(p, "start"); }, "missing field 'start'"},
        {"nodes as an object", [&](Value& p) { p.set("nodes", Value::object()); }, "nodes and leaves are lists"},
        {"start of 2^64", [&](Value& p) { p.set("start", num("18446744073709551616", Value::Type::Int)); }, "start must be below 2^64"},
        {"an empty leaf object", [&](Value& p) {
             Value ls = p["leaves"];
             ls.push(Value::string("0x"));
             p.set("leaves", std::move(ls));
         }, "objects are never empty"},
        {"a node of 2,564 bytes", [&](Value& p) {
             Value ns = p["nodes"];
             ns.push(Value::string("0x01" + std::string(2 * 2563, '0')));
             p.set("nodes", std::move(ns));
         }, "object larger than any valid object"},
        {"n = 0 over another top (the verifier refuses it; the bytes carry it)", [&](Value& p) {
             p.set("n", Value::integer(0));
             p.set("start", Value::integer(0));
             p.set("end", Value::integer(0));
             p = without(p, "id");
         }, ""},
    };
    for (const auto& t : pcases) {
        ++g_cur->vectors;
        guard(std::get<0>(t), [&] {
            const Value p = with(proof0, std::get<1>(t));
            const std::optional<std::string> why = refusal([&] { encode_proof_json(p); });
            const std::string& want = std::get<2>(t);
            check(want.empty() ? !why : why == want, "encoding a range proof with " + std::get<0>(t) + ": " + (want.empty() ? "encoded" : "refused, \"" + want + "\""),
                  why.value_or("(encoded)"));
        });
    }
    const Value* snvp = &named_at(V["certificates"]["accept"], "snv").at("certificate");
    const Value& snv = *snvp;
    auto lit_set = [](Value& c, const char* text) {
        Value ps = c["pieces"];
        for (Value& pc : ps.arr)
            if (pc.find("letters")) pc.set("letters", Value::string(text));
        c.set("pieces", std::move(ps));
    };
    const std::vector<std::tuple<std::string, std::function<void(Value&)>, std::string>> ccases = {
        {"letters spelling T as U", [&](Value& c) { lit_set(c, "U"); }, "letters must be the profile's spelling of their codes"},
        {"gsq 2", [&](Value& c) { c.set("gsq", Value::integer(2)); }, "not a gl1-seq splice certificate"},
        {"an input id that does not hash", [&](Value& c) {
             Value ins = c["inputs"];
             ins.arr[0].set("id", Value::string("0x" + std::string(64, '0')));
             c.set("inputs", std::move(ins));
         }, "input header does not hash to its id"},
        {"an output length true", [&](Value& c) {
             Value o = c["output"];
             o.set("n", Value::boolean(true));
             c.set("output", std::move(o));
         }, "output length must be an integer"},
        {"an empty node object", [&](Value& c) {
             Value ns = c["nodes"];
             ns.push(Value::string("0x"));
             c.set("nodes", std::move(ns));
         }, "objects are never empty"},
        {"an unused leaf of 16,390 bytes", [&](Value& c) {
             Value ls = c["leaves"];
             ls.push(Value::string("0x" + std::string(2 * 16390, '1')));
             c.set("leaves", std::move(ls));
         }, "object larger than any valid object"},
        {"no pieces field (no pieces)", [&](Value& c) { c = without(c, "pieces"); }, ""},
        {"an empty input over another top", [&](Value& c) {
             Value ins = c["inputs"];
             ins.arr[0] = without(ins.arr[0], "id");
             ins.arr[0].set("n", Value::integer(0));
             c.set("inputs", std::move(ins));
         }, "an empty input's top must be the empty leaf"},
    };
    for (const auto& t : ccases) {
        ++g_cur->vectors;
        guard(std::get<0>(t), [&] {
            const Value c = with(snv, std::get<1>(t));
            const std::optional<std::string> why = refusal([&] { encode_certificate_json(c); });
            const std::string& want = std::get<2>(t);
            check(want.empty() ? !why : why == want,
                  "encoding a certificate with " + std::get<0>(t) + ": " + (want.empty() ? "encoded" : "refused, \"" + want + "\""),
                  why.value_or("(encoded)"));
        });
    }
    ++g_cur->vectors;
    guard("round trips", [&] {
        for (const Value& a : V["certificates"]["accept"].arr) {
            const Bytes b = encode_certificate_json(a["certificate"]);
            check(sorted_json(to_json_value(decode_certificate(b))) == sorted_json(to_json_value(certificate_from_json(a["certificate"]))),
                  a["name"].as_str() + ": decode(encode(JSON)) gives the JSON form back");
        }
    });

    // ---- assembly member names are distinct (§7): a writer refuses a repeated name
    group("self", "assemblies");
    ++g_cur->vectors;
    guard("repeated name", [&] {
        const Hash id1 = keccak256(Bytes{1}), id2 = keccak256(Bytes{2});
        const std::vector<Bytes> rows = {assembly_record("chr1", id1, 10), assembly_record("chr2", id2, 20), assembly_record("chr1", id2, 20)};
        check_eq(refusal([&] { build_rtree(KIND_ASSEMBLY, rows); }).value_or("(built)"), "assembly member names must be unique ('chr1' repeats)",
                 "an assembly naming chr1 twice: refused, as by the reference");
        check(accepts([&] { build_rtree(KIND_ASSEMBLY, {rows[0], rows[1]}); }), "the same without the repeat: built");
        const std::vector<Bytes> quoted = {assembly_record("it's", id1, 1), assembly_record("it's", id2, 2)};
        check_eq(refusal([&] { build_rtree(KIND_ASSEMBLY, quoted); }).value_or("(built)"), "assembly member names must be unique (\"it's\" repeats)",
                 "the name quoted as Python's repr() quotes it");
    });

    // ---- coordinate maps: corner cases of the reference's lift and origin
    group("self", "maps");
    ++g_cur->vectors;
    guard("snv", [&] {
        const std::vector<MapSegment> segs = coordinate_map(certificate_from_json(snv));
        auto lj = [](const std::vector<std::vector<Interval>>& l) { return py(lifted_json(l)); };
        check_eq(lj(lift(segs, {{61497, 61500}, {61498, 61498}, {0, 0}, {2287100, 2287100}}, 0, true)),
                 "[[], [[61498, 61498]], [[0, 0]], [[2287100, 2287100]]]", "strict: an interval over the SNV has no image; empty ones at piece ends do");
        check_eq(lj(lift(segs, {{61497, 61500}, {61498, 61498}}, 0, false)), "[[[61497, 61498], [61499, 61500]], []]",
                 "loose: the copied parts, clipped; an empty interval at a seam none");
        check_eq(lj(lift(segs, {{0, 10}}, 1, true)), "[[]]", "an input the certificate does not have: no image");
        check_eq(refusal([&] { lift(segs, {{5, 3}}, 0, true); }).value_or("(accepted)"), "intervals are [start, end) with start <= end",
                 "an interval [5, 3): refused, as by the reference");
        Value oj = Value::array();
        for (const std::vector<MapSegment>& parts : origin(segs, {{0, 2287100}, {61498, 61498}})) {
            Value pj = Value::array();
            for (const MapSegment& g : parts) pj.push(segment_json(g));
            oj.push(std::move(pj));
        }
        check_eq(py(oj), "[[[0, 61498, 0, 0], [61498, 61499, null, 0], [61499, 2287100, 0, 61499]], []]",
                 "origin of the whole output: input, letters, input; of an empty interval: nothing");
    });

    // ---- verifiable histories: the vector bundle changed field by field (verdicts and messages
    // from the reference), and small histories built here
    group("self", "histories");
    const Value& hacc = V["histories"]["accept"][0];
    const Value& hb = hacc["bundle"];
    const Hash root = hash_from_hex(hacc["trusted_root"].as_str());
    const std::string good = sorted_json(hacc["summary"]);
    auto proof_set = [&](const Value& b, const char* key, const Value& x) {
        Value mp = b["entries"][0]["member_proof"];
        mp.set(key, x);
        return entry_set(b, 0, "member_proof", mp);
    };
    auto meta_es = [&](const std::function<void(Value&)>& f) {   // entry 1's edit_script changed, then resealed
        Value v = hb;
        Value entries = v["entries"];
        Value meta = entries.arr[1]["meta"];
        f(meta);
        entries.arr[1].set("meta", meta);
        v.set("entries", entries);
        reseal(v);
        return v;
    };
    std::string page = hb["entries"][0]["member_proof"]["page"].as_str();
    page = page.substr(0, page.size() - 2) + (page.substr(page.size() - 2) != "00" ? "00" : "01");
    const std::string commit0 = hb["entries"][0]["commit"].as_str();
    std::string commit_upper = commit0;
    for (size_t i = 2; i < commit_upper.size(); ++i) commit_upper[i] = static_cast<char>(std::toupper(static_cast<unsigned char>(commit_upper[i])));
    Value receipt2 = hb["entries"][2]["certified_receipt"];
    Value ics2 = receipt2["input_certificates"];
    Value nine = Value::array();
    for (int i = 0; i < 9; ++i) nine.push(Value::string("0x" + std::string(64, '0')));
    Value two_receipts = hb;                            // entry 3 also carries entry 1's receipt
    two_receipts = entry_set(two_receipts, 3, "certified_receipt", hb["entries"][1]["certified_receipt"]);
    const std::vector<std::tuple<std::string, Value, std::string>> hcases = {
        {"time as a string of digits", entry_set(hb, 0, "time", Value::string(hb["entries"][0]["time"].text)), ""},
        {"member chrX", with(hb, [](Value& b) { b.set("member", Value::string("chrX")); }), "entry 0: the proof shows member 'chrH'"},
        {"member 5", with(hb, [](Value& b) { b.set("member", Value::integer(5)); }), "member must be a name or null"},
        {"meta null", entry_set(hb, 0, "meta", Value::null()), "entry 0: commit without metadata"},
        {"no meta", with(hb, [](Value& b) {
             Value e = b["entries"];
             e.arr[0] = without(e.arr[0], "meta");
             b.set("entries", e);
         }), "entry 0: 'meta'"},
        {"no entries", with(hb, [](Value& b) { b.set("entries", Value::array()); }), "empty history"},
        {"entries as an object", with(hb, [](Value& b) {
             Value o = Value::object();
             o.set("a", Value::integer(1));
             b.set("entries", o);
         }), "empty history"},
        {"an entry given as a list", with(hb, [](Value& b) {
             Value e = b["entries"];
             e.arr[1] = Value::array();
             b.set("entries", e);
         }), "entry 1 is not an object"},
        {"kind splice", with(hb, [](Value& b) { b.set("kind", Value::string("splice")); }), "not a gl1-seq history bundle"},
        {"gsq 3.0", with(hb, [&](Value& b) { b.set("gsq", num("3.0", Value::Type::Float)); }), "not a gl1-seq history bundle"},
        {"rkind true", proof_set(hb, "rkind", Value::boolean(true)), "entry 0: the member proof is not for the commit's assembly"},
        {"rkind 2", proof_set(hb, "rkind", Value::integer(2)), "entry 0: the member proof is not for the commit's assembly"},
        {"a member proof page changed", proof_set(hb, "page", Value::string(page)), "entry 0: member proof: page hash"},
        {"a member proof without page", entry_set(hb, 0, "member_proof", without(hb["entries"][0]["member_proof"], "page")),
         "entry 0: member proof: 'page'"},
        {"a member proof given as a list", entry_set(hb, 0, "member_proof", Value::array()),
         "malformed history bundle: TypeError list indices must be integers or slices, not str"},
        {"edit_script base changed, resealed", meta_es([&](Value& m) {
             Value es = m["edit_script"];
             es.set("base", hb["entries"][1]["sequence"]);
             m.set("edit_script", es);
         }), "entry 1: a certified receipt for an edit script the commit does not record"},
        {"edit_script delta changed, resealed", meta_es([&](Value& m) {
             Value es = m["edit_script"];
             es.set("delta", Value::string("0x" + std::string(64, 'a')));
             m.set("edit_script", es);
         }), "entry 1: the receipt is not the edit the commit records"},
        {"edit_script dropped, resealed", meta_es([&](Value& m) { m = without(m, "edit_script"); }),
         "entry 1: a certified receipt for an edit script the commit does not record"},
        {"an input certificate of another sequence", with(hb, [&](Value& b) {
             Value ic = ics2;
             ic.obj[0].second = hb["entries"][3]["certificate"];
             Value r = receipt2;
             r.set("input_certificates", ic);
             b = entry_set(b, 2, "certified_receipt", r);
         }), "entry 2: an input certificate must build its sequence from letters alone"},
        {"the input certificates on the entry (bundles of v3.1.0)", with(hb, [&](Value& b) {
             b = entry_set(b, 2, "certified_receipt", without(receipt2, "input_certificates"));
             b = entry_set(b, 2, "input_certificates", ics2);
         }), ""},
        {"input_certificates as a list", with(hb, [&](Value& b) {
             Value l = Value::array();
             l.push(Value::integer(1));
             b = entry_set(b, 3, "input_certificates", l);
         }), "entry 3: input_certificates must be an object"},
        {"a receipt for slice", with(hb, [&](Value& b) {
             Value r = hb["entries"][1]["certified_receipt"];
             r.set("op", Value::string("slice"));
             b = entry_set(b, 1, "certified_receipt", r);
         }), "entry 1: the receipt does not apply a delta to the previous sequence"},
        {"nine parents", entry_set(hb, 0, "parents", nine), "entry 0: a commit has at most 8 parents"},
        {"parents given as a string", entry_set(hb, 0, "parents", Value::string("abc")), "entry 0: parents must be a list"},
        {"time -1", entry_set(hb, 0, "time", Value::integer(-1)), "entry 0: commit time must not be negative"},
        {"time 2^64", entry_set(hb, 0, "time", num("18446744073709551616", Value::Type::Int)), "entry 0: commit time must be below 2^64"},
        {"time 1.5", entry_set(hb, 0, "time", num("1.5", Value::Type::Float)), "entry 0: commit time must be an integer below 2^64"},
        {"an author of 19 bytes", entry_set(hb, 0, "author", Value::string(hb["entries"][0]["author"].as_str().substr(0, 40))),
         "entry 0: expected 20 bytes, got 19"},
        {"a commit id in uppercase hex", entry_set(hb, 0, "commit", Value::string(commit_upper)), ""},
        {"a commit id with a space", entry_set(hb, 0, "commit", Value::string(commit0.substr(0, 10) + " " + commit0.substr(11))), "malformed hex string"},
        {"a commit id of 31 bytes", entry_set(hb, 0, "commit", Value::string(commit0.substr(0, 64))), "expected 32 bytes, got 31"},
        {"no commit id", with(hb, [](Value& b) {
             Value e = b["entries"];
             e.arr[0] = without(e.arr[0], "commit");
             b.set("entries", e);
         }), "malformed history bundle: KeyError 'commit'"},
        {"no head", without(hb, "head"), ""},
        {"root_sequence null", with(hb, [](Value& b) { b.set("root_sequence", Value::null()); }), "expected a hex string"},
        {"a certificate and a receipt on one change", two_receipts, "entry 3: a change carries one proof, a certified receipt or a certificate"},
    };
    for (const auto& t : hcases) {
        ++g_cur->vectors;
        guard(std::get<0>(t), [&] {
            HistorySummary hs;
            const std::optional<std::string> why = refusal([&] { hs = verify_history(std::get<1>(t), root); });
            const std::string& want = std::get<2>(t);
            check(want.empty() ? (!why && sorted_json(to_json_value(hs)) == good) : why == want,
                  "history with " + std::get<0>(t) + ": " + (want.empty() ? "accepted, the same summary" : "refused, \"" + want + "\""),
                  why.value_or("(accepted)"));
        });
    }
    ++g_cur->vectors;
    guard("lifts", [&] {
        const std::vector<Interval> ivs = intervals_of(hacc["lift"]["intervals"]);
        check_eq(refusal([&] { lift_history(hb, {{5, 3}}, true, root); }).value_or("(accepted)"), "intervals are [start, end) with start <= end",
                 "lifting [5, 3): refused after the history verifies");
    });

    // histories built here: a view root, a change certified from it, a commit that keeps the sequence
    auto dna = [](uint64_t seed, size_t n) {
        Bytes b = stream(seed, n);
        for (uint8_t& c : b) c = static_cast<uint8_t>(1u << (c & 3));
        return b;
    };
    const Bytes a_codes = dna(31, 30000);
    Bytes b_codes(a_codes.begin(), a_codes.begin() + 20000);
    const Bytes tail = dna(32, 500);
    b_codes.insert(b_codes.end(), tail.begin(), tail.end());
    const SeqTree A = build(a_codes, DNA), B = build(b_codes, DNA);
    SplicePiece head_piece;
    head_piece.end = 20000;
    SplicePiece lit;
    lit.literal = true;
    lit.codes = tail;
    const Value cert_ab = to_json_value(full_certificate(DNA, {&A}, {head_piece, lit}, B));
    SplicePiece all;
    all.literal = true;
    all.codes = b_codes;
    const Value cert_letters = to_json_value(full_certificate(DNA, {}, {all}, B));
    const Hash mask = keccak256(Bytes{1, 2, 3});
    const Address author{{0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11}};
    auto make_history = [&](const Value& member, const Value& layers, const Value& cert1, const std::function<void(Value&)>& tweak) {
        Value entries = Value::array();
        std::optional<Hash> prev;
        for (int k = 0; k < 3; ++k) {
            Value e = Value::object();
            Value meta = Value::object();
            meta.set("m", Value::integer(k));
            Hash tree = k == 0 ? Hash{} : B.id();
            if (k == 0) {
                std::vector<std::pair<int, Hash>> ls;
                for (const Value& l : layers.arr)
                    if (l.is_array() && l.size() == 2 && l[0].is_int() && l[0].text.size() < 4 && l[1].is_string() && l[1].text.size() == 66)
                        ls.push_back({static_cast<int>(l[0].as_i64()), hash_from_hex(l[1].as_str())});
                tree = view_id(A.id(), ls);
            }
            std::vector<Hash> parents;
            if (prev) parents.push_back(*prev);
            const Hash cid = commit_id(tree, parents, author, 1761264000 + 60 * static_cast<uint64_t>(k), meta_digest(meta));
            e.set("commit", Value::string(hex(cid)));
            e.set("tree", Value::string(hex(tree)));
            Value ps = Value::array();
            for (const Hash& x : parents) ps.push(Value::string(hex(x)));
            e.set("parents", ps);
            e.set("author", Value::string(hex(Bytes(author.begin(), author.end()))));
            e.set("time", Value::uinteger(1761264000 + 60 * static_cast<uint64_t>(k)));
            e.set("meta", meta);
            e.set("sequence", Value::string(hex(k == 0 ? A.id() : B.id())));
            if (k == 0) {
                Value v = Value::object();
                v.set("seq", Value::string(hex(A.id())));
                v.set("layers", layers);
                e.set("view", v);
            }
            if (k == 1) e.set("certificate", cert1);
            entries.push(e);
            prev = cid;
        }
        Value b = Value::object();
        b.set("gsq", Value::integer(3));
        b.set("kind", Value::string("history"));
        b.set("member", member);
        b.set("root_sequence", Value::string(hex(A.id())));
        b.set("head", Value::string(hex(*prev)));
        b.set("entries", entries);
        tweak(b);
        return b;
    };
    Value mask_layers = Value::array();
    {
        Value l = Value::array();
        l.push(Value::integer(KIND_MASK));
        l.push(Value::string(hex(mask)));
        mask_layers.push(l);
    }
    const auto nothing = [](Value&) {};
    const Value h2 = make_history(Value::null(), mask_layers, cert_ab, nothing);
    ++g_cur->vectors;
    guard("view root", [&] {
        HistorySummary hs;
        const std::optional<std::string> why = refusal([&] { hs = verify_history(h2, A.id()); });
        check(!why && hs.commits == 3 && hs.changes == 1 && hs.root == A.id() && hs.sequence == B.id() && hs.member.is_null(),
              "a history from a view of A, one certified change to B, one commit keeping B: accepted (3 commits, 1 change)", why.value_or(""));
        check_eq(py(lifted_json(lift_history(h2, {{10, 20}, {19995, 20005}, {25000, 25010}}, true))), "[[[10, 20]], [], []]",
                 "lifted strictly: kept, split by the seam, deleted");
        check_eq(py(lifted_json(lift_history(h2, {{10, 20}, {19995, 20005}, {25000, 25010}}, false))), "[[[10, 20]], [[19995, 20000]], []]",
                 "lifted loosely: the kept part of the split interval");
    });
    Value layers_digits = Value::array(), layers_256 = Value::array(), layers_short = Value::array();
    {
        Value l = Value::array();
        l.push(Value::string("4"));
        l.push(Value::string(hex(mask)));
        layers_digits.push(l);
        Value l2 = Value::array();
        l2.push(Value::integer(256));
        l2.push(Value::string(hex(mask)));
        layers_256.push(l2);
        Value l3 = Value::array();
        l3.push(Value::integer(4));
        layers_short.push(l3);
    }
    const std::vector<std::tuple<std::string, Value, std::string>> built = {
        {"the change certified from letters alone", make_history(Value::null(), mask_layers, cert_letters, nothing),
         "entry 1: the certificate's first input must be the previous sequence"},
        {"a view layer kind as a string of digits", with(h2, [&](Value& b) {
             Value e = b["entries"];
             Value v = e.arr[0]["view"];
             v.set("layers", layers_digits);
             e.arr[0].set("view", v);
             b.set("entries", e);
         }), ""},
        {"a view layer kind 256", with(h2, [&](Value& b) {
             Value e = b["entries"];
             Value v = e.arr[0]["view"];
             v.set("layers", layers_256);
             e.arr[0].set("view", v);
             b.set("entries", e);
         }), "malformed history bundle: ValueError bytes must be in range(0, 256)"},
        {"a view layer without its id", with(h2, [&](Value& b) {
             Value e = b["entries"];
             Value v = e.arr[0]["view"];
             v.set("layers", layers_short);
             e.arr[0].set("view", v);
             b.set("entries", e);
         }), "malformed history bundle: ValueError not enough values to unpack (expected 2, got 1)"},
        {"a view of another sequence", with(h2, [&](Value& b) {
             Value e = b["entries"];
             Value v = e.arr[0]["view"];
             v.set("seq", Value::string(hex(B.id())));
             e.arr[0].set("view", v);
             b.set("entries", e);
         }), "entry 0: view id mismatch"},
        {"a member name without member proofs", with(h2, [&](Value& b) { b.set("member", Value::string("chr1")); }),
         "entry 1: a member history needs a member proof"},
        {"a head that is not the last commit", with(h2, [&](Value& b) { b.set("head", b["entries"][1]["commit"]); }),
         "head is not the last entry's commit"},
        {"a root_sequence that is not the first sequence", with(h2, [&](Value& b) { b.set("root_sequence", Value::string(hex(B.id()))); }),
         "root_sequence is not the first entry's sequence"},
    };
    const char* dump = std::getenv("GSQ_TEST_DUMP");   // for checking these against the reference
    if (dump) {
        std::ofstream(std::string(dump) + "/history_built.json") << py(h2);
        std::ofstream f(std::string(dump) + "/history_built_cases.json");
        Value all_cases = Value::array();
        for (const auto& t : built) {
            Value c = Value::object();
            c.set("name", Value::string(std::get<0>(t)));
            c.set("bundle", std::get<1>(t));
            c.set("error", Value::string(std::get<2>(t)));
            all_cases.push(c);
        }
        f << py(all_cases);
    }
    for (const auto& t : built) {
        ++g_cur->vectors;
        guard(std::get<0>(t), [&] {
            const std::optional<std::string> why = refusal([&] { verify_history(std::get<1>(t)); });
            const std::string& want = std::get<2>(t);
            check(want.empty() ? !why : why == want,
                  "built history with " + std::get<0>(t) + ": " + (want.empty() ? "accepted" : "refused, \"" + want + "\""), why.value_or("(accepted)"));
        });
    }
}

// ============================================================================ this port's own checks
static void run_selfchecks(const std::vector<SeqTree>& trees, const Value& L) {
    group("self", "selfcheck");
    for (const SeqTree& t : trees) {
        ++g_cur->vectors;
        const std::string tag = std::string(profile_name(t.profile)) + "/" + std::to_string(t.n);
        guard(tag, [&] {
            auto get = [&](const Hash& h) -> const Bytes* {
                auto it = t.objects.find(h);
                return it == t.objects.end() ? nullptr : &it->second;
            };
            check(check_tree(t.profile, t.n, t.top(), get) > 0, tag + " check_tree accepts the built tree");
            if (t.n < 2) return;
            // tampering: a flipped leaf byte, a wrong id, a dropped node must all fail
            const RangeProof p = prove(t, t.n / 3, std::min<uint64_t>(t.n, t.n / 3 + 50));
            RangeProof bad = p;
            bad.leaves[0].back() ^= 0x01;
            check_throws([&] { verify(bad); }, tag + " tampered leaf rejected");
            bad = p;
            bad.id[5] ^= 0x80;
            check_throws([&] { verify(bad); }, tag + " wrong id rejected");
            if (!p.nodes.empty()) {
                bad = p;
                bad.nodes.erase(bad.nodes.begin());
                check_throws([&] { verify(bad); }, tag + " missing node rejected");
            }
            bad = p;                                   // a forged length with a matching id
            bad.n = p.n + 1;
            bad.id = seq_id(bad.profile, bad.n, bad.top);
            check_throws([&] { verify(bad); }, tag + " forged length rejected");
            bad = p;                                   // the right tree under another profile family
            bad.profile = t.profile == PROTEIN ? DNA : PROTEIN;
            bad.id = seq_id(bad.profile, bad.n, bad.top);
            check_throws([&] { verify(bad); }, tag + " leaf family mismatch rejected");
            // full-length proof decodes the whole sequence
            const Bytes all = verify(prove(t, 0, t.n));
            Bytes ref;
            for (const Item& it : t.levels[0]) {
                Bytes c;
                decode_leaf(t.objects.at(it.hash), c);
                ref.insert(ref.end(), c.begin(), c.end());
            }
            check(all == ref, tag + " full-range proof round trip");
            // the same codes cut at a position that is not a canonical boundary: local validation
            // (THEORY.md, Theorem 2) must reject the tree although every object is well formed
            if (t.n >= 3000) {
                const Family fam = family_of(t.profile);
                const uint64_t cut = 2999;
                ObjectStore objs;
                const Bytes l1 = encode_leaf(fam, all.data(), cut), l2 = encode_leaf(fam, all.data() + cut, all.size() - cut);
                const std::vector<Item> kids = {{leaf_hash(l1), cut}, {leaf_hash(l2), t.n - cut}};
                objs[kids[0].hash] = l1;
                objs[kids[1].hash] = l2;
                const Bytes node = encode_node(1, kids);
                const Hash top = keccak256(node);
                objs[top] = node;
                auto get2 = [&](const Hash& h) -> const Bytes* {
                    auto it = objs.find(h);
                    return it == objs.end() ? nullptr : &it->second;
                };
                check_throws([&] { check_tree(t.profile, t.n, top, get2); }, tag + " non-canonical cut rejected by check_tree");
            }
        });
    }
    ++g_cur->vectors;
    guard("forged lengths", [&] {
        // Anyone can compute a valid id for any n (the Go port's finding): a claimed range must not
        // size a buffer before the objects behind it are checked. Here no object exists at all.
        RangeProof f;
        f.profile = DNA;
        f.n = 1ULL << 62;
        f.top.fill(0x42);
        f.id = seq_id(f.profile, f.n, f.top);
        f.end = f.n;
        check_throws([&] { verify(f); }, "range of 2^62 with no objects: refused without allocating");
        // A non-canonical tree whose nodes repeat one subtree 64 times per level claims a length of
        // 1,024 x 64^6 symbols with seven objects; a small range verifies, a long one meets the cap.
        const Bytes leaf = encode_leaf(Family::Nuc, normalize(std::string(1024, 'A'), DNA));
        Item it{leaf_hash(leaf), 1024};
        std::vector<Bytes> nodes;
        for (unsigned lvl = 1; lvl <= 6; ++lvl) {
            const Bytes node = encode_node(lvl, std::vector<Item>(64, it));
            nodes.push_back(node);
            it = Item{keccak256(node), it.len * 64};
        }
        RangeProof bomb;
        bomb.profile = DNA;
        bomb.n = it.len;
        bomb.top = it.hash;
        bomb.id = seq_id(DNA, bomb.n, bomb.top);
        bomb.nodes = nodes;
        bomb.leaves = {leaf};
        bomb.start = 5;
        bomb.end = 4000;
        check(verify(bomb).size() == 3995, "deduplicated forged tree: a small range verifies");
        bomb.end = bomb.n;
        check_throws([&] { verify(bomb, 1 << 20); }, "deduplicated forged tree: a range over the caller's limit is refused");
        // Child lengths that add up to the span only modulo 2^64 (the reference's integers and the
        // contracts' uint256 do not wrap): a top over [inner, leaf] of lengths 2^64 - 3 and 8 claims
        // n = 5, and position 3 would resolve to a 12-symbol leaf.
        const Bytes small = encode_leaf(Family::Nuc, normalize("ACGTACGTACGT", DNA));
        const Hash sh = leaf_hash(small);
        const Bytes inner = encode_node(1, std::vector<Item>{{sh, 12}, {sh, UINT64_MAX - 14}});
        const Bytes wtop = encode_node(2, std::vector<Item>{{keccak256(inner), UINT64_MAX - 2}, {sh, 8}});
        RangeProof wrap;
        wrap.profile = DNA;
        wrap.n = 5;
        wrap.top = keccak256(wtop);
        wrap.id = seq_id(DNA, 5, wrap.top);
        wrap.end = 5;
        wrap.nodes = {wtop, inner};
        wrap.leaves = {small};
        check_throws([&] { verify(wrap); }, "child lengths adding up to n only modulo 2^64: range proof refused");
        check_throws([&] { verify_symbol(wrap.id, DNA, 5, wrap.top, wrap.nodes, small, 3); },
                     "child lengths adding up to n only modulo 2^64: path proof refused");
        const ObjectStore wobjs = {{wrap.top, wtop}, {keccak256(inner), inner}, {sh, small}};
        check_throws([&] {
            check_tree(DNA, 5, wrap.top, [&](const Hash& h) -> const Bytes* {
                auto it = wobjs.find(h);
                return it == wobjs.end() ? nullptr : &it->second;
            });
        }, "child lengths adding up to n only modulo 2^64: check_tree refuses");
        std::vector<Bytes> twelve;
        for (uint8_t i = 0; i < 12; ++i) twelve.push_back(Bytes{i});
        const Bytes page = encode_page(twelve);
        const Hash ph = page_hash(page);
        const Bytes rinner = encode_node(1, std::vector<Item>{{ph, 12}, {ph, UINT64_MAX - 14}});
        const Bytes rtop = encode_node(2, std::vector<Item>{{keccak256(rinner), UINT64_MAX - 2}, {ph, 8}});
        RecordProof rwrap;
        rwrap.rkind = KIND_LIST;
        rwrap.count = 5;
        rwrap.top = keccak256(rtop);
        rwrap.rtree = rtree_id(KIND_LIST, 5, rwrap.top);
        rwrap.index = 3;
        rwrap.nodes = {rtop, rinner};
        rwrap.page = page;
        check_throws([&] { verify_index(rwrap); }, "child lengths adding up to count only modulo 2^64: record proof refused");
    });
    ++g_cur->vectors;
    guard("records", [&] {
        std::vector<Bytes> recs;
        for (const Value& x : L["list_tree"]["records"].arr) recs.push_back(unhex(x.as_str()));
        const RTree rt = build_rtree(KIND_LIST, recs);
        bool all = true;
        for (uint64_t i = 0; i < rt.count; ++i) all = all && verify_index(prove_index(rt, i)) == recs[i];
        check(all, "every list record proof verifies");
        std::vector<Bytes> mrecs;
        const std::vector<std::string> keys = strs(L["map_tree"]["keys"]);
        for (const std::string& k : keys) mrecs.push_back(map_record(k, bytes_of(std::string(k.rbegin(), k.rend()))));
        const RTree mp = build_rtree(KIND_MAP, mrecs);
        bool found = true;
        for (size_t i = 0; i < keys.size(); ++i) {
            const auto r = verify_lookup(lookup(mp, bytes_of(keys[i])), bytes_of(keys[i]));
            found = found && r && *r == mrecs[i];
        }
        check(found, "every map key is found with a verified proof");
        bool absent = true;
        for (const char* k : {"K", "K99999z", "K5", "Z", "K12714x"})
            absent = absent && !verify_lookup(lookup(mp, bytes_of(k)), bytes_of(k)).has_value();
        check(absent, "absent keys (before, between, after) are proven absent");
        check_throws([&] { build_rtree(KIND_MAP, {mrecs[1], mrecs[0]}); }, "unsorted map records rejected");
        Hash h{};
        const std::vector<Item> kid = {{h, 5}};
        const Bytes node = encode_node(1, kid);
        Bytes empty_child = node, level0 = node;
        for (size_t b = 3; b < 11; ++b) empty_child[b] = 0;
        level0[1] = 0;
        std::vector<Item> ks;
        check_throws([&] { decode_node(empty_child, ks); }, "node with an empty child rejected");
        check_throws([&] { decode_node(level0, ks); }, "node at level 0 rejected");
        check_throws([&] { encode_node(1, std::vector<Item>(65, Item{h, 1})); }, "node with 65 children not encoded");
        Bytes m65{D_NODE, 1, 65};
        m65.resize(3 + 40 * 65, 1);
        check_throws([&] { decode_node(m65, ks); }, "node with 65 children rejected");
        check_throws([&] { encode_page(std::vector<Bytes>{Bytes(4097, 1)}); }, "record over 4,096 bytes not encoded");
    });
    ++g_cur->vectors;
    guard("deltas", [&] {
        const Bytes base = normalize("ACGTACGTTTTTGGGGCCCCAAAATTTTACGTAGCTAGCTAGCATCGATCGACT", DNA);
        const std::vector<Edit> es = {{3, 2, normalize("GG", DNA)}, {10, 0, normalize("A", DNA)}, {11, 1, {}}, {40, 3, normalize("NNNN", DNA)}};
        check(from_records(to_records(es, Family::Nuc), Family::Nuc) == canonicalize(es, base.size()), "to_records/from_records round trip");
        check_throws([&] { canonicalize({{5, 3, {}}, {6, 1, {}}}); }, "overlapping edits rejected");
        check_throws([&] { apply_edits(base, {{base.size(), 1, {}}}); }, "edit past the end rejected");
        check_throws([&] { from_records({encode_delta_record(5, 0, 0, 0, {})}); }, "no-op record rejected");
        check_throws([&] { from_records({encode_delta_record(9, 1, 0, 0, {}), encode_delta_record(5, 1, 0, 0, {})}); },
                     "unsorted records rejected");
        check_throws([&] { from_records({encode_delta_record(5, 1, 0, 0, {}), encode_delta_record(6, 1, -1, 0, {})}); },
                     "touching records rejected");
        check_throws([&] { decode_delta_record(encode_delta_record(5, 0, 0, 1, {16}), Family::Nuc); }, "raw code outside the alphabet rejected");
        const Bytes leafrec = encode_delta_record(5, 0, 0, TAG_INS_LEAF, encode_leaf(Family::Aa, Bytes(200, 1)));
        check_throws([&] { decode_delta_record(leafrec, Family::Nuc); }, "inline leaf of another family rejected");
    });
    ++g_cur->vectors;
    guard("metadata", [&] {
        auto canon = [](const std::string& text) { return canonical_json(parse_metadata_json(text)); };
        check_eq(canon("{\"b\":[1,{\"z\":null,\"a\":true}],\"a\":\"x\\u007f\\n\"}"), "{\"a\":\"x\\u007f\\n\",\"b\":[1,{\"a\":true,\"z\":null}]}",
                 "canonical JSON: sorting and escapes");
        check_eq(canon("[\"caf\xc3\xa9 \xf0\x9f\xa7\xac\", \"\\u00e9\\ud83e\\udddd\"]"), "[\"caf\\u00e9 \\ud83e\\uddec\",\"\\u00e9\\ud83e\\udddd\"]",
                 "non-ASCII (raw UTF-8 or escaped) is escaped as \\uxxxx, surrogate pairs above U+FFFF");
        check_eq(canon("[9007199254740991, -9007199254740991, -0]"), "[9007199254740991,-9007199254740991,0]", "integer bounds");
        check_throws([&] { canon("{\"caf\\u00e9\": 1}"); }, "non-ASCII key refused");
        check_throws([&] { canon("[\"\xc0\xaf\"]"); }, "overlong UTF-8 refused");
        check_throws([&] { canon("[\"\xed\xa0\x80\"]"); }, "UTF-8-encoded surrogate refused");
        check_throws([&] { canon("[\"\xf4\x90\x80\x80\"]"); }, "code point above U+10FFFF refused");
        check_throws([&] { canon("[\"\xe2\x82\"]"); }, "truncated UTF-8 refused");
        check_throws([&] { canon("[\"\\udc00\\ud800\"]"); }, "reversed surrogate escapes refused");
        check_throws([&] { canon("[1e3]"); }, "exponent notation refused (not an integer)");
        check_throws([&] { canon("[9007199254740992]"); }, "2^53 refused");
        check_throws([&] { canon("{\"a\":1,\"\\u0061\":2}"); }, "a key repeated through an escape refused");
        std::string big = "{";                         // objects past 8 keys find earlier keys by hash
        for (int k = 0; k < 20; ++k) big += "\"k" + std::to_string(k) + "\":" + std::to_string(k) + ",";
        check_throws([&] { canon(big + "\"\\u006b3\":1}"); }, "a key repeated after 20 others refused");
        check_eq(canon(big + "\"k20\":20}").substr(0, 16), "{\"k0\":0,\"k1\":1,\"", "an object of 21 distinct keys accepted");
        const Value last = json::parse(big + "\"k3\":99}");
        check(last.obj.size() == 20 && last.obj[3].first == "k3" && last.obj[3].second.as_i64() == 99,
              "json::parse keeps the last value of a repeated key at its first position, as Python's dict");
        check_throws([&] { canon("\xef\xbb\xbf[]"); }, "byte-order mark refused");
        check_throws([&] { canon("[1,]"); }, "trailing comma refused");
        check_throws([&] { canon("/* c */ []"); }, "comment refused");
        check_eq(canon(std::string(32, '[') + std::string(32, ']')), std::string(32, '[') + std::string(32, ']'), "arrays 32 deep accepted");
        check_throws([&] { canon(std::string(16, '[') + "{\"k\":" + std::string(16, '[') + std::string(16, ']') + "}" + std::string(16, ']')); },
                     "33 levels mixing arrays and objects refused");
        Value deep = Value::array();
        for (int k = 0; k < 32; ++k) {
            Value outer = Value::array();
            outer.push(std::move(deep));
            deep = std::move(outer);
        }
        check_throws([&] { canonical_json(deep); }, "a value nested 33 deep refused by canonical_json");
    });
    ++g_cur->vectors;
    guard("rules", [&] {
        // tests/test_conformance_rules.py: the refusals and verifier rules every implementation shares
        const Bytes x = normalize("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", DNA);
        check(run_op(OP_TRANSLATE, {{DNA, x}}, translate_params(2, 11, false)).profile == PROTEIN, "rules: translate frame 2, table 11");
        Bytes slice_long = slice_params(0, 5);
        slice_long.push_back(0);
        const std::vector<std::pair<const char*, std::function<void()>>> refused = {
            {"translate frame 3", [&] { run_op(OP_TRANSLATE, {{DNA, x}}, Bytes{3, 1, 0}); }},
            {"translate params of 4 bytes", [&] { run_op(OP_TRANSLATE, {{DNA, x}}, Bytes{0, 1, 0, 0}); }},
            {"slice params of 17 bytes", [&] { run_op(OP_SLICE, {{DNA, x}}, slice_long); }},
            {"convert DNA to DNA", [&] { run_op(OP_CONVERT, {{DNA, x}}, Bytes{DNA}); }},
            {"convert PROTEIN to RNA", [&] { run_op(OP_CONVERT, {{PROTEIN, Bytes{1}}}, Bytes{RNA}); }},
            {"revcomp with a parameter byte", [&] { run_op(OP_REVCOMP, {{DNA, x}}, Bytes{0}); }},
            {"concat of no inputs", [&] { run_op(OP_CONCAT, {}, Bytes{}); }},
            {"slice of two inputs", [&] { run_op(OP_SLICE, {{DNA, x}, {DNA, x}}, slice_params(0, 1)); }},
            {"B8 leaf of 16,385 symbols", [&] { Bytes c; decode_leaf(encode_leaf(Family::Byte, Bytes(16385, 'A')), c); }},
            {"page of 65 records", [&] { Bytes pg{0x10, 0x00, 0x41}; pg.resize(3 + 2 * 65, 0); decode_page(pg); }},
            {"assembly name with a space", [&] { Bytes rec{0x02, 'a', ' '}; rec.resize(3 + 40, 0); parse_assembly_record(rec); }},
            {"assembly name of length 0", [&] { Bytes rec{0x00}; rec.resize(41, 0); parse_assembly_record(rec); }},
        };
        for (const auto& c : refused) check_throws(c.second, std::string("rules: ") + c.first + " refused");
        Bytes ok16384;
        decode_leaf(encode_leaf(Family::Byte, Bytes(16384, 'A')), ok16384);
        Bytes pg64{0x10, 0x00, 0x40};
        pg64.resize(3 + 2 * 64, 0);
        check(ok16384.size() == 16384 && decode_page(pg64).size() == 64, "rules: Lmax and R_MAX themselves accepted");
        Hash tree, h;
        tree.fill(1);
        Address au;
        au.fill(2);
        Value mo = Value::object();
        mo.set("m", Value::string("x"));
        std::vector<Hash> parents;
        for (int i = 0; i < 8; ++i) {
            h.fill(static_cast<uint8_t>(i));
            parents.push_back(h);
        }
        check(accepts([&] { commit_id(tree, parents, au, 1, meta_digest(mo)); }), "rules: 8 parents accepted");
        parents.push_back(h);
        check_throws([&] { commit_id(tree, parents, au, 1, meta_digest(mo)); }, "rules: 9 parents refused");
        check(refget_id(normalize("HELLO", TEXT), TEXT) && !refget_id(normalize("Hello", TEXT), TEXT) &&
                  !md5_id(normalize("HELL0", TEXT), TEXT),
              "rules: refget and MD5 only for letters A-Z");
        // verifiers over a tree with a long run of N (repeated leaves)
        std::string s;
        for (int i = 0; i < 3000; ++i) s += "ACGTTGCAAC";
        s += std::string(40000, 'N');
        for (int i = 0; i < 3000; ++i) s += "GATTACA";
        const Bytes codes = normalize(s, DNA);
        const SeqTree t = build(codes, DNA);
        bool paths = true;
        for (uint64_t pos : std::vector<uint64_t>{0, 17, 29999, 30000, 69999, t.n - 1}) {
            const PathProof pp = path_proof(t, pos);
            paths = paths && verify_symbol(t.id(), DNA, t.n, t.top(), pp.nodes, pp.leaf, pos) == codes[pos];
        }
        check(paths, "rules: path proofs at the edges of the N run verify");
        const PathProof p5 = path_proof(t, 5);
        check_throws([&] { verify_symbol(t.id(), DNA, t.n, t.top(), p5.nodes, p5.leaf, 60000); }, "rules: a position in another leaf refused");
        check_throws([&] {
            const std::vector<Bytes> fewer(p5.nodes.begin() + (p5.nodes.empty() ? 0 : 1), p5.nodes.end());
            verify_symbol(t.id(), DNA, t.n, t.top(), fewer, p5.leaf, 5);
        }, "rules: a path without its top node refused");
        const RangeProof pr = prove(t, 30000, 70000);
        check(verify(pr, 40000).size() == 40000, "rules: a range of exactly the caller's bound verifies");
        check_throws([&] { verify(pr, 39999); }, "rules: a range one over the caller's bound refused");
        std::vector<Bytes> recs;
        for (int i = 0; i < 100; ++i) recs.push_back(Bytes{static_cast<uint8_t>(i)});
        const Value good = to_json_value(prove_index(build_rtree(KIND_LIST, recs), 10));
        for (const char* idx : {"-1", "100", "true"}) {
            Value g = good;
            g.set("index", json::parse(idx));
            check_throws([&] { verify_index(record_proof_from_json(g)); }, std::string("rules: record index ") + idx + " refused");
        }
    });
    ++g_cur->vectors;
    guard("derive", [&] {
        const Bytes x = normalize("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", DNA);
        check_eq(render(translate(x, 0, 1, false), PROTEIN), "MAIVMGR*KGAR*", "translate table 1");
        check(revcomp(revcomp(x)) == x, "revcomp is an involution");
        check(refget_id(normalize("HELLO", TEXT), TEXT) == "SQ." + sha512t24u("HELLO", 5) && !refget_id(normalize("Hello", TEXT), TEXT),
              "refget letters A-Z only");
        check(cid_raw_keccak(Bytes{0x00}).size() == 59 && cid_raw_keccak(Bytes{0x00})[0] == 'b', "CID shape");
    });
    ++g_cur->vectors;
    guard("hashes", [&] {
        const auto s512 = sha512("abc", 3);
        check_eq(hex(s512.data(), s512.size(), false),
                 "ddaf35a193617abacc417349ae20413112e6fa4e89a97ea20a9eeee64b55d39a2192992a274fc1a836ba3c23a3feebbd454d4423643ce80e2a9ac94fa54ca49f",
                 "sha512(abc)");
        const std::string m(200, 'a');
        const auto s2 = sha512(m.data(), m.size());
        check_eq(hex(s2.data(), s2.size(), false),
                 "4b11459c33f52a22ee8236782714c150a3b2c60994e9acee17fe68947a3e6789f31e7668394592da7bef827cddca88c4e6f86e4df7ed1ae6cba71f3e98faee9f",
                 "sha512(a x 200)");
        const auto d5 = md5("abc", 3);
        check_eq(hex(d5.data(), d5.size(), false), "900150983cd24fb0d6963f7d28e17f72", "md5(abc)");
        const std::string big(1000, 'x');
        Keccak256 k;
        for (size_t i = 0; i < big.size(); i += 7) k.update(big.data() + i, std::min<size_t>(7, big.size() - i));
        check(k.digest() == keccak256(big.data(), big.size()), "incremental Keccak equals one-shot");
    });
}

// ============================================================================ decoder fuzzing
// Strictness (§3, §5, §7, §8.1): mutate valid objects at random; whenever a strict decoder accepts
// the bytes, re-encoding what it decoded must give exactly those bytes (one encoding per value),
// and no input may make a decoder fail other than with gsq::Error.
struct SplitMix {
    uint64_t s;
    uint64_t next() {
        uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    size_t below(size_t n) { return n ? static_cast<size_t>(next() % n) : 0; }
};

static Bytes mutate(SplitMix& r, Bytes x) {
    const int k = 1 + static_cast<int>(r.below(3));
    for (int t = 0; t < k; ++t) {
        switch (r.below(7)) {
            case 0: if (!x.empty()) x[r.below(x.size())] ^= static_cast<uint8_t>(1u << r.below(8)); break;
            case 1: if (!x.empty()) x[r.below(x.size())] = static_cast<uint8_t>(r.next()); break;
            case 2: x.resize(r.below(x.size() + 1)); break;
            case 3: x.push_back(static_cast<uint8_t>(r.next())); break;
            case 4: x.insert(x.begin() + static_cast<std::ptrdiff_t>(r.below(x.size() + 1)), static_cast<uint8_t>(r.next())); break;
            case 5: if (x.size() > 1) x.erase(x.begin() + static_cast<std::ptrdiff_t>(r.below(x.size()))); break;
            default:  // header fields: small changes of a length or count byte
                if (x.size() > 6) {
                    uint8_t& b = x[1 + r.below(6)];
                    b = static_cast<uint8_t>(b + r.below(3) - 1);
                }
        }
    }
    return x;
}

static void run_fuzz(const Value& C, const Value& L, const Value& E, const Value& S, const std::vector<SeqTree>& trees) {
    group("self", "fuzz");
    SplitMix r{20261023};
    const int ITER = 4000;
    std::vector<Bytes> leaves, nodes, pages, drecs, arecs, bins;
    for (const char* k : {"proofs", "certificates", "reject"})
        for (const Value& v : S["binary"][k].arr) bins.push_back(unhex(v["hex"].as_str()));
    for (const Value& v : L["assembly_tree"]["records"].arr) arecs.push_back(unhex(v.as_str()));
    for (const Value& v : C["leaves"].arr) leaves.push_back(unhex(v["leaf"].as_str()));
    for (const Value& v : C["reject_leaves"].arr) leaves.push_back(unhex(v.as_str()));
    for (const Value& v : E["leaf_decode"].arr) leaves.push_back(unhex(v["leaf"].as_str()));
    for (const SeqTree& t : trees) {
        for (const Item& it : t.levels[0]) leaves.push_back(t.objects.at(it.hash));
        for (const Bytes& b : t.node_list()) nodes.push_back(b);
    }
    for (const Value& v : L["list_tree"]["pages"].arr) pages.push_back(unhex(v.as_str()));
    for (const Value& v : L["page_reject"].arr) pages.push_back(unhex(v["page"].as_str()));
    for (const Value& v : L["delta"]["records"].arr) drecs.push_back(unhex(v.as_str()));
    for (const Value& v : L["delta_reject"].arr) drecs.push_back(unhex(v.as_str()));
    for (const Value& v : E["delta_records"].arr) drecs.push_back(unhex(v["record"].as_str()));
    size_t accepted = 0, bad = 0, crashes = 0;
    std::string first;
    auto note = [&](const std::string& what, const Bytes& x) {
        ++bad;
        if (first.empty()) first = what + " " + trunc(hex(x), 80);
    };
    auto run = [&](auto&& body) {
        try {
            body();
        } catch (const gsq::Error&) {
        } catch (const std::exception& e) {
            ++crashes;
            if (first.empty()) first = std::string("non-gsq exception: ") + e.what();
        }
    };
    // once a decoder has accepted x, re-encoding must succeed and give back x
    auto reenc = [&](const char* what, const Bytes& x, auto&& encode) {
        try {
            if (encode() != x) note(what, x);
        } catch (const std::exception&) {
            note(std::string(what) + " (the encoder refuses what the decoder accepted)", x);
        }
    };
    for (int i = 0; i < ITER; ++i) {
        const Bytes x = mutate(r, leaves[r.below(leaves.size())]);
        run([&] {
            Bytes codes;
            const Family f = decode_leaf(x, codes);
            ++accepted;
            reenc("leaf", x, [&] { return encode_leaf(f, codes); });
        });
        Bytes y = nodes[r.below(nodes.size())];
        if (r.below(8) == 0 && y.size() >= 43) {           // structural: one child length becomes 0
            const size_t j = r.below((y.size() - 3) / 40);
            for (size_t b = 0; b < 8; ++b) y[3 + 40 * j + b] = 0;
        } else {
            y = mutate(r, y);
        }
        run([&] {
            std::vector<Item> kids;
            const unsigned lvl = decode_node(y, kids);
            ++accepted;
            reenc("node", y, [&] { return encode_node(lvl, kids); });
        });
        const Bytes z = mutate(r, pages[r.below(pages.size())]);
        run([&] {
            const std::vector<Bytes> recs = decode_page(z);
            ++accepted;
            reenc("page", z, [&] { return encode_page(recs); });
        });
        const uint64_t leaf_len = 1 + r.below(600);
        Bytes mr;
        if (r.below(2)) {
            mr.push_back(MASK_BITMAP);
            for (uint64_t b = 0; b < (leaf_len + 7) / 8; ++b) mr.push_back(static_cast<uint8_t>(r.next()));
        } else {
            for (int k = static_cast<int>(r.below(20)); k > 0; --k) {
                mr.push_back(0);
                mr.push_back(static_cast<uint8_t>(r.below(256)));
                mr.push_back(0);
                mr.push_back(static_cast<uint8_t>(1 + r.below(8)));
            }
        }
        mr = r.below(4) ? mutate(r, mr) : mr;
        run([&] {
            const std::vector<Run> runs = parse_mask_record(mr, leaf_len);
            ++accepted;
            reenc("mask record", mr, [&] { return mask_record(runs, leaf_len); });
        });
        const Bytes d = mutate(r, drecs[r.below(drecs.size())]);
        run([&] {
            const DeltaRecord dr = decode_delta_record(d, Family::Nuc);
            ++accepted;
            reenc("delta record", d, [&] {
                const Bytes payload = dr.tag == TAG_INS_LEAF ? encode_leaf(Family::Nuc, dr.ins) : dr.ins;
                return encode_delta_record(dr.pos, dr.del, dr.shift, dr.tag, payload);
            });
        });
        Bytes a = arecs[r.below(arecs.size())];
        if (r.below(4) == 0) a[1 + r.below(a[0])] = static_cast<uint8_t>(r.below(3) ? r.below(0x22) : 0x7E + r.below(3));
        else a = mutate(r, a);
        run([&] {
            const AssemblyEntry e = parse_assembly_record(a);
            ++accepted;
            reenc("assembly record", a, [&] { return assembly_record(e.name, e.id, e.n, e.mask ? &*e.mask : nullptr); });
        });
        // binary proofs and certificates (§6.1): one encoding per value, also through the JSON form
        const Bytes bx = mutate(r, bins[r.below(bins.size())]);
        run([&] {
            if (binary_kind(bx.data(), bx.size()) == BIN_KIND_RANGE) {
                const RangeProof p = decode_proof(bx);
                ++accepted;
                reenc("binary range proof", bx, [&] { return encode_proof(p); });
                reenc("binary range proof through JSON", bx, [&] { return encode_proof(range_proof_from_json(to_json_value(p))); });
            } else {
                const SpliceCertificate c = decode_certificate(bx);
                ++accepted;
                reenc("binary certificate", bx, [&] { return encode_certificate(c); });
                // the JSON reader also refuses a piece naming a missing input, as the reference's does
                bool named = true;
                for (const SplicePiece& pc : c.pieces) named = named && (pc.literal || pc.input < c.inputs.size());
                if (named)
                    reenc("binary certificate through JSON", bx, [&] { return encode_certificate(certificate_from_json(to_json_value(c))); });
            }
        });
    }
    const std::string pj = py(L["list_tree"]["proof_17"]);
    for (int i = 0; i < ITER; ++i) {
        std::string s = pj;
        for (int k = 1 + static_cast<int>(r.below(3)); k > 0; --k) {
            const size_t p = r.below(s.size());
            switch (r.below(3)) {
                case 0: s[p] = static_cast<char>(r.next()); break;
                case 1: s.erase(p, 1 + r.below(8)); break;
                default: s.insert(p, 1, "{}[]\",:0x\\u"[r.below(11)]);
            }
        }
        run([&] { verify_index(record_proof_from_json(json::parse(s))); });
        run([&] { canonical_json(json::parse(s)); });
        run([&] { canonical_json(parse_metadata_json(s)); });
    }
    g_cur->vectors = 10 * ITER;
    check(bad == 0, "accepted inputs re-encode to themselves (" + std::to_string(accepted) + " accepted)", first);
    check(crashes == 0, "decoders fail only with gsq::Error", first);
}

// ============================================================================ compact certificates under mutation (3.2)
// The layout of a valid compact certificate: the byte ranges worth aiming at (everything but the
// payloads of literal objects, letters codes and letters chunks: headers, counts, piece entries,
// derivations, and the tag and length of each literal entry and chunk), and the object entries, so that
// one can be replaced by a synthesized derivation. Read from the conformance vectors only.
struct CompactEntry {
    size_t start = 0, end = 0;                           // the entry's bytes
    bool derived = false;
    uint64_t size = 0;                                   // a literal node: children; a literal leaf: codes
};
struct CompactLayout {
    std::vector<std::pair<size_t, size_t>> hot;
    std::vector<CompactEntry> nodes, leaves;
    std::vector<std::pair<uint64_t, uint64_t>> letters;  // (piece index, codes) of each letters piece
    uint64_t pieces = 0;
};

static CompactLayout compact_layout(const Bytes& x) {
    CompactLayout L;
    size_t i = 0;
    auto need = [&](uint64_t k) {
        if (k > x.size() - i) throw Error("compact layout: truncated");
    };
    auto skip = [&](uint64_t k) {
        need(k);
        i += static_cast<size_t>(k);
    };
    auto u8 = [&]() -> uint8_t {
        need(1);
        return x[i++];
    };
    auto uv = [&]() { return read_uvarint(x.data(), x.size(), i); };
    auto be32 = [&](size_t p) -> uint64_t {
        if (p + 4 > x.size()) throw Error("compact layout: truncated");
        return (uint64_t(x[p]) << 24) | (uint64_t(x[p + 1]) << 16) | (uint64_t(x[p + 2]) << 8) | x[p + 3];
    };
    auto hot = [&](size_t a, size_t b) {
        if (b > a) L.hot.push_back({a, b});
    };
    skip(6);
    const uint64_t ni = uv();
    if (ni > x.size()) throw Error("compact layout: inputs");
    skip(40 * ni);
    hot(0, i);
    size_t s = i;
    L.pieces = uv();
    hot(s, i);
    for (uint64_t k = 0; k < L.pieces; ++k) {
        s = i;
        const uint8_t tag = u8();
        if (tag == 0x00) {
            uv();
            uv();
            uv();
            hot(s, i);
        } else if (tag == 0x01) {
            const uint64_t len = uv();
            hot(s, i);
            skip(len);
            L.letters.push_back({k, len});
        } else if (tag == 0x02) {
            const uint64_t total = uv();
            hot(s, i);
            uint64_t got = 0;
            while (got < total) {
                const size_t c0 = i;
                const uint64_t b = uv();
                if (b < 5) throw Error("compact layout: letters chunk");
                need(b);
                hot(c0, i + 5);                          // the chunk's length, then its leaf tag and L
                got += be32(i + 1);
                skip(b);
            }
            L.letters.push_back({k, total});
        } else {
            throw Error("compact layout: piece tag");
        }
    }
    s = i;
    skip(40);
    hot(s, s + 8);                                       // the output's n (its top is left to the uniform mutations)
    for (int list = 0; list < 2; ++list) {
        s = i;
        const uint64_t k = uv();
        hot(s, i);
        std::vector<CompactEntry>& entries = list ? L.leaves : L.nodes;
        for (uint64_t e = 0; e < k; ++e) {
            CompactEntry en;
            en.start = i;
            const uint8_t tag = u8();
            if (tag == 0x00) {
                const uint64_t ln = uv();
                hot(en.start, i);
                need(ln);
                if (ln >= 5) en.size = list ? be32(i + 1) : (ln - 3) / 40;
                skip(ln);
            } else if (tag == 0x01) {
                en.derived = true;
                if (list == 0) {
                    uv();
                    u8();
                    for (uint64_t m = uv(); m > 0; --m) {
                        if (u8() == 0x00) {
                            uv();
                            uv();
                        } else {
                            skip(32);
                            uv();
                        }
                    }
                } else {
                    for (uint64_t m = uv(); m > 0; --m) {
                        u8();
                        uv();
                        uv();
                        uv();
                    }
                }
                hot(en.start, i);
            } else {
                throw Error("compact layout: object tag");
            }
            en.end = i;
            entries.push_back(en);
        }
    }
    if (i != x.size()) throw Error("compact layout: trailing bytes");
    return L;
}

static void put_uvarint(Bytes& o, uint64_t v) {
    const Bytes b = uvarint(v);
    o.insert(o.end(), b.begin(), b.end());
}

// A derivation in place of entry `e` of the node (list 0) or leaf (list 1) list: references, levels,
// counts and ranges drawn around the values that matter (the literal entries, the ends of a source, 64
// children, Lmax codes, 2^64 - 1), so that one entry reaches every check of the building stage and,
// now and then, builds an object that the verifier then judges.
static Bytes synth_derivation(SplitMix& r, const CompactLayout& L, int list, uint64_t lmax) {
    const std::vector<CompactEntry>& entries = list ? L.leaves : L.nodes;
    std::vector<uint64_t> literal;
    for (size_t k = 0; k < entries.size(); ++k)
        if (!entries[k].derived) literal.push_back(k);
    auto index = [&](size_t n, const std::vector<uint64_t>& good) -> uint64_t {
        switch (r.below(6)) {
            case 0: return n;                            // missing
            case 1: return r.below(n + 3);
            case 2: return r.below(3) ? r.below(300) : r.next();
            default: return good.empty() ? r.below(n + 1) : good[r.below(good.size())];
        }
    };
    auto bound = [&](uint64_t len) -> uint64_t {
        switch (r.below(9)) {
            case 0: return 0;
            case 1: return 1;
            case 2: return len ? len - 1 : 0;
            case 3: return len;
            case 4: return len + 1;
            case 5: return r.below(2) ? lmax : lmax + 1;
            case 6: return r.below(2) ? UINT64_MAX : uint64_t(1) << (7 * (1 + r.below(9)));
            default: return r.below(len + 1);
        }
    };
    Bytes e{0x01};
    if (list == 0) {
        const uint64_t base = index(entries.size(), literal);
        const uint64_t kids = base < entries.size() ? entries[base].size : 64;
        put_uvarint(e, base);
        static const uint8_t levels[] = {0, 1, 1, 2, 3, 255};
        e.push_back(levels[r.below(6)]);
        const uint64_t nops = r.below(12) ? 1 + r.below(r.below(4) ? 3 : 70) : 0;
        put_uvarint(e, nops);
        for (uint64_t k = 0; k < nops; ++k) {
            if (r.below(4)) {                            // children [i, j) of the base
                uint64_t a = bound(kids), b = bound(kids);
                if (r.below(4) && a > b) std::swap(a, b);
                if (r.below(4) && a == b && b < UINT64_MAX) ++b;
                e.push_back(0x00);
                put_uvarint(e, a);
                put_uvarint(e, b);
            } else {                                     // one new child
                e.push_back(r.below(16) ? 0x01 : static_cast<uint8_t>(2 + r.below(254)));
                for (int t = 0; t < 32; ++t) e.push_back(static_cast<uint8_t>(r.next()));
                put_uvarint(e, r.below(8) ? 1 + r.below(100000) : r.below(2) ? 0 : UINT64_MAX);
            }
        }
    } else {
        const uint64_t nsegs = r.below(12) ? 1 + r.below(r.below(4) ? 3 : 40) : 0;
        put_uvarint(e, nsegs);
        std::vector<uint64_t> pieces;
        for (const auto& lp : L.letters) pieces.push_back(lp.first);
        for (uint64_t k = 0; k < nsegs; ++k) {
            const uint8_t kind = r.below(16) ? static_cast<uint8_t>(r.below(2)) : static_cast<uint8_t>(2 + r.below(254));
            uint64_t src = 0, len = 0;
            if (kind == 1) {
                src = index(L.pieces, pieces);
                for (const auto& lp : L.letters)
                    if (lp.first == src) len = lp.second;
            } else {
                src = index(entries.size(), literal);
                len = src < entries.size() ? entries[src].size : 0;
            }
            uint64_t a = bound(len), b = bound(len);
            if (r.below(4) && a > b) std::swap(a, b);
            if (r.below(4) && a == b && b < UINT64_MAX) ++b;
            e.push_back(kind);
            put_uvarint(e, src);
            put_uvarint(e, a);
            put_uvarint(e, b);
        }
    }
    return e;
}

static Bytes mutate_compact(SplitMix& r, const Bytes& src, const CompactLayout& L, uint64_t lmax) {
    Bytes x = src;
    int byte_mutations = 1 + static_cast<int>(r.below(3));
    if (r.below(10) < 3 && (!L.nodes.empty() || !L.leaves.empty())) {   // one entry becomes a derivation
        const int list = L.nodes.empty() ? 1 : L.leaves.empty() ? 0 : static_cast<int>(r.below(2));
        const CompactEntry& en = (list ? L.leaves : L.nodes)[r.below(list ? L.leaves.size() : L.nodes.size())];
        const Bytes d = synth_derivation(r, L, list, lmax);
        x.erase(x.begin() + static_cast<std::ptrdiff_t>(en.start), x.begin() + static_cast<std::ptrdiff_t>(en.end));
        x.insert(x.begin() + static_cast<std::ptrdiff_t>(en.start), d.begin(), d.end());
        byte_mutations = r.below(3) ? 0 : 1;
    }
    static const uint8_t interesting[] = {0x00, 0x01, 0x02, 0x03, 0x04, 0x3F, 0x40, 0x41, 0x7F, 0x80, 0x81, 0xFF};
    for (int t = 0; t < byte_mutations; ++t) {
        size_t p;                                        // a structural byte (most of the time) or any byte
        if (!L.hot.empty() && r.below(10) < 6) {
            const auto& h = L.hot[r.below(L.hot.size())];
            p = h.first + r.below(h.second - h.first);
        } else {
            p = r.below(x.size() + 1);
        }
        p = std::min(p, x.size());
        const bool at_byte = p < x.size();
        switch (r.below(8)) {
            case 0: if (at_byte) x[p] ^= static_cast<uint8_t>(1u << r.below(8)); break;                  // flip
            case 1: x.resize(r.below(2) ? p : r.below(x.size() + 1)); break;                              // truncate
            case 2: x.insert(x.begin() + static_cast<std::ptrdiff_t>(p), static_cast<uint8_t>(r.next())); break;   // insert
            case 3: if (at_byte) x.erase(x.begin() + static_cast<std::ptrdiff_t>(p)); break;              // delete
            case 4: if (at_byte) x[p] = interesting[r.below(sizeof interesting)]; break;
            case 5: if (at_byte) x[p] = static_cast<uint8_t>(x[p] + (r.below(2) ? 1 : 255)); break;      // +-1
            case 6: if (at_byte) x[p] = static_cast<uint8_t>(r.next()); break;
            default: x.insert(x.begin() + static_cast<std::ptrdiff_t>(p), interesting[r.below(sizeof interesting)]); break;
        }
    }
    if (x == src) x.push_back(static_cast<uint8_t>(r.next()));   // every sample differs from its source
    return x;
}

// The compact decoder's bound on the bytes it builds and its counting before copying
// (gl1seq.binary.decode_certificate_compact's max_bytes; tests/test_compact.py).
static void run_compact_decode_checks(const Value& S) {
    group("self", "compact_decode");
    auto compact = [](const std::vector<Bytes>& pieces, const std::vector<Bytes>& nodes, const std::vector<Bytes>& leaves) {
        Bytes x{'G', 'S', 'Q', 0x03, BIN_KIND_SPLICE_COMPACT, DNA, 0x00};   // no inputs
        put_uvarint(x, pieces.size());
        for (const Bytes& p : pieces) x.insert(x.end(), p.begin(), p.end());
        x.insert(x.end(), 40, 0x00);                     // output n = 0, top = 32 zero bytes
        put_uvarint(x, nodes.size());
        for (const Bytes& e : nodes) x.insert(x.end(), e.begin(), e.end());
        put_uvarint(x, leaves.size());
        for (const Bytes& e : leaves) x.insert(x.end(), e.begin(), e.end());
        return x;
    };
    auto refused_with = [](const std::function<void()>& f) {   // BinaryError's message; anything else fails (guard)
        try {
            f();
        } catch (const BinaryError& e) {
            return std::string(e.what());
        }
        return std::string("(accepted)");
    };

    // 300 derived leaves, each all of one packed letters piece of 16,384 codes: under 10 kB that
    // decode to about 1.2 MB, refused under a bound of 1,000,000 bytes, accepted without one; the
    // count is exact (the letters, then every leaf)
    ++g_cur->vectors;
    guard("a bound on the bytes built", [&] {
        Bytes codes = stream(9, 16384);                  // A, C, G, T drawn from the vectors' stream
        for (uint8_t& x : codes) x = static_cast<uint8_t>(1u << (x & 3));
        const Bytes leaf = encode_leaf(Family::Nuc, codes);
        Bytes piece{0x02};
        put_uvarint(piece, codes.size());
        put_uvarint(piece, leaf.size());
        piece.insert(piece.end(), leaf.begin(), leaf.end());
        Bytes dleaf{0x01};                               // one segment: codes [0, 16384) of letters piece 0
        put_uvarint(dleaf, 1);
        dleaf.push_back(0x01);
        put_uvarint(dleaf, 0);
        put_uvarint(dleaf, 0);
        put_uvarint(dleaf, codes.size());
        const Bytes raw = compact({piece}, {}, std::vector<Bytes>(300, dleaf));
        const SpliceCertificate c = decode_certificate_compact(raw);
        const uint64_t total = codes.size() + 300 * leaf.size();
        check(raw.size() < 10000 && c.leaves.size() == 300 && c.leaves[299] == leaf,
              std::to_string(raw.size()) + " bytes decode, without a bound, to 300 leaves of " + std::to_string(leaf.size()) + " bytes");
        check_eq(refused_with([&] { decode_certificate_compact(raw, 1000000); }), "decoded certificate larger than the bound of 1000000 bytes",
                 "refused under a bound of 1,000,000 bytes");
        check_eq(refused_with([&] { decode_any_certificate(raw, 1000000); }), "decoded certificate larger than the bound of 1000000 bytes",
                 "refused under the same bound through the decoder that dispatches on the kind byte");
        check(accepts([&] { decode_certificate_compact(raw, total); }) &&
                  refused_with([&] { decode_certificate_compact(raw, total - 1); }) ==
                      "decoded certificate larger than the bound of " + std::to_string(total - 1) + " bytes",
              "accepted under exactly the " + std::to_string(total) + " bytes built (letters, then every leaf), refused under one fewer");
        check(refused_with([&] { decode_certificate_compact(raw, codes.size() - 1); }) ==
                  "decoded certificate larger than the bound of " + std::to_string(codes.size() - 1) + " bytes",
              "the letters are counted as they are read");
        check_eq(refused_with([&] { decode_certificate_compact(raw, 0, true); }), "decoded certificate larger than the bound of 0 bytes",
                 "a bound below zero refuses at the first count");
    });

    // a derived node of 20,000 copies of a 64-child base: its children are counted, not collected,
    // so it is refused at once; and every range is checked before the count
    ++g_cur->vectors;
    guard("counting before copying", [&] {
        std::vector<Item> kids(64);
        for (size_t k = 0; k < kids.size(); ++k) {
            kids[k].hash.fill(static_cast<uint8_t>(k));
            kids[k].len = 1;
        }
        const Bytes kids64 = encode_node(1, kids);
        Bytes lit{0x00};
        put_uvarint(lit, kids64.size());
        lit.insert(lit.end(), kids64.begin(), kids64.end());
        auto derived = [](uint64_t nops, const Bytes& ops) {
            Bytes d{0x01, 0x00, 0x01};                   // base 0, level 1
            put_uvarint(d, nops);
            d.insert(d.end(), ops.begin(), ops.end());
            return d;
        };
        const Bytes copy{0x00, 0x00, 0x40};              // children [0, 64)
        Bytes many;
        for (int k = 0; k < 20000; ++k) many.insert(many.end(), copy.begin(), copy.end());
        const auto t0 = std::chrono::steady_clock::now();
        const std::string why = refused_with([&] { decode_certificate_compact(compact({}, {lit, derived(20000, many)}, {})); });
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        check(why == "derived node: bad node shape" && ms < 2000,
              "20,000 copies of 64 children: refused (bad node shape) in " + std::to_string(static_cast<int>(ms)) + " ms", why);
        Bytes three = copy;
        three.insert(three.end(), copy.begin(), copy.end());
        three.insert(three.end(), {0x00, 0x00, 0x41});   // children [0, 65): outside the base
        check_eq(refused_with([&] { decode_certificate_compact(compact({}, {lit, derived(3, three)}, {})); }),
                 "child range outside the base node", "128 children, then a range outside the base: the range is reported");
        check(accepts([&] { decode_certificate_compact(compact({}, {lit, derived(1, copy)}, {})); }),
              "one copy of the 64 children: decoded");
    });

    // every compact certificate of the vectors: accepted under exactly the bytes it builds (its
    // letters, nodes and leaves), refused under one fewer; below zero, refused unless it builds
    // nothing; a plain certificate decodes whatever the bound
    ++g_cur->vectors;
    guard("bounds of the vectors", [&] {
        size_t exact = 0, below = 0;
        for (const Value& v : S["binary"]["compact"].arr) {
            const Bytes b = unhex(v["hex"].as_str());
            const SpliceCertificate c = decode_certificate_compact(b);
            uint64_t total = 0;
            for (const SplicePiece& p : c.pieces) total += p.literal ? p.codes.size() : 0;
            for (const Bytes& x : c.nodes) total += x.size();
            for (const Bytes& x : c.leaves) total += x.size();
            bool letters = false;
            for (const SplicePiece& p : c.pieces) letters = letters || p.literal;
            const bool builds = letters || !c.nodes.empty() || !c.leaves.empty();
            exact += accepts([&] { decode_certificate_compact(b, total); }) &&
                     (total == 0 || refused_with([&] { decode_certificate_compact(b, total - 1); }) ==
                                        "decoded certificate larger than the bound of " + std::to_string(total - 1) + " bytes");
            below += accepts([&] { decode_certificate_compact(b, 0, true); }) != builds;
        }
        const size_t n = S["binary"]["compact"].size();
        check(exact == n, "each of the " + std::to_string(n) + " compact certificates: accepted under exactly the bytes it builds, refused under one fewer");
        check(below == n, "below zero: refused, except a certificate that builds nothing");
        const Bytes plain = unhex(S["binary"]["certificates"][0]["hex"].as_str());
        check(accepts([&] { decode_any_certificate(plain, 0, true); }), "a plain certificate decodes whatever the bound");
    });
}

#ifndef GSQ_COMPACT_FUZZ_ITER
#define GSQ_COMPACT_FUZZ_ITER 3000                       // compile with -DGSQ_COMPACT_FUZZ_ITER=N for a longer run
#endif

// Mutated compact certificates (flips, truncations, insertions, deletions, set or nudged structural
// bytes, entries replaced by synthesized derivations): the decoder that dispatches on the kind byte
// refuses with BinaryError or returns a certificate, which the plain form carries unchanged (encoded
// and decoded back to the same certificate) and which the verifier then judges, within the reference
// service's work bounds, accepting it or refusing it with gsq::Error. Nothing else may happen.
static void run_compact_fuzz(const Value& S) {
    group("self", "fuzz_compact");
    SplitMix r{20261024};
    std::vector<Bytes> srcs;
    std::vector<CompactLayout> layouts;
    std::vector<uint64_t> lmaxes;
    guard("layouts", [&] {
        for (const Value& v : S["binary"]["compact"].arr) {
            srcs.push_back(unhex(v["hex"].as_str()));
            layouts.push_back(compact_layout(srcs.back()));
            lmaxes.push_back(seg_params(family_of(srcs.back()[5])).lmax);
        }
    });
    if (srcs.empty() || layouts.size() != srcs.size()) return;
    static const char* const building[] = {"a derived node names", "base node: ", "child range outside", "derived node: ",
                                           "a derived leaf names", "source leaf", "leaf segment outside", "derived leaf"};
    uint64_t syntax = 0, built = 0, bounded = 0, decoded = 0, verified = 0, judged = 0, crashes = 0, unfaithful = 0;
    std::string first;
    auto note = [&](uint64_t& counter, const std::string& what, const Bytes& x) {
        ++counter;
        if (first.empty()) first = what + " " + trunc(hex(x), 80);
    };
    const int ITER = GSQ_COMPACT_FUZZ_ITER;
    for (int it = 0; it < ITER; ++it) {
        const size_t k = r.below(srcs.size());
        const Bytes x = mutate_compact(r, srcs[k], layouts[k], lmaxes[k]);
        // a quarter of the samples are decoded under a bound on the bytes built (around what the
        // vectors build, now and then below zero), as gsq verify decodes within its symbol budget
        uint64_t bound = UINT64_MAX;
        bool below_zero = false;
        if (r.below(4) == 0) {
            if (r.below(16) == 0) below_zero = true;
            else bound = r.below(r.below(2) ? 70000 : 2000000);
        }
        std::optional<SpliceCertificate> c;
        try {
            c = decode_any_certificate(x, bound, below_zero);
        } catch (const BinaryError& e) {
            const std::string m = e.what();
            if (m.compare(0, 32, "decoded certificate larger than ") == 0) {
                ++bounded;
                continue;
            }
            bool b = false;
            for (const char* p : building) b = b || m.compare(0, std::strlen(p), p) == 0;
            ++(b ? built : syntax);
            continue;
        } catch (const std::exception& e) {
            note(crashes, std::string("decoder threw a non-BinaryError: ") + e.what(), x);
            continue;
        }
        ++decoded;
        try {                                            // the plain form carries exactly what was decoded
            const Bytes plain = encode_certificate(*c);
            if (sorted_json(to_json_value(decode_certificate(plain))) != sorted_json(to_json_value(*c)))
                note(unfaithful, "decoded certificate changed through its plain form", x);
        } catch (const std::exception& e) {
            note(unfaithful, std::string("decoded certificate has no plain form: ") + e.what(), x);
        }
        try {
            verify_certificate(*c, 50000000, 4000000);
            ++verified;
        } catch (const gsq::Error&) {
            ++judged;
        } catch (const std::exception& e) {
            note(crashes, std::string("verifier threw a non-gsq exception: ") + e.what(), x);
        }
    }
    g_cur->vectors = ITER;
    const std::string stats = std::to_string(ITER) + " mutations: " + std::to_string(syntax) + " refused while reading, " +
                              std::to_string(built) + " while building derivations, " + std::to_string(bounded) +
                              " by the bound, " + std::to_string(decoded) + " decoded (" + std::to_string(verified) +
                              " verified, " + std::to_string(judged) + " refused by the verifier)";
    check(crashes == 0, "decoding fails only with BinaryError, verification only with gsq::Error; " + stats, first);
    check(unfaithful == 0, "every decoded certificate is carried unchanged by the plain form", first);
    check(syntax > 0 && built > 0 && bounded > 0 && decoded > 0 && judged > 0,
          "the mutations reach reading, building, the bound and the verifier", stats);
}

// ============================================================================ differential cases (tools/xcheck_gen.py)
static void run_xcheck(const Value& X) {
    const std::string F = "xcheck";
    group(F, "sequences");
    int si = 0;
    for (const Value& v : X["sequences"].arr) {
        ++g_cur->vectors;
        const int prof = static_cast<int>(v["profile"].as_i64());
        const std::string tag = "seq[" + std::to_string(si++) + "] " + profile_name(prof) + "/" + v["n"].text;
        guard(tag, [&] {
            std::vector<Run> mask;
            const Bytes codes = normalize(v["letters"].as_str(), prof, &mask);
            const SeqTree t = build(codes, prof);
            Keccak256 kl, kn;
            for (const Item& it : t.levels[0]) kl.update(it.hash);
            for (const Bytes& b : t.node_list()) kn.update(b);
            check(codes.size() == v["n"].as_u64() && hex(t.id()) == v["id"].as_str() && hex(t.top()) == v["top"].as_str() &&
                      t.depth() == v["depth"].as_u64() && join_u64(t.cuts) == join_u64(u64s(v["cuts"])) &&
                      hex(kl.digest()) == v["leaves_k"].as_str() && hex(kn.digest()) == v["nodes_k"].as_str(),
                  tag + " id, cuts, leaves, nodes");
            check(opt_str(refget_id(codes, prof)) == val_str(v["refget"]) && opt_str(md5_id(codes, prof)) == val_str(v["md5"]),
                  tag + " refget and md5 aliases");
            Bytes pre = t.objects.at(t.top());
            if (t.depth() == 0) pre.insert(pre.begin(), D_LEAF);
            check_eq(cid_raw_keccak(pre), v["cid_top"].as_str(), tag + " CID of the top");
            const std::vector<Run> runs = merge_runs(mask);
            if (const Value* mr = v.find("mask_runs")) {
                const std::vector<Bytes> recs = mask_track(t.cuts, runs);
                const Hash mid = build_rtree(KIND_MASK, recs).id();
                check(runs == runs_of(*mr) && hex(mid) == v["mask_id"].as_str() &&
                          hex(view_id(t.id(), {{KIND_MASK, mid}})) == v["view_id"].as_str() && mask_track_runs(t.cuts, recs) == runs,
                      tag + " soft-mask layer and view");
            } else {
                check(runs.empty(), tag + " no soft mask");
            }
            if (const Value* pr = v.find("proof")) check_range_proof(t, codes, *pr, tag);
            if (const Value* pp = v.find("path")) check_path_proof(t, *pp, tag);
        });
    }

    group(F, "rtrees");
    int ti = 0;
    for (const Value& v : X["rtrees"].arr) {
        ++g_cur->vectors;
        const int kind = static_cast<int>(v["kind"].as_i64());
        const std::string tag = "rtree[" + std::to_string(ti++) + "] " + kind_name(kind) + "/" + std::to_string(v["records"].size());
        guard(tag, [&] {
            std::vector<Bytes> recs;
            for (const Value& r : v["records"].arr) recs.push_back(unhex(r.as_str()));
            const RTree rt = build_rtree(kind, recs);
            Keccak256 kp;
            for (const Bytes& p : rt.page_list()) kp.update(p);
            check(hex(rt.id()) == v["id"].as_str() && hex(rt.top()) == v["top"].as_str() &&
                      join_u64(rt.page_ends) == join_u64(u64s(v["page_ends"])) && hex(kp.digest()) == v["pages_k"].as_str(),
                  tag + " id, pages");
            if (const Value* pr = v.find("proof")) {
                const RecordProof pub = record_proof_from_json(*pr);
                check(py(to_json_value(prove_index(rt, pub.index))) == py(*pr) && verify_index(pub) == recs[pub.index], tag + " record proof");
            }
            if (const Value* lk = v.find("lookup")) {
                const Bytes key = bytes_of(v["lookup_key"].as_str());
                const Lookup pub = lookup_from_json(*lk);
                check(py(to_json_value(lookup(rt, key))) == py(*lk) && verify_lookup(pub, key).has_value() == pub.found, tag + " lookup");
            }
        });
    }

    group(F, "deltas");
    group(F, "liftover");
    Group* g_lift = g_cur;
    Group* g_delta = &g_groups[g_groups.size() - 2];
    int dli = 0;
    for (const Value& v : X["deltas"].arr) {
        const int prof = static_cast<int>(v["profile"].as_i64());
        const Family fam = family_of(prof);
        const std::string tag = "delta[" + std::to_string(dli++) + "] " + profile_name(prof);
        g_cur = g_delta;
        ++g_cur->vectors;
        const Bytes base = unhex(v["base"].as_str());
        const std::vector<Edit> edits = edits_of(v["edits"]);
        guard(tag, [&] {
            const std::vector<Bytes> recs = to_records(edits, fam);
            check_eq(join(hexes(recs)), join(strs(v["records"])), tag + " records");
            check_eq(hex(build_delta(edits, fam).id()), v["id"].as_str(), tag + " delta id");
            check(from_records(recs, fam) == canonicalize(edits), tag + " records decode");
            check_eq(hex(build(apply_edits(base, edits), prof).id()), v["result_id"].as_str(), tag + " result id");
            check_eq(edits_str(normalize_edits(base, edits)), edits_str(edits_of(v["normalized"])), tag + " normalized script");
        });
        g_cur = g_lift;
        const Lifter lf(edits);
        for (const Value& c : v["liftover"].arr) {
            ++g_cur->vectors;
            guard(tag, [&] {
                const uint64_t a = c["in"][0].as_u64(), b = c["in"][1].as_u64();
                check(iv_str(lf.interval(a, b, true)) == iv_want(c["strict"]) && iv_str(lf.interval(a, b, false)) == iv_want(c["loose"]),
                      tag + " liftover [" + std::to_string(a) + "," + std::to_string(b) + ")");
            });
        }
    }

    group(F, "normalize_edit");
    for (const Value& v : X["normalize_edit"].arr) {
        ++g_cur->vectors;
        guard("normalize_edit", [&] {
            const Bytes base = unhex(v["base"].as_str());
            const Edit got = normalize_edit(base, edit_of(v["in"]), v["lo"].as_u64());
            check_eq(edits_str({got}), edits_str({edit_of(v["out"])}), "normalize_edit " + hex(base) + " " + edits_str({edit_of(v["in"])}));
        });
    }

    group(F, "merge3");
    for (const Value& v : X["merge3"].arr) {
        ++g_cur->vectors;
        guard("merge3", [&] {
            const Bytes base = unhex(v["base"].as_str());
            const std::string pf = v["prefer"].is_null() ? "" : v["prefer"].as_str();
            const MergeResult m = merge3(base, edits_of(v["ours"]), edits_of(v["theirs"]), prefer_of(pf));
            check(merged_str(m) == want_merged(v["merged"]) && m.conflicts.size() == v["conflicts"].as_u64(),
                  "merge3 " + hex(base) + " " + edits_str(edits_of(v["ours"])) + " + " + edits_str(edits_of(v["theirs"])) +
                      " prefer=" + (pf.empty() ? "none" : pf) + " want " + want_merged(v["merged"]) + " got " + merged_str(m));
        });
    }

    group(F, "receipts");
    for (const Value& v : X["receipts"].arr) {
        ++g_cur->vectors;
        guard(v["op"].as_str(), [&] {
            std::vector<SeqValue> ins;
            std::vector<Hash> ids;
            for (const Value& x : v["inputs"].arr) {
                ins.push_back(SeqValue{static_cast<int>(x["profile"].as_i64()), unhex(x["codes"].as_str())});
                ids.push_back(build(ins.back().codes, ins.back().profile).id());
            }
            const int op = op_from_name(v["op"].as_str());
            const Bytes params = unhex(v["params"].as_str());
            DeltaResolver resolve = [&](const Hash& rid, Family fam) {
                std::vector<Bytes> recs;
                for (const Value& r : v["delta_records"].arr) recs.push_back(unhex(r.as_str()));
                if (build_rtree(KIND_DELTA, recs).id() != rid) throw Error("unknown delta");
                return from_records(recs, fam);
            };
            const SeqValue out = run_op(op, ins, params, resolve);
            const Hash oid = build(out.codes, out.profile).id();
            std::vector<std::string> id_hex;
            for (const Hash& h : ids) id_hex.push_back(hex(h));
            check(id_hex == strs(v["input_ids"]) && hex(oid) == v["output"].as_str() && hex(receipt_id(op, ids, params, oid)) == v["receipt"].as_str(),
                  v["op"].as_str() + " " + v["params"].as_str());
        });
    }

    group(F, "commits");
    for (const Value& v : X["commits"].arr) {
        ++g_cur->vectors;
        guard("commit", [&] {
            const Value meta = parse_metadata_json(v["meta"].as_str());
            check_eq(canonical_json(meta), v["canonical"].as_str(), "canonical JSON of " + trunc(v["meta"].as_str(), 60));
            const Hash md = meta_digest(meta);
            std::vector<Hash> parents;
            for (const Value& p : v["parents"].arr) parents.push_back(hash_from_hex(p.as_str()));
            Address author;
            const Bytes ab = unhex(v["author"].as_str());
            std::copy(ab.begin(), ab.end(), author.begin());
            check(hex(md) == v["digest"].as_str() &&
                      hex(commit_id(hash_from_hex(v["tree"].as_str()), parents, author, v["time"].as_u64(), md)) == v["commit"].as_str(),
                  "meta digest and commit id");
        });
    }

    group(F, "metadata_texts");
    if (const Value* mt = X.find("metadata_texts")) {
        for (const Value& v : mt->arr) {
            ++g_cur->vectors;
            const std::string tag = trunc(v["bytes"].as_str(), 70);
            guard(tag, [&] {
                const Bytes b = unhex(v["bytes"].as_str());
                Value meta;
                const bool ok = accepts([&] { meta = parse_metadata_json(std::string(b.begin(), b.end())); });
                if (!v["ok"].as_bool()) {
                    check(!ok, "refused like the reference: " + tag);
                } else {
                    check(ok && canonical_json(meta) == v["canonical"].as_str() && hex(meta_digest(meta)) == v["digest"].as_str(),
                          "accepted like the reference, same canonical text and digest: " + tag);
                }
            });
        }
    }

    // splice certificates, certified receipts and binary encodings (SPEC 3.1): the reference's
    // verdict, its message where the certificate code refused (CertError, ProofError; the wording of
    // a recomputed op's refusal, "derivation: ...", is run_op's own), and its summary
    auto same_verdict = [](const Value& v, const std::optional<std::string>& why) {
        if (v["ok"].as_bool()) return !why.has_value();
        if (!why) return false;
        const Value& et = v["error_type"];
        const std::string& want = v["error"].as_str();
        const bool worded = et.is_string() && (et.as_str() == "CertError" || et.as_str() == "ProofError" ||
                                               et.as_str() == "HistoryError" || et.as_str() == "BinaryError");
        return !worded || *why == want;
    };
    group(F, "certificates");
    if (const Value* cs = X.find("certificates")) {
        for (const Value& v : cs->arr) {
            ++g_cur->vectors;
            const std::string tag = v["name"].as_str();
            guard(tag, [&] {
                CertSummary s;
                const std::optional<std::string> why = refusal([&] { s = verify_certificate(certificate_from_json(v["certificate"])); });
                check(same_verdict(v, why) && (!v["ok"].as_bool() || sorted_json(to_json_value(s)) == sorted_json(v["summary"])),
                      tag + (v["ok"].as_bool() ? ": accepted with the reference's summary" : ": refused like the reference"),
                      "reference: " + (v["ok"].as_bool() ? sorted_json(v["summary"]) : v["error"].as_str()) +
                          "\n      port: " + (why ? *why : sorted_json(to_json_value(s))));
                if (!why && s.steps) {                     // the step budget: exactly its steps suffice
                    const SpliceCertificate c = certificate_from_json(v["certificate"]);
                    check(refusal([&] { verify_certificate(c, UINT64_MAX, s.steps - 1); }).value_or("") ==
                                  "certificate needs more than " + std::to_string(s.steps - 1) + " walk steps" &&
                              accepts([&] { verify_certificate(c, UINT64_MAX, s.steps); }),
                          tag + ": refused with a budget of one step fewer, accepted with exactly its steps");
                }
            });
        }
    }
    group(F, "cert_receipts");
    if (const Value* rs = X.find("cert_receipts")) {
        for (const Value& v : rs->arr) {
            ++g_cur->vectors;
            const std::string tag = v["name"].as_str();
            guard(tag, [&] {
                ReceiptSummary s;
                const Value* ms = v.find("max_symbols");
                const uint64_t max_symbols = ms ? ms->as_u64() : UINT64_MAX;
                const std::optional<std::string> why = refusal([&] { s = verify_receipt_bundle(v["bundle"], max_symbols); });
                Value sj;
                if (!why) {
                    sj = to_json_value(s);
                    sj.set("receipt", v["bundle"]["receipt"]);      // echoed as given, as the reference does
                    sj.set("op", v["bundle"]["op"]);
                }
                check(same_verdict(v, why) && (!v["ok"].as_bool() || sorted_json(sj) == sorted_json(v["summary"])),
                      tag + (v["ok"].as_bool() ? ": accepted with the reference's summary" : ": refused like the reference"),
                      "reference: " + (v["ok"].as_bool() ? sorted_json(v["summary"]) : v["error"].as_str()) +
                          "\n      port: " + (why ? *why : sorted_json(sj)));
            });
        }
    }
    group(F, "binary");
    if (const Value* bs = X.find("binary")) {
        for (const Value& v : (*bs)["encodings"].arr) {
            ++g_cur->vectors;
            const bool range = v["json"]["kind"].as_str() == "range";
            const std::string tag = std::string(range ? "range proof" : "certificate") + " " + trunc(v["hex"].as_str(), 30);
            guard(tag, [&] {
                const Bytes enc = range ? encode_proof_json(v["json"]) : encode_certificate_json(v["json"]);
                const Bytes b = unhex(v["hex"].as_str());
                const Value back = range ? to_json_value(decode_proof(b)) : to_json_value(decode_certificate(b));
                check(hex(enc) == v["hex"].as_str() && sorted_json(back) == sorted_json(v["json"]), tag + ": the reference's bytes, decoded back");
            });
        }
        for (const Value& v : (*bs)["mutations"].arr) {
            ++g_cur->vectors;
            const std::string tag = trunc(v["hex"].as_str(), 40);
            guard(tag, [&] {
                const Bytes b = unhex(v["hex"].as_str());
                Value back;
                const bool ok = accepts([&] {     // gl1seq.binary.decode: a kind 0x03 mutation is read as compact
                    back = binary_kind(b.data(), b.size()) == BIN_KIND_RANGE ? to_json_value(decode_proof(b)) : to_json_value(decode_any_certificate(b));
                });
                check(ok == v["ok"].as_bool() && (!ok || sorted_json(back) == sorted_json(v["json"])),
                      std::string(v["ok"].as_bool() ? "decoded like the reference: " : "refused like the reference: ") + tag);
            });
        }
        if (const Value* rs = bs->find("json_refusals"))
            for (const Value& v : rs->arr) {
                ++g_cur->vectors;
                const std::string tag = trunc(py(v["json"]), 60);
                guard(tag, [&] {
                    Bytes enc;
                    const bool range = v["json"].find("kind") && v["json"]["kind"].is_string() && v["json"]["kind"].as_str() == "range";
                    const std::optional<std::string> why = refusal([&] { enc = range ? encode_proof_json(v["json"]) : encode_certificate_json(v["json"]); });
                    check(same_verdict(v, why) && (!v["ok"].as_bool() || hex(enc) == v["hex"].as_str()),
                          std::string(v["ok"].as_bool() ? "encoded like the reference: " : "refused like the reference: ") + tag,
                          "reference: " + (v["ok"].as_bool() ? std::string("encoded") : v["error"].as_str()) + "\n      port: " + why.value_or("encoded"));
                });
            }
    }

    // coordinate maps of honest certificates (§9.1, informative)
    group(F, "maps");
    if (const Value* ms = X.find("maps")) {
        const Value& certs = X["certificates"];
        for (const Value& m : ms->arr) {
            ++g_cur->vectors;
            const std::string tag = certs[m["cert"].as_u64()]["name"].as_str();
            guard(tag, [&] {
                const std::vector<MapSegment> segs = coordinate_map(certificate_from_json(certs[m["cert"].as_u64()]["certificate"]));
                Value sj = Value::array();
                for (const MapSegment& g : segs) sj.push(segment_json(g));
                check_eq(py(sj), py(m["segments"]), tag + ": the coordinate map's segments");
                for (const Value& l : m["lifts"].arr) {
                    const std::vector<Interval> ivs = intervals_of(l["intervals"]);
                    const uint64_t k = l["input"].as_u64();
                    check(py(lifted_json(lift(segs, ivs, k, true))) == py(l["strict"]) && py(lifted_json(lift(segs, ivs, k, false))) == py(l["loose"]),
                          tag + ": " + std::to_string(ivs.size()) + " intervals of input " + std::to_string(k) + " lifted like the reference (strict, loose)");
                }
                Value oj = Value::array();
                for (const std::vector<MapSegment>& parts : origin(segs, intervals_of(m["origin"]["intervals"]))) {
                    Value pj = Value::array();
                    for (const MapSegment& g : parts) pj.push(segment_json(g));
                    oj.push(std::move(pj));
                }
                check_eq(py(oj), py(m["origin"]["parts"]), tag + ": origins like the reference's");
            });
        }
    }

    // verifiable histories made through the reference's service layer, and changed field by field
    group(F, "histories");
    if (const Value* hs = X.find("histories")) {
        for (const Value& v : hs->arr) {
            ++g_cur->vectors;
            const std::string tag = v["name"].as_str();
            guard(tag, [&] {
                const Value& tr = v["trusted_root"];
                const std::optional<Hash> root = tr.is_null() ? std::nullopt : std::optional<Hash>(hash_from_hex(tr.as_str()));
                HistorySummary s;
                const std::optional<std::string> why = refusal([&] { s = verify_history(v["bundle"], root); });
                check(same_verdict(v, why) && (!v["ok"].as_bool() || sorted_json(to_json_value(s)) == sorted_json(v["summary"])),
                      tag + (v["ok"].as_bool() ? ": accepted with the reference's summary" : ": refused like the reference"),
                      "reference: " + (v["ok"].as_bool() ? sorted_json(v["summary"]) : v["error"].as_str()) +
                          "\n      port: " + (why ? *why : sorted_json(to_json_value(s))));
                for (const Value& l : v["lifts"].arr) {
                    const std::vector<Interval> ivs = intervals_of(l["intervals"]);
                    for (const char* key : {"strict", "loose"}) {
                        const bool strict = std::string(key) == "strict";
                        if (l[key].is_null()) continue;
                        check_eq(py(lifted_json(lift_history(v["bundle"], ivs, strict))), py(l[key]),
                                 tag + ": " + std::to_string(ivs.size()) + " intervals lifted from root to head (" + key + ")");
                    }
                }
            });
        }
    }

    // JSON text read as gl1seq.certify.loads reads it
    group(F, "json_texts");
    if (const Value* js = X.find("json_texts")) {
        for (const Value& v : js->arr) {
            ++g_cur->vectors;
            const Bytes raw = unhex(v["hex"].as_str());
            const std::string text(raw.begin(), raw.end());
            const std::string tag = trunc(py(Value::string(text.size() > 60 ? text.substr(0, 60) : text)), 70);
            guard(tag, [&] {
                Value got;
                const std::optional<std::string> why = refusal([&] { got = loads(text); });
                const bool ok = v["ok"].as_bool();
                check(ok ? (!why && (v["value"].is_null() || py(got) == v["value"].as_str())) : why == v["error"].as_str(),
                      std::string(ok ? "read like the reference: " : "refused like the reference: ") + tag,
                      "reference: " + (ok ? (v["value"].is_null() ? std::string("(read)") : v["value"].as_str()) : v["error"].as_str()) +
                          "\n      port: " + (why ? *why : py(got)));
            });
        }
    }

    group(F, "assembly_records");
    if (const Value* ar = X.find("assembly_records")) {
        for (const Value& v : ar->arr) {
            ++g_cur->vectors;
            const std::string tag = trunc(v["record"].as_str(), 70);
            guard(tag, [&] {
                AssemblyEntry e;
                const bool ok = accepts([&] { e = parse_assembly_record(unhex(v["record"].as_str())); });
                if (!v["ok"].as_bool()) {
                    check(!ok, "refused like the reference: " + tag);
                } else {
                    check(ok && e.name == v["name"].as_str() && hex(e.id) == v["id"].as_str() && e.n == v["n"].as_u64() &&
                              (e.mask ? hex(*e.mask) : std::string("null")) == val_str(v["mask"]),
                          "read like the reference: " + tag);
                }
            });
        }
    }
}

// ============================================================================ report and main
static int report(const char* done_msg) {
    int pass = 0, fail = 0;
    std::string file;
    std::vector<std::pair<std::string, std::pair<int, int>>> per_file;
    auto label = [](const std::string& f) {
        return f == "core" ? "core_vectors.json" : f == "layer" ? "layer_vectors.json" : f == "extra" ? "extra_vectors.json"
               : f == "splice" ? "splice_vectors.json" : f == "xcheck" ? "differential cases (Python reference)"
               : "own checks (not in the vector files)";
    };
    for (const Group& g : g_groups) {
        if (g.file != file) {
            file = g.file;
            std::printf("%s\n", label(file));
            per_file.push_back({label(file), {0, 0}});
        }
        std::printf("  %-16s %5d/%-5d checks  (%d vectors)%s\n", g.name.c_str(), g.pass, g.pass + g.fail, g.vectors,
                    g.fail ? "  <-- FAILED" : "");
        per_file.back().second.first += g.pass;
        per_file.back().second.second += g.pass + g.fail;
        pass += g.pass;
        fail += g.fail;
    }
    if (g_build_ms >= 0) std::printf("build of the 150,000-symbol DNA vector sequence: %.2f ms\n", g_build_ms);
    for (const auto& pf : per_file)
        std::printf("%-40s %6d/%-6d%s\n", pf.first.c_str(), pf.second.first, pf.second.second,
                    pf.second.first == pf.second.second ? "" : "  FAILED");
    std::printf("TOTAL %d/%d checks passed%s\n", pass, pass + fail, fail ? "" : done_msg);
    return fail ? 1 : 0;
}

int main(int argc, char** argv) {
    g_groups.reserve(128);   // groups are referenced by pointer while they are filled
    std::string dir, xcheck;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "-v" || a == "--verbose") g_verbose = true;
        else if (a == "--xcheck" && i + 1 < argc) xcheck = argv[++i];
        else dir = a;
    }
    if (!xcheck.empty()) {
        Value X;
        try {
            X = json::parse(slurp(xcheck));
        } catch (const std::exception& e) {
            std::fprintf(stderr, "cannot load %s: %s\n", xcheck.c_str(), e.what());
            return 2;
        }
        std::printf("gl1-seq v3 C++ port: differential cases from %s (seed %s)\n", xcheck.c_str(), X["seed"].text.c_str());
        try {
            run_xcheck(X);
        } catch (const std::exception& e) {
            std::printf("    FATAL: %s\n", e.what());
            if (g_cur) ++g_cur->fail;
        }
        return report(" -- every Python result reproduced");
    }
    if (dir.empty()) {
        for (const char* cand : {"../../tests/vectors", "tests/vectors", "../tests/vectors"}) {
            std::ifstream f(std::string(cand) + "/core_vectors.json");
            if (f) {
                dir = cand;
                break;
            }
        }
    }
    if (dir.empty()) {
        std::fprintf(stderr, "usage: gsq_test [-v] VECTORS_DIR (with core_vectors.json, layer_vectors.json, extra_vectors.json, "
                             "splice_vectors.json)\n");
        return 2;
    }
    Value core, layer, extra, splice;
    try {
        core = json::parse(slurp(dir + "/core_vectors.json"));
        layer = json::parse(slurp(dir + "/layer_vectors.json"));
        extra = json::parse(slurp(dir + "/extra_vectors.json"));
        splice = json::parse(slurp(dir + "/splice_vectors.json"));
    } catch (const std::exception& e) {
        std::fprintf(stderr, "cannot load the vectors: %s\n", e.what());
        return 2;
    }
    std::printf("gl1-seq v3 C++ port: conformance vectors from %s\n", dir.c_str());
    std::vector<SeqTree> trees;
    try {
        run_core(core, trees);
        run_layers(layer);
        run_extra(extra);
        run_splice(splice);                  // ends with this port's certificate checks ("self")
        run_selfchecks(trees, layer);
        run_fuzz(core, layer, extra, splice, trees);
        run_compact_decode_checks(splice);
        run_compact_fuzz(splice);
    } catch (const std::exception& e) {
        std::printf("    FATAL: %s\n", e.what());
        if (g_cur) ++g_cur->fail;
    }
    return report(" -- all vectors reproduced");
}
