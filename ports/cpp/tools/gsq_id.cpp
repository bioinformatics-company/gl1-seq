// gsq_id: gl1-seq v3 ids of FASTA records, range proofs, and verification of proofs, splice
// certificates and certified receipts (C++ port).
//
//   gsq_id [-p PROFILE] [--mask] [--assembly] FILE.fa|-     one line per record: 0x<id> TAB name TAB n
//   gsq_id [-p PROFILE] --json FILE.fa|-                    what `gsq --json add FILE` prints
//   gsq_id [-p PROFILE] --text LETTERS                      the id of literal letters
//   gsq_id [--max-codes N] [--max-symbols N] [--max-steps N] --verify FILE|-   a range proof, certificate,
//          [--lift S-E[,S-E..]] [--input K] [--loose]       certified receipt or history, JSON or
//          [--origin S-E[,S-E..]]                           binary, as `gsq verify` (exit 0 valid,
//                                                           1 not), with its coordinate-map options
//   gsq_id [--max-symbols N] --verify-cert FILE|-           the same without range proofs
//   gsq_id [-p PROFILE] --prove START END [--record NAME] FILE.fa|-
//
// FASTA records are read exactly as gl1seq.fasta.read_fasta does: lines split on \n, a header is a
// line starting with '>', the name is the header (stripped) up to the first ASCII whitespace byte
// (space, \t, \n, \v, \f, \r, as samtools and minimap2 read it; "seq" if empty), sequence lines
// are stripped of ASCII whitespace and joined, lines before the first
// header are ignored. Sequences are then normalized (§2): case is a soft mask, never identity.
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <set>
#include <sstream>

#include "../gsq.hpp"

using namespace gsq;
using json::Value;

namespace {

const char* USAGE =
    "usage: gsq_id [-p dna|rna|protein|text] [--mask] [--assembly] FILE.fa|-\n"
    "       gsq_id [-p PROFILE] --json FILE.fa|-\n"
    "       gsq_id [-p PROFILE] --text LETTERS\n"
    "       gsq_id [--max-codes N] [--max-symbols N] [--max-steps N] --verify FILE|-\n"
    "              [--lift S-E[,S-E...]] [--input K] [--loose] [--origin S-E[,S-E...]]\n"
    "       gsq_id [--max-symbols N] [--max-steps N] --verify-cert FILE|- [the same options]\n"
    "       gsq_id [-p PROFILE] --prove START END [--record NAME] FILE.fa|-\n"
    "\n"
    "Prints the gl1-seq v3 id of every FASTA record (DNA profile unless -p is given):\n"
    "  0x<id> TAB name TAB length\n"
    "  --mask       also print the soft-mask layer id and the view id (\"-\" when unmasked)\n"
    "  --assembly   also print the assembly record-tree id, as `gsq add FILE` computes it\n"
    "  --json       print what `gsq --json add FILE` prints (assembly, ids, leaves, depth, masks)\n"
    "  --text       id of the letters given on the command line\n"
    "  --verify     verify a range proof, a splice certificate, a certified receipt (SPEC 6,\n"
    "               9.1; JSON or binary, SPEC 6.1) or a history bundle (SPEC 10.4), and print\n"
    "               what `gsq verify` prints; ranges over --max-codes symbols are refused (SPEC 6:\n"
    "               anyone can compute a valid id for a forged length); the default, 300,000,000,\n"
    "               is `gsq verify`'s; certificates, receipts and histories that need more than\n"
    "               --max-symbols decoded symbols or --max-steps walk steps are refused (SPEC 9.1;\n"
    "               defaults 50,000,000 and 4,000,000, as `gsq verify`), and so is a compact\n"
    "               binary certificate that decodes to more than --max-symbols bytes; JSON is read\n"
    "               strictly (no repeated key, NaN, fraction or exponent, byte-order mark or\n"
    "               invalid UTF-8)\n"
    "  --lift       also lift intervals [S, E) of input --input (default 0; of the root, for a\n"
    "               history) into the output, as proven by the certificate(s): whole images only,\n"
    "               or with --loose every copied part\n"
    "  --origin     where each part of output intervals [S, E) comes from (an input range or\n"
    "               letters); not for histories\n"
    "  --verify-cert  the same, for certificates, certified receipts and histories only\n"
    "  --prove      range proof for [START, END) of the first record (or --record NAME),\n"
    "               as `gsq --json prove` prints it (the proof and its size in bytes)\n"
    "FASTA is read as plain text; for .gz use `zcat file.fa.gz | gsq_id -`.\n";

std::string read_all(const std::string& path) {
    if (path == "-") {
        std::ostringstream ss;
        ss << std::cin.rdbuf();
        return ss.str();
    }
    std::ifstream f(path, std::ios::binary);
    if (!f) throw Error("cannot open " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

bool py_space(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\x0b' || c == '\x0c'; }

std::string py_strip(const std::string& s, size_t b, size_t e) {   // bytes.strip() of s[b:e]
    while (b < e && py_space(s[b])) ++b;
    while (e > b && py_space(s[e - 1])) --e;
    return s.substr(b, e - b);
}

// bytes.decode("ascii", "replace"): every byte >= 0x80 becomes U+FFFD
std::string ascii_replace(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (static_cast<unsigned char>(c) < 0x80) out.push_back(c);
        else out += "\xEF\xBF\xBD";
    }
    return out;
}

// gl1seq.fasta.read_fasta_full: yields (name, raw sequence bytes) per record
void for_each_record(const std::string& data, const std::function<void(const std::string&, const std::string&)>& f) {
    bool have = false;
    std::string name, raw;
    size_t i = 0;
    while (i < data.size()) {
        size_t j = data.find('\n', i);
        if (j == std::string::npos) j = data.size();
        if (data[i] == '>') {
            if (have) f(name, raw);
            const std::string header = ascii_replace(py_strip(data, i + 1, j));
            const size_t sp = header.find_first_of(" \t\n\v\f\r");
            name = sp == std::string::npos ? header : header.substr(0, sp);
            if (name.empty()) name = "seq";
            raw.clear();
            have = true;
        } else if (have) {
            raw += py_strip(data, i, j);
        }
        i = j + 1;
    }
    if (have) f(name, raw);
}

struct RecordInfo {
    std::string name;
    Hash id{};
    uint64_t n = 0;
    size_t leaves = 0, depth = 0;
    std::optional<Hash> mask_id, view;
    size_t mask_runs = 0;
};

// repo.add_codes: the sequence tree, and its leaf-aligned soft-mask layer and view when masked
RecordInfo describe(const std::string& name, const Bytes& codes, const std::vector<Run>& mask, int profile) {
    RecordInfo r;
    r.name = name;
    SeqTree t = build(codes, profile);
    r.id = t.id();
    r.n = t.n;
    r.leaves = t.levels[0].size();
    r.depth = t.depth();
    if (!mask.empty()) {
        const std::vector<Run> runs = merge_runs(mask);
        r.mask_id = build_rtree(KIND_MASK, mask_track(t.cuts, runs)).id();
        r.view = view_id(r.id, {{KIND_MASK, *r.mask_id}});
        r.mask_runs = runs.size();
    }
    return r;
}

// TSV output: a name may hold control bytes other than whitespace (the name ends at the first
// whitespace byte); escape them so the columns stay intact. JSON output escapes them itself.
std::string tsv_name(const std::string& name) {
    std::string out;
    for (char ch : name) {
        const unsigned char c = static_cast<unsigned char>(ch);
        if (c == '\t') {
            out += "\\t";
        } else if (c < 0x20 || c == 0x7F || c == '\\') {
            char buf[8];
            std::snprintf(buf, sizeof buf, "\\x%02x", c);
            out += buf;
        } else {
            out.push_back(static_cast<char>(c));
        }
    }
    return out;
}

Hash assembly_id(const std::vector<RecordInfo>& recs) {
    std::vector<Bytes> rows;
    for (const RecordInfo& r : recs) rows.push_back(assembly_record(r.name, r.id, r.n, r.mask_id ? &*r.mask_id : nullptr));
    return build_rtree(KIND_ASSEMBLY, rows).id();
}

uint64_t parse_u64(const std::string& s) {
    if (s.empty() || s.size() > 20) throw Error("not a non-negative integer: " + s);
    uint64_t v = 0;
    for (char c : s) {
        if (c < '0' || c > '9') throw Error("not a non-negative integer: " + s);
        const uint64_t d = static_cast<uint64_t>(c - '0');
        if (v > (UINT64_MAX - d) / 10) throw Error("integer out of range: " + s);
        v = v * 10 + d;
    }
    return v;
}


// ---------------------------------------------------------------- --lift, --origin, --input
// The reference CLI reads these as Python ints, which have no bound: CliInt keeps the value when it
// fits in a u64, else `big`, and the decimal text Python would print.
struct CliInt {
    uint64_t v = 0;
    bool big = false;
    std::string text;
};
struct CliInterval {
    CliInt a, b;
};
struct LiftOpts {
    std::optional<std::string> lift, origin;            // as given: START-END[,START-END...]
    uint64_t input = 0;                                 // UINT64_MAX for an index no input has
    bool loose = false;
};
constexpr size_t MAX_INTERVALS = 100000;                // gl1seq.api.MAX_INTERVALS
const char* IVS_FORMAT = "intervals are START-END[,START-END...]";

bool strip_space(char c) { return py_space(c) || (c >= '\x1c' && c <= '\x1f'); }   // str.strip(), ASCII

std::string strip_by(const std::string& s, bool (*sp)(char)) {
    size_t b = 0, e = s.size();
    while (b < e && sp(s[b])) ++b;
    while (e > b && sp(s[e - 1])) --e;
    return s.substr(b, e - b);
}

// repr() of a str (control characters escaped; other bytes kept)
std::string py_repr_text(const std::string& s) {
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

// int() of ASCII digits (not empty), and Python's limit on the digits it converts
CliInt cli_int(const std::string& digits) {
    if (digits.size() > 4300)
        throw Error("Exceeds the limit (4300 digits) for integer string conversion: value has " + std::to_string(digits.size()) +
                    " digits; use sys.set_int_max_str_digits() to increase the limit");
    size_t i = 0;
    while (i + 1 < digits.size() && digits[i] == '0') ++i;
    CliInt r;
    r.text = digits.substr(i);
    if (r.text.size() > 20 || (r.text.size() == 20 && r.text > "18446744073709551615")) {
        r.big = true;
        return r;
    }
    for (char c : r.text) r.v = r.v * 10 + static_cast<uint64_t>(c - '0');
    return r;
}

// gl1seq.cli's ivs(): every part needs two ends whose stripped text is all digits (both ends are
// checked before either is converted); int() then refuses the separators \x1c-\x1f that strip()
// skipped. ASCII only: the reference also takes other Unicode digits and spaces.
std::vector<CliInterval> cli_intervals(const std::string& text) {
    std::vector<CliInterval> out;
    size_t pos = 0;
    for (;;) {
        const size_t comma = text.find(',', pos);
        const std::string part = text.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos);
        const size_t dash = part.find('-');
        if (dash == std::string::npos || part.find('-', dash + 1) != std::string::npos) throw Error(IVS_FORMAT);
        const std::string xs[2] = {part.substr(0, dash), part.substr(dash + 1)};
        std::string ds[2];
        for (int i = 0; i < 2; ++i) {
            ds[i] = strip_by(xs[i], strip_space);
            if (ds[i].empty() || ds[i].find_first_not_of("0123456789") != std::string::npos) throw Error(IVS_FORMAT);
        }
        CliInt v[2];
        for (int i = 0; i < 2; ++i) {
            if (strip_by(xs[i], py_space) != ds[i]) throw Error("invalid literal for int() with base 10: " + py_repr_text(xs[i]));
            v[i] = cli_int(ds[i]);
        }
        out.push_back({v[0], v[1]});
        if (comma == std::string::npos) break;
        pos = comma + 1;
    }
    return out;
}

// argparse's type=int for --input (int(): whitespace, a sign, digits with single underscores
// between them); a negative or huge index names no input
uint64_t cli_input_index(const std::string& text) {
    const std::string t = strip_by(text, py_space);
    size_t i = 0;
    bool neg = false;
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) neg = t[i++] == '-';
    std::string digits;
    bool ok = i < t.size();
    for (; ok && i < t.size(); ++i) {
        const auto digit = [&](size_t j) { return j < t.size() && t[j] >= '0' && t[j] <= '9'; };
        if (digit(i)) digits.push_back(t[i]);
        else ok = t[i] == '_' && i > 0 && digit(i - 1) && digit(i + 1);
    }
    if (!ok || digits.empty() || digits.size() > 4300) throw Error("argument --input: invalid int value: " + py_repr_text(text));
    const CliInt v = cli_int(digits);
    if (v.big || (neg && v.v != 0)) return UINT64_MAX;
    return v.v;
}

// gl1seq.certify._check_intervals on what the CLI read: per interval, its start, then its end, as
// u64s (the reference's strict integer rule), then start <= end. The reference checks them after
// verifying the document, so callers do too.
std::vector<Interval> checked_intervals(const std::vector<CliInterval>& ivs) {
    std::vector<Interval> out;
    for (const CliInterval& iv : ivs) {
        if (iv.a.big) throw CertError("interval start must be below 2^64");
        if (iv.b.big) throw CertError("interval end must be below 2^64");
        if (iv.a.v > iv.b.v) throw CertError("intervals are [start, end) with start <= end");
        out.push_back({iv.a.v, iv.b.v});
    }
    return out;
}

Value images_json(const std::vector<std::vector<Interval>>& lists) {
    Value out = Value::array();
    for (const std::vector<Interval>& l : lists) {
        Value imgs = Value::array();
        for (const Interval& x : l) {
            Value pair = Value::array();
            pair.push(Value::uinteger(x.first));
            pair.push(Value::uinteger(x.second));
            imgs.push(std::move(pair));
        }
        out.push(std::move(imgs));
    }
    return out;
}

// gl1seq.api.verify_certificate: the output fields of a summary, in order
void put_all(Value& out, const Value& fields) {
    for (const auto& f : fields.obj) out.set(f.first, f.second);
}

// A work bound given on the command line: argparse's int (any size, any sign). The library takes a
// u64; a negative bound refuses at the first step or symbol, as a bound of 0 does, and the message
// names the bound given.
struct Bound {
    uint64_t value = 0;
    std::string negative;                                // the digits of a negative bound, else empty
};

std::string grouped_digits(const std::string& d) {     // "1234567" -> "1,234,567", as format(x, ",")
    std::string out;
    for (size_t i = 0; i < d.size(); ++i) {
        if (i && (d.size() - i) % 3 == 0) out.push_back(',');
        out.push_back(d[i]);
    }
    return out;
}

Bound cli_bound(const std::string& text, const char* option) {
    const std::string t = strip_by(text, py_space);
    size_t i = 0;
    bool neg = false;
    if (i < t.size() && (t[i] == '+' || t[i] == '-')) neg = t[i++] == '-';
    std::string digits;
    bool ok = i < t.size();
    for (; ok && i < t.size(); ++i) {
        const auto digit = [&](size_t j) { return j < t.size() && t[j] >= '0' && t[j] <= '9'; };
        if (digit(i)) digits.push_back(t[i]);
        else ok = t[i] == '_' && i > 0 && digit(i - 1) && digit(i + 1);
    }
    if (!ok || digits.empty() || digits.size() > 4300)
        throw Error(std::string("argument ") + option + ": invalid int value: " + py_repr_text(text));
    const CliInt v = cli_int(digits);
    Bound b;
    if (neg && (v.big || v.v != 0)) {
        b.negative = v.text;
        return b;
    }
    b.value = v.big ? UINT64_MAX : v.v;
    return b;
}

std::string with_bounds(std::string msg, const Bound& steps, const Bound& symbols) {
    auto swap = [&](const std::string& from, const std::string& to) {
        const size_t at = msg.find(from);
        if (at != std::string::npos) msg.replace(at, from.size(), to);
    };
    // "%d" in the walk's messages; a range proof's claim is formatted with "{:,}"
    if (!steps.negative.empty()) swap("more than 0 walk steps", "more than -" + steps.negative + " walk steps");
    if (!symbols.negative.empty()) {
        swap("more than 0 symbols compared", "more than -" + symbols.negative + " symbols compared");
        swap("more than the 0 allowed", "more than the -" + grouped_digits(symbols.negative) + " allowed");
        // a compact certificate's decoding bound, "%d" in gl1seq.binary
        swap("larger than the bound of 0 bytes", "larger than the bound of -" + symbols.negative + " bytes");
    }
    return msg;
}

// `gsq verify FILE`: a range proof, splice certificate, certified receipt or history, JSON (read as
// gl1seq.certify.loads reads it) or binary (by its magic), dispatched on its kind; the same output,
// key for key. --lift, --origin and --input matter only for what is not a range proof, as in
// gl1seq.cli (then gl1seq.api.verify_certificate: intervals read, at most MAX_INTERVALS of each, the
// document verified within the work bounds, then lifted, then traced).
int cmd_verify(const std::string& path, uint64_t max_codes, const Bound& max_symbols_b, const Bound& max_steps_b,
               bool certs_only, const LiftOpts& lo) {
    Value out = Value::object();
    int rc = 0;
    const uint64_t max_symbols = max_symbols_b.value, max_steps = max_steps_b.value;
    try {
        const std::string raw = read_all(path);
        const uint8_t* rb = reinterpret_cast<const uint8_t*>(raw.data());
        std::optional<RangeProof> bin_proof;
        std::optional<SpliceCertificate> bin_cert;
        Value pv;
        if (is_binary(rb, raw.size())) {
            // kind 0x02, or 0x03 (compact), decoded within the symbol budget as gsq verify decodes it
            // (gl1seq.binary.decode(raw, max_bytes=max_symbols): decoding counts as work)
            if (binary_kind(rb, raw.size()) == BIN_KIND_RANGE) bin_proof = decode_proof(rb, raw.size());
            else bin_cert = decode_any_certificate(rb, raw.size(), max_symbols, !max_symbols_b.negative.empty());
        } else {
            try {
                pv = loads(raw);                        // a repeated key, NaN or a fraction is refused, not resolved
            } catch (const CertError& e) {
                throw Error(std::string("not a gl1-seq proof, certificate or receipt (JSON or binary): ") + e.what());
            }
            if (!pv.is_object()) throw Error("not a gl1-seq proof, certificate or receipt");
        }
        const Value* kv = pv.find("kind");
        const std::string kind = bin_proof ? "range" : bin_cert ? "splice" : (kv && kv->is_string() ? kv->as_str() : "");
        if (certs_only && kind == "range") throw Error("not a splice certificate, certified receipt or history");
        out.set("valid", Value::boolean(true));
        if (kind == "range") {
            int profile = 0;                             // gl1seq.proof.verify, strict, then the fields as given
            // a binary proof is decoded to its JSON form and verified as one, as gl1seq.cli does
            const Bytes codes = verify_range_json(bin_proof ? to_json_value(*bin_proof) : pv, max_codes, &profile);
            std::string text = render(codes, profile);
            if (text.size() > 10000) text = text.substr(0, 10000) + "...";
            out.set("kind", Value::string("range"));
            out.set("id", bin_proof ? Value::string(hex(bin_proof->id)) : pv.at("id"));
            out.set("start", bin_proof ? Value::uinteger(bin_proof->start) : pv.at("start"));
            out.set("end", bin_proof ? Value::uinteger(bin_proof->end) : pv.at("end"));
            out.set("sequence", Value::string(text));
            std::printf("%s\n", json::dumps(out).c_str());
            return 0;
        }
        std::optional<std::vector<CliInterval>> lift_ivs, origin_ivs;
        if (lo.lift) lift_ivs = cli_intervals(*lo.lift);
        if (lo.origin) origin_ivs = cli_intervals(*lo.origin);
        if ((lift_ivs && lift_ivs->size() > MAX_INTERVALS) || (origin_ivs && origin_ivs->size() > MAX_INTERVALS))
            throw Error("at most " + std::to_string(MAX_INTERVALS) + " intervals");
        const bool strict = !lo.loose;
        if (kind == "history") {
            if (origin_ivs) throw CertError("origin is answered by the certificate of one change, not a history");
            HistorySummary hs;
            Value lifted;
            if (lift_ivs) {
                std::vector<Interval> ivs;
                try {
                    ivs = checked_intervals(*lift_ivs);
                } catch (const CertError&) {             // the history is verified first
                    verify_history(pv, std::nullopt, max_symbols, max_steps);
                    throw;
                }
                lifted = images_json(lift_history(pv, ivs, strict, std::nullopt, max_symbols, max_steps, &hs));
            } else {
                hs = verify_history(pv, std::nullopt, max_symbols, max_steps);
            }
            out.set("kind", Value::string("history"));
            put_all(out, to_json_value(hs));
            if (lift_ivs) out.set("lifted", std::move(lifted));
        } else {
            const bool want_map = lift_ivs || origin_ivs;
            std::vector<MapSegment> segs;
            if (kind == "certified_receipt") {
                out.set("kind", Value::string("certified_receipt"));
                // receipt, op as given; a budget below zero refuses even a recompute proof of 0 symbols
                put_all(out, to_json_value(verify_receipt_bundle(pv, max_symbols, max_steps, !max_symbols_b.negative.empty())));
                if (want_map) {
                    const Value* c = pv.find("certificate");
                    if (!c || c->is_null()) throw CertError("a receipt certified by recomputation has no coordinate map");
                    segs = map_segments(certificate_from_json(*c));
                }
            } else {
                std::optional<SpliceCertificate> json_cert;  // a decoded binary form is not copied
                if (!bin_cert) json_cert = certificate_from_json(pv);   // (a compact one can be large)
                const SpliceCertificate& c = bin_cert ? *bin_cert : *json_cert;
                CertSummary cs;
                if (want_map) segs = coordinate_map(c, max_symbols, max_steps, &cs);
                else cs = verify_certificate(c, max_symbols, max_steps);
                out.set("kind", Value::string("splice"));
                put_all(out, to_json_value(cs));
            }
            if (lift_ivs) out.set("lifted", images_json(lift(segs, checked_intervals(*lift_ivs), lo.input, strict)));
            if (origin_ivs) {
                const std::vector<std::vector<MapSegment>> parts = origin(segs, checked_intervals(*origin_ivs));
                Value o = Value::array();
                for (const std::vector<MapSegment>& ps : parts) {
                    Value list = Value::array();
                    for (const MapSegment& g : ps) {
                        Value x = Value::object();
                        x.set("start", Value::uinteger(g.out_start));
                        x.set("end", Value::uinteger(g.out_end));
                        if (g.literal) {
                            x.set("letters", Value::boolean(true));
                        } else {
                            x.set("input", Value::uinteger(g.input));
                            x.set("input_start", Value::uinteger(g.in_start));
                        }
                        list.push(std::move(x));
                    }
                    o.push(std::move(list));
                }
                out.set("origin", std::move(o));
            }
        }
    } catch (const std::exception& e) {
        out = Value::object();
        out.set("valid", Value::boolean(false));
        out.set("error", Value::string(with_bounds(e.what(), max_steps_b, max_symbols_b)));
        rc = 1;
    }
    std::printf("%s\n", json::dumps(out).c_str());
    return rc;
}

// The command line as argparse reads `gsq verify`'s: a long option may be abbreviated to a unique
// prefix, and an option's value, when it is the next argument, must not look like an option.
const char* const LONG_OPTIONS[] = {"--help", "--profile", "--mask", "--assembly", "--json", "--text", "--verify",
                                    "--verify-cert", "--max-symbols", "--max-steps", "--prove", "--max-codes", "--record",
                                    "--lift", "--origin", "--input", "--loose"};

std::string resolve_long_option(const std::string& a) {
    std::vector<std::string> hits;
    for (const char* o : LONG_OPTIONS) {
        if (a == o) return a;
        if (std::strncmp(o, a.c_str(), a.size()) == 0) hits.push_back(o);
    }
    if (hits.size() == 1) return hits[0];
    if (hits.size() > 1) {
        std::string m;
        for (const std::string& h : hits) m += (m.empty() ? "" : ", ") + h;
        throw Error("ambiguous option: " + a + " could match " + m);
    }
    return a;                                            // unknown: refused below
}

// argparse's _parse_optional for the verify subparser: is `v` an option rather than a value? "--"
// (the end-of-options marker), an option of the subparser or a prefix of one ("-h..." or "--x..."),
// and anything else starting with "-" that is neither a negative number (^-\d+$|^-\d*\.\d+$; ASCII
// digits here) nor contains a space.
bool argparse_option_like(const std::string& v) {
    static const char* const opts[] = {"-h", "--help", "--lift", "--input", "--loose", "--origin", "--max-steps", "--max-symbols"};
    if (v == "--") return true;
    if (v.size() < 2 || v[0] != '-') return false;
    const std::string prefix = v.substr(0, v.find('='));
    for (const char* o : opts)
        if (prefix == o || (v[1] == '-' && std::strncmp(o, prefix.c_str(), prefix.size()) == 0)) return true;
    if (v[1] == 'h') return true;                        // -h with something attached
    std::string t = v.substr(1);
    if (!t.empty() && t.back() == '\n') t.pop_back();     // "$" also matches before a final newline
    const auto digits = [](const std::string& x) {
        return std::all_of(x.begin(), x.end(), [](char c) { return c >= '0' && c <= '9'; });
    };
    const size_t dot = t.find('.');
    const bool number = dot == std::string::npos ? !t.empty() && digits(t)
                                                 : digits(t.substr(0, dot)) && dot + 1 < t.size() && digits(t.substr(dot + 1));
    return !number && v.find(' ') == std::string::npos;
}

bool takes_verify_value(const std::string& a) {
    return a == "--verify" || a == "--verify-cert" || a == "--lift" || a == "--origin" || a == "--input" ||
           a == "--max-steps" || a == "--max-symbols";
}

}  // namespace

int main(int argc, char** argv) {
    int profile = DNA;
    bool mask = false, assembly = false, as_json = false;
    std::string text, verify_path, record, path;
    bool have_text = false, prove_mode = false, certs_only = false;
    uint64_t pstart = 0, pend = 0, max_codes = 300000000;   // as gl1seq.cli verify (a human chromosome < 249 Mb)
    Bound max_symbols{50000000, ""}, max_steps{4000000, ""};   // gl1seq.cli verify's work bounds (SPEC 9.1)
    LiftOpts lo;
    bool lift_opts = false;
    try {
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            std::optional<std::string> inline_value;     // --option=value, as argparse takes it
            const size_t eq = a.find('=');
            if (a.compare(0, 2, "--") == 0 && eq != std::string::npos) {
                inline_value = a.substr(eq + 1);
                a = a.substr(0, eq);
            }
            if (a.size() > 2 && a.compare(0, 2, "--") == 0) a = resolve_long_option(a);
            auto next = [&]() -> std::string {
                if (inline_value) {
                    const std::string v = *inline_value;
                    inline_value.reset();
                    return v;
                }
                if (i + 1 >= argc || (takes_verify_value(a) && argparse_option_like(argv[i + 1])))
                    throw Error("argument " + a + ": expected one argument");
                return argv[++i];
            };
            if (a == "-h" || a == "--help") {
                std::fputs(USAGE, stdout);
                return 0;
            } else if (a == "-p" || a == "--profile") {
                profile = profile_from_name(next());
            } else if (a == "--mask") {
                mask = true;
            } else if (a == "--assembly") {
                assembly = true;
            } else if (a == "--json") {
                as_json = true;
            } else if (a == "--text") {
                text = next();
                have_text = true;
            } else if (a == "--verify" || a == "--verify-cert") {
                verify_path = next();
                certs_only = a == "--verify-cert";
            } else if (a == "--max-symbols") {
                max_symbols = cli_bound(next(), "--max-symbols");
            } else if (a == "--max-steps") {
                max_steps = cli_bound(next(), "--max-steps");
            } else if (a == "--prove") {
                prove_mode = true;
                pstart = parse_u64(next());
                pend = parse_u64(next());
            } else if (a == "--max-codes") {
                max_codes = parse_u64(next());
            } else if (a == "--record") {
                record = next();
            } else if (a == "--lift") {
                lo.lift = next();
                lift_opts = true;
            } else if (a == "--origin") {
                lo.origin = next();
                lift_opts = true;
            } else if (a == "--input") {
                lo.input = cli_input_index(next());
                lift_opts = true;
            } else if (a == "--loose") {
                lo.loose = true;
                lift_opts = true;
            } else if (a.size() > 1 && a[0] == '-') {
                throw Error("unknown option " + a);
            } else if (path.empty()) {
                path = a;
            } else {
                throw Error("more than one input file");
            }
            if (inline_value) throw Error("option " + a + " takes no value");
        }
        if (lift_opts && verify_path.empty()) throw Error("--lift, --origin, --input and --loose go with --verify");
        if (!verify_path.empty() && !path.empty()) throw Error("unrecognized arguments: " + path);
        if (!verify_path.empty()) return cmd_verify(verify_path, max_codes, max_symbols, max_steps, certs_only, lo);
        if (have_text) {
            std::vector<Run> m;
            const Bytes codes = normalize_text(text, profile, &m);
            const RecordInfo r = describe("text", codes, m, profile);
            std::printf("%s\t%llu\n", hex(r.id).c_str(), static_cast<unsigned long long>(r.n));
            return 0;
        }
        if (path.empty()) {
            std::fputs(USAGE, stderr);
            return 2;
        }
        const std::string data = read_all(path);
        if (prove_mode) {
            bool done = false;
            for_each_record(data, [&](const std::string& name, const std::string& raw) {
                if (done || (!record.empty() && name != record)) return;
                done = true;
                const SeqTree t = build(normalize(raw, profile), profile);
                const RangeProof p = prove(t, pstart, pend);
                Value v = to_json_value(p);                 // as `gsq --json prove`: the proof and its size
                v.set("bytes", Value::uinteger(proof_size(p)));
                std::printf("%s\n", json::dumps(v).c_str());
            });
            if (!done) throw Error(record.empty() ? "no FASTA record" : "no FASTA record named " + record);
            return 0;
        }
        std::vector<RecordInfo> recs;
        std::set<std::string> seen;
        const bool need_assembly = assembly || as_json;
        for_each_record(data, [&](const std::string& name, const std::string& raw) {
            if (!seen.insert(name).second) {
                if (need_assembly) throw Error("duplicate sequence name '" + name + "' in " + path);
                std::fprintf(stderr, "gsq_id: warning: duplicate sequence name '%s'\n", name.c_str());
            }
            std::vector<Run> m;
            Bytes codes;
            try {
                codes = normalize(raw, profile, &m);
            } catch (const NormalizationError& e) {
                throw Error("record '" + name + "': " + e.what());
            }
            RecordInfo r = describe(name, codes, m, profile);
            if (!as_json) {
                std::printf("%s\t%s\t%llu", hex(r.id).c_str(), tsv_name(r.name).c_str(), static_cast<unsigned long long>(r.n));
                if (mask) std::printf("\t%s\t%s", r.mask_id ? hex(*r.mask_id).c_str() : "-", r.view ? hex(*r.view).c_str() : "-");
                std::printf("\n");
                std::fflush(stdout);
            }
            if (need_assembly) recs.push_back(std::move(r));
        });
        if (as_json) {
            Value seqs = Value::array();
            for (const RecordInfo& r : recs) {
                Value o = Value::object();
                o.set("name", Value::string(r.name));
                o.set("id", Value::string(hex(r.id)));
                o.set("n", Value::uinteger(r.n));
                o.set("profile", Value::integer(profile));
                o.set("leaves", Value::uinteger(r.leaves));
                o.set("depth", Value::uinteger(r.depth));
                if (r.mask_id) {
                    o.set("mask_id", Value::string(hex(*r.mask_id)));
                    o.set("view_id", Value::string(hex(*r.view)));
                    o.set("mask_runs", Value::uinteger(r.mask_runs));
                }
                seqs.push(std::move(o));
            }
            Value out = Value::object();
            out.set("assembly", Value::string(hex(assembly_id(recs))));
            out.set("sequences", std::move(seqs));
            std::printf("%s\n", json::dumps(out).c_str());
        } else if (assembly) {
            std::printf("assembly\t%s\n", hex(assembly_id(recs)).c_str());
        }
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "gsq_id: %s\n", e.what());
        return 2;
    }
}
