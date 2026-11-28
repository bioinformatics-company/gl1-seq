// Minimal JSON: a strict RFC 8259 parser and a serializer that reproduces Python's json.dumps
// (ensure_ascii=True) for the value types it supports.
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <unordered_map>

#include "../gsq.hpp"

namespace gsq {
namespace json {

// ============================================================================ Value
const Value* Value::find(const std::string& key) const {
    if (type != Type::Object) return nullptr;
    for (const auto& kv : obj)
        if (kv.first == key) return &kv.second;
    return nullptr;
}

const Value& Value::at(const std::string& key) const {
    const Value* v = find(key);
    if (!v) throw JsonError("missing JSON key \"" + key + "\"");
    return *v;
}

const Value& Value::operator[](size_t i) const {
    if (type != Type::Array) throw JsonError("not a JSON array");
    if (i >= arr.size()) throw JsonError("JSON array index out of range");
    return arr[i];
}

size_t Value::size() const {
    if (type == Type::Array) return arr.size();
    if (type == Type::Object) return obj.size();
    throw JsonError("size() of a JSON scalar");
}

bool Value::as_bool() const {
    if (type != Type::Bool) throw JsonError("expected a JSON boolean");
    return b;
}

uint64_t Value::as_u64() const {
    if (type != Type::Int || text.empty() || text[0] == '-') throw JsonError("expected a non-negative JSON integer");
    uint64_t v = 0;
    for (char c : text) {
        uint64_t d = static_cast<uint64_t>(c - '0');
        if (v > (std::numeric_limits<uint64_t>::max() - d) / 10) throw JsonError("JSON integer out of range");
        v = v * 10 + d;
    }
    return v;
}

int64_t Value::as_i64() const {
    if (type != Type::Int) throw JsonError("expected a JSON integer");
    bool neg = text[0] == '-';
    uint64_t mag = 0;
    for (size_t i = neg ? 1 : 0; i < text.size(); ++i) {
        uint64_t d = static_cast<uint64_t>(text[i] - '0');
        if (mag > (std::numeric_limits<uint64_t>::max() - d) / 10) throw JsonError("JSON integer out of range");
        mag = mag * 10 + d;
    }
    if (!neg) {
        if (mag > static_cast<uint64_t>(std::numeric_limits<int64_t>::max())) throw JsonError("JSON integer out of range");
        return static_cast<int64_t>(mag);
    }
    if (mag > static_cast<uint64_t>(std::numeric_limits<int64_t>::max()) + 1) throw JsonError("JSON integer out of range");
    return mag == 0 ? 0 : -static_cast<int64_t>(mag - 1) - 1;
}

const std::string& Value::as_str() const {
    if (type != Type::String) throw JsonError("expected a JSON string");
    return text;
}

Value Value::null() { return Value(); }
Value Value::boolean(bool v) {
    Value x;
    x.type = Type::Bool;
    x.b = v;
    return x;
}
Value Value::integer(int64_t v) {
    Value x;
    x.type = Type::Int;
    x.text = std::to_string(v);
    return x;
}
Value Value::uinteger(uint64_t v) {
    Value x;
    x.type = Type::Int;
    x.text = std::to_string(v);
    return x;
}
Value Value::string(std::string s) {
    Value x;
    x.type = Type::String;
    x.text = std::move(s);
    return x;
}
Value Value::array() {
    Value x;
    x.type = Type::Array;
    return x;
}
Value Value::object() {
    Value x;
    x.type = Type::Object;
    return x;
}
Value& Value::push(Value v) {
    if (type != Type::Array) throw JsonError("push on a non-array");
    arr.push_back(std::move(v));
    return arr.back();
}
Value& Value::set(const std::string& key, Value v) {
    if (type != Type::Object) throw JsonError("set on a non-object");
    for (auto& kv : obj)
        if (kv.first == key) {
            kv.second = std::move(v);
            return kv.second;
        }
    obj.emplace_back(key, std::move(v));
    return obj.back().second;
}

bool Value::operator==(const Value& o) const {
    if (type != o.type) return false;
    switch (type) {
        case Type::Null: return true;
        case Type::Bool: return b == o.b;
        case Type::Int:
        case Type::Float:
        case Type::String: return text == o.text;
        case Type::Array: return arr == o.arr;
        case Type::Object: return obj == o.obj;
    }
    return false;
}

// ============================================================================ parser
namespace {

struct Parser {
    const std::string& s;
    const ParseOptions& opt;
    size_t i = 0;
    int depth = 0;                                      // arrays and objects open around position i

    Parser(const std::string& text, const ParseOptions& o) : s(text), opt(o) {}

    [[noreturn]] void fail(const std::string& what) const {
        throw JsonError("JSON parse error at offset " + std::to_string(i) + ": " + what);
    }
    void ws() {
        while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) ++i;
    }
    bool lit(const char* w) {
        size_t n = std::strlen(w);
        if (s.compare(i, n, w) == 0) {
            i += n;
            return true;
        }
        return false;
    }
    static void put_utf8(std::string& out, uint32_t cp) {
        if (cp < 0x80) {
            out.push_back(static_cast<char>(cp));
        } else if (cp < 0x800) {
            out.push_back(static_cast<char>(0xC0 | (cp >> 6)));
            out.push_back(static_cast<char>(0x80 | (cp & 0x3F)));
        } else if (cp < 0x10000) {   // lone surrogates are kept as 3-byte sequences (as Python keeps them)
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
    uint32_t hex4() {
        if (i + 4 > s.size()) fail("truncated \\u escape");
        uint32_t v = 0;
        for (int k = 0; k < 4; ++k) {
            char c = s[i++];
            v <<= 4;
            if (c >= '0' && c <= '9') v |= static_cast<uint32_t>(c - '0');
            else if (c >= 'a' && c <= 'f') v |= static_cast<uint32_t>(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') v |= static_cast<uint32_t>(c - 'A' + 10);
            else fail("bad \\u escape");
        }
        return v;
    }
    std::string str() {
        if (s[i] != '"') fail("expected a string");
        ++i;
        std::string out;
        for (;;) {
            if (i >= s.size()) fail("unterminated string");
            unsigned char c = static_cast<unsigned char>(s[i]);
            if (c == '"') {
                ++i;
                return out;
            }
            if (c < 0x20) fail("control character in string");
            if (c != '\\') {
                out.push_back(static_cast<char>(c));
                ++i;
                continue;
            }
            ++i;
            if (i >= s.size()) fail("unterminated escape");
            char e = s[i++];
            switch (e) {
                case '"': out.push_back('"'); break;
                case '\\': out.push_back('\\'); break;
                case '/': out.push_back('/'); break;
                case 'b': out.push_back('\b'); break;
                case 'f': out.push_back('\f'); break;
                case 'n': out.push_back('\n'); break;
                case 'r': out.push_back('\r'); break;
                case 't': out.push_back('\t'); break;
                case 'u': {
                    uint32_t cp = hex4();
                    if (cp >= 0xD800 && cp < 0xDC00 && i + 6 <= s.size() && s[i] == '\\' && s[i + 1] == 'u') {
                        size_t save = i;
                        i += 2;
                        uint32_t lo = hex4();
                        if (lo >= 0xDC00 && lo < 0xE000) cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                        else i = save;
                    }
                    put_utf8(out, cp);
                    break;
                }
                default: fail("bad escape");
            }
        }
    }
    Value number() {
        size_t b = i;
        bool flt = false;
        if (s[i] == '-') ++i;
        if (i >= s.size()) fail("bad number");
        if (s[i] == '0') {
            ++i;
        } else if (s[i] >= '1' && s[i] <= '9') {
            while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
        } else {
            fail("bad number");
        }
        if (i < s.size() && s[i] == '.') {
            flt = true;
            ++i;
            if (i >= s.size() || s[i] < '0' || s[i] > '9') fail("bad number");
            while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
        }
        if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
            flt = true;
            ++i;
            if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
            if (i >= s.size() || s[i] < '0' || s[i] > '9') fail("bad number");
            while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
        }
        Value v;
        v.type = flt ? Value::Type::Float : Value::Type::Int;
        v.text = s.substr(b, i - b);
        if (!flt && v.text == "-0") v.text = "0";   // Python reads -0 as the integer 0
        return v;
    }
    void open() {
        if (++depth > opt.max_depth) fail("arrays and objects nested more than " + std::to_string(opt.max_depth) + " deep");
    }
    Value value() {
        ws();
        if (i >= s.size()) fail("unexpected end of input");
        Value v;
        char c = s[i];
        if (c == '{') {
            open();
            ++i;
            v.type = Value::Type::Object;
            ws();
            if (i < s.size() && s[i] == '}') {
                ++i;
            } else {
                // Earlier keys are found by a linear scan in small objects and through a hash index
                // in large ones, so an object of m keys costs O(m), not O(m^2) (untrusted input).
                std::unordered_map<std::string, size_t> index;
                for (;;) {
                    ws();
                    if (i >= s.size() || s[i] != '"') fail("expected an object key");
                    std::string k = str();
                    ws();
                    if (i >= s.size() || s[i] != ':') fail("expected ':'");
                    ++i;
                    size_t at = v.obj.size();
                    if (v.obj.size() <= 8) {
                        for (size_t j = 0; j < v.obj.size(); ++j)
                            if (v.obj[j].first == k) {
                                at = j;
                                break;
                            }
                    } else {
                        if (index.empty())
                            for (size_t j = 0; j < v.obj.size(); ++j) index.emplace(v.obj[j].first, j);
                        const auto it = index.find(k);
                        if (it != index.end()) at = it->second;
                    }
                    if (at < v.obj.size()) {
                        if (opt.unique_keys) fail("repeated key in one object");
                        Value x = value();
                        v.obj[at].second = std::move(x);        // otherwise the last value wins, as in Python
                    } else {
                        if (!index.empty()) index.emplace(k, v.obj.size());
                        Value x = value();
                        v.obj.emplace_back(std::move(k), std::move(x));
                    }
                    ws();
                    if (i < s.size() && s[i] == ',') {
                        ++i;
                        continue;
                    }
                    if (i < s.size() && s[i] == '}') {
                        ++i;
                        break;
                    }
                    fail("expected ',' or '}'");
                }
            }
            --depth;
        } else if (c == '[') {
            open();
            ++i;
            v.type = Value::Type::Array;
            ws();
            if (i < s.size() && s[i] == ']') {
                ++i;
            } else {
                for (;;) {
                    v.arr.push_back(value());
                    ws();
                    if (i < s.size() && s[i] == ',') {
                        ++i;
                        continue;
                    }
                    if (i < s.size() && s[i] == ']') {
                        ++i;
                        break;
                    }
                    fail("expected ',' or ']'");
                }
            }
            --depth;
        } else if (c == '"') {
            v.type = Value::Type::String;
            v.text = str();
        } else if (c == '-' || (c >= '0' && c <= '9')) {
            v = number();
            if (opt.integers_only && v.type == Value::Type::Float) fail("a number written with a fraction or an exponent");
        } else if (lit("true")) {
            v = Value::boolean(true);
        } else if (lit("false")) {
            v = Value::boolean(false);
        } else if (lit("null")) {
            v = Value::null();
        } else {
            fail("unexpected character");
        }
        return v;
    }
};

// Decode one UTF-8 sequence at s[i] (lenient: invalid bytes are returned as themselves).
uint32_t next_cp(const std::string& s, size_t& i) {
    unsigned char c = static_cast<unsigned char>(s[i]);
    auto cont = [&](size_t k) { return i + k < s.size() && (static_cast<unsigned char>(s[i + k]) & 0xC0) == 0x80; };
    if (c < 0x80) {
        ++i;
        return c;
    }
    if ((c & 0xE0) == 0xC0 && cont(1)) {
        uint32_t cp = ((c & 0x1Fu) << 6) | (static_cast<unsigned char>(s[i + 1]) & 0x3Fu);
        i += 2;
        return cp;
    }
    if ((c & 0xF0) == 0xE0 && cont(1) && cont(2)) {
        uint32_t cp = ((c & 0x0Fu) << 12) | ((static_cast<unsigned char>(s[i + 1]) & 0x3Fu) << 6) |
                      (static_cast<unsigned char>(s[i + 2]) & 0x3Fu);
        i += 3;
        return cp;
    }
    if ((c & 0xF8) == 0xF0 && cont(1) && cont(2) && cont(3)) {
        uint32_t cp = ((c & 0x07u) << 18) | ((static_cast<unsigned char>(s[i + 1]) & 0x3Fu) << 12) |
                      ((static_cast<unsigned char>(s[i + 2]) & 0x3Fu) << 6) |
                      (static_cast<unsigned char>(s[i + 3]) & 0x3Fu);
        i += 4;
        return cp;
    }
    ++i;
    return c;
}

void put_u4(std::string& out, uint32_t v) {
    static const char* d = "0123456789abcdef";
    out += "\\u";
    for (int sh = 12; sh >= 0; sh -= 4) out.push_back(d[(v >> sh) & 15]);
}

// Python's encode_basestring_ascii: printable ASCII as is (except " and \), short escapes for
// \b \f \n \r \t, \u00XX for other control bytes and DEL, \uXXXX (surrogate pairs) above.
void dump_string(std::string& out, const std::string& s) {
    out.push_back('"');
    size_t i = 0;
    while (i < s.size()) {
        uint32_t cp = next_cp(s, i);
        switch (cp) {
            case '"': out += "\\\""; continue;
            case '\\': out += "\\\\"; continue;
            case '\n': out += "\\n"; continue;
            case '\r': out += "\\r"; continue;
            case '\t': out += "\\t"; continue;
            case '\b': out += "\\b"; continue;
            case '\f': out += "\\f"; continue;
            default: break;
        }
        if (cp >= 0x20 && cp <= 0x7E) {
            out.push_back(static_cast<char>(cp));
        } else if (cp < 0x10000) {
            put_u4(out, cp);
        } else {
            uint32_t v = cp - 0x10000;
            put_u4(out, 0xD800 | (v >> 10));
            put_u4(out, 0xDC00 | (v & 0x3FF));
        }
    }
    out.push_back('"');
}

void dump(std::string& out, const Value& v, bool sort_keys, const char* isep, const char* ksep) {
    switch (v.type) {
        case Value::Type::Null: out += "null"; break;
        case Value::Type::Bool: out += v.b ? "true" : "false"; break;
        case Value::Type::Int:
        case Value::Type::Float: out += v.text; break;
        case Value::Type::String: dump_string(out, v.text); break;
        case Value::Type::Array:
            out.push_back('[');
            for (size_t k = 0; k < v.arr.size(); ++k) {
                if (k) out += isep;
                dump(out, v.arr[k], sort_keys, isep, ksep);
            }
            out.push_back(']');
            break;
        case Value::Type::Object: {
            std::vector<const std::pair<std::string, Value>*> items;
            for (const auto& kv : v.obj) items.push_back(&kv);
            if (sort_keys)   // byte order of UTF-8 equals code point order
                std::sort(items.begin(), items.end(), [](auto* a, auto* b) { return a->first < b->first; });
            out.push_back('{');
            for (size_t k = 0; k < items.size(); ++k) {
                if (k) out += isep;
                dump_string(out, items[k]->first);
                out += ksep;
                dump(out, items[k]->second, sort_keys, isep, ksep);
            }
            out.push_back('}');
            break;
        }
    }
}

}  // namespace

Value parse(const std::string& text, const ParseOptions& opt) {
    Parser p(text, opt);
    Value v = p.value();
    p.ws();
    if (p.i != text.size()) p.fail("trailing characters");
    return v;
}

std::string dumps(const Value& v, bool sort_keys, const char* item_sep, const char* key_sep) {
    std::string out;
    dump(out, v, sort_keys, item_sep, key_sep);
    return out;
}

}  // namespace json
}  // namespace gsq
