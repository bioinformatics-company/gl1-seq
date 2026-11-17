package gsq

import (
	"bytes"
	"encoding/json"
	"math/big"
	"sort"
	"strconv"
	"strings"
	"unicode/utf8"
)

// Canonical metadata JSON (SPEC §10.1).
//
// Metadata is a JSON value: null, true, false, an integer in [-(2^53 - 1), 2^53 - 1], a string of
// Unicode scalar values, an array, or an object whose keys are distinct ASCII strings. The
// canonical text has no whitespace, separators ',' and ':', keys sorted by byte value, integers in
// plain decimal, and strings escaped as SPEC §10.1 lists; it equals Python's
// json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).

// MaxSafeInteger is 2^53 - 1, the largest metadata integer (and the negative bound's magnitude).
const MaxSafeInteger = 1<<53 - 1

// MaxJSONDepth is how deep arrays and objects may nest in metadata (SPEC §10.1): `[[]]` is two
// deep. It applies to values (CanonicalJSON) and to texts (ParseMetadataJSON) alike.
const MaxJSONDepth = 32

// CanonicalJSON encodes a metadata value canonically. Accepted values: nil, bool, string (valid
// UTF-8), json.Number (an integer), Go integer types, *big.Int, []any, []string and
// map[string]any with ASCII keys, as produced by encoding/json with UseNumber or by
// ParseMetadataJSON. Floating-point values are refused, even integral ones, as the reference
// refuses Python floats.
func CanonicalJSON(v any) ([]byte, error) {
	var b bytes.Buffer
	if err := writeCanonical(&b, v, 0); err != nil {
		return nil, err
	}
	return b.Bytes(), nil
}

// CanonicalJSONText parses JSON text strictly (ParseMetadataJSON) and encodes it canonically.
func CanonicalJSONText(text []byte) ([]byte, error) {
	v, err := ParseMetadataJSON(text)
	if err != nil {
		return nil, err
	}
	return CanonicalJSON(v)
}

// MetaDigest is K(0x08 | canonical JSON of v).
func MetaDigest(v any) (Hash, error) {
	cj, err := CanonicalJSON(v)
	if err != nil {
		return Hash{}, err
	}
	return K([]byte{DMeta}, cj), nil
}

func checkInt(n *big.Int) error {
	if n.IsInt64() && n.Int64() >= -MaxSafeInteger && n.Int64() <= MaxSafeInteger {
		return nil
	}
	return errf(ErrMeta, "integer %s outside [-(2^53 - 1), 2^53 - 1]", n)
}

func writeCanonical(b *bytes.Buffer, v any, depth int) error {
	switch v.(type) {
	case []any, []string, map[string]any:
		if depth >= MaxJSONDepth {
			return errf(ErrMeta, "metadata nested deeper than %d arrays and objects", MaxJSONDepth)
		}
	}
	switch x := v.(type) {
	case nil:
		b.WriteString("null")
	case bool:
		if x {
			b.WriteString("true")
		} else {
			b.WriteString("false")
		}
	case string:
		return writeJSONString(b, x)
	case json.Number:
		n, err := parseIntegerText(string(x))
		if err != nil {
			return err
		}
		b.WriteString(strconv.FormatInt(n, 10))
	case int:
		return writeInt(b, big.NewInt(int64(x)))
	case int8:
		return writeInt(b, big.NewInt(int64(x)))
	case int16:
		return writeInt(b, big.NewInt(int64(x)))
	case int32:
		return writeInt(b, big.NewInt(int64(x)))
	case int64:
		return writeInt(b, big.NewInt(x))
	case uint:
		return writeInt(b, new(big.Int).SetUint64(uint64(x)))
	case uint8:
		return writeInt(b, new(big.Int).SetUint64(uint64(x)))
	case uint16:
		return writeInt(b, new(big.Int).SetUint64(uint64(x)))
	case uint32:
		return writeInt(b, new(big.Int).SetUint64(uint64(x)))
	case uint64:
		return writeInt(b, new(big.Int).SetUint64(x))
	case *big.Int:
		return writeInt(b, x)
	case float32, float64:
		return errf(ErrMeta, "a number that is not an integer")
	case []any:
		b.WriteByte('[')
		for i, e := range x {
			if i > 0 {
				b.WriteByte(',')
			}
			if err := writeCanonical(b, e, depth+1); err != nil {
				return err
			}
		}
		b.WriteByte(']')
	case []string:
		b.WriteByte('[')
		for i, e := range x {
			if i > 0 {
				b.WriteByte(',')
			}
			if err := writeJSONString(b, e); err != nil {
				return err
			}
		}
		b.WriteByte(']')
	case map[string]any:
		keys := make([]string, 0, len(x))
		for k := range x {
			for i := 0; i < len(k); i++ {
				if k[i] >= 0x80 {
					return errf(ErrMeta, "object keys must be ASCII strings")
				}
			}
			keys = append(keys, k)
		}
		sort.Strings(keys) // ASCII keys: byte order is code point order
		b.WriteByte('{')
		for i, k := range keys {
			if i > 0 {
				b.WriteByte(',')
			}
			if err := writeJSONString(b, k); err != nil {
				return err
			}
			b.WriteByte(':')
			if err := writeCanonical(b, x[k], depth+1); err != nil {
				return err
			}
		}
		b.WriteByte('}')
	default:
		return errf(ErrMeta, "unsupported metadata value of type %T", v)
	}
	return nil
}

func writeInt(b *bytes.Buffer, n *big.Int) error {
	if err := checkInt(n); err != nil {
		return err
	}
	b.WriteString(n.String())
	return nil
}

const hexLower = "0123456789abcdef"

func writeU(b *bytes.Buffer, u rune) {
	b.WriteString(`\u`)
	b.WriteByte(hexLower[u>>12&15])
	b.WriteByte(hexLower[u>>8&15])
	b.WriteByte(hexLower[u>>4&15])
	b.WriteByte(hexLower[u&15])
}

// writeJSONString writes a string with the escapes of SPEC §10.1: `"` and `\` by a backslash;
// U+0008, U+000C, U+000A, U+000D, U+0009 as \b \f \n \r \t; other code points below U+0020, and
// U+007F, as \u00xx; code points above U+007F as \uxxxx in lower case, as a UTF-16 surrogate pair
// above U+FFFF; every other character as itself.
func writeJSONString(b *bytes.Buffer, s string) error {
	if !utf8.ValidString(s) {
		return errf(ErrMeta, "metadata strings must be valid UTF-8")
	}
	b.WriteByte('"')
	for _, r := range s {
		switch {
		case r == '"':
			b.WriteString(`\"`)
		case r == '\\':
			b.WriteString(`\\`)
		case r == '\b':
			b.WriteString(`\b`)
		case r == '\f':
			b.WriteString(`\f`)
		case r == '\n':
			b.WriteString(`\n`)
		case r == '\r':
			b.WriteString(`\r`)
		case r == '\t':
			b.WriteString(`\t`)
		case r < 0x20 || r == 0x7F:
			writeU(b, r)
		case r < 0x80:
			b.WriteByte(byte(r))
		case r <= 0xFFFF:
			writeU(b, r)
		default:
			r -= 0x10000
			writeU(b, 0xD800|(r>>10))
			writeU(b, 0xDC00|(r&0x3FF))
		}
	}
	b.WriteByte('"')
	return nil
}

// ParseMetadataJSON reads metadata given as JSON text, as SPEC §10.1 asks of every reader (and as
// gl1seq.repo.parse_metadata_json does). It refuses text that is not UTF-8 or starts with a
// byte-order mark; anything outside the JSON grammar of RFC 8259 (NaN, Infinity, comments,
// trailing commas, single quotes, leading zeros, raw control characters in strings, trailing
// data); a key repeated within one object; any number written with a fraction or an exponent
// (1.0, 1e2 and -0.0 are errors; -0 is the integer 0); and whatever the value rules refuse:
// integers outside [-(2^53 - 1), 2^53 - 1], unpaired surrogates, non-ASCII keys and nesting
// deeper than 32. The value is built from nil, bool, string, int64, []any and map[string]any.
func ParseMetadataJSON(text []byte) (any, error) {
	if bytes.HasPrefix(text, []byte{0xEF, 0xBB, 0xBF}) {
		return nil, errf(ErrMeta, "metadata text must not start with a byte-order mark")
	}
	if !utf8.Valid(text) {
		return nil, errf(ErrMeta, "metadata text is not UTF-8")
	}
	p := &jsonParser{s: text}
	p.ws()
	v, err := p.value(0)
	if err != nil {
		return nil, err
	}
	p.ws()
	if p.i != len(p.s) {
		return nil, p.fail("trailing data after the JSON value")
	}
	return v, nil
}

type jsonParser struct {
	s []byte
	i int
}

func (p *jsonParser) fail(msg string) error { return errf(ErrMeta, "%s at byte %d", msg, p.i) }

func (p *jsonParser) ws() {
	for p.i < len(p.s) {
		switch p.s[p.i] {
		case ' ', '\t', '\n', '\r':
			p.i++
		default:
			return
		}
	}
}

func (p *jsonParser) value(depth int) (any, error) {
	if p.i >= len(p.s) {
		return nil, p.fail("unexpected end of JSON")
	}
	if c := p.s[p.i]; (c == '{' || c == '[') && depth >= MaxJSONDepth {
		return nil, p.fail("arrays and objects nested deeper than 32")
	}
	switch c := p.s[p.i]; {
	case c == '{':
		return p.object(depth)
	case c == '[':
		return p.array(depth)
	case c == '"':
		return p.str()
	case c == 't':
		return true, p.literal("true")
	case c == 'f':
		return false, p.literal("false")
	case c == 'n':
		return nil, p.literal("null")
	case c == '-' || (c >= '0' && c <= '9'):
		return p.number()
	}
	return nil, p.fail("invalid JSON value")
}

func (p *jsonParser) literal(w string) error {
	if !bytes.HasPrefix(p.s[p.i:], []byte(w)) {
		return p.fail("invalid JSON literal")
	}
	p.i += len(w)
	return nil
}

func (p *jsonParser) object(depth int) (any, error) {
	p.i++ // '{'
	obj := map[string]any{}
	p.ws()
	if p.i < len(p.s) && p.s[p.i] == '}' {
		p.i++
		return obj, nil
	}
	for {
		p.ws()
		if p.i >= len(p.s) || p.s[p.i] != '"' {
			return nil, p.fail("expected an object key")
		}
		k, err := p.str()
		if err != nil {
			return nil, err
		}
		for j := 0; j < len(k); j++ {
			if k[j] >= 0x80 {
				return nil, p.fail("object keys must be ASCII strings")
			}
		}
		if _, dup := obj[k]; dup {
			return nil, p.fail("repeated object key " + strconv.Quote(k))
		}
		p.ws()
		if p.i >= len(p.s) || p.s[p.i] != ':' {
			return nil, p.fail("expected ':'")
		}
		p.i++
		p.ws()
		v, err := p.value(depth + 1)
		if err != nil {
			return nil, err
		}
		obj[k] = v
		p.ws()
		if p.i < len(p.s) && p.s[p.i] == ',' {
			p.i++
			continue
		}
		if p.i < len(p.s) && p.s[p.i] == '}' {
			p.i++
			return obj, nil
		}
		return nil, p.fail("expected ',' or '}'")
	}
}

func (p *jsonParser) array(depth int) (any, error) {
	p.i++ // '['
	arr := []any{}
	p.ws()
	if p.i < len(p.s) && p.s[p.i] == ']' {
		p.i++
		return arr, nil
	}
	for {
		p.ws()
		v, err := p.value(depth + 1)
		if err != nil {
			return nil, err
		}
		arr = append(arr, v)
		p.ws()
		if p.i < len(p.s) && p.s[p.i] == ',' {
			p.i++
			continue
		}
		if p.i < len(p.s) && p.s[p.i] == ']' {
			p.i++
			return arr, nil
		}
		return nil, p.fail("expected ',' or ']'")
	}
}

func (p *jsonParser) hex4() (rune, error) {
	if p.i+4 > len(p.s) {
		return 0, p.fail("truncated \\u escape")
	}
	v, err := strconv.ParseUint(string(p.s[p.i:p.i+4]), 16, 32)
	if err != nil {
		return 0, p.fail("bad \\u escape")
	}
	p.i += 4
	return rune(v), nil
}

func (p *jsonParser) str() (string, error) {
	p.i++ // opening quote
	var sb strings.Builder
	for {
		if p.i >= len(p.s) {
			return "", p.fail("unterminated string")
		}
		c := p.s[p.i]
		switch {
		case c == '"':
			p.i++
			return sb.String(), nil
		case c == '\\':
			if p.i+1 >= len(p.s) {
				return "", p.fail("unterminated escape")
			}
			e := p.s[p.i+1]
			p.i += 2
			switch e {
			case '"', '\\', '/':
				sb.WriteByte(e)
			case 'b':
				sb.WriteByte('\b')
			case 'f':
				sb.WriteByte('\f')
			case 'n':
				sb.WriteByte('\n')
			case 'r':
				sb.WriteByte('\r')
			case 't':
				sb.WriteByte('\t')
			case 'u':
				u, err := p.hex4()
				if err != nil {
					return "", err
				}
				switch {
				case u >= 0xDC00 && u <= 0xDFFF:
					return "", p.fail("unpaired low surrogate")
				case u >= 0xD800 && u <= 0xDBFF:
					if p.i+2 > len(p.s) || p.s[p.i] != '\\' || p.s[p.i+1] != 'u' {
						return "", p.fail("unpaired high surrogate")
					}
					p.i += 2
					lo, err := p.hex4()
					if err != nil {
						return "", err
					}
					if lo < 0xDC00 || lo > 0xDFFF {
						return "", p.fail("unpaired high surrogate")
					}
					sb.WriteRune(0x10000 + (u-0xD800)<<10 + (lo - 0xDC00))
				default:
					sb.WriteRune(u)
				}
			default:
				return "", p.fail("invalid escape")
			}
		case c < 0x20:
			return "", p.fail("control character in a string")
		case c < 0x80:
			sb.WriteByte(c)
			p.i++
		default: // a multi-byte character, whole: the text was checked to be UTF-8
			r, size := utf8.DecodeRune(p.s[p.i:])
			sb.WriteRune(r)
			p.i += size
		}
	}
}

func (p *jsonParser) number() (any, error) {
	start := p.i
	if p.s[p.i] == '-' {
		p.i++
	}
	switch {
	case p.i < len(p.s) && p.s[p.i] == '0':
		p.i++
	case p.i < len(p.s) && p.s[p.i] >= '1' && p.s[p.i] <= '9':
		for p.i < len(p.s) && p.s[p.i] >= '0' && p.s[p.i] <= '9' {
			p.i++
		}
	default:
		return nil, p.fail("invalid number")
	}
	end := p.i
	if p.i < len(p.s) && (p.s[p.i] == '.' || p.s[p.i] == 'e' || p.s[p.i] == 'E') {
		return nil, p.fail("a number that is not an integer")
	}
	n, err := parseIntegerText(string(p.s[start:end]))
	if err != nil {
		return nil, err
	}
	return n, nil
}

// parseIntegerText reads a JSON integer (optional '-', no leading zeros, no fraction or exponent)
// and checks the range of SPEC §10.1.
func parseIntegerText(s string) (int64, error) {
	if strings.ContainsAny(s, ".eE") {
		return 0, errf(ErrMeta, "a number that is not an integer")
	}
	n, ok := new(big.Int).SetString(s, 10)
	if !ok || s == "" || s[0] == '+' || (len(s) > 1 && s[0] == '0') || strings.HasPrefix(s, "-0") && len(s) > 2 {
		return 0, errf(ErrMeta, "bad integer %q", s)
	}
	if err := checkInt(n); err != nil {
		return 0, err
	}
	return n.Int64(), nil
}
