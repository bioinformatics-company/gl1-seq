//! A small JSON reader and writer (RFC 8259) for plans and reports. Numbers are kept as f64 and,
//! when they are integers that fit, as i64, so 64-bit counts and coordinates survive exactly.

use crate::util::{Error, Result};
use std::collections::BTreeMap;
use std::fmt::Write as _;

#[derive(Clone, Debug, PartialEq)]
pub enum J {
    Null,
    Bool(bool),
    Int(i64),
    Num(f64),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn obj() -> J {
        J::Obj(Vec::new())
    }

    /// Set a key (replacing an existing one, keeping insertion order otherwise).
    pub fn set<V: Into<J>>(&mut self, k: &str, v: V) -> &mut J {
        if let J::Obj(m) = self {
            let v = v.into();
            if let Some(e) = m.iter_mut().find(|e| e.0 == k) {
                e.1 = v;
            } else {
                m.push((k.to_string(), v));
            }
        }
        self
    }

    pub fn get(&self, k: &str) -> Option<&J> {
        match self {
            J::Obj(m) => m.iter().find(|e| e.0 == k).map(|e| &e.1),
            _ => None,
        }
    }

    pub fn req(&self, k: &str) -> Result<&J> {
        self.get(k).ok_or_else(|| Error::new(format!("the JSON object has no \"{}\"", k)))
    }

    pub fn as_i64(&self) -> Result<i64> {
        match self {
            J::Int(x) => Ok(*x),
            J::Num(x) if x.fract() == 0.0 && x.abs() < 9.0e15 => Ok(*x as i64),
            _ => Err(Error::new(format!("expected an integer, found {}", self.to_string()))),
        }
    }

    pub fn as_u64(&self) -> Result<u64> {
        let v = self.as_i64()?;
        if v < 0 {
            return Err(Error::new(format!("expected a non-negative integer, found {}", v)));
        }
        Ok(v as u64)
    }

    pub fn as_f64(&self) -> Result<f64> {
        match self {
            J::Int(x) => Ok(*x as f64),
            J::Num(x) => Ok(*x),
            _ => Err(Error::new(format!("expected a number, found {}", self.to_string()))),
        }
    }

    pub fn as_str(&self) -> Result<&str> {
        match self {
            J::Str(s) => Ok(s),
            _ => Err(Error::new(format!("expected a string, found {}", self.to_string()))),
        }
    }

    pub fn as_bool(&self) -> Result<bool> {
        match self {
            J::Bool(b) => Ok(*b),
            _ => Err(Error::new(format!("expected true or false, found {}", self.to_string()))),
        }
    }

    pub fn as_arr(&self) -> Result<&Vec<J>> {
        match self {
            J::Arr(a) => Ok(a),
            _ => Err(Error::new(format!("expected an array, found {}", self.to_string()))),
        }
    }

    pub fn as_obj(&self) -> Result<&Vec<(String, J)>> {
        match self {
            J::Obj(m) => Ok(m),
            _ => Err(Error::new("expected an object".to_string())),
        }
    }

    pub fn parse(s: &[u8]) -> Result<J> {
        let mut p = P { s, i: 0 };
        p.ws();
        let v = p.value(0)?;
        p.ws();
        if p.i != s.len() {
            return Err(p.err("trailing characters"));
        }
        Ok(v)
    }

    pub fn to_string(&self) -> String {
        let mut s = String::new();
        self.write(&mut s, None, 0);
        s
    }

    pub fn pretty(&self) -> String {
        let mut s = String::new();
        self.write(&mut s, Some(1), 0);
        s.push('\n');
        s
    }

    fn write(&self, out: &mut String, ind: Option<usize>, depth: usize) {
        match self {
            J::Null => out.push_str("null"),
            J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            J::Int(x) => {
                let _ = write!(out, "{}", x);
            }
            J::Num(x) => {
                if x.is_finite() {
                    if x.fract() == 0.0 && x.abs() < 1e15 {
                        let _ = write!(out, "{:.1}", x);
                    } else {
                        let _ = write!(out, "{}", x);
                    }
                } else {
                    out.push_str("null");
                }
            }
            J::Str(s) => quote(out, s),
            J::Arr(a) => {
                if a.is_empty() {
                    out.push_str("[]");
                    return;
                }
                let flat = a.iter().all(|x| !matches!(x, J::Arr(_) | J::Obj(_)));
                out.push('[');
                for (i, x) in a.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                        if flat && ind.is_some() {
                            out.push(' ');
                        }
                    }
                    if !flat {
                        nl(out, ind, depth + 1);
                    }
                    x.write(out, ind, depth + 1);
                }
                if !flat {
                    nl(out, ind, depth);
                }
                out.push(']');
            }
            J::Obj(m) => {
                if m.is_empty() {
                    out.push_str("{}");
                    return;
                }
                out.push('{');
                for (i, (k, v)) in m.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    nl(out, ind, depth + 1);
                    quote(out, k);
                    out.push(':');
                    if ind.is_some() {
                        out.push(' ');
                    }
                    v.write(out, ind, depth + 1);
                }
                nl(out, ind, depth);
                out.push('}');
            }
        }
    }
}

fn nl(out: &mut String, ind: Option<usize>, depth: usize) {
    if let Some(n) = ind {
        out.push('\n');
        for _ in 0..n * depth {
            out.push(' ');
        }
    }
}

fn quote(out: &mut String, s: &str) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

impl From<bool> for J {
    fn from(x: bool) -> J {
        J::Bool(x)
    }
}
impl From<i64> for J {
    fn from(x: i64) -> J {
        J::Int(x)
    }
}
impl From<u64> for J {
    fn from(x: u64) -> J {
        if x <= i64::MAX as u64 {
            J::Int(x as i64)
        } else {
            J::Num(x as f64)
        }
    }
}
impl From<usize> for J {
    fn from(x: usize) -> J {
        J::from(x as u64)
    }
}
impl From<u32> for J {
    fn from(x: u32) -> J {
        J::Int(x as i64)
    }
}
impl From<i32> for J {
    fn from(x: i32) -> J {
        J::Int(x as i64)
    }
}
impl From<f64> for J {
    fn from(x: f64) -> J {
        J::Num(x)
    }
}
impl From<&str> for J {
    fn from(x: &str) -> J {
        J::Str(x.to_string())
    }
}
impl From<String> for J {
    fn from(x: String) -> J {
        J::Str(x)
    }
}
impl<T: Into<J>> From<Vec<T>> for J {
    fn from(v: Vec<T>) -> J {
        J::Arr(v.into_iter().map(|x| x.into()).collect())
    }
}
impl From<BTreeMap<String, J>> for J {
    fn from(m: BTreeMap<String, J>) -> J {
        J::Obj(m.into_iter().collect())
    }
}

struct P<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> P<'a> {
    fn err(&self, what: &str) -> Error {
        Error::new(format!("JSON: {} at byte {}", what, self.i))
    }

    fn ws(&mut self) {
        while self.i < self.s.len() && matches!(self.s[self.i], b' ' | b'\t' | b'\n' | b'\r') {
            self.i += 1;
        }
    }

    fn value(&mut self, depth: usize) -> Result<J> {
        if depth > 200 {
            return Err(self.err("nesting too deep"));
        }
        if self.i >= self.s.len() {
            return Err(self.err("unexpected end"));
        }
        match self.s[self.i] {
            b'{' => {
                self.i += 1;
                let mut m = Vec::new();
                self.ws();
                if self.peek() == Some(b'}') {
                    self.i += 1;
                    return Ok(J::Obj(m));
                }
                loop {
                    self.ws();
                    let k = match self.value(depth + 1)? {
                        J::Str(s) => s,
                        _ => return Err(self.err("object key is not a string")),
                    };
                    self.ws();
                    if self.peek() != Some(b':') {
                        return Err(self.err("expected ':'"));
                    }
                    self.i += 1;
                    self.ws();
                    let v = self.value(depth + 1)?;
                    if m.iter().any(|e: &(String, J)| e.0 == k) {
                        return Err(self.err("duplicate key"));
                    }
                    m.push((k, v));
                    self.ws();
                    match self.peek() {
                        Some(b',') => self.i += 1,
                        Some(b'}') => {
                            self.i += 1;
                            return Ok(J::Obj(m));
                        }
                        _ => return Err(self.err("expected ',' or '}'")),
                    }
                }
            }
            b'[' => {
                self.i += 1;
                let mut a = Vec::new();
                self.ws();
                if self.peek() == Some(b']') {
                    self.i += 1;
                    return Ok(J::Arr(a));
                }
                loop {
                    self.ws();
                    a.push(self.value(depth + 1)?);
                    self.ws();
                    match self.peek() {
                        Some(b',') => self.i += 1,
                        Some(b']') => {
                            self.i += 1;
                            return Ok(J::Arr(a));
                        }
                        _ => return Err(self.err("expected ',' or ']'")),
                    }
                }
            }
            b'"' => {
                self.i += 1;
                let mut out = Vec::new();
                loop {
                    if self.i >= self.s.len() {
                        return Err(self.err("unterminated string"));
                    }
                    let c = self.s[self.i];
                    self.i += 1;
                    match c {
                        b'"' => break,
                        b'\\' => {
                            let e = *self.s.get(self.i).ok_or_else(|| self.err("bad escape"))?;
                            self.i += 1;
                            match e {
                                b'"' => out.push(b'"'),
                                b'\\' => out.push(b'\\'),
                                b'/' => out.push(b'/'),
                                b'b' => out.push(8),
                                b'f' => out.push(12),
                                b'n' => out.push(b'\n'),
                                b'r' => out.push(b'\r'),
                                b't' => out.push(b'\t'),
                                b'u' => {
                                    let cp = self.hex4()?;
                                    let ch = if (0xD800..0xDC00).contains(&cp) {
                                        if self.s.get(self.i) == Some(&b'\\') && self.s.get(self.i + 1) == Some(&b'u') {
                                            self.i += 2;
                                            let lo = self.hex4()?;
                                            let c = 0x10000 + ((cp - 0xD800) << 10) + (lo.wrapping_sub(0xDC00) & 0x3FF);
                                            char::from_u32(c).ok_or_else(|| self.err("bad surrogate"))?
                                        } else {
                                            return Err(self.err("lone surrogate"));
                                        }
                                    } else {
                                        char::from_u32(cp).ok_or_else(|| self.err("bad code point"))?
                                    };
                                    let mut b = [0u8; 4];
                                    out.extend_from_slice(ch.encode_utf8(&mut b).as_bytes());
                                }
                                _ => return Err(self.err("bad escape")),
                            }
                        }
                        c if c < 0x20 => return Err(self.err("control character in string")),
                        c => out.push(c),
                    }
                }
                String::from_utf8(out).map(J::Str).map_err(|_| self.err("invalid UTF-8"))
            }
            b't' => self.lit("true", J::Bool(true)),
            b'f' => self.lit("false", J::Bool(false)),
            b'n' => self.lit("null", J::Null),
            _ => self.number(),
        }
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    fn hex4(&mut self) -> Result<u32> {
        if self.i + 4 > self.s.len() {
            return Err(self.err("bad \\u escape"));
        }
        let t = std::str::from_utf8(&self.s[self.i..self.i + 4]).map_err(|_| self.err("bad \\u escape"))?;
        let v = u32::from_str_radix(t, 16).map_err(|_| self.err("bad \\u escape"))?;
        self.i += 4;
        Ok(v)
    }

    fn lit(&mut self, w: &str, v: J) -> Result<J> {
        if self.s[self.i..].starts_with(w.as_bytes()) {
            self.i += w.len();
            Ok(v)
        } else {
            Err(self.err("bad literal"))
        }
    }

    fn number(&mut self) -> Result<J> {
        let st = self.i;
        if self.peek() == Some(b'-') {
            self.i += 1;
        }
        let mut frac = false;
        while let Some(c) = self.peek() {
            match c {
                b'0'..=b'9' => self.i += 1,
                b'.' | b'e' | b'E' | b'+' | b'-' => {
                    frac = true;
                    self.i += 1
                }
                _ => break,
            }
        }
        let t = std::str::from_utf8(&self.s[st..self.i]).map_err(|_| self.err("bad number"))?;
        if t.is_empty() || t == "-" {
            return Err(self.err("unexpected character"));
        }
        if !frac {
            if let Ok(v) = t.parse::<i64>() {
                return Ok(J::Int(v));
            }
        }
        t.parse::<f64>().map(J::Num).map_err(|_| self.err("bad number"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let s: Vec<u8> = [&br#"{"a": [1, 2, -3, 4.5, 9007199254740993], "b": {"c": "x\"y"#[..], b"\\u00e9", br#"\n"}, "d": null, "e": true}"#].concat();
        let s = &s[..];
        let j = J::parse(s).unwrap();
        assert_eq!(j.get("a").unwrap().as_arr().unwrap()[4].as_i64().unwrap(), 9007199254740993);
        assert_eq!(j.get("b").unwrap().get("c").unwrap().as_str().unwrap(), "x\"y\u{e9}\n");
        let back = J::parse(j.to_string().as_bytes()).unwrap();
        assert_eq!(back, j);
        let back2 = J::parse(j.pretty().as_bytes()).unwrap();
        assert_eq!(back2, j);
    }

    #[test]
    fn rejects() {
        for s in [&b"{"[..], b"[1,]", b"{\"a\":1,\"a\":2}", b"01x", b"\"\x01\"", b"[1] 2"] {
            assert!(J::parse(s).is_err(), "{:?}", std::str::from_utf8(s));
        }
    }
}
