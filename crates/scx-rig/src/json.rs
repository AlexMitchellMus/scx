// Written for solidcorex. Apache-2.0.
//! The rig's traced calls as values: JSON text read into scx-import-sc's value tree (the tree
//! a body record is read from), and the reads the mappings make of it.

use scx_import_sc::{Object, Value};

/// How deep arrays and objects may nest.
const MAX_DEPTH: usize = 128;

static NULL: Value = Value::Null;

/// The value under `key` of the object `v`; null where `v` is not an object or has no such
/// key (as a missing parameter reads).
#[must_use]
pub fn get<'a>(v: &'a Value, key: &str) -> &'a Value {
    v.as_object().and_then(|o| o.get(key)).unwrap_or(&NULL)
}

/// The number `v`: a float, or an integer read as one (JSON does not mark which a writer
/// meant).
#[must_use]
pub fn num(v: &Value) -> Option<f64> {
    match v {
        Value::Float(x) => Some(*x),
        #[allow(clippy::cast_precision_loss)]
        Value::Unsigned(u) => Some(*u as f64),
        #[allow(clippy::cast_precision_loss)]
        Value::Negative(i) => Some(*i as f64),
        _ => None,
    }
}

/// The numbers of the array `v`.
#[must_use]
pub fn nums(v: &Value) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(num).collect()
}

/// The JSON text `text` as a value: a number with a fraction or an exponent is a float (read
/// correctly rounded), any other an integer; an object's keys are sorted.
///
/// # Errors
///
/// Where the text is not one JSON value, nests past 128 levels, repeats an object key or
/// writes a number that is not finite: the byte offset and what was wrong.
pub fn parse(text: &str) -> Result<Value, String> {
    let mut p = Parser {
        s: text.as_bytes(),
        at: 0,
    };
    let v = p.value(0)?;
    p.space();
    if p.at != p.s.len() {
        return Err(p.err("text after the value"));
    }
    Ok(v)
}

struct Parser<'a> {
    s: &'a [u8],
    at: usize,
}

impl Parser<'_> {
    fn err(&self, what: &str) -> String {
        format!("json at byte {}: {what}", self.at)
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.at).copied()
    }

    fn space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\n' | b'\r' | b'\t')) {
            self.at += 1;
        }
    }

    fn eat(&mut self, word: &[u8]) -> bool {
        if self.s.get(self.at..self.at + word.len()) == Some(word) {
            self.at += word.len();
            true
        } else {
            false
        }
    }

    fn value(&mut self, depth: usize) -> Result<Value, String> {
        if depth > MAX_DEPTH {
            return Err(self.err("nested too deep"));
        }
        self.space();
        match self.peek() {
            Some(b'{') => self.object(depth),
            Some(b'[') => {
                self.at += 1;
                let mut items = Vec::new();
                self.space();
                if self.eat(b"]") {
                    return Ok(Value::Array(items));
                }
                loop {
                    items.push(self.value(depth + 1)?);
                    self.space();
                    if self.eat(b"]") {
                        return Ok(Value::Array(items));
                    }
                    if !self.eat(b",") {
                        return Err(self.err("expected , or ]"));
                    }
                }
            }
            Some(b'"') => self.text().map(Value::Text),
            Some(b't') if self.eat(b"true") => Ok(Value::Bool(true)),
            Some(b'f') if self.eat(b"false") => Ok(Value::Bool(false)),
            Some(b'n') if self.eat(b"null") => Ok(Value::Null),
            Some(b'-' | b'0'..=b'9') => self.number(),
            _ => Err(self.err("expected a value")),
        }
    }

    fn object(&mut self, depth: usize) -> Result<Value, String> {
        self.at += 1;
        let mut entries: Vec<(String, Value)> = Vec::new();
        self.space();
        if !self.eat(b"}") {
            loop {
                self.space();
                if self.peek() != Some(b'"') {
                    return Err(self.err("expected a key"));
                }
                let k = self.text()?;
                self.space();
                if !self.eat(b":") {
                    return Err(self.err("expected :"));
                }
                let v = self.value(depth + 1)?;
                entries.push((k, v));
                self.space();
                if self.eat(b"}") {
                    break;
                }
                if !self.eat(b",") {
                    return Err(self.err("expected , or }"));
                }
            }
        }
        entries.sort_by(|a, b| a.0.cmp(&b.0));
        Object::new(entries)
            .map(Value::Object)
            .ok_or_else(|| self.err("a key repeated"))
    }

    fn text(&mut self) -> Result<String, String> {
        self.at += 1;
        let mut out = String::new();
        loop {
            let start = self.at;
            while !matches!(self.peek(), Some(b'"' | b'\\') | None) {
                self.at += 1;
            }
            let run = self.s.get(start..self.at).unwrap_or_default();
            out.push_str(core::str::from_utf8(run).map_err(|_| self.err("not UTF-8"))?);
            match self.peek() {
                Some(b'"') => {
                    self.at += 1;
                    return Ok(out);
                }
                Some(b'\\') => {
                    self.at += 1;
                    let c = self.peek().ok_or_else(|| self.err("unfinished escape"))?;
                    self.at += 1;
                    out.push(match c {
                        b'"' => '"',
                        b'\\' => '\\',
                        b'/' => '/',
                        b'b' => '\u{8}',
                        b'f' => '\u{c}',
                        b'n' => '\n',
                        b'r' => '\r',
                        b't' => '\t',
                        b'u' => self.unicode()?,
                        _ => return Err(self.err("unknown escape")),
                    });
                }
                _ => return Err(self.err("unfinished text")),
            }
        }
    }

    fn hex4(&mut self) -> Result<u32, String> {
        let h = self
            .s
            .get(self.at..self.at + 4)
            .and_then(|h| core::str::from_utf8(h).ok())
            .and_then(|h| u32::from_str_radix(h, 16).ok())
            .ok_or_else(|| self.err("bad \\u escape"))?;
        self.at += 4;
        Ok(h)
    }

    fn unicode(&mut self) -> Result<char, String> {
        let hi = self.hex4()?;
        let code = if (0xD800..0xDC00).contains(&hi) {
            if !self.eat(b"\\u") {
                return Err(self.err("lone surrogate"));
            }
            let lo = self.hex4()?;
            if !(0xDC00..0xE000).contains(&lo) {
                return Err(self.err("lone surrogate"));
            }
            0x10000 + ((hi - 0xD800) << 10) + (lo - 0xDC00)
        } else {
            hi
        };
        char::from_u32(code).ok_or_else(|| self.err("bad \\u escape"))
    }

    fn number(&mut self) -> Result<Value, String> {
        let start = self.at;
        while matches!(
            self.peek(),
            Some(b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9')
        ) {
            self.at += 1;
        }
        let t = self
            .s
            .get(start..self.at)
            .and_then(|t| core::str::from_utf8(t).ok())
            .ok_or_else(|| self.err("number"))?;
        if t.contains(['.', 'e', 'E']) {
            let x: f64 = t.parse().map_err(|_| self.err("bad number"))?;
            if !x.is_finite() {
                return Err(self.err("number not finite"));
            }
            return Ok(Value::Float(x));
        }
        if let Some(neg) = t.strip_prefix('-') {
            let i: i64 = t.parse().map_err(|_| self.err("bad integer"))?;
            return Ok(if neg.bytes().all(|b| b == b'0') {
                Value::Unsigned(0)
            } else {
                Value::Negative(i)
            });
        }
        t.parse()
            .map(Value::Unsigned)
            .map_err(|_| self.err("bad integer"))
    }
}

/// The value under `key` of the object `v`, if it has one.
#[must_use]
pub fn field<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    v.as_object().and_then(|o| o.get(key))
}
