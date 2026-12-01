// Written for solidcorex. Apache-2.0.
//! The pin's body records, as scx-import-sc's value tree (86 IS4; 80 QK13).
//!
//! A record the pin read from JSON is mapped to the tree `scx_import_sc::decode_value` makes
//! of the pin's `SCBREP05` bytes, here directly and without the pin: the pin's value writer
//! (tag 5 for a float, 4 for an unsigned integer, 3 for a negative one, objects with their
//! keys in order) is a serialiser, so what it fixes is which integer or float a JSON number
//! is, and which values the decoder then refuses. The pin's writer is the recorder package's
//! oracle (`scx-pin-record`'s `tests/tree.rs`): on every record of the corpus the two give the
//! same tree. Included by the tests and by the `open_count` example.

use scx_import_sc::{Object, Value};

/// The largest float the decoder takes (`scx_import_sc`'s `MAX_FLOAT`, 1e12).
const MAX_FLOAT: f64 = 1e12;

/// The deepest nesting the pin's writer takes.
const MAX_DEPTH: usize = 48;

/// `j` as scx's tree, or why it is not one (a number the decoder refuses, nesting too deep, or
/// keys not in order).
pub fn tree(j: &serde_json::Value) -> Result<Value, String> {
    go(j, 0)
}

fn go(j: &serde_json::Value, depth: usize) -> Result<Value, String> {
    if depth > MAX_DEPTH {
        return Err("encoding budget".to_owned());
    }
    Ok(match j {
        serde_json::Value::Null => Value::Null,
        serde_json::Value::Bool(b) => Value::Bool(*b),
        serde_json::Value::Number(n) => {
            if n.is_f64() {
                let f = n.as_f64().ok_or("number")?;
                if !f.is_finite() || f.abs() > MAX_FLOAT {
                    return Err(format!("decode: float {f} out of range"));
                }
                Value::Float(f)
            } else if let Some(u) = n.as_u64() {
                Value::Unsigned(u)
            } else {
                Value::Negative(n.as_i64().ok_or("integer")?)
            }
        }
        serde_json::Value::String(s) => Value::Text(s.clone()),
        serde_json::Value::Array(a) => Value::Array(
            a.iter()
                .map(|v| go(v, depth + 1))
                .collect::<Result<_, _>>()?,
        ),
        serde_json::Value::Object(m) => {
            let mut entries = m
                .iter()
                .map(|(k, v)| Ok((k.clone(), go(v, depth + 1)?)))
                .collect::<Result<Vec<_>, String>>()?;
            entries.sort_by(|a, b| a.0.cmp(&b.0));
            Value::Object(Object::new(entries).ok_or("decode: object keys not in order")?)
        }
    })
}
