// Written for solidcorex. Apache-2.0.
//! The pin's body records, as scx-import-sc's value tree (86 IS4).
//!
//! A record the pin read from JSON is written with the pin's own `SCBREP05` value writer and
//! read back by `scx_import_sc::decode_value`, so the tree scx maps is what scx's decoder makes
//! of the pin's bytes. The difftest has no decoder of its own. Included by the tests and by the
//! `open_count` example.

use scx_import_sc::{Limits, MAGIC, Value, decode_value};

/// `j` as scx's tree, or why the pin's writer or scx's decoder refused it.
pub fn tree(j: &serde_json::Value) -> Result<Value, String> {
    let mut bytes = MAGIC.to_vec();
    solidcore_record::native::write_value(j, &mut bytes)
        .map_err(|e| format!("pin write: {e:?}"))?;
    decode_value(&bytes, &Limits::FORMAT).map_err(|e| format!("decode: {e}"))
}
