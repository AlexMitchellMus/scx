// Written for solidcorex. Apache-2.0.
//! The Boolean entries, captured as `booleans` cases (see the crate docs).

use crate::{out_dir, skip, snap, write_case};
use real_ops::boolean::BooleanOp;
use real_ops::{Body, Contract, Result};
use serde_json::{Value, json};

fn op_word(op: BooleanOp) -> &'static str {
    match op {
        BooleanOp::Union => "union",
        BooleanOp::Subtract => "subtract",
        BooleanOp::Intersect => "intersect",
    }
}

/// The case for a call on `bodies`, or why it has none.
fn case(
    op: &str,
    params: Value,
    bodies: &[&Body],
    contract: Contract,
) -> std::result::Result<(), String> {
    if out_dir().is_none() {
        return Ok(());
    }
    if contract != Contract::default() {
        return Err(format!("contract {contract:?}"));
    }
    let snaps = bodies
        .iter()
        .map(|b| snap(b))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let records: Vec<&Value> = snaps.iter().map(|s| &s.record).collect();
    write_case("booleans", op, params, &records);
    Ok(())
}

fn capture(op: &str, params: Value, bodies: &[&Body], contract: Contract) {
    if let Err(why) = case(op, params, bodies, contract) {
        skip(op, &why);
    }
}

/// The pin's `boolean`, captured.
pub fn boolean(a: Body, b: Body, op: BooleanOp) -> Result<Option<Body>> {
    capture(
        "boolean",
        json!({ "op": op_word(op) }),
        &[&a, &b],
        Contract::default(),
    );
    real_ops::boolean::boolean(a, b, op)
}

/// The pin's `boolean_with`, captured.
pub fn boolean_with(a: Body, b: Body, op: BooleanOp, contract: Contract) -> Result<Option<Body>> {
    capture("boolean", json!({ "op": op_word(op) }), &[&a, &b], contract);
    real_ops::boolean::boolean_with(a, b, op, contract)
}

/// The pin's `union_all`, captured.
pub fn union_all(bodies: Vec<Body>) -> Result<Body> {
    let refs: Vec<&Body> = bodies.iter().collect();
    capture("union_all", json!({}), &refs, Contract::default());
    real_ops::boolean::union_all(bodies)
}

/// The pin's `union_all_with`, captured.
pub fn union_all_with(bodies: Vec<Body>, contract: Contract) -> Result<Body> {
    let refs: Vec<&Body> = bodies.iter().collect();
    capture("union_all", json!({}), &refs, contract);
    real_ops::boolean::union_all_with(bodies, contract)
}
