// Written for solidcorex. Apache-2.0.
//! STEP's result relations (research 74 MR1, docs/02-testing.md §5): a body written and read
//! back is the body, judged by measure, counts and the checker within the bodies' recorded
//! accuracy (`write.rs`'s round trips take bodies at the origin, to a fixed `1e-7`). Here
//! the stock solids and a Boolean's result are moved, mirrored and scaled first; a mirror
//! reverses every surface's natural normal, which the file's `same_sense` must carry. The
//! wide sweep (`wide_*`, ignored; CI's slow tier) adds the far map.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_testkit::relations::{self as rel, Known, Map, Sweep};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `body` written to a STEP file and read back.
fn exchanged(body: &Brep) -> Result<Brep, String> {
    let w = run(|cx| {
        write_bodies(
            "part",
            &[Body { name: "b", body }],
            &WriteOptions::default(),
            cx,
        )
    })
    .map_err(|e| format!("write: {e:?}"))?;
    let ex = parse(&w.text)
        .map_err(|e| format!("parse: {e:?}"))?
        .exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).map_err(|e| format!("{e:?}"))?;
    if !imp.unbuilt.is_empty() {
        return Err(format!("unbuilt: {:?}", imp.unbuilt));
    }
    match imp.built.as_slice() {
        [one] => Ok(one.body.clone()),
        more => Err(format!("{} bodies built", more.len())),
    }
}

/// The stock solids, and a block less a cylinder and a sphere (a Boolean's recorded edges).
fn bodies() -> Vec<(&'static str, Brep)> {
    let mut v = rel::shapes(&Document::default()).unwrap();
    let op = |a: &Brep, b: &Brep| {
        run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let cut = op(&v[0].1, &v[1].1);
    v.push(("block less cylinder", cut.clone()));
    v.push(("and a sphere", op(&cut, &v[3].1)));
    v
}

/// Known failures of the relation, each with its cause and the row proposed to fix it
/// (research 74 MR1).
const KNOWN: &[Known] = &[Known {
    case: "sphere far",
    cause: "a sphere a million millimetres out, written and read: the reader's pcurve for \
            the seam crosses a pole (`Pcurve { cause: CrossesPole }`), as the offset's does \
            on the same sphere (scx-offset's relations)",
    row: "MR1c",
}];

fn trips(maps: &[Map], sweep: &mut Sweep) {
    for (name, body) in bodies() {
        for m in maps {
            let label = format!("{name} {}", m.name);
            sweep.case(KNOWN, &label, || match rel::moved(&body, m) {
                Ok(b) => rel::round_trip(&b, exchanged),
                Err(e) => rel::Outcome::Broken(e),
            });
        }
    }
}

#[test]
fn a_moved_body_written_and_read_is_itself() {
    let mut sweep = Sweep::default();
    let mut maps = vec![Map::IDENTITY];
    maps.extend(rel::maps());
    trips(&maps, &mut sweep);
    let report = sweep.report("STEP round trip");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
#[ignore = "wide sweep (MR1): CI's slow tier"]
fn wide_a_far_body_written_and_read_is_itself() {
    let mut sweep = Sweep::default();
    trips(&[rel::far()], &mut sweep);
    let report = sweep.report("STEP round trip, far");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}
