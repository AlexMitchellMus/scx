// Written for solidcorex. Apache-2.0.
//! Stitching's result relations (research 74 MR1, docs/02-testing.md §5): a body's faces as
//! separate sheets, stitched, are the body, on the stock solids moved, mirrored and scaled
//! (`orient.rs` and `perturbed.rs` take them at the origin). A mirror reverses every
//! surface's natural normal and every edge's radial order, so an orientation read from the
//! surface rather than the loops shows here. The wide sweep (`wide_*`, ignored; CI's slow
//! tier) adds the far map.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_stitch::{Want, stitch};
use scx_testkit::relations::{self as rel, Known, Map, Sweep};

fn stitched(sheets: &[Brep]) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let refs: Vec<&Brep> = sheets.iter().collect();
    stitch(&refs, Want::Solid, &mut cx)
        .map(|s| s.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// Known failures of the relation, each with its cause and the row proposed to fix it
/// (research 74 MR1).
const KNOWN: &[Known] = &[];

fn run(maps: &[Map], sweep: &mut Sweep) {
    for (name, body) in rel::shapes(&Document::default()).unwrap() {
        for m in maps {
            let label = format!("{name} {}", m.name);
            sweep.case(KNOWN, &label, || match rel::moved(&body, m) {
                Ok(b) => rel::split_then_stitch(&b, stitched),
                Err(e) => rel::Outcome::Broken(e),
            });
        }
    }
}

#[test]
fn a_moved_body_split_into_sheets_stitches_back() {
    let mut sweep = Sweep::default();
    let mut maps = vec![Map::IDENTITY];
    maps.extend(rel::maps());
    run(&maps, &mut sweep);
    let report = sweep.report("split then stitch");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
#[ignore = "wide sweep (MR1): CI's slow tier"]
fn wide_a_far_body_split_into_sheets_stitches_back() {
    let mut sweep = Sweep::default();
    run(&[rel::far()], &mut sweep);
    let report = sweep.report("split then stitch, far");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}
