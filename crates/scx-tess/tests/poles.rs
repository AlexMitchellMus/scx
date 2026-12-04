// Written for solidcorex. Apache-2.0.
//! Rounds that close to a point at one end or both: a net face whose row of points there is
//! one point in space and a whole line in its `uv`. A triangle from that point to two samples
//! of one straight rail has an area in `uv` and none in space.

#![allow(clippy::unwrap_used)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_record::{Limits, read_text};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::mesh as oracle;

/// Chords as shares of the body's diagonal, near together: at which of them a triangle along a
/// rail is laid and passes by its rounding is chance.
fn shares() -> impl Iterator<Item = f64> {
    core::iter::successors(Some(0.02), |s| Some(s * 0.965)).take(150)
}

fn read(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

/// `body` meshes at every chord of [`shares`] with no violation (closed, manifold, no triangle
/// without area, no fold), and its volume is the body's within the chord.
fn meshes(name: &str, body: &Brep, exact: f64) {
    let b = body.bounding_box().unwrap();
    let size = (b.max() - b.min()).length();
    for share in shares() {
        let chord = share * size;
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "{name} at {share}: {bad:?}");
        let gap = oracle::volume_gap(&m, exact, oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "{name} at {share}: {gap:?}");
    }
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Two rounds of a block that close at their first row, at one corner of it: a law's radius
/// from 0 to 2 (scx-blend's `rounds_that_all_run_to_zero_at_a_vertex_meet_there`).
#[test]
fn rounds_closed_at_their_first_row_have_no_triangle_along_a_rail() {
    let body = read(include_str!("data/rounds_close_to_a_corner.txt"));
    meshes("first row", &body, volume_of(&body));
}

#[test]
fn a_round_closed_at_its_last_row_has_no_triangle_along_a_rail() {
    let body = read(include_str!("data/round_closed_at_its_last_row.txt"));
    meshes("last row", &body, volume_of(&body));
}

/// Its rails are curved, so no three of their points are on one line.
#[test]
fn a_round_closed_at_both_ends_has_no_triangle_without_area() {
    let body = read(include_str!("data/round_closed_at_both_ends.txt"));
    meshes("both ends", &body, volume_of(&body));
}
