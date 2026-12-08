// Written for solidcorex. Apache-2.0.
//! `wedge` (PF2085, the pin's `make_wedge`, PR #27239): the pin's `wedge.rs` tests in scx's
//! idiom. A wedge is a prismatoid, so its volume is the closed form
//! `dy / 6 (A0 + 4 Am + A1)` with the end and mid sections `A0 = dx dz`, `A1 = wx wz` and
//! `Am = (dx + wx) (dz + wz) / 4`, for the top's spans `wx` and `wz`. Each body is also held
//! to the prism of the same polygon (`extrude`), and passes the contract and the Full check.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_make::{Dimension, MakeError, Refusal, Span, extrude, wedge};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::Z, Vec3::X).unwrap()
}

fn make(o: [f64; 3], dims: [f64; 3], x: [f64; 2], z: [f64; 2]) -> Result<Brep, MakeError> {
    wedge(
        &at(o),
        dims.map(mm),
        x.map(mm),
        z.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map(|m| m.body)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The contract and scx's own Full check, with no findings.
fn clean(b: &Brep) {
    let doc = Document::default();
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

/// The wedge's volume by the prismatoid formula, for the box `dims` and the spans `wx`, `wz`.
fn prismatoid_volume(dims: [f64; 3], wx: f64, wz: f64) -> f64 {
    let [dx, dy, dz] = dims;
    dy / 6.0 * (dx * dz + (dx + wx) * (dz + wz) + wx * wz)
}

/// The counter-clockwise prism of the polygon `pts` in xy from z = 0 to `h`.
fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
    let d = Document::default();
    let n = pts.len();
    let segs = (0..n)
        .map(|i| Segment::line(Point2::from(pts[i]), Point2::from(pts[(i + 1) % n])))
        .collect();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    extrude(
        &r,
        &at([0.0; 3]),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn assert_wedge(b: &Brep, dims: [f64; 3], wx: f64, wz: f64, want: [usize; 3]) {
    let truth = prismatoid_volume(dims, wx, wz);
    let v = volume(b);
    assert!(rel(v, truth) < 1e-9, "volume {v}, closed form {truth}");
    assert_eq!(counts(b), want);
    clean(b);
}

#[test]
fn a_general_wedge_has_the_prismatoid_volume_and_six_faces() {
    // dy 20; the top 20 wide in x, 9 in z, at x 10..30 and z 3..12
    let dims = [40.0, 20.0, 15.0];
    let b = make([0.0; 3], dims, [10.0, 30.0], [3.0, 12.0]).unwrap();
    assert_wedge(&b, dims, 20.0, 9.0, [6, 12, 8]);
}

#[test]
fn a_wedge_collapsed_in_x_is_five_faces_nine_edges_six_vertices() {
    let dims = [40.0, 20.0, 15.0];
    let b = make([0.0; 3], dims, [0.0, 0.0], [3.0, 12.0]).unwrap();
    assert_wedge(&b, dims, 0.0, 9.0, [5, 9, 6]);
}

#[test]
fn a_wedge_collapsed_in_z_is_five_faces_nine_edges_six_vertices() {
    let dims = [40.0, 20.0, 15.0];
    let b = make([0.0; 3], dims, [10.0, 30.0], [5.0, 5.0]).unwrap();
    assert_wedge(&b, dims, 20.0, 0.0, [5, 9, 6]);
}

/// A top flared past the box on every side is still the prismatoid (not in the pin's tests:
/// its doc names the flare).
#[test]
fn a_flared_wedge_has_the_prismatoid_volume() {
    let dims = [40.0, 20.0, 15.0];
    let b = make([0.0; 3], dims, [-5.0, 50.0], [-2.0, 20.0]).unwrap();
    assert_wedge(&b, dims, 55.0, 22.0, [6, 12, 8]);
}

#[test]
fn a_wedge_is_placed_from_its_origin() {
    let dims = [40.0, 20.0, 15.0];
    let here = make([0.0; 3], dims, [10.0, 30.0], [3.0, 12.0]).unwrap();
    let moved = make([5.0, -2.0, 7.0], dims, [10.0, 30.0], [3.0, 12.0]).unwrap();
    assert!(rel(volume(&here), volume(&moved)) < 1e-12);
    assert_eq!(counts(&moved), counts(&here));
    let lowest = moved
        .vertices()
        .map(scx_brep::Vertex::point)
        .fold([f64::INFINITY; 3], |m, p| {
            [m[0].min(p.x), m[1].min(p.y), m[2].min(p.z)]
        });
    assert_eq!(lowest, [5.0, -2.0, 7.0]);
    clean(&moved);
}

/// The right triangle 40 by 20 extruded 15 is the wedge with its top collapsed to the edge at
/// x 0, y 20: same volume and counts.
#[test]
fn the_triangle_prism_is_the_wedge_collapsed_in_x() {
    let w = make([0.0; 3], [40.0, 20.0, 15.0], [0.0, 0.0], [0.0, 15.0]).unwrap();
    let old = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 15.0);
    assert!(rel(volume(&w), volume(&old)) < 1e-9);
    assert!(rel(volume(&w), 0.5 * 40.0 * 20.0 * 15.0) < 1e-9);
    assert_eq!(counts(&w), counts(&old));
    clean(&w);
}

/// The trapezoid with its top 20 wide at x 10..30, extruded 15: the wedge with its z range whole.
#[test]
fn the_trapezoid_prism_is_the_wedge_whole_in_z() {
    let w = make([0.0; 3], [40.0, 20.0, 15.0], [10.0, 30.0], [0.0, 15.0]).unwrap();
    let old = prism(&[[0.0, 0.0], [40.0, 0.0], [30.0, 20.0], [10.0, 20.0]], 15.0);
    assert!(rel(volume(&w), volume(&old)) < 1e-9);
    assert_eq!(counts(&w), counts(&old));
    clean(&w);
}

/// The trapezoid (0, 0), (200, 0), (100, 100), (0, 100) extruded 100: the wedge 200 by 100 by
/// 100 with its top at x 0..100.
#[test]
fn the_slanted_block_is_the_wedge_with_its_top_at_x_0_to_100() {
    let w = make([0.0; 3], [200.0, 100.0, 100.0], [0.0, 100.0], [0.0, 100.0]).unwrap();
    let old = prism(
        &[[0.0, 0.0], [200.0, 0.0], [100.0, 100.0], [0.0, 100.0]],
        100.0,
    );
    assert!(rel(volume(&w), volume(&old)) < 1e-9);
    assert_eq!(counts(&w), counts(&old));
    clean(&w);
}

#[test]
fn a_degenerate_wedge_is_refused() {
    let size = |r: Result<Brep, MakeError>, d: Dimension| match r {
        Err(MakeError::Refused(Refusal::Size { dimension, .. })) => assert_eq!(dimension, d),
        other => panic!("wanted a size refusal of {d:?}, got {other:?}"),
    };
    size(
        make([0.0; 3], [0.0, 20.0, 15.0], [10.0, 30.0], [3.0, 12.0]),
        Dimension::X,
    );
    size(
        make([0.0; 3], [40.0, -1.0, 15.0], [10.0, 30.0], [3.0, 12.0]),
        Dimension::Y,
    );
    size(
        make([0.0; 3], [40.0, 20.0, 0.0], [10.0, 30.0], [3.0, 12.0]),
        Dimension::Z,
    );
    size(
        make([0.0; 3], [f64::NAN, 20.0, 15.0], [10.0, 30.0], [3.0, 12.0]),
        Dimension::X,
    );
    let ok = [40.0, 20.0, 15.0];
    let top: [([f64; 2], [f64; 2]); 5] = [
        ([30.0, 10.0], [3.0, 12.0]),
        ([10.0, 30.0], [12.0, 3.0]),
        ([5.0, 5.0], [5.0, 5.0]),
        ([10.0, f64::INFINITY], [3.0, 12.0]),
        // narrower than the resolution without being collapsed (not a pin case: the pin
        // builds a top edge that short)
        ([10.0, 10.0 + 1e-9], [3.0, 12.0]),
    ];
    for (i, (x, z)) in top.into_iter().enumerate() {
        let r = make([0.0; 3], ok, x, z);
        assert!(
            matches!(r, Err(MakeError::Refused(Refusal::WedgeTop { .. }))),
            "case {i}: {r:?}"
        );
        assert_eq!(r.unwrap_err().name(), "wedge_top");
    }
    assert!(make([0.0; 3], ok, [10.0, 30.0], [3.0, 12.0]).is_ok());
}

/// The faces by role: the top's normal is +y, the base's -y; a collapsed span has no top.
#[test]
fn the_faces_are_named_by_role() {
    let doc = Document::default();
    let m = wedge(
        &at([0.0; 3]),
        [mm(40.0), mm(20.0), mm(15.0)],
        [mm(10.0), mm(30.0)],
        [mm(3.0), mm(12.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let mut all = vec![m.faces.base, m.faces.top.unwrap()];
    all.extend(m.faces.sides);
    all.sort_unstable();
    all.dedup();
    assert_eq!(all.len(), 6);
    let collapsed = wedge(
        &at([0.0; 3]),
        [mm(40.0), mm(20.0), mm(15.0)],
        [mm(0.0), mm(0.0)],
        [mm(3.0), mm(12.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(collapsed.faces.top, None);
}
