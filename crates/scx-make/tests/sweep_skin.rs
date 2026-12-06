// Written for solidcorex. Apache-2.0.
//! `sweep` by rails or along a helix (PF1044, module `sweep::skin`): the walls the loft
//! through the profile placed at the stations, as the pin's `sweep_controlled` skins them,
//! judged against closed forms.
//!
//! - one straight rail diverging from the path scales a square as `(d_0 + s x) / d_0`, so
//!   the volume is the frustum's `A L (1 + k + k^2) / 3` (the pin's
//!   `a_diverging_rail_scales_as_its_distance`, `controlled_sweep.rs`), its faces a cap at
//!   each end and a wall per profile line;
//! - a rail that only stretches the profile across makes a circle an ellipse of semi-axes
//!   `1` and `s(x)`, the area linear, the volume `pi L (1 + k) / 2`; each circle is cut in
//!   halves, so its wall is two faces;
//! - a disc, and a square with a round hole, along a helix: their centroid stays on the path
//!   and the section is square to it, so the volume is the area times the helix's length
//!   (Pappus); the skin is the pin's (sampled between the stations), so the volume is held
//!   to `1e-9` relative (the pin's own skin of the disc is `2.5e-10` off);
//! - a profile reaching the helix's centre of curvature is refused `TightArc`, and a helix
//!   in a path with a corner is still `HelixPiece`.
//!
//! The pin's other `controlled_sweep.rs` tests (scaled and twisted squares, the faces'
//! roles, axial twists, corner and closed refusals, SolidCraft's limits) are shape laws
//! along lines, built by the procedural walls (`sweep_along.rs`, `sweep_laws.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::{
    MakeError, Path, PathFrame, Piece, Rail, RailFit, Rails, Refusal, Shape, Unsupported, Wall,
    sweep,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

const L: f64 = 10.0;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

fn square(h: f64) -> Vec<Segment> {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let c = [q(-h, -h), q(h, -h), q(h, h), q(-h, h)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn up(len: f64) -> Path {
    path(&[Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(0.0, 0.0, len),
    }])
}

fn base() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

fn railed(from: Point3, to: Point3, fit: RailFit) -> PathFrame {
    PathFrame::Railed {
        rails: Rails::One(Rail::Line { from, to }),
        fit,
    }
}

/// A helix of radius `a` about z through the origin, rising `b` per radian, `angle` long,
/// from `(a, 0, 0)`, and the frame square to it there.
fn helix(a: f64, b: f64, angle: f64) -> (Path, Frame) {
    let h = path(&[Piece::Helix {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(a, 0.0, 0.0),
        angle,
        rise: b,
    }]);
    let plane = Frame::new(p(a, 0.0, 0.0), Vec3::new(0.0, a, b), Vec3::X).unwrap();
    (h, plane)
}

/// Every edge between two faces, the BR8 oracle silent and the kernel's contract kept. (A
/// hole's walls are the cut tool's faces, used against their surfaces' sense, so neither the
/// fins' senses nor the surfaces' fronts are compared here: the contract judges them.)
fn assert_closed(b: &Brep) {
    for e in b.edges() {
        assert_eq!(e.fins().count(), 2, "{:?}", e.id());
    }
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let (settings, mut scratch, stop, d) = (Settings::new(), Scratch::new(), Stop::new(), doc());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_rel(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want} ({:e} relative)",
        (got - want).abs() / want.abs()
    );
}

const SKIN: Option<Basis> = Some(Basis::Sampled {
    owed: Owed::PathSkin,
});

/// The pin's `a_diverging_rail_scales_as_its_distance`: a square of side 2 along 10 up z,
/// one straight rail from `(4, 0, 0)` at slope `0.1`: the frustum of end scale `5 / 4`. The
/// sections vary linearly along a straight path, which the skin reproduces.
#[test]
fn a_diverging_rail_scales_as_its_distance() {
    let (d0, slope) = (4.0, 0.1);
    let frame = railed(p(d0, 0.0, 0.0), p(d0 + slope * L, 0.0, L), RailFit::Scale);
    let r = region(square(1.0), Vec::new());
    let made = sweep(&r, &base(), &up(L), &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_closed(&made.body);
    let k = (d0 + slope * L) / d0;
    let want = 4.0 * L * (1.0 + k + k * k) / 3.0;
    assert_rel(measure(&made.body).volume, want, 1e-9, "frustum");
    // a cap at each end and a wall per profile line, the skin owing its bound between
    // the stations
    let f = &made.faces;
    assert_eq!(f.basis, SKIN);
    assert!(f.start.is_some() && f.end.is_some());
    assert_eq!(f.walls.len(), 1);
    assert_eq!(f.walls[0].len(), 1);
    assert_eq!(f.walls[0][0].len(), 4);
    assert!(f.walls[0][0].iter().all(|w| matches!(w, Wall::Face(_))));
    assert_eq!(made.body.faces().count(), 6);
}

/// A unit circle stretched only across by a rail at slope `0.1` from `(4, 0, 0)`: an
/// ellipse of semi-axes `1` (along y) and `s(x) = 1 + 0.1 z / 4` (along the rail), its area
/// `pi s` linear in z, the volume `pi L (1 + k) / 2`. The circle's wall is its two halves.
#[test]
fn a_stretching_rail_makes_a_circle_an_ellipse() {
    let frame = railed(p(4.0, 0.0, 0.0), p(5.0, 0.0, L), RailFit::Stretch);
    let disc = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(
        &disc,
        &base(),
        &up(L),
        &frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let k = 1.25;
    assert_rel(
        measure(&made.body).volume,
        PI * L * (1.0 + k) / 2.0,
        1e-9,
        "elliptic frustum",
    );
    assert_eq!(made.faces.basis, SKIN);
    assert!(matches!(made.faces.walls[0][0][0], Wall::Split { .. }));
}

/// A disc of radius 1 along one and a half turns of a helix of radius 10 rising `5 / 2 pi`
/// per radian: the volume is `pi` times the helix's length `angle sqrt(a^2 + b^2)`.
#[test]
fn a_disc_along_a_helix_has_pappus_s_volume() {
    let (a, b, angle) = (10.0, 5.0 / TAU, 1.5 * TAU);
    let (h, plane) = helix(a, b, angle);
    let disc = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(
        &disc,
        &plane,
        &h,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let length = angle * fmath::hypot(a, b);
    assert_rel(
        measure(&made.body).volume,
        PI * length,
        1e-9,
        "helical tube",
    );
    assert_eq!(made.faces.basis, SKIN);
}

/// A square of half-width 2 with a round hole of radius 1, twisted a quarter turn along
/// half a turn of the helix: the hole's tube is cut from the square's, the volume
/// `(16 - pi)` times the helix's length; every wall traced through the cut.
#[test]
fn a_square_with_a_hole_along_a_helix_keeps_its_hole() {
    let (a, b, angle) = (10.0, 1.0, PI);
    let (h, plane) = helix(a, b, angle);
    let hole = vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Reversed)];
    let r = region(square(2.0), vec![hole]);
    let twisted = PathFrame::Shaped(Shape {
        twist: PI / 2.0,
        ..Shape::PLAIN
    });
    let made = sweep(&r, &plane, &h, &twisted, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_closed(&made.body);
    let length = angle * fmath::hypot(a, b);
    assert_rel(
        measure(&made.body).volume,
        (16.0 - PI) * length,
        1e-9,
        "holed helical sweep",
    );
    let f = &made.faces;
    assert_eq!(f.walls[0].len(), 2);
    let ids: Vec<_> = made.body.faces().map(scx_brep::Face::id).collect();
    for w in f.walls[0].iter().flatten() {
        let Wall::Face(id) = *w else { panic!("{w:?}") };
        assert!(ids.contains(&id), "{id:?}");
    }
    assert!(ids.contains(&f.start.unwrap()) && ids.contains(&f.end.unwrap()));
}

/// A square reaching past a tight helix's centre of curvature (radius 2 rising 1 per
/// radian: `(4 + 1) / 2 = 2.5`) is refused by name; a helix after a corner is not skinned.
#[test]
fn a_tight_helix_and_a_cornered_one_are_refused() {
    let (h, plane) = helix(2.0, 1.0, PI);
    let r = region(square(2.0), Vec::new());
    let e = sweep(
        &r,
        &plane,
        &h,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::TightArc { piece: 0, radius, .. })
                if (radius - 2.5).abs() < 1e-12
        ),
        "{e:?}"
    );
    // a line down to the helix's start meeting it at a corner
    let cornered = path(&[
        Piece::Line {
            from: p(2.0, 0.0, -5.0),
            to: p(2.0, 0.0, 0.0),
        },
        Piece::Helix {
            centre: p(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start: p(2.0, 0.0, 0.0),
            angle: PI,
            rise: 1.0,
        },
    ]);
    let plane = Frame::new(p(2.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let small = region(square(0.5), Vec::new());
    let e = sweep(
        &small,
        &plane,
        &cornered,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Unsupported(Unsupported::HelixPiece { piece: 1 })
    );
}
