// Written for solidcorex. Apache-2.0.
//! A merged sphere's seam run on to its boundary (the pin's `complete_merged_face_seam`, the
//! sphere case): a block with a piece of a ball's lower half standing out of its side, and a
//! piece of the same ball's upper half, its seam on the far side, standing on it. The upper
//! piece's seam ends where the two met (on their shared parallel); the union runs it on down
//! the meridian to the lower piece's boundary, and the parallel's pieces inside go.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;
use std::f64::consts::PI;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

fn frame(o: [f64; 3], x: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x, 0.0, 0.0),
    )
    .unwrap()
}

/// The ball of radius 8 about (40, 8, 10), its poles on the upright, its seam on the side
/// `x` (+1 or -1) along x.
fn ball(x: f64) -> Brep {
    made::sphere(
        &frame([40.0, 8.0, 10.0], x),
        Length::from_mm(8.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let mm = Length::from_mm;
    made::block(
        &frame(o, 1.0),
        [mm(s[0]), mm(s[1]), mm(s[2])],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The sphere faces' edges one face uses twice.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
    {
        let mut e: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
        e.sort_unstable();
        out.extend(e.windows(2).filter_map(|w| match w {
            [a, b] if a == b => Some(*a),
            _ => None,
        }));
    }
    out
}

/// The block x < 41 (z 0 to 10) joined to the lower ball's piece between `z0` and 10 (its
/// seam, at -x, inside the block), then joined, in both orders, to the upper ball's piece
/// between 10 and `z1` (its seam at +x). The result is one solid with one sphere face whose
/// one seam runs from `seam[0]` to `seam[1]`, and the volume is `want`.
fn holds(z0: f64, z1: f64, seam: [Point3; 2], want: f64) {
    let lower = op(
        &ball(-1.0),
        &block([20.0, -12.0, z0], [40.0, 40.0, 10.0 - z0]),
        BooleanOp::Intersect,
    );
    let bar = op(
        &block([0.0, -12.0, 0.0], [41.0, 40.0, 10.0]),
        &lower,
        BooleanOp::Union,
    );
    let top = op(
        &ball(1.0),
        &block([20.0, -12.0, 10.0], [40.0, 40.0, z1 - 10.0]),
        BooleanOp::Intersect,
    );
    for first in [true, false] {
        let body = if first {
            op(&bar, &top, BooleanOp::Union)
        } else {
            op(&top, &bar, BooleanOp::Union)
        };
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "first {first}: {report:?}");
        let balls: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
            .collect();
        assert_eq!(balls.len(), 1, "first {first}: one sphere face");
        let s = seams(&body);
        let [e] = s.as_slice() else {
            panic!("first {first}: one seam, the parallel's pieces gone: {s:?}");
        };
        let e = body.edge(*e).unwrap();
        let (a, b) = (e.start().point(), e.end().point());
        let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
        assert!(
            lo.distance(seam[0]) < 1e-9 && hi.distance(seam[1]) < 1e-9,
            "first {first}: {lo:?} {hi:?}"
        );
        let got = volume(&body);
        assert!(
            (got - want).abs() < 1e-8 * want,
            "first {first}: {got} {want}"
        );
    }
}

/// The area of the disc of radius `rho` beyond a chord 1 from its centre.
fn beyond(rho: f64) -> f64 {
    rho * rho * scx_num::fmath::acos(1.0 / rho) - (rho * rho - 1.0).sqrt()
}

#[test]
fn a_merged_spheres_seam_runs_on_down_to_the_lower_pieces_edge() {
    // The upper half whole, to the north pole: its seam runs on from the parallel down the
    // +x meridian to the block's wall x = 41, at z = 10 - sqrt(63).
    let r = 8.0f64;
    let lower = PI * 49.0 * (3.0 * r - 7.0) / 3.0 / 2.0;
    let want = 41.0 * 40.0 * 10.0 + lower + 2.0 / 3.0 * PI * r * r * r;
    let seam = [
        Point3::new(41.0, 8.0, 10.0 - 63f64.sqrt()),
        Point3::new(40.0, 8.0, 18.0),
    ];
    holds(0.0, 20.0, seam, want);
}

#[test]
fn a_merged_sphere_bands_seam_runs_on_across_it() {
    // A band between z 7 and 13: the upper band's seam, at +x, runs on down to the lower
    // piece's parallel at z = 7. The lower piece's volume by Simpson's rule over its slices.
    let n = 2000;
    let w = 3.0 / f64::from(n);
    let slice = |k: u32| beyond((64.0 - (f64::from(k) * w) * (f64::from(k) * w)).sqrt());
    let simpson = (0..=n)
        .map(|k| {
            let c = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            c * slice(k)
        })
        .sum::<f64>()
        * w
        / 3.0;
    let want = 41.0 * 40.0 * 10.0 + simpson + PI * (64.0 * 3.0 - 9.0);
    let x = 40.0 + 55f64.sqrt();
    holds(
        7.0,
        13.0,
        [Point3::new(x, 8.0, 7.0), Point3::new(x, 8.0, 13.0)],
        want,
    );
}

/// The quarter of the ball (seam at -x, off the piece) between the half-planes at -45 and 45
/// degrees about its upright, below z = 10 (`up` false) or above it: its two meridian edges
/// meet at the pole.
fn wedge(up: bool) -> Brep {
    wedge_of(&ball(-1.0), up)
}

/// [`wedge`] of the ball `b`.
fn wedge_of(b: &Brep, up: bool) -> Brep {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let mm = Length::from_mm;
    let corner = made::block(
        &Frame::new(
            Point3::new(40.0, 8.0, if up { 10.0 } else { 0.0 }),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(s, -s, 0.0),
        )
        .unwrap(),
        [mm(20.0), mm(20.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    op(b, &corner, BooleanOp::Intersect)
}

/// The quarter (`wedge(up)`) united, in both orders, with the other half of the ball whole
/// (seam at +x): the half's seam runs on from the parallel along the +x meridian to the
/// quarter's pole, where the quarter's meridians meet. One solid with one sphere face whose
/// one seam runs pole to pole, `faces` faces and the volume of five quarters of a half ball.
/// The pin builds both orders alike (4 faces, volume 1340.41286553164).
fn to_the_pole(up: bool) {
    let r = 8.0f64;
    let half = 2.0 / 3.0 * PI * r * r * r;
    let want = half * 1.25;
    let quarter = wedge(up);
    let q = volume(&quarter);
    assert!((q - half / 4.0).abs() < 1e-8 * half, "{q}");
    let other = op(
        &ball(1.0),
        &block(
            [20.0, -12.0, if up { 0.0 } else { 10.0 }],
            [40.0, 40.0, 10.0],
        ),
        BooleanOp::Intersect,
    );
    for first in [true, false] {
        let body = if first {
            op(&quarter, &other, BooleanOp::Union)
        } else {
            op(&other, &quarter, BooleanOp::Union)
        };
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "first {first}: {report:?}");
        assert_eq!(body.faces().count(), 4, "first {first}");
        let balls: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
            .collect();
        assert_eq!(balls.len(), 1, "first {first}: one sphere face");
        let s = seams(&body);
        let [e] = s.as_slice() else {
            panic!("first {first}: one seam: {s:?}");
        };
        let e = body.edge(*e).unwrap();
        let (a, b) = (e.start().point(), e.end().point());
        let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
        assert!(
            lo.distance(Point3::new(40.0, 8.0, 2.0)) < 1e-9
                && hi.distance(Point3::new(40.0, 8.0, 18.0)) < 1e-9,
            "first {first}: {lo:?} {hi:?}"
        );
        let got = volume(&body);
        assert!(
            (got - want).abs() < 1e-8 * want,
            "first {first}: {got} {want}"
        );
    }
}

#[test]
fn a_merged_spheres_seam_runs_on_down_to_the_pole() {
    to_the_pole(false);
}

#[test]
fn a_merged_spheres_seam_runs_on_up_to_the_pole() {
    to_the_pole(true);
}

/// The quarter cut from the ball turned the other way (its seam at +x, inside the quarter,
/// from the pole up to the parallel) and the upper half with its seam at -x: two seams, so
/// not the run-on's shape (the merge keeps both). One solid of five quarters of a half
/// ball, both orders. The pin gives the quarter-first union a body its mass refuses as of
/// no positive volume (docs/12 `sphere-quarter-union-inside-out`).
#[test]
fn a_quarter_holding_its_own_seam_joins_the_upper_half() {
    let r = 8.0f64;
    let want = 2.0 / 3.0 * PI * r * r * r * 1.25;
    let quarter = wedge_of(&ball(1.0), false);
    let top = op(
        &ball(-1.0),
        &block([20.0, -12.0, 10.0], [40.0, 40.0, 10.0]),
        BooleanOp::Intersect,
    );
    for first in [true, false] {
        let body = if first {
            op(&quarter, &top, BooleanOp::Union)
        } else {
            op(&top, &quarter, BooleanOp::Union)
        };
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "first {first}: {report:?}");
        assert_eq!(body.faces().count(), 4, "first {first}");
        let got = volume(&body);
        assert!(
            (got - want).abs() < 1e-8 * want,
            "first {first}: {got} {want}"
        );
    }
}
