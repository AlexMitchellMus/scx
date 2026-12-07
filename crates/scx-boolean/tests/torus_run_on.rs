// Written for solidcorex. Apache-2.0.
//! A merged torus's seam run on to its boundary (the pin's `complete_merged_face_seam`, the
//! torus case; an arc of the meridian, `build::run_on`'s `Ruling::Arc`): a piece of a ring's
//! tube below a plane, its outer side only (beyond the tube's centre circle, on the +x half;
//! its own seam on the -x side cut away), and the ring's upper part above that plane, its
//! seam the +x meridian. The upper part's seam runs from the inner side of the cut over the
//! top to the outer side, where it ends on the piece below; the union runs it on down the
//! meridian to the piece's lower rim.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;
use std::f64::consts::PI;

/// The ring's radii: its tube's centre circle and the tube.
const BIG: f64 = 20.0;
const SMALL: f64 = 5.0;
/// The piece below runs down to this plane.
const FLOOR: f64 = -3.0;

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

/// The ring about the upright through the origin, its seam meridian on the side `x` (+1 or
/// -1) along x.
fn ring(x: f64) -> Brep {
    let mm = Length::from_mm;
    made::torus(
        &frame([0.0; 3], x),
        mm(BIG),
        mm(SMALL),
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

/// The torus faces' edges one face uses twice.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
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

/// The tube's half width at height `z`, and an antiderivative of it.
fn half(z: f64) -> f64 {
    (SMALL * SMALL - z * z).sqrt()
}
fn area(z: f64) -> f64 {
    z * half(z) / 2.0 + SMALL * SMALL / 2.0 * fmath::asin(z / SMALL)
}

/// The union cut at height `cut`, in both orders: one solid, one torus face whose one seam
/// runs from the cut's inner side over the top and down the outer side to the floor, and
/// the closed-form volume (Pappus: each slice's moment about the axis).
fn holds(cut: f64) {
    let lower = op(
        &ring(-1.0),
        &block([0.0, -30.0, FLOOR], [30.0, 60.0, cut - FLOOR]),
        BooleanOp::Intersect,
    );
    let core = made::cylinder(
        &frame([0.0, 0.0, FLOOR - 1.0], 1.0),
        Length::from_mm(BIG),
        Length::from_mm(cut - FLOOR + 2.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let lower = op(&lower, &core, BooleanOp::Subtract);
    let upper = op(
        &ring(1.0),
        &block([-30.0, -30.0, cut], [60.0, 60.0, SMALL + 1.0]),
        BooleanOp::Intersect,
    );
    // Above the cut, the whole ring: each slice's moment is 2 BIG times its width, a whole
    // turn. Below, the outer half of each slice over half a turn.
    let above = 2.0 * PI * 2.0 * BIG * (area(SMALL) - area(cut));
    let squares = SMALL * SMALL * (cut - FLOOR) - (cut * cut * cut - FLOOR * FLOOR * FLOOR) / 3.0;
    let below = PI * (BIG * (area(cut) - area(FLOOR)) + squares / 2.0);
    let want = above + below;
    let ends = [
        Point3::new(BIG - half(cut), 0.0, cut),
        Point3::new(BIG + half(FLOOR), 0.0, FLOOR),
    ];
    for first in [true, false] {
        let body = if first {
            op(&lower, &upper, BooleanOp::Union)
        } else {
            op(&upper, &lower, BooleanOp::Union)
        };
        let what = format!("cut {cut}, first {first}");
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        let tori = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
            .count();
        assert_eq!(tori, 1, "{what}: one torus face");
        let s = seams(&body);
        let [e] = s.as_slice() else {
            panic!("{what}: one seam: {s:?}");
        };
        let e = body.edge(*e).unwrap();
        let (a, b) = (e.start().point(), e.end().point());
        let near = |p: Point3, q: Point3| p.distance(q) < 1e-9;
        assert!(
            near(a, ends[0]) && near(b, ends[1]) || near(a, ends[1]) && near(b, ends[0]),
            "{what}: {a:?} {b:?}"
        );
        let got = volume(&body);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{what}: {got} want {want}"
        );
    }
}

#[test]
fn a_merged_torus_seam_runs_on_down_the_outer_side() {
    // Cut on the equator (the ring's own other seam) and above it.
    holds(0.0);
    holds(1.0);
}
