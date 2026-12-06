// Written for solidcorex. Apache-2.0.
//! A merged cone's seam run on to its boundary (the pin's `complete_merged_face_seam`, the
//! cone case): a block with a half-frustum end, and a frustum on the same cone standing on
//! it. The frustum's seam ends where the two met; the union runs it on down the whole cone.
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

/// A frustum about the upright through (40, 8), from `z0` up `h`, radii `r0` to `r1`, its
/// seam on the side `seam_x` (+1 or -1) along x.
fn frustum(z0: f64, r0: f64, r1: f64, h: f64, seam_x: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(40.0, 8.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(seam_x, 0.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    made::cone(&frame, [mm(r0), mm(r1)], mm(h), &Document::default())
        .unwrap()
        .body
}

fn block() -> Brep {
    let mm = Length::from_mm;
    made::block(
        &Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(40.0), mm(16.0), mm(10.0)],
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

/// The cone's faces' edges one face uses twice.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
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

#[test]
fn a_merged_cones_seam_runs_on_down_the_whole_cone() {
    // The block's end half-frustum (radius 8 - z / 10) has its seam inside the block.
    let bar = op(
        &block(),
        &frustum(0.0, 8.0, 7.0, 10.0, -1.0),
        BooleanOp::Union,
    );
    for first in [true, false] {
        let top = frustum(10.0, 7.0, 6.0, 10.0, 1.0);
        let body = if first {
            op(&bar, &top, BooleanOp::Union)
        } else {
            op(&top, &bar, BooleanOp::Union)
        };
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        let cones: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
            .collect();
        assert_eq!(cones.len(), 1, "first {first}: one cone face");
        let s = seams(&body);
        let [seam] = s.as_slice() else {
            panic!("first {first}: one seam: {s:?}");
        };
        let e = body.edge(*seam).unwrap();
        let (a, b) = (e.start().point(), e.end().point());
        let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
        let near = |p: Point3, q: Point3| p.distance(q) < 1e-9;
        assert!(
            near(lo, Point3::new(48.0, 8.0, 0.0)) && near(hi, Point3::new(46.0, 8.0, 20.0)),
            "first {first}: {lo:?} {hi:?}"
        );
        // The block, half the lower frustum, and the upper frustum.
        let pi = std::f64::consts::PI;
        let cone = |r0: f64, r1: f64, h: f64| pi * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let want = 40.0 * 16.0 * 10.0 + cone(8.0, 7.0, 10.0) / 2.0 + cone(7.0, 6.0, 10.0);
        assert!((volume(&body) - want).abs() < 1e-8 * want, "first {first}");
    }
}
