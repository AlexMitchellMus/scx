// Written for solidcorex. Apache-2.0.
//! A merged cylinder's seam run on across the faces the merge leaves inside it (the pin's
//! `complete_merged_face_seam`, PF1927): a D-shaped slab (a cylinder cut by a plane off its
//! axis) and a collar of the same radius on the same axis standing past the slab's top. The
//! collar's seam is cut where the slab's top rim crosses it; its piece over the slab lies
//! between two faces of the group, and the seam's end on the rim is inside. The union runs the
//! seam on along that piece and across the collar's lower rim down to the slab's lower rim,
//! as the pin completes the merged face's seam. With both of the collar's rims on the slab
//! the seam has both ends inside, and the slits join it as before.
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

const R: f64 = 8.0;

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

/// A cylinder of radius [`R`] about the upright through (40, 8), from `z0` up `h`, its seam
/// turned `turn` radians from +x.
fn cylinder(z0: f64, h: f64, turn: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(40.0, 8.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    made::cylinder(
        &frame,
        Length::from_mm(R),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The slab: the cylinder from 0 up 30 where x >= 36 (4 off the axis), its own seam on the
/// side cut away.
fn slab() -> Brep {
    let mm = Length::from_mm;
    let cut = made::block(
        &Frame::new(
            Point3::new(36.0, -10.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(20.0), mm(40.0), mm(32.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    op(&cylinder(0.0, 30.0, PI), &cut, BooleanOp::Intersect)
}

/// The slab with a roof-shaped notch up into its floor along x, its ridge 2 up at y = 8: the
/// ridge meets the round side on the +x ruling, a vertex of the slab's rim there.
fn notched() -> Brep {
    let mm = Length::from_mm;
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let roof = made::block(
        &Frame::new(
            Point3::new(30.0, 8.0, 2.0),
            Vec3::new(0.0, h, -h),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(30.0), mm(20.0), mm(20.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    op(&slab(), &roof, BooleanOp::Subtract)
}

/// The notch's volume: over the floor's width `u` off the ridge's plane, its height `2 - |u|`
/// times the slab's chord from x = 36 to the round side, `4 + sqrt(64 - u^2)`.
fn notch() -> f64 {
    let s = (R * R - 4.0).sqrt();
    let under = s + R * R / 2.0 * fmath::asin(2.0 / R);
    let moment = (R * R * R - s * s * s) / 3.0;
    2.0 * (8.0 + 2.0 * under - moment)
}

/// The slab's section: the disc less the segment 4 off the axis.
fn section() -> f64 {
    let segment = R * R * fmath::acos(4.0 / R) - 4.0 * (R * R - 16.0).sqrt();
    PI * R * R - segment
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

/// The cylinder faces' edges one face uses twice.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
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

/// The union with the collar from `z0` up `h`, its seam turned `turn`, in either order: one
/// solid, one cylinder face, the volume `want`; and, where the collar stands past the slab,
/// the seam run whole along the turned ruling from `lo` to `hi`.
fn holds(z0: f64, h: f64, turn: f64, want: f64, seam: Option<(f64, f64)>) {
    holds_on(&slab(), z0, h, turn, want, seam);
}

/// [`holds`] on the slab `slab`.
fn holds_on(slab: &Brep, z0: f64, h: f64, turn: f64, want: f64, seam: Option<(f64, f64)>) {
    for first in [true, false] {
        let collar = cylinder(z0, h, turn);
        let body = if first {
            op(slab, &collar, BooleanOp::Union)
        } else {
            op(&collar, slab, BooleanOp::Union)
        };
        let what = format!("collar {z0}+{h} turned {turn}, first {first}");
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        let n = body
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .count();
        assert_eq!(n, 1, "{what}: one cylinder face");
        let v = volume(&body);
        assert!((v - want).abs() < 1e-9 * want, "{what}: {v} want {want}");
        if let Some((lo, hi)) = seam {
            let s = seams(&body);
            let [e] = s.as_slice() else {
                panic!("{what}: one seam: {s:?}");
            };
            let e = body.edge(*e).unwrap();
            let (a, b) = (e.start().point(), e.end().point());
            let (a, b) = if a.z < b.z { (a, b) } else { (b, a) };
            let at =
                |z: f64| Point3::new(40.0 + R * fmath::cos(turn), 8.0 + R * fmath::sin(turn), z);
            assert!(
                a.distance(at(lo)) < 1e-9 && b.distance(at(hi)) < 1e-9,
                "{what}: {a:?} {b:?}"
            );
        }
    }
}

#[test]
fn a_collar_past_the_slabs_top_runs_its_seam_on_down_the_slab() {
    let (d, disc) = (section(), PI * R * R);
    // Up from 10 past the top at 30: the slab below the collar, the collar's disc above.
    holds(10.0, 30.0, 0.0, d * 10.0 + disc * 30.0, Some((0.0, 40.0)));
    holds(
        10.0,
        30.0,
        PI / 6.0,
        d * 10.0 + disc * 30.0,
        Some((0.0, 40.0)),
    );
    // Its top within the slab's: past only the top face's rim.
    holds(10.0, 25.0, 0.0, d * 10.0 + disc * 25.0, Some((0.0, 35.0)));
}

#[test]
fn a_collar_below_the_slab_runs_its_seam_on_up_the_slab() {
    let (d, disc) = (section(), PI * R * R);
    // From -10 up to 20: the collar's disc below, the slab above it.
    holds(
        -10.0,
        30.0,
        0.0,
        disc * 30.0 + d * 10.0,
        Some((-10.0, 30.0)),
    );
}

#[test]
fn a_collar_within_the_slab_keeps_its_seam_inside() {
    // Both rims on the slab: the seam's two ends inside; the collar adds the cut-off segment.
    let (d, disc) = (section(), PI * R * R);
    holds(10.0, 10.0, 0.0, d * 30.0 + (disc - d) * 10.0, None);
    holds(10.0, 10.0, PI / 6.0, d * 30.0 + (disc - d) * 10.0, None);
}

#[test]
fn a_collar_past_a_notched_slabs_top_runs_its_seam_on_to_the_notchs_ridge() {
    // The run-on ends at the rim vertex where the notch's ridge meets the ruling (48, 8, 2),
    // splitting no edge, as the pin's completed seam ends there.
    let (d, disc) = (section(), PI * R * R);
    let slab = notched();
    holds_on(
        &slab,
        10.0,
        30.0,
        0.0,
        d * 10.0 - notch() + disc * 30.0,
        Some((2.0, 40.0)),
    );
    holds_on(
        &slab,
        10.0,
        25.0,
        0.0,
        d * 10.0 - notch() + disc * 25.0,
        Some((2.0, 35.0)),
    );
}
