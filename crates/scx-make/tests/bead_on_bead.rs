// Written for solidcorex. Apache-2.0.
//! PF2217: a weld bead cut by the bead under it (SolidCraft eef-2's V-groove passes, built
//! one on another). Both beads are extrusions over the same span of profiles whose arches
//! are cubic spans meeting at the same two corners, so the tool's arch edges (NURBS) lie on
//! the cut body's cap planes and its arch wall meets the body's walls along their shared
//! sides. scx refused this "NURBS geometry is not intersected yet (edge on surface)" at
//! eef7f0719; current main cuts it.
//!
//! Truth in closed form: each arch is a cubic Bezier whose control points sit evenly in `x`,
//! so `x` is linear in its parameter and the area under it is the width times the mean of
//! its control heights. With the width 10 and the span 20, a bead between arches of mean
//! heights `lo` and `hi` has volume `200 (hi - lo)`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const HALF: f64 = 5.0;
const SPAN: f64 = 20.0;

/// The arch from `(-5, 1)` to `(5, 1)` with inner control heights `h` (controls evenly in x).
fn arch(h: f64) -> Segment {
    let x = |k: f64| -HALF + 2.0 * HALF * k / 3.0;
    Segment::cubic(
        Point2::new(x(0.0), 1.0),
        Point2::new(x(1.0), h),
        Point2::new(x(2.0), h),
        Point2::new(x(3.0), 1.0),
    )
}

/// The area under `arch(h)` over `[-5, 5]`: the width times its mean control height.
fn under(h: f64) -> f64 {
    2.0 * HALF * (1.0 + h + h + 1.0) / 4.0
}

/// The arch reversed (from `(5, 1)` to `(-5, 1)`).
fn back(h: f64) -> Segment {
    let x = |k: f64| -HALF + 2.0 * HALF * k / 3.0;
    Segment::cubic(
        Point2::new(x(3.0), 1.0),
        Point2::new(x(2.0), h),
        Point2::new(x(1.0), h),
        Point2::new(x(0.0), 1.0),
    )
}

fn extruded(segs: Vec<Segment>) -> Brep {
    let d = Document::default();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    extrude(
        &r,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(SPAN)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The bead below: a base line at height 0, sides up to 1, and the arch of heights `h`.
fn lower(h: f64) -> Brep {
    extruded(vec![
        Segment::line(Point2::new(-HALF, 0.0), Point2::new(HALF, 0.0)),
        Segment::line(Point2::new(HALF, 0.0), Point2::new(HALF, 1.0)),
        back(h),
        Segment::line(Point2::new(-HALF, 1.0), Point2::new(-HALF, 0.0)),
    ])
}

/// The bead above: between the arches of heights `lo` and `hi`, meeting at their corners.
fn upper(lo: f64, hi: f64) -> Brep {
    extruded(vec![arch(lo), back(hi)])
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let d = Document::default();
    let r = boolean(a, b, op, &mut PlainCx::new().cx(&d))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    let report = scx_check::check(&r, &mut PlainCx::new().cx(&d), scx_check::Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{op:?}: {:?}", report.list);
    r
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-6 * want.abs().max(1.0),
        "{what}: {got} vs {want}"
    );
}

/// The upper bead dips into the lower one (its under arch of mean height 1.75 below the
/// lower bead's of 2.5): cut, it keeps what lies above the lower bead's arch, and the
/// overlap is the lens between the two arches.
#[test]
fn a_bead_cut_by_the_bead_below_it_keeps_what_lies_above_its_arch() {
    let (a, b) = (upper(2.5, 7.0), lower(4.0));
    let len = SPAN;
    near(volume(&a), len * (under(7.0) - under(2.5)), "upper");
    near(volume(&b), len * under(4.0), "lower");
    let c = cut(&a, &b, BooleanOp::Subtract);
    near(volume(&c), len * (under(7.0) - under(4.0)), "cut");
    let i = cut(&a, &b, BooleanOp::Intersect);
    near(volume(&i), len * (under(4.0) - under(2.5)), "overlap");
}

/// The upper bead sits on the lower one along its whole arch (the arches one curve): the cut
/// leaves the upper bead whole.
#[test]
fn a_bead_sitting_on_the_bead_below_is_left_whole_by_the_cut() {
    let (a, b) = (upper(4.0, 7.0), lower(4.0));
    let c = cut(&a, &b, BooleanOp::Subtract);
    near(volume(&c), SPAN * (under(7.0) - under(4.0)), "cut");
}
