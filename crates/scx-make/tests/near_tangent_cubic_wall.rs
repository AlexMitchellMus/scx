// Written for solidcorex. Apache-2.0.
//! A plane face cut by a cubic wall that meets its rim at a small angle (N1e, the traced
//! curve's corner at `imprint::next`, with the cut's end a hair past a knot).
//!
//! A block `[xr, xr + 8] x [0, 10] x [0, 5]` and a prism of height 7 (z from -1 to 6) over a
//! profile whose left side is a C1 cubic curve of two spans, joined at a knot (the knot
//! `J`, one wall with an interior knot), the rest of it a rectangle out to `x = xr + 4`. The
//! curve is `x(s) = xr + L tan(a) s + k s^2`, `y(s) = 5 + L s` over `s` in `[-1, 1]` with
//! `L = 4`, `k = L tan(a) / 2`: it crosses the block's left face's plane `x = xr` at `J`
//! (`s = 0`) at the angle `a` to the face's rim, outside the block below and inside above.
//! The block's face is moved `+-5e-14 L tan(a)` so the crossing falls `+-5e-14` of `s` from
//! the knot, and a = 0.01 and 0.001.
//!
//! The common part is the block's slab right of the curve: the strip below the knot (`s < 0`)
//! is the whole 4 wide, the strip above loses the curve's area `L tan(a) / 2 + k / 3`; all
//! times the block's height 5.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::{Span, block, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const XR: f64 = 2.0;
const L: f64 = 4.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A piece of the curve over `s` in `[s0, s1]` as a Bezier cubic (exact: the curve is a
/// quadratic in `s`), by its Hermite ends.
fn piece(t: f64, k: f64, s0: f64, s1: f64) -> Segment {
    let at = |s: f64| Point2::new(XR + L * t * s + k * s * s, 5.0 + L * s);
    let rate = |s: f64| Point2::new(L * t + 2.0 * k * s, L);
    let h = (s1 - s0) / 3.0;
    let (p0, p1, d0, d1) = (at(s0), at(s1), rate(s0), rate(s1));
    Segment::cubic(
        p0,
        Point2::new(p0.x + h * d0.x, p0.y + h * d0.y),
        Point2::new(p1.x - h * d1.x, p1.y - h * d1.y),
        p1,
    )
}

fn operands(a: f64, past: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let t = fmath::tan(a);
    let k = 0.5 * L * t;
    let (low, high) = (piece(t, k, -1.0, 0.0), piece(t, k, 0.0, 1.0));
    let (bottom, top) = (low.start(), high.end());
    let far = XR + 4.0;
    let outer = vec![
        low,
        high,
        Segment::line(top, Point2::new(far, top.y)),
        Segment::line(Point2::new(far, top.y), Point2::new(far, bottom.y)),
        Segment::line(Point2::new(far, bottom.y), bottom),
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let prism = extrude_joined(
        &region,
        &[vec![false, true]],
        &Frame::WORLD,
        Span::new(Length::from_mm(-1.0), Length::from_mm(6.0)),
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let corner = Frame::new(
        Point3::new(XR + L * t * past, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [8.0, 10.0, 5.0].map(Length::from_mm);
    let block = block(&corner, size, &mut scx_brep::op::PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    (block, prism)
}

/// Every op on the block and the prism at the crossing angle `a` with the block moved `past`
/// (in `s`) from the knot, each judged against the closed form and the body's contract.
fn judged(angles: &[f64], pasts: &[f64]) {
    let mut bad = Vec::new();
    for &a in angles {
        for &past in pasts {
            let (block, prism) = operands(a, past);
            let t = fmath::tan(a);
            let k = 0.5 * L * t;
            // the strip below the knot is whole, the one above loses the curve's area
            let area = L * 4.0 + L * (4.0 - 0.5 * L * t - k / 3.0);
            let (vb, vp) = (vol(&block), vol(&prism));
            let common = area * 5.0;
            let doc = Document::default();
            for (x, y, op, want, what) in [
                (&block, &prism, BooleanOp::Intersect, common, "common"),
                (
                    &prism,
                    &block,
                    BooleanOp::Intersect,
                    common,
                    "common flipped",
                ),
                (
                    &block,
                    &prism,
                    BooleanOp::Subtract,
                    vb - common,
                    "block less prism",
                ),
                (&block, &prism, BooleanOp::Union, vb + vp - common, "union"),
            ] {
                let tag = format!("a {a} past {past:e} {what}");
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                match boolean(x, y, op, &mut cx) {
                    Ok(r) => {
                        let got = vol(&r.body);
                        let sound = scx_check::contract(&r.body, &mut cx, Contacts::Refused);
                        if (got - want).abs() > 1e-9 * want.abs() || sound.is_err() {
                            bad.push(format!("{tag}: {got}, want {want}, {:?}", sound.err()));
                        }
                    }
                    Err(e) => bad.push(format!("{tag}: {e:?}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The cut at the knot and a hair either side of it (5e-14 of `s`) builds at the closed form,
/// from 0.5 down to 0.05 rad.
#[test]
fn a_cubic_wall_meeting_a_rim_at_a_knot_builds_to_its_closed_form() {
    judged(&[0.5, 0.2, 0.1, 0.05], &[0.0, 5e-14, -5e-14]);
}

/// PF1743: under the pin's 2 degrees (0.0349 rad) stage 4 labels the wall's section with
/// the block's left face tangent, though it crosses: read as a tangency (one side for both)
/// the face's piece below the knot took the outside, against the rest of its component,
/// and every op was `Defect(Seeds)`. The sides are now read as a crossing wherever a sample
/// shows the surfaces clearly crossing (`scx_bodyq::sides_along`). The pin builds every
/// angle from 0.05 to 0.001 rad in all four ops at the closed form: here 0.03, 0.025, 0.01
/// and 0.001 rad, at the knot and a hair either side of it.
#[test]
fn a_cubic_wall_meeting_a_rim_under_two_degrees_builds_to_its_closed_form() {
    judged(&[0.03, 0.025, 0.01, 0.001], &[0.0, 5e-14, -5e-14]);
}
