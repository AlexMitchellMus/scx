// Written for solidcorex. Apache-2.0.
//! The rolling ball judged along its whole edge before the trace (row `PF1292`; the pin's
//! `ball_is_regular`, asked of every blend by `refuse_irregular_balls`): a face that curves
//! tighter than the ball, or a ball that folds over itself, anywhere along the edge refuses
//! the round, naming the largest size that is regular along it.
//!
//! - The pin's `wr696_ball_regular.rs`: a ball wider than the pin it rounds (the side's radius
//!   named), and a pin standing on a plate sloped 60 degrees, its foot rounded: the touch arc
//!   is progressive while `(R + r)^2 - r (R + r) / cos a > 0`, zero at
//!   `r = R cos a / (1 - cos a) = 2`; r 2.2 folds (scx built it before PF1292), r 1.8 builds
//!   the fork's volume.
//! - scx's own: one quarter of an elliptic prism's top rim (`a` 10, `b` 6), whose side curves
//!   tightest at the quarter's end, radius `b^2 / a = 3.6`, and loosest at its other end
//!   (`a^2 / b`): a ball of 3.7 to 5 fits the face at the edge's middle and not at its end.
//!   Before PF1292 scx judged the first station only and refused deep in the trace with no
//!   size named (`Rail { NoBox }`); the pin names 3.59 (3.6 less its fit margin).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
}

/// The edge of `b` passing within `1e-2` of `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let n = 2000;
                (0..=n).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
                    (curve.point(t) - p).length() < 1e-2
                })
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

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

/// Built, a solid.
fn solid(got: Result<Blended, InsertError>) -> Brep {
    let body = got.unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    body
}

/// The refusal's offset and the size it names, for a face tighter than the ball.
fn too_tight(got: Result<Blended, InsertError>) -> (f64, f64) {
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::TooTight { offset, fits, .. },
            ..
        })) => (offset, fits),
        Err(e) => panic!("{e:?}"),
        Ok(_) => panic!("built"),
    }
}

/// The pin's `a_ball_wider_than_its_pin_is_refused_naming_the_pin`: a round of 2 on the top
/// rim of a pin of radius `R < 2`. The side curves toward the ball by `1 / R`: refused naming
/// `R` (the pin's comment: "a radius below R fits", its fit R itself).
#[test]
fn a_ball_wider_than_its_pin_is_refused_naming_the_pin() {
    for pin in [1.99, 1.5, 1.0] {
        let c = scx_make::cylinder(
            &frame([0.0; 3]),
            mm(pin),
            mm(10.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let e = edge_at(&c, [0.0, pin, 10.0]);
        let (offset, fits) = too_tight(round(&c, vec![e], 2.0));
        assert!((offset - 2.0).abs() <= 1e-12, "{pin}: {offset}");
        assert!((fits - pin).abs() <= 1e-9 * pin, "{pin}: {fits}");
    }
}

/// The pin's `pin_on_a_slope`: a 40 x 40 x 20 slab rotated 60 degrees about y (its top the
/// plane through the origin square to `(sin a, 0, cos a)`), a pin of radius 2 through it
/// along z.
fn pin_on_a_slope() -> Brep {
    let doc = Document::default();
    let (sa, ca) = fmath::sin_cos(core::f64::consts::PI / 3.0);
    let rot = |p: [f64; 3]| Point3::new(ca * p[0] + sa * p[2], p[1], -sa * p[0] + ca * p[2]);
    let f = Frame::new(
        rot([-20.0, -20.0, -20.0]),
        Vec3::new(sa, 0.0, ca),
        Vec3::new(ca, 0.0, -sa),
    )
    .unwrap();
    let slab = scx_make::block(&f, [40.0, 40.0, 20.0].map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let pin = scx_make::cylinder(
        &frame([0.0, 0.0, -30.0]),
        mm(2.0),
        mm(60.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&slab, &pin, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The pin's `a_round_at_a_pin_on_a_slope_folds_past_two`: r 2.2 folds, naming the closed
/// form 2 (the pin names 1.99, 2 less its fit margin); r 1.8 builds the fork's volume
/// 32500.37689795169.
#[test]
fn a_round_at_a_pin_on_a_slope_folds_past_two() {
    let b = pin_on_a_slope();
    let e = edge_at(&b, [0.0, 2.0, 0.0]);
    match round(&b, vec![e], 2.2) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::BallFolds { radius, fits, .. },
            ..
        })) => {
            assert!((radius - 2.2).abs() <= 1e-12, "{radius}");
            let fits = fits.unwrap();
            assert!((fits - 2.0).abs() <= 1e-6, "{fits} vs closed form 2");
        }
        got => panic!("{:?}", got.map(|_| ())),
    }
    let v = vol(&solid(round(&b, vec![e], 1.8)));
    assert!((v - 32_500.376_897_951_69).abs() <= 1e-7 * v, "{v}");
}

const A: f64 = 10.0;
const B: f64 = 6.0;
const H: f64 = 8.0;

/// The elliptic prism `x²/A² + y²/B² <= 1`, `0 <= z <= H`, its outline four quarters, and
/// its top rim's first quarter, from `(A, 0)` to `(0, B)`.
fn quarter() -> (Brep, EdgeId) {
    let doc = Document::default();
    let c = Point2::new(0.0, 0.0);
    let ends = [
        Point2::new(A, 0.0),
        Point2::new(0.0, B),
        Point2::new(-A, 0.0),
        Point2::new(0.0, -B),
    ];
    let segs = (0..4)
        .map(|i| {
            Segment::ellipse(
                c,
                Vec2::new(A, 0.0),
                B / A,
                [ends[i], ends[(i + 1) % 4]],
                Sense::Forward,
            )
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(H)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let e = edge_at(&body, [A * w, B * w, H]);
    (body, e)
}

/// A ball that fits the side at the quarter's middle but not at its end is refused naming the
/// side's least radius of curvature, `B² / A` (the pin: 3.59, the same less its fit margin);
/// one under it builds the pin's volume.
#[test]
fn a_ball_tighter_than_the_side_toward_the_quarter_s_end_names_its_least_radius() {
    let (body, e) = quarter();
    let least = B * B / A;
    for r in [3.7, 4.0, 5.0] {
        let (offset, fits) = too_tight(round(&body, vec![e], r));
        assert!((offset - r).abs() <= 1e-12, "{r}: {offset}");
        assert!((fits - least).abs() <= 1e-6, "{r}: {fits} vs {least}");
    }
    let v = vol(&solid(round(&body, vec![e], 3.5)));
    assert!((v - 1_477.639_193_756_356).abs() <= 1e-7 * v, "{v}");
}
