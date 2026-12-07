// Written for solidcorex. Apache-2.0.
//! A cusp between two pieces of one operand's split edges that stay within coincidence of
//! each other (rows `PF991`, `PF1012`). The operand is a step: below z = 0 its wall is the arc
//! `y = 5 - sqrt(25 - x^2)`, above it the line `y = 0` (or the arc `y = sqrt(100 - x^2) - 10`
//! bending the other way), so its face on z = 0 is the cusp between the two, tangent at the
//! origin. A box whose corner edge stands 1e-4 along the cusp, between its two edges, takes
//! everything past it from the middle of the step. Between the origin and the corner the cusp
//! is at most 1.5e-9 wide: one edge, not a 2-gon face, whether the second edge is straight
//! (`PF991`) or curved (`PF1012`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

/// The lower wall's radius: the arc through the origin about (0, `R1`).
const R1: f64 = 5.0;
/// The upper wall's radius when curved: the arc through the origin about (0, -`R2`) or,
/// bending the same way as the lower wall, about (0, `R2`).
const R2: f64 = 10.0;
/// How far along the cusp the box's corner stands.
const D: f64 = 1e-4;

/// The upper wall: `None` for the line `y = 0`, else the arc through the origin about
/// (0, -r): bending away from the lower wall for r > 0, the same way for r < 0.
type Upper = Option<f64>;

fn lower_y(x: f64) -> f64 {
    R1 - (R1 * R1 - x * x).sqrt()
}

fn upper_y(up: Upper, x: f64) -> f64 {
    up.map_or(0.0, |r| r.signum() * (r * r - x * x).sqrt() - r)
}

/// `int_0^x` of the lower wall.
fn lower_area(x: f64) -> f64 {
    R1 * x - (x / 2.0 * (R1 * R1 - x * x).sqrt() + R1 * R1 / 2.0 * (x / R1).asin())
}

/// `int_0^x` of the upper wall.
fn upper_area(up: Upper, x: f64) -> f64 {
    up.map_or(0.0, |r| {
        r.signum() * (x / 2.0 * (r * r - x * x).sqrt() + r * r / 2.0 * (x / r.abs()).asin()) - r * x
    })
}

/// The region x -1..2, y from -1 up to the wall through the origin (the line `y = 0` for
/// x below 0), extruded over `z`.
fn prism(wall: Segment, end: Point2, z: (f64, f64)) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(-1.0, -1.0), p(2.0, -1.0)),
        Segment::line(p(2.0, -1.0), end),
        wall,
        Segment::line(p(0.0, 0.0), p(-1.0, 0.0)),
        Segment::line(p(-1.0, 0.0), p(-1.0, -1.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, z.0), Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(z.1 - z.0));
    extrude(&region, &frame, span, &doc).unwrap().body
}

/// `a` and `b` combined, merging the prisms' own coplanar faces (`PF1686`): the line
/// `y = 0` is two segments of one prism's region.
fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean_with(
        a,
        b,
        op,
        scx_brep::op::MergeFaces::AcrossOperandEdges,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
    .body
}

/// The step: the lower wall below z = 0, the upper above, each 1 high.
fn step(up: Upper) -> Brep {
    let p = Point2::new;
    let q1 = p(2.0, lower_y(2.0));
    let lower = prism(
        Segment::arc(p(0.0, R1), q1, p(0.0, 0.0), Sense::Reversed),
        q1,
        (-1.0, 0.0),
    );
    let q2 = p(2.0, upper_y(up, 2.0));
    let wall = match up {
        None => Segment::line(q2, p(0.0, 0.0)),
        Some(r) if r > 0.0 => Segment::arc(p(0.0, -r), q2, p(0.0, 0.0), Sense::Forward),
        Some(r) => Segment::arc(p(0.0, -r), q2, p(0.0, 0.0), Sense::Reversed),
    };
    let upper = prism(wall, q2, (0.0, 1.0));
    op(&lower, &upper, BooleanOp::Union)
}

/// The box's corner, halfway across the cusp at x = `D`.
fn corner(up: Upper) -> (f64, f64) {
    (D, 0.5 * (lower_y(D) + upper_y(up, D)))
}

/// A square of side 4 with its corner at [`corner`], its sides at +-45 degrees to x, over
/// z -0.5..0.5.
fn cutter(up: Upper) -> Brep {
    let (x, y) = corner(up);
    let l = 4.0 * FRAC_1_SQRT_2;
    let p = Point2::new;
    let pts = [p(x, y), p(x + l, y - l), p(x + 2.0 * l, y), p(x + l, y + l)];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, -0.5), Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    extrude(&region, &frame, span, &doc).unwrap().body
}

/// The step's volume less what the box takes: over each half height, the part of that
/// wall's region inside the box's quarter, from x = `D` (the box's sides leave the cusp
/// within 1e-9 of its corner, which changes the area by less than 1e-18).
fn want(up: Upper) -> f64 {
    let (x0, y0) = corner(up);
    let step = 3.0 + lower_area(2.0) + 3.0 + upper_area(up, 2.0);
    // the box's lower side reaches y = -1 at x1
    let x1 = x0 + y0 + 1.0;
    let under = |x: f64| y0 * x - 0.5 * (x - x0) * (x - x0);
    let taken = |area: &dyn Fn(f64) -> f64| {
        (area(x1) - area(x0)) - (under(x1) - under(x0)) + (area(2.0) - area(x1)) + (2.0 - x1)
    };
    step - 0.5 * (taken(&lower_area) + taken(&|x| upper_area(up, x)))
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// A solid that keeps its contract, with these counts, at the closed form.
fn built(b: &Brep, counts: [usize; 3], want: f64) {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused).unwrap();
    let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
    let v = vol(b);
    assert!((v - want).abs() <= 1e-11 * want, "{v} {want}");
    assert_eq!(got, counts);
}

/// The line and the arc: the fold `PF991` made.
#[test]
fn a_cusp_between_a_line_and_an_arc_past_a_corner_is_one_edge() {
    let up = None;
    let out = op(&step(up), &cutter(up), BooleanOp::Subtract);
    built(&out, [11, 28, 19], want(up));
}

/// Two arcs bending away from each other, or the same way: on main the 2-gon's turn was not
/// certified (`Unsupported(LoopSense)` on the step's face 7). Folded, the walls meet along the
/// stretch as the line's case does (`PF1012`).
#[test]
fn a_cusp_between_two_arcs_past_a_corner_is_one_edge() {
    for up in [Some(R2), Some(-R2)] {
        let out = op(&step(up), &cutter(up), BooleanOp::Subtract);
        built(&out, [12, 30, 20], want(up));
    }
}
