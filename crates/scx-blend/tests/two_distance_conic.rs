// Written for solidcorex. Apache-2.0.
//! The two-distance fillet (row `PF1391`, [`scx_blend::two_distance_conic`], the pin's
//! `solidcore-ops` `fillet_two_distances`): the conic tangent to both faces between two
//! setbacks, its middle weight the ball's arc's.
//!
//! Truth: at a square edge the conic is a quarter ellipse with the setbacks `a` (along the top)
//! and `b` (down the side) as semi-axes, so the section removed is its complement in their
//! rectangle, `ab (1 - pi/4)`. Along a straight edge the body loses that area times the edge's
//! length; about a cylinder's rim of radius `R` it loses the area revolved,
//! `2 pi (R A - M)` by Pappus, with `M = a^2 b (5/6 - pi/4)` the first moment about the rim
//! (integrating the removed height `b (1 - sqrt(1 - ((x - a)/a)^2))` over `x` in `[0, a]`
//! inwards). Each body passes the check as a solid and has an edge at each setback. Equal
//! setbacks are the round of their chord.
//!
//! Ported: the pin's `two_distance_fillet_of_a_block_keeps_both_setbacks` and
//! `two_distance_fillet_of_a_cylinder_rim_revolves_the_conic` (`solidcore-ops`
//! tests/blend.rs).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, InsertError, Size, SizeError, TraceError, TurnChoice, blend_with,
    two_distance_conic,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// The edge whose curve's middle is nearest `q`, within 0.1.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// Whether some edge of `body` passes through `q` (to 1e-7): each edge sampled, its nearest
/// sample refined by ternary search on the distance.
fn has_edge_through(body: &Brep, q: Point3) -> bool {
    body.edges().any(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let n = 256;
        let h = interval.length() / f64::from(n);
        let d = |t: f64| (curve.point(t) - q).length();
        let best = (0..=n)
            .map(|i| interval.min() + h * f64::from(i))
            .min_by(|a, b| d(*a).total_cmp(&d(*b)))
            .unwrap();
        let (mut lo, mut hi) = (
            (best - h).max(interval.min()),
            (best + h).min(interval.max()),
        );
        for _ in 0..100 {
            let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if d(m1) < d(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        d(0.5 * (lo + hi)) < 1e-7
    })
}

/// The two-distance fillet of `edges` on `body`, run with the mitre turn as the pin's is.
fn fillet(body: &Brep, edges: &[EdgeId], d: [f64; 2], flip: bool) -> Result<Brep, InsertError> {
    let asks = two_distance_conic(
        body,
        edges,
        [mm(d[0]), mm(d[1])],
        flip,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, &asks, &opts, cx)).map(|b| b.done.body)
}

fn block() -> Brep {
    made::block(
        &Frame::WORLD,
        [mm(21.0), mm(13.0), mm(9.0)],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The pin's `two_distance_fillet_of_a_block_keeps_both_setbacks`: the conic at a right wedge
/// is a quarter ellipse with the setbacks as its semi-axes, its complement in their rectangle
/// the removed section; the flip swaps the distances across the same faces; equal setbacks
/// match the round of their chord `a sqrt 2`; and a side setback (10) past the block's height
/// (9) is refused, the body left as it was.
#[test]
fn two_distance_fillet_of_a_block_keeps_both_setbacks() {
    let original = block();
    let edge = edge_near(&original, p(21.0, 6.5, 9.0));
    for (flip, [top, side]) in [(false, [5.0, 2.0]), (true, [2.0, 5.0]), (false, [3.0, 3.0])] {
        let distances = if flip { [side, top] } else { [top, side] };
        let body = fillet(&original, &[edge], distances, flip).unwrap();
        let area = 21.0 * 9.0 - top * side * (1.0 - PI / 4.0);
        let want = 13.0 * area;
        let got = vol(&body);
        assert!(
            (got - want).abs() < 1e-4,
            "{distances:?} {flip}: {got} vs {want}"
        );
        assert!(solid(&body));
        assert!(has_edge_through(&body, p(21.0 - top, 6.5, 9.0)));
        assert!(has_edge_through(&body, p(21.0, 6.5, 9.0 - side)));
        // the end sections: the planar faces square to y
        let mut sections = Vec::new();
        for f in body.faces() {
            if let Surface::Plane(pl) = f.surface()
                && pl.frame().z().as_vec().dot(Vec3::new(0.0, 1.0, 0.0)).abs() > 0.999
            {
                let a = face_area(
                    f,
                    RelAccuracy::new(1e-11).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                sections.push(a);
            }
        }
        assert_eq!(sections.len(), 2);
        for a in sections {
            assert!((a - area).abs() < 1e-5, "end section {a} vs {area}");
        }
        if top == side {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::ChordWidth(mm(top * core::f64::consts::SQRT_2)),
                section: Section::Circle,
            };
            let chord = with_cx(|cx| scx_blend::blend(&original, &[ask], cx))
                .unwrap()
                .done
                .body;
            assert!((vol(&chord) - got).abs() < 1e-4);
        }
    }
    assert!(fillet(&original, &[edge], [5.0, 10.0], false).is_err());
    assert!((vol(&original) - 21.0 * 13.0 * 9.0).abs() < 1e-9);
}

/// The pin's `two_distance_fillet_of_a_cylinder_rim_revolves_the_conic`: the removed
/// meridian has area `ab (1 - pi/4)` and first moment about the rim `a^2 b (5/6 - pi/4)`.
#[test]
fn two_distance_fillet_of_a_cylinder_rim_revolves_the_conic() {
    let (radius, height, a, b) = (11.0, 17.0, 4.0, 2.0);
    let doc = Document::default();
    let body = scx_make::cylinder(
        &Frame::WORLD,
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edge = edge_near(&body, p(-radius, 0.0, height));
    let got_body = fillet(&body, &[edge], [a, b], false).unwrap();
    let area = a * b * (1.0 - PI / 4.0);
    let moment = a * a * b * (5.0 / 6.0 - PI / 4.0);
    let want = PI * radius * radius * height - 2.0 * PI * (radius * area - moment);
    let got = vol(&got_body);
    assert!((got - want).abs() < 1e-4, "{got} vs {want}");
    assert!(solid(&got_body));
    assert!(has_edge_through(&got_body, p(0.0, radius - a, height)));
    assert!(has_edge_through(&got_body, p(0.0, radius, height - b)));
}

/// The pin refuses an edge whose faces are not straight in its section ("the selected edge
/// does not admit an exact conic blend"), and so does scx, typed and naming the edge: here the
/// straight edge where a half cylinder's flat face meets its curved side, whose section
/// square to the edge is a circle.
#[test]
fn two_distance_fillet_refuses_faces_not_straight_in_section() {
    let doc = Document::default();
    let cyl = scx_make::cylinder(
        &Frame::WORLD,
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = made::block(
        &Frame::new(
            p(0.0, -10.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(10.0), mm(20.0), mm(12.0)],
        &doc,
    )
    .unwrap()
    .body;
    let half = with_cx(|cx| scx_boolean::boolean(&cyl, &cut, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let edge = edge_near(&half, p(0.0, 5.0, 5.0));
    let got = two_distance_conic(
        &half,
        &[edge],
        [mm(1.0), mm(2.0)],
        false,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(
            got,
            Err(TraceError::Size {
                cause: SizeError::ConicNotStraight { .. },
                ..
            })
        ),
        "{got:?}"
    );
}
