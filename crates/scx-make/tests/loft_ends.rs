// Written for solidcorex. Apache-2.0.
//! A loft's square ends ([`LoftEnd::Square`]), judged against the rule written in the
//! loft's module docs: each control point leaves its section along the plane's normal with
//! the derivative `weight |Q - P| / dv`, `Q` its neighbour on the next section and `dv` the
//! chord-length parameter step. So the speed at a corner is that corner's own chord, a
//! rational row leaves along the normal at every `u`, the parameters are the chord lengths,
//! and a weight that would overflow the derivative never gives a body.
//!
//! Ported from the pin's sweep `tests/skin_ends.rs` (research 81 §31); every expected value
//! is the closed form of that rule, not the pin's output.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::loft::{End, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, Section, loft};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_planar::Segment;
use scx_surface::Surface;

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half-side `h` about `(cx, cy)`, counter-clockwise.
fn square(h: f64, cx: f64, cy: f64) -> Vec<Segment> {
    let p = [
        Point2::new(cx - h, cy - h),
        Point2::new(cx + h, cy - h),
        Point2::new(cx + h, cy + h),
        Point2::new(cx - h, cy + h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

fn run(
    sections: &[Section],
    weight: f64,
) -> Result<scx_make::Made<LoftFaces>, scx_make::MakeError> {
    let end = LoftEnd::Square { weight, order: 1 };
    loft(
        sections,
        &Loft::new().with_ends(end, end),
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS wall: {other:?}"),
    }
}

/// A wall's piece of the skin; `None` for a wall that is flat, so its plane (WR-782).
fn skin_of(body: &Brep, f: FaceId) -> Option<NurbsSurface<3>> {
    match body.face(f).unwrap().surface() {
        Surface::Plane(_) => None,
        _ => Some(nurbs_of(body, f)),
    }
}

/// The side to evaluate from at `x` in `[lo, hi]`: from inside the domain.
fn side(x: f64, lo: f64, hi: f64) -> Approach {
    if x >= hi || (x > lo && x - lo > hi - x) {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The point and the derivative along `v` of `s` at `(u, v)`.
fn point_and_sv(s: &NurbsSurface<3>, u: f64, v: f64) -> (Vec3, Vec3) {
    let d = s.domain();
    let sides = [side(u, d.x_min(), d.x_max()), side(v, d.y_min(), d.y_max())];
    let j = s.jet::<1>([u, v], sides).unwrap();
    (
        Vec3::from_array(j.get(0, 0).unwrap()),
        Vec3::from_array(j.get(0, 1).unwrap()),
    )
}

fn assert_along_z(sv: Vec3, what: &str) {
    let sideways = (sv.x * sv.x + sv.y * sv.y).sqrt();
    assert!(sv.z > 0.0, "{what}: {sv:?} does not go up");
    assert!(
        sideways <= 1e-9 * sv.z,
        "{what}: {sv:?} is not along the normal"
    );
}

#[test]
fn each_point_takes_its_own_length() {
    // Two squares whose corners are different distances apart: the speed leaving each corner
    // is the weight times that corner's own chord (over the parameter range, 1 step).
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(10.0), square(10.0, 5.0, 0.0)),
    ];
    for w in [0.5, 1.0, 2.0] {
        let m = run(&sections, w).unwrap();
        assert_eq!(m.faces.walls.len(), 4);
        let mut chords = Vec::new();
        // The wall from x = -5 to x = -5 is flat, so its plane (WR-782); the others bend.
        for &f in &m.faces.walls {
            let Some(s) = skin_of(&m.body, f) else {
                continue;
            };
            let d = s.domain();
            let (v0, v1) = (d.y_min(), d.y_max());
            for u in [d.x_min(), d.x_max()] {
                let (p, sv) = point_and_sv(&s, u, v0);
                let (q, _) = point_and_sv(&s, u, v1);
                let chord = (q - p).length();
                assert_along_z(sv, "start");
                let want = w * chord / (v1 - v0);
                assert!(
                    (sv.length() - want).abs() <= 1e-9 * want,
                    "w {w}: |S_v| {} vs {want}",
                    sv.length()
                );
                chords.push(chord);
            }
        }
        // The corners are not all alike (chords 125^0.5 and 15), so the check tells a
        // per-point length from one shared length.
        let (lo, hi) = chords
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &c| (a.min(c), b.max(c)));
        assert!(hi - lo > 1.0, "{chords:?}");
    }
}

#[test]
fn given_parameters_set_the_speed() {
    // Like circles at heights 0, 2 and 8 (curved walls: like squares' would be flat, so
    // planes, WR-782): every column's chords are 2 and 6, so the
    // chord-length parameters are 0, 1/4, 1 of the range, and the start speed is the weight
    // times 2 over a quarter of the range.
    let sections = [
        Section::new(level(0.0), circle(3.0)),
        Section::new(level(2.0), circle(3.0)),
        Section::new(level(8.0), circle(3.0)),
    ];
    for w in [1.0, 3.0] {
        let m = run(&sections, w).unwrap();
        for &f in &m.faces.walls {
            let s = nurbs_of(&m.body, f);
            let d = s.domain();
            let range = d.y_max() - d.y_min();
            for u in [d.x_min(), d.mid().x, d.x_max()] {
                let (_, sv) = point_and_sv(&s, u, d.y_min());
                assert_along_z(sv, "start");
                let want = w * 2.0 / 0.25;
                assert!(
                    (sv.length() * range - want).abs() <= 1e-9 * want,
                    "w {w}: {} vs {want}",
                    sv.length() * range
                );
                // And it leaves the last section at the weight times 6 over three quarters.
                let (_, se) = point_and_sv(&s, u, d.y_max());
                assert_along_z(se, "end");
                let want = w * 6.0 / 0.75;
                assert!(
                    (se.length() * range - want).abs() <= 1e-9 * want,
                    "w {w}: {} vs {want}",
                    se.length() * range
                );
            }
        }
    }
}

#[test]
fn rational_sections_leave_along_the_direction_everywhere() {
    // Circles are rational rows: held on the rows' weights, the boundary derivative is
    // along the normal at every u, not only at the control points.
    let sections = [
        Section::new(level(0.0), circle(2.0)),
        Section::new(level(3.0), circle(2.0)),
        Section::new(level(7.0), circle(3.0)),
    ];
    let m = run(&sections, 1.0).unwrap();
    for &f in &m.faces.walls {
        let s = nurbs_of(&m.body, f);
        assert!(s.weights().is_some(), "the circle rows are rational");
        let d = s.domain();
        for k in 0..=40 {
            let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 40.0;
            let (_, sv) = point_and_sv(&s, u, d.y_min());
            assert_along_z(sv, &format!("start at u {u}"));
            let (_, se) = point_and_sv(&s, u, d.y_max());
            assert_along_z(se, &format!("end at u {u}"));
        }
    }
}

#[test]
fn an_overflowing_end_is_refused_not_made() {
    // A finite weight whose derivative overflows (f64::MAX times a chord of 5 over the step)
    // gives no body, refused by name as the end's weight (research 81 §31, §39), from the
    // first end that overflows.
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(5.0), square(5.0, 0.0, 0.0)),
    ];
    let weight = |e: scx_make::MakeError| match e {
        scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Weight { end, value })) => {
            (end, value)
        }
        other => panic!("{other:?}"),
    };
    for w in [f64::MAX, f64::MAX / 4.0] {
        assert_eq!(
            weight(run(&sections, w).unwrap_err()),
            (End::Start, w),
            "w {w}"
        );
        let only_end = loft(
            &sections,
            &Loft::new().with_ends(
                LoftEnd::Free,
                LoftEnd::Square {
                    weight: w,
                    order: 1,
                },
            ),
            &mut PlainCx::new().cx(&Document::default()),
        );
        assert_eq!(weight(only_end.unwrap_err()), (End::End, w), "w {w}");
    }
}

/// A square end of `order` with `weight`.
fn square_of(weight: f64, order: usize) -> LoftEnd {
    LoftEnd::Square { weight, order }
}

/// The derivatives along `v` of `s` at `(u, v)`, to the third.
fn across(s: &NurbsSurface<3>, u: f64, v: f64) -> [Vec3; 4] {
    let d = s.domain();
    let sides = [side(u, d.x_min(), d.x_max()), side(v, d.y_min(), d.y_max())];
    let j = s.jet::<3>([u, v], sides).unwrap();
    [0, 1, 2, 3].map(|k| Vec3::from_array(j.get(0, k).unwrap()))
}

// The pin's `skin_ends::higher_orders_leave_on_the_prism` (#27501): circles (rational rows) at
// z = 0, 3 and 7, the last larger; the start fixes two derivatives, the end three. Along the
// whole of both end sections the skin leaves along z with no bend across the section (G2 with
// the prism, the extrusion of the section along z), and at the end with no change of that
// bend either (G3). The skin is quartic across the sections (degree order + 1).
#[test]
fn higher_orders_leave_on_the_prism() {
    let sections = [
        Section::new(level(0.0), circle(2.0)),
        Section::new(level(3.0), circle(2.0)),
        Section::new(level(7.0), circle(3.0)),
    ];
    let m = loft(
        &sections,
        &Loft::new().with_ends(square_of(0.7, 2), square_of(1.2, 3)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert!(!m.faces.walls.is_empty());
    for &f in &m.faces.walls {
        let s = nurbs_of(&m.body, f);
        assert!(s.weights().is_some(), "the circle rows are rational");
        assert_eq!(s.degree(scx_nurbs_surface::ParamAxis::V), 4);
        let d = s.domain();
        for k in 0..=8 {
            let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(k) / 8.0;
            let [_, d1, d2, _] = across(&s, u, d.y_min());
            assert_along_z(d1, &format!("start at u {u}"));
            assert!(d2.length() <= 1e-9 * d1.length(), "start {u}: {d2:?}");
            // (the third is free at the start: two derivatives fixed)
            let [_, d1, d2, d3] = across(&s, u, d.y_max());
            assert_along_z(d1, &format!("end at u {u}"));
            assert!(d2.length() <= 1e-9 * d1.length(), "end {u}: {d2:?}");
            assert!(d3.length() <= 1e-9 * d1.length(), "end {u}: {d3:?}");
        }
    }
}

// The pin's `skin_ends::a_second_order_end_keeps_the_tangent_s_length` (#27501): squares 4
// apart and 3 aside (every corner's chord 5); the start fixes two derivatives with weight 0.9,
// the end one with weight 1.8. The first derivative is the weight times the corner's speed (its
// chord over the parameter range) along z at both ends, as with a tangent alone; the second
// vanishes at the start.
#[test]
fn a_second_order_end_keeps_the_tangent_s_length() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(4.0), square(5.0, 3.0, 0.0)),
    ];
    let m = loft(
        &sections,
        &Loft::new().with_ends(square_of(0.9, 2), square_of(1.8, 1)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let mut bent = 0;
    for &f in &m.faces.walls {
        // The walls along x are flat, so planes (WR-782).
        let Some(s) = skin_of(&m.body, f) else {
            continue;
        };
        bent += 1;
        assert_eq!(s.degree(scx_nurbs_surface::ParamAxis::V), 3);
        let d = s.domain();
        let range = d.y_max() - d.y_min();
        for u in [d.x_min(), d.mid().x, d.x_max()] {
            let [_, d1, d2, _] = across(&s, u, d.y_min());
            assert_along_z(d1, "start");
            assert!((d1.length() * range - 0.9 * 5.0).abs() < 1e-9, "{d1:?}");
            assert!(d2.length() * range * range < 1e-9, "{d2:?}");
            let [_, d1, _, _] = across(&s, u, d.y_max());
            assert_along_z(d1, "end");
            assert!((d1.length() * range - 1.8 * 5.0).abs() < 1e-9, "{d1:?}");
        }
    }
    assert_eq!(bent, 2);
}

// The pin's `skin_ends::an_order_outside_one_to_three_is_refused` and ops
// `a_loft_s_hostile_ends_are_refused` (#27501): an order outside 1 to 3 is refused by name at
// either end, before any skin.
#[test]
fn an_order_outside_one_to_three_is_refused() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(5.0), square(5.0, 0.0, 0.0)),
    ];
    for order in [0, 4, usize::MAX] {
        for (ends, which) in [
            ([square_of(1.0, order), LoftEnd::Free], End::Start),
            ([square_of(1.0, 1), square_of(1.0, order)], End::End),
        ] {
            let e = loft(
                &sections,
                &Loft::new().with_ends(ends[0], ends[1]),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap_err();
            match e {
                scx_make::MakeError::Loft(LoftError::Refused(LoftRefusal::Order {
                    end,
                    order: o,
                })) => assert_eq!((end, o), (which, order)),
                other => panic!("{other:?}"),
            }
        }
    }
    assert_eq!(scx_make::loft::SQUARE_MOST_ORDER, 3);
}
