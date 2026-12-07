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
    let end = LoftEnd::Square { weight };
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
            &Loft::new().with_ends(LoftEnd::Free, LoftEnd::Square { weight: w }),
            &mut PlainCx::new().cx(&Document::default()),
        );
        assert_eq!(weight(only_end.unwrap_err()), (End::End, w), "w {w}");
    }
}
