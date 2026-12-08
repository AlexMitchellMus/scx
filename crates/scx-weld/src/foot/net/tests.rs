// Written for solidcorex. Apache-2.0.
//! The feet's series and the certified nets in a square corner and round a rod on a plate
//! (pin #15129's `the_feet_series_in_a_corner_are_the_leader_s`,
//! `the_feet_series_round_a_rod_hold_their_closed_forms`,
//! `the_chord_s_section_face_is_within_its_proved_bound` and
//! `the_arc_s_section_face_is_within_its_proved_bound`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{Span, extrude};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface};

use super::super::proof::{FEET_SERIES_ORDER, LegLaw};
use super::super::{BeadArc, Joint, Support};

/// A unit cube: the body the supports name, whose faces do not include theirs, so no toe
/// is read off a face's trim.
fn body(doc: Document) -> Brep {
    let p = |x, y| Point2::new(x, y);
    let r = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
    let outer = (0..4)
        .map(|i| Segment::Line {
            start: r[i],
            end: r[(i + 1) % 4],
        })
        .collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(1.0));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The joint along `curve` over `[lo, hi]` between `s1` and `s2` with their sides.
fn joint<'a>(
    body: &'a Brep,
    curve: &'a Curve,
    [lo, hi]: [f64; 2],
    supports: [(&'a Surface, f64); 2],
    legs: [f64; 2],
) -> Joint<'a> {
    let [(s1, side1), (s2, side2)] = supports;
    let support = |raw: u32, surface: &'a Surface, side: f64, leg: f64| Support {
        body,
        face: FaceId::from_raw(1000 + raw),
        surface,
        domain: surface.domain(),
        side,
        solid_front: false,
        leg,
        form: None,
        onward: std::sync::Arc::default(),
    };
    Joint {
        edge: Some(EdgeId::from_raw(0)),
        curve,
        lo,
        hi,
        closed: false,
        supports: [
            support(0, s1, side1, legs[0]),
            support(1, s2, side2, legs[1]),
        ],
        breaks: vec![lo, hi],
        within: vec![[lo, hi]],
        cuts: Vec::new(),
        owed: Owed::FootNet,
    }
}

/// The x axis, the floor z = 0 (its face toward +y) and the wall y = 0 (toward +z).
fn corner() -> (Curve, Surface, Surface) {
    let o = Point3::new(0.0, 0.0, 0.0);
    let curve = Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    let wall = Surface::Plane(Plane::new(
        Frame::new(o, Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    (curve, floor, wall)
}

/// The rod's radius.
const R: f64 = 15.0;

/// A rod of radius [`R`] about the z axis standing on a plate whose top is z = 10: the joint
/// the circle at z = 10 counter-clockwise from +x, the rod's wall (its face upward) and the
/// plate's top (its face outward).
fn rod() -> (Curve, Surface, Surface) {
    let top = Frame::new(
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let curve = Curve::Circle(Circle::new(top, Length::from_mm(R), Sense::Forward).unwrap());
    let wall =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap());
    let plate = Surface::Plane(Plane::new(top));
    (curve, wall, plate)
}

fn with_cx(f: impl FnOnce(&Brep, &Cx<'_>)) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let body = body(Document::default());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&body, &cx);
}

/// In a square corner the joint is a line and each foot runs parallel to it: the first
/// coefficient of each foot's series holds the joint's rate, and past it every
/// coefficient holds 0 and is tiny.
#[test]
fn the_feet_series_in_a_corner_are_the_joint_s() {
    with_cx(|body, cx| {
        let mut budget = cx.budget();
        let (curve, floor, wall) = corner();
        let legs = [5.0, 3.0];
        let j = joint(
            body,
            &curve,
            [0.0, 10.0],
            [(&floor, 1.0), (&wall, 1.0)],
            legs,
        );
        let (ta, tb) = (3.0, 4.0);
        let series = j
            .feet_series(legs, (ta, None), (tb, None), &mut budget, cx)
            .unwrap()
            .expect("the stretch is proved");
        for foot in &series {
            let e1 = foot[1];
            for (got, want) in [(e1.x, 1.0), (e1.y, 0.0), (e1.z, 0.0)] {
                assert!(
                    got.lo <= want + 1e-9 && want - 1e-9 <= got.hi,
                    "{got:?} {want}"
                );
            }
            for a in &foot[2..=FEET_SERIES_ORDER] {
                for c in [a.x, a.y, a.z] {
                    assert!(c.lo <= 0.0 && c.hi >= 0.0 && c.mag() < 1e-6, "{a:?}");
                }
            }
        }
    });
}

/// Round a rod of radius `R` = 15 on a plate (legs `L` = 6) the feet's series hold their
/// closed forms: the foot up the rod is the root moved up by the leg, so its coefficients
/// past the first are the joint's; the foot on the plate is the root moved out along the
/// radius, so its are the joint's times `(R + L) / R`. Over a tenth of a quarter turn each
/// enclosure meets its closed form's.
#[test]
fn the_feet_series_round_a_rod_hold_their_closed_forms() {
    with_cx(|body, cx| {
        let mut budget = cx.budget();
        let (curve, wall, plate) = rod();
        let l = 6.0;
        let quarter = core::f64::consts::FRAC_PI_2;
        let j = joint(
            body,
            &curve,
            [0.0, quarter],
            [(&wall, 1.0), (&plate, -1.0)],
            [l; 2],
        );
        let (ta, tb) = (0.45 * quarter, 0.55 * quarter);
        let series = j
            .feet_series([l; 2], (ta, None), (tb, None), &mut budget, cx)
            .unwrap()
            .expect("the stretch is proved");
        let d = j.joint_derivs(Ivl::new(ta, tb));
        let mut fact = 1.0;
        for kk in 1..=FEET_SERIES_ORDER {
            fact *= kk as f64;
            for (i, scale) in [1.0, (R + l) / R].into_iter().enumerate() {
                let a = series[i][kk];
                let e = d[kk];
                for (got, want) in [(a.x, e.x), (a.y, e.y), (a.z, e.z)] {
                    let (wlo, whi) = (want.lo * scale / fact, want.hi * scale / fact);
                    let slack = 1e-9 * (1.0 + wlo.abs().max(whi.abs()));
                    assert!(
                        got.lo <= whi + slack && wlo <= got.hi + slack,
                        "foot {i}, order {kk}: {got:?} against [{wlo}, {whi}]"
                    );
                    assert!(got.lo.is_finite() && got.hi.is_finite(), "{got:?}");
                }
            }
        }
        // the first foot is the one up the rod
        let s = j
            .station(
                0.5 * (ta + tb),
                LegLaw::whole([l; 2]),
                None,
                None,
                &mut budget,
                cx,
            )
            .unwrap();
        assert!(
            s.feet[0].z > 11.0 && s.feet[1].z < 10.0 + 1e-9,
            "{:?}",
            s.feet
        );
    });
}

/// The crown's net in a square corner and round a rod on a plate, chord and arc (convex
/// sagitta 1 and concave −0.5), is certified with a bound within the fit; at 41 parameters
/// along the joint its sides and middle lie within that bound of the true feet and the
/// section's middle there, and an arc's quarter points within it of the true arc (sampled
/// at 4000 points along it).
#[test]
fn the_crown_s_net_is_within_its_proved_bound() {
    with_cx(|body, cx| {
        let mut budget = cx.budget();
        let (line, floor, wall) = corner();
        let (circle, cyl, plate) = rod();
        let quarter = core::f64::consts::FRAC_PI_2;
        let cases = [
            (
                "corner",
                joint(
                    body,
                    &line,
                    [0.0, 10.0],
                    [(&floor, 1.0), (&wall, 1.0)],
                    [5.0, 3.0],
                ),
            ),
            (
                "rod",
                joint(
                    body,
                    &circle,
                    [0.0, quarter],
                    [(&cyl, 1.0), (&plate, -1.0)],
                    [6.0; 2],
                ),
            ),
        ];
        for (what, j) in &cases {
            let legs = j.legs();
            let (lo, hi) = (j.lo, j.hi);
            for h in [0.0, 1.0, -0.5] {
                let proof = j
                    .prove_law(LegLaw::whole(legs), lo, hi, &mut budget, cx)
                    .unwrap();
                let (net, feet, bound) = j
                    .segment(lo, hi, h, Some(&proof), None, &mut budget, cx)
                    .unwrap();
                let bound = bound.unwrap_or_else(|| panic!("{what} {h}: not certified"));
                assert!(bound <= super::super::FIT, "{what} {h}: {bound}");
                let face = Surface::Nurbs(std::sync::Arc::new(net));
                for k in 0..=40 {
                    let t = lo + (hi - lo) * f64::from(k) / 40.0;
                    let s = j
                        .station(t, LegLaw::whole(legs), None, None, &mut budget, cx)
                        .unwrap();
                    let [a, b] = s.feet;
                    let middle = if h == 0.0 {
                        a.midpoint(b)
                    } else {
                        let arc = BeadArc::new(a, b, s.tangent, a.midpoint(b) - s.root, h).unwrap();
                        let p = |v: f64| face.point(Point2::new(t, v));
                        for v in [0.25, 0.75] {
                            let q = p(v);
                            let d = (0..=4000)
                                .map(|i| arc.point(arc.turn * f64::from(i) / 4000.0).distance(q))
                                .fold(f64::INFINITY, f64::min);
                            assert!(
                                d <= bound + 1e-9,
                                "{what} {h} at {t}, v {v}: {d} past {bound}"
                            );
                        }
                        arc.point(0.5 * arc.turn)
                    };
                    for (v, want) in [(0.0, a), (0.5, middle), (1.0, b)] {
                        let got = face.point(Point2::new(t, v));
                        assert!(
                            got.distance(want) <= bound,
                            "{what} {h} at {t}, v {v}: {} past {bound}",
                            got.distance(want)
                        );
                    }
                    for (side, want) in feet.iter().zip([a, b]) {
                        let got = side.point(t, scx_nurbs::Approach::Above).unwrap();
                        let got = Point3::new(got[0], got[1], got[2]);
                        assert!(got.distance(want) <= bound, "{what} {h} side at {t}");
                    }
                }
            }
        }
    });
}
