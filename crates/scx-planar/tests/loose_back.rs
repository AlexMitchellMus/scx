// Written for solidcorex. Apache-2.0.
//! The way back from checked to loose profile data (PF1638): `Segment::to_loose` gives the
//! loose segments that are the same curve, and `Segment::from_loose` reads them back as the
//! same checked segment: bit for bit where the loose form holds the same data, within the
//! rounding of an angle where it holds angles (arcs, circles) or an ellipse's pieces.
#![allow(clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Bezier, Seg2, Segment, SegmentKind};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap_or(Resolution::DEFAULT)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn checked(seg: &Seg2) -> Segment {
    match Segment::from_loose(seg, res()) {
        Ok(s) => s,
        Err(e) => panic!("{seg:?} makes a segment: {e:?}"),
    }
}

/// `seg` made checked and back: one loose segment.
fn there_and_back(seg: &Seg2) -> Seg2 {
    match checked(seg).to_loose()[..] {
        [one] => one,
        ref more => panic!("{seg:?} comes back as one piece, not {more:?}"),
    }
}

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn near_point(a: Point2, b: Point2, tol: f64) -> bool {
    near(a.x, b.x, tol) && near(a.y, b.y, tol)
}

/// The rational quadratic's point at `s`.
fn conic_at(a: Point2, apex: Point2, b: Point2, w: f64, s: f64) -> Point2 {
    let (b0, b1, b2) = ((1.0 - s) * (1.0 - s), 2.0 * w * s * (1.0 - s), s * s);
    let d = b0 + b1 + b2;
    p(
        (b0 * a.x + b1 * apex.x + b2 * b.x) / d,
        (b0 * a.y + b1 * apex.y + b2 * b.y) / d,
    )
}

/// How far `q` is from the ellipse `centre + major cos φ + ratio perp(major) sin φ`, as the
/// implicit form's value (0 on it), relative.
fn off_ellipse(centre: Point2, major: Vec2, ratio: f64, q: Point2) -> f64 {
    let d = q - centre;
    let a2 = major.dot(major);
    let x = d.dot(major) / a2;
    let y = d.dot(major.perp()) / (a2 * ratio);
    (x * x + y * y - 1.0).abs()
}

#[test]
fn lines_cubics_held_conics_and_beziers_come_back_bit_for_bit() {
    let five = match Bezier::new(&[
        p(0.0, 0.0),
        p(1.0, 2.0),
        p(2.0, -1.0),
        p(3.0, 2.5),
        p(4.0, 0.5),
        p(5.0, 1.0),
    ]) {
        Ok(b) => b,
        Err(e) => panic!("a Bézier of degree 5: {e:?}"),
    };
    let loose = [
        Seg2::Line {
            a: p(0.1, 0.2),
            b: p(3.7, -1.3),
        },
        Seg2::Cubic {
            p0: p(0.0, 0.0),
            p1: p(1.0, 1.0),
            p2: p(2.0, 1.0),
            p3: p(3.0, 0.0),
        },
        // a hyperbola's arc, always held as its rational form
        Seg2::Conic {
            a: p(0.0, 0.0),
            apex: p(1.0, 1.0),
            b: p(2.0, 0.0),
            w: 2.5,
        },
        Seg2::Bezier(five),
    ];
    for seg in &loose {
        assert_eq!(there_and_back(seg), *seg);
    }
    assert_eq!(checked(&loose[2]).kind(), SegmentKind::Conic);
    assert_eq!(checked(&loose[3]).kind(), SegmentKind::Bezier);
}

#[test]
fn arcs_come_back_within_the_rounding_of_their_angles() {
    let cases = [
        (2.0, 0.3, 1.2),
        (2.0, 0.3, -1.2),
        (0.5, -2.9, 4.0),
        (7.25, 3.0, -5.5),
        (1.0, PI, PI),
    ];
    for (radius, start, sweep) in cases {
        let seg = Seg2::Arc {
            centre: p(1.5, -0.5),
            radius,
            start,
            sweep,
        };
        let back = there_and_back(&seg);
        let Seg2::Arc {
            centre: c2,
            radius: r2,
            start: s2,
            sweep: w2,
        } = back
        else {
            panic!("{seg:?} comes back an arc, not {back:?}");
        };
        assert_eq!(c2, p(1.5, -0.5));
        assert!(
            near(r2, radius, 4.0 * f64::EPSILON * radius),
            "{seg:?} -> {back:?}"
        );
        // the start angle within rounding, either side of the cut at π
        let turn = (s2 - start).rem_euclid(TAU);
        assert!(turn.min(TAU - turn) <= 1e-14, "{seg:?} -> {back:?}");
        assert!(near(w2, sweep, 1e-14), "{seg:?} -> {back:?}");
        // and again checked, the same arc
        let (a, b) = (checked(&seg), checked(&back));
        assert!(near_point(a.start(), b.start(), 1e-14 * radius));
        assert!(near_point(a.end(), b.end(), 1e-14 * radius));
    }
}

#[test]
fn a_circle_comes_back_a_whole_turn_from_its_seam() {
    for sweep in [TAU, -TAU] {
        let seg = Seg2::Arc {
            centre: p(-3.0, 4.0),
            radius: 2.0,
            start: FRAC_PI_2,
            sweep,
        };
        let circle = checked(&seg);
        assert_eq!(circle.kind(), SegmentKind::Circle);
        let back = there_and_back(&seg);
        let Seg2::Arc {
            centre,
            radius,
            start,
            sweep: w,
        } = back
        else {
            panic!("a circle comes back an arc, not {back:?}");
        };
        assert_eq!((centre, radius, w), (p(-3.0, 4.0), 2.0, sweep));
        assert!(near(start, FRAC_PI_2, 1e-15), "{back:?}");
        let again = checked(&back);
        assert_eq!(again.kind(), SegmentKind::Circle);
        assert!(near_point(again.start(), circle.start(), 1e-15));
    }
}

#[test]
fn a_degenerate_arc_stays_an_arc_of_no_sweep() {
    let seg = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(1.0, 0.0), Sense::Forward);
    let back = seg.to_loose();
    assert!(
        matches!(back[..], [Seg2::Arc { sweep, .. }] if sweep == 0.0),
        "{back:?}"
    );
}

#[test]
fn an_ellipse_arc_comes_back_as_its_conic_pieces() {
    let (centre, major, ratio) = (p(1.0, 2.0), Vec2::new(3.0, 1.0), 0.4);
    let at = |phi: f64| {
        let (s, c) = scx_num::fmath::sin_cos(phi);
        centre + major * c + major.perp() * (ratio * s)
    };
    // (start angle, end angle, sense, pieces)
    let cases = [
        (0.2, 1.4, Sense::Forward, 1),
        (0.2, 2.9, Sense::Forward, 1),
        (0.5, -0.4, Sense::Forward, 2),
        (2.0, -2.5, Sense::Reversed, 2),
        (0.0, -0.1, Sense::Forward, 2),
    ];
    for (a0, a1, sense, pieces) in cases {
        let seg = Segment::ellipse(centre, major, ratio, [at(a0), at(a1)], sense);
        let loose = seg.to_loose();
        assert_eq!(loose.len(), pieces, "{seg:?}: {loose:?}");
        let mut from = seg.start();
        for piece in &loose {
            let Seg2::Conic { a, apex, b, w } = *piece else {
                panic!("an ellipse arc's piece is a conic, not {piece:?}");
            };
            // end to end, the first start and the last end the segment's own
            assert_eq!(a, from);
            from = b;
            assert!(w > 0.0 && w < 1.0, "{piece:?}");
            for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let q = conic_at(a, apex, b, w, s);
                assert!(
                    off_ellipse(centre, major, ratio, q) < 1e-14,
                    "{piece:?} at {s}"
                );
            }
            // each piece reads back as an arc of the same ellipse, running the same way
            let back = checked(piece);
            assert_eq!(back.kind(), SegmentKind::Ellipse, "{piece:?}");
            let mid = back.point_at(0.5);
            // A rounding bound, not a tolerance: the conic's ellipse is built from the apex
            // (the pin's b162f86ea8: about 8 operations for the centre's offset and the
            // displacements, 1 to place the centre, 2 to scale them, about 12 for the axes, 6
            // to read the midpoint back: k = 32), each rounding within EPSILON of the
            // ellipse's size `|centre| + |major|`; a point off by d leaves the implicit form
            // off by about 2 d / minor. Measured 2.1e-14 against 6.1e-14 here (was a fixed
            // 1e-14 for the world-sum construction); far inside the segment's resolution.
            let scale = centre.to_vec().length() + major.length();
            let rounding = 2.0 * 32.0 * f64::EPSILON * scale / (ratio * major.length());
            let off = off_ellipse(centre, major, ratio, mid);
            assert!(off < rounding, "{back:?}: {off} vs {rounding}");
            // a counter-clockwise arc bulges to the right of its chord
            let turn = (b - a).cross(mid - a);
            assert_eq!(turn < 0.0, sense == Sense::Forward, "{piece:?}");
        }
        assert_eq!(from, seg.end());
    }
}

#[test]
fn a_conic_that_is_an_ellipse_arc_comes_back_the_same_curve() {
    let seg = Seg2::Conic {
        a: p(0.0, 0.0),
        apex: p(1.0, 1.5),
        b: p(2.5, 0.0),
        w: 0.6,
    };
    let ellipse = checked(&seg);
    assert_eq!(ellipse.kind(), SegmentKind::Ellipse);
    let back = there_and_back(&seg);
    let Seg2::Conic { a, apex, b, w } = back else {
        panic!("comes back a conic, not {back:?}");
    };
    assert_eq!((a, b), (p(0.0, 0.0), p(2.5, 0.0)));
    // one rational quadratic between two ends with given end tangents is one conic: the same
    // apex and weight within rounding
    assert!(near_point(apex, p(1.0, 1.5), 1e-13), "{back:?}");
    assert!(near(w, 0.6, 1e-13), "{back:?}");
}

#[test]
fn a_parabola_comes_back_as_the_cubic_it_is_held_as() {
    let seg = Seg2::Bezier(
        match Bezier::new(&[p(0.0, 0.0), p(1.0, 2.0), p(2.0, 0.0)]) {
            Ok(b) => b,
            Err(e) => panic!("a Bézier of degree 2: {e:?}"),
        },
    );
    let back = there_and_back(&seg);
    let Seg2::Cubic { p0, p3, .. } = back else {
        panic!("a parabola is held as its cubic, not {back:?}");
    };
    assert_eq!((p0, p3), (p(0.0, 0.0), p(2.0, 0.0)));
    let cubic = checked(&back);
    for s in [0.25, 0.5, 0.75] {
        let q = conic_at(p(0.0, 0.0), p(1.0, 2.0), p(2.0, 0.0), 1.0, s);
        assert!(near_point(cubic.point_at(s), q, 1e-15), "{s}");
    }
}
