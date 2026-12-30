// Written for solidcorex. Apache-2.0.
//! What a loft refused for crossing walls says of the crossing, where it is and how deep, and that a
//! crossing no deeper than the resolution is no reason to refuse (issue 1477).
//!
//! **Truth.** Two sections in parallel planes differ in one side only, a cubic from (0, 0) to
//! (10, y1) with the control points (0, 0), (c, 0), (10 - c, y1), (10, y1): `y1` is -3 below and 6
//! above. In `t = s - 1 / 2` both run along x at `3 (5 - c / 2 + (6 c - 20) t^2)`. For `c = 10 + e`
//! that is backwards for `|t| < t0 = sqrt(1.5 e / (120 + 18 e))`, over `b = 2 e t0` in all, while both
//! go on along y, one down and one up. The ruled wall between them holds each point (x(t), y(t)
//! (9 v - 3)): at v = 1 / 3, z = 10 / 3, it is the line y = 0, run over three times where x(t) goes
//! back. Its three layers there lie one way round below that line and the other way round above it, so
//! they cross in it, and lie over each other for the length `b`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Located, Locus};
use scx_check::{Class, Scope};
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRefusal, Section, SectionPoint, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Bezier, Segment};

const LOW: f64 = -3.0;
const HIGH: f64 = 6.0;

/// The length the cubic of `c = 10 + e` runs back for.
fn back(e: f64) -> f64 {
    2.0 * e * (1.5 * e / (120.0 + 18.0 * e)).sqrt()
}

/// The `e` whose cubic runs back for `b`.
fn with_back(b: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 5.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if back(mid) < b { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// The section at `z` whose curved side goes to `y`, drawn from its corner `first`; `mirrored` in x.
fn section(z: f64, y: f64, e: f64, first: usize, mirrored: bool) -> Section {
    let p = |x: f64, y: f64| Point2::new(if mirrored { -x } else { x }, y);
    let c = 10.0 + e;
    let mut sides = vec![
        Segment::Cubic {
            start: p(0.0, 0.0),
            c1: p(c, 0.0),
            c2: p(10.0 - c, y),
            end: p(10.0, y),
        },
        Segment::line(p(10.0, y), p(30.0, y)),
        Segment::line(p(30.0, y), p(30.0, 30.0)),
        Segment::line(p(30.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    sides.rotate_left(first);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, sides)
}

fn lofted(sections: &[Section]) -> Result<Brep, MakeError> {
    let doc = Document::default();
    loft(sections, &Loft::new(), &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

/// The area under the curved side, from y = 0 down to it, over x from 0 to 10, and the rest.
fn area(y: f64, e: f64) -> f64 {
    // The cubic's y is y1 (3 s^2 - 2 s^3); its integral over dx = x' ds with
    // x' = 3 (c (1 - s)^2 + 2 (10 - 2 c) s (1 - s) + c s^2), by Simpson's rule on a polynomial of
    // degree 5, in 64 parts.
    let c = 10.0 + e;
    let f = |s: f64| {
        let r = 1.0 - s;
        y * s * s * (3.0 - 2.0 * s) * 3.0 * (c * r * r + 2.0 * (10.0 - 2.0 * c) * s * r + c * s * s)
    };
    let n = 256;
    let h = 1.0 / f64::from(n);
    let under: f64 = (0..n)
        .map(|i| f64::from(i) * h)
        .map(|s| (f(s) + 4.0 * f(s + 0.5 * h) + f(s + h)) * h / 6.0)
        .sum();
    900.0 - under - 20.0 * y
}

#[test]
fn a_fold_says_where_it_is_and_how_deep() {
    for b in [2.0e-5, 5.0e-4, 9.0e-4, 0.03, 1.0] {
        let e = with_back(b);
        for first in 0..5 {
            for mirrored in [false, true] {
                let sections = [
                    section(0.0, LOW, e, first, mirrored),
                    section(10.0, HIGH, e, 0, mirrored),
                ];
                let got = lofted(&sections).map(|b| b.faces().count());
                let Err(error) = got else {
                    panic!("{b} {first}: {got:?}");
                };
                let text = error.to_string();
                let error_place = error.loci();
                let MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold {
                    section: 0,
                    place,
                    by,
                })) = error
                else {
                    panic!("{b} {first}: {error:?}");
                };
                assert!((by - b).abs() < 1e-3 * b, "{b} {first}: {by}");
                let x = if mirrored { -5.0 } else { 5.0 };
                let want = Point3::new(x, 0.0, 10.0 / 3.0);
                assert!(
                    place.distance(want) < 1e-6 + b,
                    "{b} {first} {mirrored}: {place:?}"
                );
                assert!(text.contains(" mm near ("), "{text}");
                assert_eq!(error_place, [Locus::Point(place)]);
            }
        }
    }
}

/// The curved side in two halves of degree 6 that stand still where they meet, `t = -r^2 / 2` before
/// the middle and `r^2 / 2` after it: the same curve, no speed at its middle, and there is no way
/// to tell from there how thin the wall is. The fold is found and placed as before.
#[test]
fn a_fold_whose_middle_stands_still_is_found() {
    // The Bezier points of c0 + c2 r^2 + c4 r^4 + c6 r^6.
    let raised = |c: [f64; 4]| {
        let over = |i: usize, k: usize| {
            let choose = |n: usize| (0..k).fold(1.0, |x, j| x * (n as f64 - j as f64));
            choose(i) / choose(6)
        };
        [0, 1, 2, 3, 4, 5, 6].map(|i| (0..4).map(|m| c[m] * over(i, 2 * m)).sum::<f64>())
    };
    let halves = |y: f64, e: f64| {
        let c = 10.0 + e;
        let (x, up) = (
            [5.0, 3.0 * (5.0 - 0.5 * c), 0.0, 6.0 * c - 20.0],
            [0.5 * y, 1.5 * y, 0.0, -2.0 * y],
        );
        [-1.0, 1.0].map(|way: f64| {
            let of = |c: [f64; 4]| {
                let h = 0.5 * way;
                raised([c[0], c[1] * h, c[2] * h * h, c[3] * h * h * h])
            };
            let (x, y) = (of(x), of(up));
            let mut points: Vec<Point2> = (0..7).map(|i| Point2::new(x[i], y[i])).collect();
            if way < 0.0 {
                points.reverse();
            }
            Segment::Bezier(Bezier::new(&points).unwrap())
        })
    };
    for b in [5.0e-4, 0.03, 1.0] {
        let e = with_back(b);
        let sections = [(0.0, LOW), (10.0, HIGH)].map(|(z, y)| {
            let whole = section(z, y, e, 0, false);
            let mut sides = halves(y, e).to_vec();
            sides.extend_from_slice(&whole.segments[1..]);
            let joins = (0..sides.len()).map(|i| i == 1).collect();
            Section::new(whole.frame, sides).with_joins(joins)
        });
        // Runs are paired by their lengths: the corners are held corner to corner.
        let corner = |segment| {
            let fraction = 0.0;
            vec![SectionPoint { segment, fraction }; 2]
        };
        let how = Loft::new().with_connectors([0, 2, 3, 4, 5].map(corner).to_vec());
        let doc = Document::default();
        let got = loft(&sections, &how, &mut PlainCx::new().cx(&doc));
        let got = got.map(|m| m.body.faces().count());
        let Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold { place, by, .. }))) =
            got
        else {
            panic!("{b}: {got:?}");
        };
        assert!((by - b).abs() < 1e-2 * b, "{b}: {by}");
        let want = Point3::new(5.0, 0.0, 10.0 / 3.0);
        assert!(place.distance(want) < 0.02, "{b}: {place:?}");
    }
}

#[test]
fn a_fold_no_deeper_than_the_resolution_is_built() {
    for b in [1e-9, 1e-7, 1e-6, 5.0e-6, 9.0e-6] {
        let e = with_back(b);
        for first in 0..5 {
            let sections = [
                section(0.0, LOW, e, first, false),
                section(10.0, HIGH, e, 0, false),
            ];
            let body = lofted(&sections).unwrap_or_else(|e| panic!("{b} {first}: {e}"));
            let doc = Document::default();
            let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{b} {first}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{b} {first}");
            let tol = RelAccuracy::new(1e-9).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let v = volume(&body, tol, &mut Scratch::new(), budget, stop);
            let v = v.unwrap().value;
            // Every slice's area is linear in v: x does not change with it, and y does so.
            let want = 5.0 * (area(LOW, e) + area(HIGH, e));
            assert!((v - want).abs() < 1e-6 * want, "{b} {first}: {v} {want}");
        }
    }
}
