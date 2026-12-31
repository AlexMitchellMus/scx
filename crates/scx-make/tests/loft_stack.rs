// Written for solidcorex. Apache-2.0.
//! Lofts through sections of very different size close over each other. The skin spaced by how far
//! the sections' points move runs up, down and up again there, back past the wide section, and the
//! one spaced by height shrinks through its axis; the wall is then made of cubics from section to
//! section. On sections about one axis it is one width `w` and one height `z` of the parameter, so
//! the volume is the integral of `c w^2 z'`, worked out here from the slopes.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{PI, SQRT_2};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_make::loft::{Loft, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The shape of the sections, each about the axis and `w` from it (a square's sides).
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Circle,
    Square,
}

fn made(shape: Shape, wide: &[f64], heights: &[f64]) -> Brep {
    let (up, x) = (
        Vec3::new(0.48, 0.0, 0.877_268_487_978_452),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let sections: Vec<Section> = wide
        .iter()
        .zip(heights)
        .map(|(&w, &z)| {
            let at = Frame::new(Point3::new(3.0, -2.0, 1.0) + up * z, up, x).unwrap();
            let p = [(w, w), (-w, w), (-w, -w), (w, -w)].map(|(x, y)| Point2::new(x, y));
            let sides = match shape {
                Shape::Circle => vec![Segment::circle(Point2::ORIGIN, w, Sense::Forward)],
                Shape::Square => (0..4)
                    .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
                    .collect(),
            };
            Section::new(at, sides)
        })
        .collect();
    let doc = Document::default();
    let body = loft(&sections, &Loft::new(), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{wide:?} {heights:?}: {found:?}");
    body
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The value and the slope at `t` in `[0, 1]` of the cubic over a gap from `p` to `q` with the slopes
/// `a` and `b`.
fn cubic([p, q]: [f64; 2], [a, b]: [f64; 2], gap: f64, t: f64) -> [f64; 2] {
    let (a, b) = (a * gap, b * gap);
    let (c2, c3) = (3.0 * (q - p) - 2.0 * a - b, a + b - 2.0 * (q - p));
    [
        p + t * (a + t * (c2 + t * c3)),
        (a + t * (2.0 * c2 + 3.0 * t * c3)) / gap,
    ]
}

/// The volume of the wall of cubics, and that its height rises all the way and its width stays between
/// those of the sections beside it.
fn truth(shape: Shape, wide: &[f64], heights: &[f64]) -> f64 {
    let last = heights.len() - 1;
    let tall = heights[last] - heights[0];
    let gap = |i: usize| (heights[i + 1] - heights[i]) / tall;
    let step = |i: usize| (wide[i + 1] - wide[i]) / gap(i);
    // The farthest control point of either section, a corner of the square round it.
    let far = |i: usize| step(i).abs() * SQRT_2;
    let lean = |k: usize| {
        let share = far(k) / (far(k - 1) + far(k));
        step(k - 1) * share + step(k) * (1.0 - share)
    };
    let mut slopes = vec![[1.5 * step(0) - 0.5 * lean(1), tall]];
    for k in 1..last {
        let (g, h) = (far(k - 1), far(k));
        let most = 3.0 * g.min(h) / (lean(k).abs() * SQRT_2);
        let longer = (g.max(h) / tall).sqrt().min(most).clamp(1.0, 2.4);
        slopes.push([lean(k) * longer, tall * longer]);
    }
    slopes.push([1.5 * step(last - 1) - 0.5 * lean(last - 1), tall]);
    let at = |i: usize, t: f64| {
        let (a, b) = (slopes[i], slopes[i + 1]);
        let w = cubic([wide[i], wide[i + 1]], [a[0], b[0]], gap(i), t);
        let z = cubic([heights[i], heights[i + 1]], [a[1], b[1]], gap(i), t);
        (w[0], z[1])
    };
    let mut sum = 0.0;
    for i in 0..last {
        let (lo, hi) = (wide[i].min(wide[i + 1]), wide[i].max(wide[i + 1]));
        for k in 0..=200 {
            let (w, rise) = at(i, f64::from(k) / 200.0);
            assert!(
                rise * tall > 0.0 && w > lo - 1e-9 && w < hi + 1e-9,
                "{i} {k} {w} {rise}"
            );
        }
        // Degree 8: five Gauss points are exact.
        let (r, q) = (2.0 * (10.0_f64 / 7.0).sqrt(), 13.0 * 70.0_f64.sqrt());
        for (x, g) in [
            (0.0, 128.0 / 225.0),
            ((5.0 - r).sqrt() / 3.0, (322.0 + q) / 900.0),
            (-(5.0 - r).sqrt() / 3.0, (322.0 + q) / 900.0),
            ((5.0 + r).sqrt() / 3.0, (322.0 - q) / 900.0),
            (-(5.0 + r).sqrt() / 3.0, (322.0 - q) / 900.0),
        ] {
            let (w, rise) = at(i, 0.5 + 0.5 * x);
            sum += 0.5 * g * gap(i) * w * w * rise;
        }
    }
    let area = if shape == Shape::Circle { PI } else { 4.0 };
    area * sum
}

/// Each is also solidcore's body (pin ad0b97bd24), to a part in 1e9.
#[test]
fn a_wall_that_would_run_back_is_made_again() {
    use Shape::{Circle, Square};
    let lofts: [(Shape, &[f64], &[f64]); 7] = [
        // Past the narrow end and back over the wide section.
        (Circle, &[9.0, 30.0, 5.0, 10.0], &[0.0, 1.5, 3.0, 6.0]),
        (Circle, &[30.0, 5.0, 5.0, 30.0], &[0.0, 2.0, 20.0, 22.0]),
        // The same from the top down.
        (Circle, &[10.0, 5.0, 30.0, 9.0], &[6.0, 3.0, 1.5, 0.0]),
        (Square, &[7.0, 22.0, 5.0, 8.0], &[0.0, 3.0, 6.0, 12.0]),
        // Through its own axis and back.
        (Square, &[15.0, 4.0, 14.0], &[0.0, 2.0, 30.0]),
        (Circle, &[20.0, 4.0, 18.0], &[0.0, 2.0, 40.0]),
        (Square, &[20.0, 5.0, 18.0], &[0.0, 2.0, 40.0]),
    ];
    for (shape, wide, heights) in lofts {
        let (got, want) = (
            volume_of(&made(shape, wide, heights)),
            truth(shape, wide, heights),
        );
        let want = want.abs();
        assert!(
            (got - want).abs() < 1e-8 * want,
            "{wide:?} {heights:?}: {got} {want}"
        );
    }
}

/// A wall that does neither is the one it always was: evenly spaced sections, one skin at the lengths
/// and one at the heights.
#[test]
fn a_wall_that_rises_all_the_way_stays() {
    let lofts: [(&[f64], &[f64], f64); 3] = [
        (
            &[10.0, 24.0, 6.0, 10.0],
            &[0.0, 10.0, 20.0, 30.0],
            22_308.498_795,
        ),
        (&[15.0, 10.0, 15.0], &[0.0, 20.0, 40.0], 17_383.479_350),
        (
            &[5.0, 25.0, 25.0, 5.0],
            &[0.0, 2.0, 4.0, 6.0],
            8_388.052_385,
        ),
    ];
    for (wide, heights, want) in lofts {
        let got = volume_of(&made(Shape::Circle, wide, heights));
        assert!(
            (got - want).abs() < 1e-6,
            "{wide:?} {heights:?}: {got} {want}"
        );
    }
}

/// A disc 0.5 thick and ten times as wide as what it stands on, against the end: the wall made again
/// turns about its rim on a radius of 0.006, too tight for the check of a body (0.008), so the loft
/// is refused. solidcore refuses it too.
#[test]
fn a_rim_too_sharp_for_the_check_is_refused() {
    let circle = |z: f64, r: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Section::new(at, vec![Segment::circle(Point2::ORIGIN, r, Sense::Forward)])
    };
    let sections = [circle(0.0, 21.0), circle(9.5, 104.0), circle(10.0, 21.0)];
    let doc = Document::default();
    let refused = loft(&sections, &Loft::new(), &mut PlainCx::new().cx(&doc)).unwrap_err();
    let text = refused.to_string();
    assert!(text.contains("however they are made"), "{text}");
}
