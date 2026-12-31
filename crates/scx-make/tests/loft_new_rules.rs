// Written for solidcorex. Apache-2.0.
//! The two rules of a new loft (`docs/17-loft-decisions.md`): spaced by points on the curves of its
//! sections, and, capped curve by curve, its ends by a cubic; and that a loft made before is made
//! again as it was, against bodies written by earlier versions.
//!
//! Volumes marked solidcore's are its answers on the same input, at the pin ad0b97bd24.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_capped, loft_piecewise,
    loft_uncapped,
};
use scx_make::{MakeError, PatchSide};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_record::{Limits, read_text, write_text};

const NEW: LoftRules = LoftRules::for_new_loft();
const SAVED: LoftRules = LoftRules::as_saved();
/// What a loft made by solidcore at the pin is made again by.
const PINS: LoftRules = SAVED.with_curve_spacing(true).with_cubic_ends(true);

type Case = (&'static str, [f64; 3], [f64; 3], u32, f64, bool);

/// The lofts of the record: a name, the sections' widths and heights, how many arcs a circle is drawn in
/// (0: a square), where its first arc starts, and whether it is lofted curve by curve.
const CASES: [Case; 6] = [
    ("whole", [20.0, 10.0, 20.0], [0.0, 5.0, 40.0], 1, 0.0, false),
    (
        "thirds",
        [20.0, 10.0, 20.0],
        [0.0, 5.0, 40.0],
        3,
        0.613,
        false,
    ),
    (
        "squares",
        [15.0, 9.0, 12.0],
        [0.0, 12.0, 30.0],
        0,
        0.0,
        false,
    ),
    (
        "whole_curves",
        [20.0, 16.0, 20.0],
        [0.0, 8.0, 160.0],
        1,
        0.0,
        true,
    ),
    (
        "thirds_curves",
        [12.0, 16.0, 9.0],
        [0.0, 10.0, 31.0],
        3,
        1.226,
        true,
    ),
    (
        "squares_curves",
        [15.0, 9.0, 12.0],
        [0.0, 12.0, 30.0],
        0,
        0.0,
        true,
    ),
];

fn flat(w: f64, z: f64, arcs: u32, from: f64) -> Section {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let on = |k: u32| {
        let t = from + TAU * f64::from(k) / f64::from(arcs);
        Point2::new(w * fmath::cos(t), w * fmath::sin(t))
    };
    let p = [[w, w], [-w, w], [-w, -w], [w, -w]].map(|[x, y]| Point2::new(x, y));
    let sides = match arcs {
        0 => (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect(),
        1 => vec![Segment::circle_seamed_at(Point2::ORIGIN, w, on(0), Sense::Forward).unwrap()],
        n => (0..n)
            .map(|k| Segment::arc(Point2::ORIGIN, on(k), on((k + 1) % n), Sense::Forward))
            .collect(),
    };
    Section::new(frame, sides)
}

fn curves(w: f64, z: f64, arcs: u32, from: f64) -> Vec<PatchSide> {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let p = [[w, w], [-w, w], [-w, -w], [w, -w]].map(|[x, y]| Point3::new(x, y, z));
    let round = Circle::new(frame, Length::from_mm(w), Sense::Forward).unwrap();
    let on = |k: u32| from + TAU * f64::from(k) / f64::from(arcs);
    match arcs {
        0 => (0..4)
            .map(|i| {
                let line = Line::new(p[i], p[(i + 1) % 4] - p[i]).unwrap();
                PatchSide::new(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
            })
            .collect(),
        n => (0..n)
            .map(|k| {
                PatchSide::new(
                    Curve::Circle(round),
                    Extent1d::new(on(k), on(k + 1)).unwrap(),
                )
            })
            .collect(),
    }
}

fn stack(w: &[f64], z: &[f64], arcs: u32, from: f64) -> Vec<Section> {
    let each = w.iter().zip(z);
    each.map(|(&w, &z)| flat(w, z, arcs, from)).collect()
}

fn rings(w: &[f64], z: &[f64], arcs: u32, from: f64) -> Vec<Vec<PatchSide>> {
    let each = w.iter().zip(z);
    each.map(|(&w, &z)| curves(w, z, arcs, from)).collect()
}

fn solid(sections: &[Section], rules: LoftRules) -> Result<Brep, MakeError> {
    let doc = Document::default();
    Ok(loft(sections, &Loft::new(rules), &mut PlainCx::new().cx(&doc))?.body)
}

fn capped(sections: &[Vec<PatchSide>], degree: usize, rules: LoftRules) -> Result<Brep, MakeError> {
    let doc = Document::default();
    Ok(loft_capped(sections, degree, rules, &mut PlainCx::new().cx(&doc))?.body)
}

/// The volume of `body`, which the full check finds nothing in.
#[track_caller]
fn volume_of(body: &Brep) -> f64 {
    let doc = Document::default();
    let found = check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let within = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    volume(body, within, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[track_caller]
fn is(got: f64, expected: f64) {
    assert!(
        (got / expected - 1.0).abs() < 1e-9,
        "{got}, expected {expected}"
    );
}

/// The solid turned by the parabola through three circles' radii and heights, at parameters as far
/// apart as the points of the circles are.
fn turned(r: [f64; 3], z: [f64; 3]) -> f64 {
    let step = |i: usize| fmath::hypot(r[i + 1] - r[i], z[i + 1] - z[i]);
    let t = step(0) / (step(0) + step(1));
    let parabola = |y: [f64; 3]| {
        let square = (y[1] - y[0] - (y[2] - y[0]) * t) / (t * t - t);
        [y[0], y[2] - y[0] - square, square]
    };
    let ([a, b, c], [_, p, q]) = (parabola(r), parabola(z));
    // pi r^2 dz: r^2 by its powers, times p + 2 q v
    let square = [
        a * a,
        2.0 * a * b,
        b * b + 2.0 * a * c,
        2.0 * b * c,
        c * c,
        0.0,
    ];
    let sum: f64 = (0..6)
        .map(|k| {
            let before = if k == 0 { 0.0 } else { square[k - 1] };
            (square[k] * p + 2.0 * q * before) / (k as f64 + 1.0)
        })
        .sum();
    PI * sum
}

/// Two profiles whose parabola rises all the way: the volume worked out from it.
#[test]
fn a_new_loft_is_spaced_by_the_circles_and_not_by_their_control_points() {
    for (r, z, saved) in [
        ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0], 17_876.631),
        ([20.0, 16.0, 20.0], [0.0, 8.0, 160.0], 45_279.915),
    ] {
        is(
            volume_of(&solid(&stack(&r, &z, 1, 0.0), NEW).unwrap()),
            turned(r, z),
        );
        is(
            volume_of(&capped(&rings(&r, &z, 1, 0.0), 3, NEW).unwrap()),
            turned(r, z),
        );
        let old = volume_of(&solid(&stack(&r, &z, 1, 0.0), SAVED).unwrap());
        assert!((old - saved).abs() < 1e-3, "{old}");
    }
}

/// The narrow neck: 0.52 wide by the control points where 24 is drawn, and 24 by the curves. The
/// volume is solidcore's.
#[test]
fn a_neck_stays_as_wide_as_drawn() {
    let sections = stack(&[20.0, 12.0, 20.0], &[0.0, 16.0, 160.0], 1, 0.0);
    for rules in [NEW, PINS, SAVED.with_curve_spacing(true)] {
        is(
            volume_of(&solid(&sections, rules).unwrap()),
            116_156.349_175_928,
        );
    }
    let old = volume_of(&solid(&sections, SAVED).unwrap());
    assert!((old - 40_923.765).abs() < 1e-3, "{old}");
}

/// The same circles whole, in halves, thirds, quarters and sixths, and started elsewhere: one volume,
/// whichever way up, and walls alone built as the solid's.
#[test]
fn how_a_circle_is_drawn_does_not_change_a_new_loft() {
    let (r, z) = ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]);
    let (back, down) = ([20.0, 10.0, 20.0], [0.0, 35.0, 40.0]);
    for arcs in [1, 2, 3, 4, 6] {
        for from in [0.0, 0.613, 1.226, 1.9, FRAC_PI_2, PI] {
            is(
                volume_of(&solid(&stack(&r, &z, arcs, from), NEW).unwrap()),
                turned(r, z),
            );
        }
        is(
            volume_of(&capped(&rings(&r, &z, arcs, 0.613), 3, NEW).unwrap()),
            turned(r, z),
        );
        is(
            volume_of(&solid(&stack(&back, &down, arcs, 0.0), NEW).unwrap()),
            turned(r, z),
        );
    }
    let old = |arcs| volume_of(&solid(&stack(&r, &z, arcs, 0.0), SAVED).unwrap());
    assert!((old(1) / old(3) - 1.0).abs() > 0.01);
}

/// The walls alone and the loft piece by piece are spaced as the solid is.
#[test]
fn the_other_ways_to_make_a_loft_take_the_same_rule() {
    let sections = stack(&[20.0, 10.0, 20.0], &[0.0, 5.0, 40.0], 3, 0.0);
    let doc = Document::default();
    let walls = |rules| {
        let of = |b: &Brep| {
            let nets = b.faces().filter_map(|f| match f.surface() {
                scx_surface::Surface::Nurbs(n) => Some(n.points().clone()),
                _ => None,
            });
            nets.collect::<Vec<_>>()
        };
        let mut plain = PlainCx::new();
        let sheet = loft_uncapped(&sections, &Loft::new(rules), &mut plain.cx(&doc)).unwrap();
        let pieces = loft_piecewise(&sections, rules, &mut plain.cx(&doc)).unwrap();
        [
            of(&solid(&sections, rules).unwrap()),
            of(&sheet.body),
            of(&pieces.body),
        ]
    };
    let ([solid, sheet, pieces], [old, ..]) = (walls(NEW), walls(SAVED));
    assert!(solid.len() == 3 && solid != old);
    assert_eq!(solid, sheet);
    assert_eq!(solid, pieces);
}

/// `side` as a spline: a line with its weights all `w`, a quarter turn of a circle at most by the
/// usual weights times `w`.
fn copy(side: &PatchSide, w: f64) -> PatchSide {
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let on = side.interval;
    let (knots, points, weights) = match &side.curve {
        Curve::Circle(c) => {
            let (r, half) = (c.radius().mm(), 0.5 * (on.max() - on.min()));
            let at = |t: f64, r: f64| {
                let o = c.frame().origin();
                [o.x + r * fmath::cos(t), o.y + r * fmath::sin(t), o.z]
            };
            let middle = at(on.min() + half, r / fmath::cos(half));
            (
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
                vec![at(on.min(), r), middle, at(on.max(), r)],
                vec![w, w * fmath::cos(half), w],
            )
        }
        Curve::Line(l) => {
            let ends = [on.min(), on.max()].map(|t| l.point(t).to_array());
            (
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]),
                ends.to_vec(),
                vec![w; 2],
            )
        }
        other => panic!("{other:?}"),
    };
    let curve = NurbsCurve::new(knots.unwrap(), points, Some(weights)).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(curve)), unit)
}

/// Spline copies of circles and of squares, with the weights scaled, are lofted as what they copy.
#[test]
fn a_spline_copy_gives_the_same_loft() {
    for (w, z, arcs) in [
        ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0], 4),
        ([15.0, 9.0, 12.0], [0.0, 12.0, 30.0], 0),
        ([20.0, 18.0, 10.0], [0.0, 9.5, 10.0], 0),
    ] {
        let drawn = rings(&w, &z, arcs, 0.0);
        let expected = volume_of(&capped(&drawn, 3, NEW).unwrap());
        for weight in [1.0, 2.5] {
            let copies: Vec<Vec<PatchSide>> = drawn
                .iter()
                .map(|s| s.iter().map(|side| copy(side, weight)).collect())
                .collect();
            is(volume_of(&capped(&copies, 3, NEW).unwrap()), expected);
        }
    }
}

/// Squares keep their spacing. Curve by curve, an end that would dip leaves by a cubic when asked, as
/// in solidcore, whose volume it is; a lower degree asked for stays.
#[test]
fn the_ends_of_a_capped_loft_are_a_rule_of_their_own() {
    let plain = stack(&[15.0, 9.0, 12.0], &[0.0, 12.0, 30.0], 0, 0.0);
    let text = |b: &Brep| write_text(b).unwrap();
    assert_eq!(
        text(&solid(&plain, NEW).unwrap()),
        text(&solid(&plain, SAVED).unwrap())
    );
    // corners at 20, 18 and 10 from the axis
    let w = [20.0, 18.0, 10.0].map(|w| w * FRAC_1_SQRT_2);
    let dips = rings(&w, &[0.0, 9.5, 10.0], 0, 0.0);
    let by = |degree, rules| volume_of(&capped(&dips, degree, rules).unwrap());
    let ends = SAVED.with_cubic_ends(true);
    assert!((by(3, SAVED) - 7_939.1).abs() < 0.1 && (by(3, ends) - 8_260.9).abs() < 0.1);
    for rules in [NEW, PINS, ends] {
        is(by(3, rules), by(3, ends));
        is(by(2, rules), by(2, SAVED));
    }
    is(by(3, SAVED.with_curve_spacing(true)), by(3, SAVED));
}

/// Two ways to space the same sections are refused by name on every route, whatever the sections.
#[test]
fn two_spacings_together_are_refused() {
    let both = NEW.with_weighted_spacing(true);
    let is_refused = |got: Result<Brep, MakeError>| {
        let e = got.unwrap_err();
        assert!(
            matches!(
                e,
                MakeError::Loft(LoftError::Refused(LoftRefusal::TwoSpacings))
            ),
            "{e}"
        );
    };
    let (w, z) = ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]);
    for arcs in [0, 1, 3] {
        is_refused(solid(&stack(&w, &z, arcs, 0.0), both));
        is_refused(solid(&stack(&w[..2], &z[..2], arcs, 0.0), both));
        is_refused(capped(&rings(&w, &z, arcs, 0.0), 3, both));
    }
    // Each older rule goes with the ends' rule.
    let older = SAVED.with_weighted_spacing(true).with_cubic_ends(true);
    assert!(capped(&rings(&w, &z, 3, 0.0), 3, older).is_ok());
}

/// Bodies written by 0.4.0 (record format 37), 0.5.0 (38), 0.7.1 (39), 0.8.0 (40) and the state just
/// before the two rules came (40), read back: made again with nothing stored, each comes out the same.
#[test]
fn a_loft_made_before_comes_out_the_same_again() {
    for (name, w, z, arcs, from, by_curve) in CASES {
        let body = |rules| {
            if by_curve {
                capped(&rings(&w, &z, arcs, from), 3, rules).unwrap()
            } else {
                solid(&stack(&w, &z, arcs, from), rules).unwrap()
            }
        };
        let (now, new) = (write_text(&body(SAVED)).unwrap(), body(NEW));
        for version in ["v37", "v38", "v39", "v40", "v40b"] {
            let path = format!(
                "{}/tests/data/lofts/{version}_{name}.txt",
                env!("CARGO_MANIFEST_DIR")
            );
            let text = std::fs::read_to_string(path).unwrap();
            let read = read_text(&text, &Document::default(), Limits::default()).unwrap();
            assert_eq!(write_text(&read).unwrap(), now, "{version} {name}");
        }
        assert_eq!(write_text(&new).unwrap() == now, arcs == 0, "{name}");
    }
}
