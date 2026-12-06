// Written for solidcorex. Apache-2.0.
//! SH2: the charts and the Hermite proof, judged against closed forms: the spiral a line across
//! a cone's parameters is, the quarter circle's rational parametrisation, the ellipse a roll's
//! arc is, the circle a cone's ring is. The pin's cases (`chart.rs` spiral test, `hermite.rs`
//! quarter circle and slack tests) are the fixtures; their numbers are recomputed from the
//! closed forms in each test's doc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_sheetmetal::hermite::{
    MAX_PIECES, ROUNDING, cubic, even_steps, fourth, nodes, rates, remainder,
};
use scx_sheetmetal::{
    Aim, Chart, Material, Outline, PanelRefusal, RollNeutral, SegMeasure, Surface,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::Line {
        start: p(a.0, a.1),
        end: p(b.0, b.1),
    }
}

/// The quarter of the unit circle given as its rational quadratic: the arc of its ellipse
/// (PF1609), its parameter the angle's fraction.
fn quarter() -> Segment {
    Segment::conic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), FRAC_1_SQRT_2).unwrap()
}

/// The quarter circle's point at `t`, in closed form: the angle `t π/2`.
fn quarter_at(t: f64) -> Point2 {
    let a = FRAC_PI_2 * t;
    p(a.cos(), a.sin())
}

/// A line across both of a cone's parameters flattens to the spiral it is. On a cone of scale ½
/// and no shift, the line from (100, 0) to (200, 1) runs from radius 100 at 0 rad to radius 200
/// at 0.5 rad: the spiral `r = 100 + 100 t`, `θ = t / 2`. Its fourth derivative along the line is
/// at most 0.5³ √(0.5² · 200² + 16 · 100²) = 0.125 √170000 = 51.539, so a piece over 1/n of it is
/// within 51.539 / (384 n⁴): 1.036e-4 for n = 6, 5.59e-5 for n = 7, the first within 1e-4. Each
/// piece is checked at nine points against the spiral's closed form at the same place along the
/// line. A single chord would lie 13.22 mm from it at its middle.
#[test]
fn a_line_across_a_cone_flattens_to_its_spiral_within_the_bound() {
    let chart = Chart::Cone {
        shift: 0.0,
        scale: 0.5,
    };
    let f = chart
        .follow(&line((100.0, 0.0), (200.0, 1.0)), Aim::default())
        .expect("followed");
    assert_eq!(f.segs.len(), 7, "{f:?}");
    assert!(
        f.deviation <= 1e-4 && f.deviation >= 5.0e-5,
        "{}",
        f.deviation
    );
    let spiral = |t: f64| {
        let (r, th) = (100.0 + 100.0 * t, 0.5 * t);
        p(r * th.cos(), r * th.sin())
    };
    // The ends are the chart's points of the line's ends, exactly.
    assert_eq!(f.segs[0].start(), chart.point(p(100.0, 0.0)));
    assert_eq!(f.segs[6].end(), chart.point(p(200.0, 1.0)));
    let mut worst = 0.0_f64;
    for (k, s) in f.segs.iter().enumerate() {
        assert!(matches!(s, Segment::Cubic { .. }));
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let t = (k as f64 + u) / 7.0;
            let off = s.at(u).distance(spiral(t));
            worst = worst.max(off);
            assert!(off <= f.deviation, "piece {k} at {u}: {off}");
        }
    }
    assert!(worst <= 5.6e-5, "{worst}");
    // One chord, for scale.
    let chord = (p(100.0, 0.0), spiral(1.0));
    let mid = chord.0 + (chord.1 - chord.0) * 0.5;
    assert!((mid.distance(spiral(0.5)) - 13.22).abs() < 0.01);
}

/// A quarter of the unit circle, given as its rational quadratic and held as the arc of its
/// ellipse (PF1609): its `k`-th derivative is `(π/2)ᵏ` long, so `|c⁗| ≤ 6.0881` (the rational
/// form's control-point bound was 290.12). Carried rigidly, a piece over `h` lies within
/// `h⁴/384 · 6.0881` of the curve: 6.19e-5 at `h = 1/4`, over 1e-5, and 3.87e-6 at 1/8, so
/// halving from one step takes 8 pieces. Even steps from the whole-curve bound take 7:
/// `(6.0881 / 384e-5)^¼ = 6.31`, and `6.0881 / (384 · 7⁴) = 6.60e-6`. Every piece is checked at
/// seven points against the closed form at the same parameter and against the circle.
#[test]
fn the_quarter_circle_is_followed_within_its_bound() {
    let r = rates(&quarter()).expect("an ellipse arc");
    for (k, got) in r.bounds.iter().enumerate() {
        let want = FRAC_PI_2.powi(k as i32 + 1);
        assert!((got - want).abs() < 1e-12 * want, "{r:?}");
    }
    let f4 = fourth(r.bounds, [1.0, 0.0, 0.0, 0.0]);
    assert!((remainder(1.0 / 8.0, f4) - 3.87e-6).abs() < 1e-8);
    assert!(remainder(1.0 / 4.0, f4) > 1e-5);
    let off = |t0: f64, t1: f64| Some(remainder(t1 - t0, f4));
    let halved = nodes(off, 1, 1e-5).expect("followed");
    assert_eq!(halved.params.len(), 9, "{halved:?}");
    let n = even_steps(f4, 1e-5);
    assert_eq!(n, 7);
    let even = nodes(off, n, 1e-5).expect("followed");
    assert_eq!(even.params.len(), 8, "{even:?}");
    assert!(even.bound <= 1e-5 && halved.bound <= 3.9e-6);
    let q = quarter();
    for ts in [&halved, &even] {
        assert_eq!((ts.params[0], *ts.params.last().unwrap()), (0.0, 1.0));
        for w in ts.params.windows(2) {
            let [t0, t1] = [w[0], w[1]];
            let piece = cubic(
                q.at(t0),
                q.derivative_at(t0),
                q.at(t1),
                q.derivative_at(t1),
                t1 - t0,
            );
            for i in 1..8 {
                let u = f64::from(i) / 8.0;
                let at = piece.at(u);
                let off = at.distance(quarter_at(t0 + u * (t1 - t0)));
                let round = (at.to_vec().length() - 1.0).abs();
                assert!(
                    off <= ts.bound && round <= ts.bound,
                    "{t0}+{u}: {off} {round}"
                );
            }
        }
    }
}

/// A segment's slack is the rounding of reading it. The line from (3, 4) to (6, 8), 5 from the
/// origin and 5 long: ROUNDING · (5 + 5) = 10 ROUNDING. The arc of radius 2 about (3, 4) through a
/// quarter turn: rates 2 (π/2)ᵏ, slack ROUNDING · (5 + 2 (1 + π/2)). The quarter circle given as
/// a conic is the arc of its ellipse (PF1609), read as the arc is: about the origin, semi-axis 1,
/// so ROUNDING · (1 + π/2).
#[test]
fn a_segments_slack_is_the_rounding_of_reading_it() {
    let near = |got: f64, want: f64| (got - want).abs() <= 1e-9 * want;
    let r = rates(&line((3.0, 4.0), (6.0, 8.0))).unwrap();
    assert!(near(r.slack, 10.0 * ROUNDING), "{r:?}");
    assert!(near(r.bounds[0], 5.0) && r.bounds[1] == 0.0);
    let arc = Segment::Arc {
        centre: p(3.0, 4.0),
        start: p(5.0, 4.0),
        end: p(3.0, 6.0),
        sense: Sense::Forward,
    };
    let r = rates(&arc).unwrap();
    for (k, b) in r.bounds.iter().enumerate() {
        assert!(near(*b, 2.0 * FRAC_PI_2.powi(k as i32 + 1)), "{r:?}");
    }
    assert!(
        near(r.slack, ROUNDING * (5.0 + 2.0 * (1.0 + FRAC_PI_2))),
        "{r:?}"
    );
    let r = rates(&quarter()).unwrap();
    let want = ROUNDING * (1.0 + FRAC_PI_2);
    assert!((r.slack - want).abs() <= 1e-3 * want, "{} {want}", r.slack);
}

/// The pieces' bound holds for an arc on a cone too: the quarter circle of radius 10 about
/// (100, 0) in the cone's parameters, on a cone of half angle 30° (scale ½) and shift 1, against
/// its closed form `F(100 + 10 cos φ, 10 sin φ)`, `F(x, y) = (x + 1) e^{i y / 2}`.
#[test]
fn an_arc_on_a_cone_is_followed_within_its_bound() {
    let chart = Chart::Cone {
        shift: 1.0,
        scale: 0.5,
    };
    let arc = Segment::Arc {
        centre: p(100.0, 0.0),
        start: p(110.0, 0.0),
        end: p(100.0, 10.0),
        sense: Sense::Forward,
    };
    let f = chart.follow(&arc, Aim::default()).expect("followed");
    assert!(f.deviation <= 1e-4, "{}", f.deviation);
    let exact = |t: f64| {
        let phi = FRAC_PI_2 * t;
        let (x, y) = (100.0 + 10.0 * phi.cos(), 10.0 * phi.sin());
        p((x + 1.0) * (0.5 * y).cos(), (x + 1.0) * (0.5 * y).sin())
    };
    let n = f.segs.len() as f64;
    // Even steps: piece k runs over k/n to (k + 1)/n of the arc.
    for (k, s) in f.segs.iter().enumerate() {
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let off = s.at(u).distance(exact((k as f64 + u) / n));
            assert!(off <= f.deviation, "piece {k} at {u}: {off}");
        }
    }
    assert_eq!(f.segs[0].start(), chart.point(p(110.0, 0.0)));
    assert_eq!(f.segs.last().unwrap().end(), chart.point(p(100.0, 10.0)));
}

/// A ruling stays a line and a circle round the axis arcs about the apex: a region of the cone's
/// parameters from 50 to 80 along the rulings and 0 to 3 rad round the axis, on a cone of scale
/// ½ and shift 2, flattens to the sector from radius 52 to 82 over 1.5 rad, whose area is
/// ½ · 1.5 · (82² − 52²) = 3015.
#[test]
fn rulings_stay_lines_and_rings_arc_about_the_apex() {
    let chart = Chart::Cone {
        shift: 2.0,
        scale: 0.5,
    };
    let outline = Outline::of_segments(
        vec![
            line((50.0, 0.0), (80.0, 0.0)),
            line((80.0, 0.0), (80.0, 3.0)),
            line((80.0, 3.0), (50.0, 3.0)),
            line((50.0, 3.0), (50.0, 0.0)),
        ],
        vec![],
    )
    .unwrap();
    let flat = chart.flatten(&outline, Aim::default()).unwrap();
    let segs = flat.outline.outer();
    assert_eq!(segs.len(), 4, "{segs:?}");
    assert!(matches!(segs[0], Segment::Line { .. }));
    assert!(matches!(
        segs[1],
        Segment::Arc {
            sense: Sense::Forward,
            ..
        }
    ));
    assert!(matches!(segs[2], Segment::Line { .. }));
    assert!(matches!(
        segs[3],
        Segment::Arc {
            sense: Sense::Reversed,
            ..
        }
    ));
    assert_eq!(flat.from, vec![vec![0, 1, 2, 3]]);
    let area = flat.outline.area();
    let want = 0.5 * 1.5 * (82.0 * 82.0 - 52.0 * 52.0);
    assert!(
        (area.value - want).abs() <= area.within + 1e-9 * want,
        "{area:?}"
    );
    for s in segs {
        if let Segment::Arc {
            centre, start, end, ..
        } = s
        {
            assert_eq!(*centre, p(0.0, 0.0));
            let r = start.to_vec().length();
            assert!((r - 82.0).abs() < 1e-12 || (r - 52.0).abs() < 1e-12);
            assert!((end.to_vec().length() - r).abs() < 1e-12);
        }
    }
    assert!(flat.deviation <= 1e-11, "{}", flat.deviation);
}

/// A roll's arc becomes exact conics on the ellipse the chart makes of its circle: the half
/// circle of radius 3 about (10, 1) in a roll's parameters (length, angle), on a roll of neutral
/// radius 4, lies on `((x − 10)/3)² + ((y − 4)/12)² = 1` in the flat. Every conic piece is
/// checked at nine points against it, and the region's flat area against `4 ×` its own.
#[test]
fn a_rolls_arc_becomes_arcs_of_its_ellipse() {
    let chart = Chart::Roll { radius: 4.0 };
    let arc = Segment::Arc {
        centre: p(10.0, 1.0),
        start: p(13.0, 1.0),
        end: p(7.0, 1.0),
        sense: Sense::Forward,
    };
    let f = chart.follow(&arc, Aim::default()).unwrap();
    assert_eq!(f.segs.len(), 2, "{f:?}");
    for s in &f.segs {
        assert!(matches!(s, Segment::Ellipse { .. }));
        for i in 0..=8 {
            let q = s.at(f64::from(i) / 8.0);
            let e = ((q.x - 10.0) / 3.0).powi(2) + ((q.y - 4.0) / 12.0).powi(2);
            assert!((e - 1.0).abs() < 1e-14, "{q:?}: {e}");
        }
    }
    assert_eq!(f.segs[0].start(), p(13.0, 4.0));
    assert_eq!(f.segs[1].end(), p(7.0, 4.0));
    let half_disc = Outline::of_segments(vec![arc, line((7.0, 1.0), (13.0, 1.0))], vec![]).unwrap();
    let flat = chart.flatten(&half_disc, Aim::default()).unwrap();
    let (a, b) = (half_disc.area(), flat.outline.area());
    assert!((a.value - 4.5 * PI).abs() <= a.within, "{a:?}");
    assert!((b.value - 18.0 * PI).abs() <= b.within, "{b:?}");
}

/// A plane's chart is the identity: the outline comes back as it went in.
#[test]
fn a_planes_chart_keeps_the_outline() {
    let outline = Outline::of_segments(
        vec![
            line((0.0, 0.0), (1.0, 0.0)),
            Segment::conic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), 0.3).unwrap(),
            line((0.0, 1.0), (0.0, 0.0)),
        ],
        vec![],
    )
    .unwrap();
    let flat = Chart::Plane.flatten(&outline, Aim::default()).unwrap();
    assert_eq!(flat.outline, outline);
    assert_eq!(flat.deviation, 0.0);
}

/// The charts of the sheet's surfaces: a roll's neutral radius and a cone's shift and scale at
/// the roll's K, from the panel's surface and the material side.
#[test]
fn charts_come_from_the_surface_and_the_neutral_surface() {
    let t = Length::from_mm(2.0);
    let k = RollNeutral::default();
    assert_eq!(Chart::of(&Surface::Plane, t, k), Ok(Chart::Plane));
    let roll = |material| Surface::Cylinder {
        radius: Length::from_mm(10.0),
        material,
    };
    assert_eq!(
        Chart::of(&roll(Material::Outside), t, k),
        Ok(Chart::Roll { radius: 11.0 })
    );
    assert_eq!(
        Chart::of(&roll(Material::Inside), t, k),
        Ok(Chart::Roll { radius: 9.0 })
    );
    let cone = Surface::Cone {
        half_angle: FRAC_PI_4,
        material: Material::Outside,
    };
    let Ok(Chart::Cone { shift, scale }) = Chart::of(&cone, t, k) else {
        panic!("a cone")
    };
    assert!((shift - 1.0).abs() < 1e-15 && (scale - FRAC_1_SQRT_2).abs() < 1e-15);
    let flat = Surface::Cone {
        half_angle: FRAC_PI_2,
        material: Material::Outside,
    };
    assert_eq!(Chart::of(&flat, t, k), Err(PanelRefusal::ConeHalfAngle));
}

/// A cone's neutral surface would pass its apex where a loop reaches distance −shift: refused
/// before any curve is followed.
#[test]
fn a_region_reaching_the_apex_is_refused() {
    let chart = Chart::Cone {
        shift: -1.0,
        scale: 0.5,
    };
    let outline = Outline::of_segments(
        vec![
            line((0.5, 0.0), (5.0, 0.0)),
            line((5.0, 0.0), (5.0, 1.0)),
            line((5.0, 1.0), (0.5, 0.0)),
        ],
        vec![],
    )
    .unwrap();
    assert_eq!(
        chart.flatten(&outline, Aim::default()),
        Err(PanelRefusal::ConeApex)
    );
    assert_eq!(
        chart.follow(&line((0.5, 0.0), (5.0, 1.0)), Aim::default()),
        Err(PanelRefusal::ConeApex)
    );
}

/// A curve needing more than `MAX_PIECES` pieces is followed by that many, and its bound, above
/// the aim, is recorded: the line from (1e6, 0) to (2e6, 10) on a cone of scale ½ at an aim of
/// 1e-9 mm needs (51.539e15 / 384e-9)^¼ ≈ 1.08e6 pieces.
#[test]
fn past_the_piece_limit_the_bound_reached_is_recorded() {
    let chart = Chart::Cone {
        shift: 0.0,
        scale: 0.5,
    };
    let aim = Aim::new(Length::from_mm(1e-9)).unwrap();
    let f = chart.follow(&line((1e6, 0.0), (2e6, 10.0)), aim).unwrap();
    assert_eq!(f.segs.len(), MAX_PIECES);
    assert!(
        f.deviation > 1e-9 && f.deviation.is_finite(),
        "{}",
        f.deviation
    );
    // A step without a bound that cannot be halved is the one refusal.
    assert_eq!(nodes(|_, _| None, 1, 1.0), None);
}

/// PF1395, from the pin's ops `a_cylinder_chart_is_its_neutral_unrolling` (tests/develop.rs):
/// a roll of neutral radius 10.5 (radius 10 laid 0.5 out) maps (length 4, angle 1/4) to
/// (4, 2.625) and back, exact; its derivative is diag(1, 10.5). The pin's (u, v) is (angle,
/// length); a sheet's parameters are (length, angle).
#[test]
fn a_roll_chart_is_its_neutral_unrolling() {
    let chart = Chart::Roll { radius: 10.5 };
    assert_eq!(chart.point(p(4.0, 0.25)), p(4.0, 2.625));
    assert_eq!(chart.param(p(4.0, 2.625), 0.0), p(4.0, 0.25));
    let at = p(4.0, 0.25);
    assert_eq!(
        chart.push(at, scx_num::vector2d::Vec2::new(1.0, 0.0)),
        scx_num::vector2d::Vec2::new(1.0, 0.0)
    );
    assert_eq!(
        chart.push(at, scx_num::vector2d::Vec2::new(0.0, 1.0)),
        scx_num::vector2d::Vec2::new(0.0, 10.5)
    );
    assert!(Aim::new(Length::from_mm(0.0)).is_none());
    assert!(Aim::new(Length::from_mm(f64::NAN)).is_none());
}

/// PF1395, from the pin's ops `curves_lie_flat_each_as_its_class_gives` (`flatten_curves`):
/// curves laid one by one need not meet. On the roll a line stays a line, (0, 0)-(3, 0.5) going
/// to (0, 0)-(3, 5.25); on a cone a ruling stays a line and a line across both parameters is
/// followed by cubic pieces within the aim. (The pin's sphere refusal has no case here: a
/// sheet's surface is a plane, a roll or a cone by type.)
#[test]
fn curves_lie_flat_each_as_its_class_gives() {
    let aim = Aim::new(Length::from_mm(1e-6)).unwrap();
    let roll = Chart::Roll { radius: 10.5 };
    let got = roll.follow(&line((0.0, 0.0), (3.0, 0.5)), aim).unwrap();
    assert_eq!(got.segs, vec![line((0.0, 0.0), (3.0, 5.25))]);
    let got = roll.follow(&line((9.0, 1.0), (7.0, 1.0)), aim).unwrap();
    assert_eq!(got.segs, vec![line((9.0, 10.5), (7.0, 10.5))]);

    let cone = Chart::Cone {
        shift: 0.0,
        scale: 0.3_f64.sin(),
    };
    let ruling = cone.follow(&line((5.0, 0.4), (8.0, 0.4)), aim).unwrap();
    assert!(
        matches!(ruling.segs.as_slice(), [Segment::Line { .. }]),
        "{ruling:?}"
    );
    let across = cone.follow(&line((5.0, 0.0), (8.0, 1.0)), aim).unwrap();
    assert!(
        across.segs.len() > 1
            && across
                .segs
                .iter()
                .all(|s| matches!(s, Segment::Cubic { .. })),
        "{across:?}"
    );
    assert!(across.deviation <= 1e-6, "{}", across.deviation);
    assert_eq!(across.segs[0].start(), cone.point(p(5.0, 0.0)));
}
