// Written for solidcorex. Apache-2.0.
//! `BB2`: `sweep_solid` of a body of revolution turned about an axis that meets its own at
//! an angle (research 88, "BB2 as built"). Each swept volume is checked against a truth
//! computed apart from the route: a closed form by Pappus where the route's pieces do not
//! overlap, else an integration over the circles about the turn's axis of the arcs the body
//! sweeps along each.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    Motion, Route, SweepSolidError, SweepSolidUnsupported, Swept, cone, cylinder, sweep_solid,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn turn_z(body: &Brep, angle: f64) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let motion = Motion::Turn {
        origin: p(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle,
    };
    sweep_solid(body, &motion, &mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn swept_to(s: &Swept, want: f64, tol: f64) {
    assert_eq!(s.route, Route::Revolved);
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(&s.body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    let got = volume(&s.body);
    assert!(
        (got - want).abs() <= tol * want.abs(),
        "volume {got}, truth {want}, off by {:e}",
        (got - want) / want
    );
}

fn rod(x0: f64, len: f64) -> Brep {
    let at = Frame::new(p(x0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    cylinder(&at, mm(0.5), mm(len), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The measure of the points a turn by `theta` carries the arcs `arcs` (start, end, in
/// radians, end past start) over on their circle, at most a whole turn.
fn carried(arcs: &[(f64, f64)], theta: f64) -> f64 {
    let mut spans: Vec<(f64, f64)> = Vec::new();
    for &(a, b) in arcs {
        let len = b - a + theta;
        if len >= TAU {
            return TAU;
        }
        let s = a.rem_euclid(TAU);
        spans.push((s, s + len));
        spans.push((s + TAU, s + TAU + len));
    }
    spans.sort_by(|x, y| x.0.total_cmp(&y.0));
    // The union's measure within [2 pi, 4 pi): every point there is covered by a span or
    // its copy a turn on.
    let (mut total, mut reach) = (0.0, TAU);
    for (s, e) in spans {
        let (s, e) = (s.max(reach), e.min(2.0 * TAU));
        if e > s {
            total += e - s;
            reach = e;
        }
    }
    total
}

/// Gauss-Legendre nodes and weights on [-1, 1], 8 points.
const GL: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329_0, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362_0),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362_0),
    (0.525_532_409_916_329_0, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
];

/// `f` integrated over `[a, b]` cut at `cuts` and into `n` panels between each.
fn integral(a: f64, b: f64, cuts: &[f64], n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let mut at: Vec<f64> = core::iter::once(a)
        .chain(cuts.iter().copied().filter(|c| *c > a && *c < b))
        .chain(core::iter::once(b))
        .collect();
    at.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for (&from, &to) in at.iter().zip(at.iter().skip(1)) {
        let h = (to - from) / n as f64;
        for i in 0..n {
            let (lo, mid) = (from + h * i as f64, 0.5 * h);
            for (x, wt) in GL {
                sum += wt * mid * f(lo + mid * (1.0 + x));
            }
        }
    }
    sum
}

/// A rod of radius 0.5 along the x axis from `-back` to `ahead`, turned by `theta` about the
/// z axis, integrated over the circles about it: at height `z` the rod is the strip
/// `|y| <= w`, and a circle of radius `r` meets it in arcs about 0 and pi, cut short beyond
/// the ends.
fn rod_swept(back: f64, ahead: f64, theta: f64) -> f64 {
    let along = |r: f64, w: f64, end: f64, about: f64, arcs: &mut Vec<(f64, f64)>| {
        if r > (end * end + w * w).sqrt() {
            return;
        }
        let wide = fmath::asin(w / r);
        let near = if r > end { fmath::acos(end / r) } else { 0.0 };
        if near == 0.0 {
            arcs.push((about - wide, about + wide));
        } else {
            arcs.push((about - wide, about - near));
            arcs.push((about + near, about + wide));
        }
    };
    // z = 0.5 sin t keeps the strip's width smooth.
    integral(-PI / 2.0, PI / 2.0, &[], 40, |t| {
        let w = 0.5 * fmath::cos(t);
        let far = (ahead * ahead + w * w).sqrt();
        let cuts = [w, back, ahead, (back * back + w * w).sqrt()];
        0.5 * fmath::cos(t)
            * integral(0.0, far, &cuts, 300, |r| {
                if r <= w {
                    return r * TAU;
                }
                let mut arcs = Vec::new();
                along(r, w, ahead, 0.0, &mut arcs);
                along(r, w, back, PI, &mut arcs);
                r * carried(&arcs, theta)
            })
    })
}

#[test]
fn a_rod_turned_about_a_line_through_it_fills_what_its_circles_carry() {
    let theta = 120f64.to_radians();
    let s = turn_z(&rod(-3.0, 8.0), theta).unwrap();
    assert_eq!(s.pieces, 6);
    let want = rod_swept(3.0, 5.0, theta);
    // brep-bench's rod-spun-about-a-line-through-it holds 41.68570617465.
    assert!((want - 41.685_706_174_65).abs() <= 1e-7 * want, "{want}");
    swept_to(&s, want, 1e-7);
}

#[test]
fn a_pin_swung_about_a_line_through_its_axis_fills_its_capped_body_and_a_band() {
    // The pin's far end is filled out to the sphere about the origin through its rim, of
    // radius `big`: a spherical cap of height `big - 11` on it. The band is its section
    // revolved by Pappus: the rectangle 6..11 by 1 and the circle's segment past 11.
    let theta = 280f64.to_radians();
    let s = turn_z(&rod(6.0, 5.0), theta).unwrap();
    assert_eq!(s.pieces, 3);
    let big = 121.25f64.sqrt();
    let h = big - 11.0;
    let cap = PI * h * h * (3.0 * big - h) / 3.0;
    let moment = (121.0 - 36.0) / 2.0 + 2.0 / 3.0 * fmath::powf(big * big - 121.0, 1.5);
    swept_to(&s, PI * 0.25 * 5.0 + cap + theta * moment, 1e-9);
    // The same pin turned the other way round the axis is the mirror image.
    let s = turn_z(&rod(6.0, 5.0), -theta).unwrap();
    swept_to(&s, PI * 0.25 * 5.0 + cap + theta * moment, 1e-9);
}

#[test]
fn a_ring_turned_about_a_line_through_its_axis_fills_its_capped_body_and_a_band() {
    // The ring (major 3, minor 1) about the x axis centred at x = 8, turned about z. Its
    // tube's disc in the meridian half-plane is centred `D = sqrt(73)` from the origin at
    // `bc = atan(3 / 8)` from the pole `+x`, and meets the circle of radius `rho` out to
    // `bm = bc + acos((rho^2 + D^2 - 1) / (2 rho D))`. Filled to the pole on each sphere,
    // its quarter section `Q` gives `V(T') = 2 pi int rho^2 (1 - cos bm)` and Pappus's band
    // `theta * 2 int rho^2 sin bm` (the section `Q` and its mirror, measured along x).
    let at = Frame::new(p(8.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let ring = scx_make::torus(&at, mm(3.0), mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let theta = 1.0;
    let s = turn_z(&ring, theta).unwrap();
    assert_eq!(s.pieces, 3);
    let d = 73f64.sqrt();
    let bc = fmath::atan2(3.0, 8.0);
    // rho = D - cos t keeps the disc's ends smooth.
    let over = |f: &dyn Fn(f64) -> f64| {
        integral(0.0, PI, &[], 400, |t| {
            let rho = d - fmath::cos(t);
            let c = ((rho * rho + d * d - 1.0) / (2.0 * rho * d)).clamp(-1.0, 1.0);
            fmath::sin(t) * rho * rho * f(bc + fmath::acos(c))
        })
    };
    let want = TAU * over(&|b| 1.0 - fmath::cos(b)) + theta * 2.0 * over(&|b| fmath::sin(b));
    swept_to(&s, want, 1e-7);
}

#[test]
fn what_the_meeting_route_does_not_build_is_refused_by_name() {
    // A cone holding the point where its axis meets the turn's: whole circles in its cap.
    let (s30, c30) = fmath::sin_cos(30f64.to_radians());
    let w = Vec3::new(c30, 0.0, s30);
    let at = Frame::new(p(0.0, 0.0, 0.0) + w * -2.0, w, Vec3::new(-s30, 0.0, c30)).unwrap();
    let r = 7.0 * fmath::tan(25f64.to_radians());
    let body = cone(
        &at,
        [mm(0.0), mm(r)],
        mm(7.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let e = turn_z(&body, 150f64.to_radians()).unwrap_err();
    assert_eq!(e, SweepSolidError::Unsupported(SweepSolidUnsupported::Wrap));
    // A coin whose axis passes the turn's at a distance: its rim sweeps a hyperboloid.
    let at = Frame::new(p(2.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let coin = cylinder(&at, mm(2.0), mm(0.5), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = turn_z(&coin, 90f64.to_radians()).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::Turned { .. })
        ),
        "{e:?}"
    );
    // The pin turned past a whole turn less its own reach about the axis.
    let e = turn_z(&rod(6.0, 5.0), 359f64.to_radians()).unwrap_err();
    assert_eq!(e, SweepSolidError::Unsupported(SweepSolidUnsupported::Wrap));
}
