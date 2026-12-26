// Written for solidcorex. Apache-2.0.
//! Two level tubes of one radius against the tubes themselves: every point's distance from both
//! centre circles, the ends in closed form, and the whole section found on the way.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Surface, Torus};

use crate::analytic::{Contact, Intersection, IntersectionCurve, intersect};

const TOL: f64 = 1e-5;

/// A ring torus about a line along z, its extent the tube angles `v` all the way round, or the
/// half turn of `u` from `seam`.
#[derive(Clone, Copy, Debug)]
struct Ring {
    o: Point3,
    major: f64,
    minor: f64,
    v: [f64; 2],
    seam: f64,
    /// Whether its frame points down, so that its own tube angles run the other way.
    down: bool,
}

impl Ring {
    fn new(x: f64, major: f64, minor: f64) -> Self {
        Self {
            o: Point3::new(x, 0.0, 4.0),
            major,
            minor,
            v: [0.0, FRAC_PI_2],
            seam: 0.0,
            down: false,
        }
    }

    fn surface(&self) -> (Surface, Extent2d) {
        let (s, c) = fmath::sin_cos(self.seam);
        let up = if self.down { -Vec3::Z } else { Vec3::Z };
        let t = Torus::new(
            Frame::new(self.o, up, Vec3::new(c, s, 0.0)).unwrap(),
            Length::from_mm(self.major),
            Length::from_mm(self.minor),
            Sense::Forward,
        )
        .unwrap();
        let [v0, v1] = if self.down {
            [-self.v[1], -self.v[0]]
        } else {
            self.v
        };
        let (lo, hi) = (
            t.from_step(Point2::new(0.0, v0)),
            t.from_step(Point2::new(TAU, v1)),
        );
        (
            Surface::Torus(t),
            Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
        )
    }

    /// `p`'s signed distance from the tube.
    fn off(&self, p: Point3) -> f64 {
        let v = p - self.o;
        fmath::hypot(fmath::hypot(v.x, v.y) - self.major, v.z) - self.minor
    }
}

fn solve(a: &Ring, b: &Ring) -> Closed<Intersection> {
    let ((sa, ea), (sb, eb)) = (a.surface(), b.surface());
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], res)
}

/// The curves, each on both tubes to the distance it states.
fn curves(tag: &str, a: &Ring, b: &Ring) -> Vec<IntersectionCurve> {
    let found = match solve(a, b).as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty(), "{tag}: {points:?}");
            curves.clone()
        }
        other => panic!("{tag}: {other:?}"),
    };
    for c in &found {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{tag}");
        assert_eq!(c.contact, Contact::Transversal, "{tag}");
        let on = c.on_surfaces.unwrap().mm();
        assert!(on == c.near.mm() && on <= TOL / 64.0, "{tag}: {on}");
        for i in 0..=4000 {
            let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 4000.0;
            let p = c.curve.point(t);
            let off = a.off(p).abs().max(b.off(p).abs());
            assert!(off <= on, "{tag}: {off} off at {p:?}");
        }
    }
    found
}

fn ends(c: &IntersectionCurve) -> [Point3; 2] {
    [c.span.min(), c.span.max()].map(|t| c.curve.point(t))
}

/// The posts of radius `big` and `other`, `d` apart, rounded by `r`: the tubes of their top edges.
fn rounded(big: f64, other: f64, d: f64, r: f64) -> [Ring; 2] {
    [Ring::new(0.0, big - r, r), Ring::new(d, other - r, r)]
}

/// Where the walls of the posts cross, by the law of cosines, at the height the rounds start.
fn foot(big: f64, other: f64, d: f64) -> [f64; 2] {
    let x = (d * d + big * big - other * other) / (2.0 * d);
    [x, (big * big - x * x).sqrt()]
}

/// The rounds of two posts' top edges from half the size at which their circles touch to half as
/// much again, that size itself, and a rounding to a thousandth beside it. Short of it the section
/// is two curves from the circles' crossing down; at it and past it one, over the top.
#[test]
fn rounds_that_cross_touch_and_part() {
    for (big, other, d) in [(10.0, 10.0, 18.0), (10.0, 10.0, 19.9), (10.0, 6.0, 14.0)] {
        let half = 0.5 * (big + other - d);
        let [x, y] = foot(big, other, d);
        for by in [
            -0.5, -1e-2, -1e-4, -1e-6, -1e-9, -1e-12, 0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.5,
        ] {
            let r = half * (1.0 + by);
            for seam in [0.0, 37.0_f64.to_radians()] {
                for down in [false, true] {
                    let tag = format!("R{big} R{other} d {d} by {by} seam {seam} {down}");
                    let [a, b] = rounded(big, other, d, r).map(|t| Ring { seam, down, ..t });
                    let found = curves(&tag, &a, &b);
                    // How far under the tops the circles pass one another.
                    let short = half - r;
                    let one = short * r * 2.0 <= 1e-9 || short <= TOL;
                    assert_eq!(found.len(), if one { 1 } else { 2 }, "{tag}");
                    for c in &found {
                        for p in ends(c) {
                            let low = p.distance(Point3::new(x, y.copysign(p.y), 4.0));
                            // The circles' own crossing.
                            let [tx, ty] = foot(big - r, other - r, d);
                            let top = p.distance(Point3::new(tx, ty.copysign(p.y), 4.0 + r));
                            assert!(low <= TOL || (!one && top <= TOL), "{tag}: {p:?}");
                        }
                    }
                }
            }
        }
    }
}

/// The whole outsides of two tubes that stand apart meet in one closed curve, those of tubes whose
/// circles cross in two, from top to bottom; and the length is that of the section sampled.
#[test]
fn whole_outsides() {
    for (d, pieces) in [(19.0, 1), (18.0, 1), (17.0, 2)] {
        let outside = |x: f64| Ring {
            v: [-FRAC_PI_2, FRAC_PI_2],
            ..Ring::new(x, 9.0, 1.0)
        };
        let (a, b) = (outside(0.0), outside(d));
        let found = curves(&format!("d {d}"), &a, &b);
        assert_eq!(found.len(), pieces, "d {d}");
        for c in &found {
            let [p, q] = ends(c);
            assert_eq!(p == q, pieces == 1, "d {d}");
        }
        // The middle plane holds the section of two alike: `(rho - 9)^2 + w^2 = 1` over it.
        let steps = 200_000_u32;
        // The tube angle where that plane leaves the outside or the tube, and even steps there.
        let last = fmath::acos((0.5 * d - 9.0).max(0.0));
        let at = |i: u32| {
            let f = last * fmath::sin(-FRAC_PI_2 + PI * f64::from(i) / f64::from(steps));
            let rho = 9.0 + fmath::cos(f);
            let y = (rho * rho - 0.25 * d * d).max(0.0).sqrt();
            Point3::new(0.5 * d, y, fmath::sin(f))
        };
        let length: f64 = (1..=steps).map(|i| 2.0 * at(i - 1).distance(at(i))).sum();
        let got: f64 = found
            .iter()
            .map(|c| {
                let n = 20_000_u32;
                let p = |i: u32| {
                    let share = f64::from(i) / f64::from(n);
                    c.curve
                        .point(c.span.min() + (c.span.max() - c.span.min()) * share)
                };
                (1..=n).map(|i| p(i - 1).distance(p(i))).sum::<f64>()
            })
            .sum();
        assert!((got - length).abs() <= 1e-3, "d {d}: {got} vs {length}");
    }
}

/// An extent that ends short of the tops gives the two sides; one inside a centre circle, tubes of
/// two radii and tubes not level are left to the other methods.
#[test]
fn what_is_answered() {
    let [a, b] = rounded(10.0, 10.0, 18.0, 1.0);
    let short = |t: Ring| Ring { v: [0.0, 1.2], ..t };
    let found = curves("short of the tops", &short(a), &short(b));
    assert_eq!(found.len(), 2);
    for c in &found {
        let top = ends(c).map(|p| p.z).into_iter().fold(0.0, f64::max);
        assert!((top - 4.0 - fmath::sin(1.2)).abs() <= TOL, "{top}");
    }
    let general = |a: &Ring, b: &Ring| {
        super::section(
            &a.surface().0,
            &a.surface().1,
            &b.surface().0,
            &b.surface().1,
            TOL,
        )
        .is_none()
    };
    assert!(!general(&a, &b));
    let over = Ring {
        v: [0.0, FRAC_PI_2 + 0.1],
        ..b
    };
    assert!(general(&a, &over));
    assert!(general(
        &a,
        &Ring {
            major: 9.1,
            minor: 0.9,
            ..b
        }
    ));
    assert!(general(
        &a,
        &Ring {
            o: Point3::new(18.0, 0.0, 4.001),
            ..b
        }
    ));
}

/// Tubes anywhere: tilted, up to kilometres off, their radii and heights a rounding apart, either sense,
/// their extents parts of the outsides. Each curve stands no farther off either stored tube than it
/// states and within both extents, and holds every point of the section well inside both: at the
/// angle `u` round the first circle the two tubes' common distance `d` past the circles solves
/// `(M_0 + d)^2 + D^2 - 2 (M_0 + d) D cos u = (M_1 + d)^2`, which is linear in it.
#[test]
fn sections_of_tubes_anywhere() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut draw = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)] // the top 53 bits, exact
        let share = (state >> 11) as f64 / (1_u64 << 53) as f64;
        lo + (hi - lo) * share
    };
    let (mut solved, mut held) = (0, 0);
    for case in 0..1500 {
        let r = draw(0.1, 2.0);
        let (ma, mb) = (r + draw(0.05, 20.0), r + draw(0.05, 20.0));
        // From just off nested to just touching, some within a hair of the circles' touch.
        let (least, most) = ((ma - mb).abs(), ma + mb);
        let d = match case % 4 {
            0 => most + 2.0 * r * draw(0.0, 0.9),
            1 => most + fmath::exp(draw(-30.0, -5.0)) * draw(-1.0, 1.0),
            2 => least + fmath::exp(draw(-9.0, 0.0)),
            _ => least + (most - least) * draw(0.05, 1.0),
        };
        let far = [0.0, 100.0, 3000.0][case % 3];
        let z = Vec3::new(draw(-1.0, 1.0), draw(-1.0, 1.0), draw(-1.0, 1.0));
        let place = Frame::new(
            Point3::new(draw(-far, far), draw(-far, far), draw(-far, far)),
            z,
            Vec3::new(0.3, 0.2, 0.9),
        )
        .unwrap();
        let (x, y, up) = (*place.x(), *place.y(), Vec3::from(place.z()));
        let mut one = |o: Point3, m: f64, r: f64| {
            let turn = draw(0.0, TAU);
            let (s, c) = fmath::sin_cos(turn);
            let down = draw(0.0, 1.0) < 0.5;
            let sense = [Sense::Forward, Sense::Reversed][usize::from(draw(0.0, 1.0) < 0.5)];
            let axis = if down { -up } else { up };
            let t = Torus::new(
                Frame::new(o, axis, x * c + y * s).unwrap(),
                Length::from_mm(m),
                Length::from_mm(r),
                sense,
            )
            .unwrap();
            let (v0, v1) = (draw(-FRAC_PI_2, 0.2), draw(0.3, FRAC_PI_2));
            let (u0, wide) = (draw(0.0, 3.0), draw(1.0, TAU));
            let (lo, hi) = (
                t.from_step(Point2::new(u0, v0)),
                t.from_step(Point2::new(u0 + wide, v1)),
            );
            let e = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
            (t, e)
        };
        let (ta, ea) = one(place.origin(), ma, r);
        let (tb, eb) = one(place.origin() + x * d, mb, f64::from_bits(r.to_bits() + 1));
        // How far `p` is from the tube, and how far inside its extent, in millimetres.
        let off = |t: &Torus, p: Point3| {
            let v = p - t.frame().origin();
            let h = v.dot(Vec3::from(t.frame().z()));
            let rho = v.cross(Vec3::from(t.frame().z())).length();
            fmath::hypot(rho - t.major().mm(), h) - t.minor().mm()
        };
        let inside = |t: &Torus, e: &Extent2d, p: Point3| {
            let f = t.frame();
            let v = p - f.origin();
            let up = Vec3::from(f.z()) * t.sense().sign();
            let (px, py, h) = (v.dot(*f.x()), v.dot(*f.y()), v.dot(up));
            let rho = fmath::hypot(px, py);
            let (lo, hi) = (t.to_step(e.min()), t.to_step(e.max()));
            let round = (fmath::atan2(py, px) - lo.x).rem_euclid(TAU);
            let wide = hi.x - lo.x;
            let u = if round <= wide {
                round.min(wide - round)
            } else {
                -(round - wide).min(TAU - round)
            };
            let w = fmath::atan2(h, rho - t.major().mm());
            (u * rho).min((w - lo.y).min(hi.y - w) * t.minor().mm())
        };
        let (sa, sb) = (Surface::Torus(ta), Surface::Torus(tb));
        let Some(found) = super::section(&sa, &ea, &sb, &eb, TOL) else {
            continue;
        };
        solved += 1;
        let tag = format!("case {case}: {ta:?} {ea:?} {tb:?} {eb:?}");
        let curves = match found.as_solved() {
            Some(Intersection::Empty) => &[][..],
            Some(Intersection::Pieces { curves, points }) => {
                assert!(points.is_empty(), "{tag}");
                curves
            }
            _ => panic!("{tag}: {found:?}"),
        };
        let mut on_curves = Vec::new();
        for c in curves {
            let on = c.on_surfaces.unwrap().mm();
            assert!(on <= TOL / 64.0, "{tag}: {on}");
            for i in 0..=600 {
                let p = c
                    .curve
                    .point(c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 600.0);
                for (t, e) in [(&ta, &ea), (&tb, &eb)] {
                    assert!(off(t, p).abs() <= on, "{tag}: {} at {p:?}", off(t, p));
                    let past = -inside(t, e, p);
                    // Over the top of circles that all but touch the curve runs on.
                    assert!(past <= 3.0 * TOL, "{tag}: {past} past at {p:?}");
                }
                on_curves.push(p);
            }
        }
        let step = curves
            .iter()
            .map(|c| (c.span.max() - c.span.min()) / 600.0)
            .fold(0.0, f64::max);
        for i in 0..400 {
            let u = TAU * (f64::from(i) + 0.5) / 400.0;
            let (s, c) = fmath::sin_cos(u);
            let out = (mb * mb - ma * ma - d * d + 2.0 * ma * d * c) / (2.0 * (ma - mb - d * c));
            if !(0.0..=r).contains(&out) {
                continue;
            }
            let w = (r * r - out * out).sqrt();
            for h in [w, -w] {
                let p = place.origin() + (x * c + y * s) * (ma + out) + up * h;
                if inside(&ta, &ea, p) < 3.0 * TOL || inside(&tb, &eb, p) < 3.0 * TOL {
                    continue;
                }
                held += 1;
                let near = on_curves
                    .iter()
                    .map(|q| q.distance(p))
                    .fold(f64::INFINITY, f64::min);
                assert!(near <= step + 1e-3, "{tag}: {p:?} missed by {near}");
            }
        }
    }
    assert!(solved > 1400 && held > 5000, "{solved} solved, {held} held");
}
