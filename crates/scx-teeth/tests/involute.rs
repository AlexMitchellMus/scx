// Derived from solidcore `solidcore/crates/solidcore/src/teeth/tests/involute.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Involute splines,
// the shaft's teeth and the hub's tooth spaces, checked against their definition rather than
// against their formulas: a shaft's tooth must be exactly what the rack-shaped tool leaves. No
// outline that is accepted crosses itself, and a hub whose root rounds would reach the shaft's
// tips is refused exactly there: each shaft and hub the functions accept is turned and must run
// clear; each they refuse for an overlap is put together by hand, turned, and must overlap.
// Changes: the truths only, judged by closed forms: the circles, the involute function, the
// polar form of the flank, the fillet's smooth join, the rack model (rolled past the pieces
// themselves rather than an outline's samples) and the refusals, each now by its cause. The
// rack's search takes 4,000 steps rather than 20,000 (a debug-build test) before the same
// ternary refinement. Added: the closed-form radii and thickness over every case, the flank
// normal tangent to the base circle, the undercut limit of a sharp rack, the enclosures over
// intervals, the hub flank's involute form and the series' narrowing near the base circle.
// Outline, hub-from-shaft and fillet-proof tests are TE2's and TE3's.
//! Truths of the involute tooth, judged by closed forms.
#![allow(clippy::panic)] // a test helper names the case it fails on

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_nurbs::fit::CurveFn;
use scx_teeth::{
    HubSpaces, InvoluteRack, Join, Proof, Quantity, RackCut, TeethError, TeethRefusal, inv,
    roll_angle,
};

type Point = [f64; 2];

fn deg(d: f64) -> f64 {
    d.to_radians()
}

fn shaft_of(module: f64, teeth: u32, shift: f64) -> InvoluteRack {
    InvoluteRack {
        module,
        teeth,
        pressure_angle: deg(20.0),
        addendum: 1.0,
        dedendum: 1.25,
        shift,
        tip_round: 0.3,
        thinning: 0.0,
    }
}

fn spline_shaft() -> InvoluteRack {
    InvoluteRack {
        module: 1.5,
        teeth: 20,
        pressure_angle: deg(30.0),
        addendum: 0.5,
        dedendum: 0.85,
        shift: 0.0,
        tip_round: 0.4,
        thinning: 0.0,
    }
}

/// A spread of teeth: plain, shifted, few (undercut), steep flanks, a sharp tool, thinned.
fn cases() -> Vec<(&'static str, InvoluteRack)> {
    vec![
        ("shaft 20", shaft_of(2.0, 20, 0.0)),
        ("shaft 7, undercut", shaft_of(3.0, 7, 0.0)),
        ("shaft 9, undercut", shaft_of(1.0, 9, -0.1)),
        ("shaft 10 shifted", shaft_of(3.0, 10, 0.5)),
        ("shaft 120", shaft_of(0.5, 120, 0.2)),
        ("spline shaft", spline_shaft()),
        (
            "sharp tool",
            InvoluteRack {
                tip_round: 0.0,
                ..shaft_of(2.0, 30, 0.0)
            },
        ),
        (
            "sharp tool, undercut",
            InvoluteRack {
                tip_round: 0.0,
                ..shaft_of(2.0, 8, 0.0)
            },
        ),
        (
            "thinned",
            InvoluteRack {
                thinning: 0.12,
                ..shaft_of(2.5, 17, 0.1)
            },
        ),
        (
            "full round",
            InvoluteRack {
                tip_round: 0.47,
                ..shaft_of(2.0, 24, 0.0)
            },
        ),
    ]
}

fn cut(name: &str, e: &InvoluteRack) -> RackCut {
    e.cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|err| panic!("{name}: refused: {err}"))
}

/// `n + 1` parameters evenly over `[lo, hi]`.
fn samples(lo: f64, hi: f64, n: u32) -> impl Iterator<Item = f64> {
    (0..=n).map(move |i| lo + (hi - lo) * f64::from(i) / f64::from(n))
}

fn norm(p: Point) -> f64 {
    fmath::hypot(p[0], p[1])
}

/// The refusal `r` holds, if it is one (and then its kind is `Refused`).
fn refusal<T>(r: &Result<T, TeethError>) -> Option<TeethRefusal> {
    let e = r.as_ref().err();
    if let Some(e) = e {
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
    }
    e.and_then(TeethError::refusal)
}

fn out_of_range(r: Option<TeethRefusal>) -> Option<Quantity> {
    match r {
        Some(TeethRefusal::OutOfRange { what, .. }) => Some(what),
        _ => None,
    }
}

#[test]
fn the_circles_of_a_plain_shaft() {
    let g = cut("plain", &shaft_of(2.0, 20, 0.0));
    let cos20 = fmath::sin_cos(deg(20.0)).1;
    assert!((g.pitch_radius() - 20.0).abs() < 1e-12);
    assert!((g.base_radius() - 20.0 * cos20).abs() < 1e-12);
    assert!((g.tip_radius() - 22.0).abs() < 1e-12);
    assert!((g.root_radius() - 17.5).abs() < 1e-12);
    assert!((g.tooth_thickness() - PI).abs() < 1e-12);
    // A shift moves tip and root and thickens the tooth.
    let shifted = cut("shifted", &shaft_of(2.0, 20, 0.5));
    assert!((shifted.tip_radius() - 23.0).abs() < 1e-12);
    assert!((shifted.root_radius() - 18.5).abs() < 1e-12);
    let thicker = PI + 2.0 * fmath::tan(deg(20.0));
    assert!((shifted.tooth_thickness() - thicker).abs() < 1e-12);
}

/// `rb = m z cos a / 2` and `s = m (pi/2 + 2 x tan a) - thinning`, for every case.
#[test]
fn radii_and_thickness_are_the_closed_forms() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let (m, z, a, x) = (e.module, f64::from(e.teeth), e.pressure_angle, e.shift);
        let rb = m * z * fmath::cos(a) / 2.0;
        let s = m * (PI / 2.0 + 2.0 * x * fmath::tan(a)) - e.thinning;
        assert!(
            (c.base_radius() - rb).abs() <= 1e-14 * rb,
            "{name}: base radius"
        );
        assert!(
            (c.pitch_radius() - m * z / 2.0).abs() <= 1e-15 * rb,
            "{name}"
        );
        assert!(
            (c.tooth_thickness() - s).abs() <= 1e-14 * m,
            "{name}: thickness"
        );
        assert!((c.tip_radius() - (m * z / 2.0 + (e.addendum + x) * m)).abs() <= 1e-14 * m);
        assert!((c.root_radius() - (m * z / 2.0 - (e.dedendum - x) * m)).abs() <= 1e-14 * m);
        assert!((c.pitch() - PI * m).abs() <= 1e-15 * m);
    }
}

#[test]
fn the_involute_function() {
    // tan(a) - a at 20 degrees, worked out by hand: 0.363970 - 0.349066. And nothing at 0.
    assert!((inv(deg(20.0)) - 0.014_904).abs() < 1e-6);
    assert_eq!(inv(0.0), 0.0);
    // It rises with the angle.
    let values: Vec<f64> = [0.5, 5.0, 14.5, 20.0, 30.0, 45.0, 60.0, 80.0]
        .map(|d: f64| inv(deg(d)))
        .to_vec();
    assert!(values.windows(2).all(|w| w[0] < w[1]), "{values:?}");
}

/// `inv(acos(rb / R))`, the polar angle an involute has turned through at radius `R`.
fn inv_at(rb: f64, radius: f64) -> f64 {
    inv(fmath::acos((rb / radius).min(1.0)))
}

/// In polar form the flank is the involute: at radius `R` its angle is
/// `s/(2r) + inv a - inv(acos(rb/R))`.
#[test]
fn the_flank_is_the_involute_of_the_base_circle() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let (r, rb) = (c.pitch_radius(), c.base_radius());
        let flank = c.flank();
        let d = flank.domain();
        for v in samples(d.min(), d.max(), 200) {
            let p = flank.point(v);
            let radius = norm(p);
            assert!(
                radius >= rb * (1.0 - 1e-12),
                "{name}: below the base circle"
            );
            let expected =
                c.tooth_thickness() / (2.0 * r) + inv(e.pressure_angle) - inv_at(rb, radius);
            let angle = fmath::atan2(p[1], p[0]);
            assert!(
                (angle - expected).abs() < 1e-11,
                "{name}: off the involute at {radius}"
            );
            let at = radius.clamp(rb, c.tip_radius());
            let half = c.half_angle_at(at).unwrap_or(f64::NAN);
            assert!(
                (half - expected).abs() < 1e-11,
                "{name}: half angle at {radius}"
            );
            // The flank's height closed form inverts the point's radius. (Read the other way,
            // height from radius is ill-conditioned at the cusp, where the radius is
            // stationary.)
            let back = norm(flank.point(c.flank_height(at)));
            assert!((back - at).abs() < 1e-12 * r, "{name}: height at {radius}");
        }
        // It ends on the tip circle, where the tooth's top starts.
        let tip = flank.point(d.max());
        assert!((norm(tip) - c.tip_radius()).abs() < 1e-12 * r, "{name}");
        assert!(
            (fmath::atan2(tip[1], tip[0]) - c.tip_half_angle()).abs() < 1e-12,
            "{name}"
        );
    }
}

/// The flank's normal at each point is tangent to the base circle: the line through `P`
/// along the normal is `rb` from the axis, `|P . T| = rb` with `T` the unit tangent (from the
/// jet's first derivative).
#[test]
fn the_flank_normal_is_tangent_to_the_base_circle() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let (r, rb) = (c.pitch_radius(), c.base_radius());
        let flank = c.flank();
        let d = flank.domain();
        // The first sample of an undercut flank is the cusp on the base circle, where the
        // tangent is the limit; start one step in.
        for v in samples(d.min(), d.max(), 100).skip(1) {
            let [x, y] = flank.eval(Jet2::variable(Ivl::from(v)));
            let (p, t) = ([x.f.mid(), y.f.mid()], [x.d1.mid(), y.d1.mid()]);
            let along = (p[0] * t[0] + p[1] * t[1]) / norm(t);
            assert!(
                (along.abs() - rb).abs() < 1e-9 * r,
                "{name}: the normal at v = {v} is {} from the axis, rb = {rb}",
                along.abs()
            );
        }
    }
}

fn holds(i: Ivl, x: f64) -> bool {
    i.lo <= x && x <= i.hi
}

/// Over an interval of the parameter, each piece's enclosure holds its points.
#[test]
fn every_piece_encloses_its_points() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let (flank, fillet) = (c.flank(), c.fillet());
        let check = |lo: f64, hi: f64, f: &dyn Fn(Ivl) -> [Ivl; 2], p: &dyn Fn(f64) -> Point| {
            let enc = f(Ivl::new(lo, hi));
            for t in samples(lo, hi, 16) {
                let q = p(t);
                assert!(
                    holds(enc[0], q[0]) && holds(enc[1], q[1]),
                    "{name}: {q:?} not in {enc:?}"
                );
            }
        };
        let (d, g) = (flank.domain(), fillet.domain());
        for k in 0..8 {
            let (k0, k1) = (f64::from(k) / 8.0, f64::from(k + 1) / 8.0);
            let (a, b) = (
                d.min() + (d.max() - d.min()) * k0,
                d.min() + (d.max() - d.min()) * k1,
            );
            check(a, b, &|t| flank.eval(t), &|t| flank.point(t));
            let (a, b) = (
                g.min() + (g.max() - g.min()) * k0,
                g.min() + (g.max() - g.min()) * k1,
            );
            check(a, b, &|t| fillet.eval(t), &|t| fillet.point(t));
        }
        assert!(flank.breaks().is_empty() && fillet.breaks().is_empty());
    }
}

/// The fillet ends where the flank starts. Where the tooth is not undercut it runs in with
/// the same tangent, at the rack flank's tangent point; where it is, it crosses the flank
/// above the base circle, at a corner.
#[test]
fn the_fillet_runs_into_the_flank_smoothly_unless_the_tooth_is_undercut() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let (flank, fillet) = (c.flank(), c.fillet());
        let r = c.pitch_radius();
        let (v, phi) = (flank.domain().min(), fillet.domain().max());
        assert_eq!(c.join().at(), (phi, v), "{name}");
        let (p, q) = (flank.point(v), fillet.point(phi));
        assert!(
            norm([p[0] - q[0], p[1] - q[1]]) < 1e-12 * r,
            "{name}: {p:?} vs {q:?}"
        );
        if c.is_undercut() {
            assert!(matches!(c.join(), Join::Crossing { .. }), "{name}");
            assert!(norm(p) > c.base_radius(), "{name}");
            continue;
        }
        assert!(matches!(c.join(), Join::Tangent { .. }), "{name}");
        let [fx, fy] = flank.eval(Jet2::variable(Ivl::from(v)));
        let [gx, gy] = fillet.eval(Jet2::variable(Ivl::from(phi)));
        let (a, b) = ([fx.d1.mid(), fy.d1.mid()], [gx.d1.mid(), gy.d1.mid()]);
        let turn = fmath::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
        assert!(
            turn.abs() < 1e-9,
            "{name}: a corner of {turn} where the fillet meets the flank"
        );
    }
    let undercut = |e: InvoluteRack| cut("", &e).is_undercut();
    assert!(undercut(shaft_of(3.0, 7, 0.0)) && undercut(shaft_of(1.0, 9, -0.1)));
    assert!(!undercut(shaft_of(2.0, 20, 0.0)) && !undercut(shaft_of(3.0, 10, 0.5)));
}

/// A sharp rack undercuts exactly below `z_min = 2 (h - x) / sin^2 a`, `h` the rack's depth
/// in modules (the dedendum).
#[test]
fn a_sharp_rack_undercuts_below_the_closed_form_count() {
    for (pa, ded, shift) in [
        (20.0, 1.25, 0.0),
        (20.0, 1.0, 0.0),
        (14.5, 1.25, 0.1),
        (30.0, 0.85, -0.2),
    ] {
        let a = deg(pa);
        let z_min = 2.0 * (ded - shift) / (fmath::sin(a) * fmath::sin(a));
        for teeth in 3..80_u32 {
            let e = InvoluteRack {
                pressure_angle: a,
                dedendum: ded,
                tip_round: 0.0,
                ..shaft_of(1.0, teeth, shift)
            };
            let Ok(c) = e.cut(&mut Budget::unlimited(), &Stop::new()) else {
                continue;
            };
            let z = f64::from(teeth);
            if (z - z_min).abs() > 1e-9 {
                assert_eq!(
                    c.is_undercut(),
                    z < z_min,
                    "{pa}° h {ded} x {shift}: z {teeth}, z_min {z_min}"
                );
            }
        }
    }
}

// -------------------------------------------------------------------------------------------
// The definition: a rack rolling on the pitch circle
// -------------------------------------------------------------------------------------------

/// The rack that cuts `e`, written down from its description alone, as the test's own model
/// of the tool.
struct Rack {
    r: f64,
    pitch: f64,
    sin: f64,
    cos: f64,
    rho: f64,
    /// The centres of a rack tooth's two tip rounds.
    left: Point,
    right: Point,
}

impl Rack {
    fn of(e: &InvoluteRack) -> Rack {
        let (sin, cos) = fmath::sin_cos(e.pressure_angle);
        let (m, pitch) = (e.module, PI * e.module);
        let thickness = pitch / 2.0 + 2.0 * e.shift * m * sin / cos - e.thinning;
        let (rho, depth) = (e.tip_round * m, (e.dedendum - e.shift) * m);
        // A rack tooth between two spaces: its flanks cross the line of rolling at half the
        // shaft tooth's thickness from the middle of each space, and lean so that the tooth
        // narrows towards its tip.
        let across = rho - depth;
        let along = thickness / 2.0 + (rho - across * sin) / cos;
        Rack {
            r: m * f64::from(e.teeth) / 2.0,
            pitch,
            sin,
            cos,
            rho,
            left: [along, across],
            right: [pitch - along, across],
        }
    }

    /// The distance from a point of the rack's plane to one rack tooth, negative inside.
    fn one_tooth(&self, u: f64, v: f64) -> f64 {
        let ray = |c: Point, dir: Point| {
            let t = ((u - c[0]) * dir[0] + (v - c[1]) * dir[1]).max(0.0);
            fmath::hypot(u - c[0] - t * dir[0], v - c[1] - t * dir[1])
        };
        let between = fmath::hypot(
            u - u.clamp(self.left[0], self.right[0].max(self.left[0])),
            v - self.left[1],
        );
        let to_drawn_in = ray(self.left, [-self.sin, self.cos])
            .min(ray(self.right, [self.sin, self.cos]))
            .min(between);
        let inside = (u - self.left[0]) * self.cos + (v - self.left[1]) * self.sin >= 0.0
            && (self.right[0] - u) * self.cos + (v - self.right[1]) * self.sin >= 0.0
            && v >= self.left[1];
        if inside {
            -to_drawn_in - self.rho
        } else {
            to_drawn_in - self.rho
        }
    }

    /// The distance from a point of the shaft to the rack rolled to the angle `phi`.
    fn distance(&self, g: Point, phi: f64) -> f64 {
        let (sn, cs) = fmath::sin_cos(phi);
        let u = self.r * phi + (-g[0] * sn + g[1] * cs);
        let v = g[0] * cs + g[1] * sn - self.r;
        let u = u.rem_euclid(self.pitch);
        self.one_tooth(u, v)
            .min(self.one_tooth(u - self.pitch, v))
            .min(self.one_tooth(u + self.pitch, v))
    }

    /// The closest the rack ever comes to a point of the shaft while it rolls past.
    fn closest(&self, g: Point, window: f64) -> f64 {
        const STEPS: u32 = 4_000;
        let middle = fmath::atan2(g[1], g[0]);
        let at = |i: u32| middle - window + 2.0 * window * f64::from(i) / f64::from(STEPS);
        let (mut best, mut best_i) = (f64::INFINITY, 0);
        for i in 0..=STEPS {
            let d = self.distance(g, at(i));
            if d < best {
                (best, best_i) = (d, i);
            }
        }
        let (mut lo, mut hi) = (at(best_i.saturating_sub(1)), at((best_i + 1).min(STEPS)));
        for _ in 0..200 {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if self.distance(g, a) < self.distance(g, b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        best.min(self.distance(g, 0.5 * (lo + hi)))
    }
}

/// Every point of the flank and fillet, each from its end to the join, is touched by the rack
/// and never passed through; on an undercut tooth the involute's foot on the base circle is
/// shown cut away.
#[test]
fn an_external_tooth_is_exactly_what_the_rack_leaves() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let rack = Rack::of(&e);
        let window = fmath::acos(c.root_radius() / c.tip_radius()) + 0.2;
        let tolerance = 2e-8 * e.module;
        let (flank, fillet) = (c.flank(), c.fillet());
        let (d, g) = (flank.domain(), fillet.domain());
        let mut points: Vec<Point> = samples(d.min(), d.max(), 12)
            .map(|v| flank.point(v))
            .collect();
        points.extend(samples(g.min(), g.max(), 12).map(|phi| fillet.point(phi)));
        for p in points {
            let closest = rack.closest(p, window);
            assert!(
                closest.abs() < tolerance,
                "{name}: {p:?} is {closest} from the rack"
            );
        }
        if c.is_undercut() {
            let foot = rack.closest(flank.point(c.flank_height(c.base_radius())), window);
            assert!(
                foot < -tolerance,
                "{name}: the flank's foot is not cut away ({foot})"
            );
        }
        // The top of the tooth is never reached.
        let top = c.tip_half_angle();
        for a in samples(-top, top, 8) {
            let (s, co) = fmath::sin_cos(a);
            let p = [c.tip_radius() * co, c.tip_radius() * s];
            assert!(
                rack.closest(p, window) > -tolerance,
                "{name}: the rack cuts the tip"
            );
        }
    }
}

// -------------------------------------------------------------------------------------------
// The join of an undercut tooth, and its root fillets kept apart
// -------------------------------------------------------------------------------------------

/// Undercut teeth: the undercut cases above, and the corpus's few-teeth shafts.
fn undercut_cases() -> Vec<(String, InvoluteRack)> {
    let mut out: Vec<(String, InvoluteRack)> = cases()
        .into_iter()
        .map(|(name, e)| (name.to_owned(), e))
        .collect();
    for teeth in [6, 8, 10, 12, 15] {
        for pa in [14.5, 20.0] {
            for tip_round in [0.0, 0.25] {
                let e = InvoluteRack {
                    module: 1.0,
                    pressure_angle: deg(pa),
                    tip_round,
                    ..shaft_of(1.0, teeth, 0.0)
                };
                out.push((format!("{teeth} teeth {pa}° round {tip_round}"), e));
            }
        }
    }
    out.retain(
        |(_, e)| matches!(e.cut(&mut Budget::unlimited(), &Stop::new()), Ok(c) if c.is_undercut()),
    );
    out
}

/// The crossing lies on both curves inside the box proved to hold it: the fillet over the
/// box's angles and the flank over its heights overlap, the box is tight, and the fillet's
/// points before the crossing lie inside the involute (their angle below the tooth's half
/// angle at their radius) and those just after it outside.
#[test]
fn the_crossing_lies_on_both_curves_inside_its_box() {
    let cases = undercut_cases();
    assert!(cases.len() >= 10, "{}", cases.len());
    for (name, e) in cases {
        let c = cut(&name, &e);
        let Join::Crossing { phi, v, proved } = c.join() else {
            panic!("{name}: not a crossing");
        };
        assert!(holds(proved[0], phi) && holds(proved[1], v), "{name}");
        let (f, g) = (c.fillet().eval(proved[0]), c.flank().eval(proved[1]));
        for (a, b) in f.iter().zip(&g) {
            assert!(a.lo <= b.hi && b.lo <= a.hi, "{name}: {f:?} misses {g:?}");
        }
        let r = c.pitch_radius();
        assert!(
            proved[0].hi - proved[0].lo < 1e-12 && proved[1].hi - proved[1].lo < 1e-12 * r,
            "{name}: {proved:?}"
        );
        let inside = |p: Point| {
            let radius = norm(p);
            radius < c.base_radius()
                || fmath::atan2(p[1], p[0]) < c.half_angle_at(radius).unwrap_or(f64::INFINITY)
        };
        let fillet = c.fillet();
        let from = fillet.domain().min();
        for t in samples(from, phi - 1e-6 * (phi - from), 400) {
            assert!(
                inside(fillet.point(t)),
                "{name}: outside at {t} before {phi}"
            );
        }
        assert!(
            !inside(fillet.point(phi + 1e-6 * (phi - from))),
            "{name}: still inside after {phi}"
        );
    }
}

/// A sharp rack's undercut tooth is made with its crossing proved down to just below
/// `z_min`.
#[test]
fn a_sharp_rack_just_below_z_min_is_joined() {
    for (pa, ded, shift) in [(20.0, 1.0, 0.0), (20.0, 1.25, 0.0), (14.5, 1.25, 0.1)] {
        let a = deg(pa);
        let z_min = 2.0 * (ded - shift) / (fmath::sin(a) * fmath::sin(a));
        let teeth = z_min.ceil() as u32 - 1;
        let e = InvoluteRack {
            pressure_angle: a,
            dedendum: ded,
            tip_round: 0.0,
            ..shaft_of(1.0, teeth, shift)
        };
        let c = cut(&format!("{pa}° h {ded} x {shift}: z {teeth}"), &e);
        assert!(c.is_undercut() && matches!(c.join(), Join::Crossing { .. }));
    }
}

/// A sharp rack at exactly `z_min` (30°, depth 1.25: 10 teeth) touches the base circle with
/// its tangent point, which rounding cannot place on either side: the tooth is made, joined
/// smoothly at the flank's foot.
#[test]
fn a_sharp_rack_at_z_min_is_joined_at_the_foot() {
    for (module, shift) in [(1.0, 0.0), (2.5, 0.0), (1.0, -0.25)] {
        let a = deg(30.0);
        let teeth = (2.0 * (1.25 - shift) / 0.25_f64) as u32;
        let e = InvoluteRack {
            pressure_angle: a,
            tip_round: 0.0,
            ..shaft_of(module, teeth, shift)
        };
        let c = cut(&format!("m {module} x {shift}: z {teeth}"), &e);
        let (phi, v) = c.join().at();
        let r = c.pitch_radius();
        assert!(!c.is_undercut() && matches!(c.join(), Join::Tangent { .. }));
        let (p, q) = (c.fillet().point(phi), c.flank().point(v));
        let gap = norm([p[0] - q[0], p[1] - q[1]]);
        assert!(gap <= 1e-12 * r, "m {module} x {shift}: {gap}");
        assert!((norm(c.flank().point(v)) - c.base_radius()).abs() <= 1e-9 * r);
    }
}

/// The rack's closest approach to the middle of the tooth (the positive x axis) near
/// `radius`.
fn deepest(e: &InvoluteRack, radius: f64) -> f64 {
    let rack = Rack::of(e);
    let root = e.module * (f64::from(e.teeth) / 2.0 - (e.dedendum - e.shift));
    let window = fmath::acos((root.max(1e-3) / radius).min(1.0)) + 0.3;
    samples(0.9 * radius, 1.1 * radius, 100)
        .map(|along| rack.closest([along, 0.0], window))
        .fold(f64::INFINITY, f64::min)
}

fn cut_through(e: &InvoluteRack) -> bool {
    refusal(&e.cut(&mut Budget::unlimited(), &Stop::new())) == Some(TeethRefusal::CutThrough)
}

/// A deeply undercut tooth whose two root fillets would cut through each other is refused
/// exactly where the rack starts to reach the middle of the tooth: drawn back a little less,
/// the test's own rack never reaches the middle; a little more, it passes through it.
#[test]
fn a_tooth_the_rack_would_cut_through_at_its_root_is_refused_exactly_there() {
    let families = [
        InvoluteRack {
            pressure_angle: deg(14.5),
            tip_round: 0.0,
            ..shaft_of(2.0, 6, 0.0)
        },
        InvoluteRack {
            pressure_angle: deg(14.5),
            ..shaft_of(2.0, 6, 0.0)
        },
        InvoluteRack {
            pressure_angle: deg(20.0),
            thinning: 0.3,
            dedendum: 1.6,
            ..shaft_of(1.5, 9, 0.0)
        },
        InvoluteRack {
            pressure_angle: deg(17.5),
            tip_round: 0.1,
            ..shaft_of(3.0, 5, 0.0)
        },
    ];
    for family in families {
        let at = |shift: f64| InvoluteRack { shift, ..family };
        let made = |shift: f64| {
            at(shift)
                .cut(&mut Budget::unlimited(), &Stop::new())
                .is_ok()
        };
        assert!(made(0.0), "{family:?}");
        let mut through = 0.0;
        for _ in 0..40 {
            through -= 0.05;
            if cut_through(&at(through)) {
                break;
            }
        }
        assert!(cut_through(&at(through)), "{family:?}");
        let mut standing = through + 0.05;
        assert!(made(standing), "{family:?}");
        for _ in 0..50 {
            let mid = 0.5 * (standing + through);
            let got = at(mid).cut(&mut Budget::unlimited(), &Stop::new());
            if matches!(got, Err(TeethError::NotProved(Proof::FilletSeparation))) {
                // At the touching shift, within rounding: neither side can be shown.
                break;
            }
            if refusal(&got) == Some(TeethRefusal::CutThrough) {
                through = mid;
            } else {
                standing = mid;
            }
        }
        let (kept, lost) = (at(standing + 1e-3), at(standing - 1e-3));
        assert!(made(standing + 1e-3) && cut_through(&lost), "{family:?}");
        // Where the upper fillet of the kept tooth comes closest to the middle of the tooth.
        let fillet = cut("kept", &kept).fillet();
        let d = fillet.domain();
        let nearest = samples(d.min(), d.max(), 4000)
            .map(|t| fillet.point(t))
            .min_by(|a, b| fmath::atan2(a[1], a[0]).total_cmp(&fmath::atan2(b[1], b[0])))
            .unwrap_or_else(|| panic!("{family:?}: no samples"));
        let radius = norm(nearest);
        assert!(
            deepest(&kept, radius) > 0.0,
            "{family:?}: the rack reaches the middle of a tooth that is kept"
        );
        assert!(
            deepest(&lost, radius) < 0.0,
            "{family:?}: the rack never reaches the middle of a refused tooth"
        );
    }
}

/// A shaft of six teeth drawn back so far that its outline would cross itself in twelve
/// places at the root is refused as cut through.
#[test]
fn a_deeply_undercut_tooth_is_refused_as_cut_through() {
    let twelve_crossings = InvoluteRack {
        module: 2.0,
        teeth: 6,
        pressure_angle: deg(14.5),
        addendum: 1.0,
        dedendum: 1.25,
        shift: -0.6,
        tip_round: 0.0,
        thinning: 0.0,
    };
    for tip_round in [0.0, 0.3] {
        for thinning in [0.0, 0.1] {
            let e = InvoluteRack {
                tip_round,
                thinning,
                ..twelve_crossings
            };
            assert!(cut_through(&e), "{e:?}");
        }
    }
}

/// Teeth whose root fillet reaches the root circle just short of the middle of the space,
/// by the relative margins 1e-6, 1e-8 and 1e-12 (the rack's tip round chosen so that its
/// centre stands at `pitch/2 (1 - eps)`): the first two are made; the last is made or named
/// unproved, never refused as crossing.
#[test]
fn a_fillet_near_the_edge_is_proved_or_named_unproved() {
    for (teeth, pa) in [(24, 20.0), (30, 25.0), (40, 30.0)] {
        for eps in [1e-6, 1e-8, 1e-12] {
            let (sin, cos) = fmath::sin_cos(deg(pa));
            let half_pitch = PI / 2.0;
            let s = half_pitch;
            let depth = 1.25;
            let rho = ((half_pitch * (1.0 - eps) - s / 2.0) * cos - depth * sin) / (1.0 - sin);
            let e = InvoluteRack {
                module: 1.0,
                teeth,
                pressure_angle: deg(pa),
                addendum: 1.0,
                dedendum: 1.25,
                shift: 0.0,
                tip_round: rho,
                thinning: 0.0,
            };
            let made = e.cut(&mut Budget::unlimited(), &Stop::new());
            if let Ok(c) = &made {
                let z = f64::from(teeth);
                let margin = (PI / z - c.fillet().domain().min()) / (PI / z);
                assert!(
                    (margin / eps - 1.0).abs() < 0.05,
                    "{teeth} {pa} {eps}: {margin}"
                );
            }
            assert!(
                made.is_ok()
                    || (eps < 1e-8 && made == Err(TeethError::NotProved(Proof::FilletSeparation))),
                "{teeth} {pa} {eps}: {:?}",
                made.err()
            );
        }
    }
}

/// The work is the caller's: a budget spent before the tooth is proved, or a stop, ends it.
#[test]
fn a_spent_budget_or_a_stop_ends_the_cut() {
    for e in [shaft_of(2.0, 20, 0.0), shaft_of(3.0, 7, 0.0)] {
        let mut budget = Budget::unlimited();
        assert!(e.cut(&mut budget, &Stop::new()).is_ok());
        let used = budget.used();
        assert!(used > 0);
        assert!(e.cut(&mut Budget::new(used), &Stop::new()).is_ok());
        let short = e.cut(&mut Budget::new(used - 1), &Stop::new());
        assert!(matches!(short, Err(TeethError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = e.cut(&mut Budget::unlimited(), &stop);
        assert!(
            matches!(stopped, Err(TeethError::Stopped(_))),
            "{stopped:?}"
        );
    }
}

#[test]
fn what_cannot_be_cut_is_refused_by_its_cause() {
    use TeethRefusal::*;
    let ok = shaft_of(2.0, 20, 0.0);
    let why = |e: InvoluteRack| refusal(&e.cut(&mut Budget::unlimited(), &Stop::new()));
    assert_eq!(
        out_of_range(why(InvoluteRack { module: 0.0, ..ok })),
        Some(Quantity::Module)
    );
    assert_eq!(
        out_of_range(why(InvoluteRack {
            module: f64::NAN,
            ..ok
        })),
        Some(Quantity::Module)
    );
    assert_eq!(
        out_of_range(why(InvoluteRack { teeth: 0, ..ok })),
        Some(Quantity::Teeth)
    );
    // Two teeth this deep reach past the axis (the pin refused any count below 3).
    assert_eq!(why(InvoluteRack { teeth: 2, ..ok }), Some(RootInsideAxis));
    assert_eq!(
        out_of_range(why(InvoluteRack {
            pressure_angle: 0.0,
            ..ok
        })),
        Some(Quantity::PressureAngle)
    );
    assert_eq!(
        out_of_range(why(InvoluteRack {
            pressure_angle: FRAC_PI_2 + 1e-9,
            ..ok
        })),
        Some(Quantity::PressureAngle)
    );
    // Steep flanks: the tool's rounds would overlap; the pin's 50° cap is not geometric.
    assert_eq!(
        why(InvoluteRack {
            pressure_angle: deg(89.0),
            ..ok
        }),
        Some(TipRoundsOverlap)
    );
    assert_eq!(
        why(InvoluteRack {
            pressure_angle: FRAC_PI_2,
            ..ok
        }),
        Some(TipRoundsOverlap)
    );
    assert_eq!(
        why(InvoluteRack {
            tip_round: 0.6,
            ..ok
        }),
        Some(TipRoundsOverlap)
    );
    assert_eq!(
        why(InvoluteRack {
            tip_round: 1.3,
            ..ok
        }),
        Some(RootAboveTipRound)
    );
    assert_eq!(
        out_of_range(why(InvoluteRack {
            tip_round: -0.1,
            ..ok
        })),
        Some(Quantity::TipRound)
    );
    assert_eq!(
        why(InvoluteRack {
            addendum: 4.0,
            ..ok
        }),
        Some(PointedBelowTip)
    );
    assert_eq!(
        why(InvoluteRack {
            addendum: -2.0,
            ..ok
        }),
        Some(NoFlankLeft)
    );
    assert_eq!(
        why(InvoluteRack {
            dedendum: 4.9,
            teeth: 5,
            ..ok
        }),
        Some(RootInsideAxis)
    );
    assert_eq!(
        why(InvoluteRack {
            thinning: 10.0,
            ..ok
        }),
        Some(ToothThickness)
    );
    assert_eq!(
        why(InvoluteRack {
            thinning: -10.0,
            ..ok
        }),
        Some(ToothThickness)
    );
    assert_eq!(
        out_of_range(why(InvoluteRack {
            shift: f64::INFINITY,
            ..ok
        })),
        Some(Quantity::Shift)
    );
    assert_eq!(
        why(InvoluteRack {
            module: 1e308,
            ..ok
        }),
        Some(Overflow)
    );
    let c = cut("ok", &ok);
    for radius in [5.0, f64::NAN, c.tip_radius() * 1.01] {
        assert_eq!(
            out_of_range(refusal(&c.half_angle_at(radius))),
            Some(Quantity::Radius)
        );
    }
    // A large count, past the pin's cap of 2000, is fine.
    assert!(
        shaft_of(0.01, 100_000, 0.0)
            .cut(&mut Budget::unlimited(), &Stop::new())
            .is_ok()
    );
}

// -------------------------------------------------------------------------------------------
// A hub's spaces
// -------------------------------------------------------------------------------------------

/// The hub that fits the spline shaft with the pin's fit: side clearance 0.06, hub addendum
/// 0.5 modules, tip clearance 0.2, fillet 0.3.
fn hub() -> HubSpaces {
    let shaft = spline_shaft();
    let c = cut("spline shaft", &shaft);
    HubSpaces {
        module: shaft.module,
        teeth: shaft.teeth,
        pressure_angle: shaft.pressure_angle,
        space_width: c.tooth_thickness() + 0.06,
        minor_radius: c.pitch_radius() - 0.5 * shaft.module,
        major_radius: c.tip_radius() + 0.2,
        fillet_radius: 0.3,
    }
}

/// The hub flank is the involute: at radius `R` its angle is `c - inv(acos(rb/R))`, it starts
/// at the tips and ends at the form radius, and its normal is tangent to the base circle.
#[test]
fn the_hub_flank_is_the_involute_of_the_base_circle() {
    let h = hub();
    let f = match h.form() {
        Ok(f) => f,
        Err(e) => panic!("{e}"),
    };
    let rb = f.base_radius();
    let a = h.pressure_angle;
    assert!((rb - h.module * f64::from(h.teeth) * fmath::cos(a) / 2.0).abs() < 1e-13 * rb);
    let c = h.space_width / (2.0 * f.pitch_radius()) + inv(a);
    assert!((f.half_at_base() - c).abs() < 1e-15);
    assert!((f.half_at_minor() - (c - inv_at(rb, h.minor_radius))).abs() < 1e-13);
    let flank = f.flank();
    let d = flank.domain();
    assert!((norm(flank.point(d.min())) - h.minor_radius).abs() < 1e-12 * rb);
    assert!((norm(flank.point(d.max())) - f.form_radius()).abs() < 1e-12 * rb);
    for roll in samples(d.min(), d.max(), 100) {
        let p = flank.point(roll);
        let radius = norm(p);
        let expected = c - inv_at(rb, radius);
        assert!(
            (fmath::atan2(p[1], p[0]) - expected).abs() < 1e-12,
            "at {radius}"
        );
        let [x, y] = flank.eval(Jet2::variable(Ivl::from(roll)));
        let t = [x.d1.mid(), y.d1.mid()];
        let along = (p[0] * t[0] + p[1] * t[1]) / norm(t);
        assert!(
            (along.abs() - rb).abs() < 1e-9 * rb,
            "normal at {roll}: {along}"
        );
    }
}

/// Near the base circle the hub flank's enclosure takes the series for its turn: narrower
/// than the closed form's over the same lengths, and still holding the points.
#[test]
fn near_the_base_circle_the_hub_flank_enclosure_is_narrower() {
    let f = match hub().form() {
        Ok(f) => f,
        Err(e) => panic!("{e}"),
    };
    let flank = f.flank();
    let (rb, c) = (f.base_radius(), f.half_at_base());
    let closed = |l: Ivl| {
        let u = l / Ivl::from(rb);
        let psi = Ivl::from(c) - (u - <Ivl as scx_num::trig::Trig>::atan2(u, Ivl::from(1.0)));
        let rho = (scx_num::trig::Ranged::sqr(l) + Ivl::from(rb) * Ivl::from(rb)).sqrt();
        let (s, co) = scx_num::trig::Trig::sin_cos(psi);
        [rho * co, rho * s]
    };
    for &(l0, w) in &[(1e-3, 1e-6), (0.01, 1e-4), (0.5, 1e-3), (2.0, 1e-2)] {
        let l = Ivl::new(l0, l0 + w);
        let series = flank.eval(l);
        let plain = closed(l);
        for t in samples(l.lo, l.hi, 8) {
            let p = flank.point(t);
            assert!(holds(series[0], p[0]) && holds(series[1], p[1]), "{t}");
        }
        let size = |e: [Ivl; 2]| (e[0].hi - e[0].lo).max(e[1].hi - e[1].lo);
        println!(
            "hub flank at {l0} + {w}: width {:.3e} vs closed {:.3e}",
            size(series),
            size(plain)
        );
        assert!(
            size(series) <= size(plain),
            "at {l0}: {series:?} vs {plain:?}"
        );
        if l0 < 0.5 {
            assert!(size(series) < 0.6 * size(plain), "at {l0}: no narrower");
        }
    }
    // The roll angle the flank turns by is the f64 function at a point.
    let p = flank.point(1.0);
    let expected = c - roll_angle(1.0 / rb);
    assert!((fmath::atan2(p[1], p[0]) - expected).abs() < 1e-15);
}

#[test]
fn hub_spaces_that_cannot_be_made_are_refused_by_their_cause() {
    use TeethRefusal::*;
    let ok = hub();
    assert!(ok.form().is_ok());
    let why = |h: HubSpaces| refusal(&h.form());
    assert_eq!(
        out_of_range(why(HubSpaces {
            space_width: 0.0,
            ..ok
        })),
        Some(Quantity::SpaceWidth)
    );
    assert_eq!(
        why(HubSpaces {
            space_width: 100.0,
            ..ok
        }),
        Some(SpacesAsWideAsPitch)
    );
    assert_eq!(
        why(HubSpaces {
            minor_radius: 10.0,
            ..ok
        }),
        Some(TipsBelowBase)
    );
    assert_eq!(
        why(HubSpaces {
            major_radius: ok.minor_radius,
            ..ok
        }),
        Some(RootsInsideRound)
    );
    assert_eq!(
        why(HubSpaces {
            fillet_radius: 1.6,
            ..ok
        }),
        Some(RootRoundsOverlap)
    );
    assert_eq!(
        why(HubSpaces {
            fillet_radius: 1.8,
            ..ok
        }),
        Some(RootsInsideRound)
    );
    assert_eq!(
        why(HubSpaces {
            space_width: 4.6,
            ..ok
        }),
        Some(SpacesMeetAtTips)
    );
    assert_eq!(
        out_of_range(why(HubSpaces { teeth: 0, ..ok })),
        Some(Quantity::Teeth)
    );
    assert_eq!(
        out_of_range(why(HubSpaces {
            module: f64::NAN,
            ..ok
        })),
        Some(Quantity::Module)
    );
    assert_eq!(
        out_of_range(why(HubSpaces {
            fillet_radius: -1.0,
            ..ok
        })),
        Some(Quantity::FilletRadius)
    );
}
