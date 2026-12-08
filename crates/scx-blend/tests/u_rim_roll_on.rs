// Written for solidcorex. Apache-2.0.
//! Row PF2010 (SolidCraft): an r2 round along the rim of a U slot whose wall runs out through
//! a block's rounded corner.
//!
//! The block is `[-50, 50] x [-50, 50] x [0, 20]` with every edge rounded 10. As the block is
//! 20 tall, the top and bottom rounds of each side meet at `z = 10` and each vertical corner
//! keeps only its corner patches, all on the sphere of radius 10 about `(+-40, +-40, 10)`. A
//! square `[-40, 40]^2` is cut through it and the side `x > 40` between `y = +-40` cut away,
//! which leaves a U open towards `+x`; its two inner vertical corners at `x = -40` are rounded
//! 22. Each slot wall `y = +-40` passes through the centre of the corner sphere beyond it, so
//! past `x = 40` the wall's rim is a half circle on that sphere, and the rim runs on tangent
//! into the top and bottom planes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// The U part before the r2 round: the slot `x > -40, |y| < 40` cut, then its inner corners.
fn part() -> Result<Brep, scx_blend::InsertError> {
    let b = block([-50.0, -50.0, 0.0], [50.0, 50.0, 20.0]);
    let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let b = rounded(&b, all, 10.0).unwrap();
    let slot = block([-40.0, -40.0, -5.0], [160.0, 40.0, 25.0]);
    let b = with_cx(|cx| boolean(&b, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let b = rounded(&b, vec![edge_at(&b, [-40.0, -40.0, 10.0])], 22.0)?;
    rounded(&b, vec![edge_at(&b, [-40.0, 40.0, 10.0])], 22.0)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The r2 round of the rim loop through the corner sphere's edge at `(45, -40, 18.66)`, the
/// loop the edge runs on into within half a degree.
fn rim_round(b: &Brep) -> Result<Brep, scx_blend::InsertError> {
    let e = edge_at(b, [45.0, -40.0, 18.66]);
    let chain = scx_bodyq::tangent_edge_chain(
        b,
        &[e],
        &[],
        scx_bodyq::ChainAngles::one(0.5f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    rounded(b, chain.edges, 2.0)
}

/// The slot of an oracle part: half-width `w`, inner vertical corners rounded `c` (0: sharp).
/// With `back` the slot ends at `x = -40` and the whole rim loop is rounded; without it only
/// the wall `y = -w`'s rim is, and the oracle is that of the prong `y < -w` run on unchanged
/// past `x = -40` and counted over `x > -40` alone: the round ending flat on the back wall's
/// plane.
#[derive(Clone, Copy)]
struct Slot {
    w: f64,
    c: f64,
    back: bool,
}

/// Brett's part: the slot of half-width 40 with its corners rounded 22.
const BRETT: Slot = Slot {
    w: 40.0,
    c: 22.0,
    back: true,
};

impl Slot {
    /// `R = [-40 + c, inf) x [-(w - c), w - c]`: the slot is the points within `c` of it.
    fn onto_r(self, x: f64, y: f64) -> (f64, f64) {
        let h = self.w - self.c;
        let a = if self.back { x.max(-40.0 + self.c) } else { x };
        (a, y.clamp(-h, h))
    }

    fn off_r(self, x: f64, y: f64) -> f64 {
        let (a, b) = self.onto_r(x, y);
        fmath::hypot(x - a, y - b)
    }

    /// `Q`'s boundary (the points `c + 2` off `R`) by arc length `t` from `(200, -(w + 2))`:
    /// the line `y = -(w + 2)`, the quarter circle of radius `c + 2` about `R`'s corner
    /// `(-40 + c, -(w - c))`, the line `x = -42`, the quarter about `(-40 + c, w - c)`, the
    /// line `y = w + 2`.
    fn q_rim(self, t: f64) -> (f64, f64) {
        use std::f64::consts::{FRAC_PI_2, PI};
        let (r, x0, h) = (self.c + 2.0, -40.0 + self.c, self.w - self.c);
        let arc = FRAC_PI_2 * r;
        let t1 = 200.0 - x0;
        let (t2, t3) = (t1 + arc, t1 + arc + 2.0 * h);
        let t4 = t3 + arc;
        if t <= t1 || !self.back {
            (200.0 - t, -h - r)
        } else if t <= t2 {
            let a = -FRAC_PI_2 - (t - t1) / r;
            (x0 + r * fmath::cos(a), -h + r * fmath::sin(a))
        } else if t <= t3 {
            (x0 - r, -h + (t - t2))
        } else if t <= t4 {
            let a = PI - (t - t3) / r;
            (x0 + r * fmath::cos(a), h + r * fmath::sin(a))
        } else {
            (x0 + (t - t4), h + r)
        }
    }

    /// The arc length on `Q`'s boundary of the point nearest `(x, y)` (outside `R`).
    fn q_rim_at(self, x: f64, y: f64) -> f64 {
        use std::f64::consts::{FRAC_PI_2, PI};
        let (r, x0, h) = (self.c + 2.0, -40.0 + self.c, self.w - self.c);
        let arc = FRAC_PI_2 * r;
        let t1 = 200.0 - x0;
        let (a, b) = self.onto_r(x, y);
        if !self.back || (a > x0 && b <= -h) {
            200.0 - x
        } else if b <= -h {
            let ang = fmath::atan2(y + h, x - x0);
            let ang = if ang > 0.0 { ang - 2.0 * PI } else { ang };
            t1 + (-FRAC_PI_2 - ang) * r
        } else if b < h {
            t1 + arc + (y + h)
        } else if a > x0 {
            t1 + 2.0 * arc + 2.0 * h + (x - x0)
        } else {
            t1 + arc + 2.0 * h + (PI - fmath::atan2(y - h, x - x0)) * r
        }
    }

    /// The independent oracle: the volume an r2 rolling ball takes off the part.
    ///
    /// Every edge of the part that is not smooth is on the rim loop, and every curvature
    /// radius of its faces is at least 10 (convex) or `c` (concave; a sharp concave corner
    /// for `c = 0` is no limit), so the rounded part is the part's opening by a ball of
    /// radius 2: the union of the balls of radius 2 inside it. The part is `K1` (the square
    /// `[-40, 40]^2` at `z = 10` grown by 10) less the slot prism over `{dist((x, y), R) <
    /// c}` (`R` itself for `c = 0`). The balls' centres are the part eroded by 2: the square
    /// grown by 8, less the prism over `Q = {dist((x, y), R) < c + 2}`.
    ///
    /// The part and the opening are symmetric about `z = 10` and every opening column runs
    /// through `z = 10`, so the removed length of the column over `p` is twice the solid's
    /// top less the opening's top. The opening's top is that of the square grown by 10 (the
    /// solid's own) when the centre under the solid's top point, `p - 2 n`, is outside `Q`.
    /// Otherwise the best centre lies on `Q`'s boundary (the height reached is concave over
    /// the centres' disc and the unconstrained best is inside `Q`): a one-parameter search
    /// along that boundary (sampled, then golden section; infeasible points are scored by how
    /// far they are off so the search climbs into the feasible arc). The columns are summed
    /// by the midpoint rule on an `h` grid over `x in [-50, 50], y in [-50, 0]`, doubled for
    /// `y > 0` (without `back`: over `x > -40` and not doubled).
    fn opening_removed(self, h: f64) -> f64 {
        let n = (50.0 / h).round() as u32;
        let mut total = 0.0;
        for i in 0..2 * n {
            let x = -50.0 + (f64::from(i) + 0.5) * h;
            if !self.back && x < -40.0 {
                continue;
            }
            for j in 0..n {
                total += self.opening_column(x, -50.0 + (f64::from(j) + 0.5) * h);
            }
        }
        let halves = if self.back { 2.0 } else { 1.0 };
        halves * total * h * h
    }

    /// The removed length of the column over `(x, y)`, both halves.
    fn opening_column(self, x: f64, y: f64) -> f64 {
        let ds = off_square(x, y);
        if ds > 10.0 || self.off_r(x, y) <= self.c {
            return 0.0;
        }
        let top = (100.0 - ds * ds).sqrt();
        let (cx, cy) = (
            x - 0.2 * (x - x.clamp(-40.0, 40.0)),
            y - 0.2 * (y - y.clamp(-40.0, 40.0)),
        );
        if self.off_r(cx, cy) >= self.c + 2.0 {
            return 0.0;
        }
        let reach = |t: f64| {
            let (bx, by) = self.q_rim(t);
            let r2 = (bx - x) * (bx - x) + (by - y) * (by - y);
            let d = off_square(bx, by);
            if r2 > 4.0 || d > 8.0 {
                -100.0 - (r2 - 4.0).max(0.0) - (d - 8.0).max(0.0)
            } else {
                (64.0 - d * d).sqrt() + (4.0 - r2).sqrt()
            }
        };
        let at = self.q_rim_at(x, y);
        let step = 0.1;
        let (mut best_t, mut best) = (at, f64::NEG_INFINITY);
        for k in -26..=26 {
            let t = at + step * f64::from(k);
            let v = reach(t);
            if v > best {
                (best_t, best) = (t, v);
            }
        }
        let golden = 0.5 * (5f64.sqrt() - 1.0);
        let (mut a, mut b) = (best_t - step, best_t + step);
        let (mut c, mut d) = (b - golden * (b - a), a + golden * (b - a));
        let (mut vc, mut vd) = (reach(c), reach(d));
        for _ in 0..40 {
            if vc > vd {
                (b, d, vd) = (d, c, vc);
                c = b - golden * (b - a);
                vc = reach(c);
            } else {
                (a, c, vc) = (c, d, vd);
                d = a + golden * (b - a);
                vd = reach(d);
            }
        }
        let best = best.max(vc).max(vd);
        if best < 0.0 {
            // no ball of radius 2 inside the part reaches the column
            return 2.0 * top;
        }
        2.0 * (top - best).max(0.0)
    }

    /// The oracle's volume, extrapolated from `h` 0.02 and 0.01 by its `h^1.5` convergence.
    fn opening_truth(self) -> f64 {
        let (coarse, fine) = (self.opening_removed(0.02), self.opening_removed(0.01));
        fine + (fine - coarse) / (fmath::powf(2.0, 1.5) - 1.0)
    }
}

/// The 2D distance from `(x, y)` to the square `[-40, 40]^2`.
fn off_square(x: f64, y: f64) -> f64 {
    fmath::hypot((x.abs() - 40.0).max(0.0), (y.abs() - 40.0).max(0.0))
}

/// Brett's part: the r2 round of the whole 14-edge rim loop builds a valid solid, and takes
/// off the volume of the independent oracle [`Slot::opening_removed`].
///
/// The pin refuses it (fillet executive, corner error 1001; docs/12
/// `u-rim-roll-on-across-a-seam`). The part's own volume is closed form: the square grown by
/// 10 (`128000 + 16000 pi + 4000 pi / 3`) less the slot (`20 (6400 - 2 * 22^2 (1 - pi / 4))`
/// within the square, half discs `80 * 50 pi` past it) is `19360 + 25480 pi / 3`.
///
/// The oracle's midpoint sums converge as about `h^1.5` (`h` 0.04, 0.02, 0.01, 0.005:
/// 587.4645, 587.8421, 587.9173, 587.9434); the extrapolation from `h` 0.02 and 0.01 is
/// 587.9585 and from 0.01 and 0.005 587.9577, so 0.01 bounds its error with room. Its column
/// sum at `x = 0` is the straight rims' closed-form section `2 (50 asin(1/4) - sqrt 60 - 2
/// acos(-1/4))`. scx takes off 587.9631.
#[test]
fn brett_s_u_rim_round_takes_off_the_rolling_ball_s_volume() {
    use std::f64::consts::PI;
    let b = part().unwrap();
    let before = vol(&b);
    let exact = 19360.0 + 25480.0 * PI / 3.0;
    assert!(
        (before - exact).abs() <= 1e-6 * exact,
        "{before} vs {exact}"
    );

    let section: f64 = (0..1000)
        .map(|j| BRETT.opening_column(0.0, -50.0 + (f64::from(j) + 0.5) * 0.01) * 0.01)
        .sum();
    let closed = 2.0 * (50.0 * fmath::asin(0.25) - 60f64.sqrt() - 2.0 * fmath::acos(-0.25));
    assert!((section - closed).abs() <= 1e-3, "{section} vs {closed}");
    let truth = BRETT.opening_truth();

    let out = rim_round(&b).unwrap();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
    let removed = before - vol(&out);
    assert!(
        (removed - truth).abs() <= 0.01,
        "removed {removed} vs the oracle's {truth}"
    );
}

/// Row PF2040: the part with the slot `x > -40, |y| < w` cut and its inner corners left sharp
/// (the r22 corners of [`part`] refuse in both kernels at these widths), then the r2 round of
/// the rim of the wall `y = -w`, the tangent chain through its edge on the far corner sphere.
fn open_part_round(w: f64) -> (f64, Result<Brep, scx_blend::InsertError>) {
    let b = block([-50.0, -50.0, 0.0], [50.0, 50.0, 20.0]);
    let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let b = rounded(&b, all, 10.0).unwrap();
    let slot = block([-40.0, -w, -5.0], [160.0, w, 25.0]);
    let b = with_cx(|cx| boolean(&b, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let z = 10.0 + (100.0 - (w - 40.0) * (w - 40.0) - 25.0f64).sqrt();
    let e = edge_at(&b, [45.0, -w, z]);
    let chain = scx_bodyq::tangent_edge_chain(
        &b,
        &[e],
        &[],
        scx_bodyq::ChainAngles::one(0.5f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    assert_eq!(chain.edges.len(), 4);
    (vol(&b), rounded(&b, chain.edges, 2.0))
}

/// Row PF2040: with the slot's inner corners left sharp, the r2 round of the wall `y = -w`'s
/// rim ends on the back wall `x = -40`. At `w` 40.1 and 40.5 the wall cuts the top and bottom
/// rounds of the side `y = -50` just past their axis, so the rail on each ends on the round's
/// smooth seam with the back corner's sphere: a circle in the back wall's plane, which the
/// back wall's short arc on the sphere runs on. The back wall cuts the round alone, flat, and
/// the volume taken off is the oracle's ([`Slot::opening_removed`] without `back`). The pin
/// builds it and takes off 241.741289 (`w` 40.1) and 268.412552 (40.5).
///
/// The oracle's extrapolations from `h` 0.02 and 0.01 are 241.74120 and 268.41253; its
/// straight part, `80` times the four rims' closed-form section, is 203.8918 (40.1) and
/// 226.6436 (40.5) of those.
#[test]
fn slot_rim_round_ends_flat_on_the_back_wall_where_its_rail_meets_the_corner_seam() {
    for (w, pin) in [(40.1, 241.741289), (40.5, 268.412552)] {
        let truth = Slot {
            w,
            c: 0.0,
            back: false,
        }
        .opening_truth();
        let (before, out) = open_part_round(w);
        let out = out.unwrap();
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "w {w}: {:?}", report.list);
        assert_eq!(report.class, scx_check::Class::Solid);
        let removed = before - vol(&out);
        assert!(
            (removed - truth).abs() <= 0.01,
            "w {w}: removed {removed} vs the oracle's {truth}"
        );
        assert!(
            (removed - pin).abs() <= 1e-4,
            "w {w}: removed {removed} vs the pin's {pin}"
        );
    }
}
