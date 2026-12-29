// Written for solidcorex. Apache-2.0.
//! A round of radius `R` along a rim that bends smoothly tighter than `R` (row `PF11513`; beyond
//! the pin, which refuses the size): the corner between the two rounds beside the bend is the
//! ball of the bend's own least radius `rho`, rolled on down the crease of the two rounds. It is
//! the law of a corner rounded smaller ([`crate::tight`], row `PF7558`) where the corner is no arc
//! of one radius but a curve whose curvature has one maximum, `1 / rho`: the arc on the wall
//! has shrunk to a point.
//!
//! **The geometry.** The rim lies in the plane of a flat cap and its wall stands square to it. At
//! the rim's point `p(s)` (`s` its length), `n` is the unit normal in the cap toward the ball and
//! `w` the direction along the wall away from the rim. The round is `p + R n + R w` less `R`
//! times a direction between `n` and `w`: moved in by `R (1 - cos a)` at the angle `a` from the wall.
//! - Two places `s1 < s2` of the rim beside the bend have one circle of radius `m` that touches
//!   both from inside; `m` grows from `rho`, at the bend, as they part ([`Outline::touching`]). Its
//!   centre runs on the outline's medial axis.
//! - The ball of `rho` touches the round at angle `a` with its centre `R - (R - rho) cos a` in
//!   from the rim, which is one circle's radius `m`: so `a` from 0 (the bend, at depth `R` on the
//!   wall) to a quarter turn (`m = R`, the cap's point `P`, `R` from both sides) gives the
//!   ball's every place, its two contacts and its centre.
//! - The centre keeps `R - rho` from both rounds' spines, so its path is square to both contact
//!   directions: the arc between them is the circle in which the ball touches its envelope.
//!
//! **The faces.** The rim is cut at the contacts `s1`, `s2` of `m = R` ([`cuts`]), and the piece
//! between is bridged as [`crate::tight`]'s arc is: each round beside it ends on its own section
//! there, which ends at `P`. The corner has three faces ([`solve`]): on each side what is left of
//! the round, between that section, the wall and the ball's contact line; and the ball's, a pipe of radius `rho`
//! between the two contact lines, which meet at the bend's point on the wall and at `P`. On all
//! they keep the rounds are regular: they are moved in by less than the circle's radius there.
//!
//! **Sampled** ([`Owed::BendRolled`]): the bend is found, the circles solved and the faces fitted
//! at samples, so only [`Proofs::Sample`] takes this route; under any other the trace refuses the
//! rim as before ([`crate::TraceError::TooTight`]).
//!
//! **Taken**: a constant circular round; a flat cap; a wall read square to it down to depth `R`;
//! one bend tighter than `R` between the two contacts, on a spline. A bend of constant radius
//! is [`crate::tight`]'s or refused as before.

mod sampled;

use std::convert::Infallible;
use std::sync::Arc;

use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::blend::Section;
use scx_surface::{PcurveAim, PcurveFitError, Surface, fit_pcurve};

use crate::corner::{self, Contact, CornerError, CornerFace, Seam, SidesFrom};
use crate::geom::{BlendFace, FaceEnd};
use crate::plan::BlendAsk;
use crate::{Size, turn};

/// The spans a rim's edge is read at for its length and its curvature, at least.
const SPANS: usize = 128;

/// How often such a span is halved for its length: close by a tight bend a spline's speed falls and
/// rises again within a small part of one.
const DEEPER: u32 = 24;

/// The degree the faces and contact lines are fitted at along the bend.
const DEGREE: usize = 5;

/// The most points one fit takes.
const MOST: usize = 513;

/// How far (a sine) the wall may be read off square to the cap, and the rim's pieces off
/// tangent to each other.
const SQUARE: f64 = 1e-7;

/// The five-point Gauss rule on `[-1, 1]`: place and weight.
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// An edge of the rim, in the outline's direction.
#[derive(Debug, Clone, PartialEq)]
struct Piece {
    edge: EdgeId,
    wall: FaceId,
    curve: Curve,
    over: Extent1d,
    forward: bool,
    /// The outline's length at its start.
    from: f64,
    /// The share of the way along at the ends of its spans, and its own length there.
    marks: Vec<(f64, f64)>,
}

impl Piece {
    /// The curve's parameter at share `u` of the way along.
    fn param(&self, u: f64) -> f64 {
        let l = self.over.length();
        if self.forward {
            self.over.min() + u * l
        } else {
            self.over.max() - u * l
        }
    }

    /// The length from share `a` to share `b`.
    fn between(&self, a: f64, b: f64) -> f64 {
        let half = 0.5 * (b - a);
        GAUSS
            .iter()
            .map(|(x, w)| w * self.speed(0.5 * (a + b) + half * x))
            .sum::<f64>()
            * half
    }

    /// The length by share, at share `u`.
    fn speed(&self, u: f64) -> f64 {
        let [d, _] = self.curve.jet::<2>(self.param(u), Approach::Above).d;
        d.length() * self.over.length()
    }

    fn length(&self) -> f64 {
        self.marks.last().map_or(0.0, |m| m.1)
    }

    /// Adds the spans from share `a` to share `b`, of length `whole` by one rule, halved until the rule holds.
    fn mark(&mut self, a: f64, b: f64, whole: f64, deeper: u32) {
        let mid = 0.5 * (a + b);
        let (one, two) = (self.between(a, mid), self.between(mid, b));
        if deeper == 0 || (one + two - whole).abs() <= 1e-14 * whole {
            let l = self.length() + one + two;
            self.marks.push((b, l));
        } else {
            self.mark(a, mid, one, deeper - 1);
            self.mark(mid, b, two, deeper - 1);
        }
    }

    /// The share at length `l` from its start.
    fn share(&self, l: f64) -> f64 {
        let k = (self.marks.partition_point(|m| m.1 <= l)).clamp(1, self.marks.len().max(2) - 1);
        let (a, base) = self.marks.get(k - 1).copied().unwrap_or_default();
        let b = self.marks.get(k).map_or(1.0, |m| m.0);
        let mut u = 0.5 * (a + b);
        for _ in 0..12 {
            let v = self.speed(u);
            if v <= 0.0 || v.is_nan() {
                break;
            }
            let step = (self.between(a, u) + base - l) / v;
            u -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        u.clamp(0.0, 1.0)
    }
}

/// The rim read at one place.
#[derive(Debug, Clone, Copy)]
struct At {
    p: Point3,
    /// Toward the ball, in the cap.
    n: Vec3,
    /// The curvature toward `n`.
    k: f64,
}

/// A place where the rim goes on from one curve to another.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Joint {
    /// The outline's length there.
    at: f64,
    /// By how much the curvature jumps.
    jump: f64,
}

/// A run of asked edges of one cap that go on into each other smoothly.
#[derive(Debug, Clone, PartialEq)]
struct Outline {
    pieces: Vec<Piece>,
    closed: bool,
    total: f64,
    /// Where one curve ends and another goes on, between its pieces and round it where it is closed.
    joints: Vec<Joint>,
    base: FaceId,
    /// The unit normal of the cap, and whether `n` is it crossed with the tangent.
    normal: Vec3,
    turned: bool,
    /// Along the wall away from the rim, unit.
    down: Vec3,
}

/// One bend tighter than the round, solved.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bend {
    outline: Outline,
    /// The round's radius and the bend's.
    big: f64,
    small: f64,
    /// The contacts of the circle of radius `big` and, between them, the bend.
    s: [f64; 2],
    peak: f64,
    near: Near,
    /// The contacts, as lengths either way from the bend, by the ball's angle: near enough each other
    /// for a place between two to be solved from them.
    table: Vec<(f64, [f64; 2])>,
    /// The proof a body rounded over it owes ([`bends`]).
    owed: Option<Owed>,
}

/// The steps the ball's contacts are followed in from the bend to the pole, at least.
const STEPS: usize = 64;

/// How often such a step is halved where its end is not solved from the two before it.
const HALVES: u32 = 14;

/// The least radius the round's edge on the cap may turn in at the bend, over the rim's length: the shape
/// check takes one under a ten-thousandth of the edge's size for a crease.
const TURNS: f64 = 1e-4;

/// The nodes of [`Near`].
const NODES: usize = 12;

/// The outline's curvature close to the bend, as a polynomial of the length from it. Two places so near each other
/// lie on one circle but for the third power of their distance, so their points and normals
/// do not tell which circle touches both; how the curvature falls either way does.
#[derive(Debug, Clone, PartialEq)]
struct Near {
    /// How far it reaches either way.
    wide: f64,
    /// The curvature's coefficients, and its integral's (the tangent's turn), over `wide`.
    turn: [f64; NODES + 1],
    small: f64,
}

/// Share `u` of the way from `a` to `b`, or past them.
fn toward([a0, a1]: [f64; 2], [b0, b1]: [f64; 2], u: f64) -> [f64; 2] {
    [a0 + (b0 - a0) * u, a1 + (b1 - a1) * u]
}

/// `c` at `x`, by Horner's rule.
fn poly(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |v, c| v * x + c)
}

impl Near {
    /// Read about `peak`, `wide` either way; with where in it the curvature is greatest.
    fn read(o: &Outline, peak: f64, wide: f64) -> Option<(Self, f64)> {
        if !o.closed && (peak < wide || peak + wide > o.total) {
            return None;
        }
        let mut xs = [0.0; NODES];
        let mut ks = [0.0; NODES];
        for (i, (x, k)) in xs.iter_mut().zip(&mut ks).enumerate() {
            *x = fmath::cos(core::f64::consts::PI * (i as f64 + 0.5) / NODES as f64);
            *k = o.at(peak + *x * wide)?.k;
        }
        // the polynomial through them, by Newton's rule: at each node a term that is 0 at those before it
        let mut c = [0.0; NODES];
        let mut base = [0.0; NODES];
        if let Some(b) = base.first_mut() {
            *b = 1.0;
        }
        for (x, k) in xs.iter().zip(&ks) {
            let term = (k - poly(&c, *x)) / poly(&base, *x);
            let mut before = 0.0;
            for (c, b) in c.iter_mut().zip(&mut base) {
                *c += term * *b;
                (*b, before) = (before - x * *b, *b);
            }
        }
        let slope = |x: f64| {
            let terms = || c.iter().enumerate().map(|(j, c)| (j as f64, c));
            let d = terms().skip(1).rev().fold(0.0, |v, (j, c)| v * x + j * c);
            let dd = (terms().skip(2).rev()).fold(0.0, |v, (j, c)| v * x + j * (j - 1.0) * c);
            [d, dd]
        };
        let mut top = 0.0;
        for _ in 0..8 {
            let [d, dd] = slope(top);
            top -= d / dd;
        }
        if top.is_nan() || top.abs() >= 0.1 {
            return None;
        }
        let mut turn = [0.0; NODES + 1];
        for (j, (t, k)) in turn.iter_mut().skip(1).zip(&c).enumerate() {
            *t = k * wide / (j + 1) as f64;
        }
        let small = 1.0 / poly(&c, top);
        Some((Self { wide, turn, small }, top * wide))
    }

    /// The circle that touches at two places `2 h` apart (over `wide`): the middle between them and its radius.
    fn circle(&self, h: f64) -> (f64, f64) {
        let t = |x: f64| poly(&self.turn, x);
        let nodes = GAUSS.map(|(x, w)| (0.5 * h * (1.0 + x), 0.5 * h * w));
        // the chord is square to the middle one of the two normals
        let off = |c: f64| -> f64 {
            let ends = t(c + h) + t(c - h);
            nodes
                .iter()
                .map(|(u, w)| {
                    let (a, b) = (t(c + u), t(c - u));
                    w * fmath::sin(0.5 * (a + b - ends)) * fmath::cos(0.5 * (a - b))
                })
                .sum()
        };
        let (mut c0, mut c) = (0.0, 0.01 * h);
        let mut f0 = off(c0);
        for _ in 0..12 {
            let f = off(c);
            if f == f0 {
                break;
            }
            let next = c - f * (c - c0) / (f - f0);
            (c0, f0, c) = (c, f, next);
            if (c - c0).abs() < 1e-15 {
                break;
            }
        }
        let middle = 0.5 * (t(c + h) + t(c - h));
        let chord: f64 = nodes
            .iter()
            .map(|(u, w)| w * (fmath::cos(t(c + u) - middle) + fmath::cos(t(c - u) - middle)))
            .sum();
        let turned = 0.5 * (t(c + h) - t(c - h));
        (c, 0.5 * chord * self.wide / fmath::sin(turned))
    }

    /// The contacts of the circle `grow` larger than the bend's, as lengths either way from the bend;
    /// `None` where they are not well within what was read.
    fn touching(&self, grow: f64) -> Option<[f64; 2]> {
        let grown = |q: f64| self.circle(q.sqrt()).1 - self.small;
        // the growth goes nearly by the square of the distance
        let mut q0 = 0.25;
        let mut f0 = grown(q0);
        let mut q = q0 * grow / f0;
        for _ in 0..24 {
            if !(q > 0.0 && q < 0.64) {
                return None;
            }
            let f = grown(q);
            if f == f0 {
                break;
            }
            let next = q - (f - grow) * (q - q0) / (f - f0);
            (q0, f0, q) = (q, f, next);
            // a radius is told no closer than its rounding
            if (q - q0).abs() <= 1e-15 * q0 || (f - grow).abs() <= 1e-14 * self.small {
                break;
            }
        }
        let h = q.sqrt();
        let c = self.circle(h).0;
        (h.is_finite() && c.is_finite()).then_some([(h - c) * self.wide, (h + c) * self.wide])
    }
}

impl Outline {
    /// `s` within the outline: round it where it is closed.
    fn wrap(&self, s: f64) -> f64 {
        if self.closed {
            s.rem_euclid(self.total)
        } else {
            s.clamp(0.0, self.total)
        }
    }

    /// The piece at `s`, and the curve's parameter there.
    fn place(&self, s: f64) -> Option<(&Piece, f64)> {
        let s = self.wrap(s);
        let k = self.pieces.partition_point(|p| p.from <= s).max(1) - 1;
        let p = self.pieces.get(k)?;
        Some((p, p.param(p.share(s - p.from))))
    }

    /// How far the rim runs on in one curve from `s`, back or ahead.
    fn smooth(&self, s: f64, back: bool) -> f64 {
        let ends = [0.0, self.total].map(|at| Joint { at, jump: 0.0 });
        let ends = ends.iter().filter(|_| !self.closed);
        (self.joints.iter().chain(ends))
            .map(|j| {
                let d = if back { s - j.at } else { j.at - s };
                // at a joint to rounding there is none of it left
                let near = 1e-9 * self.total;
                let d = d + near;
                let d = if self.closed {
                    d.rem_euclid(self.total)
                } else {
                    d
                };
                (d - near, d >= 0.0)
            })
            .filter(|d| d.1)
            .fold(self.total, |least, d| least.min(d.0.max(0.0)))
    }

    fn at(&self, s: f64) -> Option<At> {
        let (piece, t) = self.place(s)?;
        let [d, dd] = piece.curve.jet::<2>(t, Approach::Above).d;
        let v = d.length();
        let along = d * (if piece.forward { 1.0 } else { -1.0 } / v);
        let n = self.normal.cross(along) * if self.turned { -1.0 } else { 1.0 };
        let k = dd.dot(n) / (v * v);
        (k.is_finite()).then_some(At {
            p: piece.curve.point(t),
            n,
            k,
        })
    }

    /// The circle of radius `m` that touches the outline from inside before and past `peak`: its two places as
    /// lengths either way from there, by Newton's steps from `guess`. Moved along the outline by `ds`, a
    /// centre `m` in from it moves `(1 - k m) ds` along the tangent.
    fn touching(&self, peak: f64, m: f64, guess: [f64; 2]) -> Option<[f64; 2]> {
        let [mut x, mut y] = guess;
        for _ in 0..24 {
            let [one, two] = [self.at(peak - x)?, self.at(peak + y)?];
            let apart = (one.p - two.p) + (one.n - two.n) * m;
            let [t1, t2] = [one, two].map(|q| self.normal.cross(q.n));
            let turn = t1.cross(t2).dot(self.normal);
            let sign = if self.turned { 1.0 } else { -1.0 };
            // apart + e1 dx + e2 dy = 0, the outline's direction being `sign` times `t`
            let (e1, e2) = (-(1.0 - one.k * m) * sign, -(1.0 - two.k * m) * sign);
            let dx = -apart.cross(t2).dot(self.normal) / (turn * e1);
            let dy = -t1.cross(apart).dot(self.normal) / (turn * e2);
            x += dx;
            y += dy;
            if !(x.is_finite() && y.is_finite())
                || (!self.closed && (x > peak || peak + y > self.total))
            {
                return None;
            }
            if dx.abs().max(dy.abs()) < 1e-13 * (x.abs() + y.abs()) + 1e-15 * self.total {
                return Some([x, y]);
            }
        }
        // no nearer than rounding lets it
        let [one, two] = [self.at(peak - x)?, self.at(peak + y)?];
        let apart = (one.p - two.p) + (one.n - two.n) * m;
        (apart.length() < 1e-12 * self.total).then_some([x, y])
    }

    /// The asked edges from `edge` on, either way, while they go on into each other smoothly on one
    /// flat cap; `None` where the edge is no curve between a flat face and another.
    fn read(body: &Brep, asked: &[EdgeId], edge: EdgeId, big: f64) -> Option<Self> {
        let pair = body.edge_face_pair(edge)?;
        let flat = |f: FaceId| body.face(f)?.outward_flat().map(|(_, n)| n);
        let (base, wall, out) = pair
            .into_iter()
            .zip([1, 0])
            .find_map(|(f, other)| Some((f, *pair.get(other)?, flat(f)?)))
            .filter(|(f, w, _)| f != w)?;
        // the ball is in the solid where the wall runs down from the rim into it
        let e = body.edge(edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let mid = curve.point(interval.mid());
        let toward =
            scx_bodyq::outward_normal_near(body, wall, mid, &mut Budget::unlimited(), &Stop::new())
                .ok()??;
        let tol = body.resolution().approx().mm();
        let on = |d: Vec3| crate::tight::on_face(body, wall, mid + d * (0.5 * big), tol, false);
        let (down, ball) = match (on(-out), on(out)) {
            (Some(true), Some(false)) => (-out, -toward),
            (Some(false), Some(true)) => (out, toward),
            _ => return None,
        };
        let along = curve.jet::<2>(interval.mid(), Approach::Above).d[0];
        let turned = out.cross(along).dot(ball) < 0.0;
        // forward from `edge`, then back, the outline's direction being `edge`'s own
        let next = |e: EdgeId, v: VertexId| -> Option<(EdgeId, bool)> {
            let leaves = |x: EdgeId, start: bool| -> Option<Vec3> {
                let EdgeShape::Curve { curve, interval } = body.edge(x)?.shape() else {
                    return None;
                };
                let (t, side, sign) = if start {
                    (interval.min(), Approach::Above, 1.0)
                } else {
                    (interval.max(), Approach::Below, -1.0)
                };
                Some((curve.jet::<2>(t, side).d[0] * sign).normalized()?.as_vec())
            };
            let [a, b] = body.edge(e)?.ends();
            let mut found = None;
            for x in body.vertex(v)?.edges().map(scx_brep::Edge::id) {
                if !asked.contains(&x) || !body.edge_face_pair(x)?.contains(&base) {
                    continue;
                }
                let ends = body.edge(x)?.ends();
                for (start, end) in [(true, ends[0]), (false, ends[1])] {
                    if end != v || (x == e && a != b) {
                        continue;
                    }
                    for from in [a == v, b != v] {
                        let (one, two) = (leaves(e, from)?, leaves(x, start)?);
                        if (x != e || from != start) && (one + two).length() < SQUARE {
                            // a closed edge goes on into itself, read from either end
                            if x != e && found.is_some_and(|f| f != (x, start)) {
                                return None;
                            }
                            found = Some((x, start));
                        }
                    }
                }
            }
            found
        };
        let mut run = vec![(edge, true)];
        let mut closed = false;
        for ahead in [true, false] {
            if closed {
                break;
            }
            let mut here = (edge, true);
            loop {
                let ends = body.edge(here.0)?.ends();
                let v = if here.1 == ahead { ends[1] } else { ends[0] };
                let Some((x, start)) = next(here.0, v) else {
                    break;
                };
                if run.iter().any(|r| r.0 == x) {
                    closed = x == edge;
                    break;
                }
                // it runs forward where it is entered at its start going ahead
                here = (x, start == ahead);
                if ahead {
                    run.push(here);
                } else {
                    run.insert(0, here);
                }
            }
        }
        let mut from = 0.0;
        let mut pieces = Vec::with_capacity(run.len());
        for (x, forward) in run {
            let EdgeShape::Curve { curve, interval } = body.edge(x)?.shape() else {
                return None;
            };
            let wall = body.edge_face_pair(x)?.into_iter().find(|&f| f != base)?;
            let mut piece = Piece {
                edge: x,
                wall,
                curve: curve.clone(),
                over: *interval,
                forward,
                from,
                marks: vec![(0.0, 0.0)],
            };
            for k in 0..SPANS {
                let (a, b) = (k as f64 / SPANS as f64, (k + 1) as f64 / SPANS as f64);
                piece.mark(a, b, piece.between(a, b), DEEPER);
            }
            from += piece.length();
            pieces.push(piece);
        }
        let curvature = |p: &Piece, start: bool| -> f64 {
            let (t, side) = match (start, start == p.forward) {
                (_, true) => (p.over.min(), Approach::Above),
                (_, false) => (p.over.max(), Approach::Below),
            };
            let [d, dd] = p.curve.jet::<2>(t, side).d;
            let v = d.length();
            let along = d * (if p.forward { 1.0 } else { -1.0 } / v);
            dd.dot(out.cross(along)) / (v * v)
        };
        let round = pieces
            .iter()
            .skip(1)
            .chain(pieces.first().filter(|_| closed));
        let joints = (pieces.iter().zip(round))
            .filter(|(a, b)| a.curve != b.curve)
            .map(|(a, b)| Joint {
                at: b.from,
                jump: (curvature(a, false) - curvature(b, true)).abs(),
            })
            .collect();
        (from.is_finite() && from > 0.0).then_some(Self {
            pieces,
            closed,
            total: from,
            joints,
            base,
            normal: out,
            turned,
            down,
        })
    }

    /// The places of the bends tighter than `big`, each the one maximum of the curvature on a run of
    /// the outline where it is above `1 / big`, with its radius. Nothing where one is of another kind.
    fn bends(&self, big: f64) -> Option<Vec<(f64, f64)>> {
        let mut read = Vec::with_capacity(self.pieces.len() * SPANS);
        for piece in &self.pieces {
            let spline = matches!(piece.curve, Curve::Nurbs(_));
            for w in piece.marks.windows(2) {
                let &[(_, a), (_, b)] = w else { continue };
                let s = piece.from + 0.5 * (a + b);
                read.push((s, self.at(s)?.k, spline));
            }
        }
        let n = read.len();
        let above = |i: usize| read.get(i % n).is_some_and(|r| r.1 * big > 1.0);
        let mut out = Vec::new();
        for i in 0..n {
            let Some(&(s, k, spline)) = read.get(i) else {
                continue;
            };
            if !above(i) {
                continue;
            }
            if !spline {
                return None;
            }
            let beside = |j: Option<usize>| j.and_then(|j| read.get(j)).map(|r| (r.0, r.1));
            let before = beside(match i {
                0 if self.closed => Some(n - 1),
                0 => None,
                i => Some(i - 1),
            })?;
            let after = beside(match i + 1 {
                j if j == n && self.closed => Some(0),
                j => Some(j),
            })?;
            if !(k >= before.1 && k > after.1) {
                continue;
            }
            // the least radius, by golden section between the reads either side
            let (mut a, mut b) = (before.0, after.0);
            if a > s {
                a -= self.total;
            }
            if b < s {
                b += self.total;
            }
            let g = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..48 {
                let (x, y) = (b - g * (b - a), a + g * (b - a));
                if self.at(x)?.k > self.at(y)?.k {
                    b = y;
                } else {
                    a = x;
                }
            }
            let peak = 0.5 * (a + b);
            out.push((self.wrap(peak), 1.0 / self.at(peak)?.k));
        }
        Some(out)
    }

    /// Whether the walls stand square to the cap from `s0` to `s1`, down to depth `big`.
    fn stands(&self, body: &Brep, [s0, s1]: [f64; 2], big: f64) -> Option<bool> {
        let tol = body.resolution().approx().mm();
        for k in 0..=8 {
            let s = s0 + (s1 - s0) * f64::from(k) / 8.0;
            let (piece, _) = self.place(s)?;
            let at = self.at(s)?;
            for depth in [0.5 * big, big] {
                let q = at.p + self.down * depth;
                if crate::tight::on_face(body, piece.wall, q, tol, false) != Some(true) {
                    return Some(false);
                }
                let n = scx_bodyq::outward_normal_near(
                    body,
                    piece.wall,
                    q,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .ok()??;
                if n.dot(self.down).abs() > SQUARE {
                    return Some(false);
                }
            }
        }
        Some(true)
    }
}

/// What [`bends`] finds.
#[derive(Debug, Default)]
pub(crate) struct Found {
    /// The bends of the rims whose every bend has its corner.
    pub(crate) bends: Vec<Bend>,
    /// The rims with a bend tighter than their round that has none.
    pub(crate) short: Vec<Short>,
}

/// A rim with a bend tighter than its round that no corner is solved for at its size.
#[derive(Debug)]
pub(crate) struct Short {
    outline: Outline,
    big: f64,
    /// Whether the size is too near a bend's own radius ([`beside_a_bend`]).
    near: bool,
    /// The ask it is of.
    ask: usize,
    ends: [Option<Beside>; 2],
}

/// The round of another picked edge at an end of a rim, which takes the rim's walls up to where it touches
/// them.
#[derive(Debug, Clone)]
struct Beside {
    ask: usize,
    radius: f64,
    /// The rim beyond the end, and whether it leaves it at its start.
    next: Outline,
    from_start: bool,
}

/// Whether the round of `big` stands too near one of the radii `tight` the outline bends with: its edge on the cap
/// turns there in what is left of the bend's radius, or past the bend in about twice that.
fn beside_a_bend(outline: &Outline, big: f64, tight: &[(f64, f64)]) -> bool {
    let least = TURNS * outline.total;
    (tight.iter()).any(|&(_, small)| {
        let over = big - small;
        -over < least && 2.0 * over < least
    })
}

/// The bends of `outline` tighter than `big`, each solved and clear of the others; `None` where one is
/// not, or the outline's curvature has no single greatest places there.
/// Nor does one that has no rim left before the rounds at the rim's `ends`.
fn all(body: &Brep, outline: &Outline, big: f64, ends: [f64; 2]) -> Option<Vec<Bend>> {
    // read a little beyond `big`: a run just above it may lie between two reads
    let here: Vec<Bend> = (outline.bends(big + TURNS * outline.total)?.into_iter())
        .filter(|&(_, small)| small < big)
        .map(|(peak, small)| Bend::new(body, outline, peak, small, big))
        .collect::<Option<_>>()?;
    let turns = [0.0, outline.total, -outline.total];
    let turns = turns.get(..if outline.closed { 3 } else { 1 })?;
    // two need a flank between them
    let apart = here.iter().enumerate().all(|(i, a)| {
        here.iter().skip(i + 1).all(|b| {
            turns
                .iter()
                .all(|by| a.s[1] < b.s[0] + by || b.s[1] + by < a.s[0])
        })
    });
    let clear = outline.closed
        || (here.iter()).all(|b| ends[0] < b.s[0] && b.s[1] < outline.total - ends[1]);
    (apart && clear).then_some(here)
}

impl Outline {
    /// The place `d` in from its start or its end.
    fn in_from(&self, start: bool, d: f64) -> Option<At> {
        (d <= self.total).then(|| self.at(if start { d } else { self.total - d }))?
    }

    /// How far from its end the circle of `radius` that touches it and `next` in their corner touches it.
    fn corner(&self, start: bool, next: (&Self, bool), radius: f64) -> Option<f64> {
        let grown = |d: f64| -> Option<f64> {
            let one = self.in_from(start, d)?;
            let off = |b: f64| -> Option<f64> {
                let two = next.0.in_from(next.1, b)?;
                Some((one.p - two.p).dot(one.n + two.n))
            };
            let mut lo = 0.2 * d;
            let first = off(lo)?;
            let mut hi = lo;
            while off(hi)? * first > 0.0 {
                lo = hi;
                hi *= 1.2;
            }
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                if off(mid)? * first > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let two = next.0.in_from(next.1, 0.5 * (lo + hi))?;
            Some((one.p - two.p).length() / (one.n - two.n).length())
        };
        let (mut lo, mut hi) = (0.0, 1e-2 * radius);
        while grown(hi)? < radius {
            lo = hi;
            hi *= 1.2;
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if grown(mid)? < radius {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(hi)
    }

    /// The rounds asked at its two ends beside it ([`Beside`]); nothing at a closed one's.
    fn beside(&self, body: &Brep, asks: &[BlendAsk], big: f64) -> [Option<Beside>; 2] {
        if self.closed {
            return [None, None];
        }
        [true, false].map(|start| {
            let piece = if start {
                self.pieces.first()
            } else {
                self.pieces.last()
            }?;
            let [first, last] = body.edge(piece.edge)?.ends();
            let v = if start == piece.forward { first } else { last };
            let on_cap = |e: EdgeId| {
                body.edge_face_pair(e)
                    .is_some_and(|f| f.contains(&self.base))
            };
            let at: Vec<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
            let (ask, radius) = asks.iter().enumerate().find_map(|(i, a)| {
                let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
                    return None;
                };
                let picked = at.iter().any(|e| a.edges.contains(e) && !on_cap(*e));
                picked.then_some((i, r.mm()))
            })?;
            let other = at.iter().copied().find(|&e| e != piece.edge && on_cap(e));
            let (next, from_start) = match other {
                Some(e) if !self.pieces.iter().any(|p| p.edge == e) => {
                    let next = Self::read(body, &[e], e, big)?;
                    let from_start = body.edge(e)?.ends()[0] == v;
                    (next, from_start)
                }
                // the rim comes back to its own start at a corner
                _ => (self.clone(), !start),
            };
            Some(Beside {
                ask,
                radius,
                next,
                from_start,
            })
        })
    }

    /// How far the rounds at its ends take it, those of ask `own` at radius `big`.
    fn taken(&self, ends: &[Option<Beside>; 2], own: usize, big: f64) -> Option<[f64; 2]> {
        let mut out = [0.0; 2];
        for ((x, b), start) in out.iter_mut().zip(ends).zip([true, false]) {
            if let Some(b) = b {
                let radius = if b.ask == own { big } else { b.radius };
                *x = self.corner(start, (&b.next, b.from_start), radius)?;
            }
        }
        Some(out)
    }
}

/// Whether `curve` may bend tighter than `big` over `over`: at [`SPANS`] places it bends half so tightly, or it runs
/// so much slower at one that a bend may lie between two. Its length is not read for it, which costs more.
fn may_bend(curve: &Curve, over: Extent1d, big: f64) -> bool {
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for k in 0..SPANS {
        let t = over.min() + over.length() * (k as f64 + 0.5) / SPANS as f64;
        let [d, dd] = curve.jet::<2>(t, Approach::Above).d;
        let v = d.length();
        if 2.0 * big * d.cross(dd).length() > v * v * v {
            return true;
        }
        (least, most) = (least.min(v), most.max(v));
    }
    least < 0.1 * most
}

/// The bends of the rims `asks` rounds that are tighter than the round (module docs), each once,
/// in the order their rims are asked: the one fork of the decision site [`Owed::BendRolled`]. Proving, none is
/// taken, and the trace refuses the rim.
///
/// # Errors
///
/// The budget's.
pub(crate) fn bends(
    body: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, scx_num::budget::Exhausted> {
    let read = proofs
        .fork_decision(
            DecisionSite::BendRolled,
            budget,
            (),
            |_, ()| Ok(Ok(Found::default())),
            |budget, lic, ()| sampled::found(lic, body, asks, budget, stop),
        )
        .unwrap_or_else(|never: Infallible| match never {});
    let mut owed = None;
    let mut found = read.settle_with(|mark| owed = Some(mark.site().owed()))?;
    for b in &mut found.bends {
        b.owed = owed;
    }
    Ok(found)
}

/// The bends as [`bends`] reads them at samples. A rim is taken with all its bends or not at all.
fn found(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, scx_num::budget::Exhausted> {
    let mut out = Found::default();
    for (index, ask) in asks.iter().enumerate() {
        let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
            continue;
        };
        let big = big.mm();
        let mut seen: Vec<EdgeId> = Vec::new();
        for &edge in &ask.edges {
            // the cheap test first: a spline that may bend so
            let tight = || match body.edge(edge).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, interval }) => {
                    matches!(curve, Curve::Nurbs(_)) && may_bend(curve, *interval, big)
                }
                _ => false,
            };
            if seen.contains(&edge) || !tight() || stop.check().is_err() {
                continue;
            }
            // perf: PF11513: a rim's curvature read at SPANS places an edge, on asked splines alone
            budget.charge(1)?;
            let Some(outline) = Outline::read(body, &ask.edges, edge, big) else {
                continue;
            };
            seen.extend(outline.pieces.iter().map(|p| p.edge));
            // most rims have no bend so tight
            let tight = outline.bends(big + TURNS * outline.total);
            if tight.as_ref().is_some_and(Vec::is_empty) {
                continue;
            }
            let near = tight.is_none_or(|t| beside_a_bend(&outline, big, &t));
            let ends = outline.beside(body, asks, big);
            let found = (outline.taken(&ends, index, big))
                .filter(|_| !near)
                .and_then(|taken| all(body, &outline, big, taken));
            match found {
                Some(found) => {
                    budget.charge(found.len() as u64)?;
                    out.bends.extend(found);
                }
                None => out.short.push(Short {
                    near,
                    outline,
                    big,
                    ask: index,
                    ends,
                }),
            }
        }
    }
    Ok(out)
}

impl Short {
    /// Whether `edge` is of this rim.
    pub(crate) fn of(&self, edge: EdgeId) -> bool {
        self.outline.pieces.iter().any(|p| p.edge == edge)
    }

    /// The radius from which on the rim has no corner for a bend, every bend having one just below it, and
    /// what ends it there. `None` where there is none past the tightest bend's own radius either.
    // perf: PF11513: on a refusal only, the rim's bends solved at up to 80 sizes
    pub(crate) fn below(&self, body: &Brep) -> Option<(f64, BendLimit)> {
        let reach = self.big + TURNS * self.outline.total;
        let tightest = (self.outline.bends(reach)?.iter())
            .map(|b| b.1)
            .fold(self.big, f64::min);
        if self.near {
            let least = TURNS * self.outline.total;
            let bend = (self.outline.bends(reach)?.iter())
                .map(|b| b.1)
                .filter(|small| 2.0 * (self.big - small) < least)
                .fold(f64::INFINITY, f64::min);
            return (bend > least).then_some((bend - least, BendLimit::BendRadius));
        }
        let most = |ends: &[Option<Beside>; 2]| {
            let (mut lo, mut hi) = (tightest, self.big);
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                let fits = (self.outline.taken(ends, self.ask, mid))
                    .and_then(|taken| all(body, &self.outline, mid, taken));
                if fits.is_some() {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            (lo > tightest).then_some(lo)
        };
        let bound = most(&self.ends)?;
        // the same without the rounds at its ends: further on, they are what is in the way
        let limit = if self.ends.iter().any(Option::is_some)
            && most(&[None, None]).is_some_and(|free| free > bound * (1.0 + 1e-6))
        {
            BendLimit::RoundedCorner
        } else {
            BendLimit::Room
        };
        Some((bound, limit))
    }
}

/// What ends the sizes a rim's round has a corner for at a bend tighter than it
/// ([`crate::TraceError::TooTight`], row `PF11513`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BendLimit {
    /// The corner reaches the end of the rim's walls, a jump in the rim's curvature, another bend's
    /// corner, or the far side of the cap. A part rounded so exists; it is not built yet (row `PF11558`).
    Room,
    /// It reaches the round of another picked edge at the rim's end.
    RoundedCorner,
    /// The size is a bend's own radius to a few thousandths: the round's edge on the cap would turn there
    /// too sharply for an edge and too gently for a corner. Sizes either side of it are built.
    BendRadius,
}

impl Bend {
    /// The corner at which the rim comes back to its own start, where it does. As a rim of one round it is
    /// mitred there; cut beside its bends it stays so.
    pub(crate) fn turned_back(&self, body: &Brep) -> Option<(VertexId, FaceId)> {
        let o = &self.outline;
        let (one, two) = (o.pieces.first()?, o.pieces.last()?);
        let end = |p: &Piece, start: bool| {
            let [first, last] = body.edge(p.edge)?.ends();
            Some(if start == p.forward { first } else { last })
        };
        let v = end(one, true)?;
        (!o.closed && end(two, false)? == v).then_some((v, o.base))
    }

    fn new(body: &Brep, outline: &Outline, peak: f64, small: f64, big: f64) -> Option<Self> {
        let wide = 0.15 * small.min(outline.total);
        let (_, off) = Near::read(outline, peak, wide)?;
        let peak = peak + off;
        let (near, _) = Near::read(outline, peak, wide)?;
        let near_small = near.small;
        let mut bend = Self {
            outline: outline.clone(),
            big,
            small: near_small,
            s: [peak; 2],
            peak,
            near,
            table: vec![(0.0, [0.0; 2])],
            owed: None,
        };
        if near_small < body.resolution().approx().mm() {
            return None;
        }
        let end = core::f64::consts::FRAC_PI_2;
        let longest = end / STEPS as f64;
        let shortest = longest / f64::from(1_u32 << HALVES);
        let mut step = longest;
        while let Some(&(from, last)) = bend.table.last() {
            if from >= end {
                break;
            }
            let to = if from + 1.01 * step >= end {
                end
            } else {
                from + step
            };
            let guess = match bend.table.as_slice() {
                [.., (a0, x0), (a1, x1)] => toward(*x0, *x1, (to - a0) / (a1 - a0)),
                _ => [0.0; 2],
            };
            let next = bend.touching(to, guess).filter(|next| {
                // on along the outline, and still opening: past where the two sides stand parallel the
                // circle grows no more, and one found there is another place's
                let on = next
                    .iter()
                    .zip(&guess)
                    .zip(&last)
                    .all(|((next, guess), last)| {
                        let (went, by) = (next - last, (guess - last).abs());
                        went > 0.0 && (by == 0.0 || went < 1.5 * by)
                    });
                on && [outline.at(peak - next[0]), outline.at(peak + next[1])]
                    .into_iter()
                    .collect::<Option<Vec<_>>>()
                    .is_some_and(|q| matches!(q.as_slice(), [a, b] if (a.n + b.n).length() > 0.05))
            });
            if let Some(next) = next {
                bend.table.push((to, next));
                step = (2.0 * step).min(longest);
            } else {
                step *= 0.5;
                if step < shortest {
                    return None;
                }
            }
        }
        let [a, b] = bend.table.last()?.1;
        let s = [peak - a, peak + b];
        if outline.closed && a + b >= outline.total {
            return None;
        }
        // the circle of radius `m` lies in the outline at both its places all the way, which keeps the
        // faces regular: between two contacts the rim may bend again, but nowhere so tightly
        for &(a, [x, y]) in &bend.table {
            let m = big - (big - bend.small) * fmath::cos(a);
            let [one, two] = [outline.at(peak - x)?, outline.at(peak + y)?];
            if one.k.max(two.k) * m > 1.0 + 1e-9 {
                return None;
            }
        }
        // where the curvature jumps the round's surface does too, and no one face holds both
        let jumps = |j: &Joint| {
            let at = [j.at - outline.total, j.at, j.at + outline.total];
            j.jump * small > 1e-6 && at.iter().any(|x| s[0] < *x && *x < s[1])
        };
        if outline.joints.iter().any(jumps) {
            return None;
        }
        // `P` strictly in the cap, and the wall under the bend
        let tol = body.resolution().approx().mm();
        let one = outline.at(s[0])?;
        let pole = one.p + one.n * big;
        let inside = crate::tight::on_face(body, outline.base, pole, tol, true)?;
        bend.s = s;
        (inside && outline.stands(body, s, big)?).then_some(bend)
    }

    /// The ball's contacts at angle `a`, as lengths either way from the bend, `guess` near them.
    fn touching(&self, a: f64, guess: [f64; 2]) -> Option<[f64; 2]> {
        let half = fmath::sin(0.5 * a);
        let grow = (self.big - self.small) * 2.0 * half * half;
        if a <= 0.0 {
            return Some([0.0; 2]);
        }
        if guess[0].max(guess[1]) < 0.6 * self.near.wide
            && let Some(found) = self.near.touching(grow)
        {
            return Some(found);
        }
        self.outline.touching(self.peak, self.small + grow, guess)
    }

    /// As [`Self::touching`], from the steps already followed.
    fn contacts(&self, a: f64) -> Option<[f64; 2]> {
        let k = (self.table.partition_point(|t| t.0 <= a)).clamp(1, self.table.len().max(2) - 1);
        let (&(a0, one), &(a1, two)) = (self.table.get(k - 1)?, self.table.get(k)?);
        let u = ((a - a0) / (a1 - a0)).clamp(0.0, 1.0);
        self.touching(a, toward(one, two, u))
    }

    /// The vertex of the rim within `tol` of `s`, if any.
    fn vertex(&self, body: &Brep, s: f64, tol: f64) -> Option<VertexId> {
        let (piece, _) = self.outline.place(s)?;
        let p = self.outline.at(s)?.p;
        body.edge(piece.edge)?
            .ends()
            .into_iter()
            .find(|&v| body.vertex(v).is_some_and(|v| v.point().distance(p) <= tol))
    }

    /// The bridge over the bend, where the rim is cut at both contacts.
    pub(crate) fn bridge(self, body: &Brep, tol: f64) -> Option<Bridged> {
        let [Some(v0), Some(v1)] = self.s.map(|s| self.vertex(body, s, tol)) else {
            return None;
        };
        let o = &self.outline;
        let whole = |s: f64| o.place(s).map(|p| p.0);
        // the pieces whose middles lie between the contacts, in turn, and the two beside them
        let mut mids: Vec<(f64, &Piece)> = o
            .pieces
            .iter()
            .filter_map(|p| {
                let m = p.from + 0.5 * p.length();
                let m = [m - o.total, m, m + o.total].into_iter().find(|m| {
                    (o.closed || *m == p.from + 0.5 * p.length())
                        && self.s[0] < *m
                        && *m < self.s[1]
                })?;
                Some((m, p))
            })
            .collect();
        mids.sort_by(|a, b| a.0.total_cmp(&b.0));
        let edges: Vec<EdgeId> = mids.iter().map(|m| m.1.edge).collect();
        let step = 2.0 * tol;
        let flanks = [whole(self.s[0] - step)?.edge, whole(self.s[1] + step)?.edge];
        if edges.is_empty() || flanks.iter().any(|f| edges.contains(f)) {
            return None;
        }
        // the rim's vertices between them, each with the walls' edge there if there is one
        let mut inner = Vec::new();
        for (_, p) in mids.iter().skip(1) {
            let [start, end] = body.edge(p.edge)?.ends();
            let v = if p.forward { start } else { end };
            let mut ups = body
                .vertex(v)?
                .edges()
                .map(scx_brep::Edge::id)
                .filter(|e| !edges.contains(e));
            let up = ups.next();
            if ups.next().is_some() {
                return None;
            }
            inner.push((v, up));
        }
        let mut walls: Vec<FaceId> = mids.iter().map(|m| m.1.wall).collect();
        walls.sort_unstable();
        walls.dedup();
        let joints = mids
            .iter()
            .map(|m| m.0 - 0.5 * m.1.length())
            .skip(1)
            .collect();
        Some(Bridged {
            base: o.base,
            edges,
            vertices: [v0, v1],
            flanks,
            inner,
            walls,
            joints,
            bend: self,
        })
    }
}

/// A bend whose rim is cut at both contacts, as the plan bridges it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bridged {
    pub(crate) base: FaceId,
    /// The rim between the contacts, in turn.
    pub(crate) edges: Vec<EdgeId>,
    pub(crate) vertices: [VertexId; 2],
    pub(crate) flanks: [EdgeId; 2],
    /// The vertices between `edges`, each with the walls' edge there.
    pub(crate) inner: Vec<(VertexId, Option<EdgeId>)>,
    pub(crate) walls: Vec<FaceId>,
    /// The outline's lengths at `inner`.
    joints: Vec<f64>,
    bend: Bend,
}

impl Bridged {
    /// The proof the body it is built on owes.
    pub(crate) const fn owed(&self) -> Option<Owed> {
        self.bend.owed
    }
}

/// `body` with the rim of each of `bends` cut at its contacts, where no vertex is there already,
/// and `asks` on it; `None` where nothing is to be cut.
///
/// # Errors
///
/// [`scx_brep::FinishError`] and [`scx_brep::SplitError`], as the text of the refusal.
#[allow(clippy::type_complexity, clippy::trivially_copy_pass_by_ref)]
pub(crate) fn cuts(
    body: &Brep,
    asks: &[BlendAsk],
    bends: &[Bend],
    doc: &Document,
) -> Option<(Brep, Changes, Vec<BlendAsk>, Vec<(EdgeId, EdgeId)>)> {
    let tol = body.resolution().approx().mm();
    let mut at: Vec<(EdgeId, f64)> = Vec::new();
    for b in bends {
        for s in b.s {
            if b.vertex(body, s, tol).is_none() {
                let (piece, t) = b.outline.place(s)?;
                at.push((piece.edge, t));
            }
        }
    }
    if at.is_empty() {
        return None;
    }
    at.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut draft = body.edit();
    let mut made: Vec<(EdgeId, EdgeId)> = Vec::new();
    for run in at.chunk_by(|a, b| a.0 == b.0) {
        let (edge, _) = *run.first()?;
        let ts: Vec<f64> = run.iter().map(|r| r.1).collect();
        for (_, new) in draft.split_edge_at(edge, &ts).ok()? {
            made.push((edge, new));
        }
    }
    let (cut, changes) = draft.finish(doc).ok()?;
    let asks = asks
        .iter()
        .map(|a| BlendAsk {
            edges: a
                .edges
                .iter()
                .flat_map(|e| {
                    std::iter::once(*e).chain(made.iter().filter(move |m| m.0 == *e).map(|m| m.1))
                })
                .collect(),
            size: a.size.clone(),
            section: a.section,
        })
        .collect();
    Some((cut, changes, asks, made))
}

/// The faces' parameters are graded, `x = scale sinh(p)`: close by a tight bend everything turns within about its
/// radius, and far from it hardly.
fn graded(x: f64, scale: f64) -> f64 {
    fmath::asinh(x / scale)
}

/// The place at `p` of [`graded`].
fn ungraded(p: f64, scale: f64) -> f64 {
    scale * fmath::sinh(p)
}

/// The ball of the bend at angle `a` of its contacts (module docs).
#[derive(Debug, Clone, Copy)]
struct Ball {
    centre: Point3,
    /// The unit directions to its contacts.
    to: [Vec3; 2],
    /// The unit direction midway, and the unit one square to it and to the centre's path.
    mid: Vec3,
    across: Vec3,
}

impl Bend {
    fn ball(&self, a: f64) -> Option<Ball> {
        let o = &self.outline;
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let m = self.big - (self.big - self.small) * cos;
        let [x, y] = self.contacts(a)?;
        let s = [self.peak - x, self.peak + y];
        let [one, two] = [o.at(s[0])?, o.at(s[1])?];
        // both sides give the centre: their middle
        let [c0, c1] =
            [one, two].map(|q| q.p + q.n * m + o.down * (self.big - (self.big - self.small) * sin));
        let centre = c0 + (c1 - c0) * 0.5;
        let to = [one, two].map(|q| q.n * -cos - o.down * sin);
        let mid = (to[0] + to[1]).normalized()?.as_vec();
        // the centre's path: along the medial axis by the circle's growth, and up to the cap
        let axis = (one.n + two.n).normalized()?.as_vec();
        let path = axis * (sin / axis.dot(one.n)) - o.down * cos;
        let across = path.normalized()?.as_vec().cross(mid);
        Some(Ball {
            centre,
            to,
            mid,
            across,
        })
    }

    /// The angle within which the circle grows by about the bend's radius.
    fn early(&self) -> f64 {
        (2.0 * self.small / (self.big - self.small)).sqrt().min(1.0)
    }

    /// The parameters of the ball's way, [`graded`] by [`Self::early`].
    fn way(&self) -> Option<Extent1d> {
        Extent1d::new(0.0, graded(core::f64::consts::FRAC_PI_2, self.early()))
    }

    /// The ball's angle at `p` of its way.
    fn angle(&self, p: f64) -> f64 {
        ungraded(p, self.early()).clamp(0.0, core::f64::consts::FRAC_PI_2)
    }

    /// The balls at `count` even places of the way from the bend to the pole.
    fn balls(&self, count: usize) -> Option<Vec<Ball>> {
        let way = self.way()?;
        (0..count)
            .map(|k| self.ball(self.angle(way.max() * k as f64 / (count - 1) as f64)))
            .collect()
    }
}

/// `count` even places over `over`, its ends exactly.
fn even(over: Extent1d, count: usize) -> Vec<f64> {
    let step = over.length() / (count - 1) as f64;
    let inner = (1..count - 1).map(|k| over.min() + step * k as f64);
    (std::iter::once(over.min()).chain(inner))
        .chain(std::iter::once(over.max()))
        .collect()
}

/// The middles between neighbours of `ts`.
fn between(ts: &[f64]) -> Vec<f64> {
    (ts.iter().zip(ts.iter().skip(1)))
        .map(|(a, b)| 0.5 * (a + b))
        .collect()
}

/// The curve of degree [`DEGREE`] through `read` over `over`, by points doubled until it is within `tol` of it
/// between them; `None` where it does not come so near.
fn fitted(read: &dyn Fn(f64) -> Option<Point3>, over: Extent1d, tol: f64) -> Option<NurbsCurve<3>> {
    let mut count = 17;
    while count <= MOST {
        let ts = even(over, count);
        let mut data = Vec::with_capacity(count);
        for &t in &ts {
            data.push(read(t)?.to_array());
        }
        let c = interpolate(&data, &ts, DEGREE, &End::Point, &End::Point)
            .ok()?
            .into_curve()
            .ok()?;
        let held = Curve::Nurbs(Arc::new(c.clone()));
        let mut off = 0.0_f64;
        for t in between(&ts) {
            off = off.max(held.point(t).distance(read(t)?));
        }
        if off <= tol {
            return Some(c);
        }
        count = 2 * count - 1;
    }
    None
}

/// The surface whose rows across `u` are the circle's arc of control points `rows` at each place
/// of `over`, the middle one weighted `cos`.
fn swept(
    rows: [&dyn Fn(f64) -> Option<Point3>; 3],
    cos: f64,
    over: Extent1d,
    tol: f64,
) -> Option<NurbsSurface<3>> {
    let curves: Vec<NurbsCurve<3>> = rows
        .into_iter()
        .map(|r| fitted(r, over, tol))
        .collect::<Option<_>>()?;
    // one knot vector for the three: that of the finest, the others read again on its points
    let count = curves.iter().map(|c| c.points().len()).max()?;
    let ts = even(over, count);
    let mut points = Vec::with_capacity(3 * count);
    let mut weights = Vec::with_capacity(3 * count);
    let mut knots = None;
    for (r, w) in rows.into_iter().zip([1.0, cos, 1.0]) {
        let data: Vec<[f64; 3]> = ts
            .iter()
            .map(|&t| r(t).map(Point3::to_array))
            .collect::<Option<_>>()?;
        let c = interpolate(&data, &ts, DEGREE, &End::Point, &End::Point).ok()?;
        points.extend_from_slice(c.points());
        weights.extend(std::iter::repeat_n(w, count));
        knots = Some(c.knot_vector().clone());
    }
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?,
        knots?,
        Net::new(3, count, points).ok()?,
        Some(Net::new(3, count, weights).ok()?),
    )
    .ok()
}

/// Solves bridge `b` over the faces `all`: each round beside the bend ended on its section at the
/// contact, and the corner's three faces (module docs), all at the bridge's first vertex, whose slots 0 and 1 are
/// the sections and 2 and 3 the ball's contact lines. Each rail must end within `reach` of its
/// section's end.
///
/// # Errors
///
/// [`CornerError`]: a rail apart from its section, a fit not had, the budget's and the stop's.
pub(crate) fn solve(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    b: &Bridged,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CornerFace>, CornerError> {
    let bend = &b.bend;
    let o = &bend.outline;
    let (big, small) = (bend.big, bend.small);
    let shape = || CornerError::Shape;
    let [first, _] = b.vertices;
    // a fit well within what an edge may stand off its faces
    let near = 0.01 * res.approx().mm();
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(shape)?;
    let quarter = bend.way().ok_or_else(shape)?;
    // perf: PF11513: the circles of a bend solved by bisection, at up to MOST places a fit
    budget.charge(64).map_err(CornerError::Exhausted)?;
    let contact = |i: usize| {
        move |p: f64| -> Option<Point3> {
            let ball = bend.ball(bend.angle(p))?;
            Some(ball.centre + *ball.to.get(i)? * small)
        }
    };
    let on = |curve: &Curve, over: Extent1d, s: &Surface, budget: &mut Budget| match fit_pcurve(
        curve,
        s,
        over,
        PcurveAim::within(res.approx().mm()),
        res,
        budget,
        stop,
    ) {
        Ok(fit) => Ok(fit.curve()),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Patch),
    };
    let mut lines = Vec::with_capacity(2);
    for i in 0..2 {
        let c = fitted(&contact(i), quarter, near).ok_or_else(shape)?;
        lines.push(Curve::Nurbs(Arc::new(c)));
    }
    // the ball's face: a pipe about its centre's path, past both contact lines
    let widest = bend
        .balls(65)
        .ok_or_else(shape)?
        .iter()
        .map(|x| fmath::acos(x.mid.dot(x.to[0]).clamp(-1.0, 1.0)))
        .fold(0.0, f64::max);
    let half = 0.5 * (widest + (widest + 0.3).min(core::f64::consts::FRAC_PI_2));
    let (sin, cos) = (fmath::sin(half), fmath::cos(half));
    let row = |x: f64, y: f64| {
        move |p: f64| -> Option<Point3> {
            let q = bend.ball(bend.angle(p))?;
            Some(q.centre + (q.mid * x + q.across * y) * small)
        }
    };
    let pipe = swept(
        [&row(cos, -sin), &row(1.0 / cos, 0.0), &row(cos, sin)],
        cos,
        quarter,
        near,
    )
    .ok_or_else(shape)?;
    let pipe = Surface::Nurbs(Arc::new(pipe));
    let mut faces = Vec::with_capacity(3);
    let mut pipe_ribs = Vec::with_capacity(2);
    let mut beside = None;
    for (i, ((v, line), s)) in b.vertices.into_iter().zip(&lines).zip(bend.s).enumerate() {
        let at = corner::ends_at(all, v);
        let [x] = at.as_slice() else {
            return Err(CornerError::Faces);
        };
        // the round beside ends on its section at the contact
        let place = o.at(s).ok_or_else(shape)?;
        let foot = place.p + o.down * big;
        let pole = place.p + place.n * big;
        let f = corner::face_at(all, *x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let net = turn::net_of(f).is_ok();
        let square = o.normal.cross(place.n);
        for rail in &mut f.rails {
            let want = if rail.face == o.base { pole } else { foot };
            if matches!(rail.curve, Curve::Line(_)) {
                corner::trim_rail(body, &surface, rail, x.2, want, square, res, edge)?;
            } else if net {
                turn::trim_net_to(body, rail, x.2, want, reach, res, edge, budget, stop)?;
            } else {
                turn::trim_exact_to(
                    body, &surface, rail, x.2, want, reach, res, edge, budget, stop,
                )?;
            }
        }
        let arc = section(foot, place.p, pole).ok_or_else(shape)?;
        let rib = if net {
            turn::rib_on_net(f, &arc, unit, res, budget, stop)?
        } else {
            corner::rib_on(f, &arc, unit, res)?
        };
        let there = f.rails.iter().find(|r| r.face == o.base).and_then(|r| {
            let t = if x.2 == 0 { r.over.min() } else { r.over.max() };
            surface.normal(r.on_blend.point(t), [Approach::Above; 2])
        });
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: first,
                slot: i,
                rib,
            };
        }
        // what is left of the round from the section to the ball's contact line
        let side = bend.side(i, near).ok_or_else(shape)?;
        let ribs = vec![
            (i, on(&arc, unit, &side, budget)?),
            (2 + i, on(line, quarter, &side, budget)?),
        ];
        pipe_ribs.push((2 + i, on(line, quarter, &pipe, budget)?));
        // the wall takes the round's edge at depth `big`, a piece to a wall
        let (lo, hi) = if i == 0 {
            (s, bend.peak)
        } else {
            (bend.peak, s)
        };
        let mut stops = vec![lo];
        stops.extend(b.joints.iter().filter(|j| lo < **j && **j < hi));
        stops.push(hi);
        let mut contacts = Vec::with_capacity(stops.len());
        for w in stops.windows(2) {
            let &[from, to] = w else { continue };
            // a joint at the bend itself leaves no piece between
            if to - from <= res.zone().mm() {
                continue;
            }
            let over = Extent1d::new(
                graded(from - bend.peak, small),
                graded(to - bend.peak, small),
            )
            .ok_or_else(shape)?;
            let (piece, _) = o.place(0.5 * (from + to)).ok_or_else(shape)?;
            let wall = body.face(piece.wall).ok_or(CornerError::Faces)?.surface();
            let foot = |p: f64| {
                let s = (bend.peak + ungraded(p, small)).clamp(from, to);
                o.at(s).map(|q| q.p + o.down * big)
            };
            let c = Curve::Nurbs(Arc::new(fitted(&foot, over, near).ok_or_else(shape)?));
            contacts.push(Contact {
                on_face_stands: Some(Length::from_mm(res.approx().mm())),
                face: piece.wall,
                on_corner: on(&c, over, &side, budget)?,
                on_face: on(&c, over, wall, budget)?,
                curve: c,
                over,
            });
        }
        if beside.is_none() {
            beside = Some((*x, there.ok_or_else(shape)?.as_vec()));
        }
        faces.push(CornerFace {
            vertex: first,
            surface: side,
            ribs,
            like: *x,
            sides: SidesFrom::Rib,
            contacts,
            seams: vec![Seam {
                slot: 2 + i,
                curve: line.clone(),
                over: quarter,
            }],
            pole: false,
        });
    }
    let (like, there) = beside.ok_or(CornerError::Faces)?;
    let here = pipe_ribs
        .first()
        .and_then(|(_, pc)| pipe.normal(pc.point(quarter.max()), [Approach::Above; 2]))
        .ok_or_else(shape)?;
    faces.push(CornerFace {
        vertex: first,
        surface: pipe,
        ribs: pipe_ribs,
        like,
        sides: SidesFrom::Like {
            alike: here.as_vec().dot(there) > 0.0,
        },
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    });
    Ok(faces)
}

impl Bend {
    /// What is left of the round on side `i`: `u` its angle from the wall to the cap, `v` from a little before the
    /// section there to a little past the ball's contact line, both [`graded`]. No further: past that line the
    /// round turns over soon.
    fn side(&self, i: usize, near: f64) -> Option<Surface> {
        let o = &self.outline;
        let (s, ahead) = (*self.s.get(i)?, i == 1);
        // the round at length `x` from the bend, on this side
        let at = |x: f64| o.at(if ahead { self.peak + x } else { self.peak - x });
        let whole = (s - self.peak).abs();
        // by how much the round opens there at angle `a`: 0 where it turns over
        let opens = |x: f64, a: f64| -> Option<f64> {
            Some(1.0 - at(x)?.k * self.big * (1.0 - fmath::cos(a)))
        };
        let line = |a: f64| Some(*self.contacts(a)?.get(i)?);
        let way = self.way()?;
        let regular = |before: f64, past: f64| -> Option<bool> {
            for k in 0..=16 {
                let a = self.angle(way.max() * f64::from(k) / 16.0);
                let x = line(a)?;
                if opens(x - past, a)? < 0.5 * opens(x, a)?
                    || opens(whole + before, a)? < 0.5 * opens(whole, a)?
                {
                    return Some(false);
                }
            }
            Some(true)
        };
        // before the section no further than the rim runs on in one curve
        let mut before = (0.05 * whole).min(o.smooth(s, !ahead));
        let mut past = (0.05 * whole).min(0.5 * self.small);
        let mut tries = 0;
        while !regular(before, past)? {
            (before, past) = (0.5 * before, 0.5 * past);
            tries += 1;
            if tries > 16 {
                return None;
            }
        }
        let far = graded(whole + before, self.small);
        let read = |p: f64, ts: &[f64]| -> Option<Vec<[f64; 3]>> {
            let a = self.angle(p);
            let (sin, cos) = (fmath::sin(a), fmath::cos(a));
            // `n`'s share, and down the wall
            let (inward, down) = (self.big * (1.0 - cos), o.down * (self.big * (1.0 - sin)));
            let to = graded(line(a)? - past, self.small);
            ts.iter()
                .map(|t| {
                    let x = ungraded(far + (to - far) * t, self.small).min(whole + before);
                    let q = at(x)?;
                    Some((q.p + q.n * inward + down).to_array())
                })
                .collect()
        };
        patch(&read, way, near).map(|s| Surface::Nurbs(Arc::new(s)))
    }
}

/// The surface of degree [`DEGREE`] both ways through the rows `read` gives, at an angle over `wide` and places
/// from 0 to 1, by rows and places doubled until it is within `tol` of them between.
#[allow(clippy::type_complexity)]
fn patch(
    read: &dyn Fn(f64, &[f64]) -> Option<Vec<[f64; 3]>>,
    wide: Extent1d,
    tol: f64,
) -> Option<NurbsSurface<3>> {
    let through = |data: &[[f64; 3]], ts: &[f64]| {
        interpolate(data, ts, DEGREE, &End::Point, &End::Point).ok()
    };
    let unit = Extent1d::new(0.0, 1.0)?;
    let (mut rows, mut places) = (17, 17);
    while rows.max(places) <= 257 {
        let (us, vs) = (even(wide, rows), even(unit, places));
        let mut lines = Vec::with_capacity(rows);
        for &u in &us {
            lines.push(through(&read(u, &vs)?, &vs)?);
        }
        let mut columns = Vec::with_capacity(places);
        for j in 0..places {
            let data: Vec<[f64; 3]> = lines
                .iter()
                .map(|l| l.points().get(j).copied())
                .collect::<Option<_>>()?;
            columns.push(through(&data, &us)?);
        }
        let mut points = Vec::with_capacity(rows * places);
        for i in 0..rows {
            for c in &columns {
                points.push(*c.points().get(i)?);
            }
        }
        let made = NurbsSurface::new(
            columns.first()?.knot_vector().clone(),
            lines.first()?.knot_vector().clone(),
            Net::new(rows, places, points).ok()?,
            None,
        )
        .ok()?;
        let held = Surface::Nurbs(Arc::new(made.clone()));
        let off = |us: &[f64], vs: &[f64]| -> Option<f64> {
            let mut off = 0.0_f64;
            for &u in us {
                for (q, &v) in read(u, vs)?.into_iter().zip(vs) {
                    off = off.max(
                        held.point(Point2::new(u, v))
                            .distance(Point3::from_array(q)),
                    );
                }
            }
            Some(off)
        };
        let few = |ts: &[f64]| -> Vec<f64> {
            ts.iter().copied().step_by((ts.len() / 8).max(1)).collect()
        };
        let over_u = off(&between(&us), &few(&vs))? > tol;
        let over_v = off(&few(&us), &between(&vs))? > tol;
        if !over_u && !over_v {
            return Some(made);
        }
        if over_u {
            rows = 2 * rows - 1;
        }
        if over_v {
            places = 2 * places - 1;
        }
    }
    None
}

/// The quarter circle from `foot` on the wall to `pole` on the cap, about the corner across
/// from the rim's point `p`.
fn section(foot: Point3, p: Point3, pole: Point3) -> Option<Curve> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    NurbsCurve::new(
        knots,
        [foot, p, pole].map(Point3::to_array).to_vec(),
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .ok()
    .map(|c| Curve::Nurbs(Arc::new(c)))
}
