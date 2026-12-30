// Written for solidcorex. Apache-2.0.
//! Two ring tori that share a tube circle (row PF12532): two bends of one rod that start from one
//! circle and run off side by side, the second turned about the rod by any angle, of any two
//! radii. The curves in closed form, split at their tangent nodes. (`tube`, "Touching", is the
//! same contact of a bend and a straight rod.)
//!
//! # The closed form
//!
//! Put the origin at the shared circle's centre, `y` square to its plane, `r` its radius. Both
//! axes lie in that plane. Let `a` be the vector from the origin towards the first ring's axis,
//! square to it, of length `1 / R_a`, and `b` the second's: the bends' curvature vectors. With
//! `S = |p|^2 - r^2` the first ring's equation `(|p - c|^2 + R^2 - r^2)^2 = 4 R^2 (|p - c|^2 - h^2)`
//! (`c = a / |a|^2`, `h` along its axis), over `4 R^2`, comes out as
//!
//! `S (1 - a . p + |a|^2 S / 4) = y^2`,
//!
//! and the second's as the same in `b`. Their difference has `S` as a factor:
//!
//! `S ((b - a) . p - (|b|^2 - |a|^2) S / 4) = 0`.
//!
//! So a common point has `S = 0`, and then `y = 0`: the shared circle, along which the rings touch
//! (both normals are radial in its plane). Or it lies where the first ring is cut by the sphere
//! (for `|a| = |b|` the plane) of the other factor. That is all of the intersection.
//!
//! *On the first ring.* With `x` out from its axis, `z` along it, `u` the angle about it from the
//! origin, `v` the tube's from `x`, and `rho = R + r cos v`: `S = 4 R rho sin^2(u / 2)`. With
//! `g = b - a = |g| (cos phi, sin phi)` in `x, z` the second factor is
//!
//! `sin^2(u / 2) = r cos(v - phi) / (R |g| rho)`:
//!
//! one formula for the sphere and the plane. The curve leaves the circle (`u = 0`) at
//! `v = phi +- pi / 2` and nowhere else: the two nodes, the ends of the tube's diameter square to
//! `b - a`. It leaves them along `y`. For bends in one plane they are the tube's top and bottom.
//!
//! *One loop.* With `lam = r / (R |g|)`, and `v = phi + psi` where `cos psi = sin^2 th`,
//! `sin psi = cos th sqrt(1 + sin^2 th)`:
//!
//! ```text
//! x = r cos v - 2 lam sin^2 th
//! y = 2 sin th sqrt(lam (R + r cos v - lam sin^2 th))
//! z = r sin v
//! ```
//!
//! It is smooth in `th` over a whole turn, through both nodes (`th = 0`, `pi`), as long as the
//! root's argument stays above zero, which is as long as the loop keeps off the ring's far side
//! `u = pi`.
//!
//! *Two loops.* Where it does not (two bends to one side whose radii differ by less than about
//! the tube's) the curve is two loops round the ring, one through each node. With
//! `m = R |g| sin^2(u / 2)`, `e = (cos phi - m, sin phi)`, `e'` a quarter turn on from `e`, and
//! `G = 1 - 2 m cos phi + m^2 (1 - R^2 / r^2)`:
//!
//! `(cos v, sin v) = (e m R / r +- e' sqrt(G)) / |e|^2`,
//!
//! smooth in `u` over a whole turn while `G > 0`. `G` is 1 at `m = 0` and concave, so its sign at
//! the far side, `m = R |g|`, says which of the two forms holds. Where that is nought to its
//! rounding the loops meet there in a third node, and the pair is the general method's.
//!
//! # Bounds
//!
//! A chord over `dt` of a curve's parameter leaves it by at most `|p''| dt^2 / 8`; `p''` is
//! enclosed over each span in intervals, from the formulas above ([`Jet`]). This holds through the
//! nodes.
//!
//! # Numbers that are rounded
//!
//! As in `tube` ("Numbers that are rounded"): the pair is read as sharing its circle where its
//! numbers do not tell that it does not. That is asked where the rings meet, at the circle: how far
//! the two tube circles' centres stand apart there, the radii's difference, and the second axis's
//! lean out of the circle's plane over the tube's radius. A pair further apart than its numbers'
//! rounding is the general method's. What the second ring as stored stands off the one of the form
//! altogether (`charge`) is charged to every point; a crossing is claimed only over the spans that
//! prove one, and beside a node, where the normals' sine falls to nothing, the claim is of both
//! surfaces alone.
//!
//! Where the axes are one direction as stored, the centres level with it, the radii equal and the
//! centres' distance the sum or the difference of `R_a` and `R_b`, all in exact arithmetic, the pair
//! is the form's exactly and the whole loop is claimed.

use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, Torus};

use super::Traced;
use super::closed_walk::{Bounds, Course, Pt, RunPt, Seg, Walk, Way, traced, wrap, zip2, zip3};
use super::net::up;
use super::ring_pair::Axes;
use crate::SsiError;

use core::f64::consts::{FRAC_PI_2, PI, TAU};

/// The shared circle, `v` its angle; a node is on it.
const CIRCLE: Way = Way { sigma: 1.0, s: 0.0 };
/// The one loop, walked by `phi + pi / 2 + th` (so its nodes stand at their own `v`).
const LOOP: Way = Way { sigma: 1.0, s: 1.0 };

/// The loop round the ring through the node at `v = phi + sigma pi / 2`, walked by `u`.
fn round(sigma: f64) -> Way {
    Way { sigma, s: -1.0 }
}

/// A value and its first two derivatives along a curve's parameter, enclosed over a span.
#[derive(Clone, Copy)]
struct Jet([Ivl; 3]);

impl Jet {
    fn constant(x: Ivl) -> Self {
        Self([x, Ivl::from(0.0), Ivl::from(0.0)])
    }

    fn plus(self, b: Self) -> Self {
        let ([a0, a1, a2], [b0, b1, b2]) = (self.0, b.0);
        Self([a0 + b0, a1 + b1, a2 + b2])
    }

    fn times(self, b: Self) -> Self {
        let ([a0, a1, a2], [b0, b1, b2]) = (self.0, b.0);
        let two = Ivl::from(2.0);
        Self([
            a0 * b0,
            a1 * b0 + a0 * b1,
            a2 * b0 + two * a1 * b1 + a0 * b2,
        ])
    }

    fn scaled(self, k: Ivl) -> Self {
        Self(self.0.map(|x| x * k))
    }

    /// The root; `None` where the value may reach zero.
    fn root(self) -> Option<Self> {
        let [a, a1, a2] = self.0;
        if !a.is_positive() {
            return None;
        }
        let two = Ivl::from(2.0);
        let q = a.sqrt();
        let q1 = a1 / (two * q);
        Some(Self([q, q1, (a2 - two * q1 * q1) / (two * q)]))
    }

    /// One over it; `None` where the value may reach zero.
    fn inverse(self) -> Option<Self> {
        let [a, a1, a2] = self.0;
        if !a.is_positive() {
            return None;
        }
        let i = Ivl::from(1.0) / a;
        let two = Ivl::from(2.0);
        Some(Self([
            i,
            -(a1 * i * i),
            two * a1 * a1 * i * i * i - a2 * i * i,
        ]))
    }
}

/// `x` give or take `e`.
fn about(x: f64, e: f64) -> Ivl {
    Ivl::new((x - e).next_down(), (x + e).next_up())
}

/// The pair, in the axes at the shared circle's centre (module docs).
struct Joint<'s> {
    a: Axes<'s>,
    b: Axes<'s>,
    /// The circle's centre; out from the first ring's axis, square to the circle's plane, and
    /// along the first axis.
    c: Point3,
    ex: Vec3,
    ey: Vec3,
    ez: Vec3,
    /// The first ring's radii.
    big: f64,
    small: f64,
    /// `b - a`'s angle in `ex, ez`, `R |b - a|`, and the rounding of each.
    phi: f64,
    turn: f64,
    e_phi: f64,
    e_turn: f64,
    /// Whether the curve is two loops round the ring (module docs, "Two loops").
    two: bool,
    /// How far the second ring as stored may stand from the form's: 0 only where the pair is
    /// the form's exactly.
    charge: f64,
    /// The most the two unit normals turn a unit of length, together.
    kappa: f64,
    /// The bounds of `|S_uu|`, `|S_uv|`, `|S_vv|` of each ring's uv.
    d2: [[f64; 3]; 2],
    bar: f64,
    nodes: Vec<Pt>,
}

/// Whether the two rings share a tube circle exactly as they are stored (module docs, "Numbers that
/// are rounded"): only pairs on one stored axis direction are told so.
fn exactly(a: &Torus, b: &Torus) -> bool {
    let (za, zb) = (*a.frame().z(), *b.frame().z());
    if !(za == zb || za == -zb) || a.minor().mm() != b.minor().mm() {
        return false;
    }
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let o = [
        Expansion::difference(ob.x, oa.x),
        Expansion::difference(ob.y, oa.y),
        Expansion::difference(ob.z, oa.z),
    ];
    let z = [za.x, za.y, za.z].map(Expansion::of);
    let dot = |p: &[Expansion; 3], q: &[Expansion; 3]| {
        p[0].mul(&q[0]).add(&p[1].mul(&q[1])).add(&p[2].mul(&q[2]))
    };
    if dot(&o, &z).sign() != 0 {
        return false;
    }
    let (ra, rb) = (a.major().mm(), b.major().mm());
    let far = dot(&o, &o);
    [rb, -rb].into_iter().any(|rb| {
        let s = Expansion::difference(ra, rb);
        far.sub(&s.mul(&s)).sign() == 0
    })
}

impl<'s> Joint<'s> {
    /// The pair of `a` and `b`, whose places are rounded by `stored` ([`super::tube::stored`]),
    /// where it is this module's; its branches are held to `bar`.
    fn of(a: &'s Surface, b: &'s Surface, stored: f64, bar: f64) -> Option<Self> {
        let (Surface::Torus(ta), Surface::Torus(tb)) = (a, b) else {
            return None;
        };
        let eps = f64::EPSILON;
        let (big, small) = (ta.major().mm(), ta.minor().mm());
        let (wide, thick) = (tb.major().mm(), tb.minor().mm());
        // ring tori of one tube
        if !(small < big && thick < wide) || (thick - small).abs() > bar {
            return None;
        }
        let (aa, ab) = (Axes::of(ta), Axes::of(tb));
        let (za, zb) = (aa.z, ab.z);
        let o = ab.o - aa.o;
        // Square to the circle's plane, in which both axes and both centres lie: of the products
        // that give it, the one its factors' rounding turns least.
        let w = o / (big + wide);
        let ey = [za.cross(zb), za.cross(w), zb.cross(w)]
            .into_iter()
            .max_by(|p, q| p.length().total_cmp(&q.length()))?;
        let ey = (ey - za * ey.dot(za)).normalized()?.as_vec();
        // The second axis in the form's plane, and how far it leans out of it.
        let lean = zb.dot(ey).abs();
        let zb = (zb - ey * zb.dot(ey)).normalized()?.as_vec();
        // The rings' circles in that plane: the two, one of each, nearest each other.
        let (outa, outb) = (ey.cross(za), ey.cross(zb));
        let sides = [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]];
        let apart = |[p, q]: [f64; 2]| (o + outb * (q * wide) - outa * (p * big)).length();
        let [p, q] = sides
            .into_iter()
            .min_by(|x, y| apart(*x).total_cmp(&apart(*y)))?;
        let pass = apart([p, q]);
        // What the numbers may stand from the pair they were made to be: the places' rounding,
        // four units of each centre's reach from the circle (a unit vector's, its product's and
        // its sum's), and eight for the few operations here.
        let rounding = up(stored + 12.0 * eps * (big + wide + small + o.length()));
        let exact = exactly(ta, tb);
        let thicker = (thick - small).abs();
        if !exact && up(pass + thicker + lean * small) > rounding {
            return None;
        }
        let charge = if exact {
            0.0
        } else {
            up(pass + thicker + lean * (wide + small) + rounding)
        };
        if charge > 0.25 * bar {
            return None;
        }
        let ex = outa * p;
        // `ey` along `u`'s way: `ez = ex x ey` is the first axis or its opposite
        let ez = ex.cross(ey);
        // `R (b - a)` in `ex, ez`; `a = -ex / R`, `b = -q outb / wide`.
        let share = big / wide;
        let g = [1.0 - q * outb.dot(ex) * share, -(q * outb.dot(ez) * share)];
        let turn = fmath::hypot(g[0], g[1]);
        // each part to a few units of its terms, the directions' rounding (their factors' over the
        // product's length) in it
        let e_turn = up(16.0 * eps * (1.0 + share) + 2.0 * charge / wide * share);
        // One ring, or as good as: no curve to give.
        if turn <= 1024.0 * e_turn {
            return None;
        }
        let e_phi = up(2.0 * e_turn / turn + 4.0 * eps);
        let phi = fmath::atan2(g[1], g[0]);
        // the sign of `G` at the far side
        let ratio = big / small;
        let far = [
            1.0,
            -2.0 * turn * fmath::cos(phi),
            turn * turn * (1.0 - ratio * ratio),
        ];
        let at_far = far[0] + far[1] + far[2];
        let e_far = 64.0 * e_turn * (1.0 + turn) * (1.0 + ratio * ratio) * (1.0 + turn);
        if at_far.abs() <= e_far || !at_far.is_finite() {
            return None;
        }
        let bends = |big: f64, small: f64| (1.0 / small).max(1.0 / (big - small));
        Some(Self {
            c: aa.o + ex * big,
            a: aa,
            b: ab,
            ex,
            ey,
            ez,
            big,
            small,
            phi,
            turn,
            e_phi,
            e_turn,
            two: at_far > 0.0,
            charge,
            kappa: bends(big, small) + bends(wide, thick),
            d2: [ta.second_partials_most(), tb.second_partials_most()],
            bar,
            nodes: Vec::new(),
        })
    }

    /// `r / (R |g|)` and its rounding.
    fn lam(&self) -> (f64, f64) {
        let lam = self.small / self.turn;
        (
            lam,
            up(lam * (2.0 * self.e_turn / self.turn + 2.0 * f64::EPSILON)),
        )
    }

    /// The point at `t` on `way`: its place in `ex, ey, ez` and how far it may be from the form's.
    fn place_of(&self, t: f64, way: Way) -> ([f64; 3], f64) {
        let eps = f64::EPSILON;
        let (big, r) = (self.big, self.small);
        if way.s == 0.0 {
            let (sv, cv) = fmath::sin_cos(t);
            return ([r * cv, 0.0, r * sv], 4.0 * eps * r);
        }
        let (sp, cp) = fmath::sin_cos(self.phi);
        if way.s > 0.0 {
            let (lam, e_lam) = self.lam();
            let (s, c) = fmath::sin_cos(t - self.phi - FRAC_PI_2);
            let (cos_psi, sin_psi) = (s * s, c * (1.0 + s * s).sqrt());
            let cv = cos_psi * cp - sin_psi * sp;
            let sv = sin_psi * cp + cos_psi * sp;
            let f = big + r * cv - lam * s * s;
            let y = 2.0 * s * (lam * f.max(0.0)).sqrt();
            // `th` to its rounding over the loop's speed there, `phi`'s own turn of `v`, `lam`'s
            // rounding, and a few units of each term
            let e_t = up(self.e_phi + 4.0 * eps * (t.abs() + PI));
            let half = (lam / f).sqrt();
            let speed = (1.5 * r + 2.0 * lam) * (1.0 + half) + 2.0 * (lam * f).sqrt();
            let e = e_t * speed
                + e_lam * (2.0 + 1.0 / half + half)
                + 8.0 * eps * (r + lam + y.abs() + half * big);
            return ([r * cv - 2.0 * lam * s * s, y, r * sv], up(e));
        }
        let (su, cu) = fmath::sin_cos(t);
        let half = 0.5 * (1.0 - cu);
        let m = self.turn * half;
        let e = [cp - m, sp];
        let ratio = big / r;
        let g = 1.0 - 2.0 * m * cp + m * m * (1.0 - ratio * ratio);
        let root = g.max(0.0).sqrt() * way.sigma;
        let hh = e[0] * e[0] + e[1] * e[1];
        let along = m * ratio;
        let cv = (e[0] * along - e[1] * root) / hh;
        let sv = (e[1] * along + e[0] * root) / hh;
        let rho = big + r * cv;
        // `m`'s and `phi`'s rounding through `G`'s root and the quotient, whose size is one
        let e_in = up(self.e_phi + self.e_turn + 8.0 * eps * (1.0 + m));
        let e_g = 4.0 * e_in * (1.0 + m) * (1.0 + ratio * ratio);
        let e_n = (e_g / root.abs() + 4.0 * e_in * (1.0 + ratio) * (1.0 + m)) / hh.sqrt();
        let off = 4.0 * r * e_n + 8.0 * eps * (big + r) * (1.0 + t.abs());
        ([r * cv - 2.0 * rho * half, rho * su, r * sv], up(off))
    }

    fn point(&self, t: f64, way: Way) -> Pt {
        let ([x, y, z], off) = self.place_of(t, way);
        let p = self.c + self.ex * x + self.ey * y + self.ez * z;
        let reach = [p.x, p.y, p.z, self.a.o.x, self.a.o.y, self.a.o.z]
            .iter()
            .fold(self.big + self.small, |m, q| m.max(q.abs()));
        let round = 16.0 * f64::EPSILON * reach;
        let res = up(self.a.distance(&p).max(self.b.distance(&p)) + 4.0 * round);
        Pt {
            t,
            way,
            w: y,
            p,
            st: self.a.steps(&p),
            sk: self.b.steps(&p),
            res,
            off: x,
            fe: up(off + round),
        }
    }

    /// A bound on `|p''|` in the walk's parameter along `way` from `t0` to `t1` (module docs,
    /// "Bounds"); infinite where a root's argument may reach zero.
    fn curvature(&self, way: Way, t0: f64, t1: f64) -> f64 {
        if way.s == 0.0 {
            return up(self.small);
        }
        let jets = if way.s > 0.0 {
            self.loop_jets(t0.min(t1), t0.max(t1))
        } else {
            self.round_jets(way.sigma, t0.min(t1), t0.max(t1))
        };
        jets.map_or(f64::INFINITY, |j| {
            let [x, y, z] = j.map(|j| j.0[2].mag());
            let most = up(fmath::hypot(fmath::hypot(x, y), z) * (1.0 + 4.0 * f64::EPSILON));
            if most.is_finite() {
                most
            } else {
                f64::INFINITY
            }
        })
    }

    /// `x, y, z` of the one loop over its angle from `lo` to `hi`.
    fn loop_jets(&self, lo: f64, hi: f64) -> Option<[Jet; 3]> {
        let f = Ivl::from;
        let (lam, e_lam) = self.lam();
        let lam = about(lam, e_lam);
        let (sp, cp) = about(self.phi, self.e_phi).sin_cos();
        let base = Ivl::from(self.phi) + Ivl::from(FRAC_PI_2);
        let (s, c) = (Ivl::new(lo, hi) - base).sin_cos();
        let (r, big) = (f(self.small), f(self.big));
        let sin = Jet([s, c, -s]);
        let cos = Jet([c, -s, -c]);
        let ss = sin.times(sin);
        let sin_psi = cos.times(Jet::constant(f(1.0)).plus(ss).root()?);
        let cv = ss.scaled(cp).plus(sin_psi.scaled(-sp));
        let sv = sin_psi.scaled(cp).plus(ss.scaled(sp));
        let x = cv.scaled(r);
        let inner = Jet::constant(big).plus(x).plus(ss.scaled(-lam)).scaled(lam);
        Some([
            x.plus(ss.scaled(-(f(2.0) * lam))),
            sin.times(inner.root()?).scaled(f(2.0)),
            sv.scaled(r),
        ])
    }

    /// `x, y, z` of the loop round the ring on the side `sigma` over `u` from `lo` to `hi`.
    fn round_jets(&self, sigma: f64, lo: f64, hi: f64) -> Option<[Jet; 3]> {
        let f = Ivl::from;
        let (sp, cp) = about(self.phi, self.e_phi).sin_cos();
        let (s, c) = Ivl::new(lo, hi).sin_cos();
        let (r, big) = (f(self.small), f(self.big));
        let ratio = big / r;
        let (sin, cos) = (Jet([s, c, -s]), Jet([c, -s, -c]));
        let turn = about(self.turn, self.e_turn);
        let one = Jet::constant(f(1.0));
        let m = one.plus(cos.scaled(f(-1.0))).scaled(turn * f(0.5));
        let mm = m.times(m);
        let g = one
            .plus(m.scaled(-(f(2.0) * cp)))
            .plus(mm.scaled(f(1.0) - ratio * ratio));
        let root = g.root()?.scaled(f(sigma));
        let e = [Jet::constant(cp).plus(m.scaled(f(-1.0))), Jet::constant(sp)];
        let hh = one.plus(m.scaled(-(f(2.0) * cp))).plus(mm).inverse()?;
        let along = m.scaled(ratio);
        let less = e[1].times(root).scaled(f(-1.0));
        let cv = e[0].times(along).plus(less).times(hh);
        let sv = e[1].times(along).plus(e[0].times(root)).times(hh);
        let rho = Jet::constant(big).plus(cv.scaled(r));
        Some([rho.times(cos), rho.times(sin), sv.scaled(r)])
    }

    /// The sine of the angle between the rings' normals at `p`.
    fn sine(&self, p: &Pt) -> f64 {
        let (na, nb) = (self.a.normal(&p.p), self.b.normal(&p.p));
        let (la, lb) = (na.length(), nb.length());
        if la == 0.0 || lb == 0.0 {
            return 0.0;
        }
        (na.cross(nb).length() / (la * lb)).min(1.0)
    }
}

impl Walk for Joint<'_> {
    fn at(&self, t: f64, way: Way) -> Pt {
        self.point(t, way)
    }

    // a node's way is the circle's: the piece's is the other end's
    fn way(&self, a: &Pt, b: &Pt) -> Way {
        if a.way.s == 0.0 { b.way } else { a.way }
    }

    // a node's own angle is the tube's, which the one loop's is there too; a loop round the ring
    // leaves it at `u = 0`
    fn place(&self, a: &Pt, b: &Pt) -> f64 {
        if a.way.s == 0.0 && b.way.s < 0.0 {
            0.0
        } else {
            a.t
        }
    }

    fn uvs(&self, a: &Pt) -> [Point2; 2] {
        [
            self.a.torus.from_step(Point2::new(a.st[0], a.st[1])),
            self.b.torus.from_step(Point2::new(a.sk[0], a.sk[1])),
        ]
    }

    fn periods(&self) -> [[f64; 2]; 2] {
        [[1.0, 1.0], [1.0, 1.0]]
    }

    fn span(&self, a: &Pt, b: &Pt) -> Bounds {
        let on = zip3(
            self.uvs(a),
            self.uvs(b),
            zip2(self.periods(), self.d2, |q, d| (q, d)),
            |x, y, (q, [muu, muv, mvv])| {
                let (du, dv) = (wrap(y.x - x.x, q[0]).abs(), wrap(y.y - x.y, q[1]).abs());
                let bend = up(muu * du * du + 2.0 * muv * du * dv + mvv * dv * dv);
                up(0.125 * bend + a.res.max(b.res))
            },
        );
        let near = on[0].max(on[1]);
        let mut to = f64::INFINITY;
        // a chord by a node stays within its ends' reach of it
        for n in &self.nodes {
            let r = (a.p - n.p).length().max((b.p - n.p).length());
            to = to.min(up(near + r + n.fe));
        }
        let from = self.place(a, b);
        let dt = wrap(self.place(b, a) - from, TAU);
        let bend = self.curvature(self.way(a, b), from, from + dt);
        if bend.is_finite() {
            to = to.min(up(near + 0.125 * bend * dt * dt + a.fe.max(b.fe)));
        }
        // Of a pair read as the form's, a crossing of the two as stored stands within `2 d / m` of
        // the form's curve, `d` the charge and `m` the least sine about it (`tube`'s docs,
        // "Crossings of a pair so read").
        let cross = if self.told() {
            to
        } else {
            let (s0, d) = (self.sine(a).min(self.sine(b)), self.charge);
            let len = (b.p - a.p).length();
            let m = s0 - self.kappa * (len + to + 4.0 * d / s0);
            if s0 > 0.0 && m >= 0.5 * s0 {
                up(to + 2.0 * d / m)
            } else {
                f64::INFINITY
            }
        };
        Bounds { on, to, cross }
    }

    // By the curve's own second derivative (module docs, "Bounds"). The shared circle is one tube
    // circle of each ring, gone round one way: a rod that starts there has it along a side of its
    // window, which hides none of it.
    fn course(&self, a: &Pt, b: &Pt, _: bool) -> Course {
        let way = self.way(a, b);
        let from = self.place(a, b);
        let dt = wrap(self.place(b, a) - from, TAU);
        let bend = self.curvature(way, from, from + dt);
        let touch = way.s == 0.0;
        Course {
            off: up(0.125 * bend * dt * dt + a.fe.max(b.fe)),
            long: f64::INFINITY,
            still: [[touch, false]; 2],
            steady: [[false, touch]; 2],
            ends: f64::INFINITY,
        }
    }

    fn bar(&self) -> f64 {
        self.bar
    }

    fn normals(&self, p: &Pt) -> [Vec3; 2] {
        [self.a.normal(&p.p), self.b.normal(&p.p)]
    }

    fn told(&self) -> bool {
        self.charge == 0.0
    }

    fn read_across(&self) -> f64 {
        self.charge
    }

    fn base(&self) -> f64 {
        0.0
    }

    fn swapped(&self) -> bool {
        false
    }

    // the rings touch along the circle and cross along the rest
    fn contact(&self, vs: &[RunPt]) -> bool {
        vs.iter().all(|v| v.pt.way.s == 0.0)
    }
}

/// Whether the pair is this module's: two ring tori that share a tube circle to their numbers'
/// rounding (module docs). Decided from the surfaces alone.
pub(super) fn tangent(a: &Surface, b: &Surface, stored: f64, bar: f64) -> bool {
    Joint::of(a, b, stored, bar).is_some()
}

/// Where two ring tori that share a tube circle meet within the extents (module docs); `None` for
/// any other pair, or where a span cannot meet `bar` (the general method answers then).
pub(super) fn closed(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    stored: f64,
    bar: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let Some(mut pair) = Joint::of(a, b, stored, bar) else {
        return Ok(None);
    };
    let phi = pair.phi;
    let nodes = vec![
        pair.point(phi + FRAC_PI_2, CIRCLE),
        pair.point(phi - FRAC_PI_2, CIRCLE),
    ];
    pair.nodes.clone_from(&nodes);
    let piece = |way: Way, d0: f64, d1: f64, ends: [usize; 2]| {
        let seg = Seg {
            side: 1.0,
            way,
            d0,
            d1,
        };
        (vec![seg], Some(ends))
    };
    let (up_at, down_at) = (phi + FRAC_PI_2, phi + FRAC_PI_2 + PI);
    let mut cuts = vec![
        piece(CIRCLE, phi - FRAC_PI_2, up_at, [1, 0]),
        piece(CIRCLE, up_at, down_at, [0, 1]),
    ];
    if pair.two {
        cuts.push(piece(round(1.0), 0.0, TAU, [0, 0]));
        cuts.push(piece(round(-1.0), 0.0, TAU, [1, 1]));
    } else {
        cuts.push(piece(LOOP, up_at, down_at, [0, 1]));
        cuts.push(piece(LOOP, down_at, up_at + TAU, [1, 0]));
    }
    traced(&pair, cuts, &nodes, &[], [ae, be], [a, b], budget, stop)
}
