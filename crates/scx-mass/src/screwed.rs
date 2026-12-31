// Written for solidcorex. Apache-2.0.
//! The faces a screw sweeps, enclosed by their definition along their trims alone (#3096).
//!
//! The enclosure (`enclose`) reads a procedural face by its net and widens what it finds by how
//! far the net may be from the definition ([`crate::enclose`]'s pad). A coil's net lies some
//! millionths off, which over the whole wall is thousandths of a cubic millimetre: a width
//! under that was never reached, and the cells were split to their cap. The definition itself
//! needs no net. A screw about `o` along `k`, `l` the rise a radian, carries the generator's
//! point `P(v)` to
//!
//! `S = o + k (h + l theta) + cos(theta) r + sin(theta) q`,
//! `w = P - o`, `h = k . w`, `r = w - k h`, `q = k x w`,
//!
//! so the flux's integrand `(S_a - c) (S_theta x S_v)_a` along any axis `a` is a polynomial in
//! `theta`, `cos theta` and `sin theta` with coefficients in `v`, and its integral over `theta`
//! is a closed form `G(theta, v)`. By Green's theorem the face's flux is `G dv` taken along its
//! trims: one integral in one variable, however many turns the wall makes. A trim along the
//! helix (`v` constant) adds nothing, and a wall between two sections costs the two sections.
//!
//! - **What is enclosed.** The surface with the stored origin, axis, pitch and generator taken
//!   as exact numbers, in [`Ivl`]: `k` a rounding off unit is part of it, not an error.
//! - **A cell.** Degree [`ORDER`]` - 1` at its middle and the Lagrange remainder over the cell.
//!   A cell that reaches over a line where a formula changes (a station, a break of the
//!   generator, by a rounding at the ends of its columns) is read without its two ends, `2^-36`
//!   of it each or a little more, and those by the integrand's range over every formula they meet.
//! - **The gaps** are closed as `enclose` closes them: a ruled strip from each trim's image to
//!   its edge's curve, and a cap at each corner. The strip's flux is an integral along `t` too.
//! - **Two walls on one edge.** A profile's corner is carried along one helix by both walls
//!   beside it, and a round wire's seam by the one wall on its two sides. Their strips to that
//!   edge are then run opposite ways between the same two curves, to the rounding of the
//!   corner: they cancel, and [`cancelled`] bounds what is left without a look along the edge.
//!
//! Left to the net and its pad: a screw with a radial law, a generator that is a fit of its
//! section, a loop that winds round `v` or runs through a pole, a trim whose ends do not meet
//! in `uv`, and a face whose cells do not settle.

use core::f64::consts::{FRAC_PI_4, TAU};
use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, Entity, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_surface::{Definition, Lines, Motion, Procedural, Surface, Sweep};

use crate::error::MassError;
use crate::face::fail;
use crate::flux::Flux;
use crate::kronrod::Meter;
use crate::patch::{coeffs2, coeffs3};

/// The degree of a wall cell's remainder: even, so that `(t - m)^n` keeps one sign.
const ORDER: usize = 8;
/// The degree of a strip cell's remainder, even too: its integrand is a gap wide.
const STRIP: usize = 4;
/// The coefficients a series holds: a cell's integrand has a derivative in it.
const LEN: usize = ORDER + 2;
/// The part of a cell its ends are read apart over, where it reaches over a line, and the least
/// part of the parameter there: a crossing is found to its rounding, however short the cell.
const SLIVER: f64 = 1.0 / (1_u64 << 36) as f64;
const LEAST_SLIVER: f64 = 1.0 / (1_u64 << 42) as f64;
/// The formulas an end may meet, each way, before the cell is split instead.
const MOST_FORMULAS: usize = 4;
/// The splits a cell may take, and those a trim may: so many, or so many a column.
const MAX_DEPTH: u32 = 48;
const MAX_SPLITS: usize = 1 << 14;
/// A column at its rounding is split some sixteen times before it is told: many more than that.
const MOST_A_COLUMN: usize = 64;
/// Splits in a row that leave more than [`STUCK`] of a cell's width: the rounding is reached.
const MAX_STALLS: u32 = 3;
const STUCK: f64 = 0.35;
/// How far apart in `uv` two uses of a loop may end and start.
const JOIN: f64 = 1e-6;
/// The steps a crossing of a line is halved by.
const HALVINGS: u32 = 60;

fn i(x: f64) -> Ivl {
    Ivl::from(x)
}

/// A truncated Taylor series in `t`, over a point or a box, to degree `n`.
#[derive(Clone, Copy)]
struct Line {
    c: [Ivl; LEN],
    n: usize,
}

impl Line {
    /// The series of `coeffs`, zero past them.
    fn new(coeffs: impl IntoIterator<Item = Ivl>, n: usize) -> Self {
        let mut c = [i(0.0); LEN];
        for (slot, x) in c.iter_mut().zip(coeffs).take(n + 1) {
            *slot = x;
        }
        Self { c, n }
    }

    fn constant(x: Ivl, n: usize) -> Self {
        Self::new([x], n)
    }

    fn at(&self, k: usize) -> Ivl {
        self.c.get(k).copied().unwrap_or_else(|| i(0.0))
    }

    fn scale(self, x: Ivl) -> Self {
        Self::new((0..=self.n).map(|k| self.at(k) * x), self.n)
    }

    fn half(self) -> Self {
        self.scale(i(0.5))
    }

    /// The derivative, a degree less.
    fn deriv(&self) -> Self {
        let n = self.n.saturating_sub(1);
        Self::new((1..=self.n).map(|k| self.at(k) * i(k as f64)), n)
    }

    /// `f` of this series, `f` its Taylor coefficients at (over) this one's constant term.
    fn through(&self, f: &[Ivl]) -> Self {
        let get = |k: usize| f.get(k).copied().unwrap_or(Ivl::whole());
        if (1..=self.n).all(|k| self.at(k) == i(0.0)) {
            return Self::constant(get(0), self.n);
        }
        let mut step = *self;
        if let Some(x) = step.c.first_mut() {
            *x = i(0.0);
        }
        let mut out = Self::constant(get(self.n), self.n);
        for k in (0..self.n).rev() {
            out = out * step;
            if let Some(x) = out.c.first_mut() {
                *x = *x + get(k);
            }
        }
        out
    }
}

impl core::ops::Add for Line {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let n = self.n.min(b.n);
        Self::new((0..=n).map(|k| self.at(k) + b.at(k)), n)
    }
}

impl core::ops::Sub for Line {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        let n = self.n.min(b.n);
        Self::new((0..=n).map(|k| self.at(k) - b.at(k)), n)
    }
}

impl core::ops::Mul for Line {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let n = self.n.min(b.n);
        let zero = i(0.0);
        let sum = |k: usize| {
            (0..=k).fold(zero, |s, j| {
                let (x, y) = (self.at(j), b.at(k - j));
                if x == zero || y == zero { s } else { s + x * y }
            })
        };
        Self::new((0..=n).map(sum), n)
    }
}

type Three = [Line; 3];

/// `(a x b)` along the field's axis, the last of the turned frame.
fn cross(a: &Three, b: &Three) -> Line {
    a[0] * b[1] - a[1] * b[0]
}

/// One wall's definition, its vectors in the field's turned frame.
struct Wall<'a> {
    sweep: &'a Sweep,
    /// The stations and the generator's breaks.
    lines: [Lines<'a>; 2],
    /// The axis' point and direction as stored, turned, and the rise a radian.
    o: [Ivl; 3],
    k: [Ivl; 3],
    rise: Ivl,
    flux: Flux,
}

/// A trim's `(u, v)` through the screw: what the point and the flux are read from.
struct Placed {
    h: Line,
    r: Three,
    q: Three,
    cos: Line,
    sin: Line,
    theta: Line,
}

impl<'a> Wall<'a> {
    /// The wall of a procedural surface that is a screw's sweep with no radial law, of a
    /// generator that is no fit; `None` for any other.
    fn of(p: &'a Procedural, flux: Flux) -> Option<Self> {
        let Definition::Sweep(sweep) = p.definition() else {
            return None;
        };
        let Motion::Screw(s) = sweep.motion() else {
            return None;
        };
        if s.law().is_some() || sweep.section_bound().is_some() {
            return None;
        }
        let (o, k) = (s.origin(), s.axis());
        Some(Self {
            sweep,
            lines: p.pieces()?,
            o: flux.turn([o.x, o.y, o.z]).map(i),
            k: flux.turn([k.x, k.y, k.z]).map(i),
            rise: i(s.pitch()) / Ivl::new(TAU, TAU.next_up()),
            flux,
        })
    }

    /// The formula along `dir` that holds all of `x`, where one does.
    fn formula(&self, dir: usize, x: Ivl) -> Option<(f64, f64)> {
        let lines = self.lines.get(dir)?;
        let at = lines.piece(x.lo, Approach::Above)?;
        let (lo, hi) = (lines.get(at)?, lines.get(at + 1)?);
        (lo <= x.lo && x.hi <= hi).then_some((lo, hi))
    }

    /// Every formula along `dir` that `x` meets; `None` for more than [`MOST_FORMULAS`].
    fn formulas(&self, dir: usize, x: Ivl) -> Option<Vec<(f64, f64)>> {
        let lines = self.lines.get(dir)?;
        let first = lines.piece(x.lo, Approach::Below)?;
        let mut out = Vec::new();
        for at in first.. {
            let (Some(lo), Some(hi)) = (lines.get(at), lines.get(at + 1)) else {
                // Past the last line that is told.
                return None;
            };
            if lo < hi {
                if out.len() == MOST_FORMULAS {
                    return None;
                }
                out.push((lo, hi));
            }
            if x.hi < hi {
                break;
            }
        }
        Some(out)
    }

    /// The trim `(u, v)` placed, by the formulas `on`.
    fn place(&self, u: &Line, v: &Line, on: [(f64, f64); 2]) -> Option<Placed> {
        let n = u.n;
        let turn = self.sweep.turn_over_piece(on[0], u.at(0), n)?;
        let pt = self
            .sweep
            .generator_over_piece::<LEN, { LEN - 1 }>(on[1], v.at(0))?;
        let along = |f: fn(&(Ivl, Ivl)) -> Ivl| turn.cos_sin.iter().map(f).collect::<Vec<_>>();
        let turned: Vec<[Ivl; 3]> = pt.iter().map(|p| self.flux.turn([p.x, p.y, p.z])).collect();
        let coord = |a: usize| -> Vec<Ivl> {
            let get = |p: &[Ivl; 3]| p.get(a).copied().unwrap_or(Ivl::whole());
            turned.iter().map(get).collect()
        };
        let from = |a: usize, o: Ivl| v.through(&coord(a)) - Line::constant(o, n);
        let w = [from(0, self.o[0]), from(1, self.o[1]), from(2, self.o[2])];
        let k = self.k;
        let h = w[0].scale(k[0]) + w[1].scale(k[1]) + w[2].scale(k[2]);
        // The turned frame is a rotation of the world's: cross products keep their sign.
        let r = [
            w[0] - h.scale(k[0]),
            w[1] - h.scale(k[1]),
            w[2] - h.scale(k[2]),
        ];
        let q = [
            w[2].scale(k[1]) - w[1].scale(k[2]),
            w[0].scale(k[2]) - w[2].scale(k[0]),
            w[1].scale(k[0]) - w[0].scale(k[1]),
        ];
        Some(Placed {
            h,
            r,
            q,
            cos: u.through(&along(|x| x.0)),
            sin: u.through(&along(|x| x.1)),
            theta: u.through(&turn.theta),
        })
    }

    /// `S` along the trim.
    fn point(&self, p: &Placed) -> Three {
        let up = p.h + p.theta.scale(self.rise);
        let at = |a: usize, o: Ivl, k: Ivl| {
            let (r, q) = (p.r.get(a), p.q.get(a));
            let turned = match (r, q) {
                (Some(r), Some(q)) => p.cos * *r + p.sin * *q,
                _ => Line::constant(Ivl::whole(), up.n),
            };
            turned + up.scale(k) + Line::constant(o, up.n)
        };
        [
            at(0, self.o[0], self.k[0]),
            at(1, self.o[1], self.k[1]),
            at(2, self.o[2], self.k[2]),
        ]
    }

    /// `G(theta(t), v(t)) v'(t)` along the trim (module docs). The generator's derivatives
    /// come into `G` once each, so they are taken along the trim, `v'` in them.
    fn flux_along(&self, p: &Placed) -> Line {
        let n = p.h.n;
        let k = self.k.map(|x| Line::constant(x, n));
        let (dh, dr, dq) = (
            p.h.deriv(),
            [p.r[0].deriv(), p.r[1].deriv(), p.r[2].deriv()],
            [p.q[0].deriv(), p.q[1].deriv(), p.q[2].deriv()],
        );
        // (S_theta x S_v) along the axis: `a c + b s + cc c^2 + ss s^2 + sc s c`.
        let a = cross(&k, &dr).scale(self.rise) + dh * cross(&p.q, &k);
        let b = cross(&k, &dq).scale(self.rise) - dh * cross(&p.r, &k);
        let cc = cross(&p.q, &dr);
        let ss = cross(&dq, &p.r);
        let sc = cross(&p.q, &dq) - cross(&p.r, &dr);
        // In multiples of the angle: `j0 + a c + b s + c2 cos 2 theta + s2 sin 2 theta`.
        let (j0, c2, s2) = ((cc + ss).half(), (cc - ss).half(), sc.half());
        // S along the axis from the field's zero: `e0 + e1 theta + f c + g s`.
        let e0 = p.h.scale(self.k[2]) + Line::constant(self.o[2] - i(self.flux.at), n);
        let e1 = self.rise * self.k[2];
        let (f, g) = (p.r[2], p.q[2]);
        // The product without `e1 theta`, by harmonics.
        let h0 = e0 * j0 + (f * a + g * b).half();
        let hc = [
            e0 * a + f * j0 + (f * c2 + g * s2).half(),
            e0 * c2 + (f * a - g * b).half(),
            (f * c2 - g * s2).half(),
        ];
        let hs = [
            e0 * b + g * j0 + (f * s2 - g * c2).half(),
            e0 * s2 + (f * b + g * a).half(),
            (f * s2 + g * c2).half(),
        ];
        let (c, s, th) = (p.cos, p.sin, p.theta);
        let (cos2, sin2) = (c * c - s * s, (s * c).scale(i(2.0)));
        let (cos3, sin3) = (cos2 * c - sin2 * s, sin2 * c + cos2 * s);
        // Each integrated over the angle.
        let mut out = h0 * th;
        for (m, (((x, y), cos), sin)) in hc
            .into_iter()
            .zip(hs)
            .zip([c, cos2, cos3])
            .zip([s, sin2, sin3])
            .enumerate()
        {
            out = out + (x * sin - y * cos).scale(i(1.0) / i((m + 1) as f64));
        }
        let quarter = i(0.25);
        let leaning = j0 * (th * th).half()
            + a * (th * s + c)
            + b * (s - th * c)
            + c2 * ((th * sin2).half() + cos2.scale(quarter))
            + s2 * (sin2.scale(quarter) - (th * cos2).half());
        out + leaning.scale(e1)
    }
}

/// A use of an edge by a wall.
struct Use<'a> {
    pcurve: &'a Curve2,
    /// The edge's curve; `None` for a point.
    curve: Option<&'a Curve>,
    edge: EdgeId,
    /// Two opposite corners of the edge's box.
    edge_box: [Point3; 2],
    lo: f64,
    hi: f64,
    /// `1` where the loop runs the pcurve forward, else `-1`.
    sign: f64,
    ends: [Point3; 2],
    /// The values `u` and `v` are held at, where they are.
    held: [Option<f64>; 2],
}

impl Use<'_> {
    fn uv(&self, t: Ivl, n: usize) -> [Line; 2] {
        let c = coeffs2(self.pcurve, t, n);
        let along = |k: usize| match self.held.get(k).copied().flatten() {
            Some(x) => Line::constant(i(x), n),
            None => Line::new(
                c.iter().map(|x| x.get(k).copied().unwrap_or(Ivl::whole())),
                n,
            ),
        };
        [along(0), along(1)]
    }

    /// The edge's curve in the turned frame.
    fn target(&self, flux: Flux, t: Ivl, n: usize) -> Three {
        let c: Vec<[Ivl; 3]> = if let Some(c) = self.curve {
            coeffs3(c, t, n)
        } else {
            let p = self.ends[0];
            vec![[i(p.x), i(p.y), i(p.z)]]
        };
        let c: Vec<[Ivl; 3]> = c.into_iter().map(|x| flux.turn(x)).collect();
        [0, 1, 2].map(|a| {
            let get = |x: &[Ivl; 3]| x.get(a).copied().unwrap_or(Ivl::whole());
            Line::new(c.iter().map(get), n)
        })
    }

    /// The parameters the loop enters and leaves by.
    fn in_out(&self) -> [f64; 2] {
        if self.sign < 0.0 {
            [self.hi, self.lo]
        } else {
            [self.lo, self.hi]
        }
    }
}

/// What a pcurve's coordinates are held at: read off its control points.
fn held(c: &Curve2) -> [Option<f64>; 2] {
    match c {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            [(d.x == 0.0).then_some(o.x), (d.y == 0.0).then_some(o.y)]
        }
        // Homogeneous points divided are rounded: a weighted one's say nothing.
        Curve2::Nurbs(n) if n.weights().is_none() => {
            let Some(first) = n.points().first() else {
                return [None; 2];
            };
            [0, 1].map(|k| {
                let x = first.get(k).copied()?;
                (n.points().iter())
                    .all(|p| p.get(k) == Some(&x))
                    .then_some(x)
            })
        }
        _ => [None; 2],
    }
}

/// The breaks of a spline strictly inside `(lo, hi)`, put into `out`.
fn breaks_into(k: &KnotVector, (lo, hi): (f64, f64), out: &mut Vec<f64>) {
    out.extend(k.breakpoints().map(|x| x.0).filter(|&t| lo < t && t < hi));
}

fn sorted(mut x: Vec<f64>) -> Vec<f64> {
    x.sort_by(f64::total_cmp);
    x.dedup();
    x
}

/// A value and what it is read from, for the stop and the budget.
struct Reader<'m, 'b> {
    meter: &'m mut Meter<'b>,
    at: Entity,
}

impl Reader<'_, '_> {
    fn pay(&mut self, work: u64) -> Result<(), MassError> {
        self.meter.charge(work).map_err(|f| fail(self.at, f))
    }

    /// `cell`'s sum over the columns between `ends`, each split until it has its share of
    /// `width` by its length, or no split narrows it. `None` where that takes too many cells or
    /// a cell stays without bounds.
    fn integrate(
        &mut self,
        ends: &[f64],
        width: f64,
        work: u64,
        cell: impl Fn(f64, f64) -> Read,
    ) -> Result<Option<Ivl>, MassError> {
        let (Some(&lo), Some(&hi)) = (ends.first(), ends.last()) else {
            return Ok(Some(i(0.0)));
        };
        let share = width / (hi - lo);
        let mut sum = i(0.0);
        let most = MAX_SPLITS.max(MOST_A_COLUMN * ends.len());
        let mut splits = 0_usize;
        // What is left of a column, the next part last: its ends, the width of the cell it was
        // split from, the splits, and those in a row that did little.
        let mut open: Vec<(f64, f64, f64, u32, u32)> = Vec::new();
        for (a, b) in ends.iter().zip(ends.iter().skip(1)) {
            open.push((*a, *b, f64::INFINITY, 0, 0));
            while let Some((a, b, from, depth, stalls)) = open.pop() {
                self.pay(work)?;
                let Read { value: x, smooth } = cell(a, b);
                let w = x.hi - x.lo;
                // A cell read by its range narrows by its length alone: that is no sign of rounding.
                let stalls = if smooth && w > STUCK * from {
                    stalls + 1
                } else {
                    0
                };
                let m = a + (b - a) / 2.0;
                let last = depth >= MAX_DEPTH || !(a < m && m < b) || stalls >= MAX_STALLS;
                if x.is_finite() && (w <= share * (b - a) || last) {
                    sum = sum + x;
                    continue;
                }
                splits += 1;
                if last || splits > most {
                    return Ok(None);
                }
                open.push((m, b, w, depth + 1, stalls));
                open.push((a, m, w, depth + 1, stalls));
            }
        }
        Ok(Some(sum))
    }
}

/// A cell's integral, and whether it was read by its series (all but slivers of it).
struct Read {
    value: Ivl,
    smooth: bool,
}

/// The integral over `[t0, t1]` of `f`, its Taylor series over a range of `t` to a degree
/// (`None` where no one formula holds the range), with a remainder of the even degree `n`; else
/// by `range`, a bound of its values.
fn cell(
    n: usize,
    (t0, t1): (f64, f64),
    f: impl Fn(Ivl, usize) -> Option<Line>,
    range: impl Fn(Ivl) -> Ivl,
) -> Read {
    let smooth = |t0: f64, t1: f64| -> Option<Ivl> {
        let over = f(Ivl::new(t0, t1), n)?;
        let m = t0 + (t1 - t0) / 2.0;
        let mid = f(i(m), n - 1)?;
        let (a, b) = (i(t0) - i(m), i(t1) - i(m));
        let (mut pa, mut pb, mut sum) = (a, b, i(0.0));
        for k in 0..=n {
            let c = if k < n { mid.at(k) } else { over.at(n) };
            sum = sum + c * ((pb - pa) / i((k + 1) as f64));
            (pa, pb) = (pa * a, pb * b);
        }
        Some(sum)
    };
    let by_series = |value: Ivl| Read {
        value,
        smooth: true,
    };
    if let Some(x) = smooth(t0, t1) {
        return by_series(x);
    }
    let by_range = |a: f64, b: f64| range(Ivl::new(a, b)) * (i(b) - i(a));
    let cut = ((t1 - t0) * SLIVER).max(t0.abs().max(t1.abs()) * LEAST_SLIVER);
    let (a, b) = (t0 + cut, t1 - cut);
    if t0 < a
        && a < b
        && b < t1
        && let Some(x) = smooth(a, b)
    {
        return by_series(x + by_range(t0, a) + by_range(b, t1));
    }
    Read {
        value: by_range(t0, t1),
        smooth: false,
    }
}

impl Wall<'_> {
    /// `read` of the trim over `t` by every formula it meets there, hulled.
    fn hulled(&self, uv: &[Line; 2], read: impl Fn(&Placed) -> Ivl) -> Ivl {
        let [u, v] = uv;
        let (Some(us), Some(vs)) = (self.formulas(0, u.at(0)), self.formulas(1, v.at(0))) else {
            return Ivl::whole();
        };
        let mut out: Option<Ivl> = None;
        for &a in &us {
            for &b in &vs {
                let x = self.place(u, v, [a, b]).map_or(Ivl::whole(), |p| read(&p));
                out = Some(out.map_or(x, |o| o.hull(x)));
            }
        }
        out.unwrap_or(Ivl::whole())
    }

    /// The trim over `t` by the one formula that holds it.
    fn smooth(&self, uv: &[Line; 2]) -> Option<Placed> {
        let [u, v] = uv;
        self.place(u, v, [self.formula(0, u.at(0))?, self.formula(1, v.at(0))?])
    }

    /// The use's columns: the breaks of its pcurve and, for a strip, of its edge, and where it
    /// crosses the wall's lines, as found (a cell that still reaches over one is read apart).
    fn columns(
        &self,
        u: &Use<'_>,
        strip: bool,
        r: &mut Reader<'_, '_>,
    ) -> Result<Vec<f64>, MassError> {
        let span = (u.lo, u.hi);
        let mut ends = vec![u.lo, u.hi];
        if let Curve2::Nurbs(n) = u.pcurve {
            r.pay(n.knots().len() as u64 / 16)?;
            breaks_into(n.knot_vector(), span, &mut ends);
        }
        if let (true, Some(Curve::Nurbs(n))) = (strip, u.curve) {
            r.pay(n.knots().len() as u64 / 16)?;
            breaks_into(n.knot_vector(), span, &mut ends);
        }
        let ends = sorted(ends);
        let mut out = ends.clone();
        for (k, lines) in self.lines.iter().enumerate() {
            if u.held.get(k).copied().flatten().is_some() {
                continue;
            }
            let at = |t: f64| {
                let p = u.pcurve.point(t);
                if k == 0 { p.x } else { p.y }
            };
            for (&a, &b) in ends.iter().zip(ends.iter().skip(1)) {
                r.pay(1)?;
                let (x, y) = (at(a), at(b));
                for &line in lines.between(x.min(y), x.max(y)) {
                    r.pay(u64::from(HALVINGS) / 16 + 1)?;
                    let (mut lo, mut hi) = (a, b);
                    for _ in 0..HALVINGS {
                        let m = lo + (hi - lo) / 2.0;
                        if !(lo < m && m < hi) {
                            break;
                        }
                        if (at(m) < line) == (x < line) {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    out.push(hi);
                }
            }
        }
        Ok(sorted(out))
    }

    /// The use's own part of the face's flux, before its sign and weight.
    fn trim(
        &self,
        u: &Use<'_>,
        width: f64,
        r: &mut Reader<'_, '_>,
    ) -> Result<Option<Ivl>, MassError> {
        // `dv = 0` along it.
        if u.held[1].is_some() {
            return Ok(Some(i(0.0)));
        }
        let ends = self.columns(u, false, r)?;
        r.integrate(&ends, width, 20 * LEN as u64, |t0, t1| {
            cell(
                ORDER,
                (t0, t1),
                |t, n| Some(self.flux_along(&self.smooth(&u.uv(t, n + 1))?)),
                |t| self.hulled(&u.uv(t, 1), |p| self.flux_along(p).at(0)),
            )
        })
    }

    /// The flux of the ruled strip `C + s (S - C)` between the edge and the use's image, before
    /// its sign and weight: `(x_a - c) (X_t x X_s)_a` integrated over `s` by hand.
    fn strip(
        &self,
        u: &Use<'_>,
        width: f64,
        r: &mut Reader<'_, '_>,
    ) -> Result<Option<Ivl>, MassError> {
        let ends = self.columns(u, true, r)?;
        let along = |p: &Placed, c: &Three| {
            let s = self.point(p);
            let d = [s[0] - c[0], s[1] - c[1], s[2] - c[2]];
            let dc = [c[0].deriv(), c[1].deriv(), c[2].deriv()];
            let dd = [d[0].deriv(), d[1].deriv(), d[2].deriv()];
            let (a, b) = (cross(&dc, &d), cross(&dd, &d));
            let up = c[2] - Line::constant(i(self.flux.at), c[2].n);
            let third = i(1.0) / i(3.0);
            up * (a + b.half()) + d[2] * (a.half() + b.scale(third))
        };
        r.integrate(&ends, width, 6 * LEN as u64, |t0, t1| {
            cell(
                STRIP,
                (t0, t1),
                |t, n| {
                    let p = self.smooth(&u.uv(t, n + 1))?;
                    Some(along(&p, &u.target(self.flux, t, n + 1)))
                },
                |t| {
                    let c = u.target(self.flux, t, 1);
                    self.hulled(&u.uv(t, 1), |p| along(p, &c).at(0))
                },
            )
        })
    }

    /// The image of the use's end at `t`.
    fn image(&self, u: &Use<'_>, t: f64) -> [Ivl; 3] {
        let uv = u.uv(i(t), 0);
        let at = |a: usize| {
            self.hulled(&uv, |p| {
                self.point(p).get(a).map_or(Ivl::whole(), |x| x.at(0))
            })
        };
        [at(0), at(1), at(2)]
    }

    /// What closes the loop between `a`'s end and `b`'s start: the flux along the step between
    /// them in `uv`, and a bound of the cap from the edges' ends and the vertex to the two
    /// images. `None` where the two do not meet in `uv`.
    fn corner(&self, a: &Use<'_>, b: &Use<'_>) -> Option<Ivl> {
        let ([_, t], [t1, _]) = (a.in_out(), b.in_out());
        let (p, q) = (a.uv(i(t), 0), b.uv(i(t1), 0));
        let step = |k: usize| -> Option<Line> {
            let (x, y) = (p.get(k)?.at(0), q.get(k)?.at(0));
            let d = y - x;
            (d.mag() <= JOIN * (1.0 + x.mag())).then(|| Line::new([x.hull(y), d], 1))
        };
        let uv = [step(0)?, step(1)?];
        let flux = self.hulled(&uv, |p| self.flux_along(p).at(0));
        let long = self.hulled(&uv, |p| norm(self.point(p).map(|x| x.at(1))));
        let end = |u: &Use<'_>, t: f64, vertex: Point3| {
            let c = u.target(self.flux, i(t), 0).map(|x| x.at(0));
            let v = self.flux.turn([vertex.x, vertex.y, vertex.z]).map(i);
            norm(less(self.image(u, t), c)) + norm(less(c, v))
        };
        let vertex = a.ends[1];
        let round = i((end(a, t, vertex) + end(b, t1, b.ends[0]) + long).hi);
        // A cone over the closed way round: `enclose`'s `cap_area`.
        let area = (round * i(0.5)).square();
        let reach = (i(self.flux.coord(vertex)) - i(self.flux.at)).mag();
        let cap = ((i(reach) + round) * area).hi;
        let x = flux + Ivl::new(-cap, cap);
        x.is_finite().then_some(x)
    }
}

fn less(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(x: [Ivl; 3]) -> Ivl {
    (x[0].square() + x[1].square() + x[2].square()).sqrt()
}

/// A wall of the set, its weight and its loops' uses.
struct Taken<'a> {
    index: usize,
    at: Entity,
    weight: f64,
    wall: Wall<'a>,
    loops: Vec<Vec<Use<'a>>>,
}

/// The face as a wall this module takes; `None` for any other.
fn wall_of<'a>(
    index: usize,
    face: Face<'a>,
    weight: f64,
    flux: Flux,
    meter: &mut Meter<'_>,
) -> Result<Option<Taken<'a>>, MassError> {
    let Surface::Procedural(p) = face.surface() else {
        return Ok(None);
    };
    let at = Entity::from(face.id());
    let mut r = Reader { meter, at };
    r.pay(1 + p.pieces_most() as u64 / 16)?;
    let Some(wall) = Wall::of(p, flux) else {
        return Ok(None);
    };
    let mut loops = Vec::new();
    for lp in face.loops() {
        if crate::face::pole_turn(face, lp).is_some() {
            return Ok(None);
        }
        let mut uses = Vec::new();
        for u in lp.uses() {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return Ok(None);
            };
            let points = match curve {
                Curve2::Nurbs(n) => n.points().len(),
                _ => 0,
            };
            r.pay(1 + points as u64 / 16)?;
            let edge = u.edge();
            let shape = match edge.shape() {
                EdgeShape::Curve { curve, .. } => Some(curve),
                EdgeShape::Collapsed => None,
            };
            let Some(b) = edge.bounding_box() else {
                return Ok(None);
            };
            uses.push(Use {
                pcurve: curve,
                curve: shape,
                edge: edge.id(),
                edge_box: [b.min(), b.max()],
                lo: interval.min(),
                hi: interval.max(),
                sign: match u.sense() {
                    Sense::Forward => 1.0,
                    Sense::Reversed => -1.0,
                },
                ends: [u.start().point(), u.end().point()],
                held: held(curve),
            });
        }
        loops.push(uses);
    }
    Ok(Some(Taken {
        index,
        at,
        weight,
        wall,
        loops,
    }))
}

/// A strip that may cancel another on its edge.
#[derive(Clone, Copy)]
struct Side {
    taken: usize,
    lp: usize,
    at: usize,
    /// Its sense times its face's weight.
    sign: f64,
}

/// Whether two pcurves run the same `u` along the same `t`, never back.
fn same_u(a: &Use<'_>, b: &Use<'_>) -> bool {
    if (a.lo, a.hi) != (b.lo, b.hi) {
        return false;
    }
    match (a.pcurve, b.pcurve) {
        (Curve2::Line(a), Curve2::Line(b)) => {
            a.origin().x == b.origin().x && a.direction().x == b.direction().x
        }
        (Curve2::Nurbs(a), Curve2::Nurbs(b)) => {
            let us = |n: &scx_nurbs::NurbsCurve<2>| -> Vec<f64> {
                n.points().iter().map(|p| p[0]).collect()
            };
            let (x, y) = (us(a), us(b));
            let pairs = || x.iter().zip(x.iter().skip(1));
            a.weights().is_none()
                && b.weights().is_none()
                && a.knots() == b.knots()
                && x == y
                && (pairs().all(|(p, q)| p <= q) || pairs().all(|(p, q)| p >= q))
        }
        _ => false,
    }
}

/// The largest flux left of two strips to one edge that run opposite ways, each trim held at a
/// `v` whose point is carried by the same screw; `None` where that is not told.
///
/// With `D_A` and `D_B` the two rulings from the edge's `C`, `e` the distance of the two
/// carried points and `M` a bound of every ruling's length, the two strips' tangents along `t`
/// are within `|C'| + |S'|`, and what the one integrand has over the other is at most
/// `e (|C'| + |S'|) M / 2` for the height, and `R e (theta' M / 2 + |C'| + |S'|)` for the
/// normal, `R` the largest height: `S_A' - S_B'` is `theta' e` at most, the difference being
/// carried round as the points are. Integrated along the edge,
/// `|C'|` is its length, no more than its control polygon's (its weights positive: no plane
/// meets it more often than the polygon), `|S'|` the helix's.
fn cancelled(a: (&Wall<'_>, &Use<'_>), b: (&Wall<'_>, &Use<'_>)) -> Option<f64> {
    let ((wa, ua), (wb, ub)) = (a, b);
    let (Motion::Screw(sa), Motion::Screw(sb)) = (wa.sweep.motion(), wb.sweep.motion()) else {
        return None;
    };
    let (Some(va), Some(vb)) = (ua.held[1], ub.held[1]) else {
        return None;
    };
    let same = core::ptr::eq(sa, sb)
        || sa.origin() == sb.origin()
            && sa.axis() == sb.axis()
            && sa.pitch() == sb.pitch()
            && sa.stations() == sb.stations();
    if !same || !same_u(ua, ub) {
        return None;
    }
    let Some(Curve::Nurbs(edge)) = ua.curve else {
        return None;
    };
    if edge.weights().is_some_and(|w| w.iter().any(|&w| w <= 0.0)) {
        return None;
    }
    let point = |w: &Wall<'_>, v: f64| -> Option<[Ivl; 3]> {
        let c = w
            .sweep
            .generator_over_piece::<2, 1>(w.formula(1, i(v))?, i(v))?;
        c.first().map(|p| [p.x, p.y, p.z])
    };
    let (pa, pb) = (point(wa, va)?, point(wb, vb)?);
    let o = sa.origin();
    let o = [i(o.x), i(o.y), i(o.z)];
    // The stored axis is a unit to a few roundings: 1.001 holds what it stretches.
    let slack = i(1.001);
    let e = norm(less(pa, pb)) * slack;
    let (u0, u1) = (ua.pcurve.point(ua.lo).x, ua.pcurve.point(ua.hi).x);
    // The angle at a parameter is on the same span as the parameter, at most `pi / 4` long.
    let angles = Ivl::new(u0.min(u1) - 2.0 * FRAC_PI_4, u0.max(u1) + 2.0 * FRAC_PI_4);
    let turn = (i(u1) - i(u0)).mag() + 2.0 * FRAC_PI_4 + 1e-6;
    let far = |p: [Ivl; 3]| i(norm(less(p, o)).mag());
    let out = far(pa).hull(far(pb)) * slack;
    let out = i(out.mag());
    let rise = i(wa.rise.mag()) * slack;
    // No point of the box is farther from `o` than its farthest corner.
    let [p, q] = ua.edge_box;
    let edge_far = norm(
        [(p.x, q.x, o[0]), (p.y, q.y, o[1]), (p.z, q.z, o[2])]
            .map(|(p, q, o)| i((i(p).hull(i(q)) - o).mag())),
    );
    let ruling = i((out + rise * i(angles.mag()) + edge_far).mag());
    // The heights: of the edge by its box, of the trims by the way up and the way out.
    let at = i(wa.flux.at);
    let edge_up = i(wa.flux.coord(p)).hull(i(wa.flux.coord(q))) - at;
    let way_up = Ivl::new(-out.hi, out.hi) + rise_over(wa, angles);
    let height = i(edge_up.hull(wa.o[2] - at + way_up).mag());
    let helix = (out + rise) * i(turn);
    let mut polygon = i(0.0);
    let points = edge.points();
    for (p, q) in points.iter().zip(points.iter().skip(1)) {
        polygon = polygon + norm([i(q[0]) - i(p[0]), i(q[1]) - i(p[1]), i(q[2]) - i(p[2])]);
    }
    let long = polygon + helix;
    let half = ruling * i(0.5);
    let left = e * (long * half + height * (i(turn) * half + long));
    left.is_finite().then_some(left.mag())
}

/// How far the screw's rise carries a point along the field's axis over `angles`.
fn rise_over(w: &Wall<'_>, angles: Ivl) -> Ivl {
    w.k[2] * w.rise * angles
}

/// The faces of a set this module encloses whole: which, and their weighted flux, trims,
/// strips and caps.
pub(crate) struct Whole {
    /// Whether each face of the set is taken, in the set's order.
    pub(crate) taken: Vec<bool>,
    /// The taken faces' part of the volume.
    pub(crate) value: Ivl,
}

/// The walls of `faces` taken by their definition, about `width` wide in all; `None` where no
/// face is one. A wall whose cells do not settle is left to the net.
pub(crate) fn whole(
    faces: &[(Face<'_>, f64)],
    flux: Flux,
    width: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Whole>, MassError> {
    let mut walls = Vec::new();
    for (k, &(f, w)) in faces.iter().enumerate() {
        walls.extend(wall_of(k, f, w, flux, meter)?);
    }
    let uses: usize = walls.iter().flat_map(|w| &w.loops).map(Vec::len).sum();
    if uses == 0 {
        return Ok(None);
    }
    // Half of the width is left to the other faces. Of the rest a quarter is for the trims, half
    // for what the pairs of strips leave, and what that does not take for the strips.
    let width = width / 2.0;
    let share = width / (4 * uses) as f64;
    let mut left = width / 2.0;
    // Every wall's trims and corners first: a wall that does not settle keeps its strips too.
    let mut flat = Vec::with_capacity(walls.len());
    for t in walls {
        if let Some(x) = trims(&t, share, meter)? {
            flat.push((t, x));
        }
    }
    let mut sides: BTreeMap<EdgeId, Vec<Side>> = BTreeMap::new();
    for (taken, (t, _)) in flat.iter().enumerate() {
        for (lp, uses) in t.loops.iter().enumerate() {
            for (at, u) in uses.iter().enumerate() {
                let sign = u.sign * t.weight;
                let side = Side {
                    taken,
                    lp,
                    at,
                    sign,
                };
                sides.entry(u.edge).or_default().push(side);
            }
        }
    }
    let find = |s: &Side| -> Option<(&Taken<'_>, &Use<'_>)> {
        let (t, _) = flat.get(s.taken)?;
        Some((t, t.loops.get(s.lp)?.get(s.at)?))
    };
    let mut sum = i(0.0);
    let mut lost = vec![false; flat.len()];
    let mut strips = vec![i(0.0); flat.len()];
    let mut alone = Vec::new();
    for on in sides.values() {
        if let [a, b] = on.as_slice()
            && a.sign == -b.sign
            && let (Some((ta, ua)), Some((tb, ub))) = (find(a), find(b))
        {
            let points = match ua.curve {
                Some(Curve::Nurbs(n)) => n.points().len(),
                _ => 0,
            };
            let mut r = Reader {
                meter: &mut *meter,
                at: ta.at,
            };
            r.pay(1 + points as u64 / 4)?;
            if let Some(x) = cancelled((&ta.wall, ua), (&tb.wall, ub))
                && x * a.sign.abs() <= left
            {
                // Which wall it is counted with is no matter: both are taken or neither is.
                let x = x * a.sign.abs();
                left -= x;
                sum = sum + Ivl::new(-x, x);
                continue;
            }
        }
        alone.extend(on);
    }
    let share = (width / 4.0 + left) / alone.len().max(1) as f64;
    for s in alone {
        let Some((t, u)) = find(s) else { continue };
        let mut r = Reader {
            meter: &mut *meter,
            at: t.at,
        };
        let x = t.wall.strip(u, share, &mut r)?;
        match (x, strips.get_mut(s.taken), lost.get_mut(s.taken)) {
            (Some(x), Some(slot), _) => *slot = *slot + x * i(s.sign),
            (_, _, Some(lost)) => *lost = true,
            _ => {}
        }
    }
    // A wall whose strip has no bound: all are left to the nets, the cancelled pairs with them.
    if flat.is_empty() || lost.contains(&true) {
        return Ok(None);
    }
    let mut taken = vec![false; faces.len()];
    for ((t, x), strips) in flat.iter().zip(strips) {
        if let Some(slot) = taken.get_mut(t.index) {
            *slot = true;
        }
        sum = sum + *x + strips;
    }
    Ok(sum.is_finite().then_some(Whole { taken, value: sum }))
}

/// A wall's weighted flux over its face, with its corners' caps; `None` where it is left to the
/// net.
fn trims(t: &Taken<'_>, share: f64, meter: &mut Meter<'_>) -> Result<Option<Ivl>, MassError> {
    let mut r = Reader { meter, at: t.at };
    let mut sum = i(0.0);
    // The corners first: they tell a loop that does not close.
    for uses in &t.loops {
        for (a, b) in uses.iter().zip(uses.iter().cycle().skip(1)) {
            r.pay(8 * LEN as u64)?;
            let Some(x) = t.wall.corner(a, b) else {
                return Ok(None);
            };
            sum = sum + x;
        }
    }
    for u in t.loops.iter().flatten() {
        let Some(x) = t.wall.trim(u, share, &mut r)? else {
            return Ok(None);
        };
        sum = sum + x * i(u.sign);
    }
    Ok(Some(sum * i(t.weight)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    use scx_brep::RegionId;
    use scx_num::budget::{Budget, Stop};

    use super::*;

    /// Eight columns of one cell each, 5 units a cell, the stop set in the cell `stop_in`.
    fn read(units: u64, stop_in: usize) -> (Result<Option<Ivl>, MassError>, usize) {
        let (mut budget, stop) = (Budget::new(units), Stop::new());
        let read = AtomicUsize::new(0);
        let ends: Vec<f64> = (0..=8).map(f64::from).collect();
        let mut meter = Meter::new(&mut budget, &stop);
        let mut r = Reader {
            meter: &mut meter,
            at: Entity::from(RegionId::OUTSIDE),
        };
        let x = r.integrate(&ends, 1.0, 5, |a, b| {
            if read.fetch_add(1, Relaxed) + 1 == stop_in {
                stop.set();
            }
            Read {
                value: i(b) - i(a),
                smooth: true,
            }
        });
        (x, read.into_inner())
    }

    #[test]
    fn a_cell_is_paid_for_and_the_stop_heard_before_it_is_read() {
        let (x, cells) = read(40, 0);
        let x = x.unwrap().unwrap();
        assert!(x.lo <= 8.0 && 8.0 <= x.hi && cells == 8, "{x:?}, {cells}");
        let (x, cells) = read(39, 0);
        assert!(matches!(x, Err(MassError::Exhausted { .. })), "{x:?}");
        assert_eq!(cells, 7);
        let (x, cells) = read(40, 3);
        assert!(matches!(x, Err(MassError::Cancelled)), "{x:?}");
        assert_eq!(cells, 3);
    }
}
