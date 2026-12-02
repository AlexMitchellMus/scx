// Written for solidcorex. Apache-2.0.
//! The candidates for the direction faces run straight along, from their planes' normals and
//! cylinders' axes and the bands about them (pin #22066, `prism::measure`): pure arithmetic on
//! [`FaceRun`]s, no body read.

use core::cmp::Ordering;
use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_num::eft::fma;
use scx_num::fmath;
use scx_num::vector3d::{UnitVec3, Vec3};

/// What a face gives towards the direction a set of faces runs straight along
/// ([`straight_candidates`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FaceRun {
    /// A plane, by its unit normal (either sense) and its band: a unit `d` with
    /// `|normal · d| <= slope` is one the face runs straight along within the zone.
    Plane {
        /// The unit normal, either sense.
        normal: UnitVec3,
        /// The band's half width.
        slope: f64,
    },
    /// A cylinder, by its unit axis (either sense) and its band: a unit `d` with
    /// `|axis × d| <= slope` is one the face runs straight along within the zone.
    Axis {
        /// The unit axis, either sense.
        axis: UnitVec3,
        /// The band's half width.
        slope: f64,
    },
    /// Another surface: it may still run straight along a direction
    /// ([`face_straying`](super::face_straying)), but gives none and no band.
    Other,
}

/// Where a candidate of [`straight_candidates`] comes from: indices into its `runs`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StraightBy {
    /// The cross product of two plane normals.
    Planes(usize, usize),
    /// A cylinder's axis.
    Axis(usize),
    /// A direction inside every plane's and cylinder's band, found near the first candidate when
    /// that one is outside a band.
    Bands,
}

/// The longest cross product of two unit plane normals that is still taken for parallel. Two
/// normals stored exactly parallel have an exact cross product of 0, and the computed one is off
/// only by its rounding: at most `2ε |a| |b|` over the three components, and the square root an
/// ulp more; `8ε` covers that. The `2e-12` is a margin for normals parallel only before they
/// were rounded apart, which nothing here bounds.
const PARALLEL: f64 = 2.0 * 1e-12 + 8.0 * f64::EPSILON;

/// The most constraints [`lean`] takes (two for each plane, one for each cylinder, four for the
/// chart): past it the search is not made and the candidates are not complete.
const LEAN_ROWS: usize = 100;

/// How many sides [`Rows::half_planes`] takes around each disc.
const SIDES: u32 = 16;

/// The most half-planes [`no_point`] takes: past it no direction is proved absent.
const CERT_ROWS: usize = 200;

/// The directions faces with given runs may run straight along ([`straight_candidates`]).
#[derive(Clone, Debug, PartialEq)]
pub struct StraightCandidates {
    /// The candidates, best first, each a unit vector in a canonical sense (its largest
    /// component positive), with where it comes from.
    pub directions: Vec<(UnitVec3, StraightBy)>,
    /// Whether, when no direction in `directions` is inside every plane's and cylinder's band,
    /// it is proved that no direction is one `face_straying` accepts for every plane and
    /// cylinder. `false` when the search for one was not decided: past its constraints, a band
    /// that may lie outside the search's reach, or no certificate that none exists.
    pub complete: bool,
}

/// The directions faces with `runs` may run straight along, best first, each a unit vector in a
/// canonical sense, with where it comes from:
/// - the cross product of the two plane normals furthest from parallel, when one pair is proved
///   not parallel ([`PARALLEL`]);
/// - when that one (or, with no such pair, the first axis) is outside a plane's or cylinder's
///   band, a direction inside every band near it, if there is one ([`lean`]);
/// - then each cylinder axis, in a canonical order, the same axes once.
///
/// Each normal and axis is taken in its canonical sense and the runs in a canonical order (by
/// value, equal values by index), so neither the runs' order nor their senses change which
/// direction comes first; of runs with one canonical normal or axis the first in `runs` is
/// named. Nothing here proves a face straight along a candidate: a caller checks each face with
/// [`face_straying`](super::face_straying). Empty when no plane pair is proved apart and no run
/// is a cylinder.
///
/// The pair scan is quadratic in the planes and polls no stop (pin's shortcut, kept).
#[must_use]
pub fn straight_candidates(runs: &[FaceRun]) -> StraightCandidates {
    let mut planes: Vec<(UnitVec3, usize, f64)> = Vec::new();
    let mut axes: Vec<(UnitVec3, usize, f64)> = Vec::new();
    for (i, run) in runs.iter().enumerate() {
        match *run {
            FaceRun::Plane { normal, slope } => planes.push((canonical(normal), i, slope)),
            FaceRun::Axis { axis, slope } => axes.push((canonical(axis), i, slope)),
            FaceRun::Other => {}
        }
    }
    planes.sort_by(by_value);
    axes.sort_by(by_value);
    let mut out: Vec<(UnitVec3, StraightBy)> = Vec::new();
    // the best pair, and how far off its direction a direction inside both bands may lie (the
    // sine of that angle)
    let mut best: Option<(f64, UnitVec3, StraightBy, f64)> = None;
    for (i, &(n, a, sn)) in planes.iter().enumerate() {
        for &(m, b, sm) in planes.iter().skip(i + 1) {
            let Some((s, d)) = n.cross(*m).length_and_unit() else {
                continue;
            };
            if s > PARALLEL && best.is_none_or(|(t, ..)| s > t) {
                // a unit e off the exact pair's direction by α has the larger of |n · e| and
                // |m · e| at least sin α sin(ψ/2), ψ the acute angle between the planes; d is
                // that direction but for its rounding, which |n · d| and |m · d| bound (brett19
                // on #22066), each term with its own rounding.
                let acute =
                    fmath::atan2(s - 4.0 * f64::EPSILON, n.dot(*m).abs() + 4.0 * f64::EPSILON);
                let leaning = accepted(sn, true).max(accepted(sm, true))
                    + n.dot(*d).abs()
                    + m.dot(*d).abs()
                    + 8.0 * f64::EPSILON;
                let reach = leaning / fmath::sin(0.5 * acute) * (1.0 + 1e-12);
                best = Some((s, d, StraightBy::Planes(a, b), reach));
            }
        }
    }
    let mut reach = None;
    if let Some((_, d, by, r)) = best {
        out.push((canonical(d), by));
        reach = Some(r);
    }
    for &(a, i, t) in &axes {
        if !out.iter().any(|&(d, _)| d.cross(*a).length() <= PARALLEL) {
            out.push((a, StraightBy::Axis(i)));
            // with no pair, the first axis leads: a direction face_straying accepts for its
            // face is within its accepted band of it
            if reach.is_none() {
                reach = Some(accepted(t, false) * (1.0 + 1e-12));
            }
        }
    }
    let mut complete = true;
    let mut bands = None;
    if let (Some(&(first, _)), Some(reach)) = (out.first(), reach)
        && !inside(first, runs)
    {
        match lean(first, runs, reach) {
            Lean::Found(d) => bands = Some((canonical(d), StraightBy::Bands)),
            Lean::Nowhere => {}
            Lean::Undecided => complete = false,
        }
    }
    // the bands' direction second, right after the one it leans from
    let directions = out
        .iter()
        .take(1)
        .copied()
        .chain(bands)
        .chain(out.iter().skip(1).copied())
        .collect();
    StraightCandidates {
        directions,
        complete,
    }
}

/// Whether the unit `d` is inside every plane's and cylinder's band of `runs`.
#[must_use]
pub fn inside(d: UnitVec3, runs: &[FaceRun]) -> bool {
    runs.iter().all(|run| match *run {
        FaceRun::Plane { normal, slope } => normal.dot(*d).abs() <= slope,
        FaceRun::Axis { axis, slope } => axis.cross(*d).length() <= slope,
        FaceRun::Other => true,
    })
}

/// The canonical order of runs: by value (a negative zero as a zero), then by index.
fn by_value(a: &(UnitVec3, usize, f64), b: &(UnitVec3, usize, f64)) -> Ordering {
    let key = |v: UnitVec3| [v.x + 0.0, v.y + 0.0, v.z + 0.0];
    let (p, q) = (key(a.0), key(b.0));
    p[0].total_cmp(&q[0])
        .then(p[1].total_cmp(&q[1]))
        .then(p[2].total_cmp(&q[2]))
        .then(a.1.cmp(&b.1))
}

/// `v` in its canonical sense: its largest component positive (the first of equal ones). The
/// sense is flipped exactly; a negative zero is left, and sorts as a zero ([`by_value`]) and
/// compares equal to one.
fn canonical(v: UnitVec3) -> UnitVec3 {
    let mut lead = v.x;
    for c in [v.y, v.z] {
        if c.abs() > lead.abs() {
            lead = c;
        }
    }
    if lead < 0.0 { -v } else { v }
}

/// The slope [`face_straying`](super::face_straying) accepts for a band of `slope`
/// ([`face_run`](super::face_run)), with its rounding: the margin `face_run` takes off (`k`
/// ulps and the stored normal's or axis's length) given back, the rest of the length as a
/// factor, and 8 ulps for the products and `d`'s rounding.
pub(super) fn accepted(slope: f64, plane: bool) -> f64 {
    let k = if plane { 3080.0 } else { 1032.0 };
    fma(slope, 1.0 + 1e-12, k * f64::EPSILON) / (1.0 - 1e-12) + 8.0 * f64::EPSILON
}

/// What [`lean`] finds.
enum Lean {
    /// A unit direction inside every plane's and cylinder's band.
    Found(UnitVec3),
    /// Proved: no direction is inside every band.
    Nowhere,
    /// Neither found nor proved absent.
    Undecided,
}

/// A unit direction inside every plane's and cylinder's band of `runs`, near the unit `base`;
/// `reach` bounds the sine of the angle between `base` and any direction `face_straying`
/// accepts for every face ([`accepted`]).
///
/// The search is in the chart square to `base`: `d = base + p u + q w`, `u` and `w` unit and
/// square to `base` and each other, `|p|, |q| <= tan α`, `α` the angle `reach` gives. A plane's
/// band is a strip in `(p, q)`; a cylinder's holds on the disc `|x - x_a| <= slope` about the
/// point where its axis meets the chart (`|a × d| <= |x - x_a|`, brett19 on #22066). The
/// direction is the centre of the largest circle inside them all ([`Rows::centre`]).
///
/// That none exists is proved only by a certificate from the constraints widened to all
/// `face_straying` accepts (`|d| <= g = sqrt(1 + 2 tan² α)`), each disc taken as the 16-gon
/// around it, so all are half-planes, two or three of which have no point in common (Helly),
/// proved by [`no_point`]. A cylinder's axis 60° or more off `base` with an accepted band under
/// 0.25 proves it too. Otherwise, past [`LEAN_ROWS`], or with `α` past 45°, it is undecided.
fn lean(base: UnitVec3, runs: &[FaceRun], reach: f64) -> Lean {
    let Some((u, w)) = square_pair(base) else {
        return Lean::Undecided;
    };
    let base = *base;
    // the chart's half width: the tangent of the angle `reach` gives, at most 1 (45°)
    let within = reach.is_finite() && reach < FRAC_1_SQRT_2;
    let half = if within {
        (reach.max(0.0) / (1.0 - reach * reach).sqrt()) * (1.0 + 1e-9)
    } else {
        1.0
    };
    let g = fma(2.0, half * half, 1.0).sqrt() * (1.0 + 1e-12);
    // the rounding of a row's coefficients over the chart
    let row = 16.0 * f64::EPSILON * fma(2.0, half, 1.0);
    let (mut enough, mut needed) = (Rows::chart(half), Rows::chart(half));
    for run in runs {
        let (direction, slope, plane) = match *run {
            FaceRun::Plane { normal, slope } => (*normal, slope, true),
            FaceRun::Axis { axis, slope } => (*axis, slope, false),
            FaceRun::Other => continue,
        };
        if slope == f64::INFINITY {
            continue;
        }
        if !slope.is_finite() {
            return Lean::Undecided;
        }
        let need = accepted(slope, plane);
        if plane {
            let (c, a, b) = (direction.dot(base), direction.dot(u), direction.dot(w));
            enough.band(a, b, c, slope);
            needed.band(a, b, c, fma(need, g, row));
            continue;
        }
        let axis = if direction.dot(base) < 0.0 {
            -direction
        } else {
            direction
        };
        let cos = axis.dot(base);
        if cos < 0.5 {
            // the band's directions lie 60° or more off base, less its width (under 15°); the
            // chart's within 45°
            if within && need < 0.25 {
                return Lean::Nowhere;
            }
            return Lean::Undecided;
        }
        let at = (axis.dot(u) / cos, axis.dot(w) / cos);
        enough.discs.push((at, slope));
        let off = 16.0 * f64::EPSILON * (1.0 + at.0.abs() + at.1.abs());
        needed.discs.push((at, (need * g + off) / cos));
    }
    if enough.lines.len() + enough.discs.len() > LEAN_ROWS {
        return Lean::Undecided;
    }
    if !enough.never
        && let Some(((p, q), r)) = enough.centre()
        && r > 0.0
        && let Some((_, d)) = (base + u * p + w * q).length_and_unit()
        && inside(d, runs)
    {
        return Lean::Found(d);
    }
    if !within {
        return Lean::Undecided;
    }
    if needed.never {
        return Lean::Nowhere;
    }
    match needed.half_planes() {
        Some(planes) if no_point(&planes, half) => Lean::Nowhere,
        _ => Lean::Undecided,
    }
}

/// A point of the chart.
type P2 = (f64, f64);

/// [`lean`]'s constraints in the chart: lines `m · x + r <= h` (`m` unit) and discs
/// `|x - c| + r <= t`, `r` the radius of a circle around `x` inside them all.
#[derive(Default)]
struct Rows {
    lines: Vec<(P2, f64)>,
    discs: Vec<(P2, f64)>,
    /// A band no direction near the chart is inside (a plane square to `base`).
    never: bool,
}

impl Rows {
    /// The chart `|p|, |q| <= half`.
    fn chart(half: f64) -> Self {
        let lines = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)]
            .into_iter()
            .map(|m| (m, half))
            .collect();
        Self {
            lines,
            discs: Vec::new(),
            never: false,
        }
    }

    /// The band `|c + a p + b q| <= slope`.
    fn band(&mut self, a: f64, b: f64, c: f64, slope: f64) {
        let n = fmath::hypot(a, b);
        if n == 0.0 {
            self.never |= c.abs() > slope;
            return;
        }
        self.lines.push(((a / n, b / n), (slope - c) / n));
        self.lines.push(((-a / n, -b / n), (slope + c) / n));
    }

    /// The lines, and each disc as the half-planes of the [`SIDES`]-gon around it (whose sides
    /// touch it, so it holds the disc); `None` past [`CERT_ROWS`].
    fn half_planes(&self) -> Option<Vec<(P2, f64)>> {
        let mut out = self.lines.clone();
        for &(c, t) in &self.discs {
            for k in 0..SIDES {
                let (sin, cos) = fmath::sin_cos(TAU * f64::from(k) / f64::from(SIDES));
                out.push(((cos, sin), fma(cos, c.0, sin * c.1) + t));
            }
        }
        (out.len() <= CERT_ROWS).then_some(out)
    }

    /// Whether the circle of radius `r` around `x` is inside every constraint, within their
    /// rounding.
    fn holds(&self, x: P2, r: f64) -> bool {
        let lines = self.lines.iter().all(|&(m, h)| {
            let slack =
                64.0 * f64::EPSILON * ((m.0 * x.0).abs() + (m.1 * x.1).abs() + r.abs() + h.abs());
            m.0 * x.0 + m.1 * x.1 + r <= h + slack
        });
        lines
            && self.discs.iter().all(|&(c, t)| {
                let d = fmath::hypot(x.0 - c.0, x.1 - c.1);
                let slack = 64.0
                    * f64::EPSILON
                    * (d + r.abs() + t.abs() + c.0.abs() + c.1.abs() + x.0.abs() + x.1.abs());
                d + r <= t + slack
            })
    }

    /// The centre and radius of the largest circle inside every constraint that its points
    /// tried hold (a negative radius when they have no point in common), `None` when none
    /// holds. A convex problem in `(x, r)`: its best is where one to three constraints are
    /// tight, and every such set is tried (three lines; two lines and a disc, or a strip and a
    /// disc; a line and two discs; three discs; a line and a disc; two discs; a disc alone).
    /// Each point found is checked against every constraint; none of it proves there is no
    /// point ([`no_point`] does).
    fn centre(&self) -> Option<(P2, f64)> {
        let mut best: Option<(P2, f64)> = None;
        let mut consider = |x: P2, r: f64| {
            let fine = x.0.is_finite() && x.1.is_finite() && r.is_finite();
            if fine && best.is_none_or(|(_, b)| r > b) && self.holds(x, r) {
                best = Some((x, r));
            }
        };
        let (lines, discs) = (&self.lines, &self.discs);
        // three lines
        for (i, &(m1, h1)) in lines.iter().enumerate() {
            for (j, &(m2, h2)) in lines.iter().enumerate().skip(i + 1) {
                for &(m3, h3) in lines.iter().skip(j + 1) {
                    let (r1, r2, r3) = (
                        Vec3::new(m1.0, m1.1, 1.0),
                        Vec3::new(m2.0, m2.1, 1.0),
                        Vec3::new(m3.0, m3.1, 1.0),
                    );
                    let (c23, c31, c12) = (r2.cross(r3), r3.cross(r1), r1.cross(r2));
                    let det = r1.dot(c23);
                    if det == 0.0 {
                        continue;
                    }
                    let x = (c23 * h1 + c31 * h2 + c12 * h3) / det;
                    consider((x.x, x.y), x.z);
                }
            }
        }
        // two lines and a disc; two opposite lines (a plane's strip) and a disc
        for (i, &(m1, h1)) in lines.iter().enumerate() {
            for &(m2, h2) in lines.iter().skip(i + 1) {
                if let (Some(x0), Some(v)) = (solve2(m1, m2, h1, h2), solve2(m1, m2, -1.0, -1.0)) {
                    for &(c, t) in discs {
                        on_disc(x0, v, c, t, &mut consider);
                    }
                } else {
                    for &(c, t) in discs {
                        on_strip((m1, h1), (m2, h2), c, t, &mut consider);
                    }
                }
            }
        }
        // a line and two discs, three discs: subtracting two discs' equations is linear
        for (k, &(ck, tk)) in discs.iter().enumerate() {
            for (l, &(cl, tl)) in discs.iter().enumerate().skip(k + 1) {
                let (a, ar, ka) = disc_pair(ck, tk, cl, tl);
                for &(m, h) in lines {
                    if let (Some(x0), Some(v)) = (solve2(a, m, ka, h), solve2(a, m, -ar, -1.0)) {
                        on_disc(x0, v, ck, tk, &mut consider);
                    }
                }
                for &(cq, tq) in discs.iter().skip(l + 1) {
                    let (b, br, kb) = disc_pair(ck, tk, cq, tq);
                    if let (Some(x0), Some(v)) = (solve2(a, b, ka, kb), solve2(a, b, -ar, -br)) {
                        on_disc(x0, v, ck, tk, &mut consider);
                    }
                }
                // the two discs alone: the circle in their lens, on the line of their centres
                let (dx, dy) = (cl.0 - ck.0, cl.1 - ck.1);
                let gap = fmath::hypot(dx, dy);
                if gap > 0.0 {
                    let r = 0.5 * (tk + tl - gap);
                    let s = (tk - r) / gap;
                    consider((ck.0 + s * dx, ck.1 + s * dy), r);
                }
            }
        }
        // a line and a disc: the circle on the line's normal through the disc's centre
        for &(m, h) in lines {
            for &(c, t) in discs {
                let r = 0.5 * (h - m.0 * c.0 - m.1 * c.1 + t);
                consider((c.0 - (t - r) * m.0, c.1 - (t - r) * m.1), r);
            }
        }
        // a disc alone
        for &(c, t) in discs {
            consider(c, t);
        }
        best
    }
}

/// `x` with `a · x = ra` and `b · x = rb`, `None` when `a` and `b` are parallel (their
/// determinant 0 or not finite).
fn solve2(a: P2, b: P2, ra: f64, rb: f64) -> Option<P2> {
    let det = a.0 * b.1 - a.1 * b.0;
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    Some(((ra * b.1 - a.1 * rb) / det, (a.0 * rb - ra * b.0) / det))
}

/// Two discs' equations `|x - c|² = (t - r)²` subtracted: `a · x + ar r = k`.
fn disc_pair(ck: P2, tk: f64, cl: P2, tl: f64) -> (P2, f64, f64) {
    let a = (2.0 * (cl.0 - ck.0), 2.0 * (cl.1 - ck.1));
    let k = tk * tk - tl * tl - (ck.0 * ck.0 + ck.1 * ck.1) + (cl.0 * cl.0 + cl.1 * cl.1);
    (a, 2.0 * (tk - tl), k)
}

/// The points `x = x0 + r v` where the disc around `c` of radius `t` is tight,
/// `|x - c| = t - r` with `r <= t`, handed to `consider`.
fn on_disc(x0: P2, v: P2, c: P2, t: f64, consider: &mut impl FnMut(P2, f64)) {
    let e = (x0.0 - c.0, x0.1 - c.1);
    let qa = v.0 * v.0 + v.1 * v.1 - 1.0;
    let qb = 2.0 * (e.0 * v.0 + e.1 * v.1 + t);
    let qc = e.0 * e.0 + e.1 * e.1 - t * t;
    let mut roots = [f64::NAN; 2];
    if qa == 0.0 {
        if qb != 0.0 {
            roots[0] = -qc / qb;
        }
    } else {
        let disc = qb * qb - 4.0 * qa * qc;
        if disc >= 0.0 {
            let root = disc.sqrt();
            roots = [(-qb + root) / (2.0 * qa), (-qb - root) / (2.0 * qa)];
        }
    }
    for r in roots {
        if r <= t {
            consider((x0.0 + r * v.0, x0.1 + r * v.1), r);
        }
    }
}

/// The points where two opposite lines (a plane's strip, `m2 = -m1`) and the disc around `c`
/// of radius `t` are tight, handed to `consider`: both lines tight fix `r` to half the strip's
/// width and put `x` on its midline, along which the disc is tight where `|x - c| = t - r`.
/// The point of the midline nearest `c` is tried too (a strip narrower than the disc).
fn on_strip(
    (m1, h1): (P2, f64),
    (m2, h2): (P2, f64),
    c: P2,
    t: f64,
    consider: &mut impl FnMut(P2, f64),
) {
    if m1.0 * m2.0 + m1.1 * m2.1 >= 0.0 {
        return;
    }
    let r = 0.5 * (h1 + h2);
    let mid = 0.5 * (h1 - h2);
    let along = (-m1.1, m1.0);
    let x0 = (m1.0 * mid, m1.1 * mid);
    let e = (x0.0 - c.0, x0.1 - c.1);
    let et = e.0 * along.0 + e.1 * along.1;
    consider((x0.0 - et * along.0, x0.1 - et * along.1), r);
    let room = (t - r) * (t - r) - (e.0 * e.0 + e.1 * e.1) + et * et;
    if room >= 0.0 && r <= t {
        for s in [-et + room.sqrt(), -et - room.sqrt()] {
            consider((x0.0 + s * along.0, x0.1 + s * along.1), r);
        }
    }
}

/// Whether the half-planes `m · x <= h`, with `|p|, |q| <= half` among them, are proved to have
/// no point in common: two or three of them with none (Helly), proved by some `λ >= 0` with
/// `Σ λ h + |Σ λ m|₁ half < 0` (Farkas): for two `λ = (1, 1)`, for three each `λᵢ` the cross
/// product of the other two normals, all of one sign.
fn no_point(planes: &[(P2, f64)], half: f64) -> bool {
    let cross = |p: P2, q: P2| p.0 * q.1 - p.1 * q.0;
    for (i, &a) in planes.iter().enumerate() {
        for (j, &b) in planes.iter().enumerate().skip(i + 1) {
            if farkas(&[(1.0, a), (1.0, b)], half) {
                return true;
            }
            for &c in planes.iter().skip(j + 1) {
                let mut lam = [cross(b.0, c.0), cross(c.0, a.0), cross(a.0, b.0)];
                if lam.iter().all(|&l| l <= 0.0) {
                    lam = lam.map(|l| -l);
                }
                if lam.iter().any(|&l| l < 0.0) || lam.iter().all(|&l| l == 0.0) {
                    continue;
                }
                if farkas(&[(lam[0], a), (lam[1], b), (lam[2], c)], half) {
                    return true;
                }
            }
        }
    }
    false
}

/// Whether the half-planes of `set`, each with its `λ >= 0`, prove that no `x` with
/// `|p|, |q| <= half` meets them all: `Σ λ h + |Σ λ m|₁ half < 0`, with a margin of 16 ulps of
/// the terms.
fn farkas(set: &[(f64, (P2, f64))], half: f64) -> bool {
    let (mut sum, mut ex, mut ey, mut size) = (0.0, 0.0, 0.0, 0.0);
    for &(lam, (m, h)) in set {
        sum += lam * h;
        ex += lam * m.0;
        ey += lam * m.1;
        size += lam.abs() * fma(half, m.0.abs() + m.1.abs(), h.abs());
    }
    fma(ex.abs() + ey.abs(), half, sum) < -16.0 * f64::EPSILON * size
}

/// Two unit vectors square to the unit `v` and to each other.
fn square_pair(v: UnitVec3) -> Option<(Vec3, Vec3)> {
    let pick = if v.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let (_, u) = (pick - *v * pick.dot(*v)).length_and_unit()?;
    let (_, w) = v.cross(*u).length_and_unit()?;
    Some((*u, *w))
}

#[cfg(test)]
#[path = "search_tests.rs"]
mod tests;
