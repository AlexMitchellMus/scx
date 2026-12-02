// Written for solidcorex. Apache-2.0.
//! NURBS faces (research 72 §6.2 item 2, A9): a NURBS face, or a procedural face read through
//! its NURBS net, triangulated in its own `uv`, every triangle checked against a proved chord
//! bound, as the analytic faces' are ([`crate::curved`]).
//!
//! **The bound.** A triangle's corners lie on the surface, and its points are the affine
//! interpolation `L` of `S` at its `uv` corners. At weights `w` of the corners `p_i`, about
//! `p = sum w_i p_i`, Taylor's theorem with the remainder at points `xi_i` of the segments
//! `p p_i` gives `L(p) - S(p) = 1/2 sum w_i D²S(xi_i)[p_i - p, p_i - p]`, so with
//! `|D²S[d, d]| <= M |d|²` over the triangle's box,
//!
//! `|L(p) - S(p)| <= M/2 sum w_i |p_i - p|² <= M/2 R²`,
//!
//! `R` the radius of the triangle's smallest enclosing circle (`sum w_i |p_i - c|² - |p - c|²`
//! for its centre `c`, at most `R²`). Every point of the triangle is that close to a point of
//! the surface, and every point of the surface over it to a point of the triangle. `M` comes
//! from the interval enclosures of the second partials over the triangle's `uv` box
//! ([`NurbsSurface::partials_over`]): `max(|S_uu|, |S_vv|) + |S_uv|` in the scaled `uv` the
//! face is triangulated in (`2 |d_u d_v| <= |d|²`). A procedural face's net is within its
//! bound `delta` of the surface at the same `uv`, which adds `2 delta`: once for the corners,
//! once for the point.
//!
//! **Points.** Each knot span of the face's box gets a staggered lattice whose side is
//! [`SIDE`] of the equilateral side the span's `M` allows (`R = side / sqrt 3`), kept clear of
//! the boundary. A pole's line is cut at the same side. The edges' samples are short enough
//! in `uv` for a triangle on them to pass ([`step`]), so refinement, which adds the centroid of
//! each failing triangle, ends.
//!
//! A face whose second partials cannot be enclosed (weights not proved positive on a box a
//! sixteenth of its span) has no bound: [`crate::TessUnsupported::FaceKind`], as before.
//!
//! **Angle.** Under an angle bound `a` each box also encloses the normal's turning rate: with
//! `s_u`, `s_v` the scaled first partials and `n = s_u × s_v`, `|dN| <= |D(n)/|n||·|d|`, and
//! `|D n| <= M (|s_u| + |s_v|)|d|`, so `|dN| / |d| <= τ = M tr^{3/2} / det` with
//! `tr = |s_u|² + |s_v|²` and `det = |n|²` taken as interval lower bounds. A triangle passes
//! when `τ` times its longest scaled side is at most `a`: along each side the normal turns at
//! most `a`. The lattice side is cut to `SIDE·a/τ`. The bound needs a C1 normal, so a face
//! with a C0 knot line inside its box (multiplicity at least the degree) is refused, as is a
//! box where `det` cannot be proved positive (a pole). On a procedural face with `delta > 0`
//! the turn is the net's, not the exact surface's.

use scx_brep::{Face, UseGeom};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::sqrt;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::curved::{CLEAR, Corners, Points, ROW, SIDE, SLACK, enclosing_squared, inside, middle};
use crate::spec::TessSpec;
use scx_nurbs::Approach;

/// How many times a span's box is quartered to prove its weights positive.
const DEPTH: u32 = 4;

/// A cell's width in lattice sides at its span's bound.
const CELL: f64 = 8.0;

/// The most cells one span is cut into each way.
const MAX_PARTS: usize = 64;

/// The most cells one face's grid may hold.
const MAX_CELLS: usize = 1 << 20;

/// The most lattice points one face may be given before it is too fine.
const MAX_POINTS: f64 = 4.0e6;

/// A NURBS face's rules: the spec's bounds, the face's scale, its net's gap and the bounds
/// `M` over a grid of cells: each knot span of its box cut evenly to a few lattice sides.
#[derive(Clone, Debug)]
pub(crate) struct Grid {
    chord: f64,
    /// The resolution's zone.
    pub(crate) zone: f64,
    edge: Option<f64>,
    /// The turning bound, radians.
    angle: Option<f64>,
    /// The per-axis scale of `uv` that makes it about isometric at the box's centre.
    pub(crate) scale: (f64, f64),
    /// The face's `uv` box.
    lo: Point2,
    hi: Point2,
    /// The net's gap from the surface.
    delta: f64,
    /// The cells' cuts in `u` and `v`, ascending, from the box's edge to its edge.
    us: Vec<f64>,
    vs: Vec<f64>,
    /// Each cell's bounds in the scaled `uv`, `u` fastest.
    m: Vec<Bend>,
}

/// The NURBS net of `surface` over the box, and its gap from the surface: a NURBS surface is
/// its own; a procedural one's where its net covers the box.
fn net_of(surface: &Surface, lo: Point2, hi: Point2) -> Option<(&NurbsSurface<3>, f64)> {
    match surface {
        Surface::Nurbs(n) => Some((n, 0.0)),
        Surface::Procedural(p) => {
            let b = Extent2d::from_corners(lo, hi)?;
            p.net_over(&b).filter(|(_, d)| d.is_finite())
        }
        _ => None,
    }
}

/// The face's `uv` box: the hull of its pcurves' enclosures, inside the net's domain.
fn face_box(face: Face<'_>) -> Option<(Point2, Point2)> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for u in face.uses() {
        match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let (a, b) = (interval.min(), interval.max());
                let e = if a < b {
                    curve.enclose_over(a, b)
                } else {
                    let p = curve.point(a);
                    Point2::new(Ivl::new(p.x, p.x), Ivl::new(p.y, p.y))
                };
                lo = Point2::new(lo.x.min(e.x.lo), lo.y.min(e.y.lo));
                hi = Point2::new(hi.x.max(e.x.hi), hi.y.max(e.y.hi));
            }
            UseGeom::Point(p) => {
                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
        }
    }
    let d = match face.surface() {
        Surface::Nurbs(n) => n.domain(),
        Surface::Procedural(p) => p.net().domain(),
        _ => return None,
    };
    let (dl, dh) = (d.min(), d.max());
    let lo = Point2::new(lo.x.max(dl.x), lo.y.max(dl.y));
    let hi = Point2::new(hi.x.min(dh.x), hi.y.min(dh.y));
    (lo.x <= hi.x && lo.y <= hi.y && lo.x.is_finite() && hi.y.is_finite()).then_some((lo, hi))
}

/// The upper bound of an interval vector's length.
fn norm(v: [Ivl; 3]) -> f64 {
    let s: f64 = v.iter().map(|c| c.mag() * c.mag()).sum();
    sqrt(s) * (1.0 + 4.0 * f64::EPSILON)
}

/// A box's bounds in the scaled `uv`: `m` on `|D²S[d, d]| / |d|²`, and `turn` on the rate
/// the unit normal turns, `|dN| / |d|` (infinite where no angle bound is asked).
#[derive(Clone, Copy, Debug)]
struct Bend {
    m: f64,
    turn: f64,
}

/// The bounds over the box `[lo, hi]` in the scaled `uv` (see [`Bend`]), or `None` where the
/// enclosure fails, or, with `turn` asked, where the normal's rate has no bound (the first
/// partials may be parallel over the box).
///
/// **The turn.** In the scaled `uv` with first fundamental form `G`, `|II(d, d)| = |N .
/// D²S[d, d]| <= m |d|²`, so every principal curvature is at most `m / lambda_min(G)`, and
/// `|dN| <= kappa_max |dS| <= kappa_max sqrt(lambda_max(G)) |d|`. With `lambda_max <= tr G`
/// and `lambda_min >= det G / tr G`, `det G = |s_u x s_v|²`: `|dN| / |d| <= m tr^(3/2) / det`.
fn bend_over(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    turn: bool,
) -> Option<Bend> {
    // A box past the domain by a pcurve's rounding is read at the domain's edge: the
    // partials there are the edge span's, continued.
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let lo = Point2::new(lo.x.clamp(dl.x, dh.x), lo.y.clamp(dl.y, dh.y));
    let hi = Point2::new(hi.x.clamp(dl.x, dh.x), hi.y.clamp(dl.y, dh.y));
    let j = net
        .partials_over::<2>(
            [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)],
            0,
            About::Middle,
        )
        .ok()?;
    let (uu, uv, vv) = (norm(j.get(2, 0)?), norm(j.get(1, 1)?), norm(j.get(0, 2)?));
    let (a, b) = scale;
    let m = (uu / (a * a)).max(vv / (b * b)) + uv / (a * b);
    let m = m * (1.0 + 8.0 * f64::EPSILON);
    if !m.is_finite() {
        return None;
    }
    if !turn {
        return Some(Bend {
            m,
            turn: f64::INFINITY,
        });
    }
    let su = j.get(1, 0)?.map(|c| c.times_point(1.0 / a));
    let sv = j.get(0, 1)?.map(|c| c.times_point(1.0 / b));
    let n = [
        su[1] * sv[2] - su[2] * sv[1],
        su[2] * sv[0] - su[0] * sv[2],
        su[0] * sv[1] - su[1] * sv[0],
    ];
    let det: f64 = n.iter().map(|c| c.mig() * c.mig()).sum();
    let (nu, nv) = (norm(su), norm(sv));
    let tr = nu * nu + nv * nv;
    let t = m * tr * sqrt(tr) / det * (1.0 + 16.0 * f64::EPSILON);
    (det > 0.0 && t.is_finite()).then_some(Bend { m, turn: t })
}

/// [`bend_over`], the box quartered up to [`DEPTH`] times where it fails: the largest.
fn bend_split(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    turn: bool,
    depth: u32,
) -> Option<Bend> {
    if let Some(b) = bend_over(net, lo, hi, scale, turn) {
        return Some(b);
    }
    if depth == 0 {
        return None;
    }
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let mut out = Bend { m: 0.0, turn: 0.0 };
    for (a, b) in [
        (lo, mid),
        (Point2::new(mid.x, lo.y), Point2::new(hi.x, mid.y)),
        (Point2::new(lo.x, mid.y), Point2::new(mid.x, hi.y)),
        (mid, hi),
    ] {
        let q = bend_split(net, a, b, scale, turn, depth - 1)?;
        out = Bend {
            m: out.m.max(q.m),
            turn: out.turn.max(q.turn),
        };
    }
    Some(out)
}

/// Whether a knot line strictly inside `(lo, hi)` along `axis` is only C0 (its multiplicity
/// at least the degree): the normal may jump across it.
fn creased(net: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> bool {
    let degree = net.degree(axis);
    net.knot_vector(axis)
        .breakpoints()
        .any(|(k, mult)| k > lo && k < hi && mult >= degree)
}

/// The breaks of `knots` strictly inside `(lo, hi)`, with `lo` and `hi`.
fn cuts(net: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
    let mut out = vec![lo];
    out.extend(
        net.knot_vector(axis)
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi),
    );
    out.push(hi);
    out
}

impl Grid {
    /// The rules of the NURBS (or procedural) `face` under `spec`, or `None` when it has no
    /// bound: not a NURBS kind, no net over its box, second partials that cannot be
    /// enclosed, or, under an angle bound, first partials that may be parallel (a pole).
    pub(crate) fn of(face: Face<'_>, spec: &TessSpec) -> Option<Self> {
        let surface = face.surface();
        let (lo, hi) = face_box(face)?;
        let (net, delta) = net_of(surface, lo, hi)?;
        let chord = spec.chord().mm();
        if 2.0 * delta >= 0.5 * chord {
            return None;
        }
        // A normal that jumps across a knot line has no turning bound there.
        if spec.angle().is_some()
            && (creased(net, ParamAxis::U, lo.x, hi.x) || creased(net, ParamAxis::V, lo.y, hi.y))
        {
            return None;
        }
        let scale = scale(surface, lo, hi)?;
        let mut grid = Self {
            chord,
            zone: spec.resolution().zone().mm(),
            edge: spec.edge_length().map(scx_num::units::Length::mm),
            angle: spec.angle(),
            scale,
            lo,
            hi,
            delta,
            us: Vec::new(),
            vs: Vec::new(),
            m: Vec::new(),
        };
        // The spans' own bounds, then each span cut so a cell is about `CELL` lattice sides
        // across at that bound, and each cell bounded on its own.
        let us = cuts(net, ParamAxis::U, lo.x, hi.x);
        let vs = cuts(net, ParamAxis::V, lo.y, hi.y);
        let (nu, nv) = (us.len() - 1, vs.len() - 1);
        let turn = grid.angle.is_some();
        let mut parts_u = vec![1usize; nu];
        let mut parts_v = vec![1usize; nv];
        for (i, wu) in us.windows(2).enumerate() {
            for (j, wv) in vs.windows(2).enumerate() {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let m = bend_split(
                    net,
                    Point2::new(*u0, *v0),
                    Point2::new(*u1, *v1),
                    scale,
                    turn,
                    DEPTH,
                )?;
                let side = grid.side(m);
                let parts = |w: f64| {
                    let n = (w / (CELL * side)).ceil();
                    if n.is_finite() && n >= 1.0 {
                        (n as usize).min(MAX_PARTS)
                    } else {
                        1
                    }
                };
                if let Some(p) = parts_u.get_mut(i) {
                    *p = (*p).max(parts((u1 - u0) * scale.0));
                }
                if let Some(p) = parts_v.get_mut(j) {
                    *p = (*p).max(parts((v1 - v0) * scale.1));
                }
            }
        }
        let split = |cuts: &[f64], parts: &[usize]| {
            let mut out = Vec::new();
            for (w, &n) in cuts.windows(2).zip(parts) {
                if let [a, b] = w {
                    for k in 0..n {
                        out.push(a + (b - a) * (k as f64) / (n as f64));
                    }
                }
            }
            out.extend(cuts.last().copied());
            out
        };
        grid.us = split(&us, &parts_u);
        grid.vs = split(&vs, &parts_v);
        if (grid.us.len() - 1) * (grid.vs.len() - 1) > MAX_CELLS {
            return None;
        }
        for wv in grid.vs.windows(2) {
            for wu in grid.us.windows(2) {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let m = bend_split(
                    net,
                    Point2::new(*u0, *v0),
                    Point2::new(*u1, *v1),
                    scale,
                    turn,
                    DEPTH,
                )?;
                grid.m.push(m);
            }
        }
        Some(grid)
    }

    /// The cells' indices `[lo, hi)` along one axis that meet `[a, b]`.
    fn range(cuts: &[f64], a: f64, b: f64) -> (usize, usize) {
        let n = cuts.len().saturating_sub(1);
        let lo = cuts
            .partition_point(|&c| c <= a)
            .saturating_sub(1)
            .min(n.saturating_sub(1));
        let hi = cuts
            .partition_point(|&c| c < b)
            .clamp(lo + 1, n.max(lo + 1));
        (lo, hi)
    }

    /// The largest bounds over the cells meeting the box `[lo, hi]`, `grow` more cells each
    /// way.
    fn bend_at(&self, lo: Point2, hi: Point2, grow: usize) -> Bend {
        let (i0, i1) = Self::range(&self.us, lo.x, hi.x);
        let (j0, j1) = Self::range(&self.vs, lo.y, hi.y);
        let nu = self.us.len().saturating_sub(1);
        let nv = self.vs.len().saturating_sub(1);
        let (i0, i1) = (i0.saturating_sub(grow), (i1 + grow).min(nu));
        let (j0, j1) = (j0.saturating_sub(grow), (j1 + grow).min(nv));
        let mut out = Bend { m: 0.0, turn: 0.0 };
        for j in j0..j1 {
            for i in i0..i1 {
                let b = self.m.get(j * nu + i).copied().unwrap_or(Bend {
                    m: f64::INFINITY,
                    turn: f64::INFINITY,
                });
                out = Bend {
                    m: out.m.max(b.m),
                    turn: out.turn.max(b.turn),
                };
            }
        }
        out
    }

    /// The lattice side `bend` allows, in the scaled `uv`: [`SIDE`] of the equilateral side
    /// whose enclosing radius holds the chord, and of the side over which the normal turns
    /// the angle bound, within the edge-length bound.
    fn side(&self, bend: Bend) -> f64 {
        let room = self.chord - 2.0 * self.delta;
        let m = bend.m;
        let mut s = if m > 0.0 {
            SIDE * sqrt(3.0) * sqrt(2.0 * room / m)
        } else {
            f64::INFINITY
        };
        if let Some(a) = self.angle
            && bend.turn > 0.0
        {
            s = s.min(SIDE * a / bend.turn);
        }
        if let Some(e) = self.edge {
            s = s.min(SIDE * e);
        }
        s
    }

    /// [`Grid::side`] at `bend`, or the box's span where that is not finite.
    fn side_or_span(&self, bend: Bend) -> f64 {
        let s = self.side(bend);
        // a face with no bend (a flat net) still needs a finite span
        if s.is_finite() {
            s
        } else {
            let (a, b) = self.scale;
            ((self.hi.x - self.lo.x) * a).max((self.hi.y - self.lo.y) * b)
        }
    }

    /// How many steps a pole's line from `a` to `b` is cut into.
    pub(crate) fn pole_steps(&self, a: Point2, b: Point2) -> f64 {
        let (su, sv) = self.scale;
        let d = hypot((b.x - a.x) * su, (b.y - a.y) * sv);
        let lo = Point2::new(a.x.min(b.x), a.y.min(b.y));
        let hi = Point2::new(a.x.max(b.x), a.y.max(b.y));
        (d / self.side_or_span(self.bend_at(lo, hi, 1))).max(2.0)
    }

    /// The bound on triangle `t`'s distance from the surface, or `None` when it fails a test
    /// and needs a point inside.
    pub(crate) fn bound(&self, surface: &Surface, t: &Corners) -> Option<f64> {
        self.bound_in(surface, t).ok()
    }

    fn bound_in(&self, surface: &Surface, t: &Corners) -> Result<f64, &'static str> {
        let [a, b, c] = t.at;
        let n = (b - a).cross(c - a);
        let g = middle(t.uv, t.pole);
        let ns = surface
            .normal(g, [Approach::Above; 2])
            .ok_or("normal")?
            .as_vec();
        if n.dot(ns) <= 0.0 {
            return Err("fold");
        }
        if let Some(e) = self.edge {
            let longest = [(b - a), (c - b), (a - c)]
                .iter()
                .map(|v| v.length_squared())
                .fold(0.0, f64::max);
            if longest > e * e * (1.0 + SLACK) {
                return Err("edge");
            }
        }
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in t.uv {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let r2 = self.enclosing(t.uv);
        let long2 = self.longest_squared(t.uv);
        if let Some(out) = self.within(self.bend_at(lo, hi, 0), self.delta, r2, long2) {
            return Ok(out);
        }
        // The cells' bounds are too loose for this triangle: its own box's.
        let (net, delta) = net_of(surface, lo, hi).ok_or("net")?;
        let bend = bend_over(net, lo, hi, self.scale, self.angle.is_some()).ok_or("bend")?;
        self.within(bend, delta, r2, long2).ok_or("sag")
    }

    /// The sag of a triangle of squared enclosing radius `r2` and squared longest side
    /// `long2` (scaled `uv`) under `bend`, when it holds the chord and the normal turns at most
    /// the angle bound along each side.
    fn within(&self, bend: Bend, delta: f64, r2: f64, long2: f64) -> Option<f64> {
        let sag = 0.5 * bend.m * r2 + 2.0 * delta;
        if !(sag.is_finite() && sag <= self.chord * (1.0 + SLACK)) {
            return None;
        }
        if let Some(a) = self.angle {
            let turn = bend.turn * sqrt(long2);
            if turn.is_nan() || turn > a * (1.0 + SLACK) {
                return None;
            }
        }
        Some(sag)
    }

    /// The squared longest side of the `uv` triangle, scaled.
    fn longest_squared(&self, uv: [Point2; 3]) -> f64 {
        let (su, sv) = self.scale;
        let xy = uv.map(|p| Point2::new(p.x * su, p.y * sv));
        let d = |p: Point2, q: Point2| (q.x - p.x) * (q.x - p.x) + (q.y - p.y) * (q.y - p.y);
        d(xy[0], xy[1]).max(d(xy[1], xy[2])).max(d(xy[2], xy[0]))
    }

    /// The squared radius of the smallest circle enclosing the `uv` triangle, scaled.
    fn enclosing(&self, uv: [Point2; 3]) -> f64 {
        let (su, sv) = self.scale;
        let xy = uv.map(|p| Point2::new(p.x * su, p.y * sv));
        let d = |p: Point2, q: Point2| (q.x - p.x) * (q.x - p.x) + (q.y - p.y) * (q.y - p.y);
        let sides = [d(xy[0], xy[1]), d(xy[1], xy[2]), d(xy[2], xy[0])];
        let (u, v) = (xy[1] - xy[0], xy[2] - xy[0]);
        let cr = u.x * v.y - u.y * v.x;
        enclosing_squared(sides, cr * cr)
    }

    /// The face's inner points: a staggered lattice in each knot span of its box, at the
    /// side the span's `M` allows, each point clear of the boundary.
    pub(crate) fn lattice(&self, surface: &Surface, s: &mut Points) -> Result<(), f64> {
        let (su, sv) = self.scale;
        let nu = self.us.len().saturating_sub(1);
        let mut count = 0.0;
        let mut near: Vec<[u32; 2]> = Vec::new();
        for (j, wv) in self.vs.windows(2).enumerate() {
            // The boundary segments that reach this row of cells, for its rows' crossings.
            if let [v0, v1] = wv {
                near.clear();
                for &[a, b] in &s.segments {
                    let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
                        continue;
                    };
                    if p.y.max(q.y) >= *v0 && p.y.min(q.y) <= *v1 {
                        near.push([a, b]);
                    }
                }
            }
            for (i, wu) in self.us.windows(2).enumerate() {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let Some(&m) = self.m.get(j * nu + i) else {
                    continue;
                };
                let side = self.side(m);
                if !side.is_finite() {
                    continue;
                }
                let (du, dv) = (side / su, ROW * side / sv);
                let (nu, nv) = (((u1 - u0) / du).ceil(), ((v1 - v0) / dv).ceil());
                count += nu * nv;
                if count.is_nan() || count >= MAX_POINTS {
                    return Err(count);
                }
                let (du, dv) = ((u1 - u0) / nu, (v1 - v0) / nv);
                let (cu, cv) = (CLEAR * du, CLEAR * dv);
                let mut row = 0.0;
                while row < nv {
                    let y = v0 + (row + 0.5) * dv;
                    for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
                        if let Some(buf) = s.cross.get_mut(c) {
                            buf.clear();
                        }
                        crossings_of(s, &near, yy, c);
                    }
                    let shift = if (row as u64).is_multiple_of(2) {
                        0.25
                    } else {
                        0.75
                    };
                    let mut k = 0.0;
                    while k < nu {
                        let x = u0 + (k + shift) * du;
                        if s.cross.iter().all(|xs| inside(xs, x, cu)) {
                            let uv = Point2::new(x, y);
                            s.push(uv, surface.point(uv), None, false);
                        }
                        k += 1.0;
                    }
                    row += 1.0;
                }
            }
        }
        Ok(())
    }
}

/// The per-axis scale of `uv` that makes it about isometric at the box's centre: each axis's
/// chord across the box through the centre over its parameter span, 1 where that is 0.
fn scale(surface: &Surface, lo: Point2, hi: Point2) -> Option<(f64, f64)> {
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let along = |a: Point2, b: Point2, span: f64| {
        let n = 8;
        let mut len = 0.0;
        let mut prev = surface.point(a);
        for k in 1..=n {
            let f = f64::from(k) / f64::from(n);
            let p = surface.point(Point2::new(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f));
            len += (p - prev).length();
            prev = p;
        }
        let s = len / span;
        if s.is_finite() && s > 0.0 { s } else { 1.0 }
    };
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    if !(du > 0.0 && dv > 0.0) {
        return None;
    }
    let su = along(Point2::new(lo.x, mid.y), Point2::new(hi.x, mid.y), du);
    let sv = along(Point2::new(mid.x, lo.y), Point2::new(mid.x, hi.y), dv);
    Some((su, sv))
}

/// The largest edge-parameter step over `[lo, hi]` that keeps the pcurve `curve`'s segments
/// within `side` in the face's scaled `uv`, from enclosures of its first derivative over
/// sixteen pieces: the least step over them.
pub(crate) fn step(grid: &Grid, curve: &scx_curve::Curve2, lo: f64, hi: f64) -> f64 {
    let (su, sv) = grid.scale;
    let n = 16;
    let mut out = f64::INFINITY;
    for k in 0..n {
        let a = lo + (hi - lo) * f64::from(k) / f64::from(n);
        let b = lo + (hi - lo) * f64::from(k + 1) / f64::from(n);
        if a.partial_cmp(&b) != Some(core::cmp::Ordering::Less) {
            continue;
        }
        let j = curve.enclose_jet_over(a, b);
        let [d] = j.d;
        let p = j.point;
        let side = grid.side_or_span(grid.bend_at(
            Point2::new(p.x.lo, p.y.lo),
            Point2::new(p.x.hi, p.y.hi),
            1,
        ));
        let q = hypot(d.x.mag() * su, d.y.mag() * sv) * (1.0 + 4.0 * f64::EPSILON);
        if q > 0.0 {
            out = out.min(side / q);
        }
    }
    out
}

/// The `x` where the segments `near` cross the line at `y`, ascending, into `s.cross[c]`.
fn crossings_of(s: &mut Points, near: &[[u32; 2]], y: f64, c: usize) {
    let Points { uv, cross, .. } = s;
    let Some(buf) = cross.get_mut(c) else {
        return;
    };
    for &[a, b] in near {
        let (Some(p), Some(q)) = (uv.get(a as usize), uv.get(b as usize)) else {
            continue;
        };
        if (p.y > y) != (q.y > y) {
            buf.push(p.x + (y - p.y) * (q.x - p.x) / (q.y - p.y));
        }
    }
    buf.sort_unstable_by(f64::total_cmp);
}
