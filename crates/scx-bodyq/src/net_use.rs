// Written for solidcorex. Apache-2.0.
//! A face's normal along an edge read from the edge's use on that face: the use's pcurve
//! `(u(t), v(t))` on the edge's own parameter, and the face's NURBS form at it (the pin's
//! `query::tangent_edge::Use`). It is what [`tangent_all_along`](crate::tangent_all_along)
//! reads where a face has no closed-form normal field ([`crate::along`]): a NURBS face, or a
//! blend, whose surface is its placed net exactly ([`scx_surface::Procedural::exact_net`]).
//!
//! **The normal.** The face's natural normal at the pcurve's point is `S_u x S_v`; the face's
//! orientation across the edge turns it as it turns an analytic face's field. Nothing is
//! sampled: at a parameter the pcurve's point is enclosed and the net's partials over that
//! box ([`NurbsSurface::partials_over_continued`](scx_nurbs_surface::NurbsSurface::partials_over_continued)); over a piece both are Taylor models.
//!
//! **Over a piece.** The pcurve over the piece is a Taylor model in the piece's variable
//! ([`Span`]), as the edge's curve is. Where its `(u, v)` box meets no interior knot line
//! of the net, the net is one rational polynomial over the box, and `S_u` (and `S_v`) is its
//! Taylor polynomial about the box's middle point `c`, to total order 5 in `(du, dv) =
//! (u - c_u, v - c_v)`, plus the order-6 Lagrange remainder, its partials enclosed over the
//! whole box (the box is convex and holds `c`, so every point between them is in it). The
//! pcurve's `du`, `dv` models substituted give `S_u` and `S_v` along the piece. Where the box
//! does meet an interior knot line (the pcurve crosses it, or runs along it), the piece is
//! bounded directly: the partials over the box, cut at its knot lines, and their hull, as the
//! pin bounds a piece over its cells. Halving a crossing's piece shrinks that box.
//!
//! **Along a knot line.** A pcurve that holds a coordinate exactly (a line along an axis, a
//! NURBS curve whose control points share it: a fillet's end, a face cut at a knot of its
//! net) keeps it exactly, not a rounding either side, so its box lies on the line and in
//! the cell on the face's side of it: the face lies left of its loops in uv, and that side is
//! read from the use's direction. Where the net is only continuous across that line (a
//! blend's net run on past the face), the other side's polynomial is not the face's.
//!
//! **Past the net's domain.** A pcurve may end a rounding past the net's domain (a fillet's
//! end): the end piece is continued there, as the net's evaluator continues it
//! ([`scx_nurbs::KnotVector::span`]).

use scx_curve::Curve2;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::along::{N, Num, Span, Tm};

/// The total order of the partials a piece's model reads: `S_u` and `S_v` to order `N - 1`
/// at the middle, and their order-`N` remainder over the box.
const ORDER: usize = N + 1;

/// One use of the edge on a face read through its NURBS form.
pub(crate) struct NetUse<'a> {
    net: &'a NurbsSurface<3>,
    pcurve: &'a Curve2,
    /// `1` where the face's oriented normal across the edge is its natural one, `-1` where
    /// it is turned.
    sign: f64,
    /// The side of each knot line the face lies on, where its pcurve runs along one: the
    /// span a knot picks ([`KnotVector::span`](scx_nurbs::KnotVector::span)).
    side: [Approach; 2],
    /// The coordinate the pcurve holds exactly, if it holds one (an iso-line: a line along
    /// an axis, or a NURBS curve whose control points share it).
    iso: [Option<f64>; 2],
}

impl<'a> NetUse<'a> {
    /// The NURBS form a face's normal is read on: a NURBS surface, or a blend's placed net
    /// (its points are the net's); `None` for any other surface.
    pub(crate) fn net_of(surface: &Surface) -> Option<&NurbsSurface<3>> {
        match surface {
            Surface::Nurbs(n) => Some(n),
            Surface::Procedural(p) => p.exact_net(),
            _ => None,
        }
    }

    /// The use of a face on `net` with its pcurve over `interval`, run in `sense` along its
    /// loop, its natural normal times `sign`.
    ///
    /// The face lies on the left of its loops in uv (outer loops counter-clockwise, inner
    /// ones clockwise, seen from the front): left of the pcurve's direction at its middle,
    /// turned by `sense`. Along a knot line that is the side whose span the net is read on:
    /// past a line where the net is only continuous, the other span is not the face's.
    pub(crate) fn new(
        net: &'a NurbsSurface<3>,
        pcurve: &'a Curve2,
        interval: Extent1d,
        sense: Sense,
        sign: f64,
    ) -> Self {
        let j = pcurve.jet_over::<f64, 1>(interval.mid(), Approach::Above);
        let [d] = j.d;
        let s = sense.sign();
        // the left normal of the use's direction (s du, s dv): (-s dv, s du)
        let pick = |x: f64| {
            if x < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        Self {
            net,
            pcurve,
            sign,
            side: [pick(-s * d.y), pick(s * d.x)],
            iso: iso(pcurve),
        }
    }

    /// The pcurve's interior knots strictly inside `(lo, hi)`: where its polynomial changes.
    pub(crate) fn knots(&self, lo: f64, hi: f64) -> Vec<f64> {
        match self.pcurve {
            Curve2::Nurbs(n) => n
                .knots()
                .iter()
                .copied()
                .filter(|&k| k > lo && k < hi)
                .collect(),
            _ => Vec::new(),
        }
    }

    /// The oriented unit normal at the pcurve's point at `t`, enclosed; `None` where the
    /// enclosure does not keep `S_u x S_v` from 0 (a pole) or cannot be had.
    pub(crate) fn normal_at(&self, t: f64) -> Option<Vec3<Ivl>> {
        let uv = self.pcurve.point_over(Ivl::from(t));
        let [iu, iv] = self.iso;
        let u = iu.map_or(uv.x, Ivl::from);
        let v = iv.map_or(uv.y, Ivl::from);
        self.oriented(self.cross_over_box([u, v])?)
    }

    /// `S_u x S_v` over the box `uv`, enclosed: on its one cell's polynomial where it lies in
    /// one ([`NetUse::cell`]), else over its cells and their hull.
    fn cross_over_box(&self, uv: [Ivl; 2]) -> Option<Vec3<Ivl>> {
        let j = match self.cell(uv) {
            Some(cell) => self.net.partials_over_piece::<1>(cell, uv, About::Middle),
            None => self.net.partials_over_continued::<1>(uv, 0, About::Middle),
        }
        .ok()?;
        let (su, sv) = (v3(j.get(1, 0)?), v3(j.get(0, 1)?));
        Some(su.cross(sv))
    }

    /// The oriented unit normal over the piece `[lo, hi]` as Taylor models in its variable
    /// ([`Span`]); `None` where they cannot be had or do not keep `S_u x S_v` from 0.
    pub(crate) fn normal_over(&self, lo: f64, hi: f64) -> Option<Vec3<Tm>> {
        let span = Span::of(lo, hi);
        let at = self
            .pcurve
            .jet_over::<Ivl, N>(Ivl::from(span.m), Approach::Above);
        let over = self
            .pcurve
            .jet_over::<Ivl, N>(Ivl::new(lo, hi), Approach::Above);
        // derivative k of the pcurve at the middle (k = 0 its point), as [u, v]
        let der = |k: usize| -> Option<[Ivl; 2]> {
            if k == 0 {
                Some([at.point.x, at.point.y])
            } else {
                at.d.get(k - 1).map(|d| [d.x, d.y])
            }
        };
        let r = over.d.get(N - 1)?;
        let u = span.model(|k| der(k).map(|[x, _]| x), r.x)?;
        let v = span.model(|k| der(k).map(|[_, y]| y), r.y)?;
        // a coordinate the pcurve holds exactly stays on its line, not a rounding either side
        let [iu, iv] = self.iso;
        let (u, v) = (iu.map_or(u, Tm::num), iv.map_or(v, Tm::num));
        let ur = iu.map_or_else(|| u.range(), Ivl::from);
        let vr = iv.map_or_else(|| v.range(), Ivl::from);
        if !(ur.lo.is_finite() && ur.hi.is_finite() && vr.lo.is_finite() && vr.hi.is_finite()) {
            return None;
        }
        let n = if let Some(cell) = self.cell([ur, vr]) {
            self.cross_over_cell(cell, u, v, [ur, vr])?
        } else {
            let n = self.cross_over_box([ur, vr])?;
            Vec3::new(Tm::of(n.x), Tm::of(n.y), Tm::of(n.z))
        };
        self.oriented(n)
    }

    /// `n` made a unit vector and turned to the face's orientation; `None` where its length
    /// is not proved positive.
    fn oriented<T: Num>(&self, n: Vec3<T>) -> Option<Vec3<T>> {
        let inv = n.dot(n).root()?.inv()?;
        Some(n * (inv * T::num(self.sign)))
    }

    /// The spans `[u, v]` of the one cell of the net the box lies in: no interior knot line
    /// strictly inside either range (the end spans continue past the domain); a range on a
    /// knot line takes the face's side of it. `None` where the box meets one.
    fn cell(&self, uv: [Ivl; 2]) -> Option<[usize; 2]> {
        let span = |axis: ParamAxis, r: Ivl, side: Approach| -> Option<usize> {
            let kv = self.net.knot_vector(axis);
            let d = kv.domain();
            let crossed = kv
                .knots()
                .iter()
                .any(|&k| k > d.min() && k < d.max() && k > r.lo && k < r.hi);
            if crossed {
                return None;
            }
            kv.span(0.5 * (r.lo + r.hi), side).ok()
        };
        let [su, sv] = self.side;
        Some([
            span(ParamAxis::U, uv[0], su)?,
            span(ParamAxis::V, uv[1], sv)?,
        ])
    }

    /// `S_u x S_v` along the piece where its pcurve models `u`, `v` stay in the cell `cell`
    /// over the box `uv`: each partial's Taylor polynomial about the box's middle point in
    /// `(du, dv)`, its order-`N` terms over the whole box.
    fn cross_over_cell(&self, cell: [usize; 2], u: Tm, v: Tm, uv: [Ivl; 2]) -> Option<Vec3<Tm>> {
        let [ur, vr] = uv;
        let c = [0.5 * (ur.lo + ur.hi), 0.5 * (vr.lo + vr.hi)];
        let mid = self
            .net
            .partials_over_piece::<ORDER>(cell, [Ivl::from(c[0]), Ivl::from(c[1])], About::Middle)
            .ok()?;
        let wide = self
            .net
            .partials_over_piece::<ORDER>(cell, uv, About::Middle)
            .ok()?;
        let du = u - Tm::num(c[0]);
        let dv = v - Tm::num(c[1]);
        let powers = |d: Tm| -> Vec<Tm> {
            core::iter::successors(Some(Tm::num(1.0)), |p| Some(*p * d))
                .take(N + 1)
                .collect()
        };
        let (pu, pv) = (powers(du), powers(dv));
        // S^(a + da, b + db) summed over a + b <= N, each over a! b!
        let partial = |da: usize, db: usize| -> Option<Vec3<Tm>> {
            let zero = Tm::num(0.0);
            let mut sum = Vec3::new(zero, zero, zero);
            for a in 0..=N {
                for b in 0..=(N - a) {
                    let jet = if a + b < N { &mid } else { &wide };
                    let d = v3(jet.get(a + da, b + db)?);
                    let f = Ivl::from(1.0) / (factorial(a) * factorial(b));
                    let w = *pu.get(a)? * *pv.get(b)? * Tm::of(f);
                    sum = sum + Vec3::new(w * Tm::of(d.x), w * Tm::of(d.y), w * Tm::of(d.z));
                }
            }
            Some(sum)
        };
        let su = partial(1, 0)?;
        let sv = partial(0, 1)?;
        Some(su.cross(sv))
    }
}

/// The coordinates `pcurve` holds exactly, `[u, v]`.
fn iso(pcurve: &Curve2) -> [Option<f64>; 2] {
    match pcurve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            [(d.x == 0.0).then_some(o.x), (d.y == 0.0).then_some(o.y)]
        }
        Curve2::Nurbs(n) => {
            let held = |k: usize| {
                let first = n.points().first()?.get(k).copied()?;
                n.points()
                    .iter()
                    .all(|p| p.get(k) == Some(&first))
                    .then_some(first)
            };
            [held(0), held(1)]
        }
        _ => [None, None],
    }
}

/// `k!` as an exact interval (`k <= N`).
fn factorial(k: usize) -> Ivl {
    Ivl::from((1..=k).fold(1.0, |f, i| f * i as f64))
}

/// A partial's coordinates as a vector.
fn v3(p: [Ivl; 3]) -> Vec3<Ivl> {
    let [x, y, z] = p;
    Vec3::new(x, y, z)
}
