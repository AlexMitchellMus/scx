// Written for solidcorex. Apache-2.0.
//! A band along a pcurve that is not a side of the face's box (row `PF1603`; the `band`
//! module doc, "Tubes").
//!
//! The band is a chain of uv boxes along the pcurve, one per piece of the edge's cut. Each
//! piece `k` has a cross direction `d` (uv), whose image at the piece's middle is the
//! surface's direction across the edge into the face, scaled to unit length. Its box is
//! the hull of the pcurve's enclosure over the piece moved `w d` into the face and `w d` out
//! of it: the outer half holds no face point (below), so it drops out of every ask. With `l(x) = x × d` and `g(t) = σ l(p(t))` for the use's sense `σ`:
//!
//! - **Every point of the box is `p(t) + s d`** for one `t` inside a range `T` of whole
//!   pieces about the piece: `σ (p' × d) > 0` over `T` and one piece past each end (so `g`
//!   is strictly increasing there), and `g` of the box lies strictly between `g` at `T`'s
//!   ends. Then `l(q) = l(p(t))` has one root `t` in `T` for each `q` of the box, and
//!   `q - p(t)` is along `d`: exactly, with no slack.
//! - **Every face point of the box has `s >= 0`.** The loops run counter-clockwise about the
//!   surface's natural normal, so the face lies left of `σ p'`, and `σ (p' × d) > 0` puts
//!   `d` on that side at every `t` of `T`. The segment from `p(t)` to `q` lies in the hull
//!   `H` of the box and the pcurve's enclosures over `T`, and keeps `l = l(q)`. No other
//!   piece of the face's boundary, as its tree (scx-brep `boundary`) reads it, meets it:
//!   every other use's pcurve piece, collapsed point and gap piece between consecutive uses,
//!   and the edge's own outside `T` and the pieces past its ends, is proved off `H`
//!   or off `l`'s range over the box (the own pieces past `T`'s ends have `g` outside it by
//!   the monotony). So a segment with `s < 0` meets the boundary only at `p(t)`, not at a
//!   vertex (`t` is inside `T`), and leaves on the side away from the face. A face on a
//!   surface closed in either direction has no tube (its region is read with lifts by whole
//!   periods, which this does not follow), and the face's own point test must answer
//!   Outside at a point of the far half, or the piece is not banded.
//! - **The proof's data**: the partial into the band, `J d`, enclosed over `H` (the mean
//!   value theorem along the segment); the edge parameters `T`; slack 0. The band module's
//!   Cramer and sided bounds then hold for the face points as they do for a side band.
//!
//! A piece whose box fails either claim is not banded. Pieces may drop only in a run at
//! each end of the edge (where another edge of the loop comes in at the vertex), each at
//! most [`END_RUN`] of the pieces; otherwise the tube is not taken at this count.

use scx_brep::{EdgeUse, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::{Piece, WIDEST, axes};

/// The most pieces, as a share of the count, that may drop from the tube at each end of the
/// edge. A choice of method: the dropped ends are asked with the rest of the box.
const END_RUN: usize = 8;

/// A tube's pieces for the proof and its uv boxes for the asks, disjoint.
pub(super) type Laid = (Vec<Piece>, Vec<Extent2d>);

/// The budget ran out.
pub(super) struct Spent;

/// One face's tube: its surface and pcurve, as the pair is asked.
pub(super) struct Tube<'a> {
    pub(super) face: Face<'a>,
    pub(super) surface: &'a Surface,
    pub(super) pcurve: &'a Curve2,
    /// The shared edge's use on the face.
    pub(super) own: &'a EdgeUse,
    /// `+1` for a forward use, `-1` for a reversed one.
    pub(super) sense: f64,
    /// The band's reach from the edge, in mm.
    pub(super) reach: f64,
    /// The face's uv box.
    pub(super) bx: Extent2d,
}

/// The cut of `[t0, t1]` into `n` equal pieces.
fn cut((t0, t1): (f64, f64), n: usize) -> impl Fn(usize) -> f64 {
    move |k| {
        if k >= n {
            t1
        } else {
            t0 + (t1 - t0) * (k as f64 / n as f64)
        }
    }
}

fn uv_box(p: Point2<Ivl>) -> Option<Extent2d> {
    Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
}

/// `σ (x × d)` over the box `b`.
fn g_of(b: Extent2d, d: Vec2, sense: f64) -> Ivl {
    let (x, y) = (
        Ivl::new(b.x_min(), b.x_max()),
        Ivl::new(b.y_min(), b.y_max()),
    );
    (x * Ivl::from(d.y) - y * Ivl::from(d.x)) * Ivl::from(sense)
}

impl Tube<'_> {
    /// The cross direction at parameter `m` (module doc), scaled so its image is of unit
    /// length; `None` where the surface's first form is singular there. Point evaluation:
    /// any direction would do, the claims about it are proved.
    fn cross_at(&self, m: f64) -> Option<Vec2> {
        let at = self.pcurve.point(m);
        let pd = self.pcurve.enclose_jet_over(m, m).d[0];
        let pd = Vec2::new(pd.x.mid(), pd.y.mid());
        let uv = Extent2d::from_point(at)?;
        let [ax, ay, az] = axes().map(|a| self.surface.along(a, uv));
        let (ax, ay, az) = (ax?, ay?, az?);
        let su = Vec3::new(ax.du.mid(), ay.du.mid(), az.du.mid());
        let sv = Vec3::new(ax.dv.mid(), ay.dv.mid(), az.dv.mid());
        let tangent = su * pd.x + sv * pd.y;
        let across = su.cross(sv).cross(tangent);
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        let (ru, rv) = (su.dot(across), sv.dot(across));
        let d = Vec2::new((g * ru - f * rv) / det, (e * rv - f * ru) / det);
        let len = (su * d.x + sv * d.y).length();
        let d = Vec2::new(d.x / len, d.y / len);
        if !(d.x.is_finite() && d.y.is_finite()) || (d.x == 0.0 && d.y == 0.0) {
            return None;
        }
        // Into the face: left of the use's direction.
        let left = self.sense * (pd.x * d.y - pd.y * d.x);
        Some(if left < 0.0 { Vec2::new(-d.x, -d.y) } else { d })
    }

    /// The tube's pieces for the cut into `n` (module doc) and their uv boxes, made
    /// disjoint for the asks; `Ok(None)` when the tube is not taken at this count, `Err`
    /// when the budget runs out.
    pub(super) fn pieces(
        &self,
        span: (f64, f64),
        n: usize,
        far: &mut f64,
        budget: &mut Budget,
    ) -> Result<Option<Laid>, Spent> {
        let cut = cut(span, n);
        // The pcurve's enclosure over each piece, and the derivative's.
        let mut encl = Vec::with_capacity(n);
        let mut jets = Vec::with_capacity(n);
        for k in 0..n {
            budget.charge(1).map_err(|_| Spent)?;
            let Some(e) = uv_box(self.pcurve.enclose_over(cut(k), cut(k + 1))) else {
                return Ok(None);
            };
            encl.push(e);
            jets.push(self.pcurve.enclose_jet_over(cut(k), cut(k + 1)).d[0]);
        }
        // The rest of the face's boundary as its tree reads it (scx-brep `boundary`): the
        // other uses' pcurves cut into pieces of their own, collapsed points, and the
        // straight gap pieces joining one use's end to the next one's start.
        let mut others: Vec<Extent2d> = Vec::new();
        for l in self.face.loops() {
            let ends: Vec<[Point2<Ivl>; 2]> = l
                .uses()
                .map(|u| match u.geom() {
                    UseGeom::Point(p) => {
                        let p = Point2::new(Ivl::from(p.x), Ivl::from(p.y));
                        [p, p]
                    }
                    UseGeom::Pcurve { curve, interval } => {
                        let (a, b) = (interval.min(), interval.max());
                        let (pa, pb) = (curve.enclose_over(a, a), curve.enclose_over(b, b));
                        if u.sense() == scx_num::frame::Sense::Forward {
                            [pa, pb]
                        } else {
                            [pb, pa]
                        }
                    }
                })
                .collect();
            for (k, [_, end]) in ends.iter().enumerate() {
                let Some(&[start, _]) = ends.get((k + 1) % ends.len()) else {
                    return Ok(None);
                };
                let gap = uv_box(*end).zip(uv_box(start)).map(|(x, y)| x.union(y));
                let Some(gap) = gap else {
                    return Ok(None);
                };
                others.push(gap);
            }
            for u in l.uses() {
                if core::ptr::eq(u.record(), self.own) {
                    continue;
                }
                match u.geom() {
                    UseGeom::Point(p) => others.extend(Extent2d::from_point(*p)),
                    UseGeom::Pcurve { curve, interval } => {
                        let c = self::cut((interval.min(), interval.max()), n);
                        for j in 0..n {
                            budget.charge(1).map_err(|_| Spent)?;
                            let Some(e) = uv_box(curve.enclose_over(c(j), c(j + 1))) else {
                                return Ok(None);
                            };
                            others.push(e);
                        }
                    }
                }
            }
        }
        let at = |k: usize| self.pcurve.enclose_over(cut(k), cut(k));
        let mut kept: Vec<Option<(Piece, Extent2d)>> = Vec::with_capacity(n);
        for k in 0..n {
            budget.charge(1).map_err(|_| Spent)?;
            kept.push(self.piece(k, n, &cut, &encl, &jets, &others, &at, far));
        }
        let first = kept.iter().position(Option::is_some);
        let last = kept.iter().rposition(Option::is_some);
        let (Some(first), Some(last)) = (first, last) else {
            return Ok(None);
        };
        let run = n.div_ceil(END_RUN);
        if first > run
            || n - 1 - last > run
            || kept
                .get(first..=last)
                .is_none_or(|k| k.iter().any(Option::is_none))
        {
            return Ok(None);
        }
        let mut pieces = Vec::with_capacity(last + 1 - first);
        let mut boxes: Vec<Extent2d> = Vec::new();
        for (p, b) in kept.into_iter().flatten() {
            let fresh = boxes.iter().fold(vec![b], |left, &done| {
                left.into_iter()
                    .flat_map(|x| super::super::corner::less(x, done))
                    .collect()
            });
            boxes.extend(fresh);
            pieces.push(p);
        }
        Ok(Some((pieces, boxes)))
    }

    /// Piece `k`'s proof data and box (module doc); `None` when a claim fails.
    #[allow(clippy::too_many_arguments)]
    fn piece(
        &self,
        k: usize,
        n: usize,
        cut: &impl Fn(usize) -> f64,
        encl: &[Extent2d],
        jets: &[Vec2<Ivl>],
        others: &[Extent2d],
        at: &impl Fn(usize) -> Point2<Ivl>,
        far: &mut f64,
    ) -> Option<(Piece, Extent2d)> {
        let d = self.cross_at(0.5 * (cut(k) + cut(k + 1)))?;
        // The band's width along `d`, cut to the widest share of the face's box.
        let mut w = self.reach;
        if d.x != 0.0 {
            w = w.min(WIDEST * self.bx.x_length() / d.x.abs());
        }
        if d.y != 0.0 {
            w = w.min(WIDEST * self.bx.y_length() / d.y.abs());
        }
        let w = w * (1.0 - 8.0 * f64::EPSILON);
        let e = *encl.get(k)?;
        // The box's hull of the oblique strip reaches `2 w |d_u d_v|` further along `l` than
        // the piece: kept within the piece's own reach along it, so `T` stays a few pieces.
        let reach_l = g_of(e, d, self.sense);
        let skew = 2.0 * (d.x * d.y).abs();
        let w = if skew > 0.0 {
            w.min((reach_l.hi - reach_l.lo) / skew)
        } else {
            w
        };
        // Both sides of the pcurve: the far side holds no face point (module doc).
        let shift = |t: f64| {
            Extent2d::from_bounds(
                e.x_min() + t * d.x,
                e.y_min() + t * d.y,
                e.x_max() + t * d.x,
                e.y_max() + t * d.y,
            )
        };
        let b = shift(w)?.union(shift(-w)?);
        let gb = g_of(b, d, self.sense);
        let g =
            |p: Point2<Ivl>| (p.x * Ivl::from(d.y) - p.y * Ivl::from(d.x)) * Ivl::from(self.sense);
        // `T` = pieces `lo..hi`, grown a piece at a time on the side that falls short.
        let (mut lo, mut hi) = (k, k + 1);
        loop {
            let low_ok = g(at(lo)).hi < gb.lo;
            let high_ok = gb.hi < g(at(hi)).lo;
            if low_ok && high_ok {
                break;
            }
            if (!low_ok && lo == 0) || (!high_ok && hi == n) {
                return None;
            }
            if !low_ok {
                lo -= 1;
            }
            if !high_ok {
                hi += 1;
            }
        }
        // `g` strictly increasing over `T` and a piece past each end.
        let (lo1, hi1) = (lo.saturating_sub(1), (hi + 1).min(n));
        for j in lo1..hi1 {
            let p = jets.get(j)?;
            let c = (p.x * Ivl::from(d.y) - p.y * Ivl::from(d.x)) * Ivl::from(self.sense);
            if c.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
        }
        // `H`: the box and the pcurve over `T`.
        let h = encl.get(lo..hi)?.iter().fold(b, |h, x| h.union(*x));
        // No other piece of the boundary meets a segment (module doc).
        let clear = |x: &Extent2d| {
            let gx = g_of(*x, d, self.sense);
            x.are_disjoint(&h, 0.0) || gx.hi < gb.lo || gx.lo > gb.hi
        };
        if !encl
            .iter()
            .enumerate()
            .filter(|(j, _)| *j < lo1 || *j >= hi1)
            .all(|(_, x)| clear(x))
            || !others.iter().all(clear)
        {
            return None;
        }
        // The face's own point test agrees that the far side holds no face point.
        let m = self.pcurve.point(0.5 * (cut(k) + cut(k + 1)));
        let off = Point2::new(m.x - 0.5 * w * d.x, m.y - 0.5 * w * d.y);
        if self.face.contains_uv(off) != Some(scx_brep::UvSide::Outside) {
            return None;
        }
        // The partial into the band over `H`, and the piece's box in space.
        let mut across = [Ivl::from(0.0); 3];
        for (a, axis) in across.iter_mut().zip(axes()) {
            let s = self.surface.along(axis, h)?;
            *a = s.du * Ivl::from(d.x) + s.dv * Ivl::from(d.y);
        }
        let bx = self.surface.box_over(b)?;
        for c in [bx.min(), bx.max()] {
            *far = far.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
        }
        Some((
            Piece {
                bx,
                across: Vec3::new(across[0], across[1], across[2]),
                t: (cut(lo), cut(hi)),
                slack: 0.0,
            },
            b,
        ))
    }
}
