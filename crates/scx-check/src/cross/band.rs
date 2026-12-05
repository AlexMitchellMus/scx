// Written for solidcorex. Apache-2.0.
//! The band beside a creased shared edge (row `PF945`, the `cross` module doc, "The band").
//!
//! Two faces that meet at a crease along one shared edge lie within the coincidence of each
//! other over a strip either side of it, about `allowed / sin theta` wide for the crease angle
//! `theta`. The rim strip the general intersector is not asked about is far narrower, so the
//! sides of its pieces beside the edge run along the other surface within its tolerance,
//! where the seed solve has no isolated root and sweeps them to the resolution (seconds to
//! minutes a pair). So the pair is asked in three parts, chosen before any intersection is
//! asked: each face's box less a band of width `w` along the edge, against the other face's
//! box as the rim strips cut it; the band of the first against the second less its band; and
//! the two bands against each other, which this module proves hold no point of both faces
//! deeper than the allowance into either.
//!
//! **The proof.** The edge's pcurve on each face is a line of constant `u` (or `v`) at the
//! side of the face's box (to its enclosure's rounding, `off`, which the slack below carries
//! times the speed across), and the band is the box's strip from that side inward. A point of
//! both surfaces in the bands is `p = S_a(x, c_a + s) = S_b(y, c_b + s')`. By the mean value
//! theorem, coordinate by coordinate, `S_a(x, c_a + s) = S_a(x, c_a) + s alpha` with `alpha`
//! in the enclosure of `S_a`'s partial across the band over the band's piece, and so for
//! `b` with `beta`. `S_a(x, c_a)` is the image of the edge's pcurve at some `t` (or within
//! a piece's slack `d |S_x|` of one, where the pcurve's enclosure overshoots the parameters
//! it is known to reach), so it lies within the face's accuracy of the edge's point `C(t)`;
//! likewise `S_b(y, c_b)` of `C(t')`, and `C(t) - C(t') = (t - t') tau` with `tau` in the
//! enclosure of `C'` over both pieces' parameters. So `(t - t') tau - s alpha + s' beta` is
//! within `e`, the two accuracies, slacks and rounding, of zero, and where the determinant
//! of `[tau alpha beta]` excludes zero, Cramer's rule and Hadamard's bound give
//! `|s| <= |tau| e |beta| / |det|`. Then `p` lies within `|s| |alpha|` of `S_a(x, c_a)`, so
//! within that plus the accuracy and slack of face `a`'s boundary: `sd_a(p)` is no more.
//! A pair of pieces is settled when that bound on either face is within the allowance (an
//! exact edge gives `s = 0`: the faces meet on the edge alone), or when their boxes are
//! apart. The pieces are the edge's parameter cut into 8, 16, ... up to [`MAX_PIECES`]
//! equal parts; a band no count settles is not taken, and the pair is asked whole as
//! before. The choice is made from the geometry before anything is intersected, never
//! after a refusal.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

/// How many allowances apart, over `sin theta`, the band's far side is put from the other
/// face: far past the coincidence, so the intersector separates the band's sides from the
/// other surface in a few boxes even on bent walls (16 allowances left the turned square's
/// pair at 0.3 s, 256 at 0.09 s, 4096 at 0.02 s). A choice of method, not a tolerance: the
/// band is proved whatever its width, and a band the proof does not settle is not taken.
const APART: f64 = 4096.0;

/// The first count of pieces along the edge.
const FIRST_PIECES: usize = 8;

/// The most pieces along the edge: past it the band is not taken.
const MAX_PIECES: usize = 512;

/// The widest band, as a share of the box across it.
const WIDEST: f64 = 0.25;

/// A face's band along the shared edge: the strip of its uv box from the edge's side inward.
#[derive(Clone, Copy, Debug)]
pub(super) struct Band {
    /// 0 when the edge is a line of constant `u` (the band runs across `u`), 1 for `v`.
    across: usize,
    /// Whether the edge is at the box's high end in that direction.
    high: bool,
    /// The edge's constant coordinate, the box's side.
    side: f64,
    /// The band's width in uv.
    width: f64,
}

impl Band {
    fn across_of(self, bx: Extent2d) -> (f64, f64) {
        if self.across == 0 {
            (bx.x_min(), bx.x_max())
        } else {
            (bx.y_min(), bx.y_max())
        }
    }

    fn with_across(self, bx: Extent2d, lo: f64, hi: f64) -> Option<Extent2d> {
        if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        if self.across == 0 {
            Extent2d::from_bounds(lo, bx.y_min(), hi, bx.y_max())
        } else {
            Extent2d::from_bounds(bx.x_min(), lo, bx.x_max(), hi)
        }
    }

    /// The band's far side.
    fn far(self) -> f64 {
        if self.high {
            self.side - self.width
        } else {
            self.side + self.width
        }
    }

    /// `bx` less the band; `None` when nothing is left.
    pub(super) fn beyond(self, bx: Extent2d) -> Option<Extent2d> {
        let (lo, hi) = self.across_of(bx);
        if self.high {
            self.with_across(bx, lo, hi.min(self.far()))
        } else {
            self.with_across(bx, lo.max(self.far()), hi)
        }
    }

    /// The band's part of `bx`; `None` when there is none.
    pub(super) fn within(self, bx: Extent2d) -> Option<Extent2d> {
        let (lo, hi) = self.across_of(bx);
        if self.high {
            self.with_across(bx, lo.max(self.far()), hi)
        } else {
            self.with_across(bx, lo, hi.min(self.far()))
        }
    }

    /// The whole band of the box `bx`, from the side to the far side.
    fn whole(self, bx: Extent2d) -> Option<Extent2d> {
        let (a, b) = if self.high {
            (self.far(), self.side)
        } else {
            (self.side, self.far())
        };
        self.with_across(bx, a, b)
    }
}

/// One face's side of the proof.
struct Side<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    band: Band,
    /// The band's uv box.
    uv: Extent2d,
    /// The face's accuracy, in mm.
    acc: f64,
    /// How far the pcurve's images may lie from the side's, in mm: its enclosure's offset
    /// from the side times the speed across.
    off: f64,
}

/// A piece of a band.
struct Piece {
    /// Its certified box.
    bx: Extent3d,
    /// The enclosure of the partial across the band.
    across: Vec3<Ivl>,
    /// The edge parameters every point of its side is the pcurve's image at, or within
    /// `slack` of one.
    t: (f64, f64),
    /// How far its side's points may lie from the pcurve's images over `t`, in mm.
    slack: f64,
}

/// Upper bounds of `|S_u|` and `|S_v|` over `uv`: certified, from [`Surface::along`] on the
/// three axes; `None` where one is not finite.
pub(super) fn speeds(s: &Surface, uv: Extent2d) -> Option<[f64; 2]> {
    let mut sq = [Ivl::from(0.0); 2];
    for d in axes() {
        let a = s.along(d, uv)?;
        sq[0] = sq[0] + Ivl::from(a.du.mag()) * Ivl::from(a.du.mag());
        sq[1] = sq[1] + Ivl::from(a.dv.mag()) * Ivl::from(a.dv.mag());
    }
    let out = sq.map(|q| q.sqrt().hi);
    out.iter().all(|x| x.is_finite()).then_some(out)
}

fn axes() -> [Vec3; 3] {
    [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
}

/// The two faces' bands along their one shared edge when it is a crease whose pcurves are
/// sides of the faces' boxes and the bands are proved (module doc); `None` otherwise, and
/// the pair is asked whole. `boxes` are the faces' uv boxes, `accs` their accuracies in mm.
pub(super) fn banded(
    body: &Brep,
    faces: [Face<'_>; 2],
    boxes: [Extent2d; 2],
    shared: &[EdgeId],
    allowed: f64,
    accs: [f64; 2],
    budget: &mut Budget,
) -> Option<[Band; 2]> {
    let [e] = shared else {
        return None;
    };
    let edge = body.edge(*e)?;
    if edge.fins().len() != 2 {
        return None;
    }
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let theta = crate::crease(edge, body.resolution().zone().mm())?;
    let reach = APART * allowed / fmath::sin(theta);
    let (t0, t1) = (interval.min(), interval.max());
    let mut sides = Vec::with_capacity(2);
    for ((face, bx), acc) in faces.into_iter().zip(boxes).zip(accs) {
        let mut found = None;
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            if u.edge().id() == *e {
                found = Some(u);
            }
        }
        let found = found?;
        // The edge lies within the pcurve's recorded bound of its image, and within the
        // face's accuracy.
        let acc = found.bound().map_or(acc, |r| acc.max(r.acc.length().mm()));
        let UseGeom::Pcurve {
            curve: pcurve,
            interval: on,
        } = found.geom()
        else {
            return None;
        };
        if on.min() != t0 || on.max() != t1 {
            return None;
        }
        // The edge runs along a side of the box: across it the pcurve's enclosure lies within
        // `off` of the side (its rounding), which the pieces' slack carries.
        let p = pcurve.enclose_over(t0, t1);
        let across = usize::from(p.y.hi - p.y.lo < p.x.hi - p.x.lo);
        let (e, lo, hi) = if across == 0 {
            (p.x, bx.x_min(), bx.x_max())
        } else {
            (p.y, bx.y_min(), bx.y_max())
        };
        let gap = |c: f64| (e.hi - c).abs().max((e.lo - c).abs());
        let (high, c, off) = if gap(lo) <= gap(hi) {
            (false, lo, gap(lo))
        } else {
            (true, hi, gap(hi))
        };
        let surface = face.surface();
        let [su, sv] = speeds(surface, bx)?;
        let (speed, along_speed) = if across == 0 { (su, sv) } else { (sv, su) };
        let width = reach / speed * (1.0 - 8.0 * f64::EPSILON);
        if !(width.is_finite() && width > 0.0 && width <= WIDEST * (hi - lo) && off <= width) {
            return None;
        }
        // The edge runs the side's whole length: past its ends the band's points are no
        // image's, and the pieces' slack would hold that shortfall at any count (a triangle's
        // side in its box), so such a band is not tried.
        let (a, a0, a1) = if across == 0 {
            (p.y, bx.y_min(), bx.y_max())
        } else {
            (p.x, bx.x_min(), bx.x_max())
        };
        let short = (a.lo - a0).max(a1 - a.hi).max(0.0);
        if (Ivl::from(short) * Ivl::from(along_speed)).hi + acc >= allowed {
            return None;
        }
        let band = Band {
            across,
            high,
            side: c,
            width,
        };
        sides.push(Side {
            surface,
            pcurve,
            band,
            uv: band.whole(bx)?,
            acc,
            off: (Ivl::from(off) * Ivl::from(speed)).hi,
        });
    }
    let [a, b] = <[Side<'_>; 2]>::try_from(sides).ok()?;
    let sides = [a, b];
    let mut n = FIRST_PIECES;
    while n <= MAX_PIECES {
        if proved(curve, (t0, t1), &sides, n, allowed, budget)? {
            return Some(sides.map(|s| s.band));
        }
        n *= 2;
    }
    None
}

/// Whether the bands cut into `n` pieces along the edge are proved (module doc); `None` when
/// the budget runs out or an enclosure fails.
fn proved(
    curve: &Curve,
    (t0, t1): (f64, f64),
    sides: &[Side<'_>; 2],
    n: usize,
    allowed: f64,
    budget: &mut Budget,
) -> Option<bool> {
    let cut = |k: usize| {
        if k >= n {
            t1
        } else {
            t0 + (t1 - t0) * (k as f64 / n as f64)
        }
    };
    let mut pieces: [Vec<Piece>; 2] = [Vec::with_capacity(n), Vec::with_capacity(n)];
    let mut far = 0.0f64;
    for (s, out) in sides.iter().zip(pieces.iter_mut()) {
        let along_of = |t0: f64, t1: f64| {
            let p = s.pcurve.enclose_over(t0, t1);
            if s.band.across == 0 { p.y } else { p.x }
        };
        // The speed along the side over the whole band: the segment from a point of a piece's
        // side to the nearest one it is known to reach stays in the band.
        let [su, sv] = speeds(s.surface, s.uv)?;
        let speed = if s.band.across == 0 { sv } else { su };
        let (a0, a1) = if s.band.across == 0 {
            (s.uv.y_min(), s.uv.y_max())
        } else {
            (s.uv.x_min(), s.uv.x_max())
        };
        // Each piece's reach along the side, then the outermost ones taken to the box's ends.
        let mut reach: Vec<(f64, f64)> = (0..n)
            .map(|k| {
                let r = along_of(cut(k), cut(k + 1));
                (r.lo, r.hi)
            })
            .collect();
        let low = reach.iter().map(|r| r.0).fold(f64::INFINITY, f64::min);
        let high = reach.iter().map(|r| r.1).fold(f64::NEG_INFINITY, f64::max);
        for r in &mut reach {
            if r.0 == low {
                r.0 = r.0.min(a0);
            }
            if r.1 == high {
                r.1 = r.1.max(a1);
            }
        }
        for (k, &(lo, hi)) in reach.iter().enumerate() {
            budget.charge(1).ok()?;
            // The parameters known to be reached: between the pcurve's images at the ends
            // of the piece and its two neighbours.
            let (tl, th) = (cut(k.saturating_sub(1)), cut(k + 2));
            let (el, eh) = (along_of(tl, tl), along_of(th, th));
            let (below, above) = if el.mid() <= eh.mid() {
                (el, eh)
            } else {
                (eh, el)
            };
            let over = if below.hi <= above.lo {
                (below.hi - lo).max(hi - above.lo).max(0.0)
            } else {
                hi - lo
            };
            let (c0, c1) = if s.band.high {
                (s.band.far(), s.band.side)
            } else {
                (s.band.side, s.band.far())
            };
            let uv = if s.band.across == 0 {
                Extent2d::from_bounds(c0, lo, c1, hi)?
            } else {
                Extent2d::from_bounds(lo, c0, hi, c1)?
            };
            let bx = s.surface.box_over(uv)?;
            let mut d = [Ivl::from(0.0); 3];
            for (dk, axis) in d.iter_mut().zip(axes()) {
                let a = s.surface.along(axis, uv)?;
                *dk = if s.band.across == 0 { a.du } else { a.dv };
            }
            let slack = (Ivl::from(over) * Ivl::from(speed) + Ivl::from(s.off)).hi;
            for c in [bx.min(), bx.max()] {
                far = far.max(c.x.abs()).max(c.y.abs()).max(c.z.abs());
            }
            out.push(Piece {
                bx,
                across: Vec3::new(d[0], d[1], d[2]),
                t: (tl, th),
                slack,
            });
        }
    }
    // The rounding of the images and the edge, far past what their evaluation leaves.
    let rounding = 64.0 * f64::EPSILON * (1.0 + far);
    let up = 1.0 + 16.0 * f64::EPSILON;
    let [pa, pb] = &pieces;
    for p in pa {
        for q in pb {
            if p.bx.are_disjoint(&q.bx, 0.0) {
                continue;
            }
            budget.charge(1).ok()?;
            let tau = curve.enclose_jet_over(p.t.0.min(q.t.0), p.t.1.max(q.t.1)).d[0];
            let det = tau.dot(p.across.cross(q.across)).mig();
            if det.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return Some(false);
            }
            let e = (Ivl::from(sides[0].acc)
                + Ivl::from(sides[1].acc)
                + Ivl::from(p.slack)
                + Ivl::from(q.slack)
                + Ivl::from(rounding))
            .hi;
            let (ta, na, nb) = (tau.norm().hi, p.across.norm().hi, q.across.norm().hi);
            let grow = |x: Ivl| x.hi * up;
            let ka = grow(Ivl::from(ta) * Ivl::from(e) * Ivl::from(nb) / Ivl::from(det));
            let kb = grow(Ivl::from(ta) * Ivl::from(e) * Ivl::from(na) / Ivl::from(det));
            let da =
                grow(Ivl::from(ka) * Ivl::from(na) + Ivl::from(sides[0].acc) + Ivl::from(p.slack));
            let db =
                grow(Ivl::from(kb) * Ivl::from(nb) + Ivl::from(sides[1].acc) + Ivl::from(q.slack));
            if da.min(db) > allowed {
                return Some(false);
            }
        }
    }
    Some(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The band and the rest of a box meet at the band's far side, to the bit, on either side.
    #[test]
    fn a_band_and_the_rest_meet_at_its_far_side() {
        let bx = Extent2d::from_bounds(0.0, 1.0, 2.0, 3.0).unwrap_or_else(|| unreachable!());
        for (across, high, side) in [
            (0, false, 0.0),
            (0, true, 2.0),
            (1, false, 1.0),
            (1, true, 3.0),
        ] {
            let band = Band {
                across,
                high,
                side,
                width: 0.1,
            };
            let (Some(a), Some(b), Some(w)) = (band.beyond(bx), band.within(bx), band.whole(bx))
            else {
                panic!("{across} {high}");
            };
            let span = |e: Extent2d| band.across_of(e);
            let (rest, near, all) = (span(a), span(b), span(w));
            assert_eq!(all, near);
            if high {
                assert_eq!((rest.1, near.0, near.1), (near.0, band.far(), side));
            } else {
                assert_eq!((rest.0, near.1, near.0), (near.1, band.far(), side));
            }
            let whole = span(bx);
            assert_eq!((rest.0.min(near.0), rest.1.max(near.1)), whole);
        }
    }
}
