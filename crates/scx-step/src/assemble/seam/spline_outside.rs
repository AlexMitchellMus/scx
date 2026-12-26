// Written for solidcorex. Apache-2.0.
//! A face that is the outside of its loops on a spline closed at two poles: a ball or an egg as
//! some writers leave it, cut by a flat along the line through its poles (row PF8974).
//!
//! It is read as one on a sphere is ([`super::outside`]): the faces beside its rim say whether the
//! rim runs the right way, and where it runs clockwise and a face beside bears it out the face is
//! all of the surface but what the rim encloses. Its seam is the spline's own first column, the
//! spline started clear of the loops ([`Surface::seam_moved`], the same surface). Taken as the
//! patch in its rim it came in as the cap the flat cuts off.
//!
//! A spline is closed so by its own numbers, wherever it stands ([`closed_spline`]). The rest of a
//! spindle torus's apple or lemon is read by the torus's ([`super::apple`]), not here.

use scx_brep::EdgeId;
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::{Lifted, Seam, Work, poles, side_line, widest_free};
use crate::assemble::{Assembler, Result};

/// Whether `surface` is a spline that goes round one way and is proved to close at a pole at either
/// end.
///
/// [`poles`] reads a pole within a reach that grows with the distance from the origin, and an open
/// spline far out has two of them. What closes all round is asked for its side, so here the reach is
/// no more than `1e-9 (1 + size)`, the spline's own size, from end to end, for the distance: the same
/// wherever the spline stands, but for the rounding of its numbers there.
pub(super) fn closed_spline(surface: &Surface) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let sides = match [ParamAxis::U, ParamAxis::V].map(|k| n.period(k).is_some()) {
        [true, false] => [Boundary::VMin, Boundary::VMax],
        [false, true] => [Boundary::UMin, Boundary::UMax],
        _ => return false,
    };
    closes_at(n, sides).unwrap_or(false)
}

fn closes_at(n: &NurbsSurface<3>, sides: [Boundary; 2]) -> Option<bool> {
    let lines = sides.map(|side| (side, side_line(n, side)));
    let [a, b] = lines.map(|(_, (uv, _))| n.point(uv, [Approach::Above; 2]).ok());
    let ends = [a?, b?];
    let [from, to] = ends.map(Point3::from);
    let size = from.distance(to);
    for ((side, (uv, range)), p) in lines.into_iter().zip(ends) {
        let far = Point3::from(p).to_vec().length();
        let reach = (1e-9 * (1.0 + size) + ROUNDING * far).min(1e-9 * (1.0 + far));
        if n.iso_reach(side.along(), uv, range, p, reach).ok()? != Some(true) {
            return Some(false);
        }
    }
    Some(true)
}

/// The rounding of a point's numbers and of a spline's value there, relative.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Whether `surface` is a ball, or a spline that closes as one: a rim on it bounds a face on
/// either side.
pub(super) fn ball_like(surface: &Surface) -> bool {
    matches!(surface, Surface::Sphere(_)) || closed_spline(surface)
}

/// What a face on a closed spline is, by its loops and the faces beside them.
pub(super) enum OnSpline {
    /// Nothing to complete.
    AsRead,
    /// The outside of its loops, on its surface started clear of them, with this seam.
    Outside(Box<(Surface, Seam)>),
    /// The outside of its loops, but they leave no room for a seam.
    NoRoom,
}

impl Assembler<'_> {
    /// Face `fi` on `surface`, closed round `u` with a pole at each end of `v`, none of its loops
    /// `nat` (about the natural normal, `lifted` their pcurves) going round it.
    pub(super) fn closed_spline_outside(
        &mut self,
        surface: &Surface,
        fi: usize,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        work: &mut Work<'_>,
    ) -> Result<OnSpline> {
        let Surface::Nurbs(n) = surface else {
            return Ok(OnSpline::AsRead);
        };
        let spindle = self.faces.get(fi).map(|f| &f.entity);
        if spindle.is_none_or(|e| self.spindles.contains_key(e))
            || !closed_spline(surface)
            || nat.is_empty()
        {
            return Ok(OnSpline::AsRead);
        }
        let ends = n.knot_vector(ParamAxis::U).ends();
        let started = self.started_clear(surface, lifted, ends);
        // The loops are written on the spline started clear of them: across its start they may
        // have no pcurve.
        if !self.all_clockwise(started.as_ref().unwrap_or(surface), nat, work)? {
            return Ok(OnSpline::AsRead);
        }
        if !self.neighbours.settled(fi) {
            let mine = self.faces.get(fi).map(|f| f.loops.clone());
            for l in mine.iter().flatten() {
                if !self.patch_beside(fi, l, work)? {
                    return Ok(OnSpline::AsRead);
                }
            }
        }
        let Some(started) = started else {
            return Ok(OnSpline::NoRoom);
        };
        let seam = self.whole_spline(&started, &poles(&started), &mut Vec::new())?;
        let sampled = lifted.iter().flat_map(|l| &l.uses).any(|u| !u.exact);
        Ok(seam.map_or(OnSpline::NoRoom, |mut seam| {
            seam.owed = sampled.then_some(Owed::SeamWinding);
            OnSpline::Outside(Box::new((started, seam)))
        }))
    }

    /// `surface`, whose knots in `u` run between `ends`, started where no loop of `lifted` lies:
    /// as it is, or else at the middle of the widest stretch they leave free. `None` where they
    /// leave none, or the surface has a crease there.
    fn started_clear(
        &self,
        surface: &Surface,
        lifted: &[Lifted],
        ends: (f64, f64),
    ) -> Option<Surface> {
        let (start, period) = (ends.0, ends.1 - ends.0);
        let (spans, clear) = self.spans_round(surface, lifted, (start, period))?;
        let at_start = |&(lo, hi): &(f64, f64)| lo <= clear || hi >= 1.0 - clear;
        if !spans.iter().any(at_start) {
            return Some(surface.clone());
        }
        let free = widest_free(&spans, clear)?;
        surface.seam_moved(start + free * period).ok()
    }

    /// The stretches of `u`, in shares of the turn from `start`, that the loops `lifted` cover, and
    /// how clear of them a seam must be: four times the allowance as an angle where they come
    /// nearest the line through the poles, the margin of [`Self::torus_outside`]. A seam is only
    /// placed by it: whichever column it is on, the face is the same.
    fn spans_round(
        &self,
        surface: &Surface,
        lifted: &[Lifted],
        (start, period): (f64, f64),
    ) -> Option<(Vec<(f64, f64)>, f64)> {
        let [south, north] = poles(surface)[..] else {
            return None;
        };
        let axis = (north.point - south.point).normalized()?.as_vec();
        let (mut spans, mut nearest) = (Vec::new(), f64::INFINITY);
        for u in lifted.iter().flat_map(|l| &l.uses) {
            for &p in &u.pts {
                let d = surface.point(Point2 { x: p.x, y: p.y }) - south.point;
                nearest = nearest.min((d - axis * d.dot(axis)).length());
            }
        }
        let clear = 4.0 * self.allowance() / (core::f64::consts::TAU * nearest);
        if clear.is_nan() || clear >= 0.5 {
            return None;
        }
        for u in lifted.iter().flat_map(|l| &l.uses) {
            let (&first, &last) = (u.ts.first()?, u.ts.last()?);
            let b =
                u.pc.extent_over(first.min(last), first.max(last), 0.25 * clear * period)?;
            let x = b.x_interval();
            let width = (x.max() - x.min()) / period;
            if width >= 1.0 {
                return None;
            }
            let lo = ((x.min() - start) / period).rem_euclid(1.0);
            spans.push((lo, lo + width));
        }
        Some((spans, clear))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// A square spindle of straight sides, its ends `open` wide, closes at them or does not wherever
    /// it stands and whichever parameter goes round it.
    #[test]
    fn a_spline_closes_at_its_poles_wherever_it_stands() {
        let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
        let round = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
        let around = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let along = [0.0, 0.0, 1.0, 2.0, 2.0];
        for far in [0.0, 1.0, 1e3, 1e6] {
            for (open, want) in [(0.0, true), (1e-10, true), (1e-6, false), (5e-4, false)] {
                let at = |i: usize, j: usize| {
                    let (x, y) = round[i];
                    let (r, z) = [(0.5 * open, -1.0), (1.0, 0.0), (0.5 * open, 1.0)][j];
                    [far + r * x, r * y - far, far + z]
                };
                for swapped in [false, true] {
                    let points = if swapped {
                        (0..15).map(|k| at(k % 5, k / 5)).collect()
                    } else {
                        (0..15).map(|k| at(k / 3, k % 3)).collect()
                    };
                    let ([u, v], [rows, columns], axis) = if swapped {
                        ([&along[..], &around[..]], [3, 5], ParamAxis::V)
                    } else {
                        ([&around[..], &along[..]], [5, 3], ParamAxis::U)
                    };
                    let net = Net::new(rows, columns, points).unwrap();
                    let n = NurbsSurface::new(knots(u), knots(v), net, None).unwrap();
                    let sheet = Surface::Nurbs(Arc::new(n.with_period(axis).unwrap()));
                    let got = closed_spline(&sheet);
                    assert_eq!(got, want, "far {far}, open {open}, swapped {swapped}");
                }
            }
        }
    }
}
