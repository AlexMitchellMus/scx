// Written for solidcorex. Apache-2.0.
//! A net proved near a plane over all of a face on it: over its own knots, and where it goes on
//! past an open end.

use core::convert::Infallible;

use crate::plane::Plane;
use crate::surface::Surface;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

impl Plane {
    /// [`Plane::holds`] over a face that takes the net as far as `over`, its trims not cut to the
    /// net's knots (`scx_brep`'s `Face::net_reach`): past an open end the net goes on as its end span's
    /// polynomial, which may leave the plane though the net on its knots lies in it ([`net_on_plane`]).
    // perf: the net's own points alone where the face stays on its knots.
    #[must_use]
    pub fn holds_over(&self, net: &NurbsSurface<3>, over: &Extent2d, zone: Length) -> bool {
        // Room for the rounding of the normal's length.
        const SLACK: f64 = 1.0 + 8.0 * f64::EPSILON;
        let (u, v) = (over.x_interval(), over.y_interval());
        let over = [Ivl::new(u.min(), u.max()), Ivl::new(v.min(), v.max())];
        let [us, vs] = parts(net, over);
        let plane = (self.frame().origin(), self.frame().z().as_vec());
        let tol = (Ivl::from(zone.mm()) / Ivl::from(SLACK)).lo;
        self.holds(net, zone) && (us.len() + vs.len() == 2 || near(net, [&us, &vs], plane, tol))
    }
}

/// Whether the net `s` is proved within `tol` of the plane through `at` of unit normal `n`, over its
/// whole domain and as it continues past an open end over `over` (`u`, then `v`: a face's trims,
/// not cut to the domain). `false` for any other surface.
///
/// On the stored homogeneous points `(H, w)`, whose combination the surface is: each
/// `n . (H - w at)` is enclosed outward and lies within `tol w`, `w > 0`, so every combination of
/// them with shares of no sign does. The divided points `H / w` are rounded, at `2^32` mm by a
/// fifth of the tolerance (t2 1281P). Past an open end the end span's polynomial goes on, and
/// its own coefficients there are read ([`enclosed_piece`]). A closed direction repeats.
#[must_use]
pub fn net_on_plane(s: &Surface, over: [Ivl; 2], plane: (Point3, Vec3), tol: f64) -> bool {
    let Ok(on) = net_on_plane_by(s, over, plane, tol, |_| Ok::<_, Infallible>(()));
    on
}

/// [`net_on_plane`] for a caller that pays: `charge` is told how many control points are read next, a
/// block at a time and before any room is made for them, 1024 at most or one row or column of the net.
///
/// # Errors
///
/// The one `charge` gives, which ends the read.
pub fn net_on_plane_by<E>(
    s: &Surface,
    over: [Ivl; 2],
    plane: (Point3, Vec3),
    tol: f64,
    charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let Surface::Nurbs(net) = s else {
        return Ok(false);
    };
    let [us, vs] = parts(net, over);
    near_by(net, [&us, &vs], plane, tol, charge)
}

/// A part of one direction: the net's own domain (`None`) or a stretch past an open end.
type Part = Option<(f64, f64)>;

/// [`net_on_plane`] over the parts `us` by `vs`.
fn near(net: &NurbsSurface<3>, parts: [&[Part]; 2], plane: (Point3, Vec3), tol: f64) -> bool {
    let Ok(on) = near_by(net, parts, plane, tol, |_| Ok::<_, Infallible>(()));
    on
}

/// The control points read on one charge.
const BLOCK: usize = 1024;

/// [`near`], each block of control points `charge`d before it is read.
// perf: a unit a control point for each pass over the net: one, and one more for each part of `us`, and
// of those, one for each part of `vs`
fn near_by<E>(
    net: &NurbsSurface<3>,
    [us, vs]: [&[Part]; 2],
    (at, n): (Point3, Vec3),
    tol: f64,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let weights = net.weights().map(scx_nurbs_surface::Net::points);
    let rational = net.weighted_points();
    let stored = rational.unwrap_or_else(|| net.points()).points();
    let off = |i: usize, h: &[f64; 3]| {
        let w = Ivl::from(weights.map_or(Some(1.0), |w| w.get(i).copied())?);
        let along = |h: f64, at: f64, n: f64| (Ivl::from(h) - w * Ivl::from(at)) * Ivl::from(n);
        let d = along(h[0], at.x, n.x) + along(h[1], at.y, n.y) + along(h[2], at.z, n.z);
        Some([d, Ivl::from(0.0), Ivl::from(0.0), w])
    };
    let mut points: Vec<[Ivl; 4]> = Vec::new();
    for block in stored.chunks(BLOCK) {
        charge(block.len() as u64)?;
        let from = points.len();
        for (i, h) in block.iter().enumerate() {
            let Some(q) = off(from + i, h) else {
                return Ok(false);
            };
            points.push(q);
        }
    }
    let cols = net.knot_vector(ParamAxis::V).point_count();
    let near = |q: &[Ivl; 4]| q[3].lo > 0.0 && (q[0] / q[3]).mag() <= tol;
    // the parts of `vs` along one row
    let row_near = |row: &[[Ivl; 4]], charge: &mut dyn FnMut(u64) -> Result<(), E>| {
        for &v in vs {
            charge(row.len() as u64)?;
            let on = match v {
                None => row.iter().all(near),
                Some((lo, hi)) => enclosed_piece(net.knot_vector(ParamAxis::V), row, lo, hi)
                    .is_some_and(|part| part.iter().all(near)),
            };
            if !on {
                return Ok(false);
            }
        }
        Ok(true)
    };
    // each part of the parameters: the domain's own (`None`) or a piece past an end, both ways
    for &u in us {
        let Some((lo, hi)) = u else {
            for row in points.chunks(cols) {
                if !row_near(row, &mut charge)? {
                    return Ok(false);
                }
            }
            continue;
        };
        let mut pieces: Vec<Vec<[Ivl; 4]>> = Vec::new();
        for j in 0..cols {
            charge(points.len().div_ceil(cols) as u64)?;
            let column: Vec<_> = points.iter().skip(j).step_by(cols).copied().collect();
            let Some(piece) = enclosed_piece(net.knot_vector(ParamAxis::U), &column, lo, hi) else {
                return Ok(false);
            };
            pieces.push(piece);
        }
        for i in 0..pieces.first().map_or(0, Vec::len) {
            let row: Vec<_> = pieces.iter().filter_map(|c| c.get(i).copied()).collect();
            if !row_near(&row, &mut charge)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The parts of `over` a net is read in, `u` then `v`: its domain, and what `over` passes each open end
/// by.
fn parts(net: &NurbsSurface<3>, over: [Ivl; 2]) -> [Vec<Part>; 2] {
    let one = |axis: ParamAxis, over: Ivl| {
        let mut parts = vec![None];
        if let ParamDomain::Bounded(e) = net.param_domain(axis) {
            parts.extend((over.lo < e.min()).then_some(Some((over.lo, e.min()))));
            parts.extend((over.hi > e.max()).then_some(Some((e.max(), over.hi))));
        }
        parts
    };
    [one(ParamAxis::U, over[0]), one(ParamAxis::V, over[1])]
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;

    use super::*;

    /// A flat net of 300 by 20 points, its face one past an open end each way: read whole it pays for
    /// every pass; a unit short, or stopped at any block, it ends there, and no block is above 1024.
    #[test]
    fn a_dense_net_is_paid_for_a_block_at_a_time() {
        let points = (0..300_u32)
            .flat_map(|i| (0..20_u32).map(move |j| [f64::from(i), f64::from(j), 0.0]))
            .collect();
        let points = scx_nurbs_surface::Net::new(300, 20, points).unwrap();
        let knots = |count: u32| {
            let inner = (1..count - 1).map(f64::from);
            let last = f64::from(count - 1);
            let all = [0.0; 2].into_iter().chain(inner).chain([last; 2]);
            KnotVector::new(1, all.collect()).unwrap()
        };
        let net = NurbsSurface::new(knots(300), knots(20), points, None).unwrap();
        let s = Surface::Nurbs(net.into());
        let over = [Ivl::new(-1.0, 299.0), Ivl::new(0.0, 20.0)];
        let plane = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let read = |limit: u64, stop_at: usize| {
            let (mut budget, stop, mut blocks) = (Budget::new(limit), Stop::new(), Vec::new());
            let on = net_on_plane_by(&s, over, plane, 1e-6, |n| {
                blocks.push(n);
                if blocks.len() == stop_at {
                    stop.set();
                }
                budget.charge(n).map_err(|_| "spent")?;
                stop.check().map_err(|_| "stopped")
            });
            (on, budget.used(), blocks)
        };
        let (on, work, blocks) = read(u64::MAX / 2, 0);
        assert_eq!(on, Ok(true));
        assert!(net_on_plane(&s, over, plane, 1e-6));
        assert!(work >= 6000 * 4 && blocks.iter().all(|n| *n <= 1024));
        assert_eq!(read(work, 0).0, Ok(true));
        assert_eq!(read(work - 1, 0).0, Err("spent"));
        // a grant far short ends in the first pass
        assert_eq!((read(1500, 0).0, read(1500, 0).2.len()), (Err("spent"), 2));
        for at in [1, 3, blocks.len() / 2, blocks.len()] {
            let (on, _, asked) = read(u64::MAX / 2, at);
            assert_eq!((on, asked.len()), (Err("stopped"), at));
        }
    }
}
