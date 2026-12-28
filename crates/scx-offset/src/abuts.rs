// Written for solidcorex. Apache-2.0.
//! **A net that stands wholly past the end of a wall does not cross it** (row `PF10176`): the
//! proof that lets the offset's gate leave a moved round and the cylinder or cone it runs into
//! unasked, in every mode.
//!
//! The wall is a face on a cylinder or a cone, its loops from the height `a` to the height `b`
//! along the axis. The net's certified hulls over its face all stand at `b - lap` or above
//! (or, the other way up, at `a + lap` or under). A common point of the two faces then stands on
//! the wall within `lap` of `b`. Its ruling leaves the wall at `b` at the latest, so on the way there, no
//! longer than `lap` times the ruling's length per unit of height, it meets the boundary of the
//! wall's region, which its loops bound from outside.
//!
//! **Where the way ends** ([`joins`]). On a use of an edge: that image lies within the records of the
//! wall's rim ([`Face::rim_accuracy`], the zone where there is none) of the edge. On the straight
//! join in uv between two uses, which no record speaks of: the join's whole image is measured
//! to the end in space of a real edge there. A seam is no edge to end at. One held at one `u`
//! exactly is itself a ruling: a way crosses none, and one along it ends where the seam does. Any
//! other seam, and a join between two seams, prove nothing.
//!
//! The gate scores a common point by its distance to an edge of either face and calls no score within
//! [`coincidence_reach_3d`] a crossing (`scx_check::cross`, "Depth" and "Verdict"), so where the
//! way and what is left at its end are together within that reach, the full question has no crossing
//! to find.
//!
//! **What is read.** The two faces as they are stored, and nothing of how the net was made: no
//! circle, no common axis, no tangency. The hull is the control
//! points' (weights above zero), rounded outward; what of the face's box passes an open end of the
//! net, by a rounding of the trim, is bounded by the net's partials there
//! ([`crate::moved_round::run_on`]). A net that dips under the wall's end, a wall that ends at its
//! apex and a wall with a loose rim are not proved, and such a pair is asked as every other pair is. So
//! is one of long loops, a crowded trim or a large net ([`USES`], [`KNOTS`], [`HULLS`]): told by
//! their counts, and all of it charged, so the walks here are short. A plane is not read: a round
//! touches its plane from the side, and no end of the plane's face parts them.
//!
//! perf: the pair was asked by a bound on the rail's image piece by piece, to a width in mm: seven
//! eighths of the shell of a rounded crown at 60 mm, and more with the size.

use std::collections::BTreeSet;

use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, Use, UseGeom};
use scx_curve::{Curve, Curve2, ParamShift};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::error::OffsetError;

/// The most uses of a face read here.
const USES: usize = 64;
/// The most knots of a trim read here, or of the curve it is the image of.
const KNOTS: usize = 128;
/// The most hulls of a net read here.
const HULLS: usize = 256;

/// Takes the units asked for off the caller's budget and polls its stop.
type Pay<'a> = dyn FnMut(usize) -> Result<(), OffsetError> + 'a;

/// Adds to `clear` the pairs of `body` across an edge of two faces, one on a net and the other on a
/// cylinder or a cone, that this module proves not to cross, each the lower id first. `pay` is
/// asked for every such pair, and for every use, knot and pole read for it before it is read, for a
/// hull once it is made and before the next is; its error ends the pass.
pub(crate) fn past_ends(
    body: &Brep,
    clear: &mut BTreeSet<(FaceId, FaceId)>,
    pay: &mut Pay<'_>,
) -> Result<(), OffsetError> {
    // the size the gate reads its reach at (`scx_check::cross`)
    let mut size = None;
    for edge in body.edges() {
        let mut faces = edge.fins().filter_map(|fin| body.face(fin.face));
        let (Some(f), Some(g), None) = (faces.next(), faces.next(), faces.next()) else {
            continue;
        };
        let on_net = |f: Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        let (net, wall) = match (on_net(f), on_net(g)) {
            (true, false) => (f, g),
            (false, true) => (g, f),
            _ => continue,
        };
        let pair = (f.id().min(g.id()), f.id().max(g.id()));
        if clear.contains(&pair) || Axis::of(wall.surface()).is_none() {
            continue;
        }
        pay(1)?;
        if !(is_short(wall, pay)? && is_short(net, pay)?) {
            continue;
        }
        let size = if let Some(size) = size {
            size
        } else {
            pay(body.faces().len())?;
            let Some(all) = body.bounding_box() else {
                return Ok(());
            };
            *size.insert(all.min().max_dimension().max(all.max().max_dimension()))
        };
        if past_end(body, net, wall, (size, edge.start().point()), pay)? {
            clear.insert(pair);
        }
    }
    Ok(())
}

/// How much of a trim is read, by its knots: `None` past [`KNOTS`].
fn length(trim: &Curve2) -> Option<usize> {
    let knots = match trim {
        Curve2::Nurbs(n) => n.knots().len(),
        Curve2::OnChart(c) => match c.curve() {
            Curve::Nurbs(n) => n.knots().len(),
            _ => 1,
        },
        _ => 1,
    };
    (knots <= KNOTS).then_some(knots)
}

/// Whether every use of `face` is a trim short enough to read, all of them paid for.
fn is_short(face: Face<'_>, pay: &mut Pay<'_>) -> Result<bool, OffsetError> {
    for (i, u) in face.uses().enumerate() {
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return Ok(false);
        };
        let Some(knots) = length(curve).filter(|_| i < USES) else {
            return Ok(false);
        };
        pay(knots)?;
    }
    Ok(true)
}

/// Whether the face `net` stands past an end of the face `wall` (module docs), in a body of largest
/// coordinate `size`; the heights are read from `from`, a point near both.
fn past_end(
    body: &Brep,
    net: Face<'_>,
    wall: Face<'_>,
    (size, from): (f64, Point3),
    pay: &mut Pay<'_>,
) -> Result<bool, OffsetError> {
    let Surface::Nurbs(n) = net.surface() else {
        return Ok(false);
    };
    let lines = [ParamAxis::U, ParamAxis::V].map(|a| n.knot_vector(a).knots().len());
    if lines.iter().any(|&k| k > KNOTS) {
        return Ok(false);
    }
    pay(lines.iter().sum())?;
    let Some(over) = net.uv_whole() else {
        return Ok(false);
    };
    let Some(within) = reach(body, wall, size, pay)? else {
        return Ok(false);
    };
    let Some(ends) = Ends::of(wall, from, body.resolution().zone().mm(), pay)? else {
        return Ok(false);
    };
    ends.passed_by(n, &over, within, pay)
}

/// How long the way along a ruling may be: the gate's
/// own reach for the pair in a body of largest coordinate `size`, at a record no larger than the
/// gate's, less what is left where the way ends, the largest record of the wall's rim or the
/// farthest join. `None` where they leave nothing.
fn reach(
    body: &Brep,
    wall: Face<'_>,
    size: f64,
    pay: &mut Pay<'_>,
) -> Result<Option<f64>, OffsetError> {
    let Some(join) = joins(wall, pay)? else {
        return Ok(None);
    };
    let res = body.resolution();
    let own = wall.accuracy().unwrap_or(Accuracy::ZERO);
    let gate = coincidence_reach_3d(res, own, Accuracy::ZERO, size).mm();
    let rim = wall.rim_accuracy().map_or(0.0, |a| a.length().mm());
    let within = (Ivl::from(gate) - Ivl::from(rim.max(res.zone().mm()).max(join))).lo;
    Ok((within > 0.0).then_some(within))
}

/// Whether `e` is a seam of `face`: used more than once, by this face alone.
fn is_seam(e: Edge<'_>, face: Face<'_>) -> bool {
    e.fins().len() > 1 && e.fins().all(|fin| fin.face == face.id())
}

/// Where the loop enters the use `u`, or leaves it (`last`): the trim there, enclosed, and the end of
/// its edge in space, none for a seam. `None` where the edge has no curve on the trim's interval.
fn end_of(u: Use<'_>, wall: Face<'_>, last: bool) -> Option<(Point2<Ivl>, Option<Point3<Ivl>>)> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let EdgeShape::Curve {
        curve: edge,
        interval: along,
    } = u.edge().shape()
    else {
        return None;
    };
    if interval != along {
        return None;
    }
    let t = Ivl::from(if last == (u.sense() == Sense::Forward) {
        interval.max()
    } else {
        interval.min()
    });
    let real = !is_seam(u.edge(), wall);
    Some((curve.point_over(t), real.then(|| edge.point_over(t))))
}

/// The farthest a point of a join between two uses of `wall` lies from the end of a real edge
/// there. `None` where its loops are not proved to bound the region from outside, a seam is not a
/// ruling, a join runs between two seams, or it is not enclosed.
fn joins(wall: Face<'_>, pay: &mut Pay<'_>) -> Result<Option<f64>, OffsetError> {
    if wall.record().is_bounded_region() != Some(true) {
        return Ok(None);
    }
    let mut far = 0.0_f64;
    for l in wall.loops() {
        for (a, b) in l.uses().zip(l.uses().cycle().skip(1)) {
            pay(1)?;
            let Some(off) = join(wall, a, b) else {
                return Ok(None);
            };
            far = far.max(off);
        }
    }
    Ok(Some(far))
}

/// [`joins`]' distance for the join from the use `a` to the next, `b`.
fn join(wall: Face<'_>, a: Use<'_>, b: Use<'_>) -> Option<f64> {
    if is_seam(a.edge(), wall) {
        let UseGeom::Pcurve { curve, .. } = a.geom() else {
            return None;
        };
        curve.held()[0]?;
    }
    let ((p, end), (q, start)) = (end_of(a, wall, true)?, end_of(b, wall, false)?);
    let (x, y) = (p.x.hull(q.x), p.y.hull(q.y));
    let image = (wall.surface()).jet_over(Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi)?)?;
    let near = [end, start]
        .into_iter()
        .flatten()
        .map(|e| (image.p - e.to_vec()).norm().hi)
        .fold(f64::INFINITY, f64::min);
    near.is_finite().then_some(near)
}

/// A wall's axis and where its face ends along it, heights counted from a point near the net: from
/// the frame's origin they would carry the rounding of the body's size, turned or far out more
/// than [`reach`] itself.
struct Ends {
    from: Point3<Ivl>,
    z: Vec3<Ivl>,
    low: Ivl,
    high: Ivl,
    /// A ruling's length per unit of height, both along the stored axis.
    long: Ivl,
}

/// What of a cylinder or a cone the ends are read with.
struct Axis<'a> {
    wall: &'a Surface,
    frame: &'a Frame,
    /// Which way `v` counts along the frame's z (a cone's sense turns it).
    up: f64,
    radius: f64,
    slope: f64,
}

impl<'a> Axis<'a> {
    fn of(wall: &'a Surface) -> Option<Self> {
        let (frame, up, radius, slope) = match wall {
            Surface::Cylinder(k) => (k.frame(), k.sense().sign(), k.radius().mm(), 0.0),
            Surface::Cone(k) => (k.frame(), k.sense().sign(), k.radius().mm(), k.slope()),
            _ => return None,
        };
        Some(Self {
            wall,
            frame,
            up,
            radius,
            slope,
        })
    }

    fn z(&self) -> Vec3<Ivl> {
        self.frame.z().as_vec().map(Ivl::from)
    }

    /// How high the frame's origin stands over `from`.
    fn origin(&self, from: Point3) -> Ivl {
        (self.frame.origin().map(Ivl::from) - from.map(Ivl::from)).dot(self.z())
    }

    /// The `v` of `trim` over `on`, and its heights over `from`: those `v` gives, or
    /// [`Self::poles`]' where they hold. `None` for a trim too long to read.
    fn span(
        &self,
        trim: &Curve2,
        on: Extent1d,
        from: Point3,
        pay: &mut Pay<'_>,
    ) -> Result<Option<(Ivl, Ivl)>, OffsetError> {
        let Some(knots) = length(trim) else {
            return Ok(None);
        };
        pay(knots)?;
        let v = trim.enclose_over(on.min(), on.max()).y;
        let h = match self.poles(trim, on, from, pay)? {
            Some(h) => h,
            None => v * Ivl::from(self.up) + self.origin(from),
        };
        Ok(Some((v, h)))
    }

    /// The heights of the poles of the curve `trim` is the image of. Only for a trim on the wall's
    /// own chart, the same sense and all, whose heights are by definition its curve's
    /// (`scx_curve::chart`); only where all of `on` lies in that curve's knots at their own
    /// parameter, since the poles bound nothing past them; and of a rational curve the stored
    /// products over the weights, all above zero, which are its poles where the points are rounded.
    fn poles(
        &self,
        trim: &Curve2,
        on: Extent1d,
        from: Point3,
        pay: &mut Pay<'_>,
    ) -> Result<Option<Ivl>, OffsetError> {
        let Curve2::OnChart(c) = trim else {
            return Ok(None);
        };
        let Curve::Nurbs(n) = c.curve() else {
            return Ok(None);
        };
        let knots = n.domain();
        if self.wall.chart().as_ref() != Some(c.chart())
            || c.shift() != ParamShift::NONE
            || !(knots.min() <= on.min() && on.max() <= knots.max())
        {
            return Ok(None);
        }
        let (points, weights) = match (n.weighted_points(), n.weights()) {
            (Some(p), Some(w)) => (p, Some(w)),
            (None, None) => (n.points(), None),
            _ => return Ok(None),
        };
        pay(points.len())?;
        let mut all: Option<Ivl> = None;
        for (i, &p) in points.iter().enumerate() {
            let w = match weights.map(|w| w.get(i)) {
                None => 1.0,
                Some(Some(&w)) if w > 0.0 => w,
                Some(_) => return Ok(None),
            };
            let p = Point3::from(p.map(|x| Ivl::from(x) / Ivl::from(w)));
            let h = (p - from.map(Ivl::from)).dot(self.z());
            all = Some(all.map_or(h, |a| a.hull(h)));
        }
        Ok(all)
    }
}

impl Ends {
    /// The ends of the face `wall`, read off its loops. A region bounded in `v` has its least and
    /// greatest on its boundary, the uses and the straight joins between their ends, so the hull of
    /// the uses holds it.
    fn of(
        wall: Face<'_>,
        from: Point3,
        zone: f64,
        pay: &mut Pay<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        let Some(axis) = Axis::of(wall.surface()) else {
            return Ok(None);
        };
        let mut all: Option<(Ivl, Ivl)> = None;
        for u in wall.uses() {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return Ok(None);
            };
            let Some((v, h)) = axis.span(curve, *interval, from, pay)? else {
                return Ok(None);
            };
            all = Some(all.map_or((v, h), |(a, b)| (a.hull(v), b.hull(h))));
        }
        Ok(all.and_then(|(v, h)| Self::between(&axis, from, v, h, zone)))
    }

    /// The ends of a face of `axis` over `v`, its trims between the heights `h` over `from`; `None`
    /// for one that is not finite, and for a cone's that comes within `zone` of the axis (its apex is
    /// no edge to end at, and past it is the other nappe).
    fn between(axis: &Axis<'_>, from: Point3, v: Ivl, h: Ivl, zone: f64) -> Option<Self> {
        let slope = Ivl::from(axis.slope);
        let radius = Ivl::from(axis.radius) + slope * v;
        if !(radius.lo > zone && radius.is_finite() && h.is_finite()) {
            return None;
        }
        // the point at `v` is `o + r (cos x + sin y) + v z`: along the stored `z`, which is square
        // to `x` and `y` and of length one to a rounding, the rounding counted
        let z = axis.z();
        let [x, y] = [*axis.frame.x(), *axis.frame.y()].map(|a| a.map(Ivl::from));
        let tilt = (x.dot(z) * x.dot(z) + y.dot(z) * y.dot(z)).sqrt().hi;
        let one = z.dot(z);
        let tilted = Ivl::new(-tilt, tilt);
        let off = axis.origin(from) * (Ivl::from(1.0) - one) + radius * tilted;
        let at = |h: f64| Ivl::from(h) * one + off;
        // along a ruling the point moves by `slope (cos x + sin y) + z` a unit of `v`
        let round = x.dot(x).hull(y.dot(y)) + Ivl::new(-1.0, 1.0) * x.dot(y);
        let speed = (slope * slope * round + slope * tilted * Ivl::from(2.0) + one).sqrt();
        let rise = one + slope * tilted;
        if !(rise.lo > 0.0 && speed.is_finite()) {
            return None;
        }
        Some(Self {
            from: from.map(Ivl::from),
            z,
            low: at(h.lo),
            high: at(h.hi),
            long: speed / rise,
        })
    }

    /// Whether all of `net` over the box `over` stands above the upper end or under the lower one,
    /// but for `within` along a ruling.
    fn passed_by(
        &self,
        net: &NurbsSurface<3>,
        over: &Extent2d,
        within: f64,
        pay: &mut Pay<'_>,
    ) -> Result<bool, OffsetError> {
        // how far the net dips under the upper end, and how far it stands over the lower one
        let (mut dips, mut tops) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        let near = |lap: f64| (Ivl::from(lap) * self.long).hi <= within;
        let (mut ended, mut hulls) = (Ok(()), 0);
        let all = net.visit_hulls_over(over, |hull| {
            hulls += 1;
            ended = pay(hull.points().len());
            if ended.is_err() || hulls > HULLS {
                return None;
            }
            for &p in hull.points() {
                let h = (Point3::from(p) - self.from).dot(self.z);
                dips = dips.max((self.high - h).hi);
                tops = tops.max((h - self.low).hi);
            }
            (near(dips) || near(tops)).then_some(())
        });
        ended?;
        if all.is_none() {
            return Ok(false);
        }
        if over.is_contained_by(&net.domain(), 0.0) {
            return Ok(true);
        }
        // what of the box lies past an end of the net, where no hull stands: its end pieces run on
        // (no more pieces than the hulls visited, and one more past each of its four ends)
        pay(4 * (hulls + 4))?;
        let (lap, down) = if near(dips) {
            (dips, -1.0)
        } else {
            (tops, 1.0)
        };
        let z = self.z.map(|c| c.lo * down);
        Ok(crate::moved_round::run_on(net, over, z)
            .is_some_and(|(_, past)| near((Ivl::from(lap) + Ivl::from(past.along)).hi)))
    }
}

#[cfg(test)]
mod tests;
