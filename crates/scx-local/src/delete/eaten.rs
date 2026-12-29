// Written for solidcorex. Apache-2.0.
//! The flat faces a closure's new rail may eat into (row `PF11984`): a hole that widens or an
//! outline that shrinks, so that the rail may run into the face's other loops, or out over them (a
//! boss's chamfer run down past the sides of the plate it stands on).
//!
//! [`eats_flat`] marks such a face while the closure is planned, unless the new rail is shown to
//! leave it more than it had. The region a marked face bounds is read once the body is made
//! ([`bounds_region`]): the heal stands only where that is shown to be one, and an outline that
//! cannot be read is told from one whose loops cross ([`Bounds`]).

use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Drawn, PlanarError, Region};
use scx_surface::Surface;

use super::{Bound, Plan, pay};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// What a flat face's loops are shown to be ([`bounds_region`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Bounds {
    /// They bound a region.
    Region,
    /// Two of them cross, or come within the resolution of each other, or one lies outside
    /// another.
    Crossed,
    /// Not decided: the face is no flat one, an edge is of a kind the reading does not take, or
    /// the plane's own check does not settle it.
    Unread,
}

/// What the loops of face `f` of `made`, a plane's or a flat net's, are shown to bound: its edges are
/// lines, conics and NURBS edges that are straight, quadratic, or polynomial of a degree a plane
/// segment holds ([`crate::loops::plane_region_loops`]: a recorded body's straight edges are often
/// such curves).
///
/// Paid on the deletion's grant before each loop, use and block of a spline, then for every piece
/// the region is made of; the stop is asked again when that is done.
///
/// # Errors
///
/// The stop and the budget.
pub(super) fn bounds_region(
    work: &mut Work<'_, '_>,
    made: &Brep,
    f: FaceId,
) -> Result<Bounds, LocalError> {
    let tol = made.resolution().xsect().mm();
    let Some(face) = made.face(f) else {
        return Ok(Bounds::Unread);
    };
    let read = crate::loops::paid_region_loops(face, tol, &mut |units| pay(work, units))?;
    let Some(mut loops) = read.filter(|l| !l.is_empty()) else {
        return Ok(Bounds::Unread);
    };
    // perf: the region finds its contacts in one call that has no stop of its own
    for lp in &loops {
        pay(work, lp.len())?;
    }
    let outer = loops.remove(0);
    judged(work, || Region::drawn(outer, loops, made.resolution()))
}

/// What `region` says of the loops it was made of, the stop asked before it is taken: one set while
/// the region was made ends the deletion, whatever came of it.
pub(super) fn judged(
    work: &Work<'_, '_>,
    region: impl FnOnce() -> Result<Drawn, PlanarError>,
) -> Result<Bounds, LocalError> {
    let made = region();
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(match made {
        // A loop that passes a point twice is held in lobes: here it touches itself.
        Ok(d) if d.lobes().is_empty() && d.region().pinches().is_empty() => Bounds::Region,
        Ok(_)
        | Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Bounds::Crossed,
        Err(_) => Bounds::Unread,
    })
}

/// Marks the flat face of the rail `b`, `rest` for [`bounds_region`] ([`Plan::rings`]) unless the
/// new rail `curve` is shown to leave it more than it had: within the hole it closes, or round the
/// outline it takes the place of. Shown for a circle or an ellipse in the place of another, and for
/// a spline whose poles lie in the hole; any other rail marks the face.
///
/// The rail is one whole curve, in however many arcs: where a vertex cuts it says nothing of the
/// face. It is the face's outline where it runs the way the plane's frame turns.
pub(super) fn eats_flat(
    work: &mut Work<'_, '_>,
    (b, rest): (&Bound, &[Bound]),
    curve: &Curve,
    plan: &mut Plan,
) -> Result<(), LocalError> {
    let body = work.body;
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let up = match face.surface() {
        Surface::Plane(plane) => plane.frame().z().as_vec(),
        // A flat net's normal says nothing of its loops' sense here.
        s @ Surface::Nurbs(net) => {
            pay(work, net.points().points().len())?;
            if crate::loops::flat_net(s, work.tol).is_some() {
                plan.rings.insert(b.face);
            }
            return Ok(());
        }
        _ => return Ok(()),
    };
    let mut whole: Option<(Oval, bool)> = None;
    for x in std::iter::once(b).chain(rest) {
        pay(work, 1)?;
        let rail = face
            .record()
            .loops
            .get(x.lp)
            .and_then(|l| l.uses.get(x.pos))
            .ok_or(LocalDefect::Boundary)?;
        let edge = body
            .edge(rail.edge)
            .ok_or_else(|| absent(rail.edge.into()))?;
        let mut arc = None;
        if let EdgeShape::Curve { curve, interval } = edge.shape() {
            arc = Oval::of(curve);
            if let Curve::Nurbs(n) = curve {
                pay(work, n.points().len())?;
                let read = curve.as_arc(*interval, work.tol);
                arc = read.and_then(|(circle, _)| Oval::of(&Curve::Circle(circle)));
            }
        }
        let one = arc.map(|a| (a, a.turn.dot(up) * rail.sense.sign() > 0.0));
        whole = match (one, whole) {
            (Some(one), None) => Some(one),
            (Some((a, turn)), Some((o, t))) if t == turn && a.is(&o, work.tol) => whole,
            _ => {
                plan.rings.insert(b.face);
                return Ok(());
            }
        };
    }
    let Some((old, outline)) = whole else {
        return Err(LocalDefect::Boundary.into());
    };
    let leaves_more = match (curve, Oval::of(curve)) {
        (_, Some(new)) if outline => old.within(&new),
        (_, Some(new)) => new.within(&old),
        (Curve::Nurbs(n), None) if !outline => {
            pay(work, n.points().len())?;
            n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
                && n.points()
                    .iter()
                    .all(|p| old.holds(Point3::new(p[0], p[1], p[2])))
        }
        _ => false,
    };
    if !leaves_more {
        plan.rings.insert(b.face);
    }
    Ok(())
}

/// A whole circle or ellipse: the points `centre + cos t a + sin t b`, `a` and `b` square to each
/// other.
#[derive(Clone, Copy, Debug)]
struct Oval {
    centre: Point3,
    a: Vec3,
    b: Vec3,
    /// The axis its edge turns about.
    turn: Vec3,
}

impl Oval {
    /// `None` for any other curve.
    fn of(curve: &Curve) -> Option<Self> {
        let (f, sense, [a, b]) = match curve {
            Curve::Circle(c) => (c.frame(), c.sense(), [c.radius().mm(); 2]),
            Curve::Ellipse(c) => (c.frame(), c.sense(), [c.semi_x().mm(), c.semi_y().mm()]),
            _ => return None,
        };
        Some(Self {
            centre: f.origin(),
            a: f.x().as_vec() * a,
            b: f.y().as_vec() * b,
            turn: f.z().as_vec() * sense.sign(),
        })
    }

    /// `v` in units of the semi-axes: the oval itself is the unit circle there.
    fn along(&self, v: Vec3) -> (f64, f64) {
        (
            v.dot(self.a) / self.a.dot(self.a),
            v.dot(self.b) / self.b.dot(self.b),
        )
    }

    /// Whether the oval's disc holds `p`, a point of its plane.
    fn holds(&self, p: Point3) -> bool {
        let (x, y) = self.along(p - self.centre);
        x * x + y * y <= 1.0
    }

    /// How far from `o`'s centre a point of this one gets at the most, `o` itself one away: the
    /// centres' distance and the greatest stretch of the unit circle's map, where the two add up.
    fn reach(&self, o: &Self) -> f64 {
        let (dx, dy) = o.along(self.centre - o.centre);
        let ((p, r), (q, s)) = (o.along(self.a), o.along(self.b));
        let (sum, det) = (p * p + q * q + r * r + s * s, p * s - q * r);
        let most = (0.5 * (sum + (sum * sum - 4.0 * det * det).max(0.0).sqrt())).sqrt();
        (dx * dx + dy * dy).sqrt() + most
    }

    /// Whether this one's disc lies within `o`'s.
    fn within(&self, o: &Self) -> bool {
        self.reach(o) <= 1.0
    }

    /// Whether the two are one curve within `tol`.
    fn is(&self, o: &Self, tol: f64) -> bool {
        let near = |x: &Self, y: &Self| (x.reach(y) - 1.0) * y.a.length().max(y.b.length()) <= tol;
        near(self, o) && near(o, self)
    }
}
