// Written for solidcorex. Apache-2.0.
//! The operands as sides, coincidence, and the two feet every test uses.

use std::borrow::Cow;
use std::sync::Arc;

use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, Operand, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_surface::Surface;

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::faceface::one_period;

/// Which operand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Side {
    /// Operand 0, `a`: the body the result is built in.
    A,
    /// Operand 1, `b`.
    B,
}

impl Side {
    /// Both, in order.
    pub(crate) const BOTH: [Self; 2] = [Self::A, Self::B];

    /// The operand number.
    pub(crate) const fn operand(self) -> Operand {
        match self {
            Self::A => Operand::from_raw(0),
            Self::B => Operand::from_raw(1),
        }
    }

    /// The other side.
    pub(crate) const fn other(self) -> Self {
        match self {
            Self::A => Self::B,
            Self::B => Self::A,
        }
    }
}

/// The two operands.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Operands<'a> {
    /// Operand 0.
    pub(crate) a: &'a Brep,
    /// Operand 1.
    pub(crate) b: &'a Brep,
}

impl<'a> Operands<'a> {
    /// The body on `side`.
    pub(crate) const fn of(self, side: Side) -> &'a Brep {
        match side {
            Side::A => self.a,
            Side::B => self.b,
        }
    }

    /// The coincidence distance of two entities of accuracies `p` and `q`, in mm: the
    /// largest of the operation's resolution and the two (one document, so one resolution).
    pub(crate) fn coincidence(self, p: Option<Accuracy>, q: Option<Accuracy>) -> f64 {
        coincident(
            self.a.resolution(),
            p.unwrap_or(Accuracy::ZERO),
            q.unwrap_or(Accuracy::ZERO),
        )
        .mm()
    }
}

/// The accuracy of a recorded bound.
pub(crate) fn recorded(r: Option<&Recorded>) -> Option<Accuracy> {
    r.map(|r| r.acc)
}

/// The nearest point of a face's surface to `p`, its uv placed in the face's uv box, and
/// where that uv lies against the face (`None` when the face's test cannot tell).
pub(crate) struct FaceFoot {
    /// The uv.
    pub(crate) uv: Point2,
    /// The point.
    pub(crate) point: Point3,
    /// The distance from `p`.
    pub(crate) distance: f64,
    /// Where the uv lies against the face.
    pub(crate) side: Option<UvSide>,
}

/// The foot of `p` on `face` of `side`: a closed form on every analytic kind, one unit.
pub(crate) fn face_foot(
    face: Face<'_>,
    side: Side,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFoot, BooleanError> {
    budget.charge(1)?;
    let operand = side.operand();
    let uv_box = face.uv_box().ok_or_else(|| {
        BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: face.id(),
        })
    })?;
    let foot = face
        .surface()
        .invert(p, None, Some(&uv_box), budget, stop)
        .map_err(|e| BooleanError::of_surface(e, operand, face.id()))?
        .into_foot();
    Ok(FaceFoot {
        uv: foot.at,
        point: foot.point,
        distance: foot.distance,
        side: face.contains_uv(foot.at),
    })
}

/// The foot of `p` on `edge` of `side` inside its interval: its parameter, point and
/// distance; `None` for a collapsed edge or a foot outside the interval (the nearest point
/// is then an end, which the vertex tests cover). One unit, and a NURBS edge's search.
///
/// A NURBS edge (a traced intersection, a lofted or swept rim) is `None` without a search
/// when its control hull over the interval lies farther than `reach` from `p`: the curve
/// lies in it, so no foot is within `reach`. A nearer one is inverted by the certified
/// search over its Bézier pieces ([`Curve::invert_within`], research 77 RY4), charged to
/// `budget` and polled against `stop`: a foot farther than `reach` is `None`, so `p` is
/// proved clear of the edge (80 `BO23h` as built). A foot within `reach` is refused, as
/// before the search: what a point on a NURBS edge feeds (a contact, a boundary sample)
/// is not yet read by imprint.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] from the search;
/// [`BooleanUnsupported::Nurbs`] at the edge for a NURBS edge whose foot is within `reach`
/// of `p`, or whose weights are not all positive.
pub(crate) fn edge_foot(
    edge: Edge<'_>,
    side: Side,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3, f64)>, BooleanError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    budget.charge(1)?;
    let nurbs = || {
        BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: side.operand(),
            at: Entity::Edge(edge.id()),
        })
    };
    if let Curve::Nurbs(n) = curve
        && hull_beyond(n, *interval, p, reach)
    {
        return Ok(None);
    }
    let inv = curve
        .invert_within(p, Some(interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => nurbs(),
        })?;
    if !inv.is_inside() {
        return Ok(None);
    }
    let f = inv.foot();
    if matches!(curve, Curve::Nurbs(_)) {
        return if f.distance > reach {
            Ok(None)
        } else {
            Err(nurbs())
        };
    }
    Ok(Some((f.at, f.point, f.distance)))
}

/// Whether every span of `n` over `interval` has its control points' box farther than
/// `reach` from `p` (a rational curve's weights are positive, so each span lies in its
/// points' hull). `false` when `interval` runs past the knots' domain, where the end
/// pieces continue beyond the hull.
fn hull_beyond(n: &NurbsCurve<3>, interval: Extent1d, p: Point3, reach: f64) -> bool {
    let domain = n.domain();
    if interval.min() < domain.min() || interval.max() > domain.max() {
        return false;
    }
    let (deg, knots, points) = (n.degree(), n.knots(), n.points());
    let q = [p.x, p.y, p.z];
    (deg..points.len()).all(|j| {
        let (Some(&k0), Some(&k1)) = (knots.get(j), knots.get(j + 1)) else {
            return false;
        };
        if k1 <= k0 || k1 < interval.min() || k0 > interval.max() {
            return true;
        }
        let Some(span) = points.get(j - deg..=j) else {
            return false;
        };
        let (lo, hi) = span.iter().fold(
            ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
            |(mut lo, mut hi), c| {
                for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(c) {
                    *l = l.min(x);
                    *h = h.max(x);
                }
                (lo, hi)
            },
        );
        let gap2: f64 = q
            .iter()
            .zip(lo.iter().zip(&hi))
            .map(|(&x, (&l, &h))| {
                let g = (l - x).max(x - h).max(0.0);
                g * g
            })
            .sum();
        gap2 > reach * reach
    })
}

/// The surface a curve or another face is intersected with for `surface` over `uv`, and the
/// gap that adds (BO32). A procedural face is read through its net, as the pin reads its
/// screw walls (they are their nets there; its `net_of`): the net and the definition share
/// their `uv`, and the net's bound holds where its knots' box covers `uv`. Its certificate
/// is the net's (`Procedural::proof`: certified, or a fit's conservative upper bound,
/// 04 §1 12-01), and the read is taken only when it lies within `zone`, so the face's
/// points stay one with the net's; the caller widens its reach by it. Any other surface,
/// or a net past `zone` or short of `uv`, is read as itself with no gap (a procedural one
/// is then refused by the intersector's own name). The net is asked of `uv` as the
/// intersector reads it, each periodic direction it spans whole cut to one period
/// ([`one_period`]): a face that closes around a screw wall's profile has a box a few ulps
/// past the net's knots, and the net covers the period whole (CO33).
pub(crate) fn read_as<'s>(
    surface: &'s Surface,
    uv: &Extent2d,
    zone: f64,
) -> (Cow<'s, Surface>, f64) {
    if let Surface::Procedural(p) = surface
        && let Some((net, bound)) = p.net_over(&one_period(surface, *uv))
        && bound <= zone
    {
        return (Cow::Owned(Surface::Nurbs(Arc::new(net.clone()))), bound);
    }
    (Cow::Borrowed(surface), 0.0)
}
