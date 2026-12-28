// Written for solidcorex. Apache-2.0.
//! The room a sheet of several faces leaves round the axis of the surface they lie on (row
//! PF11396): a ruling or a meridian turned about that axis meets the sheet's own other side
//! after less than a turn, and past it the sheet would lie on itself.
//!
//! The arcs beside the turned edge say so for a sheet of one face, for one arc then grows past
//! its own whole turn ([`ExtendRefusal::Wraps`]). Where the sheet is cut into faces round the
//! axis each arc grows by its own face's share only, so the sheet's boundary is read instead, as
//! the pin's `trim_extend::turn::room_to_a_turn` does (solidcore#38414): the faces joined to the edge's across
//! shared edges that lie on its surface, and of their edges the first met on the way out whose
//! heights overlap the turned edge's. An edge turned towards it takes its own turn off the way. A
//! rest no wider than the tolerance is none, as for one arc ([`whole_turn`](crate::turns)).
//!
//! The pin asks it of cylinders, and tells nothing where an edge that is no ruling stands in the
//! way (it builds). Here cones, spheres and tori are read too, and any other edge in the way is
//! enclosed piece by piece: a point of it the turned edge sweeps over is a refusal, every piece
//! past the sweep or off its heights is room; what neither settles is
//! [`ExtendUnsupported::RunBackUndecided`] under [`Proofs::Prove`], and owed otherwise.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Owing;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, CurveError};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::{ExtendRefusal, ExtendUnsupported, Grow, Moved, SQUARE, Turn};
use crate::error::LocalError;
use crate::replace::absent;

/// The most pieces one edge is cut into: a limit on the work, past which it is not settled.
const MAX_PIECES: usize = 4096;

/// The turned edge's surface, read about its axis from where the edge stood.
struct Round {
    base: Point3,
    axis: Vec3,
    /// The unit directions from the axis to the edge as it stood, and square to it the way it
    /// is turned.
    from: Vec3,
    out: Vec3,
    /// A torus's spine and tube radii: its heights are lengths round the tube.
    tube: Option<[f64; 2]>,
    /// The turned edge's heights.
    low: f64,
    high: f64,
}

/// What stands in the way of a turned edge.
enum Way {
    /// A ruling or a meridian this far round, in `[0, 2 pi)`, `0` for one where the edge
    /// stands, its least radius over the heights they share.
    Ruling(f64, f64),
    /// Nothing at the edge's heights.
    Clear,
    /// Any other curve.
    Other,
}

impl Round {
    fn of(s: &Surface, t: &Turn, curve: &Curve, over: Extent1d) -> Option<Self> {
        let from = t.from.normalized()?.as_vec();
        let round = t.axis.cross(from);
        let mut at = Self {
            base: t.base,
            axis: t.axis,
            from,
            out: if t.by < 0.0 { round * -1.0 } else { round },
            tube: match s {
                Surface::Torus(t) => Some([t.major().mm(), t.minor().mm()]),
                _ => None,
            },
            low: 0.0,
            high: 0.0,
        };
        [at.low, at.high] = at.heights(curve, over);
        Some(at)
    }

    fn radial(&self, p: Point3) -> Vec3 {
        let rel = p - self.base;
        rel - self.axis * rel.dot(self.axis)
    }

    fn height(&self, p: Point3) -> f64 {
        let h = (p - self.base).dot(self.axis);
        match self.tube {
            Some([spine, tube]) => tube * fmath::atan2(h, self.radial(p).length() - spine),
            None => h,
        }
    }

    /// How far round `p` lies on the way out, in `[0, 2 pi)`.
    fn way(&self, p: Point3) -> f64 {
        let r = self.radial(p);
        let turned = fmath::atan2(r.dot(self.out), r.dot(self.from));
        if turned < 0.0 { turned + TAU } else { turned }
    }

    /// The heights of a ruling or a meridian.
    fn heights(&self, curve: &Curve, over: Extent1d) -> [f64; 2] {
        if let (Some([_, tube]), Curve::Circle(_)) = (self.tube, curve) {
            // its parameter's step is the tube's angle
            let (mid, half) = (
                self.height(curve.point(over.mid())),
                0.5 * tube * over.length(),
            );
            return [mid - half, mid + half];
        }
        let [a, b] = [over.min(), over.max()].map(|t| self.height(curve.point(t)));
        [a.min(b), a.max(b)]
    }

    /// Whether heights `[lo, hi]` overlap the edge's by more than `near`.
    fn beside(&self, [lo, hi]: [f64; 2], near: f64) -> bool {
        let overlaps = |by: f64| (hi + by).min(self.high) - (lo + by).max(self.low) > near;
        match self.tube {
            Some([_, tube]) => [-TAU * tube, 0.0, TAU * tube].into_iter().any(overlaps),
            None => overlaps(0.0),
        }
    }

    /// `curve` over `over`, an edge on the same surface, in the way of the turned edge.
    fn meets(&self, curve: &Curve, over: Extent1d, tol: f64) -> Way {
        let straight = match curve {
            Curve::Line(_) => true,
            Curve::Circle(c) => {
                let z = c.frame().z().as_vec();
                if z.cross(self.axis).length() <= SQUARE {
                    // A parallel: the edges at its ends are in the way before it is.
                    return Way::Clear;
                }
                z.dot(self.axis).abs() <= SQUARE
                    && (c.frame().origin() - self.base).dot(z).abs() <= tol
            }
            _ => false,
        };
        let at = [over.min(), over.mid(), over.max()].map(|t| curve.point(t));
        let radii = at.map(|p| self.radial(p).length());
        let far = at
            .into_iter()
            .zip(radii)
            .fold((at[1], radii[1]), |m, x| if x.1 > m.1 { x } else { m });
        // One across the axis stands on two sides of it.
        let side = self.radial(far.0);
        if !straight || at.iter().any(|p| self.radial(*p).dot(side) < -tol * far.1) {
            return Way::Other;
        }
        if !self.beside(self.heights(curve, over), tol) {
            return Way::Clear;
        }
        let least = radii.into_iter().fold(f64::INFINITY, f64::min);
        // one that ends on the axis meets every other there
        let rho = if least > tol { least } else { far.1 };
        let way = self.way(far.0);
        Way::Ruling(if (TAU - way) * rho <= tol { 0.0 } else { way }, rho)
    }

    /// Whether the edge turned by `by` sweeps over a point of `curve`; `None` where it is not
    /// settled.
    fn sweeps(
        &self,
        curve: &Curve,
        over: Extent1d,
        by: f64,
        tol: f64,
        mut charge: impl FnMut() -> Result<(), LocalError>,
    ) -> Result<Option<bool>, LocalError> {
        let mut parts = vec![(over.min(), over.max())];
        for _ in 0..MAX_PIECES {
            let Some((a, b)) = parts.pop() else {
                return Ok(Some(false));
            };
            charge()?;
            let box_ = curve.enclose_over(a, b);
            let c = Point3::new(box_.x.mid(), box_.y.mid(), box_.z.mid());
            // a ball about the box, a little over it for the rounding
            let ball = Vec3::from([box_.x, box_.y, box_.z].map(|i| i.hi - i.lo)).length()
                * (0.5 + 1e-12)
                + 1e-12 * (1.0 + (c - self.base).length());
            let rho = self.radial(c).length();
            let h = self.height(c);
            if self.tube.is_none() && (h + ball <= self.low + tol || h - ball >= self.high - tol) {
                continue;
            }
            if rho > ball {
                let (way, wide) = (self.way(c), fmath::asin(ball / rho));
                if way - wide > by + tol / rho && way + wide < TAU {
                    continue;
                }
            }
            let m = 0.5 * (a + b);
            let p = curve.point(m);
            let at = self.height(p);
            if self.radial(p).length() > tol
                && self.way(p) <= by
                && self.beside([at - 2.0 * tol, at + 2.0 * tol], 3.0 * tol)
            {
                return Ok(Some(true));
            }
            if ball <= tol || !(a < m && m < b) {
                return Ok(None);
            }
            parts.push((m, b));
            parts.push((a, m));
        }
        Ok(parts.is_empty().then_some(false))
    }
}

/// The faces of `body` on the surface of `f` joined to it across the edges they share.
fn joined(body: &Brep, f: FaceId) -> Result<BTreeSet<FaceId>, LocalError> {
    let first = body.face(f).ok_or_else(|| absent(f.into()))?;
    let mut found = BTreeSet::from([f]);
    let mut queue = vec![f];
    while let Some(g) = queue.pop() {
        let g = body.face(g).ok_or_else(|| absent(g.into()))?;
        for h in g
            .uses()
            .filter_map(|u| body.edge(u.record().edge))
            .flat_map(|e| e.fins().map(|x| x.face).collect::<Vec<_>>())
        {
            let other = body.face(h).ok_or_else(|| absent(h.into()))?;
            if !found.contains(&h)
                && let (Some(a), Some(b)) = (first.bounding_box(), other.bounding_box())
                && same_surface(
                    first.surface(),
                    other.surface(),
                    &a.union(b),
                    body.resolution(),
                )
            {
                found.insert(h);
                queue.push(h);
            }
        }
    }
    Ok(found)
}

impl Grow<'_, '_> {
    /// Refuses a turned edge of `moved` that would sweep over its own sheet (see the
    /// [module](self)). A sheet of one face on the surface is left to the arcs beside the edge
    /// and to its loops' own check.
    pub(super) fn room_round(
        &mut self,
        moved: &BTreeMap<EdgeId, Moved>,
        proofs: Proofs,
    ) -> Result<(), LocalError> {
        let (body, tol) = (self.work.body, self.work.tol);
        let turned = |e: EdgeId| moved.get(&e).and_then(|m| m.turn);
        for (&e, m) in moved {
            let Some(turn) = m.turn else { continue };
            let faces = joined(body, m.face)?;
            if faces.len() < 2 {
                continue;
            }
            let own = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = own.shape() else {
                continue;
            };
            let s = self.work.surface_of(m.face)?;
            let round = Round::of(s, &turn, curve, *interval).ok_or(ExtendUnsupported::Curve(e))?;
            let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
            for &f in &faces {
                let f = body.face(f).ok_or_else(|| absent(f.into()))?;
                edges.extend(f.uses().map(|u| u.record().edge));
            }
            edges.remove(&e);
            for n in edges {
                let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                match round.meets(curve, *interval, tol) {
                    Way::Clear => {}
                    Way::Ruling(way, rho) => {
                        // One turned the other way comes to meet this one.
                        let theirs = turned(n)
                            .filter(|t| t.by * turn.by * t.axis.dot(turn.axis) < 0.0)
                            .map_or(0.0, |t| t.by.abs());
                        if (way - theirs - turn.by.abs()) * rho <= tol {
                            return Err(ExtendRefusal::Wraps(e).into());
                        }
                    }
                    // the turned edge's own neighbour runs on to it
                    Way::Other if own.ends().iter().any(|v| edge.ends().contains(v)) => {}
                    Way::Other => {
                        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
                        let swept = round.sweeps(curve, *interval, turn.by.abs(), tol, || {
                            stop.check().map_err(|_| LocalError::Stopped)?;
                            Ok(budget.charge(1).map_err(CurveError::Exhausted)?)
                        })?;
                        match swept {
                            Some(true) => return Err(ExtendRefusal::Wraps(e).into()),
                            Some(false) => {}
                            None if proofs == Proofs::Prove => {
                                return Err(ExtendUnsupported::RunBackUndecided(m.face).into());
                            }
                            None => self.owed.push(Owing {
                                owed: Owed::RunsBack,
                                at: Some(m.face.into()),
                                basis: Basis::Sampled {
                                    owed: Owed::RunsBack,
                                },
                            }),
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
