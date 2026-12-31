// Written for solidcorex. Apache-2.0.
//! A rim that a flat face passes whole: a shaft's end pulled back past its chamfer, a plate's top lowered past its rounded edge
//! or raised past the round at a boss's foot ([`Sweep::passes_rims`]).
//!
//! The faces beside the moved one that may end on the way are of two kinds here.
//!
//! **A rim piece** is passed whole: each of its edges, and any place where its surface turns back, lies short of where the
//! moved face goes, or no farther on by more than the resolution. All rim pieces end at one height, all at once, and there nothing is left past them: going in, the part does
//! not come forward of the rim's surface, and going out it does not fall back from it. So the next face takes over, as past flat chamfers
//! that ended all at once.
//!
//! **An upright wall** runs along the way of the moved face, so its surface run on is the moved face's own footprint. What it meets on
//! the way is upright as well, or level with the moved face: past a level face the cut goes on over the footprint alone (Brett's D129,
//! rows `PF7643` and `PF7636`), which is where the run-on wall would take it. Within a hole of the moved face the level one goes along:
//! a plate lowered past a counterbore takes its ledge, as it does a pocket's floor (row `PF8476`).
//!
//! Anything else stays undecided.

use std::collections::BTreeSet;
use std::rc::Rc;

use scx_bodyq::{BodyqError, Convexity};
use scx_brep::{Brep, Face};

use super::super::{Edge, FaceId, LocalError, Meter, Point3};
use super::{Height, Kind, Sweep, Way, circle, known};

/// How a face lies to the way of a flat moved one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lie {
    Upright,
    Level,
    Other,
}

/// Where the moved face goes, along its own height.
#[derive(Debug, Clone, Copy)]
struct Goal {
    height: Height,
    to: f64,
}

impl Sweep<'_> {
    /// Whether the faces `near` the flat moved one, which goes `into` the material or out of it, may end on the way but are rim
    /// pieces and upright walls that decide themselves (module notes).
    pub(in super::super) fn passes_rims(
        &self,
        body: &Brep,
        near: &BTreeSet<FaceId>,
        into: bool,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let Way::Heights { height, from, to } = self.way else {
            return Ok(false);
        };
        if !matches!(height.kind, Kind::Flat) {
            return Ok(false);
        }
        let to = if to > -from { to } else { from };
        let goal = Goal { height, to };
        let (mut rims, mut walls) = (BTreeSet::new(), BTreeSet::new());
        for &f in near {
            meter.spend(1)?;
            let Some(face) = body.face(f).filter(|_| !self.travels.contains_key(&f)) else {
                return Ok(false);
            };
            match self.lie(body, face, goal, meter)? {
                Lie::Upright => walls.insert(f),
                Lie::Other if self.used_up(body, face, goal, meter)? => rims.insert(f),
                _ => return Ok(false),
            };
        }
        // What moves on past the rims, with their edges and corners for its own.
        let mut rim_ends = BTreeSet::new();
        for u in (rims.iter().filter_map(|&f| body.face(f))).flat_map(Face::uses) {
            meter.spend(1)?;
            rim_ends.extend([u.start().id(), u.end().id()]);
        }
        let past = Sweep {
            ends: Rc::clone(&self.ends),
            rims: rims.clone(),
            rim_ends,
            ..*self
        };
        let mut level: Option<[f64; 2]> = None;
        let mut next = BTreeSet::new();
        for u in (rims.iter().filter_map(|&f| body.face(f))).flat_map(Face::uses) {
            meter.spend(1)?;
            let e = u.edge();
            if self.on(e) {
                continue;
            }
            for x in e.fins() {
                meter.spend(1)?;
                if rims.contains(&x.face) || !next.insert((e.id(), x.face)) {
                    continue;
                }
                let Some(g) = body
                    .face(x.face)
                    .filter(|g| !self.travels.contains_key(&g.id()))
                else {
                    return Ok(false);
                };
                // A side of the rim, between faces that both are at the moved one.
                if near.contains(&g.id()) && self.leaves(e) {
                    continue;
                }
                if self.leaves(e) && self.touches(g, meter)? {
                    if self.lie(body, g, goal, meter)? != Lie::Upright {
                        return Ok(false);
                    }
                    walls.insert(g.id());
                    continue;
                }
                let Some([a, b]) = Self::level(e, goal, meter)? else {
                    return Ok(false);
                };
                let [low, high] = level.map_or([a, b], |[l, h]| [l.min(a), h.max(b)]);
                if high - low > self.zone {
                    return Ok(false);
                }
                level = Some([low, high]);
                let lie = self.lie(body, g, goal, meter)?;
                if lie == Lie::Level {
                    continue;
                }
                if !Self::ends_clean(body, e, into, meter)? {
                    return Ok(false);
                }
                if lie == Lie::Upright {
                    walls.insert(g.id());
                } else if !past.clears(body, g.id(), meter)? {
                    return Ok(false);
                }
            }
        }
        for g in walls {
            meter.spend(1)?;
            let Some(face) = body.face(g) else {
                return Ok(false);
            };
            if !past.runs_up(body, face, goal, meter)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// How the face lies, a spline read as the surface it is proved to be.
    fn lie(
        &self,
        body: &Brep,
        face: Face<'_>,
        goal: Goal,
        meter: &mut Meter<'_>,
    ) -> Result<Lie, LocalError> {
        meter.spend(1)?;
        let read = known(body, face, face.surface(), self.zone, meter)?;
        let Some(height) = read.as_deref().and_then(Height::of) else {
            return Ok(Lie::Other);
        };
        let along = height.axis.cross(goal.height.axis).length() <= super::super::EFF_ZERO_RAD;
        let across = height.axis.dot(goal.height.axis).abs() <= super::super::EFF_ZERO_RAD;
        Ok(match height.kind {
            Kind::Flat if along => Lie::Level,
            Kind::Flat if across => Lie::Upright,
            Kind::Turned { sin: 0., .. } if along => Lie::Upright,
            _ => Lie::Other,
        })
    }

    /// Whether all of `face` lies short of where the moved one goes. A flat, a cylinder and a cone stand out past their edges nowhere, as each point of
    /// them is on a straight line of theirs. A sphere, and a torus about the way, may at the one place where they turn back: no
    /// edge gets past it, so the face holds all of that place or nothing of it, and it is asked at one point.
    fn used_up(
        &self,
        body: &Brep,
        face: Face<'_>,
        goal: Goal,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let read = known(body, face, face.surface(), self.zone, meter)?;
        let Some(own) = read.as_deref().and_then(Height::of) else {
            return Ok(false);
        };
        for u in face.uses() {
            meter.spend(1)?;
            let e = u.edge();
            if !self.on(e) && !self.passes(e, self.zone, meter)? {
                return Ok(false);
            }
        }
        let way = goal.height.axis * goal.to.signum();
        let turns: Point3 = match own.kind {
            Kind::Flat | Kind::Turned { .. } => return Ok(true),
            Kind::Ball => own.at + way * own.base,
            Kind::Tube(major) => {
                if own.axis.cross(way).length() > super::super::EFF_ZERO_RAD {
                    return Ok(false);
                }
                let Some(axis) = own.axis.normalized() else {
                    return Ok(false);
                };
                own.at + axis.any_perp().as_vec() * major + way * own.base
            }
        };
        if self.short(&vec![[turns.x, turns.y, turns.z, 1.]], self.zone) {
            return Ok(true);
        }
        match scx_bodyq::face_contains_paid(body, face.id(), turns, meter.budget, meter.stop) {
            Ok(held) => Ok(!held),
            Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => Ok(false),
            Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
            Err(e) => Err(crate::LocalDefect::Query(e).into()),
        }
    }

    /// Whether `e` begins or ends at a corner of the moved face.
    fn leaves(&self, e: Edge<'_>) -> bool {
        [e.start(), e.end()].iter().any(|v| self.ends_at(v.id()))
    }

    /// Whether `face` has an edge with the moved one.
    fn touches(&self, face: Face<'_>, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
        for u in face.uses() {
            meter.spend(1)?;
            if self.on(u.edge()) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Between which heights the straight edge or arc `e` lies; `None` for another curve, or one not level.
    fn level(
        e: Edge<'_>,
        goal: Goal,
        meter: &mut Meter<'_>,
    ) -> Result<Option<[f64; 2]>, LocalError> {
        let Some(hulls) = Self::hulls(e, meter)? else {
            return Ok(None);
        };
        let mut all: Option<[f64; 2]> = None;
        for hull in &hulls {
            meter.spend(hull.len())?;
            if hull.len() > 2 && circle(hull).is_none() {
                return Ok(None);
            }
            let Some([a, b]) = goal.height.over(hull) else {
                return Ok(None);
            };
            all = Some(all.map_or([a, b], |[l, h]| [l.min(a), h.max(b)]));
        }
        Ok(all)
    }

    /// Whether nothing is left past a rim at its edge `e`: smooth there, or an outer edge going in and a hollow one going out.
    fn ends_clean(
        body: &Brep,
        e: Edge<'_>,
        into: bool,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        for x in e.fins() {
            for _ in body.face(x.face).into_iter().flat_map(Face::uses) {
                meter.spend(1)?;
            }
        }
        Ok(
            match scx_bodyq::convex_mid(body, e.id(), super::super::EFF_ZERO_RAD) {
                Ok(Convexity::Tangent) => true,
                Ok(Convexity::Convex) => into,
                Ok(Convexity::Concave) => !into,
                _ => false,
            },
        )
    }

    /// Whether the upright `face` meets nothing on the way but upright and level faces, and those that move.
    fn runs_up(
        &self,
        body: &Brep,
        face: Face<'_>,
        goal: Goal,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        for u in face.uses() {
            meter.spend(1)?;
            let e = u.edge();
            if self.on(e) {
                continue;
            }
            // One that moves too may lie as far off as that goes.
            let mut more = 0_f64;
            for x in e.fins() {
                match self.travels.get(&x.face) {
                    Some(&Some(by)) => more = more.max(by),
                    Some(None) => return Ok(false),
                    None => {}
                }
            }
            if self.edge(e, None, more, meter)? {
                continue;
            }
            if more > 0. {
                return Ok(false);
            }
            for x in e.fins().filter(|x| x.face != face.id()) {
                meter.spend(1)?;
                let Some(g) = body.face(x.face) else {
                    return Ok(false);
                };
                if self.lie(body, g, goal, meter)? == Lie::Other {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
