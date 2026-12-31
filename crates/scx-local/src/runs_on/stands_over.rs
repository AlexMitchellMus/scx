// Written for solidcorex. Apache-2.0.
//! Which faces a hollow's floor stands out over once it has gone up past a part of its rim (row PF12012).
//!
//! A hole's wall ends at a chamfer, a round or a cove that leads down to it, or at the lower level of a step. The floor
//! raised past the lowest place of that rim keeps the hole's outline (Brett's D211: it goes the full way and stops
//! where its neighbour does), so that a part of it stands outside over that face. The corners of the walls beside it,
//! which [`End::passed`] reads, tell that only between flat walls, and not of all.
//!
//! The finished body tells. A side goes down from the floor's outline where the floor had no such side before, to a
//! face of the body given that looks the way the floor went, and meets it below the floor's plane by the
//! resolution or more. It does not matter which way the body was made. A groove across the hollow is such a face too:
//! what closes it stands out over its sides.
//!
//! A floor here has walls all round, or is open to one face at most, as a slot or a notch is at the part's side. The end
//! of a step or of a groove open at both ends, and a plate round a post, are read by the corners alone.
//!
//! Not said:
//! - of a floor that stands over a face as it did before the move, on a side it had;
//! - over an upright face;
//! - of a floor come out whole, with no wall left ahead of it anywhere and not level with a face beside it: it has climbed the rim and stands on it
//!   like a boss.
//!
//! Which way a curved face looks is read at three places of the edge the side ends in ([`AT`]).
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Convexity, convex_mid};
use scx_brep::op::Done;
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId};
use scx_num::vector3d::{Point3, UnitVec3};

use super::{End, Meter, Went};
use crate::error::LocalError;

/// The angle, rad, under which two faces read as tangent have no corner between them, and a face counts as upright.
const SMOOTH: f64 = 1e-3;

/// How finely an edge's heights over the floor are read, as a part of the resolution.
const FINE: f64 = 1e-3;

/// The places of an edge, as parts of it, at which a curved face is asked which way it looks.
const AT: [f64; 3] = [0.5, 0.25, 0.75];

/// How many faces a hollow's floor may be open to.
const OPEN: usize = 1;

impl End<'_> {
    /// Tells `each` of the faces of the body given that the end, a floor going up, stands out over in `made`
    /// (module docs); `None` where one could not be told. With `gone`, the
    /// walls used up ([`Self::walls_gone`]), only where the end has grown past one, and one come out whole too.
    pub(super) fn stands_over<'m, K>(
        &self,
        picks: &BTreeSet<FaceId>,
        made: &'m Done<K>,
        went: &mut Option<Went<'m>>,
        gone: Option<&[(Point3, UnitVec3)]>,
        meter: &mut Meter<'_>,
        mut each: impl FnMut(Option<FaceId>),
    ) -> Result<(), LocalError> {
        let id = self.face.id();
        let (mut walls, mut had) = (BTreeSet::new(), BTreeSet::new());
        let mut open = BTreeSet::new();
        for (l, u) in
            (self.face.loops().enumerate()).flat_map(|(l, x)| x.uses().map(move |u| (l, u)))
        {
            let e = u.edge();
            meter.spend(1 + e.fins().len())?;
            let across = e.fins().map(|x| x.face).filter(|&f| f != id);
            match convex_mid(self.body, e.id(), SMOOTH) {
                Ok(Convexity::Concave) => walls.extend(across),
                // A hole in the floor is not a side it is open to.
                Ok(Convexity::Convex) if l == 0 => open.extend(across),
                _ => had.extend(across),
            }
        }
        // A boss's top has no wall at its outline.
        let hollow = open.len() <= OPEN && !walls.is_empty();
        had.append(&mut open);
        if self.way < 0. || !hollow {
            return Ok(());
        }
        let went = match &mut *went {
            Some(w) => w,
            none => none.insert(Went::of(&made.changes.faces, meter)?),
        };
        let mut now = |of: &mut dyn Iterator<Item = &FaceId>| -> Result<_, LocalError> {
            let mut all = BTreeSet::new();
            for &f in of {
                meter.spend(1)?;
                for piece in went.pieces(f) {
                    meter.spend(1)?;
                    all.insert(piece);
                }
            }
            Ok(all)
        };
        let old = now(&mut had.iter().chain(picks))?;
        let walls = now(&mut walls.iter())?;
        let mut from: Option<BTreeMap<FaceId, FaceId>> = None;
        let floors: Vec<FaceId> = went.pieces(id).collect();
        for floor in floors.into_iter().filter_map(|f| made.body.face(f)) {
            let (mut whole, mut sides) = (true, BTreeSet::new());
            for u in floor.uses() {
                let e = u.edge();
                meter.spend(1 + e.fins().len())?;
                let mut across = e.fins().map(|x| x.face).filter(|f| *f != floor.id());
                if !convex_mid(&made.body, e.id(), SMOOTH).is_ok_and(|c| c == Convexity::Convex) {
                    whole = false;
                } else if let Some(side) = across.find(|f| !old.contains(f)) {
                    sides.insert(side);
                }
            }
            if sides.is_empty() {
                continue;
            }
            let from = match &from {
                Some(f) => f,
                None => &*from.insert(sources(self.body, went, meter)?),
            };
            // The outline of a face the floor has become one with has sides of its own.
            sides.retain(|f| !from.contains_key(f) || walls.contains(f));
            whole &= floor.id() == id || self.body.face(floor.id()).is_none();
            for (&other, into) in &went.into {
                meter.spend(1)?;
                whole &= other == id || !into.contains(&floor.id());
            }
            if whole && gone.is_none() {
                continue;
            }
            for side in sides.into_iter().filter_map(|f| made.body.face(f)) {
                if let Some(gone) = gone {
                    // A wall that went on behind the one used up, over a ledge, has not grown there.
                    let was = from.get(&side.id()).and_then(|f| self.body.face(*f));
                    let mut grown = false;
                    for plane in gone {
                        grown |= was.is_some()
                            && reaches_behind(
                                Some(side),
                                Some(floor.id()),
                                *plane,
                                self.zone,
                                meter,
                            )?
                            && !reaches_behind(was, None, *plane, self.zone, meter)?;
                    }
                    if !grown {
                        continue;
                    }
                }
                for u in side.uses() {
                    let e = u.edge();
                    meter.spend(1 + e.fins().len())?;
                    let mut across = e.fins().map(|x| x.face).filter(|f| *f != side.id());
                    let Some(rim) = across.find(|f| *f != floor.id()) else {
                        continue;
                    };
                    match self.lies_under(&made.body, e, rim, meter)? {
                        Some(false) => {}
                        told => {
                            // A face the move made is no rim: a side on another side.
                            if let Some(&rim) = from.get(&rim).filter(|f| !picks.contains(f)) {
                                each(told.map(|_| rim));
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The outward planes of the flat walls that the end, a floor going up, drew back along and of which nothing is
    /// left in `made`.
    pub(super) fn walls_gone<'m, K>(
        &mut self,
        made: &'m Done<K>,
        went: &mut Option<Went<'m>>,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<(Point3, UnitVec3)>, LocalError> {
        let mut gone = Vec::new();
        if self.way < 0. {
            return Ok(gone);
        }
        let went = match &mut *went {
            Some(w) => w,
            none => none.insert(Went::of(&made.changes.faces, meter)?),
        };
        let id = self.face.id();
        for u in self.face.uses() {
            let e = u.edge();
            meter.spend(1 + e.fins().len())?;
            if !convex_mid(self.body, e.id(), SMOOTH).is_ok_and(|c| c == Convexity::Concave) {
                continue;
            }
            let used_up = |f: &FaceId| *f != id && went.pieces(*f).next().is_none();
            if let Some(wall) = e.fins().map(|x| x.face).find(used_up)
                && let Some((q, out)) = self.flat(wall, meter)?
                && let Some(out) = UnitVec3::checked(out)
            {
                gone.push((q, out));
            }
        }
        Ok(gone)
    }

    /// Whether the edge `e` of the face `rim` of `made` lies below the end where it has come to, by the resolution or
    /// more, and `rim` looks the way the end went there.
    fn lies_under(
        &self,
        made: &Brep,
        e: Edge<'_>,
        rim: FaceId,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let (EdgeShape::Curve { curve, interval }, Some(up)) =
            (e.shape(), UnitVec3::checked(self.ahead))
        else {
            return Ok(Some(false));
        };
        let (interval, to) = (*interval, self.at + self.ahead * self.travel);
        let fine = FINE * self.zone;
        let low = meter.walk(|b, stop| curve.heights_over(interval, to, up, fine, b, stop))?;
        let Some(low) = low else {
            return Ok(None);
        };
        if low.least.lo > -self.zone {
            return Ok(Some(false));
        }
        let mut told = false;
        for part in AT {
            let p: Point3 = curve.point(interval.min() + part * (interval.max() - interval.min()));
            let Some(n) = meter.normal(made, rim, p)? else {
                continue;
            };
            told = true;
            if n.dot(self.ahead) > SMOOTH {
                return Ok(Some(true));
            }
        }
        Ok(told.then_some(false))
    }
}

/// Whether an edge of `face`, one it has with `beside` where that is asked, reaches behind the plane at `q` by more than
/// `zone`.
fn reaches_behind(
    face: Option<Face<'_>>,
    beside: Option<FaceId>,
    (q, out): (Point3, UnitVec3),
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let fine = FINE * zone;
    for u in face.into_iter().flat_map(Face::uses) {
        let e = u.edge();
        meter.spend(1 + e.fins().len())?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if beside.is_some_and(|f| e.fins().all(|x| x.face != f)) {
            continue;
        }
        let over = meter.walk(|b, stop| curve.heights_over(*interval, q, out, fine, b, stop))?;
        if over.is_some_and(|h| h.least.hi < -zone) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The face of `body` that each face of the finished body is, or is a piece of; the first where it is of several.
fn sources(
    body: &Brep,
    went: &Went<'_>,
    meter: &mut Meter<'_>,
) -> Result<BTreeMap<FaceId, FaceId>, LocalError> {
    let mut from = BTreeMap::new();
    for f in body.faces() {
        meter.spend(1)?;
        let id = f.id();
        for piece in went.pieces(id) {
            meter.spend(1)?;
            from.entry(piece).or_insert(id);
        }
    }
    Ok(from)
}
