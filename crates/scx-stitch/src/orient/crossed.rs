// Written for solidcorex. Apache-2.0.
//! Whether the faces of a filled space cross each other (row PF6547). The sheets come as
//! separate bodies and only their rims are joined, so nothing says that two sheets on one solid
//! do not run through each other, nor that a sheet does not run into the solid it stands on: a
//! cube with a hood on its top and one from its bottom through the first would be one solid
//! counting the overlap twice, and a hood whose roof has a well down through the cube's top would
//! take the well's end out of the cube.
//!
//! So the faces are asked as they stand before the fill, those it removes among them: the
//! solid's face under a hood is what tells that the hood stays outside the solid.
//!
//! Faces of one connected set share edges, where their distance is nought, so
//! [`skin`](super::skin) cannot answer for all of them. The pairs are asked of
//! [`scx_check::faces_cross_pairs`], the full check's own test, which takes out what two faces
//! share. It proves in every mode; a pair it cannot settle leaves the space unfilled too.
//!
//! That test passes over faces that meet only on the boundary of one, and a sheet can enter the
//! solid just there: down through the edges round a face printed on the cube's top. So of a
//! sheet's face and a solid's of one set that share no edge it is asked as well whether they
//! touch where no vertex they share holds it ([`scx_check::faces_touch_pairs`], the check's test
//! of shells apart).
//!
//! Two faces that lie on each other cross by that test, and bodies made to stand against each other
//! touch. So what is found is asked again of the solids the filling would leave
//! ([`standing`](super::standing)): a crossing that is none there is passed over.
//!
//! **Closed sets.** Sheets that close on their own come as loosely ([`Build::kept_apart`]): two
//! closed sets through each other would be two solids that count the overlap twice. Their faces
//! are asked the same way, but bodies may stand against each other, and there the check finds
//! faces that cross too, two that lie on each other. What tells the two is whether the insides
//! overlap, each set taken as a solid of its own ([`scx_bodyq::contact`]). Two that overlap are
//! one in the other or through each other, and through each other is told by a face of one that
//! goes through a face of the other, or by a vertex on the wrong side. Where nothing of that is
//! found and the search settles nothing, two curved bodies that touch, the sets are taken as they
//! were given.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ContactError, Interiors, contact};
use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, Face, FaceId, RegionId, VertexId};
use scx_check::{CheckError, Finding, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_surface::{Aim, Short, same_surface};

use super::loose::side_of;
use super::standing::Lumps;
use super::{Plan, Unit, is_sheet, lost, not_solid, unit_alone};
use crate::error::{NestingPending, SolidFault, StitchError, StitchUnsupported};
use crate::stitch::Build;

impl Build<'_> {
    // perf: the full check's crossing test on each pair of faces whose boxes meet, one of them
    // of a filled set, before the result is given, and whether a sheet's face touches a solid's
    // (row PF6547)
    /// Why the spaces of `body` may not be filled: two faces cross, or are not proved not to.
    /// `body` is the trial body, with every face the filling would remove, and `sets` are the
    /// faces of the connected sets with a space to fill. A pair is asked where one of the two is
    /// of `sets`, but for two faces one solid came with, which the stitch did not bring
    /// together. Faces that lie on each other over an area cross; in a line or a point they only
    /// touch, which is not settled between a sheet and a solid of `sets` where no edge or vertex
    /// they share holds it. Neither is a fault where `lumps` prove that the one only stands against
    /// the other.
    pub(super) fn crossed(
        &self,
        body: &Brep,
        sets: &BTreeSet<FaceId>,
        lumps: &mut Lumps<'_>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<StitchError>, StitchError> {
        let mut pairs = [BTreeSet::new(), BTreeSet::new()];
        for &a in sets {
            let f = body.face(a).ok_or_else(lost)?;
            let bx = f.bounding_box().ok_or_else(|| self.face_query(a))?;
            let sheet = is_sheet(&self.draft, a)?;
            let own = (!sheet).then(|| self.name_face(a).0);
            for b in body.faces_meeting(bx).map(Face::id) {
                budget.charge(1)?;
                if a == b {
                    continue;
                }
                let other = is_sheet(&self.draft, b)?;
                if own.is_some_and(|own| own == self.name_face(b).0) && !other {
                    continue;
                }
                let [cross, touch] = &mut pairs;
                let asked = if sheet != other && sets.contains(&b) {
                    touch
                } else {
                    cross
                };
                asked.insert((a.min(b), a.max(b)));
            }
        }
        let [cross, touch] = pairs.map(|p| p.into_iter().collect::<Vec<_>>());
        let zone = cx.doc.resolution().zone();
        let mut met = answers(
            scx_check::faces_cross_pairs(body, &cross, budget, cx.stop),
            zone,
        )?;
        let touch = scx_check::faces_touch_pairs(body, &touch, budget, cx.stop);
        met.extend(answers(touch, zone)?);
        // a crossing first, then what touches, then what is not settled
        met.sort_by_key(|m| (m.how, m.a, m.b));
        for m in &met {
            if lumps.stand_apart(m.a, m.b, cx, budget)? || lumps.ends_on(m)? {
                continue;
            }
            // the sheet's face of the two, for the solid's stood before it
            let at = if is_sheet(&self.draft, m.a)? {
                m.a
            } else {
                m.b
            };
            return Ok(Some(self.at_fault(at, m.how)));
        }
        Ok(None)
    }

    /// The face `f` where two cross, or where it is not settled that they do not.
    pub(super) fn at_fault(&self, f: FaceId, how: How) -> StitchError {
        let (operand, face) = self.name_face(f);
        let at = Entity::Face(face);
        if how == How::Cross {
            return not_solid(operand, at, SolidFault::Crossing);
        }
        StitchError::Unsupported(StitchUnsupported::Nesting {
            operand,
            at,
            why: NestingPending::Touching,
        })
    }

    // perf: the full check's crossing test on each pair of faces of two closed sets whose boxes
    // meet, before the result is given; and where one pair meets, one contact search of the two
    // sets (issue 1059)
    /// The pairs of `units` proved to stand against each other at most, neither in the other:
    /// lesser first. `body` is the trial body the units are of, `plan` tells their sides.
    ///
    /// Two sets whose faces meet nowhere, and two that meet where the search settles nothing,
    /// are in no pair: which lies in which is still to be told, by one point of each.
    ///
    /// # Errors
    ///
    /// [`SolidFault::Crossing`] where two run through each other, and
    /// [`NestingPending::Touching`] where two faces are not proved not to cross.
    pub(super) fn kept_apart(
        &self,
        body: &Brep,
        units: &[Unit],
        plan: &Plan,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<BTreeSet<(usize, usize)>, StitchError> {
        let mut apart = BTreeSet::new();
        if units.len() < 2 {
            return Ok(apart);
        }
        let mut of: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (k, u) in units.iter().enumerate() {
            of.extend(u.faces.iter().map(|&(f, _)| (f, k)));
        }
        let mut pairs = Vec::new();
        for (&a, &i) in &of {
            let f = body.face(a).ok_or_else(lost)?;
            let bx = f.bounding_box().ok_or_else(|| self.face_query(a))?;
            for b in body.faces_meeting(bx).map(Face::id) {
                budget.charge(1)?;
                if a < b && of.get(&b).is_some_and(|&j| i != j) {
                    pairs.push((a, b));
                }
            }
        }
        // Each two sets that meet, by the faces that do.
        let mut sets: BTreeMap<(usize, usize), Vec<Met>> = BTreeMap::new();
        let zone = cx.doc.resolution().zone();
        let touch = scx_check::faces_touch_pairs(body, &pairs, budget, cx.stop);
        for m in answers(touch, zone)? {
            let [Some(&i), Some(&j)] = [m.a, m.b].map(|f| of.get(&f)) else {
                return Err(lost());
            };
            sets.entry((i.min(j), i.max(j))).or_default().push(m);
        }
        let mut alone: BTreeMap<usize, (Brep, RegionId)> = BTreeMap::new();
        for (&(i, j), met) in &sets {
            cx.stop.check()?;
            for k in [i, j] {
                if let Entry::Vacant(at) = alone.entry(k) {
                    let doc = *cx.doc;
                    at.insert(unit_alone(body, units, k, plan, doc, budget, cx.stop)?);
                }
            }
            let (Some(one), Some(other)) = (alone.get(&i), alone.get(&j)) else {
                return Err(lost());
            };
            let Insides { clear, told } = insides(&one.0, &other.0, zone, budget, cx.stop)?;
            if clear {
                // which lies in which is still to be told
                continue;
            }
            if told == Interiors::Disjoint {
                apart.insert((i, j));
                continue;
            }
            // One in the other, or through it. A face that lies on the other's, from inside, is
            // one surface with it; any other that goes into both goes through.
            let mut through = None;
            let mut open = None;
            for m in met {
                let known = match m.how {
                    How::Cross => &mut through,
                    How::Open => &mut open,
                    How::Touch => continue,
                };
                if known.is_none() && !m.on_one_surface(body)? {
                    *known = Some(m);
                }
            }
            // Through each other along edges alone, no two faces cross: the insides overlap, and
            // neither set is all in the other.
            if through.is_none() && told == Interiors::Overlap {
                let (Some(u), Some(v)) = (units.get(i), units.get(j)) else {
                    return Err(lost());
                };
                let [u_in, u_past] = sides(other, body, u, budget, cx.stop)?;
                let [v_in, v_past] = sides(one, body, v, budget, cx.stop)?;
                if (u_past || v_in) && (v_past || u_in) {
                    through = met.first();
                }
            }
            if let Some(m) = through {
                return Err(self.at_fault(m.a, How::Cross));
            }
            if let Some(m) = open {
                return Err(self.at_fault(m.a, How::Open));
            }
        }
        Ok(apart)
    }
}

/// How two solids lie against each other.
pub(super) struct Insides {
    /// Whether their faces are proved clear of each other. That says nothing of the insides: one
    /// solid may lie in the other.
    pub(super) clear: bool,
    /// Whether the insides overlap.
    pub(super) told: Interiors,
}

/// How `a` and `b` lie against each other; [`Interiors::Undecided`] too where the search ends
/// without an answer.
pub(super) fn insides(
    a: &Brep,
    b: &Brep,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Insides, StitchError> {
    let short = |e: &ContactError| match *e {
        ContactError::Short {
            why: Short::Stopped,
            ..
        }
        | ContactError::Query(BodyqError::Cancelled) => Some(StitchError::Cancelled),
        ContactError::Short {
            why: Short::Exhausted(x),
            ..
        } => Some(StitchError::Exhausted { limit: x.limit }),
        ContactError::Query(BodyqError::Exhausted { limit }) => {
            Some(StitchError::Exhausted { limit })
        }
        _ => None,
    };
    match contact(a, b, Aim::near(zone.mm()), budget, stop) {
        Ok(c) => Ok(Insides {
            clear: c.closest.gap.exceeds(zone.mm()) == Some(true),
            told: c.interiors,
        }),
        Err(e) => short(&e).map_or(
            Ok(Insides {
                clear: false,
                told: Interiors::Undecided,
            }),
            Err,
        ),
    }
}

/// Whether a vertex of `u` is proved in the solid `alone`, and whether one is proved past it. One
/// on its faces, or not told, says neither.
fn sides(
    (alone, region): &(Brep, RegionId),
    body: &Brep,
    u: &Unit,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[bool; 2], StitchError> {
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    let [mut within, mut past] = [false; 2];
    for &(f, _) in &u.faces {
        for use_ in body.face(f).ok_or_else(lost)?.uses() {
            for v in use_.edge().ends() {
                if !seen.insert(v) {
                    continue;
                }
                match side_of(alone, *region, body, v, budget, stop) {
                    Ok(Some(is)) => {
                        within |= is;
                        past |= !is;
                    }
                    Err(BodyqError::Exhausted { limit }) => {
                        return Err(StitchError::Exhausted { limit });
                    }
                    Err(BodyqError::Cancelled) => return Err(StitchError::Cancelled),
                    Ok(None) | Err(_) => {}
                }
                if within && past {
                    return Ok([true; 2]);
                }
            }
        }
    }
    Ok([within, past])
}

/// How two faces meet.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum How {
    /// Into both, or on each other.
    Cross,
    /// On the boundary of one, or in a tangent curve or a point.
    Touch,
    /// Not settled.
    Open,
}

/// Two faces that meet, the lower first, and the allowance they were asked to.
pub(super) struct Met {
    pub(super) a: FaceId,
    pub(super) b: FaceId,
    pub(super) how: How,
    pub(super) allowed: Length,
}

impl Met {
    /// Whether the two lie on one surface where both are, within the allowance.
    pub(super) fn on_one_surface(&self, body: &Brep) -> Result<bool, StitchError> {
        let [Some(a), Some(b)] = [self.a, self.b].map(|f| body.face(f)) else {
            return Err(lost());
        };
        let (Some(at), Some(bt)) = (a.bounding_box(), b.bounding_box()) else {
            return Err(lost());
        };
        let within = Resolution::new(self.allowed).unwrap_or_else(|| body.resolution());
        let over = at.intersect(bt).unwrap_or(at);
        Ok(same_surface(a.surface(), b.surface(), &over, within))
    }
}

/// What the pairs' tests answer, the found first: `zone` is the allowance of what they leave open.
fn answers(
    answer: Result<(Vec<Finding>, Vec<Undecided>), CheckError>,
    zone: Length,
) -> Result<Vec<Met>, StitchError> {
    let (found, open) = answer.map_err(|e| match e {
        CheckError::Exhausted { limit } => StitchError::Exhausted { limit },
        CheckError::Cancelled => StitchError::Cancelled,
        _ => lost(),
    })?;
    let found = found.iter().map(|f| match *f {
        Finding::FacesCross { a, b, allowed, .. } => Some((a, b, How::Cross, allowed)),
        Finding::ShellsTouch { a, b, allowed, .. } => Some((a, b, How::Touch, allowed)),
        _ => None,
    });
    let open = open.iter().map(|u| match *u {
        Undecided::FacesCross { a, b, .. }
        | Undecided::SsiRefused { a, b, .. }
        | Undecided::FacesTangent { a, b, .. }
        | Undecided::ShellsTouch { a, b, .. } => Some((a, b, How::Open, zone)),
        _ => None,
    });
    found
        .chain(open)
        .map(|m| {
            // the pairs' tests leave nothing else
            let (a, b, how, allowed) = m.ok_or_else(lost)?;
            Ok(Met { a, b, how, allowed })
        })
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::*;

    /// Two blocks that touch along a wall are apart, one in the other is not though their faces are
    /// clear, and a search that ends for lack of work says that and nothing of the two.
    #[test]
    fn a_search_cut_short_is_no_answer() {
        let doc = Document::default();
        let zone = doc.resolution().zone();
        let made = |o: [f64; 3], size: f64| {
            let f = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
            block(&f, [Length::from_mm(size); 3], &doc).unwrap().body
        };
        let big = made([0.0; 3], 10.0);
        for (o, clear, told) in [
            ([10.0, 3.0, 4.0], false, Interiors::Disjoint),
            ([3.0; 3], true, Interiors::Overlap),
            ([20.0, 3.0, 4.0], true, Interiors::Disjoint),
        ] {
            let small = made(o, 3.0);
            for [a, b] in [[&big, &small], [&small, &big]] {
                let ask = |limit: u64| {
                    let mut budget = Budget::new(limit);
                    let got = insides(a, b, zone, &mut budget, &Stop::new());
                    (got, budget.used())
                };
                let (got, work) = ask(u64::MAX);
                let got = got.unwrap();
                assert_eq!((got.clear, got.told), (clear, told), "{o:?}");
                for limit in 0..work {
                    let got = ask(limit).0;
                    assert!(
                        matches!(got, Err(StitchError::Exhausted { limit: l }) if l == limit),
                        "{o:?}, {limit} of {work}"
                    );
                }
            }
        }
    }
}
