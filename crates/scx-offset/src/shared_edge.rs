// Written for solidcorex. Apache-2.0.
//! The thicken of a sheet with an edge of three or more faces (row `PF7243`, ruling D194: one
//! piece): a floor with a rib stitched on it, ribs that cross, webs above and below a floor.
//!
//! **Parts.** At such an edge the faces that run on smoothly into each other
//! ([`scx_bodyq::partners`], the rule the stitch faces sheets by) go through as one: the two halves
//! of the floor. Faces joined so, or across an edge of two faces, are one part. Every other face at
//! the edge begins a part of its own that stands on the edge: the rib.
//!
//! **The body.** Each part is taken out of the sheet with the sheet's ids, thickened as it would be
//! alone ([`crate::thicken`]), and joined to the others by one union each. So no material is
//! counted twice and no face is left inside.
//!
//! **Why nothing is left open** where the wall reaches the same distance `h` to both sides. The end
//! wall of a part at the edge is swept by the part's normals there, so each point of it is within
//! `h` of the edge itself. The edge lies on the part that goes through, so the nearest point `q` of
//! that part is within `h` too, and unless `q` is on that part's open rim the line to it is square
//! to the part: the point is in its wall. That uses the distance to the edge, not the tangent plane
//! there, so it holds at any lean, for a curved floor on its hollow side as on the other, and
//! for a rib that bends beside the edge. Nearer to the floor's rim than `h` the rib may stand out
//! over it, as the same parts thickened by hand and joined do.
//!
//! **Why the order does not matter.** The body is the union of the parts' solids, and each of those
//! is fixed by the sheet alone: nothing of one part is read to make another. So where two pairs
//! run on through one edge, two ribs that cross, straight or at a slant, it need not be said which
//! goes through.
//!
//! **Not joined** ([`SheetWhy::Shared`], naming the edge): no two faces run on; it is not clear
//! which do; a part comes back to an edge it goes through or begins at; a wall not the same on both
//! sides, for the side of the rib is then the caller's to say, and a natural normal is not
//! something they see.
//!
//! The pin has no such sheet to thicken: its stitch joins two of the faces and leaves the third
//! beside them (docs/12 `three-sheets-on-one-edge-joins-two`).

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{AtEdge, BodyqError, Partner, partners};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Mm, Raise, Report, Warning, WarningKind, carried};
use scx_brep::{Brep, Changes, Edge, EdgeShape, Entity, FaceId, Operand, Origin, UseGeom, Voids};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, SharedWhy, SheetWhy};
use crate::join::Join;
use crate::thicken::{Thicken, Thickened, thicken};

/// The union's second operand.
const NEXT: Operand = Operand::from_raw(1);

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn sheet(why: SheetWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Sheet(why))
}

/// Whether three or more face uses meet in the edge: not one collapsed to a point.
fn shared(e: &Edge<'_>) -> bool {
    e.fins().len() > 2 && matches!(e.shape(), EdgeShape::Curve { .. })
}

/// Whether the sheet has an edge of three or more faces.
pub(crate) fn any(body: &Brep) -> bool {
    body.edges().any(|e| shared(&e))
}

/// The thicken of a sheet with an edge of three or more faces (module docs), its arguments
/// passed.
pub(crate) fn thickened(
    body: &Brep,
    how: Thicken,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let mut budget = cx.budget();
    let split = parts(body, &mut budget, cx.stop);
    let read = budget.used();
    cx.scratch.note_charged(read);
    let split = split?;
    let reach = match how {
        Thicken::Both { out, inside } if out == inside => out.mm(),
        _ => {
            let edge = body.edges().find(shared).ok_or_else(defect)?.id();
            let why = SharedWhy::SideNotSaid;
            return Err(sheet(SheetWhy::Shared { edge, why }));
        }
    };
    let mark = cx.scratch.owed_mark();
    let all: BTreeSet<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mut made: Option<Done<Thickened>> = None;
    for part in &split {
        let others: BTreeSet<FaceId> = all.difference(part).copied().collect();
        let mut draft = body.edit();
        draft
            .remove_faces(&others, &BTreeSet::new(), &BTreeSet::new(), Voids::Joined)
            .map_err(|_| defect())?;
        let (alone, taken) = draft
            .finish(cx.doc)
            .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
        let mut next = cx.metered(&mut budget, |cx| thicken(&alone, how, join, cx))?;
        next.changes = taken.then(next.changes, &next.body, |o| o);
        made = Some(match made {
            None => next,
            Some(so_far) => joined(so_far, next, &mut budget, cx)?,
        });
    }
    let mut made = made.ok_or_else(defect)?;
    for part in &split {
        if gone(part, &made.changes)
            && let Some(&face) = part.first()
        {
            made.report.warnings.push(Warning {
                entity: Entity::Face(face),
                kind: WarningKind::PartInsideWall {
                    reach: Mm::new(reach),
                },
            });
        }
    }
    made.report = made.report.plus_work(read);
    made.settle(cx.scratch, mark);
    Ok(made)
}

/// The sheet's parts (module docs), each by its faces, in the order of their lowest face.
fn parts(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BTreeSet<FaceId>>, OffsetError> {
    let many: Vec<Edge<'_>> = body.edges().filter(shared).collect();
    // Part sets, and the sheet's pieces, which every edge joins.
    let mut of: Vec<usize> = (0..body.face_slots()).collect();
    let mut whole = of.clone();
    for e in body.edges() {
        let fins: Vec<usize> = e.fins().map(|f| f.face.index()).collect();
        for pair in fins.windows(2) {
            if let &[a, b] = pair {
                union_find::join(&mut whole, a, b);
                if fins.len() == 2 {
                    union_find::join(&mut of, a, b);
                }
            }
        }
    }
    let count = body
        .faces()
        .map(|f| union_find::root(&mut whole, f.id().index()))
        .collect::<BTreeSet<_>>()
        .len();
    if count != 1 {
        return Err(sheet(SheetWhy::Pieces { count }));
    }
    // One more than the edges: a part of the budget is kept for what follows.
    let each = budget.remaining() / (many.len() as u64 + 1);
    // At each edge, a face of every part that is there, once for each time it is.
    let mut there = Vec::with_capacity(many.len());
    for e in &many {
        let refused = |why| sheet(SheetWhy::Shared { edge: e.id(), why });
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(defect());
        };
        let uses: Vec<_> = e.uses().collect();
        let on: Vec<AtEdge<'_>> = uses
            .iter()
            .map(|u| AtEdge {
                face: u.face().id(),
                surface: u.face().surface(),
                image: match u.geom() {
                    UseGeom::Pcurve { curve, .. } => Some((curve, u.sense())),
                    UseGeom::Point(_) => None,
                },
                sense: u.sense(),
            })
            .collect();
        let mut mine = Budget::new(each);
        let read = partners(curve, *interval, &on, &mut mine, stop);
        budget
            .charge(mine.used())
            .map_err(|_| OffsetError::Exhausted)?;
        let read = read.map_err(|e| match e {
            BodyqError::Cancelled => OffsetError::Stopped,
            _ => defect(),
        })?;
        if read.contains(&Partner::Unclear) {
            return Err(refused(SharedWhy::Unclear));
        }
        let mut begins = Vec::new();
        let mut through = false;
        for (i, (partner, u)) in read.iter().zip(&on).enumerate() {
            if let &Partner::One(j) = partner {
                through = true;
                let other = on.get(j).ok_or_else(defect)?.face;
                union_find::join(&mut of, u.face.index(), other.index());
                if j < i {
                    continue;
                }
            }
            begins.push(u.face);
        }
        if !through {
            return Err(refused(SharedWhy::NoneRunsOn));
        }
        there.push((e.id(), begins));
    }
    // Asked once every edge is read: a pair at one edge may bring a part back to another.
    for (edge, begins) in there {
        let mut seen = BTreeSet::new();
        for f in begins {
            if !seen.insert(union_find::root(&mut of, f.index())) {
                let why = SharedWhy::OnItself;
                return Err(sheet(SheetWhy::Shared { edge, why }));
            }
        }
    }
    let mut sets: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
    for f in body.faces() {
        let root = union_find::root(&mut of, f.id().index());
        sets.entry(root).or_default().insert(f.id());
    }
    let mut sets: Vec<BTreeSet<FaceId>> = sets.into_values().collect();
    sets.sort_unstable_by_key(|s| s.first().copied());
    Ok(sets)
}

/// The union of `a` and `b`, two parts' solids, as one edit of the sheet both came from. Their
/// reports and the union's are composed, every warning and raise of either on what its entity became
/// (one whose entity is not on the body goes with it), and both bodies' notes stay.
fn joined(
    a: Done<Thickened>,
    b: Done<Thickened>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let both = cx
        .metered(budget, |cx| boolean(&a.body, &b.body, BooleanOp::Union, cx))
        .map_err(|e: BooleanError| match e.kind() {
            ErrorKind::Cancelled => OffsetError::Stopped,
            ErrorKind::Exhausted => OffsetError::Exhausted,
            _ => OffsetError::Boolean(e),
        })?;
    let on_body = |of: Report<Thickened>, from| {
        let raised = of.raised.iter().flat_map(|r| {
            // a raise goes where its entity went, as a warning on it does
            let at = Warning {
                entity: r.entity,
                kind: WarningKind::AccuracyRaised,
            };
            let to = carried(&[at], from, &both.changes, &both.body);
            to.into_iter().map(|w| Raise {
                entity: w.entity,
                ..*r
            })
        });
        let raised = raised.collect();
        Report {
            warnings: carried(&of.warnings, from, &both.changes, &both.body),
            raised,
            ..of
        }
    };
    let report = on_body(a.report, None)
        .then(on_body(b.report, Some(NEXT)))
        .then(both.report.kind());
    let changes = a.changes.reunite(&b.changes, both.changes, &both.body);
    let mut done = Done::new(both.body, changes, report);
    done.note_all(&a.body);
    done.note_all(&b.body);
    Ok(done)
}

/// Whether no face of the body comes from a face of `part`, on either side of the sheet.
fn gone(part: &BTreeSet<FaceId>, changes: &Changes) -> bool {
    let from = |o: &Origin| match o {
        Origin::Face(f) | Origin::Offset(Entity::Face(f)) => part.contains(f),
        _ => false,
    };
    let faces = &changes.faces;
    part.iter().all(|&f| faces.kept(f).is_empty())
        && !faces.created.iter().any(|(_, o)| o.iter().any(from))
        && !faces.merged.iter().any(|m| m.taken.iter().any(from))
}
