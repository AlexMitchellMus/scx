// Written for solidcorex. Apache-2.0.
//! The boss split (issue 2622): an outward offset whose bosses grow past the face they stand on. It is
//! the feature split (`crate::features`) turned the other way.
//!
//! The faces' offset keeps the topology, so the foot of a boss stays an edge between the boss and its
//! face. The boss grows by the wall on every side, and its face need not: a disc's side between two
//! rounded rims stays as high as it is, and a pipe on it grows out over the rounds. The foot then crosses
//! the face's other edges and the join is refused.
//!
//! **Why it holds.** Let the body be `A` and `B` together: `A` is the body with the boss deleted, `B` what
//! that took away, both by the Boolean, which also shows that `A` has nothing the body has not. A point
//! lies within the wall of the body exactly when it lies within the wall of `A` or of `B`, so the grown
//! body is `grow(A) ∪ grow(B)`. The joins match the offset's. The edges `A` and `B` meet in, the foot, are
//! concave along their whole length, and there the union lets the moved walls run into each other as the
//! offset does, on whatever face of `A` the boss's wall comes to. Every other edge is an edge of `A` or of
//! `B` with its two faces, and is joined there.
//!
//! **The cap.** `B` ends on `A` in a cap, a piece of the face the boss stands on, which is no face of the
//! body. It stays where it is while the walls of `B` grow and run on along its surface. The union is taken
//! only where nothing of the cap is left in it. The cap then lies inside `grow(A)`, and so does what the
//! walls and the cap make with each other at its rim; and what of `B`'s growth lies behind the cap is
//! within the wall of the cap, so of `A`.
//!
//! **A deeper cap.** The grown walls need not meet the cap's surface all round: a pipe beside the axis of
//! a disc grows out past the cylinder its cap lies on. Then, and where some of the cap is left, the cap
//! goes on a plane square to the direction the walls run in, further into `A` than the cap is anywhere by
//! the wall, as a face of `B` moves that is no cap. The boss so made is `B` and a piece of `A` behind it,
//! which the Boolean shows, by its having nothing the body has not. The body is `A` and that boss
//! together as well, and all that is said above holds of the two. Where some of this cap is left too, as
//! where the boss has grown past an open rim of its face, the split declines.
//!
//! **What the union may not do.** The walls of `B` run on inside `A`, where the body has no walls. Under an
//! open face, which stays where it is, or by an edge between two of them, they may come out of `grow(A)`
//! again there, as a ridge in a pocket. And `A` may grow over an open face of `B`. So the split declines
//! where an open face is gone or has a neighbour it had not in the body, and where a face of the boss is
//! there in two pieces.
//!
//! **The bosses.** A boss on a face `F` is the faces reached from one another without crossing `F`, every
//! edge they share with `F` concave along its whole length. It is found by the edges, not by the loops of
//! `F`: a seam of `F` that runs into the foot joins it to the outline, and changes nothing here.
//!
//! **Where.** Only where the outward offset refuses with `TopologyChanges` naming `F`, which moves. The
//! bosses on it are split off, and `A` and `B` are grown in the same way each. Every split leaves fewer
//! faces to move on either side, so this ends. A step that refuses is the split's decline, and the
//! offset's refusal stands: so it is for a boss whose deletion refuses, as with another boss on it that
//! reaches over the rest of the body.

use std::collections::BTreeSet;

use scx_bodyq::{ConvexAlong, convex_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, Origin, Use};
use scx_local::Replaced;
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface};

use crate::error::{OffsetError, OffsetUnsupported};
use crate::features::{came_of, kept, parted};
use crate::join::{Join, Offset, offset_faces_opened};
use crate::shell::{offset_origins, operands_as, solid_boolean};

/// `body` grown by `asks`, its faces' own distances, all outwards and joined by [`Join::Extend`], open
/// through `opened`, where the offset was refused with `refused`: the bosses on the faces that names are
/// grown apart and united with the rest (module docs). `None` where there is no such boss or a step
/// refuses.
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
// perf: only on an offset already refused: a deletion, two Booleans and an offset for the rest, and for
// each boss an offset and a Boolean.
pub(crate) fn grown(
    body: &Brep,
    asks: &[(FaceId, Length)],
    opened: &BTreeSet<FaceId>,
    refused: &OffsetError,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. }) = refused else {
        return Ok(None);
    };
    let mut tried = BTreeSet::new();
    for &(on, by) in asks {
        if by.mm() <= 0.0 || !faces.contains(&on) || !tried.insert(on) {
            continue;
        }
        let bosses = on_face(body, on, cx)?;
        if bosses.is_empty() {
            continue;
        }
        let made = match apart(body, asks, opened, &bosses, cx) {
            Err(e) => kept(e)?,
            Ok(made) => made,
        };
        if made.is_some() {
            return Ok(made);
        }
    }
    Ok(None)
}

/// The faces of every boss of `body` on its face `on` (module docs, **The bosses**).
fn on_face(body: &Brep, on: FaceId, cx: &Cx<'_>) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut found = BTreeSet::new();
    let mut seen = BTreeSet::from([on]);
    let mut budget = Budget::unlimited();
    let beside = |f: FaceId| {
        (body.face(f).into_iter())
            .flat_map(Face::uses)
            .flat_map(|u| u.edge().fins().map(move |x| (u.edge().id(), x.face)))
            .collect::<Vec<_>>()
    };
    for (_, start) in beside(on) {
        if !seen.insert(start) {
            continue;
        }
        let mut piece = BTreeSet::from([start]);
        let mut stack = vec![start];
        let mut foot = BTreeSet::new();
        while let Some(f) = stack.pop() {
            for (e, next) in beside(f) {
                if next == on {
                    foot.insert(e);
                } else if seen.insert(next) {
                    piece.insert(next);
                    stack.push(next);
                }
            }
        }
        let concave = foot.iter().all(|&e| {
            let along = convex_along(body, e, EFF_ZERO_RAD, &mut budget, cx.stop);
            matches!(along, Ok(ConvexAlong::Concave))
        });
        // A stop reads as an edge that is not concave.
        if cx.stop.is_set() {
            return Err(OffsetError::Stopped);
        }
        if concave {
            found.extend(piece);
        }
    }
    Ok(found)
}

/// `body` grown by `asks`, open through `opened`: without the faces `bosses`, and what those took away,
/// each grown alone and all united. `None` where the two parts are not the body, where one has a face of
/// neither, or where a boss's cap is not inside the rest once grown.
///
/// # Errors
///
/// Those of the steps.
fn apart(
    body: &Brep,
    asks: &[(FaceId, Length)],
    opened: &BTreeSet<FaceId>,
    bosses: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let faces: Vec<FaceId> = bosses.iter().copied().collect();
    let rest = scx_local::delete_picks_alone(body, &faces, cx).map_err(OffsetError::Local)?;
    let mut read = Report::empty(0);
    if !within(&rest.body, body, &mut read, cx)? {
        return Ok(None);
    }
    let took = solid_boolean(body, &rest.body, BooleanOp::Subtract, cx);
    let took = took.map_err(OffsetError::Boolean)?;
    let Some(asked) = moved(&rest.body, asks, opened, &BTreeSet::new()) else {
        return Ok(None);
    };
    let grown = outward(&rest.body, &asked, cx)?;
    let mut made = rest.kind().then(grown);
    made.report.extend(took.report.kind());
    let lumps: Vec<_> = took.body.lumps().collect();
    for lump in lumps {
        let (boss, _) = took.body.part(&[lump], cx.doc).map_err(parted)?;
        // What came of the rest's faces: the boss itself keeps the body's.
        let caps: BTreeSet<FaceId> = (boss.faces().map(Face::id))
            .filter(|&f| came_of(&took.changes, f).any(|o| matches!(o, Origin::Operand(..))))
            .collect();
        let Some(asked) = moved(&boss, asks, opened, &caps) else {
            return Ok(None);
        };
        // perf: a second growth of the boss, and two steps before it, where the first is not taken.
        let both = match united(&made.body, &boss, &asked, &caps, cx) {
            Ok(Some(both)) => both,
            Err(e) if !e.declines() => return Err(e),
            Ok(None) | Err(_) => {
                let Some(deep) = deepened(&boss, &caps, &asked, cx)? else {
                    return Ok(None);
                };
                if !within(&deep.body, body, &mut read, cx)? {
                    return Ok(None);
                }
                read.extend(deep.report.kind());
                let Some(both) = united(&made.body, &deep.body, &asked, &caps, cx)? else {
                    return Ok(None);
                };
                both
            }
        };
        made = made.then(both);
    }
    if !openings_stay(body, opened, &made) || !in_one_piece(bosses, &made) {
        return Ok(None);
    }
    made.report.extend(read);
    Ok(Some(made))
}

/// The faces of the body the offset was made of that its face `f` came of; `None` where it came of
/// something else as well.
fn faces_of(made: &Done<Offset>, f: FaceId) -> Option<BTreeSet<FaceId>> {
    came_of(&made.changes, f)
        .map(|o| match o {
            Origin::Face(x) | Origin::Offset(Entity::Face(x)) => Some(x),
            _ => None,
        })
        .collect()
}

/// Whether each face of `body` that is `opened` is there in `made` with no neighbour it had not before
/// (module docs, **What the union may not do**).
fn openings_stay(body: &Brep, opened: &BTreeSet<FaceId>, made: &Done<Offset>) -> bool {
    let beside = |b: &Brep, f: FaceId| -> BTreeSet<FaceId> {
        (b.face(f).into_iter().flat_map(Face::uses))
            .flat_map(|u| u.edge().fins().map(|x| x.face))
            .filter(|&n| n != f)
            .collect()
    };
    opened.iter().all(|&open| {
        let before = beside(body, open);
        let mut left = (made.body.faces().map(Face::id))
            .filter(|&f| faces_of(made, f).is_none_or(|of| of.contains(&open)))
            .peekable();
        left.peek().is_some()
            && left.all(|f| {
                let own = faces_of(made, f).is_some_and(|of| of.is_subset(opened));
                own && (beside(&made.body, f).into_iter())
                    .all(|n| faces_of(made, n).is_some_and(|of| of.is_subset(&before)))
            })
    })
}

/// Whether no face of the `bosses` is in `made` more than once (module docs, **What the union may not
/// do**).
fn in_one_piece(bosses: &BTreeSet<FaceId>, made: &Done<Offset>) -> bool {
    let mut seen = BTreeSet::new();
    (made.body.faces())
        .filter_map(|f| faces_of(made, f.id()))
        .flatten()
        .filter(|f| bosses.contains(f))
        .all(|f| seen.insert(f))
}

/// Whether nothing of `part` lies outside `body`; the Boolean's report goes to `read`.
fn within(
    part: &Brep,
    body: &Brep,
    read: &mut Report<Offset>,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let past = solid_boolean(part, body, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    read.extend(past.report.kind());
    Ok(past.body.lumps().next().is_none())
}

/// `rest` with `boss` grown as `asked`, the faces `caps` of the boss where they are; `None` where some of
/// a cap is left (module docs, **The cap**).
///
/// # Errors
///
/// Those of the steps.
fn united(
    rest: &Brep,
    boss: &Brep,
    asked: &Asked,
    caps: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let grown = outward(boss, asked, cx)?;
    let both = solid_boolean(rest, &grown.body, BooleanOp::Union, cx);
    let mut both = both.map_err(OffsetError::Boolean)?;
    let of = |x: Entity| offset_origins(&grown.changes, x);
    let capped = |x: Entity| {
        of(x)
            .iter()
            .any(|o| matches!(o, Origin::Offset(Entity::Face(c)) if caps.contains(c)))
    };
    let left = both.body.faces().any(|f| {
        came_of(&both.changes, f.id()).any(|o| matches!(o, Origin::Operand(_, x) if capped(x)))
    });
    if left {
        return Ok(None);
    }
    // Each face the boss brought is the offset of the body's face it was.
    both.changes = operands_as(both.changes, of);
    let mut both = both.kind();
    both.report.extend(grown.report);
    Ok(Some(both))
}

/// `boss` with each of `caps` on a plane square to the walls that end on it, further in than the cap
/// reaches anywhere by the most any face is `asked` to move. `None` where the walls do not all run along
/// one direction.
///
/// # Errors
///
/// The replacement's.
fn deepened(
    boss: &Brep,
    caps: &BTreeSet<FaceId>,
    asked: &Asked,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Replaced>>, OffsetError> {
    let by = asked.faces.iter().map(|a| a.1.mm()).fold(0.0, f64::max);
    let mut with = Vec::new();
    for cap in caps.iter().filter_map(|&f| boss.face(f)) {
        let Some(plane) = square_to_walls(boss, cap, caps, by) else {
            return Ok(None);
        };
        with.push((cap.id(), plane));
    }
    let made = scx_local::replace_faces(boss, &with, cx).map_err(OffsetError::Local)?;
    Ok(Some(made))
}

/// The plane [`deepened`] puts the face `cap` of `boss` on, `by` further in than the cap's deepest point,
/// which is one of its rim's: a plane, a cylinder and a cone run straight on from any point of theirs that
/// is deepest among those near it. `None` for a cap on another surface.
fn square_to_walls(
    boss: &Brep,
    cap: Face<'_>,
    caps: &BTreeSet<FaceId>,
    by: f64,
) -> Option<Surface> {
    if !matches!(
        cap.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    ) {
        return None;
    }
    let walls: BTreeSet<FaceId> = (cap.uses().flat_map(|u| u.edge().fins()))
        .map(|x| x.face)
        .filter(|f| !caps.contains(f))
        .collect();
    // Of each wall its axis, or a flat one's normal.
    let walls: Vec<(bool, Vec3)> = (walls.iter())
        .map(|&f| match boss.face(f)?.surface() {
            Surface::Cylinder(c) => Some((true, c.frame().z().as_vec())),
            Surface::Cone(c) => Some((true, c.frame().z().as_vec())),
            Surface::Plane(p) => Some((false, p.frame().z().as_vec())),
            _ => None,
        })
        .collect::<Option<_>>()?;
    let axis = walls.iter().find(|w| w.0).map(|w| w.1);
    let run = axis.or_else(|| {
        let &(_, first) = walls.first()?;
        let turned = |n: Vec3| !n.is_parallel_to(first, EFF_ZERO_RAD);
        let &(_, other) = walls.iter().find(|w| turned(w.1))?;
        first.cross(other).normalized().map(UnitVec3::as_vec)
    })?;
    let along = |&(axis, d): &(bool, Vec3)| {
        if axis {
            d.is_parallel_to(run, EFF_ZERO_RAD)
        } else {
            d.is_perpendicular_to(run, EFF_ZERO_RAD)
        }
    };
    if !walls.iter().all(along) {
        return None;
    }
    // Into the rest is out of the boss at its cap.
    let normal = (cap.surface()).normal(cap.inner_uv()?, [Approach::Above; 2])?;
    let out = crate::caps::outward(cap)?;
    let into = if run.dot(normal.as_vec()) * out < 0.0 {
        -run
    } else {
        run
    };
    let mut deepest: Option<Point3> = None;
    for e in cap.uses().map(Use::edge) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let [_, far] = curve.ends_along(interval.min(), interval.max(), into)?;
        if deepest.is_none_or(|d| (far - d).dot(into) > 0.0) {
            deepest = Some(far);
        }
    }
    let at = deepest? + into * by;
    Some(Surface::Plane(Plane::new(Frame::new(
        at,
        into * out,
        into.any_perp().as_vec(),
    )?)))
}

/// What a boss or the rest of the body is asked to do: its faces that move, each with its distance, and
/// those that are open.
struct Asked {
    faces: Vec<(FaceId, Length)>,
    open: BTreeSet<FaceId>,
}

/// What of `asks` and of `opened` is on `part`, whose faces are the body's but for `caps`; `None` where
/// another face is in neither.
fn moved(
    part: &Brep,
    asks: &[(FaceId, Length)],
    opened: &BTreeSet<FaceId>,
    caps: &BTreeSet<FaceId>,
) -> Option<Asked> {
    let mut asked = Asked {
        faces: Vec::new(),
        open: BTreeSet::new(),
    };
    for f in part.faces().map(Face::id).filter(|f| !caps.contains(f)) {
        if opened.contains(&f) {
            asked.open.insert(f);
        } else {
            asked.faces.push(*asks.iter().find(|a| a.0 == f)?);
        }
    }
    Some(asked)
}

/// `part` grown as `asked`: by its faces' offset, or by the split of its own bosses where that is refused.
///
/// # Errors
///
/// The offset's refusal; [`grown`]'s errors.
fn outward(part: &Brep, asked: &Asked, cx: &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> {
    let Asked { faces, open } = asked;
    match offset_faces_opened(part, faces, open, Join::Extend, cx) {
        Ok(made) => crate::apex::capped(part, faces, Join::Extend, made.done, cx),
        Err(e) => grown(part, faces, open, &e, cx)?.ok_or(e),
    }
}
