// Written for solidcorex. Apache-2.0.
//! The flat top of a block that stands on a plate, turned or drafted until it goes below the
//! plate's face (#741, row `PF11756`): [`AtPlate`] says what happens there.
//!
//! **Read first.** The walls across the top's outline end on faces that look the way the top does,
//! the plate. Where the new plane stays over every such edge the option has no say, and the move
//! is made as any other. Nothing is built before that is told.
//!
//! **Stop.** The block is clipped by the new plane and the plate stays whole ([`super::cap`]).
//! Where nothing of the block is left it goes, its hole in the plate closed. That is a change of
//! the topology alone and holds for a block of any section, on any plate. What is not made is
//! left to the plain move, which builds the block that loses a corner of its foot or none, takes
//! nothing out of the plate, and whose refusal is given as [`MoveUnsupported::StopAtPlate`].
//!
//! **Cut in.** The space the top sweeps is taken, out of the plate too ([`crate::swept`]). That
//! space is made where the whole top sinks. Where the hinge is on the block's edge or over its
//! top, the top is raised first, clear of the new plane and as high again as the block stands, and
//! sweeps from there: the same body, as the walls run on to the new plane either way. So the
//! hinge's place decides nothing. The raise is made only where it passes nothing.

use super::cap::{Near, clipped, past, used_up};
use super::{
    Affine, BTreeSet, Brep, Cx, Done, FaceId, LocalDefect, LocalError, LocalRefusal, Motion,
    MoveUnsupported, Moved, Point3, Report, Surface, Sweep, Swept, Vec3, met_around, swept,
};
use crate::loops::{flat_face, flat_net};
use crate::swept::Search;
use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_brep::{EdgeId, EdgeShape, Entity, Face};
use scx_curve::Curve;
use scx_num::{budget::Budget, extent3d::Extent3d, fmath, frame::Frame};
use scx_surface::Plane;

/// What the flat top of a block on a plate does where it is turned
/// ([`move_faces_with`](crate::move_faces_with)) or drafted
/// ([`draft_faces_with`](crate::draft_faces_with)) so far that it goes below the plate's face.
///
/// `CutIn` and `Stop` each mean one thing wherever the hinge is. A top pushed straight down is no
/// tilt and the choice has no say in it. A feature that holds a tilt saves the choice with
/// it; a move saved before there was a choice holds `AsBefore`, a draft `Stop`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AtPlate {
    /// The top goes on into the plate, and out of its other side if it reaches that.
    CutIn,
    /// The top ends at the plate's face and the plate stays whole. A block with nothing left goes.
    /// What [`draft_faces`](crate::draft_faces) does.
    Stop,
    /// The mixed behaviour from before there was a choice, kept for saved work, and what
    /// [`move_faces`](crate::move_faces) does. Never offer it for a new feature. A turn always built
    /// keeps its body: one with the hinge beside the block cuts in, one with the hinge on or over the
    /// top that takes no more than a corner off the foot stops at the plate. A turn always refused, a
    /// side of the foot gone, is made as [`AtPlate::CutIn`] makes it, and
    /// [`WarningKind::CutIntoPlate`] says so. For a draft it is [`AtPlate::Stop`].
    AsBefore,
}

impl AtPlate {
    /// The choices a user is given.
    pub const OFFERED: [Self; 2] = [Self::CutIn, Self::Stop];

    /// The stable code, to save with a feature.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::CutIn => "cut_in",
            Self::Stop => "stop",
            Self::AsBefore => "as_before",
        }
    }

    /// The choice of a saved [`Self::code`]; `None` for any other word.
    #[must_use]
    pub fn from_code(code: &str) -> Option<Self> {
        [Self::CutIn, Self::Stop, Self::AsBefore]
            .into_iter()
            .find(|a| a.code() == code)
    }
}

/// Where the new plane stands to the edges a block's walls end on at the plate.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// Over all of them by more than the resolution.
    Clear,
    /// Within the resolution of the highest, or not told.
    Open,
    /// Under one by more than the resolution.
    Under,
}

/// A block's top against the plane it goes to.
struct Read {
    reach: Reach,
    /// Whether every side of the foot keeps a part over the plate: a corner goes at most.
    sides_keep: bool,
    /// The plate's face, the first where there are several.
    deck: FaceId,
    /// How high the top stands over the plate, at least.
    stands: f64,
    /// The block as the faces of one hole in a plate, where it is that.
    whole: Option<Whole>,
}

struct Whole {
    deck: FaceId,
    /// The place of the foot among the plate's loops.
    foot: usize,
    walls: BTreeSet<FaceId>,
    /// The most that stands of the block under the new plane, square to it.
    left: f64,
    /// No less than the foot's area.
    area: f64,
}

/// How far the edge's points lie past the plane through `o` square to `n`: at least and at most
/// for the lowest and the highest of them.
fn span(e: scx_brep::Edge<'_>, o: Point3, n: Vec3) -> [f64; 3] {
    let ends = [e.start().point(), e.end().point()].map(|p| past(o, n, p));
    let sure = ends[0].lo.max(ends[1].lo);
    let [low, high] = [ends[0].lo.min(ends[1].lo), ends[0].hi.max(ends[1].hi)];
    if is_line(e) {
        return [low, sure, high];
    }
    // Its middle is a point of it, its box holds all of it.
    let sure = e.middle().map_or(sure, |m| sure.max(past(o, n, m).lo));
    let Some(b) = e.bounding_box() else {
        return [f64::NEG_INFINITY, sure, f64::INFINITY];
    };
    let all = b.corners().map(|p| past(o, n, p));
    [
        all.iter().fold(low, |m, x| m.min(x.lo)),
        sure,
        all.iter().fold(high, |m, x| m.max(x.hi)),
    ]
}

fn is_line(e: scx_brep::Edge<'_>) -> bool {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

fn ends_of(e: scx_brep::Edge<'_>) -> [Point3; 2] {
    [e.start().point(), e.end().point()]
}

/// Whether the flat face `d` looks the way `out` goes.
fn looks(body: &Brep, d: FaceId, out: Vec3, zone: f64) -> bool {
    let on = body.face(d).and_then(|f| flat_face(f, zone));
    on.is_some_and(|(_, m)| (m - out).length() <= 1e-9)
}

/// [`span`] of the part of the straight edge `e` that lies under one of the straight edges `over`,
/// by the ends of each; of all of it where `over` is empty or `e` is no line. `None` where no more
/// than the resolution of it does.
fn part_under(
    e: scx_brep::Edge<'_>,
    over: &[[Point3; 2]],
    (o, n): (Point3, Vec3),
    zone: f64,
) -> Option<[f64; 3]> {
    let [a, b] = ends_of(e);
    let long = (b - a).length();
    if over.is_empty() || !is_line(e) || long <= zone {
        return Some(span(e, o, n));
    }
    let way = (b - a) * (1. / long);
    let mut out: Option<[f64; 3]> = None;
    for ends in over {
        let [s, t] = ends.map(|p| (p - a).dot(way).clamp(0., long));
        if (s - t).abs() <= zone {
            continue;
        }
        let [x, y] = [s, t].map(|s| past(o, n, a + way * s));
        let part = [x.lo.min(y.lo), x.lo.max(y.lo), x.hi.max(y.hi)];
        out = Some(out.map_or(part, |q| {
            [q[0].min(part[0]), q[1].max(part[1]), q[2].max(part[2])]
        }));
    }
    out
}

/// The face `cap` read as a block's top on a plate, against the plane through `o` whose unit
/// normal `n` looks out of the block. `None` where no wall beside it ends on a face that looks the
/// way it does.
fn read(
    body: &Brep,
    cap: Face<'_>,
    (at, out): (Point3, Vec3),
    (o, n): (Point3, Vec3),
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Read>, LocalError> {
    let zone = body.resolution().zone().mm();
    let Some(outline) = cap.loops().next() else {
        return Ok(None);
    };
    let mut walls = BTreeSet::new();
    for u in outline.uses() {
        tick()?;
        walls.extend(u.edge().fins().map(|x| x.face).filter(|&f| f != cap.id()));
    }
    let mut feet = BTreeSet::<EdgeId>::new();
    let mut decks = BTreeSet::new();
    let mut others = false;
    let (mut sure, mut most) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut stands = f64::INFINITY;
    let mut sides_keep = true;
    for wall in walls.iter().filter_map(|&w| body.face(w)) {
        // A wall the plate runs on in is the block's only under the top's own edge.
        let shared = wall.uses().any(|u| {
            let mut beside = u.edge().fins().map(|x| x.face);
            beside.any(|d| {
                d != cap.id() && d != wall.id() && !walls.contains(&d) && !looks(body, d, out, zone)
            })
        });
        let over: Vec<_> = outline
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| shared && e.fins().any(|x| x.face == wall.id()))
            .map(ends_of)
            .collect();
        for u in wall.uses() {
            tick()?;
            let e = u.edge();
            for d in e.fins().map(|x| x.face) {
                if d == cap.id() || walls.contains(&d) {
                    continue;
                }
                let [_, _, high] = span(e, at, out);
                if !looks(body, d, out, zone) || high >= -zone {
                    others = true;
                    continue;
                }
                stands = stands.min(-high);
                let Some([low, s, m]) = part_under(e, &over, (o, n), zone) else {
                    continue;
                };
                sides_keep &= low < -zone;
                (sure, most) = (sure.max(s), most.max(m));
                feet.insert(e.id());
                decks.insert(d);
            }
        }
    }
    let Some(&deck) = decks.first() else {
        return Ok(None);
    };
    let reach = if sure > zone {
        Reach::Under
    } else if most < -zone {
        Reach::Clear
    } else {
        Reach::Open
    };
    let mut whole = None;
    if reach != Reach::Clear && !others && decks.len() == 1 && cap.loops().len() == 1 {
        let plate = body.face(deck).ok_or(LocalDefect::Boundary)?;
        for lp in plate.loops() {
            tick()?;
            let own: BTreeSet<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
            if own != feet || lp.record().is_outer(plate.surface()) != Some(false) {
                continue;
            }
            let mut left = 0_f64;
            let mut room = None;
            for u in lp.uses() {
                tick()?;
                left = left.max(-span(u.edge(), o, n)[0]);
                let b = u.edge().bounding_box().ok_or(LocalDefect::Boundary)?;
                room = Some(room.map_or(b, |a: Extent3d| a.union(b)));
            }
            // No two of its points are farther apart than its box is across.
            let across = room.map_or(0., |b| (b.max() - b.min()).length());
            whole = Some(Whole {
                deck,
                foot: lp.index(),
                walls: walls.clone(),
                left,
                area: 0.25 * core::f64::consts::PI * across * across,
            });
        }
    }
    Ok(Some(Read {
        reach,
        sides_keep,
        deck,
        stands,
        whole,
    }))
}

/// What a tilt is of: a turn, whose sinking top the move itself takes through the plate, or a
/// draft, which sweeps nothing of its own.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Tilt {
    Turn,
    Draft,
}

/// What [`tilted`] makes of a tilt.
pub(crate) enum Tilted {
    /// The body.
    Made(Box<Done<Moved>>),
    /// Nothing: the caller's own way is the move.
    Plain,
    /// Nothing, and the top is to stop at a plate it reaches: the caller's own way is the move
    /// where it can be made, and its refusal is that this is not built ([`stop_named`]).
    Stopping(FaceId),
}

/// `made` with a refusal given as [`MoveUnsupported::StopAtPlate`] of the top `face`. A stop, a spent
/// budget and a defect stay what they are, and so does a draft's own refusal, which says what it met.
pub(crate) fn stop_named<T>(
    made: Result<T, LocalError>,
    face: Option<FaceId>,
) -> Result<T, LocalError> {
    use scx_num::error::ErrorKind;
    made.map_err(|e| match face {
        _ if matches!(e, LocalError::Refused(LocalRefusal::Draft(_))) => e,
        Some(face) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
            MoveUnsupported::StopAtPlate { face }.into()
        }
        _ => e,
    })
}

/// A flat top turned or drafted onto `with` until it reaches the plate its block stands on, as
/// `mode` has it (module docs). [`Tilted::Plain`], with nothing built, where it
/// does not reach one, and where the caller's own way makes it: a turned top that sinks as a whole
/// and cuts in.
///
/// The work is charged to `budget`, the caller's own, and to the scratch. A body made here carries
/// all that `budget` holds.
///
/// # Errors
///
/// [`MoveUnsupported::ClipBudget`], those of the clip and of the
/// swept space, and [`LocalError::Stopped`].
pub(crate) fn tilted(
    body: &Brep,
    with: &[(FaceId, Surface)],
    (tilt, mode): (Tilt, AtPlate),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Tilted, LocalError> {
    let [(cap, target)] = with else {
        return Ok(Tilted::Plain);
    };
    let zone = body.resolution().zone().mm();
    let Some(top) = body.face(*cap) else {
        return Ok(Tilted::Plain);
    };
    let Some((at, out)) = flat_face(top, zone) else {
        return Ok(Tilted::Plain);
    };
    let Some((o, n)) = plane_of(target, zone) else {
        return Ok(Tilted::Plain);
    };
    let n = if n.dot(out) < 0. { -n } else { n };
    if n.dot(out) <= crate::replace::SQUARE || n.cross(out).length() <= 1e-12 {
        return Ok(Tilted::Plain);
    }
    let before = budget.used();
    let stop = cx.stop;
    let found = read(body, top, (at, out), (o, n), &mut || {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(1)
            .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: *cap }))
    });
    let spent = budget.used() - before;
    cx.scratch.note_charged(spent);
    let mode = match (tilt, mode) {
        (Tilt::Draft, AtPlate::AsBefore) => AtPlate::Stop,
        (_, mode) => mode,
    };
    let mut stopping = false;
    let made = found.and_then(|found| {
        let Some(found) = found.filter(|r| r.reach != Reach::Clear) else {
            return Ok(None);
        };
        // How far the top goes up, over all of it. One that sinks as a whole has its space.
        let rise = heights(top, (at, out), (o, n));
        let sinks = rise.is_none_or(|[_, most]| most < -zone);
        if tilt == Tilt::Turn && mode != AtPlate::Stop && sinks {
            return Ok(None);
        }
        // What was always built stopped at the plate, a corner of the foot gone.
        if mode == AtPlate::AsBefore && found.sides_keep {
            return Ok(None);
        }
        if let Some(whole) = found.whole.as_ref().filter(|w| w.left < zone)
            && (mode == AtPlate::Stop || found.reach == Reach::Open)
        {
            return consumed(body, top, whole, cx, budget).map(Some);
        }
        // At the plate's face itself the two choices are one.
        if mode == AtPlate::Stop || found.reach == Reach::Open {
            let before = budget.used();
            let made = clipped(body, *cap, target, Near::Boss, cx, budget);
            cx.scratch.note_charged(budget.used() - before);
            let made = made?;
            stopping = made.is_none() && mode == AtPlate::Stop;
            return Ok(made);
        }
        let Some([_, most]) = rise else {
            return Ok(None);
        };
        let lift = if sinks {
            0.
        } else {
            most.max(0.) + found.stands
        };
        let mut made = cx.metered(budget, |cx| {
            cut_in(body, *cap, lift, (at, out), (target, o, n), cx)
        })?;
        if let Some(done) = &mut made
            && mode == AtPlate::AsBefore
        {
            done.report.warnings.push(Warning {
                entity: Entity::Face(*cap),
                kind: WarningKind::CutIntoPlate { plate: found.deck },
            });
            done.report.warnings.sort();
        }
        Ok(made)
    });
    if made.is_err() {
        cx.scratch.note_unreported(budget.used() - before);
    }
    let Some(mut done) = made? else {
        return Ok(if stopping {
            Tilted::Stopping(*cap)
        } else {
            Tilted::Plain
        });
    };
    done.report.work = budget.used();
    Ok(Tilted::Made(Box::new(done)))
}

/// The plane a new surface is, or that its net lies within `tol` of.
pub(super) fn plane_of(s: &Surface, tol: f64) -> Option<(Point3, Vec3)> {
    let on = match s {
        Surface::Plane(p) => *p.frame(),
        s => flat_net(s, tol)?,
    };
    Some((on.origin(), on.z().as_vec()))
}

/// How far the top through `at` rises along `out` to the plane through `o`: at least and at most.
/// Read as [`crate::swept`] reads it where the top is a plane, so that the two agree on what sinks.
fn heights(top: Face<'_>, (at, out): (Point3, Vec3), (o, n): (Point3, Vec3)) -> Option<[f64; 2]> {
    if let Surface::Plane(p) = top.surface()
        && let Some(q) = Frame::toward_first(o, n, &[Vec3::X, Vec3::Y])
    {
        let [a, b] = crate::swept::rises(top, p, &Plane::new(q))?;
        let sign = p.frame().z().as_vec().dot(out).signum();
        return Some([(a * sign).min(b * sign), (a * sign).max(b * sign)]);
    }
    let up = out.dot(n);
    let mut span = [f64::INFINITY, f64::NEG_INFINITY];
    for c in top.bounding_box()?.corners() {
        let on = c - out * (c - at).dot(out);
        let h = (o - on).dot(n) / up;
        span = [span[0].min(h), span[1].max(h)];
    }
    Some(span)
}

/// The space the top `cap` sweeps onto `target` taken from the body, the top raised by `lift`
/// before. `None` where the raise passes something or the space is not made.
fn cut_in(
    body: &Brep,
    cap: FaceId,
    lift: f64,
    (at, out): (Point3, Vec3),
    (target, o, n): (&Surface, Point3, Vec3),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let up = out * lift;
    let raised = if lift > 0. {
        let map = Affine::translation(up);
        let by = Motion::Translate(up);
        let face = body.face(cap).ok_or(LocalDefect::Boundary)?;
        let with = vec![(cap, face.surface().transformed(&map)?.0)];
        let mut search = Search::new(cx.budget());
        if !matches!(
            swept(body, &with, by, Some(&map), &mut search, cx)?,
            Swept::Clear
        ) {
            return Ok(None);
        }
        let given = (&[cap][..], with, BTreeSet::from([cap]));
        met_around(
            body,
            given,
            (by, Some(map)),
            (Sweep::Alone, &BTreeSet::new(), AtPlate::CutIn),
            cx,
        )?
    } else {
        None
    };
    let on = raised.as_ref().map_or(body, |d| &d.body);
    // The turn that takes the raised plane to the new one, about the line the two share.
    let from = at + up;
    let Some(axis) = out.cross(n).normalized() else {
        return Ok(None);
    };
    let along = axis.as_vec().cross(out);
    let point = from + along * ((o - from).dot(n) / along.dot(n));
    let angle = fmath::atan2(out.cross(n).length(), out.dot(n));
    let by = Motion::Rotate { point, axis, angle };
    let Some(map) = by.rigid() else {
        return Ok(None);
    };
    let with = [(cap, target.clone())];
    let mut search = Search::new(cx.budget());
    let Swept::Made(made) = swept(on, &with, by, Some(&map), &mut search, cx)? else {
        return Ok(None);
    };
    Ok(Some(match raised {
        Some(raised) => raised.then(*made),
        None => *made,
    }))
}

/// The block `whole` taken off its plate and its hole there closed: every face, edge and vertex of
/// it goes, and no other changes.
fn consumed(
    body: &Brep,
    top: Face<'_>,
    whole: &Whole,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Done<Moved>, LocalError> {
    let spent = budget.used();
    let stop = cx.stop;
    let mut tick = || {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(1)
            .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: top.id() }))
    };
    let missing = || LocalError::from(LocalDefect::Boundary);
    let mut d = body.edit();
    let (mut edges, mut corners) = (BTreeSet::new(), BTreeSet::new());
    let gone: Vec<FaceId> = whole.walls.iter().copied().chain([top.id()]).collect();
    for f in gone.iter().filter_map(|&f| body.face(f)) {
        for u in f.uses() {
            tick()?;
            edges.insert(u.edge().id());
            corners.extend(u.edge().ends());
        }
    }
    d.edit_face(whole.deck, |r| {
        r.loops.remove(whole.foot);
    })
    .ok_or_else(missing)?;
    for &f in &gone {
        d.remove_face(f).ok_or_else(missing)?;
    }
    for e in edges {
        d.remove_edge(e).ok_or_else(missing)?;
    }
    for v in corners {
        d.remove_vertex(v).ok_or_else(missing)?;
    }
    let thin = whole.left > 0.;
    if thin {
        d.note_removed(Removed {
            how: Removal::Collapsed,
            area: whole.area,
            bound: whole.area * whole.left,
            owed: None,
        });
    }
    let (made, changes) = d
        .finish_sides_carried(cx.doc, &[body])
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    let deck = body.face(whole.deck).ok_or_else(missing)?;
    let closed = used_up(deck, top.id(), &changes.faces.removed, &mut tick)?;
    let mut done = Done::new(made, changes, Report::empty(0));
    done.report.closed = closed;
    if thin {
        done.report.warnings.push(Warning {
            entity: Entity::Face(whole.deck),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        });
    }
    cx.scratch.note_charged(budget.used() - spent);
    Ok(done)
}
