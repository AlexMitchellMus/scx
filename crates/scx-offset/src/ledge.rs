// Written for solidcorex. Apache-2.0.
//! A ledge narrower than the wall, beside a shell's opening (row `PF13047`; the reference's cure of
//! the same event is solidcore#41960).
//!
//! **The event.** A ledge L has an edge with an open face O, and an edge with a side F that turns down
//! from it. Inset by the wall, L goes down and F comes in. Where L is narrower than the wall, F's inset
//! passes O before it comes up to L's: the cavity then reaches up between the two through O, and
//! over the height from L's inset to L there is only the ledge's width left between it and F.
//!
//! **What is right.** The wall behind F stands up to F's own end, which is L. The cavity made with L
//! inset lacks that piece of the wall alone, for L's inset cuts F's below it. The cavity made with L left
//! where it is has it: F's inset runs up to L there. It lacks the wall under L, which the first one has.
//! So the cavity is what the two have in common, and the shell is the two shells united. Where no
//! wall passes an opening the second shell adds nothing to the first, so a ledge taken for narrow that is
//! none changes no shell. Ledges that meet are left where they are together: the walls behind their sides
//! run up to both.
//!
//! Outwards the same holds of the space outside: a boss lower than the wall, open at its top, has
//! the wall over the face it stands on end at the boss's sides.
//!
//! **Where.** Not at every narrow ledge: beside a rounded edge the wall is whole all the same. The shell made is
//! asked at a few points under each whether it has the wall there ([`short`]), and is left alone where it has.
//!
//! **Not built**, and refused by the narrowest ledge's name, where the second shell is refused, closes the
//! opening or lacks the wall as the first does: a ledge that runs from end to end under a leaning opening, a lip
//! under one between two blocks, some chamfered lips, two bars whose ends overlap, one of them open.
//!
//! Nothing in this reads the kind of a surface: a round or slanted opening and a net go the same way as
//! an upright plane.
//!
//! perf: a shell with such a ledge is two shells and their union. A shell without one pays a look at the edges of the
//! faces beside its openings: a few units each between flat faces that stand further apart than the wall needs, 18
//! feet and three normals at each beside others.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, PointClass, classify_point_under, edge_closest_point, face_uv, outward_normal_near,
};
use scx_boolean::{BooleanOp, uncontacted};
use scx_brep::op::{Cx, Done, WarningKind};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, Origin};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::between::{outward_flat, read as pay};
use crate::error::{OffsetDefect, OffsetError};
use crate::join::counted;
use crate::planar::folds::composed;
use crate::shell::Shelled;

/// A ledge narrower than the wall.
#[derive(Clone, Debug)]
pub(crate) struct Ledge {
    face: FaceId,
    /// The side that turns down from it, and the open face.
    beside: [FaceId; 2],
    /// A wall that passes the opening nowhere the ledge was read: no wall over the largest that does not.
    largest: f64,
    /// Points that a whole wall holds, just under the ledge at the readings that are too narrow.
    under: Vec<Under>,
}

impl Ledge {
    /// The shell refused for the ledge.
    const fn refusal(&self) -> OffsetError {
        OffsetError::FaceCloses {
            face: self.face,
            beside: self.beside,
            largest: Length::from_mm(self.largest),
        }
    }
}

/// The shell refused for the narrowest of `ledges`.
pub(crate) fn refusal(ledges: &[Ledge]) -> Option<OffsetError> {
    let least = |a: &&Ledge, b: &&Ledge| a.largest.total_cmp(&b.largest);
    ledges.iter().min_by(least).map(Ledge::refusal)
}

/// Half a degree, by its sine: two faces that meet at less are smooth there, and neither turns down from the other.
const SMOOTH: f64 = 0.008_726_535;

/// The least sine between two flat faces that their planes alone are trusted at: a degree more than [`SMOOTH`]'s half.
const STEEP: f64 = 0.026_176_948;

/// How many points of an edge are read, its ends among them.
const POINTS: u32 = 9;

fn read(e: BodyqError) -> Option<OffsetError> {
    match e.kind() {
        ErrorKind::Exhausted => Some(OffsetError::Exhausted),
        ErrorKind::Cancelled => Some(OffsetError::Stopped),
        ErrorKind::Defect => Some(OffsetError::Defect(OffsetDefect::Query(e))),
        _ => None,
    }
}

/// The value read, `None` where the read is refused: a stop, a spent budget and a defect are the shell's.
fn or_none<T>(x: Result<T, BodyqError>) -> Result<Option<T>, OffsetError> {
    match x {
        Ok(x) => Ok(Some(x)),
        Err(e) => read(e).map_or(Ok(None), Err),
    }
}

fn points(body: &Brep, e: EdgeId) -> Vec<Point3> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    match &edge.geometry().shape {
        EdgeShape::Curve { curve, interval } => (0..POINTS)
            .map(|i| f64::from(i) / f64::from(POINTS - 1))
            .map(|i| curve.point(interval.min() + interval.length() * i))
            .collect(),
        EdgeShape::Collapsed => vec![edge.start().point()],
    }
}

/// How wide a ledge has to be for each unit of the wall, that the inset of its side does not pass the opening
/// anywhere from the ledge's inset up to the ledge. `level`, `side` and `open` are the outward normals.
///
/// In the section across the ledge the side's inset meets the ledge `1 / s` from the side's edge, and the
/// ledge's inset `(1 - c) / s` from it, for `c` and `s` the cosine and sine between the two normals. The
/// opening stands `cot` nearer to the side at that depth, for `cot` that of its own two.
fn rate(level: Vec3, side: Vec3, open: Vec3) -> f64 {
    let (c, s) = (level.dot(side), level.cross(side).length());
    let cot = level.dot(open) / level.cross(open).length();
    (1.0 / s).max((1.0 - c) / s + cot)
}

/// A point under a ledge that a whole wall holds.
#[derive(Clone, Copy, Debug)]
struct Under {
    at: Point3,
    /// Just inside and just outside the side where the point is nearest to its plane: the side has to stand
    /// between them, or the point is past the side's end and no wall of it.
    across: [Point3; 2],
}

/// How deep under a ledge the wall is looked at, in parts of the wall: another wall may hold the piece just under it.
const DEPTHS: [f64; 4] = [0.0625, 0.375, 0.625, 0.875];

/// The depths from 0 to `d` between which the side's inset passes the opening, for `short` how far it does at the
/// ledge and `closing` how much less for each unit down. `None` where there are none.
fn passed(d: f64, short: f64, closing: f64) -> Option<[f64; 2]> {
    let [mut top, mut foot] = [0.0, d];
    if closing > 0.0 {
        foot = d.min(short / closing);
    } else if closing < 0.0 {
        // an opening that leans away over the ledge comes nearer to the side on the way down
        top = 0.0_f64.max(short / closing);
    } else if short <= 0.0 {
        return None;
    }
    (top < foot).then_some([top, foot])
}

/// Points under the ledge that the whole wall `d` behind its side holds and one no thicker than the ledge
/// does not: half way between the opening, carried on down to that depth, and the wall's inset. All are at depths at
/// which the inset passes the opening ([`passed`]), and none where it does nowhere under the ledge.
fn below(
    d: f64,
    [up, side, open]: [Vec3; 3],
    at_side: Point3,
    at_open: Point3,
) -> impl Iterator<Item = Under> {
    let cot = |n: Vec3| up.dot(n) / up.cross(n).length();
    let sine = up.cross(side).length();
    // out along the ledge, square to the side's edge
    let out = (side - up * up.dot(side)) / sine;
    // the opening and the wall's inset, in along the ledge from that edge, and how much less they are for each unit down
    let (width, of_open) = (out.dot(at_side - at_open), cot(open));
    let (inset, of_side) = (d / sine, cot(side));
    let span = passed(d, inset - width, of_side - of_open);
    let depths = span.map(|[top, foot]| DEPTHS.map(|part| top + part * (foot - top)));
    depths.into_iter().flatten().filter_map(move |depth| {
        let foot = -depth * of_side;
        let from = (width - depth * of_open).max(foot);
        let to = inset - depth * of_side;
        let at = at_side - up * depth - out * (0.5 * (from + to));
        let near = at + side * side.dot(at_side - at);
        let across = [-1.0, 1.0].map(|way| near + side * (way * d / 64.0));
        (depth > 0.0 && from < to).then_some(Under { at, across })
    })
}

/// Those of `ledges` under which `made`, the shell of `body`, lacks a piece of the wall, and those between the same
/// side and opening: the wall behind that side runs up to all of them.
///
/// A ledge narrower than the wall alone says nothing of that: beside a rounded edge the wall is whole all
/// the same. A point that no ray tells is no witness; one on the boundary of `made`, as where the ledge is short of the
/// wall by about the resolution, is one if `on` and it is not on the material's side of the face there ([`within`]).
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
pub(crate) fn short(
    body: &Brep,
    made: &Brep,
    ledges: Vec<Ledge>,
    (outwards, on): (bool, bool),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Ledge>, OffsetError> {
    let mut lacking: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    for ledge in &ledges {
        for &Under { at: p, across } in &ledge.under {
            pay(budget, 1, stop)?;
            let mut at = |b: &Brep, p: Point3, solid: bool| -> Result<bool, OffsetError> {
                let at = or_none(classify_point_under(b, p, proofs, budget, stop))?;
                Ok(matches!(at, Some(PointClass::In(r))
                    if b.region(r).is_some_and(|r| r.is_solid() == solid)))
            };
            // the wall is made of the body's material inwards, and of the space outside it outwards
            let [inside, outside] = across;
            if at(body, p, !outwards)?
                && at(body, inside, !outwards)?
                && at(body, outside, outwards)?
                && lacks(made, p, on, proofs, budget, stop)?
            {
                lacking.insert(ledge.beside);
                break;
            }
        }
    }
    let mut ledges = ledges;
    ledges.retain(|l| lacking.contains(&l.beside));
    Ok(ledges)
}

/// Whether the shell `made` has no material at `p`; where `p` is on its boundary, whether it is told to have it there,
/// and `on` where it is not told.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn lacks(
    made: &Brep,
    p: Point3,
    on: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let at = or_none(classify_point_under(made, p, proofs, budget, stop))?;
    match at {
        Some(PointClass::In(r)) => Ok(made.region(r).is_some_and(|r| !r.is_solid())),
        Some(PointClass::On(Entity::Face(f))) if on => Ok(!within(made, f, p, budget, stop)?),
        Some(PointClass::On(_)) => Ok(on),
        _ => Ok(false),
    }
}

/// Whether `p`, within the resolution of the face `f`, is on the material's side of it: not where that is not told.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
fn within(
    made: &Brep,
    f: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(foot) = or_none(face_uv(made, f, p, budget, stop))? else {
        return Ok(false);
    };
    let out = or_none(outward_normal_near(made, f, p, budget, stop))?.flatten();
    // a thousandth of the resolution is far more than the foot is off by, and far less than a wall may lack
    let least = 1e-3 * made.resolution().zone().mm();
    Ok(out.is_some_and(|n| n.dot(p - foot.point) < -least))
}

/// Whether one of `star`, the edges of a corner that a ledge's edge with the side `f` shares with its edge with the
/// opening `o`, is between those two: the side goes on beside the opening from there, and so does its inset.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], each edge charged before it is looked at; [`OffsetError::Stopped`].
fn at_corner<'a>(
    star: impl Iterator<Item = Edge<'a>>,
    [f, o]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    for e in star {
        pay(budget, 1, stop)?;
        let (mut on_f, mut on_o) = (false, false);
        for (i, fin) in e.fins().enumerate() {
            // an edge has two, but where faces only touch
            if i >= 2 {
                pay(budget, 1, stop)?;
            }
            on_f |= fin.face == f;
            on_o |= fin.face == o;
        }
        if on_f && on_o {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The planes of the faces that are flat, each read once.
#[derive(Default)]
struct Flats(BTreeMap<FaceId, Option<(Point3, Vec3)>>);

impl Flats {
    fn of(
        &mut self,
        body: &Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, Vec3)>, OffsetError> {
        if let Some(&known) = self.0.get(&f) {
            return Ok(known);
        }
        let read = match body.face(f) {
            Some(face) => outward_flat(face, budget, stop)?,
            None => None,
        };
        self.0.insert(f, read);
        Ok(read)
    }

    /// Whether the ledge `l` between the side `f` and the opening `o` is told wider than any wall `d` needs, from the
    /// three planes and the ends of `rail`, its edge with the opening: every point of its edge with the side is on the
    /// side's plane, so no nearer to the rail than that plane is.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`], [`OffsetError::Stopped`].
    fn wide(
        &mut self,
        body: &Brep,
        rail: Edge<'_>,
        [l, f, o]: [FaceId; 3],
        (d, turn): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        pay(budget, 1, stop)?;
        if rail.start().id() == rail.end().id() {
            return Ok(false);
        }
        let mut of = |x| self.of(body, x, budget, stop);
        let (Some((_, up)), Some((at, side)), Some((_, way))) = (of(l)?, of(f)?, of(o)?) else {
            return Ok(false);
        };
        let of_rail = up.cross(way).length();
        if up.cross(side).length() < STEEP || of_rail < STEEP {
            return Ok(false);
        }
        let by = rate(up * turn, side * turn, way * turn);
        let [a, b] = [rail.start(), rail.end()].map(|v| side.dot(v.point() - at));
        if a * b <= 0.0 {
            return Ok(false);
        }
        // a flat face may leave its plane by the resolution, and an edge of two of them the line by that over their
        // sine; the part is for the normals of such a face
        let tol = body.resolution().zone().mm();
        let least = a.abs().min(b.abs()) - 2.0 * tol * (1.0 + 1.0 / of_rail);
        Ok(least > d * by * 1.01)
    }
}

/// The ledges of `body` beside the faces `opened` that a wall by `t`, inwards below zero, is too
/// wide for.
///
/// The edges of a ledge are read at [`POINTS`] points of each. That finds the least width between straight
/// edges, which is at an end of one of them; between curved ones a width that is under the wall only between
/// two of the points is not seen, and the shell is as it was.
///
/// # Errors
///
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`]; a defect of the read.
pub(crate) fn narrow(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Ledge>, OffsetError> {
    let tol = body.resolution().zone().mm();
    // outwards the space outside is what is inset: every normal the other way round
    let (d, turn) = (t.abs(), if t < 0.0 { 1.0 } else { -1.0 });
    // what a point, its foot and the width between them may be off by
    let rounding = |p: Point3, q: Point3| {
        let size = [p, q]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(d, |m, x| m.max(x.abs()));
        (64.0 * f64::EPSILON * size).min(0.5 * tol)
    };
    let mut flats = Flats::default();
    let across = |e: EdgeId, f: FaceId| {
        let edge = body.edge(e)?;
        let mut others = edge.fins().map(|x| x.face).filter(|&g| g != f);
        let other = others.next()?;
        others.next().is_none().then_some(other)
    };
    let mut out: Vec<Ledge> = Vec::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for &o in opened {
        let Some(open) = body.face(o) else { continue };
        for rail in open.uses().map(|u| u.edge().id()) {
            pay(budget, 1, stop)?;
            let Some(l) = across(rail, o).filter(|l| !opened.contains(l)) else {
                continue;
            };
            let (Some(ledge), Some(rail_edge)) = (body.face(l), body.edge(rail)) else {
                continue;
            };
            if !seen.insert(rail) {
                continue;
            }
            let ends = [rail_edge.start().id(), rail_edge.end().id()];
            let mut on_rail: Option<Vec<Point3>> = None;
            for rim in ledge.uses() {
                pay(budget, 1, stop)?;
                let edge = rim.edge();
                let g = edge.id();
                let Some(f) = across(g, l).filter(|f| !opened.contains(f)) else {
                    continue;
                };
                if g == rail {
                    continue;
                }
                let shared = [edge.start(), edge.end()]
                    .into_iter()
                    .filter(|v| ends.contains(&v.id()))
                    .flat_map(scx_brep::Vertex::edges);
                if at_corner(shared, [f, o], budget, stop)? {
                    continue;
                }
                if flats.wide(body, rail_edge, [l, f, o], (d, turn), budget, stop)? {
                    continue;
                }
                let on_rail = on_rail.get_or_insert_with(|| points(body, rail));
                let mut least: Option<f64> = None;
                let mut under = Vec::new();
                for (from, to) in [(on_rail.clone(), g), (points(body, g), rail)] {
                    for p in from {
                        pay(budget, 1, stop)?;
                        let Some(q) = or_none(edge_closest_point(body, to, p, budget, stop))?
                        else {
                            continue;
                        };
                        let q = q.point;
                        let width = p.distance(q);
                        let (at_open, at_side) = if to == g { (p, q) } else { (q, p) };
                        let mut normal = |f: FaceId, at: Point3| {
                            or_none(outward_normal_near(body, f, at, budget, stop))
                                .map(Option::flatten)
                        };
                        let (Some(up), Some(side), Some(way)) = (
                            normal(l, at_side)?,
                            normal(f, at_side)?,
                            normal(o, at_open)?,
                        ) else {
                            continue;
                        };
                        // the side turns down from the ledge where the way from the opening comes out
                        // of the material through it
                        if turn * side.dot(at_side - at_open) <= 0.0 {
                            continue;
                        }
                        if up.cross(side).length() < SMOOTH || up.cross(way).length() < SMOOTH {
                            continue;
                        }
                        let by = rate(up, side, way);
                        // a wall short by the resolution is made whole, by less it is the wall asked for
                        let short = d * by - width;
                        if by.is_finite() && by > 0.0 && short >= tol - rounding(p, q) {
                            let holds = width / by;
                            least = Some(least.map_or(holds, |x: f64| x.min(holds)));
                            under.extend(below(
                                d,
                                [up, side, way].map(|n| n * turn),
                                at_side,
                                at_open,
                            ));
                        }
                    }
                }
                if let Some(largest) = least {
                    out.push(Ledge {
                        face: l,
                        beside: [f, o],
                        largest,
                        under,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// `done`, the shell of a body open at `opened`, with the whole wall over its narrow `ledges`:
/// united with the shell that leaves the ledges where they are, which `again` makes for the faces given it.
///
/// # Errors
///
/// [`OffsetError::FaceCloses`] where that shell or the union is refused, naming the ledge;
/// [`OffsetError::Exhausted`], [`OffsetError::Stopped`] and a defect as they are.
pub(crate) fn walled(
    done: Done<Shelled>,
    opened: &BTreeSet<FaceId>,
    ledges: &[Ledge],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    again: impl FnOnce(&[FaceId], &mut Cx<'_>) -> Result<Done<Shelled>, OffsetError>,
) -> Result<Done<Shelled>, OffsetError> {
    let named = |e: OffsetError| match refusal(ledges) {
        // a search that the budget or the stop ended declines nothing
        Some(refused) if e.declines() && OffsetError::of_spent(e.kind()).is_none() => refused,
        _ => e,
    };
    let mut stay = opened.clone();
    stay.extend(ledges.iter().map(|l| l.face));
    let stay: Vec<FaceId> = stay.into_iter().collect();
    let other = counted(budget, cx, |cx| again(&stay, cx), |d| Some(&d.report))?.map_err(named)?;
    let mut both = counted(
        budget,
        cx,
        |cx| scx_boolean::boolean(&done.body, &other.body, BooleanOp::Union, cx),
        |d| Some(&d.report),
    )?
    .map_err(|e| named(OffsetError::Boolean(e)))?;
    uncontacted(&both).map_err(|e| named(OffsetError::Boolean(e)))?;
    let mut charge = |n| pay(budget, n, cx.stop);
    // a face the other shell brings is what that one made it from
    let of = &other.changes;
    both.changes = both.changes.map_operand_origins_by(
        |_, x, pay| {
            let from = match x {
                Entity::Face(f) => of.faces.origins(f),
                Entity::Edge(e) => of.edges.origins(e),
                Entity::Vertex(v) => of.vertices.origins(v),
                Entity::Region(_) | Entity::Shell(_) => None,
            };
            let Some(from) = from else {
                pay(1)?;
                return Ok(vec![Origin::of(x).unwrap_or(Origin::Free)]);
            };
            pay(from.as_slice().len())?;
            Ok(from.iter().copied().collect())
        },
        &mut charge,
    )?;
    charge(other.report.warnings.len())?;
    let said = other.report.warnings.into_iter().filter(|w| {
        !matches!(
            w.kind,
            WarningKind::PickNotHonoured { .. } | WarningKind::ThinBesideOpening { .. }
        )
    });
    let mut both = both.kind::<Shelled>();
    both.report.warnings.extend(said);
    // the report's warnings come out in their order, each once
    composed(done, both, budget, cx.stop)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EntityKind};
    use scx_num::math::Affine;

    use super::*;

    /// The prism of `n` sides, 8 high, and its top.
    fn prism(n: u32) -> (Brep, BTreeSet<FaceId>) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = scx_num::frame::Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ring: Vec<_> = (0..n)
            .map(|i| f64::from(i) * core::f64::consts::TAU / f64::from(n))
            .map(|a| {
                let (x, y) = (scx_num::fmath::cos(a), scx_num::fmath::sin(a));
                scx_num::vector2d::Point2::new(20.0 * x, 20.0 * y)
            })
            .collect();
        let sides = ring
            .iter()
            .zip(ring.iter().cycle().skip(1))
            .map(|(&a, &b)| scx_planar::Segment::line(a, b))
            .collect();
        let region = scx_planar::Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(8.0));
        let body = scx_make::extrude(&region, &at, span, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 7.0);
        let top = body.faces().find(top).unwrap().id();
        (body, BTreeSet::from([top]))
    }

    fn look(
        body: &Brep,
        open: &BTreeSet<FaceId>,
        grant: u64,
        stop: &Stop,
    ) -> (Result<usize, OffsetError>, u64) {
        let mut budget = Budget::new(grant);
        let found = narrow(body, open, -1.0, &mut budget, stop);
        (found.map(|l| l.len()), budget.used())
    }

    /// Where the wall's inset passes the opening under a ledge, for an opening that leans either way or not at all.
    #[test]
    fn the_depths_at_which_an_inset_passes_the_opening() {
        // upright: all the way, or nowhere
        assert_eq!(passed(1.0, 0.25, 0.0), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.0, 0.0), None);
        assert_eq!(passed(1.0, -0.25, 0.0), None);
        // nearer to the side on the way up: from the ledge down, or nowhere
        assert_eq!(passed(1.0, 0.25, 0.5), Some([0.0, 0.5]));
        assert_eq!(passed(1.0, 0.25, 0.25), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.25, 0.125), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.0, 0.5), None);
        assert_eq!(passed(1.0, -0.25, 0.5), None);
        // nearer to it on the way down: from there on to the ledge's inset, or nowhere
        assert_eq!(passed(1.0, 0.25, -0.5), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, 0.0, -0.5), Some([0.0, 1.0]));
        assert_eq!(passed(1.0, -0.25, -0.5), Some([0.5, 1.0]));
        assert_eq!(passed(1.0, -0.984_375, -1.0), Some([0.984_375, 1.0]));
        assert_eq!(passed(1.0, -0.5, -0.5), None);
        assert_eq!(passed(1.0, -0.75, -0.5), None);
    }

    /// A shell with no narrow ledge pays a few units for each side of its opening, however the part is turned and
    /// however many ids of its tables are unused, and a look cut short anywhere is not one that found nothing.
    #[test]
    fn a_look_that_finds_no_narrow_ledge_is_cheap_and_paid_for() {
        let doc = Document::default();
        let go = Stop::new();
        for n in [4, 16, 64] {
            let (body, open) = prism(n);
            let (found, whole) = look(&body, &open, u64::MAX, &go);
            assert_eq!(found.unwrap(), 0);
            assert!(whole <= 24 * u64::from(n), "{whole} for {n} sides");
            for grant in 0..whole {
                let (found, used) = look(&body, &open, grant, &go);
                assert!(matches!(found, Err(OffsetError::Exhausted)), "{grant}");
                assert!(used <= grant + 1, "{used} of {grant}");
            }
            let mut turned = body.edit();
            let turn = Affine::from_axes(
                Vec3::new(3.0, 6.0, 2.0) / 7.0,
                Vec3::new(-6.0, 2.0, 3.0) / 7.0,
                Vec3::new(2.0, -3.0, 6.0) / 7.0,
                Point3::new(70.0, -40.0, 25.0),
            );
            turned.transform(&turn, &doc).unwrap();
            let mut sparse = body.edit();
            sparse.skip(EntityKind::Vertex, 100_000).unwrap();
            for draft in [turned, sparse] {
                let other = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
                let (found, cost) = look(&other, &open, u64::MAX, &go);
                assert_eq!((found.unwrap(), cost), (0, whole));
            }
        }
    }

    /// A stop ends the look before its first read, and in the middle of a corner's edges.
    #[test]
    fn a_stop_ends_the_look_for_narrow_ledges() {
        let (body, open) = prism(16);
        let stop = Stop::new();
        stop.set();
        let (found, used) = look(&body, &open, u64::MAX, &stop);
        assert!(matches!(found, Err(OffsetError::Stopped)));
        assert_eq!(used, 0);

        let stop = Stop::new();
        let mut read = 0;
        let star = body.edges().inspect(|_| {
            read += 1;
            if read == 5 {
                stop.set();
            }
        });
        let none = FaceId::from_raw(u32::MAX - 1);
        let found = at_corner(star, [none; 2], &mut Budget::unlimited(), &stop);
        assert!(matches!(found, Err(OffsetError::Stopped)));
        assert_eq!(read, 5);
    }
}
