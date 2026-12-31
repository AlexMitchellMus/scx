// Written for solidcorex. Apache-2.0.
//! Sharp edges two offset faces share, with the offsets brought to meet there
//! ([`SheetCorners::Extended`]; the pin's joined sheet offset, solidcraft#32027).
//!
//! Each face is first moved on its own, as [`offset_sheets`](super::offset_sheets) does. Across a
//! sharp edge the two images of the edge then lie apart. Each is moved, along its own face's offset
//! surface, onto the other's ([`mate_sheet_edges`]): that is the section of the two offsets, and
//! the edges beside it run on along their own curves, or are cut back on them, to where they
//! cross it. The two are then one curve, which the stitch joins as it joins a smooth edge's.
//!
//! The two needn't end at the same places: a floor and a wall that meet along a slanted line slide
//! along it by different lengths. Each is then cut where the other ends, the part both have is
//! joined, and what one has past it stays an edge of that face alone (solidcraft#37149).

use std::collections::{BTreeMap, BTreeSet};

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Located, Locus};
use scx_check::{CheckError, Finding};
use scx_curve::{Curve, Inversion};
use scx_local::{LocalError, mate_sheet_edges};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::{DefectCause, OffsetSheetsError, SheetFace, absent};
use crate::faces::FaceOffset;
use crate::join::left_open;

/// What becomes of a sharp edge between two faces offset together
/// ([`offset_sheets_with`](super::offset_sheets_with)).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SheetCorners {
    /// Each face moves on its own, so its offsets come apart there.
    #[default]
    Apart,
    /// Each offset is extended until it meets the other's, or cut back where they cross, and the
    /// two share the edge where they meet.
    Extended,
}

/// Why two offsets don't meet at the edge their faces share ([`OffsetSheetsError::Corner`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NotJoined {
    /// Three or more asked faces share the edge.
    SharedByMore,
    /// The two faces of a sheet face different ways across the edge, so they move apart to
    /// opposite sides.
    FacingApart,
    /// One offset can't be extended or cut back to the other's surface.
    Mate(LocalError),
    /// Each reaches the other's surface, but at places that have no part in common.
    Edges,
    /// The edge has the same face on both sides (a crease along a seam), and the face's two sides come
    /// apart there.
    SameFace,
}

impl NotJoined {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::SharedByMore | Self::FacingApart | Self::Edges | Self::SameFace => {
                ErrorKind::Refused
            }
            Self::Mate(e) => e.kind(),
        }
    }
}

impl fmt::Display for NotJoined {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SharedByMore => f.write_str("more than two of the faces share it"),
            Self::FacingApart => f.write_str("the faces face different ways there"),
            Self::Mate(e) => write!(f, "one doesn't reach the other: {e}"),
            Self::Edges => f.write_str("they reach each other's surface, but at different places"),
            Self::SameFace => f.write_str("it is a crease of one face, on both sides of it"),
        }
    }
}

impl std::error::Error for NotJoined {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Mate(e) => Some(e),
            _ => None,
        }
    }
}

/// The places a cause names are the moved sheets' own, which the caller never sees:
/// [`OffsetSheetsError::Corner`] names the body's edge and faces.
impl Located for NotJoined {
    fn loci(&self) -> Vec<Locus> {
        Vec::new()
    }
}

/// A sharp edge of the body, with the two sheets brought to meet there.
pub(super) struct Met {
    edge: EdgeId,
    sheets: [usize; 2],
    faces: [FaceId; 2],
}

/// Brings the sheets of each sharp edge's two faces to meet there. An edge whose `images` lie within
/// `sew` of each other at both ends and the middle is left to the stitch, which joins it. On return
/// `images` names the parts the two then share. What comes back is every edge two images of which are
/// to be one edge of the result, sharp or not, with the middle of the part they share:
/// [`all_joined`] looks for each.
pub(super) fn meet(
    body: &Brep,
    sheets: &mut [Brep],
    made: &[FaceOffset],
    images: &mut BTreeMap<EdgeId, Vec<(usize, EdgeId)>>,
    sew: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<(Met, Point3)>, OffsetSheetsError> {
    // Read before any is moved: a corner's edges are told by where the offsets put them.
    let (mut sharp, mut joined) = (Vec::new(), Vec::new());
    for (&edge, on) in images.iter() {
        pay(budget, cx.stop, on.len())?;
        let [(i, a), rest @ ..] = on.as_slice() else {
            continue;
        };
        let mut apart = None;
        for (j, b) in rest {
            if !together((sheet(sheets, *i)?, *a), (sheet(sheets, *j)?, *b), sew)? {
                apart = Some((*j, *b));
            }
        }
        let Some((j, b)) = apart.or_else(|| rest.first().copied()) else {
            continue;
        };
        let faces = [face(made, *i)?, face(made, j)?];
        let met = Met {
            edge,
            sheets: [*i, j],
            faces,
        };
        if apart.is_none() {
            // (three images of one edge are no joint of two faces)
            if on.len() == 2 {
                joined.push((met, *a));
            }
            continue;
        }
        if on.len() > 2 {
            return Err(fail(edge, faces, NotJoined::SharedByMore));
        }
        if *i == j {
            return Err(fail(edge, faces, NotJoined::SameFace));
        }
        if faces_apart(body, edge, faces, [side(made, *i)?, side(made, j)?])? {
            return Err(fail(edge, faces, NotJoined::FacingApart));
        }
        sharp.push((met, [*a, b]));
    }
    // Each sheet's edges move together: two arcs of one rim, or a line that runs into an arc, can't
    // move one after the other.
    let mut onto: BTreeMap<usize, Vec<(&Met, EdgeId, &Surface)>> = BTreeMap::new();
    for (met, edges) in &sharp {
        pay(budget, cx.stop, 1)?;
        let [i, j] = met.sheets;
        for (k, e, other) in [(i, edges[0], j), (j, edges[1], i)] {
            let surface = &made.get(other).ok_or_else(absent)?.offset.surface;
            onto.entry(k).or_default().push((met, e, surface));
        }
    }
    for (k, onto) in onto {
        let asks: Vec<_> = onto.iter().map(|&(_, e, s)| (e, s)).collect();
        let before = sheet(sheets, k)?;
        let mated = match mate_sheet_edges(before, &asks, cx) {
            Ok(mated) => mated.body,
            Err(e) => {
                if let Some(e) = unfinished(e.kind(), cx.settings.budget().limit()) {
                    return Err(e);
                }
                let met = blamed(before, &onto, &e).ok_or_else(absent)?;
                return Err(fail(met.edge, met.faces, NotJoined::Mate(e)));
            }
        };
        *sheets.get_mut(k).ok_or_else(absent)? = mated;
    }
    // Every cut is found before any is made, and each sheet is cut once for all its edges.
    let mut cuts: BTreeMap<usize, Vec<(usize, usize, Cut)>> = BTreeMap::new();
    for (n, (met, edges)) in sharp.iter().enumerate() {
        pay(budget, cx.stop, 1)?;
        let [i, j] = met.sheets;
        let (one, two) = (
            ends(sheet(sheets, i)?, edges[0])?,
            ends(sheet(sheets, j)?, edges[1])?,
        );
        // (a closed edge has no end to cut the other at)
        let (Some(one), Some(two)) = (one, two) else {
            continue;
        };
        for (side, k, own, other) in [(0, i, one, two), (1, j, two, one)] {
            let e = edges[side];
            let cut = cut_of(sheet(sheets, k)?, e, own, other, sew, budget, cx.stop)?
                .ok_or_else(|| fail(met.edge, met.faces, NotJoined::Edges))?;
            if !cut.at.is_empty() {
                cuts.entry(k).or_default().push((n, side, cut));
            }
        }
    }
    for (k, cuts) in cuts {
        let before = sheet(sheets, k)?;
        let uses: usize = before.edges().len();
        let mut draft = before.edit();
        for (n, side, cut) in cuts {
            // perf: a cut reads the loops of its edge's one face
            pay(budget, cx.stop, uses)?;
            let (_, edges) = sharp.get_mut(n).ok_or_else(absent)?;
            let e = edges.get_mut(side).ok_or_else(absent)?;
            let pieces = draft
                .split_edge_at(*e, &cut.at)
                .map_err(|c| defect(DefectCause::Cut(c)))?;
            if let (true, Some(&(_, piece))) = (cut.starts, pieces.first()) {
                *e = piece;
            }
        }
        let (made, _) = draft
            .finish(cx.doc)
            .map_err(|u| defect(DefectCause::Finish(u.cause)))?;
        *sheets.get_mut(k).ok_or_else(absent)? = made;
    }
    for (met, [a, b]) in sharp {
        let [i, j] = met.sheets;
        images.insert(met.edge, vec![(i, a), (j, b)]);
        joined.push((met, a));
    }
    // A smooth edge's middle too is read now: the edges beside it may have shortened it.
    let mut all = Vec::with_capacity(joined.len());
    for (met, a) in joined {
        pay(budget, cx.stop, 1)?;
        // A pole is no edge to meet along.
        if let Some([_, middle, _]) = points(sheet(sheets, met.sheets[0])?, a)? {
            all.push((met, middle));
        }
    }
    Ok(all)
}

/// Pays for `n` records before they are read, and heeds the stop.
fn pay(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), OffsetSheetsError> {
    stop.check()
        .map_err(|_| OffsetSheetsError::Check(CheckError::Cancelled))?;
    let limit = budget.limit();
    budget
        .charge(n as u64)
        .map_err(|_| OffsetSheetsError::Check(CheckError::Exhausted { limit }))
}

/// A stop or a spent budget as itself: it says nothing about the edge it came at.
fn unfinished(kind: ErrorKind, limit: u64) -> Option<OffsetSheetsError> {
    match kind {
        ErrorKind::Exhausted => Some(OffsetSheetsError::Check(CheckError::Exhausted { limit })),
        ErrorKind::Cancelled => Some(OffsetSheetsError::Check(CheckError::Cancelled)),
        _ => None,
    }
}

/// Which of the edges `onto` the refusal `why` of `sheet` is about: the one it names, else one that
/// ends where what it names does, else the first.
fn blamed<'a>(
    sheet: &Brep,
    onto: &[(&'a Met, EdgeId, &Surface)],
    why: &LocalError,
) -> Option<&'a Met> {
    let named: Vec<EdgeId> = (why.loci().iter())
        .filter_map(|l| match l {
            Locus::Entity(Entity::Edge(e)) => Some(*e),
            _ => None,
        })
        .collect();
    let ends = |e: EdgeId| sheet.edge(e).map(|e| e.geometry().ends);
    let beside = |e: EdgeId| {
        ends(e).is_some_and(|at| {
            (named.iter().filter_map(|&n| ends(n))).any(|n| n.iter().any(|v| at.contains(v)))
        })
    };
    (onto.iter().find(|(_, e, _)| named.contains(e)))
        .or_else(|| onto.iter().find(|(_, e, _)| beside(*e)))
        .or_else(|| onto.first())
        .map(|(met, ..)| *met)
}

/// Where an edge is cut for the part another shares with it.
struct Cut {
    /// The parameters, rising.
    at: Vec<f64>,
    /// Whether the first of them is where the shared part starts; else it starts where the edge does.
    starts: bool,
}

/// Where the edge `e` of `sheet`, from `own[0]` to `own[1]`, is to be cut: where `other` starts and
/// ends inside it. `None` where the other runs the other way, so none is shared.
fn cut_of(
    sheet: &Brep,
    e: EdgeId,
    own: [Point3; 2],
    other: [Point3; 2],
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, OffsetSheetsError> {
    let edge = sheet.edge(e).ok_or_else(absent)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Some(Cut {
            at: Vec::new(),
            starts: false,
        }));
    };
    let mut inside = |p: Point3| {
        if own.iter().any(|&q| (p - q).length() <= sew) {
            return Ok(None);
        }
        Ok(foot_on(curve, interval, p, budget, stop)?
            .filter(|&(_, off)| off <= sew)
            .map(|(at, _)| at))
    };
    let (from, to) = (inside(other[0])?, inside(other[1])?);
    if let (Some(a), Some(b)) = (from, to)
        && a >= b
    {
        return Ok(None);
    }
    Ok(Some(Cut {
        at: from.into_iter().chain(to).collect(),
        starts: from.is_some(),
    }))
}

/// The parameter of the foot of `p` inside `interval` of `curve`, with its distance; `None` where the
/// curve comes nearest at an end, or `p` has no foot.
fn foot_on(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, OffsetSheetsError> {
    pay(budget, stop, 1)?;
    match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(Inversion::Inside(foot)) => Ok(Some((foot.at, (foot.point - p).length()))),
        Ok(_) => Ok(None),
        Err(e) => unfinished(e.kind(), budget.limit()).map_or(Ok(None), Err),
    }
}

/// Where the edge `e` of `sheet` starts and ends; `None` for a closed one or a pole.
fn ends(sheet: &Brep, e: EdgeId) -> Result<Option<[Point3; 2]>, OffsetSheetsError> {
    let edge = sheet.edge(e).ok_or_else(absent)?;
    let [a, b] = edge.geometry().ends;
    let at = |v| Ok::<_, OffsetSheetsError>(sheet.vertex(v).ok_or_else(absent)?.point());
    Ok(if a == b { None } else { Some([at(a)?, at(b)?]) })
}

/// Whether a face's distance is measured along its surface's natural normal; `None` for one that
/// stays where it is.
fn side(made: &[FaceOffset], i: usize) -> Result<Option<bool>, OffsetSheetsError> {
    let m = made.get(i).ok_or_else(absent)?;
    let (asked, along) = (m.distance.mm(), m.along.mm());
    Ok((asked != 0.0).then_some((asked < 0.0) == (along < 0.0)))
}

/// Whether the two faces that share `edge` of `body` face different ways across it: neighbours that
/// face one way run along their edge in opposite senses. `sides` as [`side`] gives them.
fn faces_apart(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    sides: [Option<bool>; 2],
) -> Result<bool, OffsetSheetsError> {
    // (a third face that wasn't asked for may share the edge, so each is looked up)
    let edge = body.edge(edge).ok_or_else(absent)?;
    let [a, b] = faces.map(|f| edge.fins().find(|fin| fin.face == f));
    let (Some(a), Some(b), [Some(one), Some(two)]) = (a, b, sides) else {
        return Ok(false);
    };
    Ok((a.sense == b.sense) == (one == two))
}

fn defect(cause: DefectCause) -> OffsetSheetsError {
    OffsetSheetsError::Defect(Box::new(cause))
}

/// Refuses the stitched `body` where it left one of the edges `met` open: no edge that its two
/// faces share runs through the middle of the part they were to share. (Another edge of the same two
/// faces doesn't answer for it.)
pub(super) fn all_joined(
    met: &[(Met, Point3)],
    faces: &[SheetFace],
    body: &Brep,
    sew: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetSheetsError> {
    // The result's edges by the two faces they join, so that each of `met` reads only its own.
    let mut between: BTreeMap<[FaceId; 2], Vec<EdgeId>> = BTreeMap::new();
    for e in body.edges() {
        pay(budget, stop, 1)?;
        let mut fins = e.fins();
        if let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) {
            between
                .entry(pair(a.face, b.face))
                .or_default()
                .push(e.id());
        }
    }
    for (m, at) in met {
        pay(budget, stop, 1)?;
        let [a, b] = m.sheets.map(|i| faces.get(i).map(|f| f.face));
        let (a, b) = (a.ok_or_else(absent)?, b.ok_or_else(absent)?);
        let mut joined = false;
        for &e in between.get(&pair(a, b)).into_iter().flatten() {
            if let EdgeShape::Curve { curve, interval } = body.edge(e).ok_or_else(absent)?.shape()
                && foot_on(curve, interval, *at, budget, stop)?.is_some_and(|(_, off)| off <= sew)
            {
                joined = true;
                break;
            }
        }
        if !joined {
            return Err(fail(m.edge, m.faces, NotJoined::Edges));
        }
    }
    Ok(())
}

/// Two faces in the order of their ids.
fn pair(a: FaceId, b: FaceId) -> [FaceId; 2] {
    if a <= b { [a, b] } else { [b, a] }
}

/// Refuses the stitched `body` where two of its faces pass through each other, or where that can't
/// be told: joined, the sheet is taken as one that doesn't run through itself. What the look took
/// without a proof is given back, for the caller to note on the result.
// perf: each pair of faces whose boxes meet, asked once
pub(super) fn none_cross(
    faces: &[SheetFace],
    body: &Brep,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<Owed>, OffsetSheetsError> {
    let found = scx_check::faces_cross(body, cx).map_err(OffsetSheetsError::Check)?;
    // The face of the source that a face of the result is the offset of, or closes the rim of.
    let of = |f: FaceId| {
        (faces.iter().find(|s| s.face == f || s.caps.contains(&f)))
            .map(|s| s.offset.face)
            .ok_or_else(absent)
    };
    for f in &found.list {
        if let Finding::FacesCross { a, b, witness, .. } = f {
            return Err(OffsetSheetsError::FacesCross {
                faces: [of(*a)?, of(*b)?],
                at: Some(*witness),
            });
        }
    }
    if let Some((a, b)) = found.undecided.iter().find_map(left_open) {
        return Err(OffsetSheetsError::FacesCross {
            faces: [of(a)?, of(b)?],
            at: None,
        });
    }
    Ok(found.unchecked.iter().map(|&(_, owed)| owed).collect())
}

/// Whether the two images of one edge lie within `sew` of each other at their ends and middle.
fn together(
    (one, a): (&Brep, EdgeId),
    (two, b): (&Brep, EdgeId),
    sew: f64,
) -> Result<bool, OffsetSheetsError> {
    let (Some(p), Some(q)) = (points(one, a)?, points(two, b)?) else {
        // A pole is no edge to meet along.
        return Ok(true);
    };
    Ok(p.iter().zip(q).all(|(p, q)| (*p - q).length() <= sew))
}

/// The start, the middle and the end of the edge `e` of `sheet`; `None` for a pole.
fn points(sheet: &Brep, e: EdgeId) -> Result<Option<[Point3; 3]>, OffsetSheetsError> {
    let edge = sheet.edge(e).ok_or_else(absent)?;
    Ok(match edge.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some([interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t)))
        }
        EdgeShape::Collapsed => None,
    })
}

fn sheet(sheets: &[Brep], i: usize) -> Result<&Brep, OffsetSheetsError> {
    sheets.get(i).ok_or_else(absent)
}

fn face(made: &[FaceOffset], i: usize) -> Result<FaceId, OffsetSheetsError> {
    Ok(made.get(i).ok_or_else(absent)?.face)
}

fn fail(edge: EdgeId, faces: [FaceId; 2], why: NotJoined) -> OffsetSheetsError {
    OffsetSheetsError::Corner {
        edge,
        faces,
        why: Box::new(why),
    }
}
