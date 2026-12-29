// Written for solidcorex. Apache-2.0.
//! The crease trim of whole rims that touch (row `PF6404`, issue 1086): one lamina of every
//! rim's round, two of them meeting in a sharp line at each point where their rims touch
//! (decision D97).
//!
//! **Each rim's round** is written as a ring by itself, over whole arcs: every arc's round
//! traced on past the ends of both its faces, its net placed over the arc, and two arcs that
//! follow each other sharing the section at the vertex between them, proved one within the
//! tolerance ([`super::written`]).
//!
//! **The sharp line.** Two circles of one radius that touch at a point are each other's image in
//! the plane through that point square to the line between their centres. If the wall between
//! them is its own image too, so are the two rounds, and they meet in that plane. Each ring is cut
//! there and keeps the side its own rim is on. The plane is only where the line is looked for:
//! that the rounds do meet there is proved, not read off the faces. The line the one ring is cut
//! in is proved to lie on the other's round as well, within the tolerance, and both then have
//! it as their edge. Where it does not (a wall that is not alike on the two sides) nothing is
//! made.
//!
//! Cutting each ring by a plane keeps clear of the crossing of the two rounds themselves, which
//! has no angle at its ends: both are tangent to the wall there, and so to each other, and don't
//! tell where on it the line ends. The plane crosses each of them, and the wall, at a wide angle.
//!
//! The lamina is then sewn into the body as any crease sheet is ([`super::trimmed_in`]).

use scx_brep::UseGeom;
use scx_stitch::{Seam, stitch_along};
use scx_surface::{PcurveAim, PcurveFitError, spline_pcurve};

use super::{
    Bend, BlendAsk, BooleanError, Brep, Budget, CreaseSheet, Creased, Curve, Cut, Cx, EdgeId,
    EdgeShape, Entity, Exhausted, Extent1d, FaceId, GeomError, InsertError, Origin, Placed, Point3,
    Recorded, START, SheetFace, StitchError, Surface, Tool, Want, place, section_plane,
    split_faces, trimmed_in, written,
};
use crate::balance::on_balance;
use crate::{Trace, TraceError};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// An arc of a rim, its ask, and whether the rim runs it from its start to its end.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Arc1 {
    pub(crate) edge: EdgeId,
    pub(crate) ask: usize,
    pub(crate) forward: bool,
}

/// A whole rim to round, its arcs asked for one radius in one ask or in several.
#[derive(Debug, Clone)]
pub(crate) struct Rim {
    /// Its arcs in turn, round to the first again.
    pub(crate) arcs: Vec<Arc1>,
}

/// Where two rims touch: their places among the rims, and the plane their rounds meet in, its
/// normal toward the first.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Touch {
    pub(crate) rims: [usize; 2],
    pub(crate) plane: Cut,
}

/// Why [`rims_trim`] makes nothing: the rounds are not made to meet at the touch of this place, or,
/// with none named, are not made or not sewn in.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Uncut(pub(crate) Option<usize>);

/// A rim's round cut back where it meets its neighbours'.
struct Ring {
    sheet: CreaseSheet,
    /// The edges each cut left, with the touch it was made for.
    cuts: Vec<(usize, Vec<EdgeId>)>,
}

/// `body` with every one of `rims` rounded, those that touch meeting in a sharp line (module
/// docs). The splits of the rings and the stitch of the lamina are on `budget` with the rest and
/// noted in the scratch ([`on_balance`]).
///
/// # Errors
///
/// An arc whose round is not planned or traced ([`InsertError::Plan`]), a spent budget or a
/// stop.
pub(crate) fn rims_trim(
    body: &Brep,
    asks: &[BlendAsk],
    (rims, touches): (&[Rim], &[Touch]),
    reads: crate::Reads<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Creased, Uncut>, InsertError> {
    let mut cuts: Vec<Vec<(usize, Cut)>> = vec![Vec::new(); rims.len()];
    for (k, t) in touches.iter().enumerate() {
        budget.charge(1)?;
        let c = t.plane;
        for (rim, normal) in t.rims.into_iter().zip([c.normal, -c.normal]) {
            if let Some(cuts) = cuts.get_mut(rim) {
                cuts.push((k, Cut { normal, ..c }));
            }
        }
    }
    let mut rings: Vec<Ring> = Vec::with_capacity(rims.len());
    for (k, (rim, cuts)) in rims.iter().zip(&cuts).enumerate() {
        let Some(mut sheet) = ring(body, asks, rim, reads, budget, cx)? else {
            return Ok(Err(Uncut(None)));
        };
        budget.charge(rim.arcs.len() as u64)?;
        let ask_of: BTreeMap<EdgeId, usize> = rim.arcs.iter().map(|a| (a.edge, a.ask)).collect();
        for f in &mut sheet.faces {
            budget.charge(1)?;
            (f.chain, f.ask) = (k, ask_of.get(&f.edge).copied().unwrap_or(f.ask));
        }
        let Some(ring) = cut_back(sheet, cuts, budget, cx)? else {
            return Ok(Err(Uncut(None)));
        };
        rings.push(ring);
    }
    let mut seams = Vec::new();
    for (k, t) in touches.iter().enumerate() {
        let Some(found) = met(&mut rings, k, t.rims, budget, cx)? else {
            return Ok(Err(Uncut(Some(k))));
        };
        seams.extend(found);
    }
    let Some(sheet) = joined(rings, &seams, budget, cx)? else {
        return Ok(Err(Uncut(None)));
    };
    Ok(trimmed_in(body, &sheet, cx)?.ok_or(Uncut(None)))
}

/// The round of the whole of `rim` as one ring. `None` where the trace of an arc is not one run,
/// or a net or a section two arcs share is not proved within the tolerance.
// perf: each arc is planned and traced by itself
fn ring(
    body: &Brep,
    asks: &[BlendAsk],
    rim: &Rim,
    reads: crate::Reads<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let mut placed: Vec<Placed> = Vec::with_capacity(rim.arcs.len());
    for arc in &rim.arcs {
        let (Some(edge), Some(ask)) = (body.edge(arc.edge), asks.get(arc.ask)) else {
            return Ok(None);
        };
        let mut fins = edge.fins();
        let (EdgeShape::Curve { interval, .. }, Some(a), Some(b)) =
            (edge.shape(), fins.next(), fins.next())
        else {
            return Ok(None);
        };
        let one = [BlendAsk {
            edges: vec![arc.edge],
            size: ask.size.clone(),
            section: ask.section,
        }];
        let plan = crate::plan::plan_continuing(
            body,
            &one,
            [a.face, b.face],
            [None; 2],
            tolerance,
            budget,
            cx.stop,
            reads,
            cx.promotes(),
        )
        .map_err(InsertError::Plan)?;
        let [planned] = plan.chains() else {
            return Ok(None);
        };
        let Some([run]) = planned.trace().map(Trace::runs) else {
            return Ok(None);
        };
        if planned.bend() != Bend::Convex {
            return Ok(None);
        }
        let ts: Vec<f64> = (0..=START)
            .map(|i| interval.evaluate(i as f64 / START as f64))
            .collect();
        let pieces = match crate::trace::pieces(body, run, &ts, tol, budget, cx.stop) {
            Ok(Some(p)) => p,
            Err(TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(None) | Err(_) => return Ok(None),
        };
        let mut these = Vec::with_capacity(pieces.len());
        for mut p in pieces {
            // the run goes on past the arc's ends: the ring has the arc's own round alone
            p.over = [p.over[0].max(interval.min()), p.over[1].min(interval.max())];
            if p.over[0] >= p.over[1] {
                continue;
            }
            let Some(net) = place(&p, run, arc.forward, tol, budget, cx)? else {
                return Ok(None);
            };
            these.push(net);
        }
        if !arc.forward {
            these.reverse();
        }
        placed.extend(these);
    }
    written(placed, Bend::Convex, true, tol, budget, cx)
}

/// The round `sheet` of a rim cut by the plane of each of its touches (`cuts`, each with its
/// touch's place, its normal toward the rim), the pieces on the rim's own side of all of them kept.
/// `None` where a cut is refused or a piece is not told to be on either side.
fn cut_back(
    sheet: CreaseSheet,
    cuts: &[(usize, Cut)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Ring>, InsertError> {
    if cuts.is_empty() {
        let cuts = Vec::new();
        return Ok(Some(Ring { sheet, cuts }));
    }
    let Some(planes) = (cuts.iter())
        .map(|(_, c)| section_plane(*c))
        .collect::<Option<Vec<Surface>>>()
    else {
        return Ok(None);
    };
    let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
    let asked: Vec<FaceId> = sheet.faces.iter().map(SheetFace::face).collect();
    let split = on_balance(
        budget,
        cx,
        |cx| split_faces(&sheet.body, &asked, &tools, cx),
        |r| r.as_ref().map_or(0, |d| d.report.work),
    )?;
    let done = match split {
        Ok(done) => done,
        Err(BooleanError::Exhausted { limit }) => return Err(Exhausted { limit }.into()),
        Err(BooleanError::Cancelled) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let zone = cx.doc.resolution().zone().mm();
    let mut gone: BTreeSet<FaceId> = BTreeSet::new();
    for f in done.body.faces() {
        cx.stop.check()?;
        budget.charge(1 + cuts.len() as u64)?;
        let Some(p) = f.inner_point() else {
            return Ok(None);
        };
        let sides = || cuts.iter().map(|(_, c)| (p - c.at).dot(c.normal));
        if sides().any(|d| d.is_nan() || d.abs() <= zone) {
            return Ok(None);
        }
        if sides().any(|d| d < 0.0) {
            gone.insert(f.id());
        }
    }
    let (mut faces, mut blends) = (Vec::new(), Vec::new());
    for (f, blend) in sheet.faces.iter().zip(&sheet.blends) {
        let pieces = (done.changes.faces.split_of(f.face))
            .map_or_else(|| vec![f.face], |s| s.pieces.clone());
        for face in pieces.into_iter().filter(|p| !gone.contains(p)) {
            faces.push(SheetFace { face, ..f.clone() });
            blends.push(blend.clone());
        }
    }
    let gone: Vec<FaceId> = gone.into_iter().collect();
    let Ok(body) = done.body.without_faces(&gone, cx.doc) else {
        return Ok(None);
    };
    // the edges each plane left, the planes the operands after the sheet
    let mut left: Vec<(usize, Vec<EdgeId>)> = cuts.iter().map(|c| (c.0, Vec::new())).collect();
    for (e, os) in &done.changes.edges.created {
        budget.charge(1 + os.as_slice().len() as u64)?;
        if body.edge(*e).is_none() {
            continue;
        }
        let by: BTreeSet<usize> = (os.as_slice().iter())
            .filter_map(|o| match o {
                Origin::Operand(op, Entity::Face(_)) => (op.raw() as usize).checked_sub(1),
                _ => None,
            })
            .collect();
        for tool in by {
            if let Some((_, edges)) = left.get_mut(tool) {
                edges.push(*e);
            }
        }
    }
    let cuts = left;
    let sheet = CreaseSheet {
        body,
        faces,
        blends,
        ..sheet
    };
    Ok(Some(Ring { sheet, cuts }))
}

/// The edges the two `rims` that touch at the touch `touch` meet in, by pairs: the second
/// ring's each drawn as the first's, once that is proved to lie on the second's round within the
/// tolerance (module docs). `None` where it is not, or the two cuts are not in as many pieces.
fn met(
    rings: &mut [Ring],
    touch: usize,
    rims: [usize; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Seam>>, InsertError> {
    let of = |r: &Ring| {
        let cut = r.cuts.iter().find(|c| c.0 == touch);
        cut.map_or_else(Vec::new, |c| c.1.clone())
    };
    let [Some(first), Some(second)] = rims.map(|r| rings.get(r)) else {
        return Ok(None);
    };
    let (mine, mut others) = (of(first), of(second));
    if mine.is_empty() || mine.len() != others.len() {
        return Ok(None);
    }
    let lines: Vec<(EdgeId, Drawn)> = (mine.iter())
        .filter_map(|&e| Some((e, Drawn::of(&first.sheet.body, e)?)))
        .collect();
    if lines.len() != mine.len() {
        return Ok(None);
    }
    let mut at = second.sheet.body.clone();
    let mut seams = Vec::with_capacity(lines.len());
    for (e, line) in lines {
        // the piece whose ends are the nearest; that it is the same line is for the proof
        let far = |x: &EdgeId| Drawn::of(&at, *x).map_or(f64::INFINITY, |d| line.apart(&d).0);
        let Some(k) = (0..others.len()).min_by(|&a, &b| {
            let of = |k: usize| others.get(k).map_or(f64::INFINITY, far);
            of(a).total_cmp(&of(b))
        }) else {
            return Ok(None);
        };
        let other = others.swap_remove(k);
        let Some(next) = redrawn(&at, other, &line, budget, cx)? else {
            return Ok(None);
        };
        at = next;
        seams.push(Seam {
            sheets: rims,
            edges: [e, other],
        });
    }
    if let Some(ring) = rings.get_mut(rims[1]) {
        ring.sheet.body = at;
    }
    Ok(Some(seams))
}

/// The curve of an edge as it is drawn, with the edge's own record.
struct Drawn {
    curve: Curve,
    over: Extent1d,
    accuracy: Option<Arc<Recorded>>,
}

impl Drawn {
    fn of(body: &Brep, e: EdgeId) -> Option<Self> {
        let e = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        Some(Self {
            curve: curve.clone(),
            over: *interval,
            accuracy: e.accuracy().copied().map(Arc::new),
        })
    }

    fn ends(&self) -> [Point3; 2] {
        [self.over.min(), self.over.max()].map(|t| self.curve.point(t))
    }

    /// How far the ends of `other` are from this one's, added, and whether both run the same way:
    /// the way in which they are the nearer.
    fn apart(&self, other: &Self) -> (f64, bool) {
        let ([a, b], [p, q]) = (self.ends(), other.ends());
        let (along, against) = (a.distance(p) + b.distance(q), a.distance(q) + b.distance(p));
        (along.min(against), along <= against)
    }
}

/// `body` with its open edge `edge` drawn as `line`, proved to lie on the edge's face within the
/// tolerance, the proof recorded with its pcurve there. `None` where it is not proved.
// perf: one pcurve fitted and one gap certified for each piece of a sharp line
fn redrawn(
    body: &Brep,
    edge: EdgeId,
    line: &Drawn,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let res = cx.doc.resolution();
    let tol = res.approx().mm();
    let Some((was, face)) = Drawn::of(body, edge).zip(
        body.edge(edge)
            .and_then(|e| e.fins().next())
            .map(|f| f.face),
    ) else {
        return Ok(None);
    };
    let Some(surface) = body.face(face).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let aim = PcurveAim::within(tol);
    let pcurve = match spline_pcurve(&line.curve, &surface, line.over, aim, res, budget, cx.stop) {
        Ok(fit) => fit.curve(),
        Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let on = [(&surface, &pcurve)];
    let bound = match crate::geom::on_surfaces(&on, &line.curve, line.over, tol, budget, cx.stop) {
        Ok(Some(b)) => b,
        Err(GeomError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(GeomError::Stopped) => return Err(InsertError::Stopped),
        Ok(None) | Err(_) => return Ok(None),
    };
    let (_, along) = line.apart(&was);
    let mut draft = body.edit();
    let Some(e) = draft.edge_mut(edge) else {
        return Ok(None);
    };
    e.shape = EdgeShape::Curve {
        curve: line.curve.clone(),
        interval: line.over,
    };
    e.accuracy.clone_from(&line.accuracy);
    if !along {
        e.ends.reverse();
    }
    let edited = draft.edit_face(face, |f| {
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == edge {
                u.geom = UseGeom::Pcurve {
                    curve: pcurve.clone(),
                    interval: line.over,
                };
                u.bound = Some(bound.clone());
                if !along {
                    u.sense = u.sense.reversed();
                }
            }
        }
    });
    if edited.is_none() {
        return Ok(None);
    }
    Ok(draft.finish(cx.doc).ok().map(|(body, _)| body))
}

/// `rings` sewn into one lamina along `seams`. `None` where one of them is not joined.
fn joined(
    rings: Vec<Ring>,
    seams: &[Seam],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let parts: Vec<&Brep> = rings.iter().map(|r| &r.sheet.body).collect();
    let gap = cx.doc.resolution().approx();
    let sewn = on_balance(
        budget,
        cx,
        |cx| stitch_along(&parts, seams, gap, Want::Sheets, cx),
        |r| r.as_ref().map_or(0, |s| s.done.report.work),
    )?;
    let sewn = match sewn {
        Ok(s) => s,
        Err(StitchError::Exhausted { limit }) => return Err(Exhausted { limit }.into()),
        Err(StitchError::Cancelled) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    if sewn.report.joined.len() != seams.len() {
        return Ok(None);
    }
    // where each face of a sheet after the first went
    let mut made: BTreeMap<(usize, FaceId), FaceId> = BTreeMap::new();
    for (g, os) in &sewn.done.changes.faces.created {
        for o in os.as_slice() {
            budget.charge(1)?;
            if let Origin::Operand(op, Entity::Face(f)) = o {
                made.entry((op.raw() as usize, *f)).or_insert(*g);
            }
        }
    }
    let (mut faces, mut blends) = (Vec::new(), Vec::new());
    for (k, r) in rings.iter().enumerate() {
        for (f, blend) in r.sheet.faces.iter().zip(&r.sheet.blends) {
            budget.charge(1)?;
            // the first sheet's faces keep their ids
            let face = if k == 0 {
                Some(f.face)
            } else {
                made.get(&(k, f.face)).copied()
            };
            let Some(face) = face.filter(|g| sewn.done.body.face(*g).is_some()) else {
                return Ok(None);
            };
            faces.push(SheetFace { face, ..f.clone() });
            blends.push(blend.clone());
        }
    }
    let stops = rings.iter().any(|r| r.sheet.stops);
    let Some(first) = rings.into_iter().next() else {
        return Ok(None);
    };
    Ok(Some(CreaseSheet {
        body: sewn.done.body,
        faces,
        blends,
        stops,
        ..first.sheet
    }))
}

#[cfg(test)]
mod tests;
