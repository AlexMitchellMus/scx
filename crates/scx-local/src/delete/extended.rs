// Written for solidcorex. Apache-2.0.
//! The gap closed by its neighbours extended and cut by each other: the pin's extended-surface
//! rebuild (`blend/feature_executive.rs`, `ext_surface_rebuild`, `trim_patches`,
//! `validate_patch`, `open_piece_limit`; PF1239 slices 1 and 2, PF1361, PF1245).
//!
//! **When.** One gap cycle over two, or five or more, neighbours, each along one run of the
//! cycle on the one loop it has, every neighbour a plane or a cylinder that leaves part of its
//! turn open (its edges any curves), no two on one surface. This is
//! decided from the topology and the surfaces' kinds alone, before any geometry is built
//! ([`super::close`] takes it where no exact closure takes the cycle by shape: for two, where
//! no lens does); what then does not close is refused. Any other cycle is `None`, and the
//! caller keeps its cause.
//!
//! **The route**, as the pin's:
//! 1. **Rings.** Each neighbour's plane over the face's box grown by `ext` on every side (the
//!    pin's `extended_sides` by `extension_distance`: twice the largest side of the gap edges'
//!    box), less the face itself: a sheet whose hole is the face's own loop, its edges and
//!    pcurves copied as the body holds them, in the delete's own document. Its sides are read
//!    the face's way out.
//! 2. **Cut.** Each ring cut by every other ring ([`scx_boolean::split_faces`], each other ring a
//!    [`Tool::Sheet`]): the pin's `piecewise_merge` of the rings, ring by ring.
//! 3. **Keep.** A piece is kept when one of its edges lies on a gap edge (its middle on a gap
//!    edge's curve within that edge's interval, the pin's `on_loop_curve`). The pin's second
//!    test (the piece's inner point in a neighbour face, or the face's in it) holds by
//!    construction: the face is the ring's hole.
//! 4. **Open pieces.** No piece kept is [`NoClosure::NotEnclosed`]. A kept piece with an edge
//!    that is on no gap edge and is no other kept piece's (a lamina of the merged patch) runs on
//!    to the end of its extension: [`NoClosure::TangentNeighbours`] where one of its edges to
//!    another ring's kept piece is proved smooth all along, the two rings' oriented normals
//!    within the parallel angle ([`scx_bodyq::tangent_between`]; the pin's
//!    `tangent_all_along` within `ang_tol`), else [`NoClosure::NotEnclosed`]. An edge not
//!    proved smooth is not the limit, as in the pin.
//! 5. **Apply.** Each neighbour's run of gap uses is replaced by its kept pieces' boundary off
//!    the gap, from the run's first vertex to its last: new edges, each shared by the two
//!    pieces it lies between, ending at the gap's vertices or at new ones. The heal and the
//!    draft finish as for the other closures; the patch box is the hull of the kept pieces'
//!    boxes.
//!
//! A cylinder's ring grows along its axis by `ext` and round it by `ext` of arc, at most a
//! quarter of the turn the face leaves open (the pin's `analytic_extended_sides`). The region
//! check after the build (`bounds_region`) reads planes only; a cylinder's pieces are judged
//! by the body check.
//!
//! Not yet: the rings of cones, spheres, tori and NURBS faces; a cylinder face round the
//! whole turn (its ring runs on along the axis only); two neighbours on one surface, whose
//! rings overlap (the pin merges them, `piecewise_merge`); and a neighbour holding the gap on
//! an inner loop (the pin makes the disc of that loop).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::{BodyqError, Tangency, tangent_between};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, LoopRecord, VertexId, VertexRecord};
use scx_curve::{Curve, CurveError};
use scx_make::Bound as Trim;
use scx_num::budget::Exhausted;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Point3;
use scx_surface::{Surface, same_surface};

use super::{
    Bound, DeleteRefusal, DeleteUnsupported, Ins, NoClosure, Plan, bound_curves, box_corners, nth,
    out_reversed, runs_of,
};
use crate::error::{LocalCause, LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// For each kept piece of one ring and each of its sides, the ring and piece across.
type Across = Vec<Vec<Option<(usize, usize)>>>;

/// One neighbour's ring: its sheet, the sheet's face and surface (the neighbour's own), and
/// whether the face's way out is against the surface's normal (the sheet's front).
struct Ring {
    sheet: Brep,
    face: FaceId,
    surface: Surface,
    flip: bool,
}

/// One directed edge of a kept piece: its ends' points, its curve over its interval as the
/// split body holds it (from `ends[0]` to `ends[1]` of the edge), and whether the piece runs it
/// forward.
#[derive(Clone)]
struct Side {
    from: Point3,
    to: Point3,
    edge: EdgeId,
    curve: Curve,
    ivl: Extent1d,
    forward: bool,
}

/// Plans the closure of cycle `c` by its neighbours extended (module docs); the patch's box, or
/// `None` where the cycle is not one this closure takes.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    plan: &mut Plan,
    cx: &mut Cx<'_>,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let Some(runs) = runs_of(c) else {
        return Ok(None);
    };
    // Decided on shape: one run per neighbour, on its one loop, a plane or a cylinder
    // (`ring_box`).
    let mut seen = BTreeSet::new();
    let mut holes = Vec::with_capacity(runs.len());
    for r in &runs {
        if !seen.insert(r.face) || r.bounds.iter().any(|b| b.lp != 0) {
            return Ok(None);
        }
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        if face.record().loops.len() != 1 {
            return Ok(None);
        }
        let Some(h) = ring_box(body, r.face)? else {
            return Ok(None);
        };
        holes.push(h);
    }
    // Two neighbours on one surface (the halves of a cylinder) would give rings that overlap,
    // which no cut takes: the pin merges such extensions (`piecewise_merge`); not yet here.
    let mut boxes = Vec::with_capacity(runs.len());
    for r in &runs {
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        boxes.push((
            face.surface(),
            face.bounding_box().ok_or(LocalDefect::NoBox)?,
        ));
    }
    for (i, (a, ba)) in boxes.iter().enumerate() {
        for (b, bb) in boxes.iter().skip(i + 1) {
            let over = Extent3d::hull(box_corners(ba).into_iter().chain(box_corners(bb)))
                .ok_or(LocalDefect::NoBox)?;
            if same_surface(a, b, &over, body.resolution()) {
                return Ok(None);
            }
        }
    }
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The gap edges (the pin's loop curves) and the extension distance: twice the largest
    // side of their box (`extension_distance` with no distance asked).
    let gap = bound_curves(body, c)?;
    let mut corners = Vec::with_capacity(c.len());
    for b in c {
        corners.push(point(b.from)?);
    }
    let ext = 2.0
        * Extent3d::hull(corners)
            .ok_or(LocalDefect::NoBox)?
            .max_length();
    // 1. Rings.
    let mut rings: Vec<Ring> = Vec::with_capacity(runs.len());
    for (r, h) in runs.iter().zip(holes) {
        rings.push(ring(body, r.face, h, ext, cx)?);
    }
    // 2. Each ring cut by the others.
    let mut cut: Vec<Brep> = Vec::with_capacity(rings.len());
    for (i, r) in rings.iter().enumerate() {
        let tools: Vec<Tool<'_>> = rings
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .map(|(_, o)| Tool::Sheet {
                sheet: &o.sheet,
                facing: o.face,
            })
            .collect();
        let done = split_faces(&r.sheet, &[r.face], &tools, cx).map_err(LocalError::Boolean)?;
        cut.push(done.body);
    }
    // 3. The kept pieces of each ring, by their sides.
    let on_gap = |work: &mut Work<'_, '_>, s: &Side| -> Result<bool, LocalError> {
        let mid = s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
        for (curve, ivl) in &gap {
            // On the edge's own stretch: a foot past its ends is off the gap.
            let ft = work.foot_within(curve, mid, Some(ivl))?;
            if matches!(ft, Inversion::Inside(_)) && ft.foot().distance <= tol {
                return Ok(true);
            }
        }
        Ok(false)
    };
    let mut kept: Vec<Vec<Vec<(Side, bool)>>> = Vec::with_capacity(cut.len());
    let mut any = false;
    let mut hull: Vec<Point3> = Vec::new();
    for b in &cut {
        let mut pieces = Vec::new();
        let flip = nth(&rings, kept.len())?.flip;
        for f in b.faces() {
            let sides = sides(b, f.id(), flip)?;
            let mut marked = Vec::with_capacity(sides.len());
            let mut on = false;
            for s in sides {
                let g = on_gap(work, &s)?;
                on |= g;
                marked.push((s, g));
            }
            if on {
                let bx = f.bounding_box().ok_or(LocalDefect::NoBox)?;
                hull.extend(box_corners(&bx));
                pieces.push(marked);
            }
        }
        any |= !pieces.is_empty();
        kept.push(pieces);
    }
    let refuse = |why: NoClosure| -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why,
        }
        .into()
    };
    if !any {
        return Err(refuse(NoClosure::NotEnclosed));
    }
    // 4. Each side off the gap is another kept piece's: of the same ring by its edge, of
    // another by its ends and middle.
    let same = |a: &Side, b: &Side| {
        let mid = |s: &Side| s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
        a.from.distance(b.to) <= tol
            && a.to.distance(b.from) <= tol
            && mid(a).distance(mid(b)) <= tol
    };
    // For each ring, piece and side: the ring and piece across, if any.
    let mut across: Vec<Across> = Vec::with_capacity(kept.len());
    for (i, pieces) in kept.iter().enumerate() {
        let mut ring_across = Vec::with_capacity(pieces.len());
        for (k, piece) in pieces.iter().enumerate() {
            let mut piece_across = Vec::with_capacity(piece.len());
            for (s, g) in piece {
                let mut found = None;
                if !g {
                    'rings: for (j, others) in kept.iter().enumerate() {
                        for (l, other) in others.iter().enumerate() {
                            if (i, k) == (j, l) {
                                continue;
                            }
                            let hit = other
                                .iter()
                                .any(|(o, _)| if i == j { o.edge == s.edge } else { same(s, o) });
                            if hit {
                                found = Some((j, l));
                                break 'rings;
                            }
                        }
                    }
                }
                piece_across.push(found);
            }
            ring_across.push(piece_across);
        }
        across.push(ring_across);
    }
    for (i, pieces) in kept.iter().enumerate() {
        for (k, piece) in pieces.iter().enumerate() {
            let sides_across = nth(nth(&across, i)?, k)?;
            let open = piece
                .iter()
                .zip(sides_across)
                .any(|((_, g), a)| !g && a.is_none());
            if !open {
                continue;
            }
            // The pin's `open_piece_limit`: an edge to another ring's piece proved smooth
            // all along is the limit; one not proved smooth is not.
            let ri = nth(&rings, i)?;
            for ((s, _), a) in piece.iter().zip(sides_across) {
                let Some((j, _)) = *a else { continue };
                if j == i {
                    continue;
                }
                let rj = nth(&rings, j)?;
                let t = tangent_between(
                    &s.curve,
                    s.ivl,
                    [
                        (&ri.surface, ri.face, ri.flip),
                        (&rj.surface, rj.face, rj.flip),
                    ],
                    PARALLEL_ANGLE_RAD,
                    work.budget,
                    work.stop,
                );
                match t {
                    Ok(Tangency::Tangent { .. }) => {
                        return Err(refuse(NoClosure::TangentNeighbours));
                    }
                    Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
                    Err(BodyqError::Exhausted { limit }) => {
                        return Err(CurveError::Exhausted(Exhausted { limit }).into());
                    }
                    _ => {}
                }
            }
            return Err(refuse(NoClosure::NotEnclosed));
        }
    }
    // 5. Each neighbour's run replaced by its pieces' boundary off the gap.
    let mut ends: Vec<(VertexId, Point3)> = Vec::new();
    for b in c {
        for v in [b.from, b.to] {
            if !ends.iter().any(|(w, _)| *w == v) {
                ends.push((v, point(v)?));
            }
        }
    }
    let placeholder = nth(c, 0)?.from;
    let base = plan.edges.len();
    let mut made: Vec<(Point3, Point3, Point3)> = Vec::new();
    let mut fresh: Vec<(Point3, Vec<(usize, usize)>)> = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        let pieces = nth(&kept, i)?;
        // The boundary of the ring's kept pieces together, less the gap.
        let mut open: Vec<Side> = Vec::new();
        for (k, piece) in pieces.iter().enumerate() {
            let sides_across = nth(nth(&across, i)?, k)?;
            for ((s, g), a) in piece.iter().zip(sides_across) {
                if *g || a.is_some_and(|a| a.0 == i) {
                    continue;
                }
                open.push(s.clone());
            }
        }
        let first = nth(&r.bounds, 0)?;
        let last = r.bounds.last().ok_or(LocalDefect::Boundary)?;
        let (a, b) = (point(first.from)?, point(last.to)?);
        let mut chain: Vec<Side> = Vec::with_capacity(open.len());
        let mut at = a;
        while !open.is_empty() {
            let Some(k) = open.iter().position(|s| s.from.distance(at) <= tol) else {
                break;
            };
            let s = open.swap_remove(k);
            at = s.to;
            chain.push(s);
            if at.distance(b) <= tol {
                break;
            }
        }
        if !open.is_empty() || at.distance(b) > tol || chain.is_empty() {
            return Err(DeleteUnsupported::Interacting { face: r.face }.into());
        }
        let mut ins = Vec::with_capacity(chain.len());
        for s in chain {
            let (p0, p1) = if s.forward {
                (s.from, s.to)
            } else {
                (s.to, s.from)
            };
            let mid = s.curve.point(0.5 * (s.ivl.min() + s.ivl.max()));
            let known = made.iter().position(|&(q0, q1, qm)| {
                qm.distance(mid) <= tol
                    && ((q0.distance(p0) <= tol && q1.distance(p1) <= tol)
                        || (q0.distance(p1) <= tol && q1.distance(p0) <= tol))
            });
            let (idx, sense) = if let Some(idx) = known {
                let (q0, ..) = *nth(&made, idx)?;
                let fwd = q0.distance(s.from) <= tol;
                (idx, if fwd { Sense::Forward } else { Sense::Reversed })
            } else {
                let idx = made.len();
                let mut vs = [placeholder; 2];
                for (slot, p) in [p0, p1].into_iter().enumerate() {
                    if let Some((v, _)) = ends.iter().find(|(_, q)| q.distance(p) <= tol) {
                        if let Some(x) = vs.get_mut(slot) {
                            *x = *v;
                        }
                    } else if let Some(f) = fresh.iter_mut().find(|f| f.0.distance(p) <= tol) {
                        f.1.push((base + idx, slot));
                    } else {
                        fresh.push((p, vec![(base + idx, slot)]));
                    }
                }
                made.push((p0, p1, mid));
                plan.edges.push((s.curve.clone(), s.ivl, vs));
                let fwd = s.forward;
                (idx, if fwd { Sense::Forward } else { Sense::Reversed })
            };
            ins.push((Ins::New(base + idx), sense));
        }
        plan.touched.insert(r.face);
        // The built region is checked for a plane (`bounds_region` reads planes only).
        if matches!(nth(&rings, i)?.surface, Surface::Plane(_)) {
            plan.apart.insert(r.face, None);
        }
        let ed = plan.edits.entry((r.face, first.lp)).or_default();
        ed.out.extend(r.bounds.iter().map(|b| b.pos));
        ed.new.entry(first.pos).or_default().extend(ins);
    }
    plan.fresh.extend(fresh);
    work.held
        .hull(hull)
        .map(Some)
        .ok_or_else(|| LocalDefect::NoBox.into())
}

/// Face `f`'s region in its surface's uv, where the face is one whose ring this closure
/// builds (step 1): on a plane, or on a cylinder short of the whole turn, each of its edges a
/// curve. `None` for other kinds (the rings of cones, spheres, tori and NURBS faces wait), a
/// cylinder face round the whole turn, a collapsed edge, or a region whose extent is not
/// found.
fn ring_box(body: &Brep, f: FaceId) -> Result<Option<Extent2d>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let open = match face.surface() {
        Surface::Plane(_) => None,
        Surface::Cylinder(c) => Some(core::f64::consts::TAU * c.radius().mm()),
        _ => return Ok(None),
    };
    for u in face.uses() {
        let e = u.record().edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        if !matches!(edge.shape(), EdgeShape::Curve { .. }) {
            return Ok(None);
        }
    }
    let uv = face.record().uv_extent();
    // A cylinder face round the whole turn: its ring runs on along the axis only (the pin
    // leaves a closed direction as it is); not yet here.
    if let (Some(turn), Some(uv)) = (open, uv)
        && uv.x_length() >= turn - body.resolution().xsect().mm()
    {
        return Ok(None);
    }
    Ok(uv)
}

/// Face `f`'s ring (module docs, step 1): its surface over `uv`, the box of its region,
/// grown by `ext` across every side, less the face, as a sheet of one face in the delete's
/// document. The grown box is made a face ([`scx_make::face`]) and the face's own loop, its
/// edges, vertices and pcurves as the body holds them (their recorded accuracy too), its
/// hole: the pin copies the face and takes it out of the extended face (`manifold_xor`). The
/// surface is the face's own, so the pcurves stand as they are, and an edge the body holds
/// only to its recorded accuracy (a loose arc, a fitted curve) is the hole's as it is.
fn ring(
    body: &Brep,
    f: FaceId,
    uv: Extent2d,
    ext: f64,
    cx: &mut Cx<'_>,
) -> Result<Ring, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let surface = face.surface().clone();
    // A cylinder grows round its axis by `ext` of arc, but no more than a quarter of the
    // turn the face leaves open (the pin's `analytic_extended_sides`: it never laps itself).
    let du = match &surface {
        Surface::Cylinder(c) => {
            ext.min(0.25 * (core::f64::consts::TAU * c.radius().mm() - uv.x_length()))
        }
        _ => ext,
    };
    let grown = uv
        .expanded_vec(Vec2::new(du, ext))
        .ok_or(LocalDefect::NoBox)?;
    let made = scx_make::face(&surface, &Trim::Box(grown), cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    // The face's loop, copied in reverse: a hole of the grown face.
    let lp = face.record().loops.first().ok_or(LocalDefect::Boundary)?;
    let mut draft = made.body.edit();
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut uses = Vec::with_capacity(lp.uses.len());
    for u in lp.uses.iter().rev() {
        let e = if let Some(e) = edges.get(&u.edge) {
            *e
        } else {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let mut g = edge.geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = if let Some(w) = vertices.get(&v) {
                    *w
                } else {
                    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
                    let mut rec = VertexRecord::new(vx.point());
                    rec.accuracy = vx.accuracy().map(|r| Arc::new(*r));
                    let w = draft.add_vertex(rec).map_err(LocalDefect::Full)?;
                    vertices.insert(v, w);
                    w
                };
            }
            let e = draft.add_edge(g).map_err(LocalDefect::Full)?;
            edges.insert(u.edge, e);
            e
        };
        let mut hole_use = u.clone();
        hole_use.edge = e;
        hole_use.sense = match u.sense {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        uses.push(hole_use);
    }
    draft
        .edit_face(made.faces, |r| r.loops.push(LoopRecord::new(uses)))
        .ok_or(LocalDefect::Boundary)?;
    let (sheet, _) = draft
        .finish(cx.doc)
        .map_err(|un| LocalDefect::Finish(un.cause))?;
    Ok(Ring {
        sheet,
        face: made.faces,
        surface,
        flip: out_reversed(body, f)?,
    })
}

/// The sides of piece `f` of a cut ring, along its loops read the way out: each reversed
/// where the ring's front is not (`flip`).
fn sides(b: &Brep, f: FaceId, flip: bool) -> Result<Vec<Side>, LocalError> {
    let face = b.face(f).ok_or_else(|| absent(f.into()))?;
    let mut out = Vec::new();
    for l in &face.record().loops {
        for u in &l.uses {
            let edge = b.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let g = edge.geometry();
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return Err(LocalDefect::Boundary.into());
            };
            let p = |v: VertexId| -> Result<Point3, LocalError> {
                Ok(b.vertex(v).ok_or_else(|| absent(v.into()))?.point())
            };
            let (mut from, mut to) = (p(g.start(u.sense))?, p(g.end(u.sense))?);
            let mut forward = u.sense == Sense::Forward;
            if flip {
                (from, to) = (to, from);
                forward = !forward;
            }
            out.push(Side {
                from,
                to,
                edge: u.edge,
                curve: curve.clone(),
                ivl: *interval,
                forward,
            });
        }
    }
    Ok(out)
}
