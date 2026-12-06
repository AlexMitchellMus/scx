// Written for solidcorex. Apache-2.0.
//! The gap closed by its neighbours extended and cut by each other: the pin's extended-surface
//! rebuild (`blend/feature_executive.rs`, `ext_surface_rebuild`, `trim_patches`,
//! `validate_patch`, `open_piece_limit`; PF1239 slice 1, PF1361, PF1245).
//!
//! **When.** One gap cycle over five or more neighbours, each along one run of the cycle on its
//! outer loop, every neighbour a plane whose loops are straight edges. This is decided from the
//! topology and the surfaces' kinds alone, before any geometry is built ([`super::close`] takes
//! it where no exact closure takes the cycle by shape); what then does not close is refused.
//! Any other cycle is `None`, and the caller keeps its cause.
//!
//! **The route**, as the pin's:
//! 1. **Rings.** Each neighbour's plane over the face's box grown by `ext` on every side (the
//!    pin's `extended_sides` by `extension_distance`: twice the largest side of the gap edges'
//!    box), less the face itself: a planar sheet whose hole is the face's outer loop, in the
//!    delete's own document. Its front is the face's way out.
//! 2. **Cut.** Each ring cut by every other ring ([`scx_boolean::split_faces`], each other ring a
//!    [`Tool::Sheet`]): the pin's `piecewise_merge` of the rings, ring by ring.
//! 3. **Keep.** A piece is kept when one of its edges lies on a gap edge (its middle on a gap
//!    edge's curve within that edge's interval, the pin's `on_loop_curve`). The pin's second
//!    test (the piece's inner point in a neighbour face, or the face's in it) holds by
//!    construction: the face is the ring's hole.
//! 4. **Open pieces.** No piece kept is [`NoClosure::NotEnclosed`]. A kept piece with an edge
//!    that is on no gap edge and is no other kept piece's (a lamina of the merged patch) runs on
//!    to the end of its extension: [`NoClosure::TangentNeighbours`] where one of its edges to
//!    another kept piece lies between planes within the parallel angle (the pin's
//!    `tangent_all_along` within `ang_tol`), else [`NoClosure::NotEnclosed`].
//! 5. **Apply.** Each neighbour's run of gap uses is replaced by its kept pieces' boundary off
//!    the gap, from the run's first vertex to its last: new edges, each shared by the two
//!    pieces it lies between, ending at the gap's vertices or at new ones. The heal and the
//!    draft finish as for the other closures; the patch box is the kept pieces' hull.
//!
//! Not yet: a neighbour that is not a plane or has a curved edge (the rings of analytic and
//! NURBS faces, PF1239 slice 2), and a neighbour holding the gap on an inner loop (the pin
//! makes the disc of that loop).

use std::collections::BTreeSet;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{
    Bound, DeleteRefusal, DeleteUnsupported, Ins, NoClosure, Plan, bound_curves, nth, out_reversed,
    runs_of,
};
use crate::error::{LocalCause, LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// For each kept piece of one ring and each of its sides, the ring and piece across.
type Across = Vec<Vec<Option<(usize, usize)>>>;

/// One neighbour's ring: its sheet, the sheet's face, and the face's way out.
struct Ring {
    sheet: Brep,
    face: FaceId,
    out: Vec3,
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
    // Decided on shape: one run per neighbour, on its outer loop, a plane of straight edges.
    let mut seen = BTreeSet::new();
    for r in &runs {
        if !seen.insert(r.face) || r.bounds.iter().any(|b| b.lp != 0) {
            return Ok(None);
        }
        let face = body.face(r.face).ok_or_else(|| absent(r.face.into()))?;
        if !matches!(face.surface(), Surface::Plane(_)) || face.record().loops.len() != 1 {
            return Ok(None);
        }
        for u in face.uses() {
            let e = u.record().edge;
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(None);
            };
            if curve.line_within(*interval, tol).is_none() {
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
    for r in &runs {
        rings.push(ring(body, r.face, ext, cx)?);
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
    for b in &cut {
        let mut pieces = Vec::new();
        for f in b.faces() {
            let sides = sides(b, f.id())?;
            let mut marked = Vec::with_capacity(sides.len());
            let mut on = false;
            for s in sides {
                let g = on_gap(work, &s)?;
                on |= g;
                marked.push((s, g));
            }
            if on {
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
            // The pin's `open_piece_limit`: a smooth edge to another piece is the limit.
            let n = nth(&rings, i)?.out;
            for a in sides_across.iter().flatten().filter(|a| a.0 != i) {
                let m = nth(&rings, a.0)?.out;
                if n.cross(m).length() <= fmath::sin(PARALLEL_ANGLE_RAD) {
                    return Err(refuse(NoClosure::TangentNeighbours));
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
    let mut hull: Vec<Point3> = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        let pieces = nth(&kept, i)?;
        // The boundary of the ring's kept pieces together, less the gap.
        let mut open: Vec<Side> = Vec::new();
        for (k, piece) in pieces.iter().enumerate() {
            let sides_across = nth(nth(&across, i)?, k)?;
            for ((s, g), a) in piece.iter().zip(sides_across) {
                hull.push(s.from);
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
        plan.apart.insert(r.face, None);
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

/// Face `f`'s ring (module docs, step 1).
fn ring(body: &Brep, f: FaceId, ext: f64, cx: &mut Cx<'_>) -> Result<Ring, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Err(LocalDefect::Boundary.into());
    };
    let fr = plane.frame();
    let mut out = fr.z().as_vec();
    if out_reversed(body, f)? {
        out = -out;
    }
    let frame = Frame::new(fr.origin(), out, fr.x().as_vec()).ok_or(LocalDefect::Boundary)?;
    let at = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec()))
    };
    let lp = face.record().loops.first().ok_or(LocalDefect::Boundary)?;
    let mut hole = Vec::with_capacity(lp.uses.len());
    let (mut lo, mut hi) = (
        Point2::new(f64::MAX, f64::MAX),
        Point2::new(f64::MIN, f64::MIN),
    );
    for u in &lp.uses {
        let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        let g = edge.geometry();
        let (s, e) = (g.start(u.sense), g.end(u.sense));
        let p = |v: VertexId| -> Result<Point2, LocalError> {
            Ok(at(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()))
        };
        let (a, b) = (p(s)?, p(e)?);
        lo = Point2::new(lo.x.min(a.x), lo.y.min(a.y));
        hi = Point2::new(hi.x.max(a.x), hi.y.max(a.y));
        hole.push(Segment::line(a, b));
    }
    let (x0, y0, x1, y1) = (lo.x - ext, lo.y - ext, hi.x + ext, hi.y + ext);
    let outer = vec![
        Segment::line(Point2::new(x0, y0), Point2::new(x1, y0)),
        Segment::line(Point2::new(x1, y0), Point2::new(x1, y1)),
        Segment::line(Point2::new(x1, y1), Point2::new(x0, y1)),
        Segment::line(Point2::new(x0, y1), Point2::new(x0, y0)),
    ];
    let region = Region::new(outer, vec![hole], cx.doc.resolution())
        .map_err(|_| LocalError::from(DeleteUnsupported::Interacting { face: f }))?;
    let made = scx_make::sheet(&[region], &frame, cx)
        .map_err(|e| LocalError::from(LocalCause::Boundary(e)))?;
    let ring = *nth(&made.faces.faces, 0)?;
    Ok(Ring {
        sheet: made.body,
        face: ring,
        out,
    })
}

/// The sides of piece `f` of a cut ring, along its loops.
fn sides(b: &Brep, f: FaceId) -> Result<Vec<Side>, LocalError> {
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
            out.push(Side {
                from: p(g.start(u.sense))?,
                to: p(g.end(u.sense))?,
                edge: u.edge,
                curve: curve.clone(),
                ivl: *interval,
                forward: u.sense == Sense::Forward,
            });
        }
    }
    Ok(out)
}
