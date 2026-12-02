// Written for solidcorex. Apache-2.0.
//! A face on a NURBS surface, bounded by a uv box or by a region of iso-lines (research 75
//! `MK15b`).
//!
//! Every edge is an iso-curve of the surface, taken exactly by
//! [`NurbsSurface::iso`] (knot insertion to full multiplicity, no parameter moved), over the
//! piece of it the boundary segment spans; every pcurve is the segment itself, a line in uv
//! whose parameter is the iso-curve's own. So the edge and its pcurve agree by construction
//! and the exact pcurve writer, which has no closed form on a NURBS surface, is not asked.
//!
//! What is not made stays typed [`Unsupported`]: a segment that is not along `u` or `v`
//! waits on a curve-on-surface kind (step 5), and a boundary that meets itself (a seam of a
//! closed surface in both directions) is [`Unsupported::NurbsFace`], since its edges would need
//! merging. A surface closed in one parameter alone (a tube) over its whole domain is made with one seam
//! edge used twice, as a cylinder's face is. A side
//! the surface collapses to a point (a pole, as a cone's apex or a dome's) is accepted: its
//! two ends are one vertex and the edge between them is collapsed.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{given, loops_of};
use crate::face::Bound;
use crate::prism::check;

/// The loops of a boundary: each a ring of segments in uv, start and end.
type Loops = Vec<Vec<[Point2; 2]>>;

const fn meets_itself() -> MakeError {
    MakeError::Unsupported(Unsupported::NurbsFace)
}

/// The sheet of one face on the B-spline `surface`, over its whole domain or inside `trim`.
///
/// The front is the side of the surface's normal. Every edge is an exact iso-curve of the
/// surface and every pcurve a line in uv ([`face`](crate::face) on a
/// [`Surface::Nurbs`], with the surface's own domain for the box when there is no trim).
///
/// # Errors
///
/// As [`face`](crate::face) on a NURBS surface: [`Refusal::UvBox`] for a trim past the
/// domain, [`Unsupported::Segment`] for a trim that is not made of iso-lines, and
/// [`Unsupported::NurbsFace`] for a boundary that meets itself (the whole domain of a closed
/// surface) or that no knot insertion reaches.
pub fn nurbs_sheet(
    surface: NurbsSurface<3>,
    trim: Option<&Bound>,
    doc: &Document,
) -> Result<Made<FaceId>, MakeError> {
    let whole = Bound::Box(surface.domain());
    let bound = trim.unwrap_or(&whole);
    let nurbs = Arc::new(surface);
    nurbs_face(&Surface::Nurbs(Arc::clone(&nurbs)), &nurbs, bound, *doc)
}

/// The face of the NURBS `surface` inside `bound`, as a sheet.
pub(crate) fn nurbs_face(
    surface: &Surface,
    nurbs: &NurbsSurface<3>,
    bound: &Bound,
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    let loops = match bound {
        Bound::Box(b) => box_loops(b)?,
        Bound::Region(r) => {
            check(core::slice::from_ref(r), doc.resolution())?;
            let mut loops: Loops = Vec::new();
            for (l, turned, in_loop) in loops_of(r) {
                let n = l.segments().len();
                let mut segs = Vec::with_capacity(n);
                for (i, s) in l.segments().iter().enumerate() {
                    let at = given(in_loop, turned, n, i);
                    let Segment::Line { start, end } = *s else {
                        return Err(MakeError::Unsupported(Unsupported::Segment(at)));
                    };
                    if start.x != end.x && start.y != end.y {
                        return Err(MakeError::Unsupported(Unsupported::Segment(at)));
                    }
                    segs.push([start, end]);
                }
                loops.push(segs);
            }
            loops
        }
    };
    let loops = within_domain(nurbs, loops)?;
    if let Some(made) = seamed(surface, nurbs, bound, &loops, doc)? {
        return Ok(made);
    }
    build(surface, nurbs, &loops, doc)
}

/// Whether the iso-curves at the ends `a` and `b` of `axis` are one curve (a surface closed
/// across that parameter): the same control points, each within `zone`.
fn closed_across(n: &NurbsSurface<3>, axis: ParamAxis, a: f64, b: f64, zone: f64) -> bool {
    let (Ok(x), Ok(y)) = (n.iso(axis, a), n.iso(axis, b)) else {
        return false;
    };
    x.points().len() == y.points().len()
        && x.points().iter().zip(y.points()).all(|(p, q)| {
            let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() <= zone
        })
}

/// The sheet of the whole domain of a surface closed in one parameter (a tube: the iso-curves
/// at the two ends of that parameter are one curve), as a cylinder's face is made: one seam
/// edge used twice, and the two ends of the other parameter each one closed edge round the
/// tube. `None` when the bound is not the whole domain, the surface is closed in neither
/// parameter or in both, or a side is a pole (the generic path then decides).
fn seamed(
    surface: &Surface,
    n: &NurbsSurface<3>,
    bound: &Bound,
    loops: &Loops,
    doc: Document,
) -> Result<Option<Made<FaceId>>, MakeError> {
    let zone = doc.resolution().zone().mm();
    let (Bound::Box(_), [ring]) = (bound, loops.as_slice()) else {
        return Ok(None);
    };
    let d = n.domain();
    let (ui, vi) = (d.x_interval(), d.y_interval());
    let whole = ring.len() == 4
        && ring
            .iter()
            .flatten()
            .all(|p| (p.x == ui.min() || p.x == ui.max()) && (p.y == vi.min() || p.y == vi.max()))
        && Extent2d::hull(ring.iter().flatten().copied())
            .is_some_and(|h| h.x_interval() == ui && h.y_interval() == vi);
    if !whole {
        return Ok(None);
    }
    // The corners first (four points): a surface closed in a parameter has its corners meet in
    // pairs, and the iso-curves (knot insertion) are read only for one that does.
    let corner = |u: f64, v: f64| surface.point(Point2::new(u, v));
    let meets = |a: Point3, b: Point3| a.distance(b) <= zone;
    let corners_u = meets(corner(ui.min(), vi.min()), corner(ui.max(), vi.min()))
        && meets(corner(ui.min(), vi.max()), corner(ui.max(), vi.max()));
    let corners_v = meets(corner(ui.min(), vi.min()), corner(ui.min(), vi.max()))
        && meets(corner(ui.max(), vi.min()), corner(ui.max(), vi.max()));
    if !(corners_u || corners_v) {
        return Ok(None);
    }
    // `u` closed: the iso-curves of `U` at the ends of `u` agree; `v` closed likewise.
    let u_closed = closed_across(n, ParamAxis::U, ui.min(), ui.max(), zone);
    let v_closed = closed_across(n, ParamAxis::V, vi.min(), vi.max(), zone);
    if u_closed == v_closed {
        return Ok(None);
    }
    // `along` runs round the tube (the closed parameter) and `across` from end to end of it.
    let (closing, around, across) = if u_closed {
        (ParamAxis::U, ui, vi)
    } else {
        (ParamAxis::V, vi, ui)
    };
    let uv = |t: f64, s: f64| {
        if u_closed {
            Point2::new(t, s)
        } else {
            Point2::new(s, t)
        }
    };
    if [across.min(), across.max()]
        .iter()
        .any(|&s| is_pole(n, uv(around.min(), s), uv(around.max(), s), zone))
    {
        return Ok(None);
    }
    let other = if u_closed { ParamAxis::V } else { ParamAxis::U };
    let mut draft = Draft::new();
    let shell = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let low = draft.add_vertex(VertexRecord::new(
        surface.point(uv(around.min(), across.min())),
    ))?;
    let high = draft.add_vertex(VertexRecord::new(
        surface.point(uv(around.min(), across.max())),
    ))?;
    let defect = |e| MakeError::Defect(Defect::Curve(e));
    let interval =
        |lo: f64, hi: f64| Extent1d::new(lo, hi).ok_or(MakeError::Defect(Defect::Interval));
    let nurbs_edge = |draft: &mut Draft, axis, t: f64, range: [f64; 2], ends: [VertexId; 2]| {
        let iso = n.iso(axis, t).map_err(|_| meets_itself())?;
        Ok::<_, MakeError>(draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(iso)),
                interval: interval(range[0], range[1])?,
            },
            ends,
        ))?)
    };
    // The rings round the tube at the two ends of `across`, the seam across it at the start of
    // `around`.
    let round_low = nurbs_edge(
        &mut draft,
        other,
        across.min(),
        [around.min(), around.max()],
        [low, low],
    )?;
    let round_high = nurbs_edge(
        &mut draft,
        other,
        across.max(),
        [around.min(), around.max()],
        [high, high],
    )?;
    let seam = nurbs_edge(
        &mut draft,
        closing,
        around.min(),
        [across.min(), across.max()],
        [low, high],
    )?;
    let (ia, ic) = (
        interval(around.min(), around.max())?,
        interval(across.min(), across.max())?,
    );
    // A line in uv along the parameter `around` at `s` of `across`, or across it at `t` of `around`.
    let line_round = |s: f64| {
        let (o, dir) = if u_closed {
            (Point2::new(0.0, s), Vec2::new(1.0, 0.0))
        } else {
            (Point2::new(s, 0.0), Vec2::new(0.0, 1.0))
        };
        Line2::new(o, dir).map_err(defect)
    };
    let line_across = |t: f64| {
        let (o, dir) = if u_closed {
            (Point2::new(t, 0.0), Vec2::new(0.0, 1.0))
        } else {
            (Point2::new(0.0, t), Vec2::new(1.0, 0.0))
        };
        Line2::new(o, dir).map_err(defect)
    };
    let pcurve = |edge, sense, line, interval| {
        EdgeUse::new(
            edge,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            },
        )
    };
    // Counter-clockwise in uv. For `u` closed: along the low ring, up the seam at `u = hi`, back
    // along the high ring, down the seam at `u = lo`. For `v` closed the roles of the axes swap:
    // the seam is the bottom and the rings are the sides.
    let uses = if u_closed {
        vec![
            pcurve(round_low, Sense::Forward, line_round(across.min())?, ia),
            pcurve(seam, Sense::Forward, line_across(around.max())?, ic),
            pcurve(round_high, Sense::Reversed, line_round(across.max())?, ia),
            pcurve(seam, Sense::Reversed, line_across(around.min())?, ic),
        ]
    } else {
        vec![
            pcurve(seam, Sense::Forward, line_across(around.min())?, ic),
            pcurve(round_high, Sense::Forward, line_round(across.max())?, ia),
            pcurve(seam, Sense::Reversed, line_across(around.max())?, ic),
            pcurve(round_low, Sense::Reversed, line_round(across.min())?, ia),
        ]
    };
    let face = draft.add_face(FaceRecord::new(
        surface.clone(),
        [shell, shell],
        vec![LoopRecord::new(uses)],
    ))?;
    match draft.finish(&doc) {
        Ok((body, _)) => Ok(Some(Made { body, faces: face })),
        Err(un) => Err(MakeError::Defect(Defect::Finish(un.cause))),
    }
}

fn box_loops(b: &Extent2d) -> Result<Loops, MakeError> {
    let (ui, vi) = (b.x_interval(), b.y_interval());
    let (du, dv) = (ui.length(), vi.length());
    if !(du > 0.0 && dv > 0.0 && du.is_finite() && dv.is_finite()) {
        return Err(MakeError::Refused(Refusal::UvBox {
            u: [ui.min(), ui.max()],
            v: [vi.min(), vi.max()],
        }));
    }
    let c = [
        Point2::new(ui.min(), vi.min()),
        Point2::new(ui.max(), vi.min()),
        Point2::new(ui.max(), vi.max()),
        Point2::new(ui.min(), vi.max()),
    ];
    Ok(vec![vec![
        [c[0], c[1]],
        [c[1], c[2]],
        [c[2], c[3]],
        [c[3], c[0]],
    ]])
}

/// Relative slack for a parameter at an end of the domain.
const SNAP: f64 = 1e-12;

/// The loops with every coordinate inside the surface's domain: one within rounding of an
/// end is moved onto it, past that is [`Refusal::UvBox`].
fn within_domain(n: &NurbsSurface<3>, loops: Loops) -> Result<Loops, MakeError> {
    let d = n.domain();
    let (ui, vi) = (d.x_interval(), d.y_interval());
    let all = loops.iter().flatten().flatten().copied();
    let hull = Extent2d::hull(all).ok_or(MakeError::Defect(Defect::Interval))?;
    let (hu, hv) = (hull.x_interval(), hull.y_interval());
    let slack = |t: f64| SNAP * (1.0 + t.abs());
    let inside =
        |lo: f64, hi: f64, dlo: f64, dhi: f64| lo >= dlo - slack(dlo) && hi <= dhi + slack(dhi);
    if !(inside(hu.min(), hu.max(), ui.min(), ui.max())
        && inside(hv.min(), hv.max(), vi.min(), vi.max()))
    {
        return Err(MakeError::Refused(Refusal::UvBox {
            u: [hu.min(), hu.max()],
            v: [hv.min(), hv.max()],
        }));
    }
    let snap =
        |p: Point2| Point2::new(p.x.clamp(ui.min(), ui.max()), p.y.clamp(vi.min(), vi.max()));
    Ok(loops
        .into_iter()
        .map(|l| l.into_iter().map(|[a, b]| [snap(a), snap(b)]).collect())
        .collect())
}

/// The class of `i` in the union-find `rep`.
fn find(rep: &[usize], mut i: usize) -> usize {
    while let Some(&up) = rep.get(i) {
        if up == i {
            break;
        }
        i = up;
    }
    i
}

/// Whether the iso-line the segment `a` to `b` lies on is a point of the surface (a pole, as a
/// sphere's or a cone's apex has): every control point of the iso-curve within `zone` of the
/// first.
fn is_pole(n: &NurbsSurface<3>, a: Point2, b: Point2, zone: f64) -> bool {
    let (axis, t) = if a.y == b.y {
        (ParamAxis::V, a.y)
    } else {
        (ParamAxis::U, a.x)
    };
    let Ok(iso) = n.iso(axis, t) else {
        return false;
    };
    let points = iso.points();
    let Some(&first) = points.first() else {
        return false;
    };
    points.iter().all(|&q| {
        let d = [q[0] - first[0], q[1] - first[1], q[2] - first[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() <= zone
    })
}

fn build(
    surface: &Surface,
    n: &NurbsSurface<3>,
    loops: &Loops,
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    let zone = doc.resolution().zone().mm();
    let mut draft = Draft::new();
    let shell = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    // The vertices, one per segment start; a boundary that touches itself is refused.
    let mut points: Vec<Point3> = Vec::new();
    let mut records = Vec::with_capacity(loops.len());
    for segs in loops {
        // A pole is a side the surface collapses to a point: its two ends are one vertex and
        // the edge between them is collapsed.
        let poles: Vec<bool> = segs.iter().map(|&[a, b]| is_pole(n, a, b, zone)).collect();
        let mut rep: Vec<usize> = (0..segs.len()).collect();
        for (i, _) in poles.iter().enumerate().filter(|&(_, &p)| p) {
            let (a, b) = (find(&rep, i), find(&rep, (i + 1) % segs.len()));
            if let Some(slot) = rep.get_mut(a) {
                *slot = b;
            }
        }
        let mut made: Vec<(usize, VertexId)> = Vec::new();
        let mut ids = Vec::with_capacity(segs.len());
        for (i, [start, _]) in segs.iter().enumerate() {
            let r = find(&rep, i);
            if let Some(&(_, v)) = made.iter().find(|&&(k, _)| k == r) {
                ids.push(v);
                continue;
            }
            let p = surface.point(*start);
            if points.iter().any(|q| q.distance(p) <= zone) {
                return Err(meets_itself());
            }
            points.push(p);
            let v = draft.add_vertex(VertexRecord::new(p))?;
            made.push((r, v));
            ids.push(v);
        }
        let mut uses = Vec::with_capacity(segs.len());
        for (i, ([start, end], &from)) in segs.iter().zip(&ids).enumerate() {
            let to = ids
                .get((i + 1) % segs.len())
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))?;
            if poles.get(i).copied().unwrap_or(false) {
                let edge = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [from, to]))?;
                let line = Line2::new(*start, *end - *start)
                    .map_err(|e| MakeError::Defect(Defect::Curve(e)))?;
                let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
                uses.push(EdgeUse::new(
                    edge,
                    Sense::Forward,
                    UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval: unit,
                    },
                ));
                continue;
            }
            // The edge runs up the parameter; the use runs the segment's way.
            let (sense, lo, hi, ends) = if start.x < end.x || start.y < end.y {
                (Sense::Forward, *start, *end, [from, to])
            } else {
                (Sense::Reversed, *end, *start, [to, from])
            };
            let (axis, t, range, origin, dir) = if start.y == end.y {
                (
                    ParamAxis::V,
                    start.y,
                    [lo.x, hi.x],
                    Point2::new(0.0, start.y),
                    Vec2::new(1.0, 0.0),
                )
            } else {
                (
                    ParamAxis::U,
                    start.x,
                    [lo.y, hi.y],
                    Point2::new(start.x, 0.0),
                    Vec2::new(0.0, 1.0),
                )
            };
            let iso = n.iso(axis, t).map_err(|_| meets_itself())?;
            let interval =
                Extent1d::new(range[0], range[1]).ok_or(MakeError::Defect(Defect::Interval))?;
            let edge = draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::new(iso)),
                    interval,
                },
                ends,
            ))?;
            let line = Line2::new(origin, dir).map_err(|e| MakeError::Defect(Defect::Curve(e)))?;
            uses.push(EdgeUse::new(
                edge,
                sense,
                UseGeom::Pcurve {
                    curve: Curve2::Line(line),
                    interval,
                },
            ));
        }
        records.push(LoopRecord::new(uses));
    }
    let face = draft.add_face(FaceRecord::new(surface.clone(), [shell, shell], records))?;
    let body = match draft.finish(&doc) {
        Ok((body, _)) => body,
        Err(un) => return Err(MakeError::Defect(Defect::Finish(un.cause))),
    };
    Ok(Made { body, faces: face })
}
