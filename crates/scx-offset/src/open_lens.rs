// Written for solidcorex. Apache-2.0.
//! An inset shell's step along a round tangent to an open face, carried on past an edge whose
//! offsets part (the pin's `offset_executive/open_lens.rs`, #24625).
//!
//! **The event.** An open plane face `O`, a round `N1` (a cylinder) tangent to it along a
//! straight edge (the shell steps down from `O` to `N1`'s offset along it), and a column `N2`
//! (a cylinder or cone whose axis is along `O`'s normal: a boss or hole, drafted or not) that crosses that tangent
//! edge and meets `N1` along an edge `E` whose two ends `A`, `B` are where `O`, `N1` and `N2`
//! meet, and only they. The step's wall is the plane through the tangent line along `O`'s
//! normal. Moved in, `N2`'s cylinder can miss that wall: `E` has no offset, the step runs on
//! past `E` along the tangent line, and `O`'s edges with `N2` close on themselves, a loop of
//! their own (`O`'s offset has a loop more than `O` has). This is the "loops touch or cross"
//! event of an offset at an opening.
//!
//! **How it is decided.** The pin finds `E` from the topology (`open_lens`) and decides it
//! from its mating (its offsets were not mated, or both trim ends were drops). Here it is
//! decided up front in closed form, before anything is offset: the moved column's radius
//! `r'` against the distance `d` of its axis from the wall plane; `E` parts where
//! `|d| > r'` by more than the resolution over the wall's height, from the open plane down to
//! the round's offset (a cone's `r'` is linear in the height, so its two ends decide). A column that still reaches the wall keeps the
//! step's ends on it (`scx_local`'s step, the pin's #17892), and one that just touches it is
//! left to that step, which refuses it as before.
//!
//! **What is built.** The pin rebuilds `O`'s, `N1`'s and `N2`'s offsets from their loops'
//! curves with the tangent line carried across `E` (`rebuild_around_open_lens`). Here the
//! cavity's source is rewired the same way before the offset ([`rewired`]), so the
//! replacement and its step see the offset's topology: `E` goes, the two tangent edges become
//! one line from end to end (the step's edge, `O`'s and `N1`'s), and `O`'s edges with `N2`
//! become a closed loop of `O` (`B` merged into `A`, the last arc run on round the circle to
//! it). The rewired body is the cavity's source only; the shell is still cut from the body.
//!
//! **Not built** (left to the face-by-face offset, which refuses them as before): a round
//! other than a cylinder along a straight tangent edge (the pin's `carried_to_plane` takes
//! straight edges only), a column other than a cylinder or cone (no closed form decides it
//! here), a cone whose apex lies within the wall's height,
//! `O`'s edges with `N2` not arcs of one circle, an outward shell.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, LoopRecord, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};
use crate::faces::offsets_by;
use crate::surface::offset_over;
use crate::thin::outward_plane;

/// One open lens (module docs).
#[derive(Debug, Clone, Copy)]
struct Lens {
    /// The edge `E`.
    edge: EdgeId,
    /// The open face `O`.
    open: FaceId,
    /// The round `N1`.
    round: FaceId,
    /// The column `N2`.
    column: FaceId,
    /// `E`'s ends `A`, `B`.
    ends: [VertexId; 2],
}

/// The faces of `body` at `v`, sorted, each once.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = body.vertex(v).map_or_else(Vec::new, |vx| {
        vx.edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect()
    });
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// The faces of edge `e`'s fins.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |ed| ed.fins().map(|f| f.face).collect())
}

/// Whether edge `e` lies between faces `a` and `b` (one fin each).
fn between(body: &Brep, e: EdgeId, a: FaceId, b: FaceId) -> bool {
    let fs = faces_of(body, e);
    fs.len() == 2 && fs.contains(&a) && fs.contains(&b) && a != b
}

/// Edge `e` of `body` as an open lens's `E` by the topology (the pin's `open_lens`): two
/// faces, neither open, two distinct ends each where those two faces and one open face meet,
/// and only they, the same open face at both. The open face's role is fixed later.
fn by_topology(body: &Brep, e: EdgeId, open: &BTreeSet<FaceId>) -> Option<(FaceId, [FaceId; 2])> {
    let edge = body.edge(e)?;
    let [n1, n2] = faces_of(body, e)[..] else {
        return None;
    };
    if n1 == n2 || open.contains(&n1) || open.contains(&n2) {
        return None;
    }
    let [a, b] = edge.geometry().ends;
    if a == b {
        return None;
    }
    let mut o = None;
    for v in [a, b] {
        let at = faces_at(body, v);
        let others: Vec<FaceId> = at.iter().copied().filter(|&f| f != n1 && f != n2).collect();
        let ([one], 3) = (others.as_slice(), at.len()) else {
            return None;
        };
        if !open.contains(one) || o.is_some_and(|o| o != *one) {
            return None;
        }
        o = Some(*one);
    }
    Some((o?, [n1, n2]))
}

/// The moved surfaces of `faces` of `body`, each by `thickness` away from its material, in
/// that order; `None` where an offset is refused.
fn moved(body: &Brep, faces: [FaceId; 2], thickness: Length, cx: &Cx<'_>) -> Option<[Surface; 2]> {
    let asks = faces.map(|f| (f, thickness));
    let aim = body.resolution().zone().mm();
    let mut budget = Budget::unlimited();
    // Detection only: a moved surface that is refused (a collapse) is no lens here, and the
    // offset itself names that refusal.
    let made = offsets_by(body, &asks, cx.stop, |face, along| {
        // O(1): a cylinder's or cone's offset never reads the box.
        offset_over(face.surface(), along, || None, aim, &mut budget, cx.stop)
    })
    .ok()?;
    let at = |i: usize| made.get(i).map(|m| m.3.surface.clone());
    Some([at(0)?, at(1)?])
}

/// The radius of column `s` (a cylinder or a cone whose axis is along `out`) at the heights
/// `hs` along `out` above the plane through `on`, and its axis's distance from the plane
/// through `at` normal to `w`; `None` for any other surface, an axis not along `out`, or a
/// cone whose apex lies at or within the heights (no radius there).
fn column_radii<const N: usize>(
    s: &Surface,
    (on, out): (Point3, Vec3),
    hs: [f64; N],
    (at, w): (Point3, Vec3),
    tol: f64,
) -> Option<([f64; N], f64)> {
    let (frame, r, slope) = match s {
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0),
        Surface::Cone(c) => (
            *c.frame(),
            c.radius().mm(),
            scx_num::fmath::tan(c.half_angle()),
        ),
        _ => return None,
    };
    let z = frame.z().as_vec();
    let along = z.dot(out);
    if z.cross(out).length() > tol / (1.0 + r) || along == 0.0 {
        return None;
    }
    // The axial parameter at height h: (origin + z v - on) . out = h.
    let h0 = (frame.origin() - on).dot(out);
    let mut radii = [0.0; N];
    for (ri, h) in radii.iter_mut().zip(hs) {
        let rad = r + slope * (h - h0) / along;
        // NaN is no radius either.
        if rad.is_nan() || rad <= 0.0 {
            return None;
        }
        *ri = rad;
    }
    Some((radii, (frame.origin() - at).dot(w)))
}

/// The straight edges between `open` and `round` at `ends` (one at each), as `(edge, line
/// origin, unit direction)`; `None` unless each end has exactly one such line and both lie on
/// one line.
fn tangent_edges(
    body: &Brep,
    open: FaceId,
    round: FaceId,
    ends: [VertexId; 2],
    tol: f64,
) -> Option<([EdgeId; 2], Point3, Vec3)> {
    let mut found = Vec::with_capacity(2);
    for v in ends {
        let at: Vec<EdgeId> = body
            .vertex(v)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| between(body, x, open, round))
            .collect();
        let [x] = at[..] else { return None };
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = &body.edge(x)?.geometry().shape
        else {
            return None;
        };
        found.push((x, *l));
    }
    let [(ea, la), (eb, lb)] = found[..] else {
        return None;
    };
    if ea == eb {
        return None;
    }
    let dir = *la.direction().normalized()?;
    // The second edge's line is the first's: its origin on it and its direction along it.
    let off = lb.origin() - la.origin();
    let db = *lb.direction().normalized()?;
    if (off - dir * off.dot(dir)).length() > tol
        || dir.cross(db).length() * (1.0 + off.length()) > tol
    {
        return None;
    }
    Some(([ea, eb], la.origin(), dir))
}

/// `E` of `body` as an open lens whose offsets part (module docs), decided in closed form.
fn parting(
    body: &Brep,
    e: EdgeId,
    open: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &Cx<'_>,
) -> Option<Lens> {
    let (o, [n1, n2]) = by_topology(body, e, open)?;
    let tol = body.resolution().zone().mm();
    let (on, out) = outward_plane(body.face(o)?)?;
    let ends = body.edge(e)?.geometry().ends;
    // The round is the one tangent to the open plane along straight edges at both ends.
    let (round, column) = [(n1, n2), (n2, n1)].into_iter().find(|&(r, _)| {
        tangent_edges(body, o, r, ends, tol).is_some()
            && matches!(body.face(r).map(scx_brep::Face::surface), Some(Surface::Cylinder(c))
                if tangent_to(c, on, out, tol))
    })?;
    let (_, at, dir) = tangent_edges(body, o, round, ends, tol)?;
    let col = body.face(column)?.surface();
    if !matches!(col, Surface::Cylinder(_) | Surface::Cone(_)) {
        return None;
    }
    let [_, moved] = moved(body, [round, column], thickness, cx)?;
    // The step's wall: the plane through the tangent line along the open face's normal, from
    // the open plane down to the round's offset, `|thickness|` below it. The moved column
    // misses it where its radius at both heights stays short of the axis's distance from
    // the wall (a cone's radius runs linearly between them; a cylinder's is one).
    let w = *out.cross(dir).normalized()?;
    let t = thickness.mm().abs();
    let (radii, d) = column_radii(&moved, (on, out), [0.0, -t], (at, w), tol)?;
    radii.iter().all(|r| d.abs() > r + tol).then_some(Lens {
        edge: e,
        open: o,
        round,
        column,
        ends,
    })
}

/// Whether cylinder `c` touches the plane through `on` normal to `n` along a line: its axis
/// parallel to the plane at its radius from it.
fn tangent_to(c: &Cylinder, on: Point3, n: Vec3, tol: f64) -> bool {
    let z = c.frame().z().as_vec();
    let r = c.radius().mm();
    z.dot(n).abs() * (1.0 + r) <= tol && ((c.frame().origin() - on).dot(n).abs() - r).abs() <= tol
}

/// The open lenses of an inward shell of `body` open at `open` with walls `thickness`.
fn lenses(body: &Brep, open: &BTreeSet<FaceId>, thickness: Length, cx: &Cx<'_>) -> Vec<Lens> {
    let mut found: Vec<Lens> = Vec::new();
    for edge in body.edges() {
        if let Some(l) = parting(body, edge.id(), open, thickness, cx) {
            // A face in two lenses is not built: each rewiring reads the other's edges.
            let shares = found.iter().any(|f| {
                [f.open, f.round, f.column]
                    .iter()
                    .any(|x| [l.round, l.column].contains(x))
            });
            if shares {
                return Vec::new();
            }
            found.push(l);
        }
    }
    found
}

/// The angle of `p` on the circle of `frame`'s x and y axes, `sign` its sense's.
fn angle_on(c: &scx_curve::Circle, p: Point3) -> f64 {
    let f = c.frame();
    let v = p - f.origin();
    atan2(
        v.dot(f.y().as_vec()) * c.sense().sign(),
        v.dot(f.x().as_vec()),
    )
}

/// `t` moved by whole turns into `[from, from + 2 pi)`.
fn turn_from(t: f64, from: f64) -> f64 {
    let turn = core::f64::consts::TAU;
    let k = ((t - from) / turn).floor();
    t - k * turn
}

/// The cavity's source for an inward shell of `body` open at `open` (module docs): `body`
/// rewired round each open lens whose offsets part; `None` where there is none. Chosen up
/// front from the topology and the closed forms, before anything is offset.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming a parting lens's three faces where its
/// shape is not one this rewires (the face-by-face offset refuses it so too);
/// [`OffsetDefect::Pcurve`] or [`OffsetDefect::Finish`] where the rewired faces' pcurves or
/// the body cannot be written.
pub(crate) fn rewired(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if thickness.mm() >= 0.0 || open.is_empty() {
        return Ok(None);
    }
    let found = lenses(body, open, thickness, cx);
    if found.is_empty() {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut draft = body.edit();
    for lens in &found {
        rewire(&mut draft, body, lens, tol).ok_or_else(|| {
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces: vec![lens.open, lens.round, lens.column],
            })
        })?;
    }
    for lens in &found {
        for f in [lens.open, lens.round, lens.column] {
            draft
                .write_pcurves(f, cx.doc)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
        }
    }
    let (made, _) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(Some(made))
}

/// One lens rewired in `draft` (module docs); `None` where its shape is not one this builds.
fn rewire(draft: &mut scx_brep::Draft, body: &Brep, lens: &Lens, tol: f64) -> Option<()> {
    let [a, b] = lens.ends;
    let ([la, lb], _, _) = tangent_edges(body, lens.open, lens.round, lens.ends, tol)?;
    // The open face's loop through the lens: its two tangent edges and the arcs with the
    // column between them.
    let o_face = body.face(lens.open)?;
    let loops: Vec<LoopRecord> = o_face.record().loops.clone();
    let (li, l) = loops
        .iter()
        .enumerate()
        .find(|(_, l)| l.uses.iter().any(|u| u.edge == la))?;
    let n = l.uses.len();
    let at = |e: EdgeId| l.uses.iter().position(|u| u.edge == e);
    let (i, j) = (at(la)?, at(lb)?);
    // The chain runs from one tangent edge to the other through arcs with the column alone.
    let arc = |k: usize| {
        l.uses
            .get(k)
            .is_some_and(|u| between(body, u.edge, lens.open, lens.column))
    };
    let walk = |from: usize, to: usize| -> Option<Vec<usize>> {
        let mut out = Vec::new();
        let mut k = (from + 1) % n;
        while k != to {
            if !arc(k) {
                return None;
            }
            out.push(k);
            k = (k + 1) % n;
        }
        (!out.is_empty()).then_some(out)
    };
    let chain = walk(i, j).or_else(|| walk(j, i))?;
    // Every arc on one circle.
    let circle_of = |e: EdgeId| match &body.edge(e)?.geometry().shape {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } => Some((*c, *interval)),
        _ => None,
    };
    let chain_uses: Vec<scx_brep::EdgeUse> = chain
        .iter()
        .filter_map(|&k| l.uses.get(k).cloned())
        .collect();
    let first = circle_of(chain_uses.first()?.edge)?.0;
    for u in &chain_uses {
        let c = circle_of(u.edge)?.0;
        if (c.frame().origin() - first.frame().origin()).length() > tol
            || (c.radius().mm() - first.radius().mm()).abs() > tol
        {
            return None;
        }
    }

    // The line: la runs on to lb's far end.
    let la_geom = body.edge(la)?.geometry().clone();
    let lb_geom = body.edge(lb)?.geometry().clone();
    let far = if lb_geom.ends[0] == b {
        lb_geom.ends[1]
    } else {
        lb_geom.ends[0]
    };
    let far_point = body.vertex(far)?.point();
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = la_geom.shape.clone()
    else {
        return None;
    };
    let dir = line.direction();
    let t_far = (far_point - line.origin()).dot(dir) / dir.dot(dir);
    let (ends, ivl) = if la_geom.ends[1] == a {
        (
            [la_geom.ends[0], far],
            Extent1d::new(interval.min(), t_far)?,
        )
    } else if la_geom.ends[0] == a {
        (
            [far, la_geom.ends[1]],
            Extent1d::new(t_far, interval.max())?,
        )
    } else {
        return None;
    };
    {
        let g = draft.edge_mut(la)?;
        g.ends = ends;
        g.shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: ivl,
        };
    }

    // The arc reaching B runs on round the circle to A, and B goes.
    let a_point = body.vertex(a)?.point();
    let last = chain_uses.iter().map(|u| u.edge).find(|&e| {
        body.edge(e)
            .is_some_and(|ed| ed.geometry().ends.contains(&b))
    })?;
    let (c, ivl) = circle_of(last)?;
    let ends_last = body.edge(last)?.geometry().ends;
    let ta = angle_on(&c, a_point);
    let (new_ends, new_ivl) = if ends_last[1] == b {
        let to = turn_from(ta, ivl.max());
        ([ends_last[0], a], Extent1d::new(ivl.min(), to)?)
    } else {
        // Run backwards from the start: the last whole turn below it.
        let to = turn_from(ta, ivl.min()) - core::f64::consts::TAU;
        ([a, ends_last[1]], Extent1d::new(to, ivl.max())?)
    };
    {
        let g = draft.edge_mut(last)?;
        g.ends = new_ends;
        g.shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: new_ivl,
        };
    }

    // The open face: the chain a loop of its own, lb gone.
    let chain_set: BTreeSet<usize> = chain.iter().copied().collect();
    let hole = LoopRecord::new(chain_uses);
    let outer = LoopRecord::new(
        l.uses
            .iter()
            .enumerate()
            .filter(|(k, u)| !chain_set.contains(k) && u.edge != lb)
            .map(|(_, u)| u.clone())
            .collect(),
    );
    draft.edit_face(lens.open, |rec| {
        if let Some(at) = rec.loops.get_mut(li) {
            *at = outer;
        }
        rec.loops.push(hole);
    })?;
    // The round: E and lb gone from its loop.
    let e = lens.edge;
    draft.edit_face(lens.round, |rec| {
        for l in &mut rec.loops {
            l.uses.retain(|u| u.edge != e && u.edge != lb);
        }
    })?;
    // The column: E gone.
    draft.edit_face(lens.column, |rec| {
        for l in &mut rec.loops {
            l.uses.retain(|u| u.edge != e);
        }
    })?;
    draft.remove_edge(e)?;
    draft.merge_edge(lb, la)?;
    draft.merge_vertex(b, a)?;
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Cone;

    /// A cone column's radius runs linearly with the height along the open face's normal,
    /// either way its axis points; a cone whose apex lies within the heights has no radius
    /// there and decides nothing, nor does a column leaning off the normal.
    #[test]
    fn a_cone_columns_radius_is_read_at_each_height_and_its_apex_decides_nothing() {
        let tol = 1e-9;
        let wall = (Point3::new(0.0, 5.0, 0.0), Vec3::Y);
        let open = (Point3::new(0.0, 0.0, 11.0), Vec3::Z);
        let k = 0.1_f64;
        for z in [Vec3::Z, -Vec3::Z] {
            // radius 4 at z = 10, narrowing upward by 0.1 a mm
            let f = Frame::new(Point3::new(0.0, 0.0, 10.0), z, Vec3::X).unwrap();
            let half = scx_num::fmath::atan(-k * z.z);
            let c =
                Surface::Cone(Cone::new(f, Length::from_mm(4.0), half, Sense::Forward).unwrap());
            let (r, d) = column_radii(&c, open, [0.0, -1.0], wall, tol).unwrap();
            assert!(
                (r[0] - 3.9).abs() < 1e-12 && (r[1] - 4.0).abs() < 1e-12,
                "{r:?}"
            );
            assert!((d + 5.0).abs() < 1e-12);
        }
        // the apex at z = 11.5, between the heights 0 and 1 above the open plane
        let f = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let c = Surface::Cone(
            Cone::new(
                f,
                Length::from_mm(1.5),
                scx_num::fmath::atan(-1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        assert!(column_radii(&c, open, [1.0, 0.0], wall, tol).is_none());
        // a column leaning off the normal
        let lean = Frame::new(
            Point3::new(0.0, 0.0, 10.0),
            Vec3::new(0.1, 0.0, 1.0),
            Vec3::Y,
        );
        let c = Surface::Cone(
            Cone::new(lean.unwrap(), Length::from_mm(4.0), 0.1, Sense::Forward).unwrap(),
        );
        assert!(column_radii(&c, open, [0.0, -1.0], wall, tol).is_none());
    }
}
