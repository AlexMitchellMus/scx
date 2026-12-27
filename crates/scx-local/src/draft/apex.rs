// Written for solidcorex. Apache-2.0.
//! At the limiting draft of a round-ended prism the far cap meets each cone
//! in a point. There is no intersection curve to trace. Identify the vertices
//! on that rim before writing the new rulings. The remaining straight sides
//! of the cap bound a smaller polygon, coincide along a ridge, or disappear.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::{Drafted, Pull};
use crate::error::{LocalDefect, LocalError};

/// Each closing arc keeps one endpoint at the pole. A ridge keeps one edge.
pub(super) struct Closing {
    cap: FaceId,
    hole: Option<usize>,
    arcs: BTreeSet<EdgeId>,
    tips: BTreeMap<VertexId, (VertexId, Point3)>,
    ridge: Option<(EdgeId, EdgeId, bool)>,
    lines: BTreeSet<EdgeId>,
}

/// Only a whole loop of a plane cap, opposite the fixed rim. Every corner
/// must belong to a closing arc, so no unrelated plane intersection moves.
pub(super) fn closing(body: &Brep, with: &[(FaceId, Surface)], d: &Pull) -> Option<Closing> {
    if !with.iter().any(|(_, s)| matches!(s, Surface::Cone(_)))
        || d.dir.cross(d.normal).length() > 1e-12
    {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let height = |p: Point3| (p - d.origin).dot(d.dir);
    let mut cap = None;
    let mut arcs = BTreeSet::new();
    let mut tips = BTreeMap::new();
    let mut lines = BTreeSet::new();
    let mut top = Vec::new();
    let mut base = None;
    let selected: BTreeSet<_> = with.iter().map(|w| w.0).collect();
    for (id, surface) in with {
        let wall = body.face(*id)?;
        if wall.loops().len() != 1 {
            return None;
        }
        let pole = match (wall.surface(), surface) {
            (Surface::Cylinder(_), Surface::Cone(c)) => Some(c.pole().point),
            (Surface::Plane(_), Surface::Plane(_)) => None,
            _ => return None,
        };
        let mut tip = None;
        let mut has_base = false;
        let mut has_top = false;
        for u in wall.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                return None;
            };
            let a = e.start().point();
            let b = e.end().point();
            let [lo, hi] = [a, b].map(|p| height(p).abs() <= zone);
            if lo != hi {
                if !matches!(curve, Curve::Line(_))
                    || (a - b).cross(d.dir).length() > zone
                    || !e.fins().all(|f| selected.contains(&f.face))
                {
                    return None;
                }
                lines.insert(e.id());
                continue;
            }
            let other = e.fins().find(|f| f.face != *id)?.face;
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            if p.frame().z().as_vec().cross(d.dir).length() > 1e-12 {
                return None;
            }
            if lo {
                if !matches!(
                    (curve, pole),
                    (Curve::Circle(_), Some(_)) | (Curve::Line(_), None)
                ) {
                    return None;
                }
                if base.replace(other).is_some_and(|old| old != other) {
                    return None;
                }
                has_base = true;
                continue;
            }
            if cap.replace(other).is_some_and(|old| old != other) {
                return None;
            }
            has_top = true;
            match (curve, pole) {
                (Curve::Circle(c), Some(point)) => {
                    // A distinct rim, however small, still belongs to replacement.
                    let round = 64.0 * f64::EPSILON * c.radius().mm().max(height(a).abs());
                    if (c.frame().origin() - point).length() > round.min(zone) {
                        return None;
                    }
                    let v = *tip.get_or_insert_with(|| e.start().id());
                    for end in e.ends() {
                        if tips
                            .insert(end, (v, point))
                            .is_some_and(|(old, _)| old != v)
                        {
                            return None;
                        }
                    }
                    arcs.insert(e.id());
                }
                (Curve::Line(_), None) => {
                    top.push(e.id());
                    lines.insert(e.id());
                }
                _ => return None,
            }
        }
        if !has_base || !has_top {
            return None;
        }
    }
    let cap = cap?;
    let face = body.face(cap)?;
    let ring = face
        .loops()
        .find(|l| l.uses().any(|u| arcs.contains(&u.edge().id())))?;
    if ring.uses().len() != arcs.len() + top.len()
        || !ring.uses().all(|u| tips.contains_key(&u.start().id()))
        || (ring.index() == 0 && (face.loops().len() != 1 || body.faces().len() != with.len() + 2))
        || (ring.index() != 0 && (with.len() != 1 || !top.is_empty()))
    {
        return None;
    }
    for (id, surface) in with {
        if let Surface::Plane(p) = surface {
            for u in body.face(*id)?.uses() {
                let point = tips
                    .get(&u.start().id())
                    .map_or_else(|| u.start().point(), |v| v.1);
                if (point - p.frame().origin()).dot(*p.frame().z()).abs() > zone {
                    return None;
                }
            }
        }
    }
    let ends = |e| {
        let [a, b] = body.edge(e)?.ends();
        Some([tips.get(&a)?.0, tips.get(&b)?.0])
    };
    // Every straight side must retain a positive length and direction.
    // The ruled strip then cannot turn inside out before the limiting cap.
    for &e in &top {
        let edge = body.edge(e)?;
        let [a, b] = ends(e)?;
        let old = edge.end().point() - edge.start().point();
        let new = tips.get(&b)?.1 - tips.get(&a)?.1;
        if old.dot(new) <= zone * old.length() || old.cross(new).length() > zone * old.length() {
            return None;
        }
    }
    let ridge = match top.as_slice() {
        [one, two] => {
            let [a, b] = ends(*one)?;
            let other = ends(*two)?;
            if a == b || (other != [a, b] && other != [b, a]) {
                return None;
            }
            lines.remove(two);
            Some((*one, *two, other == [b, a]))
        }
        [_] => return None,
        _ => None,
    };
    Some(Closing {
        cap,
        hole: (ring.index() != 0).then_some(ring.index()),
        arcs,
        tips,
        ridge,
        lines,
    })
}

fn defect() -> LocalError {
    LocalDefect::Boundary.into()
}

impl Closing {
    pub(super) fn build(
        self,
        body: &Brep,
        with: &[(FaceId, Surface)],
        cx: &mut Cx<'_>,
    ) -> Result<Done<Drafted>, LocalError> {
        let mut draft = body.edit();
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
        for (&v, &(keep, p)) in &self.tips {
            if v == keep {
                draft.vertex_mut(v).ok_or_else(defect)?.point = p;
            }
        }
        for &e in &self.lines {
            let edge = body.edge(e).ok_or_else(defect)?;
            let [(a, p), (b, q)] = [edge.start(), edge.end()].map(|v| {
                self.tips
                    .get(&v.id())
                    .copied()
                    .unwrap_or_else(|| (v.id(), v.point()))
            });
            let geom = draft.edge_mut(e).ok_or_else(defect)?;
            geom.ends = [a, b];
            geom.shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p)?),
                interval: unit,
            };
        }
        let mut dropped = self.arcs.clone();
        let cap = body.face(self.cap).ok_or_else(defect)?;
        for (id, surface) in with
            .iter()
            .map(|(f, s)| (*f, s))
            .chain([(self.cap, cap.surface())])
        {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            if id == self.cap
                && let Some(index) = self.hole
            {
                // All other loops keep their pcurves, even a non-analytic outer trim.
                draft
                    .edit_face(id, |f| {
                        f.loops.remove(index);
                    })
                    .ok_or_else(defect)?;
                continue;
            }
            let mut rings = Vec::new();
            for ring in body.face(id).ok_or_else(defect)?.loops() {
                let mut uses = Vec::new();
                let mut collapsed = false;
                for u in ring.uses() {
                    let e = u.edge().id();
                    if self.arcs.contains(&e) {
                        if id != self.cap && !collapsed {
                            let tip = self.tips.get(&u.start().id()).ok_or_else(defect)?.0;
                            let geom = draft.edge_mut(e).ok_or_else(defect)?;
                            geom.shape = EdgeShape::Collapsed;
                            geom.ends = [tip, tip];
                            dropped.remove(&e);
                            uses.push((e, Sense::Forward));
                            collapsed = true;
                        }
                        continue;
                    }
                    if let Some((one, two, reverse)) = self.ridge {
                        if id == self.cap {
                            continue;
                        }
                        if e == two {
                            uses.push((
                                one,
                                if reverse {
                                    u.sense().reversed()
                                } else {
                                    u.sense()
                                },
                            ));
                            continue;
                        }
                    }
                    uses.push((e, u.sense()));
                }
                if !uses.is_empty() {
                    rings.push(uses);
                }
            }
            if rings.is_empty() {
                draft.remove_face(id).ok_or_else(defect)?;
            } else {
                let loops = draft
                    .exact_loops(surface, &rings, cx.doc)
                    .map_err(LocalDefect::Pcurves)?;
                draft
                    .edit_face(id, |f| {
                        f.surface = surface.clone();
                        f.loops = loops;
                    })
                    .ok_or_else(defect)?;
            }
        }
        if let Some((_, two, _)) = self.ridge {
            dropped.insert(two);
        }
        for e in dropped {
            draft.remove_edge(e).ok_or_else(defect)?;
        }
        for (v, (keep, _)) in self.tips {
            if v != keep {
                draft.remove_vertex(v).ok_or_else(defect)?;
            }
        }
        let (made, changes) = draft
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        Ok(Done::new(made, changes, Report::empty(0)))
    }
}
