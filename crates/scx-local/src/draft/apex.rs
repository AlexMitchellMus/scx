// Written for solidcorex. Apache-2.0.
//! At the limiting draft of a round-ended prism the far cap meets each cone
//! in a point. There is no intersection curve to trace. Identify the vertices
//! on that rim before writing the new rulings. The remaining straight sides
//! of the cap bound a smaller polygon, coincide along a ridge, or disappear.
//!
//! The route is chosen from the body and the draft before anything is built. The cones close
//! at the cap where their poles stand on it to rounding. Where they do not, but the rim left
//! on the cap is no wider than the resolution, or the poles are no further than the
//! resolution short of the cap, the asked angle and the closing one cannot be told apart: the
//! walls take the closing angle, and the sliver between is recorded and named by a
//! [`WarningKind::FeatureRemoved`] warning on each cone.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Removal, Removed, Report, Warning, WarningKind};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::{Drafted, Move, Pull, made_each, stated_each};
use crate::error::{LocalDefect, LocalError};

/// The draft that closes `body`'s cap, or `None` where none does: the one asked, or the one
/// within the resolution of it (module docs).
pub(super) fn closing(
    body: &Brep,
    with: &[(FaceId, Surface)],
    moves: &[(FaceId, Move)],
    d: &Pull,
) -> Result<Option<Closing>, LocalError> {
    let zone = body.resolution().zone().mm();
    let Some(rims) = rims(body, with, d) else {
        return Ok(None);
    };
    // The rim left at the cap, negative past the pole, and how far the pole is before it.
    let left = rims.radius - fmath::tan(d.angle.abs()) * rims.height;
    let before = rims.height - rims.radius / fmath::tan(d.angle.abs());
    if left.abs() <= rims.round {
        return Ok(arranged(body, with, d, &rims).map(|shape| Closing {
            shape,
            with: with.to_vec(),
            moves: moves.to_vec(),
            angle: d.angle,
            sliver: None,
        }));
    }
    // A wider top is the ordinary replacement's to build.
    if 2.0 * left > zone || before > zone {
        return Ok(None);
    }
    let angle = fmath::atan2(rims.radius, rims.height).copysign(d.angle);
    let near = Pull { angle, ..*d };
    let faces: Vec<FaceId> = with.iter().map(|w| w.0).collect();
    let (stated, not) = stated_each(body, &faces, &near)?;
    if !not.is_empty() {
        return Ok(None);
    }
    let (with, moves, _, _) = made_each(body, stated, &near, &BTreeMap::new())?;
    Ok(arranged(body, &with, &near, &rims).map(|shape| Closing {
        shape,
        with,
        moves,
        angle,
        sliver: Some(rims.sliver(left.abs())),
    }))
}

/// The rims of the walls asked, read before any new surface is placed.
struct Rims {
    /// The closing arcs' radius, and the cap's height over the neutral plane.
    radius: f64,
    height: f64,
    /// What rounding leaves of a coordinate here, mm.
    round: f64,
    /// The length of the fixed rim, an upper bound.
    base: Ivl,
}

impl Rims {
    /// The film between the walls as asked and as closed: nowhere thicker than `left`, since
    /// both turn about the fixed rim, and no section of either is longer round than that rim.
    fn sliver(&self, left: f64) -> Removed {
        let [r, h] = [self.radius, self.height].map(Ivl::from);
        let area = (self.base * (r * r + h * h).sqrt()).hi;
        Removed {
            how: Removal::Collapsed,
            area,
            bound: (Ivl::from(area) * Ivl::from(left)).hi,
            owed: None,
        }
    }
}

/// `None` where the walls' arcs away from the fixed rim are not of one radius at one height.
fn rims(body: &Brep, with: &[(FaceId, Surface)], d: &Pull) -> Option<Rims> {
    let zone = body.resolution().zone().mm();
    let far = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let mut top: Option<(f64, f64)> = None;
    let mut size = far(d.origin);
    let mut base = Ivl::from(0.0);
    let mut low = 0.0_f64;
    for (id, surface) in with {
        let round = matches!(surface, Surface::Cone(_));
        for u in body.face(*id)?.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let h = [e.start(), e.end()].map(|v| (v.point() - d.origin).dot(d.dir).abs());
            size = size.max(far(e.start().point()));
            if h[0] <= zone && h[1] <= zone {
                low = low.max(h[0]).max(h[1]);
                base = base
                    + match curve {
                        Curve::Circle(c) => {
                            let turn = (Ivl::from(interval.max()) - Ivl::from(interval.min()))
                                / Ivl::from(c.domain().period()?);
                            // the double is below the number
                            let tau = Ivl::new(TAU, TAU.next_up());
                            turn * tau * Ivl::from(c.radius().mm())
                        }
                        _ => Ivl::from((e.end().point() - e.start().point()).length()),
                    };
                continue;
            }
            if let (Curve::Circle(c), true) = (curve, round) {
                let r = c.radius().mm();
                size = size.max(r);
                match top {
                    None => top = Some((r, h[0])),
                    Some((r0, h0)) if (r - r0).abs() <= zone && (h[0] - h0).abs() <= zone => {}
                    Some(_) => return None,
                }
            }
        }
    }
    let (radius, height) = top?;
    let round = (64.0 * f64::EPSILON * size.max(height)).min(zone);
    // The fixed rim keeps its curves, so it has to be the walls' line on the neutral plane.
    (low <= round).then_some(Rims {
        radius,
        height,
        round,
        base,
    })
}

/// Walls that meet at their cap, on the surfaces they take.
pub(super) struct Closing {
    shape: Shape,
    pub(super) with: Vec<(FaceId, Surface)>,
    pub(super) moves: Vec<(FaceId, Move)>,
    pub(super) angle: f64,
    sliver: Option<Removed>,
}

/// Each closing arc keeps one endpoint at the pole. A ridge keeps one edge.
struct Shape {
    cap: FaceId,
    hole: Option<usize>,
    arcs: BTreeSet<EdgeId>,
    tips: BTreeMap<VertexId, (VertexId, Point3)>,
    ridge: Option<(EdgeId, EdgeId, bool)>,
    lines: BTreeSet<EdgeId>,
}

/// Only a whole loop of a plane cap, opposite the fixed rim. Every corner
/// must belong to a closing arc, so no unrelated plane intersection moves.
/// What the walls sweep over on the way is the caller's to look for.
fn arranged(body: &Brep, with: &[(FaceId, Surface)], d: &Pull, rims: &Rims) -> Option<Shape> {
    if !with.iter().any(|(_, s)| matches!(s, Surface::Cone(_)))
        || d.dir.cross(d.normal).length() > 1e-12
    {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let height = |p: Point3| (p - d.origin).dot(d.dir);
    // A radius off by the rounding moves the pole by that over the slope.
    let slope = fmath::tan(d.angle.abs()).min(1.0);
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
                    if (c.frame().origin() - point).length() > 2.0 * rims.round / slope {
                        return None;
                    }
                    // Arcs that share an end close at one pole, whichever walls they are on.
                    let [a, b] = e.ends().map(|v| *tips.entry(v).or_insert((v, point)));
                    for tip in tips.values_mut().filter(|t| t.0 == b.0) {
                        *tip = a;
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
        || (ring.index() == 0 && face.loops().len() != 1)
        || (ring.index() != 0 && !top.is_empty())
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
    Some(Shape {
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
    /// The cap a closed hole's tip stands on, inside it.
    pub(super) fn met(&self) -> Option<FaceId> {
        self.shape.hole.map(|_| self.shape.cap)
    }

    pub(super) fn build(&self, body: &Brep, cx: &mut Cx<'_>) -> Result<Done<Drafted>, LocalError> {
        let mut draft = body.edit();
        let warnings = self.sliver.map_or_else(Vec::new, |sliver| {
            draft.note_removed(sliver);
            let closed = |s: &Surface| matches!(s, Surface::Cone(_));
            let how = sliver.how;
            self.with
                .iter()
                .filter(|w| closed(&w.1))
                .map(|w| Warning {
                    entity: Entity::Face(w.0),
                    kind: WarningKind::FeatureRemoved { how },
                })
                .collect()
        });
        self.shape.write(body, &self.with, &mut draft, cx)?;
        let (made, changes) = draft
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        Ok(Done::new(
            made,
            changes,
            Report::new(warnings, Vec::new(), Vec::new(), 0),
        ))
    }
}

impl Shape {
    fn write(
        &self,
        body: &Brep,
        with: &[(FaceId, Surface)],
        draft: &mut Draft,
        cx: &Cx<'_>,
    ) -> Result<(), LocalError> {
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
        for e in dropped {
            draft.remove_edge(e).ok_or_else(defect)?;
        }
        // Two sides are the one ridge, and the ends of an arc the one tip: merged, not removed,
        // so whatever names either finds it.
        if let Some((one, two, _)) = self.ridge {
            draft.merge_edge(two, one).ok_or_else(defect)?;
        }
        for (&v, &(keep, _)) in &self.tips {
            if v != keep {
                draft.merge_vertex(v, keep).ok_or_else(defect)?;
            }
        }
        Ok(())
    }
}
