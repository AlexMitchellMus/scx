// Written for solidcorex. Apache-2.0.
//! A body's nets read as the surfaces they are for one edit, and put back after it (issue #1252).
//!
//! What a flat face passes or lands on is read off planes, and the space it sweeps is made of them. A
//! body may hold those planes as nets, and may have to keep them: geometry promotion is off
//! ([`Cx::promotes`]), or the net has more points than a Boolean writes as a plane. The edit is then
//! made on the body with its nets read ([`NetsRead::of`]), and each face that came from a net goes back
//! on that net where the edit left it, moved as its plane was ([`NetsRead::back`]).
//!
//! **Which nets.** What a Boolean reads ([`with_analytics`]), and every other net proved to be a plane
//! ([`with_flat_nets`]). With promotion on the first kind stays read, as a Boolean's result would have
//! it, and only the second goes back.
//!
//! **A new face** goes on the net whose surface it is on, where there is one: a wall of the body run on past
//! what it bounded. One on a surface of its own (a side of the space a face sweeps) was no net, and stays.
//!
//! **What does not go back.** A face whose curved surface the edit changed, and one whose net cannot be
//! continued as far as the face now goes, or is not proved to hold its edges. No body is given then:
//! the edit is refused by its caller.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{BooleanError, with_analytics, with_flat_nets, with_nets};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Face, FaceId};
use scx_num::budget::Budget;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::atan2;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Plane, Surface, same_surface};

use crate::error::LocalError;
use crate::runs_on::Meter;

/// A body with its nets read, and the nets to put back.
#[derive(Debug)]
pub struct NetsRead {
    /// The body read, every id kept.
    pub body: Brep,
    /// The net of each face that has to have it back.
    own: BTreeMap<FaceId, Surface>,
}

fn failed(e: BooleanError) -> LocalError {
    match e {
        BooleanError::Cancelled => LocalError::Stopped,
        e => LocalError::Boolean(e),
    }
}

const fn on_net(f: Face<'_>) -> bool {
    matches!(f.surface(), Surface::Nurbs(_))
}

/// The control points of `s`, a net: what reading, moving or copying it costs.
fn points(s: &Surface) -> usize {
    match s {
        Surface::Nurbs(net) => net.points().points().len(),
        _ => 0,
    }
}

impl NetsRead {
    /// `body` with its nets read as the surfaces they are proved to be over their whole domains;
    /// `None` where it has none.
    ///
    /// # Errors
    ///
    /// [`LocalError::Boolean`] where the reading fails, [`LocalError::Stopped`].
    // perf: a unit a face and one a point of each net a Boolean leaves, and a certificate for each flat one.
    pub fn of(body: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Option<Self>, LocalError> {
        let (doc, proofs, stop) = (cx.doc, cx.settings.proofs, cx.stop);
        let promoted = with_analytics(body, doc, proofs, budget, stop).map_err(failed)?;
        let at = promoted.as_ref().unwrap_or(body);
        let tol = doc.resolution().approx().mm();
        let mut meter = Meter::new(budget, stop);
        let mut flat = BTreeSet::new();
        for f in at.faces() {
            meter.spend(1 + points(f.surface()))?;
            if crate::loops::flat_net(f.surface(), tol).is_some() {
                flat.insert(f.id());
            }
        }
        let flats = if flat.is_empty() {
            None
        } else {
            with_flat_nets(at, &flat, doc, proofs, budget, stop).map_err(failed)?
        };
        // The nets that are to stay nets, by the body that still has them.
        let nets = if cx.promotes() { at } else { body };
        let read = match (&flats, &promoted) {
            (Some(b), _) | (None, Some(b)) => b.clone(),
            (None, None) => return Ok(None),
        };
        let own = nets
            .faces()
            .filter(|f| on_net(*f) && read.face(f.id()).is_some_and(|g| !on_net(g)))
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        Ok(Some(Self { body: read, own }))
    }

    /// `done`, the edit of [`NetsRead::body`], with every face that came from a net to be kept on that
    /// net again; `None` where one does not go back (module docs). Every id of `done` stands.
    ///
    /// # Errors
    ///
    /// As [`NetsRead::of`].
    // perf: each such face's loops written again.
    pub fn back<K>(
        &self,
        mut done: Done<K>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Done<K>>, LocalError> {
        let mut meter = Meter::new(budget, cx.stop);
        let goes = done.changes.faces.kept_index(|n| meter.spend(n))?;
        // The face that each face of the result has its net from.
        let mut from: BTreeMap<FaceId, FaceId> = BTreeMap::new();
        for &f in self.own.keys() {
            for g in goes.of(f) {
                meter.spend(1)?;
                if done.body.face(g).is_none_or(on_net) {
                    continue;
                }
                // Where faces became one, its own net counts first, then the one in the first place.
                from.entry(g)
                    .and_modify(|e| {
                        if *e != g && (f == g || self.place(f) < self.place(*e)) {
                            *e = f;
                        }
                    })
                    .or_insert(f);
            }
        }
        let mut nets: BTreeMap<FaceId, Surface> = BTreeMap::new();
        for (g, f) in from {
            let (Some(net), Some(was), Some(now)) =
                (self.own.get(&f), self.body.face(f), done.body.face(g))
            else {
                continue;
            };
            meter.spend(points(net))?;
            let Some(net) = carried(net, was.surface(), now) else {
                return Ok(None);
            };
            nets.insert(g, net);
        }
        // A wall that runs on past what it bounded is a new face, on the plane of a net that may be gone.
        let flat = |f: Face<'_>| matches!(f.surface(), Surface::Plane(_));
        let mut kept: BTreeSet<FaceId> = BTreeSet::new();
        for f in self.body.faces() {
            meter.spend(1)?;
            if flat(f) && !self.own.contains_key(&f.id()) {
                kept.extend(goes.of(f.id()));
            }
        }
        for now in done.body.faces() {
            meter.spend(1)?;
            if flat(now)
                && !kept.contains(&now.id())
                && !nets.contains_key(&now.id())
                && let Some(net) = self.under(now, &mut meter)?
            {
                nets.insert(now.id(), net);
            }
        }
        if nets.is_empty() {
            return Ok(Some(done));
        }
        let (doc, proofs) = (cx.doc, cx.settings.proofs);
        let nets = nets.into_iter().collect();
        let made = with_nets(&done.body, nets, doc, proofs, budget, cx.stop).map_err(failed)?;
        Ok(made.map(|body| {
            done.body = body;
            done
        }))
    }

    /// Where the face `f` lies, to choose between faces by: no id tells them apart.
    fn place(&self, f: FaceId) -> Place {
        let over = self.body.face(f).and_then(Face::bounding_box);
        Place(over.map(|b| [b.min(), b.max()].map(Point3::to_array)))
    }

    /// The net of the face nearest the face `now`, of those read as the surface it is on, its side `now`'s;
    /// of two as near, the one in the first place.
    fn under(&self, now: Face<'_>, meter: &mut Meter<'_>) -> Result<Option<Surface>, LocalError> {
        let Some(at) = now.bounding_box() else {
            return Ok(None);
        };
        let mut near: Option<(f64, Place, FaceId)> = None;
        for &f in self.own.keys() {
            meter.spend(1)?;
            let Some((was, over)) = self.body.face(f).and_then(|w| Some((w, w.bounding_box()?)))
            else {
                continue;
            };
            let far = over.min_distance(&at);
            let first = near.as_ref().is_none_or(|(d, place, _)| {
                far < *d || (far.total_cmp(d).is_eq() && self.place(f) < *place)
            });
            if first && one_surface(was.surface(), now.surface(), &at.union(over)) {
                near = Some((far, self.place(f), f));
            }
        }
        let Some((net, was)) =
            near.and_then(|(_, _, f)| Some((self.own.get(&f)?, self.body.face(f)?)))
        else {
            return Ok(None);
        };
        meter.spend(points(net))?;
        Ok(carried(net, was.surface(), now))
    }
}

/// The corners of a face's box, in the order of their coordinates.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
struct Place(Option<[[f64; 3]; 2]>);

/// Whether `a` and `b` are one surface over the box `over`: two copies of it apart by their records' rounding
/// alone, as a Boolean merges a face onto a net (`scx-boolean`'s `net_over`).
fn one_surface(a: &Surface, b: &Surface, over: &Extent3d) -> bool {
    let far = [over.min(), over.max()].map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()));
    let rounding = Length::from_mm(192.0 * f64::EPSILON * far[0].max(far[1]));
    Resolution::new(rounding).is_some_and(|res| same_surface(a, b, over, res))
}

/// `net`, read as `was`, where `now` is: itself on the same surface, and moved and turned with its
/// plane, its side `now`'s. `None` for a curved surface that changed.
fn carried(net: &Surface, was: &Surface, now: Face<'_>) -> Option<Surface> {
    let (net, opposed) = if let (Surface::Plane(p), Surface::Plane(q)) = (was, now.surface()) {
        let to = onto(p, q, now)?;
        let out = to.apply_vec(p.frame().z().as_vec());
        let moved = net.transformed(&to).ok()?.0;
        (moved, out.dot(q.frame().z().as_vec()) < 0.0)
    } else {
        let over = now.bounding_box()?;
        let opposed = match (was, now.surface()) {
            (Surface::Cylinder(a), Surface::Cylinder(b)) => a.sense() != b.sense(),
            (Surface::Cone(a), Surface::Cone(b)) => a.sense() != b.sense(),
            (Surface::Sphere(a), Surface::Sphere(b)) => a.sense() != b.sense(),
            (Surface::Torus(a), Surface::Torus(b)) => a.sense() != b.sense(),
            (a, b) if a == b => false,
            _ => return None,
        };
        if !one_surface(was, now.surface(), &over) {
            return None;
        }
        (net.clone(), opposed)
    };
    match net {
        Surface::Nurbs(s) if opposed => Some(Surface::Nurbs(Arc::new(s.reversed(ParamAxis::U)))),
        s => Some(s),
    }
}

/// The motion that takes the plane `p` onto `q`, the plane of `now`: along the normal where the two are
/// parallel over the face, else the turn about the line they meet in.
fn onto(p: &Plane, q: &Plane, now: Face<'_>) -> Option<Affine> {
    let (o, m) = (p.frame().origin(), p.frame().z().as_vec());
    let (c, n) = (q.frame().origin(), q.frame().z().as_vec());
    let across = m.cross(n);
    let size = now.bounding_box()?.max_length();
    // Two planes a rounding off parallel are parallel.
    if across.length() * size <= 1e3 * f64::EPSILON * size.max(1.0) {
        return Some(Affine::translation(m * (c - o).dot(m)));
    }
    let axis = across.normalized()?.as_vec();
    let along = axis.cross(m);
    let line = o + along * ((c - o).dot(n) / along.dot(n));
    Affine::rotation(line, axis, atan2(across.length(), m.dot(n))).ok()
}
