// Written for solidcorex. Apache-2.0.
//! One straight full round across smooth splits of its walls.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    Contacts, Corner, Flat, Full, FullAsk, FullError, Named, STRAY, across, extent, one_solid,
    outlines, pay,
};
use crate::full_exact::Plan;
use crate::full_trace::{Failure, one_section};
use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with, radius_supported};

/// A split changes the trims, not the planes. Restrict this construction to
/// one straight strip with square sides. The end cuts must preserve the
/// section. In particular neither a wedge nor a ring is built here.
///
/// Square, opposite and on one plane hold within [`STRAY`] of the resolution over the
/// strip and its walls, as the numbers of a turned part are rounded. The section then
/// settles the ball: no station of a trace is asked, as one can fall on an opening of a
/// wall, which does not count against the contact.
pub(super) fn read(
    body: &Brep,
    ask: &FullAsk,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Full, Option<Walls>), FullError> {
    let stop = cx.stop;
    let &[middle] = ask.middle.as_slice() else {
        return Err(unsupported);
    };
    let zone = body.resolution().zone().mm();
    let stray = STRAY * zone;
    let mut rims = rims_of(body, middle, budget, stop)?;
    let top = Flat::read(body, middle)?;
    let from = corner_of(body, middle).ok_or(FullError::NotSolid { face: middle })?;
    let mut long = far(body, middle, |p| (p - from).length());
    let mut walls = Vec::new();
    for group in &ask.sides {
        // The first face named may be below the split, without a rim of its own.
        let &first = group
            .iter()
            .find(|f| rims.contains_key(f))
            .or_else(|| group.first())
            .ok_or(FullError::NoFaces)?;
        let wall = Flat::read(body, first)?;
        let on = corner_of(body, first).ok_or(FullError::NotSolid { face: first })?;
        for &face in group {
            outlines(body, face, budget, stop)?;
            long = long.max(far(body, face, |p| (p - from).length()));
            // where it is one plane with the first, every corner of it is on that plane
            if !matches!(
                body.face(face).map(scx_brep::Face::surface),
                Some(Surface::Plane(_))
            ) || far(body, face, |p| (p - on).dot(wall.out).abs()) > stray
            {
                return Err(unsupported);
            }
        }
        walls.push(wall);
    }
    let &[a, b] = walls.as_slice() else {
        return Err(unsupported);
    };
    let square = |w: &Flat| w.out.dot(top.out).abs() * long <= stray;
    if !(square(&a) && square(&b) && (a.out + b.out).length() * long <= stray) {
        return Err(unsupported);
    }
    one_solid(body, [a.face, b.face, middle])?;
    let corner = |body: &Brep,
                  rims: &BTreeMap<FaceId, Vec<EdgeId>>,
                  wall: &Flat,
                  other: &Flat,
                  budget: &mut Budget| {
        let edges = rims.get(&wall.face).cloned().unwrap_or_default();
        Corner::on(body, [&top, wall, other], edges, budget, stop)
    };
    let ca = corner(body, &rims, &a, &b, budget)?;
    let cb = corner(body, &rims, &b, &a, budget)?;
    let width = (ca.at - cb.at).dot(a.out);
    let radius = width.abs() * 0.5;
    if !radius.is_finite() || !radius_supported(radius, zone) {
        return Err(FullError::TooNarrow {
            radius: Length::from_mm(radius),
        });
    }
    let falls = width > 0.0;
    let band = Band {
        at: from,
        down: if falls { -top.out } else { top.out },
        radius,
    };
    let joined = band.join(body, ask, &rims, budget, cx)?;
    // The rim edges keep their ids. Re-index them by the walls they now border.
    let (body, ask) = if let Some(w) = &joined {
        rims = rims_of(&w.body, middle, budget, stop)?;
        (&w.body, &w.ask)
    } else {
        (body, ask)
    };
    let mut edges = [Vec::new(), Vec::new()];
    // Check the whole outline left after joining. A ledge between stations
    // or a missing stretch of the lower panel still limits the depth.
    for ((group, rim), (wall, other)) in ask.sides.iter().zip(&mut edges).zip([(a, b), (b, a)]) {
        for &face in group {
            pay(1, budget, stop)?;
            let panel = Flat::read(body, face)?;
            // a panel turned over bounds the material from its other side
            if panel.out.dot(wall.out) <= 0.0 {
                return Err(unsupported);
            }
            let on = corner(body, &rims, &panel, &other, budget)?;
            let (reaches, _) = on.reach(body, (&top, &panel), falls, radius, budget, stop)?;
            if reaches < radius - zone {
                return Err(FullError::TooShort {
                    face,
                    reaches: Length::from_mm(reaches),
                    needed: Length::from_mm(radius),
                    radius: Length::from_mm(radius),
                });
            }
            rim.extend(on.edges);
        }
        rim.sort_unstable();
    }
    let straight = one_section(body, ask, budget, stop).map_err(|e| match e {
        Failure::Stopped => FullError::Stopped,
        Failure::Exhausted(x) => FullError::Exhausted(x),
        e => FullError::Trace(e),
    })?;
    if !straight {
        return Err(unsupported);
    }
    let radius = Length::from_mm(radius);
    let round = BlendAsk {
        edges: edges.concat(),
        size: Size::Radius(radius),
        section: Section::Circle,
    };
    Ok((
        Full {
            faces: Named {
                sides: [a.face, b.face],
                middle,
            },
            edges,
            plan: Plan {
                rounds: vec![round],
                design: [radius; 2],
                construction: [radius; 2],
            },
            // A single ask cannot compete for its wall with another ask.
            contacts: Contacts::Flat([Vec::new(), Vec::new()]),
        },
        joined,
    ))
}

/// All edges of the middle indexed by the face across, read once per body.
fn rims_of(
    body: &Brep,
    middle: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Vec<EdgeId>>, FullError> {
    let mut rims: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in outlines(body, middle, budget, stop)?.into_iter().flatten() {
        if let Some(wall) = across(&e, middle) {
            rims.entry(wall).or_default().push(e.id());
        }
    }
    for rim in rims.values_mut() {
        rim.sort_unstable();
        rim.dedup();
    }
    Ok(rims)
}

/// A corner of `face`.
fn corner_of(body: &Brep, face: FaceId) -> Option<Point3> {
    let first = body.face(face)?.uses().next()?;
    Some(first.edge().start().point())
}

/// The greatest of `measure` over the corners of `face`.
fn far(body: &Brep, face: FaceId, measure: impl Fn(Point3) -> f64) -> f64 {
    extent(body, face, measure)[1]
}

/// The part of a square wall from the middle face to the ball's line of contact.
struct Band {
    at: Point3,
    down: Vec3,
    radius: f64,
}

/// A working copy with the panels joined across the splits the ball reaches.
/// The picked edges and the middle keep their ids on this copy.
pub(super) struct Walls {
    body: Brep,
    changes: Changes,
    ask: FullAsk,
    /// Where a slant runs on below the contact, put that part back on the wall.
    cuts: Vec<(FaceId, Vec<Cut>)>,
}

impl Band {
    /// Follow shared edges of the named panels only. A gap between two coplanar
    /// faces, however small, supplies no join. Keep the splits between panels
    /// that already have their own rims, and those out of reach of the ball.
    fn join(
        &self,
        body: &Brep,
        ask: &FullAsk,
        rims: &BTreeMap<FaceId, Vec<EdgeId>>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Walls>, FullError> {
        let stop = cx.stop;
        let mut splits = BTreeSet::new();
        let mut restore = Vec::new();
        let limit = self.radius + STRAY * body.resolution().zone().mm();
        for group in &ask.sides {
            let mut named = BTreeSet::new();
            for &id in group {
                pay(1, budget, stop)?;
                if !named.insert(id) {
                    return Err(FullError::Trace(Failure::Face(id)));
                }
            }
            for &id in group.iter().filter(|id| !rims.contains_key(id)) {
                for edge in outlines(body, id, budget, stop)?.into_iter().flatten() {
                    let Some(next) = across(&edge, id) else {
                        continue;
                    };
                    if !named.contains(&next) || splits.contains(&edge.id()) {
                        continue;
                    }
                    let EdgeShape::Curve { curve, interval } = edge.shape() else {
                        continue;
                    };
                    if curve.as_line().is_none() {
                        continue;
                    }
                    let [a, b] =
                        [edge.start(), edge.end()].map(|v| (v.point() - self.at).dot(self.down));
                    if a.min(b) > limit {
                        continue;
                    }
                    splits.insert(edge.id());
                    if a.max(b) > limit {
                        restore.push((id, Cut::over(curve.clone(), *interval)));
                    }
                }
            }
        }
        if splits.is_empty() {
            return Ok(None);
        }

        // Merge whole groups in one pass. The draft only joins identical
        // surfaces with matching sides. No other edge can be taken with them.
        let mut held = BTreeSet::new();
        for edge in body.edges() {
            pay(1, budget, stop)?;
            if !splits.contains(&edge.id()) {
                held.insert(edge.id());
            }
        }
        let whole = body.edges().len();
        pay(whole, budget, stop)?;
        let mut draft = body.edit();
        let made = draft
            .merge_faces(&held, cx.doc)
            .map_err(|_| FullError::NotPlaced)?;
        let gone: BTreeSet<_> = made.faces.into_iter().flat_map(|m| m.removed).collect();
        if let Some(&id) = splits.difference(&gone).next() {
            return Err(FullError::Unread { edge: id });
        }
        // A split may also have divided the edge down the end of the part.
        // Rejoin only those pairs, never a picked edge or a branch.
        let ends: BTreeSet<_> = gone
            .iter()
            .filter_map(|&e| body.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        for v in ends {
            pay(1, budget, stop)?;
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            let mut left = vertex.edges().filter(|e| !gone.contains(&e.id()));
            if let (Some(a), Some(b), None) = (left.next(), left.next(), left.next())
                && ![a, b]
                    .iter()
                    .any(|e| e.fins().any(|f| ask.middle.contains(&f.face)))
            {
                pay(whole, budget, stop)?;
                // At a genuine corner there is no pair on one curve to join.
                match draft.join_edges_at_anew(v, cx.doc) {
                    Ok(_) | Err(scx_brep::Refusal::NotACandidate) => {}
                    Err(_) => return Err(FullError::Unread { edge: a.id() }),
                }
            }
        }
        pay(whole, budget, stop)?;
        let (body, changes) = draft.finish(cx.doc).map_err(|_| FullError::NotPlaced)?;
        let index = changes.faces.kept_index(|n| pay(n, budget, stop))?;
        let sides = ask.sides.each_ref().map(|group| {
            group
                .iter()
                .flat_map(|&f| index.of(f))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect()
        });
        let mut cuts = BTreeMap::<FaceId, Vec<Cut>>::new();
        for (f, cut) in restore {
            let onto = index.of(f).next().ok_or(FullError::NotPlaced)?;
            cuts.entry(onto).or_default().push(cut);
        }
        let ask = FullAsk {
            sides,
            middle: ask.middle.clone(),
        };
        Ok(Some(Walls {
            body,
            changes,
            ask,
            cuts: cuts.into_iter().collect(),
        }))
    }
}

impl Walls {
    /// Build once on the same walls whose outer edges passed the reach check.
    /// Keep the history relative to the original panels.
    pub(super) fn blend(
        self,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, InsertError> {
        crate::split_back::restore(self.changes, &self.cuts, true, &mut cx.budget(), cx, |cx| {
            blend_with(&self.body, asks, opts, cx)
        })
    }
}
