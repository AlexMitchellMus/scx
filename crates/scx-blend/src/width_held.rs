// Written for solidcorex. Apache-2.0.
//! Whether a round by its width has that width on the body built (row `PF12367`).
//!
//! The width of a round is the distance between its two feet, the lines where the ball touches the two
//! faces it was asked between ([`crate::Size::ChordWidth`]). At a corner such a round is built as the
//! radius it is ([`crate::by_radius`]), and a face narrower than the ball's foot stands back takes that
//! foot away: the ball comes to rest on the face's far edge, or a wall beside it cuts the round off. The
//! body is then the one of that radius, and nowhere on it do two feet stand the width asked apart.
//!
//! So the faces made are asked, in lengths ([`Reader::foot`]). An edge of a round is a foot where it lies
//! at the place the ball touches a support, square to the edge within the resolution, and the ball's two
//! feet there stand the width asked apart within it. That holds for a wall that stands at the foot or
//! nearer to it than the resolution too: the round has its width there. An edge that is no foot must be an
//! end of the round: on the face of another round or corner that meets its run at a corner, or on a face
//! at the ends of the run that is not one of the two rounded between. Anything else cuts it short, along
//! all of it or a part.
//!
//! Each edge is read at five places ([`READ_AT`]), its ends among them. A line on a cylinder and a circle
//! about a torus's axis stand off the foot alike all along, so there it is no sample; a round that is a
//! net is told by those five, under Prove as under Sample.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Use, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Support};
use scx_surface::{Definition, Surface, SurfaceError};

use crate::chain::rolls_on;
use crate::insert::InsertError;
use crate::{BlendAsk, Blended, MadeBlend};

#[cfg(test)]
mod tests;

/// Where along an edge the round is read, as shares of its interval.
const READ_AT: [f64; 5] = [0.0, 0.23, 0.52, 0.81, 1.0];

/// The units of one station of a ball solved.
const STATION: u64 = 16;

/// The first of `widths`, the edges of `body` asked by a width in `asks` with that width, mm, whose round
/// in `made` has it not.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: on a round by a width at a corner only: at five places of each edge round it the ball's centre
// and its two feet, and the faces and fins at the ends of the edges asked
pub(crate) fn lost(
    body: &Brep,
    (asks, widths): (&[BlendAsk], &BTreeMap<EdgeId, f64>),
    made: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    let mut reader = Reader { body, budget, stop };
    let runs = Runs::new(widths, &mut reader)?;
    // the edge of each round; a corner's own faces have none
    let mut blends: BTreeMap<FaceId, Option<EdgeId>> = BTreeMap::new();
    for m in &made.made {
        reader.pay(1)?;
        blends.insert(m.face, Some(m.edge));
    }
    for c in &made.corners {
        reader.pay(1 + c.faces.len())?;
        blends.extend(c.faces.iter().map(|&f| (f, None)));
    }
    // the width of an ask, for a piece an earlier step of the blend cut, which has an id of its own
    let mut whole: Vec<Option<f64>> = Vec::with_capacity(asks.len());
    for ask in asks {
        reader.pay(1 + ask.edges.len())?;
        whole.push(ask.edges.iter().find_map(|e| widths.get(e)).copied());
    }
    let now = made.done.changes.faces.kept_index(|n| reader.pay(n))?;
    for m in &made.made {
        reader.pay(1)?;
        let given = body.edge(m.edge);
        let asked = widths.get(&m.edge).copied();
        let piece = || whole.get(m.ask).copied().flatten();
        let Some(width) = asked.or_else(|| given.is_none().then(piece).flatten()) else {
            continue;
        };
        let blend = match &m.blend {
            MadeBlend::Rolled(b) => b,
            // the ball touches one face and an edge
            MadeBlend::OnEdge(_) => return Ok(Some(m.edge)),
            // the largest that fits: its feet are the lines where it meets the next
            MadeBlend::Filled { .. } => continue,
        };
        let Some(face) = made.done.body.face(m.face) else {
            continue;
        };
        // the faces it may end on, as they are now
        let mut ends = BTreeSet::new();
        for f in runs.faces_of(m.edge) {
            reader.pay(1)?;
            for f in now.of(f) {
                reader.pay(1)?;
                ends.insert(f);
            }
        }
        // and not the two it is rounded between
        for fin in given.into_iter().flat_map(scx_brep::Edge::fins) {
            reader.pay(1)?;
            for f in now.of(fin.face) {
                reader.pay(1)?;
                ends.remove(&f);
            }
        }
        let zone = made.done.body.resolution().zone().mm();
        let mut feet = [false; 2];
        for u in face.uses() {
            reader.pay(1)?;
            let at = reader.foot((face, blend), u, width, zone)?;
            if let Some(foot) = at.and_then(|i| feet.get_mut(i)) {
                *foot = true;
                continue;
            }
            for fin in u.edge().fins() {
                reader.pay(1)?;
                let f = fin.face;
                if f == m.face || ends.contains(&f) {
                    continue;
                }
                let meets = match blends.get(&f) {
                    None => false,
                    Some(None) => true,
                    Some(&Some(e)) => runs.meets(m.edge, e, body),
                };
                if !meets {
                    return Ok(Some(m.edge));
                }
            }
        }
        if feet != [true; 2] {
            return Ok(Some(m.edge));
        }
    }
    Ok(None)
}

/// What the faces are read with.
struct Reader<'a> {
    body: &'a Brep,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Reader<'_> {
    /// Takes `n` units, before what they pay for, and asks the stop.
    fn pay(&mut self, n: usize) -> Result<(), InsertError> {
        self.stop.check().map_err(|_| InsertError::Stopped)?;
        Ok(self.budget.charge(n as u64)?)
    }

    /// Which support's foot of the round `blend` on `face` the edge of `u` is, all along it: at each place
    /// it lies within `zone` of where the ball there touches that support, and the ball's two feet are
    /// `width` apart within `zone`. `None` for neither.
    fn foot(
        &mut self,
        (face, blend): (Face<'_>, &Blend),
        u: Use<'_>,
        width: f64,
        zone: f64,
    ) -> Result<Option<usize>, InsertError> {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(None);
        };
        let mut is = [true; 2];
        for share in READ_AT {
            let t = interval.min() + share * (interval.max() - interval.min());
            let p = curve.point(t);
            let Some(feet) = self.feet((face.surface(), blend), u, t, p)? else {
                return Ok(None);
            };
            let [a, b] = feet;
            let off = (a.distance(b) - width).abs();
            if off > zone || off.is_nan() {
                return Ok(None);
            }
            for (is, foot) in is.iter_mut().zip(feet) {
                *is &= foot.distance(p) <= zone;
            }
            if is == [false; 2] {
                return Ok(None);
            }
        }
        Ok(is.iter().position(|&i| i))
    }

    /// The feet of the ball whose section passes `p`, the place `t` of `u`, on the round `s` of `blend`.
    /// A net's is the ball of its definition there; of a cylinder, a torus or a sphere the ball stands its
    /// radius off along the normal, and touches a support where that is nearest to its centre.
    fn feet(
        &mut self,
        (s, blend): (&Surface, &Blend),
        u: Use<'_>,
        t: f64,
        p: Point3,
    ) -> Result<Option<[Point3; 2]>, InsertError> {
        let uv = u.uv_at(t);
        if let Surface::Procedural(net) = s {
            let Definition::Blend(net) = net.definition() else {
                return Ok(None);
            };
            self.budget.charge(STATION)?;
            self.stop.check().map_err(|_| InsertError::Stopped)?;
            let along = if net.flip()[0] { -uv.x } else { uv.x };
            let base = net.base().blend();
            let rails = base.supports().each_ref().map(|s| s.rail().point(along));
            let ball = base.station_from(along, rails).ok();
            return Ok(ball.map(|b| b.feet().map(|f| net.place().apply(f))));
        }
        let r = match s {
            Surface::Cylinder(c) => c.radius().mm(),
            Surface::Torus(c) => c.minor().mm(),
            Surface::Sphere(c) => c.radius().mm(),
            _ => return Ok(None),
        };
        self.pay(1)?;
        let Some(n) = s.normal(uv, [Approach::Above; 2]).map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        // the side the ball is on: there its centre stands its radius off both supports
        let mut best: Option<(f64, [Point3; 2])> = None;
        for c in [p + n * r, p - n * r] {
            let mut feet = [c; 2];
            let mut off = 0.0_f64;
            for (foot, support) in feet.iter_mut().zip(blend.supports()) {
                let Some(at) = self.nearest(support, c)? else {
                    return Ok(None);
                };
                *foot = at;
                off = off.max((at.distance(c) - r).abs());
            }
            if best.is_none_or(|(least, _)| off < least) {
                best = Some((off, feet));
            }
        }
        Ok(best.map(|(_, feet)| feet))
    }

    /// The point of `support` nearest to `c`.
    fn nearest(&mut self, support: &Support, c: Point3) -> Result<Option<Point3>, InsertError> {
        self.pay(1)?;
        let s = support.surface();
        match s.invert(c, None, None, self.budget, self.stop) {
            Ok(found) => Ok(Some(s.point(found.foot().at))),
            Err(SurfaceError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
            Err(SurfaceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }
}

/// What stands at the ends of a run of edges asked by a width.
#[derive(Default)]
struct Run {
    faces: BTreeSet<FaceId>,
    vertices: BTreeSet<VertexId>,
}

/// The run of each edge asked by a width: it and those it runs on into.
struct Runs(BTreeMap<EdgeId, Run>);

impl Runs {
    fn new(widths: &BTreeMap<EdgeId, f64>, reader: &mut Reader<'_>) -> Result<Self, InsertError> {
        let body = reader.body;
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for &e in widths.keys() {
            reader.pay(1)?;
            for v in ends(body, e) {
                at.entry(v).or_default().push(e);
            }
        }
        let mut faces: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
        for &v in at.keys() {
            reader.pay(1)?;
            let found = faces.entry(v).or_default();
            for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                reader.pay(1 + e.fins().len())?;
                found.extend(e.fins().map(|f| f.face));
            }
        }
        let mut out = BTreeMap::new();
        for &first in widths.keys() {
            let mut seen = BTreeSet::from([first]);
            let mut open = vec![first];
            let mut run = Run::default();
            while let Some(e) = open.pop() {
                reader.pay(1)?;
                for v in ends(body, e) {
                    reader.pay(1)?;
                    if !run.vertices.insert(v) {
                        continue;
                    }
                    if let Some(near) = faces.get(&v) {
                        reader.pay(near.len())?;
                        run.faces.extend(near);
                    }
                    for &next in at.get(&v).into_iter().flatten() {
                        reader.pay(1)?;
                        if !seen.contains(&next)
                            && rolls_on(body, e, next, v, None).unwrap_or(false)
                        {
                            seen.insert(next);
                            open.push(next);
                        }
                    }
                }
            }
            out.insert(first, run);
        }
        Ok(Self(out))
    }

    /// The faces at the ends of the run of `e`; of every run for an edge that is a piece of one.
    fn faces_of(&self, e: EdgeId) -> impl Iterator<Item = FaceId> + '_ {
        let own = self.0.get(&e);
        let all = own.is_none().then(|| self.0.values());
        let runs = own.into_iter().chain(all.into_iter().flatten());
        runs.flat_map(|r| r.faces.iter().copied())
    }

    /// Whether the round of `other` meets the run of `e` at an end of both, or is of that run; a piece of
    /// an edge, on either side, is taken to.
    fn meets(&self, e: EdgeId, other: EdgeId, body: &Brep) -> bool {
        let Some(run) = self.0.get(&e).filter(|_| body.edge(other).is_some()) else {
            return true;
        };
        e == other || ends(body, other).iter().any(|v| run.vertices.contains(v))
    }
}

/// The ends of `e`.
fn ends(body: &Brep, e: EdgeId) -> BTreeSet<VertexId> {
    let edge = body.edge(e).into_iter();
    edge.flat_map(scx_brep::Edge::ends).collect()
}
