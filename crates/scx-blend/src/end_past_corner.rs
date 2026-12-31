// Written for solidcorex. Apache-2.0.
//! A curved end face that comes to a corner of three blended edges (#3241).
//!
//! A blend that starts at the foot of a boss ends on the boss's wall, and what is behind the wall stays.
//! Where the edge goes on past a joint before the wall is out of the blend, the next piece ends on it too
//! ([`crate::crease`]). With a third blended edge at that joint the blends are made one after another,
//! none of them knows of the wall at the other end of the one before, and the next piece took what
//! lies behind it as well, without a word.
//!
//! So the finished body is asked ([`checked`]). A point that lies in the next piece's section at the joint
//! and behind the wall stays; if it is gone, the blend is refused. The points are at the corners and
//! along the sides of that section, and from there along the edge as far as the third blend is wide.
//! One that is there says nothing of the others: this finds a piece left whole, and proves no body right.
//!
//! Read between straight edges of plane faces, for a wall that is a cylinder, a cone or a ball and
//! bulges out of the part, and for a blend of one size: a round that ends on the wall carried on
//! ([`SurfaceExtension::Follow`]), or a chamfer. A hollow wall is not read.

use scx_bodyq::{BodyqError, PointClass};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::{extension_at, into_face};
use crate::crease_end::EndSolid;
use crate::fill_past_rim::{self, analytic_of};
use crate::insert::{Blended, spend};
use crate::on_edge::{faces_of, outward_at};
use crate::overflow::RollWhy;
use crate::plan::Overflow;
use crate::runout::leaving;
use crate::{BlendAsk, BlendOptions, InsertError, Size, SurfaceExtension};

/// How deep behind the wall a point is to be, in resolutions, so that rounding moves it over no boundary.
const DEEP: f64 = 4.0;

/// The halvings of a line of the section towards the corner it starts at.
const HALVINGS: i32 = 14;

/// The steps along the edge, and how many of them are a section's width.
const STEPS: u32 = 64;
const A_WIDTH: f64 = 16.0;

/// How far past the blends the third edge is looked at, in their height along it.
const CLEAR: f64 = 1.1;

/// `made`, refused where one of its blends took what lies behind a curved end face at a corner of three
/// blended edges (module docs).
// perf: a blend with no such corner pays one unit for each asked edge
pub(crate) fn checked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    mut made: Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let look = Look {
        body,
        asks,
        opts,
        tol: body.resolution().approx().mm(),
        proofs: cx.settings.proofs,
    };
    let found = look.taken(&made.done.body, &mut budget, cx.stop);
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    if let Some((vertex, face)) = found? {
        return Err(InsertError::Unrolled {
            // the blends were made in turns, and no plan of them all has a chain to name
            overflow: Box::new(Overflow::End {
                chain: 0,
                vertex,
                face,
                met: None,
            }),
            why: RollWhy::Crowded { vertex },
        });
    }
    made.done.report.work += work;
    Ok(made)
}

/// The request, and the body it is of.
struct Look<'a> {
    body: &'a Brep,
    asks: &'a [BlendAsk],
    opts: &'a BlendOptions,
    tol: f64,
    proofs: Proofs,
}

/// A wall that ends a blend: its face, and the solid it bounds.
struct Wall {
    face: FaceId,
    solid: EndSolid,
}

/// A blended edge at a joint, seen from it.
struct Arm {
    /// The unit direction away from the joint, and the edge's length.
    along: Vec3,
    long: f64,
    /// The unit directions into the face it shares with the other piece and into its own.
    into: [Vec3; 2],
    /// How far the blend reaches along each.
    feet: [f64; 2],
}

/// The section two pieces of a blend share at a joint.
struct Joint {
    /// The joint, the foot on the face both have, and the one on the edge between their other faces.
    corners: [Point3; 3],
    /// The direction and length of the next piece's edge.
    next: (Vec3, f64),
    /// From a point of the section to one past both blends, along the third edge.
    past: Vec3,
}

impl Look<'_> {
    /// The corner and the wall behind which something is gone from `out`.
    fn taken(
        &self,
        out: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(VertexId, FaceId)>, InsertError> {
        for ask in self.asks {
            for &e in &ask.edges {
                spend(budget, stop)?;
                let Some(edge) = self.body.edge(e) else {
                    continue;
                };
                for (from, to) in [
                    (edge.start().id(), edge.end().id()),
                    (edge.end().id(), edge.start().id()),
                ] {
                    if self.asked_beside(e, from).next().is_some() || !self.leads_on(e, to) {
                        continue;
                    }
                    for wall in self.walls((e, ask), from, budget, stop)? {
                        if let Some(v) = self.followed(out, (e, to), &wall, budget, stop)? {
                            return Ok(Some((v, wall.face)));
                        }
                    }
                }
            }
        }
        Ok(None)
    }

    fn ask_of(&self, e: EdgeId) -> Option<&BlendAsk> {
        self.asks.iter().find(|a| a.edges.contains(&e))
    }

    /// The other asked edges at `v`.
    fn asked_beside(&self, e: EdgeId, v: VertexId) -> impl Iterator<Item = EdgeId> + '_ {
        self.body
            .vertex(v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
            .map(scx_brep::Edge::id)
            .filter(move |&x| x != e && self.ask_of(x).is_some())
    }

    /// Whether the asked edges from `v` on come to a corner of three: read before any wall is.
    fn leads_on(&self, mut e: EdgeId, mut v: VertexId) -> bool {
        for _ in 0..self.asks.iter().map(|a| a.edges.len()).sum() {
            let mut beside = self.asked_beside(e, v);
            let Some(next) = beside.next() else {
                return false;
            };
            if beside.next().is_some() {
                return true;
            }
            let Some(w) = self.far_end(next, v) else {
                return false;
            };
            (e, v) = (next, w);
        }
        false
    }

    fn far_end(&self, e: EdgeId, v: VertexId) -> Option<VertexId> {
        let x = self.body.edge(e)?;
        let (a, b) = (x.start().id(), x.end().id());
        match (a == v, b == v) {
            (true, false) => Some(b),
            (false, true) => Some(a),
            _ => None,
        }
    }

    /// The curved faces that end the blend of `e` at `v` and bulge out of the part there.
    fn walls(
        &self,
        (e, ask): (EdgeId, &BlendAsk),
        v: VertexId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Wall>, InsertError> {
        let mut out = Vec::new();
        let follows = matches!(ask.section, Section::Chord)
            || extension_at(
                self.opts.surface_extension,
                &self.opts.edge_extensions,
                e,
                v,
            ) == Some(SurfaceExtension::Follow);
        let (Some(at), Some(d)) = (self.body.vertex(v), leaving(self.body, e, v)) else {
            return Ok(out);
        };
        if !follows {
            return Ok(out);
        }
        let own = faces_of(self.body, e);
        let mut met: Vec<FaceId> = at
            .edges()
            .flat_map(|x| faces_of(self.body, x.id()))
            .filter(|f| !own.contains(f))
            .collect();
        met.sort_unstable();
        met.dedup();
        for face in met {
            let Some(s) = analytic_of(self.body, face, budget, stop).map_err(halted)? else {
                continue;
            };
            let Some(solid) = EndSolid::of(&s) else {
                continue;
            };
            let Some(n) = outward_at(self.body, face, at.point(), budget, stop)? else {
                continue;
            };
            // out of the solid the edge runs away from the wall, and the wall is that solid's own
            let step = self.tol.sqrt();
            let bulges = solid.off(at.point() + n * step).is_some_and(|o| o > 0.0);
            if bulges && d.dot(n) > 0.0 {
                out.push(Wall { face, solid });
            }
        }
        Ok(out)
    }

    /// The corner of three blended edges `wall` comes to from the joint `v` of `e` on, if something
    /// behind it is gone from `out` there.
    fn followed(
        &self,
        out: &Brep,
        (mut e, mut v): (EdgeId, VertexId),
        wall: &Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<VertexId>, InsertError> {
        for _ in 0..self.asks.iter().map(|a| a.edges.len()).sum() {
            spend(budget, stop)?;
            let Some(back) = leaving(self.body, e, v) else {
                return Ok(None);
            };
            let beside: Vec<EdgeId> = self.asked_beside(e, v).collect();
            // the piece that goes on: the wall runs along the third edge, and ends nothing of it
            let next = beside
                .iter()
                .filter_map(|&x| leaving(self.body, x, v).map(|d| (x, -d.dot(back))))
                .filter(|&(_, on)| on > 0.0)
                .max_by(|a, b| a.1.total_cmp(&b.1));
            let Some((next, _)) = next else {
                return Ok(None);
            };
            let Some(joint) = self.joint(e, next, v) else {
                return Ok(None);
            };
            let behind = joint.behind(&wall.solid, DEEP * self.tol);
            if behind.is_empty() {
                return Ok(None);
            }
            if beside.len() > 1 {
                for p in behind {
                    if self.gone(out, p, &joint, wall, budget, stop)? {
                        return Ok(Some(v));
                    }
                }
                return Ok(None);
            }
            let Some(w) = self.far_end(next, v) else {
                return Ok(None);
            };
            (e, v) = (next, w);
        }
        Ok(None)
    }

    /// The section `e` and `next` share at `v`. `None` where it is not read: an edge that is not
    /// straight, a face that is not plane, a size that is not one, or more than one more edge.
    fn joint(&self, e: EdgeId, next: EdgeId, v: VertexId) -> Option<Joint> {
        let (ours, theirs) = (faces_of(self.body, e), faces_of(self.body, next));
        let mut both = ours.iter().copied().filter(|f| theirs.contains(f));
        let shared = both.next()?;
        if both.next().is_some() {
            return None;
        }
        let vertex = self.body.vertex(v)?;
        let at = vertex.point();
        let (a, b) = (self.arm(e, v, shared)?, self.arm(next, v, shared)?);
        let mut third = vertex
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != e && x != next);
        let up = match (third.next(), third.next()) {
            (None, _) => b.into[1],
            (Some(x), None) => leaving(self.body, x, v)?,
            _ => return None,
        };
        // how far up the third edge each blend reaches
        let reach = |arm: &Arm| {
            let rise = up.dot(arm.into[1]);
            (rise > 0.0).then(|| arm.feet[1] / rise)
        };
        let (ra, rb) = (reach(&a)?, reach(&b)?);
        // the point of the shared face as far from both edges as their blends reach
        let turn = b.along.dot(a.into[0]);
        let lean = if turn.abs() > 1e-9 {
            (a.feet[0] - b.feet[0] * b.into[0].dot(a.into[0])) / turn
        } else {
            0.0
        };
        Some(Joint {
            corners: [
                at,
                at + b.along * lean + b.into[0] * b.feet[0],
                at + up * rb,
            ],
            next: (b.along, b.long),
            past: up * (CLEAR * ra.max(rb)),
        })
    }

    fn arm(&self, e: EdgeId, v: VertexId, shared: FaceId) -> Option<Arm> {
        let edge = self.body.edge(e)?;
        if !matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return None;
        }
        let [f, g] = faces_of(self.body, e).try_into().ok()?;
        let faces = if f == shared { [f, g] } else { [g, f] };
        let plane = |f: FaceId| {
            self.body
                .face(f)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        };
        if !faces.iter().all(|&f| plane(f)) {
            return None;
        }
        let into = [
            into_face(self.body, faces[0], e, v).ok()?,
            into_face(self.body, faces[1], e, v).ok()?,
        ];
        let wedge = fmath::atan2(into[0].cross(into[1]).length(), into[0].dot(into[1]));
        let size = &self.ask_of(e)?.size;
        let feet = match size {
            Size::Radius(r) => [r.mm() / fmath::tan(0.5 * wedge); 2],
            _ => size.setbacks(e, faces, wedge).ok()??,
        };
        Some(Arm {
            along: leaving(self.body, e, v)?,
            long: edge.start().point().distance(edge.end().point()),
            into,
            feet,
        })
    }

    /// Whether `p`, a point of the section at `joint` behind `wall`, or the next one from it along the
    /// edge that the third blend leaves, was in the part and is not in `out`.
    fn gone(
        &self,
        out: &Brep,
        p: Point3,
        joint: &Joint,
        wall: &Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let (along, long) = joint.next;
        let step = joint.width() / A_WIDTH;
        for i in 0..STEPS {
            let s = step * f64::from(i);
            let q = p + along * s;
            if s >= long || !deep(&wall.solid, q, DEEP * self.tol) {
                return Ok(false);
            }
            if self.kept(out, q + joint.past, budget, stop)? == Some(true) {
                return Ok(self.kept(out, q, budget, stop)? == Some(false)
                    && self.kept(self.body, q, budget, stop)? == Some(true));
            }
        }
        Ok(false)
    }

    /// Whether `p` is in the solid of `b` or on its boundary; `None` where that is not told.
    fn kept(
        &self,
        b: &Brep,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, InsertError> {
        match scx_bodyq::classify_witness_under(b, p, self.proofs, budget, stop) {
            Ok(PointClass::In(r)) => Ok(b.region(r).map(scx_brep::Region::is_solid)),
            Ok(PointClass::On(_)) => Ok(Some(true)),
            Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                Err(InsertError::Exhausted(Exhausted { limit }))
            }
            Ok(_) | Err(_) => Ok(None),
        }
    }
}

impl Joint {
    /// The longest side of the section from the joint.
    fn width(&self) -> f64 {
        let [at, a, b] = self.corners;
        at.distance(a).max(at.distance(b))
    }

    /// The points of the section `by` or more behind the wall of `solid`: on each line from a corner to
    /// another one or to the middle, the one farthest both from that corner and from the wall.
    fn behind(&self, solid: &EndSolid, by: f64) -> Vec<Point3> {
        let [a, b, c] = self.corners;
        let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        let mut out = Vec::new();
        for from in self.corners {
            for to in [a, b, c, middle] {
                let way = to - from;
                let best = (0..HALVINGS)
                    .map(|k| fmath::powi(0.5, k))
                    .filter_map(|s| {
                        let p = from + way * s;
                        let in_by = -solid.off(p)?;
                        let room = in_by.min(way.length() * s);
                        (in_by >= by && room >= by).then_some((p, room))
                    })
                    .max_by(|a, b| a.1.total_cmp(&b.1));
                out.extend(best.map(|(p, _)| p));
            }
        }
        out
    }
}

fn deep(solid: &EndSolid, p: Point3, by: f64) -> bool {
    solid.off(p).is_some_and(|o| o <= -by)
}

fn halted(e: fill_past_rim::Halt) -> InsertError {
    match e {
        fill_past_rim::Halt::Exhausted(x) => InsertError::Exhausted(x),
        fill_past_rim::Halt::Stopped => InsertError::Stopped,
    }
}
