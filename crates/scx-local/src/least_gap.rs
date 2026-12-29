// Written for solidcorex. Apache-2.0.
//! The least gap that stays between two places of one body (D190, row PF11531).
//!
//! A gap exactly the resolution wide stays, and drawn in doubles it is a rounding over or under it. The
//! convention for placed coordinates is [`least_apart_along`]: what is short by no more than the rounding of
//! the body's own places counts as at the resolution. How large those places are is read once a body,
//! when a gap first asks it.

use scx_brep::{Brep, Face, VertexId};
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Vec3;
use scx_planar::{PlanarError, Segment, bounds_region};

use crate::error::LocalError;
use crate::loops::plane_frame;
use crate::runs_on::Meter;

/// How many slots of the vertex table are read between two looks at the stop.
const BLOCK: usize = 64;

/// The largest `|x|`, `|y|` and `|z|` of `body`'s vertices. The table is walked slot by slot, the empty ones
/// of deleted vertices too, a unit each, paid for a [`BLOCK`] at a time before it is read.
///
/// # Errors
///
/// The meter's.
pub(crate) fn largest_places(body: &Brep, meter: &mut Meter<'_>) -> Result<[f64; 3], LocalError> {
    let mut at = [0.0_f64; 3];
    let slots = body.vertex_slots();
    for from in (0..slots).step_by(BLOCK) {
        let block = from..slots.min(from + BLOCK);
        meter.spend(block.len())?;
        for slot in block {
            let id = u32::try_from(slot).ok().map(VertexId::from_raw);
            let Some(v) = id.and_then(|id| body.vertex(id)) else {
                continue;
            };
            for (a, c) in at.iter_mut().zip(v.point().to_array()) {
                *a = a.max(c.abs());
            }
        }
    }
    Ok(at)
}

/// Reads whether the loops of one body's plane faces bound a region, with the gaps that stay in it.
#[derive(Debug)]
pub struct LeastGap<'b> {
    body: &'b Brep,
    places: Option<[f64; 3]>,
    asked: u64,
}

impl<'b> LeastGap<'b> {
    /// Nothing of `body` is read yet.
    #[must_use]
    pub const fn new(body: &'b Brep) -> Self {
        Self {
            body,
            places: None,
            asked: 0,
        }
    }

    /// Whether `outer` and `holes`, loops of `face` in its plane's own coordinates, bound a region
    /// ([`bounds_region`]). Where one corner is near another loop's side, the least gap that stays is
    /// the resolution less the rounding of the body's places along it ([`least_apart_along`]), and the
    /// resolution itself where that is not told. The body's vertices are read for the first such corner of
    /// any of its faces, a unit a slot, and not again.
    ///
    /// # Errors
    ///
    /// The meter's: the stop, or its budget's exhaustion. What is wrong with the loops is the answer.
    pub fn bounds(
        &mut self,
        face: Face<'_>,
        (outer, holes): (Vec<Segment>, Vec<Vec<Segment>>),
        meter: &mut Meter<'_>,
    ) -> Result<Result<(), PlanarError>, LocalError> {
        let res = self.body.resolution();
        let frame = plane_frame(face);
        let read = bounds_region(outer, holes, res, |n: Vec2| {
            let Some(frame) = frame else {
                return Ok(res.zone());
            };
            let way = frame.x().as_vec() * n.x + frame.y().as_vec() * n.y;
            self.along(way, meter).map_err(Unread::Halted)
        });
        match read {
            Ok(()) => Ok(Ok(())),
            Err(Unread::Loops(e)) => Ok(Err(e)),
            Err(Unread::Halted(e)) => Err(e),
        }
    }

    /// How often a corner was so near another loop's side that the least gap was asked for.
    #[must_use]
    pub(crate) const fn asked(&self) -> u64 {
        self.asked
    }

    fn along(&mut self, way: Vec3, meter: &mut Meter<'_>) -> Result<Length, LocalError> {
        self.asked += 1;
        let at = match self.places {
            Some(at) => at,
            None => *self.places.insert(largest_places(self.body, meter)?),
        };
        let res = self.body.resolution();
        Ok(least_apart_along(res, way, at).unwrap_or_else(|| res.zone()))
    }
}

/// Why the loops were not found to bound a region.
enum Unread {
    Loops(PlanarError),
    Halted(LocalError),
}

impl From<PlanarError> for Unread {
    fn from(e: PlanarError) -> Self {
        Self::Loops(e)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Document, Draft, EdgeGeom, EdgeShape, EdgeUse, EntityKind, FaceRecord, LoopRecord,
        RegionId, ShellRecord, UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::{Plane, Surface};

    use super::*;
    use crate::replace::{keeps_a_least_gap, loops_hold};

    /// A flat face `z` up, bounded by the polygons `loops`.
    fn add(d: &mut Draft, z: f64, loops: &[Vec<[f64; 2]>]) {
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut records = Vec::new();
        for corners in loops {
            let at: Vec<Point3> = corners.iter().map(|c| Point3::new(c[0], c[1], z)).collect();
            let ids: Vec<_> = (at.iter())
                .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
                .collect();
            let mut uses = Vec::new();
            for i in 0..at.len() {
                let j = (i + 1) % at.len();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::through(at[i], at[j]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [ids[i], ids[j]])).unwrap();
                let flat = |p: Point3| Point2::new(p.x, p.y);
                let image = UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::through(flat(at[i]), flat(at[j])).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                uses.push(EdgeUse::new(e, Sense::Forward, image));
            }
            records.push(LoopRecord::new(uses));
        }
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        d.add_face(FaceRecord::new(plane, [shell, shell], records))
            .unwrap();
    }

    /// `n` squares, each with a hole whose corner stands `gap` off a side, and last a triangle that
    /// reaches out to `far`, which is the body's last vertex.
    fn sheets(n: u32, gap: f64, far: f64) -> Brep {
        let mut d = Draft::new();
        for i in 0..n {
            let square = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
            let hole = vec![[20.0 - gap, 10.0], [12.0, 5.0], [12.0, 15.0]];
            add(&mut d, f64::from(i), &[square, hole]);
        }
        add(&mut d, -1.0, &[vec![[0.0, far], [0.0, 0.0], [far, 0.0]]]);
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    /// Whether every face of `body` holds, and the work charged.
    fn held(body: &Brep, grant: u64, stop: &Stop) -> (Result<(), LocalError>, u64) {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let faces = body.faces().map(Face::id).collect();
        let read = loops_hold(body, body, &faces, &mut cx);
        (read, scratch.charged())
    }

    /// The vertices are read once for all the faces that ask, a unit each.
    #[test]
    fn the_places_are_read_once_a_body() {
        for n in [1, 4, 8, 16] {
            let body = sheets(n, 1e-5, 1.0);
            let all = body.vertices().count() as u64;
            assert_eq!(all, u64::from(n) * 7 + 3);
            assert_eq!(held(&body, u64::MAX, &Stop::new()), (Ok(()), all));
        }
        // No corner is near: nothing is read.
        let clear = sheets(4, 1e-3, 1.0);
        assert_eq!(held(&clear, u64::MAX, &Stop::new()), (Ok(()), 0));
    }

    /// A gap short by less than the last vertex's rounding stays, and without that vertex does not.
    #[test]
    fn the_last_vertex_counts() {
        let short = 1e-5 - 3e-8;
        let near = held(&sheets(2, short, 1.0), u64::MAX, &Stop::new()).0;
        assert_eq!(near.unwrap_err().kind(), ErrorKind::Refused);
        let far = sheets(2, short, 1e7);
        let last = far.vertices().last().unwrap().point();
        assert_eq!(last.x, 1e7);
        assert_eq!(held(&far, u64::MAX, &Stop::new()).0, Ok(()));
    }

    /// A body says of its faces whether one holds only by the least gap; a short grant and a stop are no word.
    #[test]
    fn a_face_that_holds_by_the_least_gap_is_told() {
        let asked = |body: &Brep, grant: u64, stop: &Stop| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(grant);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let faces = body.faces().map(Face::id).collect();
            let kept = keeps_a_least_gap(body, &faces, &mut cx);
            (kept, scratch.unreported())
        };
        let near = sheets(2, 1e-5, 1.0);
        let (kept, work) = asked(&near, u64::MAX, &Stop::new());
        assert_eq!(kept, Ok(true));
        let clear = asked(&sheets(2, 1e-3, 1.0), u64::MAX, &Stop::new());
        assert_eq!(clear.0, Ok(false));
        // One that does not hold keeps nothing.
        let short = asked(&sheets(2, 0.99e-5, 1.0), u64::MAX, &Stop::new());
        assert_eq!(short.0, Ok(false));
        for grant in 0..work {
            let (read, _) = asked(&near, grant, &Stop::new());
            assert_eq!(read.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(asked(&near, u64::MAX, &stop).0, Err(LocalError::Stopped));
    }

    /// The empty slots of deleted vertices are paid for too, and a grant or a stop ends the walk in them.
    #[test]
    fn the_empty_slots_are_paid_for_and_polled() {
        let dense = sheets(1, 1e-5, 1.0);
        let mut d = dense.edit();
        let empty = 1000;
        d.skip(EntityKind::Vertex, empty).unwrap();
        add(&mut d, -2.0, &[vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1e7]]]);
        let body = d.finish_unoriented(&Document::default()).unwrap().0;
        let slots = body.vertex_slots() as u64;
        assert_eq!(slots, 10 + u64::from(empty) + 3);
        let walk = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let read = largest_places(&body, &mut Meter::new(&mut budget, stop));
            (read, budget.used())
        };
        // The last vertex, past the empty slots, counts.
        assert_eq!(walk(slots, &Stop::new()), (Ok([20.0, 1e7, 2.0]), slots));
        assert_eq!(held(&body, u64::MAX, &Stop::new()), (Ok(()), slots));
        for grant in [64, 500, slots - 1] {
            let (read, _) = walk(grant, &Stop::new());
            assert_eq!(read.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(walk(slots, &stop), (Err(LocalError::Stopped), 0));
    }

    /// A grant one unit short and a stop end the reading as what they are, never as a gap.
    #[test]
    fn a_short_grant_and_a_stop_end_it() {
        let body = sheets(2, 1e-5, 1.0);
        let all = body.vertices().count() as u64;
        assert_eq!(held(&body, all, &Stop::new()), (Ok(()), all));
        let (short, _) = held(&body, all - 1, &Stop::new());
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
        let stop = Stop::new();
        stop.set();
        let (stopped, work) = held(&body, u64::MAX, &stop);
        assert_eq!(stopped, Err(LocalError::Stopped));
        assert_eq!(work, 0);
    }
}
