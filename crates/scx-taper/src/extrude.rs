// Written for solidcorex. Apache-2.0.
//! The tapered extrusion of a region of lines and arcs (research 78 §5.6, task TA2).
//!
//! The region is in the frame's `x, y` plane at the span's start; a point `(x, y)` of it
//! at height `h` above the start is `origin + x X + y Y + (start + g h) Z`, `g` the span's
//! direction along `Z`. At height `h` every segment has moved to its left by
//! `d = h tan θ` (TA1): a line's wall is the plane through its moving line, its front
//! leaning out by `θ`; an arc's is the cone about the vertical through its centre whose
//! radius at `h` is the arc's moved radius, convex (`Forward`) for a counter-clockwise arc
//! and concave for a clockwise one. A corner rule's inserted pieces are walls too: a
//! tangent line's plane, a round corner's cone with its apex at the corner.
//!
//! Each joint of the moved loops runs up a seam from its corner. Where the joint moves on
//! a line (two lines, or two tangent pieces) the seam is that line; where a line meets a
//! circle, or two circles meet, the seam is the plane section of a cone, from the SSI's
//! analytic sections: the line's wall plane, or for two circles their radical plane
//! (`|x - c1|^2 - rho1^2 = |x - c2|^2 - rho2^2`, linear in `x` and `h` since both radii are
//! linear in `h` with slopes of one magnitude). Its pcurves on the cone are `OnChart`,
//! written by `exact_loops`.
//!
//! The top is the section at the span's end, or, where the first event (TA1) closes the
//! section to a point or a segment at or below the end, that closing: the joints merge at
//! the apex or along the ridge, a wall whose top shrank ends at a vertex (at a cone's apex
//! with a collapsed edge), and there is no end cap.

use core::f64::consts::TAU;
use scx_brep::op::Cx;
use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::{Circle, Curve};
use scx_make::{Defect, Made, Span};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    Corner, Draft, EventKind, Joint, LoopId, PieceCarrier, PlanPiece, Region, Segment, SegmentRef,
    offset_within,
};
use scx_ssi::analytic::{Intersection, section_by_plane};
use scx_surface::{Closed, Cone, Cylinder, Plane, Surface};

use crate::error::{TaperDefect, TaperError, TaperRefusal, TaperUnsupported};
use crate::writer::Writer;

mod general;

/// The taper: the walls' angle from the frame's z axis, radians, positive leaning inward
/// (the region narrows toward the span's end) and negative outward, as the pin signs it;
/// and the rule that fills a corner the moved segments open.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Taper {
    /// The angle, radians: `|angle| < π/2`.
    pub angle: f64,
    /// The corner rule.
    pub corner: Corner,
}

impl Taper {
    /// `angle` radians with `corner`.
    #[must_use]
    pub const fn new(angle: f64, corner: Corner) -> Self {
        Self { angle, corner }
    }
}

/// The faces of a tapered extrusion, by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TaperFaces {
    /// The cap at the span's start, the region itself.
    pub start: FaceId,
    /// The cap at the span's end; `None` when the walls close to an apex or a ridge at or
    /// below it.
    pub end: Option<FaceId>,
    /// The wall of each segment, `[loop][segment]`: loop 0 is the outer loop and loop
    /// `1 + k` hole `k`, each segment at its index as given to [`Region::new`].
    pub walls: Vec<Vec<FaceId>>,
    /// Each wall a corner rule inserted, with the segment whose end it continues (or, for
    /// the tangent piece at an arc's start, the segment it starts).
    pub corners: Vec<(SegmentRef, FaceId)>,
}

/// Extrudes `region`, placed in `frame`'s `x, y` plane at `span.start`, along `frame`'s z
/// axis to `span.end`, every wall leaning by `taper.angle`.
///
/// # Errors
///
/// - Refused: [`TaperRefusal::AngleOutOfRange`] unless `|angle| < π/2`;
///   [`TaperRefusal::Resolution`] for a region built at another resolution than `doc`'s;
///   [`TaperRefusal::Span`] for heights not finite or not more than the resolution apart;
///   [`TaperRefusal::WallsMeet`] where walls meet below the end (within the resolution of
///   it) other than by closing to an apex or a ridge, at the exact height;
///   [`TaperRefusal::CornerParts`] where a corner [`Corner::Extend`] continues parts there;
///   [`TaperRefusal::Folds`] where an ellipse arc's or a cubic's drafted wall folds below
///   the end.
/// - Unsupported: [`TaperUnsupported::GeneralCurve`] for a segment the build cannot place;
///   [`TaperUnsupported::Seam`] where the SSI has no closed form for a seam, or, in a region
///   with ellipse arcs or cubics, at a joint neither smooth nor two lines;
///   [`TaperUnsupported::Undecided`] where such a region's walls are not proved apart.
/// - A [`TaperDefect`] when the body does not finish, or [`TaperError::Full`].
pub fn extrude(
    region: &Region,
    frame: &Frame,
    span: Span,
    taper: Taper,
    cx: &mut Cx<'_>,
) -> Result<Made<TaperFaces>, TaperError> {
    let doc = cx.doc;
    cx.stop.check()?;
    if region.resolution() != doc.resolution() {
        return Err(TaperError::Refused(TaperRefusal::Resolution {
            region: region.resolution(),
            document: doc.resolution(),
        }));
    }
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(TaperError::Refused(TaperRefusal::Span {
            start,
            end,
            floor,
        }));
    }
    let draft = Draft::new(taper.angle)
        .map_err(|_| TaperError::Refused(TaperRefusal::AngleOutOfRange { angle: taper.angle }))?;
    let place = Place::of(frame, start, if end > start { 1.0 } else { -1.0 });
    let tol = floor.mm();
    if core::iter::once(region.outer())
        .chain(region.holes())
        .any(|l| l.segments().iter().any(Segment::is_general))
    {
        let mut b = Build {
            w: Writer::new(doc)?,
            place,
            slope: draft.slope(),
            h_top: apart,
            tol,
            res: doc.resolution(),
        };
        let faces = general::solid(&mut b, region, taper.corner)?;
        return Ok(Made {
            body: b.w.finish()?,
            faces,
        });
    }
    // Only events up to the span (and its resolution) matter: the search stops there.
    let off = offset_within(region, draft, taper.corner, apart + tol);
    let (h_top, closing) = match off.first_event() {
        Some(e) if apart >= e.height - tol => match e.kind {
            EventKind::Apex { point } => (e.height, Some(Closing::Apex(point))),
            EventKind::Ridge { from, to } => (e.height, Some(Closing::Ridge(from, to))),
            EventKind::WallsMeet { at, between } => {
                return Err(TaperError::Refused(TaperRefusal::WallsMeet {
                    at: Length::from_mm(e.height),
                    point: place.at(at, e.height),
                    between,
                }));
            }
            EventKind::Apart { at, between } => {
                return Err(TaperError::Refused(TaperRefusal::CornerParts {
                    at: Length::from_mm(e.height),
                    point: place.at(at, e.height),
                    between,
                }));
            }
            _ => return Err(TaperError::Defect(TaperDefect::Plan)),
        },
        _ => (apart, None),
    };
    let plan = off.plan();
    let tops = off
        .joints_at(h_top)
        .map_err(|_| TaperError::Defect(TaperDefect::Plan))?;
    let rings: Vec<RingIn<'_>> = plan
        .iter()
        .zip(&tops)
        .map(|(r, t)| RingIn {
            in_loop: r.in_loop,
            pieces: &r.pieces,
            tops: t,
        })
        .collect();
    if rings.len() != plan.len()
        || rings
            .iter()
            .any(|r| r.tops.len() != r.pieces.iter().filter(|p| p.end.is_some()).count())
    {
        return Err(TaperError::Defect(TaperDefect::Plan));
    }
    let mut b = Build {
        w: Writer::new(doc)?,
        place,
        slope: draft.slope(),
        h_top,
        tol,
        res: doc.resolution(),
    };
    let faces = b.solid(region, &rings, closing)?;
    Ok(Made {
        body: b.w.finish()?,
        faces,
    })
}

#[derive(Debug, Clone, Copy)]
enum Closing {
    Apex(Point2),
    Ridge(Point2, Point2),
}

struct RingIn<'a> {
    in_loop: LoopId,
    pieces: &'a [PlanPiece],
    tops: &'a [Point2],
}

/// Where a point of the region at a height lands in space.
struct Place {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    start: f64,
    g: f64,
}

impl Place {
    fn of(frame: &Frame, start: f64, g: f64) -> Self {
        Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z(),
            start,
            g,
        }
    }

    /// `(p, h)`: `h` above the start along the span.
    fn at(&self, p: Point2, h: f64) -> Point3 {
        self.origin + (self.x * p.x + self.y * p.y + self.z * (self.start + self.g * h))
    }

    fn dir(&self, x: f64, y: f64) -> Vec3 {
        self.x * x + self.y * y
    }

    /// The span's direction.
    fn up(&self) -> Vec3 {
        self.z * self.g
    }
}

struct Build<'d> {
    w: Writer<'d>,
    place: Place,
    slope: f64,
    h_top: f64,
    tol: f64,
    res: Resolution,
}

/// One piece's surface, with what the seams need of it.
#[derive(Clone)]
enum Wall {
    Plane(Plane),
    Cone(Cone),
    Cylinder(Cylinder),
}

impl Wall {
    fn surface(&self) -> Surface {
        match self {
            Self::Plane(p) => Surface::Plane(*p),
            Self::Cone(c) => Surface::Cone(*c),
            Self::Cylinder(c) => Surface::Cylinder(*c),
        }
    }
}

impl Build<'_> {
    fn solid(
        &mut self,
        region: &Region,
        rings: &[RingIn<'_>],
        closing: Option<Closing>,
    ) -> Result<TaperFaces, TaperError> {
        let tops = self.top_vertices(rings, closing)?;
        let mut base_at: BTreeMap<(u64, u64), VertexId> = BTreeMap::new();
        let mut walls: Vec<Vec<Option<FaceId>>> = core::iter::once(region.outer())
            .chain(region.holes())
            .map(|l| vec![None; l.segments().len()])
            .collect();
        let mut corners = Vec::new();
        let mut bottoms = Vec::with_capacity(rings.len());
        let mut top_loops = Vec::with_capacity(rings.len());
        for (ring, top) in rings.iter().zip(&tops) {
            let (bottom, upper) = self.ring(ring, top, &mut base_at, &mut walls, &mut corners)?;
            bottoms.push(bottom);
            top_loops.push(upper);
        }
        let (start, end) = self.caps(bottoms, top_loops, closing.is_some())?;
        let walls = walls
            .into_iter()
            .map(|l| l.into_iter().collect::<Option<Vec<FaceId>>>())
            .collect::<Option<Vec<_>>>()
            .ok_or(TaperError::Defect(TaperDefect::Plan))?;
        Ok(TaperFaces {
            start,
            end,
            walls,
            corners,
        })
    }

    /// The start cap on the rims at the start, and the end cap on the rims at the top
    /// unless the walls `closed` below it, each rim use running along its ring.
    fn caps(
        &mut self,
        bottoms: Vec<Vec<(EdgeId, Sense)>>,
        top_loops: Vec<Vec<(EdgeId, Sense)>>,
        closed: bool,
    ) -> Result<(FaceId, Option<FaceId>), TaperError> {
        let flip = |l: &Vec<(EdgeId, Sense)>| -> Vec<(EdgeId, Sense)> {
            l.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
        };
        let ascending = self.place.g > 0.0;
        // The start cap faces away from the end; the end cap toward beyond it.
        let start_loops: Vec<Vec<(EdgeId, Sense)>> = if ascending {
            bottoms.iter().map(flip).collect()
        } else {
            bottoms
        };
        let start = self.w.face(self.cap(0.0, -1.0)?, &start_loops)?;
        let end = if closed {
            None
        } else {
            let loops: Vec<Vec<(EdgeId, Sense)>> = if ascending {
                top_loops
            } else {
                top_loops.iter().map(flip).collect()
            };
            Some(self.w.face(self.cap(self.h_top, 1.0)?, &loops)?)
        };
        Ok((start, end))
    }

    /// The plane of a cap at height `h`, its normal along the span (`side` 1) or against.
    fn cap(&self, h: f64, side: f64) -> Result<Surface, TaperError> {
        let frame = Frame::new(
            self.place.at(Point2::new(0.0, 0.0), h),
            self.place.up() * side,
            self.place.x,
        )
        .ok_or(Defect::PlaneFrame)?;
        Ok(Surface::Plane(Plane::new(frame)))
    }

    /// Each ring's top vertex per joint (one for a whole circle's ring): one per joint
    /// below a closing; at a closing, the apex, or the ridge's ends and any joint between
    /// them, the joints within the resolution of one another merged.
    fn top_vertices(
        &mut self,
        rings: &[RingIn<'_>],
        closing: Option<Closing>,
    ) -> Result<Vec<Vec<VertexId>>, TaperError> {
        let h = self.h_top;
        let mut out = Vec::with_capacity(rings.len());
        match closing {
            None => {
                for r in rings {
                    let mut ids = Vec::with_capacity(r.tops.len().max(1));
                    if let [p] = r.pieces
                        && p.end.is_none()
                    {
                        let (c, rho) = moved_circle(p, self.slope * h)?;
                        ids.push(
                            self.w
                                .vertex(self.place.at(Point2::new(c.x + rho, c.y), h))?,
                        );
                    }
                    for &q in r.tops {
                        ids.push(self.w.vertex(self.place.at(q, h))?);
                    }
                    out.push(ids);
                }
            }
            Some(Closing::Apex(a)) => {
                let v = self.w.vertex(self.place.at(a, h))?;
                for r in rings {
                    out.push(vec![v; r.tops.len().max(1)]);
                }
            }
            Some(Closing::Ridge(from, to)) => {
                let (dx, dy) = (to.x - from.x, to.y - from.y);
                let len = fmath::hypot(dx, dy);
                let (ux, uy) = (dx / len, dy / len);
                let vf = self.w.vertex(self.place.at(from, h))?;
                let vt = self.w.vertex(self.place.at(to, h))?;
                // Joints strictly inside the ridge, merged where within the resolution.
                let mut inner: Vec<(f64, usize, usize)> = Vec::new();
                for (i, r) in rings.iter().enumerate() {
                    for (j, q) in r.tops.iter().enumerate() {
                        let s = (q.x - from.x) * ux + (q.y - from.y) * uy;
                        if s > self.tol && s < len - self.tol {
                            inner.push((s, i, j));
                        }
                    }
                }
                inner.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut at: BTreeMap<(usize, usize), VertexId> = BTreeMap::new();
                let mut k = 0;
                while let Some(&(s0, ..)) = inner.get(k) {
                    let group: Vec<(f64, usize, usize)> = inner
                        .iter()
                        .skip(k)
                        .take_while(|e| e.0 - s0 <= self.tol)
                        .copied()
                        .collect();
                    let mean = group.iter().map(|e| e.0).sum::<f64>() / group.len() as f64;
                    let v = self.w.vertex(
                        self.place
                            .at(Point2::new(from.x + ux * mean, from.y + uy * mean), h),
                    )?;
                    for e in &group {
                        at.insert((e.1, e.2), v);
                    }
                    k += group.len();
                }
                for (i, r) in rings.iter().enumerate() {
                    let ids = r
                        .tops
                        .iter()
                        .enumerate()
                        .map(|(j, q)| {
                            at.get(&(i, j)).copied().unwrap_or_else(|| {
                                let s = (q.x - from.x) * ux + (q.y - from.y) * uy;
                                if s <= 0.5 * len { vf } else { vt }
                            })
                        })
                        .collect();
                    out.push(ids);
                }
            }
        }
        Ok(out)
    }

    /// One ring's walls; returns its rim uses at the start and at the top, along the ring.
    fn ring(
        &mut self,
        ring: &RingIn<'_>,
        top: &[VertexId],
        base_at: &mut BTreeMap<(u64, u64), VertexId>,
        walls: &mut [Vec<Option<FaceId>>],
        corners: &mut Vec<(SegmentRef, FaceId)>,
    ) -> Result<RimUses, TaperError> {
        let li = match ring.in_loop {
            LoopId::Outer => 0,
            LoopId::Hole(i) => i + 1,
        };
        let mut record = |src: SegmentRef, inserted: bool, f: FaceId| {
            if inserted {
                corners.push((src, f));
            } else if let Some(slot) = walls.get_mut(li).and_then(|l| l.get_mut(src.segment)) {
                *slot = Some(f);
            }
        };
        if let [p] = ring.pieces
            && p.end.is_none()
        {
            let (f, uses) = self.whole_circle(p, top)?;
            record(p.source, false, f);
            return Ok(uses);
        }
        let m = ring.pieces.len();
        // The base vertex of each joint: its corner, shared by joints that start there.
        let mut base = Vec::with_capacity(m);
        for p in ring.pieces {
            let at = p.end.ok_or(TaperError::Defect(TaperDefect::Plan))?.at;
            let key = (at.x.to_bits(), at.y.to_bits());
            let v = if let Some(&v) = base_at.get(&key) {
                v
            } else {
                let v = self.w.vertex(self.place.at(at, 0.0))?;
                base_at.insert(key, v);
                v
            };
            base.push(v);
        }
        let surfaces = ring
            .pieces
            .iter()
            .map(|p| self.wall(p))
            .collect::<Result<Vec<Wall>, TaperError>>()?;
        // The seam up each joint, as the use from its base to its top.
        let mut seams = Vec::with_capacity(m);
        for j in 0..m {
            let next = (j + 1) % m;
            let (Some(p), Some(q), Some(&b), Some(&t)) = (
                ring.pieces.get(j),
                ring.pieces.get(next),
                base.get(j),
                top.get(j),
            ) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let kind = p.end.map_or(Joint::Lines, |e| e.kind);
            let seam = if kind == Joint::Meet && self.slope != 0.0 {
                let (Some(sa), Some(sb)) = (surfaces.get(j), surfaces.get(next)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                self.conic([p, q], [sa, sb], [b, t])?
            } else {
                self.w.line(b, t)?
            };
            seams.push(seam);
        }
        let mut bottom = Vec::new();
        let mut upper = Vec::new();
        for k in 0..m {
            let prev = (k + m - 1) % m;
            let (Some(p), Some(surface), Some(&b0), Some(&b1), Some(&t0), Some(&t1)) = (
                ring.pieces.get(k),
                surfaces.get(k),
                base.get(prev),
                base.get(k),
                top.get(prev),
                top.get(k),
            ) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let (Some(&(s0, u0)), Some(&(s1, u1))) = (seams.get(prev), seams.get(k)) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let mut uses = Vec::with_capacity(4);
            // Along the base.
            match p.base {
                Some(seg) => {
                    let e = self.rim(&seg, 0.0, [b0, b1], p.source)?;
                    bottom.push(e);
                    uses.push(e);
                }
                None => {
                    if matches!(p.carrier, PieceCarrier::Circle { .. }) {
                        uses.push((self.w.collapsed(b0)?, Sense::Forward));
                    }
                }
            }
            uses.push((s1, u1));
            // Back along the top.
            if t0 == t1 {
                if let PieceCarrier::Circle { .. } = p.carrier {
                    let (_, rho) = moved_circle(p, self.slope * self.h_top)?;
                    if rho.abs() <= self.tol {
                        uses.push((self.w.collapsed(t0)?, Sense::Forward));
                    }
                }
            } else {
                let (Some(&q0), Some(&q1)) = (ring.tops.get(prev), ring.tops.get(k)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                let seg = match p.carrier {
                    PieceCarrier::Circle { centre, sense, .. } => {
                        Segment::arc(centre, q0, q1, sense)
                    }
                    _ => Segment::line(q0, q1),
                };
                let e = self.rim(&seg, self.h_top, [t0, t1], p.source)?;
                upper.push(e);
                uses.push((e.0, e.1.reversed()));
            }
            uses.push((s0, u0.reversed()));
            let f = self.face(surface.surface(), uses)?;
            record(p.source, p.base.is_none(), f);
        }
        Ok((bottom, upper))
    }

    /// A ring that is one whole circle: its cone (or cylinder) from the base circle to the
    /// top circle or to the apex, with one seam up a ruling from the circle's seam point.
    fn whole_circle(
        &mut self,
        p: &PlanPiece,
        top: &[VertexId],
    ) -> Result<(FaceId, RimUses), TaperError> {
        let Some(seg) = p.base else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let &[t] = top else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let b = self.w.vertex(self.place.at(seg.start(), 0.0))?;
        let surface = self.wall(p)?;
        let base = self.rim(&seg, 0.0, [b, b], p.source)?;
        let (seam, up) = self.w.line(b, t)?;
        let (c, rho) = moved_circle(p, self.slope * self.h_top)?;
        let mut uses = vec![base, (seam, up)];
        let mut upper = Vec::new();
        if rho.abs() <= self.tol {
            uses.push((self.w.collapsed(t)?, Sense::Forward));
        } else {
            let sense = match p.carrier {
                PieceCarrier::Circle { sense, .. } => sense,
                _ => Sense::Forward,
            };
            let e = self.rim(
                &Segment::circle(c, rho, sense),
                self.h_top,
                [t, t],
                p.source,
            )?;
            upper.push(e);
            uses.push((e.0, e.1.reversed()));
        }
        uses.push((seam, up.reversed()));
        let f = self.face(surface.surface(), uses)?;
        Ok((f, (vec![base], upper)))
    }

    /// The wall face: `uses` run along the base, up the end's seam, back along the top and
    /// down the start's seam, seen from the front when the span ascends; reversed when it
    /// descends, which mirrors them.
    fn face(
        &mut self,
        surface: Surface,
        mut uses: Vec<(EdgeId, Sense)>,
    ) -> Result<FaceId, TaperError> {
        if self.place.g < 0.0 {
            uses.reverse();
            for u in &mut uses {
                u.1 = u.1.reversed();
            }
        }
        self.w.face(surface, &[uses])
    }

    /// The wall of a piece: the plane through its moving line, or the cone through its
    /// moving circle (a cylinder at a zero angle), front away from the solid.
    fn wall(&self, p: &PlanPiece) -> Result<Wall, TaperError> {
        let t = self.slope;
        let pl = &self.place;
        match p.carrier {
            PieceCarrier::Line {
                normal: n,
                offset: c,
            } => {
                let at = p
                    .end
                    .map_or_else(|| Point2::new(n.x * c, n.y * c), |e| e.at);
                let off = n.x * at.x + n.y * at.y - c;
                let foot = Point2::new(at.x - n.x * off, at.y - n.y * off);
                let normal = pl.dir(-n.x, -n.y) + pl.up() * t;
                let frame = Frame::new(pl.at(foot, 0.0), normal, pl.dir(n.y, -n.x))
                    .ok_or(Defect::PlaneFrame)?;
                Ok(Wall::Plane(Plane::new(frame)))
            }
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => {
                let sigma = sense.sign();
                if t == 0.0 {
                    let frame = Frame::new(pl.at(centre, 0.0), pl.up() * sigma, pl.x)
                        .ok_or(Defect::PlaneFrame)?;
                    return Ok(Wall::Cylinder(Cylinder::new(
                        frame,
                        Length::from_mm(radius),
                        sense,
                    )?));
                }
                // A round corner's cone has its apex at the corner: its frame is at the top.
                let h0 = if radius > self.tol { 0.0 } else { self.h_top };
                let r0 = (radius - sigma * t * h0).max(0.0);
                let frame = Frame::new(pl.at(centre, h0), pl.up() * sigma, pl.x)
                    .ok_or(Defect::PlaneFrame)?;
                let half = fmath::atan(-sigma * t);
                Ok(Wall::Cone(Cone::new(
                    frame,
                    Length::from_mm(r0),
                    half,
                    sense,
                )?))
            }
            _ => Err(TaperError::Unsupported(TaperUnsupported::GeneralCurve {
                segment: p.source,
            })),
        }
    }

    /// The seam of a joint where a line meets a circle or two circles meet: the section
    /// of a cone by the line's wall, or by the circles' radical plane, through the
    /// joint's base and top.
    fn conic(
        &mut self,
        pieces: [&PlanPiece; 2],
        walls: [&Wall; 2],
        ends: [VertexId; 2],
    ) -> Result<(EdgeId, Sense), TaperError> {
        let between = [pieces[0].source, pieces[1].source];
        let pts = [self.w.point(ends[0])?, self.w.point(ends[1])?];
        let (cone, plane) = match walls {
            [Wall::Cone(c), Wall::Plane(p)] | [Wall::Plane(p), Wall::Cone(c)] => (*c, *p),
            [Wall::Cone(c), Wall::Cone(_)] => (*c, self.radical(pieces, pts[0])?),
            _ => return Err(TaperError::Defect(TaperDefect::SeamMissing { between })),
        };
        let ce = cone_extent(&cone, pts)?;
        let pe = plane_extent(&plane, pts)?;
        let curves = match section_by_plane(&Surface::Cone(cone), &ce, &plane, &pe, self.res) {
            Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
            Closed::Solved(_) => {
                return Err(TaperError::Defect(TaperDefect::SeamMissing { between }));
            }
            // `General`, and any partial answer a later SSI adds.
            _ => {
                return Err(TaperError::Unsupported(TaperUnsupported::Seam { between }));
            }
        };
        for c in curves {
            let fb = c.curve.invert(pts[0], Some(&c.span))?.into_foot();
            let ft = c.curve.invert(pts[1], Some(&c.span))?.into_foot();
            if fb.distance <= self.tol && ft.distance <= self.tol && fb.at != ft.at {
                let (lo, hi) = (fb.at.min(ft.at), fb.at.max(ft.at));
                let interval = Extent1d::new(lo, hi).ok_or(Defect::Interval)?;
                return if fb.at < ft.at {
                    Ok((self.w.edge(c.curve, interval, ends)?, Sense::Forward))
                } else {
                    Ok((
                        self.w.edge(c.curve, interval, [ends[1], ends[0]])?,
                        Sense::Reversed,
                    ))
                };
            }
        }
        Err(TaperError::Defect(TaperDefect::SeamMissing { between }))
    }

    /// The radical plane of two moving circles, through `at`: `2 (c2 - c1)·x + 2 t
    /// (s1 r1 - s2 r2) h + const = 0`.
    fn radical(&self, pieces: [&PlanPiece; 2], at: Point3) -> Result<Plane, TaperError> {
        let circ = |p: &PlanPiece| match p.carrier {
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => Some((centre, radius, sense.sign())),
            _ => None,
        };
        let (Some((c1, r1, s1)), Some((c2, r2, s2))) = (circ(pieces[0]), circ(pieces[1])) else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let normal = self.place.dir(2.0 * (c2.x - c1.x), 2.0 * (c2.y - c1.y))
            + self.place.up() * (2.0 * self.slope * (s1 * r1 - s2 * r2));
        let hint = if normal.cross(self.place.z).length() > 1e-3 * normal.length() {
            normal.cross(self.place.z)
        } else {
            self.place.x
        };
        let frame = Frame::new(at, normal, hint).ok_or(Defect::PlaneFrame)?;
        Ok(Plane::new(frame))
    }

    /// The rim edge of `s` at height `h` between `ends` (its start's vertex and its
    /// end's), as the use that runs along the segment.
    fn rim(
        &mut self,
        s: &Segment,
        h: f64,
        [from, to]: [VertexId; 2],
        at: SegmentRef,
    ) -> Result<(EdgeId, Sense), TaperError> {
        match *s {
            Segment::Line { .. } => self.w.line(from, to),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (first, last) = match sense {
                    Sense::Forward => (start, end),
                    Sense::Reversed => (end, start),
                };
                let u = (first.x - centre.x, first.y - centre.y);
                let v = (last.x - centre.x, last.y - centre.y);
                let radius = 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(v.0, v.1));
                let mut sweep = fmath::atan2(u.0 * v.1 - u.1 * v.0, u.0 * v.0 + u.1 * v.1);
                if sweep <= 0.0 {
                    sweep += TAU;
                }
                let frame = Frame::new(
                    self.place.at(centre, h),
                    self.place.z,
                    self.place.dir(u.0, u.1),
                )
                .ok_or(Defect::PlaneFrame)?;
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let interval = Extent1d::new(0.0, sweep).ok_or(Defect::Interval)?;
                let ends = match sense {
                    Sense::Forward => [from, to],
                    Sense::Reversed => [to, from],
                };
                Ok((self.w.edge(Curve::Circle(circle), interval, ends)?, sense))
            }
            Segment::Circle {
                centre,
                radius,
                sense,
            } => {
                let frame = Frame::new(self.place.at(centre, h), self.place.z, self.place.x)
                    .ok_or(Defect::PlaneFrame)?;
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let turn = Extent1d::new(0.0, TAU).ok_or(Defect::Interval)?;
                Ok((
                    self.w.edge(Curve::Circle(circle), turn, [from, from])?,
                    sense,
                ))
            }
            _ => Err(TaperError::Unsupported(TaperUnsupported::GeneralCurve {
                segment: at,
            })),
        }
    }
}

/// A ring's rim uses at the start and at the top.
type RimUses = (Vec<(EdgeId, Sense)>, Vec<(EdgeId, Sense)>);

/// A circle piece's centre and its radius moved by `d`.
fn moved_circle(p: &PlanPiece, d: f64) -> Result<(Point2, f64), TaperError> {
    match p.carrier {
        PieceCarrier::Circle {
            centre,
            radius,
            sense,
        } => Ok((centre, radius - sense.sign() * d)),
        _ => Err(TaperError::Defect(TaperDefect::Plan)),
    }
}

/// The cone's uv box round two points of a seam, with room for the conic between them:
/// a quarter of their `u` gap and a twentieth of a turn either side, a twentieth of their
/// `v` gap above and below, and never past the apex.
fn cone_extent(cone: &Cone, pts: [Point3; 2]) -> Result<Extent2d, TaperError> {
    let a = cone.invert(pts[0], None).into_foot().at;
    let b = cone.invert(pts[1], None).into_foot().at;
    let bu = b.x + (a.x - b.x).round();
    let (u0, u1) = (a.x.min(bu), a.x.max(bu));
    let (v0, v1) = (a.y.min(b.y), a.y.max(b.y));
    let pu = 0.05 + 0.25 * (u1 - u0);
    let pv = 0.05 * (v1 - v0);
    let apex = cone.pole().v;
    let (mut lo, mut hi) = (v0 - pv, v1 + pv);
    if cone.half_angle() > 0.0 {
        lo = lo.max(apex);
    } else {
        hi = hi.min(apex);
    }
    Extent2d::from_bounds(u0 - pu, lo, u1 + pu, hi).ok_or_else(|| Defect::Interval.into())
}

/// The plane's uv box round two points, grown by their distance apart.
fn plane_extent(plane: &Plane, pts: [Point3; 2]) -> Result<Extent2d, TaperError> {
    let a = plane.invert(pts[0], None).into_foot().at;
    let b = plane.invert(pts[1], None).into_foot().at;
    let grow = fmath::hypot(a.x - b.x, a.y - b.y).max(1.0);
    Extent2d::spanning(a, b)
        .and_then(|e| e.expanded(grow))
        .ok_or_else(|| Defect::Interval.into())
}
