// Derived from solidcore `solidcore/crates/solidcore-ops/src/sweep.rs` (the loft's
// `skin_ends`) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Sweeps: planar faces, extrusion (straight or
// drafted), revolution, sweep along a path, loft through sections or to a point, the sweep
// of a profile placed at stations, the screw sweep of a thread or coil, and curves
// projected onto or sectioning a face (named by its record index through the body's
// [`Order`]). Profiles, paths and sections are lists of [`Curve`]s; each sweep returns a
// new body.
// Changes: the skin is CN4's `skin` with the square ends held as derivative polygons on the
// rows' weights (the pin's skin took them homogeneous); the body is written with its walls'
// pcurves known, one wall per matched segment, instead of read back from a skin face.
// Errors are typed.

//! [`loft`]: the solid through planar sections (research 75 §4, task MK10).
//!
//! The sections are matched one to one ([`section`](super::section)), written as curves of
//! one form ([`nurbs`](super::nurbs)) and skinned by CN4's
//! [`skin`](scx_nurbs_surface::skin::skin) at parameters across them (sections on parallel
//! planes at their heights, others at chord length), of degree
//! `min(3, sections - 1 + square ends)` across them. Each matched segment `j` bounds the wall
//! that is the skin over `u` in `[j, j + 1]`; the first and last sections are closed by plane
//! caps.
//!
//! **Ends.** A [`LoftEnd::Square`] end leaves its section square to the section's plane, the
//! pin's `skin_ends`: each control point's boundary derivative is `weight |Q - P| / dv` along
//! the plane's normal, `Q` the neighbouring section's control point, `dv` the parameter step
//! to it, turned toward the neighbour at the start and away from the one before at the end.
//! The skin holds them on the rows' weights ([`Edge::Held`]), so a rational row's boundary
//! derivative is that field exactly.
//!
//! **To a point.** [`loft_to_point`] runs on from the last section to an apex, taken as one
//! more section collapsed onto it (the pin's `loft_to_point_through`, task `CO32b`): its row
//! is the last section's curve with every control point on the apex, its weights kept. Each
//! wall closes there on a collapsed edge, and there is no end cap. From one section the skin
//! is of degree 1 across, so every wall is the exact cone or pyramid face on its segment.

use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::op::Raise;
use scx_brep::{Brep, Document, EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End as Held, Param};
use scx_nurbs::{Approach, CompatibleCurves};
use scx_nurbs_surface::fit::{Edge, grid_parameters};
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound};
use scx_surface::{Plane, Surface};

use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::nurbs;
use super::section::{Placed, Section, matched};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::face_nurbs::face_surface;

/// The highest degree of a skin across its sections.
const MAX_DEGREE: usize = 3;

/// How a loft leaves an end section.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum LoftEnd {
    /// As the skin through the sections takes it.
    #[default]
    Free,
    /// Square to the section's plane, with this weight on the boundary derivative (a finite
    /// number above 0; 1 is the pin's plain square end).
    Square {
        /// The weight.
        weight: f64,
    },
}

/// How a loft is made.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct Loft {
    /// How it leaves the first section and the last.
    pub ends: [LoftEnd; 2],
}

impl Loft {
    /// Free at both ends.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            ends: [LoftEnd::Free, LoftEnd::Free],
        }
    }

    /// Leaving the first section by `start` and the last by `end`.
    #[must_use]
    pub const fn with_ends(self, start: LoftEnd, end: LoftEnd) -> Self {
        Self { ends: [start, end] }
    }
}

/// The faces of a loft, and its certificate.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftFaces {
    /// The cap on the first section.
    pub start: Option<FaceId>,
    /// The cap on the last section; none for a [`loft_to_point`].
    pub end: Option<FaceId>,
    /// The walls, wall `j` between segment `j` of every matched section.
    pub walls: Vec<FaceId>,
    /// How far the skin is from what it was made through.
    pub certificate: LoftCertificate,
}

/// How far a loft's skin is from its wires and rails.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCertificate {
    /// A certified bound (mm) of the distance from each wire (section or station) to the
    /// skin's row at its parameter, over every point of the wire (CN4's
    /// [`Skinned::through`]).
    pub through: f64,
    /// The wires skinned: the sections and the stations added between them.
    pub wires: usize,
    /// Each rail's proved bound on each span between neighbouring wires (a guided loft's);
    /// none for a plain one.
    pub spans: Vec<RailSpan>,
    /// The walls whose rail span was not proved within the tolerance at the wire cap: the
    /// tolerance before, the bound reached after (research 75 §4.6, R6).
    pub raised: Vec<Raise>,
}

/// A rail's bound on one span of a guided loft's skin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSpan {
    /// Which rail.
    pub rail: usize,
    /// The span's wires, in order across the skin.
    pub wires: [usize; 2],
    /// The rail's nodes on them: its parameter and the skin's.
    pub nodes: [Node; 2],
    /// What [`span_bound`](scx_surface::certificate::span_bound) proved.
    pub bound: SpanBound,
}

/// The loft through `sections`, made `how`.
///
/// The work is MK9's pairing of each section with the one before, a banded solve per control
/// column for the skin and its certificate, and one restriction of the skin per wall. Two
/// sections of lines whose every wall is flat within the zone are made as the polyhedron
/// they are instead, with plane walls (`CO33`).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: refused for fewer than two sections, a section
/// open, degenerate or not finite, a square end's weight not finite and above 0, so large
/// its derivative overflows, or with no side to leave to, or the second section's centre in the first's plane; the pairing's own
/// refusals (a section that crosses itself); [`LoftError::Exhausted`] or
/// [`LoftError::Stopped`] by `budget` or `stop`; and the constructor's defects.
pub fn loft(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_within(sections, how, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_within(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let plan = Plan::new(sections, how, *doc, budget, stop)?;
    if let Some(made) = super::flat::flat(&plan, cx)? {
        return Ok(made);
    }
    made(&plan, *doc)
}

/// The loft through `sections` and on to the point `apex`, leaving the first section by
/// `start` (task `CO32b`): the apex is a section collapsed onto it (the [module](self)'s
/// rule), so the loft ends there with no cap. One section gives the pyramid or cone on it.
///
/// The work is [`loft`]'s, with one more row in the skin.
///
/// # Errors
///
/// As [`loft`], counting the apex as a section (so one section at least), and refused for
/// an apex not finite ([`LoftRefusal::NotFinite`] naming section `sections.len()`), within
/// the resolution of the first section's plane when it is the only one
/// ([`LoftRefusal::StepInPlane`]), or not past the last section's plane along the loft
/// ([`LoftRefusal::ApexNotAhead`]). Sections of more than one piece are refused
/// ([`LoftRefusal::ApexUndecided`]): the walls meet at the apex where the face-crossing check
/// cannot yet decide them, so the body would not be certified.
pub fn loft_to_point(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_to_point_within(sections, apex, start, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_to_point`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_to_point_within(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let plan = Plan::build(
        sections,
        [start, LoftEnd::Free],
        Some(apex),
        *doc,
        budget,
        stop,
    )?;
    if plan.pieces() > 1 {
        return Err(LoftError::Refused(LoftRefusal::ApexUndecided).into());
    }
    made(&plan, *doc)
}

/// The plain loft's body of `plan`.
fn made(plan: &Plan, doc: Document) -> Result<Made<LoftFaces>, MakeError> {
    let skinned = plan.skin(&plan.curves, &plan.v)?;
    let (body, faces) = plan.body(doc, &skinned.surface)?;
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            certificate: LoftCertificate {
                through: skinned.through,
                wires: plan.v.len(),
                spans: Vec::new(),
                raised: Vec::new(),
            },
        },
    })
}

/// The parameters of sections on parallel planes, each its plane's height along the first
/// normal over the whole rise, when they rise in order; otherwise `None` (chord length).
///
/// Every section's points share its plane's height, so the skin's height is the
/// interpolant of `(v_k, h_k)`: at these parameters that data is linear, a spline
/// interpolates it exactly, and each wall's height runs linearly with `v` between the end
/// planes. At chord-length parameters a section that steps far sideways for a small rise
/// gets a long step in `v`, the height's interpolant is not linear, and the walls overshoot
/// the end planes (81 §34c; TP-sctests-b 81 §48).
///
/// An `apex` after the last section is a row at its own height.
fn heights(placed: &[Placed], apex: Option<Point3>) -> Option<Vec<f64>> {
    let first = placed.first()?;
    let n = first.n;
    let mut h: Vec<f64> = placed
        .iter()
        .map(|p| (p.n.cross(n).length() <= PARALLEL).then(|| (p.origin - first.origin).dot(n)))
        .collect::<Option<_>>()?;
    if let Some(a) = apex {
        h.push((a - first.origin).dot(n));
    }
    let rise = *h.last()?;
    let ordered = h.windows(2).all(|w| matches!(w, [a, b] if b > a));
    (ordered && rise.is_finite() && rise > 0.0).then(|| h.iter().map(|x| x / rise).collect())
}

/// The largest sine between two section normals taken as parallel: frames hold unit axes,
/// so parallel planes given parallel normals agree to a few roundings.
const PARALLEL: f64 = 1e-12;

/// A loft's sections matched and written as curves, with their parameters across the skin.
pub(super) struct Plan {
    pub(super) placed: Vec<Placed>,
    pub(super) curves: CompatibleCurves<3>,
    pub(super) v: Vec<f64>,
    pub(super) ends: [LoftEnd; 2],
    /// The point the loft runs on to after the last section, its last row collapsed there.
    pub(super) apex: Option<Point3>,
    res: f64,
}

/// The faces of a body as written.
pub(super) struct Written {
    pub(super) start: Option<FaceId>,
    pub(super) end: Option<FaceId>,
    pub(super) walls: Vec<FaceId>,
}

impl Plan {
    pub(super) fn new(
        sections: &[Section],
        how: &Loft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        Self::build(sections, how.ends, None, doc, budget, stop)
    }

    /// The plan through `sections` left and reached by `ends`, on to `apex` when given.
    pub(super) fn build(
        sections: &[Section],
        ends: [LoftEnd; 2],
        apex: Option<Point3>,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        for (end, e) in [End::Start, End::End].into_iter().zip(ends) {
            if let LoftEnd::Square { weight } = e
                && !(weight.is_finite() && weight > 0.0)
            {
                return Err(LoftError::Refused(LoftRefusal::Weight {
                    end,
                    value: weight,
                }));
            }
        }
        let res = doc.resolution().zone().mm();
        if apex.is_some_and(|a| !a.is_finite()) {
            return Err(LoftError::Refused(LoftRefusal::NotFinite {
                section: sections.len(),
            }));
        }
        let placed = matched(sections, apex, res, budget, stop)?;
        if let (Some(a), Some(last)) = (apex, placed.last()) {
            // Past the last plane along the loft, or the last wall folds back over it.
            let ahead = (a - last.origin).dot(last.n);
            if ahead.is_nan() || ahead <= res {
                return Err(LoftError::Refused(LoftRefusal::ApexNotAhead));
            }
        }
        let curves = nurbs::curves(&placed, apex)?;
        let cp = curves.knot_vector().point_count();
        let net = Net::new(curves.count(), cp, curves.points().to_vec())?;
        let v = match heights(&placed, apex) {
            Some(v) => v,
            None => {
                grid_parameters(&net, Param::ChordLength)
                    .map_err(|e| LoftError::Defect(LoftDefect::Fit(e)))?
                    .0
            }
        };
        Ok(Self {
            placed,
            curves,
            v,
            ends,
            apex,
            res,
        })
    }

    /// The count of segments of each matched section: the walls.
    pub(super) fn pieces(&self) -> usize {
        self.placed.first().map_or(0, |p| p.pieces.len())
    }

    /// The skin through `wires` at the parameters `v`, with the plan's ends.
    pub(super) fn skin(
        &self,
        wires: &CompatibleCurves<3>,
        v: &[f64],
    ) -> Result<Skinned<3>, LoftError> {
        let count = wires.count();
        let squares = self
            .ends
            .iter()
            .filter(|e| matches!(e, LoftEnd::Square { .. }))
            .count();
        let degree = (count + squares).saturating_sub(1).min(MAX_DEGREE);
        let last = count.saturating_sub(1);
        let start = self.edge(End::Start, wires, v, [0, 1])?;
        let end = self.edge(End::End, wires, v, [last, last.saturating_sub(1)])?;
        Ok(skin(wires, v, degree, &Skin::Open { start, end })?)
    }

    /// The condition at `end`, the wire `rows[0]` with its neighbour `rows[1]`.
    fn edge(
        &self,
        end: End,
        wires: &CompatibleCurves<3>,
        v: &[f64],
        rows: [usize; 2],
    ) -> Result<Edge<3>, LoftError> {
        let (i, e) = match end {
            End::Start => (0, self.placed.first()),
            End::End => (1, self.placed.last()),
        };
        let weight = match self.ends.get(i) {
            Some(LoftEnd::Square { weight }) => *weight,
            _ => return Ok(Edge::Point),
        };
        let bad = || LoftError::Defect(LoftDefect::Matching);
        let normal = e.ok_or_else(bad)?.n;
        let cp = wires.knot_vector().point_count();
        let row = |k: usize| wires.points().get(k * cp..(k + 1) * cp).ok_or_else(bad);
        let (p, q) = (row(rows[0])?, row(rows[1])?);
        let dv = (v.get(rows[1]).ok_or_else(bad)? - v.get(rows[0]).ok_or_else(bad)?).abs();
        // The side the neighbour is on: toward it at the start, away from it at the end.
        let step: f64 = p
            .iter()
            .zip(q)
            .map(|(p, q)| Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).dot(normal))
            .sum::<f64>()
            / cp.max(1) as f64;
        if step.abs().partial_cmp(&self.res) != Some(core::cmp::Ordering::Greater) {
            return Err(LoftError::Refused(LoftRefusal::NoSide { end }));
        }
        let toward = if step > 0.0 { normal } else { -normal };
        let dir = if end == End::Start { toward } else { -toward };
        // A finite weight can still overflow the derivative it scales (`f64::MAX` times a
        // chord over the step), or pull the end so far (`weight` times the chord) that
        // rounding at that length is past the resolution, so no body made from it could
        // hold its own geometry: the caller's weight, refused by name (81 §39).
        let held = p
            .iter()
            .zip(q)
            .map(|(p, q)| {
                let d = Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length();
                let s = weight * d / dv;
                if s.is_finite() && weight * d * f64::EPSILON <= self.res {
                    Ok(Held::Tangent {
                        d1: [dir.x * s, dir.y * s, dir.z * s],
                    })
                } else {
                    Err(LoftError::Refused(LoftRefusal::Weight {
                        end,
                        value: weight,
                    }))
                }
            })
            .collect::<Result<_, _>>()?;
        Ok(Edge::Held(held))
    }

    /// The body bounded by `skin`'s walls and the plane caps of its first and last rows; with
    /// an apex, the walls close on it, each by a collapsed edge, and there is no last cap.
    pub(super) fn body(
        &self,
        doc: Document,
        skin: &NurbsSurface<3>,
    ) -> Result<(Brep, Written), MakeError> {
        let n = self.pieces();
        let (Some(first), Some(last)) = (self.placed.first(), self.placed.last()) else {
            return Err(LoftError::Defect(LoftDefect::Matching).into());
        };
        let dom = skin.domain();
        let (v0, v1) = (dom.y_min(), dom.y_max());
        let nurbs_err = |e| MakeError::from(LoftError::from(e));
        let bottom = Arc::new(skin.iso(ParamAxis::V, v0).map_err(nurbs_err)?);
        let top = match self.apex {
            None => Some(Arc::new(skin.iso(ParamAxis::V, v1).map_err(nurbs_err)?)),
            Some(_) => None,
        };
        let mut asm = Assembly::new(&doc)?;
        let tip = match self.apex {
            Some(a) => Some(asm.vertex(a)?),
            None => None,
        };
        let mut corners = Vec::with_capacity(n);
        for j in 0..n {
            let u = j as f64;
            let at = |c: &scx_nurbs::NurbsCurve<3>| {
                c.point(u, Approach::Above)
                    .map(|p| Point3::new(p[0], p[1], p[2]))
                    .map_err(|e| MakeError::from(LoftError::from(e)))
            };
            let low = asm.vertex(at(&bottom)?)?;
            let high = match (tip, &top) {
                (Some(v), _) => v,
                (None, Some(t)) => asm.vertex(at(t)?)?,
                (None, None) => return Err(bad_matching()),
            };
            corners.push([low, high]);
        }
        let corner = |j: usize| corners.get(j % n.max(1)).copied().ok_or(bad_matching());
        let unit = |a: f64, b: f64| Extent1d::new(a, b).ok_or(MakeError::Defect(Defect::Interval));
        let across = unit(v0, v1)?;
        let mut rows: [Vec<EdgeId>; 2] = [Vec::with_capacity(n), Vec::with_capacity(n)];
        let mut columns = Vec::with_capacity(n);
        for j in 0..n {
            let (here, next) = (corner(j)?, corner(j + 1)?);
            let along = unit(j as f64, (j + 1) as f64)?;
            let ([h0, h1], [n0, n1]) = (here, next);
            let bottom_row = asm.edge(Curve::Nurbs(Arc::clone(&bottom)), along, [h0, n0])?;
            if let Some(r) = rows.get_mut(0) {
                r.push(bottom_row);
            }
            if let Some(t) = &top {
                let e = asm.edge(Curve::Nurbs(Arc::clone(t)), along, [h1, n1])?;
                if let Some(r) = rows.get_mut(1) {
                    r.push(e);
                }
            }
            let column = skin.iso(ParamAxis::U, j as f64).map_err(nurbs_err)?;
            columns.push(asm.edge(Curve::Nurbs(Arc::new(column)), across, here)?);
        }
        let mut walls = Vec::with_capacity(n);
        for j in 0..n {
            let (u0, u1) = (j as f64, (j + 1) as f64);
            let piece =
                Extent2d::from_bounds(u0, v0, u1, v1).ok_or(MakeError::Defect(Defect::Interval))?;
            let wall = skin.restrict(&piece).map_err(nurbs_err)?;
            let along = unit(u0, u1)?;
            let edge = |list: &[EdgeId], k: usize| list.get(k % n).copied().ok_or(bad_matching());
            let line = |o: Point2, d: Vec2, interval: Extent1d| -> Result<UseGeom, MakeError> {
                Ok(UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(o, d)?),
                    interval,
                })
            };
            let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
            let high = match tip {
                // The apex: this wall's own collapsed edge, over its unit interval from
                // `(u1, v1)` back to `(u0, v1)` (the wall is one wide in `u`).
                Some(v) => EdgeUse::new(
                    asm.collapsed(v)?,
                    Sense::Forward,
                    line(Point2::new(u1, v1), -x, unit(0.0, 1.0)?)?,
                ),
                None => EdgeUse::new(
                    edge(&rows[1], j)?,
                    Sense::Reversed,
                    line(Point2::new(0.0, v1), x, along)?,
                ),
            };
            let uses = vec![
                EdgeUse::new(
                    edge(&rows[0], j)?,
                    Sense::Forward,
                    line(Point2::new(0.0, v0), x, along)?,
                ),
                EdgeUse::new(
                    edge(&columns, j + 1)?,
                    Sense::Forward,
                    line(Point2::new(u1, 0.0), y, across)?,
                ),
                high,
                EdgeUse::new(
                    edge(&columns, j)?,
                    Sense::Reversed,
                    line(Point2::new(u0, 0.0), y, across)?,
                ),
            ];
            walls
                .push(asm.face_records(face_surface(Arc::new(wall)), vec![LoopRecord::new(uses)])?);
        }
        let cap = |p: &Placed, z: Vec3| {
            Frame::new(p.origin, z, p.a)
                .map(|f| Surface::Plane(Plane::new(f)))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))
        };
        let start_loop: Vec<(EdgeId, Sense)> = rows[0]
            .iter()
            .rev()
            .map(|&e| (e, Sense::Reversed))
            .collect();
        let end_loop: Vec<(EdgeId, Sense)> = rows[1].iter().map(|&e| (e, Sense::Forward)).collect();
        let start = asm.face(cap(first, -first.n)?, &[start_loop])?;
        let end = match tip {
            Some(_) => None,
            None => Some(asm.face(cap(last, last.n)?, &[end_loop])?),
        };
        Ok((
            asm.finish()?,
            Written {
                start: Some(start),
                end,
                walls,
            },
        ))
    }
}

const fn bad_matching() -> MakeError {
    MakeError::Loft(LoftError::Defect(LoftDefect::Matching))
}
