// Written for solidcorex. Apache-2.0.
//! The Setback's G1 fill (row `BL14b`; research 80 §5.6, step 6c): the hole a setback
//! corner leaves ([`setback_hole`]) filled by an n-sided patch made tangent to the rounds and
//! faces it meets, with the certificate of that tangency along every side.
//!
//! **The fill.** The hole's `2n` curves go to scx-make's [`n_sided_tangent`] in their loop
//! order, each section with its round's cylinder (the ball's centre on its axis, the axis the
//! section plane's normal) as its neighbour and each spring with its face's plane. The spring
//! is passed as the quadratic Bezier `P, X, Q` it is (its rail ends and the rails' crossing),
//! exact: the parabola has no NURBS form in scx-make, and the Bezier's middle, where the
//! fill splits each side, is the base point. Where a section meets a spring both run along
//! the round's rail (the section's tangent lies in the face, the spring's along the rail),
//! so each patch's corner derivatives are tangent to both neighbours there.
//!
//! **A chord (row `BL14g`).** A chamfer's section is its chord, with the chamfer's plane as
//! its neighbour. At the chord's ends the chamfer and the face meet at an angle, so no
//! tangent plane is tangent to both: the patch takes the chamfer's there (its corner
//! derivatives run along the chord and the rail), and each spring beside the chord turns
//! from it to its face. The fill is G0 at those corners, as across a turn's sharp edge
//! (row `BL14f`), and [`SetbackFill::is_g1`] says no.
//!
//! **The certificate.** Each side's tangency is the bound of the angle between the patch's
//! normal and the neighbour's closed-form normal at the patch's own point, from Bernstein
//! coefficients over whole spans, halved where needed ([`OuterJoin`]); the inner sides' as
//! `MK11g`'s. [`SetbackFill::is_g1`] holds only where every side, outer and inner, is proved
//! within [`G1_ANGLE`](scx_make::G1_ANGLE): nothing sampled is passed.
//!
//! **The scale.** [`g1_scale`] is `BL14a`'s [`search_scale`] with the fill's G1 as its
//! predicate, unchanged: G1 is not proved monotone in the scale, so it says
//! [`Monotone::unproven`], and the answer is claimed least only where the grid's first scale
//! holds.
//!
//! **G2 (row `BL14c`, step 6d).** [`setback_fill_g2`] fills the hole of rounds of a Gⁿ
//! section (and circular ones) between planes. Each Gⁿ round's side is its blend's own
//! section at the setback ([`Blend::section_at`] at the station there, the same ball's feet
//! as the circle's), with the sweep of that section along the edge as its neighbour
//! ([`Neighbour::Sweep`]): between planes along a line the round is that sweep. The patch is
//! made tangent as the G1 fill's is, and the normal-curvature jump across every side is
//! bounded ([`n_sided_curvature`]). Nothing makes the patch G2, so the result is
//! [`FillContinuity::G2Unproven`] with the certified bound or none, never G2 asserted. A
//! Gⁿ section needs an exact fit (62 F16; [`NetError::ContactNeedsExact`] before any work).
//! Beside a face that is not a plane the fill can only be G1 (61 F11, 04 11-27): under
//! [`ContinuityDemand::AcceptG1Fill`] it is built G1 and says so
//! ([`FillContinuity::G1Beside`], the warning), under [`ContinuityDemand::RefuseBelowG2`]
//! refused ([`FillError::BelowG2`]).

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::{
    CurvatureJump, Neighbour, OuterJoin, PatchError, PatchSide, TangentFaces, n_sided_curvature,
    n_sided_tangent,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::{
    Blend, NetError, NetFit, Section, SectionMemo, Side, Size as BallSize, StationCache, Support,
};
use scx_surface::certificate::SpanBound;

use crate::corner::{BlendOptions, ContinuityDemand, ask_of, smooth_planar};
use crate::planar_fill::{
    FacePlane, FillSheet, FillSide, HomNet, PlanarFillRefusal, Work, certify, clear_of_faces,
    planar_fill, sheet,
};
use crate::runout::outward;
use crate::setback::{
    HoleError, HoleSection, Monotone, ScaleGrid, ScaleSearch, SectionForm, SetbackHole, Spring,
    SpringForm, hole, scaled_options, search_scale, setback_hole,
};
use crate::{BlendAsk, Corner, Plan};

/// A setback corner's hole and its G1 fill ([`setback_fill`]).
#[derive(Debug, Clone)]
pub struct SetbackFill {
    /// The hole.
    pub hole: SetbackHole,
    /// The fill, a sheet of one face per side of the hole.
    pub sheet: Brep,
    /// Its faces and certificates: side `2i` is section `i`, side `2i + 1` spring `i`.
    pub faces: TangentFaces,
}

impl SetbackFill {
    /// Whether the fill is proved G1 at every side, to the rounds and faces and between its
    /// own faces.
    #[must_use]
    pub fn is_g1(&self) -> bool {
        self.faces.is_g1()
    }

    /// The certificate along section `i`'s side, against its round.
    #[must_use]
    pub fn section_join(&self, i: usize) -> Option<&OuterJoin> {
        self.faces.outer.get(2 * i)
    }

    /// The certificate along spring `i`'s side, against its face.
    #[must_use]
    pub fn spring_join(&self, i: usize) -> Option<&OuterJoin> {
        self.faces.outer.get(2 * i + 1)
    }
}

/// Why [`setback_fill`] gives no fill.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FillError {
    /// The corner leaves no hole ([`setback_hole`]).
    Hole(HoleError),
    /// A spring's face is not a plane (the hole is built only between plane faces, so the
    /// constructor's own fault).
    NotPlane {
        /// The face.
        face: FaceId,
    },
    /// The patch was not made ([`n_sided_tangent`]).
    Patch(PatchError),
    /// A Gⁿ round's section at the setback was not made, or a Gⁿ section was asked with a
    /// fit other than exact ([`NetError::ContactNeedsExact`], 62 F16).
    Net {
        /// The round's edge.
        edge: EdgeId,
        /// Why.
        cause: NetError,
    },
    /// G2 was asked beside a face that is not a plane, where the fill can only be G1, under
    /// [`ContinuityDemand::RefuseBelowG2`].
    BelowG2 {
        /// The face.
        face: FaceId,
    },
    /// No order-2 fill is made between planes.
    Planar(PlanarFillRefusal),
}

impl FillError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Hole(e) => e.kind(),
            Self::NotPlane { .. } => ErrorKind::Defect,
            Self::Patch(e) => e.kind(),
            Self::Net { cause, .. } => cause.kind(),
            Self::BelowG2 { .. } | Self::Planar(_) => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Hole(_) => "setback_fill_hole",
            Self::NotPlane { .. } => "setback_fill_not_plane",
            Self::Patch(e) => e.name(),
            Self::Net { cause, .. } => cause.name(),
            Self::BelowG2 { .. } => "setback_fill_below_g2",
            Self::Planar(why) => why.name(),
        }
    }
}

impl core::fmt::Display for FillError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Hole(e) => write!(f, "setback fill: {e}"),
            Self::NotPlane { .. } => write!(f, "setback fill: the face is not a plane"),
            Self::Patch(e) => write!(f, "setback fill: {e}"),
            Self::Net { cause, .. } => {
                write!(f, "setback fill: the round along the edge: {cause}")
            }
            Self::BelowG2 { .. } => write!(
                f,
                "setback fill: G2 refused beside the face, which is not a plane"
            ),
            Self::Planar(why) => write!(f, "setback fill: {why}"),
        }
    }
}

impl core::error::Error for FillError {}

impl From<HoleError> for FillError {
    fn from(e: HoleError) -> Self {
        Self::Hole(e)
    }
}

impl From<PatchError> for FillError {
    fn from(e: PatchError) -> Self {
        Self::Patch(e)
    }
}

/// The hole at `corner` under `opts` ([`setback_hole`]) filled G1 to its rounds and faces
/// (module docs), in `body`'s resolution. Each certificate piece is one unit of `budget` and
/// polls `stop`.
///
/// # Errors
///
/// [`FillError::Hole`] as [`setback_hole`]; [`FillError::Patch`] as [`n_sided_tangent`];
/// [`FillError::NotPlane`] where a spring's face is not a plane.
pub fn setback_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let hole = setback_hole(body, plan, asks, corner, opts)?;
    let n = hole.sections.len();
    let mut sides = Vec::with_capacity(2 * n);
    let mut neighbours = Vec::with_capacity(2 * n);
    for (section, spring) in hole.sections.iter().zip(&hole.springs) {
        sides.push(PatchSide::new(section.curve.clone(), section.over));
        neighbours.push(section_neighbour(section)?);
        let (side, neighbour) = spring_side(body, spring)?;
        sides.push(side);
        neighbours.push(neighbour);
    }
    let doc = Document::with_resolution(body.resolution());
    let made = PlainCx::metered(budget, &doc, stop, |cx| {
        n_sided_tangent(&sides, &neighbours, cx)
    })?;
    Ok(SetbackFill {
        hole,
        sheet: made.body,
        faces: made.faces,
    })
}

/// The fill a blend pass builds at a setback corner, as the pass takes it in.
#[derive(Debug, Clone)]
pub(crate) struct CornerFill {
    /// The hole.
    pub hole: SetbackHole,
    /// The fill's sheet.
    pub sheet: Brep,
    /// Its faces; one without an edge on the hole has the normal side of the faces before it.
    pub faces: Vec<FaceId>,
    /// For each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`) its edges in
    /// the sheet, in the loop's order.
    pub rims: Vec<Vec<EdgeId>>,
    /// For each side, the proved bound of its edges' distance from the hole's curve; none where
    /// the fill has its own springs.
    pub sides: Vec<SpanBound>,
}

impl From<SetbackFill> for CornerFill {
    fn from(f: SetbackFill) -> Self {
        Self {
            hole: f.hole,
            sheet: f.sheet,
            faces: f.faces.fill.faces,
            rims: f.faces.outer.iter().map(|j| j.edges.to_vec()).collect(),
            sides: f.faces.fill.sides,
        }
    }
}

/// The fill a blend pass builds at a setback corner (rows `PT12`, PF901 group 16, PF911): the
/// order-2 one between planes ([`planar_fill`]) where rounds of one Gⁿ section meet along lines
/// between planes ([`smooth_planar`]), of either convexity or both; [`setback_fill_g2`]'s where
/// another round there is of a Gⁿ section (the pin's `fill_hole_to` at order 2 for
/// curvature-continuous sections), else [`setback_fill`]'s. A Gⁿ round's section is the round's
/// own at the setback, so the round's face ends on the fill's side exactly.
pub(crate) fn corner_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    if smooth_planar(body, plan, asks, corner) {
        return order2_fill(body, plan, asks, corner, opts, &mut Work { budget, stop });
    }
    let smooth = corner.blended().iter().any(|&e| {
        ask_of(plan, asks, e).is_some_and(|a| matches!(a.section, Section::Smooth { .. }))
    });
    let fill = if smooth {
        setback_fill_g2(body, plan, asks, corner, opts, budget, stop)?.fill
    } else {
        setback_fill(body, plan, asks, corner, opts, budget, stop)?
    };
    Ok(fill.into())
}

/// The order-2 fill of a corner of rounds of one Gⁿ section between planes
/// ([`smooth_planar`]), proved clear of its faces. At a corner of one convexity the least
/// degree certified to bend one way ([`certify`]) is taken; where none is, the least that
/// builds, its sheet's inner edges recorded as owing that certificate
/// ([`Owed::ConvexFill`]): the pin builds that fill too, its certificate a degree preference
/// only (#13775). A corner of both convexities asks no shape beyond the fold test every fill
/// is held to.
fn order2_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    work: &mut Work<'_>,
) -> Result<CornerFill, FillError> {
    needs_exact(plan, asks, corner, opts)?;
    let mut hole = hole(body, plan, asks, corner, opts, true)?;
    let mut memo = SectionMemo::new();
    let mut sides = Vec::with_capacity(hole.sections.len());
    for section in &mut hole.sections {
        let [face, _] = section.faces;
        let smooth = ask_of(plan, asks, section.edge).map(|a| a.section);
        let smooth = smooth.ok_or(defect("a round without an ask"))?;
        let curve = round_section(body, section, smooth, &mut memo)?.0;
        sides.push(FillSide {
            section: one_span(&curve)?,
            toward: -section.along,
            face: FacePlane {
                point: section.ends[0],
                normal: outward(body, face).ok_or(FillError::NotPlane { face })?,
            },
        });
    }
    let tolerance = body.resolution().approx().mm();
    let vertex = body.vertex(corner.vertex()).map(scx_brep::Vertex::point);
    let vertex = vertex.ok_or(defect("the corner's vertex"))?;
    let fill = match certify::axis(&sides) {
        Some(e) => {
            let mut convex = |nets: &[HomNet], work: &mut Work<'_>| {
                let marks = certify::sides_on_planes(&sides, nets);
                certify::certified_convex(nets, &marks, e, work)
            };
            planar_fill(&sides, tolerance, &mut convex, work)?
        }
        None => planar_fill(&sides, tolerance, &mut |_, _| Ok(true), work)?,
    };
    if !clear_of_faces(&sides, &fill.nets, vertex, tolerance, work)? {
        return Err(FillError::Planar(PlanarFillRefusal::ReachesFace));
    }
    let doc = Document::with_resolution(body.resolution());
    let owed = (!fill.shaped).then_some(Owed::ConvexFill);
    let FillSheet { body, faces, rims } = sheet(&fill.surfaces, doc, owed)?;
    Ok(CornerFill {
        hole,
        sheet: body,
        faces,
        rims,
        sides: Vec::new(),
    })
}

/// A one-span section's homogeneous points.
fn one_span(curve: &NurbsCurve<3>) -> Result<Vec<[f64; 4]>, FillError> {
    let points = curve.points();
    if points.len() != curve.degree() + 1 {
        return Err(defect("a section of more than one span"));
    }
    Ok(match curve.weights() {
        Some(weights) => {
            let points = points.iter().zip(weights);
            points
                .map(|(&[x, y, z], &w)| [x * w, y * w, z * w, w])
                .collect()
        }
        None => points.iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
    })
}

/// What a G2 corner's fill is ([`setback_fill_g2`]): never G2 asserted.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FillContinuity {
    /// Built for G2 and not proved so: the normal-curvature jump across every side, outer
    /// and inner, bounded where it could be.
    G2Unproven {
        /// The largest bound over every side (1/mm); `None` where any side has none.
        jump: Option<f64>,
        /// For each side of the hole (as [`SetbackFill::faces`]'s outer joins), the jump to
        /// its round's or face's normal curvature across it.
        outer: Vec<CurvatureJump>,
        /// For each inner side of the fill, the jump between its two faces.
        inner: Vec<CurvatureJump>,
    },
    /// G2 asked beside `face`, which is not a plane: built as the G1 fill, this the warning
    /// (04 11-27; [`ContinuityDemand::AcceptG1Fill`]).
    G1Beside {
        /// The face.
        face: FaceId,
    },
}

/// A G2 corner's fill and what continuity it has ([`setback_fill_g2`]).
#[derive(Debug, Clone)]
pub struct SmoothFill {
    /// The fill; its hole's sections of Gⁿ rounds are their Gⁿ curves on `[0, 1]`.
    pub fill: SetbackFill,
    /// Its continuity.
    pub continuity: FillContinuity,
}

/// The hole at `corner` under `opts` filled for G2 (module docs): rounds of a Gⁿ or a
/// circular section between planes, each Gⁿ side the round's own section at the setback
/// with the round's sweep as its neighbour, the curvature jump across every side bounded.
/// In order, before any work: a Gⁿ round under a fit other than exact is refused; a face of
/// a round that is not a plane lowers the fill to G1 ([`FillContinuity::G1Beside`]) or,
/// under [`ContinuityDemand::RefuseBelowG2`], refuses it. Each certificate piece is one
/// unit of `budget` and polls `stop`.
///
/// # Errors
///
/// [`FillError::Net`] over [`NetError::ContactNeedsExact`] for a Gⁿ round with an inexact
/// fit, over the station's or section's error where a Gⁿ section is not made;
/// [`FillError::BelowG2`] as above; [`FillError::Hole`] as [`setback_hole`] (rounds of a Gⁿ
/// section taken too); [`FillError::Patch`] as [`n_sided_curvature`] or
/// [`n_sided_tangent`]; [`FillError::NotPlane`] where a spring's face is not a plane.
pub fn setback_fill_g2(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SmoothFill, FillError> {
    needs_exact(plan, asks, corner, opts)?;
    if let Some(face) = curved_face(body, corner) {
        return match opts.continuity {
            ContinuityDemand::RefuseBelowG2 => Err(FillError::BelowG2 { face }),
            ContinuityDemand::AcceptG1Fill => {
                let (fill, _) = fill_of(body, plan, asks, corner, opts, Target::G1, budget, stop)?;
                Ok(SmoothFill {
                    fill,
                    continuity: FillContinuity::G1Beside { face },
                })
            }
        };
    }
    let (fill, jumps) = fill_of(body, plan, asks, corner, opts, Target::G2, budget, stop)?;
    let [outer, inner] = jumps.unwrap_or_default();
    let jump = outer
        .iter()
        .chain(&inner)
        .try_fold(0.0_f64, |m, j| j.bound().map(|b| m.max(b)));
    Ok(SmoothFill {
        fill,
        continuity: FillContinuity::G2Unproven { jump, outer, inner },
    })
}

/// Refuses a Gⁿ round under a fit other than exact.
fn needs_exact(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<(), FillError> {
    if opts.fit == NetFit::Exact {
        return Ok(());
    }
    for &edge in corner.blended() {
        if let Some(Section::Smooth { order, .. }) = ask_of(plan, asks, edge).map(|a| a.section) {
            let cause = NetError::ContactNeedsExact {
                fit: opts.fit,
                order,
            };
            return Err(FillError::Net { edge, cause });
        }
    }
    Ok(())
}

/// A G2 fill's curvature jumps: outer, inner.
type Jumps = [Vec<CurvatureJump>; 2];

/// The continuity a fill is built for.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Target {
    G1,
    G2,
}

/// The first face of `corner`'s rounds that is not a plane, in the rounds' order and each
/// round's fin order.
fn curved_face(body: &Brep, corner: &Corner) -> Option<FaceId> {
    corner
        .blended()
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .find(|&f| {
            body.face(f)
                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
        })
}

/// The fill of rounds of a Gⁿ or circular section (module docs), tangent; with the
/// curvature jumps (outer, inner) where `target` is G2.
#[allow(clippy::too_many_arguments)] // the corner's inputs, the target and the limits
fn fill_of(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    target: Target,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(SetbackFill, Option<Jumps>), FillError> {
    let mut hole = hole(body, plan, asks, corner, opts, true)?;
    let n = hole.sections.len();
    let mut sides = Vec::with_capacity(2 * n);
    let mut neighbours = Vec::with_capacity(2 * n);
    let mut memo = SectionMemo::new();
    for (section, spring) in hole.sections.iter_mut().zip(&hole.springs) {
        match ask_of(plan, asks, section.edge).map(|a| a.section) {
            Some(smooth @ Section::Smooth { .. }) => {
                let (_, axis) = round_section(body, section, smooth, &mut memo)?;
                neighbours.push(Neighbour::Sweep { axis });
            }
            _ => neighbours.push(section_neighbour(section)?),
        }
        sides.push(PatchSide::new(section.curve.clone(), section.over));
        let (side, neighbour) = spring_side(body, spring)?;
        sides.push(side);
        neighbours.push(neighbour);
    }
    let doc = Document::with_resolution(body.resolution());
    let (sheet, faces, jumps) = match target {
        Target::G1 => {
            let made = PlainCx::metered(budget, &doc, stop, |cx| {
                n_sided_tangent(&sides, &neighbours, cx)
            })?;
            (made.body, made.faces, None)
        }
        Target::G2 => {
            let made = PlainCx::metered(budget, &doc, stop, |cx| {
                n_sided_curvature(&sides, &neighbours, cx)
            })?;
            let c = made.faces;
            (made.body, c.tangent, Some([c.outer, c.inner]))
        }
    };
    Ok((SetbackFill { hole, sheet, faces }, jumps))
}

/// Puts the round's own Gⁿ section in place of `section`'s circle ([`smooth_section`]), over
/// `[0, 1]`; with it and the circle's axis.
fn round_section(
    body: &Brep,
    section: &mut HoleSection,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<(Arc<NurbsCurve<3>>, Vec3), FillError> {
    let (Curve::Circle(circle), SectionForm::Arc { centre, radius }) =
        (&section.curve, section.form)
    else {
        return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge }));
    };
    let axis = circle.frame().z().as_vec();
    let curve = smooth_section(body, section, (centre, radius), axis, smooth, memo)?;
    let curve = Arc::new(curve);
    section.curve = Curve::Nurbs(curve.clone());
    section.over = Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))?;
    Ok((curve, axis))
}

/// The Gⁿ section of `section`'s round (direction `axis` along its edge) at the setback:
/// the round's blend between its two planes, the spine the edge's line, each rail the line
/// through its rail end along the edge in the plane's uv, the ball's radius, `smooth`; its
/// section at the station in the section's plane ([`Blend::section_at`]), from `ends[0]`
/// to `ends[1]` as the arc runs.
fn smooth_section(
    body: &Brep,
    section: &HoleSection,
    (centre, radius): (Point3, Length),
    axis: Vec3,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<NurbsCurve<3>, FillError> {
    let edge = section.edge;
    let net = |cause| FillError::Net { edge, cause };
    let mut supports = Vec::with_capacity(2);
    for (end, face) in section.ends.into_iter().zip(section.faces) {
        let Some(Surface::Plane(plane)) = body.face(face).map(|x| x.surface().clone()) else {
            return Err(FillError::NotPlane { face });
        };
        let f = plane.frame();
        let (o, x, y, z) = (f.origin(), f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let uv = Point2::new((end - o).dot(x), (end - o).dot(y));
        let rail = Line2::new(uv, Vec2::new(axis.dot(x), axis.dot(y)))
            .map_err(|_| defect("a rail along the edge"))?;
        let side = if (centre - end).dot(z) > 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        supports.push(Support::new(
            Arc::new(Surface::Plane(plane)),
            side,
            Curve2::Line(rail),
        ));
    }
    let [s0, s1] = <[Support; 2]>::try_from(supports).map_err(|_| defect("two supports"))?;
    // the edge's point in the section's plane: from the first rail end along its plane,
    // square to the edge, to the second plane (through the second rail end)
    let [p, q] = section.ends;
    let [n0, n1] = section.faces.map(|f| plane_normal(body, f));
    let (n0, n1) = (n0?, n1?);
    let u = axis.cross(n0);
    let foot = p + u * ((q - p).dot(n1) / u.dot(n1));
    let spine = Line::new(foot, axis).map_err(|_| defect("the section's spine"))?;
    let blend = Blend::new(
        [s0, s1],
        Curve::Line(spine),
        BallSize::Constant(radius),
        smooth,
    )
    .map_err(|_| defect("the round's blend"))?;
    let station = blend
        .station_in(0.0, &mut StationCache::new())
        .map_err(|e| net(NetError::Station(e)))?;
    let curve = blend
        .section_at(&station, memo)
        .map_err(|e| net(NetError::Section(e)))?;
    Ok(curve.curve().clone())
}

/// What lies across a section's side of the fill: an arc's round, the cylinder about the
/// ball's centre along the edge; a chord's chamfer, its plane (row `BL14g`).
fn section_neighbour(section: &HoleSection) -> Result<Neighbour, FillError> {
    match (section.form, &section.curve) {
        (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) => Ok(Neighbour::Cylinder {
            origin: centre,
            axis: circle.frame().z().as_vec(),
        }),
        (SectionForm::Chord { normal, .. }, Curve::Line(_)) => Ok(Neighbour::Plane { normal }),
        _ => Err(FillError::Hole(HoleError::NotCircle { edge: section.edge })),
    }
}

/// A defect of the fill's own construction.
pub(crate) const fn defect(why: &'static str) -> FillError {
    FillError::Patch(PatchError::Defect { why })
}

/// A spring's side of the fill and what lies across it: its face's plane; across a turn's
/// sharp edge ([`SpringForm::Crease`], row `BL14f`) its own creased curve, and the mitre
/// plane, so the fill's cross direction at the crease lies between the two faces (G0 there).
fn spring_side(body: &Brep, spring: &Spring) -> Result<(PatchSide, Neighbour), FillError> {
    match spring.form {
        SpringForm::Crease { normal, .. } => Ok((
            PatchSide::new(spring.curve.clone(), spring.over),
            Neighbour::Plane { normal },
        )),
        _ => Ok((
            bezier(spring)?,
            Neighbour::Plane {
                normal: plane_normal(body, spring.faces[0])?,
            },
        )),
    }
}

/// The spring as its Bezier over `[0, 1]` ([`Spring::controls`]): the parabola `P, X, Q`
/// itself, or a join's cubic.
fn bezier(spring: &Spring) -> Result<PatchSide, FillError> {
    let controls: Vec<[f64; 3]> = spring.controls().iter().map(|p| p.to_array()).collect();
    let degree = controls.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots =
        KnotVector::new(degree, knots).map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let curve = NurbsCurve::new(knots, controls, None)
        .map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(FillError::Patch(PatchError::Defect {
        why: "the unit interval",
    }))?;
    Ok(PatchSide::new(Curve::Nurbs(Arc::new(curve)), unit))
}

/// The normal of a plane face.
fn plane_normal(body: &Brep, face: FaceId) -> Result<Vec3, FillError> {
    let x = body.face(face).ok_or(FillError::NotPlane { face })?;
    match x.surface() {
        Surface::Plane(p) => Ok(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        _ => Err(FillError::NotPlane { face }),
    }
}

/// The least scale on `grid` of the setbacks at `corner` under `opts` at which the hole has a
/// fill proved G1 ([`setback_fill`], [`SetbackFill::is_g1`]): `BL14a`'s [`search_scale`] with
/// that predicate as it is. A pinched hole fails the predicate. G1 is not proved monotone in
/// the scale, so the answer is [`ScaleClaim::Unproven`](crate::ScaleClaim::Unproven) unless
/// the grid's first scale holds.
///
/// # Errors
///
/// Any [`setback_fill`] error but [`HoleError::Pinched`], at the first scale it meets.
#[allow(clippy::too_many_arguments)] // the corner's inputs, the grid and the limits
pub fn g1_scale(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    grid: ScaleGrid,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ScaleSearch, FillError> {
    search_scale(grid, Monotone::unproven(), |k| {
        let at = scaled_options(body, plan, asks, corner, opts, k)?;
        match setback_fill(body, plan, asks, corner, &at, budget, stop) {
            Ok(fill) => Ok(fill.is_g1()),
            Err(FillError::Hole(HoleError::Pinched { .. })) => Ok(false),
            Err(e) => Err(e),
        }
    })
}
