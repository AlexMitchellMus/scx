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

use scx_brep::{Brep, Document, FaceId};
use scx_curve::Curve;
use scx_make::{Neighbour, OuterJoin, PatchError, PatchSide, TangentFaces, n_sided_tangent};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::setback::{
    HoleError, Monotone, ScaleGrid, ScaleSearch, SetbackHole, Spring, scaled_options, search_scale,
    setback_hole,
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
}

impl FillError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Hole(e) => e.kind(),
            Self::NotPlane { .. } => ErrorKind::Defect,
            Self::Patch(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Hole(_) => "setback_fill_hole",
            Self::NotPlane { .. } => "setback_fill_not_plane",
            Self::Patch(e) => e.name(),
        }
    }
}

impl core::fmt::Display for FillError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Hole(e) => write!(f, "setback fill: {e}"),
            Self::NotPlane { face } => write!(f, "setback fill: face {face:?} is not a plane"),
            Self::Patch(e) => write!(f, "setback fill: {e}"),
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
        let Curve::Circle(circle) = &section.curve else {
            return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge }));
        };
        sides.push(PatchSide::new(section.curve.clone(), section.over));
        neighbours.push(Neighbour::Cylinder {
            origin: section.centre,
            axis: circle.frame().z().as_vec(),
        });
        sides.push(bezier(spring)?);
        neighbours.push(Neighbour::Plane {
            normal: plane_normal(body, spring.face)?,
        });
    }
    let doc = Document::with_resolution(body.resolution());
    let made = n_sided_tangent(&sides, &neighbours, &doc, budget, stop)?;
    Ok(SetbackFill {
        hole,
        sheet: made.body,
        faces: made.faces,
    })
}

/// The spring as the quadratic Bezier `P, X, Q` over `[0, 1]`: the parabola itself.
fn bezier(spring: &Spring) -> Result<PatchSide, FillError> {
    let [p, q] = spring.ends;
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
        .map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let curve = NurbsCurve::new(
        knots,
        vec![p.to_array(), spring.crossing.to_array(), q.to_array()],
        None,
    )
    .map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(FillError::Patch(PatchError::Defect {
        why: "the unit interval",
    }))?;
    Ok(PatchSide::new(
        Curve::Nurbs(std::sync::Arc::new(curve)),
        unit,
    ))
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
