// Written for solidcorex. Apache-2.0.
//! [`ProjectedCurve`]: the image of a curve under a parallel or perspective projection onto a
//! plane, or a rotation about an axis into a half-plane (research 86 IN3; the pin's
//! `curve::projected_curve`, upstream `SmProjectedCurve`).
//!
//! | scx                          | pin                                                   |
//! |------------------------------|-------------------------------------------------------|
//! | [`ProjectedCurve::new`]           | `ProjectedCurve::new` / `set_canonical`               |
//! | [`Projection::parallel`], [`Projection::perspective`], [`Projection::rotation`] | `make_ortho_normal` (per kind) |
//! | [`ProjectedCurve::point`]         | `evaluate_point`                                      |
//! | [`ProjectedCurve::jet`]           | `evaluate`                                            |
//! | [`ProjectedCurve::curve`], [`ProjectedCurve::projection`] | the accessors                      |
//!
//! Each map, with `n` the unit normal (direction) and `o` the plane's (axis's) point:
//! - parallel: `p - n ((p - o) . n)`;
//! - perspective from the eye `e`: `e + (p - e) k / ((p - e) . n)`, `k = (o - e) . n`;
//! - "rotation" about the axis through `o` along `n` towards the unit `x` normal to `n`:
//!   `o + n ((p - o) . n) + x ((p - o) . x)`. This is the pin's formula (upstream's
//!   `RotateProjectPointToPlane`): the orthogonal projection onto the plane of the axis and
//!   `x`, which keeps a point's radius only when it already lies in that plane; a true
//!   rotation would keep `|p - o|` off the axis. Kept as the pin's, and flagged (research 86
//!   IN3) until a caller shows which is meant.
//!
//! The parallel and rotation maps are affine, so their derivatives are the base curve's
//! mapped by the linear part, as the pin's. Differences from the pin, in scx idiom:
//! - **Perspective derivatives** are the exact derivatives of the map (the quotient rule,
//!   any order), where the pin projects each derivative as a vector based at the already
//!   projected point, which is not the derivative of the projected curve
//!   (`bug:perspective-derivatives-wrong`).
//!   A point in the eye's plane parallel to the view plane has no image: [`ProjectedCurve::point`]
//!   and [`ProjectedCurve::jet`] give `None` there, where the pin divides by zero.
//! - The pin's `Unknown` kind (which returns the base curve's values) and its ownership
//!   flag (scx's curves are values) have no counterpart; a projection's vectors are
//!   checked and made unit when it is built ([`ProjectionError`]), not on every edit.
//! - The pin's queries passed along to the base curve (interval, knots, continuities,
//!   reparameterisation, trim) are the base curve's own in scx ([`ProjectedCurve::curve`]);
//!   its transform, equality, nesting check and database reader have no counterpart here.

use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::Curve;

/// A projection (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Projection {
    /// Along `normal` onto the plane through `origin` normal to it.
    Parallel {
        /// A point of the plane.
        origin: Point3,
        /// The unit normal and direction of projection.
        normal: Vec3,
    },
    /// Towards `eye` onto the plane through `origin` normal to `normal`.
    Perspective {
        /// A point of the plane.
        origin: Point3,
        /// The plane's unit normal.
        normal: Vec3,
        /// The eye.
        eye: Point3,
    },
    /// About the axis through `origin` along `axis` into its half-plane towards `x`.
    Rotation {
        /// A point of the axis.
        origin: Point3,
        /// The unit axis.
        axis: Vec3,
        /// The unit direction in the half-plane, normal to `axis`.
        x: Vec3,
    },
}

/// Why a [`Projection`] cannot be built (the pin's `make_ortho_normal` failures).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProjectionError {
    /// The normal (axis) is zero or not finite.
    NormalZero,
    /// A rotation's `x` is zero or not finite.
    AuxiliaryZero,
    /// A rotation's `x` is along its axis.
    AuxiliaryAlongAxis,
    /// A point is not finite.
    NotFinite,
}

fn unit(v: Vec3, err: ProjectionError) -> Result<Vec3, ProjectionError> {
    v.normalized().map(Vec3::from).ok_or(err)
}

fn finite(p: Point3) -> Result<Point3, ProjectionError> {
    if p.x.is_finite() && p.y.is_finite() && p.z.is_finite() {
        Ok(p)
    } else {
        Err(ProjectionError::NotFinite)
    }
}

impl Projection {
    /// The parallel projection along `normal` (made unit) onto the plane through `origin`.
    ///
    /// # Errors
    ///
    /// [`ProjectionError::NormalZero`], [`ProjectionError::NotFinite`].
    pub fn parallel(origin: Point3, normal: Vec3) -> Result<Self, ProjectionError> {
        Ok(Self::Parallel {
            origin: finite(origin)?,
            normal: unit(normal, ProjectionError::NormalZero)?,
        })
    }

    /// The perspective projection from `eye` onto the plane through `origin` normal to
    /// `normal` (made unit).
    ///
    /// # Errors
    ///
    /// [`ProjectionError::NormalZero`], [`ProjectionError::NotFinite`].
    pub fn perspective(origin: Point3, normal: Vec3, eye: Point3) -> Result<Self, ProjectionError> {
        Ok(Self::Perspective {
            origin: finite(origin)?,
            normal: unit(normal, ProjectionError::NormalZero)?,
            eye: finite(eye)?,
        })
    }

    /// The rotation about the axis through `origin` along `axis` (made unit) into the
    /// half-plane towards `x` (its unit part normal to the axis, the pin's).
    ///
    /// # Errors
    ///
    /// [`ProjectionError::NormalZero`], [`ProjectionError::AuxiliaryZero`],
    /// [`ProjectionError::AuxiliaryAlongAxis`], [`ProjectionError::NotFinite`].
    pub fn rotation(origin: Point3, axis: Vec3, x: Vec3) -> Result<Self, ProjectionError> {
        let axis = unit(axis, ProjectionError::NormalZero)?;
        unit(x, ProjectionError::AuxiliaryZero)?;
        let x = unit(x - axis * axis.dot(x), ProjectionError::AuxiliaryAlongAxis)?;
        Ok(Self::Rotation {
            origin: finite(origin)?,
            axis,
            x,
        })
    }

    /// The image of `p`; `None` for a perspective point in the eye's plane (no image) or
    /// an image that is not finite.
    #[must_use]
    pub fn point(&self, p: Point3) -> Option<Point3> {
        let q = match *self {
            Self::Parallel { origin, normal } => p.project_point_to_plane(origin, normal),
            Self::Perspective {
                origin,
                normal,
                eye,
            } => p.perspective_project_point_to_plane(origin, normal, eye),
            Self::Rotation { origin, axis, x } => p.rotate_project_point_to_plane(origin, axis, x),
        };
        (q.x.is_finite() && q.y.is_finite() && q.z.is_finite()).then_some(q)
    }

    /// The image of a curve's jet: its point and first `D` derivatives (module docs).
    #[must_use]
    pub fn jet<const D: usize>(&self, j: &CurveJet<D>) -> Option<CurveJet<D>> {
        let point = self.point(j.point)?;
        let d = match *self {
            Self::Parallel { normal, .. } => j.d.map(|v| v.project_to_plane(normal)),
            Self::Rotation { axis, x, .. } => j.d.map(|v| v.rotate_project_to_plane(axis, x)),
            Self::Perspective {
                origin,
                normal,
                eye,
            } => {
                // P = e + k q with q = w / s, w = p - e, s = w . n: from w = s q,
                // q^(m) = (w^(m) - sum_{i=1..m} C(m,i) s^(i) q^(m-i)) / s.
                let k = (origin - eye).dot(normal);
                let w = j.point - eye;
                let s = w.dot(normal);
                // Index arithmetic: m - 1, i - 1 and m - i - 1 are below D for 1 <= i < m <= D.
                let mut q = [Vec3::ZERO; D];
                for m in 1..=D {
                    let mut acc = j.d.get(m - 1).copied().unwrap_or(Vec3::ZERO);
                    let mut c = 1.0;
                    for i in 1..=m {
                        c = c * (m + 1 - i) as f64 / i as f64;
                        let si = j.d.get(i - 1).map_or(0.0, |v| v.dot(normal));
                        let qm = if i == m {
                            w * (1.0 / s)
                        } else {
                            q.get(m - i - 1).copied().unwrap_or(Vec3::ZERO)
                        };
                        acc -= qm * (c * si);
                    }
                    if let Some(slot) = q.get_mut(m - 1) {
                        *slot = acc * (1.0 / s);
                    }
                }
                q.map(|v| v * k)
            }
        };
        d.iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
            .then_some(CurveJet { point, d })
    }
}

/// A curve under a [`Projection`], over the base curve's parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct ProjectedCurve {
    curve: Curve,
    projection: Projection,
}

impl ProjectedCurve {
    /// `curve` under `projection`.
    #[must_use]
    pub const fn new(curve: Curve, projection: Projection) -> Self {
        Self { curve, projection }
    }

    /// The base curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The projection.
    #[must_use]
    pub const fn projection(&self) -> &Projection {
        &self.projection
    }

    /// The point at `t`; `None` where it has no image ([`Projection::point`]).
    #[must_use]
    pub fn point(&self, t: f64) -> Option<Point3> {
        self.projection.point(self.curve.point(t))
    }

    /// The point and first `D` derivatives at `t`, the base curve's read from `side`;
    /// `None` where they have no image.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> Option<CurveJet<D>> {
        self.projection.jet(&self.curve.jet::<D>(t, side))
    }
}
