// Written for solidcorex. Apache-2.0.
//! What kind of surface a NURBS surface is within a tolerance: a plane, a surface of
//! revolution (a cylinder, cone, sphere, torus or general profile), an extrusion or a ruled
//! surface (nurbs slice 20).
//!
//! | solidcore at the pin (`nurbs::srf_nurb`) | here |
//! |---|---|
//! | `Surface::surface_type` (`N_SrfType`), `SurfaceType`, `SurfaceKind` | [`NurbsSurface::shape`], [`SurfaceShape`] |
//! | `TypeFinder::plane` | [`SurfaceShape::Plane`] |
//! | `TypeFinder::revolution` | [`SurfaceShape::Revolution`] ([`Revolution`], [`Revolved`]) |
//! | `TypeFinder::ruled`, `curves_are_coincident` on the translated boundary | [`SurfaceShape::Ruled`] ([`Ruled`], [`Rulings`]) |
//! | the pin's `dir` | [`Revolution::circles_along`], [`Ruled::rulings_along`] |
//! | the pin's flat outputs `AA` .. `h`, `curA`, `curB` | the fields of each kind |
//!
//! The tests run in the pin's order, the first that passes answering: the plane, a
//! revolution whose circles run along `u`, then along `v`, rulings along `u`, then along `v`.
//!
//! - **Plane.** A plane is fitted to the four corner control points (their mean, and the mean
//!   of the corner normals); every control point is within the tolerance of it and the
//!   boundary rows within the tolerance of the segments between the corners. The surface
//!   lies in the convex hull of its control points, so this owes nothing.
//! - **Revolution.** The curves along the circles' direction at `2p + 1` stations per span of
//!   the other parameter (`p` its degree) are circles ([`NurbsCurve::shape`]), skipping those
//!   within [`MODEL_TOL`] of a point (a pole), whose centres lie within the tolerance of the
//!   line through their mean along the mean of their normals, whose normals are within it of
//!   that mean, and whose angles (degrees) are within it of their mean. The profile, the
//!   curve across at the start of the circles' parameter, then names the kind: a line a
//!   cylinder (both ends as far from the axis within the tolerance) or a cone, a circle a
//!   sphere (centred on the axis within the tolerance) or a torus, anything else a general
//!   revolution.
//! - **Ruled.** The curves along the rulings' direction at the same stations are lines. The
//!   boundary across at the start of the rulings' parameter moved by the mean ruling is the
//!   one at its end within the tolerance (homogeneous control points, the pin's
//!   `curves_are_coincident`) for an extrusion; otherwise the surface is ruled between them.
//!
//! The revolution and ruled tests read samples, as [`NurbsCurve::shape`] does, so they
//! carry [`Owed::SurfaceShapeSamples`]: a surface that passes is close to the kind at the
//! samples, not proved so between them.
//!
//! Deviations from the pin:
//! - A revolution test whose every station is a pole has no circle to read and does not
//!   pass; the pin divides by the count of none and goes on with NaN axes.
//! - A cylinder or cone whose profile line lies on the axis, so it has no radial direction,
//!   is not one; the pin answers the error of normalising the zero radial vector. The general
//!   revolution test follows.
//! - [`NurbsCurve::shape`] answers [`CurveShape::FreeForm`] where the pin's `get_type`
//!   errors (its module docs), so a profile the pin cannot read is a general revolution here,
//!   and a ruling it cannot read in its last test ends with no kind here and an error there.
//! - The boundaries of a ruled surface are the iso curves of [`NurbsSurface::iso`], at the
//!   domain's ends; the pin reads them at its first and last knots, the same on the clamped
//!   surfaces it builds.

use scx_num::cert::Owed;
use scx_nurbs::lines::{MODEL_TOL, distance_to_segment};
use scx_nurbs::{CurveShape, NurbsCurve, Planarity};

use crate::{NurbsSurface, ParamAxis, Result};

/// What [`NurbsSurface::shape`] recognised.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceShape {
    /// Every control point within the tolerance of a plane, the boundaries straight (the
    /// pin's `NL_NPLANE`). Owes nothing.
    Plane {
        /// The corner control points `P[0][0]`, `P[n][0]`, `P[n][m]`, `P[0][m]` (the pin's
        /// `AA`, `BB`, `CC`, `DD`).
        corners: [[f64; 3]; 4],
    },
    /// A surface of revolution.
    Revolution(Revolution),
    /// A ruled surface or an extrusion.
    Ruled(Ruled),
    /// None of them (the pin's `NL_NFREEFORM`).
    FreeForm,
}

/// A surface of revolution found by [`NurbsSurface::shape`].
#[derive(Debug, Clone, PartialEq)]
pub struct Revolution {
    /// The parameter the circles run along (the pin's `dir` for a sphere, torus or general
    /// revolution; for a cylinder or cone the pin gives the other).
    pub circles_along: ParamAxis,
    /// The mean of the circles' centres, on the axis (the pin's `AA` but for a cylinder or
    /// cone, where it is [`LineProfile::foot`]).
    pub axis_point: [f64; 3],
    /// The mean of the circles' normals, not normalised, as the pin's (`BB`).
    pub axis: [f64; 3],
    /// The mean angle the circles sweep, in degrees (`al`).
    pub angle: f64,
    /// What the profile makes it.
    pub revolved: Revolved,
    /// [`Owed::SurfaceShapeSamples`]: the answer rests on samples.
    pub owed: Owed,
}

/// The kind of a [`Revolution`], from its profile.
#[derive(Debug, Clone, PartialEq)]
pub enum Revolved {
    /// A straight profile with both ends as far from the axis within the tolerance (the
    /// pin's `NL_NCYLINDER`).
    Cylinder(LineProfile),
    /// A straight profile otherwise (`NL_NCONE`).
    Cone(LineProfile),
    /// A circular profile centred on the axis within the tolerance (`NL_NSPHERE`).
    Sphere(CircleProfile),
    /// A circular profile otherwise (`NL_NTORUS`).
    Torus(CircleProfile),
    /// Any other profile (`NL_NREVOLUTION`).
    General {
        /// The profile, the curve across the circles at the start of their parameter (the
        /// pin's `curA`).
        profile: NurbsCurve<3>,
        /// The normal of the plane the profile lies in within the tolerance (the pin's `CC`
        /// when the profile is planar).
        plane_normal: Option<[f64; 3]>,
    },
}

/// The straight profile of a cylinder or cone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineProfile {
    /// The profile's first control point (the pin's `curA`, a line from it).
    pub start: [f64; 3],
    /// Its last control point less the first.
    pub direction: [f64; 3],
    /// The foot of `start` on the axis (`AA`).
    pub foot: [f64; 3],
    /// The unit radial direction to the profile end further from the axis (`XX`).
    pub x_axis: [f64; 3],
    /// The unit `axis x x_axis` (`YY`, and `CC`).
    pub y_axis: [f64; 3],
    /// The distance between the feet of the profile's ends on the axis (`h`).
    pub height: f64,
    /// The distances of the profile's start and end from the axis (`r1`, `r2`).
    pub radii: [f64; 2],
}

/// The circular profile of a sphere or torus: the profile's [`CurveShape::Circle`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CircleProfile {
    /// The profile circle's centre (`DD`).
    pub center: [f64; 3],
    /// Its normal, not normalised (`CC`).
    pub normal: [f64; 3],
    /// Its unit x axis, to the profile's first control point (`XX`).
    pub x_axis: [f64; 3],
    /// Its y axis (`YY`).
    pub y_axis: [f64; 3],
    /// Its radius (`r1`).
    pub radius: f64,
    /// The angle it sweeps, in degrees (`ac`).
    pub angle: f64,
    /// The distance of its centre from the axis (`r2`): the torus's major radius.
    pub offset: f64,
}

/// A ruled surface found by [`NurbsSurface::shape`].
#[derive(Debug, Clone, PartialEq)]
pub struct Ruled {
    /// The parameter the rulings run along (the pin's `dir`).
    pub rulings_along: ParamAxis,
    /// The boundary across the rulings at the start of their parameter (the pin's `curA`).
    pub first: NurbsCurve<3>,
    /// What the rulings make it.
    pub rulings: Rulings,
    /// [`Owed::SurfaceShapeSamples`]: the answer rests on samples.
    pub owed: Owed,
}

/// The kind of a [`Ruled`] surface.
#[derive(Debug, Clone, PartialEq)]
pub enum Rulings {
    /// [`Ruled::first`] moved by `direction` is the other boundary within the tolerance (the
    /// pin's `NL_NEXTRUSION`).
    Extrusion {
        /// The mean of the rulings, first control point to last (`AA`; its length is `r1`).
        direction: [f64; 3],
    },
    /// Otherwise (`NL_NRULED`).
    Between {
        /// The boundary at the end of the rulings' parameter (`curB`).
        second: NurbsCurve<3>,
    },
}

/// What a test answered: the shape found, or go on to the next.
type Found = Option<SurfaceShape>;

impl NurbsSurface<3> {
    /// The kind of surface this is within `tolerance`: distances, radius differences and
    /// angle differences in degrees (the pin's `surface_type`; module docs).
    ///
    /// # Errors
    ///
    /// The errors of [`NurbsSurface::iso`] (an end of an unclamped domain).
    pub fn shape(&self, tolerance: f64) -> Result<SurfaceShape> {
        if let Some(found) = self.plane_shape(tolerance) {
            return Ok(found);
        }
        for along in [ParamAxis::U, ParamAxis::V] {
            if let Some(found) = self.revolution_shape(along, tolerance)? {
                return Ok(found);
            }
        }
        for along in [ParamAxis::U, ParamAxis::V] {
            if let Some(found) = self.ruled_shape(along, tolerance)? {
                return Ok(found);
            }
        }
        Ok(SurfaceShape::FreeForm)
    }

    /// The plane test (the pin's `TypeFinder::plane`).
    fn plane_shape(&self, tolerance: f64) -> Found {
        let net = self.points();
        let rows: Vec<&[[f64; 3]]> = net.rows().collect();
        let (first, last) = (rows.first()?, rows.last()?);
        let (p1, p4) = (*first.first()?, *first.last()?);
        let (p2, p3) = (*last.first()?, *last.last()?);
        let (v1, v2, v3, v4) = (sub(p2, p1), sub(p3, p2), sub(p4, p3), sub(p1, p4));
        let mut normals = [cross(v4, v1), cross(v1, v2), cross(v2, v3), cross(v3, v4)];
        // The longest corner normal, the first of equals as the pin's.
        let mut a = [0.0; 3];
        let mut max = f64::NEG_INFINITY;
        for n in normals {
            let f = norm(n);
            if f > max {
                max = f;
                a = n;
            }
        }
        // A NaN norm is never taken, so `max` is a number.
        if max < MODEL_TOL {
            return None;
        }
        for n in &mut normals {
            if dot(a, *n) < 0.0 {
                *n = scale(*n, -1.0);
            }
        }
        let pa = scale(add(add(p1, p2), add(p3, p4)), 0.25);
        let na = unit(scale(
            add(add(normals[0], normals[1]), add(normals[2], normals[3])),
            0.25,
        ))?;
        let off = -dot(pa, na);
        if !net
            .points()
            .iter()
            .all(|&q| (dot(na, q) + off).abs() <= tolerance)
        {
            return None;
        }
        let straight = |pts: Vec<[f64; 3]>, a: [f64; 3], b: [f64; 3]| {
            pts.into_iter()
                .all(|q| distance_to_segment(q, a, b) <= tolerance)
        };
        let column = |j: usize| rows.iter().filter_map(|r| r.get(j).copied()).collect();
        let m = first.len().saturating_sub(1);
        if !(straight(column(0), p1, p2)
            && straight(column(m), p4, p3)
            && straight(first.to_vec(), p1, p4)
            && straight(last.to_vec(), p2, p3))
        {
            return None;
        }
        Some(SurfaceShape::Plane {
            corners: [p1, p2, p3, p4],
        })
    }

    /// The revolution test with circles along `along` (the pin's `TypeFinder::revolution`).
    fn revolution_shape(&self, along: ParamAxis, tolerance: f64) -> Result<Found> {
        let across = along.opposite();
        let mut circles = Vec::new();
        for t in self.stations(across) {
            let curve = self.iso(across, t)?;
            if curve.is_degenerate(MODEL_TOL) {
                continue;
            }
            let CurveShape::Circle {
                center,
                normal,
                angle,
                ..
            } = curve.shape(tolerance)
            else {
                return Ok(None);
            };
            circles.push((center, normal, angle));
        }
        if circles.is_empty() {
            return Ok(None);
        }
        let f = 1.0 / circles.len() as f64;
        let (mut pa, mut na, mut aa) = ([0.0; 3], [0.0; 3], 0.0);
        for &(c, n, a) in &circles {
            pa = add(pa, c);
            na = add(na, n);
            aa += a;
        }
        let (pa, na, aa) = (scale(pa, f), scale(na, f), f * aa);
        let Some(axis) = unit(na).filter(|_| norm(na) >= tolerance) else {
            return Ok(None);
        };
        let foot = |p: [f64; 3]| add(pa, scale(axis, dot(sub(p, pa), axis)));
        if !circles.iter().all(|&(c, n, a)| {
            dist(c, foot(c)) <= tolerance && dist(n, na) <= tolerance && (aa - a).abs() <= tolerance
        }) {
            return Ok(None);
        }
        let profile = self.iso(along, self.domain_ends(along)[0])?;
        let revolved = match profile.shape(tolerance) {
            CurveShape::Line {
                start, direction, ..
            } => {
                let end = add(start, direction);
                let (f1, f2) = (foot(start), foot(end));
                let radii = [dist(f1, start), dist(f2, end)];
                let radial = if radii[0] > radii[1] {
                    sub(start, f1)
                } else {
                    sub(end, f2)
                };
                let (Some(x_axis), Some(y_axis)) = (unit(radial), unit(cross(na, radial))) else {
                    return Ok(Some(general(along, pa, na, aa, profile, tolerance)));
                };
                let line = LineProfile {
                    start,
                    direction,
                    foot: f1,
                    x_axis,
                    y_axis,
                    height: dist(f1, f2),
                    radii,
                };
                if (radii[0] - radii[1]).abs() < tolerance {
                    Revolved::Cylinder(line)
                } else {
                    Revolved::Cone(line)
                }
            }
            CurveShape::Circle {
                center,
                normal,
                x_axis,
                y_axis,
                radius,
                angle,
                ..
            } => {
                let offset = dist(center, foot(center));
                let circle = CircleProfile {
                    center,
                    normal,
                    x_axis,
                    y_axis,
                    radius,
                    angle,
                    offset,
                };
                if offset < tolerance {
                    Revolved::Sphere(circle)
                } else {
                    Revolved::Torus(circle)
                }
            }
            CurveShape::FreeForm => {
                return Ok(Some(general(along, pa, na, aa, profile, tolerance)));
            }
        };
        Ok(Some(SurfaceShape::Revolution(Revolution {
            circles_along: along,
            axis_point: pa,
            axis: na,
            angle: aa,
            revolved,
            owed: Owed::SurfaceShapeSamples,
        })))
    }
}

/// A general revolution of `profile` (the pin's free-form profile branch).
fn general(
    along: ParamAxis,
    axis_point: [f64; 3],
    axis: [f64; 3],
    angle: f64,
    profile: NurbsCurve<3>,
    tolerance: f64,
) -> SurfaceShape {
    let plane_normal = match profile.planarity(tolerance) {
        Planarity::Flat { normal, .. } => Some(normal),
        Planarity::NotFlat { .. } | Planarity::NoPlane => None,
    };
    SurfaceShape::Revolution(Revolution {
        circles_along: along,
        axis_point,
        axis,
        angle,
        revolved: Revolved::General {
            profile,
            plane_normal,
        },
        owed: Owed::SurfaceShapeSamples,
    })
}

impl NurbsSurface<3> {
    /// The ruled test with rulings along `along` (the pin's `TypeFinder::ruled`).
    fn ruled_shape(&self, along: ParamAxis, tolerance: f64) -> Result<Found> {
        let across = along.opposite();
        let stations = self.stations(across);
        let mut sum = [0.0; 3];
        for &t in &stations {
            let CurveShape::Line { direction, .. } = self.iso(across, t)?.shape(tolerance) else {
                return Ok(None);
            };
            sum = add(sum, direction);
        }
        if stations.is_empty() {
            return Ok(None);
        }
        let [a, b] = self.domain_ends(along);
        let first = self.iso(along, a)?;
        let second = self.iso(along, b)?;
        let direction = scale(sum, 1.0 / stations.len() as f64);
        let rulings = if coincident_moved(&first, direction, &second, tolerance) {
            Rulings::Extrusion { direction }
        } else {
            Rulings::Between { second }
        };
        Ok(Some(SurfaceShape::Ruled(Ruled {
            rulings_along: along,
            first,
            rulings,
            owed: Owed::SurfaceShapeSamples,
        })))
    }

    /// The domain's ends along `axis`.
    fn domain_ends(&self, axis: ParamAxis) -> [f64; 2] {
        let (lo, hi) = self.knot_vector(axis).ends();
        [lo, hi]
    }

    /// The pin's stations along `axis`: `2p + 1` evenly spaced in each span of the domain
    /// (`p` the degree along `axis`), the ends shared.
    fn stations(&self, axis: ParamAxis) -> Vec<f64> {
        let [lo, hi] = self.domain_ends(axis);
        let mut breaks: Vec<f64> = self
            .knots(axis)
            .iter()
            .copied()
            .filter(|&k| lo <= k && k <= hi)
            .collect();
        breaks.dedup();
        let kh = 2 * self.degree(axis);
        let mut out = Vec::new();
        for (index, pair) in breaks.windows(2).enumerate() {
            let &[l, r] = pair else { continue };
            let step = (r - l) / kh as f64;
            for k in usize::from(index > 0)..=kh {
                out.push(if k == kh { r } else { l + k as f64 * step });
            }
        }
        out
    }
}

/// Whether `a` moved by `by` has every homogeneous control point within `tolerance` of
/// `b`'s (the pin's `curves_are_coincident` on curves already compatible: the boundaries of
/// one surface share its knots and weights' layout).
fn coincident_moved(a: &NurbsCurve<3>, by: [f64; 3], b: &NurbsCurve<3>, tolerance: f64) -> bool {
    if a.knots() != b.knots() || a.points().len() != b.points().len() {
        return false;
    }
    let ones = || core::iter::repeat(1.0);
    let wa: Vec<f64> = a
        .weights()
        .map_or_else(|| ones().take(a.points().len()).collect(), <[f64]>::to_vec);
    let wb: Vec<f64> = b
        .weights()
        .map_or_else(|| ones().take(b.points().len()).collect(), <[f64]>::to_vec);
    let mut most = -1.0_f64;
    for (((&p, &q), &w), &v) in a.points().iter().zip(b.points()).zip(&wa).zip(&wb) {
        let (hp, hq) = (scale(add(p, by), w), scale(q, v));
        let d = sub(hp, hq);
        most = most.max((dot(d, d) + (w - v) * (w - v)).sqrt());
    }
    most < tolerance
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    a.map(|x| x * s)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let d = norm(a);
    let inv = 1.0 / d;
    (d > 0.0 && inv.is_finite()).then(|| scale(a, inv))
}
