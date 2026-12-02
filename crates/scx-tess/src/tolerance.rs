// Written for solidcorex. Apache-2.0.
//! [`MeshTolerance`]: how closely a display or export mesh follows the exact surfaces, the
//! pin's options, and the [`TessSpec`] they make for a body of a given size.

use core::f64::consts::PI;

use scx_brep::{Brep, EdgeShape};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{TessError, TessRefusal};
use crate::spec::TessSpec;

/// The most one facet of a display mesh turns (radians): a curved face or edge is divided
/// until no facet spans more of it than this, however small its radius is beside the body
/// (above [`DISPLAY_ANGLE_FLOOR`]). 20 degrees: a quarter turn is drawn with at least five
/// facets, a full circle with at least 18.
pub const DISPLAY_ANGLE: f64 = PI / 9.0;

/// The sag, as a fraction of the chord, below which the angle no longer divides a facet: at
/// [`DISPLAY_ANGLE`] and a chord of 1/1000 of the body, a radius under about 1/15000 of the
/// body gets fewer facets than the angle asks for ([`TessSpec::with_angle_floor`]).
pub const DISPLAY_ANGLE_FLOOR: f64 = 1e-3;

/// The finest angle a mesh tolerance divides by (one degree).
pub const MIN_DISPLAY_ANGLE: f64 = PI / 180.0;

/// How closely a mesh follows the exact surfaces: the pin's options, made into a
/// [`TessSpec`] by [`MeshTolerance::spec`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeshTolerance {
    /// The farthest a facet or an edge segment may stand off the surface or curve it stands
    /// for (mm). Never finer than a millionth of the body.
    pub chord: f64,
    /// The most a facet may turn (radians, at least one degree) where its turn sags above
    /// [`DISPLAY_ANGLE_FLOOR`] of `chord`; `None`: `chord` alone.
    pub angle: Option<f64>,
}

impl MeshTolerance {
    /// `chord` alone.
    #[must_use]
    pub const fn chord(chord: f64) -> Self {
        Self { chord, angle: None }
    }

    /// What a viewport draws: `chord`, and no facet turning more than [`DISPLAY_ANGLE`], so
    /// small radii on a large body look round too.
    #[must_use]
    pub const fn display(chord: f64) -> Self {
        Self {
            chord,
            angle: Some(DISPLAY_ANGLE),
        }
    }

    /// The display mesh of a body of size `size` (its [`extent`]): 1/1000 of it, at least
    /// 1 µm, at [`DISPLAY_ANGLE`].
    #[must_use]
    pub fn display_of(size: f64) -> Self {
        Self::display((size * 1e-3).max(1e-3))
    }

    /// For export to a mesh format (STL, 3MF, OBJ) of a body of size `size`: 1/5000 of it,
    /// at least 1 µm, the chord alone.
    #[must_use]
    pub fn export_of(size: f64) -> Self {
        Self::chord((size * 2e-4).max(1e-3))
    }

    /// A provisional preview of a body of size `size`, finer with `detail` (1 to 8, a value
    /// outside taken as the nearer end): a hundredth of the body over `detail`, at least
    /// 1 µm, at [`DISPLAY_ANGLE`].
    #[must_use]
    pub fn preview(size: f64, detail: usize) -> Self {
        // Exact: the clamped value is at most 8.
        let detail = detail.clamp(1, 8) as f64;
        Self::display((size * 0.01 / detail).max(1e-3))
    }

    /// The spec for a body of size `size` and resolution `resolution`: the chord, raised to
    /// a millionth of `size`; the angle, raised to [`MIN_DISPLAY_ANGLE`], binding where its
    /// turn sags above [`DISPLAY_ANGLE_FLOOR`] of that chord.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Chord`] for a chord that is not finite and positive, or not above the
    /// resolution's zone (the pin reads one that is not finite or positive as 0.05 mm; there
    /// is no default here); [`TessRefusal::Angle`] for an angle that is not finite and
    /// positive (the pin drops it).
    pub fn spec(&self, size: f64, resolution: Resolution) -> Result<TessSpec, TessError> {
        if !(self.chord.is_finite() && self.chord > 0.0) {
            return Err(TessError::Refused(TessRefusal::Chord { value: self.chord }));
        }
        // A size that is not finite raises nothing: `max` keeps the chord.
        let floor = if size.is_finite() { size * 1e-6 } else { 0.0 };
        let chord = self.chord.max(floor);
        let spec = TessSpec::new(Length::from_mm(chord), resolution)?;
        let Some(a) = self.angle else {
            return Ok(spec);
        };
        // Checked as asked first: `max` would read a NaN as the least angle.
        spec.with_angle(a)?
            .with_angle(a.max(MIN_DISPLAY_ANGLE))?
            .with_angle_floor(Length::from_mm(chord * DISPLAY_ANGLE_FLOOR))
    }

    /// The spec for `body`: [`MeshTolerance::spec`] at its [`extent`] and resolution.
    ///
    /// # Errors
    ///
    /// As [`MeshTolerance::spec`].
    pub fn spec_for(&self, body: &Brep) -> Result<TessSpec, TessError> {
        self.spec(extent(body), body.resolution())
    }

    /// A key that tells tolerances apart bit for bit, for keeping meshes made at each.
    #[must_use]
    pub fn key(&self) -> (u64, u64) {
        (
            self.chord.to_bits(),
            self.angle.map_or(u64::MAX, f64::to_bits),
        )
    }
}

/// A body's size (mm): twice the largest distance of a point from the points' centroid,
/// over its vertices and each edge's points at a quarter, a half and three quarters of its
/// interval. Unlike a box diagonal it does not change when the body is turned, so a placed
/// copy meshes like the original; the edges count, so a sphere closed along a seam is not
/// two poles' distance across. Zero for a body with no point.
#[must_use]
pub fn extent(body: &Brep) -> f64 {
    let mut points: Vec<Point3> = body.vertices().map(scx_brep::Vertex::point).collect();
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let (t0, t1) = (interval.min(), interval.max());
            points.extend((1..4).map(|i| curve.point(t0 + (t1 - t0) * f64::from(i) / 4.0)));
        }
    }
    points.retain(|p| p.is_finite());
    if points.is_empty() {
        return 0.0;
    }
    let sum = points
        .iter()
        .fold(Vec3::ZERO, |a, p| a + Vec3::new(p.x, p.y, p.z));
    let c = sum * (1.0 / points.len() as f64);
    let c = Point3::new(c.x, c.y, c.z);
    2.0 * points.iter().map(|p| (*p - c).length()).fold(0.0, f64::max)
}
