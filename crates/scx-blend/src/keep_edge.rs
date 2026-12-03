// Written for solidcorex. Apache-2.0.
//! The geometry of the "keep edge" round (row `LP1-NG6`, the pin's `blend::keep_edge_section`):
//! a concave round taller than the wall it rises on, ending on the wall's top edge instead of
//! running on past it. A caller reads the wall's faces and builds the prism; the measurements
//! it decides on are here.
//!
//! In the section square to a straight edge, with the floor along x, the wall's top edge at
//! `T = (tx, h)` and the wall rising from the origin, the section is the arc of the circle of
//! radius `R` centred at `(tx + c, R)`, `c = sqrt(R^2 - (R - h)^2)`, from its lowest point
//! `(tx + c, 0)` round to `T` ([`round_section`]).
//!
//! Every measurement is a closed form on the faces' directions. Where the pin returns a
//! sentinel or a default (a unit vector or a prism span of the wrong sign) this refuses with
//! its cause ([`KeepEdgeError`]). Two measurements are exact where the pin samples: the arc
//! clears the wall when the minimum of its signed distance to the wall's line, a sinusoid in
//! the arc's angle, is not below the tolerance ([`arc_clears_wall`]); and a wall as high as the
//! diameter is a half circle, not a refusal ([`round_section`]).

use core::fmt;

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// A wall that rises less than this per unit of its direction off the floor, or a floor that
/// runs less than this off the wall, is not a concave corner.
const CONCAVE: f64 = 1e-9;
/// A cross product shorter than this is parallel (of unit vectors).
const PARALLEL: f64 = 1e-6;
/// A normal whose component along another is above this is not square to it.
const SQUARE: f64 = 1e-6;

/// Why a keep-edge measurement is not made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum KeepEdgeError {
    /// The two points coincide (or are not finite): there is no direction between them.
    NoDirection,
    /// The corner is not concave: the wall must rise from the floor, and the floor run off
    /// the wall's outer side.
    NotConcave,
    /// The radius is not positive and finite, or the wall's height is not within `0..=2R`:
    /// no circle of that radius is tangent to the floor and through the top edge.
    NoCircle,
    /// The edge lies in the section plane (it is not square to it): the prism has no extent
    /// along it.
    EdgeInSectionPlane,
}

impl fmt::Display for KeepEdgeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoDirection => write!(f, "the points have no direction between them"),
            Self::NotConcave => write!(f, "the wall does not rise from the floor concavely"),
            Self::NoCircle => write!(
                f,
                "no circle of the radius touches the floor and the top edge"
            ),
            Self::EdgeInSectionPlane => write!(f, "the edge lies in the section plane"),
        }
    }
}

impl core::error::Error for KeepEdgeError {}

/// The unit direction from `a` to `b`.
///
/// # Errors
///
/// [`KeepEdgeError::NoDirection`] where they coincide or are not finite.
#[inline]
pub fn unit_between(a: Point3, b: Point3) -> Result<UnitVec3, KeepEdgeError> {
    (b - a).normalized().ok_or(KeepEdgeError::NoDirection)
}

/// The wall's lean against the floor in the section square to the edge: its direction's
/// components along the floor (`wx`) and along the floor's normal (`wy`, positive).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lean {
    /// The wall's direction along the floor's direction into the floor.
    pub wx: f64,
    /// The wall's direction along the floor's normal; the wall's rise per unit of it.
    pub wy: f64,
}

impl Lean {
    /// The wall's lean: `w_dir` is its direction square to the edge (into the wall), `f_dir`
    /// the floor's (into the floor), `nf` the floor's normal and `nw` the wall's.
    ///
    /// # Errors
    ///
    /// [`KeepEdgeError::NotConcave`] where the wall does not rise from the floor on its outer
    /// side, or the floor does not run off the wall's.
    #[inline]
    pub fn new(
        f_dir: UnitVec3,
        w_dir: UnitVec3,
        nf: UnitVec3,
        nw: UnitVec3,
    ) -> Result<Self, KeepEdgeError> {
        let (wx, wy) = (
            w_dir.as_vec().dot(f_dir.as_vec()),
            w_dir.as_vec().dot(nf.as_vec()),
        );
        if wy <= CONCAVE || f_dir.as_vec().dot(nw.as_vec()) <= CONCAVE {
            return Err(KeepEdgeError::NotConcave);
        }
        Ok(Self { wx, wy })
    }

    /// The height above the floor of point `p`, where the wall (from the edge point `a`, in
    /// direction `w_dir`) is measured.
    #[must_use]
    #[inline]
    pub fn height(self, a: Point3, p: Point3, w_dir: UnitVec3) -> f64 {
        (p - a).dot(w_dir.as_vec()) * self.wy
    }
}

/// The wall's top edge `t0`..`t1` measured from the edge point `a`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TopEdge {
    /// The distance up the wall of the near end of the top edge.
    pub length: f64,
    /// The far end's distance up the wall.
    pub level: f64,
    /// Whether the top edge is parallel to the edge (`along` is its unit direction).
    pub parallel: bool,
}

impl TopEdge {
    /// The wall's top edge from `t0` to `t1`, the wall rising in `w_dir` from the edge point
    /// `a`.
    ///
    /// # Errors
    ///
    /// [`KeepEdgeError::NoDirection`] where it has no direction.
    #[inline]
    pub fn new(
        a: Point3,
        t0: Point3,
        t1: Point3,
        w_dir: UnitVec3,
        along: UnitVec3,
    ) -> Result<Self, KeepEdgeError> {
        // The top edge's direction is `d / |d|`: parallel to `along` where `|d x along|` is at
        // most `PARALLEL |d|`, which squared needs no root or division.
        let d = t1 - t0;
        let d2 = d.length_squared();
        if !(d2 > 0.0 && d2.is_finite()) {
            return Err(KeepEdgeError::NoDirection);
        }
        Ok(Self {
            length: (t0 - a).dot(w_dir.as_vec()),
            level: (t1 - a).dot(w_dir.as_vec()),
            parallel: d.cross(along.as_vec()).length_squared() <= PARALLEL * PARALLEL * d2,
        })
    }
}

/// The round's section: the wall's top edge at `(tx, h)`, the circle of radius `r` tangent to
/// the floor through it, centred at `(cx, r)`, reaching round from `(cx, 0)` by the angle
/// `theta`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Section {
    /// The wall's height.
    pub h: f64,
    /// The top edge's distance along the floor from the wall's foot.
    pub tx: f64,
    /// The run from the top edge to the contact point.
    pub c: f64,
    /// The circle's centre along the floor.
    pub cx: f64,
    /// The angle the arc sweeps from its lowest point to the top edge, in `0..=pi`.
    pub theta: f64,
}

impl Section {
    /// The section of the round of radius `r` over a wall whose top edge is `length` up it,
    /// leaning `lean`.
    ///
    /// # Errors
    ///
    /// [`KeepEdgeError::NoCircle`] where `r` is not positive and finite, or the height is
    /// outside `0..=2r` (as high as the diameter is the half circle, `theta = pi`).
    pub fn new(length: f64, lean: Lean, r: f64) -> Result<Self, KeepEdgeError> {
        let h = length * lean.wy;
        let tx = length * lean.wx;
        let c2 = r * r - (r - h) * (r - h);
        // `!(..)` so that NaN refuses.
        if !(r > 0.0 && r.is_finite() && c2 >= 0.0) {
            return Err(KeepEdgeError::NoCircle);
        }
        let c = c2.sqrt();
        Ok(Self {
            h,
            tx,
            c,
            cx: tx + c,
            theta: fmath::atan2(c, r - h),
        })
    }

    /// Whether the arc (radius `r`) stays on the air side of the wall's plane, the wall
    /// leaning `lean`, to within `tol`.
    ///
    /// The signed distance (times the wall's direction's length) of the arc's point at angle
    /// `a` is `cx wy - r wx + r m cos(a + b)`, `m = |(wx, wy)|`, `b = atan2(wx, wy)`: its
    /// least over the arc's angles `-pi/2 - theta..=-pi/2` is at an end or, where the arc
    /// reaches it, at `a + b = pi` (mod `2 pi`), where it is `cx wy - r wx - r m`.
    #[must_use]
    pub fn clears_wall(&self, lean: Lean, r: f64, tol: f64) -> bool {
        use core::f64::consts::{FRAC_PI_2, PI, TAU};
        let (wx, wy) = (lean.wx, lean.wy);
        let m = fmath::hypot(wx, wy);
        let at = |a: f64| (self.cx + r * fmath::cos(a)) * wy - (r + r * fmath::sin(a)) * wx;
        let (lo, hi) = (-FRAC_PI_2 - self.theta, -FRAC_PI_2);
        let low_point = PI - fmath::atan2(wx, wy);
        let k = ((lo - low_point) / TAU).ceil();
        let inside = low_point + k * TAU <= hi;
        let least = if inside {
            self.cx * wy - r * wx - r * m
        } else {
            at(lo).min(at(hi))
        };
        least >= -tol
    }
}

/// The prism's extent along the edge, in the section plane's normal `f_dir x nf`, from the
/// edge point `a` to `b`, widened by `margin_a` past `a` and `margin_b` past `b` (in the
/// direction of the edge `along`).
///
/// # Errors
///
/// [`KeepEdgeError::EdgeInSectionPlane`] where `along` is square to the plane's normal (or
/// not finite).
#[inline]
pub fn prism_span(
    a: Point3,
    b: Point3,
    f_dir: UnitVec3,
    nf: UnitVec3,
    along: UnitVec3,
    margin_a: f64,
    margin_b: f64,
) -> Result<Extent1d, KeepEdgeError> {
    let n = f_dir.as_vec().cross(nf.as_vec());
    let d = n.dot(along.as_vec());
    // `!(..)` so that NaN refuses.
    if !(d != 0.0) {
        return Err(KeepEdgeError::EdgeInSectionPlane);
    }
    let sign = d.signum();
    let s_b = (b - a).dot(n) + sign * margin_b;
    let s_a = -sign * margin_a;
    Extent1d::spanning(s_a, s_b).ok_or(KeepEdgeError::EdgeInSectionPlane)
}

/// How the prism ends at an end face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PrismEnd {
    /// A flat face square to the edge: the prism ends in its plane.
    Square,
    /// An upright face: the prism runs on and is kept within the floor's outline.
    Upright,
    /// A face tilted against the floor's normal: not supported.
    Tilted,
}

/// The end of a flat end face of normal `n`, on a floor of normal `nf`, along an edge
/// `along`.
#[must_use]
#[inline]
pub fn plane_end(n: UnitVec3, nf: UnitVec3, along: UnitVec3) -> PrismEnd {
    if n.as_vec().dot(nf.as_vec()).abs() > SQUARE {
        PrismEnd::Tilted
    } else if n.as_vec().cross(along.as_vec()).length_squared() <= PARALLEL * PARALLEL {
        PrismEnd::Square
    } else {
        PrismEnd::Upright
    }
}

/// Whether a cylinder with frame axes `x_axis`, `y_axis` is about the floor's normal `nf`
/// (an upright end).
#[must_use]
#[inline]
pub fn cylinder_is_upright(x_axis: UnitVec3, y_axis: UnitVec3, nf: UnitVec3) -> bool {
    let axis: Vec3 = x_axis.as_vec().cross(y_axis.as_vec());
    axis.cross(nf.as_vec()).length_squared() <= PARALLEL * PARALLEL
}
