// Written for solidcorex. Apache-2.0.
//! What the turn rule reads of points, axes and sweeps, enclosed (row `PF10146`): far out along an
//! axis the coordinates' own rounding is as large as what is compared, and says nothing then.

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// `v` as it is stored.
pub(super) fn exactly(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The way from `o` to `p`, both as stored.
pub(super) fn from(o: Point3, p: Point3) -> Vec3<Ivl> {
    let d = Ivl::difference;
    Vec3::new(d(p.x, o.x), d(p.y, o.y), d(p.z, o.z))
}

/// The way from `o` as stored to the enclosed place `p`.
pub(super) fn reached(o: Point3, p: Vec3<Ivl>) -> Vec3<Ivl> {
    p - exactly(o.to_vec())
}

/// A direction square to an axis, whatever the rounding: the cross product of a trial direction
/// and the axis as stored, enclosed, never the trial direction itself. What lies along the axis adds
/// nothing to a projection on it but the width of its own rounding.
#[derive(Debug, Clone, Copy)]
pub(super) struct Across {
    n: Vec3<Ivl>,
    long: Ivl,
}

impl Across {
    /// The direction `trial × z`; `None` where it is not known to be one.
    pub(super) fn new(trial: Vec3, z: Vec3) -> Option<Self> {
        let n = exactly(trial).cross(exactly(z));
        let long = n.norm();
        (long.is_finite() && long.lo > 0.0).then_some(Self { n, long })
    }

    /// As near as may be to `e`, for the axis direction `z`.
    pub(super) fn near(e: Vec3, z: Vec3) -> Option<Self> {
        Self::new(z.cross(e), z)
    }

    /// How far `w` reaches along it.
    pub(super) fn along(&self, w: Vec3<Ivl>) -> Ivl {
        w.dot(self.n) / self.long
    }

    /// Whether `w` is shown to reach farther than `least` along it.
    pub(super) fn beyond(&self, w: Vec3<Ivl>, least: f64) -> bool {
        self.along(w).lo > least
    }

    /// Whether `w` is shown to reach no farther than `most` along it either way.
    pub(super) fn within(&self, w: Vec3<Ivl>, most: f64) -> bool {
        self.along(w).mag() <= most
    }
}

/// A trial direction from the axis through `o` along `z` to `p`: rounded, and evidence of nothing.
pub(super) fn trial(p: Point3, (o, z): (Point3, Vec3)) -> Vec3 {
    let square = |w: Vec3| w - z * w.dot(z);
    // the second takes off what the first one's rounding left along the axis
    square(square(p - o))
}

/// The place and the unit normal `S_u × S_v` of the sweep `s` at `uv`, by its definition, continued
/// past its range; `None` where they are not enclosed.
pub(super) fn place(s: &Surface, uv: Point2) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    let lines = p.pieces()?;
    let piece = |l: &scx_surface::Lines<'_>, x: f64| {
        let i = l.piece(x, Approach::Above)?;
        Some((l.get(i)?, l.get(i + 1)?))
    };
    let on = [piece(&lines[0], uv.x)?, piece(&lines[1], uv.y)?];
    let jet = p.partials_over_piece::<1>(on, [Ivl::from(uv.x), Ivl::from(uv.y)])?;
    let part = |i: usize, j: usize| jet.get(i, j).map(|[x, y, z]| Vec3::new(x, y, z));
    let n = part(1, 0)?.cross(part(0, 1)?).unit()?;
    let at = part(0, 0)?;
    (at.x.is_finite() && at.y.is_finite() && at.z.is_finite()).then_some((at, n))
}

/// Half the width of `x`, rounded up.
pub(super) fn rad(x: Ivl) -> f64 {
    (Ivl::from(x.hi) - Ivl::from(x.lo)).hi * 0.5
}
