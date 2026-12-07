// Written for solidcorex. Apache-2.0.
//! The field the volume enclosure (`enclose`) takes the flux of: `(x_k - c) e_k`, one
//! coordinate axis `k` and one grid value `c` for the whole set of faces. Its divergence is
//! one whatever `k` and `c` are, so the flux through a closed boundary is its volume.
//!
//! The axis is the pin's choice (`mass::enclosure::Work::over_within`, #22577): `z`, unless
//! the set's box is elongated along `z` (its shorter side across `z` under half its `z`
//! side), then the shorter of `x` and `y`. A long shaft or lead screw along `z` then takes
//! `|x_k - c|` from its width, not its length: the strips' and caps' bounds, which grow with
//! it, and the cells' integrand, whose magnitude does, are as much narrower (no cancellation
//! of large `z` terms).
//!
//! Every reader takes the field in one turned frame: the cyclic permutation of the
//! coordinates that puts `k` last ([`Flux::turn`]), a rotation, so the right-handed cross
//! products the integrand reads keep their sign. With `k = z` it is the identity, so a set
//! not elongated along `z` is enclosed bit for bit as before.

use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Axis, Point3};

use crate::face::reference;

/// The axis the flux field points along, and the grid value it is taken from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Flux {
    /// The field's axis `k`.
    pub axis: Axis,
    /// The value `c` of `x_k` the field is zero at.
    pub at: f64,
}

impl Flux {
    /// The field along `z` from `at`.
    #[cfg(test)]
    pub(crate) fn z(at: f64) -> Self {
        Self { axis: Axis::Z, at }
    }

    /// The field for a set of faces whose edges' box is `b` (`None`: no edge, `z` from 0):
    /// the pin's axis, and `c` the box's middle on it, rounded to a power-of-two grid of
    /// the box's size (`face::reference`).
    pub(crate) fn of(b: Option<Extent3d>) -> Self {
        let Some(b) = b else {
            return Self {
                axis: Axis::Z,
                at: 0.0,
            };
        };
        let axis = axis_of(&b);
        let r = reference(b.mid(), b.max_length());
        Self { axis, at: r[axis] }
    }

    /// `[x, y, z]` in the turned frame: the cyclic permutation that puts the axis last.
    pub(crate) fn turn<T>(self, [x, y, z]: [T; 3]) -> [T; 3] {
        match self.axis {
            Axis::X => [y, z, x],
            Axis::Y => [z, x, y],
            Axis::Z => [x, y, z],
        }
    }

    /// A point's coordinate on the axis.
    pub(crate) fn coord(self, p: Point3) -> f64 {
        p[self.axis]
    }
}

/// The pin's axis for a box (#22577): `z`, or where the box is elongated along `z` (the
/// shorter of its `x` and `y` sides under half its `z` side) the shorter of `x` and `y`,
/// `x` on a tie. A side that is not finite keeps `z`.
fn axis_of(b: &Extent3d) -> Axis {
    let s = b.size();
    let (sx, sy, sz) = (s.x.abs(), s.y.abs(), s.z.abs());
    if !(sx.is_finite() && sy.is_finite() && sz.is_finite()) {
        return Axis::Z;
    }
    if sx.min(sy) < 0.5 * sz {
        if sy < sx { Axis::Y } else { Axis::X }
    } else {
        Axis::Z
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn boxed(x: f64, y: f64, z: f64) -> Extent3d {
        Extent3d::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(x, y, z)).unwrap()
    }

    #[test]
    fn the_axis_is_z_unless_the_box_is_long_along_z() {
        assert_eq!(axis_of(&boxed(1.0, 1.0, 1.0)), Axis::Z);
        assert_eq!(axis_of(&boxed(1.0, 1.0, 2.0)), Axis::Z, "at half, z stays");
        assert_eq!(axis_of(&boxed(1.0, 2.0, 2.1)), Axis::X);
        assert_eq!(axis_of(&boxed(2.0, 1.0, 2.1)), Axis::Y);
        assert_eq!(axis_of(&boxed(1.0, 1.0, 3.0)), Axis::X, "a tie takes x");
        assert_eq!(
            axis_of(&boxed(10.0, 1.0, 1.0)),
            Axis::Z,
            "long along x keeps z"
        );
        assert_eq!(Flux::of(None), Flux::z(0.0));
    }

    #[test]
    fn the_turn_is_a_rotation_with_the_axis_last() {
        for axis in Axis::ALL {
            let f = Flux { axis, at: 0.0 };
            let [a, b, c] = f.turn([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
            // The turned basis is right handed: a x b = c.
            let cross = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            assert_eq!(cross, c, "{axis:?}");
            let p = Point3::new(1.0, 2.0, 3.0);
            assert_eq!(f.turn([p.x, p.y, p.z])[2], f.coord(p), "{axis:?}");
        }
    }
}
