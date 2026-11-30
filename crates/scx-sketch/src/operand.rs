// Written for solidcorex. Apache-2.0.
//! Building residual operands from sketch planes ([`Frame`]): points of a plane, its normal,
//! three points on a circle, and whether two planes are one.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::ring::Ring;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::scalar::Scalar as _;

/// The point at plane coordinates `uv` of `frame`: `origin + u x + v y`.
#[must_use]
pub fn plane_point(frame: &Frame, uv: Point2) -> Point3 {
    frame.origin() + *frame.x() * uv.x + *frame.y() * uv.y
}

/// The normal of `frame`'s plane, its z axis (`x × y`).
#[must_use]
pub fn plane_normal(frame: &Frame) -> UnitVec3 {
    frame.z()
}

/// Three points a third of a turn apart on the circle of `radius` about the plane point
/// `centre` of `frame`, the first at the angle `from` (radians, from the frame's x axis
/// towards its y axis).
#[must_use]
pub fn circle_points(frame: &Frame, centre: Point2, radius: f64, from: f64) -> [Point3; 3] {
    [0.0, 1.0, 2.0].map(|k| {
        let (s, c) = fmath::sin_cos(from + k * TAU / 3.0);
        plane_point(
            frame,
            Point2::new(centre.x + radius * c, centre.y + radius * s),
        )
    })
}

/// Three points on the circle of an arc of `frame`'s plane about `centre`, the first the
/// arc's `start` (to rounding).
#[must_use]
pub fn arc_circle_points(frame: &Frame, centre: Point2, start: Point2) -> [Point3; 3] {
    let (dx, dy) = (start.x - centre.x, start.y - centre.y);
    circle_points(frame, centre, fmath::hypot(dx, dy), fmath::atan2(dy, dx))
}

/// Whether the planes of `a` and `b` are one within `resolution` over a sketch of extent
/// `reach`: `b`'s origin within the resolution of `a`'s plane once the tilt between the
/// normals is carried across the reach, `|(o_b - o_a)·n_a| + reach |n_a × n_b| <= res`.
/// Normals facing either way count as one plane.
#[must_use]
pub fn same_plane(a: &Frame, b: &Frame, resolution: Resolution, reach: Length) -> bool {
    let (na, nb) = (*a.z(), *b.z());
    let height = (b.origin() - a.origin()).dot(na).abs();
    let tilt = na.cross(nb);
    let tilt = f64::hypot3(tilt.x, tilt.y, tilt.z);
    height + reach.mm().abs() * tilt <= resolution.zone().mm()
}

/// A point of `f64`s as a point of the ring `T` (constants, no derivatives).
#[must_use]
pub fn lift<T: Ring>(p: Point3) -> Point3<T> {
    p.map(T::lift)
}

/// A vector of `f64`s as a vector of the ring `T`.
#[must_use]
pub fn lift_vec<T: Ring>(v: Vec3) -> Vec3<T> {
    v.map(T::lift)
}
