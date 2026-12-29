// Written for solidcorex. Apache-2.0.
//! Where nets read as a ring torus and a rod touch, asked of the nets themselves (PF5039).
//!
//! The surfaces read stand within a rounding of the nets, and so does the gap between them. Its least
//! place need not: beside a rod along a ring's flat circle the gap grows with the fourth power of the way
//! along the rod, so a lean of `3e-17` moves the contact by `5.5e-5`. No bound of the nets' distance from
//! what they are read as says anything of that. The slope of the gap does. Where it falls towards the
//! place from one side and rises from it on the other, each by more than its rounding, the nets are nearest
//! each other in between.
//!
//! The slope is read off the nets' normals at the feet of two points of the ring, one to either side
//! along the way the walls stand nearest each other. A point that is not quite its foot's shows by how far it
//! stands aside, and the turn of the walls over that is counted with the rounding.

use scx_brep::Face;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::BooleanError;
use crate::geom::{Side, surface_foot};

/// Whether `faces` are nearest each other within `within` of `at` along the ring's circle, where
/// `read` are the ring torus and the rod they are read as and `at` the touch those have (module docs).
/// `true` for any other pair of surfaces, which this does not ask about.
///
/// # Errors
///
/// [`surface_foot`]'s.
// perf: four feet for each touch of a ring and a rod of which one is a net, in a union alone.
pub(crate) fn placed(
    faces: [Face<'_>; 2],
    read: [&Surface; 2],
    at: Point3,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (ring, rod, sides) = match read {
        [Surface::Torus(t), Surface::Cylinder(c)] => (t, c, [Side::A, Side::B]),
        [Surface::Cylinder(c), Surface::Torus(t)] => (t, c, [Side::B, Side::A]),
        _ => return Ok(true),
    };
    let [ring_face, rod_face] = if sides[0] == Side::A {
        faces
    } else {
        let [x, y] = faces;
        [y, x]
    };
    let (frame, big, small) = (ring.frame(), ring.major().mm(), ring.minor().mm());
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let to = at - frame.origin();
    let angle = fmath::atan2(to.dot(y), to.dot(x));
    let (o, d) = (rod.frame().origin(), rod.frame().z().as_vec());
    // The ring's place at an angle nearest the rod's axis, and the way there.
    let near = |angle: f64| {
        let (sn, cs) = fmath::sin_cos(angle);
        let q = frame.origin() + (x * cs + y * sn) * big;
        let w = o - q;
        let n = (w - d * w.dot(d)).normalized()?.as_vec();
        Some((q + n * small, n))
    };
    let turn = within / big;
    let (Some(before), Some(after)) = (near(angle - turn), near(angle + turn)) else {
        return Ok(false);
    };
    let Some(along) = (after.0 - before.0).normalized() else {
        return Ok(false);
    };
    let bend = small.recip() + rod.radius().mm().recip();
    // The gap's slope along the circle, and how far off it may be.
    let mut slope = |(p, n): (Point3, Vec3)| {
        let (mut rise, mut off) = (0.0, gamma(64));
        for (face, side, sign) in [(ring_face, sides[0], 1.0), (rod_face, sides[1], -1.0)] {
            let (uv, foot, _) = surface_foot(face, side, p, budget, stop)?;
            let Some(m) = face.surface().normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let m = m.as_vec();
            let (up, miss) = (m.dot(n), p - foot);
            if up.abs() < 0.5 {
                return Ok(None);
            }
            rise += sign * m.dot(along.as_vec()) / up;
            off += 4.0 * bend * (miss - m * miss.dot(m)).length();
        }
        Ok::<_, BooleanError>(Some((rise, off)))
    };
    let (Some((falls, a)), Some((rises, b))) = (slope(before)?, slope(after)?) else {
        return Ok(false);
    };
    Ok(falls < -a && rises > b)
}
