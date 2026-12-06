// Written for solidcorex. Apache-2.0.
//! The apple and the lemon of one spindle torus ([`scx_surface::SpindlePart`]): the tube's
//! two closed parts, which meet only at the torus's two apexes on its axis. The pin builds
//! both as `Torus` and reads the pair as one torus whose tube ranges touch at their ends
//! (`coaxial`'s overlap of no width); here each is the procedural revolution of its arc
//! (scx-make's revolve, PF1067), so the pair is read from the two revolutions' circles.

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_num::vector3d::Vec3;
use scx_surface::{Definition, Surface};

use super::{Contact, Intersection, IntersectionPoint};

/// The least sine of the angle between the apple's and the lemon's generators at an apex
/// (`2 h R / r^2`, `h` the apex's height): past it the two surfaces stand apart by more
/// than the tolerance everywhere further than twice the tolerance from the apexes, and the
/// apex stands for the touch.
const APART: f64 = 0.5;

/// `a` over `ae` and `b` over `be` when they are the apple and the lemon of one spindle
/// torus within `tol`: the apexes in both extents, each a `Tangent` point ([`Intersection::Empty`]
/// where neither is). `None` for any other pair, one torus's same part twice (a coincident
/// overlap), or apexes whose generators meet at too fine an angle ([`APART`]).
pub(super) fn parts(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (ta, tb) = (Tube::of(a, ae, tol)?, Tube::of(b, be, tol)?);
    if ta.apple == tb.apple {
        return None;
    }
    let (big, small) = (ta.big, ta.small);
    let same = (ta.o - tb.o).length()
        + ta.z.cross(tb.z).length() * (big + small)
        + (tb.big - big).abs()
        + (tb.small - small).abs();
    if same > tol {
        return None;
    }
    let h = (small * small - big * big).sqrt();
    if 2.0 * h * big < APART * small * small {
        return None;
    }
    let reaches = |s: &Surface, e: &Extent2d, p: Point3| {
        let u = 0.5 * (e.x_min() + e.x_max());
        [e.y_min(), e.y_max()]
            .into_iter()
            .any(|v| (s.point(Point2::new(u, v)) - p).length() <= tol)
    };
    let points = [1.0, -1.0]
        .into_iter()
        .map(|side| ta.o + ta.z * (side * h))
        .filter(|&p| reaches(a, ae, p) && reaches(b, be, p))
        .map(|point| IntersectionPoint {
            point,
            contact: Contact::Tangent,
        })
        .collect();
    Some(Intersection::pieces(Vec::new(), points))
}

/// A procedural revolution of a circle that crosses its axis, read as a part of a spindle
/// torus within `tol` ([`scx_surface::Revolution::spindle_within`]: the circle's plane holds
/// the axis within it, as the pin's revolve snaps such a circle to its `Torus`).
struct Tube {
    /// The torus's centre on the axis, level with the circle's centre, and the axis.
    o: Point3,
    z: Vec3,
    /// `R` and `r`, `0 < R < r`.
    big: f64,
    small: f64,
    /// Whether the extent's middle is on the apple: the part whose tube centre is on its
    /// side of the axis (else the lemon, whose tube centre is across it).
    apple: bool,
}

impl Tube {
    fn of(s: &Surface, e: &Extent2d, tol: f64) -> Option<Self> {
        let Surface::Procedural(p) = s else {
            return None;
        };
        let Definition::Revolution(r) = p.definition() else {
            return None;
        };
        let v = r.spindle_within(tol)?;
        let (big, small) = (v.major().mm(), v.minor().mm());
        let (o, z) = (v.frame().origin(), v.frame().z().as_vec());
        // The extent's middle, in its meridian half-plane: on the apple it is `r` from the
        // tube centre `R` out along the half-plane, on the lemon from the one `R` back; the
        // two hold together only on the axis (the apexes).
        let q = s.point(e.mid()) - o;
        let h = q.dot(z);
        let rho = (q - z * h).length();
        let (off_apple, off_lemon) = (
            (fmath::hypot(rho - big, h) - small).abs(),
            (fmath::hypot(rho + big, h) - small).abs(),
        );
        let apple = off_apple <= tol && off_lemon > tol;
        let lemon = off_lemon <= tol && off_apple > tol;
        (apple || lemon).then_some(Self {
            o,
            z,
            big,
            small,
            apple,
        })
    }
}
