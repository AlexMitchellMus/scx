// Written for solidcorex. Apache-2.0.
//! The apple and the lemon of one spindle torus ([`scx_surface::SpindlePart`]): the tube's
//! two closed parts, which meet only at the torus's two apexes on its axis. The pin builds
//! both as `Torus` and reads the pair as one torus whose tube ranges touch at their ends
//! (`coaxial`'s overlap of no width); here each is the procedural revolution of its arc
//! (scx-make's revolve, PF1067), so the pair is read from the two revolutions' circles.
//!
//! A plane through the axis of one part ([`plane`]) cuts it along meridians: the pin's
//! `Torus` gives the torus's two meridian circles there, and so does the part read as its
//! spindle torus (PF1529).
//!
//! A cylinder that carries one end meridian of a part straight on ([`end_cylinder`]: its axis
//! square to the meridian's plane through the circle's centre, of the tube's radius, ending
//! on the plane away from the part, as a straight leg on a bend) meets the part along that
//! meridian alone, tangent (PF1551).

use core::f64::consts::{PI, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::{Closed, Definition, Plane, Surface};

use super::Contact::Transversal;
use super::clip::{Axes, Clip, Part, Raw, Shape, Side, Spindle};
use super::coaxial::{Form, Meet, Revolution, line_circle};
use super::section::{Found, Order, clipped};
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
    /// The torus's frame ([`scx_surface::SpindleView::frame`]).
    frame: Frame,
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
            frame: *v.frame(),
            o,
            z,
            big,
            small,
            apple,
        })
    }
}

/// `s` over `se` cut by `plane` over `pe`, when `s` is one part of a spindle torus within
/// `tol` (a procedural revolution read as [`Tube`] reads it) and the plane holds the torus's
/// axis within `tol` over the tube's height: the torus's two meridian circles in the plane,
/// centred `R` either way from the axis along it and of radius `r`. Each circle is the
/// apple's on its centre's side of the axis and the lemon's across it; the part's arcs are
/// kept, clipped to both extents (the pin reads such a revolve as its `Torus`, whose plane
/// section through the axis is these meridians). The circles lie in the plane through the
/// torus's axis, within `tol` of `plane`.
///
/// `None` for any other surface, a generator reaching across the axis, or a plane leaning
/// off the axis.
pub(super) fn plane(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Closed<Intersection>> {
    let tube = Tube::of(s, se, tol)?;
    let axes = Axes::new(&tube.frame, Sense::Forward);
    let n = *plane.frame().z();
    let [nx, ny, nz] = axes.local_vec(n);
    let lean = fmath::hypot(nx, ny);
    let d = n.dot(plane.frame().origin() - axes.o);
    // Through the axis: off it by `d` at the torus's centre and by `nz` per unit up it, over
    // the tube's half height `r` (the apexes are nearer the centre).
    if lean == 0.0 || d.abs() + nz.abs() * tube.small > tol {
        return None;
    }
    let part = part_over(s, se, &tube, tol)?;
    let flat = Part::plane(plane, pe);
    let clip = match order {
        Order::PlaneSecond => Clip::new(Part::spindle(part), flat, tol),
        Order::PlaneFirst => Clip::new(flat, Part::spindle(part), tol),
    };
    let mut found = Found::default();
    let along = axes.vec([-ny / lean, nx / lean, 0.0]);
    for side in [1.0, -1.0] {
        found.raws.push(meridian(&part, along * side, Transversal));
    }
    Some(apexes_once(clipped(&clip, found, tol), &part, tol))
}

/// `a` over `ae` against `b` over `be`, when one is a part of a spindle torus within `tol`
/// (a procedural revolution read as [`Tube`] reads it) and the other a cylinder carrying one
/// end meridian of the part's extent straight on (row PF1551, brep-bench's elbow tighter than
/// its tube): the cylinder's axis square to that meridian's plane through the meridian
/// circle's centre, its radius the tube's, and its extent ending on the plane on the side
/// away from the part. The two meet along that end meridian, tangent, and nowhere else.
///
/// The part turns at most half a turn about its axis from the end, so it lies on one side of
/// the end meridian's plane, touching it only along that meridian (a point `rho` from the
/// axis at an angle `phi` past the end stands `rho sin phi` off it). The cylinder's extent
/// lies on the other side, touching the plane only along its end circle, which is the
/// meridian circle. So the pair meets only where both touch the plane: the meridian arc, as
/// far as both extents reach. Both normals lie in the plane along it, square to the circle,
/// so the contact is tangent there. Decided up front from the shapes, before any solve.
///
/// `None` for any other pair, a part turning more than half a turn, or a cylinder reaching
/// across the plane or not up to it.
pub(super) fn end_cylinder(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (spindle_first, s, se, c, cs, ce) = match (a, b) {
        (Surface::Procedural(_), Surface::Cylinder(c)) => (true, a, ae, c, b, be),
        (Surface::Cylinder(c), Surface::Procedural(_)) => (false, b, be, c, a, ae),
        _ => return None,
    };
    let tube = Tube::of(s, se, tol)?;
    let part = part_over(s, se, &tube, tol)?;
    let [a0, a1] = part.u;
    if a1 - a0 > PI {
        return None;
    }
    let axes = part.axes;
    let (big, small) = (part.big, part.small);
    let z = c.frame().z().as_vec();
    let base = c.frame().origin();
    // The cylinder extent's heights along its axis, read at its middle `u` (a height side is
    // square to the axis).
    let um = 0.5 * (ce.x_min() + ce.x_max());
    let [h0, h1] = [ce.y_min(), ce.y_max()].map(|v| (cs.point(Point2::new(um, v)) - base).dot(z));
    let (lo, hi) = (h0.min(h1), h0.max(h1));
    for (alpha, toward) in [(a0, 1.0), (a1, -1.0)] {
        let (sn, cs_) = fmath::sin_cos(alpha);
        // The end meridian's half-plane and the way the part turns from it.
        let radial = axes.vec([cs_, sn, 0.0]);
        let inward = axes.vec([-sn, cs_, 0.0]) * toward;
        // The meridian circle's centre: `R` out along the half-plane on the apple, `R` back
        // across the axis on the lemon.
        let out = if part.lemon { -radial } else { radial };
        let m = axes.o + out * big;
        let w = m - base;
        let h = w.dot(z);
        let off = (w - z * h).length();
        // The cylinder's tilt off the plane's normal, carried over its reach from the plane.
        let tilt = z.cross(inward).length() * (small + (hi - lo));
        if tilt + off + (c.radius().mm() - small).abs() > tol {
            continue;
        }
        // Away from the part: the cylinder's extent starts on the plane and runs against
        // `inward`.
        let ends_on_plane = if z.dot(inward) < 0.0 {
            (lo - h).abs() <= tol
        } else {
            (hi - h).abs() <= tol
        };
        if !ends_on_plane {
            return None;
        }
        let cylinder = Part::of(cs, ce)?;
        let clip = if spindle_first {
            Clip::new(Part::spindle(part), cylinder, tol)
        } else {
            Clip::new(cylinder, Part::spindle(part), tol)
        };
        let mut found = Found::default();
        found.raws.push(meridian(&part, out, Contact::Tangent));
        return Some(apexes_once(clipped(&clip, found, tol), &part, tol));
    }
    None
}

/// `a` over `ae` against `b` over `be`, when one is a part of a spindle torus within `tol`
/// (a procedural revolution read as [`Tube`] reads it) and the other a cylinder on the
/// torus's axis (row PF1647, the pin's #15049: a cusp's arc swept round the axis of a
/// cylinder its line sweeps onto). Both are surfaces of revolution about one axis, so they
/// meet in circles about it where their meridians meet in the half-plane `(rho, h)`: the
/// cylinder's line `rho = r` and the part's circle about `(R, 0)` on the apple, `(-R, 0)` on
/// the lemon, of radius `r_t`, met as [`super::coaxial`] meets a line and a circle at the
/// coincidence tolerance (the pin's `revolved_contact_tol`: generators a hair less than
/// tangent touch at one point, the surfaces along one circle). The cylinder is on the axis
/// when moving it there moves no point of its extent by more than `tol` (its offset and tilt
/// over its reach, the snap's slack as in [`super::coaxial`]). Decided up front from the
/// shapes, before any solve.
///
/// `None` for any other pair, a cylinder off the axis, or a meeting between the tolerance
/// and the slack.
// perf: one meridian line-circle per procedural x cylinder pair `end_cylinder` declines
// (PF1647).
pub(super) fn coaxial_cylinder(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (spindle_first, s, se, cs, ce) = match (a, b) {
        (Surface::Procedural(_), Surface::Cylinder(_)) => (true, a, ae, b, be),
        (Surface::Cylinder(_), Surface::Procedural(_)) => (false, b, be, a, ae),
        _ => return None,
    };
    let tube = Tube::of(s, se, tol)?;
    let cylinder = Revolution::of(cs, ce)?;
    let Form::Cylinder { r } = cylinder.form else {
        return None;
    };
    let along = cylinder.axes.z.dot(tube.z);
    if along.abs() < 0.5 {
        return None;
    }
    // The cylinder's snap onto the torus's axis: its offset there and its tilt over its reach.
    let w = cylinder.axes.o - tube.o;
    let off = (w - tube.z * w.dot(tube.z)).length();
    let delta = off + (cylinder.axes.z - tube.z * along.signum()).length() * cylinder.reach;
    if delta > tol {
        return None;
    }
    let part = part_over(s, se, &tube, tol)?;
    let centre = if tube.apple { tube.big } else { -tube.big };
    let Meet::Points(found) = line_circle(
        Point2::new(r, 0.0),
        Vec2::new(0.0, 1.0),
        None,
        Point2::new(centre, 0.0),
        tube.small,
        tol,
        tol + delta,
    )?
    else {
        return None;
    };
    let axes = part.axes;
    let mut raws = Found::default();
    for (q, contact) in found {
        if q.x <= tol {
            // On the axis: the apexes, which the part's own clip keeps once.
            raws.touches.push(axes.o + axes.z * q.y);
            continue;
        }
        raws.raws.push(Raw::new(
            Shape::Conic {
                c: axes.o + axes.z * q.y,
                a: axes.x * q.x,
                b: axes.y * q.x,
                circle: true,
            },
            contact,
        ));
    }
    let cylinder = Part::of(cs, ce)?;
    let clip = if spindle_first {
        Clip::new(Part::spindle(part), cylinder, tol)
    } else {
        Clip::new(cylinder, Part::spindle(part), tol)
    };
    Some(apexes_once(clipped(&clip, raws, tol), &part, tol))
}

/// `s` over `se` read as one part of `tube` ([`Spindle`]): the angle about the axis over the
/// extent's `u`, the tube angle over its `v`, and the surface's normal against the torus
/// formula's. `None` where the extent's `u` side reaches the axis at its middle `v`.
fn part_over(s: &Surface, se: &Extent2d, tube: &Tube, tol: f64) -> Option<Spindle> {
    let axes = Axes::new(&tube.frame, Sense::Forward);
    let mut part = Spindle {
        axes,
        big: tube.big,
        small: tube.small,
        lemon: !tube.apple,
        u: [0.0, 0.0],
        t: [0.0, 0.0],
        sign: 1.0,
    };
    // The angle about the axis over the extent's `u` (a turn at most; the azimuth grows with
    // `u`, right-handed about the axis), read at its middle `v` off the axis.
    let (u0, u1) = (se.x_min(), se.x_max());
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (se.y_min() + se.y_max()));
    let azimuth = |u: f64| {
        let [x, y, _] = axes.local(s.point(Point2::new(u, vm)));
        (fmath::hypot(x, y) > tol).then(|| fmath::atan2(y, x))
    };
    let a0 = azimuth(u0)?;
    let am = a0 + (azimuth(um)? - a0).rem_euclid(TAU);
    part.u = [a0, am + (azimuth(u1)? - am).rem_euclid(TAU)];
    // The tube angle over the extent's `v`, read at its middle `u` (monotone along the
    // generator, which lies on one part).
    let [t0, t1] = [se.y_min(), se.y_max()].map(|v| part.tube_angle(s.point(Point2::new(um, v))));
    part.t = [t0.min(t1), t0.max(t1)];
    // The surface's normal against the torus formula's, at the extent's middle.
    let mid = se.mid();
    let at = s.point(mid);
    let normal = s.normal(mid, [Approach::Above; 2])?;
    let formula = part.normal(at)?;
    if formula.dot(normal.as_vec()) < 0.0 {
        part.sign = -1.0;
    }
    Some(part)
}

/// The meridian circle centred `R` from the axis along `out`, of radius `r`, with the
/// part's tube-angle sides: lines through the centre at the extent's ends, the angle read
/// from the point's own radial direction (`out` on the apple, back across the axis on the
/// lemon).
fn meridian(part: &Spindle, out: Vec3, contact: Contact) -> Raw {
    let axes = &part.axes;
    let c = axes.o + out * part.big;
    let mut raw = Raw::new(
        Shape::Conic {
            c,
            a: out * part.small,
            b: axes.z * part.small,
            circle: true,
        },
        contact,
    );
    let radial = if part.lemon { -out } else { out };
    for psi in part.t {
        let (sn, cs) = fmath::sin_cos(psi);
        raw.sides.push(Side::through(axes.z * cs - radial * sn, c));
    }
    raw
}

/// The torus's apexes lie in every meridian: an apex is a kept arc's own end, else the pair
/// meets there alone, a touch as at a cone's apex (each circle gives it once; it is kept
/// once).
fn apexes_once(x: Closed<Intersection>, part: &Spindle, tol: f64) -> Closed<Intersection> {
    let (axes, big, small) = (&part.axes, part.big, part.small);
    let h = ((small - big) * (small + big)).sqrt();
    let apexes = [axes.o + axes.z * h, axes.o - axes.z * h];
    x.map(|x| match x {
        Intersection::Pieces { curves, points } => {
            let ends: Vec<Point3> = curves
                .iter()
                .flat_map(|c| [c.span.min(), c.span.max()].map(|t| c.curve.point(t)))
                .collect();
            let mut kept: Vec<IntersectionPoint> = Vec::with_capacity(points.len());
            for mut p in points {
                let near = |q: &Point3| q.distance(p.point) <= tol;
                if ends.iter().any(near) || kept.iter().any(|k| near(&k.point)) {
                    continue;
                }
                if apexes.iter().any(near) {
                    p.contact = Contact::Tangent;
                }
                kept.push(p);
            }
            Intersection::pieces(curves, kept)
        }
        other => other,
    })
}
