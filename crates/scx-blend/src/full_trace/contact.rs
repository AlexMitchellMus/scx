// Written for solidcorex. Apache-2.0.
//! Enclose the ball's difference from tangency to each of the three supports.
//! The chord of two centres and the linear interpolation of their radii define
//! the ball between stations. The built face has its own, separate check below.

use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Bend, Failure, FullAsk, Station, Strip, Support, Trace, Work, follow};

/// A trace with a certificate for every consecutive pair of stations.
#[derive(Debug, Clone)]
pub struct BoundedTrace {
    /// The stations, refined where the radial error needed it.
    pub trace: Trace,
    /// Absolute errors in length, side A, side B and middle. Each bounds
    /// |signed distance of the centre to the support − signed radius|
    /// over the whole run. End extensions are measured on the supports.
    /// This does not certify the trims or a surface fitted to these points.
    pub contact_bounds: [Length; 3],
}

type V = [Ivl; 3];

fn vector(d: Vec3) -> V {
    d.to_array().map(Ivl::from)
}

fn delta(a: Point3, b: Point3) -> V {
    let diff = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    [diff(a.x, b.x), diff(a.y, b.y), diff(a.z, b.z)]
}

fn dot([x, y, z]: V, [a, b, c]: V) -> Ivl {
    x * a + y * b + z * c
}

fn cross([x, y, z]: V, [a, b, c]: V) -> V {
    [y * c - z * b, z * a - x * c, x * b - y * a]
}

fn norm([x, y, z]: V) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

fn unit(d: Vec3) -> V {
    let v = vector(d);
    let len = norm(v);
    v.map(|x| x / len)
}

fn signed(bend: Bend, r: Length) -> Ivl {
    Ivl::from(if bend == Bend::Convex {
        -r.mm()
    } else {
        r.mm()
    })
}

impl Support {
    /// Planes give an affine residual. On a cylinder let v be the cross
    /// product of the centre displacement with the unit axis, and h the
    /// required radial distance. Both are affine. The three Bernstein
    /// coefficients of |v|² − h² enclose it everywhere by convexity.
    /// Divide by a lower bound for |v| + h, never by a sample of it.
    fn chord(&self, ends: [Point3; 2], radii: [Ivl; 2]) -> f64 {
        match *self {
            Self::Flat { at, out } => {
                let [a, b] = ends.map(|p| dot(delta(p, at), unit(out)));
                let [r, s] = radii;
                (a - r).hull(b - s).mag()
            }
            Self::Round {
                at,
                axis,
                radius,
                out,
            } => {
                let [a, b] = ends.map(|p| cross(delta(p, at), unit(axis)));
                let [r, s] = radii.map(|d| Ivl::from(radius) + Ivl::from(out) * d);
                let least = r.lo.min(s.lo);
                if least <= 0.0 {
                    return f64::INFINITY;
                }
                let residual = (dot(a, a) - r.square())
                    .hull(dot(a, b) - r * s)
                    .hull(dot(b, b) - s.square());
                (residual / Ivl::from(least)).mag()
            }
        }
    }

    /// The entire circle of centres of a torus, even the part beyond
    /// either end cut. On a cylindrical wall the radial projection of a
    /// unit vector in the circle's plane has length in [|z·axis|, 1].
    fn circle(&self, centre: Point3, z: V, major: Ivl, r: Ivl) -> f64 {
        match *self {
            Self::Flat { at, out } => {
                let n = unit(out);
                let offset = dot(delta(centre, at), n) - r;
                (Ivl::from(offset.mag()) + major * norm(cross(n, z))).hi
            }
            Self::Round {
                at,
                axis,
                radius,
                out,
            } => {
                let n = unit(axis);
                let shift = norm(cross(delta(centre, at), n));
                let projected = major * Ivl::new(dot(z, n).mig().min(1.0), 1.0);
                let target = Ivl::from(radius) + Ivl::from(out) * r;
                if target.lo <= 0.0 {
                    return f64::INFINITY;
                }
                (Ivl::from((projected - target).mag()) + shift).hi
            }
        }
    }
}

fn supports(body: &Brep, ids: [FaceId; 3]) -> Result<[Support; 3], Failure> {
    let [a, b, m] = ids.map(|id| Support::read(body, id).ok_or(Failure::Unproved(id)));
    Ok([a?, b?, m?])
}

/// Trace one open strip with one plane or cylinder per support, refining
/// until the three contact errors are bounded by the document resolution.
/// The ordinary [`super::trace`] remains available for more general surfaces.
///
/// # Errors
///
/// [`Failure::Unproved`] names the support without a bound. Other failures
/// are as for [`super::trace`]. All work uses the same budget and stop.
pub fn bounded(
    body: &Brep,
    ask: &FullAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BoundedTrace, Failure> {
    let [a, b] = &ask.sides;
    let sides = [a.as_slice(), b.as_slice(), ask.middle.as_slice()];
    let mut work = Work { budget, stop };
    let strip = Strip::read(body, sides, &mut work)?;
    for side in sides {
        if let [_, extra, ..] = side {
            return Err(Failure::Unproved(*extra));
        }
    }
    let mut trace = follow(&strip, &mut work)?;
    let first = *trace.stations.first().ok_or(Failure::Ends)?;
    let faces = supports(body, first.faces)?;
    let mut stations = vec![first];
    let mut maxima = [0.0_f64; 3];
    let mut todo = Vec::new();
    for &[a, b] in trace.stations.array_windows::<2>() {
        todo.push((a, b));
        while let Some((lo, hi)) = todo.pop() {
            work.step()?;
            let radii = [lo, hi].map(|s| signed(s.bend, s.radius));
            let bounds = faces.map(|s| s.chord([lo.centre, hi.centre], radii));
            if let Some((_, id)) = bounds
                .into_iter()
                .zip(first.faces)
                .find(|(e, _)| !e.is_finite() || *e > strip.zone)
            {
                let t = (lo.t + hi.t) * 0.5;
                if t <= lo.t || t >= hi.t || stations.len() + todo.len() >= 65536 {
                    return Err(Failure::Unproved(id));
                }
                let mid = strip.station(t, lo.centre + (hi.centre - lo.centre) * 0.5, &mut work)?;
                if mid.bend != first.bend {
                    return Err(Failure::Ambiguous);
                }
                todo.extend([(mid, hi), (lo, mid)]);
            } else {
                for (m, e) in maxima.iter_mut().zip(bounds) {
                    *m = m.max(e);
                }
                stations.push(hi);
            }
        }
    }
    trace.stations = stations;
    Ok(BoundedTrace {
        trace,
        contact_bounds: maxima.map(Length::from_mm),
    })
}

impl Support {
    /// Keep the axial parameter factored out until after crossing or
    /// dotting the directions, even on a turned part.
    fn line(&self, origin: Point3, z: V, t: Ivl, r: Ivl) -> f64 {
        match *self {
            Self::Flat { at, out } => {
                let n = unit(out);
                (dot(delta(origin, at), n) - r + t * dot(z, n)).mag()
            }
            Self::Round {
                at,
                axis,
                radius,
                out,
            } => {
                let n = unit(axis);
                let [x, y, z0] = cross(delta(origin, at), n);
                let [a, b, c] = cross(z, n);
                let distance = norm([x + t * a, y + t * b, z0 + t * c]);
                let target = Ivl::from(radius) + Ivl::from(out) * r;
                if target.lo <= 0.0 {
                    return f64::INFINITY;
                }
                (distance - target).mag()
            }
        }
    }
}

/// Check the *stored* surface, independently of the interpolated trace.
/// For a cylinder every centre parameter is the projection of its surface
/// point onto the axis. Enclose those projections using the face's box.
pub(crate) fn envelope(
    body: &Brep,
    start: &Station,
    face: scx_brep::Face<'_>,
) -> Result<[Length; 3], Failure> {
    let source = supports(body, start.faces)?;
    let errors = match face.surface() {
        Surface::Cylinder(c) => {
            let frame = c.frame();
            let origin = frame.origin();
            let z = unit(frame.z().as_vec());
            let bounds = face
                .bounding_box()
                .ok_or(Failure::Unproved(start.faces[2]))?;
            let [a, b, d] = delta(bounds.min(), origin);
            let [x, y, w] = delta(bounds.max(), origin);
            let t = dot([a.hull(x), b.hull(y), d.hull(w)], z);
            source.map(|s| s.line(origin, z, t, signed(start.bend, c.radius())))
        }
        Surface::Torus(t) => {
            let frame = t.frame();
            let z = unit(frame.z().as_vec());
            source.map(|s| {
                s.circle(
                    frame.origin(),
                    z,
                    Ivl::from(t.major().mm()),
                    signed(start.bend, t.minor()),
                )
            })
        }
        _ => return Err(Failure::Unproved(start.faces[2])),
    };
    for (e, id) in errors.into_iter().zip(start.faces) {
        if !e.is_finite() || e > body.resolution().zone().mm() {
            return Err(Failure::Unproved(id));
        }
    }
    Ok(errors.map(Length::from_mm))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_end_contacts_do_not_certify_the_chord() {
        let cylinder = Support::Round {
            at: Point3::ORIGIN,
            axis: Vec3::Z,
            radius: 6.0,
            out: 1.0,
        };
        let ends = [-3.0, 3.0].map(|x| Point3::new(x, 4.0, 0.0));
        let offsets = [Ivl::from(-1.0); 2];
        for p in ends {
            assert!(cylinder.chord([p, p], offsets) < 1e-12);
        }
        // Both extreme centres have radial distance 5. Their midpoint
        // has distance 4, missing tangency by a full millimetre.
        let error = cylinder.chord(ends, offsets);
        assert!(error.is_finite() && error >= 1.0);
        // Squaring alone would also admit a negative target radius.
        assert!(!cylinder.chord(ends, [Ivl::from(-11.0); 2]).is_finite());
    }

    #[test]
    fn a_tilted_circle_can_hit_a_plane_twice_and_still_miss_it() {
        let plane = Support::Flat {
            at: Point3::ORIGIN,
            out: Vec3::Z,
        };
        let centre = Point3::new(0.0, 0.0, -1.0);
        let gap = |axis| plane.circle(centre, unit(axis), Ivl::from(10.0), Ivl::from(-1.0));
        assert!(gap(Vec3::Z) < 1e-12);
        // axis (0,3,4)/5: the end balls on the X diameter touch
        // exactly. A quarter turn away the contact misses by 6 mm.
        let bound = gap(Vec3::new(0.0, 3.0, 4.0));
        assert!((6.0..6.000_000_001).contains(&bound));
    }
}
