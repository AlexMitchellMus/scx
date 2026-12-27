// Written for solidcorex. Apache-2.0.
//! A countersink shifted sideways can run out on one side of the
//! hole. Its two closed rims then become two arcs meeting at their
//! ends. The old seam cannot be stretched into that boundary.
use super::super::flat::support::{add, between, cross, dot, length, mul, plus, scaled, stored};
use super::{Brep, EdgeId, FaceId, FaceSide, Surface};
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_surface::{Cone, Cylinder, Plane};

#[derive(PartialEq, Eq)]
pub(super) enum Ring {
    Full,
    Touch,
    Open,
}

pub(super) struct Mouth {
    pub wall: FaceId,
    pub lips: Vec<EdgeId>,
    pub rim: EdgeId,
    pub state: Ring,
}

/// A single band bounded by one edge on the lid and a chain on
/// the cylindrical bore, which may be split at the wall seam. Skip only a seam used twice by the band itself.
pub(super) fn read(
    b: &Brep,
    bevel: FaceId,
    lid: FaceId,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Mouth> {
    let band = b.face(bevel)?;
    let Surface::Cone(c) = band.surface() else {
        return None;
    };
    if band.loops().len() != 1
        || band.shell(FaceSide::Front).region().is_solid() != (c.sense().sign() > 0.)
    {
        return None;
    }
    let mut rim = None;
    let mut wall = None;
    let mut lips = Vec::new();
    for u in band.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 {
            return None;
        }
        let Some(side) = e.fins().find(|f| f.face != bevel) else {
            continue;
        };
        let closed = e.start().id() == e.end().id();
        if side.face == lid {
            if rim.replace((e.id(), closed)).is_some() {
                return None;
            }
        } else {
            if wall.replace(side.face).is_some_and(|id| id != side.face) {
                return None;
            }
            lips.push(e.id());
        }
    }
    let (rim, closed) = rim?;
    let wall = wall?;
    let side = b.face(wall)?;
    let Surface::Cylinder(w) = side.surface() else {
        return None;
    };
    if side.shell(FaceSide::Front).region().is_solid() != (w.sense().sign() > 0.) {
        return None;
    }
    // At an internal tangency the two rims share a vertex, but
    // the bore and the lid do not yet share an arc.
    let mut state = Ring::Open;
    if closed {
        state = Ring::Full;
        let v = b.edge(rim)?.start().id();
        for &id in &lips {
            tick()?;
            let e = b.edge(id)?;
            if e.start().id() == v || e.end().id() == v {
                state = Ring::Touch;
                break;
            }
        }
    }
    Some(Mouth {
        wall,
        lips,
        rim,
        state,
    })
}

/// Test the bore at the cap, where the cone is widest. A leaning
/// cap changes the cone radius across the rim. Bound that change
/// over the whole disk, including the offset of the axes. Only
/// handle tangency for a square cap, to rounding alone.
fn target(w: &Cylinder, c: &Cone, p: &Plane, n: Vec3, zone: f64) -> Option<Ring> {
    let z = c.frame().z().as_vec();
    let m = p.frame().z().as_vec();
    let k = c.slope() * c.sense().sign();
    if z.cross(w.frame().z().as_vec()).length() > 64. * f64::EPSILON
        || m.dot(z).abs() <= 0.5
        || m.cross(n).length() > 64. * f64::EPSILON
        || z.dot(n) * k <= 0.
    {
        return None;
    }
    let z = stored(z);
    let m = stored(m);
    let origin = c.frame().origin();
    let h = dot(between(origin, p.frame().origin()), m).div_ulp(dot(m, z));
    let radius = add(c.radius().mm().into(), mul(h, k.into()));
    // The axes are compared at the cap. Parallel but for the last digits,
    // they part by it over the way from the bore's stored point.
    let axis = stored(w.frame().z().as_vec());
    let way = dot(between(w.frame().origin(), p.frame().origin()), m).div_ulp(dot(axis, m));
    let part = plus(axis, scaled(z, (-1.).into()));
    let gap = plus(between(origin, w.frame().origin()), scaled(part, way));
    let off = length(cross(gap, z)).div_ulp(length(z));
    let r = Ivl::from(w.radius().mm());
    if !off.is_finite() || off.hi >= r.lo - zone {
        return None;
    }
    let far = add(r, off);
    let lean = length(cross(m, z)).div_ulp(dot(m, z)).mag();
    let variation = mul(mul(far, lean.into()), k.abs().into());
    let slack =
        128. * f64::EPSILON * (1. + k.abs()) * (length(gap).hi + h.mag() + far.hi + radius.mag());
    let band = add(
        variation,
        (zone * scx_num::vector3d::sqrt(1. + k * k) + slack).into(),
    )
    .hi;
    let near = super::super::flat::support::sub(r, off);
    if !radius.is_finite() || !band.is_finite() {
        return None;
    }
    if far.hi + band < radius.lo {
        return Some(Ring::Full);
    }
    if near.hi + band >= radius.lo {
        return None;
    }
    if far.lo > radius.hi + band {
        return Some(Ring::Open);
    }
    // The projected end is a circle. Do not turn a small overlap
    // into a contact by comparing with the modelling resolution.
    // The rounding of the stored places counts, or far from the origin no
    // move would ever meet the bore.
    let stored = rounding(w, c, p);
    let meets = far.lo <= radius.hi + stored && far.hi >= radius.lo - stored;
    if lean <= 64. * f64::EPSILON && meets && slack + stored < zone {
        return Some(Ring::Touch);
    }
    None
}

/// What the rounding of the stored places may move the contact by.
/// Each coordinate counts by its part along the cap's normal, which
/// moves the cone's radius there, or across the axis, which moves the
/// axes apart. So a cap's point far along the cap adds nothing, nor
/// does a bore's far along its axis.
fn rounding(w: &Cylinder, c: &Cone, p: &Plane) -> f64 {
    let z = c.frame().z().as_vec();
    let m = p.frame().z().as_vec();
    let size = |a: Vec3| [a.x.abs(), a.y.abs(), a.z.abs()];
    let [cone, bore, cap] = [c.frame(), w.frame(), p.frame()].map(|f| {
        let at = f.origin();
        size(Vec3::new(at.x, at.y, at.z))
    });
    let along = size(m);
    let [x, y, u] = size(z);
    let across = [hypot(y, u), hypot(x, u), hypot(x, y)];
    let sum = |a: [f64; 3], b: [f64; 3], by: [f64; 3]| -> f64 {
        a.iter()
            .zip(b)
            .zip(by)
            .map(|((a, b), by)| (a + b) * by)
            .sum()
    };
    let height = sum(cone, cap, along) / m.dot(z).abs();
    4. * f64::EPSILON * (c.slope().abs() * height + sum(cone, bore, across))
}

pub(super) fn event(
    b: &Brep,
    bevel: FaceId,
    lid: FaceId,
    cut: &Surface,
    end: &Surface,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(Mouth, Ring)> {
    let mouth = read(b, bevel, lid, tick)?;
    let Surface::Cylinder(w) = b.face(mouth.wall)?.surface() else {
        return None;
    };
    let (Surface::Cone(c), Surface::Plane(p)) = (cut, end) else {
        return None;
    };
    let Surface::Plane(old) = b.face(lid)?.surface() else {
        return None;
    };
    if old.frame().z().as_vec().dot(p.frame().z().as_vec()) <= 0. {
        return None;
    }
    let (_, n) = crate::thin::outward_plane(b.face(lid)?)?;
    let next = target(w, c, p, n, b.resolution().zone().mm())?;
    if mouth.state == next || b.lumps().take(2).count() != 1 {
        return None;
    }
    Some((mouth, next))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    /// A bore of 3 and a 45 degree cone of 3.5 at the cap, `d` off its axis.
    /// The bore stays inside the rim by 1e-6 or 1e-9, or passes it by as much,
    /// or meets it, wherever the cap and the bore have their stored points.
    #[test]
    fn a_far_stored_point_makes_no_contact() {
        let mm = Length::from_mm;
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0., z), Vec3::Z, Vec3::X).unwrap();
        let told = |d: f64, cap: f64, bore: f64| {
            let w = Cylinder::new(at(0., bore), mm(3.), Sense::Forward).unwrap();
            let c = Cone::new(
                at(d, 0.),
                mm(3.5),
                core::f64::consts::FRAC_PI_4,
                Sense::Forward,
            );
            let p = Plane::new(at(cap, 0.));
            target(&w, &c.unwrap(), &p, Vec3::Z, 1e-5)
        };
        let far = 1_073_741_824.;
        for (step, places) in [
            (1. / 1_048_576., [(0., 0.), (far, 0.), (-far, 0.)]),
            (1. / 1_073_741_824., [(0., 0.), (far, 0.), (0., 1_048_576.)]),
        ] {
            for (cap, bore) in places {
                assert!(told(0.5 - step, cap, bore).is_none(), "{step} {cap} {bore}");
                assert!(matches!(told(0.5, cap, bore), Some(Ring::Touch)));
                assert!(told(0.5 + step, cap, bore).is_none(), "{step} {cap} {bore}");
            }
        }
    }

    /// The bore's axis leans by 2^-47 and its stored point lies 2^20 down.
    /// At the cap it stands 2^-27 aside, and the contact goes with it.
    #[test]
    fn a_far_point_on_a_leaning_axis_moves_the_contact() {
        let mm = Length::from_mm;
        let step = 1. / 134_217_728.;
        let told = |d: f64| {
            let lean = Vec3::new(step / 1_048_576., 0., 1.);
            let low = Point3::new(0., 0., -1_048_576.);
            let w = Frame::new(low, lean, Vec3::X).unwrap();
            assert_eq!(w.z().as_vec().x, lean.x);
            let w = Cylinder::new(w, mm(3.), Sense::Forward).unwrap();
            let at = |x: f64| Frame::new(Point3::new(x, 0., 0.), Vec3::Z, Vec3::X).unwrap();
            let turn = core::f64::consts::FRAC_PI_4;
            let c = Cone::new(at(d), mm(3.5), turn, Sense::Forward).unwrap();
            target(&w, &c, &Plane::new(at(0.)), Vec3::Z, 1e-5)
        };
        assert!(told(0.5).is_none());
        assert!(matches!(told(0.5 + step), Some(Ring::Touch)));
        assert!(told(0.5 + 2. * step).is_none());
    }
}
