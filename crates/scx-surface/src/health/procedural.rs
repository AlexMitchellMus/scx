// Written for solidcorex. Apache-2.0.
//! The generator tests of the pin's `SmSurfOfRevolution::AssertValid` (test 15) and
//! `SmSurfOfExtrusion::AssertValid` (tests 21 and 23) on a procedural surface (row `PT44b`).
//! The others are the constructors' refusals ([`Revolution::new`], [`Extrusion::new`]).

use scx_num::cert::{Basis, Owed};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::{Flaw, Health};
use crate::procedural::{Definition, Extrusion, Generator, Procedural, Revolution};

/// The pin's section tolerance of a curve of the default zone, its zone twice (test 15's
/// `IsDegenerate`).
const XSECT: f64 = 2.0 * ZONE_DEFAULT;

/// The samples of the generator's domain per span for the tangent search (tests 21 and 23).
const PER_SPAN: usize = 8;

/// The health of a procedural surface's definition: for a revolution, whether its generator
/// is point sized ([`Flaw::DegenerateGenerator`], test 15); for an extrusion of a NURBS
/// generator, the first parameter where the generator's tangent runs along the extrusion
/// ([`Flaw::TangentAlong`], tests 21 and 23: the sweep there is not one to one). Line and
/// conic generators are refused that at construction ([`Extrusion::new`]); the other
/// kinds have no generator test. [`Health::basis`] is [`Basis::Sampled`], owed
/// [`Owed::SurfaceHealth`].
#[must_use]
pub fn procedural_health(p: &Procedural) -> Health {
    let flaws = match p.definition() {
        Definition::Revolution(r) => revolution(r).into_iter().collect(),
        Definition::Extrusion(e) => extrusion(e).into_iter().collect(),
        _ => Vec::new(),
    };
    Health {
        flaws,
        basis: Basis::Sampled {
            owed: Owed::SurfaceHealth,
        },
    }
}

/// Test 15: the generator over its range is point sized within the section tolerance (its
/// curve lies in its control points' hull, so a point sized hull is a point sized curve).
fn revolution(r: &Revolution) -> Option<Flaw> {
    let small = match r.generator() {
        // a line is refused zero, and a whole-quarter conic arc spans its semi-diameters
        Generator::Line { direction, .. } => direction.length() * r.range().length() <= XSECT,
        Generator::Conic { a, b, .. } => a.length().max(b.length()) <= 0.5 * XSECT,
        Generator::Nurbs(n) => Extent3d::hull(n.points().iter().copied().map(Point3::from_array))
            .is_none_or(|h| h.max_length() <= XSECT),
    };
    small.then_some(Flaw::DegenerateGenerator)
}

fn tangent(n: &NurbsCurve<3>, t: f64, side: Approach) -> Option<Vec3> {
    let [_, d] = n.derivs::<2>(t, side).ok()?;
    Some(Vec3::from_array(d))
}

/// Tests 21 and 23 (`GlobalPropertyAnalysis(ParallelToVector)` of the generator with the
/// extrusion vector): the sine of the angle between the tangent and `along`, sampled at
/// `PER_SPAN` points a span, and each local minimum polished by a golden-section search;
/// the first parameter where it falls within `SM_EFF_ZERO_RAD`.
fn extrusion(e: &Extrusion) -> Option<Flaw> {
    let Generator::Nurbs(n) = e.generator() else {
        return None;
    };
    let a = e.along().normalized()?.as_vec();
    let sine = |t: f64, side| {
        tangent(&n, t, side).map_or(f64::INFINITY, |d| {
            let l = d.length();
            if l == 0.0 {
                f64::INFINITY
            } else {
                d.cross(a).length() / l
            }
        })
    };
    let (t0, t1) = (n.domain().min(), n.domain().max());
    let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(t, _)| t).collect();
    let mut samples = Vec::new();
    for w in breaks.windows(2) {
        if let [k0, k1] = *w {
            for j in 0..PER_SPAN {
                #[allow(clippy::cast_precision_loss)]
                let f = j as f64 / PER_SPAN as f64;
                samples.push((k0 + f * (k1 - k0), Approach::Above));
            }
            samples.push((k1, Approach::Below));
        }
    }
    let values: Vec<f64> = samples.iter().map(|&(t, s)| sine(t, s)).collect();
    // the sine of so small an angle is the angle, to rounding
    let limit = EFF_ZERO_RAD;
    for (i, &v) in values.iter().enumerate() {
        let prev = i.checked_sub(1).and_then(|j| values.get(j)).copied();
        let next = values.get(i + 1).copied();
        if prev.is_some_and(|p| p < v) || next.is_some_and(|q| q < v) {
            continue;
        }
        let Some(&(t, _)) = samples.get(i) else {
            continue;
        };
        if v <= limit {
            return Some(Flaw::TangentAlong { u: t });
        }
        let lo = i
            .checked_sub(1)
            .and_then(|j| samples.get(j))
            .map_or(t0, |s| s.0);
        let hi = samples.get(i + 1).map_or(t1, |s| s.0);
        let (mut lo, mut hi) = (lo, hi);
        let g = 0.618_033_988_749_894_8;
        for _ in 0..60 {
            let (x1, x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if sine(x1, Approach::Above) <= sine(x2, Approach::Above) {
                hi = x2;
            } else {
                lo = x1;
            }
        }
        let m = 0.5 * (lo + hi);
        if sine(m, Approach::Above) <= limit {
            return Some(Flaw::TangentAlong { u: m });
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};

    use super::{Flaw, procedural_health, tangent};
    use crate::procedural::{Extrusion, Procedural, Revolution};

    fn quadratic(pts: [[f64; 3]; 3]) -> Arc<NurbsCurve<3>> {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Arc::new(NurbsCurve::new(k, pts.to_vec(), None).unwrap())
    }

    fn unit() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    #[test]
    fn extrusion_along_a_generator_tangent_is_flagged() {
        // the arch (0,0,0) (1,0,1) (0,0,2) runs along z at t = 1/2: there the extrusion
        // along z sweeps the tangent onto itself
        let g = quadratic([[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, 2.0]]);
        let d = tangent(&g, 0.5, Approach::Above).unwrap();
        assert_eq!((d.x, d.y), (0.0, 0.0));
        let e = Extrusion::new(&Curve::Nurbs(Arc::clone(&g)), unit(), Vec3::Z, unit()).unwrap();
        let flaws = procedural_health(&Procedural::new(e).unwrap()).flaws;
        let [Flaw::TangentAlong { u }] = flaws[..] else {
            panic!("{flaws:?}");
        };
        assert!((u - 0.5).abs() < 1e-6, "{u}");
        // along y, square to the arch's plane, nothing runs along
        let e = Extrusion::new(&Curve::Nurbs(g), unit(), Vec3::Y, unit()).unwrap();
        assert!(procedural_health(&Procedural::new(e).unwrap()).is_healthy());
    }

    #[test]
    fn point_sized_generator_is_flagged() {
        let tiny = quadratic([[1.0, 0.0, 0.0], [1.0, 0.0, 5e-6], [1.0, 0.0, 1e-5]]);
        let r = Revolution::new(&Curve::Nurbs(tiny), unit(), Point3::ORIGIN, Vec3::Z).unwrap();
        assert_eq!(
            procedural_health(&Procedural::new(r).unwrap()).flaws,
            vec![Flaw::DegenerateGenerator]
        );
        let fair = quadratic([[1.0, 0.0, 0.0], [1.5, 0.0, 0.5], [1.0, 0.0, 1.0]]);
        let r = Revolution::new(&Curve::Nurbs(fair), unit(), Point3::ORIGIN, Vec3::Z).unwrap();
        assert!(procedural_health(&Procedural::new(r).unwrap()).is_healthy());
    }
}
