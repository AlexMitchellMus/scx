// Written for solidcorex. Apache-2.0.
//! The skin along a spine against closed forms: straight profiles up a straight spine skin a
//! plane, circles up it a cylinder, and placed profiles sit on the spine's frames.

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use super::{Align, SpineDerivs, SpineSkin, SpineSkinError, skin_along_spine};

const AT: [Approach; 2] = [Approach::Above, Approach::Above];

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![a, b],
        None,
    )
    .unwrap()
}

/// The unit circle about z at height `z`, rational quadratic on nine points.
fn ring(z: f64) -> NurbsCurve<3> {
    let s = FRAC_1_SQRT_2;
    let xy = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        xy.iter().map(|[x, y]| [*x, *y, z]).collect(),
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

fn straight() -> CompatibleCurves<3> {
    let lines: Vec<_> = (0..3)
        .map(|i| {
            let z = f64::from(i);
            line([0.0, 0.0, z], [1.0, 0.0, z])
        })
        .collect();
    CompatibleCurves::from_curves(&lines).unwrap()
}

fn grid() -> impl Iterator<Item = [f64; 2]> {
    (0..=8).flat_map(|i| (0..=8).map(move |j| [f64::from(i) / 8.0, f64::from(j) / 8.0]))
}

fn how(derivs: SpineDerivs, degree: usize) -> SpineSkin {
    SpineSkin {
        degree,
        derivs,
        align: None,
    }
}

#[test]
fn straight_profiles_up_a_straight_spine_skin_a_plane() {
    // The pin's `skin_spine_ends_straight`, and every mode: z = 2 v, x = u.
    let spine = line([0.0; 3], [0.0, 0.0, 2.0]);
    let at = [0.0, 0.5, 1.0];
    for (derivs, degree) in [
        (SpineDerivs::Ends, 3),
        (SpineDerivs::Ends, 2),
        (SpineDerivs::All, 3),
        (SpineDerivs::All, 2),
        (SpineDerivs::None, 2),
    ] {
        let s = skin_along_spine(&straight(), &spine, &at, &how(derivs, degree), res()).unwrap();
        assert_eq!(s.owed, None);
        let sur = &s.skinned.surface;
        assert_eq!(sur.knot_vector(ParamAxis::V).degree(), degree);
        assert_eq!(sur.knot_vector(ParamAxis::U).degree(), 1);
        for [u, v] in grid() {
            let [x, y, z] = sur.point([u, v], AT).unwrap();
            assert!(
                (x - u).abs() < 1e-13 && y.abs() < 1e-13,
                "{derivs:?} {degree}"
            );
            assert!((z - 2.0 * v).abs() < 1e-13, "{derivs:?} {degree} {v} {z}");
        }
    }
    let e = skin_along_spine(&straight(), &spine, &at, &how(SpineDerivs::All, 4), res());
    assert_eq!(
        e.unwrap_err(),
        SpineSkinError::Degree {
            degree: 4,
            derivs: SpineDerivs::All
        }
    );
}

#[test]
fn circles_up_a_straight_spine_skin_a_cylinder() {
    let rings: Vec<_> = [0.0, 1.0, 3.0].map(ring).to_vec();
    let profiles = CompatibleCurves::from_curves(&rings).unwrap();
    let spine = line([0.0; 3], [0.0, 0.0, 3.0]);
    let at = [0.0, 1.0 / 3.0, 1.0];
    for (derivs, degree) in [
        (SpineDerivs::Ends, 3),
        (SpineDerivs::All, 3),
        (SpineDerivs::All, 2),
    ] {
        let s = skin_along_spine(&profiles, &spine, &at, &how(derivs, degree), res()).unwrap();
        assert!(s.skinned.through < 1e-12);
        let sur = &s.skinned.surface;
        for uv in grid() {
            let [x, y, z] = sur.point(uv, AT).unwrap();
            assert!(
                (fmath::hypot(x, y) - 1.0).abs() < 1e-13,
                "{derivs:?} {uv:?}"
            );
            assert!((z - 3.0 * uv[1]).abs() < 1e-12, "{derivs:?} {uv:?} {z}");
        }
    }
}

#[test]
fn placed_profiles_sit_on_the_spines_frames() {
    // A vertical segment drawn on the frame's z, placed round a circle spine of radius 2 with
    // z up: the placed profiles are the circle's verticals.
    let r = 2.0;
    let spine = {
        let c = ring(0.0);
        NurbsCurve::new(
            c.knot_vector().clone(),
            c.points()
                .iter()
                .map(|[x, y, z]| [r * x, r * y, *z])
                .collect(),
            c.weights().map(<[f64]>::to_vec),
        )
        .unwrap()
    };
    let seg: Vec<_> = (0..4)
        .map(|_| line([0.0, 0.0, -1.0], [0.0, 0.0, 1.0]))
        .collect();
    let profiles = CompatibleCurves::from_curves(&seg).unwrap();
    let at = [0.0, 0.2, 0.45, 0.7];
    let mut spec = how(SpineDerivs::Ends, 3);
    spec.align = Some(Align {
        normal: Vec3::Z,
        subdivisions: 3,
    });
    let s = skin_along_spine(&profiles, &spine, &at, &spec, res()).unwrap();
    assert_eq!(s.owed, Some(Owed::SpineFrame));
    let sur = &s.skinned.surface;
    let v = sur.knot_vector(ParamAxis::V);
    let (lo, hi) = v.ends();
    assert_eq!((lo, hi), (0.0, 1.0));
    // The first and last rows are the placed first and last profile.
    for (t, vk) in [(0.0, lo), (0.7, hi)] {
        let [cx, cy, _] = spine.point(t, Approach::Above).unwrap();
        for u in [0.0, 0.25, 1.0] {
            let [x, y, z] = sur.point([u, vk], AT).unwrap();
            assert!((x - cx).abs() < 1e-12 && (y - cy).abs() < 1e-12, "{t}");
            assert!((z - (2.0 * u - 1.0)).abs() < 1e-12);
        }
    }
}

#[test]
fn refusals() {
    let spine = line([0.0; 3], [0.0, 0.0, 2.0]);
    let at = [0.0, 0.5, 1.0];
    let p = straight();
    let e = |at: &[f64], h: &SpineSkin| skin_along_spine(&p, &spine, at, h, res()).unwrap_err();
    assert_eq!(
        e(&at[..2], &how(SpineDerivs::None, 1)),
        SpineSkinError::Parameters {
            count: 2,
            profiles: 3
        }
    );
    for (d, q) in [
        (SpineDerivs::None, 3),
        (SpineDerivs::Ends, 1),
        (SpineDerivs::Ends, 5),
    ] {
        assert_eq!(
            e(&at, &how(d, q)),
            SpineSkinError::Degree {
                degree: q,
                derivs: d
            }
        );
    }
    assert_eq!(
        e(&[0.0, 0.5, 0.5], &how(SpineDerivs::All, 3)),
        SpineSkinError::Spacing
    );
    // The pin's `absurd_subdivision_is_an_error`.
    for given in [usize::MAX, i64::MAX as usize] {
        let mut h = how(SpineDerivs::None, 1);
        h.align = Some(Align {
            normal: Vec3::X,
            subdivisions: given,
        });
        assert_eq!(e(&at, &h), SpineSkinError::Subdivisions { given });
        assert_eq!(e(&at, &h).name(), "spine_skin_subdivisions");
    }
}
