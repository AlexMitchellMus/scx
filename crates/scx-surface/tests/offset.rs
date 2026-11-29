// Written for solidcorex. Apache-2.0.
//! [`Surface::offset`] against truth (research 80 OF2a): the offset's point at a uv is the
//! source's point plus `d` times its unit normal to rounding, for every kind in both senses
//! and a frame off every axis; each size is its closed form to the bit; the offset of an
//! offset is the offset by the sum; and each place a kind collapses is named at its exact
//! distance. The pin's offset values (`plane` moved along its normal, the cone's base radius
//! `r + cos(semi) d`, the sphere and torus radius `r + d`, the collapse where a radius is
//! gone) are ported as the closed forms below; its point-for-point comparison is
//! `scx-difftest`'s `t_offset`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Collapse, Cone, Cylinder, OffsetError, Plane, Sphere, Surface, SurfaceKind, Torus, UvMap,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame leaning off every world axis.
fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

const SENSES: [Sense; 2] = [Sense::Forward, Sense::Reversed];

/// Every kind, both senses, with the uv samples on its domain (the cone's on the nappe).
fn kinds() -> Vec<(Surface, Vec<Point2>)> {
    let grid = |us: &[f64], vs: &[f64]| -> Vec<Point2> {
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
            .collect()
    };
    let turn = [0.0, 0.1, 0.37, 0.5, 0.8];
    let mut out = vec![(
        Surface::Plane(Plane::new(skew())),
        grid(&[-3.0, 0.0, 2.5], &[-1.0, 0.5, 4.0]),
    )];
    for sense in SENSES {
        out.push((
            Surface::Cylinder(Cylinder::new(skew(), mm(2.0), sense).unwrap()),
            grid(&[0.0, 1.0, 3.3, 7.0], &[-2.0, 0.5, 3.0]),
        ));
        for half in [0.4, -0.3] {
            out.push((
                Surface::Cone(Cone::new(skew(), mm(1.5), half, sense).unwrap()),
                grid(&turn, &[0.0, 0.7, 2.0]),
            ));
        }
        out.push((
            Surface::Sphere(Sphere::new(skew(), mm(3.0), sense).unwrap()),
            grid(&turn, &[0.1, 0.3, 0.5, 0.9]),
        ));
        out.push((
            Surface::Torus(Torus::new(skew(), mm(4.0), mm(1.2), sense).unwrap()),
            grid(&turn, &[0.05, 0.3, 0.5, 0.8]),
        ));
    }
    out
}

fn point(s: &Surface, uv: Point2) -> Point3 {
    match s {
        Surface::Plane(k) => k.point(uv),
        Surface::Cylinder(k) => k.point(uv),
        Surface::Cone(k) => k.point(uv),
        Surface::Sphere(k) => k.point(uv),
        Surface::Torus(k) => k.point(uv),
        _ => panic!("analytic only"),
    }
}

fn normal(s: &Surface, uv: Point2) -> Vec3 {
    let n = match s {
        Surface::Plane(k) => Some(k.normal(uv)),
        Surface::Cylinder(k) => Some(k.normal(uv)),
        Surface::Cone(k) => k.normal(uv),
        Surface::Sphere(k) => Some(k.normal(uv)),
        Surface::Torus(k) => Some(k.normal(uv)),
        _ => panic!("analytic only"),
    };
    *n.unwrap()
}

#[test]
fn the_offsets_point_is_the_sources_plus_d_along_its_normal() {
    let mut checked = 0;
    for (s, uvs) in kinds() {
        for d in [-0.7, -0.1, 0.0, 0.3, 1.0] {
            let (off, map) = s.offset(mm(d)).unwrap();
            for &uv in &uvs {
                let want = point(&s, uv) + normal(&s, uv) * d;
                let got = point(&off, map.apply(uv));
                let err = got.distance(want);
                assert!(
                    err <= 1e-13 * (1.0 + want.to_vec().length() + d.abs()),
                    "{s:?} d={d} at {uv:?}: {err:e}"
                );
                // The offset's normal is the source's (the surfaces are parallel).
                // A point of the source's nappe that the offset carries through its own apex
                // (rho <= 0 there) has the other nappe's normal: no image, nothing to compare.
                let past_apex = matches!(&off, Surface::Cone(k)
                    if k.radius().mm() + k.half_angle().tan() * map.apply(uv).y <= 1e-9);
                if !past_apex {
                    let dn = (normal(&off, map.apply(uv)) - normal(&s, uv)).length();
                    assert!(dn <= 1e-12, "{s:?} d={d} at {uv:?}: normal off by {dn:e}");
                }
                checked += 1;
            }
        }
    }
    assert!(checked > 1000, "{checked}");
}

#[test]
fn each_size_is_its_closed_form_to_the_bit() {
    let f = skew();
    // Plane: the frame's origin moved along z; the axes untouched.
    let (p, map) = Plane::new(f).offset(mm(2.5)).unwrap();
    assert_eq!(map, UvMap::IDENTITY);
    assert_eq!(p.frame().origin(), f.origin() + *f.z() * 2.5);
    assert_eq!((p.frame().x(), p.frame().z()), (f.x(), f.z()));
    for sense in SENSES {
        let s = sense.sign();
        let (c, map) = Cylinder::new(f, mm(2.0), sense)
            .unwrap()
            .offset(mm(0.75))
            .unwrap();
        assert_eq!(c.radius().mm(), 2.0 + s * 0.75);
        assert_eq!(map.matrix(), [[c.radius().mm() / 2.0, 0.0], [0.0, 1.0]]);
        assert_eq!((c.frame(), c.sense()), (&f, sense));
        let (sp, _) = Sphere::new(f, mm(3.0), sense)
            .unwrap()
            .offset(mm(-0.5))
            .unwrap();
        assert_eq!(sp.radius().mm(), 3.0 + s * -0.5);
        let (t, _) = Torus::new(f, mm(4.0), mm(1.2), sense)
            .unwrap()
            .offset(mm(0.3))
            .unwrap();
        assert_eq!((t.major().mm(), t.minor().mm()), (4.0, 1.2 + s * 0.3));
        for half in [0.4_f64, -0.3] {
            let cone = Cone::new(f, mm(1.5), half, sense).unwrap();
            let (o, _) = cone.offset(mm(0.6)).unwrap();
            // The pin's `base_radius + cos(semi) d` and its origin `-sin(semi) d` along z.
            assert_eq!(o.radius().mm(), 1.5 + s * half.cos() * 0.6);
            assert_eq!(
                o.frame().origin(),
                f.origin() + *f.z() * (-0.6 * half.sin())
            );
            assert_eq!((o.half_angle(), o.sense()), (half, sense));
        }
    }
}

#[test]
fn an_offset_of_an_offset_is_the_offset_by_the_sum() {
    for (s, uvs) in kinds() {
        let (a, b) = (0.4, -0.15);
        let (first, m1) = s.offset(mm(a)).unwrap();
        let (twice, m2) = first.offset(mm(b)).unwrap();
        let (once, m) = s.offset(mm(a + b)).unwrap();
        for &uv in &uvs {
            let err = point(&twice, m2.apply(m1.apply(uv))).distance(point(&once, m.apply(uv)));
            assert!(err <= 1e-12, "{s:?} at {uv:?}: {err:e}");
        }
    }
}

#[test]
fn zero_is_the_surface_itself() {
    for (s, _) in kinds() {
        let (same, map) = s.offset(mm(0.0)).unwrap();
        assert_eq!((same, map), (s, UvMap::IDENTITY));
    }
}

#[track_caller]
fn collapses(e: Result<(Surface, UvMap), OffsetError>, part: Collapse, radius: f64, at: f64) {
    match e {
        Err(OffsetError::Collapses {
            part: p,
            radius: r,
            at: a,
        }) => {
            assert_eq!(p, part);
            assert!((r - radius).abs() <= 1e-15, "radius {r}, want {radius}");
            assert!((a - at).abs() <= 1e-15, "at {a}, want {at}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_cylinder_and_a_sphere_collapse_at_their_radius() {
    for (sense, toward) in [(Sense::Forward, -1.0), (Sense::Reversed, 1.0)] {
        // Radius 2: the surface reaches the axis at a distance of 2 toward the inside.
        let c = Surface::Cylinder(Cylinder::new(skew(), mm(2.0), sense).unwrap());
        collapses(
            c.offset(mm(2.0 * toward)),
            Collapse::Radius,
            0.0,
            2.0 * toward,
        );
        collapses(
            c.offset(mm(3.0 * toward)),
            Collapse::Radius,
            -1.0,
            2.0 * toward,
        );
        let just = 2.0 * (1.0 - 1e-9) * toward;
        let ok = c.offset(mm(just)).unwrap().0;
        assert!(matches!(&ok, Surface::Cylinder(k) if k.radius().mm() > 0.0));
        let sp = Surface::Sphere(Sphere::new(skew(), mm(3.0), sense).unwrap());
        collapses(
            sp.offset(mm(3.0 * toward)),
            Collapse::Radius,
            0.0,
            3.0 * toward,
        );
        // The other way never collapses.
        assert!(c.offset(mm(-toward * 1e6)).is_ok());
    }
}

#[test]
fn a_torus_collapses_at_its_tube_and_turns_horn_then_spindle() {
    let t = Surface::Torus(Torus::new(skew(), mm(4.0), mm(1.0), Sense::Forward).unwrap());
    collapses(t.offset(mm(-1.0)), Collapse::Tube, 0.0, -1.0);
    collapses(t.offset(mm(-2.0)), Collapse::Tube, -1.0, -1.0);
    // Minor radius up to 4 exactly: the horn torus, its pole on the frame's origin.
    match t.offset(mm(3.0)).unwrap().0 {
        Surface::Torus(h) => {
            assert_eq!((h.major().mm(), h.minor().mm()), (4.0, 4.0));
            assert!(h.pole().is_some());
        }
        other => panic!("{other:?}"),
    }
    // Past it, a spindle torus, which is no kind here.
    let e = t.offset(mm(3.5)).unwrap_err();
    assert_eq!(
        e,
        OffsetError::Spindle {
            major: 4.0,
            minor: 4.5
        }
    );
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    // Reversed: the signs turn.
    let r = Surface::Torus(Torus::new(skew(), mm(4.0), mm(1.0), Sense::Reversed).unwrap());
    collapses(r.offset(mm(1.0)), Collapse::Tube, 0.0, 1.0);
    assert!(matches!(
        r.offset(mm(-3.5)),
        Err(OffsetError::Spindle { .. })
    ));
}

#[test]
fn a_cone_collapses_where_its_apex_passes_the_circle() {
    let half = 0.5_f64;
    let c = Surface::Cone(Cone::new(skew(), mm(1.0), half, Sense::Forward).unwrap());
    let at = -1.0 / half.cos();
    // Short of it the radius at v = 0 is positive; past it, the apex crossed.
    assert!(c.offset(mm(at * 0.99)).is_ok());
    match c.offset(mm(at * 1.01)) {
        Err(OffsetError::Collapses {
            part: Collapse::Apex,
            radius,
            at: a,
        }) => {
            assert!(radius < 0.0 && (a - at).abs() <= 1e-15, "{radius} {a}");
        }
        other => panic!("{other:?}"),
    }
    // Reversed: the sign turns.
    let r = Surface::Cone(Cone::new(skew(), mm(1.0), half, Sense::Reversed).unwrap());
    assert!(r.offset(mm(-at * 0.99)).is_ok());
    assert!(matches!(
        r.offset(mm(-at * 1.01)),
        Err(OffsetError::Collapses {
            part: Collapse::Apex,
            ..
        })
    ));
    // The offset's apex is where the closed form puts it: the new nappe starts at -r'/k.
    let o = match c.offset(mm(-0.4)).unwrap().0 {
        Surface::Cone(k) => k,
        other => panic!("{other:?}"),
    };
    let apex = o.pole().point;
    // It lies on the offset of the source's own apex ray: at distance 0.4 inward of the
    // surface, i.e. on the axis.
    let f = skew();
    let off_axis = (apex - f.origin()) - (*f.z()) * (apex - f.origin()).dot(*f.z());
    assert!(off_axis.length() <= 1e-13);
}

#[test]
fn the_rest_are_refused_by_name() {
    for d in [f64::NAN, f64::INFINITY] {
        for (s, _) in kinds() {
            let e = s.offset(mm(d)).unwrap_err();
            assert!(matches!(e, OffsetError::NotFinite { .. }), "{e:?}");
            assert_eq!(
                (e.kind(), e.name()),
                (ErrorKind::Refused, "offset_not_finite")
            );
        }
    }
    let nurbs = Surface::Nurbs(Arc::new(
        Plane::new(skew())
            .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
            .unwrap(),
    ));
    let e = nurbs.offset(mm(1.0)).unwrap_err();
    assert_eq!(
        e,
        OffsetError::Unsupported {
            surface: SurfaceKind::Nurbs
        }
    );
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Unsupported, "offset_unsupported_kind")
    );
    let _ = format!("{e}");
}
