// Written for solidcorex. Apache-2.0.
//! The offset of a NURBS surface against its closed form `S + d N` (TP-surface-b, chunk B3;
//! research 81 §6, 83 §5): a plane as a NURBS net moves by `d` along its normal; an extrusion
//! of a cubic by a nearly vertical axis, at any length, is `C(u) + v a + d N` with
//! `N = C'(u) x a / |C'(u) x a|`; an aim that is not a positive finite number is refused by
//! name, and a refusal makes no surface. The closed forms are written out here, no number is
//! read from the pin.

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

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{OffsetError, Surface, UvMap};

/// Loose, so the debug build's fits stay short.
const AIM: f64 = 1e-2;

fn unit() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

fn off(s: &Surface, d: f64, aim: f64) -> Result<(Surface, UvMap), OffsetError> {
    s.offset(
        Length::from_mm(d),
        unit(),
        aim,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
}

/// The plane `z = 0` as a bi-quadratic net on `[0, 1]^2`, `S(u, v) = (3 u, 3 v, 0)`.
fn flat_net() -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            pts.push([1.5 * f64::from(i), 1.5 * f64::from(j), 0.0]);
        }
    }
    let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

fn grid() -> Vec<Point2> {
    let mut out = Vec::new();
    for i in 0..=6 {
        for j in 0..=6 {
            out.push(Point2::new(f64::from(i) / 6.0, f64::from(j) / 6.0));
        }
    }
    out
}

#[test]
fn a_plane_net_offsets_to_the_plane_moved_along_its_normal() {
    let base = flat_net();
    for d in [0.5, -0.5, 1e-3] {
        let (o, map) = off(&base, d, AIM).unwrap();
        assert_eq!(map, UvMap::IDENTITY);
        for uv in grid() {
            let got = o.point(uv);
            let want = Point3::new(3.0 * uv.x, 3.0 * uv.y, d);
            assert!(got.distance(want) <= 1e-12, "{d} {uv:?}: {got:?}");
        }
    }
}

/// `C(u)`, a cubic Bezier, and its derivative.
const C: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, 0.0],
    [3.0, 1.0, 0.0],
    [4.0, 0.0, 0.0],
];

fn curve(u: f64) -> Vec3 {
    let b = [
        (1.0 - u).powi(3),
        3.0 * u * (1.0 - u).powi(2),
        3.0 * u * u * (1.0 - u),
        u.powi(3),
    ];
    let mut p = [0.0; 3];
    for (w, c) in b.iter().zip(C) {
        for k in 0..3 {
            p[k] += w * c[k];
        }
    }
    Vec3::new(p[0], p[1], p[2])
}

fn curve_d(u: f64) -> Vec3 {
    let b = [(1.0 - u).powi(2), 2.0 * u * (1.0 - u), u * u];
    let mut p = [0.0; 3];
    for (i, w) in b.iter().enumerate() {
        for k in 0..3 {
            p[k] += 3.0 * w * (C[i + 1][k] - C[i][k]);
        }
    }
    Vec3::new(p[0], p[1], p[2])
}

/// `S(u, v) = C(u) + v a` as a net of degrees (3, 1).
fn extrusion(a: Vec3) -> Surface {
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for c in C {
        pts.push(c);
        pts.push([c[0] + a.x, c[1] + a.y, c[2] + a.z]);
    }
    let n = NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

#[test]
fn an_extrusion_offsets_to_its_closed_form_at_any_length_and_tilt() {
    let d = 0.1;
    for length in [0.1, 100.0] {
        for tilt in [1e-8, 1e-3] {
            let a = Vec3::new(tilt, 0.0, 1.0) * length;
            let base = extrusion(a);
            let (o, _) = off(&base, d, AIM).unwrap();
            for uv in grid() {
                let (c, cd) = (curve(uv.x), curve_d(uv.x));
                let n = cd.cross(a);
                let n = n * (d / n.length());
                let want = Point3::new(c.x, c.y, c.z) + a * uv.y + n;
                let got = o.point(uv);
                assert!(
                    got.distance(want) <= 1e-9 * (1.0 + length),
                    "{length} {tilt} {uv:?}: {got:?} {want:?}"
                );
            }
        }
    }
}

#[test]
fn an_aim_that_is_not_a_positive_number_is_refused_and_makes_no_surface() {
    let base = flat_net();
    for aim in [0.0, -1e-3, -0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        match off(&base, 0.1, aim) {
            Err(e @ OffsetError::Definition(_)) => {
                assert_eq!(e.kind(), ErrorKind::Refused, "{aim}: {e:?}");
            }
            other => panic!("{aim}: {other:?}"),
        }
    }
    // A distance of nothing is the surface itself, whatever the aim (nothing is fitted).
    let (same, map) = off(&base, 0.0, 0.0).unwrap();
    assert_eq!((same, map), (base, UvMap::IDENTITY));
}
