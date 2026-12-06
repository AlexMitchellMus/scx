// Written for solidcorex. Apache-2.0.
//! `thicken` of a sphere patch whose rim edges are NURBS curves (row `PF1466`, SolidCraft's
//! #23077, where the rim is a sphere cut by a cylinder): a sphere's offset scales space about
//! its centre, so each rim's image is the rim scaled, at its own parameter, and its wall is a
//! plane where the rim lies in one through the centre, else the surface ruled between the
//! rim and its image (a cone on the centre). Here the patch is the latitude-longitude quad
//! `0 <= u <= 1/4`, `0.6 <= v <= 0.8` of the unit-parameter sphere, its four rims the sphere's
//! own iso arcs as rational NURBS (two meridians, planar walls; two parallels, ruled walls).
//! The volume is judged against the closed form `dl (z1 - z0) ((R + t)^3 - R^3) / (3 R)` (the
//! solid angle `dl (sin phi1 - sin phi0)` of the quad), read nowhere from the kernel's build.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_offset::{Join, Thicken, thicken};
use scx_surface::{Sphere, Surface};

const R: f64 = 52.5;
const V: [f64; 2] = [0.6, 0.8];

fn sphere() -> Surface {
    Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap())
}

/// The quad's sheet: one face on the sphere, its four edges the sphere's net along the uv
/// sides (exact rational arcs), each pcurve its uv side.
fn patch() -> Brep {
    let surface = sphere();
    let net = surface
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let corners =
        [(0.0, V[0]), (0.25, V[0]), (0.25, V[1]), (0.0, V[1])].map(|(u, v)| Point2::new(u, v));
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edges = Vec::new();
    let mut pcurves = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let curve = scx_nurbs_surface::parameter_line::extract(
            &net,
            [a.x, a.y],
            [b.x, b.y],
            &mut Budget::unlimited(),
        )
        .unwrap();
        edges.push(SplineEdge {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: unit,
            ends: [i, (i + 1) % 4],
            accuracy: None,
        });
        pcurves.push(SplinePcurve {
            edge: i,
            sense: Sense::Forward,
            pcurve: Curve2::Line(Line2::new(a, b - a).unwrap()),
            interval: unit,
        });
    }
    let body = SplineBody {
        points: corners.iter().map(|&uv| surface.point(uv)).collect(),
        edges,
        collapsed: Vec::new(),
        faces: vec![SplineFace {
            surface,
            front: Sense::Forward,
            loops: vec![(0..4).map(|i| (i, Sense::Forward)).collect()],
            pcurves,
        }],
        kind: BodyKind::Sheet,
    };
    scx_make::spline_body(&body, &PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn thick(sheet: &Brep, how: Thicken) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The NURBS-rimmed quad thickened 0.03 out and 0.5 in builds a sound solid of six faces
/// whose volume is the shell sector's closed form.
#[test]
fn a_sphere_patch_with_spline_rims_thickens_out_and_in() {
    let sheet = patch();
    let s = sphere();
    let z = V.map(|v| s.point(Point2::new(0.0, v)).z);
    let dl = core::f64::consts::FRAC_PI_2;
    for (how, [lo, hi]) in [
        (Thicken::Out(Length::from_mm(0.03)), [R, R + 0.03]),
        (Thicken::In(Length::from_mm(0.5)), [R - 0.5, R]),
    ] {
        let body = thick(&sheet, how);
        let class = scx_check::check(
            &body,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Import,
        )
        .unwrap()
        .class;
        assert_eq!(class, Class::Solid, "{how:?}");
        assert_eq!(body.faces().len(), 6, "{how:?}");
        let truth = dl * (z[1] - z[0]) * (hi * hi * hi - lo * lo * lo) / (3.0 * R);
        let got = vol(&body);
        assert!(
            (got - truth).abs() <= 1e-8 * truth,
            "{how:?}: {got} vs {truth}"
        );
    }
}
