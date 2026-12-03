// Written for solidcorex. Apache-2.0.
//! A cylinder cut by a plane at 45 degrees, its rims rounded (row `BL44`'s truth). The
//! slanted rim is an ellipse whose curvature at its major ends is `R cos² 45` over... the
//! radius of curvature there is `rho = R / cos² 45 = 2R` measured in the plane, and the
//! ball's centre lies past the edge's own centre of curvature once
//! `r (2 + sqrt 2) R > |C'|² ` (the edge's normal planes meet between it and the centre, so
//! its stations fold): for `R = 5` once `r > 1.46`.
//!
//! Truth: rounding both rims of a convex body by `r` gives its opening, the inner parallel
//! body `K_r` grown back by `r`. Here `K_r` is the same cut cylinder of radius `R - r`, its
//! base raised by `r` and its cut lowered by `r sqrt 2`, so its mean height is
//! `H - r (1 + sqrt 2)`. Steiner's formula gives the total area `S + 2 M r + 4 pi r²` of
//! `K_r`'s area `S` and mean-curvature integral `M` (one trapezoid rule over the rim's
//! turn, a periodic analytic integrand), and each face has its own closed form: the side
//! `2 pi R h`, the base `pi (R - r)²`, the cut `pi (R - r)² / cos 45`, the base's round a
//! quarter torus `2 pi r ((R - r) pi / 2 + r)` (Pappus). The slanted rim's round is the rest.
//!
//! The concave rim (a boss of radius `R` on a block cut at 45 degrees) never folds: the
//! centre lies outside the boss, away from the edge's centre of curvature.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The cylinder's radius and its cut's height on the axis.
const R: f64 = 5.0;
const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The block whose bottom face is the plane `z = H + y`, its normal `n` up the cut,
/// shifted `shift` along `n`.
fn slab(shift: f64) -> Brep {
    let (s, c) = fmath::sin_cos(FRAC_PI_4);
    let n = Vec3::new(0.0, -s, c);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, c, s);
    let o = Point3::new(0.0, 0.0, H) - x * 20.0 - y * 20.0 + n * shift;
    let frame = Frame::new(o, n, x).unwrap();
    scx_make::block(
        &frame,
        [mm(40.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder() -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &frame,
        mm(R),
        mm(3.0 * H),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The cylinder below the cut (convex rims).
fn cut() -> Brep {
    with_cx(|cx| {
        boolean(&cylinder(), &slab(0.0), BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A block below the cut with the cylinder standing on it (a concave slanted rim).
fn boss() -> Brep {
    with_cx(|cx| {
        boolean(&slab(-40.0), &cylinder(), BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The edges whose curve lies on the cylinder and, if `slanted`, on the cut, else not.
fn rims(body: &Brep, slanted: bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| {
                    let p = curve.point(*t);
                    let on_cut = (p.z - H - p.y).abs() < 1e-9;
                    ((p.x * p.x + p.y * p.y).sqrt() - R).abs() < 1e-9 && on_cut == slanted
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let done = with_cx(|cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    });
    with_cx(|cx| {
        let report = scx_check::check(&done, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(&done, cx, Contacts::Refused).unwrap();
    });
    done
}

fn area(f: Face<'_>) -> f64 {
    face_area(
        f,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cut cylinder's area and mean-curvature integral, radius `r0`, mean height `h`.
fn steiner(r0: f64, h: f64) -> (f64, f64) {
    let n: u32 = 4096;
    let step = 2.0 * PI / f64::from(n);
    let (mut side, mut mean) = (0.0, 0.0);
    for i in 0..n {
        let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step);
        let z = h + r0 * s;
        let tang = fmath::hypot(r0, r0 * c);
        side += r0 * z * step;
        mean += (0.5 * z + 0.5 * fmath::acos(-s * fmath::sin(FRAC_PI_4)) * tang) * step;
    }
    let disc = PI * r0 * r0;
    (disc * (1.0 + SQRT_2) + side, mean + PI * r0 * FRAC_PI_2)
}

fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} != {want}");
}

/// Both rims of the cut cylinder rounded by `r`: each face's area against its closed form.
fn convex(r: f64) {
    let body = cut();
    let mut edges = rims(&body, true);
    assert_eq!(edges.len(), 1);
    edges.extend(rims(&body, false));
    assert_eq!(edges.len(), 2);
    let done = rounded(&body, edges, r);
    let (k, h) = (R - r, H - r * (1.0 + SQRT_2));
    let (s, m) = steiner(k, h);
    let total = s + 2.0 * m * r + 4.0 * PI * r * r;
    let side = 2.0 * PI * R * h;
    let base = PI * k * k;
    let top = base * SQRT_2;
    let torus = 2.0 * PI * r * (k * FRAC_PI_2 + r);
    let (mut planes, mut sides, mut tori, mut rest, mut sum) =
        (vec![], vec![], vec![], vec![], 0.0);
    for f in done.faces() {
        let a = area(f);
        sum += a;
        match f.surface() {
            Surface::Plane(_) => planes.push(a),
            Surface::Cylinder(_) => sides.push(a),
            Surface::Torus(_) => tori.push(a),
            _ => rest.push(a),
        }
    }
    planes.sort_by(f64::total_cmp);
    assert_eq!(
        (planes.len(), sides.len(), tori.len(), rest.len()),
        (2, 1, 1, 1)
    );
    close("base", planes[0], base);
    close("cut", planes[1], top);
    close("side", sides[0], side);
    close("base round", tori[0], torus);
    close("slanted round", rest[0], total - side - base - top - torus);
    close("total", sum, total);
}

#[test]
fn rounds_on_a_slanted_rim_short_of_the_fold_match_their_closed_forms() {
    convex(1.0);
}

#[test]
fn rounds_on_a_slanted_rim_past_the_fold_match_their_closed_forms() {
    for r in [1.5, 2.0, 2.5] {
        convex(r);
    }
}

#[test]
fn a_concave_slanted_rim_rounds_to_a_solid() {
    let body = boss();
    let edges = rims(&body, true);
    assert_eq!(edges.len(), 1);
    for r in [1.0, 1.5, 2.0, 2.5] {
        let done = rounded(&body, edges.clone(), r);
        assert_eq!(done.faces().count(), body.faces().count() + 1);
    }
}
