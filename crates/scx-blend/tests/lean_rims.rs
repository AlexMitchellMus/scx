// Written for solidcorex. Apache-2.0.
//! Row `PF11549` (#2395): both rims of a leaning hole through a plate rounded by half the
//! plate's thickness. The two rounds are one rolling ball's, so nothing of the hole's wall is left.
//!
//! The rims start on the wall's seam and, the hole leaning, their rails beside it, so each rail
//! is cut at the seam. The wall was then left as a face without width, with no volume and no
//! word; rounded one rim after the other, the second rail met the seam in its very end and was
//! refused.
//!
//! The volumes by Pappus. The ball's centre runs round a convex curve of length `L` about the
//! area `A` in the plate's middle plane. The section through it is a half disc of radius 1, area
//! `pi / 2`, its first moment about the centre `2 / 3`, and the curve turns once:
//! - a hole takes `2 A` and gives back `pi / 2 L - 2 / 3 * 2 pi`;
//! - a disc is `2 A + pi / 2 L + 4 pi / 3`.
//!
//! In a ball's shell of radii 8 and 10 the centre runs on the ball of 9, about the solid angle `W`:
//! the hole takes `(1000 - 512) / 3 W`, and by Gauss and Bonnet its curve turns `2 pi - W` in the
//! ball's surface, so it gives back `pi / 2 L - 2 / 3 (2 pi - W)`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(origin: [f64; 3], axis: [f64; 3]) -> Frame {
    Frame::new(Point3::from_array(origin), Vec3::from_array(axis), Vec3::X).unwrap()
}

/// The plate 20 x 20 x 2 and the cylinder of radius `r` through its middle, `lean` degrees off its
/// normal: the plate less the cylinder, or what both hold.
fn plate(r: f64, lean: f64, op: BooleanOp) -> Brep {
    let (s, c) = (sin(lean.to_radians()), cos(lean.to_radians()));
    under(Proofs::Prove, |cx| {
        let at = frame([-10.0, -10.0, 0.0], [0.0, 0.0, 1.0]);
        let slab = block(&at, [mm(20.0), mm(20.0), mm(2.0)], cx).unwrap().body;
        let axis = frame([0.0, -8.0 * s, 1.0 - 8.0 * c], [0.0, s, c]);
        let tool = cylinder(&axis, mm(r), mm(16.0), cx).unwrap().body;
        boolean(&slab, &tool, op, cx).unwrap().body
    })
}

/// The ball's shell of radii 8 and 10 with a hole of radius 1.5 up its `z > 0` side, `beside` mm from
/// its middle along `x`. The balls' seams run down the `+x` side.
fn shell(beside: f64) -> Brep {
    let up = [0.0, 0.0, 1.0];
    under(Proofs::Prove, |cx| {
        let mid = frame([0.0; 3], up);
        let [ball, inner] = [10.0, 8.0].map(|r| sphere(&mid, mm(r), cx).unwrap().body);
        let hollow = boolean(&ball, &inner, BooleanOp::Subtract, cx).unwrap();
        let tool = cylinder(&frame([beside, 0.0, 0.0], up), mm(1.5), mm(20.0), cx);
        boolean(&hollow.body, &tool.unwrap().body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges between the cylinder and another face whose points `on` all holds for.
fn rim(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let round = |f: scx_brep::FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
    };
    body.edges()
        .filter(|e| e.fins().any(|f| round(f.face)) && e.fins().any(|f| !round(f.face)))
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.1, 0.4, 0.7]
                .iter()
                .all(|t| on(curve.point(interval.min() + t * interval.length())))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn at_height(z: f64) -> impl Fn(Point3) -> bool {
    move |p| (p.z - z).abs() < 1e-6
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Brep {
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    under(proofs, |cx| blend(body, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// Both rims of [`plate`], in one ask.
fn both(body: &Brep, r: f64, proofs: Proofs) -> Brep {
    let edges = [0.0, 2.0].iter().flat_map(|z| rim(body, at_height(*z)));
    round(body, edges.collect(), r, proofs)
}

/// The length of the ellipse of semi-axes `a` and `b`, by the trapezoid rule, which converges
/// faster than any power on a closed smooth curve.
fn ellipse(a: f64, b: f64) -> f64 {
    let n = 400_u32;
    let step = TAU / f64::from(n);
    let at = |k: u32| hypot(a * sin(step * f64::from(k)), b * cos(step * f64::from(k)));
    step * (0..n).map(at).sum::<f64>()
}

/// Whether the body is `faces` faces with no cylinder left, the volume `exact`, and nothing to say
/// against it.
fn sound(body: &Brep, faces: usize, exact: f64, proofs: Proofs) {
    let walls = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
    assert_eq!((walls.count(), body.faces().count()), (0, faces));
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let v = volume(
        body,
        accuracy,
        &mut scratch,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    // a sampled round's net stands off the ball's tube by its fit, within the approximation
    let off = if proofs == Proofs::Prove { 2e-6 } else { 1e-4 };
    assert!((v.value - exact).abs() < off, "{} for {exact}", v.value);
    let report = under(proofs, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
}

fn hole(lean: f64) -> f64 {
    let (a, b) = (2.5 / cos(lean.to_radians()), 2.5);
    800.0 - TAU * a * b + FRAC_PI_2 * ellipse(a, b) - 4.0 * PI / 3.0
}

#[test]
fn both_rims_of_a_leaning_hole() {
    for (lean, proofs) in [
        (0.01, Proofs::Sample),
        (17.0, Proofs::Sample),
        (17.0, Proofs::Prove),
        (45.0, Proofs::Sample),
    ] {
        let plate = plate(1.5, lean, BooleanOp::Subtract);
        sound(&both(&plate, 1.0, proofs), 8, hole(lean), proofs);
    }
}

#[test]
fn both_rims_of_a_leaning_disc() {
    let (a, b) = (3.0 / cos(17.0_f64.to_radians()), 3.0);
    let exact = TAU * a * b + FRAC_PI_2 * ellipse(a, b) + 4.0 * PI / 3.0;
    let disc = plate(4.0, 17.0, BooleanOp::Intersect);
    let done = both(&disc, 1.0, Proofs::Sample);
    sound(&done, 4, exact, Proofs::Sample);
}

/// The seam's end is where the second rail crosses it, a rounding to either side.
#[test]
fn one_rim_after_the_other() {
    for (lean, proofs) in [
        (0.01, Proofs::Sample),
        (17.0, Proofs::Sample),
        (17.0, Proofs::Prove),
    ] {
        let mut body = plate(1.5, lean, BooleanOp::Subtract);
        for z in [2.0, 0.0] {
            let edges = rim(&body, at_height(z));
            body = round(&body, edges, 1.0, proofs);
        }
        sound(&body, 8, hole(lean), proofs);
    }
}

/// The two rails are `2 (1 - r)` apart up the plate, so the wall between them is that wide at its
/// narrowest and 1 / cos 17 = 1.046 times that at its widest. It stays from exactly the resolution,
/// `1e-5`, up, and goes at `8e-6`.
#[test]
fn a_wall_as_wide_as_the_resolution_stays() {
    let plate = plate(1.5, 17.0, BooleanOp::Subtract);
    for (r, faces) in [(0.999_99, 9), (0.999_995, 9), (0.999_996, 8)] {
        let body = both(&plate, r, Proofs::Sample);
        assert_eq!(body.faces().count(), faces, "radius {r}");
    }
}

/// Off to the far side of the balls' seams each rim is one edge; on their side the seams cut it in
/// two, and both rails cross the hole's own seam at one vertex.
#[test]
fn a_hole_beside_the_middle_of_a_balls_shell() {
    let n = 400_u32;
    let step = TAU / f64::from(n);
    let (mut length, mut angle) = (0.0, 0.0);
    for k in 0..n {
        let t = step * f64::from(k);
        let (x, y) = (2.5 * cos(t) - 4.0, 2.5 * sin(t));
        let (dx, dy) = (-2.5 * sin(t), 2.5 * cos(t));
        let z = (81.0 - x * x - y * y).sqrt();
        length += step * hypot(hypot(dx, dy), (x * dx + y * dy) / z);
        angle += step * (1.0 - z / 9.0) * (x * dy - y * dx) / (x * x + y * y);
    }
    let exact = 488.0 / 3.0 * (4.0 * PI - angle) + FRAC_PI_2 * length - 2.0 / 3.0 * (TAU - angle);
    for (beside, edges) in [(-4.0, 2), (4.0, 4)] {
        let shell = shell(beside);
        let rims = rim(&shell, |p| p.z > 0.0);
        assert_eq!(rims.len(), edges);
        let done = round(&shell, rims, 1.0, Proofs::Sample);
        sound(&done, 4, exact, Proofs::Sample);
    }
}
