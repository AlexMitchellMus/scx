// Written for solidcorex. Apache-2.0.
//! PF1619: the mitre turn that ends on an end face (the pin's `blend_corner::end_face_mitre`,
//! solidcore's own). Two rounds share the face T at a vertex of four edges; their other faces
//! W and C are separated by a face F between the two unblended side edges. Both rounds run on
//! past the vertex, meet on their crease from P (their rails' crossing on T) to Q (where the
//! crease meets F), and each ends on F along its cut. scx refused it
//! `ViaSetback { Turn(Mitre), NotPlanar }` (SolidCraft's
//! `17600-fillet-rim-and-slot-edge-mitred-at-a-four-edge-corner`).
//!
//! The body here is the block `[0, 4] x [0, 4] x [0, 2]` with its corner at the origin cut off
//! by the plane `x + y + z = 2`: at `(0, 0, 2)` the top T (z = 2), the walls W (x = 0) and
//! C (y = 0) and the cut face F meet. The two top edges there are rounded by `r`: two equal
//! cylinders at right angles, so the crease lies on the plane `x = y` and the volume has a
//! closed form ([`taken`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, CornerError, EndFaceStep, InsertError, Size, TurnChoice, blend_with,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The block with its corner cut off, and its two top edges at the cut's top vertex (along y,
/// then along x).
fn cut_block() -> (Brep, [EdgeId; 2]) {
    let c = [
        p(2.0, 0.0, 0.0), // 0
        p(4.0, 0.0, 0.0), // 1
        p(4.0, 4.0, 0.0), // 2
        p(0.0, 4.0, 0.0), // 3
        p(0.0, 2.0, 0.0), // 4
        p(0.0, 0.0, 2.0), // 5: the vertex
        p(4.0, 0.0, 2.0), // 6
        p(4.0, 4.0, 2.0), // 7
        p(0.0, 4.0, 2.0), // 8
    ];
    let rings: [&[usize]; 7] = [
        &[0, 4, 3, 2, 1], // bottom
        &[5, 6, 7, 8],    // top T
        &[5, 8, 3, 4],    // x = 0, W
        &[5, 0, 1, 6],    // y = 0, C
        &[1, 2, 7, 6],    // x = 4
        &[2, 3, 8, 7],    // y = 4
        &[5, 4, 0],       // F
    ];
    let body = scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let edge = |q: Point3| {
        body.edges()
            .find(|e| {
                let (s, t) = (e.start().point(), e.end().point());
                ((s - c[5]).length() < 1e-9 && (t - q).length() < 1e-9)
                    || ((t - c[5]).length() < 1e-9 && (s - q).length() < 1e-9)
            })
            .map(scx_brep::Edge::id)
            .unwrap()
    };
    let edges = [edge(c[8]), edge(c[6])];
    (body, edges)
}

fn rounded(body: &Brep, edges: [EdgeId; 2], r: f64, turn: TurnChoice) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = vec![BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    blend_with(body, &asks, &opts, &mut cx).unwrap().done.body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

/// The volume one round of `r` takes: the shard outside its cylinder in the corner of T and
/// its wall, from the crease plane (`y = x` for the round along y) or F (`x + y + z = 2`),
/// whichever is farther from the vertex, to the far face (`y = 4`). In the section's
/// coordinates `s = x`, `w = 2 - z` the shard is `0 <= s <= a(w) = r - sqrt(r^2 - (r - w)^2)`,
/// `0 <= w <= r`, and its length is `4 - max(s, w - s)`; with `w = r (1 - cos t)` the
/// integrand is smooth and Simpson's rule converges fast.
fn taken(r: f64) -> f64 {
    let inner = |w: f64| {
        let a = r - (r * r - (r - w) * (r - w)).max(0.0).sqrt();
        let near = if a <= 0.5 * w {
            w * a - 0.5 * a * a
        } else {
            0.25 * w * w + 0.5 * a * a
        };
        4.0 * a - near
    };
    let n = 20_000;
    let h = core::f64::consts::FRAC_PI_2 / f64::from(n);
    let f = |i: u32| {
        let t = h * f64::from(i);
        inner(r * (1.0 - scx_num::fmath::cos(t))) * r * scx_num::fmath::sin(t)
    };
    let mut sum = f(0) + f(n);
    for i in 1..n {
        sum += f(i) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

#[test]
fn two_rounds_at_a_cut_corner_mitre_and_end_on_the_cut_face() {
    let (body, edges) = cut_block();
    let before = 32.0 - 4.0 / 3.0;
    assert!((vol(&body) - before).abs() <= 1e-12 * before);
    for r in [0.25, 0.5] {
        for turn in [TurnChoice::Mitre, TurnChoice::Auto] {
            let out = rounded(&body, edges, r, turn);
            assert_eq!(class(&out), Class::Solid, "r {r} {turn:?}");
            let want = before - 2.0 * taken(r);
            let v = vol(&out);
            assert!(
                (v - want).abs() <= 1e-7 * want,
                "r {r} {turn:?}: {v} against {want}"
            );
            // the crease is exact (the pin's `exact_mitre_curve`): the ellipse the plane
            // `x = y` cuts from both cylinders, from P on T down to Q on F, and
            // nothing is sampled
            assert_eq!(creases(&out, r), 1, "r {r} {turn:?}");
            assert!(sampled_warnings(&out).is_empty(), "r {r} {turn:?}");
        }
    }
}

/// The ellipse edges on the plane `x = y` that lie on both cylinders of radius `r` (axes
/// `x = r, z = 2 - r` and `y = r, z = 2 - r`).
fn creases(b: &Brep, r: f64) -> usize {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Ellipse(_),
                interval,
            } => (0..=16).all(|i| {
                let q = curve.point(interval.min() + interval.length() * f64::from(i) / 16.0);
                let on = |a: f64| (scx_num::fmath::hypot(a - r, q.z - (2.0 - r)) - r).abs() < 1e-9;
                (q.x - q.y).abs() < 1e-9 && on(q.x) && on(q.y)
            }),
            _ => false,
        })
        .count()
}

/// Rounds the two top edges at the cut vertex by `r` (the one along y, on W) and `q` (the one
/// along x, on C), Mitre.
fn rounded_two(body: &Brep, edges: [EdgeId; 2], r: f64, q: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = |e: EdgeId, size: f64| BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(size)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    blend_with(body, &[ask(edges[0], r), ask(edges[1], q)], &opts, &mut cx).map(|d| d.done.body)
}

/// PF1630: the pin's `EndFaceMitreCreaseLeavesRound`. With unequal rounds, `R` on W and
/// `q < R` on C, the crease leaves the small round where it reaches that round's rail on C
/// (`y = 0`, `z = 2 - q`): on the large round's cylinder there, at `x = R - sqrt(2 R q - q^2)`.
/// That is inside C (short of F, `x + z = 2`) exactly when `x > q`, so for `R > q (2 + sqrt 2)`:
/// the crease leaves the round before F and the mitre is refused (the pin's check). Below
/// that bound the mitre is built. Either edge the large one.
#[test]
fn a_crease_that_leaves_the_small_round_inside_its_wall_is_refused() {
    let (body, edges) = cut_block();
    let q = 0.25;
    let bound = q * (2.0 + core::f64::consts::SQRT_2);
    for big in [0.5, 0.6, 0.8] {
        assert!(big < bound);
        for pair in [[edges[0], edges[1]], [edges[1], edges[0]]] {
            let out = rounded_two(&body, pair, big, q).unwrap();
            assert_eq!(class(&out), Class::Solid, "R {big}");
        }
    }
    for big in [0.9, 1.0] {
        assert!(big > bound);
        for pair in [[edges[0], edges[1]], [edges[1], edges[0]]] {
            match rounded_two(&body, pair, big, q) {
                Err(InsertError::CornerSolve {
                    cause: CornerError::EndFace(EndFaceStep::CreaseLeavesRound),
                    ..
                }) => {}
                other => panic!("R {big}: {:?}", other.map(|_| ())),
            }
        }
    }
}
