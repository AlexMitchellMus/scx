// Written for solidcorex. Apache-2.0.
//! The pin's #2811 (PR #26867): many hole rims rounded in one call.
//!
//! A plate 100 x 40 x 3 has 30 holes of radius 1 (6 rows of 5, 3.25 apart along x, 6 apart
//! along y), and every hole's top rim is rounded 0.3 in one call. The rims are far apart, so
//! their bands are clear of each other. The pin's fix skipped its per-split reclassification
//! of every rail and corner (quadratic in the rims); scx writes one draft with no such pass, so
//! the port is this body's result against its closed form.
//!
//! The volume is the plate's less its holes and one fillet ring per rim: a rim's round removes,
//! in the plane through its axis, the `r` square at the rim less the quarter disc centred `r`
//! into the material; Pappus turns that area's centroid about the hole's axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{Hole, plate};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate with `nx` holes in each of its 6 rows, and the hole centres.
fn plaque(nx: u32) -> (Brep, Vec<[f64; 2]>) {
    let centres: Vec<[f64; 2]> = (0..6)
        .flat_map(|j| (0..nx).map(move |i| [3.0 + 3.25 * f64::from(i), 5.0 + 6.0 * f64::from(j)]))
        .collect();
    let holes: Vec<Hole> = centres
        .iter()
        .map(|&centre| Hole {
            centre,
            radius: 1.0,
        })
        .collect();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    let made = plate(&frame, [100.0, 40.0], Length::from_mm(3.0), &holes, &doc).unwrap();
    (made.body, centres)
}

/// The edges at z = 3 on a hole's circle: the top rims.
fn top_rims(b: &Brep, centres: &[[f64; 2]]) -> Vec<EdgeId> {
    let on_rim = |p: Point3| {
        (p.z - 3.0).abs() < 1e-9
            && centres
                .iter()
                .any(|c| (fmath::hypot(p.x - c[0], p.y - c[1]) - 1.0).abs() < 1e-9)
    };
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                on_rim(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// #2811 (`hole_rim_fillets_far_apart_classify_only_their_split_face`): the 30 rims rounded
/// 0.3 in one call build one solid whose volume is the closed form's to 1e-6. The pin's count
/// of split-face classifications has no scx counterpart (no per-split pass to count).
#[test]
fn thirty_hole_rims_rounded_in_one_call_build_to_the_closed_form() {
    let (b, centres) = plaque(5);
    assert_eq!(centres.len(), 30);
    let rims = top_rims(&b, &centres);
    assert_eq!(rims.len(), 30, "one rim edge per hole");
    let r = 0.3;
    let ask = BlendAsk {
        edges: rims,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = volume(
        &got,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let removed = r * r - PI * r * r / 4.0;
    // The square's centroid is r/2 out from the rim; the quarter disc's centre is r out, and
    // its own centroid lies 4r/(3 pi) back towards the rim.
    let centroid = (r * r * (r / 2.0) - (PI * r * r / 4.0) * (r - 4.0 * r / (3.0 * PI))) / removed;
    let ring = removed * 2.0 * PI * (1.0 + centroid);
    let holes = 30.0;
    let want = 100.0 * 40.0 * 3.0 - holes * PI * 3.0 - holes * ring;
    assert!((v - want).abs() <= 1e-6 * want, "{v} vs {want}");
}

/// #2811's timing harness (`plaque_rim_fillets_scaling`): the round's cost must not grow with
/// the square of the rims (`--ignored --nocapture`).
#[test]
#[ignore = "timing harness"]
#[allow(clippy::disallowed_types)] // a wall-clock measurement, never run by the gates
fn plaque_rim_rounds_scaling() {
    for nx in [5, 10, 20, 30] {
        let (b, centres) = plaque(nx);
        let rims = top_rims(&b, &centres);
        let ask = BlendAsk {
            edges: rims,
            size: Size::Radius(Length::from_mm(0.3)),
            section: Section::Circle,
        };
        let t0 = std::time::Instant::now();
        with_cx(|cx| blend(&b, &[ask], cx)).unwrap_or_else(|e| panic!("{e:?}"));
        eprintln!(
            "timing {} rims round 0.3: {:.1} ms",
            centres.len(),
            t0.elapsed().as_secs_f64() * 1e3
        );
    }
}
