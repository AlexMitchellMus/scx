// Written for solidcorex. Apache-2.0.
//! A ball with two flats whose rims pass close by each other, and a small hole in the first flat near its
//! rim (row `PF13327`). The first flat's rim is blended so wide that the blend runs over on to the second
//! flat, and its edge on the first flat crosses the hole's mouth. The plan names the ball's face alone, which
//! the blend is off, and the hole's wall was then taken for a feature the blend strays into and refused.
//!
//! The volumes [`THROUGH`], [`BLIND`] and [`WIDE`] are the integral of the slices `z = const`: a disc of the
//! rounded ball's radius there, less the segment the second flat cuts off, less the hole's disc within both.
//! They were made outside scx, by Gauss's rule between the slices' kinks, and stand still to 1e-8 from 40 to
//! 320 points a piece. The other shapes are held to the blend made first and the opening cut after, which is
//! the same difference of bodies.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The ball's radius, the first flat's height, the second one's distance from the centre and the gap
/// between the rims along the ball.
const BIG: f64 = 30.0;
const TOP: f64 = 22.0;
const OFF: f64 = 16.0;
const GAP: f64 = 0.4;
/// The hole's radius, and how far its axis stands inside the first rim.
const HOLE: f64 = 0.4;
const INSET: f64 = 1.2;

/// A through hole and a round of 2.4; a hole 5 deep; a through hole and a round of 3.
const THROUGH: f64 = 91_983.904_253_422;
const BLIND: f64 = 91_985.258_108_669;
const WIDE: f64 = 91_975.092_402_088;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The way `seam` round z.
fn way(seam: f64) -> Vec3 {
    Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0)
}

/// The ball with its two flats, its seam `seam` round from +x.
fn part(seam: f64) -> Brep {
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, way(seam)).unwrap();
    let ball = with_cx(Proofs::Prove, |cx| scx_make::sphere(&at, mm(BIG), cx))
        .unwrap()
        .body;
    let lean = fmath::acos(TOP / BIG) + fmath::acos(OFF / BIG) + GAP / BIG;
    let normals = [
        (Vec3::Z, Vec3::X, TOP),
        (
            Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean)),
            Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean)),
            OFF,
        ),
    ];
    normals.into_iter().fold(ball, |body, (z, x, far)| {
        let corner = Point3::ORIGIN + z * far - x * 100.0 - z.cross(x) * 100.0;
        let f = Frame::new(corner, z, x).unwrap();
        let size = [mm(200.0), mm(200.0), mm(100.0)];
        let beyond = with_cx(Proofs::Prove, |cx| scx_make::block(&f, size, cx));
        cut(&body, &beyond.unwrap().body)
    })
}

/// What is cut down into the first flat at `turn` round the rim from the place nearest the second flat.
#[derive(Clone, Copy)]
enum Cut {
    /// A hole down to `bottom`, its seam `seam` round from +x.
    Hole { bottom: f64, seam: f64 },
    /// A slot 0.8 by 1.6, down to 5 below the flat.
    Slot,
    /// A pocket of radius 1 so shallow that the round takes some of its floor.
    Pocket,
}

const DEEP: Cut = Cut::Hole {
    bottom: -40.0,
    seam: 0.0,
};
const SHALLOW: Cut = Cut::Hole {
    bottom: TOP - 5.0,
    seam: 0.0,
};

fn tool(what: Cut, turn: f64) -> Brep {
    let far = (BIG * BIG - TOP * TOP).sqrt() - INSET;
    let mid = Point3::ORIGIN + way(turn) * far;
    with_cx(Proofs::Prove, |cx| match what {
        Cut::Hole { bottom, seam } => {
            let f = Frame::new(mid + Vec3::Z * bottom, Vec3::Z, way(seam)).unwrap();
            scx_make::cylinder(&f, mm(HOLE), mm(80.0), cx).unwrap().body
        }
        Cut::Pocket => {
            let f = Frame::new(mid + Vec3::Z * (TOP - 0.05), Vec3::Z, Vec3::X).unwrap();
            scx_make::cylinder(&f, mm(1.0), mm(40.0), cx).unwrap().body
        }
        Cut::Slot => {
            let (x, y) = (way(turn), Vec3::Z.cross(way(turn)));
            let corner = mid + Vec3::Z * (TOP - 5.0) - x * 0.4 - y * 0.8;
            let f = Frame::new(corner, Vec3::Z, x).unwrap();
            scx_make::block(&f, [mm(0.8), mm(1.6), mm(40.0)], cx)
                .unwrap()
                .body
        }
    })
}

/// The first flat's rim, all its pieces.
fn rim(body: &Brep) -> Vec<EdgeId> {
    let far = (BIG * BIG - TOP * TOP).sqrt();
    let on = |p: Point3| (p.z - TOP).abs() < 1e-6 && (fmath::hypot(p.x, p.y) - far).abs() < 1e-6;
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7, 1.0]
                .iter()
                .all(|k| on(curve.point(interval.min() + interval.length() * k))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(size: f64) -> (Size, Section) {
    (Size::Radius(mm(size)), Section::Circle)
}

fn chamfer(size: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord)
}

fn blended(body: &Brep, (size, section): (Size, Section), proofs: Proofs, what: &str) -> Brep {
    let edges = rim(body);
    assert!(!edges.is_empty(), "{what}: no rim");
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(proofs, |cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body
}

/// `body`'s volume, once the Full check takes it.
fn sound(body: &Brep, what: &str) -> f64 {
    let class = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap().class
    });
    assert_eq!(class, Class::Solid, "{what}");
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut free) = (Scratch::new(), Budget::unlimited());
    volume(body, accuracy, &mut scratch, &mut free, &Stop::new())
        .unwrap()
        .value
}

fn holds(body: &Brep, want: f64, what: &str) {
    let v = sound(body, what);
    assert!((v - want).abs() <= 1e-5, "{what}: volume {v}, want {want}");
}

/// The hole through or blind, its mouth crossed by a round of 2.4 or 3: the integrated volumes, wherever
/// the hole's seam and the ball's stand, proved and sampled.
#[test]
fn a_round_on_to_a_second_flat_is_cut_by_the_hole_its_edge_crosses() {
    for (cut_as, size, want) in [
        (DEEP, 2.4, THROUGH),
        (SHALLOW, 2.4, BLIND),
        (DEEP, 3.0, WIDE),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = cut(&part(0.0), &tool(cut_as, 0.0));
            let what = format!("{size} {want} {proofs:?}");
            let faces = if matches!(cut_as, Cut::Hole { bottom, .. } if bottom > 0.0) {
                6
            } else {
                5
            };
            let out = blended(&body, round(size), proofs, &what);
            holds(&out, want, &what);
            assert_eq!(out.faces().count(), faces, "{what}");
        }
    }
    for (ball, hole) in [
        (0.6131, 0.0),
        (0.0, 0.6131),
        (3.0, 1.9),
        (0.02, 3.1),
        (-1.0, -1.6),
    ] {
        let what = format!("seams at {ball} and {hole}");
        let through = Cut::Hole {
            bottom: -40.0,
            seam: hole,
        };
        let body = cut(&part(ball), &tool(through, 0.0));
        holds(
            &blended(&body, round(2.4), Proofs::Prove, &what),
            THROUGH,
            &what,
        );
    }
}

/// The same part with every face a spline.
#[test]
fn the_spline_copy_of_the_part_gives_the_same_volume() {
    let body = scx_bodyq::nurbs_twin(&cut(&part(0.0), &tool(SHALLOW, 0.0)), &[])
        .unwrap()
        .body;
    let out = blended(&body, round(2.4), Proofs::Sample, "splines");
    holds(&out, BLIND, "splines");
}

/// A hole farther round the rim, a slot, two holes and a chamfer, each against the blend made first and
/// the same cut after it.
#[test]
fn a_blend_and_the_cuts_it_crosses_give_one_body_in_either_order() {
    for (what, cuts, how) in [
        ("30 degrees round", vec![(SHALLOW, 0.52)], round(2.4)),
        ("a pocket", vec![(Cut::Pocket, 0.0)], round(2.4)),
        ("a slot", vec![(Cut::Slot, 0.0)], round(2.4)),
        (
            "two holes",
            vec![(SHALLOW, -0.1), (SHALLOW, 0.4)],
            round(2.4),
        ),
        ("a chamfer", vec![(SHALLOW, 0.0)], chamfer(1.2)),
        (
            "a chamfer over a slot",
            vec![(Cut::Slot, 0.1)],
            chamfer(1.2),
        ),
    ] {
        let whole = part(0.0);
        let cut_all = |b: Brep| {
            cuts.iter()
                .fold(b, |b, (c, turn)| cut(&b, &tool(*c, *turn)))
        };
        let after = cut_all(blended(&whole, how.clone(), Proofs::Prove, what));
        let first = blended(&cut_all(whole), how, Proofs::Prove, what);
        holds(&first, sound(&after, what), what);
        assert_eq!(first.faces().count(), after.faces().count(), "{what}");
        assert_eq!(first.edges().count(), after.edges().count(), "{what}");
    }
}
