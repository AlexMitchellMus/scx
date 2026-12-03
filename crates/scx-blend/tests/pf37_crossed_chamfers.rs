// Written for solidcorex. Apache-2.0.
//! PF37: the pin's #24197 case `7770` (SolidCraft's hole-rim chamfer meeting a disc-rim
//! chamfer), call 8.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn cylinder(x: f64, r: f64, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = vec![Segment::circle(Point2::new(x, 0.0), r, Sense::Forward)];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The one edge, at height 10, whose middle lies `r` from `(x, 0)`.
fn rim(body: &Brep, x: f64, r: f64) -> EdgeId {
    let centre = Point3::new(x, 0.0, 10.0);
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.z - 10.0).abs() < 1e-9 && ((m - centre).length() - r).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "rim r {r} about x {x}");
    found[0]
}

fn chamfer(body: &Brep, edge: EdgeId, d: f64) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(body, &asks, cx))
}

/// The disc `r 50 x 10` with the through hole `r 5` about `(35, 0)`, the hole's top rim
/// chamfered 6 (out to `r 11`, reaching `x = 46`).
fn disc_with_chamfered_hole() -> Brep {
    let disc = cylinder(0.0, 50.0, 0.0, 10.0);
    let hole = cylinder(35.0, 5.0, -1.0, 11.0);
    let holed = with_cx(|cx| boolean(&disc, &hole, BooleanOp::Subtract, cx).unwrap().body);
    chamfer(&holed, rim(&holed, 35.0, 5.0), 6.0)
        .unwrap()
        .done
        .body
}

/// SolidCraft's closed form (case `7770`): the disc less the hole, the hole's chamfer and the
/// rim's, plus the region both chamfers take (at height `z` in `[4, 10]` the hole chamfer's
/// disc, centre 35 out, radius `z + 1`, outside the rim chamfer's circle, radius `54 - z`:
/// `pi (z + 1)^2` less the lens of the two circles, by Gauss-Legendre).
fn truth() -> f64 {
    let lens = |r1: f64, r2: f64, d: f64| {
        let a1 = fmath::acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1));
        let a2 = fmath::acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2));
        let segment = |a: f64| a - fmath::sin(a) * fmath::cos(a);
        r1 * r1 * segment(a1) + r2 * r2 * segment(a2)
    };
    // 8-point Gauss-Legendre on 4000 panels over z in [4, 10]
    let gl = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    let n = 4000;
    let h = 6.0 / f64::from(n);
    let mut both = 0.0;
    for i in 0..n {
        let c = 4.0 + (f64::from(i) + 0.5) * h;
        for (x, w) in gl {
            for s in [-1.0, 1.0] {
                let z = c + s * x * h / 2.0;
                let (r1, r2) = (z + 1.0, 54.0 - z);
                // the part of the hole chamfer's disc outside the rim chamfer's circle
                let outside = if 35.0 + r1 <= r2 {
                    0.0
                } else {
                    PI * r1 * r1 - lens(r1, r2, 35.0)
                };
                both += w * h / 2.0 * outside;
            }
        }
    }
    let disc = PI * 2500.0 * 10.0;
    let hole = PI * 25.0 * 10.0;
    let hole_chamfer = PI * 2.0 * (25.0 + 55.0 + 121.0) - PI * 25.0 * 6.0;
    let rim_chamfer = PI * 2500.0 * 6.0 - PI * 2.0 * (44.0 * 44.0 + 44.0 * 50.0 + 2500.0);
    disc - hole - hole_chamfer - rim_chamfer + both
}

#[test]
fn the_truth_is_solidcrafts() {
    assert!((truth() - 71_541.813_791_499_3).abs() < 1e-6, "{}", truth());
}

/// The disc's top rim chamfered 6 (in to `r 44`) across the hole's chamfer: the two chamfer
/// cones cross, and the result is the closed form, 6 faces.
#[test]
fn a_rim_chamfer_crossing_a_hole_rim_chamfer_takes_their_union() {
    let body = disc_with_chamfered_hole();
    let done = chamfer(&body, rim(&body, 0.0, 50.0), 6.0);
    let out = match done {
        Ok(b) => b.done.body,
        Err(e) => panic!("{e:?}"),
    };
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(out.faces().len(), 6);
    let v = vol(&out);
    assert!(
        (v - truth()).abs() <= 1e-9 * truth(),
        "{v} against {}",
        truth()
    );
}
