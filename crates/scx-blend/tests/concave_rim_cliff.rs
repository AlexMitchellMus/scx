// Written for solidcorex. Apache-2.0.
//! A closed shoulder touching a wall that stands on its floor: the tangent cliff of row `SE1g`
//! with a concave rim (FC11-3). A frustum boss, radius 3 at its foot `z = 0` and 1 at `z = 6`,
//! stands on a plate `|x| <= 9`, `|y| <= 6`, `-9 <= z <= 0`, and a block `3 <= x <= 9`,
//! `|y| <= 6`, `0 <= z <= 4` stands on the plate beside it. The block's face `x = 3` touches the
//! boss's foot circle at `(3, 0, 0)`, where the boss's seam stands, and leans clear of the
//! frustum above it. The rim (the plate's top meeting the block's face) is concave, where the
//! pin's `tangent_cliff_join` asks it to be convex.
//!
//! The chamfer of the boss's foot fills the floor's corner. Past `x = 3` the fill would lie in
//! the block, which is material already, so the body is the chamfered boss on the plate alone,
//! united with the block: an independent build in two ops.
//!
//! The boss leans away from the cliff, so the chamfer's rail on it never reaches `x = 3`: the
//! cliff's plane cuts the chamfer in one hyperbola from the plate's rail back to it. Row
//! `FC12-1` builds that as the pin's crease trim does (`crease::tangent_ring`), for the concave
//! rim here and for the convex rim (the plate stopping at the cliff), which the pin builds.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 3.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The box `[x0, x1] x [y0, y1] x [z0, z1]`.
fn cuboid([x0, x1]: [f64; 2], [y0, y1]: [f64; 2], [z0, z1]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let pts = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep) -> Brep {
    with(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

/// The plate with the frustum boss on it.
fn bossed() -> Brep {
    let doc = Document::default();
    let plate = cuboid([-9.0, 9.0], [-6.0, 6.0], [-9.0, 0.0]);
    let boss = made::cone(&Frame::WORLD, [mm(R), mm(1.0)], mm(6.0), &doc)
        .unwrap()
        .body;
    both(&plate, &boss)
}

fn block() -> Brep {
    cuboid([3.0, 9.0], [-6.0, 6.0], [0.0, 4.0])
}

/// The boss's foot: the closed circle of radius `R` at `z = 0`.
fn foot(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (fmath::hypot(p.x, p.y) - R).abs() < 1e-9 && p.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

fn chamfer(body: &Brep, d: f64) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges: vec![foot(body)],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    with(|cx| blend(body, &asks, cx))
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

fn sound(b: &Brep, what: &str) {
    with(|cx| {
        let report = scx_check::check(b, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        scx_check::contract(b, cx, Contacts::Refused).unwrap();
    });
}

/// The independent build: the chamfered boss on the plate alone, united with the block. It
/// holds the truth for the one-op chamfer whatever route that takes.
fn truth(d: f64) -> f64 {
    let alone = chamfer(&bossed(), d).unwrap().done.body;
    let b = both(&alone, &block());
    sound(&b, "truth");
    vol(&b)
}

/// The same boss on a plate that stops at the cliff, `-9 <= x <= 3`: the tangent cliff with a
/// convex rim, which the pin's `tangent_cliff_join` takes.
fn convex() -> Brep {
    let doc = Document::default();
    let plate = cuboid([-9.0, 3.0], [-6.0, 6.0], [-9.0, 0.0]);
    let boss = made::cone(&Frame::WORLD, [mm(R), mm(1.0)], mm(6.0), &doc)
        .unwrap()
        .body;
    both(&plate, &boss)
}

/// The two truths, at `d = 0.5` and `d = 1`.
const TRUTH: [(f64, f64); 2] = [(0.5, 2_315.828_371_125_485_3), (1.0, 2_322.285_128_347_5)];

/// The pin's convex-rim volumes (its `blend` of the foot, `Blend::Chamfer`, on the same body
/// built by its sweeps and Booleans; 12-05 probe): 1379.8283711254855 at `d = 0.5`,
/// 1386.2851283475004 at `d = 1`.
const PIN_CONVEX: [f64; 2] = [1_379.828_371_125_485_5, 1_386.285_128_347_500_4];

/// The corner is classified as the tangent cliff, concave rim and all (scx has no rim
/// convexity gate; the pin's `tangent_cliff_join` has one, and refuses this body,
/// `CornerUnsupported`). The wall's rail (on the frustum, radius `3 - d / sqrt 10` at height
/// `3 d / sqrt 10`) is proved clear of the block's face, so the round's region is turned
/// whole, cut by the cliff's plane and added (row `FC12-1`): the chamfer adds what the
/// two-op build adds, to its truth.
#[test]
fn a_tangent_cliff_with_a_concave_rim_builds_to_its_two_op_truth() {
    let body = both(&bossed(), &block());
    sound(&body, "body");
    let asks = [BlendAsk {
        edges: vec![foot(&body)],
        size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    }];
    let p = scx_blend::plan(
        &body,
        &asks,
        mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let cliff = p
        .corners()
        .iter()
        .find(|c| {
            (body.vertex(c.vertex()).unwrap().point() - Point3::new(R, 0.0, 0.0)).length() < 1e-9
        })
        .unwrap();
    assert_eq!(
        cliff.kind(),
        scx_blend::CornerKind::Join(scx_blend::JoinKind::Cliff)
    );
    assert!(matches!(
        scx_blend::classify(&body, &p, &asks, cliff, &scx_blend::BlendOptions::default()),
        scx_blend::CornerRoute::Built(_)
    ));
    for (d, want) in TRUTH {
        let t = truth(d);
        assert!((t - want).abs() <= 1e-9 * want, "d {d}: truth {t}");
        let got = chamfer(&body, d).unwrap();
        let b = &got.done.body;
        sound(b, "chamfered");
        let v = vol(b);
        assert!((v - want).abs() <= 1e-9 * want, "d {d}: {v} != {want}");
        assert_eq!(got.made.len(), 1, "d {d}: one chamfer face");
    }
}

/// The convex rim (row `FC12-1`, the pin builds it, scx refused it `RibNeedsGeneral` before):
/// past the cliff's plane the region lies in the air, so the chamfer adds the same as at the
/// concave rim, where the block takes that part. Both the two-op truth's gain and the pin's
/// volumes agree to 1e-9.
#[test]
fn a_tangent_cliff_on_a_frustum_with_a_convex_rim_builds_as_the_pin() {
    let body = convex();
    sound(&body, "body");
    let base = vol(&body);
    let concave = vol(&both(&bossed(), &block()));
    for ((d, want), pin) in TRUTH.into_iter().zip(PIN_CONVEX) {
        let got = chamfer(&body, d).unwrap();
        let b = &got.done.body;
        sound(b, "chamfered");
        let v = vol(b);
        let gain = want - concave;
        assert!(
            (v - base - gain).abs() <= 1e-9 * want,
            "d {d}: gains {} != {gain}",
            v - base
        );
        assert!((v - pin).abs() <= 1e-9 * pin, "d {d}: {v} != pin {pin}");
    }
}
