// Written for solidcorex. Apache-2.0.
//! The work of [`rims_trim`](super::rims_trim)'s splits and its stitch, on its caller's budget.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

use super::*;
use crate::{BlendOptions, Size};

/// `f` with geometry promotion off, and what it noted in a scratch of its own.
fn noted<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    assert_eq!(scratch.unreported(), 0, "nothing failed");
    (made, scratch.charged())
}

/// A ball of radius `10 sqrt 2` cut off at `y = 10` and at `z = 10`, every face a net: its two rims
/// touch at `(0, 10, 10)`. With them, asked at 1, and the touch.
fn two_rims() -> (Brep, Vec<Rim>, [Touch; 1]) {
    let at = |x, y, z| Point3::new(x, y, z);
    let mm = Length::from_mm;
    let (smooth, _) = noted(|cx| {
        let corner = Frame::new(at(-20.0, -20.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [40.0, 30.0, 30.0].map(mm), cx).unwrap();
        let ball = scx_make::sphere(&Frame::WORLD, mm(200.0_f64.sqrt()), cx).unwrap();
        let both = boolean(&block.body, &ball.body, BooleanOp::Intersect, cx);
        both.unwrap().body
    });
    let rims: Vec<Rim> = smooth
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(|f| Rim {
            arcs: (f.uses())
                .map(|u| Arc1 {
                    edge: u.edge().id(),
                    ask: 0,
                    forward: u.record().sense == Sense::Forward,
                })
                .collect(),
        })
        .collect();
    assert_eq!(rims.len(), 2);
    let middle = |r: &Rim| match smooth.edge(r.arcs[0].edge).unwrap().shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => c.frame().origin(),
        other => panic!("{other:?}"),
    };
    let normal = middle(&rims[0]) - middle(&rims[1]);
    let plane = Cut {
        at: at(0.0, 10.0, 10.0),
        normal: normal.normalized().unwrap().into(),
    };
    let body = scx_bodyq::nurbs_twin(&smooth, &[]).unwrap().body;
    let touch = Touch {
        rims: [0, 1],
        plane,
    };
    (body, rims, [touch])
}

/// `alone` was noted once and is on `budget` once, with the few units of reading what it made.
fn once(alone: u64, charged: u64, budget: &Budget, what: &str) {
    assert_eq!(charged, alone, "{what}");
    let used = budget.used();
    assert!(
        (alone..2 * alone).contains(&used),
        "{what}: {used} of {alone}"
    );
}

/// The splits and the stitch are charged to the budget once and noted in the scratch once, each by
/// what the same split or stitch asked by itself reports.
#[test]
fn the_splits_and_the_stitch_are_paid_once() {
    let (body, rims, touches) = two_rims();
    let asks = [BlendAsk {
        edges: rims.iter().flat_map(|r| &r.arcs).map(|a| a.edge).collect(),
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let opts = BlendOptions::default();
    let mut rings = Vec::new();
    for (k, rim) in rims.iter().enumerate() {
        let (sheet, _) = noted(|cx| {
            let reads = opts.reads(cx.settings.proofs);
            ring(&body, &asks, rim, reads, &mut Budget::unlimited(), cx)
        });
        let sheet = sheet.unwrap().unwrap();
        let faces: Vec<FaceId> = sheet.faces.iter().map(SheetFace::face).collect();
        let mut plane = touches[0].plane;
        if k == 1 {
            plane.normal = -plane.normal;
        }
        let tool = section_plane(plane).unwrap();
        let (alone, _) = noted(|cx| {
            let tools = [Tool::Surface(&tool)];
            let done = split_faces(&sheet.body, &faces, &tools, cx).unwrap();
            done.report.work
        });
        assert!(alone > 0);
        let mut budget = Budget::unlimited();
        let (ring, charged) = noted(|cx| cut_back(sheet, &[(0, plane)], &mut budget, cx));
        once(alone, charged, &budget, &format!("the split of rim {k}"));
        rings.push(ring.unwrap().unwrap());
    }
    let (seams, _) = noted(|cx| met(&mut rings, 0, [0, 1], &mut Budget::unlimited(), cx));
    let seams = seams.unwrap().unwrap();
    let (alone, _) = noted(|cx| {
        let parts: Vec<&Brep> = rings.iter().map(|r| &r.sheet.body).collect();
        let gap = cx.doc.resolution().approx();
        let sewn = stitch_along(&parts, &seams, gap, Want::Sheets, cx).unwrap();
        sewn.done.report.work
    });
    assert!(alone > 0);
    let mut budget = Budget::unlimited();
    let (sheet, charged) = noted(|cx| joined(rings, &seams, &mut budget, cx));
    assert!(sheet.unwrap().is_some());
    once(alone, charged, &budget, "the stitch");
}
