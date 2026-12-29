// Written for solidcorex. Apache-2.0.
//! What [`first`] spent is in its report and in the scratch, built or not.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;

use super::*;

/// `f` with geometry promotion off, each step on `limit` units, and what it noted in the scratch.
fn noted<T>(limit: Option<u64>, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
    let doc = Document::default();
    let mut settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    if let Some(limit) = limit {
        settings = settings.with_budget(limit);
    }
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    (made, scratch.charged())
}

/// A ball of radius `10 sqrt 2` cut off at `y = 10` and at `z = 10`, every face a net, its two rims
/// that touch rounded by 1: the work of the report is the work noted. On a part of that work
/// nothing is built, and what was spent is noted all the same.
#[test]
fn the_work_is_noted_built_or_not() {
    let mm = Length::from_mm;
    let (smooth, _) = noted(None, |cx| {
        let corner = Frame::new(Point3::new(-20.0, -20.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [40.0, 30.0, 30.0].map(mm), cx).unwrap();
        let ball = scx_make::sphere(&Frame::WORLD, mm(200.0_f64.sqrt()), cx).unwrap();
        let both = boolean(&block.body, &ball.body, BooleanOp::Intersect, cx);
        both.unwrap().body
    });
    let edges = (smooth.faces())
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    let body = scx_bodyq::nurbs_twin(&smooth, &[]).unwrap().body;
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let opts = BlendOptions::default();
    let (made, charged) = noted(None, |cx| first(&body, &asks, &opts, cx));
    let work = made.unwrap().unwrap().done.report.work;
    assert_eq!(work, charged);
    for part in [4, 2] {
        let limit = work - work / part;
        let (made, charged) = noted(Some(limit), |cx| first(&body, &asks, &opts, cx));
        let refused = made.map(|m| m.is_some());
        assert!(
            matches!(
                refused,
                Err(InsertError::Exhausted(_) | InsertError::Plan(PlanError::Exhausted(_)))
            ),
            "{limit}: {refused:?}"
        );
        assert!(charged > limit, "{limit}: {charged}");
    }
}
