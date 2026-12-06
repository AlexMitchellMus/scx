// Written for solidcorex. Apache-2.0.
//! A blend that leaves a strip of the body thinner than the part resolves (row `PF1290`, the
//! pin's `strip_below_resolution`, #2404; its `issue_2404_build_near_size_bound.rs`). The
//! bridged block: a 20 x 4 x 10 block less the slot `8 <= x <= 12, z <= 9`, so a bridge 1 high
//! spans the slot under the top. Its top front edge (`y = 0, z = 10`) is chamfered `s` (the
//! plane `y + (10 - z) = s`) or rounded. At the bound (`s = 5`, the round's `5 + 2 sqrt 2`) the
//! blend passes through the bridge's back bottom edge and cuts the bridge through; just under
//! it, a strip of the bridge's back stands, `5 - s` high for the chamfer.
//!
//! - Above the resolution (1e-5) the strip stands: the chamfer builds its closed form, one
//!   solid. The pin builds 1e-4 under and refuses 7e-5, 5e-5 and 3e-5 under (strips 7e-5 to
//!   3e-5 high) as below its resolution, its sheet and body tolerances together; scx resolves
//!   them and builds each to its closed form (`docs/12-solidcore-bugs.md`,
//!   `strip-refused-above-resolution`).
//! - Within the resolution the strip's two sides are one place: the region takes it, the body
//!   comes apart, and the blend is refused `StripBelowResolution` naming the strip and the
//!   size that keeps it (the pin's: the size less a thousand of the edge's tolerance), as the
//!   pin refuses it. That size builds the closed form.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn cuboid(x0: f64, y0: f64, z0: f64, [dx, dy, dz]: [f64; 3]) -> Brep {
    let doc = Document::default();
    let outline = vec![
        Segment::line(q(x0, y0), q(x0 + dx, y0)),
        Segment::line(q(x0 + dx, y0), q(x0 + dx, y0 + dy)),
        Segment::line(q(x0 + dx, y0 + dy), q(x0, y0 + dy)),
        Segment::line(q(x0, y0 + dy), q(x0, y0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z0 + dz)), &doc)
        .unwrap()
        .body
}

/// The pin's bridged block (`wr696_band_cuts.rs`).
fn bridge() -> Brep {
    let block = cuboid(0.0, 0.0, 0.0, [20.0, 4.0, 10.0]);
    let slot = cuboid(8.0, -1.0, -1.0, [4.0, 6.0, 10.0]);
    with_cx(|cx| boolean(&block, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The top front edge, through `(2, 0, 10)`.
fn front_top(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                m.y.abs() < 1e-9 && (m.z - 10.0).abs() < 1e-9 && m.x > 0.5 && m.x < 19.5
            }
            EdgeShape::Collapsed => false,
        })
        .expect("the top front edge")
        .id()
}

/// The pin's closed form of the chamfer `s` (4 to 5): the plane `y + (10 - z) = s` over the
/// 16 of full section and the 4 of bridge.
fn chamfer_volume(s: f64) -> f64 {
    let knee = s - 4.0;
    let full = s * s / 2.0 - knee * knee / 2.0;
    let bridge = 4.0 * knee + (4.0 + s - 1.0) / 2.0 * (1.0 - knee);
    656.0 - 16.0 * full - 4.0 * bridge
}

/// The bridged block blended `size` by `section` (a chamfer's distance or a round's radius).
fn blended(size: f64, section: Section) -> Result<Brep, InsertError> {
    let b = bridge();
    let size = match section {
        Section::Chord => Size::Chamfer(Chamfer::Equal(mm(size))),
        _ => Size::Radius(mm(size)),
    };
    let asks = [BlendAsk {
        edges: vec![front_top(&b)],
        size,
        section,
    }];
    with_cx(|cx| blend(&b, &asks, cx)).map(|d| d.done.body)
}

/// One solid, its check clean.
fn assert_solid(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
}

/// The chamfer `s`, one solid of the closed-form volume.
fn chamfer_builds(s: f64) {
    let out = blended(s, Section::Chord).unwrap_or_else(|e| panic!("s {s}: {e:?}"));
    assert_solid(&out, &format!("s {s}"));
    let (got, want) = (vol(&out), chamfer_volume(s));
    assert!((got - want).abs() <= 1e-9 * want, "s {s}: {got} vs {want}");
}

/// The size a strip refusal names, panicking on any other answer.
fn strip_fit(got: Result<Brep, InsertError>, what: &str) -> Option<f64> {
    match got {
        Err(InsertError::Unrolled {
            why: RollWhy::StripBelowResolution { fits, .. },
            ..
        }) => fits,
        Err(e) => panic!("{what}: {e:?}"),
        Ok(_) => panic!("{what}: built"),
    }
}

/// The pin's `a_chamfer_leaving_a_strip_the_part_resolves_builds` (1e-4 under), and the three
/// sizes its `..._below_resolution_is_refused_...` refuses (7e-5, 5e-5, 3e-5 under): strips
/// over the resolution, each built to the closed form.
#[test]
fn a_chamfer_leaving_a_strip_the_part_resolves_builds() {
    for under in [1e-4, 7e-5, 5e-5, 3e-5] {
        chamfer_builds(5.0 - under);
    }
}

/// Strips 1e-5 high and less: refused by name with the pin's fit (the size less 0.01, a
/// thousand of the resolution); that size builds the closed form. Main refused them as
/// `Loose`, the body come apart.
#[test]
fn a_chamfer_leaving_a_strip_below_resolution_is_refused_with_the_size_that_keeps_it() {
    for under in [1e-5, 1e-6, 1e-7] {
        let s = 5.0 - under;
        let fit = strip_fit(blended(s, Section::Chord), &format!("under {under}"))
            .unwrap_or_else(|| panic!("under {under}: no fit"));
        assert!(
            (fit - (s - 0.01)).abs() <= 1e-12,
            "under {under}: fit {fit}"
        );
        chamfer_builds(fit);
    }
}

/// The pin's `a_round_keeps_the_strip_it_resolves_and_refuses_the_one_it_does_not`: under its
/// bound `5 + 2 sqrt 2` by 1.5e-4 the round builds one solid (the pin too); by 1.2e-4, 1e-4
/// and 7e-5 (strips 4.3e-5 to 2.5e-5 high) the pin refuses and scx builds; by 1e-5 and 1e-6
/// (strips within the resolution) both refuse by name.
#[test]
fn a_round_keeps_the_strip_it_resolves_and_refuses_the_one_it_does_not() {
    let bound = 5.0 + 2.0 * 2.0_f64.sqrt();
    for under in [1.5e-4, 1.2e-4, 1e-4, 7e-5] {
        let out = blended(bound - under, Section::Circle)
            .unwrap_or_else(|e| panic!("under {under}: {e:?}"));
        assert_solid(&out, &format!("under {under}"));
    }
    for under in [1e-5, 1e-6] {
        let r = bound - under;
        let fit = strip_fit(blended(r, Section::Circle), &format!("under {under}"));
        assert!(
            fit.is_some_and(|f| (f - (r - 0.01)).abs() <= 1e-12),
            "under {under}: fit {fit:?}"
        );
    }
}
