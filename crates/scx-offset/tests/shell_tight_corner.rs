// Written for solidcorex. Apache-2.0.
//! Parts with tight corners (row PF971, the pin's
//! `tight_corner_filleted_parts_shell_in_both_directions`, research 88 "offset-gaps port
//! slice 5 as built"): a 40 x 20 x 20 box with its upright edges rounded 2 and then its top
//! edges 5, so each top corner is bridged by a rational biquadratic patch closing to a pole
//! (the tight corner, PF102), and the #17346 pocket (the box less a 20 x 10 x 10 cut, its
//! upright edges 2 and its floor's edges 5). A shell reads their rounds first: the rails
//! running into a patch's pole are proved tangent (`scx_surface::seam_angle`'s cones cut
//! along the collapsed side), where they ran the budget out before.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_blend::{BlendAsk, BlendOptions, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_local::blend::{Recognised, identify};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            // The nearest of 1000 points along it: `q` lies on one edge (the pin's pick).
            let d = (0..=1000)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-2, "no edge at {q:?}");
    best.1.unwrap()
}

fn round(body: &Brep, at: &[[f64; 3]], r: f64) -> Brep {
    let asks = [BlendAsk {
        edges: at.iter().map(|&q| edge_at(body, q)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| scx_blend::blend_with(body, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The convex rounded box.
fn convex() -> Brep {
    let b = block([0.0; 3], [40.0, 20.0, 20.0]);
    let b = round(
        &b,
        &[
            [0.0, 0.0, 10.0],
            [40.0, 0.0, 10.0],
            [40.0, 20.0, 10.0],
            [0.0, 20.0, 10.0],
        ],
        2.0,
    );
    let d = 2.0 * (1.0 - 0.5_f64.sqrt());
    round(
        &b,
        &[
            [20.0, 0.0, 20.0],
            [40.0, 10.0, 20.0],
            [20.0, 20.0, 20.0],
            [0.0, 10.0, 20.0],
            [d, d, 20.0],
            [40.0 - d, d, 20.0],
            [40.0 - d, 20.0 - d, 20.0],
            [d, 20.0 - d, 20.0],
        ],
        5.0,
    )
}

/// The #17346 concave pocket.
fn concave() -> Brep {
    let outer = block([0.0; 3], [40.0, 20.0, 20.0]);
    let cut = block([10.0, 0.0, 10.0], [20.0, 10.0, 10.0]);
    let b = with_cx(|cx| boolean(&outer, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let b = round(&b, &[[10.0, 10.0, 15.0], [30.0, 10.0, 15.0]], 2.0);
    let d = 2.0 * (1.0 - 0.5_f64.sqrt());
    round(
        &b,
        &[
            [10.0, 5.0, 10.0],
            [20.0, 10.0, 10.0],
            [30.0, 5.0, 10.0],
            [10.0 + d, 10.0 - d, 10.0],
            [30.0 - d, 10.0 - d, 10.0],
        ],
        5.0,
    )
}

/// Each patch reads as a round in a chain with the cylinder its rails run along, within a
/// budget the unproved rails ran out of (2e7 units over one face before).
#[test]
fn a_tight_corner_patch_reads_as_a_round() {
    for (b, chains) in [(convex(), 4), (concave(), 2)] {
        let mut found = 0;
        for f in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        {
            let d = Document::default();
            let settings = Settings::new().with_budget(5_000_000);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let Ok(Recognised::Found(chain)) = identify(&b, f.id(), &mut cx) else {
                panic!("{:?} is not read as a round", f.id());
            };
            assert!(chain.faces().contains(&f.id()));
            assert!(chain.faces().len() >= 2, "{:?}", chain.faces());
            found += 1;
        }
        assert_eq!(found, chains);
    }
}
