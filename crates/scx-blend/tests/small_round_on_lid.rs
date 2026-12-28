// Written for solidcorex. Apache-2.0.
//! A small round where a sloping lid cuts a post, or a hole in a block: its net is laid by the
//! contact normals in few spans, each long beside the round (row `PF10686`), and the Full check
//! proves the body all the same, reading the partial across the round without the rim's travel
//! (row `PF10743`).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, Edge, Use};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The rim of a post, or of a hole, of radius 10 under a lid of slope `slope`, rounded with
/// `r`: proved clean, the round's net under 512 spans (thousands before), and the volume moved
/// the right way by less than `r^2` times the rim's length (the spandrel's area is under
/// `0.6 r^2` at the sharpest of these rims).
fn rounded(hole: bool, slope: f64, r: f64) {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let up = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
    let post = scx_make::cylinder(&up, mm(10.0), mm(60.0), cx)
        .unwrap()
        .body;
    let top = Point3::new(0.0, 0.0, 15.0);
    let lid = Frame::new(top, Vec3::new(-slope, 0.0, 1.0), Vec3::Y).unwrap();
    let (x, y, z) = (lid.x().as_vec(), lid.y().as_vec(), lid.z().as_vec());
    let corner = Frame::new(top - x * 40.0 - y * 40.0 - z * 90.0, z, x).unwrap();
    let block = scx_make::block(&corner, [mm(80.0), mm(80.0), mm(90.0)], cx)
        .unwrap()
        .body;
    let stock = if hole {
        boolean(&block, &post, BooleanOp::Subtract, cx)
    } else {
        boolean(&post, &block, BooleanOp::Intersect, cx)
    };
    let stock = stock.unwrap().body;
    let edges: Vec<_> = (stock.edges())
        .filter(|e| {
            let faces: Vec<_> = e.uses().map(Use::face).collect();
            let has = |f: fn(&Surface) -> bool| faces.iter().any(|x| f(x.surface()));
            has(|s| matches!(s, Surface::Cylinder(_)))
                && has(|s| matches!(s, Surface::Plane(_)))
                && e.start().point().z > 0.0
        })
        .map(Edge::id)
        .collect();
    assert_eq!(edges.len(), 1, "hole {hole}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let body = blend(&stock, &[ask], cx).unwrap().done.body;
    let spans: Vec<usize> = (body.faces())
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => Some(b.base().spans().len()),
                _ => None,
            },
            _ => None,
        })
        .collect();
    assert!(
        !spans.is_empty() && spans.iter().all(|&n| n < 512),
        "{spans:?}"
    );
    let seen = scx_check::check(&body, cx, Scope::Full).unwrap();
    assert!(
        seen.is_clean(),
        "hole {hole}: {:?} {:?}",
        seen.list,
        seen.undecided
    );
    let size = |b| {
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let gone = size(&stock) - size(&body);
    let rim = 2.0 * core::f64::consts::PI * 10.0 * (1.0 + slope);
    assert!(0.0 < gone && gone < r * r * rim, "hole {hole}: {gone}");
}

#[test]
fn a_small_round_on_a_sloping_posts_rim_is_proved() {
    rounded(false, 0.25, 0.01);
}

#[test]
fn a_smaller_round_on_a_sloping_holes_rim_is_proved() {
    rounded(true, 0.1, 0.003);
}
