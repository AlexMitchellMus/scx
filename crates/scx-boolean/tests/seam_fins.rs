// Written for solidcorex. Apache-2.0.
//! A block whose face lies within the resolution of a cylinder's wall along the cylinder's
//! seam line, against the same block turned a quarter turn off the seam (PF3552).
//!
//! The cylinder of radius 5 and height 6 on the z axis has its seam on `+X`. The block is a
//! unit cube whose face `x = 5 + e` stands `e` off the wall along the seam line, with `e` from
//! `-1e-5` (sunk by the zone) to `1e-5` (apart by it). The control is the same cube with its
//! face `y = 5 + e`, the same distance off the wall, a quarter turn from the seam.
//!
//! The wall and the face touch along a line (12-12 depth ruling: a lens proved under the
//! zone is a touch; sunk by the zone they cross and are one solid, row PF6252), and that line is the only link between the two solids. So the union is
//! two solids meeting at one edge of four fins (D5, PF3404). That body is valid under the
//! contract a D5 body carries (`Contacts::Radial`) and not under `Contacts::Refused`. The
//! review that filed PF3552 checked it under `Refused` alone.
//!
//! The seam does not change the answer. Both placements build the same solids, faces,
//! vertices and volume, and the seam's edge is the only extra edge. The volume is the
//! cylinder's `150 pi` plus the cube's 1, within 1e-9 relative: the lens under the zone is
//! at most `e` deep, `2 sqrt(2 R e)` wide and 1 long, about 3e-8 in volume. The pin builds
//! the same counts for every `e` under the zone. At `e = 1e-5` it calls the solids apart
//! (9/15/10), where the float gap is 9.999999999621e-6, under the zone, and scx keeps the
//! touch.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).expect("accuracy"),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("volume")
    .value
}

/// What a union built: solids, faces, edges, vertices, edges of four fins, volume.
fn union(a: &Brep, b: &Brep, doc: Document, tag: &str) -> [f64; 6] {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let body = &done.body;
    scx_check::contract(body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{tag}: not valid as D5: {e:?}"));
    let four = body.edges().filter(|e| e.fins().len() == 4).count();
    [
        body.regions().filter(|r| r.is_solid()).count() as f64,
        body.faces().count() as f64,
        body.edges().count() as f64,
        body.vertices().count() as f64,
        four as f64,
        vol(body),
    ]
}

#[test]
fn a_block_touching_a_cylinder_along_its_seam_builds_as_off_the_seam() {
    let doc = Document::default();
    let f = |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).expect("frame");
    let cyl = made::cylinder(
        &f(Point3::new(0.0, 0.0, -3.0), Vec3::Z, Vec3::X),
        mm(5.0),
        mm(6.0),
        &doc,
    )
    .expect("cylinder")
    .body;
    let exact = 150.0 * PI + 1.0;
    for e in [-1e-5, -5e-6, -1e-6, -1e-9, 0.0, 1e-9, 1e-6, 5e-6, 1e-5] {
        let unit = [mm(1.0); 3];
        let on = made::block(
            &f(Point3::new(5.0 + e, -0.5, -0.5), Vec3::X, Vec3::Y),
            unit,
            &doc,
        )
        .expect("block")
        .body;
        let off = made::block(
            &f(Point3::new(-0.5, 5.0 + e, -0.5), Vec3::Y, Vec3::Z),
            unit,
            &doc,
        )
        .expect("block")
        .body;
        for (a, b, order) in [(&cyl, &on, "ab"), (&on, &cyl, "ba")] {
            let seam = union(a, b, doc, &format!("seam e {e:e} {order}"));
            let (c, d) = if order == "ab" {
                (&cyl, &off)
            } else {
                (&off, &cyl)
            };
            let control = union(c, d, doc, &format!("control e {e:e} {order}"));
            let tag = format!("e {e:e} {order}: seam {seam:?} control {control:?}");
            // Two solids meeting at one edge of four fins, on the seam as off it; sunk by the
            // zone they cross: one solid (row PF6252).
            let [solids, four] = if e <= -1e-5 { [1.0, 0.0] } else { [2.0, 1.0] };
            assert_eq!([seam[0], seam[4]], [solids, four], "{tag}");
            // Beside the touch the seam's edge is the one more edge. Where they cross, the block
            // takes the seam's middle: two pieces of it, each ending on an arc it splits.
            let [edges, vertices] = if solids == 1.0 {
                [3.0, 2.0]
            } else {
                [1.0, 0.0]
            };
            assert_eq!(
                [seam[0], seam[1], seam[4]],
                [control[0], control[1], control[4]],
                "{tag}"
            );
            assert_eq!(
                [seam[2], seam[3]],
                [control[2] + edges, control[3] + vertices],
                "{tag}"
            );
            for v in [seam[5], control[5]] {
                assert!(
                    (v - exact).abs() <= 1e-9 * exact,
                    "{tag}: volume {v} vs {exact}"
                );
            }
        }
    }
}
