// Written for solidcorex. Apache-2.0.
//! A shell keeps the body's own splits (`PF1686`, SolidCraft's stamped-shell repro): a block
//! whose side is split in two is hollowed, and the lining of that side stays two faces, as
//! the outside does. The pin's shell keeps every edge that is not between two of its walls
//! (`offset_executive` `keep_edges`), and its Boolean merges only across edges with a mate.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn run<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The faces of `body` on the plane x = `x`.
fn at_x(body: &Brep, x: f64) -> Vec<FaceId> {
    on_plane(body, [x, 0.0, 0.0], [1.0, 0.0, 0.0])
}

fn on_plane(body: &Brep, o: [f64; 3], n: [f64; 3]) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    let o = Point3::new(o[0], o[1], o[2]);
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                z.cross(n).length() < 1e-12 && (o - p.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn the_lining_of_a_split_side_stays_split() {
    let doc = Document::default();
    let size = [20.0, 20.0, 10.0].map(Length::from_mm);
    let body = block(&frame([0.0; 3], [0.0, 0.0, 1.0]), size, &doc)
        .unwrap()
        .body;
    let side = at_x(&body, 20.0);
    let cut = Surface::Plane(Plane::new(frame([0.0, 0.0, 5.0], [0.0, 0.0, 1.0])));
    let split = run(doc, |cx| {
        split_faces(&body, &side, &[Tool::Surface(&cut)], cx)
    })
    .unwrap()
    .body;
    assert_eq!(at_x(&split, 20.0).len(), 2);
    let top = on_plane(&split, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    assert_eq!(top.len(), 1);
    let done = run(doc, |cx| {
        shell(&split, &top, Length::from_mm(-1.0), Join::Extend, cx)
    })
    .unwrap();
    assert_eq!(at_x(&done.body, 20.0).len(), 2, "the outside stays split");
    assert_eq!(at_x(&done.body, 19.0).len(), 2, "the lining stays split");
}
