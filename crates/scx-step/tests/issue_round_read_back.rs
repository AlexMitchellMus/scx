// Written for solidcorex. Apache-2.0.
//! A round taken off a body read back from STEP, reported against another kernel (#71).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

#[path = "../../scx-make/tests/issue_kit/mod.rs"]
mod issue_kit;

use core::f64::consts::PI;

use issue_kit::{BOTH, Kit, Wrong, X, Z, edge_at, face_at, frame, mm, short};
use scx_blend::{BlendAsk, Size, blend};
use scx_offset::direct::delete_faces;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};

/// The rounded rim of a plate's hole is one torus face. Taken off, on the body as built and on
/// the one read back from its STEP file, it leaves the sharp rim.
#[test]
fn a_holes_round_comes_off_a_body_read_back_from_step() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let plate = k.cut(
            &k.block([0.0; 3], [20.0, 20.0, 5.0]),
            &k.rod(&frame([10.0, 10.0, -5.0], Z, X), 3.0, 30.0),
        );
        let ask = BlendAsk {
            edges: vec![edge_at(&plate, [7.0, 10.0, 5.0])],
            size: Size::Radius(mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let built = k.cx(|cx| blend(&plate, &[ask], cx).unwrap().done.body);
        let read = k.cx(|cx| {
            let bodies = [Body::new("plate", &built)];
            let file = write_bodies("part", &bodies, &WriteOptions::default(), cx).unwrap();
            let text = file.into_parts().0.text;
            let exchange = scx_p21::parse(&text).unwrap().exchange;
            let mut all = import(&exchange, &ReadOptions::default(), cx).unwrap();
            assert_eq!((all.built.len(), all.unbuilt.len()), (1, 0));
            all.built.remove(0).body
        });
        let in_from = 1.0 - 0.5f64.sqrt();
        for (what, b) in [("built", built), ("read back", read)] {
            let f = face_at(&b, [7.0 - in_from, 10.0, 5.0 - in_from]);
            let r = k.cx(|cx| {
                delete_faces(&b, &[f], cx)
                    .map(|d| d.body)
                    .map_err(|e| short(&e))
            });
            wrong.solid((what, k), r, (2000.0 - 45.0 * PI, 1e-8), Some(7));
        }
    }
    wrong.done();
}
