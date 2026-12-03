// Written for solidcorex. Apache-2.0.
//! A corner of four planes whose moved planes no longer meet in a point parts into an edge
//! (research 80 `OF13 as built`): the 30 x 20 x 10 block with its top edges at x = 30 and
//! y = 0 chamfered 2, shelled open at a face through that corner. The body is convex, so
//! the cavity (inward) or the outer body (outward) is the faces' half-spaces moved by the
//! wall, the open face's unmoved; each is held to its closed-form volume, the check and
//! equal record bytes on a second run.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, shell};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The block with its two chamfers, built from its corners; the corner (30, 0, 8) meets
/// four faces: x = 30, y = 0 and the two chamfers. Its faces in ring order: -z, +z, +x,
/// -y, the chamfer at x = 30, the chamfer at y = 0, -x, +y.
fn chamfered() -> (Brep, Vec<FaceId>) {
    let corners = [
        [0.0, 0.0, 0.0],
        [30.0, 0.0, 0.0],
        [30.0, 20.0, 0.0],
        [0.0, 20.0, 0.0],
        [0.0, 2.0, 10.0],
        [28.0, 2.0, 10.0],
        [28.0, 20.0, 10.0],
        [0.0, 20.0, 10.0],
        [30.0, 20.0, 8.0],
        [30.0, 0.0, 8.0],
        [0.0, 0.0, 8.0],
    ]
    .map(|p| Point3::new(p[0], p[1], p[2]));
    let rings: [&[usize]; 8] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[1, 2, 8, 9],
        &[0, 1, 9, 10],
        &[5, 9, 8, 6],
        &[10, 9, 5, 4],
        &[0, 10, 4, 7, 3],
        &[3, 7, 6, 8, 2],
    ];
    let made = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (made.body, made.faces.faces)
}

/// The volume of the box `[lo, hi]` less the two prisms of triangles its chamfers' moved
/// planes cut: `d0` deep across the edge at x = hi.x along y, `d9` across the edge at
/// y = lo.y along x, their overlap added back (`d9 <= d0`, both within the box).
fn cut_box(lo: [f64; 3], hi: [f64; 3], d0: f64, d9: f64) -> f64 {
    let s = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let both = d9 * d9 * (d0 - d9) / 2.0 + d9 * d9 * d9 / 3.0;
    s[0] * s[1] * s[2] - s[1] * d0 * d0 / 2.0 - s[0] * d9 * d9 / 2.0 + both
}

fn held(open: usize, t: f64, want: f64) {
    let (b, faces) = chamfered();
    let run = || {
        with_cx(|cx| shell(&b, &[faces[open]], Length::from_mm(t), Join::Extend, cx))
            .unwrap()
            .body
    };
    let out = run();
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&out).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

/// The chamfered block's volume: two chamfers of 2, their overlap at the corner added back.
fn body() -> f64 {
    cut_box([0.0; 3], [30.0, 20.0, 10.0], 2.0, 2.0)
}

#[test]
fn an_inward_shell_open_at_x30_parts_the_corner() {
    // The cavity: x from 1 to 30 (open), y 1 to 19, z 1 to 9, the chamfers' planes moved in 1
    // (x + z <= 38 - sqrt 2, z - y <= 8 - sqrt 2).
    let r = 2.0_f64.sqrt();
    let cavity = cut_box([1.0; 3], [30.0, 19.0, 9.0], 1.0 + r, r);
    held(2, -1.0, body() - cavity);
}

#[test]
fn an_outward_shell_open_at_y0_parts_the_corner() {
    // The outer body: x from -1 to 31, y 0 (open) to 21, z -1 to 11, the chamfers' planes
    // moved out 1 (x + z <= 38 + sqrt 2, z - y <= 8 + sqrt 2).
    let r = 2.0_f64.sqrt();
    let outer = cut_box([-1.0, 0.0, -1.0], [31.0, 21.0, 11.0], 4.0 - r, 3.0 - r);
    held(3, 1.0, outer - body());
}
