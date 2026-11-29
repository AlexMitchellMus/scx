// Written for solidcorex. Apache-2.0.
//! The box `[0, 2]^3` against a ball centred on its corner, on an edge's middle and on a
//! face's centre (BO26), each as union, subtraction and intersection, judged against closed
//! forms: volumes and areas by the ball's caps, discs and their segments, and
//! `scx_check::contract` on each result.
//!
//! The ball's poles lie on its frame's z axis. With that axis along z or x, a pole lands on
//! a box edge (the corner case) or on a box face whose plane holds the axis (the edge and
//! face cases), so a section ends at the pole: the pieces either side of it share the
//! pole's collapsed edge and nothing else (the `Defect(Seeds)` BO26 fixes), and the piece
//! round the pole passes it twice, the seam between. A tilted axis keeps the poles off
//! every face, the regular case.
//!
//! Open (75 §13.52): with the tilted axis every Boolean builds, but its sphere pieces'
//! oblique sections are `OnChart` pcurves whose region the face boundary cannot enclose
//! (no uv box, region unproved), so `contract` and the mass refuse them: those runs are held
//! to building only. And the face-centre ball past the half-width with its axis along x has
//! its seam on the top face's section: the union's outer piece wraps (`FaceWraps`), left
//! out below.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The ball's axes: z (poles on z), x (poles on x), and tilted (poles off every face).
/// [`TILTED`] is held to building only (the module docs).
const AXES: [([f64; 3], [f64; 3]); 3] = [
    ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ([0.48, 0.6, 0.64], [0.8, -0.6, 0.0]),
];

const TILTED: usize = 2;

const OPS: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect];

fn cube(doc: Document) -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [Length::from_mm(2.0); 3],
        &doc,
    )
    .unwrap()
    .body
}

fn ball(o: [f64; 3], r: f64, (z, x): ([f64; 3], [f64; 3]), doc: Document) -> Brep {
    sphere(&frame(o, z, x), Length::from_mm(r), &doc)
        .unwrap()
        .body
}

/// The Boolean, checked by `scx_check::contract` when `checked`; the error as text.
fn try_run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    checked: bool,
    doc: Document,
) -> Result<Brep, String> {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    if checked {
        scx_check::contract(&body, &cx, Contacts::Refused)
            .map_err(|e| format!("contract {e:?}"))?;
    }
    Ok(body)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    try_run(a, b, op, true, doc).unwrap_or_else(|e| panic!("{op:?}: {e}"))
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `got` against `want` to 1e-8 relative: a failure's text, if any.
fn near(what: &str, got: f64, want: f64) -> Option<String> {
    ((got - want).abs() > 1e-8 * want.abs().max(1.0))
        .then(|| format!("{what}: {got} against {want}"))
}

/// What the closed forms give for the ball inside the box: its volume, the area of the
/// sphere inside the box, and the area of the box's faces inside the ball.
struct Inside {
    volume: f64,
    sphere: f64,
    faces: f64,
}

/// Checks the three Booleans of the box and the ball against `t`, for each of [`AXES`]
/// but the (axis, op) pairs in `open`: intersection `V` and `S + F`, union `8 + Vb - V`
/// and `(24 - F) + (Sb - S)`, subtraction `8 - V` and `(24 - F) + S`. The [`TILTED`] axis
/// is held to building only.
#[track_caller]
fn judge(o: [f64; 3], r: f64, t: &Inside, open: &[(usize, BooleanOp)]) {
    let doc = Document::default();
    let a = cube(doc);
    let (vb, sb) = (4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r);
    let mut failed = Vec::new();
    for (k, axes) in AXES.into_iter().enumerate() {
        let b = ball(o, r, axes, doc);
        for op in OPS {
            if open.contains(&(k, op)) {
                continue;
            }
            let what = format!("{o:?} r {r} axes {axes:?} {op:?}");
            let body = match try_run(&a, &b, op, k != TILTED, doc) {
                Ok(body) => body,
                Err(e) => {
                    failed.push(format!("{what}: {e}"));
                    continue;
                }
            };
            if k == TILTED {
                continue;
            }
            let (v, s) = match op {
                BooleanOp::Union => (8.0 + vb - t.volume, 24.0 - t.faces + sb - t.sphere),
                BooleanOp::Subtract => (8.0 - t.volume, 24.0 - t.faces + t.sphere),
                BooleanOp::Intersect => (t.volume, t.sphere + t.faces),
            };
            failed.extend(near(&format!("{what} volume"), volume(&body), v));
            failed.extend(near(&format!("{what} area"), area(&body), s));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// A cap of height `h` on a ball of radius `r`: its volume and its spherical area.
fn cap(r: f64, h: f64) -> (f64, f64) {
    (PI * h * h * (3.0 * r - h) / 3.0, 2.0 * PI * r * h)
}

/// The segment of a disc of radius `r` beyond a chord `d` from its centre.
fn segment(r: f64, d: f64) -> f64 {
    r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
}

/// The defect's case (BO14's probe): the ball of radius 1.2 on the corner (2, 2, 2). An
/// octant of it is inside: `pi r^3 / 6`, an eighth of its sphere, and a quarter disc on
/// each of the three faces at the corner.
#[test]
fn a_ball_on_the_box_s_corner() {
    let r = 1.2;
    judge(
        [2.0, 2.0, 2.0],
        r,
        &Inside {
            volume: PI * r * r * r / 6.0,
            sphere: PI * r * r / 2.0,
            faces: 3.0 * PI * r * r / 4.0,
        },
        &[],
    );
}

/// A ball of radius 0.9 on the middle of the edge `y = z = 2`: a quarter inside, half a
/// disc on each of the two faces at the edge.
#[test]
fn a_ball_on_an_edge_s_middle() {
    let r = 0.9;
    judge(
        [1.0, 2.0, 2.0],
        r,
        &Inside {
            volume: PI * r * r * r / 3.0,
            sphere: PI * r * r,
            faces: PI * r * r,
        },
        &[],
    );
}

/// A ball on the middle of the edge `y = z = 2` reaching past the half-width 1 by 0.01:
/// the quarter less a quarter of a cap of height 0.01 at each end (`x = 0`, `x = 2`), the
/// two faces' half discs less half a segment at each end, and a quarter disc of radius
/// `sqrt(r^2 - 1)` on each end face.
#[test]
fn a_ball_on_an_edge_s_middle_past_the_half_width() {
    let r = 1.01;
    let (cv, ca) = cap(r, r - 1.0);
    let seg = segment(r, 1.0);
    judge(
        [1.0, 2.0, 2.0],
        r,
        &Inside {
            volume: PI * r * r * r / 3.0 - cv / 2.0,
            sphere: PI * r * r - ca / 2.0,
            faces: 2.0 * (PI * r * r / 2.0 - seg) + PI * (r * r - 1.0) / 2.0,
        },
        &[],
    );
}

/// A ball of radius 0.99, just inside the half-width, on the centre of the face `z = 2`:
/// half inside, a whole disc on the face.
#[test]
fn a_ball_on_a_face_s_centre_inside_the_half_width() {
    let r = 0.99;
    judge(
        [1.0, 1.0, 2.0],
        r,
        &Inside {
            volume: 2.0 / 3.0 * PI * r * r * r,
            sphere: 2.0 * PI * r * r,
            faces: PI * r * r,
        },
        &[],
    );
}

/// A ball of radius 1.01, just past the half-width, on the centre of the face `z = 2`: the
/// half less half a cap at each of the four side faces, the disc less four segments, and a
/// half disc of radius `sqrt(r^2 - 1)` on each side face. Open (75 §13.52): with the axis
/// along x the seam lies on the top face's section and the union's piece wraps.
#[test]
fn a_ball_on_a_face_s_centre_past_the_half_width() {
    let r = 1.01;
    let (cv, ca) = cap(r, r - 1.0);
    let seg = segment(r, 1.0);
    judge(
        [1.0, 1.0, 2.0],
        r,
        &Inside {
            volume: 2.0 / 3.0 * PI * r * r * r - 2.0 * cv,
            sphere: 2.0 * PI * r * r - 2.0 * ca,
            faces: PI * r * r - 4.0 * seg + 2.0 * PI * (r * r - 1.0),
        },
        &[(1, BooleanOp::Union)],
    );
}

/// The corner case twice gives the same body: the same counts, volume and area to the bit.
#[test]
fn the_corner_case_is_deterministic() {
    let doc = Document::default();
    let a = cube(doc);
    let b = ball([2.0; 3], 1.2, AXES[0], doc);
    for op in OPS {
        let (p, q) = (run(&a, &b, op, doc), run(&a, &b, op, doc));
        assert_eq!(
            (p.faces().len(), p.edges().len(), p.vertices().len()),
            (q.faces().len(), q.edges().len(), q.vertices().len())
        );
        assert_eq!(volume(&p).to_bits(), volume(&q).to_bits());
        assert_eq!(area(&p).to_bits(), area(&q).to_bits());
    }
}
