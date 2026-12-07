// Written for solidcorex. Apache-2.0.
//! A solid with a cavity offset whole (the pin's `offset_executive::by_shell`,
//! tangency-labs/solidcore#3526): the outer shell's solid offset by the distance, less the
//! cavity offset by minus the distance.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(mm), cx))
        .unwrap()
        .body
}

/// The cube [0, 20] x [0, 20] x [-10, 10] with the cubic cavity [5, 15] x [5, 15] x [-5, 5].
fn hollow() -> Brep {
    let outer = block([0.0, 0.0, -10.0], [20.0, 20.0, 20.0]);
    let inner = block([5.0, 5.0, -5.0], [10.0, 10.0, 10.0]);
    with_cx(|cx| boolean(&outer, &inner, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Steiner's volume of the cube of side `a` grown by `d` with rounded edges and corners.
fn rounded_cube(a: f64, d: f64) -> f64 {
    a * a * a + 6.0 * a * a * d + 3.0 * PI * a * d * d + 4.0 / 3.0 * PI * d * d * d
}

/// The truth: the outer cube (side 20) offset by `d` less the cavity (side 10) offset by `-d`
/// as a solid of its own; `None` where nothing is left. Extend keeps every cube sharp; Round
/// rounds the cube that grows (the outer one for `d > 0`, the cavity for `d < 0`).
fn truth(d: f64, round: bool) -> Option<f64> {
    let grown = |a: f64, by: f64| {
        if by > 0.0 && round {
            rounded_cube(a, by)
        } else {
            let s = (a + 2.0 * by).max(0.0);
            s * s * s
        }
    };
    let outer = grown(20.0, d);
    // the cavity grown by -d: it reaches past the outer cube (shrunk by -d, as far) once its
    // side passes the outer's, at -d >= 2.5, and nothing is left
    if d <= -2.5 {
        return None;
    }
    Some(outer - grown(10.0, -d))
}

/// A hollow cube offset whole, every face at one distance (PF1901): the outer cube's offset
/// less the cavity's offset by minus the distance. Past half the wall (5) inward nothing is
/// left, refused [`OffsetError::NoSolid`]; scx built the two cubes inside out before (volume
/// -1352 at -3). Outward past half the cavity (6) the cavity closes and the body is the grown
/// cube.
#[test]
fn a_cube_with_a_cubic_cavity_offsets_shell_by_shell() {
    let b = hollow();
    assert!((vol(&b) - 7000.0).abs() < 1e-9);
    let mut fails = Vec::new();
    for (d, join) in [
        (1.0_f64, Join::Extend),
        (-1.0, Join::Extend),
        (-2.0, Join::Extend),
        (3.0, Join::Extend),
        (6.0, Join::Extend),
        (-2.5, Join::Extend),
        (-3.0, Join::Extend),
        (-4.0, Join::Extend),
        (1.0, Join::Round),
        (-1.0, Join::Round),
    ] {
        let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(d))).collect();
        let want = truth(d, join == Join::Round);
        match (with_cx(|cx| offset_faces(&b, &asks, join, cx)), want) {
            (Ok(done), Some(want)) => {
                let s = done.body;
                let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import))
                    .unwrap()
                    .class;
                let got = vol(&s);
                if class != Class::Solid || (got - want).abs() > 1e-9 * want {
                    fails.push(format!("d {d} {join:?}: {class:?} {got} vs {want}"));
                }
            }
            (Err(OffsetError::NoSolid), None) => {}
            (Ok(done), None) => fails.push(format!(
                "d {d} {join:?}: built {} where nothing is left",
                vol(&done.body)
            )),
            (Err(e), _) => fails.push(format!("d {d} {join:?}: {e:?} (want {want:?})")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}
