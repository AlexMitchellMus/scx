// Written for solidcorex. Apache-2.0.
//! The sign of a face's loops' area in uv ([`FaceRecord::is_bounded_region`]), judged
//! against the sign of the closed-form area: a far thin quarter annulus decides around its
//! exact area (positive counter-clockwise, negative reversed), loops whose area is exactly
//! zero stay undecided rather than guess, and no loop with a NaN point can be written.
//!
//! Ported from the pin's mass `tests/loop_area.rs` (research 81 §31); the expected signs
//! are the closed forms', not the pin's output.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::{EdgeId, EdgeUse, FaceRecord, LoopRecord, ShellId, UseGeom};
use scx_curve::{Circle2, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_surface::{Plane, Surface};

fn face(loops: Vec<LoopRecord>) -> FaceRecord {
    let s = ShellId::from_raw(0);
    FaceRecord::new(Surface::Plane(Plane::new(Frame::WORLD)), [s, s], loops)
}

fn line(a: (f64, f64), b: (f64, f64)) -> EdgeUse {
    let l = Line2::new(Point2::new(a.0, a.1), Vec2::new(b.0 - a.0, b.1 - a.1)).unwrap();
    EdgeUse::new(
        EdgeId::from_raw(0),
        Sense::Forward,
        UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        },
    )
}

/// The quarter arc of radius `r` about the origin from angle 0 to a right angle, run in
/// `sense`.
fn arc(r: f64, sense: Sense) -> EdgeUse {
    let c = Circle2::new(Frame2::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
    EdgeUse::new(
        EdgeId::from_raw(0),
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Circle(c),
            interval: Extent1d::new(0.0, FRAC_PI_2).unwrap(),
        },
    )
}

/// The quarter annulus between radii `r - t` and `r`, counter-clockwise: area
/// `pi (r^2 - (r - t)^2) / 4 > 0`.
fn quarter_annulus(r: f64, t: f64) -> LoopRecord {
    let s = r - t;
    LoopRecord::new(vec![
        arc(r, Sense::Forward),
        line((0.0, r), (0.0, s)),
        arc(s, Sense::Reversed),
        line((s, 0.0), (r, 0.0)),
    ])
}

fn reversed(l: &LoopRecord) -> LoopRecord {
    LoopRecord::new(
        l.uses
            .iter()
            .rev()
            .map(|u| EdgeUse::new(u.edge, u.sense.reversed(), u.geom.clone()))
            .collect(),
    )
}

#[test]
fn a_far_thin_quarter_annulus_decides_around_its_closed_form() {
    // Radius 1e4, thickness 1e-3: area about 15.7 against a hull of 1e8, the loops a
    // thickness apart. Its sign is the closed form's both ways round.
    for (r, t) in [(1e4, 1e-3), (10.0, 1e-4), (1.0, 0.5)] {
        let ccw = quarter_annulus(r, t);
        assert_eq!(
            face(vec![ccw.clone()]).is_bounded_region(),
            Some(true),
            "{r} {t}"
        );
        assert_eq!(
            face(vec![reversed(&ccw)]).is_bounded_region(),
            Some(false),
            "{r} {t}"
        );
    }
}

#[test]
fn a_loop_of_zero_area_stays_undecided() {
    // An arc and its own way back encloses nothing: the area is exactly 0, so neither sign
    // is proved.
    for r in [1.0, 1e4] {
        let there_and_back = LoopRecord::new(vec![arc(r, Sense::Forward), arc(r, Sense::Reversed)]);
        assert_eq!(face(vec![there_and_back]).is_bounded_region(), None, "{r}");
    }
    // A figure eight of two unit squares meeting at the origin, one counter-clockwise and one
    // clockwise: areas +1 and -1, sum exactly 0.
    let pts = [
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (0.0, 0.0),
        (0.0, -1.0),
        (-1.0, -1.0),
        (-1.0, 0.0),
    ];
    let next = pts.iter().cycle().skip(1);
    let eight = LoopRecord::new(pts.iter().zip(next).map(|(&a, &b)| line(a, b)).collect());
    assert_eq!(face(vec![eight]).is_bounded_region(), None);
}

#[test]
fn a_nan_point_decides_nothing() {
    // The pin asked a loop with a NaN vertex for its sign; here no such loop can be written:
    // every constructor of a use's geometry refuses a value that is not finite.
    let nan = f64::NAN;
    assert!(Line2::new(Point2::new(nan, 0.0), Vec2::new(1.0, 0.0)).is_err());
    assert!(Line2::new(Point2::new(0.0, 0.0), Vec2::new(nan, 1.0)).is_err());
    assert!(Extent1d::new(nan, 1.0).is_none());
    assert!(Extent1d::new(0.0, nan).is_none());
    assert!(Circle2::new(Frame2::WORLD, Length::from_mm(nan), Sense::Forward).is_err());
}
