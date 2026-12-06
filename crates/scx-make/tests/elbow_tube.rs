// Written for solidcorex. Apache-2.0.
//! brep-bench boolean/elbow-tighter-than-its-tube (row PF1551): a quarter turn of a disk of
//! radius 20 whose centre is 18 from the bend axis, cut at the axis, with a leg cylinder of
//! length 40 at each end. The turn's apexes, where its section meets the axis, lie on the
//! z leg's wall. The pin builds it at the closed form with 5 faces.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn turn(doc: Document) -> Brep {
    let h = f64::sqrt(76.0);
    let p = Point2::new;
    let disk = Region::new(
        vec![
            Segment::arc(
                p(18.0, 0.0),
                p(0.0, -h),
                p(0.0, h),
                scx_planar::Sense::Forward,
            ),
            Segment::line(p(0.0, h), p(0.0, -h)),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let section = Frame::new(Point3::ORIGIN, -Vec3::X, Vec3::Z).unwrap();
    scx_make::revolve(
        &disk,
        &section,
        scx_make::Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn leg(doc: Document, base: Point3, dir: Vec3) -> Brep {
    let x = if dir.x == 0.0 { Vec3::X } else { Vec3::Y };
    let at = Frame::new(base, dir, x).unwrap();
    scx_make::cylinder(
        &at,
        Length::from_mm(20.0),
        Length::from_mm(40.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The closed form: the turn by Pappus (the disk's moment about the axis less its cap past
/// it), the two legs, less the legs' common part near the axis (twice the cap's moment).
fn truth() -> f64 {
    let f1 = |s: f64| -fmath::powf(400.0 - s * s, 1.5) / 3.0;
    let f2 = |s: f64| s / 2.0 * f64::sqrt(400.0 - s * s) + 200.0 * fmath::asin(s / 20.0);
    let (a, b) = (-20.0, -18.0);
    let cap = 2.0 * ((f1(b) - f1(a)) + 18.0 * (f2(b) - f2(a)));
    PI / 2.0 * (7200.0 * PI - cap) + 32000.0 * PI + 2.0 * cap
}

#[test]
fn an_elbow_tighter_than_its_tube_is_united() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let t = turn(doc);
    let lx = leg(doc, Point3::new(-40.0, 0.0, 18.0), Vec3::X);
    let lz = leg(doc, Point3::new(18.0, 0.0, -40.0), Vec3::Z);
    let first = boolean(&t, &lx, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let body = boolean(&first, &lz, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    // The turn and the two legs' walls, and the legs' far caps: the turn's end disks and the
    // legs' near caps lie inside.
    assert_eq!(body.faces().len(), 5);
    // No finding, and nothing undecided: the turn against each leg's wall is the closed form
    // the boolean reads (a spindle part against a cylinder carrying its end meridian, tangent
    // along it), which the faces-cross check asks for procedural faces too (PF1563; before,
    // the general intersector refused both pairs: SsiRefused, Procedural).
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    assert_eq!(found.class, Class::Solid);
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let m = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let v = truth();
    assert!(
        (m.volume - v).abs() <= 1e-9 * v,
        "volume {} want {v}",
        m.volume
    );
}
