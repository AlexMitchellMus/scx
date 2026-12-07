// Written for solidcorex. Apache-2.0.
//! The pin's #23576 Boolean tests: bodies that meet flush join into one solid.
//!
//! - Two tubes of radius 4.5 meet end to end across a shared cut plane, coaxial, and with the
//!   first tilted 1 degree so its cut cap is a nearly circular ellipse grazing the second's
//!   circular cap (`coincident_tubes_on_shared_cut_plane_join_cleanly`).
//! - A hollow cylinder holds two tabs flush on its inner wall at +x; the tabs' mirror images in
//!   the yz plane join its inner wall at -x (`mirrored_tabs_join_opposite_curved_wall_of_hollow_cylinder`,
//!   solidcraft#21113).
//!
//! Each join is one solid with no finding of `scx_check`, keeps the contract, and has its
//! operands' volumes summed, within the pin's 1e-5 relative; one step at a time ([`boolean`],
//! the pin's `boolean` and `union_copies`, one route in scx) and all at once
//! ([`boolean_all`], the pin's `union_all`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean, boolean_all};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(
        &at(base),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(o), size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn moved(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn go(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn all(first: &Brep, rest: &[&Brep]) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean_all(first, rest, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("all: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// One solid with no finding of `scx_check`, keeping the contract, of volume `want` within
/// the pin's 1e-5 relative.
fn one_solid_of(body: &Brep, want: f64, what: &str) {
    let doc = Document::default();
    let found = |scope| scx_check::check(body, &mut PlainCx::new().cx(&doc), scope).unwrap();
    let full = found(scx_check::Scope::Full);
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{what}: {full:?}"
    );
    scx_check::contract(
        body,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Refused,
    )
    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let solids = body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 1, "{what}: solids");
    let v = volume(body);
    assert!((v - want).abs() <= 1e-5 * want, "{what}: {v} vs {want}");
}

#[test]
fn coincident_tubes_on_a_shared_cut_plane_join_cleanly() {
    let r = 4.5;
    for tilt in [0.0_f64, 1.0] {
        let a = if tilt == 0.0 {
            cyl([0.0, 0.0, -20.0], r, 20.0)
        } else {
            let turn =
                Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), -tilt.to_radians())
                    .unwrap();
            let raw = moved(&cyl([0.0, 0.0, -25.0], r, 30.0), &turn);
            go(
                &raw,
                &blk([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]),
                BooleanOp::Subtract,
            )
        };
        let b = cyl([0.0, 0.0, 0.0], r, 20.0);
        let want = volume(&a) + volume(&b);
        let what = format!("tilt {tilt}");
        one_solid_of(&go(&a, &b, BooleanOp::Union), want, &what);
        one_solid_of(&all(&a, &[&b]), want, &format!("{what} all"));
    }
}

#[test]
fn mirrored_tabs_join_the_opposite_curved_wall_of_a_hollow_cylinder() {
    let tab = |y0: f64| {
        let ring = go(
            &cyl([0.0, 0.0, 4.0], 25.0, 12.0),
            &cyl([0.0, 0.0, 3.0], 20.0, 14.0),
            BooleanOp::Subtract,
        );
        go(
            &ring,
            &blk([15.0, y0, 4.0], [12.0, 8.0, 12.0]),
            BooleanOp::Intersect,
        )
    };
    let housing = go(
        &cyl([0.0, 0.0, 0.0], 30.0, 20.0),
        &cyl([0.0, 0.0, -1.0], 25.0, 22.0),
        BooleanOp::Subtract,
    );
    let (upper, lower) = (tab(4.0), tab(-12.0));
    let base = all(&housing, &[&upper, &lower]);
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let (m1, m2) = (moved(&upper, &mirror), moved(&lower, &mirror));
    let want = volume(&base) + volume(&m1) + volume(&m2);
    let step = go(&base, &m1, BooleanOp::Union);
    one_solid_of(&go(&step, &m2, BooleanOp::Union), want, "one at a time");
    one_solid_of(&all(&base, &[&m1, &m2]), want, "all");
}
