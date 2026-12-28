// Written for solidcorex. Apache-2.0.
//! A cap can carry its round farther than the sharp edge would go.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::sc_b12::{
    block, cut, extrude_in, face_at, fillet, frame, mm, p2, plane, polygon, sound, sphere, vol,
    with_cx,
};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_local::Motion;
use scx_num::vector3d::Vec3;
use scx_offset::{OffsetError, direct};
use scx_planar::{Segment, Sense};

#[test]
fn the_recess_still_cuts_the_round_after_it_loses_the_sharp_edge() {
    let stock = block([-10., -12.1, -9.], [20., 24., 18.]);
    let notch = cut(&stock, &sphere([6., 5., 8.], 7.));
    let b = fillet(&notch, &[[9., 11.9, 9.]], 0.25);
    let cap = face_at(&b, [9.5, 11., 9.]);
    let k = 0.25 * core::f64::consts::FRAC_1_SQRT_2;
    let on_round = |d: f64| [9.5, 11.65 + k, 8.75 + k + d];
    let rim = face_at(&b, on_round(0.));
    // At 0.3 the sharp edge misses the sphere, but the entire circular
    // section of the round still projects into its disk.
    let d = 0.3;
    assert!(scx_num::fmath::hypot(6.9, 1. + d) > 7.);
    assert!(scx_num::fmath::hypot(6.65, 0.75 + d) + 0.25 < 7.);
    let moved = with_cx(|cx| {
        let drag = direct::prepare(&b, &[cap], cx).unwrap();
        drag.apply(Motion::Offset(mm(d)), cx).unwrap()
    });
    sound("raised", &moved.body);
    let picked = face_at(&moved.body, [9.5, 11., 9. + d]);
    assert_eq!(moved.changes.faces.kept(cap), vec![picked]);
    assert_eq!(
        moved.changes.faces.kept(rim),
        vec![face_at(&moved.body, on_round(d))]
    );
    // The part on the far side of the recess stayed at the original level.
    face_at(&moved.body, [-5., 10., 9.]);
    let back = with_cx(|cx| {
        let drag = direct::prepare(&moved.body, &[picked], cx).unwrap();
        drag.apply(Motion::Translate(-Vec3::Z * d), cx).unwrap()
    });
    sound("returned", &back.body);
    assert!((vol(&back.body) - vol(&b)).abs() < 1e-7);
}

/// A ball of 7 about the origin.
const R: f64 = 7.;
/// The wall's distance from the ball's middle.
const WALL: f64 = 6.9;
/// The rounds' radius.
const RHO: f64 = 0.25;

/// A block with its top at 1 and one or both long edges of the top rounded, the ball cut out of
/// the one at `WALL`: the sharp edge leaves the ball at 1.179, the round at 1.408.
fn notched(both: bool) -> Brep {
    let stock = block([-16., -17., -18.], [32., 17. + WALL, 19.]);
    let edges: &[[f64; 3]] = if both {
        &[[0., WALL, 1.], [0., -17., 1.]]
    } else {
        &[[0., WALL, 1.]]
    };
    cut(&fillet(&stock, edges, RHO), &sphere([0.; 3], R))
}

/// The volume between the heights -1 and `top` of a [`notched`] block with its top there: its
/// level sections, less the part of the ball's circle inside the walls, summed over the height.
fn upper(top: f64, both: bool) -> f64 {
    let section = |z: f64, inset: f64| {
        let q = (R * R - z * z).sqrt();
        let y = (WALL - inset).min(q);
        let ball = y * (q * q - y * y).max(0.).sqrt()
            + q * q * (scx_num::fmath::asin(y / q) + core::f64::consts::FRAC_PI_2);
        let far = if both { inset } else { 0. };
        32. * (17. + WALL - inset - far) - ball
    };
    let sum = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let h = (b - a) / 1000.;
        (0..1000)
            .map(|i| a + f64::from(i) * h)
            .map(|t| (f(t) + 4. * f(t + h / 2.) + f(t + h)) * h / 6.)
            .sum::<f64>()
    };
    let round = |t: f64| {
        let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
        section(top - RHO + RHO * s, RHO * (1. - c)) * RHO * c
    };
    sum(-1., top - RHO, &|z| section(z, 0.)) + sum(0., core::f64::consts::FRAC_PI_2, &round)
}

/// The volume is that of `from` with its top moved from 1 to `top`.
fn risen(case: &str, from: &Brep, to: &Brep, top: f64, both: bool) {
    sound(case, to);
    let want = vol(from) + upper(top, both) - upper(1., both);
    assert!((vol(to) - want).abs() < 1e-6, "{case}: {} {want}", vol(to));
}

/// Moved, dragged and replaced: one body, and the same faces of it.
#[test]
fn a_replaced_cap_carries_its_round_as_a_moved_one_does() {
    let b = notched(false);
    let cap = face_at(&b, [12., 0., 1.]);
    let up = Vec3::Z * 0.3;
    let to = plane([0., 0., 1.3], [0., 0., 1.]);
    let moved = with_cx(|cx| direct::move_faces(&b, &[cap], Motion::Translate(up), cx)).unwrap();
    let laid = with_cx(|cx| direct::replace_faces(&b, &[(cap, to)], cx)).unwrap();
    for (case, done) in [("moved", &moved), ("replaced", &laid)] {
        risen(case, &b, &done.body, 1.3, false);
    }
    for f in b.faces().map(scx_brep::Face::id) {
        assert_eq!(moved.changes.faces.kept(f), laid.changes.faces.kept(f));
    }
}

/// The round of the far edge meets no ball: it goes along, and the near one is still carried.
#[test]
fn a_round_away_from_the_recess_goes_along() {
    let b = notched(true);
    let cap = face_at(&b, [12., 0., 1.]);
    let up = with_cx(|cx| direct::move_faces(&b, &[cap], Motion::Offset(mm(0.3)), cx)).unwrap();
    risen("raised", &b, &up.body, 1.3, true);
    let picked = face_at(&up.body, [12., 0., 1.3]);
    let back = with_cx(|cx| {
        let drag = direct::prepare(&up.body, &[picked], cx).unwrap();
        drag.apply(Motion::Offset(mm(-0.3)), cx).unwrap()
    });
    risen("returned", &b, &back.body, 1., true);
}

/// One drag out of the raised place: past the round's own contact it is refused, at once and by
/// name, and the drag goes on. Too little work and a stop are said as such, not kept as a refusal.
#[test]
fn a_drag_past_the_rounds_contact_is_refused_and_goes_on() {
    use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure};
    use scx_num::error::ErrorKind;
    let b = notched(false);
    let cap = face_at(&b, [12., 0., 1.]);
    let up = with_cx(|cx| direct::move_faces(&b, &[cap], Motion::Offset(mm(0.3)), cx)).unwrap();
    let picked = face_at(&up.body, [12., 0., 1.3]);
    with_cx(|cx| {
        let drag = direct::prepare(&up.body, &[picked], cx).unwrap();
        for by in [0.11, 0.5, 3.] {
            let e = drag.apply(Motion::Offset(mm(by)), cx).unwrap_err();
            assert!(
                matches!(
                    e,
                    OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
                        DeleteRefusal::GapDoesNotClose {
                            why: NoClosure::NoMeet,
                            ..
                        }
                    )))
                ),
                "{by}: {e:?}"
            );
        }
        let on = drag.apply(Motion::Offset(mm(0.09)), cx).unwrap();
        risen("on", &b, &on.body, 1.39, false);
        let doc = Document::default();
        let short = drag.apply(
            Motion::Offset(mm(0.05)),
            &mut PlainCx::with_budget(1).cx(&doc),
        );
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted);
        cx.stop.set();
        let stopped = drag.apply(Motion::Offset(mm(0.05)), cx);
        assert_eq!(stopped.unwrap_err(), OffsetError::Stopped);
    });
    let doc = Document::default();
    for work in [1, 10, 100] {
        let e = direct::prepare(
            &up.body,
            &[picked],
            &mut PlainCx::with_budget(work).cx(&doc),
        );
        if let Err(e) = e {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{work}");
        }
    }
}

/// A round that ends on a slanted flat is not carried by any motion, so no drag of it is begun.
#[test]
fn a_drag_no_distance_can_build_is_refused_when_it_is_prepared() {
    let side = polygon(&[[-16., -18.], [29.475, -18.], [15., 1.3], [-16., 1.3]]);
    let across = frame([0.; 3], [0., -1., 0.], [1., 0., 0.]);
    let stock = extrude_in(&across, side, Vec::new(), -WALL, 17.);
    let b = cut(
        &fillet(&stock, &[[0., WALL, 1.3]], RHO),
        &sphere([0.; 3], R),
    );
    let cap = face_at(&b, [12., 0., 1.3]);
    with_cx(|cx| {
        for by in [-0.05, -0.001, 0.001, 0.05] {
            assert!(direct::move_faces(&b, &[cap], Motion::Offset(mm(by)), cx).is_err());
        }
        assert!(direct::prepare(&b, &[cap], cx).is_err());
    });
}

/// The round drawn in the profile, before the top: a piece of it comes before the top's face, and
/// each face still goes with its own replacement.
#[test]
fn a_round_that_comes_before_its_cap_is_carried_with_it() {
    let (y, z) = (WALL - RHO, 1. - RHO);
    let mut side = polygon(&[[WALL, z], [y, 1.], [-17., 1.], [-17., -18.], [WALL, -18.]]);
    side[0] = Segment::arc(p2(y, z), p2(WALL, z), p2(y, 1.), Sense::Forward);
    let across = frame([0.; 3], [1., 0., 0.], [0., 1., 0.]);
    let stock = extrude_in(&across, side, Vec::new(), -16., 16.);
    let b = cut(&stock, &sphere([0.; 3], R));
    let cap = face_at(&b, [12., 0., 1.]);
    let k = RHO * core::f64::consts::FRAC_1_SQRT_2;
    let first = [-12., 12.].map(|x| face_at(&b, [x, y + k, z + k]) < cap);
    assert!(first.contains(&true));
    let up = with_cx(|cx| direct::move_faces(&b, &[cap], Motion::Offset(mm(0.3)), cx)).unwrap();
    risen("raised", &b, &up.body, 1.3, false);
    assert_eq!(
        up.changes.faces.kept(cap),
        vec![face_at(&up.body, [12., 0., 1.3])]
    );
}
