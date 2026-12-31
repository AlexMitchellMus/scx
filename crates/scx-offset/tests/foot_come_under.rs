// Written for solidcorex. Apache-2.0.
//! Row `PF13159` (issue #3877): a boss's foot blend stands wholly on a plate, and a side of the plate moves in
//! until the plate's rounded corner lies under it. The foot was left whole over the corner, up to 7.6 mm3 too
//! much with a clean check: only the feet the corner touched before the move were asked. By the face offset the
//! foot comes off first and goes back last, cut by the corner; the direct move is refused, naming the foot.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalCause, LocalError, Motion, MoveUnsupported, hanging_foot};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, direct, offset_faces};

use crate::sc_b12::{
    block, chamfer, cut, cylinder, face_at, fillet, mm, rel, sound, union, vol, with_cx,
};

/// The boss's axis.
const AT: [f64; 2] = [22.0, 17.0];

/// A 60 x 50 x 6 plate about the z axis, its corners rounded 10, and a boss of radius 5 and height 8 at
/// [`AT`], its foot rounded or chamfered 2.
fn part(round: bool) -> Brep {
    let mut b = block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]);
    for [x, y] in [[30.0, 25.0], [30.0, -25.0], [-30.0, 25.0], [-30.0, -25.0]] {
        b = fillet(&b, &[[x, y, 3.0]], 10.0);
    }
    let boss = cylinder([AT[0], AT[1], 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    let foot = [[AT[0] - 5.0, AT[1], 6.0]];
    if round {
        fillet(&union(&b, &boss), &foot, 2.0)
    } else {
        chamfer(&union(&b, &boss), &foot, 2.0)
    }
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn hangs(e: &OffsetError, foot: FaceId) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::Blend { face, why: BlendWhy::Hanging }) if *face == foot
    )
}

/// The issue's four moves, volumes worked out by hand (the foot's section summed over the angle about the
/// boss, along each ray up to the plate's outline). The last leaves the corner clear of the foot.
#[test]
fn a_foot_that_the_corner_comes_in_under_is_not_left_hanging() {
    let mut wrong = Vec::new();
    for (round, d, want, clear) in [
        (false, -2.0, 17_576.868_252, false),
        (false, -0.4, 18_064.464_219, false),
        (true, -0.4, 18_022.650_927, false),
        (false, -0.2, 18_124.483_556, true),
    ] {
        let part = part(round);
        let side = face_at(&part, [30.0, 0.0, 3.0]);
        let foot = face_at(
            &part,
            [
                AT[0] - 6.0,
                AT[1],
                if round { 8.0 - 3f64.sqrt() } else { 7.0 },
            ],
        );
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let offset = under(proofs, |cx| {
                offset_faces(&part, &[(side, mm(d))], Join::Extend, cx)
            });
            let by = Motion::Offset(mm(d));
            let direct = under(proofs, |cx| direct::move_faces(&part, &[side], by, cx));
            for (how, made, builds) in [
                ("offset", offset.map(|m| m.body), true),
                ("direct", direct.map(|m| m.body), clear),
            ] {
                let case = format!("{how} {proofs:?} round {round} by {d}");
                match made {
                    Ok(b) if builds && rel(vol(&b), want) < 1e-9 => sound(&case, &b),
                    Err(e) if !builds && hangs(&e, foot) => {}
                    other => {
                        wrong.push(format!("{case}: {:?}, want {want}", other.map(|b| vol(&b))));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A sharp 60 x 50 x 6 plate with a post at x = 20, y = 0 that is 8 high, its foot chamfered 2: a cylinder of
/// radius 5, or a square of side 10 with a foot of four flat chamfers. `holes` of radius 0.5 go through the far end.
fn sharp(square: bool, holes: u32) -> Brep {
    let mut b = block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]);
    for i in 0..holes {
        let (x, y) = (f64::from(i / 8), f64::from(i % 8));
        let at = [-28.0 + 3.0 * x, -20.0 + 5.0 * y, -1.0];
        b = cut(&b, &cylinder(at, [0.0, 0.0, 1.0], 0.5, 9.0));
    }
    if square {
        let b = union(&b, &block([15.0, -5.0, 5.0], [10.0, 10.0, 9.0]));
        let foot = [
            [25.0, 0.0, 6.0],
            [20.0, 5.0, 6.0],
            [15.0, 0.0, 6.0],
            [20.0, -5.0, 6.0],
        ];
        return chamfer(&b, &foot, 2.0);
    }
    let boss = cylinder([20.0, 0.0, 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    chamfer(&union(&b, &boss), &[[15.0, 0.0, 6.0]], 2.0)
}

/// A side of a plate without rounds comes in under a round and a square post's foot, by three ways to move it: at 4
/// in the foot, which ends at x = 27, would hang 1 over the edge, and each refusal names it. At 2 in it stands clear, 1
/// from the edge, and the part is right.
#[test]
fn a_foot_that_a_side_comes_in_under_is_named() {
    let foot_of = |b: &Brep| face_at(b, [26.0, 0.0, 7.0]);
    for square in [false, true] {
        let whole = sharp(square, 0);
        let nets = scx_bodyq::nurbs_twin(&whole, &[]).unwrap().body;
        for (kind, part) in [("part", &whole), ("nets", &nets)] {
            let side = face_at(part, [30.0, 0.0, 3.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for d in [-4.0, -2.0] {
                    let case = format!("{kind} square {square} {proofs:?} {d}");
                    let by = Motion::Offset(mm(d));
                    let want = vol(part) + d * 50.0 * 6.0;
                    let asks = [(side, mm(d))];
                    let offset = under(proofs, |cx| offset_faces(part, &asks, Join::Extend, cx));
                    let direct = under(proofs, |cx| direct::move_faces(part, &[side], by, cx));
                    for made in [offset.map(|m| m.body), direct.map(|m| m.body)] {
                        match made {
                            Ok(b) if d > -3.0 => assert!(rel(vol(&b), want) < 1e-9, "{case}"),
                            Err(e) if d < -3.0 => {
                                assert!(hangs(&e, foot_of(part)), "{case}: {e:?}");
                            }
                            other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
                        }
                    }
                    let local = under(proofs, |cx| scx_local::move_faces(part, &[side], by, cx));
                    match local {
                        Ok(b) if d > -3.0 => assert!(rel(vol(&b.body), want) < 1e-9, "{case}"),
                        Err(LocalError::Unsupported(LocalCause::Move(
                            MoveUnsupported::HangingFoot { face },
                        ))) if d < -3.0 => assert_eq!(face, foot_of(part), "{case}"),
                        other => panic!("{case}: {:?}", other.map(|b| vol(&b.body))),
                    }
                }
            }
        }
    }
}

/// A pocket's wall moves out under the foot of a post beside it: the other way round, and refused alike.
#[test]
fn a_foot_that_a_pockets_wall_comes_out_under_is_named() {
    let pocket = block([0.0, -10.0, 2.0], [10.0, 20.0, 9.0]);
    let plate = cut(&block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]), &pocket);
    let boss = cylinder([20.0, 0.0, 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    let part = chamfer(&union(&plate, &boss), &[[25.0, 0.0, 6.0]], 2.0);
    let (wall, foot) = (
        face_at(&part, [10.0, 0.0, 4.0]),
        face_at(&part, [26.0, 0.0, 7.0]),
    );
    let to = |d: f64| with_cx(|cx| offset_faces(&part, &[(wall, mm(d))], Join::Extend, cx));
    let clear = to(-2.0).unwrap().body;
    assert!(rel(vol(&clear), vol(&part) - 2.0 * 20.0 * 4.0) < 1e-9);
    let e = to(-4.0).map(|m| vol(&m.body)).unwrap_err();
    assert!(hangs(&e, foot), "{e:?}");
}

/// A pocket narrower than the straight side of a square post with rounded corners: its wall comes out under one
/// straight piece of the foot alone, which runs smoothly into the cones round the corners. That piece is named.
#[test]
fn a_foot_in_smooth_pieces_is_named_by_the_piece_the_wall_comes_under() {
    let pocket = block([0.0, -2.0, 2.0], [10.0, 4.0, 9.0]);
    let plate = cut(&block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]), &pocket);
    let mut post = block([15.0, -5.0, 5.0], [10.0, 10.0, 9.0]);
    for [x, y] in [[15.0, -5.0], [15.0, 5.0], [25.0, -5.0], [25.0, 5.0]] {
        post = fillet(&post, &[[x, y, 9.0]], 2.0);
    }
    let sides = [[15.0, 0.0], [25.0, 0.0], [20.0, -5.0], [20.0, 5.0]];
    let c = 2.0 - 2f64.sqrt();
    let corners = [[15.0 + c, c - 5.0], [15.0 + c, 5.0 - c]];
    let far = [[25.0 - c, c - 5.0], [25.0 - c, 5.0 - c]];
    let rim = sides.iter().chain(&corners).chain(&far);
    let rim: Vec<_> = rim.map(|&[x, y]| [x, y, 6.0]).collect();
    let part = chamfer(&union(&plate, &post), &rim, 2.0);
    let (wall, foot) = (
        face_at(&part, [10.0, 0.0, 4.0]),
        face_at(&part, [14.0, 0.0, 7.0]),
    );
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let to = |d: f64| {
            let asks = [(wall, mm(d))];
            under(proofs, |cx| offset_faces(&part, &asks, Join::Extend, cx))
        };
        let clear = to(-2.0).unwrap().body;
        assert!(rel(vol(&clear), vol(&part) - 2.0 * 4.0 * 4.0) < 1e-9);
        let e = to(-4.0).map(|m| vol(&m.body)).unwrap_err();
        assert!(hangs(&e, foot), "{e:?}");
    }
}

/// The check pays for every edge it reads: the exact grant is enough, none smaller is, and a stop is a stop. Four
/// times the holes in the plate cost less than five times as much.
#[test]
fn looking_for_a_hanging_foot_is_paid_for() {
    let cost = |holes: u32| {
        let part = sharp(false, holes);
        let side = face_at(&part, [30.0, 0.0, 3.0]);
        let by = Motion::Offset(mm(-4.0));
        let made = with_cx(|cx| scx_local::move_faces_unread(&part, &[side], by, cx)).unwrap();
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let made = (&made.body, &made.changes);
            let found = hanging_foot(&part, made, (&mut budget, stop));
            (found, budget.used())
        };
        let go = Stop::new();
        let (found, used) = read(u64::MAX, &go);
        assert_eq!(found.unwrap(), Some(face_at(&part, [26.0, 0.0, 7.0])));
        assert!(read(used, &go).0.is_ok());
        for limit in (0..used).step_by(7).chain([used - 1]) {
            let e = read(limit, &go).0.unwrap_err();
            assert!(
                e.spent() && !matches!(e, LocalError::Stopped),
                "{limit}: {e:?}"
            );
        }
        let halt = Stop::new();
        halt.set();
        assert!(matches!(read(used, &halt), (Err(LocalError::Stopped), 0)));
        used
    };
    let (few, many) = (cost(10), cost(40));
    assert!(many < 5 * few, "{few} {many}");
}
