// Written for solidcorex. Apache-2.0.
//! Row `PF13159` (issue #3877): a boss's foot blend stands wholly on a plate, and a side of the plate moves in
//! until the plate's rounded corner lies under it. The foot was left whole over the corner, up to 7.6 mm3 too
//! much with a clean check: only the feet the corner touched before the move were asked. By the face offset the
//! foot comes off first and goes back last, cut by the corner; the direct move is refused, naming the foot.
#![allow(clippy::unwrap_used)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, direct, offset_faces};

use crate::sc_b12::{block, chamfer, cylinder, face_at, fillet, mm, rel, sound, union, vol};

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
        let foot = face_at(&part, [AT[0] - 6.0, AT[1], if round { 6.6 } else { 7.0 }]);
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
                        wrong.push(format!("{case}: {:?}, want {want}", other.map(|b| vol(&b))))
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
