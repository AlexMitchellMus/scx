// Written for solidcorex. Apache-2.0.
//! `thicken` of a closed sheet whose record parts the space it encloses from the outside (row
//! `PF11421`): the faces of a solid with its material taken out, whole or stitched of single
//! faces. Each result is one solid round one cavity, held to its volume by hand and to the check.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::Proofs;
use scx_brep::{Brep, FaceSide};
use scx_check::{Class, Scope, check};
use scx_num::error::ErrorKind;
use scx_num::fmath::powi;
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};
use scx_planar::Region;
use scx_stitch::{Want, stitch_within};

use crate::blunt_end::with;
use crate::sc_b11::{
    at, block, circle, cut, cylinder, extrude_in, extrude_xy, frame, mm, p3, polygon, solid_shells,
    sphere, torus, vol, with_cx,
};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The faces of `b` with nothing behind them.
fn hollowed(b: &Brep) -> Brep {
    with_cx(|cx| {
        let mut d = b.edit();
        for r in b.regions().filter(|r| r.is_solid()) {
            d.region_mut(r.id()).unwrap().solid = false;
        }
        d.finish(cx.doc).unwrap().0
    })
}

fn both(w: f64) -> Thicken {
    Thicken::Both {
        out: mm(w),
        inside: mm(w),
    }
}

/// What is wrong with `sheet` thickened as `how` says, held to `right` within `tol`.
fn wrong(sheet: &Brep, how: Thicken, right: f64, tol: f64, proofs: Proofs) -> Option<String> {
    let made = match with(proofs, |cx| {
        thicken(sheet, how, Join::Extend, cx).map(|d| d.body)
    }) {
        Ok(made) => made,
        Err(e) => return Some(format!("{how:?} {proofs:?}: {e:.300?}")),
    };
    let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
    let (got, faces, regions) = (vol(&made), made.faces().len(), made.regions().count());
    let good = report.is_clean()
        && report.class == Class::Solid
        && solid_shells(&made) == 2
        && regions == 3
        && faces == 2 * sheet.faces().len()
        && (got - right).abs() <= tol;
    (!good).then(|| {
        format!("{how:?} {proofs:?}: {got} for {right}, {faces} faces, {regions} regions, {report:.300?}")
    })
}

/// Each sheet by `w` each way, `volume(w)` the solid its faces enclose moved out by `w`.
fn three_ways(name: &str, sheet: &Brep, w: f64, tol: f64, volume: impl Fn(f64) -> f64) {
    let (out, own, inside) = (volume(w), volume(0.0), volume(-w));
    let mut found = Vec::new();
    for proofs in BOTH {
        for (how, right) in [
            (both(w), out - inside),
            (Thicken::Out(mm(w)), out - own),
            (Thicken::In(mm(w)), own - inside),
        ] {
            found.extend(wrong(sheet, how, right, tol, proofs));
        }
    }
    assert!(found.is_empty(), "{name}:\n{}", found.join("\n"));
}

const SIZE: [f64; 3] = [40.0, 30.0, 12.0];

fn block_moved(w: f64) -> f64 {
    SIZE.iter().map(|s| s + 2.0 * w).product()
}

#[test]
fn a_block_s_faces_thicken_to_a_block_round_a_cavity() {
    let sheet = hollowed(&block([0.0; 3], SIZE));
    three_ways("block", &sheet, 1.5, 1e-8, block_moved);
}

#[test]
fn faces_of_one_and_two_and_of_a_step_and_a_bore_do_so_too() {
    let (o, z) = ([0.0; 3], [0.0, 0.0, 1.0]);
    let ball = |w: f64| 4.0 / 3.0 * PI * powi(9.0 + w, 3);
    three_ways("ball", &hollowed(&sphere(o, 9.0)), 1.5, 1e-8, ball);
    let tube = |w: f64| 2.0 * PI * PI * 20.0 * powi(4.0 + w, 2);
    three_ways("tube", &hollowed(&torus(o, 20.0, 4.0)), 1.5, 1e-8, tube);
    let can = |w: f64| PI * powi(8.0 + w, 2) * (11.0 + 2.0 * w);
    three_ways("can", &hollowed(&cylinder(o, z, 8.0, 11.0)), 1.5, 1e-8, can);
    let step = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [12.0, 10.0],
            [12.0, 25.0],
            [0.0, 25.0],
        ]),
        0.0,
        14.0,
    );
    let ell = |w: f64| {
        let t = 2.0 * w;
        ((30.0 + t) * (10.0 + t) + (12.0 + t) * 15.0) * (14.0 + t)
    };
    three_ways("step", &hollowed(&step), 1.5, 1e-8, ell);
    let [a, b, c] = SIZE;
    let outline = polygon(&[[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]]);
    let hole = circle([20.0, 15.0], 5.0);
    let bored = extrude_in(&at(o), outline, vec![hole], 0.0, c);
    let washer = |w: f64| block_moved(w) - PI * powi(5.0 - w, 2) * (c + 2.0 * w);
    three_ways("bored", &hollowed(&bored), 1.5, 1e-8, washer);
}

/// A side of the block: a corner, two directions and the lengths along them, the axis the side is
/// square to and which way along it is out.
type Side = ([f64; 3], [f64; 3], [f64; 3], f64, f64, [f64; 3], f64);

/// Six rectangles `gap` short of every edge of the block, their normals out of it or into it.
fn six(gap: f64, out: bool) -> Vec<Brep> {
    let [a, b, c] = SIZE;
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let sides = [
        ([gap, 0.0, gap], x, z, a, c, y, -1.0),
        ([gap, b, gap], z, x, c, a, y, 1.0),
        ([0.0, gap, gap], z, y, c, b, x, -1.0),
        ([a, gap, gap], y, z, b, c, x, 1.0),
        ([gap, gap, 0.0], y, x, b, a, z, -1.0),
        ([gap, gap, c], x, y, a, b, z, 1.0),
    ];
    let rect = |side: Side| {
        let (at, u, v, l, m, n, s) = side;
        // a normal turned about runs through the same rectangle with its sides swapped
        let (u, l, m) = if out { (u, l, m) } else { (v, m, l) };
        let n = n.map(|q| if out { q * s } else { -q * s });
        let (l, m) = (l - 2.0 * gap, m - 2.0 * gap);
        with_cx(|cx| {
            let r = Region::new(
                polygon(&[[0.0, 0.0], [l, 0.0], [l, m], [0.0, m]]),
                vec![],
                cx.doc.resolution(),
            )
            .unwrap();
            scx_make::sheet(&[r], &frame(at, n, u), cx).unwrap().body
        })
    };
    sides.map(rect).into()
}

fn stitched(faces: &[Brep], within: f64) -> Brep {
    let refs: Vec<&Brep> = faces.iter().collect();
    with_cx(|cx| stitch_within(&refs, mm(within), Want::Closed, cx))
        .unwrap()
        .done
        .body
}

/// Which way the faces of a closed sheet look, told by the record.
fn fronts_out(b: &Brep) -> bool {
    let f = b.faces().next().unwrap();
    f.shell(FaceSide::Front).region().is_outside()
}

#[test]
fn a_sheet_stitched_across_small_gaps_thickens_so_too() {
    let sheet = hollowed(&stitched(&six(1e-4, true), 2e-4));
    assert!(fronts_out(&sheet));
    // the faces' planes are the block's own, whatever the gap
    three_ways("stitched", &sheet, 1.5, 1e-6, block_moved);
}

#[test]
fn out_is_the_side_the_faces_look_to() {
    let sheet = hollowed(&stitched(&six(0.0, false), 1e-5));
    let volume = |w: f64| block_moved(if fronts_out(&sheet) { w } else { -w });
    let sign = if fronts_out(&sheet) { 1.0 } else { -1.0 };
    three_ways("inward", &sheet, 1.5, 1e-8, |w| sign * volume(w));
    for (at, right) in [
        ([20.0, 15.0, 6.0], block_moved(0.0) - block_moved(-1.5)),
        ([20.0, 15.0, 90.0], block_moved(1.5) - block_moved(0.0)),
    ] {
        let how = Thicken::Toward {
            point: p3(at),
            thickness: mm(1.5),
        };
        assert_eq!(wrong(&sheet, how, right, 1e-8, Proofs::Sample), None);
    }
}

/// A bore a Boolean cut has its wall facing the axis, the block's own faces out of it: which side
/// is "out" is not said, and two of them are named.
#[test]
fn faces_that_look_different_ways_are_named() {
    let bore = cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 5.0, SIZE[2] + 2.0);
    let sheet = hollowed(&cut(&block([0.0; 3], SIZE), &bore));
    // also by more than the inside has room for: no one side of it is "in"
    for how in [
        both(1.5),
        Thicken::Out(mm(1.5)),
        Thicken::In(mm(1.5)),
        Thicken::In(mm(20.0)),
        both(20.0),
    ] {
        let e = refusal(&sheet, how, Join::Extend, Proofs::Sample);
        assert!(
            matches!(
                e,
                OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::FacingApart { .. }))
            ),
            "{e:?}"
        );
    }
}

/// A thickened closed sheet with its own material taken out is two closed sheets, one in the
/// other. The first face by id is one of the inner sheet's or of the outer one's, by which layer
/// the thicken kept.
#[test]
fn one_closed_sheet_in_another_is_two_pieces() {
    let sheet = hollowed(&block([0.0; 3], SIZE));
    for (kept, outer_first) in [(Thicken::Out(mm(1.5)), false), (Thicken::In(mm(1.5)), true)] {
        let made = with_cx(|cx| thicken(&sheet, kept, Join::Extend, cx)).unwrap();
        let nested = hollowed(&made.body);
        let first = nested.faces().next().unwrap();
        let sides = [FaceSide::Front, FaceSide::Back];
        let beside_outside = sides.map(|s| first.shell(s).region().is_outside());
        assert_eq!(beside_outside.contains(&true), outer_first);
        for how in [
            Thicken::Out(mm(1.5)),
            Thicken::In(mm(1.5)),
            Thicken::In(mm(20.0)),
            both(20.0),
        ] {
            for proofs in BOTH {
                let e = refusal(&nested, how, Join::Extend, proofs);
                assert!(
                    matches!(
                        e,
                        OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Pieces {
                            count: 2
                        }))
                    ),
                    "{kept:?}, then {how:?} {proofs:?}: {e:?}"
                );
            }
        }
    }
}

fn refusal(sheet: &Brep, how: Thicken, join: Join, proofs: Proofs) -> OffsetError {
    with(proofs, |cx| thicken(sheet, how, join, cx).map(|d| d.body)).unwrap_err()
}

#[test]
fn a_wall_the_inside_has_no_room_for_is_refused_by_that_name() {
    for sheet in [
        hollowed(&block([0.0; 3], SIZE)),
        hollowed(&sphere([0.0; 3], 6.0)),
    ] {
        for proofs in BOTH {
            for w in [6.0, 6.5, 9.0] {
                for how in [Thicken::In(mm(w)), both(w)] {
                    let e = refusal(&sheet, how, Join::Extend, proofs);
                    // a ball moved in to its centre is refused as that
                    assert!(
                        matches!(e, OffsetError::NoRoom { .. } | OffsetError::Faces(_)),
                        "{how:?} {proofs:?}: {e:?}"
                    );
                }
            }
        }
    }
    // and the last that has it is built
    let sheet = hollowed(&block([0.0; 3], SIZE));
    let right = block_moved(0.0) - block_moved(-5.99);
    let made = wrong(&sheet, Thicken::In(mm(5.99)), right, 1e-8, Proofs::Prove);
    assert_eq!(made, None);
}

#[test]
fn other_sheets_keep_their_answers() {
    let sheet = hollowed(&block([0.0; 3], SIZE));
    let e = refusal(&sheet, Thicken::Out(mm(1.5)), Join::Round, Proofs::Sample);
    assert!(matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::Join { .. })
    ));
    // a wall thinner than the resolution is no wall, closed sheet or open
    let faces = six(0.0, true);
    for b in [&sheet, &faces[0]] {
        let e = refusal(b, Thicken::Out(mm(1e-6)), Join::Extend, Proofs::Sample);
        assert!(matches!(e, OffsetError::Thickness { .. }), "{e:?}");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
    // a sheet with a face missing is one solid with one shell
    let open = stitched(&faces[..5], 1e-5);
    let made = with_cx(|cx| thicken(&open, Thicken::Out(mm(1.5)), Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(solid_shells(&made), 1);
    // the box's five walls outside, the top left open: the outer block to the rim less the inner
    let [a, b, c] = SIZE;
    let right = (a + 3.0) * (b + 3.0) * (c + 1.5) - a * b * c;
    assert!((vol(&made) - right).abs() < 1e-8, "{}", vol(&made));
    // a closed sheet beside a loose face is two pieces
    let mut more = faces;
    more.push(with_cx(|cx| {
        let r = Region::new(
            polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 5.0], [0.0, 5.0]]),
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        let f = frame([100.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sheet(&[r], &f, cx).unwrap().body
    }));
    let two = hollowed(&stitched(&more, 1e-5));
    let e = refusal(&two, Thicken::Out(mm(1.5)), Join::Extend, Proofs::Sample);
    assert!(
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Pieces { count: 2 }))
        ),
        "{e:?}"
    );
}
