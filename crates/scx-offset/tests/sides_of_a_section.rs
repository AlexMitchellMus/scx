// Written for solidcorex. Apache-2.0.
//! Sides of a prism moved past what stands beside them (rows PF11338 and PF11339, D188). Each side answers for
//! what it lies over itself: past one face it is said, past a second one the move is refused, and what another moved
//! side covered is not held against it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces};

const HIGH: f64 = 11.0;

/// A stair: its upper tread falls off by a slant before the next riser.
const STAIR: [[f64; 2]; 9] = [
    [0., 0.],
    [20., 0.],
    [20., 5.],
    [15., 5.],
    [15., 8.],
    [13., 9.],
    [10., 9.],
    [10., 13.],
    [0., 13.],
];

/// A slot with a chamfer at one foot, between two arms.
const SLOT: [[f64; 2]; 9] = [
    [0., 0.],
    [24., 0.],
    [24., 12.],
    [17.5, 12.],
    [15.5, 7.],
    [14.5, 6.],
    [8., 5.5],
    [6.5, 12.],
    [0., 12.],
];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The prism over `ring`, and its sides: the side `i` goes from the corner `i` to the next one.
fn prism(ring: &[[f64; 2]]) -> (Brep, Vec<FaceId>) {
    let n = ring.len();
    let level = |z: f64| ring.iter().map(move |p| Point3::new(p[0], p[1], z));
    let corners: Vec<Point3> = level(0.).chain(level(HIGH)).collect();
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let make = |cx: &mut Cx<'_>| scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
    let body = with_cx(Proofs::Prove, make);
    let side = |i: usize| {
        let ([a, b], [c, d]) = (ring[i], ring[(i + 1) % n]);
        let out = Vec3::new(d - b, a - c, 0.);
        let out = out * (1. / out.length());
        let on = |f: &scx_brep::Face<'_>| {
            f.outward_flat().is_some_and(|(o, m)| {
                (m - out).length() < 1e-9 && (o - Point3::new(a, b, 0.)).dot(out).abs() < 1e-9
            })
        };
        body.faces().find(on).unwrap().id()
    };
    let sides = (0..n).map(side).collect();
    (body, sides)
}

fn area(ring: &[[f64; 2]]) -> f64 {
    let next = ring.iter().cycle().skip(1);
    let twice: f64 = ring
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum();
    0.5 * twice
}

/// The body made, and each side said to run on past another.
type Moved = Result<(Brep, Vec<(FaceId, FaceId)>), LocalError>;

/// The sides `picks` moved out by `by`, by both operations, in either order, in both modes, with flat
/// faces and with their NURBS images.
fn moved(ring: &[[f64; 2]], picks: &[usize], by: f64, each: impl Fn(&str, &[FaceId], Moved)) {
    let (flat, sides) = prism(ring);
    let nets = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
    let by = Length::from_mm(by);
    for (proofs, net) in [
        (Proofs::Prove, false),
        (Proofs::Sample, false),
        (Proofs::Prove, true),
        (Proofs::Sample, true),
    ] {
        let body = if net { &nets } else { &flat };
        for back in [false, true] {
            let mut ids: Vec<FaceId> = picks.iter().map(|&i| sides[i]).collect();
            if back {
                ids.reverse();
            }
            for direct in [false, true] {
                let made = with_cx(proofs, |cx| {
                    if direct {
                        direct::move_faces(body, &ids, Motion::Offset(by), cx)
                            .map(|d| (d.body, d.report.warnings))
                    } else {
                        let asks: Vec<_> = ids.iter().map(|&i| (i, by)).collect();
                        offset_faces(body, &asks, Join::Extend, cx)
                            .map(|d| (d.body, d.report.warnings))
                    }
                });
                let what = format!(
                    "{picks:?} by {by:?}, {proofs:?}, nets {net}, back {back}, direct {direct}"
                );
                let made = match made {
                    Ok((made, warnings)) => {
                        let mut said = Vec::new();
                        for w in &warnings {
                            match (w.entity, w.kind) {
                                (Entity::Face(f), WarningKind::EndRunsOn { beside }) => {
                                    said.push((f, beside));
                                }
                                (_, WarningKind::EndRunsOnUnread) => panic!("{what}: unread"),
                                _ => {}
                            }
                        }
                        Ok((made, said))
                    }
                    Err(OffsetError::Local(e)) => Err(e),
                    Err(e) => panic!("{what}: {e:?}"),
                };
                each(&what, &sides, made);
            }
        }
    }
}

fn builds(ring: &[[f64; 2]], picks: &[usize], by: f64, want: &[[f64; 2]], past: &[(usize, usize)]) {
    moved(ring, picks, by, |what, sides, made| {
        let (made, mut said) = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let check = with_cx(Proofs::Prove, |cx| {
            scx_check::check(&made, cx, Scope::Full).unwrap()
        });
        assert!(
            check.is_clean() && check.class == Class::Solid,
            "{what}: {check:?}"
        );
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let to = RelAccuracy::new(1e-11).unwrap();
        let has = volume(&made, to, &mut scratch, &mut budget, &Stop::new()).unwrap();
        assert!(
            (has.value - HIGH * area(want)).abs() < 1e-7,
            "{what}: {}",
            has.value
        );
        assert_eq!(made.faces().len(), want.len() + 2, "{what}");
        let mut past: Vec<_> = past.iter().map(|&(a, b)| (sides[a], sides[b])).collect();
        past.sort_unstable();
        said.sort_unstable();
        assert_eq!(said, past, "{what}");
    });
}

/// Both risers out by 5.9. The lower one comes to stand 0.9 past the side x = 20, level with its tread, and
/// the upper one runs down the slant, past the corner where the lower riser stood. Neither has gone past two faces. The
/// upper one is said to run on past the slant.
#[test]
fn two_risers_each_past_one_face_are_built() {
    let want = [
        [0., 0.],
        [20., 0.],
        [20., 5.],
        [20.9, 5.],
        [20.9, 5.05],
        [15.9, 7.55],
        [15.9, 13.],
        [0., 13.],
    ];
    builds(&STAIR, &[3, 6], 5.9, &want, &[(6, 4)]);
}

/// The lower tread up by 6 and the upper riser out by 6 meet in a plain step. The riser, the slant and the tread
/// between them are used up by the two together, and neither lies over them.
#[test]
fn a_tread_and_a_riser_that_meet_are_built() {
    let want = [
        [0., 0.],
        [20., 0.],
        [20., 11.],
        [16., 11.],
        [16., 13.],
        [0., 13.],
    ];
    builds(&STAIR, &[2, 6], 6., &want, &[]);
}

/// The top of an arm pushed down by 9, below the floor of the slot beside it, by itself and with the arm's outer side. It goes
/// past the chamfer at the slot's foot and past the floor: refused, with the two named (D188).
#[test]
fn an_arm_pushed_below_the_floor_beside_it_is_refused() {
    for picks in [&[2][..], &[2, 1]] {
        moved(&SLOT, picks, -9., |what, sides, made| {
            let Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { faces }))) =
                made
            else {
                panic!("{what}: {:?}", made.map(|m| m.1));
            };
            assert_eq!(faces, [sides[2], sides[4], sides[5]], "{what}");
        });
    }
}
