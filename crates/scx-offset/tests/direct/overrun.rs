// Written for solidcorex. Apache-2.0.
//! The contact line on a carried plane reaches the fixed wall.
use super::*;
use scx_local::{GapCause, LocalError, LocalRefusal, MoveRefusal, ReplaceRefusal};
use scx_offset::{OffsetError, OffsetUnsupported, TopologyCause};

fn rounded(cx: &mut Cx<'_>) -> Brep {
    let b = cube(cx);
    let e = b
        .face(top(&b))
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().y + 10.).abs() < 1e-8)
        })
        .unwrap()
        .id();
    scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn the_whole_round_runs_out_at_its_last_contact() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let lid = top(&b);
    let round = wall(&b);
    let before = scx_record::encode(&b).unwrap();
    // The line on the lid starts at y=-8. The wall is at y=-10.
    for step in [0.5, 1.99, 2., 2.00001, 2.5] {
        let v = Vec3::new(0., -step, 0.5);
        let map = Affine::translation(v);
        let targets = [round, lid].map(|id| {
            (
                id,
                b.face(id).unwrap().surface().transformed(&map).unwrap().0,
            )
        });
        let motion = Motion::Translate(v);
        let moved = direct::move_faces(&b, &[lid, round], motion, cx).unwrap();
        let replaced = direct::replace_faces(&b, &targets, cx).unwrap();
        for result in [moved, replaced] {
            let vol = valid(&result.body, cx);
            no_tool(&result.changes);
            let empty = step >= 2.;
            assert_eq!(result.body.faces().len(), if empty { 6 } else { 7 });
            assert_eq!(result.changes.faces.kept(round).is_empty(), empty);
            assert_eq!(result.changes.faces.kept(lid).len(), 1);
            if empty {
                assert!((vol - 8200.).abs() < 1e-7);
                assert!(
                    result
                        .report
                        .warnings
                        .iter()
                        .any(|w| w.entity == Entity::Face(round)
                            && matches!(w.kind, WarningKind::FaceUsedUp { .. }))
                );
            } else {
                assert!(vol < 8200. && vol > 8180.);
            }
        }
    }
    assert_eq!(scx_record::encode(&b).unwrap(), before);
}

#[test]
fn turn_past_the_round_matches_turning_the_sharp_block() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let picked = [wall(&b), top(&b)];
    // -8 cos(a) - 10 sin(a) is past -10. The tilted plane on
    // the centreline is at 10/cos(a), the mean over the square.
    let a = 0.3;
    let by = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::X.normalized().unwrap(),
        angle: a,
    };
    let result = direct::move_faces(&b, &picked, by, cx).unwrap();
    let v = valid(&result.body, cx);
    assert_eq!(result.body.faces().len(), 6);
    assert!((v - 400. * (10. + 10. / scx_num::fmath::cos(a))).abs() < 1e-7);
    let kept = result.changes.faces.kept(picked[1]);
    let next = direct::move_faces(&result.body, &kept, Motion::Translate(Vec3::Z), cx).unwrap();
    assert!((valid(&next.body, cx) - v - 400.).abs() < 1e-7);
    let mut limited = PlainCx::with_budget(1);
    assert!(direct::move_faces(&b, &picked, by, &mut limited.cx(&d)).is_err());
}

#[test]
fn the_contact_is_measured_on_the_carried_plane() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let a = 0.04;
    let at = 10. - 8. * scx_num::fmath::cos(a) - 10. * scx_num::fmath::sin(a);
    for away in [-0.05, 0., 0.05] {
        let v = Vec3::new(0., -at - away, 0.5);
        let map = Affine::translation(v) * Affine::rotation(Point3::ORIGIN, Vec3::X, a).unwrap();
        let targets = [top(&b), wall(&b)].map(|id| {
            (
                id,
                b.face(id).unwrap().surface().transformed(&map).unwrap().0,
            )
        });
        let out = direct::replace_faces(&b, &targets, cx).unwrap();
        assert_eq!(out.body.faces().len(), if away < 0. { 7 } else { 6 });
        valid(&out.body, cx);
    }
    // A turn in the lid makes the line cross the wall midway along
    // the round. One end outside cannot justify dropping the other.
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.03).unwrap();
    let map = Affine::translation(Vec3::new(0., -2., 0.5)) * turn;
    let targets = [top(&b), wall(&b)].map(|id| {
        (
            id,
            b.face(id).unwrap().surface().transformed(&map).unwrap().0,
        )
    });
    let out = direct::replace_faces(&b, &targets, cx).unwrap();
    assert!(!out.changes.faces.kept(wall(&b)).is_empty());
    valid(&out.body, cx);
}

/// What a round of radius 2 takes off the block's edge at a section its contact
/// is `c` inside the wall: the area over the arc from there to the wall. `lean`
/// is the cosine of the round's turn about the lid's normal.
fn over_arc(c: f64, lean: f64) -> f64 {
    let v = c.max(0.) * lean;
    let under = v * (4. - v * v).sqrt() + 4. * scx_num::fmath::asin(v / 2.);
    (2. * v - under / 2.) / lean
}

/// The move, the replacement by the moved surfaces and the prepared move.
fn all(b: &Brep, by: Motion, cx: &mut Cx<'_>) -> [Edited; 3] {
    let ([moved, prepared], given) = both(b, [top(b), wall(b)], by, cx);
    [moved, given, prepared]
}

type Edited = Result<Done<Moved>, OffsetError>;

/// The move and the prepared move of the lid and the round, then the replacement.
fn both(b: &Brep, picks: [FaceId; 2], by: Motion, cx: &mut Cx<'_>) -> ([Edited; 2], Edited) {
    let map = by.rigid().unwrap();
    let to = picks.map(|id| {
        (
            id,
            b.face(id).unwrap().surface().transformed(&map).unwrap().0,
        )
    });
    let moved = direct::move_faces(b, &picks, by, cx);
    let prepared = direct::prepare(b, &picks, cx).and_then(|p| p.apply(by, cx));
    ([moved, prepared], direct::replace_faces(b, &to, cx))
}

#[test]
fn a_strip_thinner_than_the_resolution_goes_and_one_of_just_that_stays() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let round = wall(&b);
    // The width left on the lid between the contact and the wall.
    for (left, stays) in [(2e-5, true), (9.9e-6, false), (5e-6, false), (1e-9, false)] {
        for up in [0., 0.5, -0.4] {
            let by = Motion::Translate(Vec3::new(0., left - 2., up));
            for out in all(&b, by, cx) {
                let out = out.unwrap();
                assert!((valid(&out.body, cx) - 400. * (20. + up)).abs() < 1e-7);
                assert_eq!(out.changes.faces.kept(round).is_empty(), !stays, "{left}");
            }
        }
    }
}

#[test]
fn a_strip_of_just_the_resolution_stays_wherever_the_body_stands() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let (lid, round) = (top(&b), wall(&b));
    // The contact is at y = -8 + k + (1e-5 - 2), which no number is: the nearest one leaves
    // 1e-5 less 3.8e-16 at home and less 2.5e-14 at 1000, and more than 1e-5 at 100000.
    for (k, stored) in [(0., false), (1000., false), (100_000., true)] {
        let mut out = b.edit();
        out.transform(&Affine::translation(Vec3::Y * k), &d)
            .unwrap();
        let b = out.finish(&d).unwrap().0;
        for up in [0., 0.5, -0.4] {
            let by = Motion::Translate(Vec3::new(0., 1e-5 - 2., up));
            let (moved, given) = both(&b, [lid, round], by, cx);
            for out in moved {
                let out = out.unwrap();
                assert!((volume(&out.body, cx) - 400. * (20. + up)).abs() < 1e-7);
                assert_eq!(out.changes.faces.kept(round).len(), 1);
            }
            // Of the surfaces the shorter strip is no edge, as the check reads it.
            match given {
                Ok(out) => {
                    assert!(stored, "{k} {up}");
                    assert!((volume(&out.body, cx) - 400. * (20. + up)).abs() < 1e-7);
                    assert_eq!(out.changes.faces.kept(round).len(), 1);
                }
                Err(e) => {
                    assert!(!stored && vanishes(&e), "{k} {up} {e:?}");
                }
            }
        }
    }
}

/// Far out a coordinate step is a tenth of the resolution and more. What is given there has the strip the
/// motion leaves, or none where it leaves none; else it is refused by name.
#[test]
fn far_out_no_strip_the_motion_leaves_is_taken() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let (lid, round) = (top(&b), wall(&b));
    for k in [33_554_532., 4_294_967_396.] {
        let mut out = b.edit();
        out.transform(&Affine::translation(Vec3::Y * k), &d)
            .unwrap();
        let b = out.finish(&d).unwrap().0;
        for left in [9.9e-6, 1.001e-5] {
            let by = Motion::Translate(Vec3::new(0., left - 2., 0.5));
            for out in both(&b, [lid, round], by, cx).0 {
                match out {
                    Ok(out) => {
                        volume(&out.body, cx);
                        assert_eq!(out.changes.faces.kept(round).is_empty(), left < 1e-5);
                    }
                    Err(e) => assert!(vanishes(&e) || touches(&e), "{k} {left} {e:?}"),
                }
            }
        }
    }
}

/// An edge or the round is left shorter or narrower than the resolution.
fn vanishes(e: &OffsetError) -> bool {
    match e {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::GapDoesNotClose { cause, .. },
        ))) => matches!(cause, GapCause::EdgeVanishes { .. }),
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { cause, .. }) => {
            matches!(cause, Some(TopologyCause::Gap(GapCause::FaceCloses { .. })))
        }
        _ => false,
    }
}

fn touches(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
            MoveRefusal::TouchesBlend { .. }
        )))
    )
}

/// The volume of a body with no finding. Whether an edge of just the resolution is longer than that may
/// stay open.
fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.list.is_empty() && !c.ran_short(), "{c:?}");
    assert_eq!(c.class, scx_check::Class::Solid);
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
    let to = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut s, mut all) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, to, &mut s, &mut all, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_round_turned_about_the_lids_normal_goes_out_through_the_wall_once() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let turn = 0.03_f64;
    let (tan, cos) = (scx_num::fmath::tan(turn), scx_num::fmath::cos(turn));
    // The contact stands `mid` inside the wall midway along, and
    // 10 tan(0.03) = 0.3 more and less at the two ends.
    for mid in [1., 0.4, 0.] {
        for up in [0., 0.5, 3., -0.4] {
            let by = Motion::TurnThenShift {
                point: Point3::new(0., -8., 10.),
                axis: Vec3::Z.normalized().unwrap(),
                angle: turn,
                shift: Vec3::new(0., mid - 2., up),
            };
            // Simpson over the length where a contact is left.
            let from = (-mid / tan).max(-10.);
            let (n, mut cut) = (2000_u32, 0.);
            let h = (10. - from) / f64::from(n);
            for i in 0..=n {
                let k = match i {
                    0 => 1.,
                    i if i == n => 1.,
                    i if i % 2 == 1 => 4.,
                    _ => 2.,
                };
                let x = from + h * f64::from(i);
                cut += k * h / 3. * over_arc(mid + x * tan, cos);
            }
            for out in all(&b, by, cx) {
                let out = out.unwrap();
                let got = valid(&out.body, cx);
                assert!(
                    (got - (400. * (20. + up) - cut)).abs() < 1e-6,
                    "{mid} {up} {got}"
                );
                assert_eq!(out.body.faces().len(), 7);
            }
        }
    }
}

#[test]
fn a_round_that_runs_out_at_one_end_alone_is_never_taken_whole() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let turn = 0.03_f64;
    // At one end 5e-6 is left, at the other 0.6.
    let by = Motion::TurnThenShift {
        point: Point3::new(0., -8., 10.),
        axis: Vec3::Z.normalized().unwrap(),
        angle: turn,
        shift: Vec3::new(0., 10. * scx_num::fmath::tan(turn) + 5e-6 - 2., 0.5),
    };
    for out in all(&b, by, cx) {
        let e = out.unwrap_err();
        assert!(vanishes(&e), "{e:?}");
    }
}

#[test]
fn a_wedge_that_lies_on_its_own_edge_is_not_given() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    // 1e-5 is left at one end and nothing from 0.01 further on.
    let turn = 0.001_f64;
    let shift = 1e-5 - 10. * scx_num::fmath::tan(turn) - 2.;
    let mut refused = 0;
    for up in [0., 0.5, -0.4] {
        let by = Motion::TurnThenShift {
            point: Point3::new(0., -8., 10.),
            axis: Vec3::Z.normalized().unwrap(),
            angle: turn,
            shift: Vec3::new(0., shift, up),
        };
        for out in all(&b, by, cx) {
            match out {
                Ok(out) => {
                    let c = scx_check::check(&out.body, cx, scx_check::Scope::Full).unwrap();
                    assert!(c.list.is_empty(), "{c:?}");
                    assert_eq!(out.changes.faces.kept(wall(&b)).len(), 1);
                }
                Err(e) => {
                    refused += 1;
                    assert!(vanishes(&e), "{e:?}");
                }
            }
        }
    }
    assert!(refused > 0);
}
