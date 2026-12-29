// Written for solidcorex. Apache-2.0.
//! The contact line on a carried plane reaches the fixed wall.
use super::*;
use scx_offset::OffsetError;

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
    if let Ok(out) = direct::replace_faces(&b, &targets, cx) {
        assert!(!out.changes.faces.kept(wall(&b)).is_empty());
        valid(&out.body, cx);
    }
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
fn all(b: &Brep, by: Motion, cx: &mut Cx<'_>) -> [Result<Done<Moved>, OffsetError>; 3] {
    let map = by.rigid().unwrap();
    let picks = [top(b), wall(b)];
    let to = picks.map(|id| {
        (
            id,
            b.face(id).unwrap().surface().transformed(&map).unwrap().0,
        )
    });
    [
        direct::move_faces(b, &picks, by, cx),
        direct::replace_faces(b, &to, cx),
        direct::prepare(b, &picks, cx).and_then(|p| p.apply(by, cx)),
    ]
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
    // Just the resolution is not taken away. Where the body cannot
    // be told from one that crosses itself there, it is refused.
    for up in [0., 0.5, -0.4] {
        let by = Motion::Translate(Vec3::new(0., 1e-5 - 2., up));
        for out in all(&b, by, cx).into_iter().flatten() {
            assert!((valid(&out.body, cx) - 400. * (20. + up)).abs() < 1e-7);
            assert_eq!(out.changes.faces.kept(round).len(), 1);
        }
    }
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
    for out in all(&b, by, cx).into_iter().flatten() {
        valid(&out.body, cx);
        assert_eq!(out.changes.faces.kept(wall(&b)).len(), 1);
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
                    assert!(!matches!(e, OffsetError::Exhausted | OffsetError::Stopped));
                }
            }
        }
    }
    assert!(refused > 0);
}
