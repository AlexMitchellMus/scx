// Written for solidcorex. Apache-2.0.
//! #741: the top runs out on the deck of a plate, not on the bottom of the solid.

use super::*;

const PLATE: f64 = 30. * 24. * 4.;

/// The boss stands inside the plate, away from all four edges.
fn on_plate(boss: &Brep, cx: &mut Cx<'_>) -> (Brep, FaceId, FaceId) {
    let plate = scx_make::block(&frame(-8., -6., -4.), [mm(30.), mm(24.), mm(4.)], cx).unwrap();
    let b = scx_boolean::boolean(&plate.body, boss, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let deck = b.faces().find(|f| f.loops().len() == 2).unwrap().id();
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 0.))
        .unwrap()
        .id();
    (b, lid, deck)
}

fn area(b: &Brep, id: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(id).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Check the plate by its original ids, independently of the volume. A
/// through cut can give the right sloping face but shorten a plate wall.
fn plate_kept(before: &Brep, after: &Brep, deck: FaceId, foot: f64) {
    let deck_now = after.face(deck).unwrap();
    assert_eq!(deck_now.loops().len(), 2);
    assert_eq!(
        deck_now.loops().next().unwrap().record(),
        before.face(deck).unwrap().loops().next().unwrap().record()
    );
    close(area(after, deck), 30. * 24. - foot);
    let mut count = 0;
    for f in before
        .faces()
        .filter(|f| f.uses().any(|u| u.start().point().z < -1.))
    {
        count += 1;
        assert_eq!(after.face(f.id()).unwrap().record(), f.record());
        close(area(after, f.id()), area(before, f.id()));
        for u in f.uses() {
            assert_eq!(
                after.edge(u.edge().id()).unwrap().geometry(),
                u.edge().geometry()
            );
            assert_eq!(
                after.vertex(u.start().id()).unwrap().point(),
                u.start().point()
            );
        }
    }
    assert_eq!(count, 5);
}

#[test]
fn the_turned_or_drafted_lid_stops_on_the_plate() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        let east = side(&b, Vec3::X);
        let neutral = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
        for degrees in [30_f64, 44.99, 45., 45.01, 60., 89.9] {
            let angle = degrees.to_radians();
            let slope = fmath::tan(angle);
            let clipped = degrees >= 45.;
            let foot = if clipped { 10. / slope } else { 10. };
            let far = if clipped { 0. } else { 10. - slope * foot };
            let added = 10. * foot * (10. + far) / 2.;
            let turned = move_faces(&b, &[lid], turn(0., angle), cx).unwrap();
            let drafted = draft_faces(&b, &[lid], &neutral, UnitVec3::X, angle, cx).unwrap();
            for done in [turned, drafted.kind()] {
                let out = &done.body;
                solid(out, if clipped { 10 } else { 11 }, PLATE + added, cx);
                plate_kept(&b, out, deck, 10. * foot);
                close(area(out, lid), 10. * foot / fmath::cos(angle));
                assert_eq!(done.changes.faces.kept(deck), [deck]);
                assert_eq!(done.changes.faces.kept(lid), [lid]);
                assert_eq!(out.edges().len(), if clipped { 21 } else { 24 });
                assert_eq!(out.vertices().len(), if clipped { 14 } else { 16 });
                let rim = out.face(deck).unwrap().loops().nth(1).unwrap();
                assert_eq!(rim.len(), 4);
                let mut found = 0;
                for u in rim.uses() {
                    let p = u.start().point();
                    close(p.z, 0.);
                    close(p.x, if p.x < foot / 2. { 0. } else { foot });
                    close(p.y, if p.y < 5. { 0. } else { 10. });
                    if u.edge().fins().any(|f| f.face == lid) {
                        found += 1;
                        close(p.x, foot);
                        close(u.end().point().x, foot);
                    }
                }
                assert_eq!(found, usize::from(clipped));
                if clipped {
                    assert_eq!(done.changes.faces.removed, [east]);
                    assert!(out.face(east).is_none());
                    let mut lost = done
                        .report
                        .warnings
                        .iter()
                        .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }));
                    let warning = lost.next().unwrap();
                    assert!(lost.next().is_none());
                    assert_eq!(warning.entity, Entity::Face(east));
                    let WarningKind::FaceUsedUp {
                        at, clear, others, ..
                    } = warning.kind
                    else {
                        panic!("missing closure")
                    };
                    let [x, y, z] = at.map(Mm::mm);
                    close(x, foot);
                    close(y, 5.);
                    close(z, 0.);
                    close(clear.unwrap().mm(), 10. - foot);
                    assert_eq!(others, 0);
                } else {
                    assert!(done.changes.faces.removed.is_empty());
                    close(area(out, east), 10. * far);
                }
            }
        }
    });
}

/// A non-square foot and a hinge along the other edge, in a turned frame.
#[test]
fn the_limit_follows_the_boss_and_not_the_plate() {
    both(|_, _, cx| {
        let boss = scx_make::block(&frame(0., 0., 0.), [mm(12.), mm(6.), mm(8.)], cx).unwrap();
        let (b, lid, deck) = on_plate(&boss.body, cx);
        let map = Affine::translation(Vec3::new(37., -50., 17.))
            * Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.73).unwrap();
        let mut d = b.edit();
        d.transform(&map, cx.doc).unwrap();
        let b = d.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
        let x = map.apply_vec(Vec3::X);
        let y = map.apply_vec(Vec3::Y);
        let hinge = map.apply(Point3::new(0., 0., 8.));
        let plane = Plane::new(Frame::new(hinge, y, x).unwrap());
        for slope in [1., 8. / 6., 2.] {
            let angle = fmath::atan(slope);
            let by = Motion::Rotate {
                point: hinge,
                axis: (-x).normalized().unwrap(),
                angle,
            };
            let turned = move_faces(&b, &[lid], by, cx).unwrap();
            let draft =
                draft_faces(&b, &[lid], &plane, y.normalized().unwrap(), angle, cx).unwrap();
            let length = (8. / slope).min(6.);
            for done in [turned, draft.kind()] {
                let volume = PLATE + 12. * length * (8. - 0.5 * slope * length);
                solid(
                    &done.body,
                    if slope < 8. / 6. { 11 } else { 10 },
                    volume,
                    cx,
                );
                close(area(&done.body, deck), 720. - 12. * length);
            }
        }
    });
}

/// At x = -10 the high edge alone meets the plate. One more mm
/// and even the highest point lies inside the plate.
#[test]
fn a_line_or_a_cut_into_the_plate_is_refused_by_name() {
    both(|cube, _, cx| {
        let (b, lid, deck) = on_plate(cube, cx);
        let angle = 45_f64.to_radians();
        for (x, line) in [(-10., true), (-11., false)] {
            let neutral = Plane::new(Frame::new(Point3::new(x, 0., 0.), Vec3::X, Vec3::Y).unwrap());
            let turned = move_faces(&b, &[lid], turn(x, angle), cx).unwrap_err();
            let drafted = draft_faces(&b, &[lid], &neutral, UnitVec3::X, angle, cx).unwrap_err();
            for e in [turned, drafted] {
                let LocalError::Refused(LocalRefusal::Move(why)) = e else {
                    panic!("{e:?}")
                };
                let expected = if line {
                    MoveRefusal::Touches { faces: vec![lid] }
                } else {
                    MoveRefusal::PassesThrough { faces: [lid, deck] }
                };
                assert_eq!(why, expected);
            }
        }
    });
}

/// Stop during the read of the deck, before building any part of the cut.
#[test]
fn the_boss_read_obeys_the_callers_limits() {
    both(|cube, _, cx| {
        let (b, lid, _) = on_plate(cube, cx);
        let by = turn(0., 60_f64.to_radians());
        let mut low = PlainCx::with_budget(16);
        let limited = move_faces(&b, &[lid], by, &mut low.cx(cx.doc));
        assert!(
            matches!(limited, Err(LocalError::Unsupported(LocalCause::Move(MoveUnsupported::ClipBudget { face }))) if face == lid)
        );
        let stop = Stop::new();
        stop.set();
        let mut plain = PlainCx::default();
        let cancelled = move_faces(&b, &[lid], by, &mut plain.cx_stopping(cx.doc, &stop));
        assert_eq!(cancelled.err(), Some(LocalError::Stopped));
    });
}
