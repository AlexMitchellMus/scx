// Written for solidcorex. Apache-2.0.
//! #741: the top reaches the floor. Exercise the local operations
//! themselves, not the offset crate's separate direct-edit route.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, MoveRefusal, MoveUnsupported, draft_faces, move_faces,
};
use scx_num::{fmath, vector3d::UnitVec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Plane;

fn both(mut test: impl FnMut(&Brep, FaceId, &mut Cx<'_>)) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = scx_make::block(&frame(0., 0., 0.), [mm(10.); 3], cx).unwrap();
        test(&block.body, block.faces.top, cx);
    }
}

fn turn(x: f64, angle: f64) -> Motion {
    Motion::Rotate {
        point: Point3::new(x, 0., 10.),
        axis: UnitVec3::Y,
        angle,
    }
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-8, "{got} vs {want}");
}

fn solid(b: &Brep, count: usize, volume: f64, cx: &mut Cx<'_>) {
    close(valid(b, cx), volume);
    assert_eq!(b.faces().len(), count);
    assert!(
        b.edges()
            .all(|e| e.start().point().distance(e.end().point()) > b.resolution().zone().mm())
    );
}

fn side(b: &Brep, dir: Vec3) -> FaceId {
    b.faces()
        .find(|f| {
            f.uses()
                .all(|u| ((u.start().point() - Point3::ORIGIN).dot(dir) - 10.).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

#[test]
fn the_turn_and_draft_close_at_the_same_foot() {
    both(|b, lid, cx| {
        let east = side(b, Vec3::X);
        let neutral = Plane::new(Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap());
        // At 89.9 degrees the old and new normals still have dot
        // product 0.001745..., above the square-angle cutoff of 0.001.
        for degrees in [30_f64, 44.99, 45., 45.01, 60., 89.9] {
            let angle = degrees.to_radians();
            // The area below 10 - x tan(a) is a trapezoid up to 45
            // degrees and a triangle with base 10 cot(a) thereafter.
            let slope = fmath::tan(angle);
            let clipped = degrees >= 45.;
            let foot = (10. / slope).min(10.);
            let volume = if clipped {
                500. / slope
            } else {
                1000. - 500. * slope
            };
            let turned = move_faces(b, &[lid], turn(0., angle), cx).unwrap();
            let drafted = draft_faces(b, &[lid], &neutral, UnitVec3::X, angle, cx).unwrap();
            for done in [turned, drafted.kind()] {
                solid(&done.body, if clipped { 5 } else { 6 }, volume, cx);
                assert_eq!(done.changes.faces.kept(lid), [lid]);
                assert_eq!(done.changes.faces.kept(east).is_empty(), clipped);
                let mut warnings = done
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::FaceUsedUp { .. }));
                if clipped {
                    assert_eq!(done.body.edges().len(), 9);
                    assert_eq!(done.body.vertices().len(), 6);
                    assert_eq!(done.changes.faces.removed, [east]);
                    let warning = warnings.next().unwrap();
                    assert_eq!(warning.entity, Entity::Face(east));
                    let WarningKind::FaceUsedUp {
                        at, clear, others, ..
                    } = warning.kind
                    else {
                        unreachable!()
                    };
                    assert_eq!(others, 0);
                    let [x, y, z] = at.map(Mm::mm);
                    close(x, foot);
                    close(y, 5.);
                    close(z, 0.);
                    close(clear.unwrap().mm(), 10. - foot);
                }
                assert!(warnings.next().is_none());
                close(
                    done.body.vertices().map(|v| v.point().x).fold(0., f64::max),
                    foot,
                );
            }
        }
    });
}

#[test]
fn the_diagonal_cut_consumes_two_walls_and_an_empty_cut_is_refused() {
    both(|b, lid, cx| {
        // z = 10 - 2(x+y). The tetrahedron has intercepts 5, 5, 10.
        let diagonal = Motion::Rotate {
            point: Point3::new(0., 0., 10.),
            axis: (Vec3::Y - Vec3::X).normalized().unwrap(),
            angle: fmath::atan(2. * core::f64::consts::SQRT_2),
        };
        let done = move_faces(b, &[lid], diagonal, cx).unwrap();
        solid(&done.body, 4, 5. * 5. * 10. / 6., cx);
        let mut lost = [side(b, Vec3::X), side(b, Vec3::Y)];
        lost.sort();
        assert_eq!(done.changes.faces.removed, lost);
        assert!(
            done.report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FaceUsedUp { others: 1, .. }))
        );
        let again = move_faces(b, &[lid], diagonal, cx).unwrap();
        assert_eq!(
            scx_record::encode(&done.body).unwrap(),
            scx_record::encode(&again.body).unwrap()
        );
        // At x=0 even the highest point has z = 10 - 10 sqrt(3) < 0.
        assert!(
            matches!(move_faces(b, &[lid], turn(-10., 60_f64.to_radians()), cx),
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::NoSolid { faces }))) if faces == [lid])
        );
        let mut low = PlainCx::with_budget(1);
        assert!(
            matches!(move_faces(b, &[lid], diagonal, &mut low.cx(cx.doc)),
            Err(LocalError::Unsupported(LocalCause::Move(MoveUnsupported::ClipBudget { face }))) if face == lid)
        );
        assert_eq!(low.charged(), 2);
    });
}

#[test]
fn lowering_a_sloping_top_still_closes_by_shift_or_normal_offset() {
    both(|b, _, cx| {
        // Make the initial slope independently by taking the half
        // space below z = 10 - x/2, just as in the original example.
        let x = Vec3::new(1., 0., -0.5).normalized().unwrap().as_vec();
        let z = Vec3::new(0.5, 0., 1.).normalized().unwrap().as_vec();
        let o = Point3::new(0., -100., 10.) - x * 100. - z * 200.;
        let cutter = scx_make::block(&Frame::new(o, z, x).unwrap(), [mm(200.); 3], cx).unwrap();
        let slope = scx_boolean::boolean(b, &cutter.body, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let lid = slope
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                p.frame().z().as_vec().cross(z).length() < 1e-10
            })
            .unwrap()
            .id();
        // Width 10. The section area is 10h - 25 down to h=5,
        // then h², for h the height left at the hinge.
        for (down, volume, count) in [(4.99, 251., 6), (5., 250., 5), (6., 160., 5)] {
            let shift = Motion::Translate(-Vec3::Z * down);
            let moved = move_faces(&slope, &[lid], shift, cx).unwrap();
            let offset = offset_faces(
                &slope,
                &[(lid, mm(-down / 1.25_f64.sqrt()))],
                Join::Extend,
                cx,
            )
            .unwrap();
            for body in [&moved.body, &offset.body] {
                solid(body, count, volume, cx);
            }
        }
    });
}
