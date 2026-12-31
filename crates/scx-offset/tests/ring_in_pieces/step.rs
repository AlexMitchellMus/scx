// Written for solidcorex. Apache-2.0.
//! #3663: only the picked part of the tube changes radius. Measure the parts
//! left at 3 as well as the new walls and the whole solid.

use super::{
    Brep, Budget, FaceId, Frame, Join, Motion, PI, Plane, Point3, Scratch, Stop, Surface, Tool,
    Vec3, all, direct, mm, of_ring, offset_faces, ring, run, split, split_faces,
};
use scx_brep::{Document, Entity, FaceSide, op::PlainCx};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::fmath::{acos, cos};
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_offset::{OffsetError, OffsetFacesError, OffsetUnsupported, TopologyCause};

fn pick(body: &Brep, p: Point3) -> FaceId {
    let hit = scx_bodyq::closest_to_point(
        body,
        &all(body),
        &[],
        p,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(hit.distance.mm() < 1e-8);
    let Entity::Face(f) = hit.member else {
        panic!("no face at {p:?}")
    };
    f
}

fn both(b: &Brep, f: FaceId, d: f64, expected: f64, walls: impl Fn(&Brep)) {
    for direct in [false, true] {
        let made = run(|cx| {
            if direct {
                direct::move_faces(b, &[f], Motion::Offset(mm(d)), cx).map(|m| m.body)
            } else {
                offset_faces(b, &[(f, mm(d))], Join::Extend, cx).map(|m| m.body)
            }
        })
        .unwrap_or_else(|e| panic!("pick {f:?}, direct {direct}, by {d}: {e:?}"));
        let check = run(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
        assert!(check.is_clean(), "{check:?}");
        assert_eq!(made.regions().filter(|r| r.is_solid()).count(), 1);
        for edge in made.edges() {
            let mut fins = edge.fins();
            assert_eq!(fins.len(), 2);
            assert_eq!(
                fins.next().unwrap().sense,
                fins.next().unwrap().sense.reversed()
            );
        }
        for was in b.faces() {
            let now = made.face(was.id()).unwrap();
            let Surface::Torus(t) = now.surface() else {
                panic!("lost ring piece")
            };
            assert_eq!(t.minor().mm(), if was.id() == f { 3. + d } else { 3. });
            assert_eq!(t.major().mm(), 10.);
            assert_eq!(*t.frame(), Frame::WORLD);
            if was.id() == f {
                assert_eq!(was.uses().count(), now.uses().count());
                for (before, after) in was.uses().zip(now.uses()) {
                    assert_eq!(before.geom(), after.geom());
                    assert_eq!(before.sense(), after.sense());
                    let seam = before.edge().fins().all(|fin| fin.face == f);
                    assert_eq!(before.edge().id() == after.edge().id(), seam);
                }
            } else {
                assert_eq!(now.record(), was.record());
            }
        }
        let v = volume(
            &made,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - expected).abs() < 1e-5,
            "direct {direct}, by {d}: {v}, expected {expected}"
        );
        walls(&made);
    }
}

/// Each annulus runs outwards from the patch that grew, or into the patch that shrank.
fn flat(b: &Brep, d: f64, count: usize, mut expected: [(Vec3, f64); 2]) {
    assert_eq!(b.faces().len(), count);
    let mut matched = 0;
    for face in b.faces() {
        let Surface::Plane(plane) = face.surface() else {
            continue;
        };
        assert_eq!(face.loops().len(), 2);
        assert!(face.shell(FaceSide::Back).region().is_solid());
        let n = *plane.frame().z() * d.signum();
        let area = face_area(
            face,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let (_, want) = expected
            .iter_mut()
            .find(|(axis, a)| n.dot(*axis) > 1. - 1e-10 && (area - *a).abs() < 1e-8)
            .unwrap_or_else(|| panic!("unexpected annulus: {n:?}, area {area}"));
        *want = -1.;
        matched += 1;
    }
    assert_eq!(matched, 2);
}

#[test]
fn across_the_axis_and_up_to_either_side_of_the_seam() {
    let b = split(&ring(), Vec3::X);
    assert_eq!(b.faces().len(), 3);
    for (p, share, ends) in [
        (Point3::new(-10., 0., 3.), 0.5, [Vec3::X, Vec3::X]),
        (Point3::new(6., 8., 3.), 0.25, [-Vec3::X, -Vec3::Y]),
        (Point3::new(6., -8., 3.), 0.25, [-Vec3::X, Vec3::Y]),
    ] {
        for d in [0.5, -0.5] {
            let r = 3. + d;
            let area = PI * f64::abs(r * r - 9.);
            let want = (1. - share) * of_ring(3.) + share * of_ring(r);
            both(&b, pick(&b, p), d, want, |made| {
                flat(made, d, 5, ends.map(|n| (n, area)));
            });
        }
    }
}

#[test]
fn a_meridian_cut_on_the_seam_and_at_an_angle_to_it() {
    let ring = ring();
    for (n, count) in [(Vec3::Y, 4), (Vec3::new(0.8, 0.6, 0.), 5)] {
        let b = split(&ring, n);
        let f = pick(&b, Point3::ORIGIN - n * 10. + Vec3::Z * 3.);
        let want = 0.5 * (of_ring(3.) + of_ring(3.5));
        both(&b, f, 0.5, want, |made| {
            flat(made, 0.5, count, [(n, PI * (3.5 * 3.5 - 9.)); 2]);
        });
    }
}

#[test]
fn round_the_ring_both_equators_change() {
    let b = split(&ring(), Vec3::Z);
    for d in [0.5, -0.5] {
        let want = 0.5 * (of_ring(3.) + of_ring(3. + d));
        for side in [1., -1.] {
            let f = pick(&b, Point3::new(-10., 0., 3. * side));
            let ends = [13., 7.].map(|r| {
                let s = if r > 10. { r + d } else { r - d };
                (-Vec3::Z * side, PI * (s * s - r * r).abs())
            });
            both(&b, f, d, want, |made| flat(made, d, 4, ends));
        }
    }
}

/// In tube coordinates (u, v, r) the volume element is r (10 + r cos v).
/// The step follows the normal from x = 2 at the *original* r = 3, so at
/// each v the moving piece spans 2π - 2 acos(2 / (10 + 3 cos v)) at every
/// radius. Integrate over r exactly and use the periodic midpoint rule in v.
fn beside(r: f64, n: u32) -> f64 {
    let h = 2. * PI / f64::from(n);
    let change: f64 = (0..n)
        .map(|i| {
            let c = cos(h * (f64::from(i) + 0.5));
            let span = 2. * (PI - acos(2. / (10. + 3. * c)));
            span * (5. * (r * r - 9.) + c * (r * r * r - 27.) / 3.)
        })
        .sum();
    of_ring(3.) + h * change
}

#[test]
fn beside_the_axis_the_steps_follow_the_normals() {
    let ring = ring();
    let cut = Surface::Plane(Plane::new(
        Frame::new(Point3::new(2., 0., 0.), Vec3::X, Vec3::Y).unwrap(),
    ));
    let b = run(|cx| split_faces(&ring, &all(&ring), &[Tool::Surface(&cut)], cx))
        .unwrap()
        .body;
    let f = pick(&b, Point3::new(-10., 0., 3.));
    for d in [0.5, -0.5] {
        let expected = beside(3. + d, 512);
        assert!((expected - beside(3. + d, 256)).abs() < 1e-9);
        both(&b, f, d, expected, |made| {
            let mut count = 0;
            for wall in made.faces().filter(|w| b.face(w.id()).is_none()) {
                let Surface::Nurbs(net) = wall.surface() else {
                    panic!("a flat step misses the moved rim")
                };
                assert_eq!(net.points().ncols(), 2);
                // Follow a ruling from x = 2. At either end its distance from
                // the same point on the middle circle is the tube radius.
                let uv = net.domain().mid();
                let normal = wall.surface().normal(uv, [Approach::Above; 2]).unwrap();
                assert!(normal.x * d > 0.);
                let at = |v| wall.surface().point(Point2::new(uv.x, v));
                let (mut a, mut b) = (at(0.), at(1.));
                let middle = |p: Point3| {
                    let radial = Vec3::new(p.x, p.y, 0.);
                    Point3::ORIGIN + radial * (10. / radial.length())
                };
                if (b.distance(middle(b)) - 3.).abs() < (a.distance(middle(a)) - 3.).abs() {
                    std::mem::swap(&mut a, &mut b);
                }
                let c = middle(a);
                let tol = made.resolution().xsect().mm();
                assert!((a.x - 2.).abs() <= tol);
                assert!((a.distance(c) - 3.).abs() <= tol);
                assert!(b.distance(a + (a - c) * (d / 3.)) <= tol);
                count += 1;
            }
            assert!(count >= 2);
        });
    }
}

#[test]
fn a_step_respects_stop_and_work_limit() {
    let b = split(&ring(), Vec3::X);
    let f = pick(&b, Point3::new(-10., 0., 3.));
    let doc = Document::default();
    for stop in [false, true] {
        for direct in [false, true] {
            let mut plain = PlainCx::with_budget(0);
            let cx = &mut plain.cx(&doc);
            if stop {
                cx.stop.set();
            }
            let err = if direct {
                direct::move_faces(&b, &[f], Motion::Offset(mm(0.5)), cx).unwrap_err()
            } else {
                offset_faces(&b, &[(f, mm(0.5))], Join::Extend, cx).unwrap_err()
            };
            assert!(matches!(
                (stop, err),
                (true, OffsetError::Stopped) | (false, OffsetError::Exhausted)
            ));
        }
    }
}

#[test]
fn no_fillet_diagnosis_when_the_selected_tube_collapses() {
    let b = split(&ring(), Vec3::X);
    let f = pick(&b, Point3::new(-10., 0., 3.));
    let err = run(|cx| direct::move_faces(&b, &[f], Motion::Offset(mm(-3.)), cx)).unwrap_err();
    assert!(matches!(err, OffsetError::Faces(OffsetFacesError::Face { face, .. }) if face == f));
    // At the horn limit the hole closes. A regular annulus is impossible.
    let err = run(|cx| direct::move_faces(&b, &[f], Motion::Offset(mm(7.)), cx)).unwrap_err();
    assert!(matches!(
        err,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::RingStep { face }),
            ..
        }) if face == f
    ));
    assert!(err.to_string().contains("cut on the torus"));
}
