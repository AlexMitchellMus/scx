// Written for solidcorex. Apache-2.0.
//! PT400: `pick` (the ray) through bodies whose every face is written as a NURBS surface
//! (the exact rational image of the analytic face) gives the closed-form depths the analytic
//! bodies do: crossings, grazing dips within the aperture, shallow chords near a tangent
//! (upstream #23181, #22030), shallow and tangent sphere rays (tangent, inset and just outside), and edges and corners
//! where several faces meet at one depth (#22030).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

#[path = "common/mod.rs"]
mod common;

use scx_bodyq::{BodyqError, BodyqUnsupported, RayPicked, pick};
use scx_brep::{Brep, Entity, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// The NURBS image is exact within the rounding of its control data.
const EPS: f64 = 1e-7;

fn body(name: &str) -> Brep {
    common::primitives()
        .into_iter()
        .find(|(n, ..)| n == name)
        .unwrap()
        .1
}

/// The analytic body and its NURBS twin.
fn both(name: &str) -> [(&'static str, Brep); 2] {
    let b = body(name);
    let t = common::nurbs_twin(&b);
    [("analytic", b), ("nurbs", t)]
}

fn faces(b: &Brep, o: [f64; 3], d: [f64; 3], aperture: f64) -> Vec<RayPicked> {
    pick(
        b,
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(d[0], d[1], d[2]),
        EntityKind::Face,
        Length::from_mm(aperture),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{o:?} {d:?} {aperture}: {e}"))
}

fn depths(h: &[RayPicked]) -> Vec<f64> {
    h.iter().map(|h| h.depth).collect()
}

fn close(what: &str, got: &[f64], want: &[f64], eps: f64) {
    assert_eq!(got.len(), want.len(), "{what}: {got:?} vs {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < eps, "{what}: {got:?} vs {want:?}");
    }
}

#[test]
fn crossings_through_nurbs_bodies_are_the_closed_forms() {
    for (kind, b) in both("cylinder world") {
        let s = (1.44f64 - 0.09).sqrt();
        let h = faces(&b, [-5.0, 0.3, 1.0], [1.0, 0.0, 0.0], 0.0);
        close(kind, &depths(&h), &[5.0 - s, 5.0 + s], EPS);
        let h = faces(&b, [0.0, 0.0, -2.0], [0.0, 0.0, 1.0], 0.0);
        close(kind, &depths(&h), &[2.0, 4.5], EPS);
    }
    for (kind, b) in both("sphere world") {
        let s = (1.69f64 - 0.25 - 0.04).sqrt();
        let h = faces(&b, [-5.0, 0.5, 0.2], [1.0, 0.0, 0.0], 0.0);
        close(kind, &depths(&h), &[5.0 - s, 5.0 + s], EPS);
        let u = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap().as_vec();
        let h = faces(
            &b,
            [-5.0 * u.x, -5.0 * u.y, -5.0 * u.z],
            [1.0, 2.0, 2.0],
            0.0,
        );
        close(kind, &depths(&h), &[3.7, 6.3], EPS);
    }
    for (kind, b) in both("torus world") {
        let h = faces(&b, [-5.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.0);
        close(kind, &depths(&h), &[2.4, 3.6, 6.4, 7.6], EPS);
        let w = (0.36f64 - 0.09).sqrt();
        let h = faces(&b, [-5.0, 0.0, 0.3], [1.0, 0.0, 0.0], 0.0);
        close(
            kind,
            &depths(&h),
            &[3.0 - w, 3.0 + w, 7.0 - w, 7.0 + w],
            EPS,
        );
        assert!(faces(&b, [0.0, 0.0, -5.0], [0.0, 0.0, 1.0], 0.0).is_empty());
    }
}

#[test]
fn turned_and_far_nurbs_bodies_answer_as_the_analytic_ones() {
    for name in [
        "cylinder turned",
        "sphere turned",
        "torus turned",
        "block turned",
        "cylinder far",
        "sphere far",
    ] {
        let [(_, a), (_, t)] = both(name);
        let c = a.bounding_box().unwrap().mid();
        for d in [[1.0, 0.1, 0.05], [0.2, -1.0, 0.3], [-0.4, 0.35, 1.0]] {
            let v = Vec3::new(d[0], d[1], d[2]);
            let o = [c.x - 6.0 * d[0], c.y - 6.0 * d[1], c.z - 6.0 * d[2]];
            let x = faces(&a, o, d, 0.0);
            let y = faces(&t, o, d, 0.0);
            // Far from the origin the depths carry its rounding.
            let eps = if name.ends_with("far") { 1e-5 } else { EPS };
            close(name, &depths(&y), &depths(&x), eps * v.length().max(1.0));
            for (x, y) in x.iter().zip(&y) {
                assert_eq!(x.entity, y.entity, "{name}");
            }
        }
    }
}

#[test]
fn grazing_rays_dip_to_nurbs_faces_at_the_closed_form_distance() {
    for (kind, b) in both("cylinder world") {
        let miss = [-5.0, 1.25, 1.0];
        assert!(faces(&b, miss, [1.0, 0.0, 0.0], 0.04).is_empty(), "{kind}");
        let h = faces(&b, miss, [1.0, 0.0, 0.0], 0.06);
        assert_eq!(h.len(), 1, "{kind}: {h:?}");
        assert!((h[0].depth - 5.0).abs() < 1e-6, "{kind}: {h:?}");
        assert!((h[0].distance - 0.05).abs() < 1e-9, "{kind}: {h:?}");
        assert!(
            (h[0].at.y - 1.2).abs() < 1e-9 && h[0].at.x.abs() < 1e-6,
            "{kind}"
        );
    }
    for (kind, b) in both("sphere world") {
        assert!(faces(&b, [-5.0, 1.35, 0.0], [1.0, 0.0, 0.0], 0.04).is_empty());
        let h = faces(&b, [-5.0, 1.35, 0.0], [1.0, 0.0, 0.0], 0.06);
        assert_eq!(h.len(), 1, "{kind}: {h:?}");
        assert!((h[0].depth - 5.0).abs() < 1e-6, "{kind}: {h:?}");
        assert!((h[0].distance - 0.05).abs() < 1e-9, "{kind}: {h:?}");
    }
    // A torus: along x at y = 0.3, z = 0.65 passes 0.05 over the tube's top where the ring's
    // radius is 2, at x = -/+ sqrt(4 - 0.09); along x at y = 0 over it at x = -/+ 2. The NURBS
    // torus's tube top is a knot line of its patches (and y = 0 their seam): there the search
    // at the band's width may not prove its boxes, and the answer is the analytic one or the
    // typed refusal naming the face, never a guess (88, PT400 as built: open).
    let x = (4.0f64 - 0.09).sqrt();
    let [(_, a), (_, t)] = both("torus world");
    for (y, want) in [(0.3, [5.0 - x, 5.0 + x]), (0.0, [3.0, 7.0])] {
        let o = [-5.0, y, 0.65];
        assert!(faces(&a, o, [1.0, 0.0, 0.0], 0.04).is_empty());
        let h = faces(&a, o, [1.0, 0.0, 0.0], 0.06);
        close("analytic", &depths(&h), &want, 1e-6);
        assert!(h.iter().all(|h| (h.distance - 0.05).abs() < 1e-8), "{h:?}");
        assert!(faces(&t, o, [1.0, 0.0, 0.0], 0.04).is_empty());
        match pick(
            &t,
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(1.0, 0.0, 0.0),
            EntityKind::Face,
            Length::from_mm(0.06),
            &mut Budget::unlimited(),
            &Stop::new(),
        ) {
            Ok(h) => close("nurbs", &depths(&h), &want, 1e-6),
            Err(e) => assert!(
                matches!(
                    e,
                    BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
                        at: Entity::Face(_)
                    })
                ),
                "{e}"
            ),
        }
    }
}

/// #23181, #22030: a ray across the cylinder's side at `1.2 - e` from the axis meets it at
/// the closed-form chord, first at the first crossing, however shallow.
#[test]
fn shallow_chords_across_a_nurbs_cylinder_are_the_closed_forms() {
    for (kind, b) in both("cylinder world") {
        for e in [2e-3, 1e-3, 5e-4, 1e-4] {
            for z in [0.3, 1.25] {
                let h = faces(&b, [-5.0, 1.2 - e, z], [1.0, 0.0, 0.0], 0.0);
                let s = (e * (2.4 - e)).sqrt();
                close(
                    &format!("{kind} {e}"),
                    &depths(&h),
                    &[5.0 - s, 5.0 + s],
                    EPS,
                );
                assert_eq!(h[0].entity, h[1].entity);
                assert!(h.iter().all(|h| h.distance == 0.0), "{kind} {e}: {h:?}");
            }
        }
    }
}

/// Shallow and tangent sphere rays: a ray tangent to the sphere meets it at the tangent point; one inset by `i` meets it
/// twice, at `5 -/+ sqrt(i (2 r - i))`; one just outside is picked only within its aperture.
/// Within the resolution (1e-5) of the tangent the NURBS search reports the touch as one
/// tangent contact, placed within the chord `sqrt(2 r 1e-5)` of the tangent point.
#[test]
fn tangent_and_inset_rays_on_a_nurbs_sphere_are_the_closed_forms() {
    let slack = (2.6f64 * 1e-5).sqrt();
    for (kind, b) in both("sphere world") {
        for o in [
            [-5.0, 1.3, 0.0],
            [-5.0, 1.29999, 0.0],
            [1.300005, 0.0, -5.0],
        ] {
            let d = if o[0] < 0.0 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 0.0, 1.0]
            };
            let h = faces(&b, o, d, 0.0);
            assert!(!h.is_empty(), "{kind} {o:?}: the tangent ray");
            assert!(
                h.iter()
                    .all(|h| (h.depth - 5.0).abs() <= slack && h.distance < 1e-9),
                "{kind} {o:?}: {h:?}"
            );
        }
        for i in [1e-4, 1e-3] {
            let h = faces(&b, [-5.0, 1.3 - i, 0.0], [1.0, 0.0, 0.0], 0.0);
            let s = (i * (2.6 - i)).sqrt();
            close(
                &format!("{kind} {i}"),
                &depths(&h),
                &[5.0 - s, 5.0 + s],
                EPS,
            );
        }
        // Down z 1e-4 outside the equator: nothing at aperture 0, a dip within 2e-4.
        assert!(
            faces(&b, [1.3001, 0.0, -5.0], [0.0, 0.0, 1.0], 0.0).is_empty(),
            "{kind}"
        );
        let h = faces(&b, [1.3001, 0.0, -5.0], [0.0, 0.0, 1.0], 2e-4);
        assert_eq!(h.len(), 1, "{kind}: {h:?}");
        assert!((h[0].depth - 5.0).abs() < 1e-5, "{kind}: {h:?}");
        assert!((h[0].distance - 1e-4).abs() < 1e-9, "{kind}: {h:?}");
    }
}

/// #22030: a ray up the block's corner edge meets the bottom and the two side faces at the
/// bottom's depth, on the NURBS twin as on the analytic block.
#[test]
fn a_ray_up_a_nurbs_corner_meets_every_face_there() {
    let [(_, a), (_, t)] = both("block world");
    for o in [[0.0, 0.0, -3.0], [0.0, 0.7, -3.0], [1.0, 0.0, -3.0]] {
        let x = faces(&a, o, [0.0, 0.0, 1.0], 0.0);
        let y = faces(&t, o, [0.0, 0.0, 1.0], 0.0);
        // The same faces, each at the same depth within the resolution: a face lying along
        // the ray starts where the search's overlap run does, within the zone of the edge.
        let keyed = |h: &[RayPicked]| -> Vec<(Entity, f64)> {
            let mut k: Vec<(Entity, f64)> = h.iter().map(|h| (h.entity, h.depth)).collect();
            k.sort_by_key(|k| k.0);
            k
        };
        let (kx, ky) = (keyed(&x), keyed(&y));
        assert_eq!(kx.len(), ky.len(), "{o:?}: {x:?} vs {y:?}");
        for (a, b) in kx.iter().zip(&ky) {
            assert!(
                a.0 == b.0 && (a.1 - b.1).abs() < 1e-5,
                "{o:?}: {x:?} vs {y:?}"
            );
        }
        assert!(x.iter().filter(|h| (h.depth - 3.0).abs() < EPS).count() >= 2);
    }
}
