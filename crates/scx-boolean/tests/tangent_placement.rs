// Written for solidcorex. Apache-2.0.
//! #652. Move the operands before the Boolean. A point of tangency must still admit a
//! closed solid, a proved shell sign, a decided face check and a display mesh.

#![allow(clippy::unwrap_used, clippy::panic)]
// The independent volume formula and the 37 degree input seam.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Contacts, Finding, Scope, check, contract};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::{cylinder, sphere};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn place(distance: f64, turned: bool) -> Affine {
    let origin = Point3::new(distance, -0.7 * distance, 0.3 * distance);
    if !turned {
        return Affine::from_axes(X, Y, Z, origin);
    }
    Affine::from_axes(
        Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0),
        Vec3::new(-0.6, 0.8 * 12.0 / 13.0, 0.8 * 5.0 / 13.0),
        Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0),
        origin,
    )
}

fn moved(b: Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = b.into_draft();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

fn verify(pair: [Brep; 2], op: BooleanOp, touch: Point3, expected: f64, modes: &[Proofs]) {
    let [a, b] = pair;
    let doc = Document::default();
    let stop = Stop::new();
    for &proofs in modes {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&a, &b, op, &mut cx).unwrap().body;
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
        for edge in body.edges() {
            if matches!(edge.shape(), EdgeShape::Curve { .. }) {
                assert_eq!(edge.fins().len(), 2);
            }
        }
        let acc = RelAccuracy::new(1e-9).unwrap();
        let mut budget = Budget::unlimited();
        let volume = scx_mass::volume(&body, acc, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value;
        assert!(
            (volume - expected).abs() <= 1e-6,
            "{proofs:?} at {touch:?}: {volume} vs {expected}"
        );
        // Read both results afresh under Prove, including a build made under Sample.
        let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(
            found.undecided.is_empty(),
            "{proofs:?} at {touch:?}: {:?}, node record {:?}",
            found.undecided,
            body.vertices()
                .find(|v| v.point().distance(touch) <= body.resolution().zone().mm())
                .map(|v| (v.id(), v.accuracy().map(|r| r.acc.length().mm())))
        );
        for finding in found.list {
            let Finding::VertexNotManifold { vertex, pieces: 2 } = finding else {
                panic!("{proofs:?} at {touch:?}: {finding:?}");
            };
            assert!(
                body.vertex(vertex).unwrap().point().distance(touch)
                    <= body.resolution().zone().mm()
            );
        }
        contract(&body, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap_or_else(|e| {
            let bounds = scx_mass::enclose_volume(&body, expected / 2.0, &mut budget, &stop);
            panic!("{proofs:?} at {touch:?}: {e:?}, enclosure {bounds:?}");
        });
        let chord = (body.span() * 2e-4).max(2e-5);
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let mesh = tessellate(&body, &spec, &mut budget, &stop).unwrap_or_else(|e| {
            let bounds = scx_mass::enclose_volume(&body, expected / 2.0, &mut budget, &stop);
            panic!("{proofs:?} at {touch:?}: {e:?}, enclosure {bounds:?}");
        });
        let o = *mesh.positions.first().unwrap();
        let drawn: f64 = mesh
            .triangles
            .iter()
            .map(|t| {
                let [p, q, r] = t.map(|i| *mesh.positions.get(i as usize).unwrap() - o);
                p.dot(q.cross(r)) / 6.0
            })
            .sum();
        let area = scx_mass::area(&body, acc, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value;
        assert!(
            (drawn - volume).abs() <= area * chord + 1e-6,
            "{drawn} vs {volume}"
        );
    }
}

const BOTH: &[Proofs] = &[Proofs::Sample, Proofs::Prove];

fn drum(distance: f64, turned: bool, seam: Vec3, modes: &[Proofs]) {
    let doc = Document::default();
    let by = place(distance, turned);
    let rod = |p, z, x, r| {
        let frame = Frame::new(p, z, x).unwrap();
        cylinder(&frame, Length::from_mm(r), Length::from_mm(40.0), &doc)
            .unwrap()
            .body
    };
    let a = rod(Point3::new(0.0, 0.0, -20.0), Z, X, 15.0);
    let b = rod(Point3::new(-20.0, 10.0, 0.0), X, seam, 5.0);
    // The removed rectangles have area 4 (15-y) sqrt((y+15)(y-5)).
    // Integrate with u = y+5 from 10 to 20.
    let removed = 400.0 * 300.0_f64.sqrt() - 4000.0 * 2.0_f64.acosh();
    verify(
        [a, b].map(|b| moved(b, &by)),
        BooleanOp::Subtract,
        by.apply(Point3::new(0.0, 15.0, 0.0)),
        9000.0 * PI - removed,
        modes,
    );
}

#[test]
fn tangent_bore() {
    for d in [1e3, 1e4] {
        drum(d, false, Y, BOTH);
    }
}

#[test]
fn distant_bore() {
    for d in [1e5, 1e6] {
        drum(d, false, Y, BOTH);
    }
}

// Keep the two marches independent in CI. A failure under Sample must not
// prevent the same placement from being built and checked under Prove.
fn turned(modes: &[Proofs]) {
    for d in [1e3, 1e4, 1e5] {
        drum(d, true, Y, modes);
    }
}

fn off_seam(modes: &[Proofs]) {
    let (sin, cos) = 37.0_f64.to_radians().sin_cos();
    for seam in [Vec3::new(0.0, cos, sin), Z, -Y] {
        drum(1e5, true, seam, modes);
    }
}

#[test]
fn turned_tangent_bore() {
    turned(&[Proofs::Sample]);
}

#[test]
fn turned_tangent_bore_proved() {
    turned(&[Proofs::Prove]);
}

#[test]
fn most_distant_turned_bore() {
    drum(1e6, true, Y, &[Proofs::Sample]);
}

#[test]
fn most_distant_turned_bore_proved() {
    drum(1e6, true, Y, &[Proofs::Prove]);
}

#[test]
fn turned_bore_with_the_seam_off_the_node() {
    off_seam(&[Proofs::Sample]);
}

#[test]
fn turned_bore_with_the_seam_off_the_node_proved() {
    off_seam(&[Proofs::Prove]);
}

#[test]
fn viviani() {
    let doc = Document::default();
    let at = |x, z| Frame::new(Point3::new(x, 0.0, z), Z, X).unwrap();
    let ball = sphere(&at(0.0, 0.0), Length::from_mm(10.0), &doc)
        .unwrap()
        .body;
    let rod = cylinder(
        &at(5.0, -15.0),
        Length::from_mm(5.0),
        Length::from_mm(30.0),
        &doc,
    )
    .unwrap()
    .body;
    // In polar coordinates the common solid extends to radius 10 cos(theta)
    // for -pi/2 <= theta <= pi/2, between the two hemispheres.
    let expected = 2000.0 / 3.0 * (PI - 4.0 / 3.0);
    for d in [1e3, 1e4, 1e5, 1e6] {
        let by = place(d, false);
        verify(
            [ball.clone(), rod.clone()].map(|b| moved(b, &by)),
            BooleanOp::Intersect,
            by.apply(Point3::new(10.0, 0.0, 0.0)),
            expected,
            BOTH,
        );
    }
}
