// Written for solidcorex. Apache-2.0.
//! Two 20 mm cubes about one centre, the second turned so that its edges cross the first's at ten
//! places, then turned a little further, so that four of the crossings miss (PF7581). On nets a
//! short piece of a section past the edge of a turned face was read as on that edge, for a net has
//! no place past its edge, and the join was refused (`UndecidedSpan`); on planes it was built.
//!
//! By hand, the common part of the cubes at the exact turn is `8000 sqrt 2 - 16000/3`, so the join is
//! `64000/3 - 8000 sqrt 2 = 10019.624834349`. The turn is symmetric about it: the volume changes by the
//! square of the further turn, under 1e-8 here. solidcore 97225bb2a3 gives the same volumes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn cube(corner: Point3, z: Vec3, x: Vec3) -> Brep {
    block(
        &Frame::new(corner, z, x).unwrap(),
        [20.0; 3].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cube at the origin's corner, and the one turned by two turns of 45 degrees and `off` degrees more
/// about the same axis, `(-1/2, k, k)` with `k = 1/2 + 1/sqrt 2`.
fn cubes(off: f64) -> [Brep; 2] {
    let r = 0.5_f64.sqrt();
    let k = *Vec3::new(-0.5, 0.5 + r, 0.5 + r).normalized().unwrap();
    let (sn, cs) = fmath::sin_cos(off.to_radians());
    let turn = |v: Vec3| v * cs + k.cross(v) * sn + k * (k.dot(v) * (1.0 - cs));
    let corner = turn(Vec3::new(-10.0 * (1.0 - r), -10.0 * (1.0 + r), 0.0));
    [
        cube(Point3::ORIGIN, Vec3::Z, Vec3::X),
        cube(
            Point3::new(10.0, 10.0, 10.0) + corner,
            turn(Vec3::new(0.5, 0.5, r)),
            turn(Vec3::new(0.5, 0.5, -r)),
        ),
    ]
}

/// The join's volume and its counts of faces, edges and vertices, clean by the Full check.
fn join(a: &Brep, b: &Brep, proofs: Proofs, tag: &str) -> (f64, [usize; 3]) {
    let (doc, settings, stop) = (
        Document::default(),
        Settings::new().with_proofs(proofs),
        Stop::new(),
    );
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{tag}: {e}"))
        .body;
    let v = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{tag}: {:?}", report.list);
    (
        v,
        [
            body.faces().count(),
            body.edges().count(),
            body.vertices().count(),
        ],
    )
}

/// `off` in degrees, the crossings missing by 0.0802 mm for each. Refused on nets were 1.0299e-4 (a
/// miss of 8.26e-6), 1.1e-4 (either way) and 1.1496e-4. At 6e-5 (4.8e-6) each near crossing is one vertex and at 2e-4
/// (1.6e-5) two, on nets as on planes.
#[test]
fn cubes_on_nets_whose_edges_nearly_cross_are_joined_as_on_planes() {
    let want = 64000.0 / 3.0 - 8000.0 * 2.0_f64.sqrt();
    for (off, counts) in [
        (-6e-5, Some([40, 64, 26])),
        (-1.029_925_187e-4, None),
        (-1.1e-4, None),
        (1.1e-4, None),
        (-1.149_625_935e-4, None),
        (-2e-4, Some([32, 60, 30])),
    ] {
        let [a, b] = cubes(off);
        let [na, nb] = [&a, &b].map(|x| scx_bodyq::nurbs_twin(x, &[]).unwrap().body);
        let (_, planes) = join(&a, &b, Proofs::Prove, &format!("planes {off}"));
        if let Some(counts) = counts {
            assert_eq!(planes, counts, "{off}");
        }
        for (kind, a, b) in [("first", &na, &b), ("second", &a, &nb), ("both", &na, &nb)] {
            for (order, x, y) in [("", a, b), (" swapped", b, a)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let tag = format!("{kind}{order} {off} {proofs:?}");
                    let (v, n) = join(x, y, proofs, &tag);
                    assert!((v - want).abs() < 2e-8, "{tag}: {v}");
                    assert_eq!(n, planes, "{tag}");
                }
            }
        }
    }
}
