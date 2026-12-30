// Written for solidcorex. Apache-2.0.
//! A ring torus halved by a plane through its centre, tilted to within 2e-5 of the bitangent plane
//! whose section is two Villarceau circles (issue #774). At 51 m across, the rounding of a place
//! some of its sizes out reached the proof of the section: the cut took ten times the work it takes
//! at the origin, or was refused. The torus is its own image through its centre, so either side
//! of the plane is half of it, `pi^2 R r^2`, whatever the tilt.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The torus of major radius `20 k` about z at `c`, its minor radius `g` short of touching the
/// plane of normal `(sin, 0, cos)`, less the side that normal points to: how many faces it has and
/// the work it took.
fn halved(k: f64, [sin, cos]: [f64; 2], g: f64, c: Point3) -> (usize, u64) {
    let what = format!("{k} {sin} {g} {c:?}");
    let doc = Document::default();
    let up = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
    let (big, small) = (20.0 * k, 20.0 * k * sin - g);
    let ring = made::torus(&up, mm(big), mm(small), &doc).unwrap().body;
    let along = Frame::new(c, Vec3::new(sin, 0.0, cos), Vec3::new(cos, 0.0, -sin)).unwrap();
    let post = made::cylinder(&along, mm(40.0 * k), mm(40.0 * k), &doc);
    let post = post.unwrap().body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&ring, &post, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let volume = scx_mass::volume(
        &done.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    );
    let (volume, want) = (volume.unwrap().value, PI * PI * big * small * small);
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "{what}: {volume} for {want}"
    );
    (done.body.faces().count(), done.report.work)
}

/// Far out the cut gives the faces it gives at the origin, for the same work.
#[test]
fn a_large_torus_cut_beside_its_bitangent_plane_takes_no_more_work_far_out() {
    for tilt in [[0.28, 0.96], [0.6, 0.8]] {
        for (g, faces) in [(-2e-5, 2), (0.0, 3), (2e-5, 3)] {
            let (here, work) = halved(1000.0, tilt, g, Point3::new(0.0, 0.0, 0.0));
            assert_eq!(here, faces, "{tilt:?} {g}");
            for c in [[1e5, -2e5, 5e4], [2e6, 0.0, 0.0]] {
                let (far, spent) = halved(1000.0, tilt, g, Point3::from(c));
                println!("{tilt:?} {g} {c:?}: {work} at the origin, {spent} there");
                assert_eq!(far, faces, "{tilt:?} {g} {c:?}");
                assert!(
                    spent <= work + work / 4,
                    "{tilt:?} {g} {c:?}: {spent} against {work} at the origin"
                );
            }
        }
    }
}
