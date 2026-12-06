// Written for solidcorex. Apache-2.0.
//! brep-bench's `singular/sectors-sharing-an-apex` (and ten times larger): the common of two
//! spherical sectors of radius `r` and half-angle 45 degrees with one apex, the second turned
//! 60 degrees about `y`. Their cones meet along two generators through the apex, which the
//! general intersector left as an undecided region there (Miller-Goldman has no sphere at an
//! apex); `scx_ssi`'s closed form for cones sharing an apex now gives them.
//!
//! Truth: the common is the cone over the lens where the two caps of angular radius
//! `a = 45` deg, centres `theta = 60` deg apart, overlap on the unit sphere, so its volume is
//! `r^3 / 3` times the lens's area. By Gauss-Bonnet the lens is `2 psi - 4 phi cos a`, with
//! `cos phi = cot a tan(theta / 2)` the half-angle of each arc about its cap's centre and
//! `psi = pi - chi`, `cos chi = (cos theta - cos^2 a) / sin^2 a`, the angle at each corner.
//! brep-bench gives 146.51640605521118 for `r = 10`.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, sphere};

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e}"))
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{which:?}: contract {e:?}"));
    body
}

/// The sector of radius `r` and half-angle 45 degrees about `z`, apex at the origin: the
/// ball's common with the cone from that apex (past the ball, so its cap stays clear).
fn sector(r: f64, z: Vec3, doc: Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, z, z.cross(Vec3::Y)).unwrap();
    let ball = sphere(&frame, Length::from_mm(r), &doc).unwrap().body;
    let h = Length::from_mm(1.2 * r);
    let tip = cone(&frame, [Length::from_mm(0.0), h], h, &doc)
        .unwrap()
        .body;
    op(&ball, &tip, BooleanOp::Intersect, doc)
}

/// The lens of two caps of angular radius `a`, centres `theta` apart, on the unit sphere.
fn lens(a: f64, theta: f64) -> f64 {
    let (sa, ca) = fmath::sin_cos(a);
    let phi = fmath::acos(fmath::tan(theta / 2.0) / fmath::tan(a));
    let chi = fmath::acos((fmath::cos(theta) - ca * ca) / (sa * sa));
    2.0 * (PI - chi) - 4.0 * phi * ca
}

#[test]
fn sectors_sharing_an_apex_meet_in_the_cone_over_their_lens() {
    let doc = Document::default();
    let (a, theta) = (PI / 4.0, PI / 3.0);
    let (st, ct) = fmath::sin_cos(theta);
    let turned = Vec3::new(st, 0.0, ct);
    for r in [10.0f64, 100.0] {
        let want = r * r * r / 3.0 * lens(a, theta);
        if r == 10.0 {
            assert!((want - 146.516_406_055_211_18).abs() <= 1e-9, "{want}");
        }
        let (x, y) = (sector(r, Vec3::Z, doc), sector(r, turned, doc));
        for (p, q) in [(&x, &y), (&y, &x)] {
            let common = op(p, q, BooleanOp::Intersect, doc);
            let got = volume(&common);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "r {r}: volume {got}, want {want}"
            );
        }
    }
}
