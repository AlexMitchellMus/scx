// Written for solidcorex. Apache-2.0.
//! #1103. A pin chamfered to a point, its tip one millimetre inside a post.
//! Volumes from the independent integration in the report. The two percentages
//! near either end distinguish a missed change from an all-rim construction.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::TAU;

use scx_blend::{MadeBlend, blend};
use scx_brep::op::Settings;
use scx_brep::{Brep, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::cert::Proofs;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::sc::b5::{
    block, chain, chamfer_ask, close_abs, edge_at, frame, mm, p3, round_ask, union, vol, with_cx,
    with_settings,
};

fn pin(seam: Vec3) -> Brep {
    let at = frame(p3(9.0, 0.0, 25.0), Vec3::X, seam);
    let rod = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(20.0), cx))
        .unwrap()
        .body;
    let end = edge_at(&rod, p3(9.0, 5.0, 25.0));
    with_cx(|cx| blend(&rod, &[chamfer_ask(vec![end], 5.0)], cx))
        .unwrap()
        .done
        .body
}

fn joined(post: Vec3, tip: Vec3) -> Brep {
    let at = frame(p3(0.0, 0.0, 0.0), Vec3::Z, post);
    let wall = with_cx(|cx| scx_make::cylinder(&at, mm(10.0), mm(50.0), cx))
        .unwrap()
        .body;
    union(&wall, &pin(tip))
}

fn check(body: &Brep, proofs: Proofs, r: f64, volume: f64, share: f64) {
    let settings = Settings::new().with_proofs(proofs);
    let what = format!("r {r}, {proofs:?}");
    let ask = round_ask(chain(body, &[p3(10.0, 0.0, 26.0)]), r);
    let result = with_settings(&settings, |cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let out = &result.done.body;
    let found = with_settings(&settings, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    close_abs(vol(out), volume, 0.001, &what);
    // Read the contact from the solid's common arcs as well as the roll record.
    let mut angle = 0.0;
    let mut on_cone = false;
    for made in &result.made {
        match made.blend() {
            MadeBlend::OnEdge(roll) => {
                assert!(matches!(roll.rim_curve(), Curve::Circle(_)), "{what}");
                assert!(body.edge(roll.rim()).is_some(), "{what}");
                for u in out.face(made.face()).unwrap().uses() {
                    let edge = u.edge();
                    if let EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        interval,
                    } = edge.shape()
                        && (c.frame().origin() - p3(14.0, 0.0, 25.0)).length() < 1e-8
                        && (c.radius().mm() - 5.0).abs() < 1e-8
                    {
                        angle += interval.length();
                    }
                }
            }
            MadeBlend::Rolled(roll) => {
                on_cone |= roll
                    .supports()
                    .iter()
                    .any(|s| matches!(s.surface(), Surface::Cone(_)));
            }
            other => panic!("{what}: {other:?}"),
        }
    }
    assert_eq!(on_cone, share < 1.0, "{what}");
    close_abs(angle / TAU, share, 0.005, &what);
}

#[test]
fn the_ball_moves_from_cone_to_rim_and_back() {
    let body = joined(Vec3::X, Vec3::Y);
    close_abs(vol(&body), 17015.949631, 0.0001, "unrounded post");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (r, volume, share) in [
            (2.0, 17075.6726, 0.0),
            (2.34, 17102.8492, 0.0),
            (2.35, 17103.739, 0.05),
            (2.4, 17108.233, 0.15),
            (2.5, 17117.297, 0.25),
            (3.0, 17161.300, 0.53),
            (3.5, 17201.263, 0.78),
            (3.9, 17229.455, 1.0),
        ] {
            check(&body, proofs, r, volume, share);
        }
    }
}

#[test]
fn the_same_change_with_the_pin_seam_at_the_top() {
    let body = joined(Vec3::Y, Vec3::Z);
    check(&body, Proofs::Prove, 2.35, 17103.739, 0.05);
    check(&body, Proofs::Prove, 3.9, 17229.455, 1.0);
}

#[test]
fn the_flat_wall_keeps_its_circular_round() {
    let wall = block([-10.0, -20.0, 0.0], [10.0, 20.0, 50.0]);
    let body = union(&wall, &pin(Vec3::Y));
    close_abs(vol(&body), 41307.949741, 0.0001, "unrounded wall");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        check(&body, proofs, 3.99, 41618.718305, 1.0);
    }
}
