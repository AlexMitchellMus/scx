// Written for solidcorex. Apache-2.0.
//! A lid lowered or raised past the end of a round's tangent line, on a bevel that stays: the
//! short ridge between the bevel and the wall gives way to an arc on the round, and back. The
//! lid and the bevel are cut, so that their planes' normals point into the material.
use super::{
    BlendAsk, Brep, Cx, Document, FaceId, Frame, Length, Motion, PlainCx, Point3, Section, Size,
    Vec3, direct, frame, mm,
};
use scx_boolean::{BooleanOp, boolean};
use scx_offset::{Join, offset_faces};

const SIDE: f64 = 20.;
const R: f64 = 2.;

/// A block with one upright edge rounded and a bevel of 45 degrees along the rim beside it, the
/// bevel's setback `s` at the lid's height `h`.
fn stock(h: f64, s: f64, cx: &mut Cx<'_>) -> Brep {
    let block = scx_make::block(&frame(0., 0., 0.), [mm(SIDE), mm(SIDE), mm(30.)], cx)
        .unwrap()
        .body;
    let edge = block
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x.abs() < 1e-9 && v.point().y.abs() < 1e-9)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let options = scx_blend::BlendOptions::default();
    let mut body = scx_blend::blend_with(&block, &[ask], &options, cx)
        .unwrap()
        .done
        .body;
    let up = Vec3::new(-1., 0., 1.) * 0.5_f64.sqrt();
    for (at, n) in [
        (Point3::new(0., 0., h), Vec3::Z),
        (Point3::new(0., 0., h - s), up),
    ] {
        // The tool's second axis is n x Y.
        let base = at - Vec3::Y * 40. - n.cross(Vec3::Y) * 40.;
        let base = Frame::new(base, n, Vec3::Y).unwrap();
        let tool = scx_make::block(&base, [mm(80.); 3], cx).unwrap().body;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    body
}

/// Its volume: the block, less what the round takes off the edge and what the bevel takes off
/// the rounded block, the integral of `(SIDE - y(x)) (s - x)` with `y` the round's outline.
fn volume(h: f64, s: f64) -> f64 {
    let corner = (1. - core::f64::consts::FRAC_PI_4) * R * R;
    let part = |u: f64| {
        let w = (R * R - u * u).max(0.).sqrt();
        let half = 0.5 * (u * w + R * R * (u / R).asin());
        R * (s - R) * u + 0.5 * R * u * u - (s - R) * half + w * w * w / 3.
    };
    let round = part(R) - part((R - s).max(0.));
    (SIDE * SIDE - corner) * h - 0.5 * SIDE * s * s + round
}

fn lid(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.999))
        .unwrap()
        .id()
}

fn moved(b: &Brep, by: Length, faces: bool, cx: &mut Cx<'_>) -> Brep {
    if faces {
        offset_faces(b, &[(lid(b), by)], Join::Extend, cx)
            .unwrap()
            .body
    } else {
        direct::move_faces(b, &[lid(b)], Motion::Offset(by), cx)
            .unwrap()
            .body
    }
}

/// `edges`: 18 with a ridge or an arc, 17 where the lid runs through the tangent line's end.
fn is(b: &Brep, [h, s]: [f64; 2], edges: usize, cx: &mut Cx<'_>) {
    let off = super::valid(b, cx) - volume(h, s);
    assert!(off.abs() < 1e-8, "lid {h}, setback {s}: off by {off:e}");
    assert_eq!(b.edges().count(), edges, "lid {h}, setback {s}");
}

fn there_and_back(s: f64, by: f64, faces: bool) {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    // The ridge's length is `s - R` along the lid, by 45 degrees as much up the bevel.
    let count = |s: f64| {
        let ridge = (s - R).abs() * 2_f64.sqrt();
        if ridge > 1e-5 { 18 } else { 17 }
    };
    let start = stock(20., s, cx);
    is(&start, [20., s], count(s), cx);
    let out = moved(&start, mm(by), faces, cx);
    is(&out, [20. + by, s + by], count(s + by), cx);
    let back = moved(&out, mm(-by), faces, cx);
    is(&back, [20., s], count(s), cx);
}

#[test]
fn a_lid_passes_the_end_of_a_tangent_line_and_comes_back() {
    for faces in [false, true] {
        for (s, by) in [(2.4, -0.8), (1.6, 0.8), (2.4, -0.401), (1.6, 0.401)] {
            there_and_back(s, by, faces);
        }
    }
}

#[test]
fn a_lid_stops_on_the_end_of_a_tangent_line_and_comes_back() {
    for faces in [false, true] {
        for (s, by) in [(2.4, -0.4), (1.6, 0.4), (2., 0.4), (2., -0.4)] {
            there_and_back(s, by, faces);
        }
    }
}

/// An arc a hair long is held as a line; it goes all the same.
#[test]
fn a_hair_past_the_end_of_a_tangent_line_and_back() {
    for faces in [false, true] {
        for (s, by) in [(2.4, -0.4001), (1.6, 0.4001), (2., 1e-4), (2., -1e-4)] {
            there_and_back(s, by, faces);
        }
    }
}

/// A ridge longer than the body's zone stays: nothing the lid did not reach goes.
#[test]
fn a_ridge_just_longer_than_the_zone_stays() {
    for faces in [false, true] {
        there_and_back(2.4, -0.4 + 1.1e-5, faces);
    }
}

/// Past the end by less than the zone along the lid, though by more along the ridge.
#[test]
fn an_arc_shorter_than_the_zone_is_no_edge() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    for faces in [false, true] {
        let by = -0.4 - 9e-6;
        let out = moved(&stock(20., 2.4, cx), mm(by), faces, cx);
        is(&out, [20. + by, 2.4 + by], 17, cx);
        is(&moved(&out, mm(-by), faces, cx), [20., 2.4], 18, cx);
    }
}

/// What else moves on the body has no part in it.
#[test]
fn a_far_wall_moved_with_the_lid() {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let cx = &mut plain.cx(&doc);
    for (s, by) in [(2.4, -0.8), (1.6, 0.8), (2.4, -0.4)] {
        let b = stock(20., s, cx);
        let far = b
            .faces()
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.x > 0.999))
            .unwrap()
            .id();
        let out = direct::move_faces(&b, &[lid(&b), far], Motion::Offset(mm(by)), cx)
            .unwrap()
            .body;
        let got = super::valid(&out, cx);
        let want = volume(20. + by, s + by) + by * SIDE * (20. + by);
        assert!((got - want).abs() < 1e-8, "{s} {by}: {got} for {want}");
    }
}
