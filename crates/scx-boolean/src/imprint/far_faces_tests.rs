// Written for solidcorex. Apache-2.0.
//! [`far_faces`] (row PF10961): which sections ask for whole fits, each paid for as it is read.
#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;

use scx_brep::FaceId;
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;

use super::far_faces;
use crate::BooleanError;
use crate::faceface::{FaceFace, Section};

const HALF: Length = Length::from_mm(5e-6);

/// A circle of the faces `[a, b]` that stands `near` off them.
fn round([a, b]: [u32; 2], near: f64) -> Section {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    Section {
        faces: [FaceId::from_raw(a), FaceId::from_raw(b)],
        curve: Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap()),
        t: Extent1d::new(0.0, TAU).unwrap(),
        contact: Contact::Transversal,
        ends: None,
        pcurves: [None, None],
        stated: None,
        gaps: [None, None],
        near: Length::from_mm(near),
        near_faces: true,
        sampled: None,
    }
}

/// 4,997 sections of which the last alone is far, after three far sides: its two faces are found,
/// each on its own side, and no other. A grant short of the 78 full blocks, or a stop, ends the
/// walk; the eight left over are not charged, nor is a walk shorter than a block.
#[test]
fn the_last_of_many_sections_is_found_and_the_blocks_are_paid_for() {
    let mut ff = FaceFace {
        sections: (0..4_996).map(|_| round([1, 2], 4e-6)).collect(),
        far_sides: vec![[FaceId::from_raw(5), FaceId::from_raw(6)]; 3],
        ..FaceFace::default()
    };
    ff.sections.push(round([3, 4], 9e-6));
    let read = |ff: &FaceFace, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let far = far_faces(ff, HALF, &mut budget, stop);
        (far, budget.used())
    };
    let paid = 78 * 64;
    let (far, used) = read(&ff, paid, &Stop::new());
    let [a, b] = far.unwrap();
    let of = |n: [u32; 2]| n.map(FaceId::from_raw).into_iter().collect();
    assert_eq!((a, b, used), (of([3, 5]), of([4, 6]), paid));
    for limit in [0, 63, 64, paid - 1] {
        let (far, _) = read(&ff, limit, &Stop::new());
        assert_eq!(far, Err(BooleanError::Exhausted { limit }), "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        read(&ff, u64::MAX, &stop),
        (Err(BooleanError::Cancelled), 0)
    );
    ff.sections.drain(..4_940);
    let (far, used) = read(&ff, 0, &Stop::new());
    assert_eq!((far.unwrap(), used), ([of([3, 5]), of([4, 6])], 0));
}

/// A circle at half the coincidence, a touch, a circle proved near the crossing itself, and a
/// curve of another kind ask for nothing.
#[test]
fn only_a_far_circle_that_two_walls_cross_near_is_read() {
    let line = Line::new(Point3::ORIGIN, Vec3::X).unwrap();
    let not = [
        round([1, 2], 5e-6),
        Section {
            contact: Contact::Tangent,
            ..round([1, 2], 9e-6)
        },
        Section {
            near_faces: false,
            ..round([1, 2], 9e-6)
        },
        Section {
            curve: Curve::Line(line),
            ..round([1, 2], 9e-6)
        },
    ];
    let ff = FaceFace {
        sections: not.to_vec(),
        ..FaceFace::default()
    };
    let far = far_faces(&ff, HALF, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(far.iter().all(std::collections::BTreeSet::is_empty));
}
