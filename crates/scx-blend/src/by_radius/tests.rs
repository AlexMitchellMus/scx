// Written for solidcorex. Apache-2.0.
use std::sync::Arc;

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::frame::Sense;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane};
use scx_testkit::bodies::joined_block;

use super::*;

/// Knots of the joint: flat on `0.25..0.35` with the third to fifth coefficients 0.
const KNOTS: [f64; 10] = [0.0, 0.0, 0.0, 0.2, 0.25, 0.35, 0.4, 1.0, 1.0, 1.0];

/// The block whose top runs on past a joint 1 from its edge, and that edge.
fn joined(fall: &[f64; 7]) -> (Brep, EdgeId) {
    let doc = Document::default();
    let (draft, [edge, _]) = joined_block(1.0, &KNOTS, fall, &doc).unwrap();
    let made = draft.finish(&doc);
    (made.map_err(|u| u.cause).unwrap().0, edge)
}

fn ball(e: EdgeId, r: f64) -> BlendAsk {
    let size = Size::Radius(Length::from_mm(r));
    BlendAsk {
        edges: vec![e],
        size,
        section: Section::Chord,
    }
}

/// What is read of `asks`, and the units it took; the stop is set after `halt` of them.
fn reading(
    body: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    [grant, halt]: [u64; 2],
) -> (Result<Option<Read>, InsertError>, u64) {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(grant);
    let mut reader = Reader::new(body, &mut budget, &cx);
    reader.halt = halt;
    let read = reader.asks(asks);
    (read, budget.used())
}

const FREE: [u64; 2] = [u64::MAX; 2];

/// A ball of 2 stands 2 back, past the joint 1 back. The joint folds by 45 degrees at a tenth, at the
/// middle and at nine tenths of its length either way; on a tenth of it between those the faces run
/// straight on, and the ball rolls on there. Prove keeps the ball; Sample does not see it, and says what
/// it rests on. With the fold all along the joint both read the distance, and owe nothing.
#[test]
fn a_joint_smooth_on_a_stretch_keeps_the_ball() {
    for (fall, proved) in [
        ([1.0; 7], true),
        ([1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0], false),
    ] {
        let (body, e) = joined(&fall);
        let prove = reading(&body, &[ball(e, 2.0)], Proofs::Prove, FREE)
            .0
            .unwrap();
        assert_eq!(prove.is_some(), proved, "{fall:?}");
        let sample = reading(&body, &[ball(e, 2.0)], Proofs::Sample, FREE)
            .0
            .unwrap();
        let sample = sample.unwrap();
        assert_eq!(sample.sampled.is_empty(), proved, "{fall:?}");
        for read in prove.iter().chain([&sample]) {
            assert!((read.sizes[&e][1] - 2.0).abs() < 1e-9);
        }
        // nearer than the joint the foot stays on the flat top, whatever the joint is
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let short = reading(&body, &[ball(e, 0.9)], proofs, FREE).0.unwrap();
            assert!(short.unwrap().sampled.is_empty(), "{fall:?}");
        }
    }
}

/// Each step of the reading is paid for before it is done, and the stop is asked at each.
#[test]
fn a_short_grant_and_a_stop_end_the_reading_of_a_long_joint() {
    // a joint of 400 spans, folded all along
    let spans = 400;
    let mut knots = vec![0.0, 0.0];
    knots.extend((0..=spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0, 1.0]);
    let doc = Document::default();
    let fall = vec![1.0; knots.len() - 3];
    let (draft, [e, _]) = joined_block(1.0, &knots, &fall, &doc).unwrap();
    let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let asks = [ball(e, 2.0)];
    let (whole, all) = reading(&body, &asks, Proofs::Prove, FREE);
    assert!(whole.unwrap().is_some());
    assert!(all > 2 * u64::try_from(spans).unwrap(), "{all}");
    for part in (0..all).step_by(7) {
        let (short, _) = reading(&body, &asks, Proofs::Prove, [part, u64::MAX]);
        let spent = matches!(short, Err(InsertError::Exhausted(_)));
        assert!(spent, "{part} of {all}");
        // no more than one step past the place it is set at
        let (halted, used) = reading(&body, &asks, Proofs::Prove, [u64::MAX, part]);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{part}");
        assert!(used <= part + 80, "{used} past {part}");
    }
}

/// The arc of radius 10 from 0 to 300 degrees as four rational pieces, three quadrants and 30 degrees,
/// that end at `at`.
fn three_hundred(at: [f64; 3]) -> Curve {
    let place = |deg: f64, r: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        [r * c, r * s, 0.0]
    };
    let (mut poles, mut weights) = (vec![place(0.0, 10.0)], vec![1.0]);
    for [a, b] in [[0.0, 90.0], [90.0, 180.0], [180.0, 270.0], [270.0, 300.0]] {
        let w = fmath::cos((0.5_f64 * (b - a)).to_radians());
        poles.extend([place(0.5 * (a + b), 10.0 / w), place(b, 10.0)]);
        weights.extend([w, 1.0]);
    }
    let [a, b, c] = at;
    let knots = vec![0.0, 0.0, 0.0, a, a, b, b, c, c, 1.0, 1.0, 1.0];
    let knots = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, poles, Some(weights)).unwrap(),
    ))
}

/// How far round a rim runs does not hang on how fast its parameter goes: three quadrants in the first
/// 3 hundredths of it and the last 30 degrees in the rest are the arc of 300 degrees as four even pieces
/// are. Sixteen equal steps told it for 60 the other way round, and an edge half way round for one past
/// its ends.
#[test]
fn an_open_rim_runs_its_own_angle_whatever_its_parameter() {
    let body = joined(&[1.0; 7]).0;
    let (doc, settings) = (Document::default(), Settings::new());
    for at in [[0.25, 0.5, 0.75], [0.01, 0.02, 0.03], [0.97, 0.98, 0.99]] {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::unlimited();
        let mut reader = Reader::new(&body, &mut budget, &cx);
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let rod = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        let (top, rod) = (
            Surface::Plane(Plane::new(Frame::WORLD)),
            Surface::Cylinder(rod),
        );
        let rim = Beside::new(&three_hundred(at), &over, &top, &rod, false, &mut reader);
        let rim = rim.unwrap().unwrap();
        let Beside::Rim { half, .. } = &rim else {
            panic!("{at:?}: not a rim");
        };
        assert!((half.unwrap().to_degrees() - 150.0).abs() < 1e-9, "{at:?}");
        // a short edge across the rim's plane, half a millimetre inside it
        for (deg, near) in [
            (10.0_f64, true),
            (150.0, true),
            (290.0, true),
            (330.0, false),
        ] {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            let from = Point3::new(9.5 * c, 9.5 * s, -0.1);
            let edge = Curve::Line(scx_curve::Line::new(from, Vec3::Z * 0.2).unwrap());
            let open = reader.open(&edge, &over, &rim, 1.0, None).unwrap();
            assert_eq!(open, near, "{at:?}, at {deg}");
        }
    }
}
