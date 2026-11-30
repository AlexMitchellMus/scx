// Written for solidcorex. Apache-2.0.
//! `gear` (`FE6c`): involute wheels are refused by name until `extrude` makes cubic walls
//! (MK18). The straight-outline truths of the shared builder are unit tests in
//! `src/toothed.rs`.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_features::{FeatureError, Fill, Gear, Stage, Teeth, ToothedBody, ToothedCause, gear};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_teeth::{InvoluteRack, Outline, Piece};

type Out = Result<ToothedBody, FeatureError<ToothedCause>>;

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// Involute gears, external and internal, are refused by name until `extrude` makes cubic
/// walls (MK18): the cause counts the curved pieces of a tooth, and nothing is made.
#[test]
fn involute_bodies_wait_on_curved_walls() {
    let cut = InvoluteRack::spur(2.0, 18)
        .cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let ring = InvoluteRack {
        tip_round: 0.1,
        addendum: 0.8,
        ..InvoluteRack::spur(2.0, 40)
    }
    .internal()
    .unwrap();
    let want = |r: Out, count: usize| match r {
        Err(FeatureError::Op {
            step,
            cause: ToothedCause::CurvedPieces { count: c },
        }) => {
            assert_eq!((step.stage, c), (Stage::Params, count));
        }
        other => panic!("{other:?}"),
    };
    let external = run(|cx| {
        gear(
            &Gear {
                teeth: Teeth::External(&cut),
                fill: Fill::Within { bore: None },
                frame: plain(),
                width: 6.0,
                within: 1e-6,
            },
            cx,
        )
    });
    let curved = |o: &Outline| {
        o.tooth()
            .iter()
            .filter(|p| !matches!(p, Piece::Segment(_)))
            .count()
    };
    want(external, curved(&cut.outline().unwrap()));
    let internal = run(|cx| {
        gear(
            &Gear {
                teeth: Teeth::Internal(&ring),
                fill: Fill::Around { outer: 48.0 },
                frame: plain(),
                width: 9.0,
                within: 1e-6,
            },
            cx,
        )
    });
    want(internal, curved(&ring.outline().unwrap()));
}
