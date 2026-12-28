// Written for solidcorex. Apache-2.0.
//! What the readings of a thread's turns spend, and what a chosen thread must come to
//! (row `PF10713`): whole shells are in `tests/thread_bands.rs`.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::boolean;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;

use super::*;
use crate::landing::landed;
use crate::shell::hollow_on;
use crate::thin::shell_without_pins;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The block 20 x 20 x 14 with a bore of radius 2.4585 from z 5 up.
fn bored(cx: &mut Cx<'_>) -> Brep {
    let from = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&from(-10.0, -10.0, 0.0), [20.0, 20.0, 14.0].map(mm), cx);
    let bore = scx_make::cylinder(&from(0.0, 0.0, 5.0), mm(2.4585), mm(20.0), cx);
    let (block, bore) = (block.unwrap().body, bore.unwrap().body);
    boolean(&block, &bore, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The same with 1.1 turns of an M6x1 groove in the bore.
fn threaded(cx: &mut Cx<'_>) -> Brep {
    let half = 0.0625 + 0.7 * fmath::tan(core::f64::consts::FRAC_PI_6);
    let section = [
        [2.3, 9.0 - half],
        [3.0, 9.0 - 0.0625],
        [3.0, 9.0 + 0.0625],
        [2.3, 9.0 + half],
    ];
    let at = |i: usize| Point2::from(section[i % 4]);
    let sides = (0..4).map(|i| scx_planar::Segment::line(at(i), at(i + 1)));
    let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
    let (sin, cos) = fmath::sin_cos(37.0_f64.to_radians());
    let place = Frame::new(
        Point3::ORIGIN,
        Vec3::new(sin, -cos, 0.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    let motion = Screw {
        pitch: 1.0,
        turns: 1.1,
        law: vec![],
    };
    let groove = screw(&region, &place, ScrewAxis::of(&place), &motion, cx)
        .unwrap()
        .body;
    let body = bored(cx);
    boolean(&body, &groove, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// `body` with a thin round pin on its top.
fn pinned(body: &Brep, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(7.0, 7.0, 14.0), Vec3::Z, Vec3::X).unwrap();
    let pin = scx_make::cylinder(&at, mm(0.15), mm(2.0), cx).unwrap().body;
    boolean(body, &pin, BooleanOp::Union, cx).unwrap().body
}

const WALL: f64 = 0.5;

fn in_bands(body: &Brep, look: &mut Budget, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
    let made = cavity_in_bands(body, &BTreeSet::new(), mm(-WALL), look, cx)?;
    Ok(made.is_some())
}

/// A body without a thread is read, answered `None` and paid for all the same: the reading fits in
/// what it took and not in one unit less, and the shell's report carries it.
#[test]
fn a_miss_is_paid_for_and_reported() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let body = bored(cx);
    let mut look = Budget::unlimited();
    assert!(!in_bands(&body, &mut look, cx).unwrap());
    let took = look.used();
    assert!(took >= body.faces().len() as u64, "{took}");
    assert!(!in_bands(&body, &mut Budget::new(took), cx).unwrap());
    let short = in_bands(&body, &mut Budget::new(took - 1), cx);
    assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");

    let (open, join) = (&[][..], Join::Extend);
    let mut look = Budget::unlimited();
    let alone = hollow_on(&body, open, mm(-WALL), join, landed, None, &mut look, cx).unwrap();
    assert_eq!(look.used(), took);
    let whole = crate::shell::hollow(&body, open, mm(-WALL), join, None, cx).unwrap();
    let with = alone.report.then(Report::empty(took));
    assert_eq!(whole.report, with);
}

/// A thread taken off in bands: the body's reading, its lump's and the moves of each band come out of
/// one balance, which is enough at what they took and not at one unit less.
#[test]
fn a_split_in_bands_fits_in_what_its_readings_took_and_no_less() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let body = threaded(cx);
    let (opened, mut look) = (BTreeSet::new(), Budget::unlimited());
    let pocket = banded_pocket(&body, &opened, mm(-WALL), &mut look, cx).unwrap();
    assert!(pocket.is_some());
    let first = look.used();
    let mut look = Budget::unlimited();
    assert!(in_bands(&body, &mut look, cx).unwrap());
    let took = look.used();
    assert!(took > first, "{took} {first}");
    let mut exact = Budget::new(took);
    assert!(in_bands(&body, &mut exact, cx).unwrap());
    assert_eq!(exact.remaining(), 0);
    let short = in_bands(&body, &mut Budget::new(took - 1), cx);
    assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
}

/// A thread chosen up front and not taken off in bands after all is refused by its name: where the
/// body left by a pin's deletion has it no more, and where the bands taken off were another's.
#[test]
fn a_chosen_thread_that_is_lost_is_refused_by_its_name() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let (opened, wall) = (BTreeSet::new(), mm(-WALL));
    let look = &mut Budget::unlimited();
    let body = threaded(cx);
    let mut pocket = banded_pocket(&body, &opened, wall, look, cx)
        .unwrap()
        .unwrap();
    let lost = |e: Option<OffsetError>| {
        matches!(
            e,
            Some(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::ThreadTurnsMeet { .. }
            )))
        )
    };
    let plain_bore = pinned(&bored(cx), cx);
    let mut without = |body: &Brep, chosen| {
        let outer = Outer::own(body, &opened);
        shell_without_pins(body, &opened, outer, wall, chosen, look, cx)
    };
    // with no thread chosen the pin's own route goes on; with one, it is lost
    assert!(without(&plain_bore, None).unwrap().is_some());
    assert!(lost(without(&plain_bore, Some(&pocket)).err()));
    // `None` is no pin, chosen or not
    assert!(without(&body, Some(&pocket)).unwrap().is_none());
    // the pocket comes off in bands, but not for the two faces asked for
    let [a, b] = pocket.flanks;
    let faces = (pocket.pieces.iter()).find(|p| p.faces.contains(&a));
    let other = (faces.unwrap().faces.iter()).find(|&&f| f != a && f != b);
    pocket.flanks = [a, *other.unwrap()];
    let made = pocket.cavity(&body, &opened, wall, &mut Budget::unlimited(), cx);
    assert!(lost(made.err()));
}
