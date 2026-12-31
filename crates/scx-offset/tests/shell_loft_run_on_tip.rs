// Written for solidcorex. Apache-2.0.
//! #3728: a loft through five circles draws in towards both of its ends, so its side, run on straight
//! past an end as a shell's walls are, narrows to a point 10 beyond it. The run-on was made longer than
//! the walls need. From a wall of 1.5 on it reached that point, where the side has no normal, and the
//! shell was refused `ContinuationUndefined`, though the walls meet well short of it.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, WallLimit, shell};
use scx_planar::Segment;
use scx_surface::Surface;

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The loft through circles of radius 10, 20, 10, 20 and 10 at heights -10, 0, 10, 20 and 30.
///
/// Its sections lie equally far apart, by their control points as by points on them, so a loft made
/// before and a new one are the same.
fn waisted(rules: LoftRules) -> Brep {
    let sections: Vec<Section> = [
        (-10.0, 10.0),
        (0.0, 20.0),
        (10.0, 10.0),
        (20.0, 20.0),
        (30.0, 10.0),
    ]
    .into_iter()
    .map(|(z, r)| {
        let level = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        Section::new(level, vec![circle]).with_joins(vec![false])
    })
    .collect();
    let made = with_cx(Proofs::Sample, |cx| loft(&sections, &Loft::new(rules), cx));
    let b = made.unwrap().body;
    assert!((vol(&b) - 36_981.033_522).abs() < 1e-5, "loft {}", vol(&b));
    b
}

/// The end cap of `b` at the height `z`.
fn cap(b: &Brep, z: f64) -> Vec<FaceId> {
    let at =
        |s: &Surface| matches!(s, Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-9);
    let caps: Vec<FaceId> = b
        .faces()
        .filter(|f| at(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 1, "caps at {z}");
    caps
}

const TOP: f64 = 30.0;
const BOTTOM: f64 = -10.0;

/// The loft with its cap at `open` taken out and walls of `t`, inward above zero and outward below it:
/// a solid that the Full check leaves nothing open of, `by_hand` in volume to `within`, with a rim of the
/// radius `rim` round the opening beside the loft's own of 10.
///
/// `by_hand` is worked out from the five circles alone, with nothing of scx's. The side is the cubic
/// spline through them with its knot at the middle circle, turned about the axis: at `v` from 0 to 1 it
/// has the height `40 v - 10` and the radius `10 + 160 v - 640 v² + 640 v³`, less `1280 (v - ½)³` past
/// the middle. The wall's other side is that curve moved by `t` along its normals, run on straight past
/// its ends at their slope of 4 across to 1 along. The cavity, or outward the whole body, is `π r²`
/// over the height by Gauss's rule (8000 pieces of 5 points) and a cone's frustum for each run-on, from
/// the closed cap's plane moved by `t` to the open one's. The wall is that against the loft. Inward the rim
/// lies on the run-on, at `10 - t √17`: the end's own radius, less the wall across the slope. Outward the
/// moved curve itself passes the open cap's plane before its end.
fn shelled(b: &Brep, open: f64, t: f64, proofs: Proofs, [by_hand, within, rim]: [f64; 3]) {
    let caps = cap(b, open);
    let made = with_cx(proofs, |cx| {
        shell(b, &caps, Length::from_mm(-t), Join::Extend, cx)
    })
    .unwrap_or_else(|e| panic!("t {t}: {e:?}"))
    .body;
    let found = with_cx(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid, "t {t}");
    assert!(found.list.is_empty(), "t {t}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "t {t}: {:?}", found.undecided);
    let v = vol(&made);
    assert!((v - by_hand).abs() < within, "t {t}: {v} by hand {by_hand}");
    let rims: Vec<f64> = made
        .edges()
        .map(|e| e.start().point())
        .filter(|p| (p.z - open).abs() < 1e-6)
        .map(|p| hypot(p.x, p.y))
        .collect();
    let is_rim = |r: f64| rims.iter().any(|x| (x - r).abs() < 1e-4);
    assert!(is_rim(rim) && is_rim(10.0), "t {t}: {rims:?} by hand {rim}");
}

#[test]
fn open_at_the_top_1_5_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        1.5,
        Proofs::Sample,
        [9_878.695_040, 5e-3, 3.815_342],
    );
}

#[test]
fn open_at_the_top_2_thick() {
    let b = waisted(LoftRules::for_new_loft());
    shelled(
        &b,
        TOP,
        2.0,
        Proofs::Sample,
        [12_887.494_378, 5e-3, 1.753_789],
    );
}

/// The opening is 0.044 wide. The wall lies up to 0.0001 off here, as the fit of a wall in a tight
/// bend may, on 5,000 mm².
#[test]
fn open_at_the_top_2_42_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        2.42,
        Proofs::Sample,
        [15_291.868_892, 5e-2, 0.022_084],
    );
}

/// The other end, the loft being the same upside down.
#[test]
fn open_at_the_bottom_2_42_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        BOTTOM,
        2.42,
        Proofs::Sample,
        [15_291.868_892, 5e-2, 0.022_084],
    );
}

/// Outward the side is run on as far, and was refused as well.
#[test]
fn outward_1_5_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        -1.5,
        Proofs::Sample,
        [10_969.763_270, 5e-3, 15.385_399],
    );
}

#[test]
#[ignore = "slow tier: about 100 s; cargo test -p scx-offset -- --ignored"]
fn open_at_the_top_proved() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        1.5,
        Proofs::Prove,
        [9_878.695_040, 5e-3, 3.815_342],
    );
    shelled(
        &b,
        TOP,
        2.42,
        Proofs::Prove,
        [15_291.868_892, 5e-3, 0.022_084],
    );
}

/// Past 2.42536 the walls meet below the open top, and that is no wall round an opening: refused as before,
/// for the run-on that has no more to give, and not closed over there. From 2.44643 on the wall folds in the
/// side's own bend.
#[test]
fn a_wall_that_closes_the_opening_or_folds_is_refused() {
    let b = waisted(LoftRules::as_saved());
    let top = cap(&b, TOP);
    let walled = |t: f64| {
        with_cx(Proofs::Sample, |cx| {
            shell(&b, &top, Length::from_mm(-t), Join::Extend, cx)
        })
    };
    for t in [2.43, 2.446] {
        let made = walled(t).map(|made| vol(&made.body));
        assert!(
            matches!(made, Err(OffsetError::ContinuationUndefined { .. })),
            "t {t}: {made:?}"
        );
    }
    let folds = walled(2.4465).map(|made| vol(&made.body));
    let Err(OffsetError::WallTooThin { room, limit, .. }) = folds else {
        panic!("{folds:?}");
    };
    assert_eq!(limit, WallLimit::Fold);
    assert!((room.mm() - 2.446_428).abs() < 1e-6, "{room:?}");
}
