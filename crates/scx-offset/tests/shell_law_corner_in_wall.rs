// Written for solidcorex. Apache-2.0.
//! Row `PF12092`, issue 2994: the shell of a part with a round whose radius changes its slope
//! within, on or beside the end wall. Every volume is by hand: the balls of the law's radius, less
//! the wall in a convex edge and more by it in a concave one, cover the hollow's round, and the
//! section they leave open is integrated from wall to wall, apart from the code tested.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_blend::{BlendAsk, EdgeLaw, Size};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId, Origin};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc_b12::{
    all_faces, block, counts, edge_at, extrude_in, extrude_xy, face_at, frame, mm, plane, polygon,
    shelled, sound, vol, with_cx,
};

const PEAK: [f64; 3] = [3.0, 3.5, 3.0];
const DIP: [f64; 3] = [3.5, 3.0, 3.5];
/// The face left open, at a point of it.
const OPEN: [f64; 3] = [25.0, 15.0, 0.0];
/// The block's shell with no round: 50 x 30 x 20 less 47 x 27 x 18.5.
const SHARP: f64 = 6523.5;

/// `b` with the edge through `(x, 15, z)`, 30 long, rounded by `radii` at y = 0, `at` and 30,
/// evenly between them.
fn rounded(b: &Brep, xz: [f64; 2], at: f64, radii: [f64; 3]) -> Brep {
    rounded_by(b, xz, &[at], &radii)
}

/// [`rounded`] with a corner of the law at each of `at`.
fn rounded_by(b: &Brep, [x, z]: [f64; 2], at: &[f64], radii: &[f64]) -> Brep {
    let e = edge_at(b, [x, 15.0, z]);
    let [a, o] = {
        let e = b.edge(e).unwrap();
        [e.start(), e.end()].map(|v| (v.point().y, v.id()))
    };
    let from = if a.0 < o.0 { a.1 } else { o.1 };
    let mut knots = vec![0.0, 0.0];
    knots.extend(at.iter().map(|y| y / 30.0));
    knots.extend([1.0, 1.0]);
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &knots,
        &radii.iter().copied().map(mm).collect::<Vec<_>>(),
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    with_cx(|cx| scx_blend::blend(b, &[ask], cx))
        .unwrap()
        .done
        .body
}

fn plain() -> Brep {
    block([0.0; 3], [50.0, 30.0, 20.0])
}

fn part(at: f64, radii: [f64; 3]) -> Brep {
    rounded(&plain(), [0.0, 20.0], at, radii)
}

fn is(case: &str, b: &Brep, want: f64) {
    sound(case, b);
    let got = vol(b);
    assert!(
        (got - want).abs() < 2e-7,
        "{case}: {got:.9}, by hand {want}"
    );
}

/// The change of slope short of the inner wall, on it, within the resolution of it, where the
/// corner's curve crosses it, and past it, at the far end and at the near one.
#[test]
fn a_round_that_changes_its_slope_in_the_end_wall_is_shelled() {
    for (radii, at, want, n) in [
        // the issue's three
        (PEAK, 15.0, 6_473.735_440_0, [15, 36, 24]),
        (PEAK, 29.1, 6_473.591_016_5, [14, 33, 22]),
        (PEAK, 29.7, 6_473.928_922_1, [14, 33, 22]),
        (PEAK, 0.9, 6_473.591_016_5, [14, 33, 22]),
        (PEAK, 28.4, 6_473.622_794_3, [15, 36, 24]),
        // the inner wall, and the resolution beside it
        (PEAK, 28.499_98, 6_473.614_961_9, [15, 36, 24]),
        (PEAK, 28.499_99, 6_473.614_961_1, [15, 36, 24]),
        (PEAK, 28.5, 6_473.614_960_3, [15, 34, 22]),
        (PEAK, 28.500_01, 6_473.614_959_5, [15, 34, 22]),
        (PEAK, 28.500_02, 6_473.614_958_6, [15, 36, 24]),
        (PEAK, 1.5, 6_473.614_960_3, [15, 34, 22]),
        // a lens of the last piece in the middle of the round's width
        (PEAK, 28.55, 6_473.610_725_1, [15, 36, 24]),
        (PEAK, 28.6, 6_473.606_313_8, [15, 36, 24]),
        (PEAK, 28.7, 6_473.597_870_8, [14, 33, 22]),
        (DIP, 15.0, 6_472.721_803_1, [17, 38, 24]),
        (DIP, 28.4, 6_473.043_628_9, [18, 41, 26]),
        (DIP, 28.499_98, 6_473.066_557_8, [18, 41, 26]),
        (DIP, 28.5, 6_473.066_562_5, [16, 35, 22]),
        (DIP, 1.5, 6_473.066_562_5, [16, 35, 22]),
        (DIP, 28.505, 6_473.067_732_3, [16, 37, 24]),
        (DIP, 28.55, 6_473.078_296_8, [15, 34, 22]),
        (DIP, 29.1, 6_473.209_835_1, [15, 34, 22]),
        (DIP, 0.9, 6_473.209_835_1, [15, 34, 22]),
        // one piece a cylinder
        ([3.0, 3.0, 3.5], 28.49, 6_478.191_400_3, [18, 41, 26]),
        ([3.0, 3.0, 3.5], 28.5, 6_478.195_353_8, [15, 34, 22]),
        ([3.0, 3.0, 3.5], 0.9, 6_473.366_788_7, [15, 34, 22]),
        ([3.0, 3.0, 2.5], 28.6, 6_479.117_259_3, [15, 36, 24]),
        ([3.0, 3.0, 2.5], 29.7, 6_479.132_181_6, [14, 33, 22]),
    ] {
        let case = format!("{radii:?} at {at}");
        let made =
            shelled(&part(at, radii), &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is(&case, &made, want);
        assert_eq!(counts(&made), n, "{case}");
    }
}

/// A corner in each end wall, and two in one: the hollow has the constant radius between them alone.
#[test]
fn every_piece_past_an_end_comes_off() {
    let corner = (1.0 - core::f64::consts::FRAC_PI_4) * 2.0 * 2.0;
    let hollow = 27.0 * (47.0 * 18.5 - corner);
    for (at, radii) in [
        (vec![0.9, 29.1], vec![3.0, 3.5, 3.5, 3.0]),
        (vec![0.9, 28.75, 29.5], vec![3.0, 3.5, 3.5, 3.4, 3.3]),
        (vec![0.5, 1.25, 29.1], vec![3.3, 3.4, 3.5, 3.5, 3.0]),
    ] {
        let case = format!("{radii:?} at {at:?}");
        let b = rounded_by(&plain(), [0.0, 20.0], &at, &radii);
        let made = shelled(&b, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is(&case, &made, vol(&b) - hollow);
        assert_eq!(counts(&made)[0], 13 + at.len(), "{case}");
    }
}

/// The round in a concave edge: its ball grows by the wall in the hollow.
#[test]
fn a_concave_round_that_changes_its_slope_in_the_end_wall_is_shelled() {
    // 50 x 20 with 20 x 20 on it, over y from 0 to 30; the plane's axes are z and x
    let profile = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 50.0],
        [0.0, 50.0],
    ];
    let along = frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let step = extrude_in(&along, polygon(&profile), Vec::new(), 0.0, 30.0);
    for (radii, at, want) in [
        (PEAK, 15.0, 9_279.449_266_2),
        (PEAK, 28.5, 9_279.974_910_4),
        (PEAK, 28.4, 9_279.946_727_8),
        (PEAK, 28.55, 9_279.989_827_5),
        (PEAK, 28.7, 9_280.037_721_5),
        (PEAK, 29.1, 9_280.163_339_9),
        (PEAK, 0.9, 9_280.163_339_9),
        (DIP, 15.0, 9_282.200_486_8),
        (DIP, 28.4, 9_281.469_492_1),
        (DIP, 28.5, 9_281.414_431_6),
        (DIP, 28.7, 9_281.303_134_5),
        (DIP, 29.1, 9_281.082_079_8),
    ] {
        let case = format!("concave {radii:?} at {at}");
        let b = rounded(&step, [20.0, 20.0], at, radii);
        let made = shelled(&b, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is(&case, &made, want);
    }
}

/// Two rounds that end on one wall, each with its corner elsewhere: what each takes adds up.
#[test]
fn two_rounds_change_their_slope_in_one_end_wall() {
    let at = [
        (28.4, 6_473.622_794_3),
        (28.55, 6_473.610_725_1),
        (29.1, 6_473.591_016_5),
    ];
    for (i, &(a, va)) in at.iter().enumerate() {
        for &(b, vb) in &at[i..] {
            let case = format!("{a} and {b}");
            let part = rounded(&part(a, PEAK), [50.0, 20.0], b, PEAK);
            let made = shelled(&part, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            is(&case, &made, va + vb - SHARP);
        }
    }
}

/// Every face moved in at once: the shell's hollow, its floor moved as well.
#[test]
fn a_solid_offset_inward_takes_the_same_way() {
    for (at, hollow_at) in [(28.55, 6_473.610_725_1), (29.1, 6_473.591_016_5)] {
        let b = part(at, PEAK);
        let asks: Vec<_> = all_faces(&b).into_iter().map(|f| (f, mm(-1.5))).collect();
        let made = with_cx(|cx| scx_offset::offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        is(
            "offset",
            &made.body,
            vol(&b) - hollow_at - 47.0 * 27.0 * 1.5,
        );
    }
}

/// A part that goes on past the round's end beside it: the pieces past the moved end come off as
/// they do on the block.
#[test]
fn an_end_that_is_not_the_parts_farthest_is_passed_too() {
    let plan = [
        [0.0, 0.0],
        [60.0, 0.0],
        [60.0, 40.0],
        [50.0, 40.0],
        [50.0, 30.0],
        [0.0, 30.0],
    ];
    let b = rounded(
        &extrude_xy(polygon(&plan), 0.0, 20.0),
        [0.0, 20.0],
        29.1,
        PEAK,
    );
    let made = shelled(&b, &[OPEN], 1.5).unwrap();
    // 10 x 40 x 20 more of the part; its hollow is 10 longer, and 7 wide over the last 10 of y
    is(
        "beside",
        &made,
        6_473.591_016_5 + 8000.0 - (10.0 * 27.0 + 7.0 * 10.0) * 18.5,
    );
}

/// The end wall split into two faces on one plane, away from the round.
#[test]
fn a_split_end_wall_is_passed_as_one() {
    for (at, want) in [
        (15.0, 6_473.735_440_0),
        (28.55, 6_473.610_725_1),
        (29.1, 6_473.591_016_5),
    ] {
        let b = part(at, PEAK);
        let end = face_at(&b, [30.0, 30.0, 10.0]);
        let cut = plane([25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let b = with_cx(|cx| split_faces(&b, &[end], &[Tool::Surface(&cut)], cx))
            .unwrap()
            .body;
        assert_eq!(counts(&b)[0], 9);
        let made = shelled(&b, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        is(&format!("split at {at}"), &made, want);
    }
}

/// Turned and far from the origin, and mirrored, with proofs and at samples; and the end's moved face is told
/// as it is where no corner comes near.
#[test]
fn the_shell_turned_far_off_or_mirrored_is_the_same() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.83).unwrap();
    let away = Affine::translation(Vec3::new(700.0, -300.0, 900.0));
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0)).unwrap();
    let inner = |b: &Brep, end: FaceId, open: FaceId, proofs| {
        let (set, stop) = (Settings::new().with_proofs(proofs), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let made = shell(b, &[open], mm(-1.5), Join::Extend, &mut cx).unwrap();
        let Surface::Plane(p) = b.face(end).unwrap().surface() else {
            panic!("the end is flat");
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        let off = |f: scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(q) if q.frame().z().as_vec().cross(n).length() < 1e-9 => {
                Some((q.frame().origin() - o).dot(n).abs())
            }
            _ => None,
        };
        let walls: Vec<FaceId> = (made.body.faces())
            .filter(|&f| off(f).is_some_and(|d| (d - 1.5).abs() < 1e-9))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(walls.len(), 1);
        let told = (made.changes.faces.origins(walls[0]))
            .is_some_and(|o| o.contains(Origin::Offset(Entity::Face(end))));
        (made.body, told)
    };
    for (at, want) in [
        (15.0, 6_473.735_440_0),
        (28.5, 6_473.614_960_3),
        (28.55, 6_473.610_725_1),
        (29.1, 6_473.591_016_5),
    ] {
        let b = part(at, PEAK);
        let (end, open) = (face_at(&b, [25.0, 30.0, 10.0]), face_at(&b, OPEN));
        let by = |maps: &[Affine]| {
            let mut draft = b.edit();
            for map in maps {
                draft.transform(map, &doc).unwrap();
            }
            draft.finish(&doc).unwrap().0
        };
        let (moved, mirrored) = (by(&[turn, away]), by(&[mirror]));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (b, of) in [(&b, "as made"), (&moved, "turned"), (&mirrored, "mirrored")] {
                let case = format!("{at} {proofs:?} {of}");
                let (made, told) = inner(b, end, open, proofs);
                is(&case, &made, want);
                assert!(told, "{case}: the end's moved face is not told as its own");
            }
        }
    }
}

/// On a budget too short the work is said to have run out, whether the piece comes off or the
/// hollow is cut; and a stop set stops it.
#[test]
fn a_short_budget_and_a_stop_are_told_as_such() {
    let doc = Document::default();
    for (at, want) in [(28.55, 6_473.610_725_1), (29.1, 6_473.591_016_5)] {
        let b = part(at, PEAK);
        let open = face_at(&b, OPEN);
        let run = |limit: Option<u64>, stop: &Stop| -> Result<Brep, OffsetError> {
            let set = Settings::new();
            let set = limit.map_or(set, |l| set.with_budget(l));
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &set, &mut scratch, stop, &NoTrace);
            shell(&b, &[open], mm(-1.5), Join::Extend, &mut cx).map(|d| d.body)
        };
        let stop = Stop::new();
        let (mut limit, mut short) = (1, 0);
        let made = loop {
            match run(Some(limit), &stop) {
                Ok(made) => break made,
                Err(e) if e.kind() == ErrorKind::Exhausted => short += 1,
                Err(e) => panic!("{at} on {limit}: {e:?}"),
            }
            limit += limit / 6 + 1;
        };
        assert!(short > 9, "{at}: {short}");
        is("on a budget", &made, want);
        stop.set();
        assert_eq!(run(None, &stop).unwrap_err().kind(), ErrorKind::Cancelled);
    }
}

/// Other walls: the corner's curve touching the inner wall, on it in part, and past it.
#[test]
fn walls_of_other_thickness_are_right() {
    for (at, wall, want) in [
        (28.55, 0.4, 1_825.008_880_9),
        (28.55, 2.9, 11_641.918_694_3),
        (29.1, 0.89, 3_961.852_935_0),
        (29.1, 0.9, 4_004.344_290_0),
        (29.1, 1.0, 4_426.824_793_7),
        (29.1, 1.2, 5_258.586_933_1),
        (29.1, 2.99, 11_946.829_026_6),
    ] {
        let made = shelled(&part(at, PEAK), &[OPEN], wall).unwrap();
        is(&format!("wall {wall} at {at}"), &made, want);
    }
}

/// The round's pieces as spline copies of their cones.
#[test]
fn spline_copies_of_the_rounds_pieces_are_shelled_the_same() {
    for (at, want) in [(28.55, 6_473.610_725_1), (29.1, 6_473.591_016_5)] {
        let b = part(at, PEAK);
        let mut draft = b.clone().into_draft();
        let mut copied = 0;
        for f in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
            copied += 1;
        }
        assert_eq!(copied, 2);
        let copy = draft.finish(&Document::default()).unwrap().0;
        is("copy", &shelled(&copy, &[OPEN], 1.5).unwrap(), want);
    }
}
