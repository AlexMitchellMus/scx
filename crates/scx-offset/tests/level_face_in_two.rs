// Written for solidcorex. Apache-2.0.
//! Row PF12927: a wall moved beside a level face that is in two pieces of one plane, the wall next to it leaning.
//!
//! The end of the split on the moved wall was read as the place where a sloping shelf cuts the wall's rim, and
//! the leaning wall as that shelf. The wall then went straight in, and a wedge stayed at the leaning wall, or
//! went from the stock beside a pocket. No message told of it. A split changes no shape, so the right
//! body is the one without it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_local::Motion;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_planar::{Region, Segment};

/// The wall y = 7 ends at x = 0 on one that falls by a quarter to x = 8.
const PLAN: [[f64; 2]; 5] = [[-9., 0.], [8., 0.], [8., 5.], [0., 7.], [-9., 7.]];
const HIGH: f64 = 11.0;
/// How far the wall goes, in or out.
const BY: f64 = 0.6;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn prism(outline: &[[f64; 2]], (way, first): (Vec3, Vec3), span: [f64; 2]) -> Brep {
    let pt = |i: usize| Point2::new(outline[i][0], outline[i][1]);
    let sides = (0..outline.len()).map(|i| Segment::line(pt(i), pt((i + 1) % outline.len())));
    let [from, to] = span.map(Length::from_mm);
    run(Proofs::Prove, |cx| {
        let region = Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
        let at = Frame::new(Point3::ORIGIN, way, first).unwrap();
        extrude(&region, &at, Span::new(from, to), cx).unwrap().body
    })
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, op, cx)).unwrap().body
}

/// A plate from `low` to `high`, its floor and its top each split where asked by the plane through
/// (`x`, 7) that leans by `lean` from square to the wall.
fn plate([low, high]: [f64; 2], [floor, top]: [bool; 2], (x, lean): (f64, f64)) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(lean);
    let u = x * c + 7. * s;
    let mut side = vec![
        [-50., low],
        [u, low],
        [50., low],
        [50., high],
        [u, high],
        [-50., high],
    ];
    if !top {
        side.remove(4);
    }
    if !floor {
        side.remove(1);
    }
    let axes = (Vec3::new(s, -c, 0.), Vec3::new(c, s, 0.));
    prism(&side, axes, [-50., 50.])
}

#[derive(Debug, Clone, Copy)]
enum Part {
    /// A bar with its floor, its top or both split.
    Bar([bool; 2]),
    /// A pocket with its floor split, or the block's top beside it.
    Pocket([bool; 2]),
}

fn body(part: Part, split: (f64, f64)) -> Brep {
    let up = (Vec3::Z, Vec3::X);
    match part {
        Part::Bar(faces) => {
            let bar = prism(&PLAN, up, [-1., 20.]);
            both(&plate([0., HIGH], faces, split), &bar, BooleanOp::Intersect)
        }
        Part::Pocket([floor, top]) => {
            let edge = [[-15., -8.], [15., -8.], [15., 14.], [-15., 14.]];
            let edge = prism(&edge, up, [-9., 20.]);
            let block = plate([-6., HIGH], [false, top], split);
            let block = both(&block, &edge, BooleanOp::Intersect);
            let tool = prism(&PLAN, up, [-1., 30.]);
            let tool = both(
                &plate([0., 20.], [floor, false], split),
                &tool,
                BooleanOp::Intersect,
            );
            both(&block, &tool, BooleanOp::Subtract)
        }
    }
}

/// The wall y = 7 goes `by` along y: the volume right, and what each operation makes in both proof modes.
fn moved(part: Part, split: (f64, f64), by: f64) {
    let what = format!("{part:?} split {split:?} by {by}");
    // The outline is 111. The wall is 9 long, and 4 longer or shorter for each mm it goes.
    let area = 111. + 9. * by - 2. * by * by;
    let (right, sign) = match part {
        Part::Bar(_) => (area * HIGH, 1.),
        Part::Pocket(_) => (30. * 22. * 17. - area * HIGH, -1.),
    };
    let given = body(part, split);
    let wall: Vec<_> = given
        .faces()
        .filter(|f| {
            f.outward_flat().is_some_and(|(p, n)| {
                (n - Vec3::Y * sign).length() < 1e-9 && (p.y - 7.).abs() < 1e-9
            })
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(wall.len(), 1, "{what}");
    let far = Length::from_mm(by * sign);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let offset = run(proofs, |cx| {
            offset_faces(&given, &[(wall[0], far)], Join::Extend, cx)
        });
        let direct = run(proofs, |cx| {
            direct::move_faces(&given, &wall, Motion::Offset(far), cx)
        });
        for (how, made) in [
            ("offset", offset.unwrap().body),
            ("direct", direct.unwrap().body),
        ] {
            let got = run(Proofs::Prove, |cx| {
                let near = RelAccuracy::new(1e-12).unwrap();
                volume(&made, near, cx.scratch, &mut Budget::unlimited(), cx.stop).unwrap()
            });
            assert!(
                (got.value - right).abs() < 1e-7,
                "{what} {how} {proofs:?}: {} for {right}",
                got.value
            );
        }
    }
}

/// The split runs across the wall, at a slant to it, and a resolution beside each of its corners.
const SPLITS: [(f64, f64); 4] = [(-4., 0.), (-3., 0.7), (-1e-5, 0.), (-9. + 1e-5, 0.4)];

#[test]
fn a_bar_with_its_top_in_two_loses_the_wedge_at_the_leaning_wall() {
    for split in SPLITS {
        moved(Part::Bar([false, true]), split, -BY);
    }
}

#[test]
fn a_bar_with_its_floor_in_two_loses_the_wedge_at_the_leaning_wall() {
    for split in SPLITS {
        moved(Part::Bar([true, false]), split, -BY);
    }
}

#[test]
fn a_pocket_with_its_floor_in_two_grows_by_no_more_than_its_wall_goes() {
    for split in SPLITS {
        moved(Part::Pocket([true, false]), split, BY);
    }
}

#[test]
fn a_pocket_beside_a_top_in_two_grows_by_no_more_than_its_wall_goes() {
    for split in SPLITS {
        moved(Part::Pocket([false, true]), split, BY);
    }
}
