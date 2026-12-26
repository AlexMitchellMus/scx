// Written for solidcorex. Apache-2.0.
//! A round in a corner moved alone, its two walls left where they are (PF9505). Its material lies
//! between the arc and the corner, so it is no bore opened into a notch: closing it and cutting
//! the circle again took the fillet away and left a groove in each wall.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3 as P, Vec3 as V};
use scx_offset::OffsetError;
use scx_offset::direct::replace_faces;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

type At = [f64; 2];

/// The section's frame, turned about the prism's axis.
fn frame(degrees: f64) -> Frame {
    let a = degrees.to_radians();
    Frame::new(P::ORIGIN, V::Z, V::X * cos(a) + V::Y * sin(a)).unwrap()
}

/// A prism 20 long over straight runs through `points`, then the arc about `centre` from the last
/// point back to the first.
fn prism(points: &[At], (centre, sense): (At, Sense), turn: f64, cx: &mut Cx<'_>) -> Brep {
    let p = |q: At| Point2::new(q[0], q[1]);
    let mut outer: Vec<_> = points
        .array_windows()
        .map(|&[a, b]| Segment::line(p(a), p(b)))
        .collect();
    let (first, last) = (points[0], points[points.len() - 1]);
    outer.push(Segment::arc(p(centre), p(last), p(first), sense));
    let region = Region::new(outer, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(20.));
    scx_make::extrude(&region, &frame(turn), span, cx)
        .unwrap()
        .body
}

/// An L about the corner (10, 10), its inside edge rounded by `r`: 17200 with the edge sharp.
fn notch(r: f64, turn: f64, cx: &mut Cx<'_>) -> Brep {
    let c = 10. - r;
    let points = [
        [10., c],
        [10., -10.],
        [20., -10.],
        [20., 32.],
        [-10., 32.],
        [-10., 10.],
        [c, 10.],
    ];
    prism(&points, ([c, c], Sense::Reversed), turn, cx)
}

/// A block of 20, its edge at (10, 10) rounded by `r`.
fn block(r: f64, turn: f64, cx: &mut Cx<'_>) -> Brep {
    let c = 10. - r;
    let points = [[c, 10.], [-10., 10.], [-10., -10.], [10., -10.], [10., c]];
    prism(&points, ([c, c], Sense::Forward), turn, cx)
}

/// The one round face, moved by `by` in the section with nothing else.
fn moved(b: &Brep, by: At, turn: f64, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    let f = frame(turn);
    let v = f.x().as_vec() * by[0] + f.y().as_vec() * by[1];
    let round = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let mut rounds = b.faces().filter(|&f| round(f)).map(scx_brep::Face::id);
    let id: FaceId = rounds.next().unwrap();
    assert!(rounds.next().is_none());
    let to = b.face(id).unwrap().surface();
    let to = to.transformed(&Affine::translation(v)).unwrap().0;
    replace_faces(b, &[(id, to)], cx).map(|d| d.body)
}

fn holds(b: &Brep, want: f64, what: &str, cx: &mut Cx<'_>) {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = volume(b, accuracy, &mut scratch, &mut budget, &Stop::new()).unwrap();
    assert!(
        (got.value - want).abs() < 1e-7,
        "{what}: {} for {want}",
        got.value
    );
    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        full.is_clean() && full.class == scx_check::Class::Solid,
        "{what}"
    );
}

/// The integral of the circle's height over 0..x.
fn under(r: f64, x: f64) -> f64 {
    (x * (r * r - x * x).max(0.).sqrt() + r * r * asin(x / r)) / 2.
}

/// The area between the circle and the corner, the walls at `d` and `e` from its centre.
fn corner(r: f64, [d, e]: At) -> f64 {
    let a = (r * r - d * d).max(0.).sqrt();
    d * (e - a) - (under(r, e) - under(r, a))
}

#[test]
fn a_fillet_moved_alone_keeps_its_material() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // the last two are uneven: solidcore takes the wrong crossing at (0.5, 2)
    let ways = [
        [0.001, 0.001],
        [0.1, 0.1],
        [0.5, 0.5],
        [1., 1.],
        [0.1, 0.],
        [0., 3.],
        [0.02, 0.3],
        [0.5, 2.],
    ];
    for turn in [0., 37.] {
        for by in ways {
            for r in [4., 8.] {
                let what = format!("r {r} by {by:?} turned {turn}");
                let left = 20. * corner(r, by.map(|m| r - m));
                let got = moved(&notch(r, turn, cx), by, turn, cx).unwrap();
                holds(&got, 17200. + left, &what, cx);
                let got = moved(&block(r, turn, cx), by, turn, cx).unwrap();
                holds(&got, 8000. - left, &what, cx);
            }
        }
    }
    // the values the row was filed with
    for (d, want) in [(0.1, 17255.248763), (0.5, 17219.833534), (1., 17201.202468)] {
        assert!((17200. + 20. * corner(4., [4. - d; 2]) - want).abs() < 1e-6);
    }
}

/// A second move starts where the walls already cut the round.
#[test]
fn a_moved_fillet_moves_again_and_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let once = moved(&notch(4., 0., cx), [0.5, 0.5], 0., cx).unwrap();
    let further = moved(&once, [0.3, 0.1], 0., cx).unwrap();
    holds(
        &further,
        17200. + 20. * corner(4., [3.2, 3.4]),
        "further",
        cx,
    );
    let back = moved(&once, [-0.4, -0.4], 0., cx).unwrap();
    holds(&back, 17200. + 20. * corner(4., [3.9, 3.9]), "back", cx);
}

/// Off both walls, used up in the corner, or past a wall: no fillet is left to build, and it does
/// not go without a word.
#[test]
fn a_round_that_no_longer_joins_its_walls_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let off = [[-0.001; 2], [-0.5; 2], [-3.; 2], [0.1, -0.1]];
    let gone = [[1.2; 2], [3.; 2], [8., 0.], [2., 8.]];
    for by in off.into_iter().chain(gone) {
        for b in [notch(4., 0., cx), block(4., 0., cx)] {
            assert!(moved(&b, by, 0., cx).is_err(), "{by:?}");
        }
    }
}

/// A bore of 4 about (8, 6) in the L: it touches one wall, cuts the other, and leaves the piece of
/// their corner behind it. Closed and cut again it would lose that piece.
#[test]
fn a_bore_with_the_corner_behind_it_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let points = [
        [10., 6. - f64::sqrt(12.)],
        [10., -10.],
        [20., -10.],
        [20., 32.],
        [-10., 32.],
        [-10., 10.],
        [8., 10.],
    ];
    let b = prism(&points, ([8., 6.], Sense::Reversed), 0., cx);
    for by in [[0.1, 0.], [-0.5, -0.5], [0.3, 0.3]] {
        assert!(moved(&b, by, 0., cx).is_err(), "{by:?}");
    }
}

/// A bore that took the corner of a block, both walls cut, is still moved as a bore.
#[test]
fn a_bore_opened_at_a_corner_still_moves() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, c) = (4., 8.);
    let h = f64::sqrt(r * r - 4.);
    let points = [
        [c - h, 10.],
        [-10., 10.],
        [-10., -10.],
        [10., -10.],
        [10., c - h],
    ];
    let b = prism(&points, ([c, c], Sense::Reversed), 0., cx);
    for by in [[0.01, 0.], [-0.5, 0.], [0.3, 0.7], [1., 1.]] {
        // the disc less its two caps past the walls; what is past both is in both caps
        let d = by.map(|m| 10. - c - m);
        let cap = |d: f64| r * r * acos(d / r) - d * (r * r - d * d).sqrt();
        let end = (r * r - d[1] * d[1]).sqrt();
        let both = under(r, end) - under(r, d[0]) - d[1] * (end - d[0]);
        let bite = PI * r * r - cap(d[0]) - cap(d[1]) + both;
        let got = moved(&b, by, 0., cx).unwrap();
        holds(&got, 8000. - 20. * bite, &format!("{by:?}"), cx);
    }
}

/// A slot 4 wide, its bottom at 5: a half round of radius 2 the sides touch, or a bore of radius 3
/// they run into.
fn slot(r: f64, cx: &mut Cx<'_>) -> Brep {
    let foot = 5. + f64::sqrt(r * r - 4.);
    let points = [
        [-2., foot],
        [-2., 20.],
        [-20., 20.],
        [-20., -10.],
        [20., -10.],
        [20., 20.],
        [2., 20.],
        [2., foot],
    ];
    prism(&points, ([0., 5.], Sense::Reversed), 0., cx)
}

/// The round end of a slot moves along it. The bore of a keyhole is refused: its sides never meet,
/// so it can't be closed and cut again.
#[test]
fn the_end_of_a_slot_moves_along_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for up in [-4., -0.5, 0.5, 4.] {
        let got = moved(&slot(2., cx), [0., up], 0., cx).unwrap();
        let want = 20. * (1200. - 2. * PI - 4. * (15. - up));
        holds(&got, want, &format!("{up}"), cx);
        assert!(moved(&slot(3., cx), [0., up], 0., cx).is_err(), "{up}");
    }
}
