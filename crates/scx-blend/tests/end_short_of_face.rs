// Written for solidcorex. Apache-2.0.
//! A round whose end rail runs past the end of its end face's edge, where that face runs on
//! smoothly into a round rising over it (pin #3462, `fit_size::end_short_of_its_face`): the
//! slot beside a rounded riser, against scx's closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn blended(case: &str, b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p` (the edges
/// sought are lines), `p` not at either end.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// #3462's part: a 16 x 5 x 8 box with a 3 x 5 x 2.5 riser on its top, the riser's foot
/// facing -x rounded 2 (concave, from x = -10), then a slot cut open to the front face
/// (y = 48) whose wall x = -10.4505 leaves a flat strip of top 0.4505 wide before that round.
/// With `square_foot` the foot is left sharp, so the strip runs on flat to x = -8.
fn slot_beside_a_rounded_riser(square_foot: bool) -> Brep {
    let b = block([-16.0, 43.0, 0.0], [16.0, 5.0, 8.0]);
    let riser = block([-8.0, 43.0, 8.0], [3.0, 5.0, 2.5]);
    let mut b = with_cx(|cx| boolean(&b, &riser, BooleanOp::Union, cx))
        .unwrap()
        .body;
    if !square_foot {
        let foot = edge_at(&b, [-8.0, 45.5, 8.0]);
        b = blended(
            "foot",
            &b,
            vec![foot],
            Size::Radius(mm(2.0)),
            Section::Circle,
        );
    }
    let slot = block([-12.4505, 45.5, -1.0], [2.0, 3.5, 10.0]);
    with_cx(|cx| boolean(&b, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// #3462: the round on the slot wall's front edge (x = -10.4505, y = 48, z 0 to 8) has its
/// top end on the strip of flat top, whose edge on the front face is 0.4505 long and ends at
/// W = (-10, 48, 8), where the strip runs on smoothly into the concave foot round rising over
/// it. Past a radius of 0.4505 the front rail crosses that edge's line past W, at R, inside the
/// front face's lobe under the foot round. scx ends it there (`crate::turned_back`, the pin's
/// #15767 end): the round is cut by the strip's plane z = 8 from the other rail's end to R, and
/// a cap edge from R to W bounds the lobe. So every radius takes the round's section
/// (1 - pi/4) r^2 along the edge's height 8, and the foot round above z = 8 stays whole; with
/// the foot left square (no rising face) the same.
///
/// The pin ends the rail on the foot round's edge and cuts the foot round with the round's
/// cylinder too (#23834), taking off a sliver more: 1.717029418 at r = 1 against scx's
/// 1.716814693 (the sliver 2.147e-4), 2.5e-9 more at 0.5. Its #15767 end is off here only because it
/// proves no circle clear of the segment from W to R, and the front face's edge at W is the
/// foot round's arc. On a spline edge, as in #15767, it builds scx's end
/// (`docs/12-solidcore-bugs.md`, `turned-back-end-by-curve-kind`). Both are sound solids.
#[test]
fn a_round_whose_end_rail_runs_past_its_end_faces_edge_ends_on_the_end_faces_plane() {
    let removed = |r: f64| (1.0 - core::f64::consts::FRAC_PI_4) * r * r * 8.0;
    for (square_foot, rs) in [(false, &[0.45, 0.5, 1.0][..]), (true, &[0.5, 1.0][..])] {
        let b = slot_beside_a_rounded_riser(square_foot);
        let before = vol(&b);
        let e = edge_at(&b, [-10.4505, 48.0, 4.0]);
        for &r in rs {
            let case = format!("square foot {square_foot} r {r}");
            let made = blended(&case, &b, vec![e], Size::Radius(mm(r)), Section::Circle);
            assert_eq!(class(&made), Class::Solid, "{case}");
            let took = before - vol(&made);
            assert!(
                (took - removed(r)).abs() < 1e-8,
                "{case}: took {took}, want {}",
                removed(r)
            );
        }
    }
}
