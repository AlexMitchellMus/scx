// Written for solidcorex. Apache-2.0.
//! `blend::identify` and `blend::remove` (research 78 LO6) on extruded and revolved bodies,
//! held to closed-form volumes. Round trips through `scx_blend::blend` are in scx-blend's
//! tests (this crate sits below it).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

use core::f64::consts::PI;

use common::{class, doc, mm, plain, with_cx};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::blend::{
    FilletChain, Identified, NotAFillet, Recognised, RoundKind, identify, remove,
};
use scx_make::{Span, Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn ident(b: &Brep, f: FaceId) -> Recognised<FilletChain> {
    with_cx(|cx| identify(b, f, cx)).unwrap()
}

fn found(b: &Brep, f: FaceId) -> FilletChain {
    match ident(b, f) {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("face {f:?} not a fillet: {why:?}"),
    }
}

fn why(b: &Brep, f: FaceId) -> NotAFillet {
    match ident(b, f) {
        Recognised::Found(c) => panic!("face {f:?} read as a fillet: {c:?}"),
        Recognised::NotRecognised { why } => why,
    }
}

/// Removes `chains`, holds the result to `want`, a solid and the same bytes on a second run.
fn removed(b: &Brep, chains: &[FilletChain], want: f64) -> Brep {
    let done = with_cx(|cx| remove(b, chains, cx)).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = with_cx(|cx| remove(b, chains, cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(
    segs: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let region = Region::new(segs, holes, doc().resolution()).unwrap();
    scx_make::extrude(&region, &plain(), Span::new(mm(0.0), mm(h)), &doc()).unwrap()
}

/// The 10 mm cube with its vertical edge at `(10, 10)` rounded at `r`; the round is wall 2.
fn rounded_cube(r: f64) -> scx_make::Made<scx_make::ExtrudeFaces> {
    extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 10.0 - r)),
            Segment::arc(
                p(10.0 - r, 10.0 - r),
                p(10.0, 10.0 - r),
                p(10.0 - r, 10.0),
                Sense::Forward,
            ),
            Segment::line(p(10.0 - r, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
        10.0,
    )
}

#[test]
fn a_cube_edge_round_is_one_open_chain_and_removing_it_restores_the_cube() {
    let m = rounded_cube(2.0);
    let round = m.faces.walls[0][2];
    let chain = found(&m.body, round);
    assert_eq!(chain.faces(), &[round]);
    assert_eq!(chain.kinds(), &[RoundKind::Cylinder]);
    assert!(!chain.closed());
    assert_eq!(chain.how(), Identified::ByPredicate);
    let cube = removed(&m.body, &[chain], 1000.0);
    assert_eq!(counts(&cube), [6, 12, 8]);
}

#[test]
fn planes_are_not_fillets() {
    let m = rounded_cube(2.0);
    for f in [
        m.faces.start,
        m.faces.end,
        m.faces.walls[0][0],
        m.faces.walls[0][3],
    ] {
        assert_eq!(why(&m.body, f), NotAFillet::Kind);
    }
}

#[test]
fn a_concave_round_in_an_l_is_removed_back_to_the_sharp_l() {
    // The L of 10 x 10 less the 6 x 6 square at (4, 4), its inner corner rounded at 1.
    let r = 1.0;
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 4.0)),
            Segment::line(p(10.0, 4.0), p(4.0 + r, 4.0)),
            Segment::arc(
                p(4.0 + r, 4.0 + r),
                p(4.0 + r, 4.0),
                p(4.0, 4.0 + r),
                Sense::Reversed,
            ),
            Segment::line(p(4.0, 4.0 + r), p(4.0, 10.0)),
            Segment::line(p(4.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
        5.0,
    );
    let round = m.faces.walls[0][3];
    let chain = found(&m.body, round);
    assert_eq!(chain.faces(), &[round]);
    assert!(!chain.closed());
    removed(&m.body, &[chain], 64.0 * 5.0);
}

#[test]
fn a_slot_end_is_a_full_round_not_a_fillet() {
    // The 10 x 4 slot: two half discs of radius 2 joined by lines.
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(10.0, 2.0), p(10.0, 0.0), p(10.0, 4.0), Sense::Forward),
            Segment::line(p(10.0, 4.0), p(0.0, 4.0)),
            Segment::arc(p(0.0, 2.0), p(0.0, 4.0), p(0.0, 0.0), Sense::Forward),
        ],
        vec![],
        3.0,
    );
    for f in [m.faces.walls[0][1], m.faces.walls[0][3]] {
        assert!(
            matches!(why(&m.body, f), NotAFillet::FullRound { .. }),
            "{f:?}"
        );
    }
}

#[test]
fn a_round_hole_wall_is_not_a_fillet() {
    let n = 4;
    let ring: Vec<Segment> = (0..n)
        .map(|k| {
            let a = |k: usize| 2.0 * PI * k as f64 / n as f64;
            let at = |t: f64| {
                p(
                    5.0 + 2.0 * scx_num::fmath::cos(t),
                    5.0 + 2.0 * scx_num::fmath::sin(t),
                )
            };
            Segment::arc(p(5.0, 5.0), at(a(k)), at(a(k + 1)), Sense::Forward)
        })
        .collect();
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
            Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![ring],
        3.0,
    );
    for &f in &m.faces.walls[1] {
        // Its edges along the axis join quarters of one cylinder: none is a rail.
        assert_eq!(why(&m.body, f), NotAFillet::NoRails);
    }
}

/// The revolve's frame: its region's `y` (the axis) along the world's z.
fn upright() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn wall(w: &Wall) -> FaceId {
    match w {
        Wall::Face(f) => *f,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_boss_base_torus_is_a_closed_ring_and_removing_it_restores_the_sharp_boss() {
    // A disc of radius 10 and height 2, a boss of radius 3 to height 6, the base rounded at 1.
    let region = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 2.0)),
            Segment::line(p(10.0, 2.0), p(4.0, 2.0)),
            Segment::arc(p(4.0, 3.0), p(4.0, 2.0), p(3.0, 3.0), Sense::Reversed),
            Segment::line(p(3.0, 3.0), p(3.0, 6.0)),
            Segment::line(p(3.0, 6.0), p(0.0, 6.0)),
            Segment::line(p(0.0, 6.0), p(0.0, 0.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let m = scx_make::revolve(&region, &upright(), Turn::Full, &doc()).unwrap();
    let torus = wall(&m.faces.walls[0][3]);
    let chain = found(&m.body, torus);
    assert_eq!(chain.faces(), &[torus]);
    assert_eq!(chain.kinds(), &[RoundKind::Torus]);
    assert!(chain.closed());
    let cyl = wall(&m.faces.walls[0][4]);
    assert!(!matches!(ident(&m.body, cyl), Recognised::Found(_)));
    // Removed: the boss stands sharp on the disc.
    let back = removed(&m.body, &[chain], 200.0 * PI + 36.0 * PI);
    assert_eq!(back.faces().len(), 5);
}
