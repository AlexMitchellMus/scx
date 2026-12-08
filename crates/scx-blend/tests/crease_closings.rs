// Written for solidcorex. Apache-2.0.
//! PF2092 (pin #27683): a tangent chain stops where the crease between two curved faces
//! closes (`scx_bodyq::crease_closings`, `ChainAngles::stop_where_creases_close`), and
//! `scx_bodyq::cylinders_touch`. The body is the pin's case, two equal tubes mitred: a circle
//! of radius 5 swept up `+z` then along `+x`. The mitre's ellipse lies between the two
//! cylinders, which are tangent where it crosses `y = +-5` (both normals `+-y`). The ellipse
//! is cut there (`scx_local::split_edge`, as SolidCraft cuts it where the crease turns), so
//! its two halves meet at the two closing vertices. On either side of them the crease is
//! convex on one half and concave on the other.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_bodyq::{ChainAngles, crease_closings, crease_turns, cylinders_touch, tangent_edge_chain};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

const R: f64 = 5.0;
const JOIN: f64 = 2.0 * core::f64::consts::PI / 180.0;
const SMOOTH: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// The two closing points: the mitre's ellipse at `y = +-R`.
const CLOSINGS: [[f64; 3]; 2] = [[0.0, R, 20.0], [0.0, -R, 20.0]];

fn doc() -> Document {
    Document::default()
}

/// The edges between two cylinder faces (the mitre's).
fn mitre_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let mut fs: Vec<_> = e.fins().map(|f| f.face).collect();
            fs.sort_unstable();
            fs.dedup();
            fs.len() == 2
                && fs
                    .iter()
                    .all(|&f| matches!(b.face(f).unwrap().surface(), Surface::Cylinder(_)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The parameter of `e` nearest `q`: a scan, then ternary search on the best bracket.
fn nearest(b: &Brep, e: EdgeId, q: Point3) -> Option<(f64, f64)> {
    let EdgeShape::Curve { curve, interval } = b.edge(e)?.shape() else {
        return None;
    };
    let (a, z) = (interval.min(), interval.max());
    let n = 4000;
    let at = |i: usize| a + (z - a) * (i as f64) / (n as f64);
    let d = |t: f64| curve.point(t).distance(q);
    let best = (0..=n).min_by(|&i, &j| d(at(i)).total_cmp(&d(at(j))))?;
    let (mut lo, mut hi) = (at(best.saturating_sub(1)), at((best + 1).min(n)));
    for _ in 0..200 {
        let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(m1) < d(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let t = 0.5 * (lo + hi);
    Some((t, d(t)))
}

/// The two tubes mitred, as swept: the mitre's ellipse is one edge, its seam at `y = +R`.
fn mitred_tubes_uncut() -> Brep {
    let profile = Region::new(
        vec![
            Segment::circle_seamed_at(Point2::ORIGIN, R, Point2::new(0.0, R), Sense::Forward)
                .unwrap(),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let plain = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let path = Path::new(
        &[
            Piece::Line {
                from: Point3::ORIGIN,
                to: Point3::new(0.0, 0.0, 20.0),
            },
            Piece::Line {
                from: Point3::new(0.0, 0.0, 20.0),
                to: Point3::new(20.0, 0.0, 20.0),
            },
        ],
        doc().resolution(),
    )
    .unwrap();
    sweep(
        &profile,
        &plain,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The two tubes mitred, the mitre's ellipse cut at both closing points.
fn mitred_tubes() -> Brep {
    let mut b = mitred_tubes_uncut();
    for q in CLOSINGS.map(Point3::from) {
        if b.vertices().any(|v| v.point().distance(q) <= 1e-9) {
            continue;
        }
        let (e, t) = mitre_edges(&b)
            .into_iter()
            .filter_map(|e| nearest(&b, e, q).map(|(t, d)| (e, t, d)))
            .min_by(|x, y| x.2.total_cmp(&y.2))
            .map(|(e, t, d)| {
                assert!(d < 1e-9, "the mitre passes {q:?}: {d}");
                (e, t)
            })
            .unwrap();
        b = scx_local::split_edge(&b, e, t, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .done
            .body;
    }
    b
}

/// The vertex of `b` at `q`.
fn vertex_at(b: &Brep, q: [f64; 3]) -> scx_brep::VertexId {
    b.vertices()
        .find(|v| v.point().distance(Point3::from(q)) <= 1e-6)
        .unwrap_or_else(|| panic!("no vertex at {q:?}"))
        .id()
}

#[test]
fn the_crease_of_two_mitred_tubes_closes_where_they_are_tangent() {
    let b = mitred_tubes();
    assert_eq!(mitre_edges(&b).len(), 2, "the mitre in two halves");
    let got = crease_closings(&b, SMOOTH, &Stop::new()).unwrap();
    let mut want: Vec<_> = CLOSINGS.iter().map(|&q| vertex_at(&b, q)).collect();
    want.sort_unstable();
    assert_eq!(got, want);
}

/// The pin's `crease_turns` on the mitre as swept: one edge whose ends are the seam at
/// `y = +R`, so the one turn strictly inside it is at `y = -R`, placed and owed.
#[test]
fn the_mitre_turns_over_where_the_tubes_are_tangent() {
    let b = mitred_tubes_uncut();
    let e = mitre_edges(&b);
    assert_eq!(e.len(), 1, "the mitre in one piece");
    let got = crease_turns(&b, e[0], SMOOTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(got.owed, Some(Owed::CreaseTurns));
    assert_eq!(got.turns.len(), 1, "{got:?}");
    let (_, p) = got.turns[0];
    assert!(p.distance(Point3::from(CLOSINGS[1])) < 1e-9, "{p:?}");
    // cut there, each half keeps one side: no turn inside either
    let cut = mitred_tubes();
    for h in mitre_edges(&cut) {
        let t = crease_turns(&cut, h, SMOOTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(t.turns.is_empty(), "{t:?}");
    }
}

/// Between two planes nothing is sampled and nothing is owed; the angle is range-checked.
#[test]
fn a_block_edge_has_no_turns() {
    let b = scx_make::block(
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        [Length::from_mm(3.0); 3],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let e = b.edges().next().unwrap().id();
    let got = crease_turns(&b, e, SMOOTH, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(got.turns.is_empty() && got.owed.is_none());
    assert!(crease_turns(&b, e, 0.0, &mut Budget::unlimited(), &Stop::new()).is_err());
}

/// A block's corners: three plane faces, no crease closes.
#[test]
fn no_crease_closes_on_a_block() {
    let b = scx_make::block(
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        [Length::from_mm(3.0); 3],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert!(
        crease_closings(&b, SMOOTH, &Stop::new())
            .unwrap()
            .is_empty()
    );
}

#[test]
fn an_angle_out_of_range_is_refused() {
    let b = mitred_tubes();
    for a in [0.0, -1.0, core::f64::consts::FRAC_PI_2, f64::NAN] {
        assert!(crease_closings(&b, a, &Stop::new()).is_err(), "{a}");
    }
}

/// The chain from one half of the mitre: with the stop it is that half alone; with one angle
/// and no stop (the pin's `tangent_chain`) the other half runs on from it.
#[test]
fn a_tangent_chain_stops_where_the_crease_closes() {
    let b = mitred_tubes();
    let halves = mitre_edges(&b);
    let walk = |angles: ChainAngles| {
        tangent_edge_chain(
            &b,
            &halves[..1],
            &[],
            angles,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let stopped = walk(ChainAngles {
        join: JOIN,
        smooth: SMOOTH,
        stop_where_creases_close: true,
    });
    assert_eq!(stopped.edges, halves[..1]);
    let on = walk(ChainAngles::one(SMOOTH));
    let mut both = on.edges.clone();
    both.sort_unstable();
    let mut want = halves.clone();
    want.sort_unstable();
    assert_eq!(both, want, "{on:?}");
}

/// Separate join and smooth angles are each range-checked.
#[test]
fn each_chain_angle_is_range_checked() {
    let b = mitred_tubes();
    let e = mitre_edges(&b);
    for (join, smooth) in [(0.0, SMOOTH), (JOIN, 0.0), (JOIN, 2.0)] {
        let r = tangent_edge_chain(
            &b,
            &e[..1],
            &[],
            ChainAngles {
                join,
                smooth,
                stop_where_creases_close: true,
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(r.is_err(), "{join} {smooth}");
    }
}

fn cylinder(origin: [f64; 3], axis: Vec3, x: Vec3, r: f64) -> Cylinder {
    Cylinder::new(
        Frame::new(Point3::from(origin), axis, x).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap()
}

/// The pin's `cylinders_touch`: crossing axes `r1 + r2` or `|r1 - r2|` apart along their
/// common normal touch (within a ten-thousandth of the larger radius); parallel axes never.
#[test]
fn cylinders_touch_where_their_axes_are_their_radii_apart() {
    let z = cylinder([0.0; 3], Vec3::Z, Vec3::X, 5.0);
    // two equal tubes whose axes meet (a mitre): |r1 - r2| = 0 apart
    assert!(cylinders_touch(
        &z,
        &cylinder([0.0; 3], Vec3::X, Vec3::Y, 5.0)
    ));
    // axes crossing 8 apart along y: radii 5 and 3 touch outside, 5 and 13 inside
    assert!(cylinders_touch(
        &z,
        &cylinder([0.0, 8.0, 0.0], Vec3::X, Vec3::Y, 3.0)
    ));
    assert!(cylinders_touch(
        &z,
        &cylinder([0.0, 8.0, 0.0], Vec3::X, Vec3::Y, 13.0)
    ));
    // within 1e-4 of the larger radius, and past it
    assert!(cylinders_touch(
        &z,
        &cylinder([0.0, 8.0 + 4e-4, 0.0], Vec3::X, Vec3::Y, 3.0)
    ));
    assert!(!cylinders_touch(
        &z,
        &cylinder([0.0, 8.0 + 1e-3, 0.0], Vec3::X, Vec3::Y, 3.0)
    ));
    // apart
    assert!(!cylinders_touch(
        &z,
        &cylinder([0.0, 9.0, 0.0], Vec3::X, Vec3::Y, 3.0)
    ));
    // parallel axes: lines of contact, never a point
    assert!(!cylinders_touch(
        &z,
        &cylinder([10.0, 0.0, 0.0], Vec3::Z, Vec3::X, 5.0)
    ));
}
