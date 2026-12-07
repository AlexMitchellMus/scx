// Written for solidcorex. Apache-2.0.
//! A cylinder and a ring torus at a swept corner (row PF1723, SolidCraft's sweep of a circle
//! round a corner into an arc out of the corner's plane): the line run's wall, a cylinder of
//! radius 2 along `x`, against the arc run's tube, radius 2 about a centre circle of radius 10
//! whose axis is the `x` axis raised by 10. The axes are parallel and the tube's inner
//! equator touches the cylinder at the corner, so the curves cross themselves there: two
//! tangent nodes at `(20, 0, +-2)`. The surfaces and boxes are those the corner's union asks.
//! The closed form (`general::tube`) answers in either order of the operands.
//!
//! In the corner's plane (the arc about `z`, centre `(10, 0, 0)`) the line run's axis passes
//! through the tube's centre square to its axis: the curves are the cylinder against the
//! parabolic cylinders `rho - 10 = +-y`, crossing at tangent nodes `(20, 0, +-2)` (and
//! `(0, 0, +-2)`, outside the tube's quarter turn).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::{CurveBound, End, Ends, NodeKind, OnSurface, Traced, intersect};
use scx_surface::{Cylinder, Surface, Torus};

fn ex(a: f64, b: f64, c: f64, d: f64) -> Extent2d {
    Extent2d::from_bounds(a, b, c, d).unwrap()
}

/// The line run's wall over the run and its lead.
fn wall() -> (Surface, Extent2d) {
    let c = Cylinder::new(
        Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (Surface::Cylinder(c), ex(0.0, 0.0, 12.566370614359172, 22.0))
}

/// The arc run's tube over its quarter turn, a rounding past its start.
fn tube() -> (Surface, Extent2d) {
    let t = Torus::new(
        Frame::new(Point3::new(20.0, 0.0, 10.0), Vec3::X, -Vec3::Z).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Torus(t),
        ex(-0.0014793443188034776, 0.0, 0.25, 1.0),
    )
}

/// The arc run's tube in the corner's plane, over its quarter turn a rounding past its
/// start.
fn flat_tube() -> (Surface, Extent2d) {
    let t = Torus::new(
        Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Torus(t),
        ex(-0.0014793443188034776, 0.0, 0.25, 1.0),
    )
}

fn traced(torus_first: bool) -> Traced {
    traced_with(tube(), torus_first, 1e-5)
}

/// The pair asked at the resolution `1e-5`, each branch within `within`.
fn traced_with(tube: (Surface, Extent2d), torus_first: bool, within: f64) -> Traced {
    let ((a, ae), (b, be)) = if torus_first {
        (tube, wall())
    } else {
        (wall(), tube)
    };
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let acc = |mm: f64| Accuracy::new(Length::from_mm(mm)).unwrap();
    let accs = if torus_first {
        [acc(1.1066519668199048e-6), acc(0.0)]
    } else {
        [acc(0.0), acc(1.1066519668199048e-6)]
    };
    intersect(
        &a,
        &ae,
        &b,
        &be,
        accs,
        res,
        Length::from_mm(within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("torus first {torus_first}: {e:?}"))
}

/// The distances of `p` from the cylinder and from the torus.
fn off(p: [f64; 3]) -> [f64; 2] {
    let [x, y, z] = p;
    let cyl = (hypot(y, z) - 2.0).abs();
    let rho = hypot(y, z - 10.0);
    let tor = (hypot(rho - 10.0, x - 20.0) - 2.0).abs();
    [cyl, tor]
}

/// The distances of `p` from the cylinder and from the in-plane torus.
fn flat_off(p: [f64; 3]) -> [f64; 2] {
    let [x, y, z] = p;
    let cyl = (hypot(y, z) - 2.0).abs();
    let rho = hypot(x - 10.0, y);
    let tor = (hypot(rho - 10.0, z) - 2.0).abs();
    [cyl, tor]
}

/// The pair's nodes, branches and certificates, as both tests check them.
fn checked(
    t: &Traced,
    off: fn([f64; 3]) -> [f64; 2],
    nodes: &[Point3],
    within: f64,
) -> (usize, usize) {
    assert!(t.owed.is_none(), "{:?}", t.owed);
    assert!(t.coincident.is_empty() && t.touches.is_empty());
    let crossing: Vec<Point3> = t
        .nodes
        .iter()
        .filter(|n| n.kind == NodeKind::Crossing)
        .map(|n| n.point)
        .collect();
    assert_eq!(crossing.len(), nodes.len(), "{:?}", t.nodes);
    for q in nodes {
        assert!(
            crossing.iter().any(|p| (*p - *q).length() <= 1e-12),
            "{q:?} {crossing:?}"
        );
    }
    for b in &t.branches {
        let CurveBound::ToIntersection(to) = b.certificate.curve else {
            panic!("{:?}", b.certificate)
        };
        let on = b.certificate.on_surface.map(|o| match o {
            OnSurface::Within(l) => l.mm(),
            other @ OnSurface::Exact => panic!("{other:?}"),
        });
        assert!(
            to.mm() <= within && on.iter().all(|o| *o <= within),
            "{:?}",
            b.certificate
        );
        let c = &b.curve;
        for w in c.knots().windows(2) {
            let p = c.point(w[0], scx_nurbs::Approach::Above).unwrap();
            let [dc, dt] = off(p);
            assert!(dc <= 1e-12 && dt <= 1e-12, "{p:?} {dc} {dt}");
        }
        if let Ends::Open { start, end } = b.ends {
            for e in [start, end] {
                if let End::Node(i) = e {
                    assert!(i < t.nodes.len());
                }
            }
        }
    }
    (t.branches.len(), t.nodes.len())
}

/// PF1723 slice 2: in the corner's plane the general method refused at the tangent node
/// (`Unresolved` at `(20, 0, 2)`); the square-axes closed form answers in either order.
#[test]
fn a_cylinder_through_a_torus_s_centre_square_to_its_axis_meets_it_in_closed_form() {
    let nodes = [Point3::new(20.0, 0.0, 2.0), Point3::new(20.0, 0.0, -2.0)];
    let counts: Vec<(usize, usize)> = [true, false]
        .into_iter()
        .map(|first| {
            checked(
                &traced_with(flat_tube(), first, 1e-5),
                flat_off,
                &nodes,
                1e-5,
            )
        })
        .collect();
    assert_eq!(counts[0], counts[1], "{counts:?}");
    // four pieces leave the nodes into the quarter turn: each node's two curves on the turn's
    // side
    assert!(counts[0].0 >= 4, "{counts:?}");
}

/// The check asks the pair within a sixteenth of its allowance (`scx-check` cross.rs
/// `WITHIN`), under the vertices' residual over the normals' sine beside the nodes: the
/// closed form still answers there, its spans beside a node bounded by the curves'
/// smoothness in the cylinder's angle (`general::tube` "Beside a node"), where it fell to
/// the general method, whose answer claimed about 2e-3.
#[test]
fn the_square_closed_form_meets_the_check_s_bar_beside_its_nodes() {
    let within = 1e-5 / 16.0;
    let nodes = [Point3::new(20.0, 0.0, 2.0), Point3::new(20.0, 0.0, -2.0)];
    for first in [true, false] {
        checked(
            &traced_with(flat_tube(), first, within),
            flat_off,
            &nodes,
            within,
        );
    }
}

/// The same out of the corner's plane, axes parallel (PF1723 slice 3): beside the tangent
/// nodes the signed root is smooth, so the spans there are bounded by its second
/// derivative (`general::tube` "Beside a node"), where the check's pair fell to the general
/// method and landed at its allowance.
#[test]
fn the_parallel_closed_form_meets_the_check_s_bar_beside_its_nodes() {
    let within = 1e-5 / 16.0;
    let nodes = [Point3::new(20.0, 0.0, 2.0), Point3::new(20.0, 0.0, -2.0)];
    for first in [true, false] {
        checked(&traced_with(tube(), first, within), off, &nodes, within);
    }
}

/// Before PF1723 the closed form bounded each surface over the other's box when the torus
/// came second, found no bound for the cylinder over the torus's turns, and left the pair to
/// the general method, which refused at the tangent nodes.
#[test]
fn a_cylinder_and_a_torus_on_parallel_axes_meet_in_closed_form_in_either_order() {
    let counts: Vec<(usize, usize)> = [true, false]
        .into_iter()
        .map(|first| {
            let t = traced(first);
            assert!(t.owed.is_none(), "{:?}", t.owed);
            assert!(t.coincident.is_empty() && t.touches.is_empty());
            // the two tangent nodes, exactly
            let crossing: Vec<Point3> = t
                .nodes
                .iter()
                .filter(|n| n.kind == NodeKind::Crossing)
                .map(|n| n.point)
                .collect();
            assert_eq!(crossing.len(), 2, "{:?}", t.nodes);
            for z in [2.0, -2.0] {
                assert!(
                    crossing
                        .iter()
                        .any(|p| (*p - Point3::new(20.0, 0.0, z)).length() <= 1e-12),
                    "{crossing:?}"
                );
            }
            for b in &t.branches {
                let CurveBound::ToIntersection(to) = b.certificate.curve else {
                    panic!("{:?}", b.certificate)
                };
                let on = b.certificate.on_surface.map(|o| match o {
                    OnSurface::Within(l) => l.mm(),
                    other @ OnSurface::Exact => panic!("{other:?}"),
                });
                assert!(
                    to.mm() <= 1e-5 && on.iter().all(|o| *o <= 1e-5),
                    "{:?}",
                    b.certificate
                );
                // every polyline vertex is a point of the closed form
                let c = &b.curve;
                let k = c.knots();
                for w in k.windows(2) {
                    let p = c.point(w[0], scx_nurbs::Approach::Above).unwrap();
                    let [dc, dt] = off(p);
                    assert!(dc <= 1e-12 && dt <= 1e-12, "{p:?} {dc} {dt}");
                }
                if let Ends::Open { start, end } = b.ends {
                    for e in [start, end] {
                        if let End::Node(i) = e {
                            assert!(i < t.nodes.len());
                        }
                    }
                }
            }
            (t.branches.len(), t.nodes.len())
        })
        .collect();
    assert_eq!(counts[0], counts[1], "{counts:?}");
}

/// The vertices of each branch of `t`.
fn vertex_counts(t: &Traced) -> Vec<usize> {
    t.branches
        .iter()
        .map(|b| b.curve.knots().len().saturating_sub(2))
        .collect()
}

/// SD122: the closed form's pcurve spans are held by the quadrics' own second-partial
/// bounds (a turn's arcs' second rate times the radii), not by their NURBS forms' hulls,
/// which gave the whole-turn cylinder 6412 where about `1.11 / r_k` holds, so the branches
/// carried 1.4k to 10k vertices at the union's bar (5k for square axes) and 14.5k at the
/// check's. Now at most 836 (parallel) and 951 (square), and 2359 and 2683 at the check's
/// bar: polylines, where the general method's cubic answers carry 120 to 260.
#[test]
fn the_closed_forms_branches_carry_few_vertices() {
    let cases = [
        ("parallel", traced_with(tube(), true, 1e-5)),
        ("parallel", traced_with(tube(), false, 1e-5)),
        (
            "parallel at the check's bar",
            traced_with(tube(), true, 1e-5 / 16.0),
        ),
        (
            "parallel at the check's bar",
            traced_with(tube(), false, 1e-5 / 16.0),
        ),
        ("square", traced_with(flat_tube(), true, 1e-5)),
        ("square", traced_with(flat_tube(), false, 1e-5)),
        (
            "square at the check's bar",
            traced_with(flat_tube(), true, 1e-5 / 16.0),
        ),
        (
            "square at the check's bar",
            traced_with(flat_tube(), false, 1e-5 / 16.0),
        ),
    ];
    let counts: Vec<(&str, Vec<usize>)> =
        cases.iter().map(|(n, t)| (*n, vertex_counts(t))).collect();
    eprintln!("{counts:?}");
    for (name, c) in &counts {
        let most = if name.ends_with("bar") { 3000 } else { 1000 };
        assert!(c.iter().all(|n| *n <= most), "{name}: {c:?}");
    }
}
