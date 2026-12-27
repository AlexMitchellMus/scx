// Written for solidcorex. Apache-2.0.
//! What a ball and a rod touching inside it share, turned (row `PF10173`). The rod's axis stands
//! `R - r` from the ball's centre, so the two walls touch at one point and cross in a figure of
//! eight through it. A turn rounds that distance by some 1e-12 mm, and the section then passes the
//! point at up to `sqrt(2 R g)`, 2e-4 mm for a ball of 10 m. The Full check answers such a pair as
//! the one that touches, with what that leaves open bounded: every pose is decided for about the
//! work of the body as built, and what does cross beside the touch is still found.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexId,
    VertexRecord, compound,
};
use scx_check::{Finding, Findings, Scope, check, faces_cross_pairs, faces_touch_pairs};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Sphere, Surface};
use scx_testkit::bodies::made;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, 0.0, z), Z, X).unwrap()
}

/// The ball of `big` about the origin.
fn ball(big: f64) -> Brep {
    made::sphere(&at(0.0, 0.0), mm(big), &Document::default())
        .unwrap()
        .body
}

/// The rod of `r` along z, its axis at `x`, between the heights `-h` and `h`.
fn rod(x: f64, r: f64, h: f64) -> Brep {
    made::cylinder(&at(x, -h), mm(r), mm(2.0 * h), &Document::default())
        .unwrap()
        .body
}

fn shared(big: f64, r: f64) -> Brep {
    let doc = Document::default();
    boolean(
        &ball(big),
        &rod(big - r, r, 1.5 * big),
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn moved(body: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

fn full(body: &Brep) -> Findings {
    let doc = Document::default();
    check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap()
}

/// The turn of the 3-4-5 and 7-24-25 triangles, then a move by `to`.
fn askew(to: [f64; 3]) -> Affine {
    let [x, y, z] = to;
    Affine::from_axes(
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.224, 0.168, 0.96),
        Vec3::new(0.768, -0.576, 0.28),
        Point3::new(x, y, z),
    )
}

fn about(axis: Vec3, angle: f64) -> Affine {
    Affine::rotation(Point3::new(0.0, 0.0, 0.0), axis, angle).unwrap()
}

#[test]
fn a_turned_ball_and_rod_are_checked_for_the_work_of_the_unturned() {
    let far = [100_000.0, -200_000.0, 50_000.0];
    let poses = [
        ("turned", askew([0.0; 3])),
        ("turned far out", askew(far)),
        ("30 degrees", about(Z, 30f64.to_radians())),
        ("about x", about(X, 0.9)),
        ("1.7e-9", about(Z, 1.7e-9)),
        ("1e-6", about(Y, 1e-6)),
        ("1e-3", about(Vec3::new(1.0, 2.0, 3.0), 1e-3)),
        (
            "mirrored",
            Affine::reflection(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, -2.0)).unwrap(),
        ),
    ];
    for (big, r, poses) in [(10_000.0, 5000.0, &poses[..]), (10.0, 5.0, &poses[..2])] {
        let built = shared(big, r);
        let before = full(&built);
        assert!(
            before.is_clean(),
            "{:?} {:?}",
            before.list,
            before.undecided
        );
        for (name, by) in poses {
            let after = full(&moved(&built, by));
            assert!(
                after.is_clean(),
                "R {big}, {name}: {:?} {:?}",
                after.list,
                after.undecided
            );
            assert!(
                after.spent.work <= 2 * before.spent.work,
                "R {big}, {name}: {} units, {} unturned",
                after.spent.work,
                before.spent.work
            );
        }
    }
}

/// A whole ball and a short rod inside it that touch at one point, laid in one body as they are:
/// their walls cross either side of the touch, up to the rod's rims. No edge lies along the
/// crossing, so the pair is found, turned or not, and with the rod further in or out by more than
/// the touch is read for. A rod 0.2 high stands within the tolerance of the ball all along: any
/// finding will do there, shells that touch among them.
#[test]
fn walls_that_cross_beside_the_touch_are_found() {
    let doc = Document::default();
    let big = 10_000.0;
    for off in [0.0, 2e-12, -2e-12, 1e-10, 1e-8, -1e-8, 1e-6] {
        for h in [1.0, 0.1] {
            let (a, b) = (ball(big), rod(5000.0 + off, 5000.0, h));
            let (both, _) = compound(&[&a, &b], &doc).unwrap();
            for by in [about(Z, 0.0), askew([0.0; 3])] {
                let found = full(&moved(&both, &by));
                let crosses = |f: &Finding| matches!(f, Finding::FacesCross { .. });
                assert!(
                    found.list.iter().any(|f| h < 1.0 || crosses(f)),
                    "off {off}, height {h}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
            }
        }
    }
}

/// The curve `c` pushed off by up to some half of `by` between the parameters `a` and `b` and
/// nowhere else, as smooth as it was: one control point of a spline over that stretch alone moves.
fn bumped(c: &NurbsCurve<3>, [a, b]: [f64; 2], by: Vec3) -> NurbsCurve<3> {
    let p = c.degree();
    let mut fine = c.clone();
    for i in 0..=p + 1 {
        let t = a + (b - a) * i as f64 / (p + 1) as f64;
        fine = fine.insert_knot(t, 1).unwrap();
    }
    let k = fine.knots().iter().position(|&t| t == a).unwrap();
    assert_eq!(fine.knots()[k + p + 1], b);
    let mut points = fine.points().to_vec();
    for (x, d) in points[k].iter_mut().zip([by.x, by.y, by.z]) {
        *x += d;
    }
    let knots = KnotVector::new(p, fine.knots().to_vec()).unwrap();
    NurbsCurve::new(knots, points, fine.weights().map(<[f64]>::to_vec)).unwrap()
}

/// An edge of the turned body pushed off the crossing beside the touch, between two distances from
/// it: off the walls and along them inside the ball the touch is read for, and along them farther
/// out. None is passed for the crossing the walls make: the pair is found or left open.
#[test]
fn an_edge_that_leaves_the_crossing_near_the_touch_is_found() {
    let doc = Document::default();
    let (big, by) = (10_000.0, askew([0.0; 3]));
    let good = moved(&shared(big, 5000.0), &by);
    let [out, side] = [X, Y].map(|v| by.apply_vec(v));
    let touch = Point3::new(0.0, 0.0, 0.0) + out * big;
    // From the touch, how far the edge is pushed and which way.
    for (near, far, push) in [
        (1e-3, 4e-3, out * 1e-3),
        (1e-3, 4e-3, side * 1e-3),
        (0.02, 0.06, side * 5e-3),
    ] {
        let (id, c) = good
            .edges()
            .find_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Nurbs(c),
                    ..
                } => Some((e.id(), c.clone())),
                _ => None,
            })
            .unwrap();
        let curve = Curve::Nurbs(c.clone());
        let (lo, hi) = (c.domain().min(), c.domain().max());
        assert!(curve.point(lo).distance(touch) < 1e-6);
        // The lobe leaves the touch steadily over its first tenth.
        let at = |d: f64| {
            let (mut t0, mut t1) = (lo, lo + 0.1 * (hi - lo));
            for _ in 0..100 {
                let m = 0.5 * (t0 + t1);
                if curve.point(m).distance(touch) < d {
                    t0 = m;
                } else {
                    t1 = m;
                }
            }
            t1
        };
        let bad = bumped(&c, [at(near), at(far)], push);
        let mut draft = good.edit();
        let edge = draft.edge_mut(id).unwrap();
        let EdgeShape::Curve { interval, .. } = edge.shape else {
            panic!()
        };
        edge.shape = EdgeShape::Curve {
            curve: Curve::Nurbs(bad.into()),
            interval,
        };
        let bad = draft.finish(&doc).unwrap().0;
        let ids: Vec<_> = (bad.faces())
            .filter(|f| matches!(f.surface(), Surface::Sphere(_) | Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        let pairs: Vec<_> = (ids.iter().enumerate())
            .flat_map(|(i, a)| ids[i + 1..].iter().map(|b| (*a, *b)))
            .collect();
        let mut budget = Budget::new(200_000);
        let (list, open) = faces_cross_pairs(&bad, &pairs, &mut budget, &Stop::new()).unwrap();
        assert!(
            !(list.is_empty() && open.is_empty()),
            "{near} to {far}, {push:?}"
        );
    }
}

/// A patch of a wall of revolution about the z axis at `x`, between the azimuths `a` and the heights
/// `h`: of the ball of 10 about the origin (`x` 0), or of the rod of 5. In a shell of its own; its
/// lower corner at `a[0]` is `corner` where one is given. The corner's vertex is returned.
fn patch(d: &mut Draft, x: f64, a: [f64; 2], h: [f64; 2], corner: Option<VertexId>) -> VertexId {
    let round = x == 0.0;
    let size = |z: f64| if round { (100.0 - z * z).sqrt() } else { 5.0 };
    let out = |t: f64| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
    let place = |t: f64, z: f64| Point3::new(x, 0.0, z) + out(t) * size(z);
    let span = |t0: f64, t1: f64| Extent1d::new(t0, t1).unwrap();
    let ring = |z: f64| Curve::Circle(Circle::new(at(x, z), mm(size(z)), Sense::Forward).unwrap());
    let side = |t: f64| {
        if round {
            let y = Z.cross(out(t));
            let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), -y, out(t)).unwrap();
            let great = Circle::new(frame, mm(10.0), Sense::Forward).unwrap();
            let [t0, t1] = h.map(|z| fmath::asin(z / 10.0));
            (Curve::Circle(great), span(t0, t1))
        } else {
            let line = Line::new(place(t, 0.0), Z).unwrap();
            (Curve::Line(line), span(h[0], h[1]))
        }
    };
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut vertex = |t, z| d.add_vertex(VertexRecord::new(place(t, z))).unwrap();
    let first = corner.unwrap_or_else(|| vertex(a[0], h[0]));
    let v = [
        first,
        vertex(a[1], h[0]),
        vertex(a[1], h[1]),
        vertex(a[0], h[1]),
    ];
    let loops = [
        ((ring(h[0]), span(a[0], a[1])), [v[0], v[1]], Sense::Forward),
        (side(a[1]), [v[1], v[2]], Sense::Forward),
        (
            (ring(h[1]), span(a[0], a[1])),
            [v[3], v[2]],
            Sense::Reversed,
        ),
        (side(a[0]), [v[0], v[3]], Sense::Reversed),
    ]
    .map(|((curve, interval), ends, sense)| {
        let shape = EdgeShape::Curve { curve, interval };
        (d.add_edge(EdgeGeom::new(shape, ends)).unwrap(), sense)
    });
    let wall = if round {
        Surface::Sphere(Sphere::new(at(0.0, 0.0), mm(10.0), Sense::Forward).unwrap())
    } else {
        Surface::Cylinder(Cylinder::new(at(x, 0.0), mm(5.0), Sense::Forward).unwrap())
    };
    let loops = d
        .exact_loops(&wall, &[loops.to_vec()], &Document::default())
        .unwrap();
    d.add_face(FaceRecord::new(wall, [shell, shell], loops))
        .unwrap();
    first
}

/// Two sheets on a ball of 10 and a rod of 5 half a nanometre's thousandth off touching inside it,
/// both cut to the heights 0.0002 to 0.0008 beside the touch. All of that lies in the ball about
/// the touch where the walls are within the tolerance of each other, and yet they cross from side to
/// side of both sheets, 3e-4 deep: found, with a corner in common or none, in either order.
#[test]
fn sheets_that_cross_within_the_touch_are_found() {
    let doc = Document::default();
    let h = [0.0002, 0.0008];
    for g in [5e-10, -5e-10, 0.0_f64] {
        let x = 5.0 + g;
        // The crossing at the lower height, from the rod's axis and from the ball's.
        let u: f64 = (h[0] * h[0] + g * (20.0 + g)) / (2.0 * x);
        let (px, py) = (x + 5.0 - u, (u * (10.0 - u)).sqrt());
        let on_ball = [fmath::atan2(py, px), 0.01];
        let on_rod = [fmath::atan2(py, px - x), 0.01];
        for joined in [true, false] {
            for ball_first in [true, false] {
                let mut d = Draft::new();
                let [one, two] = if ball_first {
                    [(0.0, on_ball), (x, on_rod)]
                } else {
                    [(x, on_rod), (0.0, on_ball)]
                };
                let corner = patch(&mut d, one.0, one.1, h, None);
                patch(&mut d, two.0, two.1, h, joined.then_some(corner));
                let body = d.finish(&doc).map_err(|e| e.cause).unwrap().0;
                let ids: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
                for pair in [(ids[0], ids[1]), (ids[1], ids[0])] {
                    let case = format!("g {g}, joined {joined}, ball first {ball_first}");
                    let mut budget = Budget::new(2_000_000);
                    let cross =
                        faces_cross_pairs(&body, &[pair], &mut budget, &Stop::new()).unwrap();
                    let mut budget = Budget::new(2_000_000);
                    let touch =
                        faces_touch_pairs(&body, &[pair], &mut budget, &Stop::new()).unwrap();
                    for (list, open) in [cross, touch] {
                        assert!(
                            matches!(&list[..], [Finding::FacesCross { .. }]),
                            "{case}: {list:?} {open:?}"
                        );
                    }
                }
            }
        }
    }
}
