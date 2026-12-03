// Written for solidcorex. Apache-2.0.
//! Row `SM6b` (research 73 §38): tangent contacts, against their closed forms.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use common::{Side, cylinder, frame, p, plane_side, sphere, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::analytic::Contact;
use scx_ssi::general::{Branch, Ends, NodeKind, Traced};
use scx_ssi::{Answer, SsiError, intersect};
use scx_surface::Surface;

/// The tolerance: the coincidence of both surfaces.
const TOL: f64 = 1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(TOL)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn nurbs(s: &Side) -> Nb {
    (
        Surface::Nurbs(Arc::new(s.surface.to_nurbs(&s.extent).unwrap())),
        s.extent,
    )
}

/// The forms one case is asked in: a closed form against the other's B-spline (each way
/// round, and with the operands swapped), so the field path meets both as the implicit.
fn forms<'a>(a: &'a Side, an: &'a Nb, b: &'a Side, bn: &'a Nb) -> [Form<'a>; 3] {
    [
        ("field", (&a.surface, a.extent), (&bn.0, bn.1)),
        ("net", (&an.0, an.1), (&b.surface, b.extent)),
        ("swapped", (&b.surface, b.extent), (&an.0, an.1)),
    ]
}

type Nb = (Surface, Extent2d);
type Form<'a> = (
    &'static str,
    (&'a Surface, Extent2d),
    (&'a Surface, Extent2d),
);

fn ask(f: &Form<'_>) -> (Result<Answer, SsiError>, u64) {
    let (_, (sa, ea), (sb, eb)) = f;
    let mut budget = Budget::new(2_000_000);
    let r = intersect(
        sa,
        ea,
        sb,
        eb,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut budget,
        &Stop::new(),
    );
    (r, budget.used())
}

/// Asks every form, checks a second run answers the same bits, and hands each answer on.
fn each(name: &str, a: &Side, b: &Side, check: impl Fn(&str, &Traced)) {
    let (an, bn) = (nurbs(a), nurbs(b));
    for f in forms(a, &an, b, &bn) {
        let (r, used) = ask(&f);
        let (again, _) = ask(&f);
        assert_eq!(
            format!("{r:?}"),
            format!("{again:?}"),
            "{name} {}: not deterministic",
            f.0
        );
        println!("{name} {}: {used} units", f.0);
        match r {
            Ok(Answer::Traced(t)) => check(f.0, &t),
            other => panic!("{name} {}: {other:?}", f.0),
        }
    }
}

/// The vertices of a branch (its curve is of degree 1).
fn verts(b: &Branch) -> Vec<Point3> {
    b.curve
        .points()
        .iter()
        .map(|q| p(q[0], q[1], q[2]))
        .collect()
}

/// A tangent branch's vertices lie within its claim of the truth curve `off` (a distance),
/// and its claim is within the tolerance and its own rounding.
fn on_truth(name: &str, b: &Branch, off: impl Fn(Point3) -> f64) {
    assert_eq!(b.contact, Contact::Tangent, "{name}");
    let claim = b.certificate.to_intersection.mm();
    assert!(claim <= 2.0 * TOL, "{name}: claim {claim}");
    let worst = verts(b).iter().map(|q| off(*q)).fold(0.0_f64, f64::max);
    assert!(
        worst <= claim,
        "{name}: a vertex {worst} from the truth, claim {claim}"
    );
}

fn length(b: &Branch) -> f64 {
    verts(b).windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// Sphere r = 2 on the plane z = 2: a touch at the pole.
#[test]
fn sphere_touches_a_plane_at_a_point() {
    let s = sphere(
        common::world(),
        2.0,
        Sense::Forward,
        [0.0, TAU],
        [-PI / 2.0, PI / 2.0],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 2.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-3.0, 3.0],
        [-3.0, 3.0],
    );
    each("sphere", &s, &pl, |f, t| {
        assert!(t.branches.is_empty() && t.nodes.is_empty(), "{f}: {t:?}");
        let [touch] = t.touches.as_slice() else {
            panic!("{f}: {:?}", t.touches)
        };
        let d = (touch.point - p(0.0, 0.0, 2.0)).length();
        assert!(d <= 1e-3, "{f}: touch {:?} off by {d}", touch.point);
    });
}

/// Cylinder r = 1 about x on the plane z = -1: a tangent line along the cylinder's length.
/// With the cylinder's `x` along `y` the line is on a knot line of its B-spline (a quarter
/// arc's end), so the `net` and `swapped` forms meet a floor along an edge shared by two
/// pieces; with it along `-z` the line is on the seam, the B-spline's two rims, and is
/// answered once.
#[test]
fn cylinder_is_tangent_to_a_plane_along_a_line() {
    let pl = plane_side(
        frame(p(0.0, 0.0, -1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-2.0, 2.0],
        [-2.0, 2.0],
    );
    for (name, x) in [("cylinder", v(0.0, 1.0, 0.0)), ("seam", v(0.0, 0.0, -1.0))] {
        let c = cylinder(
            frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), x),
            1.0,
            Sense::Forward,
            [0.0, TAU],
            [-0.7, 1.3],
        );
        each(name, &c, &pl, |f, t| {
            let [b] = t.branches.as_slice() else {
                panic!("{name} {f}: {t:?}")
            };
            assert!(t.touches.is_empty() && t.nodes.is_empty(), "{f}: {t:?}");
            on_truth(f, b, |q| hypot(q.y, q.z + 1.0));
            let xs: Vec<f64> = verts(b).iter().map(|q| q.x).collect();
            let (lo, hi) = xs
                .iter()
                .fold((f64::MAX, f64::MIN), |(a, z), &x| (a.min(x), z.max(x)));
            assert!(
                (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
                "{name} {f}: [{lo}, {hi}]"
            );
            assert!(matches!(b.ends, Ends::Open { .. }), "{name} {f}");
        });
    }
}

/// Torus R 3, r 1 on its tangent plane z = 1: the circle of radius 3, whole.
#[test]
fn torus_is_tangent_to_a_plane_along_a_circle() {
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    each("torus", &t, &pl, |f, tr| {
        assert!(
            !tr.branches.is_empty() && tr.touches.is_empty(),
            "{f}: {tr:?}"
        );
        let mut total = 0.0;
        for b in &tr.branches {
            on_truth(f, b, |q| hypot(hypot(q.x, q.y) - 3.0, q.z - 1.0));
            total += length(b);
        }
        // The chords of a circle are short of it by at most their sag over the radius.
        assert!((total - 6.0 * PI).abs() <= 1e-4, "{f}: length {total}");
    });
}

/// A ring swept along an arc whose start is at the ring's centre (case 3897): the torus R 3,
/// r 2.5 over its first eighth turn, and the cylinder r 2.5 under its start, below the plane
/// z = 0. They touch along the start circle, the rim of both extents. Past the rim the torus
/// crosses the cylinder's surface, at z > 0, where the cylinder's extent is not: that crossing
/// is no part of the answer, and the circle is answered whole as tangent branches (cut at
/// the cylinder's seam).
#[test]
fn a_torus_touches_a_cylinder_along_their_common_rim() {
    let t = torus(
        frame(p(3.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(-1.0, 0.0, 0.0)),
        3.0,
        2.5,
        Sense::Forward,
        [0.0, PI / 8.0],
        [0.0, TAU],
    );
    let c = cylinder(
        common::world(),
        2.5,
        Sense::Forward,
        [0.0, TAU],
        [-0.4, 0.0],
    );
    each("rim", &t, &c, |f, tr| {
        assert!(
            !tr.branches.is_empty() && tr.nodes.iter().all(|n| n.kind == NodeKind::Seam),
            "{f}: {tr:?}"
        );
        let mut total = 0.0;
        for b in &tr.branches {
            on_truth(f, b, |q| hypot(hypot(q.x, q.y) - 2.5, q.z));
            total += length(b);
        }
        assert!((total - 5.0 * PI).abs() <= 1e-4, "{f}: length {total}");
    });
    // A half-circle branch's chord runs along the common normal at its ends, so the
    // refit halves it rather than refusing (row PT13g).
    let (tn, cn) = (nurbs(&t), nurbs(&c));
    for f in forms(&t, &tn, &c, &cn) {
        let Ok(Answer::Traced(tr)) = ask(&f).0 else {
            panic!("{}: not traced", f.0)
        };
        for b in &tr.branches {
            let out = scx_ssi::general::refit(
                &b.curve,
                &b.pcurves,
                [f.1.0, f.2.0],
                TOL,
                &mut Budget::new(2_000_000),
                &Stop::new(),
            );
            let Ok(Some((_, _, taken))) = out else {
                panic!("{}: refit {out:?}", f.0)
            };
            assert_eq!(taken.owed, Owed::TangentContact, "{}", f.0);
        }
    }
}

/// Two equal cylinders with crossing axes meet in two ellipses through two nodes, and the
/// torus's bitangent plane in two Villarceau circles through two: nodes are open (research
/// 73 §38), so the field path refuses where it lies, the same way on a second run.
#[test]
fn nodes_are_refused_where_they_lie() {
    let c1 = cylinder(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(0.955, 0.296, 0.0)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-2.9, 3.3],
    );
    let c2 = cylinder(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 0.389, 0.921)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-3.1, 2.7],
    );
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let sa = 1.0 / 3.0_f64;
    let n = v(0.0, -sa, (1.0 - sa * sa).sqrt());
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0), n, v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    // The nodes: (0, +-1, 0) on both cylinders; (0, +-8/3, +-2 sqrt2 / 3) on the torus.
    let cases: [(&Side, &Side, &[Point3]); 2] = [
        (&c1, &c2, &[p(0.0, 1.0, 0.0), p(0.0, -1.0, 0.0)]),
        (
            &t,
            &pl,
            &[
                p(0.0, 8.0 / 3.0, 8.0_f64.sqrt() / 3.0),
                p(0.0, -8.0 / 3.0, -(8.0_f64.sqrt()) / 3.0),
            ],
        ),
    ];
    for (a, b, nodes) in cases {
        let (an, bn) = (nurbs(a), nurbs(b));
        for f in forms(a, &an, b, &bn) {
            let (r, _) = ask(&f);
            let (again, _) = ask(&f);
            assert_eq!(format!("{r:?}"), format!("{again:?}"), "{}", f.0);
            let Err(SsiError::Unresolved { at, .. }) = r else {
                panic!("{}: {r:?}", f.0)
            };
            let d = nodes
                .iter()
                .map(|q| (at - *q).length())
                .fold(f64::MAX, f64::min);
            assert!(d <= 1e-3, "{}: refused at {at:?}, {d} from a node", f.0);
        }
    }
}

/// A wall tangent to the cylinder r 10 about z along the line x = 10, y = 0 inside its
/// patch, moved along x by `dx`: the parabola `x = 10 + bend y^2` extruded along z, over
/// `y = -3 + width u - 1.3 v` and `z = 20 v`, so the line is slanted in uv and on no square's
/// edge. Three pieces along v, the middle one touching no rim. The control points are the
/// polar form of `y^2`.
fn wall(bend: f64, width: f64, dx: f64) -> Nb {
    let y = |u: f64, v: f64| -3.0 + width * u - 1.3 * v;
    let (s, t) = (1.0 / 3.0, 2.0 / 3.0);
    let knots = |inner: &[f64]| {
        let k = [&[0.0; 3][..], inner, &[1.0; 3][..]].concat();
        scx_nurbs::KnotVector::new(2, k).unwrap()
    };
    let along = [[0.0, 0.0], [0.0, s], [s, t], [t, 1.0], [1.0, 1.0]];
    let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[a, b]| {
            along.map(|[c, d]| {
                let square = 0.5 * (y(a, c) * y(b, d) + y(a, d) * y(b, c));
                let (u, v) = (0.5 * (a + b), 0.5 * (c + d));
                [10.0 + dx + bend * square, y(u, v), 20.0 * v]
            })
        })
        .collect();
    let net = scx_nurbs_surface::Net::new(3, 5, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(&[]), knots(&[s, t]), net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The wall outside the cylinder (`bend`, `width`).
const OUTSIDE: (f64, f64) = (0.1, 7.1);

/// The wall inside it, its pieces' boxes holding the cylinder's axis.
const INSIDE: (f64, f64) = (-0.1, 15.0);

/// Walls touching a cylinder along a line inside their patches (row PF692): one tangent
/// branch, on the line.
#[test]
fn a_wall_touches_a_cylinder_along_a_line() {
    let c = cylinder(
        common::world(),
        10.0,
        Sense::Forward,
        [-1.0, 1.0],
        [-1.0, 21.0],
    );
    for (name, (bend, width)) in [("outside", OUTSIDE), ("inside", INSIDE)] {
        let w = wall(bend, width, 0.0);
        let (r, used) = ask(&(name, (&w.0, w.1), (&c.surface, c.extent)));
        println!("{name}: {used} units");
        let Ok(Answer::Traced(t)) = r else {
            panic!("{name}: {r:?}")
        };
        let [b] = t.branches.as_slice() else {
            panic!("{name}: {t:?}")
        };
        assert!(t.touches.is_empty() && t.nodes.is_empty(), "{name}: {t:?}");
        on_truth(name, b, |q: Point3| hypot(q.x - 10.0, q.y));
        assert!((length(b) - 20.0).abs() <= 1e-6, "{name}: {}", length(b));
    }
}

/// The wall moved five tolerances: clear of the cylinder it does not meet it, and pushed in
/// it crosses it in two lines, neither a tangency.
#[test]
fn a_wall_moved_off_its_tangency_is_clear_or_crosses_twice() {
    let c = cylinder(
        common::world(),
        10.0,
        Sense::Forward,
        [-1.0, 1.0],
        [-1.0, 21.0],
    );
    let out = 5.0 * TOL;
    let clear = wall(INSIDE.0, INSIDE.1, -out);
    let (r, used) = ask(&("clear", (&clear.0, clear.1), (&c.surface, c.extent)));
    println!("clear: {used} units");
    match r {
        Ok(Answer::Traced(t)) => {
            assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        }
        other => panic!("{other:?}"),
    }
    let deep = wall(INSIDE.0, INSIDE.1, out);
    let (r, used) = ask(&("deep", (&deep.0, deep.1), (&c.surface, c.extent)));
    println!("deep: {used} units");
    let Ok(Answer::Traced(t)) = r else {
        panic!("{r:?}")
    };
    // (10 + out - y^2 / 10)^2 + y^2 = 100, by the quadratic in y^2.
    let (b, k) = (0.2 * (10.0 + out) - 1.0, out * (out + 20.0));
    let y = (2.0 * k / (b + (b * b - 0.04 * k).sqrt())).sqrt();
    let mut sides: Vec<f64> = t
        .branches
        .iter()
        .map(|b| {
            assert_eq!(b.contact, Contact::Transversal);
            assert!((length(b) - 20.0).abs() <= 1e-4, "{}", length(b));
            let vs = verts(b);
            for q in &vs {
                let d = (q.y.abs() - y).abs();
                assert!(d <= 2.0 * TOL, "a vertex {d} from its line");
            }
            vs[0].y.signum()
        })
        .collect();
    sides.sort_by(f64::total_cmp);
    assert_eq!(sides, [-1.0, 1.0], "{t:?}");
}
