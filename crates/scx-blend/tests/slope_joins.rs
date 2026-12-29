// Written for solidcorex. Apache-2.0.
//! #2400. A 45-degree slope meets a round made earlier. At the end
//! of the straight wall the ball touches the ruling where the wall
//! meets the cylinder. Cutting square to the line at its vertex puts
//! the foot r / sqrt(2) beyond that wall.
//!
//! The reference volumes in mm³ are the values reported in #2400.
//! Each first radius is a control that already built before the fix.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use scx_blend::{BlendAsk, Chain, Size, blend, trace};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Pick by both ends, independent of edge order and orientation.
fn between(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |p: Point3, q: Point3| p.distance(q) <= body.resolution().zone().mm();
    let mut found = body.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
        (near(a, p) && near(b, q)) || (near(a, q) && near(b, p))
    });
    let edge = found
        .next()
        .unwrap_or_else(|| panic!("no edge from {a:?} to {b:?}"));
    assert!(found.next().is_none());
    edge.id()
}

fn rounded(body: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    under(proofs, |cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("r = {r}, {proofs:?}: {e}"))
        .done
        .body
}

/// Cut off the part above sign * y + z = 20.
fn slope(body: &Brep, sign: f64, cx: &mut Cx<'_>) -> Brep {
    let origin = Point3::new(if sign > 0.0 { -5.0 } else { 25.0 }, -10.0 * sign, 30.0);
    let normal = Vec3::new(0.0, sign * FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let over = Frame::new(origin, normal, Vec3::X * sign).unwrap();
    let tool = block(&over, [mm(30.0), mm(60.0), mm(40.0)], cx)
        .unwrap()
        .body;
    boolean(body, &tool, BooleanOp::Subtract, cx).unwrap().body
}

/// Inspect the traced sections themselves. Each shared ball must occur on
/// both adjacent runs, at the ends reached by their rails.
fn check_centres(body: &Brep, edges: &[EdgeId], r: f64, expected: &[Point3]) {
    let tol = body.resolution().approx();
    let chain = Chain::new(body, edges).unwrap();
    let traced = trace(
        body,
        &chain,
        &Size::Radius(mm(r)),
        Section::Circle,
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(traced.runs().len(), 3);
    for ((pair, links), &want) in traced
        .runs()
        .windows(2)
        .zip(chain.links().windows(2))
        .zip(expected)
    {
        for (run, end) in [
            (&pair[0], usize::from(links[0].is_forward())),
            (&pair[1], usize::from(!links[1].is_forward())),
        ] {
            let blend = run.blend();
            let [a, b] = run.rails().map(|ts| ts[end]);
            assert_eq!(a, b);
            let st = blend
                .station_from(a, blend.supports().each_ref().map(|s| s.rail().point(a)))
                .unwrap();
            assert!(
                st.centre().distance(want) <= tol.mm() + st.bound(),
                "r = {r}, {st:?} vs {want:?}"
            );
        }
    }
}

fn check(
    body: &Brep,
    path: [Point3; 4],
    sizes: &[(f64, f64)],
    centres: impl Fn(f64) -> [Point3; 2],
) {
    let edges: Vec<_> = path.windows(2).map(|p| between(body, p[0], p[1])).collect();
    let mirror = Affine::reflection(Point3::new(10.0, 0.0, 0.0), Vec3::X).unwrap();
    let doc = Document::default();
    let mut edit = body.edit();
    edit.transform(&mirror, &doc).unwrap();
    let other = edit.finish(&doc).unwrap().0;
    let reversed: Vec<_> = edges.iter().rev().copied().collect();
    for (input, picked, flipped) in [(body, &edges, false), (&other, &reversed, true)] {
        for (i, &(r, want)) in sizes.iter().enumerate() {
            if i != 0 {
                let mut balls = centres(r);
                if flipped {
                    balls = balls.map(|p| mirror.apply(p));
                    balls.reverse();
                }
                check_centres(input, picked, r, &balls);
            }
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let label = format!("r = {r}, mirrored = {flipped}, {proofs:?}");
                let result = rounded(input, picked, r, proofs);
                let report =
                    under(proofs, |cx| scx_check::check(&result, cx, Scope::Full)).unwrap();
                assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
                assert!(report.list.is_empty(), "{label}: {report:?}");
                assert!(report.undecided.is_empty(), "{label}: {report:?}");
                let v = volume(
                    &result,
                    RelAccuracy::new(1e-9).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert!((v.value - want).abs() <= 1e-4, "{label}: {v:?} vs {want}");
            }
        }
    }
}

#[test]
fn wedge_line_ellipse_line() {
    let wedge = under(Proofs::Prove, |cx| {
        let slab = block(&Frame::WORLD, [mm(20.0); 3], cx).unwrap().body;
        slope(&slab, 1.0, cx)
    });
    let corner = between(&wedge, Point3::ORIGIN, Point3::new(0.0, 20.0, 0.0));
    let body = rounded(&wedge, &[corner], 5.0, Proofs::Prove);
    let path = [
        Point3::new(0.0, 0.0, 20.0),
        Point3::new(0.0, 15.0, 5.0),
        Point3::new(5.0, 20.0, 0.0),
        Point3::new(20.0, 20.0, 0.0),
    ];
    let sizes = [
        (2.92, 3656.612642),
        (2.94, 3653.353037),
        (3.0, 3643.449139),
        (4.0, 3451.211490),
    ];
    // The offset plane is y + z = 20 - sqrt(2) r. The cylinder
    // meets the wall at z = 5 and the floor at x = 5.
    check(&body, path, &sizes, |r| {
        let sum = 20.0 - SQRT_2 * r;
        [Point3::new(r, sum - 5.0, 5.0), Point3::new(5.0, sum - r, r)]
    });
}

#[test]
fn ridge_line_ellipse_mitre() {
    let h = 20.0 - 5.0 * FRAC_1_SQRT_2;
    let ridge = under(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(0.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let slab = block(&at, [mm(20.0), mm(40.0), mm(h)], cx).unwrap().body;
        slope(&slope(&slab, 1.0, cx), -1.0, cx)
    });
    let v = Point3::new(20.0, h - 20.0, h);
    let end = between(&ridge, v, Point3::new(20.0, 20.0 - h, h));
    let front = between(&ridge, v, Point3::new(0.0, h - 20.0, h));
    let body = rounded(&ridge, &[end, front], 3.0, Proofs::Prove);
    // The two cylinder axes meet at (17, y, z). The mitre is the
    // 45-degree arc from the front slope to the flat top.
    let z = h - 3.0;
    let y = z - 20.0 + 3.0 * SQRT_2;
    let d = 3.0 * FRAC_1_SQRT_2;
    let path = [
        Point3::new(20.0, -20.0, 0.0),
        Point3::new(20.0, z - 20.0, z),
        Point3::new(17.0 + d, y - d, z + d),
        Point3::new(17.0, y, h),
    ];
    let sizes = [(2.1047, 7709.990037), (2.2, 7708.094068)];
    check(&body, path, &sizes, |r| {
        // The ball runs on both offset cylinders of radius 3 - r.
        let a = (3.0 - r) * FRAC_1_SQRT_2;
        [
            Point3::new(20.0 - r, z - 20.0 + SQRT_2 * r, z),
            Point3::new(17.0 + a, y - a, z + a),
        ]
    });
}
