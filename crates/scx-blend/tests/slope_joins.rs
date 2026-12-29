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
use scx_make::{Span, block};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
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

/// `body` without what stands over the plane through `at` with the outward normal `n`.
fn less(body: &Brep, at: Point3, n: Vec3, cx: &mut Cx<'_>) -> Brep {
    let x = Vec3::X - n * n.x;
    let x = x * (1.0 / x.length());
    let from = at - x * 200.0 - n.cross(x) * 200.0;
    let over = Frame::new(from, n, x).unwrap();
    let tool = block(&over, [mm(400.0); 3], cx).unwrap().body;
    boolean(body, &tool, BooleanOp::Subtract, cx).unwrap().body
}

/// A wedge 20 long under a slope of `angle` degrees turned `skew` about z, its wall leaning
/// `lean` degrees to the floor, the corner between the two rounded by `r`: the body and a point
/// of each of its slope's edges round that corner.
fn leaning([angle, skew, lean]: [f64; 3], r: f64) -> (Brep, [Point3; 3]) {
    let [(sa, ca), (sk, ck), (sl, cl)] =
        [angle, skew, lean].map(|d: f64| fmath::sin_cos(d.to_radians()));
    let n = Vec3::new(sa * sk, sa * ck, ca);
    // the point of the slope over (x, z)
    let on = |x: f64, z: f64| Point3::new(x, 20.0 - (x * n.x + z * n.z) / n.y, z);
    let body = under(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(-80.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let slab = block(&at, [mm(100.0), mm(90.0), mm(90.0)], cx)
            .unwrap()
            .body;
        let slab = less(&slab, Point3::ORIGIN, Vec3::new(-sl, 0.0, cl), cx);
        less(&slab, Point3::new(0.0, 20.0, 0.0), n, cx)
    });
    let corner = near(&body, Point3::new(0.0, 10.0, 0.0));
    let body = rounded(&body, &[corner], r, Proofs::Prove);
    let half = (0.5 * lean).to_radians();
    let (flat, over) = (r / fmath::tan(half), r / fmath::sin(half) - r);
    let up = 0.5 * (flat + 20.0 * n.y / (cl * n.x + sl * n.z));
    let at = [
        on(up * cl, up * sl),
        on(over * fmath::cos(half), over * fmath::sin(half)),
        on(0.5 * (flat + 20.0), 0.0),
    ];
    (body, at)
}

/// The edge through `q`.
fn near(body: &Brep, q: Point3) -> EdgeId {
    let far = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=2000)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 2000.0)
            .map(|t| curve.point(t).distance(q))
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))
        .unwrap()
        .id()
}

/// Slopes of other angles, turned, and walls that lean in and out: the line's end is where the
/// trimmed wall ends at each. The volumes are solidcore's on the same bodies; the ball's own
/// integral, apart from both kernels, agrees with them.
#[test]
fn other_slopes_and_leaning_walls() {
    for (part, r, want) in [
        ([30.0, 0.0, 60.0], 3.6, 1333.588943),
        ([60.0, 0.0, 60.0], 3.6, 4203.888398),
        ([45.0, 0.0, 130.0], 3.6, 4576.953772),
        ([60.0, 30.0, 90.0], 2.4, 2942.571119),
    ] {
        let (body, at) = leaning(part, 4.0);
        let edges = at.map(|q| near(&body, q));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            clean(
                &rounded(&body, &edges, r, proofs),
                want,
                proofs,
                &format!("{part:?}"),
            );
        }
    }
}

/// Solidcore has no room for this one either: on a slope of 20 degrees a round of 4 round a
/// corner of 5 stays refused.
#[test]
fn a_low_slope_with_no_room_is_refused() {
    let (body, at) = leaning([20.0, 0.0, 90.0], 5.0);
    let ask = BlendAsk {
        edges: at.map(|q| near(&body, q)).to_vec(),
        size: Size::Radius(mm(4.0)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = under(proofs, |cx| blend(&body, std::slice::from_ref(&ask), cx));
        assert!(got.is_err(), "{proofs:?}");
    }
}

/// `body` is one solid with a clean full check and the volume `want`.
fn clean(body: &Brep, want: f64, proofs: Proofs, what: &str) {
    let report = under(proofs, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what} {proofs:?}: {report:?}");
    assert!(report.is_clean(), "{what} {proofs:?}: {report:?}");
    let v = volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-4, "{what} {proofs:?}: {v} vs {want}");
}

/// A side of a column's section: a line of a length, or an arc of a radius that turns by degrees
/// (left, out of the material, or right, into it), each running on smoothly from the last.
#[derive(Clone, Copy)]
enum Side {
    Line(f64),
    Arc(f64, f64),
}

/// The column over the section that starts at the origin along x, has `sides` and is closed by
/// lines over `back`, under a slope of 45 degrees that falls 25 degrees off x and stands 20 high
/// over the origin: the body and the middle of each side's edge on the slope.
fn column(sides: &[Side], back: &[[f64; 2]]) -> (Brep, Vec<Point3>) {
    let (sk, ck) = fmath::sin_cos(25.0_f64.to_radians());
    let on = |q: Point2| Point3::new(q.x, q.y, 20.0 - q.x * ck - q.y * sk);
    let (mut at, mut head) = (Point2::new(0.0, 0.0), 0.0_f64);
    let (mut section, mut middles) = (Vec::new(), Vec::new());
    for side in sides {
        let (s, c) = fmath::sin_cos(head.to_radians());
        let end = match *side {
            Side::Line(l) => {
                let along = |l: f64| Point2::new(at.x + l * c, at.y + l * s);
                section.push(Segment::line(at, along(l)));
                middles.push(on(along(0.5 * l)));
                along(l)
            }
            Side::Arc(r, turn) => {
                let k = r * turn.signum();
                let o = Point2::new(at.x - k * s, at.y + k * c);
                let round = |by: f64| {
                    let (s, c) = fmath::sin_cos((head + by).to_radians());
                    Point2::new(o.x + k * s, o.y - k * c)
                };
                let sense = [Sense::Reversed, Sense::Forward][usize::from(turn > 0.0)];
                section.push(Segment::arc(o, at, round(turn), sense));
                middles.push(on(round(0.5 * turn)));
                let end = round(turn);
                head += turn;
                end
            }
        };
        at = end;
    }
    if !back.is_empty() {
        for q in back.iter().chain(&[[0.0, 0.0]]) {
            let to = Point2::new(q[0], q[1]);
            section.push(Segment::line(at, to));
            at = to;
        }
    }
    let region = Region::new(section, Vec::new(), Document::default().resolution()).unwrap();
    let body = under(Proofs::Prove, |cx| {
        let span = Span::new(mm(-80.0), mm(80.0));
        let bar = scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body;
        let n = Vec3::new(ck, sk, 1.0) * FRAC_1_SQRT_2;
        less(&bar, Point3::new(0.0, 0.0, 20.0), n, cx)
    });
    (body, middles)
}

/// The slope's ellipse beside another ellipse, of a smaller arc or of one that turns the other
/// way, and two of them closed on themselves by lines. The first two volumes are solidcore's.
/// It refuses the third, which is the rolling ball's own integral, apart from both kernels.
#[test]
fn an_ellipse_beside_an_ellipse_and_in_a_ring() {
    use Side::{Arc, Line};
    let compound = [Line(10.0), Arc(5.0, 45.0), Arc(2.5, 45.0), Line(10.0)];
    let ess = [Line(8.0), Arc(4.0, 60.0), Arc(3.0, -60.0), Line(8.0)];
    let ring = [Line(10.0), Arc(4.0, 180.0), Line(10.0), Arc(4.0, 180.0)];
    for (what, sides, back, r, want) in [
        ("compound", compound, &[[0.0, 14.0]][..], 2.0, 17322.845678),
        (
            "ess",
            ess,
            &[[22.0, 25.0], [0.0, 25.0]][..],
            3.2,
            43363.416396,
        ),
        ("ring", ring, &[][..], 3.8, 11976.529925),
    ] {
        let (body, middles) = column(&sides, back);
        let edges: Vec<_> = middles.iter().map(|q| near(&body, *q)).collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            clean(&rounded(&body, &edges, r, proofs), want, proofs, what);
        }
    }
}

/// Both walls change at one vertex, along lines that no one ball meets together: the wall goes over
/// into its round corner, and the slope into a bend of radius 6 whose line leaves that vertex 60
/// degrees off level. Two ellipses meet there. The volume is the ball's integral; solidcore
/// refuses this size.
#[test]
fn two_ellipses_where_both_walls_change() {
    let (sf, cf) = fmath::sin_cos(60.0_f64.to_radians());
    let n = Vec3::new(0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let bend = Vec3::new(cf, -sf * FRAC_1_SQRT_2, sf * FRAC_1_SQRT_2);
    let up = bend.cross(n);
    let up = up * up.z.signum();
    let turned = |a: f64| {
        let (s, c) = fmath::sin_cos(a.to_radians());
        n * c + up * s
    };
    let v = Point3::new(0.0, 15.0, 5.0);
    let crease = v + up * (6.0 * fmath::tan(20.0_f64.to_radians()));
    let body = under(Proofs::Prove, |cx| {
        let slab = block(&Frame::WORLD, [mm(20.0); 3], cx).unwrap().body;
        less(&slope(&slab, 1.0, cx), crease, turned(40.0), cx)
    });
    let first = near(&body, crease + bend * 6.0);
    let body = rounded(&body, &[first], 6.0, Proofs::Prove);
    let corner = near(&body, Point3::new(0.0, 10.0, 0.0));
    let body = rounded(&body, &[corner], 5.0, Proofs::Prove);
    // the bend's edges on the wall x = 0, the corner's on the slope, and the floor's
    let wall = |q: Point3| q - bend * (q.x / bend.x);
    let along = Vec3::X.cross(turned(40.0));
    let along = along * (along.z.signum() / along.length());
    let axis = v - n * 6.0;
    let k = 5.0 - 5.0 * FRAC_1_SQRT_2;
    let edges = [
        wall(axis + turned(40.0) * 6.0) + along,
        wall(axis + turned(20.0) * 6.0),
        Point3::new(k, 20.0 - k, k),
        Point3::new(12.0, 20.0, 0.0),
    ]
    .map(|q| near(&body, q));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        clean(
            &rounded(&body, &edges, 2.0, proofs),
            3648.838558,
            proofs,
            "both walls",
        );
    }
}
