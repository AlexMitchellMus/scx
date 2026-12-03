// Written for solidcorex. Apache-2.0.
//! Two rounds whose rails touch at a point on the support they share (row `LP1-NG7`; the
//! pin's `a_boss_round_touching_the_pocket_floor_round_builds_on_every_side`,
//! tangency-labs/solidcraft#23835): each rail is split at the touch, and the support's
//! boundary there is one loop through the touch vertex, met by both rounds. Also the pin's
//! `a_full_rounds_rail_touched_at_a_point_by_a_third_round_builds`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Contacts, Scope, Undecided};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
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

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&frame, [mm(size[0]), mm(size[1]), mm(size[2])], &doc)
        .unwrap()
        .body
}

/// The edges all of whose points satisfy `on`.
fn edges_where(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                on(curve.point(t))
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A 90 x 90 x 8 plate with a 40 x 40 pocket 5 deep and a radius 5 boss standing on its
/// floor, its axis `15 - gap` from the middle towards side `(dx, dy)`, its seam turned
/// `seam` from that side; the floor's four edges rounded and the boss's foot, both `r`.
fn pocket_with_boss(dx: f64, dy: f64, gap: f64, r: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let plate = boxed([-45.0, -45.0, 0.0], [90.0, 90.0, 8.0]);
    let pocket = boxed([-20.0, -20.0, 3.0], [40.0, 40.0, 8.0]);
    let at = 20.0 - gap - 5.0;
    let (cx0, cy0) = (dx * at, dy * at);
    let (s, c) = fmath::sin_cos(fmath::atan2(dy, dx) + seam);
    let frame = Frame::new(
        Point3::new(cx0, cy0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let boss = cylinder(&frame, mm(5.0), mm(6.0), &doc).unwrap().body;
    let body = with_cx(|cx| {
        let p = boolean(&plate, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        boolean(&p, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let floor = edges_where(&body, |p| {
        (p.z - 3.0).abs() < 1e-9
            && ((p.x.abs() - 20.0).abs() < 1e-9 || (p.y.abs() - 20.0).abs() < 1e-9)
    });
    let foot = edges_where(&body, |p| {
        (p.z - 3.0).abs() < 1e-9 && (fmath::hypot(p.x - cx0, p.y - cy0) - 5.0).abs() < 1e-9
    });
    assert_eq!(floor.len(), 4);
    assert!(!foot.is_empty());
    let round = |edges| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| {
        blend_with(
            &body,
            &[round(floor), round(foot)],
            &BlendOptions::default(),
            cx,
        )
        .unwrap()
        .done
        .body
    })
}

/// The closed form (the pin test's): plate less pocket, the boss standing 5 above the
/// floor, the floor's strips of section `A = r^2 (1 - pi/4)` along 160 less their four
/// mitred corners `r^3 (5/3 - pi/2)` each, and the foot round by Pappus.
fn expected(r: f64) -> f64 {
    let a = r * r * (1.0 - PI / 4.0);
    90.0 * 90.0 * 8.0 - 40.0 * 40.0 * 5.0 + 125.0 * PI + 160.0 * a
        - 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0)
        + 2.0 * PI * (5.0 * a + r * r * r * (5.0 / 6.0 - PI / 4.0))
}

/// The faces with a vertex within `near` of `p`, each as its loop count.
fn faces_at(b: &Brep, p: Point3, near: f64) -> Vec<(FaceId, usize)> {
    b.faces()
        .filter(|f| f.uses().any(|u| (u.start().point() - p).length() <= near))
        .map(|f| (f.id(), f.loops().len()))
        .collect()
}

/// No face has a vertex on two of its loops.
fn loops_apart(b: &Brep) -> bool {
    b.faces().all(|f| {
        let per: Vec<Vec<_>> = f
            .loops()
            .map(|l| l.uses().map(|u| u.start().id()).collect())
            .collect();
        per.iter().enumerate().all(|(i, a)| {
            per.iter()
                .skip(i + 1)
                .all(|b| a.iter().all(|v| !b.contains(v)))
        })
    })
}

#[test]
fn a_boss_round_touching_the_pocket_floor_round_builds_on_every_side() {
    let sides = [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)];
    for r in [1.0, 0.5] {
        // touching, and apart by less than a vertex's reach (the pin's overlap by as little
        // is not built yet: research 88, LP1-NG7/NG10 as built, Open)
        for d in [0.0, 1e-5] {
            for (dx, dy) in sides {
                // the boss's seam away from the touch, at it, and anywhere
                for seam in [PI, 0.0, 0.6131] {
                    let case = format!("r {r} d {d:e} side ({dx}, {dy}) seam {seam}");
                    let b = pocket_with_boss(dx, dy, 2.0 * r + d, r, seam);
                    let touch = Point3::new(dx * (20.0 - r), dy * (20.0 - r), 3.0);
                    let at = faces_at(&b, touch, 1e-4);
                    // the floor, its one loop through the touch, and the two rounds
                    assert_eq!(at.len(), 3, "{case}: {at:?}");
                    assert!(at.iter().all(|f| f.1 == 1), "{case}: {at:?}");
                    assert!(loops_apart(&b), "{case}");
                    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                    assert!(report.list.is_empty(), "{case}: {report:?}");
                    // the checker's intersector does not resolve the two rounds' tangent
                    // point; nothing else is left open
                    assert!(
                        report.undecided.iter().all(|u| matches!(
                            u,
                            Undecided::SsiRefused { a, b: o, .. }
                                if at.iter().any(|f| f.0 == *a) && at.iter().any(|f| f.0 == *o)
                        )),
                        "{case}: {report:?}"
                    );
                    with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
                    let (v, e) = (vol(&b), expected(r));
                    assert!((v - e).abs() / e < 1e-9, "{case}: {v} vs {e}");
                }
            }
        }
    }
}

/// `p` turned a quarter about z, `q` times.
fn turn(q: usize, p: [f64; 3]) -> [f64; 3] {
    let (mut x, mut y) = (p[0], p[1]);
    for _ in 0..q {
        (x, y) = (-y, x);
    }
    [x, y, p[2]]
}

/// `p` turned back a quarter about z, `q` times.
fn unturn(q: usize, p: Point3) -> Point3 {
    let r = turn((4 - q % 4) % 4, [p.x, p.y, p.z]);
    Point3::new(r[0], r[1], r[2])
}

/// The box from `lo` to `hi` turned `q` quarters about z.
fn turned_box(q: usize, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let (a, b) = (turn(q, lo), turn(q, hi));
    boxed(
        [a[0].min(b[0]), a[1].min(b[1]), lo[2]],
        [(a[0] - b[0]).abs(), (a[1] - b[1]).abs(), hi[2] - lo[2]],
    )
}

/// The pin's third round: a wall 1 thick with both top edges rounded 0.5 (a full round),
/// a plate on its end, and a radius 0.2 boss on the plate whose foot round's rail (radius
/// `0.2 + rb`) touches the full round's rail at a point for `rb` 0.1, and misses it by
/// 1e-4 for 0.0999. Every quarter turn about z moves the faces' seams; each builds, valid,
/// to the closed form.
#[test]
fn a_full_rounds_rail_touched_at_a_point_by_a_third_round_builds() {
    let doc = Document::default();
    let (rho, a) = (0.2, 1.0 - PI / 4.0);
    for q in 0..4 {
        for rb in [0.1, 0.0999] {
            let case = format!("turn {q}, boss round {rb}");
            let wall = turned_box(q, [9.0, -50.0, -20.0], [10.0, 0.0, 0.0]);
            let plate = turned_box(q, [0.0, 0.0, -20.0], [10.0, 1.0, 0.0]);
            let c = turn(q, [9.2, 0.5, 0.0]);
            let frame = Frame::new(
                Point3::new(c[0], c[1], -0.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let boss = cylinder(&frame, mm(rho), mm(1.5), &doc).unwrap().body;
            let body = with_cx(|cx| {
                let b = boolean(&wall, &plate, BooleanOp::Union, cx).unwrap().body;
                boolean(&b, &boss, BooleanOp::Union, cx).unwrap().body
            });
            let at = |q: usize, pick: fn(Point3) -> bool| {
                let got = edges_where(&body, |p| pick(unturn(q, p)));
                assert_eq!(got.len(), 1, "{case}: {got:?}");
                got
            };
            let outer = at(q, |p| (p.x - 10.0).abs() < 1e-9 && p.z.abs() < 1e-9);
            let inner = at(q, |p| {
                (p.x - 9.0).abs() < 1e-9 && p.z.abs() < 1e-9 && p.y < 1e-9
            });
            let foot = at(q, |p| {
                p.z.abs() < 1e-9 && (fmath::hypot(p.x - 9.2, p.y - 0.5) - 0.2).abs() < 1e-9
            });
            let round = |edges, r: f64| BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let b = with_cx(|cx| {
                blend_with(
                    &body,
                    &[round(outer, 0.5), round(inner, 0.5), round(foot, rb)],
                    &BlendOptions::default(),
                    cx,
                )
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body
            });
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.list.is_empty(), "{case}: {report:?}");
            with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
            let want = 1200.0 + PI * rho * rho - a * 0.25 * 101.0
                + 2.0 * PI * (rho * a * rb * rb + rb * rb * rb * (5.0 / 6.0 - PI / 4.0));
            let got = vol(&b);
            assert!((got - want).abs() <= 1e-9 * want, "{case}: {got} vs {want}");
        }
    }
}
