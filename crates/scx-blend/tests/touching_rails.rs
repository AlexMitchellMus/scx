// Written for solidcorex. Apache-2.0.
//! Two rounds whose rails touch at a point on the support they share (row `LP1-NG7`; the
//! pin's `a_boss_round_touching_the_pocket_floor_round_builds_on_every_side`,
//! tangency-labs/solidcraft#23835): each rail is split at the touch, and the support's
//! boundary there is one loop through the touch vertex, met by both rounds.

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
