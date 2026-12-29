// Written for solidcorex. Apache-2.0.
//! The wall of a hole deleted alone, where a cone at its mouth (a chamfer, a countersink) runs on
//! to its point (row `PF11984`). Every volume is a prism's less cones', by hand.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use crate::common;

use core::f64::consts::PI;

use common::{doc, mm, with_cx};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::{
    DeleteRefusal, DeleteUnsupported, LocalCause, LocalError, LocalRefusal, NoClosure, delete_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Where a body stands: its size, how far out, and the turn of its seams in degrees.
#[derive(Clone, Copy, Debug)]
struct At {
    scale: f64,
    out: f64,
    seam: f64,
}

const HERE: At = At {
    scale: 1.0,
    out: 0.0,
    seam: 0.0,
};
const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// `(radius, height)` outline turned about the vertical axis through the plate's middle.
fn turned(outline: &[[f64; 2]], at: At) -> Brep {
    let a = at.seam.to_radians();
    let away = Vec3::new(a.cos(), a.sin(), 0.0);
    let o = Point3::new(at.out, at.out, at.out);
    let frame = Frame::new(o, away.cross(UP), away).unwrap();
    let n = outline.len();
    let p = |i: usize| {
        let q = outline[i % n];
        Point2::new(q[0] * at.scale, q[1] * at.scale)
    };
    let sides = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let mut cx = PlainCx::new();
    scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut cx.cx(&doc()))
        .unwrap()
        .body
}

/// A plate 40 by 30, `t` high.
fn plate(t: f64, at: At) -> Brep {
    let s = at.scale;
    let o = Point3::new(at.out - 20.0 * s, at.out - 15.0 * s, at.out);
    let f = Frame::new(o, UP, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [40.0, 30.0, t].map(|x| mm(x * s));
    scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn cut(t: f64, outline: &[[f64; 2]], at: At) -> Brep {
    both(&plate(t, at), &turned(outline, at), BooleanOp::Subtract)
}

/// The cylinder faces of radius `r`.
fn walls(b: &Brep, r: f64) -> Vec<FaceId> {
    let on = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9);
    b.faces()
        .filter(|f| on(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn del(b: &Brep, gone: &[FaceId]) -> Result<Brep, LocalError> {
    with_cx(|cx| delete_faces(b, gone, cx)).map(|d| d.body)
}

fn holds(b: &Brep, want: f64, near: f64, why: &str) {
    let v = vol(b);
    assert!((v - want).abs() < near * want, "{why}: {v} against {want}");
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{why}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{why}");
}

/// A through hole of radius `r` in a plate `t` high, chamfered `c` at the top.
fn chamfered(t: f64, r: f64, c: f64) -> Vec<[f64; 2]> {
    vec![
        [0.0, -1.0],
        [r, -1.0],
        [r, t - c],
        [r + c + 1.0, t + 1.0],
        [0.0, t + 1.0],
    ]
}

/// What a cone of slope one takes that is `top` wide at the top of a plate `t` high: a whole
/// cone, or what of it is in the plate.
fn pit(t: f64, top: f64) -> f64 {
    PI * (top.powi(3) - (top - t).max(0.0).powi(3)) / 3.0
}

fn why(e: &LocalError) -> Option<NoClosure> {
    match e {
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why, ..
        })) => Some(*why),
        _ => None,
    }
}

const SEAMS: [f64; 4] = [0.0, 35.128, 90.0, 180.0];

/// Every size, the point above the underside or below it, and the seams all round.
#[test]
fn a_holes_chamfer_runs_on_to_its_point_or_out_through_the_underside() {
    for t in [6.5, 13.0, 25.0] {
        for r in [2.0, 7.0, 10.0] {
            for c in [0.5, 1.5, 4.0] {
                for seam in SEAMS {
                    let at = At { seam, ..HERE };
                    let b = cut(t, &chamfered(t, r, c), at);
                    let name = format!("t {t} r {r} c {c} seam {seam}");
                    let gone = walls(&b, r);
                    assert_eq!(gone.len(), 1, "{name}");
                    let made = del(&b, &gone).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    holds(&made, 1200.0 * t - pit(t, r + c), 1e-9, &name);
                    assert_eq!(made.faces().len(), 7, "{name}");
                }
            }
        }
    }
}

/// The same hole a hundredth and a thousand times the size, and far out.
#[test]
fn the_size_and_the_place_change_nothing() {
    for (scale, out) in [(0.01, 0.0), (1000.0, 0.0), (1.0, 1e5), (1.0, -1e5)] {
        for seam in SEAMS {
            let at = At { scale, out, seam };
            let b = cut(20.0, &chamfered(20.0, 9.0, 2.0), at);
            let made = del(&b, &walls(&b, 9.0 * scale)).unwrap_or_else(|e| panic!("{at:?}: {e:?}"));
            let near = if out == 0.0 { 1e-9 } else { 1e-7 };
            holds(
                &made,
                (24000.0 - pit(20.0, 11.0)) * scale.powi(3),
                near,
                &format!("{at:?}"),
            );
        }
    }
}

/// Chamfered at both ends: two pits with their points apart in a thick plate, one waist in a thin
/// one.
#[test]
fn a_hole_chamfered_at_both_ends_leaves_two_pits_or_a_waist() {
    for (t, want) in [
        (30.0, 36000.0 - 2.0 * pit(30.0, 11.0)),
        (22.5, 27000.0 - 2.0 * pit(22.5, 11.0)),
        (20.0, 24000.0 - 2.0 * pit(10.0, 11.0)),
    ] {
        let outline = [
            [0.0, -1.0],
            [12.0, -1.0],
            [10.0, 1.0],
            [10.0, t - 1.0],
            [12.0, t + 1.0],
            [0.0, t + 1.0],
        ];
        for seam in SEAMS {
            let b = cut(t, &outline, At { seam, ..HERE });
            let made = del(&b, &walls(&b, 10.0)).unwrap_or_else(|e| panic!("{t} {seam}: {e:?}"));
            holds(&made, want, 1e-9, &format!("{t} {seam}"));
        }
    }
}

/// The two points on either side of touching: a waist while the cones still meet, refused while
/// the points are within the resolution of each other, then two pits.
#[test]
fn two_points_that_nearly_touch_are_a_waist_or_refused_or_two_pits() {
    for (t, builds) in [
        (21.99995, true),
        (22.0, false),
        (22.000021, true),
        (22.125, true),
    ] {
        let outline = [
            [0.0, -1.0],
            [12.0, -1.0],
            [10.0, 1.0],
            [10.0, t - 1.0],
            [12.0, t + 1.0],
            [0.0, t + 1.0],
        ];
        for seam in [0.0, 153.0] {
            let b = cut(t, &outline, At { seam, ..HERE });
            let made = del(&b, &walls(&b, 10.0));
            if builds {
                // Each cone down to the middle or to its point, whichever comes first.
                let want = 1200.0 * t - 2.0 * pit(t / 2.0, 11.0);
                holds(&made.unwrap(), want, 1e-9, &format!("{t} {seam}"));
            } else {
                assert_eq!(why(&made.unwrap_err()), Some(NoClosure::NoMeet), "{t}");
            }
        }
    }
}

/// A bore of radius one along the plate at `(y, z)`.
fn bore(y: f64, z: f64) -> Brep {
    let f = Frame::new(Point3::new(-21.0, y, z), Vec3::new(1.0, 0.0, 0.0), UP).unwrap();
    scx_make::cylinder(&f, mm(1.0), mm(42.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A bore across the plate that crosses the hole, through the point the cone would run on to,
/// through the cone above it or through the wall below it: refused, not filled and not cut anew.
#[test]
fn a_bore_that_crosses_the_hole_is_refused() {
    let whole = cut(20.0, &chamfered(20.0, 7.0, 1.0), HERE);
    for z in [6.0, 12.0, 14.0] {
        let b = both(&whole, &bore(0.0, z), BooleanOp::Subtract);
        let e = del(&b, &walls(&b, 7.0)).unwrap_err();
        assert!(
            matches!(
                e,
                LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MixedLoops { .. }))
            ),
            "{z}: {e:?}"
        );
    }
}

/// A bore along the plate beside the hole, clear of its mouth, stays as it is.
#[test]
fn a_bore_beside_the_hole_stays() {
    let whole = cut(20.0, &chamfered(20.0, 7.0, 1.0), HERE);
    let pit = del(&whole, &walls(&whole, 7.0)).unwrap();
    for (y, z) in [(10.0, 6.0), (10.0, 14.0)] {
        let bore = bore(y, z);
        let b = both(&whole, &bore, BooleanOp::Subtract);
        let made = del(&b, &walls(&b, 7.0)).unwrap();
        let want = vol(&both(&pit, &bore, BooleanOp::Subtract));
        holds(&made, want, 1e-9, &format!("{y} {z}"));
    }
}

/// The cone's point on the underside, or within the resolution of it: the pit would touch the
/// underside in one point.
#[test]
fn a_point_on_the_underside_is_refused() {
    for off in [0.0, 5e-6, -5e-6] {
        let t = 11.0 + off;
        let b = cut(t, &chamfered(t, 10.0, 1.0), HERE);
        let e = del(&b, &walls(&b, 10.0)).unwrap_err();
        assert_eq!(why(&e), Some(NoClosure::NoMeet), "{off}: {e:?}");
    }
}

/// A boss's wall deleted under its top. A top that widens upward narrows to a point over the
/// plate, and would hang loose: refused. One chamfered runs out to the plate, and is refused where
/// the plate ends before it.
#[test]
fn a_boss_runs_on_to_the_plate_or_is_refused() {
    let boss = |outline: &[[f64; 2]], r: f64| {
        let b = both(&plate(20.0, HERE), &turned(outline, HERE), BooleanOp::Union);
        del(&b, &walls(&b, r))
    };
    let loose = boss(
        &[
            [0.0, 10.0],
            [3.0, 10.0],
            [3.0, 30.0],
            [5.0, 32.0],
            [0.0, 32.0],
        ],
        3.0,
    );
    assert_eq!(why(&loose.unwrap_err()), Some(NoClosure::NoMeet));
    // Slope one from radius 9 at height 30 down to the plate at 20.
    let past = boss(
        &[
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 29.0],
            [9.0, 30.0],
            [0.0, 30.0],
        ],
        10.0,
    );
    assert_eq!(why(&past.unwrap_err()), Some(NoClosure::NotEnclosed));
    let fits = boss(
        &[
            [0.0, 10.0],
            [4.0, 10.0],
            [4.0, 29.0],
            [3.0, 30.0],
            [0.0, 30.0],
        ],
        4.0,
    );
    holds(&fits.unwrap(), 24000.0 + skirt(4.0), 1e-9, "fits");
}

/// A plate with a boss of radius `r` on it, 10 high and chamfered 1.
fn bossed(r: f64) -> Brep {
    let outline = [
        [0.0, 10.0],
        [r, 10.0],
        [r, 29.0],
        [r - 1.0, 30.0],
        [0.0, 30.0],
    ];
    both(
        &plate(20.0, HERE),
        &turned(&outline, HERE),
        BooleanOp::Union,
    )
}

/// What of that boss's chamfer stands on the plate once it has run down to it.
fn skirt(r: f64) -> f64 {
    PI * ((r + 9.0).powi(3) - (r - 1.0).powi(3)) / 3.0
}

/// `b` with its circles at the height `z` cut in `n` arcs.
fn rims_cut(b: &Brep, z: f64, n: usize) -> Brep {
    let rims: Vec<_> = b
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } if (c.frame().origin().z - z).abs() < 1e-9 => Some((e.id(), *interval)),
            _ => None,
        })
        .collect();
    assert_eq!(rims.len(), 1);
    let mut d = b.edit();
    for (e, ivl) in rims {
        let at: Vec<f64> = (1..n)
            .map(|i| ivl.min() + ivl.length() * i as f64 / n as f64)
            .collect();
        d.split_edge_at(e, &at).unwrap();
    }
    d.finish(&doc()).unwrap().0
}

/// Vertices on the circle a boss stands on say nothing of its shape: with the circle whole or in
/// arcs, and with the boss's sides in halves, the chamfer runs down to the plate where it has room
/// and is refused where the plate ends first.
#[test]
fn a_boss_on_a_circle_in_arcs_is_the_boss_on_a_whole_one() {
    let halves = |b: &Brep| {
        let sides: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            .map(scx_brep::Face::id)
            .collect();
        let y = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let across = Surface::Plane(scx_surface::Plane::new(y));
        let tools = [scx_boolean::Tool::Surface(&across)];
        with_cx(|cx| scx_boolean::split_faces(b, &sides, &tools, cx))
            .unwrap()
            .body
    };
    for r in [4.0, 10.0] {
        let whole = bossed(r);
        for (name, b) in [
            ("whole", whole.clone()),
            ("two arcs", rims_cut(&whole, 20.0, 2)),
            ("three arcs", rims_cut(&whole, 20.0, 3)),
            ("chamfer's circle", rims_cut(&whole, 29.0, 2)),
            ("halves", halves(&whole)),
        ] {
            match del(&b, &walls(&b, r)) {
                Ok(made) if r < 5.0 => holds(&made, 24000.0 + skirt(r), 1e-9, name),
                Ok(made) => panic!("{name}: a body of {}", vol(&made)),
                Err(e) => assert_eq!((r, why(&e)), (10.0, Some(NoClosure::NotEnclosed)), "{name}"),
            }
        }
    }
}

/// `b` with the edge from the plate's top at its long side `y = -15` a straight spline of `n` spans.
fn spline_side(b: &Brep, n: usize) -> Brep {
    let on = |e: &scx_brep::Edge<'_>| {
        e.ends().iter().all(|&v| {
            let p = b.vertex(v).unwrap().point();
            (p.y + 15.0).abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9
        })
    };
    let e = b.edges().find(on).unwrap();
    let [p, q] = e.ends().map(|v| b.vertex(v).unwrap().point());
    let inner = (1..n).map(|i| i as f64 / n as f64);
    let knots: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
    // Each point where its three knots average, so the curve runs evenly.
    let points: Vec<[f64; 3]> = knots
        .windows(5)
        .map(|k| {
            let t = (k[1] + k[2] + k[3]) / 3.0;
            [p.x + (q.x - p.x) * t, p.y, p.z]
        })
        .collect();
    let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let mut d = b.edit();
    let interval = curve.domain();
    d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(curve.into()),
        interval,
    };
    for f in e.fins() {
        d.write_pcurves(f.face, &doc()).unwrap();
    }
    d.finish(&doc()).unwrap().0
}

/// The plate's top is read, span by span, on the deletion's own grant: a side twice the spans costs
/// more at the same count of edges, and a grant short of any step runs out, also where the whole
/// reading would find that the top bounds nothing.
#[test]
fn the_flat_a_boss_runs_out_over_is_read_on_the_grant() {
    for r in [4.0, 10.0] {
        let mut costs = Vec::new();
        for n in [100, 200] {
            let b = spline_side(&rims_cut(&bossed(r), 20.0, 2), n);
            let gone = walls(&b, r);
            let run = |limit: u64| {
                let mut budget = Budget::new(limit);
                let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx)));
                (out.map(|d| d.body), budget.used())
            };
            let (out, full) = run(u64::MAX);
            match out {
                Ok(made) => assert!((vol(&made) - 24000.0 - skirt(r)).abs() < 1e-5, "{n}"),
                Err(e) => assert_eq!((r, why(&e)), (10.0, Some(NoClosure::NotEnclosed)), "{n}"),
            }
            costs.push(full);
            let near = full.saturating_sub(6 * n as u64);
            for limit in (0..near).step_by(37).chain(near..full) {
                let (out, used) = run(limit);
                let e = out.unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
                assert!(used > limit, "{limit} of {full}: {used}");
            }
        }
        // Its points, its inner knots, its spans and the region's pieces.
        assert!(costs[1] >= costs[0] + 400, "{r}: {costs:?}");
    }
}

/// With exact NURBS images of its faces the hole heals to the same body, or is refused; it is never
/// another shape.
#[test]
fn nurbs_twins_heal_the_same_or_are_refused() {
    let b = cut(20.0, &chamfered(20.0, 9.0, 2.0), HERE);
    let gone = walls(&b, 9.0);
    let of = |keep: fn(&Surface) -> bool| -> Vec<FaceId> {
        b.faces()
            .filter(|f| keep(f.surface()))
            .map(scx_brep::Face::id)
            .collect()
    };
    for (name, nets, heals) in [
        ("wall", of(|s| matches!(s, Surface::Cylinder(_))), true),
        ("cone", of(|s| matches!(s, Surface::Cone(_))), false),
        ("planes", of(|s| matches!(s, Surface::Plane(_))), false),
        ("all", of(|_| true), false),
    ] {
        let twin = nurbs_twin_of(&b, &nets).unwrap().body;
        match del(&twin, &gone) {
            Ok(made) => holds(&made, 24000.0 - pit(20.0, 11.0), 1e-9, name),
            Err(e) => {
                println!("{name}: {e:?}");
                assert!(!heals, "{name}: {e:?}");
            }
        }
    }
}
