// Written for solidcorex. Apache-2.0.
//! [`dogbone`] judged against closed-form volumes. The part is a 40 x 30 x 20 block with a
//! 20 x 10 pocket 5 deep cut from its top. Each corner relief is a cylinder from the floor
//! up through the open top. Across the corner, the material it takes is the part of its
//! circle outside the pocket's quadrant:
//! - Normal (centre a radius along the bisector): `r^2 (pi/2 - 1)`.
//! - Minimal (`gap` further): two segments at `d = (r + gap) / sqrt 2` from the centre.
//! - T-bone (centred on a wall): half the circle.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use core::sync::atomic::{AtomicBool, Ordering};

use scx_bodyq::{PointClass, classify_point, outward_plane};
use scx_boolean::{BooleanError, BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, Event, NoTrace, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_curve::{Curve, Line};
use scx_fabrication::{
    Corner, Dogbone, DogboneCause, DogboneError, DogboneSkip, Fabricated, Pick, Side, Stage, Style,
    Why, decode, dogbone, encode,
};
use scx_make::{Span, cylinder, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::block;

type Out = Result<Fabricated<DogboneSkip>, DogboneError>;

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

const SLAB: f64 = 40.0 * 30.0 * 20.0;
const POCKET: f64 = 20.0 * 10.0 * 5.0;
const DEPTH: f64 = 5.0;

/// The block with the pocket [10, 30] x [10, 20] x [15, 20].
fn pocketed() -> Brep {
    let doc = Document::default();
    let slab = block(
        &frame([0.0; 3]),
        [40.0, 30.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let tool = block(
        &frame([10.0, 10.0, 15.0]),
        [20.0, 10.0, 10.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    run(|cx| boolean(&slab, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The pocket's floor: outward +z at z = 15.
fn floor(b: &Brep) -> FaceId {
    b.faces()
        .map(scx_brep::Face::id)
        .find(|&f| {
            let p = outward_plane(b, f).unwrap();
            p.outward.z > 0.5 && (p.point.z - 15.0).abs() < 1e-9
        })
        .unwrap()
}

/// The vertical edges whose ends lie in `xs` x `ys`, between `z0` and `z1`.
fn vertical(b: &Brep, xs: [f64; 2], ys: [f64; 2], z: [f64; 2]) -> Vec<EdgeId> {
    let on = |v: f64, set: [f64; 2]| set.iter().any(|s| (v - s).abs() < 1e-9);
    b.edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.x - q.x).abs() < 1e-9
                && (p.y - q.y).abs() < 1e-9
                && on(p.x, xs)
                && on(p.y, ys)
                && on(p.z.min(q.z), [z[0]; 2])
                && on(p.z.max(q.z), [z[1]; 2])
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn params(edges: Vec<EdgeId>, faces: Vec<FaceId>, r: f64, style: Style) -> Dogbone {
    Dogbone {
        edges,
        faces,
        radius: r,
        style,
        max_angle: PI / 2.0,
        along: None,
    }
}

/// The dogbone run twice: the same result, that the full check finds nothing in, the input
/// unchanged.
fn twice(body: &Brep, p: &Dogbone) -> Out {
    let before = body.clone();
    let a = run(|cx| dogbone(body, p, cx));
    let b = run(|cx| dogbone(body, p, cx));
    assert!(body.same_content(&before), "input unchanged");
    match (&a, &b) {
        (Ok(a), Ok(b)) => {
            assert!(a.body.body().same_content(b.body.body()), "same twice");
            assert_eq!(a.changes, b.changes);
            let found = run(|cx| scx_check::check(a.body.body(), cx, scx_check::Scope::Full));
            let found = found.unwrap();
            assert!(
                found.is_clean(),
                "{:?}, open {:?}",
                found.list,
                found.undecided
            );
        }
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a
}

fn relieved(p: &Dogbone, b: &Brep) -> f64 {
    volume(twice(b, p).unwrap().body.body())
}

fn segments(r: f64, d: f64) -> f64 {
    2.0 * (r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt())
}

#[test]
fn normal_relief_from_the_floor() {
    let b = pocketed();
    near(volume(&b), SLAB - POCKET, "pocket");
    let r = 1.5;
    let got = relieved(&params(vec![], vec![floor(&b)], r, Style::Normal), &b);
    near(
        got,
        SLAB - POCKET - 4.0 * DEPTH * r * r * (PI / 2.0 - 1.0),
        "normal",
    );
}

#[test]
fn normal_relief_from_the_edges() {
    let b = pocketed();
    let edges = vertical(&b, [10.0, 30.0], [10.0, 20.0], [15.0, 20.0]);
    assert_eq!(edges.len(), 4);
    let r = 1.5;
    let got = relieved(&params(edges, vec![], r, Style::Normal), &b);
    near(
        got,
        SLAB - POCKET - 4.0 * DEPTH * r * r * (PI / 2.0 - 1.0),
        "normal",
    );
}

#[test]
fn minimal_relief() {
    let b = pocketed();
    let (r, gap) = (1.5, 0.3);
    let style = Style::Minimal { gap };
    let got = relieved(&params(vec![], vec![floor(&b)], r, style), &b);
    let d = (r + gap) / 2.0_f64.sqrt();
    near(got, SLAB - POCKET - 4.0 * DEPTH * segments(r, d), "minimal");
}

#[test]
fn t_bone_relief() {
    let b = pocketed();
    let r = 1.5;
    for side in [Side::Longer, Side::Shorter] {
        let style = Style::TBone { side };
        let got = relieved(&params(vec![], vec![floor(&b)], r, style), &b);
        near(
            got,
            SLAB - POCKET - 4.0 * DEPTH * PI * r * r / 2.0,
            "t-bone",
        );
    }
}

#[test]
fn convex_edges_relieve_nothing() {
    let b = pocketed();
    let edges = vertical(&b, [0.0, 40.0], [0.0, 30.0], [0.0, 20.0]);
    assert_eq!(edges.len(), 4);
    let err = twice(&b, &params(edges, vec![], 1.0, Style::Normal)).unwrap_err();
    assert_eq!(err.stage, Stage::Make);
    match err.cause {
        DogboneCause::NoRelief(skips) => assert_eq!(skips.len(), 4),
        e => panic!("{e}"),
    }
}

/// The prism over the outline `at` (a counter-clockwise polygon) from `z[0]` to `z[1]`.
fn prism(at: &[[f64; 2]], z: [f64; 2]) -> Brep {
    let p = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
    let lines = (0..at.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    let region = Region::new(lines, Vec::new(), Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
    run(|cx| extrude(&region, &frame([0.0; 3]), span, cx))
        .unwrap()
        .body
}

/// `a` without `b`.
fn less(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `body` without all that lies above the plane `z = c[0] + c[1] x + c[2] y`.
fn cut_above(body: &Brep, c: [f64; 3]) -> Brep {
    let up = Vec3::new(-c[1], -c[2], 1.0);
    let along = Vec3::new(1.0, 0.0, c[1]);
    let f = Frame::new(Point3::new(0.0, 0.0, c[0]), up, along).unwrap();
    let corner = f.origin() - f.x().as_vec() * 200.0 - f.y().as_vec() * 200.0;
    let f = Frame::new(corner, up, along).unwrap();
    let size = [400.0, 400.0, 100.0].map(Length::from_mm);
    less(body, &block(&f, size, &Document::default()).unwrap().body)
}

/// Whether the body has material at `p`.
fn solid(b: &Brep, p: [f64; 3]) -> bool {
    let at = Point3::new(p[0], p[1], p[2]);
    match classify_point(b, at, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(id) => b.region(id).unwrap().is_solid(),
        other => panic!("{p:?}: {other:?}"),
    }
}

/// The edge that runs up from the point `(x, y)`.
fn upright(b: &Brep, x: f64, y: f64) -> EdgeId {
    let on = |p: Point3| (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9;
    let all: Vec<_> = b
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(all.len(), 1, "one edge at ({x}, {y})");
    all[0]
}

/// The area of the part of a circle of radius `r` outside a corner of angle `t`, its centre
/// `far` along the corner's bisector: the whole circle's, less the two circular segments the
/// walls leave it where the corner lies outside the circle; and by the corner's own closed form
/// where the circle passes through it.
fn outside(r: f64, t: f64, far: f64) -> f64 {
    if far > r {
        segments(r, far * fmath::sin(t / 2.0))
    } else {
        assert_eq!(far, r);
        r * r * (PI - t - fmath::sin(t))
    }
}

/// A corner of any angle: a three-sided pocket whose corner at (20, 10) opens by `t`, relieved at
/// that corner alone in each style, against the closed form.
#[test]
fn a_corner_of_any_angle_has_its_closed_form_relief() {
    let r = 1.0;
    for degrees in [30.0_f64, 60.0, 90.0, 120.0, 150.0] {
        let t = degrees.to_radians();
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let corners = [
            [20.0, 10.0],
            [40.0, 10.0],
            [20.0 + 14.0 * c, 10.0 + 14.0 * s],
        ];
        let slab = prism(
            &[[0.0, 0.0], [60.0, 0.0], [60.0, 40.0], [0.0, 40.0]],
            [0.0, 20.0],
        );
        let b = less(&slab, &prism(&corners, [15.0, 25.0]));
        let whole = volume(&b);
        let e = upright(&b, 20.0, 10.0);
        // on one wall: half the circle beyond it, and what of the other half the other wall cuts
        let beyond = PI / 2.0 - t - fmath::sin(2.0 * t) / 2.0;
        let on_wall = r * r * (PI / 2.0 + if t < PI / 2.0 { beyond } else { 0.0 });
        for (style, area) in [
            (Style::Normal, outside(r, t, r)),
            (Style::Minimal { gap: 0.0 }, outside(r, t, r)),
            (Style::Minimal { gap: 0.02 }, outside(r, t, r + 0.02)),
            (Style::TBone { side: Side::Longer }, on_wall),
            (
                Style::TBone {
                    side: Side::Shorter,
                },
                on_wall,
            ),
        ] {
            let mut p = params(vec![e], vec![], r, style);
            p.max_angle = PI;
            let what = format!("{degrees} degrees, {style:?}");
            near(relieved(&p, &b), whole - DEPTH * area, &what);
            // the widest corner relieved is this one, or a little less
            p.max_angle = t;
            near(relieved(&p, &b), whole - DEPTH * area, &what);
            p.max_angle = t - 1e-3;
            skipped(&b, &p, &[Why::Corner(Corner::TooOpen)]);
        }
    }
}

/// The dogbone gives nothing, and names these reasons, in order.
#[track_caller]
fn skipped(b: &Brep, p: &Dogbone, want: &[Why]) {
    let err = twice(b, p).unwrap_err();
    assert_eq!(err.stage, Stage::Make);
    let DogboneCause::NoRelief(skips) = err.cause else {
        panic!("{err}");
    };
    let got: Vec<Why> = skips.iter().map(|s| s.why).collect();
    assert_eq!(got, want);
}

/// A T-bone's circle sits on the wall asked for: the material beside that wall is gone and the
/// material beside the other is there. Where both walls are as long, the two sides are still two
/// walls, one each.
#[test]
fn a_t_bone_sits_on_the_wall_asked_for() {
    let r = 1.5;
    for (size, square) in [
        ([20.0, 10.0], false),
        ([10.0, 20.0], false),
        ([12.0, 12.0], true),
    ] {
        let slab = prism(
            &[[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]],
            [0.0, 20.0],
        );
        let [w, h] = size;
        let hole = [
            [10.0, 10.0],
            [10.0 + w, 10.0],
            [10.0 + w, 10.0 + h],
            [10.0, 10.0 + h],
        ];
        let b = less(&slab, &prism(&hole, [15.0, 25.0]));
        for (x, y, sx, sy) in [
            (10.0, 10.0, 1.0, 1.0),
            (10.0 + w, 10.0, -1.0, 1.0),
            (10.0 + w, 10.0 + h, -1.0, -1.0),
            (10.0, 10.0 + h, 1.0, -1.0),
        ] {
            let e = upright(&b, x, y);
            let taken = [Side::Longer, Side::Shorter].map(|side| {
                let p = params(vec![e], vec![], r, Style::TBone { side });
                let out = twice(&b, &p).unwrap();
                let out = out.body.body();
                near(
                    volume(out),
                    volume(&b) - DEPTH * PI * r * r / 2.0,
                    "half a circle",
                );
                // beside the wall along x, and beside the wall along y
                [
                    !solid(out, [x + sx * 1.5, y - sy * 0.75, 17.0]),
                    !solid(out, [x - sx * 0.75, y + sy * 1.5, 17.0]),
                ]
            });
            assert_ne!(taken[0], taken[1], "{size:?} at ({x}, {y})");
            assert!(taken.iter().all(|t| t[0] != t[1]), "{size:?} at ({x}, {y})");
            // as long: the longer is the one the other follows counter-clockwise, seen from above
            let first = if square { sx * sy > 0.0 } else { w > h };
            assert_eq!(taken[0][0], first, "{size:?} at ({x}, {y})");
        }
    }
}

/// How far the outside part of a circle through a square corner reaches: its first moment along
/// each wall, the circle's centre a radius along the bisector.
fn moment(r: f64) -> f64 {
    r * r * r * (PI / 2.0 - 4.0 / 3.0) / 2.0_f64.sqrt()
}

/// An open top that leans: the relief runs through all of it. The top falls and rises along x and
/// along both; the volume taken is the closed form's, and nothing is left standing above it.
#[test]
fn a_relief_runs_out_through_a_leaning_top() {
    for r in [0.5, 2.0] {
        for (sx, sy) in [
            (0.2, 0.0),
            (-0.5, 0.0),
            (0.0, 1.0),
            (0.4, 0.3),
            (-0.3, -0.4),
            (2.0, 0.0),
        ] {
            let slab = prism(
                &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
                [0.0, 120.0],
            );
            let hole = [[10.0, 10.0], [30.0, 10.0], [30.0, 20.0], [10.0, 20.0]];
            let b = less(&slab, &prism(&hole, [15.0, 130.0]));
            // the top is 60 over the corner at (10, 10)
            let b = cut_above(&b, [60.0 - 10.0 * sx - 10.0 * sy, sx, sy]);
            let whole = volume(&b);
            let p = params(vec![upright(&b, 10.0, 10.0)], vec![], r, Style::Normal);
            let taken = 45.0 * r * r * (PI / 2.0 - 1.0) + (sx + sy) * moment(r);
            near(
                relieved(&p, &b),
                whole - taken,
                &format!("r {r}, top ({sx}, {sy})"),
            );
        }
    }
}

/// A floor that leans: the relief stops where the floor is highest under it, so that it never
/// goes below the floor. The volume taken is the closed form's.
#[test]
fn a_relief_stops_at_a_leaning_floor() {
    for r in [0.5, 2.0] {
        for (sx, sy) in [
            (0.2, 0.0),
            (-0.5, 0.0),
            (0.0, 1.0),
            (0.4, 0.3),
            (-0.3, -0.4),
        ] {
            let slab = prism(
                &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
                [0.0, 60.0],
            );
            let hole = [[10.0, 10.0], [30.0, 10.0], [30.0, 20.0], [10.0, 20.0]];
            let tool = prism(&hole, [1.0, 70.0]);
            // the floor is 30 at the corner at (10, 10)
            let floor = [30.0 - 10.0 * sx - 10.0 * sy, sx, sy];
            let low = cut_above(&tool, floor);
            let b = less(&slab, &less(&tool, &low));
            let whole = volume(&b);
            for style in [Style::Normal, Style::TBone { side: Side::Longer }] {
                let p = params(vec![upright(&b, 10.0, 10.0)], vec![], r, style);
                let (cx, cy, area) = match style {
                    Style::Normal => {
                        let c = r / 2.0_f64.sqrt();
                        (c, c, r * r * (PI / 2.0 - 1.0))
                    }
                    _ => (r, 0.0, PI * r * r / 2.0),
                };
                // the floor's highest point under the circle, over the corner
                let rise = sx * cx + sy * cy + r * fmath::hypot(sx, sy);
                let what = format!("r {r}, floor ({sx}, {sy}), {style:?}");
                near(
                    relieved(&p, &b),
                    whole - area * (30.0 - rise.max(0.0)),
                    &what,
                );
            }
        }
    }
}

/// A slot through the whole block: open at both ends, the relief runs out of both.
#[test]
fn a_relief_of_a_hole_right_through_runs_out_of_both_ends() {
    let slab = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        [0.0, 20.0],
    );
    let hole = [[10.0, 10.0], [30.0, 10.0], [30.0, 20.0], [10.0, 20.0]];
    let b = less(&slab, &prism(&hole, [-5.0, 25.0]));
    let r = 1.5;
    let edges = vertical(&b, [10.0, 30.0], [10.0, 20.0], [0.0, 20.0]);
    let area = r * r * (PI / 2.0 - 1.0);
    near(
        relieved(&params(edges, vec![], r, Style::Normal), &b),
        20.0 * (1200.0 - 200.0 - 4.0 * area),
        "through",
    );
}

/// Each reason a pick gets no relief, by its name; and a pick that gets none beside one that does
/// is reported, not refused.
#[test]
fn a_pick_without_a_relief_says_why() {
    let b = pocketed();
    let corner = upright(&b, 10.0, 10.0);
    // the pocket's edge at its floor, along x: an inside corner of its own
    let low = b
        .edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            [p, q]
                .iter()
                .all(|p| (p.y - 10.0).abs() < 1e-9 && (p.z - 15.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let mut p = params(vec![low], vec![], 1.0, Style::Normal);
    p.along = Some(Vec3::new(0.0, 0.0, 3.0));
    skipped(&b, &p, &[Why::NotAlong]);
    // the direction is a line: either way along it does
    for z in [3.0, -3.0] {
        p.along = Some(Vec3::new(0.0, 0.0, z));
        p.edges = vec![corner, low, corner];
        let done = twice(&b, &p).unwrap();
        let got: Vec<_> = done.report.skipped.iter().map(|s| s.cause).collect();
        let want = DogboneSkip {
            pick: Pick::Edge(low),
            why: Why::NotAlong,
        };
        assert_eq!(got, [want]);
        near(
            volume(done.body.body()),
            SLAB - POCKET - DEPTH * (PI / 2.0 - 1.0),
            "one corner once",
        );
    }
    // a circle far enough along the bisector touches neither wall
    let gap = 2.0_f64.sqrt() - 1.0;
    for (gap, reached) in [(gap - 1e-3, true), (gap + 1e-3, false), (3.0, false)] {
        let p = params(vec![corner], vec![], 1.0, Style::Minimal { gap });
        if reached {
            let taken = DEPTH * segments(1.0, (1.0 + gap) / 2.0_f64.sqrt());
            near(relieved(&p, &b), SLAB - POCKET - taken, "just reached");
        } else {
            skipped(&b, &p, &[Why::Corner(Corner::Unreached)]);
        }
    }
    // the block's underside has only outside corners; a side of the pocket has none along itself
    let under = b
        .faces()
        .map(scx_brep::Face::id)
        .find(|&f| outward_plane(&b, f).unwrap().outward.z < -0.5)
        .unwrap();
    let p = params(vec![], vec![under], 1.0, Style::Normal);
    skipped(&b, &p, &[Why::Corner(Corner::Convex); 4]);
    let slab = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 40.0]], [0.0, 20.0]);
    let slant = slab
        .faces()
        .map(scx_brep::Face::id)
        .find(|&f| {
            let n = outward_plane(&slab, f).unwrap().outward;
            n.x > 0.5 && n.y > 0.5
        })
        .unwrap();
    let p = params(vec![], vec![slant], 1.0, Style::Normal);
    skipped(&slab, &p, &[Why::NoCorners]);
}

/// A round hole: its wall is no plane and its rims are no lines.
#[test]
fn round_picks_are_named() {
    let slab = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        [0.0, 20.0],
    );
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(30.0));
    let drill = run(|cx| cylinder(&frame([20.0, 15.0, -5.0]), r, h, cx)).unwrap();
    let b = less(&slab, &drill.body);
    let wall = b
        .faces()
        .map(scx_brep::Face::id)
        .find(|&f| outward_plane(&b, f).is_err())
        .unwrap();
    let rim = b
        .face(wall)
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|f| f.face != wall))
        .unwrap()
        .id();
    let p = params(vec![rim], vec![wall], 1.0, Style::Normal);
    skipped(&b, &p, &[Why::NotStraight, Why::NotPlanar]);
}

/// A corner too short for what a leaning floor takes from it, and a top too steep to run out of.
#[test]
fn a_corner_without_room_is_skipped() {
    // the floor rises along x by a half; the corner is 1 deep
    let slab = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        [0.0, 60.0],
    );
    let hole = [[10.0, 10.0], [30.0, 10.0], [30.0, 20.0], [10.0, 20.0]];
    let tool = prism(&hole, [1.0, 70.0]);
    let s = 0.5;
    let low = cut_above(&tool, [59.0 - 10.0 * s, s, 0.0]);
    let b = less(&slab, &less(&tool, &low));
    let e = upright(&b, 10.0, 10.0);
    // it takes s (r + r / sqrt 2) of the 1 there is
    let full = 1.0 / (s * (1.0 + 0.5_f64.sqrt()));
    let near_full = params(vec![e], vec![], full - 1e-3, Style::Normal);
    assert!(relieved(&near_full, &b) < volume(&b));
    let over = params(vec![e], vec![], full + 1e-3, Style::Normal);
    skipped(&b, &over, &[Why::Corner(Corner::Overhang)]);
    // far past it as well, and beside a corner that has room: named, not passed over
    let wide = params(vec![e], vec![], 4.0, Style::Normal);
    skipped(&b, &wide, &[Why::Corner(Corner::Overhang)]);
    // the floor falls along y: 1 deep at (10, 10) as before, 11 deep at (10, 20)
    let low = cut_above(&tool, [59.0 - 10.0 * s + 10.0, s, -1.0]);
    let b = less(&slab, &less(&tool, &low));
    let (shallow, deep) = (upright(&b, 10.0, 10.0), upright(&b, 10.0, 20.0));
    let r = 1.5;
    let done = twice(&b, &params(vec![shallow, deep], vec![], r, Style::Normal)).unwrap();
    let got: Vec<_> = done.report.skipped.iter().map(|s| s.cause).collect();
    let want = DogboneSkip {
        pick: Pick::Edge(shallow),
        why: Why::Corner(Corner::Overhang),
    };
    assert_eq!(got, [want]);
    let c = r / 2.0_f64.sqrt();
    let rise = s * c + c + r * fmath::hypot(s, 1.0);
    let taken = (11.0 - rise) * r * r * (PI / 2.0 - 1.0);
    near(
        volume(done.body.body()),
        volume(&b) - taken,
        "the deep corner",
    );
    // so large a circle would run on by more than the largest size
    let b = pocketed();
    let b = cut_above(&b, [15.5, 0.1, 0.0]);
    let e = upright(&b, 10.0, 10.0);
    let huge = params(vec![e], vec![], 9.0e5, Style::Normal);
    skipped(&b, &huge, &[Why::Corner(Corner::TooLong)]);
}

fn refused(p: &Dogbone, want: &str) {
    let b = pocketed();
    let err = twice(&b, p).unwrap_err();
    assert_eq!(err.stage, Stage::Params, "{err}");
    assert_eq!(err.cause.name(), want, "{err}");
    assert_eq!(err.kind(), ErrorKind::Refused);
}

#[test]
fn bad_parameters_are_refused() {
    let b = pocketed();
    let f = floor(&b);
    refused(&params(vec![], vec![f], 0.0, Style::Normal), "radius");
    refused(&params(vec![], vec![f], f64::NAN, Style::Normal), "radius");
    refused(
        &params(vec![], vec![f], 1.0, Style::Minimal { gap: -1.0 }),
        "gap",
    );
    let mut wide = params(vec![], vec![f], 1.0, Style::Normal);
    wide.max_angle = 4.0;
    refused(&wide, "max_angle");
    refused(
        &params(vec![EdgeId::from_raw(100_000)], vec![], 1.0, Style::Normal),
        "no_edge",
    );
    refused(
        &params(vec![], vec![FaceId::from_raw(100_000)], 1.0, Style::Normal),
        "no_face",
    );
}

#[test]
fn parameters_are_canonical() {
    let b = pocketed();
    let p = Dogbone {
        along: Some(Vec3::new(0.0, 0.0, 1.0)),
        ..params(
            vec![],
            vec![floor(&b)],
            1.0,
            Style::TBone {
                side: Side::Shorter,
            },
        )
    };
    let bytes = encode(&p).unwrap();
    assert_eq!(decode::<Dogbone>(&bytes).unwrap(), p);
    assert_eq!(encode(&decode::<Dogbone>(&bytes).unwrap()).unwrap(), bytes);
}

/// The names given for the picks `p` skips, by edge, and the volume it takes.
fn taken(b: &Brep, p: &Dogbone) -> (Vec<DogboneSkip>, f64) {
    let done = twice(b, p).unwrap();
    let skips = done.report.skipped.iter().map(|s| s.cause).collect();
    (skips, volume(b) - volume(done.body.body()))
}

/// A pocket under a leaning top whose floor leans the other way: at the corner (10, 10) it is 1
/// deep and at (10, 20) 11. As the radius grows the shallow corner's relief starts higher over the
/// floor, till no stock is left over its start: it is skipped by name, by itself and beside the
/// deep one, in either order and either way round. While it takes anything, it is made.
#[test]
fn a_relief_that_starts_over_a_leaning_top_is_skipped_by_name() {
    let slab = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        [0.0, 100.0],
    );
    let hole = [[10.0, 10.0], [30.0, 10.0], [30.0, 20.0], [10.0, 20.0]];
    let tool = prism(&hole, [1.0, 110.0]);
    // the top falls away from the pocket's side, by a tenth, or rises: the slopes of top and floor
    for (top, rows) in [
        (-0.1, [(1.2, true), (1.45, false), (2.0, false)]),
        // the circle's furthest point is in the opening here, higher than any stock it reaches
        (0.1, [(1.2, true), (1.59, true), (1.64, false)]),
    ] {
        for mirrored in [false, true] {
            let at = |x: f64| if mirrored { 40.0 - x } else { x };
            let plane = |z: f64, sx: f64, sy: f64| {
                // z at (10, 10), its slopes there
                let sx = if mirrored { -sx } else { sx };
                [z - at(10.0) * sx - 10.0 * sy, sx, sy]
            };
            let low = cut_above(&tool, plane(59.0, 0.5, -1.0));
            let b = less(&cut_above(&slab, plane(60.0, top, 0.0)), &less(&tool, &low));
            let (shallow, deep) = (upright(&b, at(10.0), 10.0), upright(&b, at(10.0), 20.0));
            for (r, cuts) in rows {
                let what = format!("top {top}, mirrored {mirrored}, r {r}");
                let picks = |edges: Vec<EdgeId>| params(edges, vec![], r, Style::Normal);
                let named = DogboneSkip {
                    pick: Pick::Edge(shallow),
                    why: Why::Corner(Corner::Overhang),
                };
                let (none, alone) = taken(&b, &picks(vec![deep]));
                assert_eq!(none, [], "{what}");
                let own = if cuts {
                    let (none, own) = taken(&b, &picks(vec![shallow]));
                    assert_eq!(none, [], "{what}");
                    assert!(own > 1e-6, "{what}: {own}");
                    own
                } else {
                    skipped(&b, &picks(vec![shallow]), &[named.why]);
                    0.0
                };
                if (top, r) == (-0.1, 1.45) {
                    near(alone, 9.358_660_603_3, &what);
                }
                if (top, r) == (-0.1, 1.2) {
                    assert!((own - 0.046_051_98).abs() < 1e-6, "{what}: {own}");
                }
                for edges in [vec![shallow, deep], vec![deep, shallow]] {
                    let (skips, both) = taken(&b, &picks(edges));
                    let want: &[DogboneSkip] = if cuts { &[] } else { &[named] };
                    assert_eq!(skips, want, "{what}");
                    near(both, alone + own, &what);
                }
            }
        }
    }
}

/// Where other openings have taken the stock a relief would cut, it is named beside one that cuts,
/// and by itself the cut changes nothing.
#[test]
fn a_relief_whose_stock_is_gone_is_skipped_by_name() {
    // of either wall at (10, 10) only 0.2 is left beside the corner
    let b = less(
        &pocketed(),
        &prism(
            &[[10.2, 2.0], [29.0, 2.0], [29.0, 11.0], [10.2, 11.0]],
            [15.0, 25.0],
        ),
    );
    let b = less(
        &b,
        &prism(
            &[[2.0, 10.2], [11.0, 10.2], [11.0, 19.0], [2.0, 19.0]],
            [15.0, 25.0],
        ),
    );
    let (gone, there) = (upright(&b, 10.0, 10.0), upright(&b, 30.0, 20.0));
    let style = Style::Minimal { gap: 0.3 };
    let (_, alone) = taken(&b, &params(vec![there], vec![], 1.0, style));
    for edges in [vec![gone, there], vec![there, gone]] {
        let (skips, both) = taken(&b, &params(edges, vec![], 1.0, style));
        let want = DogboneSkip {
            pick: Pick::Edge(gone),
            why: Why::Corner(Corner::Overhang),
        };
        assert_eq!(skips, [want]);
        near(both, alone, "the other corner alone");
    }
    let err = twice(&b, &params(vec![gone], vec![], 1.0, style)).unwrap_err();
    assert_eq!(
        (err.stage, err.cause),
        (Stage::Boolean, DogboneCause::Misses)
    );
}

/// The pocketed block with a second opening under its corner (10, 10), of the depth `[-5, 5]`, and
/// the stock at the pocket's corner gone as far up as the pocket goes. The edges at (10, 10): the
/// pocket's, whose relief finds nothing, and the lower opening's.
fn stacked() -> (Brep, EdgeId, EdgeId) {
    let mut b = pocketed();
    for (at, z) in [
        (
            [[10.2, 2.0], [29.0, 2.0], [29.0, 11.0], [10.2, 11.0]],
            [15.0, 25.0],
        ),
        (
            [[2.0, 10.2], [11.0, 10.2], [11.0, 19.0], [2.0, 19.0]],
            [15.0, 25.0],
        ),
        (
            [[10.0, 10.0], [30.0, 10.0], [30.0, 20.0], [10.0, 20.0]],
            [-5.0, 5.0],
        ),
    ] {
        b = less(&b, &prism(&at, z));
    }
    let edge = |z: [f64; 2]| {
        let found = vertical(&b, [10.0; 2], [10.0; 2], z);
        assert_eq!(found.len(), 1);
        found[0]
    };
    let (gone, there) = (edge([15.0, 20.0]), edge([0.0, 5.0]));
    (b, gone, there)
}

/// Two reliefs on one line, over different stretches of it: the wall one leaves is not the
/// other's, which finds no stock and is named.
#[test]
fn a_relief_over_another_on_its_line_is_not_taken_for_it() {
    let (b, gone, there) = stacked();
    let style = Style::Minimal { gap: 0.3 };
    let picks = |edges: Vec<EdgeId>| params(edges, vec![], 1.0, style);
    let err = twice(&b, &picks(vec![gone])).unwrap_err();
    assert_eq!(err.cause, DogboneCause::Misses);
    let (none, alone) = taken(&b, &picks(vec![there]));
    assert_eq!(none, []);
    assert!((alone - 0.427_489_534_4).abs() < 1e-8, "{alone}");
    let want = DogboneSkip {
        pick: Pick::Edge(gone),
        why: Why::Corner(Corner::Overhang),
    };
    for edges in [vec![gone, there], vec![there, gone]] {
        let (skips, both) = taken(&b, &picks(edges));
        assert_eq!(skips, [want]);
        near(both, alone, "the lower corner alone");
    }
}

/// The two corners at the end of a slot as wide as the bit, each relieved on the short wall, ask
/// for one cylinder: both took the half disc, and neither is named.
#[test]
fn two_corners_that_share_a_relief_both_have_it() {
    let slab = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        [0.0, 20.0],
    );
    let slot = [[10.0, 10.0], [30.0, 10.0], [30.0, 12.0], [10.0, 12.0]];
    let b = less(&slab, &prism(&slot, [15.0, 25.0]));
    let ends = [upright(&b, 10.0, 10.0), upright(&b, 10.0, 12.0)];
    let style = Style::TBone {
        side: Side::Shorter,
    };
    for edges in [ends.to_vec(), vec![ends[1], ends[0]]] {
        let (skips, took) = taken(&b, &params(edges, vec![], 1.0, style));
        assert_eq!(skips, []);
        near(took, 5.0 * PI / 2.0, "half a disc");
    }
}

/// Sees a phase begin, and stops the operation there if asked to.
struct Watch<'a> {
    phase: &'static str,
    stop: &'a Stop,
    stops: bool,
    seen: AtomicBool,
}

impl Trace for Watch<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.phase) {
            self.seen.store(true, Ordering::Relaxed);
            if self.stops {
                self.stop.set();
            }
        }
    }
}

/// To tell which reliefs took nothing is work of the operation: it is in the report, it runs out
/// with the budget the cut has left, at the walls read as at a relief's own cut, and it stops.
#[test]
fn telling_idle_reliefs_is_paid_for_and_stops() {
    let (b, gone, there) = stacked();
    // the outcome, whether the cut was done, and what no report carries
    let go = |edges: &[EdgeId], grant: u64, stops: bool| {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new().with_budget(grant), Scratch::new());
        let stop = Stop::new();
        let watch = Watch {
            phase: "dogbone.idle",
            stop: &stop,
            stops,
            seen: AtomicBool::new(false),
        };
        let p = params(edges.to_vec(), vec![], 1.0, Style::Minimal { gap: 0.3 });
        let got = dogbone(
            &b,
            &p,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &watch),
        );
        let seen = watch.seen.load(Ordering::Relaxed);
        let got = got
            .map(|f| (f.report.work, f.report.skipped.len()))
            .map_err(|e| (e.stage, e.cause));
        (got, seen, scratch.unreported())
    };
    let out = |limit: u64| {
        let cause = DogboneCause::Boolean(BooleanError::Exhausted { limit });
        Err((Stage::Boolean, cause))
    };
    for (edges, skips) in [(vec![there], 0), (vec![there, gone], 1)] {
        let (work, named) = go(&edges, u64::MAX, false).0.unwrap();
        assert_eq!(named, skips);
        // the least grant the one cut is done on
        let (mut short, mut done) = (0, work);
        while done - short > 1 {
            let grant = short + (done - short) / 2;
            if go(&edges, grant, false).1 {
                done = grant;
            } else {
                short = grant;
            }
        }
        assert!(done < work, "{done} of {work}");
        // nothing is left for the first wall; all but a unit is left for the last step
        for grant in [done, work - 1] {
            let (got, seen, lost) = go(&edges, grant, false);
            assert_eq!(got, out(grant), "{skips} skipped");
            assert!(seen && lost >= done, "{lost} noted of {grant}");
        }
        // the contract at the end has a grant of its own, and takes more
        assert_eq!(go(&edges, 1 << 20, false).0, Ok((work, skips)));
        let (got, _, lost) = go(&edges, u64::MAX, true);
        let stopped = DogboneCause::Boolean(BooleanError::Cancelled);
        assert_eq!(got, Err((Stage::Boolean, stopped)));
        assert!(lost > 0);
    }
}

/// `body` with `n` lines drawn on each of its two ends, from the corner at (10, 10) over the
/// material around it.
fn fanned(body: &Brep, n: u32) -> Brep {
    let mut body = body.clone();
    for way in [1.0, -1.0] {
        let ends: Vec<_> = body
            .faces()
            .filter_map(|f| Some((f.id(), outward_plane(&body, f.id()).ok()?.outward * way)))
            .filter(|(_, out)| out.z > 0.1)
            .collect();
        let &[(end, out)] = ends.as_slice() else {
            panic!("one end");
        };
        let edge = body.edge(upright(&body, 10.0, 10.0)).unwrap();
        let [a, b] = [edge.start().point(), edge.end().point()];
        let from = if (a.z > b.z) == (way > 0.0) { a } else { b };
        let cuts: Vec<Cut> = (0..n)
            .map(|i| {
                let turn = 0.5 * PI + 1.5 * PI * (f64::from(i) + 0.37) / f64::from(n);
                let (s, c) = fmath::sin_cos(turn);
                let along = Vec3::new(c, s, -(c * out.x + s * out.y) / out.z);
                let line = Line::new(from, along * (1.0 / along.length())).unwrap();
                Cut::over(Curve::Line(line), Extent1d::new(0.0, 150.0).unwrap())
            })
            .collect();
        if n > 0 {
            body = run(|cx| imprint_curves(&body, end, &cuts, cx))
                .unwrap()
                .done
                .body;
        }
    }
    let ends = body.edge(upright(&body, 10.0, 10.0)).unwrap().ends();
    for v in ends {
        assert_eq!(body.vertex(v).unwrap().edges().count(), n as usize + 3);
    }
    body
}

/// The outline of a corner at (10, 10).
const ELL: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [40.0, 0.0],
    [40.0, 10.0],
    [10.0, 10.0],
    [10.0, 30.0],
    [0.0, 30.0],
];

/// Lines drawn on the ends of a corner change nothing of its relief: not where it cuts, nor where
/// both ends fall away from the corner so fast that it takes nothing. What the reading of the ends
/// costs grows with the faces there and not with their pairs; it runs out with the budget, stops
/// when asked, and is stated of a refusal too.
#[test]
fn ends_of_many_faces_are_read_once_each_and_paid_for() {
    let style = Style::Minimal { gap: 0.3 };
    let flat = prism(&ELL, [0.0, 5.0]);
    let on = |b: &Brep| params(vec![upright(b, 10.0, 10.0)], vec![], 1.0, style);
    let (skips, want) = taken(&flat, &on(&flat));
    assert_eq!(skips, []);
    // the circle's two segments past the walls, 5 long
    let h = 1.3 / 2.0_f64.sqrt();
    near(want, 5.0 * segments(1.0, h), "a single panel");
    let many = fanned(&flat, 12);
    let (skips, got) = taken(&many, &on(&many));
    assert_eq!(skips, []);
    near(got, want, "with lines on both ends");

    // 1 long at the corner and gone half a millimetre out; the circle meets the walls at 0.525
    let tall = prism(&ELL, [-60.0, 60.0]);
    let below = cut_above(&tall, [-10.5, 1.0, 1.0]);
    let lens = less(&cut_above(&tall, [30.5, -1.0, -1.0]), &below);
    // the outcome, and what no report carries
    let go = |b: &Brep, grant: u64, stops: bool| {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new().with_budget(grant), Scratch::new());
        let stop = Stop::new();
        let watch = Watch {
            phase: "dogbone.ends",
            stop: &stop,
            stops,
            seen: AtomicBool::new(false),
        };
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &watch);
        let err = dogbone(b, &on(b), &mut cx).unwrap_err();
        assert_eq!(err.stage, Stage::Make, "{err}");
        (err.cause, scratch.unreported())
    };
    let one = go(&lens, u64::MAX, false).1;
    for n in [20, 60] {
        let b = fanned(&lens, n);
        let none = DogboneCause::NoRelief(vec![DogboneSkip {
            pick: Pick::Edge(upright(&b, 10.0, 10.0)),
            why: Why::Corner(Corner::Overhang),
        }]);
        let (cause, all) = go(&b, u64::MAX, false);
        assert_eq!(cause, none);
        // of each line, on either end: the two sides of its edge, and one face more, whose slope is
        // read and sorted
        assert_eq!(all, one + 8 * u64::from(n));
        assert_eq!(go(&b, all, false), (none, all));
        for grant in [one, all / 2, all - 1] {
            let (cause, spent) = go(&b, grant, false);
            assert_eq!(cause, DogboneCause::Exhausted(Exhausted { limit: grant }));
            assert!((grant..=all).contains(&spent), "{spent} of {grant}");
        }
        // stopped with the faces in hand, before their slopes
        let (cause, spent) = go(&b, u64::MAX, true);
        assert_eq!(cause, DogboneCause::Cancelled);
        assert!(one < spent && spent < all, "{spent} of {all}");
    }
}
