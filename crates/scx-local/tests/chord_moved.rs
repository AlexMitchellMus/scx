// Written for solidcorex. Apache-2.0.
//! A plane that cuts a sliver off a cylinder or a cone along two rulings, moved parallel to itself
//! (row `PF7800`, beside solidcore #37586): each ruling runs on along its own side of the round,
//! however short it is. A wall tangent to the round is the other case (`shell_opened_at_law_round.rs`
//! in scx-offset): it has one ruling, and a side to choose.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use common::{class, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, EdgeShape, FaceId, UseGeom};
use scx_check::Class;
use scx_curve::Curve;
use scx_local::{LocalError, Replaced, replace_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

const RADIUS: f64 = 100.0;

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

/// The distance from the axis of a chord `half` wide to each side.
fn chord(half: f64) -> f64 {
    (RADIUS * RADIUS - half * half).sqrt()
}

/// The way out through the cut: square to the axis of the cylinder; for the cone, whose apex is
/// `RADIUS` up, of the plane through the apex and the chord 0.3 wide to each side.
fn out(cone: bool) -> Vec3 {
    let n = if cone {
        Vec3::new(RADIUS, 0.0, chord(0.3))
    } else {
        Vec3::X
    };
    n * (1.0 / n.length())
}

/// What is left past the plane square to [`out`] through the chord `half`, of a cylinder or of a
/// cone of 45 degrees, `high`.
fn sliver(cone: bool, high: f64, half: f64) -> Brep {
    let back = Frame::new(Point3::ORIGIN, Vec3::Z, -Vec3::X).unwrap();
    let round = with_cx(|cx| {
        if cone {
            scx_make::cone(&back, [mm(RADIUS), mm(RADIUS - high)], mm(high), cx).map(|m| m.body)
        } else {
            scx_make::cylinder(&back, mm(RADIUS), mm(high), cx).map(|m| m.body)
        }
    })
    .unwrap();
    let n = out(cone);
    let up = n.cross(Vec3::Y);
    let corner = Point3::new(chord(half), 0.0, 0.0) - Vec3::Y * 2.0 - up * 8.0;
    let past = with_cx(|cx| {
        let f = Frame::new(corner, n, Vec3::Y).unwrap();
        scx_make::block(&f, [mm(4.0), mm(16.0), mm(8.0)], cx)
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&round, &past, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The chord 0.3 wide to each side goes out to 0.45, and in to 0.2. The section is the same however
/// high the part is: 0.005 is less than it takes a turn of 0.003 to reach the zone over.
#[test]
fn a_chord_moved_parallel_keeps_each_end_on_its_own_side_however_short_its_rulings() {
    for cone in [false, true] {
        for high in [0.005, 5.0] {
            for half in [0.45, 0.2] {
                let what = format!("cone {cone}, {high} high, to {half}");
                let b = sliver(cone, high, 0.3);
                let n = out(cone);
                let (face, frame) = b
                    .faces()
                    .find_map(|f| match f.surface() {
                        Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 0.999 => {
                            Some((f.id(), *p.frame()))
                        }
                        _ => None,
                    })
                    .unwrap();
                let by = (chord(half) - chord(0.3)) * n.x;
                let moved = frame
                    .offset(by * frame.z().as_vec().dot(n).signum())
                    .unwrap();
                let with = [(face, Surface::Plane(Plane::new(moved)))];
                let made = with_cx(|cx| replace_faces(&b, &with, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                assert_eq!(class(&made), Class::Solid, "{what}");
                let truth = sliver(cone, high, half);
                let (v, want) = (vol(&made), vol(&truth));
                assert!(
                    (v - want).abs() <= 1e-6 * want,
                    "{what}: {v} against {want}"
                );
                // each corner on its own side, at the chord's end
                assert_eq!(b.vertices().count(), 4, "{what}");
                for was in b.vertices() {
                    let (p, q) = (was.point(), made.vertex(was.id()).unwrap().point());
                    let r = if cone { RADIUS - p.z } else { RADIUS };
                    let x = chord(half) - if cone { p.z * chord(0.3) / RADIUS } else { 0.0 };
                    let y = (r * r - x * x).sqrt() * p.y.signum();
                    let off = (q - Point3::new(x, y, p.z)).length();
                    assert!(off < 1e-6, "{what}: {p:?} went to {q:?}, not {x} {y}");
                }
            }
        }
    }
}

/// A cylinder of radius 5 clipped at y = 3 has two straight edges there, at x = ±4.
/// Its upper surface is the lower of z = 10 and z = 10 + (x - t) / 2.
/// As t falls through 4, a short arc gives way to a straight edge on the chord.
/// Build either side of the event afresh, without using the moving face.
fn clipped(t: f64) -> Brep {
    with_cx(|cx| {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let cylinder = scx_make::cylinder(&f, mm(5.), mm(10.), cx).unwrap().body;
        let side = Frame::new(Point3::new(-6., -6., -1.), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&side, [mm(12.), mm(9.), mm(14.)], cx)
            .unwrap()
            .body;
        let bar = boolean(&cylinder, &block, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let cut = Frame::new(
            Point3::new(t - 12., -8., 4.),
            Vec3::new(-1., 0., 2.),
            Vec3::new(2., 0., 1.),
        )
        .unwrap();
        let tool = scx_make::block(&cut, [mm(30.), mm(16.), mm(20.)], cx)
            .unwrap()
            .body;
        boolean(&bar, &tool, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn set_cut(body: &Brep, t: f64) -> Brep {
    let (face, frame) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.4 => Some((f.id(), *p.frame())),
            _ => None,
        })
        .unwrap();
    let on = Point3::new(t, 0., 10.);
    let height = (on - frame.origin()).dot(frame.z().as_vec());
    let moved = Surface::Plane(Plane::new(frame.offset(height).unwrap()));
    with_cx(|cx| replace_faces(body, &[(face, moved)], cx))
        .unwrap()
        .body
}

fn same_cut(got: &Brep, want: &Brep) {
    with_cx(|cx| {
        let report = scx_check::check(got, cx, scx_check::Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{report:?}"
        );
        scx_check::contract(got, cx, scx_check::Contacts::Manifold).unwrap();
    });
    assert_eq!(got.faces().len(), want.faces().len());
    assert_eq!(got.edges().len(), want.edges().len());
    assert_eq!(got.vertices().count(), want.vertices().count());
    for a in want.vertices() {
        assert!(
            got.vertices()
                .any(|b| (a.point() - b.point()).length() < 1e-8)
        );
    }
    assert!((vol(got) - vol(want)).abs() < 1e-7);
}

#[test]
fn a_cap_passes_one_end_of_a_chord_and_returns() {
    let stock = clipped(4.5);
    for t in [4.01, 4., 3.99, 3.5] {
        let moved = set_cut(&stock, t);
        same_cut(&moved, &clipped(t));
        same_cut(&set_cut(&moved, 4.5), &stock);
    }
}

#[test]
fn the_chord_can_be_left_at_contact_and_extended_or_shortened_again() {
    let stock = clipped(3.5);
    let at = set_cut(&stock, 4.);
    same_cut(&at, &clipped(4.));
    for t in [3.5, 4.5] {
        let moved = set_cut(&at, t);
        same_cut(&moved, &clipped(t));
        same_cut(&set_cut(&moved, 4.), &at);
    }
}

/// The volume of [`clipped`], or of a 12 by 12 block about it with it as a hole, in closed form:
/// the slope takes half of `t - x` off the height over the width there, the flat a plain segment.
fn cut_volume(t: f64, flat: f64, hole: bool) -> f64 {
    // int of sqrt(25 - x^2), and of x times it
    let root = |x: f64| (25.0 - x * x).max(0.0).sqrt();
    let area =
        |x: f64| (x * root(x) + 25.0 * scx_num::fmath::asin((x / 5.0).clamp(-1.0, 1.0))) / 2.0;
    let first = |x: f64| -scx_num::fmath::powi(root(x), 3) / 3.0;
    let half = root(flat);
    // int over [a, b] of (t - x) times a width of `n` roots and the constant `c`
    let part = |a: f64, b: f64, n: f64, c: f64| {
        let (a, b) = (a.min(t), b.min(t));
        n * (t * (area(b) - area(a)) - (first(b) - first(a)))
            + c * (t * (b - a) - (b * b - a * a) / 2.0)
    };
    let lost =
        part(-5.0, -half, 2.0, 0.0) + part(-half, half, 1.0, flat) + part(half, 5.0, 2.0, 0.0);
    let disk = 2.0 * (area(5.0) - area(half)) * 2.0 + area(half) - area(-half) + 2.0 * half * flat;
    let bar = 10.0 * disk - lost / 2.0;
    if hole {
        let (a, b) = (-6.0, 6.0_f64.min(t));
        1440.0 - 12.0 * (t * (b - a) - (b * b - a * a) / 2.0) / 2.0 - bar
    } else {
        bar
    }
}

/// [`clipped`] with its flat at `flat`; as a `hole`, the block round it less it.
fn cut_at(t: f64, flat: f64, hole: bool) -> Brep {
    with_cx(|cx| {
        let under = if hole { 1.0 } else { 0.0 };
        let f = Frame::new(Point3::new(0., 0., -under), Vec3::Z, Vec3::Y).unwrap();
        let bar = scx_make::cylinder(&f, mm(5.), mm(10. + 2. * under), cx)
            .unwrap()
            .body;
        let side = Frame::new(Point3::new(-6., -6., -2.), Vec3::Z, Vec3::X).unwrap();
        let keep = scx_make::block(&side, [mm(12.), mm(6. + flat), mm(16.)], cx)
            .unwrap()
            .body;
        let mut body = boolean(&bar, &keep, BooleanOp::Intersect, cx).unwrap().body;
        if hole {
            let f = Frame::new(Point3::new(-6., -6., 0.), Vec3::Z, Vec3::X).unwrap();
            let round = scx_make::block(&f, [mm(12.), mm(12.), mm(10.)], cx)
                .unwrap()
                .body;
            body = boolean(&round, &body, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let cut = Frame::new(
            Point3::new(t - 12., -8., 4.),
            Vec3::new(-1., 0., 2.),
            Vec3::new(2., 0., 1.),
        )
        .unwrap();
        let tool = scx_make::block(&cut, [mm(30.), mm(16.), mm(20.)], cx)
            .unwrap()
            .body;
        boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn plane_like(b: &Brep, is: impl Fn(Vec3, Point3) -> bool) -> FaceId {
    let mut found = b.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if is(p.frame().z().as_vec(), p.frame().origin()))
    });
    let face = found.next().unwrap().id();
    assert!(found.next().is_none());
    face
}

fn slope(b: &Brep) -> FaceId {
    plane_like(b, |n, _| n.x.abs() > 0.4 && n.z.abs() > 0.4)
}

/// The plane of `face` moved `by` along `way`, a unit vector along or against its normal.
fn moved(b: &Brep, face: FaceId, way: Vec3, by: f64) -> (FaceId, Surface) {
    let Surface::Plane(p) = b.face(face).unwrap().surface() else {
        panic!()
    };
    let along = by * p.frame().z().as_vec().dot(way);
    let frame = p.frame().offset(along).unwrap();
    (face, Surface::Plane(Plane::new(frame)))
}

/// The distance the slope moves along its normal when its line on the roof goes from `a` to `b`.
fn along(a: f64, b: f64) -> f64 {
    (a - b) / 5f64.sqrt()
}

/// Up the slope's normal.
fn up() -> Vec3 {
    Vec3::new(-1., 0., 2.) * (1. / 5f64.sqrt())
}

/// A clean solid of this volume that keeps every face `was` had, each as itself, in their order.
fn sound(what: &str, was: &Brep, done: &Done<Replaced>, want: f64) {
    let got = &done.body;
    with_cx(|cx| {
        let report = scx_check::check(got, cx, scx_check::Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{what}: {report:?}"
        );
        scx_check::contract(got, cx, scx_check::Contacts::Manifold).unwrap();
    });
    let v = vol(got);
    assert!((v - want).abs() < 1e-6, "{what}: {v} against {want}");
    assert!(
        got.faces()
            .map(scx_brep::Face::id)
            .eq(was.faces().map(scx_brep::Face::id))
    );
    for f in was.faces() {
        assert_eq!(done.changes.faces.kept(f.id()).len(), 1, "{what}");
    }
    assert!(done.report.warnings.is_empty(), "{what}");
}

fn sizes(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().count()]
}

/// From either side to just before, at and just past the end of the chord, and back: the same
/// faces, and the volume of the closed form. Turned in space and 1e5 mm out as well.
#[test]
fn a_cap_stops_a_hair_from_the_end_of_a_chord_and_comes_back() {
    let out = Affine::translation(Vec3::new(1e5, -6e4, 3e4))
        * Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.7).unwrap();
    for place in [Affine::translation(Vec3::ZERO), out] {
        for from in [3.5, 4.5] {
            let stock = cut_at(from, 3., false);
            let face = slope(&stock);
            let stock = {
                let mut d = stock.edit();
                d.transform(&place, &common::doc()).unwrap();
                d.finish(&common::doc()).unwrap().0
            };
            let up = place.apply_vec(up());
            for off in [3e-5, 1.1e-5, 1e-7, 0., -1e-7, -1.1e-5, -3e-5] {
                let (to, what) = (4. + off, format!("{from} to 4 + {off}"));
                let with = [moved(&stock, face, up, along(from, to))];
                let done = with_cx(|cx| replace_faces(&stock, &with, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&what, &stock, &done, cut_volume(to, 3., false));
                let with = [moved(&done.body, face, up, along(to, from))];
                let home = with_cx(|cx| replace_faces(&done.body, &with, cx))
                    .unwrap_or_else(|e| panic!("{what} and back: {e:?}"));
                sound(&what, &done.body, &home, cut_volume(from, 3., false));
                assert_eq!(sizes(&home.body), sizes(&stock), "{what}");
            }
        }
    }
}

/// The same chord as the side of a hole, and with the bottom moved in the same edit, picked first
/// or last.
#[test]
fn a_cap_passes_the_end_of_a_chord_in_a_hole_and_with_the_bottom_moved_too() {
    for hole in [false, true] {
        for (from, to) in [(4.5, 3.5), (3.5, 4.5)] {
            let stock = cut_at(from, 3., hole);
            let face = slope(&stock);
            let bottom = plane_like(&stock, |n, o| n.z.abs() > 0.9 && o.z < 5.);
            let one = moved(&stock, face, up(), along(from, to));
            let low = moved(&stock, bottom, -Vec3::Z, 0.25);
            let more = 0.25 * cut_volume(-6., 3., hole) / 10.;
            let want = cut_volume(to, 3., hole);
            for (with, want) in [
                (vec![one.clone()], want),
                (vec![one.clone(), low.clone()], want + more),
                (vec![low, one], want + more),
            ] {
                let what = format!("hole {hole}, {from} to {to}, {} moved", with.len());
                let done = with_cx(|cx| replace_faces(&stock, &with, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&what, &stock, &done, want);
                assert_eq!(sizes(&done.body), sizes(&cut_at(to, 3., hole)), "{what}");
            }
        }
    }
}

/// A flat 1e-3 mm short of tangent: its chord is 0.2 mm long. A cap that comes near its other end
/// stops there or is refused; it never takes the wrong side of the round.
#[test]
fn a_cap_near_both_ends_of_a_chord_builds_right_or_not_at_all() {
    for half in [4., 0.1_f64] {
        let flat = (25. - half * half).sqrt();
        let (from, face, stock) = {
            let stock = cut_at(half + 0.3, flat, false);
            (half + 0.3, slope(&stock), stock)
        };
        let mut built = Vec::new();
        for to in [
            0.,
            -half + 1e-3,
            -half + 3e-5,
            -half + 1.1e-5,
            -half + 1e-5,
            -half,
            -half - 1e-5,
            -half - 1e-3,
            -half - 0.3,
        ] {
            let with = [moved(&stock, face, up(), along(from, to))];
            let what = format!("half {half}, to {to}");
            match with_cx(|cx| replace_faces(&stock, &with, cx)) {
                Ok(done) => {
                    sound(&what, &stock, &done, cut_volume(to, flat, false));
                    built.push(to);
                }
                Err(e) => assert!(
                    matches!(e.kind(), ErrorKind::Unsupported | ErrorKind::Refused),
                    "{what}: {e:?}"
                ),
            }
        }
        assert!(built.starts_with(&[0., -half + 1e-3]), "{half}: {built:?}");
    }
}

/// A grant that runs out, or a stop, ends the edit; neither is taken for an answer.
#[test]
fn a_cap_past_the_end_of_a_chord_says_when_its_work_ran_out() {
    let stock = cut_at(4.5, 3., false);
    let with = [moved(&stock, slope(&stock), up(), along(4.5, 3.5))];
    let d = common::doc();
    let mut whole = PlainCx::new();
    let work = replace_faces(&stock, &with, &mut whole.cx(&d))
        .unwrap()
        .report
        .work;
    assert!(work > 0);
    for grant in 0..work {
        let mut some = PlainCx::with_budget(grant);
        match replace_faces(&stock, &with, &mut some.cx(&d)) {
            Ok(done) => sound("short", &stock, &done, cut_volume(3.5, 3., false)),
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
        }
    }
    let (mut set, stop) = (PlainCx::new(), Stop::new());
    stop.set();
    let got = replace_faces(&stock, &with, &mut set.cx_stopping(&d, &stop));
    assert!(matches!(got, Err(LocalError::Stopped)));
}

/// `b` with the straight edges along `axis` stored the other way round, and the lower corner of
/// each moved `off` along x, less than the 2e-5 a corner may stand off its edges.
fn rails_stored(b: &Brep, axis: Vec3, turned: bool, off: f64) -> Brep {
    let rails: Vec<_> = b
        .edges()
        .filter(|e| {
            let run = e.end().point() - e.start().point();
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && run.cross(axis).length() < 1e-9
        })
        .map(|e| {
            let [a, b] = [e.start(), e.end()];
            let low = if (a.point() - b.point()).dot(axis) < 0. {
                a
            } else {
                b
            };
            (e.id(), low.id())
        })
        .collect();
    assert_eq!(rails.len(), 2);
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let mut d = b.edit();
    for &(e, low) in &rails {
        if off != 0. {
            let v = d.vertex_mut(low).unwrap();
            v.point += Vec3::X * off;
        }
        if !turned {
            continue;
        }
        let edge = d.edge_mut(e).unwrap();
        edge.ends.reverse();
        let EdgeShape::Curve { curve, interval } = &mut edge.shape else {
            panic!()
        };
        *curve = curve.reversed();
        *interval = interval.negated();
        for fin in &mut d.adjacency_mut(e).unwrap().fins {
            fin.sense = fin.sense.reversed();
        }
        for &f in &faces {
            for u in d
                .face_mut(f)
                .unwrap()
                .loops
                .iter_mut()
                .flat_map(|l| &mut l.uses)
                .filter(|u| u.edge == e)
            {
                u.sense = u.sense.reversed();
                if let UseGeom::Pcurve { curve, interval } = &mut u.geom {
                    *curve = curve.reversed();
                    *interval = interval.negated();
                }
            }
        }
    }
    let (out, _) = d.finish(&common::doc()).map_err(|u| u.cause).unwrap();
    for (e, _) in rails {
        let ends = |b: &Brep| b.edge(e).unwrap().ends();
        let [p, q] = ends(b);
        assert_eq!(ends(&out), if turned { [q, p] } else { [p, q] });
    }
    out
}

/// The straight edge that tells the end of the chord may be stored either way round. The answer is
/// the same: past the end and back, at both sides of the limit near the other end, and where the
/// lower corner of that edge is off by less than the tolerance.
#[test]
fn a_cap_passes_the_end_of_a_chord_however_its_straight_edge_is_stored() {
    for off in [0., 1.5e-5, -1.5e-5] {
        for (from, tos) in [
            (4.5, vec![3.5, 4., -3., -4. + 1e-3]),
            (3.5, vec![4.5, 4.]),
            (4.5, (0..=20).map(|i| -4. + 2.5e-6 * f64::from(i)).collect()),
        ] {
            let stock = cut_at(from, 3., false);
            let [plain, turned] = [false, true].map(|t| rails_stored(&stock, Vec3::Z, t, off));
            for to in tos {
                let what = format!("{off} off, {from} to {to}");
                let [one, other] = [&plain, &turned].map(|b| {
                    let with = [moved(b, slope(b), up(), along(from, to))];
                    with_cx(|cx| replace_faces(b, &with, cx))
                });
                match (one, other) {
                    (Ok(one), Ok(other)) => {
                        if off == 0. {
                            sound(&what, &plain, &one, cut_volume(to, 3., false));
                            sound(&what, &turned, &other, cut_volume(to, 3., false));
                        }
                        assert_eq!(sizes(&one.body), sizes(&other.body), "{what}");
                        for v in one.body.vertices() {
                            let w = other.body.vertex(v.id()).unwrap();
                            let apart = v.point().distance(w.point());
                            assert!(apart < 1e-9, "{what}: {apart}");
                        }
                    }
                    (Err(one), Err(other)) => {
                        assert_eq!(one.kind(), other.kind(), "{what}: {one:?}, {other:?}");
                        assert!(to < -4. + 1e-4, "{what}: {one:?}");
                    }
                    (one, other) => panic!("{what}: {:?}, {:?}", one.err(), other.err()),
                }
            }
        }
    }
}
