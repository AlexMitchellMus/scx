// Written for solidcorex. Apache-2.0.
//! What a touch placed by the surfaces costs, and that a spent budget and a stop are its error.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Contact as HitContact, CurveSurfaceHit};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::*;
use crate::BooleanOp;
use crate::contact::{on_the_face, placed_by_surfaces};

/// The radius of both holes.
const R: f64 = 1.2;

/// A rod out through the wall of the post, its axis at the height `z`.
fn rod(z: f64) -> Brep {
    rod_of(z, 30.0)
}

/// A rod from inside the post, `long` from 8 off its axis.
fn rod_of(z: f64, long: f64) -> Brep {
    let frame = Frame::new(Point3::new(0.0, 8.0, z), Vec3::Y, Vec3::X).unwrap();
    let [r, long] = [R, long].map(Length::from_mm);
    let made = made::cylinder(&frame, r, long, &Document::default());
    made.unwrap().body
}

/// A post of radius 20 with a hole cut under `Sample`.
fn holed() -> Brep {
    let doc = Document::default();
    let [r, high] = [20.0, 40.0].map(Length::from_mm);
    let post = made::cylinder(&Frame::WORLD, r, high, &doc).unwrap().body;
    less(&post, &rod(10.0))
}

fn less(a: &Brep, b: &Brep) -> Brep {
    let (doc, settings) = (
        Document::default(),
        Settings::new().with_proofs(Proofs::Sample),
    );
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    crate::boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
}

/// Where the two holes of [`holed`] and `rod(10.0 + 2.0 * R)` touch in the wall.
const TOUCH: Point3 = Point3::new(0.0, 20.0, 10.0 + R);

/// The rim of the hole in `post` that passes the touch, its curve and the parameter nearest to it.
fn rim(post: &Brep) -> (Edge<'_>, &Curve, f64) {
    let near = |curve: &Curve| {
        let free = &mut Budget::unlimited();
        let foot = curve.invert_within(TOUCH, None, free, &Stop::new());
        let foot = foot.unwrap();
        (foot.foot().distance, foot.foot().at)
    };
    let rims = post.edges().filter_map(|e| match e.shape() {
        EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Nurbs(_)) => Some((e, curve)),
        _ => None,
    });
    let (rim, curve) = rims
        .min_by(|a, b| near(a.1).0.total_cmp(&near(b.1).0))
        .unwrap();
    (rim, curve, near(curve).1)
}

/// The round wall of a rod.
fn wall(tool: &Brep) -> Face<'_> {
    let round = |s: &Surface| matches!(s, Surface::Cylinder(_));
    tool.faces().find(|f| round(f.surface())).unwrap()
}

/// [`placed`] for the rim of the hole in `post` against the wall of `tool`, asked `along` the rim from
/// the place nearest to the touch of two holes one over the other.
fn ask(
    post: &Brep,
    tool: &Brep,
    along: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    let ops = Operands { a: post, b: tool };
    let (rim, curve, t) = rim(post);
    let wall = wall(tool);
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), wall.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let by = (ops, Side::A, &touched);
    placed(by, rim, wall, (curve, t + along), 2e-5, budget, stop)
}

/// The touch is the one place of the two holes and the post, from a start beside it too. Every grant
/// short of what it takes ends the call as exhausted, and none is read as a touch that stays where it was;
/// a stop ends it as stopped.
#[test]
fn a_touch_is_paid_for_and_stopped() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let mut all = Budget::unlimited();
    let got = ask(&post, &tool, 0.0, &mut all, &Stop::new());
    let at = got.unwrap().unwrap().at;
    assert!(at.distance(TOUCH) < 1e-12, "{at:?}");
    for limit in 0..all.used() {
        let got = ask(&post, &tool, 0.0, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {}: {got:?}",
            all.used()
        );
    }
    let exact = &mut Budget::new(all.used());
    let got = ask(&post, &tool, 0.0, exact, &Stop::new());
    assert_eq!(got.unwrap().map(|x| x.at), Some(at));
    let stop = Stop::new();
    stop.set();
    let got = ask(&post, &tool, 0.0, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}

/// A body no wall of which was read yet costs the same as one read before.
#[test]
fn a_cold_body_costs_what_a_warm_one_does() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let used = || {
        let mut all = Budget::unlimited();
        let got = ask(&post, &tool, 0.0, &mut all, &Stop::new());
        assert!(got.unwrap().is_some());
        all.used()
    };
    assert_eq!(used(), used());
}

/// Two walls that cross where the rim is asked are put off by their normals: no closed form is read.
#[test]
fn walls_that_cross_are_put_off_by_their_normals() {
    let (post, across) = (holed(), rod(10.0 + R));
    let mut spent = Budget::unlimited();
    let got = ask(&post, &across, 0.0, &mut spent, &Stop::new());
    assert_eq!(got.unwrap(), None);
    assert!(spent.used() <= 4, "{}", spent.used());
}

/// The foot on a line stored as a net is searched on the call's budget. A search cut short is no answer.
#[test]
fn a_search_cut_short_is_the_call_s_error() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0]);
    let bent = [
        [0.0, 0.0],
        [1.0, 2.0],
        [2.0, -1.0],
        [3.0, 2.0],
        [4.0, -1.0],
        [5.0, 0.0],
    ];
    let points = bent.map(|[x, y]| [x, y, 0.0]).to_vec();
    let line = NurbsCurve::new(knots.unwrap(), points, None).unwrap();
    let (line, from) = (Curve::Nurbs(Arc::new(line)), Point3::new(2.3, 0.4, 1.0));
    let mut all = Budget::unlimited();
    let foot = nearest(&line, from, &mut all, &Stop::new()).unwrap();
    assert!(foot.is_some() && all.used() > 2, "{foot:?} {}", all.used());
    for limit in 0..all.used() {
        let got = nearest(&line, from, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit}: {got:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = nearest(&line, from, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}

/// The boundary of the touched face is read once more for a touch the surfaces place: a unit an edge, paid
/// before the first is read.
#[test]
fn the_boundary_beside_a_touch_is_paid_for_by_its_edges() {
    let post = holed();
    let ed = post.edges().next().unwrap();
    let at = Placed {
        from: 0.0,
        at: Point3::new(0.0, 0.0, 5.0),
        uv: Point2::new(0.0, 0.0),
        foot: EdgeFoot {
            t: 0.0,
            point: Point3::new(0.0, 0.0, 5.0),
            distance: 0.0,
            owed: None,
        },
    };
    for n in [8_u32, 1024] {
        let corner = |i: u32| {
            let a = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            Point2::new(50.0 * scx_num::fmath::cos(a), 50.0 * scx_num::fmath::sin(a))
        };
        let doc = Document::default();
        let sides = (0..n).map(|i| Segment::line(corner(i), corner(i + 1)));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let tool = made::extrude(&region, &Frame::WORLD, span, &doc).unwrap();
        let tool = tool.body;
        let top = tool.faces().max_by_key(|f| f.uses().count()).unwrap();
        let ops = Operands { a: &post, b: &tool };
        let touched = Touched::of_side(ops, Side::B, &[top.id()]);
        let ask = |budget: &mut Budget, stop: &Stop| {
            let on = (Side::A, ed);
            on_the_face(ops, &touched, on, top, at, (None, 1e-5), budget, stop)
        };
        let mut all = Budget::unlimited();
        assert!(ask(&mut all, &Stop::new()).is_ok());
        let edges = u64::from(n);
        assert!(
            (edges..=4 * edges).contains(&all.used()),
            "{n}: {}",
            all.used()
        );
        let short = ask(&mut Budget::new(edges - 1), &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let ended = ask(&mut Budget::unlimited(), &stop);
        assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
    }
}

/// The touches of the rim in `post` with the wall of `tool` found at `starts`, each so far along the rim from
/// the place of the touch, as the surfaces and the wall's trim place them: how far along the rim each is
/// left, and how many of them were placed.
fn placed_from(post: &Brep, tool: &Brep, starts: &[f64]) -> (Vec<f64>, usize) {
    let ops = Operands { a: post, b: tool };
    let (rim, curve, at) = rim(post);
    let wall = wall(tool);
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), wall.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let hits = starts.iter().map(|s| {
        let point = curve.point(at + s);
        let free = &mut Budget::unlimited();
        let (uv, ..) = surface_foot(wall, Side::B, point, free, &Stop::new()).unwrap();
        CurveSurfaceHit::Point {
            t: at + s,
            uv,
            point,
            contact: HitContact::Tangent,
        }
    });
    let by = (
        (ops, Side::A, &touched),
        rim,
        wall,
        (recorded(rim.accuracy()), 2e-5),
    );
    let free = &mut Budget::unlimited();
    let got = placed_by_surfaces(by, curve, hits.collect(), free, &Stop::new());
    let (hits, placed) = got.unwrap();
    let left = hits.iter().map(|h| match h {
        CurveSurfaceHit::Point { point, .. } => point.x,
        CurveSurfaceHit::Overlap { .. } => f64::NAN,
    });
    (left.collect(), placed.len())
}

/// The rod at the height `z` with a window in the underside of its wall, over the post's, from `x` to 4e-4
/// past it.
fn windowed(z: f64, x: f64) -> Brep {
    let corner = Frame::new(Point3::new(x, 19.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let sizes = [4e-4, 2.0, 1.5].map(Length::from_mm);
    let block = made::block(&corner, sizes, &Document::default()).unwrap();
    less(&rod(z), &block.body)
}

/// The surfaces place a touch without the wall's trim. Where a window in the wall, 4e-4 wide, holds the place, or
/// lies on the way there, the touch stays where it was found. Two on the one patch about the place are one
/// touch, whichever is read first.
#[test]
fn a_touch_is_not_moved_past_a_window_in_the_wall() {
    let post = holed();
    let height = 10.0 + 2.0 * R;
    let whole = rod(height);
    for starts in [[-1e-3, 1e-3], [1e-3, -1e-3]] {
        let (_, curve, at) = rim(&post);
        let found = starts.map(|s| curve.point(at + s).x);
        let (left, placed) = placed_from(&post, &windowed(height, -2e-4), &starts);
        assert_eq!((left.as_slice(), placed), (found.as_slice(), 0));
        // of a window on one side of the place, the touch found on that side
        let (left, placed) = placed_from(&post, &windowed(height, 1e-4), &starts);
        let &[on, stays] = left.as_slice() else {
            panic!("{left:?}")
        };
        assert!(on.abs() < 1e-9 && found.contains(&stays), "{left:?}");
        assert!(stays > 0.0 && placed == 1, "{left:?} {placed}");
        for tool in [windowed(height, 1e-2), whole.clone()] {
            let (left, placed) = placed_from(&post, &tool, &starts);
            let &[x] = left.as_slice() else {
                panic!("{left:?}")
            };
            assert!(x.abs() < 1e-9 && placed == 1, "{x} {placed}");
        }
    }
}

/// The wall alone, its rod ending where the holes touch: the rim there has one fin, so it ends the sheet and is
/// no seam. The touch stays where it was found.
#[test]
fn a_touch_is_not_placed_on_the_end_of_a_sheet() {
    let (post, doc) = (holed(), Document::default());
    let sheet = |long: f64| {
        let rod = rod_of(10.0 + 2.0 * R, long);
        let caps: Vec<_> = rod.faces().map(Face::id).collect();
        let round = wall(&rod).id();
        let mut d = rod.edit();
        for f in caps.into_iter().filter(|f| *f != round) {
            d.remove_face(f).unwrap();
        }
        // one shell on both sides, and nothing inside
        let rec = d.face_mut(round).unwrap();
        let [outer, inner] = rec.sides;
        rec.sides = [outer; 2];
        let inside = d.remove_shell(inner).unwrap();
        d.remove_region(inside.region).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let start = [1e-3];
    assert_eq!(placed_from(&post, &sheet(12.0), &start).1, 0);
    assert_eq!(placed_from(&post, &sheet(30.0), &start).1, 1);
}

/// `of` in each order.
fn orders<const N: usize>(of: [[f64; 6]; N]) -> Vec<Vec<[f64; 6]>> {
    let mut all = vec![Vec::new()];
    for x in of {
        let put = |o: &Vec<_>| {
            let at = |i| {
                let mut o = o.clone();
                o.insert(i, x);
                o
            };
            (0..=o.len()).map(at).collect::<Vec<_>>()
        };
        all = all.iter().flat_map(put).collect();
    }
    all
}

/// The line through the first three numbers in the direction of the others.
fn line([x, y, z, a, b, c]: [f64; 6]) -> Curve {
    let from = Point3::new(x, y, z);
    Curve::Line(scx_curve::Line::through(from, from + Vec3::new(a, b, c)).unwrap())
}

/// What [`nearest_ones`] keeps of `lines` from the origin, in each order: how many, and the first one's x.
fn kept<const N: usize>(lines: [[f64; 6]; N]) -> Vec<Option<(usize, f64)>> {
    let of = |lines: Vec<[f64; 6]>| {
        let feet = lines.into_iter().map(|l| {
            let foot = Point3::new(l[0], l[1], l[2]);
            (foot.distance(Point3::ORIGIN), foot, line(l))
        });
        let kept = nearest_ones(feet.collect(), 1e-9);
        kept.first().map(|c| (kept.len(), c.point(0.0).x))
    };
    orders(lines).into_iter().map(of).collect()
}

/// Of several lines the nearest is taken, with those as near at its place. Two as near at two places are
/// none. No order changes the answer: not where the odd one is farther by less than counts either.
#[test]
fn lines_as_near_are_no_answer_in_any_order() {
    let up = |x: f64| [x, 0.0, 0.0, 0.0, 0.0, 1.0];
    let leaning = |x: f64| [x, 0.0, 0.0, 0.0, 1.0, 1.0];
    let three = |x: f64| [up(x), up(-1e-6), leaning(-1e-6)];
    assert_eq!(kept(three(1e-6)), [None; 6]);
    assert_eq!(kept(three(1.0005e-6)), [None; 6]);
    assert_eq!(kept(three(1.002e-6)), [Some((2, -1e-6)); 6]);
    assert_eq!(kept([up(1.0005e-6), up(-1e-6)]), [None; 2]);
    assert_eq!(kept([up(2e-6), up(-1e-6)]), [Some((1, -1e-6)); 2]);
    // Each no farther than counts from the middle one, and the outer two farther from each other.
    let row = [-8e-10, 0.0, 8e-10].map(|y| [1e-6, y, 0.0, 0.0, 0.0, 1.0]);
    assert_eq!(kept(row), [None; 6]);
    assert_eq!(kept([row[0], row[1]]), [Some((2, 1e-6)); 2]);
}

/// Lines through one place that is off the edge's other wall cross that wall apart if they lean from each
/// other: no answer, in any order. On the wall, or with no lean that counts, they cross it at one place.
#[test]
fn lines_through_one_place_are_asked_where_they_cross() {
    let post = holed();
    let round =
        |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 10.0);
    let third = post.faces().find(round).unwrap();
    let ask = |y: f64, leans: [f64; 3]| -> Vec<Option<Point3>> {
        let from = Point3::new(0.0, y, 30.0);
        let of = |lines: Vec<[f64; 6]>| {
            let lines: Vec<_> = lines.into_iter().map(line).collect();
            let free = &mut Budget::unlimited();
            let at = one_crossing((&lines, from), (third, Side::A), 1e-5, free, &Stop::new());
            at.unwrap()
        };
        let lines = leans.map(|z| [0.0, y, 30.0, 0.0, 1.0, z]);
        orders(lines).into_iter().map(of).collect()
    };
    let near = |all: Vec<Option<Point3>>| {
        let on = Point3::new(0.0, 20.0, 30.0);
        assert_eq!(all.len(), 6);
        assert!(
            all.iter().all(|x| x.unwrap().distance(on) <= 1e-9),
            "{all:?}"
        );
    };
    assert_eq!(ask(20.0 - 5e-6, [0.0, 0.0, 1.0]), [None; 6]);
    near(ask(20.0 - 5e-6, [0.0, 0.0, 1e-5]));
    near(ask(20.0, [0.0, 0.0, 1.0]));
}
