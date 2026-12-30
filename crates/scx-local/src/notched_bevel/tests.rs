// Written for solidcorex. Apache-2.0.
//! What the look for a notched bevel costs, and that a grant or a stop short of it ends it at once.
#![allow(clippy::unwrap_used)]
use std::sync::Mutex;

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;

use super::*;

/// The stops to set, each known by its address, after how many more payments.
static STOPS: Mutex<Vec<(usize, usize)>> = Mutex::new(Vec::new());

fn key(stop: &Stop) -> usize {
    std::ptr::from_ref(stop).addr()
}

/// Sets `stop` where a test asked for it at this payment.
pub(super) fn sets_the_stop(stop: &Stop) {
    let mut stops = STOPS.lock().unwrap();
    if let Some((_, left)) = stops.iter_mut().find(|s| s.0 == key(stop)) {
        if *left == 0 {
            stop.set();
        }
        *left = left.saturating_sub(1);
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A column of `n` sides, 10 from its axis and 20 high, its foot at the origin.
fn column(n: u32, cx: &mut Cx<'_>) -> Brep {
    let at = |i: u32| {
        let (y, x) =
            scx_num::fmath::sin_cos(std::f64::consts::TAU * f64::from(i % n) / f64::from(n));
        Point2::new(10.0 * x, 10.0 * y)
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, mm(20.0));
    scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body
}

/// `b` less a block with its corner at `at` that reaches out along `n`, 50 wide each way across it.
fn less(b: &Brep, at: Point3, n: Vec3, cx: &mut Cx<'_>) -> Brep {
    let n = n * (1.0 / n.length());
    let across = Vec3::Y;
    let frame = Frame::new(at - n.cross(across) * 50.0 - across * 50.0, n, across).unwrap();
    let tool = scx_make::block(&frame, [mm(100.0); 3], cx).unwrap().body;
    both(b, &tool, BooleanOp::Subtract, cx).unwrap().body
}

fn top(b: &Brep) -> FaceId {
    let up = |f: &Face<'_>| outward(*f).is_some_and(|(p, n)| n.z > 1.0 - 1e-9 && p.z > 19.0);
    b.faces().find(up).unwrap().id()
}

/// What the look at `top` moved in by `depth` finds with `limit` units, a stop set at payment `stop_at`,
/// and what it charged.
fn look(
    b: &Brep,
    depth: f64,
    limit: u64,
    stop_at: Option<usize>,
) -> (Result<Notched, LocalError>, u64) {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let set = Settings::new().with_budget(limit);
    if let Some(at) = stop_at {
        STOPS.lock().unwrap().push((key(&stop), at));
    }
    let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let got = without_notched_bevels(b, &[(top(b), -depth)], false, |_, _| Ok(true), &mut cx);
    STOPS.lock().unwrap().retain(|s| s.0 != key(&stop));
    (got, scratch.charged())
}

/// A bevel with no notch in it, beside an end of many sides: the look finds nothing, for a payment at each
/// face of each edge of the end and the bevel's own edges, however many sides there are. Any grant
/// under that is spent, and a stop on the way is a stop.
#[test]
fn a_late_miss_pays_for_every_neighbour_once() {
    let doc = Document::default();
    let (set, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let mut costs = Vec::new();
    for n in [32, 64, 128] {
        let whole = column(n, cx);
        // no face beside the end leans: its edges alone, each of two faces
        let (got, cost) = look(&whole, 3.0, u64::MAX, None);
        assert!(matches!(got.unwrap(), Notched::No));
        assert_eq!(cost, 1 + 2 * u64::from(n));

        let b = less(
            &whole,
            Point3::new(9.0, 0.0, 20.0),
            Vec3::new(1.0, 0.0, 1.0),
            cx,
        );
        let (got, cost) = look(&b, 3.0, u64::MAX, None);
        assert!(matches!(got.unwrap(), Notched::No));
        let end = b.face(top(&b)).unwrap();
        assert!(
            cost > 2 * end.uses().count() as u64,
            "the bevel was not read"
        );
        for grant in 0..cost {
            let (short, _) = look(&b, 3.0, grant, None);
            assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        }
        assert!(look(&b, 3.0, cost, None).0.is_ok());
        for at in 0..usize::try_from(cost).unwrap() {
            let (stopped, used) = look(&b, 3.0, u64::MAX, Some(at));
            assert!(matches!(stopped, Err(LocalError::Stopped)), "{at}");
            assert_eq!(used, at as u64);
        }
        // moved out it is the look at the pick
        assert_eq!(look(&b, -3.0, u64::MAX, None).1, 1);
        costs.push(cost);
    }
    let [a, b, c] = costs[..] else { panic!() };
    assert!(c - b <= 2 * (b - a) + 8, "{costs:?}");
}

/// A square column with a bevel 1 by 1 at its top, and a notch in the bevel from 18.5 up, 3 wide, between 3 and
/// 0.5 behind the wall.
fn notched_column(cx: &mut Cx<'_>) -> Brep {
    let b = column(4, cx);
    let turned = Vec3::new(1.0, 1.0, 0.0) * 0.5_f64.sqrt();
    let wall = turned * (10.0 * 0.5_f64.sqrt());
    let far = Point3::ORIGIN + wall + Vec3::Z * 19.0;
    let n = (turned + Vec3::Z) * 0.5_f64.sqrt();
    let across = Vec3::new(-1.0, 1.0, 0.0) * 0.5_f64.sqrt();
    let frame = Frame::new(far - n.cross(across) * 50.0 - across * 50.0, n, across).unwrap();
    let tool = scx_make::block(&frame, [mm(100.0); 3], cx).unwrap().body;
    let b = both(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
    let foot = Point3::ORIGIN + wall - turned * 3.0 - across * 1.5 + Vec3::Z * 18.5;
    let frame = Frame::new(foot, Vec3::Z, turned).unwrap();
    let tool = scx_make::block(&frame, [mm(2.5), mm(3.0), mm(20.0)], cx)
        .unwrap()
        .body;
    both(&b, &tool, BooleanOp::Subtract, cx).unwrap().body
}

/// The same with a notch in the bevel, passed whole: a grant or a stop anywhere in the filling, the read of
/// the floors and what stands on them is the caller's own halt, and never a refusal.
#[test]
fn a_halt_in_the_filling_is_a_halt() {
    let doc = Document::default();
    let (set, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let b = notched_column(cx);

    let (got, cost) = look(&b, 3.0, u64::MAX, None);
    let Notched::Filled(filled) = got.unwrap() else {
        panic!("not taken")
    };
    let [post] = &filled.posts[..] else {
        panic!("{:?}", filled.posts)
    };
    assert!(post.inside);
    // between the end's new place at 17 and the floor, and no further
    let z = |f: Face<'_>| scx_bodyq::face_range_along(f, Vec3::Z).unwrap();
    let low = post
        .solid
        .faces()
        .map(|f| z(f).lo)
        .fold(f64::INFINITY, f64::min);
    let high = post.solid.faces().map(|f| z(f).hi).fold(0.0, f64::max);
    assert!(
        (low - 17.0).abs() < 1e-9 && (high - 18.5).abs() < 1e-9,
        "{low} {high}"
    );
    for share in 0..40 {
        let (short, _) = look(&b, 3.0, cost * share / 40, None);
        assert_eq!(short.unwrap_err().kind(), ErrorKind::Exhausted, "{share}");
    }
    let mut at = 0;
    loop {
        let (got, _) = look(&b, 3.0, u64::MAX, Some(at));
        match got {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Cancelled, "{at}: {e:?}"),
            // past the last payment
            Ok(_) => break,
        }
        at += 1;
    }
    assert!(at > 40, "{at} payments");
}

/// How many pieces the lines and rows of the dense bodies below have.
const PIECES: u32 = 1000;

/// Even knots over `[from, to]`, for degree 1.
fn even([from, to]: [f64; 2]) -> scx_nurbs::KnotVector {
    let inner = (0..=PIECES).map(|i| from + (to - from) * f64::from(i) / f64::from(PIECES));
    let knots = [from].into_iter().chain(inner).chain([to]);
    scx_nurbs::KnotVector::new(1, knots.collect()).unwrap()
}

/// `b` with the edge `e`, a line, held as the same line in [`PIECES`] pieces.
fn dense_edge(b: &Brep, e: EdgeId) -> Brep {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape().clone() else {
        panic!("no curve")
    };
    let ends = [interval.min(), interval.max()];
    let points = (0..=PIECES).map(|i| {
        let t = ends[0] + (ends[1] - ends[0]) * f64::from(i) / f64::from(PIECES);
        let p = curve.point(t);
        [p.x, p.y, p.z]
    });
    let line = scx_nurbs::NurbsCurve::new(even(ends), points.collect(), None).unwrap();
    let mut d = b.edit();
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(std::sync::Arc::new(line)),
        interval,
    };
    let doc = Document::default();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `b` with the flat face `f` on a net of the same plane, [`PIECES`] pieces along one side.
fn dense_wall(b: &Brep, f: FaceId) -> Brep {
    let face = b.face(f).unwrap();
    let Surface::Plane(plane) = face.surface() else {
        panic!("not flat")
    };
    let over = face.uv_box().unwrap();
    let side = |on: scx_num::extent1d::Extent1d| [on.min() - 1.0, on.max() + 1.0];
    let (u, v) = (side(over.x_interval()), side(over.y_interval()));
    let frame = plane.frame();
    let at = |u: f64, v: f64| {
        let p = frame.origin() + frame.x().as_vec() * u + frame.y().as_vec() * v;
        [p.x, p.y, p.z]
    };
    let rows = (0..=PIECES).flat_map(|i| {
        let u = u[0] + (u[1] - u[0]) * f64::from(i) / f64::from(PIECES);
        v.map(|v| at(u, v))
    });
    let points = scx_nurbs_surface::Net::new(PIECES as usize + 1, 2, rows.collect()).unwrap();
    let across = scx_nurbs::KnotVector::new(1, vec![v[0], v[0], v[1], v[1]]).unwrap();
    let net = scx_nurbs_surface::NurbsSurface::new(even(u), across, points, None).unwrap();
    let mut d = b.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    let doc = Document::default();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(f, &doc, scx_num::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `read` of `b` asks for `large` units or more in one step before that step is made, the boxes of `b` cold or at
/// hand alike: every shorter grant is spent and every stop on the way is a stop. Gives what it costs.
fn paid_first<T>(
    mut b: Brep,
    large: u64,
    read: impl Fn(&Brep, &mut Budget, &mut Cx<'_>) -> Result<T, LocalError>,
) -> u64 {
    let run = |b: &Brep, limit: u64, stop_at: Option<usize>| {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        let set = Settings::new();
        if let Some(at) = stop_at {
            STOPS.lock().unwrap().push((key(&stop), at));
        }
        let mut budget = Budget::new(limit);
        let got = read(
            b,
            &mut budget,
            &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace),
        );
        STOPS.lock().unwrap().retain(|s| s.0 != key(&stop));
        (got.map(|_| ()).map_err(|e| e.kind()), budget.used())
    };
    b.shed_cells();
    let (got, cost) = run(&b, u64::MAX, None);
    got.unwrap();
    // warm, it costs the same
    assert_eq!(run(&b, u64::MAX, None), (Ok(()), cost));
    b.shed_cells();
    assert_eq!(run(&b, cost, None), (Ok(()), cost));
    b.shed_cells();
    let one_short = run(&b, cost - 1, None).0;
    assert_eq!(one_short, Err(ErrorKind::Exhausted));
    // The stops on the way, and with them how much each step asks for.
    let mut spent = Vec::new();
    loop {
        b.shed_cells();
        let (got, used) = run(&b, u64::MAX, Some(spent.len()));
        if got.is_ok() {
            break;
        }
        assert_eq!(got, Err(ErrorKind::Cancelled), "{}", spent.len());
        spent.push(used);
    }
    spent.push(cost);
    let step = spent.windows(2).position(|w| w[1] - w[0] >= large);
    let Some(step) = step else {
        panic!("no step of {large} in {cost}")
    };
    // One short of that step the grant ends there: the next payment, at which a stop is set, is not reached.
    b.shed_cells();
    let (got, _) = run(&b, spent[step + 1] - 1, Some(step + 1));
    assert_eq!(got, Err(ErrorKind::Exhausted));
    cost
}

/// The floor of a notch may be trimmed by a line in many pieces, and a wall that has nothing to do with the move
/// may stand on a net of any size. Each is paid for before it is read, by what shows a prism all material,
/// a result behind the bevels or a support parallel.
#[test]
fn a_dense_trim_and_a_dense_wall_are_paid_for_before_they_are_read() {
    let doc = Document::default();
    let (set, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let b = notched_column(cx);
    let Notched::Filled(filled) = look(&b, 3.0, u64::MAX, None).0.unwrap() else {
        panic!("not taken")
    };
    let floor = filled.posts[0].floor;
    // the knots and points of the line in pieces, and of the net's two sides
    let line = u64::from(2 * PIECES + 4);
    let net = u64::from(3 * (PIECES + 1));

    let e = b.face(floor).unwrap().uses().next().unwrap().edge().id();
    let trimmed = dense_edge(&b, e);
    let prism = |b: &Brep, budget: &mut Budget, cx: &mut Cx<'_>| {
        into(b, b.face(floor).unwrap(), 1.5, budget, cx)
    };
    let plain = prism(&b, &mut Budget::unlimited(), cx).unwrap();
    assert!(plain.is_some());
    // it is read whole before it shows that it has several pieces, and no prism is made
    let missed = prism(&trimmed, &mut Budget::unlimited(), cx).unwrap();
    assert!(missed.is_none());
    paid_first(trimmed, line, prism);

    // the wall farthest from the bevel
    let away = b.faces().map(|f| (f, outward(f).unwrap().1));
    let away = away.min_by(|a, b| (a.1.x + a.1.y).total_cmp(&(b.1.x + b.1.y)));
    let away = away.unwrap().0.id();
    assert_ne!(away, floor);
    let dense = dense_wall(&b, away);
    let mut inside = Budget::unlimited();
    assert!(clear(&dense, dense.face(floor).unwrap(), 1.5, &mut inside, cx).unwrap());
    paid_first(dense.clone(), net, |b, budget, cx| {
        clear(b, b.face(floor).unwrap(), 1.5, budget, cx)
    });
    // over the whole column, so that every face is read
    let of = &filled.bevels[0];
    let over = [Bevel {
        face: of.face,
        end: of.end,
        back: -100.0,
        roofs: BTreeSet::new(),
        corner: false,
        walls: BTreeSet::new(),
    }];
    paid_first(dense.clone(), net, |b, budget, cx| {
        assert!(behind(&over, b, b, budget, cx)?);
        Ok(())
    });
    paid_first(dense, net, |b, budget, cx| {
        crate::paid::body_box(b, &mut paying(budget, cx))
    });
}
