// Written for solidcorex. Apache-2.0.
//! What the reading of an end that may be used up spends: every part of it is paid for before it is made, so that a
//! short grant and a stop end it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]
use super::*;
use scx_boolean::boolean;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Span, extrude_joined};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{sin_cos, tan};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_planar::{Region, Segment};

fn block(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let [[x, y, z], [u, v, w]] = [a, b];
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [u - x, v - y, w - z].map(Length::from_mm);
    scx_make::block(&at, size, cx).unwrap().body
}

/// `n` points round `(0, 0)` at `r`, none on an axis where `n` is a multiple of four.
fn round_points(n: usize, r: f64) -> Vec<(f64, f64)> {
    let turn = core::f64::consts::TAU / n as f64;
    let at = |k: usize| sin_cos((k as f64 + 0.5) * turn);
    (0..n).map(at).map(|(s, c)| (r * c, r * s)).collect()
}

/// The unit circle in `n` cubics, from `first` of them on.
fn round_cubics(n: usize, first: usize) -> Vec<Segment> {
    let turn = core::f64::consts::TAU / n as f64;
    let reach = 4.0 / 3.0 * tan(turn / 4.0);
    let at = |k: usize, along: f64| {
        let (s, c) = sin_cos((k % n) as f64 * turn);
        Point2::new(c - s * along, s + c * along)
    };
    let piece = |k| Segment::cubic(at(k, 0.0), at(k, reach), at(k + 1, -reach), at(k + 1, 0.0));
    (first..first + n).map(piece).collect()
}

/// A block x -20 to 0, y -20 to 0, z 0 to 17, less a notch of the convex `section` (x, z) along its lower
/// edge at x = 0, up to the plane y = 0.05 x; and that end.
fn notched(section: &[(f64, f64)], cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let n = section.len();
    let near = section.iter().map(|&(x, z)| Point3::new(x, -25.0, z));
    let far = section.iter().map(|&(x, z)| Point3::new(x, 0.05 * x, z));
    let corners: Vec<Point3> = near.chain(far).collect();
    let mut rings = vec![(0..n).collect::<Vec<_>>(), (n..2 * n).rev().collect()];
    rings.extend((0..n).map(|k| vec![(k + 1) % n, k, n + k, n + (k + 1) % n]));
    let room = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
    let whole = block([-20.0, -20.0, 0.0], [0.0, 0.0, 17.0], cx);
    let body = boolean(&whole, &room, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let end = |f: &Face<'_>| {
        f.outward_flat()
            .is_some_and(|(_, m)| m.y < -0.9 && m.x > 0.01)
    };
    let end = body.faces().find(end).unwrap().id();
    (body, end)
}

const CORNER: [(f64, f64); 4] = [(-0.5, -1.0), (1.0, -1.0), (1.0, 0.3), (-0.5, 0.3)];

/// `read` ends with an error of its own for every short grant, within `block` units of it, and for a stop; what it
/// spends in all.
fn paid<T>(read: impl Fn(&mut Meter<'_>) -> Result<T, LocalError>, block: u64) -> u64 {
    let (mut all, stop) = (Budget::unlimited(), Stop::new());
    read(&mut Meter::new(&mut all, &stop)).unwrap();
    let all = all.used();
    let step = usize::try_from(all / 300 + 1).unwrap();
    for grant in (0..all).step_by(step).chain([all - 1]) {
        let mut short = Budget::new(grant);
        let e = read(&mut Meter::new(&mut short, &stop)).err().unwrap();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {all}");
        assert!(short.used() <= grant + block, "{grant}: {}", short.used());
    }
    read(&mut Meter::new(&mut Budget::new(all), &stop)).unwrap();
    stop.set();
    let mut free = Budget::unlimited();
    let e = read(&mut Meter::new(&mut free, &stop)).err().unwrap();
    assert!(matches!(e, LocalError::Stopped));
    all
}

fn used_up(body: &Brep, end: FaceId, meter: &mut Meter<'_>) -> Result<Space, LocalError> {
    Ok(Space::of(body, &[(end, Length::from_mm(-0.2))], meter)?.unwrap())
}

/// A blind hole of 200 cubics, one curve, in the side that the end draws back along, far off from the end: the
/// trim is paid for by its pieces, its list of cuts first (one block), and never read at one go.
#[test]
fn a_dense_trim_far_off_is_paid_for_by_its_pieces() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let cx = &mut cx.cx(&doc);
    let (body, end) = notched(&CORNER, cx);
    let bare = paid(|m| used_up(&body, end, m), 100);
    let n = 200;
    let drawn = Region::new(round_cubics(n, 0), vec![], doc.resolution()).unwrap();
    let place = Frame::new(Point3::new(-12.0, 0.0, 8.0), -Vec3::Y, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(-1.0), Length::from_mm(3.0));
    let tool = extrude_joined(&drawn, &[vec![true; n]], &place, span, cx).unwrap();
    let body = boolean(&body, &tool.body, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let dense = paid(|m| used_up(&body, end, m), 700) - bare;
    assert!((200..4_000).contains(&dense), "{dense}");
}

/// A disc of 200 cubics, one curve, whose flat top is a net that ends 1e-7 short of the disc at x = 1: that place
/// comes late on the curve, so to ask how far the face runs on past the net reads nearly all of the trim. The first reading
/// of its plane tells that. What the net is off the plane is worked out from there, by the net's four points alone, each
/// paid for before it is read.
#[test]
fn how_far_a_net_runs_on_is_read_once() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let cx = &mut cx.cx(&doc);
    let n = 200;
    let drawn = Region::new(round_cubics(n, 10), vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let disc = extrude_joined(&drawn, &[vec![true; n]], &Frame::WORLD, span, cx).unwrap();
    let is_top = |f: &Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.z > 0.99);
    let top = disc.body.faces().find(is_top).unwrap().id();
    let (low, end) = (-2.0, 1.0 - 1e-7);
    let points = [[low, low], [low, 2.0], [end, low], [end, 2.0]].map(|[x, y]| [x, y, 1.0]);
    let knots = |a, b| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let net = Net::new(2, 2, points.to_vec()).unwrap();
    let net = NurbsSurface::new(knots(low, end), knots(low, 2.0), net, None).unwrap();
    let mut draft = disc.body.edit();
    draft.face_mut(top).unwrap().surface = net.into();
    let (body, _) = draft.finish(&doc).unwrap();
    let top = body.face(top).unwrap();
    let mut walk = 0;
    let Ok(_) = top.uv_reach_by(|n| {
        walk += n;
        Ok::<_, core::convert::Infallible>(())
    });
    assert!(walk > 500, "{walk}");

    let (mut free, stop) = (Budget::unlimited(), Stop::new());
    let first = flat(top, &mut Meter::new(&mut free, &stop)).unwrap();
    let (on, past) = first.unwrap();
    assert!(past > 0.0 && top.net_cover_past().is_some_and(|(_, p)| p == past));
    assert_eq!(paid(|m| face_off(top.surface(), (on, past), m), 1), 4);
    // The way past that is handed in is the one that counts, not the face's own.
    let tilted = (
        on.0,
        Vec3::new(1e-9, 0.0, 1.0).normalized().unwrap().as_vec(),
    );
    let mut off = |past| {
        let meter = &mut Meter::new(&mut free, &stop);
        face_off(top.surface(), (tilted, past), meter)
            .unwrap()
            .unwrap()
    };
    let (none, three) = (off(0.0), off(3.0));
    assert!(none > 1e-9 && (three / none - 7.0).abs() < 1e-9);
}

/// A notch whose wall is 60 flats: each pair of planes is paid for, and the stop asked, before it is met.
#[test]
fn many_sides_are_paid_for_pair_by_pair() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let cx = &mut cx.cx(&doc);
    let (body, end) = notched(&round_points(240, 0.5), cx);
    let all = paid(|m| used_up(&body, end, m), 300);
    assert!(all < 400_000, "{all}");
}

/// The place where walls met is looked for among all the corners of the body made: here it is none of them.
#[test]
fn the_look_for_a_place_that_is_gone_is_paid_for() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let cx = &mut cx.cx(&doc);
    let (body, end) = notched(&CORNER, cx);
    let (mut free, stop) = (Budget::unlimited(), Stop::new());
    let mut space = used_up(&body, end, &mut Meter::new(&mut free, &stop)).unwrap();
    // Three walls through one point; the space's own closing here is an edge of two.
    let last = |p: &Point3| (p.x + 0.5).abs() < 1e-6 && (p.z - 0.3).abs() < 1e-6 && p.y > -1e-6;
    let top = space.tip.corners.iter().position(last).unwrap();
    space.tip.corners.get_mut(top).unwrap().y += 0.01;
    let n = 500;
    let ring = |z: f64| {
        round_points(n, 5.0)
            .into_iter()
            .map(move |(x, y)| Point3::new(x, y, z))
    };
    let corners: Vec<Point3> = ring(40.0).chain(ring(50.0)).collect();
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    rings.extend((0..n).map(|k| vec![k, (k + 1) % n, n + (k + 1) % n, n + k]));
    let other = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
    let read = |m: &mut Meter<'_>| space.closing(&other, 2e-5, m);
    let all = paid(read, 50);
    assert!((1_000..1_100).contains(&all), "{all}");
    let closing = read(&mut Meter::new(&mut free, &stop)).unwrap().unwrap();
    assert!(closing.faces.iter().all(|f| f.met.is_empty()));
}

/// An end on y = 0 sent along y between x = 0 and a side `x + y / 2000 = 0.001`, z from 0 to 1. Their planes close at
/// y = 2. On a net that bows off its plane by 8e-9 at both edges, which is flat enough to be read as a plane, the side
/// closes there at 2.000016: the way to the closing is 2,000 times the way across. So an end sent just as far as the planes say is
/// not used up; on the plane itself it is.
#[test]
fn what_a_net_is_off_its_plane_counts_by_how_shallow_it_closes() {
    let stop = Stop::new();
    let mut free = Budget::unlimited();
    let meter = &mut Meter::new(&mut free, &stop);
    let bow = 8e-9;
    let x = |y: f64| 0.001 - 0.0005 * y;
    let pole = |(y, z): (f64, f64)| [x(y) + if z == 0.5 { -bow } else { bow }, y, z];
    let poles = [0.0, 4.0].map(|y| [(y, 0.0), (y, 0.5), (y, 1.0)]);
    let net = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 3, poles.concat().into_iter().map(pole).collect()).unwrap(),
        None,
    )
    .unwrap();
    let across = Vec3::new(1.0, 0.0005, 0.0).normalized().unwrap().as_vec();
    let side = (Point3::new(x(0.0), 0.0, 0.0), across);
    let bowed = net_off(&net, side, meter).unwrap();
    assert!((bowed - bow).abs() < 1e-14, "{bowed}");

    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let ids = block([0.0; 3], [1.0; 3], &mut cx.cx(&doc));
    let walls = ids.faces().take(4).map(Face::id).collect();
    let corners = vec![
        Point3::ORIGIN,
        Point3::new(x(0.0), 0.0, 0.0),
        Point3::new(x(0.0), 0.0, 1.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let planes = vec![
        (Point3::ORIGIN, -Vec3::Z),
        side,
        (Point3::new(0.0, 0.0, 1.0), Vec3::Z),
        (Point3::ORIGIN, -Vec3::X),
    ];
    let end = (Point3::ORIGIN, Vec3::Y);
    let tip = Tip::among(corners, end, walls, planes, 2e-5, meter)
        .unwrap()
        .unwrap();
    let zone = 1e-5;
    let (planar, on_net) = ([0.0; 4], [0.0, bowed, 0.0, 0.0]);
    for (off, closes) in [(planar, 2.0), (on_net, 2.000_016)] {
        let far = furthest(&tip, &off, zone, meter).unwrap().unwrap();
        assert!(
            (far.hi - closes).abs() < 1e-9 && far.hi >= closes - 1e-12,
            "{far:?}"
        );
    }
    // What is left may be under the resolution between planes, and a thousandth of that with a net.
    let (thin, none) = (zone * (1.0 - LEVEL), zone * LEVEL);
    for (goes, on_planes, on_nets) in [
        (1.99998, false, false),
        (1.999_991, true, false),
        (2.0, true, false),
        (2.000_01, true, false),
        (2.000_017, true, true),
        (3.0, true, true),
    ] {
        let said = [(planar, thin), (on_net, none)]
            .map(|(off, gone)| ends_by(&tip, (&off, 0.0), (goes, gone), zone, meter).unwrap());
        assert_eq!(said, [on_planes, on_nets], "{goes}");
    }
    // An end that is itself off its plane comes that much later.
    let late = ends_by(&tip, (&planar, 2e-8), (2.0, none), zone, meter).unwrap();
    assert!(!late && ends_by(&tip, (&planar, 0.0), (2.0, none), zone, meter).unwrap());
}
