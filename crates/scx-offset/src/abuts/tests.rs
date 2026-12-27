// Written for solidcorex. Apache-2.0.
//! A net past the end of a wall: what is proved, and one break of each fact that is not.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_curve::OnChart;
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;
use scx_surface::{Cone, Cylinder};

use super::*;

const WITHIN: f64 = 1e-12;

/// Quadratic control points `(radius, height)` of weight 1 turned a quarter about the world's z.
fn turned(section: [(f64, f64); 3]) -> NurbsSurface<3> {
    let half = 0.5_f64.sqrt();
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (x, y, w) in [(1.0, 0.0, 1.0), (1.0, 1.0, half), (0.0, 1.0, 1.0)] {
        for (r, h) in section {
            points.push([r * x, r * y, h]);
            weights.push(w);
        }
    }
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = |p| Net::new(3, 3, p).unwrap();
    let weights = Net::new(3, 3, weights).unwrap();
    NurbsSurface::new(kv(), kv(), net(points), Some(weights)).unwrap()
}

fn cone(slope: f64, sense: Sense) -> Surface {
    let r = Length::from_mm(10.0);
    Surface::Cone(Cone::new(Frame::WORLD, r, fmath::atan(slope), sense).unwrap())
}

/// The ends of a face of `wall` over `v`, the heights from the world's origin.
fn ends_of(wall: &Surface, [a, b]: [f64; 2]) -> Option<Ends> {
    let axis = Axis::of(wall).unwrap();
    let v = Ivl::new(a, b);
    Ends::between(&axis, Point3::ORIGIN, v, v * Ivl::from(axis.up), 1e-5)
}

/// Whether `net` is proved past an end of the face of `wall` over `v`.
fn proved(net: &NurbsSurface<3>, wall: &Surface, v: [f64; 2]) -> bool {
    ends_of(wall, v).is_some_and(|ends| {
        ends.passed_by(net, &net.domain(), WITHIN, &mut |_| Ok(()))
            .unwrap()
    })
}

/// t2's round on 1343D: from the radius 10 at height 0 it leaves the reversed cone and comes
/// back through it at a quarter of its height. Past a wall that ends where it starts it crosses
/// nothing, on either sense of the cone; beside one that runs on it is not proved.
#[test]
fn a_cones_end_is_read_in_its_sense() {
    let net = turned([(10.0, 0.0), (10.0, 0.5), (6.0, 1.0)]);
    for (sense, up) in [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)] {
        let v = |a: f64, b: f64| [(up * a).min(up * b), (up * a).max(up * b)];
        for slope in [1.0, -1.0] {
            let wall = cone(slope, sense);
            assert!(proved(&net, &wall, v(-5.0, 0.0)), "{sense:?} {slope}");
            assert!(!proved(&net, &wall, v(-5.0, 0.5)), "{sense:?} {slope}");
            assert!(!proved(&net, &wall, v(0.0, 5.0)), "{sense:?} {slope}");
            // above the net, the other way up
            assert!(proved(&net, &wall, v(1.0, 5.0)), "{sense:?} {slope}");
        }
        // the face reaches the apex, 10 off along the axis
        assert!(!proved(&net, &cone(1.0, sense), [-10.0, 0.0]), "{sense:?}");
    }
}

/// A cylinder's face to the height 0: a net on it past its end, touching it all along its first
/// span or leaving it, shares no more than that end; one a hair under it is not proved.
#[test]
fn a_net_a_hair_under_the_walls_end_is_not_past_it() {
    let r = Length::from_mm(10.0);
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
    let from = |h: f64| turned([(10.0, h), (10.0, 0.5), (9.0, 1.0)]);
    assert!(proved(&from(0.0), &wall, [-5.0, 0.0]));
    assert!(!proved(&from(-1e-9), &wall, [-5.0, 0.0]));
    // its middle dips and its ends do not
    let dips = turned([(10.0, 0.0), (10.0, -1e-9), (9.0, 1.0)]);
    assert!(!proved(&dips, &wall, [-5.0, 0.0]));
    // a face past the net's own end runs on under the wall's: a rounding of the trim is within the
    // bound, a hair is not, and past the far end it only rises
    let net = from(0.0);
    let ends = ends_of(&wall, [-5.0, 0.0]).unwrap();
    for (from, to, is) in [
        (-1e-15, 1.0, true),
        (-1e-9, 1.0, false),
        (0.0, 1.0 + 1e-9, true),
    ] {
        let past = Extent2d::from_bounds(0.0, from, 1.0, to).unwrap();
        let read = ends.passed_by(&net, &past, WITHIN, &mut |_| Ok(()));
        assert_eq!(read, Ok(is), "{from} {to}");
    }
}

/// The crown of row PF10176, `k` times its 60 x 40 x 25, moved in by 2.
fn moved_crown(k: f64, cx: &mut Cx<'_>) -> Brep {
    let mm = Length::from_mm;
    let size = [60.0, 40.0, 25.0].map(|x| mm(x * k));
    let mut b = scx_make::block(&Frame::WORLD, size, cx).unwrap().body;
    let near = |x: f64, y: f64| (x - y).abs() < 1e-6 * k;
    let top = 25.0 * k;
    for (r, rim) in [(8.0, false), (5.0, true)] {
        let edges = b
            .edges()
            .filter(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                if rim {
                    near(p.z, top) && near(q.z, top)
                } else {
                    near(p.x, q.x) && near(p.y, q.y)
                }
            })
            .map(Edge::id)
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(r * k)),
            section: scx_surface::blend::Section::Circle,
        };
        b = blend(&b, &[ask], cx).unwrap().done.body;
    }
    let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(-2.0 * k))).collect();
    crate::offset_faces(&b, &asks, crate::Join::Extend, cx)
        .unwrap()
        .body
}

/// How many pairs with an upright are proved.
fn uprights(b: &Brep) -> usize {
    let mut clear = BTreeSet::new();
    past_ends(b, &mut clear, &mut |_| Ok(())).unwrap();
    let upright = |f: FaceId| match b.face(f).unwrap().surface() {
        Surface::Cylinder(k) => k.frame().z().as_vec().z.abs() > 0.5,
        _ => false,
    };
    (clear.iter())
        .filter(|&&(f, g)| upright(f) || upright(g))
        .count()
}

/// Each of the four corners is proved against its upright, whatever the size rounds to; with its net
/// moved down a hair it is not. The caller's stop or budget ends the pass wherever it falls.
#[test]
fn a_crowns_corners_stand_past_their_uprights_at_every_size() {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for k in [0.01, 0.37, 1.0, 10.0, 100.0, 1000.0] {
        let b = moved_crown(k, cx);
        assert_eq!(uprights(&b), 4, "{k}");
        let mut draft = b.edit();
        for f in b.faces() {
            draft
                .edit_face(f.id(), |r| {
                    if let Surface::Nurbs(net) = &r.surface {
                        let n = net.points();
                        let down = n.points().iter().map(|p| [p[0], p[1], p[2] - 1e-11 * k]);
                        let down = Net::new(n.nrows(), n.ncols(), down.collect()).unwrap();
                        r.surface = Surface::Nurbs(Arc::new(net.with_points(down).unwrap()));
                    }
                })
                .unwrap();
        }
        assert_eq!(uprights(&draft.finish(&doc).unwrap().0), 0, "{k}");
    }
    let b = moved_crown(1.0, cx);
    let run = |most: usize| {
        let (mut seen, mut clear) = (0, BTreeSet::new());
        let done = past_ends(&b, &mut clear, &mut |n| {
            seen += n;
            if seen > most {
                return Err(OffsetError::Exhausted);
            }
            Ok(())
        });
        (done, seen)
    };
    let (done, all) = run(usize::MAX);
    assert_eq!(done, Ok(()));
    for most in 0..all {
        let (done, seen) = run(most);
        assert_eq!(done, Err(OffsetError::Exhausted));
        assert!(seen > most);
    }
}

/// Whether t2's net on 1347V, which crosses the cylinder of radius 10 a quarter of the way over the
/// height 0, is proved past a wall that ends there but for `trim`.
fn past_trim(trim: &Curve2) -> bool {
    let r = Length::from_mm(10.0);
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
    let axis = Axis::of(&wall).unwrap();
    let on = Extent1d::new(0.0, 1.0).unwrap();
    let (v, h) = (axis.span(trim, on, Point3::ORIGIN, &mut |_| Ok(())))
        .unwrap()
        .unwrap();
    let low = Ivl::from(-5.0);
    let ends = Ends::between(&axis, Point3::ORIGIN, v.hull(low), h.hull(low), 1e-5).unwrap();
    let net = turned([(10.0, 0.0), (10.5, 0.5), (7.0, 1.0)]);
    ends.passed_by(&net, &net.domain(), 1e-13, &mut |_| Ok(()))
        .unwrap()
}

/// Homogeneous poles over `[a, a + 1]` as a trim on the chart of that cylinder in `sense`.
fn charted(poles: [[f64; 4]; 3], a: f64, sense: Sense) -> Curve2 {
    let (points, weights) = (poles.iter())
        .map(|&[x, y, z, w]| ([x / w, y / w, z / w], w))
        .unzip();
    let knots = KnotVector::new(2, vec![a, a, a, a + 1.0, a + 1.0, a + 1.0]).unwrap();
    let curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ));
    let r = Length::from_mm(10.0);
    let chart = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, sense).unwrap());
    let ends = [0.0, 5.0 * core::f64::consts::PI].map(|u| Point2::new(u, 0.0));
    let on = Extent1d::new(0.0, 1.0).unwrap();
    let c = OnChart::new(curve, chart.chart().unwrap(), on, ends).unwrap();
    Curve2::OnChart(Arc::new(c))
}

/// t2's two trims on 1347V. Both bow up over the wall's end by 0.83 mm: one whose curve bows down, on
/// the chart of the other sense; one whose curve's knots all lie before the part in use, and whose
/// poles so bound none of it. The matching trims beside them are read by their poles, to a rounding.
#[test]
fn a_trims_poles_are_read_only_on_the_walls_chart_and_in_their_knots() {
    let m = 0.5_f64.sqrt();
    let arc = |z: f64| {
        [
            [10.0, 0.0, 0.0, 1.0],
            [10.0 * m, 10.0 * m, z * m, m],
            [0.0, 10.0, 0.0, 1.0],
        ]
    };
    let before = |z: f64| {
        let [a, b, c] = arc(z);
        let of = |f: fn(f64, f64, f64) -> f64| [0, 1, 2, 3].map(|k: usize| f(a[k], b[k], c[k]));
        [
            of(|a, b, c| 4.0 * a - 4.0 * b + c),
            of(|a, b, _| 2.0 * a - b),
            of(|a, _, _| a),
        ]
    };
    for z in [0.0, -2.0] {
        assert!(past_trim(&charted(arc(z), 0.0, Sense::Forward)), "{z}");
    }
    let up = [
        charted(arc(2.0), 0.0, Sense::Forward),
        charted(arc(-2.0), 0.0, Sense::Reversed),
        charted(before(2.0), -1.0, Sense::Forward),
    ];
    for trim in up {
        assert!((trim.point(0.5).y - 0.828_427_124_746).abs() < 1e-9);
        assert!(!past_trim(&trim));
    }
}

/// A shaft's wall closes on a seam: a way along a ruling meets none that is a ruling itself, and may
/// cross any other. The gap between two trims counts by its image.
#[test]
fn a_way_ends_on_a_real_edge_or_on_a_join_measured_to_one() {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let shaft = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), cx)
        .unwrap()
        .body;
    let wall = |b: &Brep| {
        (b.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(Face::id)
            .unwrap()
    };
    let far = |b: &Brep| joins(b.face(wall(b)).unwrap(), &mut |_| Ok(())).unwrap();
    let made = far(&shaft).unwrap();
    assert!(made < 1e-12, "{made:e}");
    // each trim that runs `up` the wall, or round it, moved by `by` at its far end or throughout
    let moved = |up: bool, lean: f64, by: f64| {
        let mut draft = shaft.edit();
        draft
            .edit_face(wall(&shaft), |r| {
                for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                        panic!()
                    };
                    let (a, b) = (interval.min(), interval.max());
                    let (p, q) = (curve.point(a), curve.point(b));
                    if (p.x == q.x) == up {
                        let k = KnotVector::new(1, vec![a, a, b, b]).unwrap();
                        let ends = vec![[p.x, p.y + by], [q.x + lean, q.y + by]];
                        *curve = Curve2::Nurbs(Arc::new(NurbsCurve::new(k, ends, None).unwrap()));
                    }
                }
            })
            .unwrap();
        draft.finish(&doc).unwrap().0
    };
    let same = far(&moved(true, 0.0, 0.0)).unwrap();
    assert!(same < 1e-12, "{same:e}");
    assert_eq!(far(&moved(true, 1e-7, 0.0)), None);
    let gap = far(&moved(false, 0.0, 1e-7)).unwrap();
    assert!((0.99e-7..1.01e-7).contains(&gap), "{gap}");
    // a round standing on the shaft's end is past its wall, seam and all; not with the seam off its
    // ruling, or the round let in
    let past = |b: &Brep, h: f64| {
        let (wall, pay) = (b.face(wall(b)).unwrap(), &mut |_| Ok(()));
        let from = Point3::new(10.0, 0.0, 20.0);
        let zone = b.resolution().zone().mm();
        let net = turned([(10.0, h), (10.0, h + 0.5), (6.0, h + 1.0)]);
        let ends = Ends::of(wall, from, zone, pay).unwrap().unwrap();
        (reach(b, wall, 20.0, pay).unwrap())
            .is_some_and(|within| ends.passed_by(&net, &net.domain(), within, pay).unwrap())
    };
    assert!(past(&shaft, 20.0));
    assert!(!past(&shaft, 20.0 - 1e-6));
    assert!(!past(&moved(true, 1e-7, 0.0), 20.0));
}

/// One trim of an upright given many knots: every one is paid for before it is read, and past a
/// count the pair is left to the gate for the price of the uses before it.
#[test]
fn a_crowded_trim_is_paid_for_or_left() {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = moved_crown(1.0, cx);
    let crowded = |spans: u32| {
        let up = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(k) if k.frame().z().as_vec().z.abs() > 0.5);
        let id = b.faces().find(up).unwrap().id();
        let mut draft = b.edit();
        draft
            .edit_face(id, |r| {
                let mut uses = r.loops.iter_mut().flat_map(|l| &mut l.uses);
                let trim = uses
                    .find_map(|u| match &mut u.geom {
                        UseGeom::Pcurve { curve, interval } if curve.held()[0].is_some() => {
                            Some((curve, *interval))
                        }
                        _ => None,
                    })
                    .unwrap();
                let (a, b) = (trim.1.min(), trim.1.max());
                let at = |i: u32| {
                    let t = f64::from(i) / f64::from(spans);
                    if i == spans { b } else { a + (b - a) * t }
                };
                let mut knots = vec![a];
                knots.extend((0..=spans).map(at));
                knots.push(b);
                let points = (0..=spans)
                    .map(|i| {
                        let p = trim.0.point(at(i));
                        [p.x, p.y]
                    })
                    .collect();
                let k = KnotVector::new(1, knots).unwrap();
                *trim.0 = Curve2::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()));
            })
            .unwrap();
        draft.finish(&doc).unwrap().0
    };
    let run = |b: &Brep, most: usize| {
        let (mut seen, mut clear) = (0, BTreeSet::new());
        let done = past_ends(b, &mut clear, &mut |n| {
            seen += n;
            if seen > most {
                return Err(OffsetError::Exhausted);
            }
            Ok(())
        });
        (done, seen)
    };
    let (few, many, past) = (crowded(1), crowded(120), crowded(4000));
    assert_eq!([&few, &many, &past].map(uprights), [4, 4, 3]);
    let [few, more, less] = [&few, &many, &past].map(|b| run(b, usize::MAX).1);
    assert!(more >= few + 2 * 119, "{few} {more}");
    assert!(less < few, "{few} {less}");
    assert_eq!(run(&many, few).0, Err(OffsetError::Exhausted));
}
