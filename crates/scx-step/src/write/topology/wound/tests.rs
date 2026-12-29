// Written for solidcorex. Apache-2.0.
//! The cuts themselves: the lines as the file has them far from the origin, what a line has to
//! be clear of, and what the search pays. The files are judged in `tests/wound_faces.rs`.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Brep, Document, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceSide, LoopRecord, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{
    Chart, ChartKind, Circle, Curve, Curve2, Ellipse, Hyperbola, Line, OnChart, Parabola,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_p21::{Writer, exchange::Param, part42::write as p42};
use scx_surface::{Cone, Cylinder, Surface, Torus};

use super::super::{Item, Named, Out, geometry};
use super::line::CutLine;
use super::written::Written;
use super::{
    Arc, BodyCause, Cuts, Ended, Fault, Image, Node, Source, Uncut, Way, Work, crossings, cuts,
    loss, place, widest,
};

#[path = "../../../../tests/wound/bodies.rs"]
mod bodies;

use bodies::{less, rod, square};

const RESOLUTION: f64 = 1e-5;

/// Hundreds of vertices leave a gap, the first of the widest is taken whatever their order,
/// and a loop that turns at every angle leaves none.
#[test]
fn the_widest_free_part_of_a_turn() {
    let at = |k: u32| [f64::from(k) / 700.0; 2];
    let dense = |k: &u32| *k != 211 && *k != 508;
    let points: Vec<_> = (0..700).filter(dense).map(at).collect();
    let (x, width) = widest(points.iter().copied(), 1.0).unwrap();
    assert!((x - 211.0 / 700.0).abs() < 1e-12 && (width - 2.0 / 700.0).abs() < 1e-12);
    let other = widest(points.iter().rev().copied(), 1.0).unwrap();
    assert_eq!((x, width), other);
    let turning = (0..700_u32).map(|k| [f64::from(k) / 700.0, f64::from(k + 2) / 700.0]);
    assert_eq!(widest(turning, 1.0), None);
    assert_eq!(widest([[0.2, 1.3]].into_iter(), 1.0), None);
}

#[test]
fn places_order_as_their_numbers() {
    let all = [f64::NEG_INFINITY, -3.0, -1e-300, 0.0, 1e-300, 2.0, 7.5];
    assert!(all.windows(2).all(|w| place(w[0]) < place(w[1])));
    assert_eq!(place(-0.0), place(0.0));
}

fn near(v: &Param) -> [f64; 3] {
    let v: Vec<f64> = v
        .as_list()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    v.try_into().unwrap()
}

/// How far `p` is from the `LINE` that `line` is in a file, by the numbers of its records.
fn from_record(line: &CutLine, p: Point3) -> f64 {
    let mut w = Writer::new();
    let id = p42::curve(&mut w, &geometry::curve(&line.curve).unwrap()).unwrap();
    let get = |id: u64| w.get(id).unwrap().params();
    let of = |p: &Param| get(p.as_ref_id().unwrap());
    let l = get(id);
    let origin = near(&of(&l[1])[1]);
    let way = near(&of(&of(&l[2])[1])[1]);
    let d = [p.x - origin[0], p.y - origin[1], p.z - origin[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let along = dot(d, way) / dot(way, way);
    let off = [0, 1, 2].map(|k| d[k] - along * way[k]);
    dot(off, off).sqrt()
}

/// The issue's review: a cylinder of radius 10 about (.6, 0, .8) from (K, 0, K). The `LINE`
/// written stays on it for a metre, to the rounding of the points alone; one through two points a
/// millimetre apart missed by 4.8e-5 mm at 2^30. A cone's generator likewise.
#[test]
fn a_line_far_from_the_origin_stays_on_its_surface() {
    for power in [0, 20, 30, 35] {
        let k = if power == 0 {
            0.0
        } else {
            scx_num::fmath::powi(2.0, power)
        };
        let frame = Frame::new(Point3::new(k, 0.0, k), Vec3::new(0.6, 0.0, 0.8), Vec3::Y).unwrap();
        let r = Length::from_mm(10.0);
        let cylinder: Surface = Cylinder::new(frame, r, Sense::Forward).unwrap().into();
        let cone: Surface = Cone::new(frame, r, 0.3, Sense::Forward).unwrap().into();
        for surface in [cylinder, cone] {
            for u in [0.0, 0.1, 0.37, 0.8] {
                let stop = Stop::new();
                let mut budget = Budget::unlimited();
                let mut work = Work {
                    budget: &mut budget,
                    stop: &stop,
                };
                let on = |[u, v]: [f64; 2]| surface.point(Point2::new(u, v));
                let line = CutLine::new(&surface, ParamAxis::U, u, on, RESOLUTION, &mut work);
                let line = line.ok().unwrap();
                // half a unit in the last place of each coordinate, of both points
                let rounding = 2.0 * 3.0_f64.sqrt() * (k + 1000.0) * f64::EPSILON;
                for v in [-1000.0, 100.0, 1000.0] {
                    let p = on([u, v]);
                    let off = from_record(&line, p);
                    assert!(off <= rounding, "2^{power}, {u}, {v}: {off}");
                    // a bound of it, the rounding of a metre's enclosure over it
                    let bound = line.off(p, v, &mut work).ok().unwrap();
                    assert!((bound - off).abs() <= 4.0 * rounding, "{bound}, {off}");
                }
                let strays = line.strays([-1000.0, 1000.0], on, &mut work);
                assert!(strays.ok().unwrap() <= 2.0 * rounding);
            }
        }
    }
}

/// Nearer than the gap is not clear, farther is: of a circle of a ring and of a net's spline.
#[test]
fn what_a_line_is_clear_of() {
    let [major, minor] = [20.0, 5.0].map(Length::from_mm);
    let torus = Torus::new(Frame::WORLD, major, minor, Sense::Forward).unwrap();
    let r = Length::from_mm(10.0);
    let cylinder = Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap();
    let u = cylinder.domain().u.period().unwrap();
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, u, 40.0).unwrap();
    let net = Surface::Nurbs(std::sync::Arc::new(cylinder.to_nurbs(&over).unwrap()));
    for surface in [Surface::from(torus), net] {
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let on = |[u, v]: [f64; 2]| surface.point(Point2::new(u, v));
        let line = CutLine::new(&surface, ParamAxis::U, 0.3, on, RESOLUTION, &mut work);
        let line = line.ok().unwrap();
        assert!(line.strays([0.1, 0.2], on, &mut work).ok().unwrap() < 1e-12);
        for v in [0.13, 0.5, 0.77] {
            let at = Point2::new(0.3, v);
            let out = surface.normal(at, [Approach::Above; 2]).unwrap();
            for (by, clear) in [(0.0, false), (0.9, false), (1.1, true), (1e4, true)] {
                let p = surface.point(at) + out * (by * RESOLUTION);
                let found = line.clears(p, RESOLUTION, &mut work).ok().unwrap();
                assert_eq!(found, clear, "{v}, {by}");
            }
        }
    }
}

/// Where a period is less than the numbers are apart its lines cannot be told apart: that is said,
/// and not looked for without end.
#[test]
fn a_period_lost_in_rounding_is_not_decided() {
    let far = scx_num::fmath::powi(2.0, 56);
    let arc = Arc {
        source: Source::Stretch(FaceId::from_raw(0), 0),
        fin: None,
        along: true,
        lo: far,
        hi: far + 4096.0,
        nodes: [None; 2],
        image: Image::Line {
            axis: ParamAxis::V,
            at: 0.0,
        },
        curve: None,
        lift: [0.0; 2],
    };
    let ways = [Way {
        t: [arc.lo, arc.hi],
        x: [arc.lo, arc.hi],
        clear: true,
    }];
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut work = Work {
        budget: &mut budget,
        stop: &stop,
    };
    let arcs = [(&arc, &ways[..])];
    let met = crossings(arcs, ParamAxis::U, &[0.5], Some(6.25), &mut work);
    assert!(matches!(met, Err(Ended::Uncut(Uncut::Undecided))));
}

fn found(b: &Brep, uncertainty: f64, budget: &mut Budget) -> Cuts {
    let named = Named::default();
    cuts(b, &named, uncertainty, budget, &Stop::new())
        .ok()
        .unwrap()
}

/// The vertices of the thread's faces are farther from the lines than the file's uncertainty at
/// every uncertainty, or the face is not cut and is listed: with a hole beside them too.
#[test]
fn a_line_too_near_a_vertex_is_not_cut_along() {
    let doc = Document::default();
    let plain = square(2.0, &doc);
    let bore = rod(
        Point3::new(0.0, 0.0, 8.5),
        Vec3::X,
        Vec3::Z,
        0.3,
        20.0,
        &doc,
    );
    let mut seen = BTreeSet::new();
    for b in [&plain, &less(&plain, &bore, &doc)] {
        for uncertainty in [1e-5, 1e-3, 0.1, 1.0, 3.0, 10.0, 25.0] {
            let cut = found(b, uncertainty, &mut Budget::unlimited());
            for (face, cut) in &cut.faces {
                let vertices: BTreeMap<VertexId, Point3> = b
                    .face(*face)
                    .unwrap()
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .map(|u| (u.start().id(), u.start().point()))
                    .collect();
                for line in &cut.lines {
                    let line = line.as_line().unwrap();
                    for p in vertices.values() {
                        let (d, way) = (*p - line.origin(), line.direction());
                        let off = (d - way * (d.dot(way) / way.dot(way))).length();
                        assert!(off > uncertainty, "{off} at {uncertainty}");
                    }
                }
            }
            assert!(cut.uncut.values().all(|u| *u == Uncut::NoClearLine));
            assert_eq!(cut.faces.len() + cut.uncut.len(), 2, "{uncertainty}");
            seen.insert(cut.uncut.len());
        }
    }
    assert!(seen.contains(&0) && seen.contains(&2), "{seen:?}");
}

/// Whatever the grant, a face is cut as with any grant or whole and listed, no more is taken than
/// there is, and nothing is done for nothing.
#[test]
fn a_spent_budget_leaves_faces_whole() {
    let b = square(2.0, &Document::default());
    let mut budget = Budget::unlimited();
    let whole = found(&b, RESOLUTION, &mut budget);
    let all = budget.used();
    assert_eq!((whole.faces.len(), whole.uncut.len()), (2, 0));
    let closed = b
        .faces()
        .filter(|f| f.surface().domain().u.period().is_some());
    let closed = closed.count();
    for part in 0..=20 {
        let mut budget = Budget::new(all * part / 20);
        let cut = found(&b, RESOLUTION, &mut budget);
        assert!(budget.used() <= budget.limit());
        assert!(cut.uncut.values().all(|u| *u == Uncut::Exhausted));
        if part == 0 {
            assert_eq!((cut.faces.len(), cut.uncut.len()), (0, closed));
        }
        assert_eq!(cut.uncut.is_empty(), part == 20, "{part}");
        for (face, cut) in &cut.faces {
            assert_eq!(cut.pieces.len(), whole.faces[face].pieces.len());
        }
        for face in whole.faces.keys() {
            assert_ne!(cut.faces.contains_key(face), cut.uncut.contains_key(face));
        }
    }
}

/// The search costs in proportion to the turns, the way an edge runs, and to the holes; a body with
/// no such face costs next to nothing.
#[test]
fn what_the_search_costs() {
    let doc = Document::default();
    let cost = |b: &Brep| {
        let mut budget = Budget::unlimited();
        let cut = found(b, RESOLUTION, &mut budget);
        assert!(cut.uncut.is_empty());
        (budget.used() as f64, cut.faces.len())
    };
    let (none, faces) = cost(&square(0.95, &doc));
    assert_eq!(faces, 0);
    let (some, _) = cost(&square(6.0, &doc));
    let (twice, _) = cost(&square(12.0, &doc));
    assert!(none > 0.0 && none < 0.2 * some, "{none}, {some}");
    assert!(twice < 2.5 * some, "{some}, then {twice}");
    let left = |turns: f64| {
        let h = 2.0 * turns + 4.0;
        let o = Point3::ORIGIN;
        let blank = bodies::turned(&[(6.0, 0.0), (10.0, 0.0), (10.0, h), (6.0, h)], o, &doc);
        let (top, low) = (h - 1.0, h - 2.0);
        let p = [(9.0, low), (10.5, low), (10.5, top), (9.0, top)];
        cost(&less(
            &blank,
            &bodies::coil(&p, -2.0, turns, 0.0, o, &doc),
            &doc,
        ))
        .0
    };
    let (some, twice) = (left(6.0), left(12.0));
    assert!(twice < 2.5 * some, "{some}, then {twice}");
    let holed = |n: u32| {
        let mut b = square(2.0, &doc);
        for k in 0..n {
            let (s, c) = scx_num::fmath::sin_cos(0.2 + f64::from(k) * 6.0 / f64::from(n));
            let at = Point3::new(0.0, 0.0, 8.5);
            b = less(
                &b,
                &rod(at, Vec3::new(c, s, 0.0), Vec3::Z, 0.2, 20.0, &doc),
                &doc,
            );
        }
        cost(&b).0
    };
    let (some, twice) = (holed(6), holed(12));
    assert!(twice < 3.0 * some, "{some}, then {twice}");
}

fn cancelled(f: Option<&Fault>) -> bool {
    let cancelled = scx_mass::MassError::Cancelled;
    matches!(f, Some(Fault::Body(BodyCause::Sign(c))) if *c == cancelled)
}

/// A stop ends the search and the writing of what it found.
#[test]
fn a_stop_ends_the_cuts_and_their_writing() {
    let b = square(2.0, &Document::default());
    let named = Named::default();
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let found = cuts(&b, &named, RESOLUTION, &mut budget, &stop)
        .ok()
        .unwrap();
    let face = b.face(*found.faces.keys().next().unwrap()).unwrap();
    stop.set();
    let again = cuts(&b, &named, RESOLUTION, &mut budget, &stop);
    assert!(cancelled(again.as_ref().err()));
    let (mut w, mut out) = (Writer::new(), Out::default());
    let name = |_| String::new();
    let mut item = Item::new(
        &mut w,
        &b,
        &name,
        &named,
        &found,
        RESOLUTION,
        (&mut budget, &stop),
        &mut out,
    );
    assert!(cancelled(item.face(face, FaceSide::Back).as_ref().err()));
}

/// The second review's net: lines of degree 1 round a box a millimetre wide at `(k, 0)`, cubics up it.
/// The poles of its row `row` are off their place by `d` in X, one way and the other.
fn crooked(k: f64, d: f64, row: usize) -> NurbsSurface<3> {
    boxed(
        k,
        3,
        |i, z| {
            if i == row { [0.0, d, -d, 0.0][z] } else { 0.0 }
        },
    )
}

/// A box a millimetre wide at `(k, 0)`: lines of degree 1 round it and one Bezier curve of `degree` up it,
/// its poles a millimetre apart and `by` their row and their place up it off in X.
fn boxed(k: f64, degree: usize, by: impl Fn(usize, usize) -> f64) -> NurbsSurface<3> {
    let xy = [
        (0.0, -1.0),
        (0.0, 0.0),
        (0.0, 2.0),
        (1.0, 2.0),
        (1.0, 1.0),
        (1.0, 0.0),
        (1.0, -2.0),
        (0.0, -2.0),
        (0.0, -1.0),
    ];
    let mut points = Vec::new();
    for (i, (x, y)) in xy.into_iter().enumerate() {
        for z in 0..=degree {
            points.push([k + x + by(i, z), y, z as f64]);
        }
    }
    let u = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 8.0];
    let u = KnotVector::new(1, u.to_vec()).unwrap();
    let mut v = vec![0.0; degree + 1];
    v.extend(vec![1.0; degree + 1]);
    let v = KnotVector::new(degree, v).unwrap();
    let net = NurbsSurface::new(u, v, Net::new(9, degree + 1, points).unwrap(), None).unwrap();
    net.with_period(ParamAxis::U).unwrap()
}

/// Far from the origin the line's poles are rounded, and it misses the surface by `d sqrt(3) / 12`
/// between places at which it is exact: at both ends and in the middle. That is over the resolution at
/// `2^39`, under it at `2^38`, and nothing where the poles are not off.
#[test]
fn a_spline_that_misses_between_exact_points_is_seen() {
    for (power, off, misses) in [
        (39, true, true),
        (38, true, false),
        (39, false, false),
        (0, true, false),
    ] {
        let k = scx_num::fmath::powi(2.0, power) + 2.0;
        let d = if off { k.next_up() - k } else { 0.0 };
        let surface = Surface::Nurbs(std::sync::Arc::new(crooked(k, d, 2)));
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let on = |[u, v]: [f64; 2]| surface.point(Point2::new(u, v));
        let line = CutLine::new(&surface, ParamAxis::U, 1.5, on, RESOLUTION, &mut work);
        let line = line.ok().unwrap();
        for v in [0.0, 0.5, 1.0] {
            assert_eq!(line.curve.point(v).distance(on([1.5, v])), 0.0);
        }
        let strays = line.strays([0.0, 1.0], on, &mut work).ok().unwrap();
        assert_eq!(strays > RESOLUTION, misses, "2^{power}, {off}: {strays}");
        let miss = if off { d * 3.0_f64.sqrt() / 12.0 } else { 0.0 };
        assert!(strays >= miss, "2^{power}, {off}: {strays} for {miss}");
        assert!(
            misses || strays <= 1.02 * miss + 1e-12,
            "{strays} for {miss}"
        );
    }
}

/// The third review's patch: it leans by one unit in the last place `d` over a millimetre. The line at 1.5
/// and an edge that crosses it a quarter of the way up are on it without a loss, and the point met on
/// both is one and the same: `d / 4` from the two of them as they are written. That is over the
/// resolution at `2^39`, under it at `2^37`, and nothing on a patch that does not lean.
#[test]
fn a_rounded_vertex_between_two_written_curves_is_seen() {
    for (power, leans, far) in [(39, true, true), (37, true, false), (39, false, false)] {
        let k = scx_num::fmath::powi(2.0, power) + 2.0;
        let d = if leans { k.next_up() - k } else { 0.0 };
        let surface = boxed(k, 1, |_, z| if z == 1 { d } else { 0.0 });
        let surface = Surface::Nurbs(std::sync::Arc::new(surface));
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = vec![[k, 0.75, 0.0], [k + d, 1.75, 1.0]];
        let edge = Curve::from(NurbsCurve::new(up, ends, None).unwrap());
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let on = |[u, v]: [f64; 2]| surface.point(Point2::new(u, v));
        let line = CutLine::new(&surface, ParamAxis::U, 1.5, on, RESOLUTION, &mut work);
        let line = line.ok().unwrap();
        assert!(line.loss() < 1e-12);
        let p = edge.point(0.25);
        assert_eq!(p, Point3::new(k, 1.0, 0.25));
        assert_eq!(p, line.curve.point(0.25));
        let edge = Written::new(&edge, &mut work).ok().unwrap();
        let by_line = line.off(p, 0.25, &mut work).ok().unwrap();
        let by_edge = edge.off(p, 0.25, &mut work).ok().unwrap();
        for off in [by_line, by_edge] {
            let is = 0.25 * d;
            assert!(is <= off && off <= is * (1.0 + 1e-9) + 1e-12, "{off}, {is}");
            assert_eq!(off > RESOLUTION, far, "2^{power}, {leans}: {off}");
        }
    }
}

/// A point put off each kind of curve, square to it, is found that far off, at the origin and a
/// kilometre out; and a spline's weights are those it is written with.
#[test]
fn how_far_a_point_is_from_each_kind_of_curve() {
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut work = Work {
        budget: &mut budget,
        stop: &stop,
    };
    for out in [0.0, 1e6] {
        let z = Vec3::new(0.6, 0.0, 0.8);
        let at = Frame::new(Point3::new(out, -out, out), z, Vec3::Y).unwrap();
        let [a, b] = [10.0, 4.0].map(Length::from_mm);
        let circle = Circle::new(at, a, Sense::Reversed).unwrap();
        let quarter = Extent1d::new(0.1, 1.4).unwrap();
        let curves = [
            Curve::from(Line::new(at.origin(), Vec3::new(8.0, 3.0, -6.0)).unwrap()),
            Curve::from(circle),
            Curve::from(Ellipse::new(at, a, b, Sense::Forward).unwrap()),
            Curve::from(Ellipse::new(at, b, a, Sense::Reversed).unwrap()),
            Curve::from(Hyperbola::new(at, a, b, Sense::Reversed).unwrap()),
            Curve::from(Parabola::new(at, b, Sense::Reversed).unwrap()),
            Curve::from(Curve::from(circle).nurbs_over(quarter).unwrap()),
        ];
        for (k, curve) in curves.iter().enumerate() {
            let written = Written::new(curve, &mut work).ok().unwrap();
            for t in [0.15, 0.7, 1.3] {
                for by in [0.0, 1e-5, 0.1] {
                    let p = curve.point(t) + z * by;
                    let off = written.off(p, t, &mut work).ok().unwrap();
                    let rounding = 1e-12 + 1e-15 * out;
                    assert!((off - by).abs() <= rounding, "{k}, {out}, {t}: {off}, {by}");
                }
            }
        }
    }
}

/// A thread moved `2^20` along its axis, where its height is rounded: the lines run the way it was moved and
/// lose nothing, but the edges they cross miss the new vertices by up to a unit in the last place. The
/// faces are cut where the file's uncertainty is more than that, and stay whole where it is less.
#[test]
fn a_vertex_rounded_off_its_edge_leaves_the_face_whole() {
    let doc = Document::default();
    let up = scx_num::fmath::powi(2.0, 20);
    let unit = up * f64::EPSILON;
    let mut draft = square(2.0, &doc).edit();
    let map = Affine::translation(Vec3::new(0.0, 0.0, up));
    draft.transform(&map, &doc).unwrap();
    let b = draft.finish(&doc).unwrap().0;
    let cut = found(&b, RESOLUTION, &mut Budget::unlimited());
    assert_eq!((cut.faces.len(), cut.uncut.len()), (2, 0));
    let most = cut.nodes.iter().map(|n| n.off).fold(0.0, f64::max);
    assert!(0.1 * unit < most && most < 2.0 * unit, "{most} for {unit}");
    let cut = found(&b, 0.05 * unit, &mut Budget::unlimited());
    assert_eq!((cut.faces.len(), cut.uncut.len()), (0, 2));
    assert!(cut.uncut.values().all(|u| *u == Uncut::NoClearLine));
}

/// A net with its seam moved to such a place has the rounded row, and one with it elsewhere is as it was.
#[test]
fn a_net_that_loses_its_shape_with_its_seam_is_seen() {
    let k = scx_num::fmath::powi(2.0, 39) + 2.0;
    let net = crooked(k, k.next_up() - k, 2);
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut work = Work {
        budget: &mut budget,
        stop: &stop,
    };
    for (at, lost) in [(1.5, true), (3.5, false), (7.5, false), (5.0, false)] {
        let moved = net.seam_moved(ParamAxis::U, at).unwrap();
        let off = loss::of_net(&net, ParamAxis::U, &moved, &mut work)
            .ok()
            .unwrap();
        assert_eq!(off > RESOLUTION, lost, "{at}: {off}");
        assert!(lost || off < 1e-12, "{at}: {off}");
    }
    // knots that round when they are moved, and weights
    let r = Length::from_mm(10.0);
    let cylinder = Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap();
    let u = cylinder.domain().u.period().unwrap();
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, u, 40.0).unwrap();
    let net = cylinder.to_nurbs(&over).unwrap();
    let net = net.with_period(ParamAxis::U).unwrap();
    for part in [0.1, 0.25, 0.37, 0.8] {
        let moved = net.seam_moved(ParamAxis::U, part * u).unwrap();
        let off = loss::of_net(&net, ParamAxis::U, &moved, &mut work)
            .ok()
            .unwrap();
        assert!(off < 1e-12, "{part}: {off}");
    }
}

/// The bound of a rational line against what is met at many points, with a pole and a weight off.
#[test]
fn a_bound_of_a_rational_line_holds_and_is_near() {
    let r = Length::from_mm(10.0);
    let cylinder = Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap();
    let u = cylinder.domain().u.period().unwrap();
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, u, 40.0).unwrap();
    let net = cylinder.to_nurbs(&over).unwrap();
    let at = 0.3 * net.domain().max().y;
    let round = net.iso(ParamAxis::V, at).unwrap();
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut work = Work {
        budget: &mut budget,
        stop: &stop,
    };
    let (points, weights) = (round.points(), round.weights().unwrap());
    for k in 0..points.len() {
        let (mut points, mut weights) = (points.to_vec(), weights.to_vec());
        points[k][2] += 3e-5;
        weights[k] *= 1.0 + 1e-8;
        let kv = round.knot_vector().clone();
        let off = NurbsCurve::new(kv, points, Some(weights)).unwrap();
        let (a, b) = round.knot_vector().ends();
        let at_part = |c: &NurbsCurve<3>, i: u32| {
            let t = a + (b - a) * f64::from(i) / 4000.0;
            Point3::from(c.point(t, Approach::Above).unwrap())
        };
        let seen = (0..=4000).map(|i| at_part(&off, i).distance(at_part(&round, i)));
        let seen = seen.fold(0.0, f64::max);
        let most = loss::of_line(&net, ParamAxis::V, at, &off, 2.0 * seen, &mut work);
        let most = most.ok().unwrap();
        assert!(seen <= most && most <= 1.6 * seen, "{k}: {seen}, {most}");
    }
}

/// The floor of [`square`]'s groove, narrow where the groove is short: its uses are together under a turn.
fn floor(f: &scx_brep::Face<'_>) -> bool {
    matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 11.0)
}

/// `b` with every straight edge of its groove's floor drawn in uv through the same line in space as a
/// spline of `spans` knot spans, and how many uses that are.
fn charted(b: &Brep, spans: u32, doc: Document) -> (Brep, u64) {
    let mut draft = b.edit();
    let mut uses = 0;
    for f in b.faces().filter(floor) {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let radius = c.radius();
        let kind = ChartKind::Cylinder { radius };
        let chart = Chart::new(*c.frame(), c.sense(), kind).unwrap();
        let image = |own: &Curve, was: &Curve2, over: Extent1d| {
            let at = |k: u32| over.min() + over.length() * (f64::from(k) / f64::from(spans));
            let mut knots = vec![over.min(); 2];
            knots.extend((1..spans).map(at));
            knots.extend([over.max(); 2]);
            let points = (0..=spans).map(|k| geometry::pt(own.point(at(k))));
            let knots = KnotVector::new(1, knots).unwrap();
            let line = NurbsCurve::new(knots, points.collect(), None).unwrap();
            let ends = [over.min(), over.max()].map(|t| was.point(t));
            Curve2::from(OnChart::new(Curve::from(line), chart, over, ends).unwrap())
        };
        draft
            .edit_face(f.id(), |f| {
                for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    let edge = b.edge(u.edge).unwrap();
                    let (EdgeShape::Curve { curve: own, .. }, UseGeom::Pcurve { curve, interval }) =
                        (&edge.geometry().shape, &mut u.geom)
                    else {
                        continue;
                    };
                    if own.as_line().is_some() {
                        uses += 1;
                        *curve = image(own, curve, *interval);
                    }
                }
            })
            .unwrap();
    }
    (draft.finish(&doc).unwrap().0, uses)
}

/// A pcurve read from a curve in space costs that curve's spans, before they are read: what does not
/// fit is not begun, and a stop is seen.
#[test]
fn a_search_that_finds_nothing_pays_for_curves_in_space() {
    let doc = Document::default();
    let plain = square(0.1, &doc);
    let cost = |spans: u32| {
        let (b, uses) = charted(&plain, spans, doc);
        let mut budget = Budget::unlimited();
        let cut = found(&b, RESOLUTION, &mut budget);
        assert!(cut.faces.is_empty() && cut.uncut.is_empty());
        (b, uses, budget.used())
    };
    let (_, uses, one) = cost(1);
    let (b, _, many) = cost(5000);
    assert!(
        uses >= 2 && many >= one + 4999 * uses,
        "{one}, {many} for {uses}"
    );
    let mut budget = Budget::new(4000);
    let cut = found(&b, RESOLUTION, &mut budget);
    assert!(cut.uncut.values().any(|u| *u == Uncut::Exhausted));
    assert!(budget.used() <= 4000);
    let stop = Stop::new();
    stop.set();
    let stopped = cuts(&b, &Named::default(), RESOLUTION, &mut budget, &stop);
    assert!(cancelled(stopped.as_ref().err()));
}

/// The loops that are points are paid for like the others, on a face that is not cut too.
#[test]
fn points_on_a_narrow_face_are_paid_for() {
    const MANY: u64 = 2000;
    let doc = Document::default();
    let plain = square(0.1, &doc);
    let face = plain.faces().find(floor).unwrap();
    let u = face.loops().next().unwrap().uses().next().unwrap();
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        panic!("no pcurve");
    };
    let uv = curve.point(interval.mid());
    let mut draft = plain.edit();
    let mut own = Vec::new();
    for _ in 0..MANY {
        let v = VertexRecord::new(face.surface().point(uv));
        let v = draft.add_vertex(v).unwrap();
        let point = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
        let point = draft.add_edge(point).unwrap();
        let point = EdgeUse::new(point, Sense::Forward, UseGeom::Point(uv));
        own.push(LoopRecord::new(vec![point]));
    }
    draft.edit_face(face.id(), |f| f.loops.extend(own)).unwrap();
    let (b, _) = draft.finish(&doc).unwrap();
    let used = |b: &Brep| {
        let mut budget = Budget::unlimited();
        assert!(found(b, RESOLUTION, &mut budget).uncut.is_empty());
        budget.used()
    };
    let (with, without) = (used(&b), used(&plain));
    assert_eq!(with, without + MANY, "{without} without");
    for grant in [0, MANY / 2] {
        let mut budget = Budget::new(grant);
        let cut = found(&b, RESOLUTION, &mut budget);
        assert_eq!(cut.uncut.get(&face.id()), Some(&Uncut::Exhausted));
        assert!(budget.used() <= grant);
    }
}

/// A face that is not cut shares an edge in thousands of parts: a stop set while its loop is written
/// ends it there.
#[test]
fn a_stop_ends_a_loop_of_many_parts() {
    const PARTS: usize = 5000;
    let doc = Document::default();
    let b = square(0.5, &doc);
    let two = |e: &scx_brep::Edge<'_>| {
        let mut f = e.fins();
        matches!((f.next(), f.next(), f.next()), (Some(a), Some(b), None) if a.face != b.face)
            && matches!(e.geometry().shape, EdgeShape::Curve { .. })
    };
    let edge = b.edges().find(two).unwrap();
    let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
        panic!("no curve");
    };
    let mut cut = Cuts::default();
    let t = |k: usize| interval.min() + interval.length() * k as f64 / PARTS as f64;
    for k in 1..PARTS {
        let at = curve.point(t(k));
        cut.nodes.push(Node { at, off: 0.0 });
    }
    let on = (1..PARTS).map(|k| (t(k), k - 1)).collect();
    cut.splits.insert(Source::Edge(edge.id()), on);
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let (named, name) = (Named::default(), |_| String::new());
    let (mut w, mut out) = (Writer::new(), Out::default());
    let mut item = Item::new(
        &mut w,
        &b,
        &name,
        &named,
        &cut,
        RESOLUTION,
        (&mut budget, &stop),
        &mut out,
    );
    let faces: Vec<_> = edge.fins().map(|f| b.face(f.face).unwrap()).collect();
    assert!(item.face(faces[0], FaceSide::Back).is_ok());
    // the neighbour has the parts already and writes only its use of each
    let before = item.w.len();
    item.stops_at = before + PARTS / 2;
    assert!(cancelled(
        item.face(faces[1], FaceSide::Back).as_ref().err()
    ));
    let written = w.len() - before;
    assert!((PARTS / 2..PARTS / 2 + 10).contains(&written), "{written}");
}
