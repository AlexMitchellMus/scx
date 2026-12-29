// Written for solidcorex. Apache-2.0.
//! The cuts themselves: the lines as the file has them far from the origin, what a line has to
//! be clear of, and what the search pays. The files are judged in `tests/wound_faces.rs`.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Document, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_p21::{Writer, exchange::Param, part42::write as p42};
use scx_surface::{Cone, Cylinder, Surface, Torus};

use super::super::{Item, Named, Out, geometry};
use super::line::CutLine;
use super::{
    Arc, BodyCause, Cuts, Ended, Fault, Image, Source, Uncut, Way, Work, crossings, cuts, place,
    widest,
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
                let line = CutLine::new(&surface, ParamAxis::U, u, on, &mut work);
                let line = line.ok().unwrap();
                // half a unit in the last place of each coordinate, of both points
                let rounding = 2.0 * 3.0_f64.sqrt() * (k + 1000.0) * f64::EPSILON;
                for v in [-1000.0, 100.0, 1000.0] {
                    let p = on([u, v]);
                    let off = from_record(&line, p);
                    assert!(off <= rounding, "2^{power}, {u}, {v}: {off}");
                    assert!((line.off(p, v) - off).abs() <= rounding);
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
        let line = CutLine::new(&surface, ParamAxis::U, 0.3, on, &mut work);
        let line = line.ok().unwrap();
        assert!(line.strays([0.1, 0.2], on, &mut work).ok().unwrap() < 1e-12);
        for v in [0.13, 0.5, 0.77] {
            let at = Point2::new(0.3, v);
            let out = surface.normal(at, [scx_nurbs::Approach::Above; 2]).unwrap();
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
    let cancelled = |f: Option<Fault>| {
        let cancelled = scx_mass::MassError::Cancelled;
        matches!(f, Some(Fault::Body(BodyCause::Sign(c))) if c == cancelled)
    };
    let again = cuts(&b, &named, RESOLUTION, &mut budget, &stop);
    assert!(cancelled(again.err()));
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
    assert!(cancelled(item.face(face, FaceSide::Back).err()));
}
