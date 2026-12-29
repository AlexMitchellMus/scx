// Written for solidcorex. Apache-2.0.
//! What a search for the near pairs of an edit is paid for (review 1386A): the slots and the numbers of the
//! records the two bodies are compared by, and the first building of the boxes, each before it is read. The
//! bodies are built twice from nothing, so they share no record and no table, and nothing is kept of either.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, EntityKind, FaceId, FaceRecord,
    LoopRecord, RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// Many enough that the numbers of one net outweigh all else in the bodies.
const MANY: usize = 10_000;

/// How high the last pole of a net that differs lies: its vertex stays within the resolution of it.
const UP: f64 = 1e-6;

/// A square patch at `x` on a flat net of `n` by 2 poles, the last of them at height `last`.
fn patch(d: &mut Draft, x: f64, n: usize, last: f64) -> FaceId {
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]].map(|[u, v]| Point2::new(u, v));
    let vertices = corners.map(|c| {
        let at = Point3::new(x + c.x, c.y, 0.);
        d.add_vertex(VertexRecord::new(at)).unwrap()
    });
    let over = Extent1d::new(0., 1.).unwrap();
    let uses = (0..4).map(|i| {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let at = |c: Point2| Point3::new(x + c.x, c.y, 0.);
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(at(a), at(b) - at(a)).unwrap()),
            interval: over,
        };
        let ends = [vertices[i], vertices[(i + 1) % 4]];
        let edge = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
            interval: over,
        };
        EdgeUse::new(edge, Sense::Forward, geom)
    });
    let uses = LoopRecord::new(uses.collect());
    let along = |i: usize| i as f64 / (n - 1) as f64;
    let mut knots = vec![0.];
    knots.extend((0..n).map(along));
    knots.push(1.);
    let mut points: Vec<[f64; 3]> = (0..n)
        .flat_map(|i| [0., 1.].map(|y| [x + along(i), y, 0.]))
        .collect();
    points[2 * n - 1][2] = last;
    let net = NurbsSurface::new(
        KnotVector::new(1, knots).unwrap(),
        KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
        Net::new(n, 2, points).unwrap(),
        None,
    );
    let surface = Surface::Nurbs(Arc::new(net.unwrap()));
    let face = FaceRecord::new(surface, [shell, shell], vec![uses]);
    d.add_face(face).unwrap()
}

/// Two patches apart, on nets of `n` by 2 and of 2 by 2 poles, each with its last pole at a height, then `freed` ids
/// of every kind given to nothing.
fn sheets(n: usize, last: [f64; 2], freed: u32) -> Brep {
    let mut d = Draft::new();
    patch(&mut d, 0., n, last[0]);
    patch(&mut d, 8., 2, last[1]);
    for kind in [
        EntityKind::Shell,
        EntityKind::Face,
        EntityKind::Edge,
        EntityKind::Vertex,
    ] {
        d.skip(kind, freed).unwrap();
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Why a search ended.
#[derive(Debug, PartialEq, Clone, Copy)]
enum End {
    Short,
    Stopped,
}

/// The payments a search made.
#[derive(Debug, PartialEq, Clone, Copy, Default)]
struct Bill {
    units: usize,
    payments: usize,
    largest: usize,
}

/// The search of `now` for what an edit of `base` brought near, with `grant` units, stopped before its payment
/// `stop`, and what it paid.
fn search(now: &Brep, base: &Brep, grant: usize, stop: usize) -> (Result<usize, End>, Bill) {
    let mut bill = Bill::default();
    let pay = |n: usize| {
        if bill.payments == stop {
            return Err(End::Stopped);
        }
        if n > grant - bill.units {
            return Err(End::Short);
        }
        bill.units += n;
        bill.payments += 1;
        bill.largest = bill.largest.max(n);
        Ok(())
    };
    let found = scx_check::pairs_since_by(now, base, pay, |_, _| true);
    (found.map(|p| p.len()), bill)
}

const ALL: usize = usize::MAX;

/// Whether the region of any face of `b` has been read.
fn read(b: &Brep) -> bool {
    b.faces().any(|f| f.uv_box_is_read())
}

/// Short grants and stops all along the search of `make`'s bodies, built anew for each, end it there.
fn is_cut_anywhere(make: &dyn Fn() -> [Brep; 2]) -> Bill {
    let [now, base] = make();
    let (found, whole) = search(&now, &base, ALL, ALL);
    assert_eq!(found, Ok(0));
    // the same sum again, with all that is kept now filled, and with no unit to spare
    let (again, bill) = search(&now, &base, whole.units, ALL);
    assert_eq!((again, bill.units), (found, whole.units));
    for part in 0..8 {
        let [now, base] = make();
        let grant = whole.units * part / 8;
        let (found, bill) = search(&now, &base, grant, ALL);
        assert_eq!(found, Err(End::Short), "{grant} of {whole:?}");
        assert!(bill.units <= grant);
        let [now, base] = make();
        let stop = whole.payments * part / 8;
        let (found, bill) = search(&now, &base, ALL, stop);
        assert_eq!(found, Err(End::Stopped), "{stop} of {whole:?}");
        assert_eq!(bill.payments, stop);
    }
    whole
}

/// Two dense bodies alike to the bit: all their numbers are read to tell so, 70,000 a body, and paid for.
#[test]
fn a_compare_of_dense_copies_is_paid_for() {
    let alike = |n| is_cut_anywhere(&|| [sheets(n, [0.; 2], 0), sheets(n, [0.; 2], 0)]);
    let (few, many) = (alike(2), alike(MANY));
    // the knots and the poles of both, 8 numbers a unit
    let numbers = 2 * (MANY - 2) * (1 + 2 * 3);
    assert!(many.units - few.units >= numbers / 8, "{few:?} {many:?}");
    assert!(many.largest <= 1024, "{many:?}");
    // no face differs, so no box is asked for
    let [now, base] = [0, 1].map(|_| sheets(MANY, [0.; 2], 0));
    assert_eq!(search(&now, &base, ALL, ALL).1, many);
    assert!(!read(&now) && !read(&base));
}

/// The last number of a dense net differs: the whole of it is paid for before that shows, and the boxes after it.
/// Neither is begun without a grant for it.
#[test]
fn a_late_difference_is_paid_for_up_to_it() {
    let make = || [sheets(MANY, [UP, 0.], 0), sheets(MANY, [0.; 2], 0)];
    let whole = is_cut_anywhere(&make);
    let [now, base] = make();
    let mut compare = 0;
    let since = now.changed_since_by(&base, |n| {
        compare += n;
        Ok::<_, ()>(())
    });
    let since = since.unwrap().unwrap();
    assert_eq!(since, now.changed_since(&base).unwrap());
    assert_eq!(since.faces.len(), 1);
    assert!(compare >= 2 * MANY * 7 / 8, "{compare}");
    // the net's box reads every pole of it
    assert!(whole.units >= compare + 2 * MANY, "{compare} {whole:?}");
    let (found, _) = search(&now, &base, compare, ALL);
    assert_eq!((found, read(&now)), (Err(End::Short), false));
}

/// Ids given to nothing are stepped over one by one, in every table of both bodies, and paid for.
#[test]
fn freed_slots_are_paid_for() {
    const FREED: u32 = 5000;
    let with = |freed| is_cut_anywhere(&|| [sheets(2, [0.; 2], freed), sheets(2, [0.; 2], freed)]);
    let (none, some) = (with(0), with(FREED));
    // faces, edges, what lies round each edge, vertices and shells
    assert_eq!(some.units - none.units, 5 * FREED as usize);
    // a search that reads the boxes steps over the faces, edges and vertices again
    let moved =
        |freed| is_cut_anywhere(&|| [sheets(2, [0., UP], freed), sheets(2, [0.; 2], freed)]);
    let (none, some) = (moved(0), moved(FREED));
    assert_eq!(some.units - none.units, 8 * FREED as usize);
}

/// One small face moved beside a dense one that did not: its search needs the boxes of both, and a first building
/// of them is paid for, the same as when they were built before.
#[test]
fn a_cold_search_pays_for_the_boxes() {
    let of = |n| is_cut_anywhere(&|| [sheets(n, [0., UP], 0), sheets(n, [0.; 2], 0)]);
    let (few, many) = (of(2), of(MANY));
    let compare = 2 * (MANY - 2) * 7 / 8;
    let boxes = 3 * (MANY - 2);
    assert!(
        many.units - few.units >= compare + boxes,
        "{few:?} {many:?}"
    );
    // the dense net's box is one read, and the largest
    assert!((boxes..boxes + 100).contains(&many.largest), "{many:?}");
}
