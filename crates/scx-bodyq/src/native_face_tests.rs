// Written for solidcorex. Apache-2.0.
//! `native_face::prepare` against single-face sheets whose trims and tiles are closed forms,
//! and the pin's preflight checks (#26471's ops tests).
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use std::collections::BTreeMap;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellId,
    ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_forms::FormsError;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::{MAX_CONTROLS, prepare, tensor_work};

const FWD: Sense = Sense::Forward;
const REV: Sense = Sense::Reversed;

fn budget(work: u64) -> Budget {
    Budget::new(work)
}

fn p(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

/// A one-face sheet being written.
struct Sheet {
    draft: Draft,
    outside: ShellId,
    points: BTreeMap<VertexId, Point3>,
}

impl Sheet {
    fn new() -> Self {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        Self {
            draft,
            outside,
            points: BTreeMap::new(),
        }
    }

    fn vertex(&mut self, a: [f64; 3]) -> VertexId {
        let v = self.draft.add_vertex(VertexRecord::new(p(a))).unwrap();
        self.points.insert(v, p(a));
        v
    }

    /// The straight edge from `a` to `b` over `[0, 1]`.
    fn line(&mut self, a: VertexId, b: VertexId) -> EdgeId {
        let (pa, pb) = (self.points[&a], self.points[&b]);
        let line = Line::new(pa, pb - pa).unwrap();
        self.draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
                [a, b],
            ))
            .unwrap()
    }

    fn face(mut self, surface: Surface, loops: &[Vec<(EdgeId, Sense)>]) -> (Brep, FaceId) {
        let doc = Document::default();
        let loops = self.draft.exact_loops(&surface, loops, &doc).unwrap();
        let id = self
            .draft
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                loops,
            ))
            .unwrap();
        (self.draft.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
    }
}

/// The plane of `frame` over `[x0, x1] x [y0, y1]`, anticlockwise; with `reversed`, its second
/// side is stored from its end to its start and used against itself.
fn rectangle(frame: Frame, x: [f64; 2], y: [f64; 2], reversed: bool) -> (Brep, FaceId) {
    let at = |a: f64, b: f64| {
        let q = frame.origin() + *frame.x() * a + *frame.y() * b;
        [q.x, q.y, q.z]
    };
    let mut s = Sheet::new();
    let v = [
        s.vertex(at(x[0], y[0])),
        s.vertex(at(x[1], y[0])),
        s.vertex(at(x[1], y[1])),
        s.vertex(at(x[0], y[1])),
    ];
    let e0 = s.line(v[0], v[1]);
    let e1 = if reversed {
        s.line(v[2], v[1])
    } else {
        s.line(v[1], v[2])
    };
    let e2 = s.line(v[2], v[3]);
    let e3 = s.line(v[3], v[0]);
    let sense = if reversed { REV } else { FWD };
    s.face(
        Surface::Plane(Plane::new(frame)),
        &[vec![(e0, FWD), (e1, sense), (e2, FWD), (e3, FWD)]],
    )
}

fn world() -> Frame {
    Frame::new(p([0.0; 3]), Vec3::Z, Vec3::X).unwrap()
}

/// The uv ends of each trim, from its nominal homogeneous controls.
fn ends(trims: &[Vec<[f64; 4]>]) -> Vec<[[f64; 2]; 2]> {
    trims
        .iter()
        .map(|t| {
            let (a, b) = (t[0], t[t.len() - 1]);
            [[a[0] / a[3], a[1] / a[3]], [b[0] / b[3], b[1] / b[3]]]
        })
        .collect()
}

#[test]
fn a_plane_rectangle_keeps_its_four_sides_and_one_tile() {
    let (body, id) = rectangle(world(), [0.0, 2.0], [0.0, 1.0], false);
    let face = prepare(&body, id, &mut budget(10_000)).unwrap();
    assert_eq!(face.native_face, id.index());
    // Exact corners meet without a connector.
    assert!(face.joins().is_empty());
    assert_eq!(
        ends(face.trims()),
        vec![
            [[0.0, 0.0], [2.0, 0.0]],
            [[2.0, 0.0], [2.0, 1.0]],
            [[2.0, 1.0], [0.0, 1.0]],
            [[0.0, 1.0], [0.0, 0.0]],
        ]
    );
    assert!((0..4).all(|i| face.trim_bounds(i).is_none()));
    let [tile] = face.tiles() else {
        panic!("one plane tile")
    };
    // The tile covers the face's rectangle.
    assert!(tile.uv[0][0] <= 0.0 && tile.uv[0][1] >= 2.0);
    assert!(tile.uv[1][0] <= 0.0 && tile.uv[1][1] >= 1.0);
}

#[test]
fn a_reversed_use_runs_its_pcurve_backwards() {
    let (forward, a) = rectangle(world(), [0.0, 2.0], [0.0, 1.0], false);
    let (reversed, b) = rectangle(world(), [0.0, 2.0], [0.0, 1.0], true);
    let one = prepare(&forward, a, &mut budget(10_000)).unwrap();
    let two = prepare(&reversed, b, &mut budget(10_000)).unwrap();
    assert_eq!(ends(one.trims()), ends(two.trims()));
}

#[test]
fn rounded_line_ends_are_enclosed_and_joined_within_the_vertex_tolerance() {
    // A turned frame: the corners' uv come from rounded line ends, so each side keeps an
    // enclosure and every corner whose ends differ gets a connector inside its band.
    let frame = Frame::new(
        p([0.1, 0.2, 0.3]),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(3.0, -1.0, 0.1),
    )
    .unwrap();
    let (body, id) = rectangle(frame, [0.1, 2.3], [0.7, 1.9], false);
    let face = prepare(&body, id, &mut budget(1_000_000)).unwrap();
    assert_eq!(face.trims().len(), 4 + face.joins().len());
    assert!(!face.joins().is_empty());
    assert!((0..4).any(|i| face.trim_bounds(i).is_some()));
    for (i, trim) in face.trims().iter().enumerate().take(4) {
        let Some(bounds) = face.trim_bounds(i) else {
            continue;
        };
        for (h, b) in trim.iter().zip(bounds) {
            assert!(h.iter().zip(b).all(|(x, r)| r.lo <= *x && *x <= r.hi));
        }
    }
    let tolerance = body.resolution().zone().mm();
    for band in face.joins() {
        for [lo, hi] in band.world {
            assert!(hi - lo <= 8.0 * tolerance);
        }
    }
}

#[test]
fn a_face_outside_the_body_and_a_spent_budget_refuse() {
    let (body, id) = rectangle(world(), [0.0, 2.0], [0.0, 1.0], false);
    let outside = FaceId::from_raw(id.raw() + 7);
    assert!(matches!(
        prepare(&body, outside, &mut budget(10_000)),
        Err(FormsError::Invalid { .. })
    ));
    assert!(matches!(
        prepare(&body, id, &mut budget(3)),
        Err(FormsError::Exhausted(_))
    ));
}

#[test]
fn raw_surface_size_is_checked_before_conversion() {
    // The pin's `raw_source_size_and_work_are_checked_before_homogeneous_conversion`, surface
    // half: a net past the size limit refuses on its shape alone.
    let count = MAX_CONTROLS - 1;
    let mut knots = vec![0.0, 0.0];
    knots.extend((1..count - 1).map(|k| k as f64));
    knots.extend([count as f64 - 1.0; 2]);
    let u = KnotVector::new(1, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points: Vec<[f64; 3]> = (0..count)
        .flat_map(|k| [[k as f64, 0.0, 0.0], [k as f64, 1.0, 0.0]])
        .collect();
    let big = NurbsSurface::new(u, v, Net::new(count, 2, points).unwrap(), None).unwrap();
    let refusal = |why| FormsError::Invalid { op: super::OP, why };
    assert_eq!(
        tensor_work(&big).unwrap_err(),
        refusal("raw Form tensor exceeds its borrowed-size budget")
    );
    // Knots inside the limit, a net past it.
    let half = MAX_CONTROLS / 2 + 1;
    let mut knots = vec![0.0, 0.0];
    knots.extend((1..half - 1).map(|k| k as f64));
    knots.extend([half as f64 - 1.0; 2]);
    let u = KnotVector::new(1, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points: Vec<[f64; 3]> = (0..half)
        .flat_map(|k| [[k as f64, 0.0, 0.0], [k as f64, 1.0, 0.0]])
        .collect();
    let wide = NurbsSurface::new(u, v, Net::new(half, 2, points).unwrap(), None).unwrap();
    assert_eq!(
        tensor_work(&wide).unwrap_err(),
        refusal("raw Form tensor has an invalid or excessive coefficient shape")
    );
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let small = NurbsSurface::new(u, v, Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap(), None).unwrap();
    // Four controls of four coordinates and eight knots.
    assert_eq!(tensor_work(&small).unwrap(), 24);
}
