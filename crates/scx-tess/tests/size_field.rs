// Written for solidcorex. Apache-2.0.
//! The size field ([`TessSpec::with_size_field`], the pin's `size_at`, row `PT5d`), held to
//! truth: an edge's segments are no longer than it asks, by the closed form of repeated
//! halving; on a box, a cylinder and a NURBS face every triangle side is no longer than it
//! asks at its middle; a field that asks less in a ball gives more triangles there and none
//! anywhere longer than asked, with the mesh still closed; a field that asks for nothing
//! changes nothing.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{MESH_MIN_ANGLE, Mesh, SizeField, TessSpec, sample_edge, tessellate};
use scx_testkit::bodies::made::{Span, cylinder, extrude};
use scx_testkit::mesh as oracle;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

/// A box `w` by `d` by `h` from the origin.
fn block(w: f64, d: f64, h: f64) -> Brep {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let pts = [q(0.0, 0.0), q(w, 0.0), q(w, d), q(0.0, d)];
    let doc = Document::default();
    let ring = (0..4)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % 4]))
        .collect();
    let r = Region::new(ring, vec![], doc.resolution()).unwrap();
    extrude(&r, &at(), Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn mesh_of(body: &Brep, s: &TessSpec) -> Mesh {
    tessellate(body, s, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn corners(m: &Mesh, t: &[u32; 3]) -> [Point3; 3] {
    t.map(|i| m.positions[i as usize])
}

/// Every side of every triangle, as its two ends.
fn sides(m: &Mesh) -> Vec<(Point3, Point3)> {
    m.triangles
        .iter()
        .flat_map(|t| {
            let c = corners(m, t);
            [(c[0], c[1]), (c[1], c[2]), (c[2], c[0])]
        })
        .collect()
}

fn len(a: Point3, b: Point3) -> f64 {
    (b - a).length()
}

fn middle(a: Point3, b: Point3) -> Point3 {
    a + (b - a) * 0.5
}

fn closed(m: &Mesh) {
    let o = oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let v = oracle::violations(&o, oracle::Limits::default());
    assert!(v.is_empty(), "{v:?}");
}

fn uniform(side: f64) -> SizeField {
    SizeField::new(move |_| Some(mm(side)))
}

/// A line of 20 mm asked for sides of at most 3 (or 2.5) is halved until it holds: 20 to 10,
/// 5 and 2.5, eight segments; at most 7 it is 10, then 5, four segments; at most 25 it is one.
#[test]
fn a_line_is_halved_until_it_is_no_longer_than_asked() {
    let body = block(20.0, 10.0, 5.0);
    let long = body
        .edges()
        .find(|e| {
            let [a, b] = e.ends();
            let (a, b) = (
                body.vertex(a).unwrap().point(),
                body.vertex(b).unwrap().point(),
            );
            (len(a, b) - 20.0).abs() < 1e-9
        })
        .unwrap();
    for (ask, segments) in [(3.0, 8), (2.5, 8), (7.0, 4), (25.0, 1)] {
        let s = spec(0.01).with_size_field(uniform(ask));
        let e = sample_edge(long, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(e.segments(), segments, "asked {ask}");
    }
    // Unasked, the line is one segment.
    let e = sample_edge(long, &spec(0.01), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(e.segments(), 1);
}

/// A field that asks nothing anywhere, or only where no face is, changes nothing.
#[test]
fn a_field_that_asks_nothing_changes_nothing() {
    let body = block(20.0, 10.0, 5.0);
    let plain = mesh_of(&body, &spec(0.01).with_edge_length(mm(2.0)).unwrap());
    let none = spec(0.01)
        .with_edge_length(mm(2.0))
        .unwrap()
        .with_size_field(SizeField::new(|_| None));
    assert_eq!(mesh_of(&body, &none), plain);
    let far = SizeField::new(|p| (p.x > 1e3).then_some(mm(1.0)));
    let s = spec(0.01)
        .with_edge_length(mm(2.0))
        .unwrap()
        .with_size_field(far);
    assert_eq!(mesh_of(&body, &s), plain);
}

/// A field that asks half the side inside a ball on the box's top face: the sides there are
/// no longer than asked, the face has more triangles there than without it, and the mesh is
/// closed (the pin's `a_size_function_gives_shorter_sides_where_it_asks`).
#[test]
fn a_size_function_gives_shorter_sides_where_it_asks() {
    ball(Some(MESH_MIN_ANGLE));
}

/// The same with no shaping: the box's faces then take inner points from the field alone.
#[test]
fn a_size_function_gives_shorter_sides_where_it_asks_unshaped() {
    ball(None);
}

fn ball(angle: Option<f64>) {
    let body = block(20.0, 10.0, 5.0);
    let centre = Point3::new(10.0, 5.0, 5.0);
    let near = move |p: Point3, r: f64| len(p, centre) < r;
    let field = SizeField::new(move |p| near(p, 3.0).then_some(mm(1.0)));
    let mut plain = spec(0.01).with_edge_length(mm(2.0)).unwrap();
    if let Some(a) = angle {
        plain = plain.with_min_angle(a).unwrap();
    }
    let sized = plain.clone().with_size_field(field);
    let (before, after) = (mesh_of(&body, &plain), mesh_of(&body, &sized));
    let inside = |m: &Mesh| {
        m.triangles
            .iter()
            .filter(|t| {
                let [a, b, c] = corners(m, t);
                near(a + ((b - a) + (c - a)) * (1.0 / 3.0), 2.5)
            })
            .count()
    };
    assert!(
        inside(&after) > inside(&before),
        "{} > {}",
        inside(&after),
        inside(&before)
    );
    for (a, b) in sides(&after) {
        if near(middle(a, b), 3.0) {
            assert!(
                len(a, b) <= 1.0 + 1e-9,
                "a side of {} at {:?}",
                len(a, b),
                middle(a, b)
            );
        }
    }
    closed(&after);
}

/// A uniform field on a cylinder (a curved face, rows of lattice points) bounds every
/// triangle side by what it asks; the rims' segments too; the mesh is closed.
#[test]
fn a_cylinder_holds_the_size_asked() {
    let doc = Document::default();
    let body = cylinder(&at(), mm(5.0), mm(20.0), &doc).unwrap().body;
    for ask in [4.0, 2.0] {
        let m = mesh_of(&body, &spec(0.05).with_size_field(uniform(ask)));
        for (a, b) in sides(&m) {
            assert!(
                len(a, b) <= ask * (1.0 + 1e-9),
                "asked {ask}: a side of {}",
                len(a, b)
            );
        }
        closed(&m);
        // Circumference 10 pi = 31.4: at least 31.4 / ask segments on a rim.
        let rim = m.edges.iter().map(|l| l.points.len() - 1).max().unwrap();
        assert!(rim as f64 >= 31.4 / ask, "{rim}");
    }
}

/// On a NURBS face (the bumped top of a block, as the shaping tests make it) too.
#[test]
fn a_nurbs_face_holds_the_size_asked() {
    let body = bumped_block();
    let base = mesh_of(&body, &spec(0.05));
    let longest = sides(&base)
        .iter()
        .map(|&(a, b)| len(a, b))
        .fold(0.0, f64::max);
    let ask = longest / 2.0;
    let m = mesh_of(&body, &spec(0.05).with_size_field(uniform(ask)));
    for (a, b) in sides(&m) {
        assert!(
            len(a, b) <= ask * (1.0 + 1e-9),
            "asked {ask}: a side of {}",
            len(a, b)
        );
    }
    assert!(m.triangles.len() > base.triangles.len());
    closed(&m);
}

fn bumped_block() -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    use scx_testkit::bodies::{Kind, generate};
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let id = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap()
        .id();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let flat = rec.surface.clone();
    let uv = found.face(id).unwrap().uv_box().unwrap();
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let (ku, kv) = (
        [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0],
        [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
    );
    let greville = |k: &[f64], lo: f64, hi: f64| -> Vec<f64> {
        (0..k.len() - 3)
            .map(|i| lo + (hi - lo) * (k[i + 1] + k[i + 2]) / 2.0)
            .collect()
    };
    let (cu, cv) = ([0.0, 1.0, 0.6, 0.0], [0.0, 1.0, 0.8, 0.0]);
    let xu = greville(&ku, uv.x_min(), uv.x_max());
    let xv = greville(&kv, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (0.4 * cu[i] * cv[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let knots_u = KnotVector::new(2, scale(&ku, uv.x_min(), uv.x_max())).unwrap();
    let knots_v = KnotVector::new(2, scale(&kv, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots_u, knots_v, net, None).unwrap(),
    ));
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}
