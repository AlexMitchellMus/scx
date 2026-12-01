// Written for solidcorex. Apache-2.0.
//! The Mixed corner's vertices (row `BL35m`, research 80 "`BL35m` as built"), against their
//! closed forms on the tangent peg.
//!
//! The peg: a bar `0 <= x <= 40`, `0 <= y <= 16`, `0 <= z <= 10` joined with a cylinder
//! `R = 8` about `(40, 8)`, 20 high; `V = (40, 0, 10)`, `T` the top `z = 10`, `F1` the front
//! `y = 0`, `F2` the cylinder, the seam the line `x = 40, y = 0`. For blends of size `d` on
//! the front edge and the concave arc the rails on `T` are `y = d` and the circle of radius
//! `8 + d`, so `X = V + (-sqrt(32 d), d, 0)`, `A = V + (-sqrt(d^2 + 16 d), 0, -d)`,
//! `B = V + (-sqrt(16 d - d^2), d, d)`, `P = V - (0, 0, d)`, `Q = V + (0, 0, d)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, MixedError, Plan, Size, mixed_edges, mixed_vertices, plan};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{PatchSide, coons};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tangent peg.
fn peg() -> Brep {
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        0.0,
        10.0,
    );
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 8.0), 8.0, Sense::Forward)],
        0.0,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&bar, &cyl, BooleanOp::Union, &mut cx).unwrap().body
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

fn plan_of(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Plan {
    let mut budget = Budget::new(100_000_000);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    plan(body, &[ask], mm(TOL), &mut budget, &Stop::new()).unwrap()
}

fn near(got: Point3, want: Point3, what: &str) {
    let d = (got - want).length();
    assert!(d <= 1e-9, "{what}: {got:?} is {d} from {want:?}");
}

#[test]
fn the_peg_s_mixed_corner_has_its_six_vertices_in_closed_form() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    let v = Point3::new(40.0, 0.0, 10.0);
    for (d, size, section) in [
        // (size d, the ask, its section)
        (
            2.0_f64,
            Size::Chamfer(Chamfer::Equal(mm(2.0))),
            Section::Chord,
        ),
        (2.0, Size::Radius(mm(2.0)), Section::Circle),
        (5.0, Size::Radius(mm(5.0)), Section::Circle),
        (7.0, Size::Radius(mm(7.0)), Section::Circle),
    ] {
        // either order of the asked edges names the same B1 and B2
        for edges in [vec![front, arc], vec![arc, front]] {
            let p = plan_of(&body, edges, size, section);
            let corner = p.corners().iter().find(|c| c.blended().len() == 2).unwrap();
            let m = mixed_vertices(&body, &p, corner.vertex(), mm(TOL)).unwrap();
            let what = format!("{section:?} {d}");
            assert_eq!(m.blends, [front, arc], "{what}");
            near(m.v, v, &what);
            near(
                m.x,
                v + scx_num::vector3d::Vec3::new(-(32.0 * d).sqrt(), d, 0.0),
                &format!("{what} X"),
            );
            near(
                m.a,
                v + scx_num::vector3d::Vec3::new(-(d * d + 16.0 * d).sqrt(), 0.0, -d),
                &format!("{what} A"),
            );
            near(
                m.b,
                v + scx_num::vector3d::Vec3::new(-(16.0 * d - d * d).sqrt(), d, d),
                &format!("{what} B"),
            );
            near(
                m.p,
                v + scx_num::vector3d::Vec3::new(0.0, 0.0, -d),
                &format!("{what} P"),
            );
            near(
                m.q,
                v + scx_num::vector3d::Vec3::new(0.0, 0.0, d),
                &format!("{what} Q"),
            );
        }
    }
}

#[test]
fn a_corner_that_is_not_mixed_is_refused_by_name() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let p = plan_of(&body, vec![front], Size::Radius(mm(2.0)), Section::Circle);
    let corner = p.corners().first().unwrap();
    let err = mixed_vertices(&body, &p, corner.vertex(), mm(TOL)).unwrap_err();
    assert!(matches!(err, MixedError::NotMixed { .. }), "{err:?}");
    assert_eq!(err.name(), "mixed_not_mixed");
    assert_eq!(err.kind(), ErrorKind::Unsupported);
}

/// The ends of `side`, in its interval's order.
fn ends(side: &PatchSide) -> [Point3; 2] {
    [
        side.curve.point(side.interval.min()),
        side.curve.point(side.interval.max()),
    ]
}

/// `side` runs between `a` and `b`, either way.
fn joins(side: &PatchSide, a: Point3, b: Point3, what: &str) {
    let [s, e] = ends(side);
    let d = ((s - a).length() + (e - b).length()).min((s - b).length() + (e - a).length());
    assert!(d <= 1e-9, "{what}: runs {s:?}..{e:?}, not {a:?}..{b:?}");
}

/// Every one of 33 stations on `side` within `1e-9` of zero under `f`.
fn holds(side: &PatchSide, f: impl Fn(Point3) -> f64, what: &str) {
    for k in 0..=32 {
        let t = side.interval.min() + side.interval.length() * f64::from(k) / 32.0;
        let p = side.curve.point(t);
        let g = f(p);
        assert!(g.abs() <= 1e-9, "{what}: {g} at {p:?}");
    }
}

#[test]
fn the_peg_s_chamfered_mixed_corner_has_its_seven_edges_on_their_surfaces() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    let d = 2.0_f64;
    let p = plan_of(
        &body,
        vec![front, arc],
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    );
    let corner = p.corners().iter().find(|c| c.blended().len() == 2).unwrap();
    let m = mixed_edges(&body, &p, corner.vertex(), mm(TOL)).unwrap();
    let c = m.corner;
    // the axis of the arc's circle, and the distance from it
    let r = |p: Point3| ((p.x - 40.0).powi(2) + (p.y - 8.0).powi(2)).sqrt();
    // X-A: B1 (the front chamfer, y - z = d - 10) cut by the cylinder R = 8 + d
    joins(&m.trims[0], c.x, c.a, "X-A");
    holds(&m.trims[0], |p| p.y - p.z - (d - 10.0), "X-A on B1");
    holds(&m.trims[0], |p| r(p) - (8.0 + d), "X-A on B2's prism");
    // X-B: B2 (the arc's cone, R = 18 + d - z) cut by the plane y = d
    joins(&m.trims[1], c.x, c.b, "X-B");
    holds(&m.trims[1], |p| r(p) - (18.0 + d - p.z), "X-B on B2");
    holds(&m.trims[1], |p| p.y - d, "X-B on B1's prism");
    // the walls' rail pieces and the seam's lines
    joins(&m.walls[0], c.a, c.p, "A-P");
    holds(
        &m.walls[0],
        |p| p.y.abs() + (p.z - (10.0 - d)).abs(),
        "A-P on F1",
    );
    joins(&m.walls[1], c.b, c.q, "B-Q");
    holds(
        &m.walls[1],
        |p| (r(p) - 8.0).abs() + (p.z - (10.0 + d)).abs(),
        "B-Q on F2",
    );
    joins(&m.seam[0], c.p, c.v, "P-V");
    joins(&m.seam[1], c.v, c.q, "V-Q");
    // X-V in T, leaving X along the trimlines' bisector seen in T and arriving along +x
    let xv = &m.inflection;
    joins(xv, c.x, c.v, "X-V");
    holds(xv, |p| p.z - 10.0, "X-V in T");
    let flat = |v: Vec3| {
        let w = Vec3::new(v.x, v.y, 0.0);
        w * (1.0 / w.length())
    };
    let from_x = |s: &PatchSide| from_x_end(s, c.x);
    let bisector = flat(flat(from_x(&m.trims[0])) + flat(from_x(&m.trims[1])));
    let leave = flat(from_x(xv));
    assert!(
        (leave - bisector).length() <= 1e-5,
        "{leave:?} vs {bisector:?}"
    );
    let into_v = flat(-from_x_end(xv, c.v));
    assert!(
        (into_v - Vec3::new(1.0, 0.0, 0.0)).length() <= 1e-5,
        "{into_v:?}"
    );
}

/// `side`'s direction leaving its end at `at`, by a short difference.
fn from_x_end(s: &PatchSide, at: Point3) -> Vec3 {
    let (lo, hi) = (s.interval.min(), s.interval.max());
    let h = 1e-7 * s.interval.length();
    if (s.curve.point(lo) - at).length() <= 1e-9 {
        s.curve.point(lo + h) - s.curve.point(lo)
    } else {
        s.curve.point(hi - h) - s.curve.point(hi)
    }
}

#[test]
fn the_chamfered_corner_s_faces_are_coons_patches_on_their_sides() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    let p = plan_of(
        &body,
        vec![front, arc],
        Size::Chamfer(Chamfer::Equal(mm(2.0))),
        Section::Chord,
    );
    let corner = p.corners().iter().find(|c| c.blended().len() == 2).unwrap();
    let m = mixed_edges(&body, &p, corner.vertex(), mm(TOL)).unwrap();
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    for (name, sides) in [("L", m.lower()), ("U", m.upper())] {
        let made = coons(&sides, &doc, &mut Budget::new(100_000_000), &Stop::new()).unwrap();
        for (k, b) in made.faces.sides.iter().enumerate() {
            match b {
                SpanBound::Bounded(x) => assert!(x.mm() <= zone, "{name} side {k}: {x:?}"),
                SpanBound::Unbounded => panic!("{name} side {k} unbounded"),
            }
        }
    }
}

#[test]
fn a_rounded_mixed_corner_s_edges_are_refused_by_name() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    let p = plan_of(
        &body,
        vec![front, arc],
        Size::Radius(mm(2.0)),
        Section::Circle,
    );
    let corner = p.corners().iter().find(|c| c.blended().len() == 2).unwrap();
    let err = mixed_edges(&body, &p, corner.vertex(), mm(TOL)).unwrap_err();
    assert!(matches!(err, MixedError::NotChamfer { .. }), "{err:?}");
    assert_eq!(err.name(), "mixed_not_chamfer");
}
