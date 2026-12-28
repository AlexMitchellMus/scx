// Written for solidcorex. Apache-2.0.
//! A pocket's floor rounded round its rounded corner (row `FC10-3`): the truth for the corner
//! patch of an opposite round larger (the pin's `make_variable_radius_fillet` with
//! `FilletLaw::bspline_elliptical`).
//!
//! A slab `[-10, 10]^2 x [-4, 8]` less the pocket `[0, 11]^2 x [0, 9]`. The pocket's vertical
//! corner edge is rounded `R`, and then its floor (the two floor edges and the foot of that
//! round, one tangent chain) is rounded `r < R`. Round the corner the floor round is the torus
//! about the vertical round's axis, major radius `R - r`, minor `r`: tangent to the floor, to
//! the vertical round at height `r` and to the two straight floor rounds where they meet it.
//! That is the elliptical law's radius `R - ab / sqrt(b^2 cos^2 t + a^2 sin^2 t)` at
//! `a = b = R - r`.
//!
//! The truth, the volume added, is `8 k R^2 + (10 - R) k (r0^2 + r1^2) + int_0^{pi/2} k rho^2
//! (R - c rho) dt`, with `k = 1 - pi/4`, `c = (10 - 3 pi) / (12 - 3 pi)` the spandrel's centroid
//! from its sides, and `rho` the law's radius (Pappus on each wedge round the axis).
//!
//! Rounded in one op (all three edges together), scx and the pin both build another corner of
//! six faces: 5% over at `R = 3, r = 1` (research 88, "fillet-corner port slice FC10-3").

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_bodyq::{Tangency, tangent_all_along};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self, Map};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn boxed(x0: f64, y0: f64, x1: f64, y1: f64, z0: f64, z1: f64) -> Brep {
    let q = Point2::new;
    let doc = Document::default();
    let outline = vec![
        Segment::line(q(x0, y0), q(x1, y0)),
        Segment::line(q(x1, y0), q(x1, y1)),
        Segment::line(q(x1, y1), q(x0, y1)),
        Segment::line(q(x0, y1), q(x0, y0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn body() -> Brep {
    let slab = boxed(-10.0, -10.0, 10.0, 10.0, -4.0, 8.0);
    let pocket = boxed(0.0, 0.0, 11.0, 11.0, 0.0, 9.0);
    with_cx(|cx| boolean(&slab, &pocket, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn edge_through(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .expect("edge")
        .id()
}

/// The volume the corner's rounds add, the vertical round `R`, the floor rounds `r0`, `r1`
/// joined by the elliptical law (row `FC10-3`).
fn added(rr: f64, r0: f64, r1: f64) -> f64 {
    use core::f64::consts::{FRAC_PI_2, PI};
    let k = 1.0 - PI / 4.0;
    let c = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let (a, b) = (rr - r0, rr - r1);
    let f = |t: f64| {
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let rho = rr - a * b / (b * b * ct * ct + a * a * st * st).sqrt();
        k * rho * rho * (rr - c * rho)
    };
    let n = 20_000;
    let step = FRAC_PI_2 / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(f64::from(i) * step)
        })
        .sum();
    8.0 * k * rr * rr + (10.0 - rr) * k * (r0 * r0 + r1 * r1) + sum * step / 3.0
}

#[test]
fn a_pocket_floor_rounded_round_its_rounded_corner_is_the_torus() {
    for (rr, r) in [(3.0, 1.0), (4.0, 1.0), (3.0, 2.0), (3.0, 0.5)] {
        let b = body();
        let corner = BlendAsk {
            edges: vec![edge_through(&b, Point3::new(0.0, 0.0, 4.0))],
            size: Size::Radius(mm(rr)),
            section: Section::Circle,
        };
        let one = with_cx(|cx| blend(&b, &[corner], cx)).unwrap().done.body;
        let floor: Vec<EdgeId> = one
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let m = curve.point(interval.mid());
                    m.z.abs() < 1e-9 && m.x > -1e-9 && m.y > -1e-9 && m.x < 9.99 && m.y < 9.99
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(floor.len(), 3, "R {rr}: the floor chain");
        let asks = [BlendAsk {
            edges: floor,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let out = with_cx(|cx| blend(&one, &asks, cx)).unwrap().done.body;
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "R {rr} r {r}: {report:?}");
        let (got, want) = (vol(&out) - vol(&b), added(rr, r, r));
        assert!(
            (got - want).abs() <= 1e-10 * want,
            "R {rr} r {r}: {got} vs {want}"
        );
    }
}

/// #798. Keep the difference in mm as the block grows. Pick all four arcs and all
/// four lines in one ask, using the same sampled operations as the report.
fn pocket_floor(k: f64, eps: f64, pose: Map) {
    pocket_floor_as(k, eps, pose, Proofs::Sample, false);
}

/// [`pocket_floor`] in either proof mode, the floor's edges picked as they are or `backwards`:
/// the arcs, last first, before the lines.
fn pocket_floor_as(k: f64, eps: f64, pose: Map, proofs: Proofs, backwards: bool) {
    use core::f64::consts::{PI, SQRT_2};

    let case = format!("k={k}, eps={eps}, {}", pose.name);
    let doc = Document::default();
    let settings = Settings::new().with_budget(1 << 30).with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let point = |x, y, z| pose.point(Point3::new(x * k, y * k, z * k));
    let block = |o, dims: [f64; 3]| {
        let frame = Frame::new(o, pose.vector(Vec3::Z), pose.vector(Vec3::X)).unwrap();
        made::block(&frame, dims.map(|d| mm(d * k)), &doc)
            .unwrap()
            .body
    };
    let slab = block(point(0.0, 0.0, 0.0), [80.0, 60.0, 30.0]);
    let pocket = block(point(15.0, 15.0, 12.0), [50.0, 30.0, 19.0]);
    let cut = boolean(&slab, &pocket, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let pick = |body, x, y, z| {
        let p = point(x, y, z);
        crate::sc::edge_at(body, [p.x, p.y, p.z])
    };
    let (r, corner) = (4.0 * k, 4.0 * k + eps);
    let corners = [(15.0, 15.0), (65.0, 15.0), (15.0, 45.0), (65.0, 45.0)];
    let uprights = BlendAsk {
        edges: corners.map(|(x, y)| pick(&cut, x, y, 21.0)).to_vec(),
        size: Size::Radius(mm(corner)),
        section: Section::Circle,
    };
    let walls = blend(&cut, &[uprights], &mut cx).unwrap().done.body;
    let mut edges = [(40.0, 15.0), (40.0, 45.0), (15.0, 30.0), (65.0, 30.0)]
        .map(|(x, y)| pick(&walls, x, y, 12.0))
        .to_vec();
    edges.extend(corners.map(|(x, y)| {
        let dx = if x < 40.0 { 0.4 } else { -0.4 };
        let dy = if y < 30.0 { 0.2 } else { -0.2 };
        pick(&walls, x + dx * corner / k, y + dy * corner / k, 12.0)
    }));
    if backwards {
        edges.reverse();
    }
    let floor = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let result = blend(&walls, &[floor], &mut cx);
    if eps > 0.0 && SQRT_2 * eps < 2.0 * doc.resolution().zone().mm() {
        let err = result.map(|_| ()).expect_err(&case);
        assert!(
            matches!(
                err,
                InsertError::Plan(PlanError::Trace {
                    cause: TraceError::RailBelowResolution { chord, resolution, .. },
                    ..
                }) if chord <= resolution && (chord - SQRT_2 * eps).abs() < 1e-9
            ),
            "{case}: {err}"
        );
        return;
    }
    let out = result.expect(&case).done.body;
    assert_eq!(out.faces().count(), 23, "{case}");
    crate::sc::sound(&case, &out);
    // At the lower right corner measure the input spine and both contacts, from
    // the middle in each direction. The floor contact can move less than two
    // zones on each half even though its whole chord is resolvable.
    let arc = |body: &Brep, radius: f64, z: f64| {
        let inset = (corner - radius / SQRT_2) / k;
        let mid = point(65.0 - inset, 15.0 + inset, z);
        let id = crate::sc::edge_at(body, [mid.x, mid.y, mid.z]);
        let edge = body.edge(id).unwrap();
        let tol = doc.resolution().approx().mm();
        let points = match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                let ts = [interval.min(), interval.mid(), interval.max()];
                Some(ts.map(|t| curve.point(t)))
            }
            EdgeShape::Collapsed => None,
        };
        let [a, m, b] = points.expect(&case);
        assert!(mid.distance(m) < tol, "{case}, radius {radius}");
        let chord = radius * (2.0 - SQRT_2).sqrt();
        for end in [a, b] {
            assert!((m.distance(end) - chord).abs() < tol, "{case}");
        }
        assert!((a.distance(b) - SQRT_2 * radius).abs() < tol, "{case}");
    };
    arc(&walls, corner, 12.0);
    arc(&out, corner, 16.0);
    if eps > 0.0 {
        arc(&out, eps, 12.0);
    }
    // The spandrel swept along four straights and four quarter turns. As in
    // added(), its centroid runs c*r in from the wall.
    let c = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let path = 160.0 * k - 8.0 * corner + 2.0 * PI * (corner - c * r);
    let want = vol(&walls) + (1.0 - PI / 4.0) * r * r * path;
    let got = vol(&out);
    assert!((got - want).abs() <= 1e-9 * want, "{case}: {got} vs {want}");
}

#[test]
fn a_resolvable_floor_rail_survives_a_change_of_scale() {
    for k in [1000.0, 1.0, 0.01] {
        for eps in [2e-5, 1e-4] {
            pocket_floor(k, eps, Map::IDENTITY);
        }
    }
}

#[test]
fn a_small_floor_rail_turns_with_the_pocket() {
    pocket_floor(1000.0, 2e-5, relations::turned());
}

#[test]
fn a_small_floor_rail_moves_with_the_turned_pocket() {
    pocket_floor(1000.0, 1e-4, relations::far());
}

#[test]
fn a_small_floor_rail_builds_when_proved_and_picked_backwards() {
    pocket_floor_as(1000.0, 2e-5, Map::IDENTITY, Proofs::Prove, false);
    pocket_floor_as(1000.0, 2e-5, Map::IDENTITY, Proofs::Sample, true);
}

#[test]
fn a_pole_and_a_short_floor_rail_are_distinct() {
    for eps in [0.0, 1e-6, 1e-5, 0.01] {
        pocket_floor(1000.0, eps, Map::IDENTITY);
    }
}

/// Rounded in one op, scx's corner of the three rounds is another patch than the torus (a
/// three-edge vertex blend's patch is not unique; the pin's is another again, research 88,
/// "fillet-corner port slice FC10-3"). It is a valid solid, and every edge inside the pocket
/// that bounds a curved face is tangent along its whole length.
#[test]
fn a_pocket_corner_rounded_in_one_op_is_a_solid_tangent_along_its_patch() {
    for (rr, r0, r1) in [(3.0, 1.0, 1.0), (3.0, 1.0, 2.0), (4.0, 1.0, 2.0)] {
        let b = body();
        let ask = |p: Point3, r: f64| BlendAsk {
            edges: vec![edge_through(&b, p)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let asks = [
            ask(Point3::new(0.0, 0.0, 4.0), rr),
            ask(Point3::new(5.0, 0.0, 0.0), r0),
            ask(Point3::new(0.0, 5.0, 0.0), r1),
        ];
        let out = with_cx(|cx| blend(&b, &asks, cx)).unwrap().done.body;
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "R {rr} r {r0} {r1}: {report:?}");
        let mut seen = 0;
        for e in out.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let m = curve.point(interval.mid());
            let curved = e.fins().any(|fin| {
                out.face(fin.face)
                    .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)))
            });
            // the rounds end square on the slab's sides and top, outside the pocket
            if !curved || m.x > 9.99 || m.y > 9.99 || m.z > 7.99 {
                continue;
            }
            seen += 1;
            let t = tangent_all_along(&out, e.id(), 1e-6, &mut Budget::unlimited(), &Stop::new());
            assert!(
                matches!(t, Ok(Tangency::Tangent { .. })),
                "R {rr} r {r0} {r1}: edge through {m:?}: {t:?}"
            );
        }
        assert!(
            seen >= 9,
            "R {rr} r {r0} {r1}: {seen} edges inside the pocket"
        );
    }
}
