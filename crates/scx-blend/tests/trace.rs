// Written for solidcorex. Apache-2.0.
//! The trace against closed forms (row BL6's truth): a block edge's round has its rails at
//! the radius from the edge and ends them where the faces end; a cylinder rim's rails lie at
//! radius `R - r` on the cap and height `h - r` on the wall, for a wide rim and one only a
//! tenth of the radius wider than the ball; slanted end faces end the cap's rail before the
//! edge's vertex and flared ones past it; a narrow wedge and a tangent edge are named causes;
//! a chord on the rim is an exact cone and the ball's arc a torus.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{Chain, Run, Size, TraceEnd, TraceError, sides, trace};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{ExactRound, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?}");
    best.1.unwrap()
}

fn run_of(body: &Brep, e: EdgeId, r: f64, section: Section) -> Result<Run, TraceError> {
    let chain = Chain::new(body, &[e])?;
    let mut budget = Budget::new(1_000_000);
    let t = trace(
        body,
        &chain,
        &Size::Radius(mm(r)),
        section,
        mm(TOL),
        &mut budget,
        &Stop::new(),
    )?;
    assert_eq!(t.runs().len(), 1);
    Ok(t.runs()[0].clone())
}

/// Rail `j`'s point in space at `t`.
fn foot(run: &Run, j: usize, t: f64) -> Point3 {
    let s = &run.blend().supports()[j];
    let uv: Point2 = s.rail().point(t);
    s.surface().point(uv)
}

/// Samples each rail over its run, checking `truth(j, p)` (the distance from the true locus)
/// within the run's certified bound.
fn check_rails(run: &Run, truth: impl Fn(usize, Point3) -> f64) {
    let bound = run.bound();
    assert!(bound.is_finite() && bound <= 10.0 * TOL, "bound {bound}");
    for j in 0..2 {
        let [lo, hi] = run.rails()[j];
        assert!(lo < hi);
        for i in 0..=40 {
            let t = lo + (hi - lo) * f64::from(i) / 40.0;
            let d = truth(j, foot(run, j, t));
            assert!(
                d <= bound + 1e-9,
                "rail {j} at {t}: off by {d} (bound {bound})"
            );
        }
    }
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extrude(segs, h)
}

fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// Which rail is on which face of a block-like edge along x at `y = 0`, `z = h`: the wall
/// foot is at `y = 0, z = h - r`, the cap foot at `y = r, z = h`.
fn wall_or_cap(p: Point3, r: f64, h: f64) -> f64 {
    let wall = p.y.abs().max((p.z - (h - r)).abs());
    let cap = (p.y - r).abs().max((p.z - h).abs());
    wall.min(cap)
}

fn boundary(end: TraceEnd) -> [f64; 2] {
    match end {
        TraceEnd::Boundary { bracket } => bracket,
        other => panic!("expected a boundary end, got {other:?}"),
    }
}

#[test]
fn block_edge_rails_at_the_radius_and_end_where_the_faces_end() {
    let body = block();
    let e = edge_at(&body, Point3::new(5.0, 0.0, 10.0));
    let r = 1.0;
    let run = run_of(&body, e, r, Section::Circle).unwrap();
    check_rails(&run, |_, p| wall_or_cap(p, r, 10.0));
    // the line class takes one step each way (plus the cut at each exit)
    assert!(run.spans().len() <= 4, "{} spans", run.spans().len());
    for j in 0..2 {
        for (k, x_end) in [0.0, 10.0].into_iter().enumerate() {
            let b = boundary(run.ends()[j][k]);
            let x = foot(&run, j, run.rails()[j][k]).x;
            assert!(
                (x - x_end).abs() <= TOL + run.bound(),
                "rail {j} end {k}: x {x} ({b:?})"
            );
        }
    }
    assert!(matches!(run.exact(), Some(ExactRound::Cylinder(_))));
}

fn rim(radius: f64, h: f64, r: f64, section: Section) -> Run {
    let body = made::cylinder(&Frame::WORLD, mm(radius), mm(h), &Document::default())
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(-radius, 0.0, h));
    let run = run_of(&body, e, r, section).unwrap();
    check_rails(&run, |_, p| {
        let rho = fmath::hypot(p.x, p.y);
        let cap = (rho - (radius - r)).abs().max((p.z - h).abs());
        let wall = (rho - radius).abs().max((p.z - (h - r)).abs());
        cap.min(wall)
    });
    // every span's certified bound meets the tolerance: the step is capped by the last
    // span's bound, not only by the knot's fourth coefficient
    assert!(run.bound() <= TOL, "bound {}", run.bound());
    // a closed chain: each rail runs the whole circle and joins itself
    for j in 0..2 {
        for k in 0..2 {
            assert!(
                matches!(run.ends()[j][k], TraceEnd::Join { .. }),
                "{:?}",
                run.ends()
            );
        }
    }
    run
}

#[test]
fn cylinder_rim_rails_at_r_minus_r_and_h_minus_r() {
    let run = rim(5.0, 4.0, 1.0, Section::Circle);
    assert!(matches!(run.exact(), Some(ExactRound::Torus(_))));
}

#[test]
fn close_branches_on_a_rim_a_tenth_wider_than_the_ball() {
    rim(1.1, 4.0, 1.0, Section::Circle);
}

#[test]
fn chord_on_the_rim_is_an_exact_cone() {
    let run = rim(5.0, 4.0, 1.0, Section::Chord);
    assert!(
        matches!(run.exact(), Some(ExactRound::Cone(_))),
        "{:?}",
        run.exact()
    );
}

#[test]
fn a_ball_along_a_line_and_a_ball_or_a_chord_about_an_axis_are_closed_form() {
    // research 80 OF4f: the rails are the spine's rigid copies through the feet, nothing is
    // marched, and the bound is at rounding (`check_rails` holds the rails to it)
    let body = block();
    let e = edge_at(&body, Point3::new(5.0, 0.0, 10.0));
    let run = run_of(&body, e, 1.0, Section::Circle).unwrap();
    check_rails(&run, |_, p| wall_or_cap(p, 1.0, 10.0));
    assert!(run.closed_form() && run.spans().is_empty());
    assert!(run.bound() <= 1e-9, "bound {}", run.bound());
    let torus = rim(5.0, 4.0, 1.0, Section::Circle);
    assert!(torus.closed_form() && torus.bound() <= 1e-9);
    // a chord about the axis is a coaxial cone (row BL53): closed form too
    let cone = rim(5.0, 4.0, 1.0, Section::Chord);
    assert!(cone.closed_form() && cone.spans().is_empty() && cone.bound() <= 1e-9);
}

/// The top edge along `y = 0` of a prism of height `h` whose end walls lean: the cap's foot
/// at `y = r` meets the end wall at `x = lean r` from each vertex (inward for a positive
/// lean), the wall's foot at the vertex's `x`.
fn leaning(profile: &[[f64; 2]], lean: f64) {
    let (h, r) = (4.0, 1.0);
    let body = prism(profile, h);
    let e = edge_at(&body, Point3::new(5.0, 0.0, h));
    let run = run_of(&body, e, r, Section::Circle).unwrap();
    check_rails(&run, |_, p| wall_or_cap(p, r, h));
    for j in 0..2 {
        let cap = (foot(&run, j, run.rails()[j][0]).y - r).abs() < 1e-3;
        for (k, x_vertex) in [0.0, 10.0].into_iter().enumerate() {
            boundary(run.ends()[j][k]);
            let x = foot(&run, j, run.rails()[j][k]).x;
            let inward = if k == 0 { 1.0 } else { -1.0 };
            let want = if cap {
                x_vertex + inward * lean * r
            } else {
                x_vertex
            };
            assert!(
                (x - want).abs() <= TOL + run.bound(),
                "rail {j} end {k}: x {x}, want {want}"
            );
        }
    }
}

#[test]
fn slanted_end_faces_end_the_cap_rail_before_the_vertex() {
    leaning(&[[0.0, 0.0], [10.0, 0.0], [8.0, 4.0], [2.0, 4.0]], 0.5);
}

#[test]
fn flared_end_faces_end_the_cap_rail_past_the_vertex() {
    leaning(&[[0.0, 0.0], [10.0, 0.0], [12.0, 4.0], [-2.0, 4.0]], -0.5);
}

#[test]
fn a_narrow_wedge_is_a_named_cause() {
    // the edge at the origin between walls a thousandth of a radian apart: the ball's feet
    // would be a thousand radii out, past both faces
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 0.01]], 4.0);
    let e = edge_at(&body, Point3::new(0.0, 0.0, 2.0));
    let err = run_of(&body, e, 1.0, Section::Circle).unwrap_err();
    assert!(
        matches!(
            err,
            TraceError::StartsOutside { .. } | TraceError::KnifeEdge { .. }
        ),
        "{err:?}"
    );
}

#[test]
fn a_wedge_of_thirty_degrees_is_traced() {
    let (c, s) = (
        fmath::cos(30f64.to_radians()),
        fmath::sin(30f64.to_radians()),
    );
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0 * c, 10.0 * s]], 4.0);
    let e = edge_at(&body, Point3::new(0.0, 0.0, 2.0));
    let r = 0.5;
    let run = run_of(&body, e, r, Section::Circle).unwrap();
    // the feet lie r / tan(15 deg) from the edge on each wall
    let d = r / fmath::tan(15f64.to_radians());
    check_rails(&run, |_, p| (fmath::hypot(p.x, p.y) - d).abs());
    for j in 0..2 {
        for k in 0..2 {
            let z = foot(&run, j, run.rails()[j][k]).z;
            let want = if k == 0 { 0.0 } else { 4.0 };
            // the edge may run either way along z
            let near = (z - want).abs().min((z - (4.0 - want)).abs());
            assert!(near <= TOL + run.bound(), "rail {j} end {k}: z {z}");
            boundary(run.ends()[j][k]);
        }
    }
}

#[test]
fn a_tangent_edge_is_smooth() {
    // a wall along y = 0 running on into a quarter cylinder about (10, 5)
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let body = extrude(segs, 4.0);
    let e = edge_at(&body, Point3::new(10.0, 0.0, 2.0));
    let mut budget = Budget::new(10_000);
    let err = sides(&body, e, 1.0, &mut budget, &Stop::new()).unwrap_err();
    assert!(matches!(err, TraceError::Smooth { .. }), "{err:?}");
    let err = run_of(&body, e, 1.0, Section::Circle).unwrap_err();
    assert!(matches!(err, TraceError::Smooth { .. }), "{err:?}");
}

#[test]
fn a_block_edge_sides_are_decided_from_geometry() {
    let body = block();
    let e = edge_at(&body, Point3::new(5.0, 0.0, 10.0));
    let mut budget = Budget::new(10_000);
    let s = sides(&body, e, 1.0, &mut budget, &Stop::new()).unwrap();
    // a convex edge of a solid: the ball lies inside, behind both faces' outward fronts
    assert_eq!(s[0], s[1]);
}
