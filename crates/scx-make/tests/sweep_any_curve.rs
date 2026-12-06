// Written for solidcorex. Apache-2.0.
//! The plain sweep (no law, mitred pieces) of a profile holding any curve (PF1045): an
//! ellipse arc, a cubic, a hyperbola arc or a Bézier. On a line piece its wall is the ruled
//! NURBS surface between its exact forms in the two sections (each a mitre or a station, both
//! affine images of the profile); on an arc piece the revolution of its form about the
//! piece's axis.
//!
//! Judged by closed forms: a line piece sweeps the profile's area times its length (a mitre
//! plane cuts the same volume off one arm as it adds to the other, for a profile whose
//! centroid is on the path), an arc piece the area times the centroid's distance from the
//! axis times the angle (Pappus). The area and centroid of each profile are integrated
//! independently of the kernel: Green's theorem on the curve's homogeneous Bézier form,
//! Simpson's rule on 4000 cells, far inside the tolerance for these smooth integrands.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::needless_pass_by_value
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceSide};
use scx_make::{MakeError, Path, PathFrame, Piece, Refusal, Shape, Wall, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn doc() -> Document {
    Document::default()
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// The frame at the origin along `+z`, its x axis `+x`.
fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

/// Line `[0, 0, 0] -> [0, 0, l1]`, a quarter turn of radius `rho` about `+y` (its axis the
/// profile's line `x = rho`), then `l2` along `+x`.
fn bent(l1: f64, rho: f64, l2: f64) -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, l1)),
        Piece::Arc {
            centre: p3(rho, 0.0, l1),
            axis: unit(0.0, 1.0, 0.0),
            start: p3(0.0, 0.0, l1),
            angle: FRAC_PI_2,
        },
        line(p3(rho, 0.0, l1 + rho), p3(rho + l2, 0.0, l1 + rho)),
    ]
}

/// An L: up `+z` by `a`, then along `+x` by `b`, mitred at the corner.
fn ell(a: f64, b: f64) -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, a)),
        line(p3(0.0, 0.0, a), p3(b, 0.0, a)),
    ]
}

fn run(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, pieces: &[Piece]) -> Result<Made, MakeError> {
    let region = Region::new(outer.clone(), holes, doc().resolution())
        .unwrap_or_else(|e| panic!("{e:?}: {outer:?}"));
    let path = Path::new(pieces, doc().resolution()).unwrap();
    sweep(
        &region,
        &plain(),
        &path,
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| Made {
        body: m.body,
        walls: m.faces.walls,
    })
}

#[derive(Debug)]
struct Made {
    body: Brep,
    walls: Vec<Vec<Vec<Wall>>>,
}

/// Every edge with two fins of opposite senses, every face's front outside, and the BR8
/// oracle silent.
fn assert_sound(b: &Brep) {
    for e in b.edges() {
        let f: Vec<_> = e.fins().collect();
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    for face in b.faces() {
        assert!(!face.shell(FaceSide::Front).region().is_solid());
        assert!(face.shell(FaceSide::Back).region().is_solid());
    }
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn assert_near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{what}: {got:e} vs {want:e}"
    );
}

/// A rational Bézier `(controls, weights)` at `t`: the point and its derivative, by the
/// homogeneous Bernstein sums.
fn bezier(c: &[Point2], w: &[f64], t: f64) -> (Point2, Vec2) {
    let n = c.len() - 1;
    let basis = |k: usize, m: usize, t: f64| -> f64 {
        // the degree-m Bernstein k at t, its binomial from degree m
        let mut b = 1.0;
        for j in 0..k {
            b = b * (m - j) as f64 / (j + 1) as f64;
        }
        b * scx_num::fmath::powi(t, k as i32) * scx_num::fmath::powi(1.0 - t, (m - k) as i32)
    };
    let (mut x, mut y, mut h) = (0.0, 0.0, 0.0);
    for k in 0..=n {
        let b = basis(k, n, t);
        x += b * w[k] * c[k].x;
        y += b * w[k] * c[k].y;
        h += b * w[k];
    }
    let (mut dx, mut dy, mut dh) = (0.0, 0.0, 0.0);
    for k in 0..n {
        let b = n as f64 * basis(k, n - 1, t);
        dx += b * (w[k + 1] * c[k + 1].x - w[k] * c[k].x);
        dy += b * (w[k + 1] * c[k + 1].y - w[k] * c[k].y);
        dh += b * (w[k + 1] - w[k]);
    }
    (
        q(x / h, y / h),
        Vec2::new((dx * h - x * dh) / (h * h), (dy * h - y * dh) / (h * h)),
    )
}

/// `[∮ x dy, ∮ x² dy / 2]` along a rational Bézier: its share of the enclosed area and of
/// the area's first moment in `x` (Green's theorem).
fn green(c: &[Point2], w: &[f64]) -> [f64; 2] {
    let f = |t: f64| {
        let (p, d) = bezier(c, w, t);
        [p.x * d.y, 0.5 * p.x * p.x * d.y]
    };
    let n = 4000;
    let h = 1.0 / f64::from(n);
    let mut s = [0.0, 0.0];
    for i in 0..n {
        let t = f64::from(i) * h;
        let (a, m, b) = (f(t), f(t + 0.5 * h), f(t + h));
        for k in 0..2 {
            s[k] += h / 6.0 * (a[k] + 4.0 * m[k] + b[k]);
        }
    }
    s
}

/// Each profile: a name, its outer loop, and its area and centroid `x` (a horizontal line
/// adds nothing to `∮ x dy`).
fn profiles() -> Vec<(&'static str, Vec<Segment>, f64, f64)> {
    let half = |a: Point2, b: Point2| {
        Segment::ellipse(
            q(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            0.75,
            [a, b],
            Sense::Forward,
        )
    };
    let ellipse = vec![
        half(q(2.0, 0.0), q(-2.0, 0.0)),
        half(q(-2.0, 0.0), q(2.0, 0.0)),
    ];
    let (a, b) = (q(2.0, -1.0), q(-2.0, -1.0));
    let cubic = [a, q(1.5, 3.0), q(-1.0, 2.5), b];
    let conic = [a, q(0.5, 3.0), b];
    let quintic = [a, q(1.5, 1.0), q(0.5, 2.5), q(-0.5, 2.5), q(-1.5, 1.0), b];
    let d = |c: &[Point2], w: &[f64]| {
        let [area, moment] = green(c, w);
        (area, moment / area)
    };
    let (ca, cx) = d(&cubic, &[1.0; 4]);
    let (ha, hx) = d(&conic, &[1.0, 2.0, 1.0]);
    let (ba, bx) = d(&quintic, &[1.0; 6]);
    vec![
        ("ellipse", ellipse, PI * 2.0 * 1.5, 0.0),
        (
            "cubic",
            vec![
                Segment::cubic(cubic[0], cubic[1], cubic[2], cubic[3]),
                Segment::line(b, a),
            ],
            ca,
            cx,
        ),
        (
            "hyperbola",
            vec![
                Segment::hyperbola(conic[0], conic[1], conic[2], 2.0).unwrap(),
                Segment::line(b, a),
            ],
            ha,
            hx,
        ),
        (
            "quintic",
            vec![Segment::bezier(&quintic).unwrap(), Segment::line(b, a)],
            ba,
            bx,
        ),
    ]
}

fn kind(b: &Brep, w: &Wall) -> &'static str {
    let Wall::Face(f) = *w else {
        return "none";
    };
    match b.face(f).unwrap().surface() {
        Surface::Plane(_) => "plane",
        Surface::Nurbs(_) => "nurbs",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

#[test]
fn any_curve_sweeps_a_bent_rod() {
    let (l1, rho, l2) = (10.0, 12.0, 6.0);
    for (what, outer, area, cx) in profiles() {
        let made = run(outer, Vec::new(), &bent(l1, rho, l2)).unwrap();
        assert_sound(&made.body);
        // the general curve is segment 0: ruled on the lines, a revolution on the arc
        let walls: Vec<_> = made
            .walls
            .iter()
            .map(|p| kind(&made.body, &p[0][0]))
            .collect();
        assert_eq!(walls, ["nurbs", "procedural", "nurbs"], "{what}");
        let want = area * (l1 + l2) + area * (rho - cx) * FRAC_PI_2;
        assert_near(volume(&made.body), want, what);
    }
}

#[test]
fn any_curve_sweeps_a_mitred_corner() {
    let (a, b) = (20.0, 15.0);
    for (what, outer, area, cx) in profiles() {
        let made = run(outer, Vec::new(), &ell(a, b)).unwrap();
        assert_sound(&made.body);
        // The mitre plane `z = a - x` ends the first arm and starts the second (whose
        // profile `x` runs along `-z`) at `x` along it: `A (a - cx) + A (b - cx)`.
        assert_eq!(made.walls.len(), 2);
        assert_near(volume(&made.body), area * (a + b - 2.0 * cx), what);
    }
}

#[test]
fn a_general_hole_lines_a_mitred_tube() {
    let square = |s: f64| {
        let c = [q(-s, -s), q(s, -s), q(s, s), q(-s, s)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let half = |a: Point2, b: Point2| {
        Segment::ellipse(
            q(0.0, 0.0),
            Vec2::new(2.0, 0.0),
            0.5,
            [a, b],
            Sense::Reversed,
        )
    };
    let hole = vec![
        half(q(2.0, 0.0), q(-2.0, 0.0)),
        half(q(-2.0, 0.0), q(2.0, 0.0)),
    ];
    let made = run(square(4.0), vec![hole], &ell(20.0, 15.0)).unwrap();
    assert_sound(&made.body);
    assert_near(volume(&made.body), (64.0 - PI * 2.0) * 35.0, "hole");
}

#[test]
fn a_general_curve_past_an_arcs_axis_is_a_tight_arc() {
    // The cubic bulges to `x = 2.25` between ends on `x = 0`: the arc's axis at `x = 1.5`
    // cuts it, where the loop's vertices alone would pass.
    let bulge = vec![
        Segment::cubic(q(0.0, -2.0), q(3.0, -1.0), q(3.0, 1.0), q(0.0, 2.0)),
        Segment::line(q(0.0, 2.0), q(0.0, -2.0)),
    ];
    let e = run(bulge.clone(), Vec::new(), &bent(5.0, 1.5, 5.0)).unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::TightArc { piece: 1, .. })),
        "{e:?}"
    );
    // off the axis by more than its reach, it builds
    assert!(run(bulge, Vec::new(), &bent(5.0, 2.5, 5.0)).is_ok());
}
