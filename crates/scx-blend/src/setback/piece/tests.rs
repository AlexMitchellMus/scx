// Written for solidcorex. Apache-2.0.
//! The pin's `piece.rs` tests, and the plane of a curved face's net.

use scx_curve::{Circle, Line};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};

use super::*;

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

/// The plane z = 0 as its own parameter plane.
fn plane() -> Chart {
    let face = Quadric::Plane {
        o: Vec3::new(0.0, 0.0, 0.0),
        n: Vec3::new(0.0, 0.0, 1.0),
    };
    Chart::new(&face, p(0.0, 0.0), p(1.0, 0.0)).unwrap()
}

/// The straight sides through `corners` in order, closed.
fn polygon(corners: &[[f64; 2]], close: bool) -> CornerPiece {
    let mut piece = CornerPiece::new(plane());
    let n = corners.len();
    for i in 0..if close { n } else { n - 1 } {
        let (a, b) = (corners[i], corners[(i + 1) % n]);
        let line = Line::new(p(a[0], a[1]), p(b[0], b[1]) - p(a[0], a[1])).unwrap();
        assert!(piece.push_curve(&Curve::Line(line), unit(), false, 0.0, false));
    }
    piece
}

fn square() -> CornerPiece {
    polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], true)
}

/// A circle about `(cx, cy)` of radius `r` as another edge.
fn circle(cx: f64, cy: f64, r: f64) -> OtherEdge {
    let frame = Frame::new(
        p(cx, cy),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    OtherEdge {
        curve: Curve::Circle(c),
        over: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
        gap: 1e-7,
        points: vec![p(cx + r, cy)],
    }
}

/// The straight edge from `a` to `b`.
fn segment(a: Point3, b: Point3) -> OtherEdge {
    OtherEdge {
        curve: Curve::Line(Line::new(a, b - a).unwrap()),
        over: unit(),
        gap: 1e-7,
        points: vec![a],
    }
}

#[test]
fn a_loop_inside_is_blocked_outside_clear_and_across_undecided() {
    let stop = Stop::new();
    let piece = square();
    let decide = |o: OtherEdge| piece.decide(&[o], &stop).unwrap();
    assert_eq!(decide(circle(0.5, 0.5, 0.1)), Holds::Blocked);
    assert_eq!(decide(circle(1.5, 0.5, 0.1)), Holds::Clear);
    // just inside and just outside, by a hundredth of the radius
    assert_eq!(decide(circle(0.5, 0.899, 0.1)), Holds::Blocked);
    assert_eq!(decide(circle(0.5, 1.101, 0.1)), Holds::Clear);
    // across the boundary: not clear of it
    assert_eq!(decide(circle(0.5, 1.0, 0.1)), Holds::Undecided);
    // within the gap of it, outside: not shown clear
    assert_eq!(decide(circle(0.5, 1.1 + 5e-8, 0.1)), Holds::Undecided);
}

#[test]
fn a_reversed_boundary_still_holds_its_loop_and_a_nan_side_is_not_taken() {
    let stop = Stop::new();
    let mut piece = CornerPiece::new(plane());
    let corners = [[0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]];
    for i in 0..4 {
        let (a, b) = (corners[(i + 1) % 4], corners[i]);
        let line = Line::new(p(a[0], a[1]), p(b[0], b[1]) - p(a[0], a[1])).unwrap();
        // each side run backward: the square clockwise
        assert!(piece.push_curve(&Curve::Line(line), unit(), true, 0.0, false));
    }
    assert_eq!(
        piece.decide(&[circle(0.5, 0.5, 0.1)], &stop).unwrap(),
        Holds::Blocked
    );
    let mut bad = CornerPiece::new(plane());
    assert!(!bad.push_net(vec![[0.0, 0.0, 0.0, 1.0], [f64::NAN, 0.0, 0.0, 1.0]], 0.0));
    assert_eq!(
        bad.decide(&[circle(0.5, 0.5, 0.1)], &stop).unwrap(),
        Holds::Undecided
    );
}

/// A side can end off the next side's start (the pin's blended edge of a large tolerance);
/// an edge crossing through that gap clears every side but the closing piece, and lies
/// partly inside: not decided.
#[test]
fn an_edge_through_a_gap_between_sides_is_undecided() {
    let stop = Stop::new();
    let mut piece = CornerPiece::new(plane());
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1e-4], [1.0, 1.0], [0.0, 1.0]];
    // the sides run (0,0)-(1,0), then (1,1e-4)-(1,1) (the gap at (1,0) left open), ...
    for (a, b) in [(0, 1), (2, 3), (3, 4), (4, 0)] {
        let (a, b) = (corners[a], corners[b]);
        assert!(piece.push_net(vec![[a[0], a[1], 0.0, 1.0], [b[0], b[1], 0.0, 1.0]], 0.0));
    }
    let through = segment(p(0.99, 5e-5), p(1.01, 5e-5));
    assert_eq!(piece.decide(&[through], &stop).unwrap(), Holds::Undecided);
    // well inside, clear of the gap: still blocked
    let inside = segment(p(0.4, 0.5), p(0.6, 0.5));
    assert_eq!(piece.decide(&[inside], &stop).unwrap(), Holds::Blocked);
}

/// A circle's NURBS form cut at its knots is a chain of conic pieces on the circle.
#[test]
fn a_circle_cut_at_its_knots_runs_on_it() {
    let edge = circle(0.0, 0.0, 2.0);
    let over = Extent1d::new(0.3, 4.0).unwrap();
    let form = edge.curve.nurbs_form(over).unwrap();
    let pieces = bezier_pieces(&form.curve).unwrap();
    assert!(pieces.len() >= 3);
    let first = euclid3(&pieces[0][0]);
    let last = euclid3(pieces.last().unwrap().last().unwrap());
    assert!((first - edge.curve.point(0.3)).length() < 1e-12);
    assert!((last - edge.curve.point(4.0)).length() < 1e-12);
    for piece in &pieces {
        assert_eq!(piece.len(), 3);
        let mid = [0, 1, 2].map(|i| 0.25 * piece[0][i] + 0.5 * piece[1][i] + 0.25 * piece[2][i]);
        let w = 0.25 * piece[0][3] + 0.5 * piece[1][3] + 0.25 * piece[2][3];
        let x = Point3::new(mid[0] / w, mid[1] / w, mid[2] / w);
        assert!(((x - Point3::ORIGIN).length() - 2.0).abs() < 1e-12);
    }
}

#[test]
fn a_section_of_a_cylinder_is_on_it() {
    let cyl = Quadric::Round {
        o: Vec3::new(0.0, 0.0, 0.0),
        z: Vec3::new(0.0, 0.0, 1.0),
        r: 10.0,
        k: 0.0,
        sign: 1.0,
    };
    // a plane tilted to the axis through two points of the cylinder
    let e = Point3::new(10.0, 0.0, 0.0);
    let t = 0.4f64;
    let n = Vec3::new(0.3, -0.2, 1.0).normalized().unwrap().as_vec();
    let x = Vec3::new(10.0 * fmath::cos(t), 10.0 * fmath::sin(t), 0.0);
    let s = Point3::new(x.x, x.y, -(n.x * (x.x - e.x) + n.y * (x.y - e.y)) / n.z);
    let (net, _) = section_trace(&cyl, n, e, s, 1e-6).unwrap();
    assert_eq!(net.len(), 3);
    for i in 0..=16 {
        let u = f64::from(i) / 16.0;
        let b = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u];
        let mut h = [0.0; 4];
        for (c, &bi) in net.iter().zip(&b) {
            for (hc, cc) in h.iter_mut().zip(c) {
                *hc += bi * cc;
            }
        }
        let q = Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        assert!((fmath::hypot(q.x, q.y) - 10.0).abs() < 1e-12, "{i}");
        assert!((q - e).dot(n).abs() < 1e-12, "{i}");
    }
}

/// On a cylinder, a cone and a sphere, a point's plane point is its net's, and a conic on the
/// face (a section trace) maps to a plane curve through its points' plane points.
#[test]
fn the_plane_of_a_net_is_the_plane_of_its_points() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let o = Vec3::new(0.0, 0.0, 0.0);
    let faces = [
        Quadric::Round {
            o,
            z,
            r: 10.0,
            k: 0.0,
            sign: 1.0,
        },
        Quadric::Round {
            o,
            z,
            r: 10.0,
            k: 0.5,
            sign: 1.0,
        },
        Quadric::Sphere {
            o,
            r: 10.0,
            sign: 1.0,
        },
    ];
    for (f, form) in faces.iter().enumerate() {
        let on = |a: f64, h: f64| -> Point3 {
            match *form {
                Quadric::Sphere { .. } => Point3::new(
                    10.0 * fmath::cos(h) * fmath::cos(a),
                    10.0 * fmath::cos(h) * fmath::sin(a),
                    10.0 * fmath::sin(h),
                ),
                Quadric::Round { r, k, .. } => {
                    let rho = r + k * h;
                    Point3::new(rho * fmath::cos(a), rho * fmath::sin(a), h)
                }
                Quadric::Plane { .. } => unreachable!(),
            }
        };
        let (e, s, c) = (on(-0.3, 0.1), on(0.4, 0.3), on(0.1, -0.4));
        let chart = Chart::new(form, e, s).unwrap();
        // the plane through three points of the face
        let n = (s - e).cross(c - e);
        let (net, _) = section_trace(form, n, e, s, 1e-6).unwrap();
        let plane = chart.net(&net).unwrap();
        let degree = plane.len() - 1;
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let bern = |pts: &[[f64; 4]]| {
                let d = pts.len() - 1;
                let mut h = [0.0; 4];
                for (j, c) in pts.iter().enumerate() {
                    let b = scx_nurbs::bezier::bernstein(d, j, u).unwrap();
                    for (hc, cc) in h.iter_mut().zip(c) {
                        *hc += b * cc;
                    }
                }
                Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
            };
            let x = bern(&net);
            let mut h = [0.0; 3];
            for (j, c) in plane.iter().enumerate() {
                let b = scx_nurbs::bezier::bernstein(degree, j, u).unwrap();
                for (hc, cc) in h.iter_mut().zip(c) {
                    *hc += b * cc;
                }
            }
            let got = [h[0] / h[2], h[1] / h[2]];
            let want = chart.point(x).unwrap();
            assert!(
                (got[0] - want[0]).abs() < 1e-12 && (got[1] - want[1]).abs() < 1e-12,
                "face {f} at {u}: {got:?} {want:?}"
            );
        }
    }
}
