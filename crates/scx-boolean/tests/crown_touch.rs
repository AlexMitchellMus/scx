// Written for solidcorex. Apache-2.0.
//! A crown whose peak touches a paddle's flat top (the pin's
//! `solidcore-ops/tests/boolean.rs` `a_crown_whose_peak_touches_a_paddles_flat_top_intersects_it`,
//! solidcore#25966). The paddle is the side profile (y, z) (0, 0), (0, 6.58), (1.6, 6.58),
//! (3.2, 2) with its three upper corners rounded 0.4, 0.4 and 0.6, extruded over
//! x -2.23..2.23. The crown is a front profile (x, z) a little wider than the paddle up to
//! z = 4.69, then a chain of six 3-point arcs symmetric about x = 0 peaking at
//! (0, 6.58 + lift), extruded over y -0.5..4.5. At lift 0 the peak arc's cylinder touches the
//! top plane along x = 0 and each top round at one point of its seam with the top, where
//! their intersection crosses as an X: a node with parallel normals.
//!
//! The pin split its traced curve at the node and turned each piece's end onto its own branch
//! (`singular_splits::leave_along_branch`, `branch_lines`, `null_lines` and helpers): a piece
//! that kept the trace's one tangent there hooked onto the branches' bisector and the Boolean
//! joined two edges across the vertex. scx traces each branch from the proved node along its
//! own null direction (`general::march::null_directions`, `March::node_vert`), so nothing is
//! turned; this test holds that answer.
//!
//! The common is one valid solid of `V = int w(z) 2 min(2.23, c(z)) dz`, `w` the paddle
//! profile's width and `c` the crown's half width at height `z`, both closed form, by
//! tanh-sinh quadrature between their kinks: 59.311912123921 touching and 59.313981075716
//! lifted 2 microns (the pin's figures; steps 1/32 and 1/64 agree to 1e-13).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use crate::api_cases::tanh_sinh;

/// The paddle's top.
const TOP: f64 = 6.58;
/// The paddle's half width along x, where the crown's arcs start.
const PW: f64 = 2.23;
/// The crown's right half, from its start on the paddle's side to the last point before
/// the peak.
const HALF: [[f64; 2]; 5] = [
    [PW, 4.69],
    [1.81, 5.52],
    [1.8, 5.88],
    [1.39, 6.24],
    [0.78, 6.48],
];

/// The circle through three points of a sketch: its centre and radius, and whether the turn
/// `a, b, c` is counter-clockwise.
fn circle([ax, ay]: [f64; 2], [bx, by]: [f64; 2], [cx, cy]: [f64; 2]) -> ([f64; 2], f64, bool) {
    let d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
    let (a2, b2, c2) = (ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy);
    let ux = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / d;
    let uy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / d;
    ([ux, uy], (ax - ux).hypot(ay - uy), d > 0.0)
}

fn p2([x, y]: [f64; 2]) -> Point2 {
    Point2::new(x, y)
}

/// The sketch arc from `a` through `m` to `c`.
fn arc3(a: [f64; 2], m: [f64; 2], c: [f64; 2]) -> Segment {
    let (centre, _, ccw) = circle(a, m, c);
    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
    Segment::arc(p2(centre), p2(a), p2(c), sense)
}

/// The corner `q` between the sides from `p` and to `r`, rounded with radius `rad`: the
/// round's centre and its tangent points on the sides from `p` and to `r`.
fn round_corner(p: [f64; 2], q: [f64; 2], r: [f64; 2], rad: f64) -> [[f64; 2]; 3] {
    let unit = |a: [f64; 2]| {
        let l = (a[0] - q[0]).hypot(a[1] - q[1]);
        [(a[0] - q[0]) / l, (a[1] - q[1]) / l]
    };
    let (u, v) = (unit(p), unit(r));
    let half = 0.5 * (u[0] * v[0] + u[1] * v[1]).acos();
    let t = rad / half.tan();
    let b = [u[0] + v[0], u[1] + v[1]];
    let lb = b[0].hypot(b[1]);
    let dc = rad / half.sin();
    [
        [q[0] + b[0] / lb * dc, q[1] + b[1] / lb * dc],
        [q[0] + u[0] * t, q[1] + u[1] * t],
        [q[0] + v[0] * t, q[1] + v[1] * t],
    ]
}

fn body(segs: Vec<Segment>, frame: &Frame, span: (f64, f64), doc: Document) -> Brep {
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span.0), Length::from_mm(span.1));
    extrude(&region, frame, span, &doc).unwrap().body
}

/// The paddle: the side profile in the plane x = -2.23 (sketch x along y, sketch y along z),
/// extruded 4.46 along +x.
fn paddle(doc: Document) -> Brep {
    let corners = [[0.0, 0.0], [3.2, 2.0], [1.6, TOP], [0.0, TOP]];
    let mut segs = Vec::new();
    let mut from = corners[0];
    for (i, rad) in [(1, 0.6), (2, 0.4), (3, 0.4)] {
        let [c, a, b] = round_corner(corners[i - 1], corners[i], corners[(i + 1) % 4], rad);
        segs.push(Segment::line(p2(from), p2(a)));
        // the round's middle, on its bisector
        let (mx, my) = (corners[i][0] - c[0], corners[i][1] - c[1]);
        let l = mx.hypot(my);
        segs.push(arc3(a, [c[0] + mx / l * rad, c[1] + my / l * rad], b));
        from = b;
    }
    segs.push(Segment::line(p2(from), p2(corners[0])));
    let frame = Frame::new(Point3::new(-PW, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    body(segs, &frame, (0.0, 2.0 * PW), doc)
}

/// The crown peaking at `TOP + lift`: the front profile in the plane y = -0.5 (sketch x along
/// x, sketch y along z), extruded 5 along +y.
fn crown(lift: f64, doc: Document) -> Brep {
    let w = 2.24;
    let mir = |p: [f64; 2]| [-p[0], p[1]];
    let pk = [0.0, TOP + lift];
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a), p2(b));
    let segs = vec![
        line([-w, -1.0], [w, -1.0]),
        line([w, -1.0], [w, 4.69]),
        line([w, 4.69], HALF[0]),
        arc3(HALF[0], HALF[1], HALF[2]),
        arc3(HALF[2], HALF[3], HALF[4]),
        arc3(HALF[4], pk, mir(HALF[4])),
        arc3(mir(HALF[4]), mir(HALF[3]), mir(HALF[2])),
        arc3(mir(HALF[2]), mir(HALF[1]), mir(HALF[0])),
        line(mir(HALF[0]), [-w, 4.69]),
        line([-w, 4.69], [-w, -1.0]),
    ];
    // z along -y, so the sketch's y is +z; the span runs back along +y
    let frame = Frame::new(Point3::new(0.0, -0.5, 0.0), -Vec3::Y, Vec3::X).unwrap();
    body(segs, &frame, (-5.0, 0.0), doc)
}

/// The common's volume in closed form (the module doc).
fn expected(lift: f64) -> f64 {
    let arcs = [
        circle(HALF[0], HALF[1], HALF[2]),
        circle(HALF[2], HALF[3], HALF[4]),
        circle(HALF[4], [0.0, TOP + lift], [-HALF[4][0], HALF[4][1]]),
    ];
    // the crown's half width at z: each arc's point of that height nearer the sketch's
    // previous point (the arcs are graphs over z between their ends)
    let crown_x = |z: f64| -> f64 {
        if z <= HALF[0][1] {
            return PW;
        }
        let ends = [HALF[0][1], HALF[2][1], HALF[4][1], TOP + lift];
        for (i, &([cx, cz], r, _)) in arcs.iter().enumerate() {
            if z <= ends[i + 1] {
                let s = (r * r - (z - cz) * (z - cz)).max(0.0).sqrt();
                let near = HALF[2 * i][0];
                let (a, b) = (cx + s, cx - s);
                return if (a - near).abs() < (b - near).abs() {
                    a
                } else {
                    b
                };
            }
        }
        0.0
    };
    let [f1, f2, f3] = [
        round_corner([0.0, 0.0], [0.0, TOP], [1.6, TOP], 0.4),
        round_corner([0.0, TOP], [1.6, TOP], [3.2, 2.0], 0.4),
        round_corner([1.6, TOP], [3.2, 2.0], [0.0, 0.0], 0.6),
    ];
    let arc_y = |c: [f64; 2], r: f64, z: f64, sign: f64| {
        c[0] + sign * (r * r - (z - c[1]) * (z - c[1])).max(0.0).sqrt()
    };
    let left = |z: f64| {
        if z <= f1[0][1] {
            0.0
        } else {
            arc_y(f1[0], 0.4, z, -1.0)
        }
    };
    let right = |z: f64| {
        if z >= f2[2][1] {
            arc_y(f2[0], 0.4, z, 1.0)
        } else if z >= f3[1][1] {
            1.6 + 1.6 * (TOP - z) / (TOP - 2.0)
        } else if z >= f3[2][1] {
            arc_y(f3[0], 0.6, z, 1.0)
        } else {
            1.6 * z
        }
    };
    let f = |z: f64| (right(z) - left(z)) * 2.0 * crown_x(z).min(PW);
    let mut breaks = [
        0.0, f3[2][1], f3[1][1], f2[2][1], f1[0][1], HALF[0][1], HALF[2][1], HALF[4][1], TOP,
    ];
    breaks.sort_by(f64::total_cmp);
    let v = |h: f64| -> f64 {
        breaks
            .windows(2)
            .map(|w| tanh_sinh(&f, w[0], w[1], h))
            .sum()
    };
    let (coarse, fine) = (v(1.0 / 32.0), v(1.0 / 64.0));
    assert!((coarse - fine).abs() <= 1e-13 * fine, "{coarse} {fine}");
    fine
}

/// The closed form gives the pin's figures (the module doc).
#[test]
fn the_crowned_paddle_s_closed_form_is_the_pins() {
    assert!((expected(0.0) - 59.311_912_123_921).abs() <= 1e-11);
    assert!((expected(0.002) - 59.313_981_075_716).abs() <= 1e-11);
}

/// The common of the paddle and the crown, touching (`lift` 0) and lifted 2 microns: one
/// valid solid of the closed-form volume to 1e-9 (the pin's bar).
#[test]
fn a_crown_whose_peak_touches_a_paddles_flat_top_intersects_it() {
    let mut failures = Vec::new();
    for lift in [0.0, 0.002] {
        let want = expected(lift);
        let doc = Document::default();
        let (a, b) = (paddle(doc), crown(lift, doc));
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let c = match boolean(&a, &b, BooleanOp::Intersect, &mut cx) {
            Ok(done) => done.body,
            Err(e) => {
                failures.push(format!("lift {lift}: {e:?}"));
                continue;
            }
        };
        if let Err(e) = scx_check::contract(&c, &mut cx, Contacts::Refused) {
            failures.push(format!("lift {lift}: contract {e:?}"));
        }
        let solids = c.regions().filter(|r| r.is_solid()).count();
        if solids != 1 {
            failures.push(format!("lift {lift}: {solids} solids"));
        }
        let v = scx_mass::volume(
            &c,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        if (v - want).abs() > 1e-9 * want {
            failures.push(format!("lift {lift}: V {v}, closed form {want}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
