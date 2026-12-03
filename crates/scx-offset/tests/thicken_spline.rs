// Written for solidcorex. Apache-2.0.
//! `thicken` of a sheet on a B-spline, its rim on iso lines of the face (research 88 rows
//! `PF655`, `PF509`): the walls planar or ruled, the volumes against closed forms and the
//! Steiner integral of the sheet itself.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{Cut, imprint_curves};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn thick(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let class = scx_check::check(
        b,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Import,
    )
    .unwrap()
    .class;
    assert_eq!(class, Class::Solid);
}

fn close(what: &str, got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol, "{what}: {got} vs {want}");
}

fn faces(b: &Brep) -> [usize; 2] {
    let planes = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count();
    [planes, b.faces().len() - planes]
}

/// The sheet of a net of `rows` by 2 points, degree `p` by 1, on one Bézier piece.
fn sheet_of(p: usize, rows: &[[[f64; 3]; 2]], weights: Option<Vec<f64>>) -> Brep {
    let n = rows.len();
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let s = NurbsSurface::new(
        KnotVector::new(p, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, rows.iter().flatten().copied().collect()).unwrap(),
        weights.map(|w| Net::new(n, 2, w).unwrap()),
    )
    .unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// `z = x^2 / 8` over `|x| <= 4`, 10 long in y.
fn trough() -> Brep {
    let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
    sheet_of(2, &[row(-4.0, 2.0), row(0.0, -2.0), row(4.0, 2.0)], None)
}

/// The trough's solid on its side of the focus by `up` and on the other by `down`: the
/// parabola's arc length `L` and turn `theta = pi / 2` give `h (t L -+ t^2 theta / 2)`.
fn trough_volume(up: f64, down: f64) -> f64 {
    let l = 4.0 * 2f64.sqrt() + 4.0 * scx_num::fmath::ln(1.0 + 2f64.sqrt());
    10.0 * ((up + down) * l - (up * up - down * down) * PI / 4.0)
}

/// PF509: the parabolic trough thickened 1 towards its focus, away from it and both ways. Its
/// four rims lie in planes with the sheet's normals, so its walls are planes.
#[test]
fn a_parabolic_trough_thickens_to_its_closed_form() {
    let sheet = trough();
    let focus = Point3::new(0.0, 5.0, 0.5);
    let toward = Thicken::Toward {
        point: focus,
        thickness: mm(1.0),
    };
    let away = Thicken::Toward {
        point: Point3::new(0.0, 5.0, -0.5),
        thickness: mm(1.0),
    };
    // up is the natural normal, towards the focus
    let both = Thicken::Both {
        out: mm(0.5),
        inside: mm(0.75),
    };
    for (name, how, want) in [
        ("toward", toward, trough_volume(1.0, 0.0)),
        ("away", away, trough_volume(0.0, 1.0)),
        ("both", both, trough_volume(0.5, 0.75)),
    ] {
        let made = thick(&sheet, how).unwrap();
        sound(&made);
        assert_eq!(faces(&made), [4, 2], "{name}");
        // the net is within half the zone (5e-7) of the offset: that over the area at most
        close(name, vol(&made), want, 1e-6 * 110.0);
    }
    close(
        "the case's",
        trough_volume(1.0, 0.0),
        83.969_504_341_731,
        1e-12,
    );
}

/// A saddle between two skew lines: every rim is a line whose normals turn, so every wall is
/// ruled between the line and a spline.
#[test]
fn a_saddle_thickens_between_ruled_walls() {
    // S(u, v) = (10 u, 10 v, 4 (2u - 1)(2v - 1))
    let sheet = sheet_of(
        1,
        &[
            [[0.0, 0.0, 4.0], [0.0, 10.0, -4.0]],
            [[10.0, 0.0, -4.0], [10.0, 10.0, 4.0]],
        ],
        None,
    );
    // a surface of mean curvature H and Gauss curvature K: the odd term in h is of H, whose
    // integral is zero by symmetry; V = h A + h^3 / 3 (integral of K dA) over both sides.
    let (mut area, mut gauss) = (0.0, 0.0);
    let n = 400;
    for i in 0..n {
        for j in 0..n {
            let at = |k: i32| (f64::from(k) + 0.5) / f64::from(n);
            let (p, q) = (0.8 * (2.0 * at(j) - 1.0), 0.8 * (2.0 * at(i) - 1.0));
            let w = 1.0 + p * p + q * q;
            let cell = 100.0 / f64::from(n * n);
            area += w.sqrt() * cell;
            gauss -= 0.16 * 0.16 / (w * w.sqrt()) * cell;
        }
    }
    for how in [Thicken::Out(mm(2.0)), Thicken::In(mm(2.0))] {
        let made = thick(&sheet, how).unwrap();
        sound(&made);
        assert_eq!(faces(&made), [0, 6]);
        close("saddle", vol(&made), 2.0 * area + 8.0 / 3.0 * gauss, 5e-4);
    }
    let both = Thicken::Both {
        out: mm(1.0),
        inside: mm(1.0),
    };
    let made = thick(&sheet, both).unwrap();
    sound(&made);
    close("both", vol(&made), 2.0 * area + 2.0 / 3.0 * gauss, 5e-4);
}

fn changes(r: &Result<Brep, OffsetError>) -> bool {
    matches!(
        r,
        Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges { .. }
        ))
    )
}

/// The trough's least radius of curvature is 4, on the focus's side: it is built to just
/// short of that and refused past it, and built to any thickness on the other side.
#[test]
fn a_trough_thickens_up_to_its_radius() {
    let sheet = trough();
    let made = thick(&sheet, Thicken::Out(mm(3.9))).unwrap();
    close("3.9", vol(&made), trough_volume(3.9, 0.0), 1e-6 * 110.0);
    assert!(changes(&thick(&sheet, Thicken::Out(mm(4.1)))));
    let made = thick(&sheet, Thicken::In(mm(20.0))).unwrap();
    close("-20", vol(&made), trough_volume(0.0, 20.0), 1e-6 * 440.0);
}

/// A loop open by 2 between its ends, nowhere bent tighter than 4: its ends' inner normals
/// lean together at 60 to 91.4 and meet at a height of 91.4 / 60 = 1.52. Thickened inwards it
/// is built below that and refused above it, though nothing folds.
#[test]
fn an_open_loop_is_refused_where_its_ends_meet() {
    let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
    let sheet = sheet_of(
        3,
        &[
            row(-1.0, 0.0),
            row(-24.0, 20.0),
            row(24.0, 20.0),
            row(1.0, 0.0),
        ],
        None,
    );
    sound(&thick(&sheet, Thicken::In(mm(1.5))).unwrap());
    assert!(changes(&thick(&sheet, Thicken::In(mm(1.55)))));
    sound(&thick(&sheet, Thicken::Out(mm(3.0))).unwrap());
}

/// A twisted rational rim whose end weights differ has no wall ruled at even speed along its
/// up edges: refused by name, before an offset is fitted.
#[test]
fn a_twisted_rim_of_unequal_end_weights_is_refused() {
    let sheet = sheet_of(
        1,
        &[
            [[0.0, 0.0, 4.0], [0.0, 10.0, -4.0]],
            [[10.0, 0.0, -4.0], [10.0, 10.0, 4.0]],
        ],
        Some(vec![1.0, 2.0, 1.0, 2.0]),
    );
    assert!(matches!(
        thick(&sheet, Thicken::Out(mm(1.0))),
        Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
            SheetWhy::Wall { .. }
        )))
    ));
}

/// The sections of #23139's dome at y = 0, 66, 160 and 240: the 16 control points of a closed
/// uniform cubic spline each, round a superellipse (x across, z up). Points 4 and 12 lie on
/// x = 0 with their neighbours mirrored across it.
const DOME_SECTIONS: [(f64, [[f64; 2]; 16]); 4] = [
    (
        0.0,
        [
            [190.0, 0.0],
            [178.7738, 45.3765],
            [145.5368, 72.7684],
            [90.753, 89.3869],
            [0.0, 95.0],
            [-90.753, 89.3869],
            [-145.5368, 72.7684],
            [-178.7738, 45.3765],
            [-190.0, 0.0],
            [-178.7738, -35.8236],
            [-145.5368, -57.4487],
            [-90.753, -70.5686],
            [0.0, -75.0],
            [90.753, -70.5686],
            [145.5368, -57.4487],
            [178.7738, -35.8236],
        ],
    ),
    (
        66.0,
        [
            [200.0, 0.0],
            [188.1829, 47.7647],
            [153.1966, 76.5983],
            [95.5295, 94.0915],
            [0.0, 100.0],
            [-95.5295, 94.0915],
            [-153.1966, 76.5983],
            [-188.1829, 47.7647],
            [-200.0, 0.0],
            [-188.1829, -50.153],
            [-153.1966, -80.4282],
            [-95.5295, -98.796],
            [0.0, -105.0],
            [95.5295, -98.796],
            [153.1966, -80.4282],
            [188.1829, -50.153],
        ],
    ),
    (
        160.0,
        [
            [190.0, 0.0],
            [178.7738, 42.9883],
            [145.5368, 68.9385],
            [90.753, 84.6823],
            [0.0, 90.0],
            [-90.753, 84.6823],
            [-145.5368, 68.9385],
            [-178.7738, 42.9883],
            [-190.0, 0.0],
            [-178.7738, -47.7647],
            [-145.5368, -76.5983],
            [-90.753, -94.0915],
            [0.0, -100.0],
            [90.753, -94.0915],
            [145.5368, -76.5983],
            [178.7738, -47.7647],
        ],
    ),
    (
        240.0,
        [
            [150.0, 0.0],
            [141.1372, 33.4353],
            [114.8975, 53.6188],
            [71.6471, 65.864],
            [0.0, 70.0],
            [-71.6471, 65.864],
            [-114.8975, 53.6188],
            [-141.1372, 33.4353],
            [-150.0, 0.0],
            [-141.1372, -38.2118],
            [-114.8975, -61.2787],
            [-71.6471, -75.2732],
            [0.0, -80.0],
            [71.6471, -75.2732],
            [114.8975, -61.2787],
            [141.1372, -38.2118],
        ],
    ),
];

/// The control points 2 backwards of a closed uniform cubic spline as its 49 Bézier points
/// (16 pieces, every inner knot triple), the pin's `closed_spline_section`.
fn bezier_ring(cvs: &[[f64; 2]; 16], y: f64) -> Vec<Vec3> {
    let q = |j: usize| {
        let [x, z] = cvs[(18 - j % 16) % 16];
        Vec3::new(x, y, z)
    };
    let mut out = Vec::new();
    for j in 0..16 {
        let (before, here, after) = (q(j + 15), q(j), q(j + 1));
        out.push((before + here * 4.0 + after) * (1.0 / 6.0));
        out.push((here * 2.0 + after) * (1.0 / 3.0));
        out.push((here + after * 2.0) * (1.0 / 3.0));
    }
    out.push(out[0]);
    out
}

/// The cubic loft through [`DOME_SECTIONS`], section `y` at `v = y / 240`: closed in u, its
/// seam at x > 0, the plane x = 0 at the joints u = 6 and u = 14.
fn dome() -> NurbsSurface<3> {
    let rings = DOME_SECTIONS.map(|(y, cvs)| bezier_ring(&cvs, y));
    let basis = |v: f64| {
        let w = 1.0 - v;
        [w * w * w, 3.0 * v * w * w, 3.0 * v * v * w, v * v * v]
    };
    let (a, b) = (
        basis(DOME_SECTIONS[1].0 / 240.0),
        basis(DOME_SECTIONS[2].0 / 240.0),
    );
    let det = a[1] * b[2] - a[2] * b[1];
    let mut points = Vec::new();
    for ((&p, &q), (&r, &s)) in rings[0]
        .iter()
        .zip(&rings[1])
        .zip(rings[2].iter().zip(&rings[3]))
    {
        let (q, r) = (q - p * a[0] - s * a[3], r - p * b[0] - s * b[3]);
        let first = (q * b[2] - r * a[2]) * (1.0 / det);
        let second = (r * a[1] - q * b[1]) * (1.0 / det);
        points.extend([p, first, second, s].map(|x| [x.x, x.y, x.z]));
    }
    let mut knots = vec![0.0; 4];
    for i in 1..16 {
        knots.extend([f64::from(i); 3]);
    }
    knots.extend([16.0; 4]);
    NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(49, 4, points).unwrap(),
        None,
    )
    .unwrap()
}

/// The volume between `surface` and its offset by `t` along its normal, taken towards
/// `inside`: the integral of `t - t^2 H + t^3 K / 3` over it, `H` and `K` its mean and Gauss
/// curvatures, by three Gauss points each way on every one of `cells` in `u` and in `v`.
fn layer_truth(surface: &NurbsSurface<3>, t: f64, inside: Point3, cells: [u32; 2]) -> f64 {
    let s = Surface::Nurbs(Arc::new(surface.clone()));
    let x = 0.6_f64.sqrt();
    let rule = [(-x, 5.0 / 18.0), (0.0, 8.0 / 18.0), (x, 5.0 / 18.0)];
    let over = surface.domain();
    let (w, h) = (
        over.x_length() / f64::from(cells[0]),
        over.y_length() / f64::from(cells[1]),
    );
    let mut total = 0.0;
    for (i, j) in (0..cells[0]).flat_map(|i| (0..cells[1]).map(move |j| (i, j))) {
        for ((a, p), (b, q)) in rule.iter().flat_map(|x| rule.map(|y| (*x, y))) {
            let uv = Point2::new(
                over.min().x + w * (f64::from(i) + f64::midpoint(a, 1.0)),
                over.min().y + h * (f64::from(j) + f64::midpoint(b, 1.0)),
            );
            let jet = s.jet::<2>(uv, [Approach::Above; 2]);
            let d = |i, j| jet.get(i, j).unwrap();
            let (su, sv) = (d(1, 0), d(0, 1));
            let m = su.cross(sv);
            let n = m.normalized().unwrap().as_vec();
            let n = if n.dot(inside - s.point(uv)) > 0.0 {
                n
            } else {
                -n
            };
            let (l, k, g) = (d(2, 0).dot(n), d(1, 1).dot(n), d(0, 2).dot(n));
            let (e, f, o) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let w2 = m.dot(m);
            let mean = (e * g - 2.0 * f * k + o * l) / (2.0 * w2);
            let gauss = (l * g - k * k) / w2;
            let high = t - t * t * mean + t * t * t * gauss / 3.0;
            total += p * q * w * h * w2.sqrt() * high;
        }
    }
    total
}

/// #23139: the dome cut along x = 0 thickens 3.2 inwards as the uncut one does: the cuts run
/// along knot lines of the net, where its knots are triple and the surface smooth in fact, and
/// with the seam they leave three faces. Each thickens to its own four-sided piece, with no
/// wall between them.
#[test]
fn a_dome_cut_along_its_sections_joints_thickens_as_the_uncut_one() {
    let doc = Document::default();
    let surface = dome();
    let inwards = Thicken::Toward {
        point: Point3::new(0.0, 120.0, 0.0),
        thickness: mm(3.2),
    };
    let uncut = scx_make::nurbs_sheet(surface.clone(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let face = uncut.faces().next().unwrap().id();
    let joints = [6.0, 14.0].map(|u| {
        let c = surface.iso(ParamAxis::U, u).unwrap();
        Cut::whole(Curve::Nurbs(Arc::new(c)))
    });
    let cut = imprint_curves(&uncut, face, &joints, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!(cut.faces().len(), 3);
    let whole = thick(&uncut, inwards).unwrap();
    let pieces = thick(&cut, inwards).unwrap();
    assert_eq!([whole.faces().len(), pieces.faces().len()], [4, 12]);
    sound(&pieces);
    let truth = layer_truth(&surface, 3.2, Point3::new(0.0, 120.0, 0.0), [64, 16]);
    let coarse = layer_truth(&surface, 3.2, Point3::new(0.0, 120.0, 0.0), [32, 8]);
    close("the truth", coarse, truth, 1e-8 * truth);
    close("the dome", vol(&whole), truth, 1e-6 * truth);
    close("the cut dome", vol(&pieces), vol(&whole), 2e-8 * truth);
}
