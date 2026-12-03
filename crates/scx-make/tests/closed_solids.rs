// Written for solidcorex. Apache-2.0.
//! `polyhedron`, `nurbs_solid` and `block_with_cavity` (task CO21), judged against closed forms
//! (a regular tetrahedron's volume and area, a NURBS ball's and spheroid's, a cube with a
//! spheroidal or cylindrical cavity), the closed-solid structure with the BR8 oracle, and the
//! refusals each names.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::many_single_char_names
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{
    CavityFault, MakeError, NurbsSolidFault, PolyhedronFault, Refusal, Wall, block,
    block_with_cavity, nurbs_solid, polyhedron,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn measure(b: &Brep) -> scx_mass::Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_mass(b: &Brep, want: [f64; 2], tol: f64, what: &str) {
    let m = measure(b);
    for (got, err, want, name) in [
        (m.volume, m.error.volume, want[0], "volume"),
        (m.area, m.error.area, want[1], "area"),
    ] {
        let allowed = tol * want.abs();
        assert!(
            (got - want).abs() <= allowed && err <= allowed,
            "{what}: {name} {got:e} (error {err:e}) vs {want:e}"
        );
    }
}

fn assert_valid(b: &Brep, what: &str) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{what}: {bad:?}");
}

fn refusal(r: Result<impl core::fmt::Debug, MakeError>, what: &str) -> Refusal {
    match r {
        Err(MakeError::Refused(r)) => r,
        other => panic!("{what}: wanted a refusal, got {other:?}"),
    }
}

// ---------------------------------------------------------------------------------------
// The polyhedron

fn p(a: [f64; 3]) -> Point3 {
    Point3::from(a)
}

/// The corners of the regular tetrahedron of the brep-bench offset case.
fn tetra() -> Vec<Point3> {
    [
        [3.0, 3.0, 3.0],
        [3.0, -3.0, -3.0],
        [-3.0, 3.0, -3.0],
        [-3.0, -3.0, 3.0],
    ]
    .map(p)
    .to_vec()
}

/// The rings with each turned, if it needs it, to run counter-clockwise seen from outside.
fn outward(corners: &[Point3], rings: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = corners.len() as f64;
    let mean = corners
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, &c| s + c.to_vec())
        / n;
    rings
        .iter()
        .map(|r| {
            let at = |i: usize| corners[i].to_vec() - mean;
            let mut twice = Vec3::new(0.0, 0.0, 0.0);
            for k in 0..r.len() {
                twice += at(r[k]).cross(at(r[(k + 1) % r.len()]));
            }
            let c = r.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, &i| s + at(i)) / r.len() as f64;
            if twice.dot(c) >= 0.0 {
                r.clone()
            } else {
                r.iter().rev().copied().collect()
            }
        })
        .collect()
}

fn tetra_rings() -> Vec<Vec<usize>> {
    outward(
        &tetra(),
        &[vec![0, 1, 2], vec![0, 1, 3], vec![0, 2, 3], vec![1, 2, 3]],
    )
}

#[test]
fn a_regular_tetrahedron_has_the_closed_form_volume_and_area() {
    // Edge `a = 6 sqrt 2`: volume `a^3 / (6 sqrt 2) = 72`, area `sqrt 3 a^2 = 72 sqrt 3`.
    let made = polyhedron(
        &tetra(),
        &tetra_rings(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_mass(
        &made.body,
        [72.0, 72.0 * 3.0_f64.sqrt()],
        1e-10,
        "tetrahedron",
    );
    assert_valid(&made.body, "tetrahedron");
    assert_eq!(made.faces.faces.len(), 4);
    assert_eq!(made.body.faces().len(), 4);
    assert_eq!(made.body.edges().len(), 6);
    assert_eq!(made.body.vertices().len(), 4);
}

#[test]
fn a_cube_given_as_a_polyhedron_is_the_block() {
    let (lo, hi) = (-1.5, 4.0);
    let corners: Vec<Point3> = (0..8)
        .map(|b| {
            let c = |bit: usize| if b >> bit & 1 == 1 { hi } else { lo };
            p([c(2), c(1), c(0)])
        })
        .collect();
    let rings = outward(
        &corners,
        &[
            vec![0, 1, 3, 2],
            vec![4, 5, 7, 6],
            vec![0, 1, 5, 4],
            vec![2, 3, 7, 6],
            vec![0, 2, 6, 4],
            vec![1, 3, 7, 5],
        ],
    );
    let made = polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let d = hi - lo;
    assert_mass(&made.body, [d * d * d, 6.0 * d * d], 1e-12, "cube");
    assert_valid(&made.body, "cube");
    // The same counts as the block's.
    let frame = Frame::new(
        p([lo, lo, lo]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let blk = block(
        &frame,
        [mm(d); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(made.body.faces().len(), blk.body.faces().len());
    assert_eq!(made.body.edges().len(), blk.body.edges().len());
    assert_eq!(made.body.vertices().len(), blk.body.vertices().len());
}

#[test]
fn an_l_prism_with_a_concave_face_and_a_far_origin() {
    // The L outline of the offset cases (area 20*5 + 5*10 = 150) over height 8, placed far
    // from the origin: faces that are hexagons, one concave.
    let (ox, oy, oz) = (1.0e4, -2.5e4, 700.0);
    let outline = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 5.0],
        [5.0, 5.0],
        [5.0, 15.0],
        [0.0, 15.0],
    ];
    let mut corners = Vec::new();
    for z in [0.0, 8.0] {
        for q in outline {
            corners.push(p([ox + q[0], oy + q[1], oz + z]));
        }
    }
    // The outline runs counter-clockwise seen from above: the top ring as it is, the
    // bottom reversed, and each side from an outline corner to the next, then up. (The mean
    // corner of an L is outside it, so `outward`'s test would turn the wrong faces.)
    let mut rings = vec![vec![5, 4, 3, 2, 1, 0], vec![6, 7, 8, 9, 10, 11]];
    for i in 0..6 {
        let j = (i + 1) % 6;
        rings.push(vec![i, j, 6 + j, 6 + i]);
    }
    let made = polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    // The outline's edges: 20, 5, 15, 10, 5, 15 = 70 long.
    let want = [150.0 * 8.0, 2.0 * 150.0 + 70.0 * 8.0];
    let m = measure(&made.body);
    // About a far origin the integrals' digits are fewer: a part in a billion.
    for (got, want) in [(m.volume, want[0]), (m.area, want[1])] {
        assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    }
    assert_valid(&made.body, "L prism");
}

#[test]
fn polyhedra_that_are_not_closed_outward_solids_are_refused_by_name() {
    let doc = Document::default();
    let c = tetra();
    let r = tetra_rings();
    let fault = |res| match refusal(res, "polyhedron") {
        Refusal::Polyhedron(f) => f,
        other => panic!("{other:?}"),
    };
    // Too few faces for a solid.
    assert!(matches!(
        fault(polyhedron(&c, &r[..3], &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Faces { count: 3 }
    ));
    // Open: a pyramid without its base.
    let pyramid = [
        p([0.0, 0.0, 0.0]),
        p([4.0, 0.0, 0.0]),
        p([4.0, 4.0, 0.0]),
        p([0.0, 4.0, 0.0]),
        p([2.0, 2.0, 3.0]),
    ]
    .to_vec();
    let sides = outward(
        &pyramid,
        &[vec![0, 1, 4], vec![1, 2, 4], vec![2, 3, 4], vec![3, 0, 4]],
    );
    assert!(matches!(
        fault(polyhedron(&pyramid, &sides, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Open { .. }
    ));
    // Inside out: every ring reversed.
    let inside: Vec<Vec<usize>> = r
        .iter()
        .map(|x| x.iter().rev().copied().collect())
        .collect();
    match fault(polyhedron(&c, &inside, &mut PlainCx::new().cx(&doc))) {
        PolyhedronFault::Inward { volume } => assert!((volume + 72.0).abs() < 1e-9, "{volume}"),
        other => panic!("{other:?}"),
    }
    // One ring reversed: two faces run an edge the same way.
    let mut one = r.clone();
    one[1].reverse();
    assert!(matches!(
        fault(polyhedron(&c, &one, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::EdgeTwice { .. }
    ));
    // A corner past the end, a corner twice, a short ring.
    let mut bad = r.clone();
    bad[0] = vec![0, 1, 9];
    assert!(matches!(
        fault(polyhedron(&c, &bad, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Index { face: 0, corner: 9 }
    ));
    bad[0] = vec![0, 1, 1];
    assert!(matches!(
        fault(polyhedron(&c, &bad, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Ring { face: 0 }
    ));
    bad[0] = vec![0, 1];
    assert!(matches!(
        fault(polyhedron(&c, &bad, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Ring { face: 0 }
    ));
    // Too few corners; coincident corners; an unused corner; a corner not finite.
    assert!(matches!(
        fault(polyhedron(&c[..3], &r, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Corners { count: 3 }
    ));
    let mut twin = c.clone();
    twin[3] = twin[0];
    assert!(matches!(
        fault(polyhedron(&twin, &r, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Coincident { a: 0, b: 3 }
    ));
    let mut extra = c.clone();
    extra.push(p([9.0, 9.0, 9.0]));
    assert!(matches!(
        fault(polyhedron(&extra, &r, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::Unused { corner: 4 }
    ));
    let mut nan = c.clone();
    nan[2] = p([f64::NAN, 0.0, 0.0]);
    assert!(matches!(
        fault(polyhedron(&nan, &r, &mut PlainCx::new().cx(&doc))),
        PolyhedronFault::NotFinite { corner: 2 }
    ));
}

#[test]
fn a_bent_face_and_two_solids_are_refused() {
    let doc = Document::default();
    // A pyramid on a square base whose apex is over the base, but whose base corner is lifted:
    // the base is no longer flat.
    let corners = [
        p([0.0, 0.0, 0.0]),
        p([4.0, 0.0, 0.0]),
        p([4.0, 4.0, 0.5]),
        p([0.0, 4.0, 0.0]),
        p([2.0, 2.0, 3.0]),
    ]
    .to_vec();
    let rings = outward(
        &corners,
        &[
            vec![0, 1, 2, 3],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ],
    );
    match refusal(
        polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc)),
        "bent",
    ) {
        Refusal::Polyhedron(PolyhedronFault::NotPlanar { off, .. }) => {
            assert!(off > 0.05 && off < 0.5, "{off}");
        }
        other => panic!("{other:?}"),
    }
    // A line of three corners as a face.
    let line = [
        p([0.0, 0.0, 0.0]),
        p([1.0, 0.0, 0.0]),
        p([2.0, 0.0, 0.0]),
        p([0.0, 1.0, 1.0]),
    ]
    .to_vec();
    let rings = vec![vec![0, 1, 2], vec![0, 2, 1], vec![0, 1, 3], vec![1, 0, 3]];
    assert!(matches!(
        refusal(
            polyhedron(&line, &rings, &mut PlainCx::new().cx(&doc)),
            "line"
        ),
        Refusal::Polyhedron(PolyhedronFault::Degenerate { .. } | PolyhedronFault::EdgeTwice { .. })
    ));
    // Two tetrahedra apart.
    let mut both = tetra();
    both.extend(tetra().into_iter().map(|q| q + Vec3::new(20.0, 0.0, 0.0)));
    let mut rings = tetra_rings();
    rings.extend(
        tetra_rings()
            .into_iter()
            .map(|r| r.into_iter().map(|i| i + 4).collect()),
    );
    assert!(matches!(
        refusal(
            polyhedron(&both, &rings, &mut PlainCx::new().cx(&doc)),
            "two"
        ),
        Refusal::Polyhedron(PolyhedronFault::Disconnected)
    ));
}

// ---------------------------------------------------------------------------------------
// The closed NURBS solid

/// The standard biquadratic NURBS ball of the brep-bench `geometry/nurbs-sphere`: a 9 x 5
/// net whose first and last rows (in `v`) are poles, scaled by `(sx, sx, sz)` and moved by
/// `at`. Affine images of an exact rational surface are exact.
fn nurbs_ball(r: f64, sz: f64, at: [f64; 3]) -> NurbsSurface<3> {
    let h = FRAC_1_SQRT_2;
    let circle = [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], h),
        ([-1.0, 0.0], 1.0),
        ([-1.0, -1.0], h),
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
    ];
    let meridian = [
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (c, w) in circle {
        for (m, v) in meridian {
            points.push([
                at[0] + r * m[0] * c[0],
                at[1] + r * m[0] * c[1],
                at[2] + r * sz * m[1],
            ]);
            weights.push(w * v);
        }
    }
    let u = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        u,
        v,
        Net::new(9, 5, points).unwrap(),
        Some(Net::new(9, 5, weights).unwrap()),
    )
    .unwrap()
}

#[test]
fn a_nurbs_ball_has_the_closed_form_volume_and_area() {
    let made = nurbs_solid(
        nurbs_ball(5.0, 1.0, [0.0; 3]),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_mass(
        &made.body,
        [4.0 / 3.0 * PI * 125.0, 4.0 * PI * 25.0],
        1e-8,
        "nurbs ball",
    );
    assert_valid(&made.body, "nurbs ball");
    assert_eq!(made.body.faces().len(), 1);
    assert_eq!(made.body.edges().len(), 3);
    assert_eq!(made.body.vertices().len(), 2);
}

#[test]
fn a_flattened_nurbs_ball_is_the_oblate_spheroid() {
    // Six wide, three high, off the origin: the exact spheroid.
    let (a, c) = (6.0, 3.0);
    let made = nurbs_solid(
        nurbs_ball(a, c / a, [2.0, -3.0, 5.0]),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let e = (1.0 - c * c / (a * a)).sqrt();
    let area =
        2.0 * PI * a * a * (1.0 + (1.0 - e * e) / e * (0.5 * fmath::ln((1.0 + e) / (1.0 - e))));
    let m = measure(&made.body);
    // Measured about the origin, the integrals are of the body wherever it is.
    for (got, want) in [(m.volume, 4.0 / 3.0 * PI * a * a * c), (m.area, area)] {
        assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    }
    assert_valid(&made.body, "oblate nurbs");
}

type Edit<'a> = &'a dyn Fn(&mut Vec<[f64; 3]>, &mut Vec<f64>);

#[test]
fn surfaces_that_do_not_bound_a_ball_are_refused_by_name() {
    let doc = Document::default();
    let fault = |s: NurbsSurface<3>| match refusal(
        nurbs_solid(s, &mut PlainCx::new().cx(&doc)),
        "nurbs solid",
    ) {
        Refusal::NurbsSolid(f) => f,
        other => panic!("{other:?}"),
    };
    let with = |edit: Edit<'_>| {
        let s = nurbs_ball(5.0, 1.0, [0.0; 3]);
        let mut pts = s.points().points().to_vec();
        let mut ws = s.weights().unwrap().points().to_vec();
        edit(&mut pts, &mut ws);
        NurbsSurface::new(
            s.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
            s.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
            Net::new(9, 5, pts).unwrap(),
            Some(Net::new(9, 5, ws).unwrap()),
        )
        .unwrap()
    };
    // The last row of u moved off the first.
    let open = with(&|pts, _| pts[8 * 5 + 2][0] += 0.5);
    assert!(matches!(fault(open), NurbsSolidFault::OpenSeam { gap } if (gap - 0.5).abs() < 1e-12));
    // The same points, other weights.
    let weights = with(&|_, ws| ws[8 * 5 + 2] *= 1.5);
    assert!(matches!(fault(weights), NurbsSolidFault::SeamWeights));
    // The first row of v is no longer one point; the last row neither.
    let south = with(&|pts, _| pts[3 * 5][0] += 0.25);
    assert!(matches!(
        fault(south),
        NurbsSolidFault::NotPole { end: 0, .. }
    ));
    let north = with(&|pts, _| pts[3 * 5 + 4][1] += 0.25);
    assert!(matches!(
        fault(north),
        NurbsSolidFault::NotPole { end: 1, .. }
    ));
}

#[test]
fn an_inside_out_nurbs_ball_is_refused_by_its_volume() {
    // The net's rows (u) in the other order turn the normal inward.
    let s = nurbs_ball(5.0, 1.0, [0.0; 3]);
    let rows = |pts: &[[f64; 3]]| -> Vec<[f64; 3]> {
        (0..9)
            .rev()
            .flat_map(|i| pts[i * 5..i * 5 + 5].to_vec())
            .collect()
    };
    let ws: Vec<f64> = (0..9)
        .rev()
        .flat_map(|i| s.weights().unwrap().points()[i * 5..i * 5 + 5].to_vec())
        .collect();
    let inside = NurbsSurface::new(
        s.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        s.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        Net::new(9, 5, rows(s.points().points())).unwrap(),
        Some(Net::new(9, 5, ws).unwrap()),
    )
    .unwrap();
    match refusal(
        nurbs_solid(inside, &mut PlainCx::new().cx(&Document::default())),
        "inside out",
    ) {
        Refusal::NurbsSolid(NurbsSolidFault::Inward { volume }) => {
            let want = -4.0 / 3.0 * PI * 125.0;
            assert!((volume - want).abs() < 1e-3 * want.abs(), "{volume}");
        }
        other => panic!("{other:?}"),
    }
}

// ---------------------------------------------------------------------------------------
// The block with a cavity

fn world() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The frame of the brep-bench cases' turned bodies: the profile's x is the radius, its y the
/// height, and the axis is the world z.
fn turned() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn seg(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::from(a), Point2::from(b))
}

fn quarter(a: f64, c: f64, s: [f64; 2], e: [f64; 2]) -> Segment {
    let (major, ratio) = if a >= c {
        (Vec2::new(a, 0.0), c / a)
    } else {
        (Vec2::new(0.0, c), a / c)
    };
    Segment::ellipse(
        Point2::new(0.0, 0.0),
        major,
        ratio,
        [Point2::from(s), Point2::from(e)],
        Sense::Forward,
    )
}

fn spheroid_region(a: f64, c: f64) -> Region {
    Region::new(
        vec![
            quarter(a, c, [0.0, -c], [a, 0.0]),
            quarter(a, c, [a, 0.0], [0.0, c]),
            seg([0.0, c], [0.0, -c]),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

fn cylinder_region(r: f64, lo: f64, hi: f64) -> Region {
    Region::new(
        vec![
            seg([0.0, lo], [r, lo]),
            seg([r, lo], [r, hi]),
            seg([r, hi], [0.0, hi]),
            seg([0.0, hi], [0.0, lo]),
        ],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

fn oblate_area(a: f64, c: f64) -> f64 {
    let e = (1.0 - c * c / (a * a)).sqrt();
    2.0 * PI * a * a * (1.0 + (1.0 - e * e) / e * (0.5 * fmath::ln((1.0 + e) / (1.0 - e))))
}

fn cube_frame() -> Frame {
    Frame::new(
        Point3::new(-10.0, -10.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

#[test]
fn a_cube_with_a_spheroidal_cavity_has_the_closed_form_volume_and_area() {
    // The brep-bench base: the cube [-10, 10]^3 less the oblate spheroid 6, 6, 3.
    let made = block_with_cavity(
        &cube_frame(),
        [mm(20.0); 3],
        &spheroid_region(6.0, 3.0),
        &turned(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_mass(
        &made.body,
        [
            8000.0 - 4.0 / 3.0 * PI * 36.0 * 3.0,
            2400.0 + oblate_area(6.0, 3.0),
        ],
        1e-8,
        "cube with a spheroidal cavity",
    );
    assert_valid(&made.body, "cube with a spheroidal cavity");
    // Six block faces and the lining's two walls, one void.
    assert_eq!(made.body.faces().len(), 8);
    assert_eq!(made.faces.cavity.len(), 3);
    assert!(matches!(made.faces.cavity[0], Wall::Face(_)));
    assert!(matches!(made.faces.cavity[2], Wall::OnAxis));
    assert_eq!(made.body.regions().filter(|r| r.is_solid()).count(), 1);
}

#[test]
fn cavities_of_other_turned_shapes_and_placements() {
    // A cylindrical cavity (planes, a cylinder), in a block at a tilted frame with the cavity
    // frame tilted too and off the block's middle.
    let doc = Document::default();
    let (r, lo, hi) = (3.0, -2.0, 4.0);
    let volume = 20.0 * 18.0 * 16.0 - PI * r * r * (hi - lo);
    let area = 2.0 * (20.0 * 18.0 + 20.0 * 16.0 + 18.0 * 16.0)
        + 2.0 * PI * r * (hi - lo)
        + 2.0 * PI * r * r;
    let made = block_with_cavity(
        &world(),
        [mm(20.0), mm(18.0), mm(16.0)],
        &cylinder_region(r, lo, hi),
        &Frame::new(
            Point3::new(10.0, 9.0, 8.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_mass(&made.body, [volume, area], 1e-9, "cylindrical cavity");
    assert_valid(&made.body, "cylindrical cavity");
    assert_eq!(made.body.faces().len(), 6 + 3);
    // A spheroid whose axis lies along x: the cavity frame's y is the world x.
    let spin = Frame::new(
        Point3::new(10.0, 9.0, 8.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let made = block_with_cavity(
        &world(),
        [mm(20.0), mm(18.0), mm(16.0)],
        &spheroid_region(3.0, 5.0),
        &spin,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_mass(
        &made.body,
        [
            20.0 * 18.0 * 16.0 - 4.0 / 3.0 * PI * 9.0 * 5.0,
            2.0 * (20.0 * 18.0 + 20.0 * 16.0 + 18.0 * 16.0) + prolate_area(3.0, 5.0),
        ],
        1e-8,
        "prolate cavity along x",
    );
    assert_valid(&made.body, "prolate cavity along x");
}

fn prolate_area(a: f64, c: f64) -> f64 {
    let e = (1.0 - a * a / (c * c)).sqrt();
    2.0 * PI * a * a * (1.0 + c / (a * e) * fmath::asin(e))
}

#[test]
fn a_cavity_that_is_not_inside_the_block_or_has_holes_is_refused() {
    let doc = Document::default();
    let fault = |region: &Region, frame: &Frame| match refusal(
        block_with_cavity(
            &cube_frame(),
            [mm(20.0); 3],
            region,
            frame,
            &mut PlainCx::new().cx(&doc),
        ),
        "cavity",
    ) {
        Refusal::Cavity(f) => f,
        other => panic!("{other:?}"),
    };
    // Past the top face (z = 10) and touching it.
    for c in [12.0, 10.0] {
        assert!(
            matches!(
                fault(&spheroid_region(6.0, c), &turned()),
                CavityFault::Outside { face: 0 | 1, .. }
            ),
            "{c}"
        );
    }
    // Past the side at x = 10, by the radius.
    assert!(matches!(
        fault(&spheroid_region(11.0, 3.0), &turned()),
        CavityFault::Outside { .. }
    ));
    // Inside but moved against a wall.
    let shifted = Frame::new(
        Point3::new(5.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    assert!(matches!(
        fault(&spheroid_region(6.0, 3.0), &shifted),
        CavityFault::Outside { face: 3, .. }
    ));
    // A region with a hole.
    let ring = Region::new(
        vec![
            seg([1.0, -4.0], [8.0, -4.0]),
            seg([8.0, -4.0], [8.0, 4.0]),
            seg([8.0, 4.0], [1.0, 4.0]),
            seg([1.0, 4.0], [1.0, -4.0]),
        ],
        vec![vec![
            seg([3.0, -1.0], [3.0, 1.0]),
            seg([3.0, 1.0], [5.0, 1.0]),
            seg([5.0, 1.0], [5.0, -1.0]),
            seg([5.0, -1.0], [3.0, -1.0]),
        ]],
        doc.resolution(),
    )
    .unwrap();
    assert!(matches!(fault(&ring, &turned()), CavityFault::Holes));
}
