// Written for solidcorex. Apache-2.0.
//! The n-sided patch made tangent to its neighbours (research 80 `BL14b`) judged against truth:
//!
//! - the hole at a corner where three rounds of one radius meet (three section arcs on
//!   their cylinders, three springs on the faces' planes) is proved G1 along every side, the
//!   proof at least the angle sampled against each neighbour's closed-form normal, and at
//!   every inner side; [`n_sided`] on the same sides is not tangent to the neighbours;
//! - a flat square with its own plane as every neighbour is [`n_sided`]'s patch bit for bit,
//!   proved flat;
//! - neighbours that do not meet tangent at the corners are left unproven, not passed;
//! - a wrong count, a zero normal and a lead with nothing along the neighbour are refused.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    G1_ANGLE, Neighbour, PatchError, PatchRefusal, PatchSide, PatchUnsupported, Tangency,
    TangentFaces, n_sided, n_sided_tangent,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The quarter circle of radius `r` about `origin` in the plane of `normal`, from `x`.
fn quarter(origin: Point3, normal: Vec3, x: Vec3, r: f64) -> PatchSide {
    let frame = Frame::new(origin, normal, x).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(0.0, FRAC_PI_2).unwrap(),
    )
}

/// The quadratic Bezier `a, b, c`.
fn quadratic(a: Point3, b: Point3, c: Point3) -> PatchSide {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(k, vec![a.to_array(), b.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(
        Curve::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The hole where three rounds of radius `r` meet at the corner of the solid `x, y, z <= 0`,
/// each set back `s` from the vertex: round `x` along the x axis (between faces `y = 0` and
/// `z = 0`) has its section at `x = -s` about `(-s, -r, -r)`, and so on round; each spring
/// is the quadratic from one section's end along its rail to the rails' crossing and on
/// along the next rail to the next section. Sections and springs alternate, each with its
/// neighbour.
fn corner(r: f64, s: f64) -> (Vec<PatchSide>, Vec<Neighbour>) {
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let sides = vec![
        quarter(p(-s, -r, -r), x, y, r),
        quadratic(p(-s, -r, 0.0), p(-r, -r, 0.0), p(-r, -s, 0.0)),
        quarter(p(-r, -s, -r), y, z, r),
        quadratic(p(0.0, -s, -r), p(0.0, -r, -r), p(0.0, -r, -s)),
        quarter(p(-r, -r, -s), z, x, r),
        quadratic(p(-r, 0.0, -s), p(-r, 0.0, -r), p(-s, 0.0, -r)),
    ];
    let neighbours = vec![
        Neighbour::Cylinder {
            origin: p(-s, -r, -r),
            axis: x,
        },
        Neighbour::Plane { normal: z },
        Neighbour::Cylinder {
            origin: p(-r, -s, -r),
            axis: y,
        },
        Neighbour::Plane { normal: x },
        Neighbour::Cylinder {
            origin: p(-r, -r, -s),
            axis: z,
        },
        Neighbour::Plane { normal: y },
    ];
    (sides, neighbours)
}

fn tangent(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
) -> Result<scx_make::Made<TangentFaces>, PatchError> {
    n_sided_tangent(
        sides,
        neighbours,
        &doc(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn side(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The point and normal of `s` at `(u, v)`.
fn point_normal(s: &NurbsSurface<3>, u: f64, v: f64) -> (Point3, Vec3) {
    let j = s.jet::<1>([u, v], [side(u), side(v)]).unwrap();
    let n = Vec3::from_array(j.get(1, 0).unwrap()).cross(Vec3::from_array(j.get(0, 1).unwrap()));
    (Point3::from_array(j.get(0, 0).unwrap()), n)
}

/// The neighbour's outward normal at `q`, in closed form.
fn theirs(nb: &Neighbour, q: Point3) -> Vec3 {
    match *nb {
        Neighbour::Plane { normal } => normal,
        Neighbour::Cylinder { origin, axis } => {
            let y = q - origin;
            let a = axis * (1.0 / axis.length());
            y - a * y.dot(a)
        }
        _ => panic!("a neighbour this test does not know"),
    }
}

/// The largest angle sampled between the patch and side `k`'s neighbour along both halves
/// (half A on face `k - 1` at `(1, t)`, half B on face `k` at `(t, 0)`), the neighbour's
/// normal negated where `flipped`.
fn sampled_outer(
    m: &scx_make::Made<TangentFaces>,
    neighbours: &[Neighbour],
    k: usize,
    flipped: bool,
) -> f64 {
    let n = neighbours.len();
    let faces = &m.faces.fill.faces;
    let (before, this) = (
        nurbs_of(&m.body, faces[(k + n - 1) % n]),
        nurbs_of(&m.body, faces[k]),
    );
    let mut seen: f64 = 0.0;
    for i in 0..=64 {
        let t = f64::from(i) / 64.0;
        for (q, ours) in [point_normal(&before, 1.0, t), point_normal(&this, t, 0.0)] {
            let mut want = theirs(&neighbours[k], q);
            if flipped {
                want = -want;
            }
            let angle = scx_num::fmath::atan2(ours.cross(want).length(), ours.dot(want));
            seen = seen.max(angle);
        }
    }
    seen
}

fn bounded(b: SpanBound) -> f64 {
    match b {
        SpanBound::Bounded(l) => l.mm(),
        SpanBound::Unbounded => f64::INFINITY,
    }
}

/// Three rounds of radius 1 set back 2: G1 along every outer side, proved, the proof at
/// least the angle sampled against the closed-form normals, the faces facing one way round
/// (all flipped or none), every inner side proved too, and the curves on the patch. The plain
/// n-sided patch of the same sides is not tangent to them.
#[test]
fn a_rounded_corner_hole_is_g1_to_its_cylinders_and_planes() {
    let (sides, neighbours) = corner(1.0, 2.0);
    let m = tangent(&sides, &neighbours).unwrap();
    assert!(m.faces.is_g1());
    assert_eq!(m.faces.outer.len(), 6);
    let flipped = m.faces.outer[0].flipped;
    for (k, o) in m.faces.outer.iter().enumerate() {
        assert_eq!(o.flipped, flipped, "side {k}");
        let seen = sampled_outer(&m, &neighbours, k, o.flipped);
        match o.tangency {
            Tangency::Within { angle } => {
                assert!(
                    angle >= seen && angle <= G1_ANGLE,
                    "side {k}: {angle} {seen}"
                );
            }
            Tangency::Unproven { sampled } => panic!("side {k}: unproven {sampled}"),
        }
        eprintln!("corner side {k}: sampled {seen:.3e}, {:?}", o.tangency);
    }
    for j in &m.faces.fill.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{:?}",
            j.tangency
        );
    }
    for b in &m.faces.fill.sides {
        assert!(bounded(*b) < 1e-9, "{b:?}");
    }
    // Deterministic: the same sides give the same patch.
    let again = tangent(&sides, &neighbours).unwrap();
    for (a, b) in m.faces.fill.faces.iter().zip(&again.faces.fill.faces) {
        assert_eq!(nurbs_of(&m.body, *a), nurbs_of(&again.body, *b));
    }
    assert_eq!(m.faces.outer, again.faces.outer);
    // The plain patch leaves the neighbours at an angle.
    let plain = n_sided(&sides, &doc(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let faces = &plain.faces.faces;
    let mut worst: f64 = 0.0;
    for (k, nb) in neighbours.iter().enumerate() {
        let s = nurbs_of(&plain.body, faces[k]);
        let (q, ours) = point_normal(&s, 0.25, 0.0);
        let mut want = theirs(nb, q);
        if flipped {
            want = -want;
        }
        worst = worst.max(scx_num::fmath::atan2(
            ours.cross(want).length(),
            ours.dot(want),
        ));
    }
    eprintln!("plain n-sided at the corner: worst sampled angle {worst:.3e}");
    assert!(worst > 10.0 * G1_ANGLE, "{worst}");
}

/// A flat square whose every neighbour is its own plane: the projections change nothing,
/// so the patch is [`n_sided`]'s bit for bit, and every side is proved flat.
#[test]
fn a_flat_square_on_its_plane_is_the_plain_patch_proved_flat() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let up = Neighbour::Plane {
        normal: v(0.0, 0.0, 2.0),
    };
    let m = tangent(&sides, &[up; 4]).unwrap();
    let plain = n_sided(&sides, &doc(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    for (a, b) in m.faces.fill.faces.iter().zip(&plain.faces.faces) {
        assert_eq!(nurbs_of(&m.body, *a), nurbs_of(&plain.body, *b));
    }
    assert!(m.faces.is_g1());
    for o in &m.faces.outer {
        match o.tangency {
            Tangency::Within { angle } => assert!(angle < 1e-9, "{angle}"),
            Tangency::Unproven { sampled } => panic!("unproven {sampled}"),
        }
    }
}

/// The same square with each side's neighbour a plane through it tilted 30 degrees: the
/// next side's derivative at each corner is not in the tilted plane, so no side is tangent
/// at its corners, and the certificate says so.
#[test]
fn neighbours_that_disagree_at_the_corners_are_unproven() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let (sin, cos) = (0.5, 0.75_f64.sqrt());
    let neighbours = [
        v(0.0, -sin, cos),
        v(sin, 0.0, cos),
        v(0.0, sin, cos),
        v(-sin, 0.0, cos),
    ]
    .map(|normal| Neighbour::Plane { normal });
    let m = tangent(&sides, &neighbours).unwrap();
    assert!(!m.faces.is_g1());
    for o in &m.faces.outer {
        assert!(
            matches!(o.tangency, Tangency::Unproven { sampled } if sampled > G1_ANGLE),
            "{:?}",
            o.tangency
        );
    }
}

#[test]
fn bad_neighbours_are_refused() {
    let (sides, neighbours) = corner(1.0, 2.0);
    let e = tangent(&sides, &neighbours[..5]).err().unwrap();
    assert_eq!(
        e,
        PatchError::Refused(PatchRefusal::Neighbours { sides: 6, given: 5 })
    );
    assert_eq!(e.name(), "patch_neighbour_count");
    let mut zero = neighbours.clone();
    zero[3] = Neighbour::Plane {
        normal: v(0.0, 0.0, 0.0),
    };
    let e = tangent(&sides, &zero).err().unwrap();
    assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(3)));
    let mut nan = neighbours;
    nan[0] = Neighbour::Cylinder {
        origin: p(f64::NAN, 0.0, 0.0),
        axis: v(1.0, 0.0, 0.0),
    };
    let e = tangent(&sides, &nan).err().unwrap();
    assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(0)));
    // A flat square on cylinders square to it: the line from each middle to the centre has
    // nothing along the axis.
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let square: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let upright = Neighbour::Cylinder {
        origin: p(3.0, 3.0, 0.0),
        axis: v(0.0, 0.0, 1.0),
    };
    let e = tangent(&square, &[upright; 4]).err().unwrap();
    assert_eq!(e, PatchError::Unsupported(PatchUnsupported::Lead(0)));
    assert_eq!(e.name(), "patch_lead");
}
