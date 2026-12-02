// Written for solidcorex. Apache-2.0.
//! The exact wrap of an emboss round a cylindrical wall (research 88 PT38b), judged against
//! closed forms.
//!
//! Truths: a profile of area `A` laid on a wall of radius `r` and raised or sunk to the
//! radius `rr` adds or removes `A |rr^2 - r^2| / 2r` (the bend's Jacobian is `u / r`); every
//! edge the wrap makes between two points of one of the radii `r` and `rr` lies on that
//! cylinder along its length; the refusals are named by cause.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_features::FeatureError;
use scx_features::emboss::{
    CylinderEmboss, EmbossCause, emboss_cylinder, has_cylinder_emboss_wall, infer_cylinder_emboss,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 10.0;
const H: f64 = 40.0;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn polygon(points: &[[f64; 2]]) -> Region {
    let n = points.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn disc(c: [f64; 2], radius: f64) -> Region {
    let segs = vec![Segment::Circle {
        centre: Point2::new(c[0], c[1]),
        radius,
        sense: Sense::Forward,
    }];
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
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

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[track_caller]
fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got}, want {want}"
    );
}

/// The wrapped volume: area times `|rr^2 - r^2| / 2r`.
fn wrapped(area: f64, r: f64, rr: f64) -> f64 {
    area * (rr * rr - r * r).abs() / (2.0 * r)
}

/// A solid cylinder of radius `R` and height `H` about z.
fn rod() -> Brep {
    cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Length::from_mm(H),
        &doc(),
    )
    .unwrap()
    .body
}

/// A sleeve about z: outside radius 20, a bore of radius `R`, height `H`.
fn sleeve() -> Brep {
    let outer = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(20.0),
        Length::from_mm(H),
        &doc(),
    )
    .unwrap()
    .body;
    let bore = cylinder(
        &frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Length::from_mm(H + 2.0),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&outer, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The rod with the side `y < cut` taken off: a partial wall about `+y`.
fn flatted(cut: f64) -> Brep {
    let keep = block(
        &frame([-20.0, cut, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 20.0, H + 2.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&rod(), &keep, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The sketch plane touching the wall of radius `R` at `+y`, its x round the wall and its y
/// up the axis; its normal away from the axis (`outward`) or towards it.
fn sketch(outward: bool) -> Frame {
    if outward {
        frame([0.0, R, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0])
    } else {
        frame([0.0, R, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
    }
}

fn wrap(body: &Brep, regions: &[Region], plane: Frame, depth: f64) -> Result<Brep, EmbossCause> {
    let e = CylinderEmboss {
        regions,
        plane,
        at: None,
        depth,
    };
    with_cx(|cx| emboss_cylinder(body, &e, cx))
        .map(|d| d.body.body().clone())
        .map_err(|e| match e {
            FeatureError::Op { cause, .. } => cause,
            other => panic!("{other:?}"),
        })
}

/// Every curved edge of `b` whose ends are both on the cylinder of radius `rr` about z lies
/// on it at nine points along its length, and there is at least one such edge; returns how
/// many.
fn edges_on(b: &Brep, rr: f64) -> usize {
    let radius = |p: Point3| (p.x * p.x + p.y * p.y).sqrt();
    let mut n = 0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (t0, t1) = (interval.min(), interval.max());
        let ends = [curve.point(t0), curve.point(t1)];
        // the wall's own circles and lines at its ends are the body's, not the wrap's
        if ends
            .iter()
            .any(|p| p.z.abs() < 1e-6 || (p.z - H).abs() < 1e-6)
        {
            continue;
        }
        if ends.iter().all(|p| (radius(*p) - rr).abs() < 1e-7) {
            for k in 0..=8 {
                let p = curve.point(t0 + (t1 - t0) * f64::from(k) / 8.0);
                assert!(
                    (radius(p) - rr).abs() < 1e-6,
                    "an edge off the cylinder of radius {rr}: {} at {k}/8",
                    radius(p)
                );
            }
            n += 1;
        }
    }
    n
}

#[test]
fn a_raised_and_a_sunk_rectangle_change_the_rod_by_the_wrapped_volume() {
    let body = rod();
    let v0 = volume(&body);
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    for depth in [1.0, -1.5] {
        let out = wrap(&body, std::slice::from_ref(&rect), sketch(true), depth).unwrap();
        let rr = R + depth;
        close(
            (volume(&out) - v0).abs(),
            wrapped(12.0, R, rr),
            1e-7,
            &format!("depth {depth}"),
        );
        assert!(edges_on(&out, R) >= 4, "depth {depth}: the footprint");
        assert!(edges_on(&out, rr) >= 4, "depth {depth}: the cap");
    }
}

#[test]
fn two_profiles_wrap_together_to_the_closed_form() {
    let body = rod();
    let v0 = volume(&body);
    let a = polygon(&[[-6.0, 5.0], [-1.0, 5.0], [-1.0, 10.0], [-6.0, 10.0]]);
    let b = polygon(&[[0.0, 20.0], [7.0, 20.0], [7.0, 22.0], [0.0, 22.0]]);
    let out = wrap(&body, &[a, b], sketch(true), 0.8).unwrap();
    close(
        volume(&out) - v0,
        wrapped(25.0 + 14.0, R, R + 0.8),
        1e-7,
        "two profiles",
    );
    assert!(edges_on(&out, R + 0.8) >= 8);
}

#[test]
fn a_round_profile_wraps_to_the_closed_form() {
    // A disc's wall is the bend of a cylinder: an arc wall of FE5b's certified forms.
    let body = rod();
    let v0 = volume(&body);
    let round = disc([3.0, 25.0], 2.0);
    for depth in [0.8, -0.8] {
        let out = wrap(&body, std::slice::from_ref(&round), sketch(true), depth).unwrap();
        close(
            (volume(&out) - v0).abs(),
            wrapped(PI * 4.0, R, R + depth),
            1e-7,
            &format!("depth {depth}"),
        );
        assert!(
            edges_on(&out, R + depth) >= 1,
            "depth {depth}: the cap's rim"
        );
    }
}

#[test]
fn a_slanted_profile_waits_on_the_boolean_over_its_helicoid_walls() {
    // A slanted line's wall is the bend's helicoid, a NURBS face the Boolean does not take
    // yet: refused by the Boolean's cause, not built wrong (research 88 PT38b, Open).
    let body = rod();
    let slant = polygon(&[[-2.0, 5.0], [1.0, 5.0], [2.0, 10.0], [-1.0, 10.0]]);
    for depth in [0.8, -0.8] {
        let c = wrap(&body, std::slice::from_ref(&slant), sketch(true), depth).unwrap_err();
        assert!(
            matches!(&c, EmbossCause::Boolean(_)) && format!("{c:?}").contains("Nurbs"),
            "depth {depth}: {c:?}"
        );
    }
}

#[test]
fn a_wrap_in_a_bore_raises_towards_the_axis() {
    let body = sleeve();
    let v0 = volume(&body);
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let out = wrap(&body, std::slice::from_ref(&rect), sketch(false), 1.0).unwrap();
    close(volume(&out) - v0, wrapped(12.0, R, R - 1.0), 1e-7, "raised");
    assert!(edges_on(&out, R - 1.0) >= 4);
    let out = wrap(&body, &[rect], sketch(false), -1.0).unwrap();
    close(v0 - volume(&out), wrapped(12.0, R, R + 1.0), 1e-7, "sunk");
}

#[test]
fn a_partial_wall_takes_a_wrap_and_refuses_one_that_breaks_out() {
    let body = flatted(5.0);
    let v0 = volume(&body);
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let out = wrap(&body, std::slice::from_ref(&rect), sketch(true), 1.0).unwrap();
    close(
        volume(&out) - v0,
        wrapped(12.0, R, R + 1.0),
        1e-7,
        "partial",
    );
    // sunk to radius 4, through the flat at y = 5
    assert_eq!(
        wrap(&body, &[rect], sketch(true), -6.0).unwrap_err(),
        EmbossCause::Meets { raised: false }
    );
    // past the wall's side (its angles are +-60 degrees about +y, 10.47 mm of arc)
    let wide = polygon(&[[-12.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-12.0, 18.0]]);
    assert_eq!(
        wrap(&body, &[wide], sketch(true), 1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
}

#[test]
fn refusals_are_named_by_cause() {
    let body = rod();
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let one = [rect.clone()];
    assert_eq!(
        wrap(&body, &one, sketch(true), -R).unwrap_err(),
        EmbossCause::DepthPastRadius
    );
    assert_eq!(
        wrap(&body, &one, sketch(true), f64::NAN).unwrap_err(),
        EmbossCause::Params
    );
    assert_eq!(
        wrap(&body, &[], sketch(true), 1.0).unwrap_err(),
        EmbossCause::Params
    );
    // a plane clear of the wall
    let clear = frame([0.0, R + 1.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    assert_eq!(
        wrap(&body, &one, clear, 1.0).unwrap_err(),
        EmbossCause::NoWall
    );
    // past the top
    let tall = polygon(&[[-2.0, 35.0], [2.0, 35.0], [2.0, 45.0], [-2.0, 45.0]]);
    assert_eq!(
        wrap(&body, &[tall], sketch(true), 1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
    // round the seam at +x (a quarter turn, 15.7 mm of arc, from the contact)
    let seam = polygon(&[[-17.0, 15.0], [-14.0, 15.0], [-14.0, 18.0], [-17.0, 18.0]]);
    assert_eq!(
        wrap(&body, &[seam], sketch(true), 1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
    // a pick off the wall
    let e = CylinderEmboss {
        regions: &one,
        plane: sketch(true),
        at: Some(Point3::new(0.0, R, H + 5.0)),
        depth: 1.0,
    };
    assert!(matches!(
        with_cx(|cx| emboss_cylinder(&body, &e, cx)),
        Err(FeatureError::Op {
            cause: EmbossCause::Pick,
            ..
        })
    ));
}

#[test]
fn the_qualifying_search_names_the_wall_and_a_point_on_it() {
    let body = rod();
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let one = [rect];
    let e = CylinderEmboss {
        regions: &one,
        plane: sketch(true),
        at: None,
        depth: 1.0,
    };
    let (face, at) = with_cx(|cx| infer_cylinder_emboss(&body, &e, cx))
        .unwrap()
        .unwrap();
    assert!(body.face(face).is_some());
    close((at.x * at.x + at.y * at.y).sqrt(), R, 1e-12, "on the wall");
    assert!(at.z > 0.0 && at.z < H);
    // the point names the same wall when saved as the pick
    let picked = CylinderEmboss { at: Some(at), ..e };
    assert!(with_cx(|cx| emboss_cylinder(&body, &picked, cx)).is_ok());
    // the plane touching the wall from inside faces the wrong way
    let inward = CylinderEmboss {
        plane: sketch(false),
        ..e
    };
    assert!(matches!(
        with_cx(|cx| infer_cylinder_emboss(&body, &inward, cx)),
        Err(FeatureError::Op {
            cause: EmbossCause::Facing,
            ..
        })
    ));
    // a plane clear of every wall qualifies nothing
    let clear = CylinderEmboss {
        plane: frame([0.0, R + 1.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
        ..e
    };
    assert_eq!(
        with_cx(|cx| infer_cylinder_emboss(&body, &clear, cx)).unwrap(),
        None
    );
    assert!(has_cylinder_emboss_wall(&body));
    let cube = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [10.0; 3].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    assert!(!has_cylinder_emboss_wall(&cube));
}
