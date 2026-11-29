// Written for solidcorex. Apache-2.0.
//! The exact rounds against closed forms (research 80, BL4's truth row), and against the
//! certified stations: every station's feet lie on the exact round, and its normal there
//! agrees with support 0's.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{
    Blend, ExactRound, Fullness, Rho, Section, Side, Size, SmoothOrder, StationCache, Support,
};
use scx_surface::{Closest, Cylinder, Plane, Surface};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(origin: Point3, z: Vec3) -> Surface {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Surface::Plane(Plane::new(Frame::new(origin, z, hint).unwrap()))
}

fn cylinder(origin: Point3, z: Vec3, r: f64, sense: Sense) -> Surface {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Surface::Cylinder(Cylinder::new(Frame::new(origin, z, hint).unwrap(), mm(r), sense).unwrap())
}

fn rail(origin: Point2, direction: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(origin, direction).unwrap())
}

fn line(origin: Point3, direction: Vec3) -> Curve {
    Curve::Line(Line::new(origin, direction).unwrap())
}

fn support(s: Surface, side: Side, rail: Curve2) -> Support {
    Support::new(Arc::new(s), side, rail)
}

/// The distance from `p` to the round, and the round's normal at the nearest point.
fn on(round: &ExactRound, p: Point3) -> (f64, Option<Vec3>) {
    let s = round.surface();
    let c = match round {
        ExactRound::Plane(k) => k.closest(p),
        ExactRound::Cylinder(k) => k.closest(p),
        ExactRound::Cone(k) => k.closest(p),
        ExactRound::Sphere(k) => k.closest(p),
        ExactRound::Torus(k) => k.closest(p),
        _ => unreachable!(),
    };
    let n = match c {
        Closest::One(f) => s.normal(f.at, ABOVE).map(Vec3::from),
        _ => None,
    };
    (c.distance(), n)
}

/// Every station of `b` at `ts` has its feet on `round`, and the round's normal at foot 0
/// agrees with support 0's normal there.
fn stations_on(b: &Blend, round: &ExactRound, ts: &[f64]) {
    let mut cache = StationCache::new();
    for &t in ts {
        let s = b.station_in(t, &mut cache).unwrap();
        for f in s.feet() {
            let (d, _) = on(round, f);
            assert!(d < 1e-9, "foot {f:?} is {d} off {round:?}");
        }
        let (_, n) = on(round, s.feet()[0]);
        let n0 = Vec3::from(b.supports()[0].surface().normal(s.uv()[0], ABOVE).unwrap());
        assert!(n.unwrap().dot(n0) > 0.0, "{round:?} at t = {t}");
    }
}

/// The wedge between the plane `z = 0` (ball in front) and the plane through the x axis
/// along `(0, cos a, sin a)` (ball behind), the edge the spine: the centre is at
/// `(t, r cot(a/2), r)`.
struct Wedge {
    cos: f64,
    sin: f64,
}

const WEDGES: [Wedge; 3] = [
    Wedge { cos: 0.0, sin: 1.0 },
    Wedge { cos: 0.6, sin: 0.8 },
    Wedge {
        cos: -0.6,
        sin: 0.8,
    },
];

impl Wedge {
    fn blend(&self, size: Size, section: Section) -> Blend {
        let o = Point3::ORIGIN;
        let p1 = plane(o, Vec3::new(0.0, 0.0, 1.0));
        let p2 = Surface::Plane(Plane::new(
            Frame::new(
                o,
                Vec3::new(0.0, -self.sin, self.cos),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
        Blend::new(
            [
                support(p1, Side::Front, edge.clone()),
                support(p2, Side::Back, edge),
            ],
            line(o, Vec3::new(1.0, 0.0, 0.0)),
            size,
            section,
        )
        .unwrap()
    }

    fn cot_half(&self) -> f64 {
        (1.0 + self.cos) / self.sin
    }
}

/// Plane-plane: a circular round is the cylinder of radius `r` about the line of centres.
#[test]
fn two_planes_give_a_cylinder_about_the_centres() {
    for w in &WEDGES {
        for r in [0.5, 2.0, 7.25] {
            let b = w.blend(Size::Constant(mm(r)), Section::Circle);
            let round = b.exact().unwrap();
            let ExactRound::Cylinder(c) = round else {
                panic!("{round:?}")
            };
            assert!((c.radius().mm() - r).abs() < 1e-12 * r);
            assert!(c.frame().z().cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-15);
            let axis = c.frame().origin();
            assert!((axis.y - r * w.cot_half()).abs() < 1e-12 * r, "{axis:?}");
            assert!((axis.z - r).abs() < 1e-12 * r, "{axis:?}");
            // The ball is in front of support 0: the round faces its centre.
            assert_eq!(c.sense(), Sense::Reversed);
            stations_on(&b, &round, &[-3.0, 0.0, 1.5, 10.0]);
        }
    }
}

/// Plane-plane: a chord is the plane through the feet's lines, and a chord width the
/// circular round's radius `w / |m_0 - m_1|` = `w / (2 cos(a/2))`.
#[test]
fn two_planes_give_a_chord_plane_and_a_width_its_radius() {
    for w in &WEDGES {
        let b = w.blend(Size::Constant(mm(2.0)), Section::Chord);
        let round = b.exact().unwrap();
        assert!(matches!(round, ExactRound::Plane(_)), "{round:?}");
        stations_on(&b, &round, &[-1.0, 0.0, 4.0]);

        let width = 3.0;
        let b = w.blend(Size::ChordWidth(mm(width)), Section::Circle);
        let ExactRound::Cylinder(c) = b.exact().unwrap() else {
            panic!()
        };
        // The angle between the ball-ward normals is the wedge's supplement.
        let half = ((1.0 + w.cos) / 2.0).sqrt();
        let r = width / (2.0 * half);
        assert!((c.radius().mm() - r).abs() < 1e-12 * r, "{c:?}");
    }
}

/// A boss of radius `big` standing on the plane `z = 0`, or a hole of it in the plane
/// (`hole`), rounded by `r`: the spine the circle of the centres.
fn boss(big: f64, r: f64, hole: bool, size: Size, section: Section) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rho = if hole { big - r } else { big + r };
    let floor = plane(Point3::ORIGIN, z);
    let wall = cylinder(Point3::ORIGIN, z, big, Sense::Forward);
    let floor_rail = Curve2::Circle(Circle2::new(Frame2::WORLD, mm(rho), Sense::Forward).unwrap());
    let wall_rail = rail(Point2::new(0.0, 0.0), Vec2::new(big, 0.0));
    let spine = Curve::Circle(
        Circle::new(
            Frame::new(Point3::new(0.0, 0.0, r), z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            mm(rho),
            Sense::Forward,
        )
        .unwrap(),
    );
    let wall_side = if hole { Side::Back } else { Side::Front };
    Blend::new(
        [
            support(floor, Side::Front, floor_rail),
            support(wall, wall_side, wall_rail),
        ],
        spine,
        size,
        section,
    )
    .unwrap()
}

/// Plane and a perpendicular cylinder: a torus about the axis, major `R ± r`, minor `r`.
#[test]
fn a_plane_and_a_perpendicular_cylinder_give_a_torus() {
    for (big, r, hole) in [(3.0, 1.0, false), (5.0, 1.0, true), (2.0, 0.25, false)] {
        let b = boss(big, r, hole, Size::Constant(mm(r)), Section::Circle);
        let round = b.exact().unwrap();
        let ExactRound::Torus(t) = round else {
            panic!("{round:?}")
        };
        let major = if hole { big - r } else { big + r };
        assert!((t.major().mm() - major).abs() < 1e-12 * big, "{t:?}");
        assert!((t.minor().mm() - r).abs() < 1e-12 * big, "{t:?}");
        assert!(t.frame().origin().distance(Point3::new(0.0, 0.0, r)) < 1e-12 * big);
        assert!(t.frame().z().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-15);
        stations_on(&b, &round, &[0.0, 1.0, 2.5, 4.0]);
    }
    // A hole whose radius is twice the ball's: the centres circle the axis at `r`, a horn
    // torus; narrower, a spindle torus, which is no kind here.
    let b = boss(2.0, 1.0, true, Size::Constant(mm(1.0)), Section::Circle);
    let Some(ExactRound::Torus(t)) = b.exact() else {
        panic!()
    };
    assert!(t.pole().is_some(), "{t:?}");
    let b = boss(1.5, 1.0, true, Size::Constant(mm(1.0)), Section::Circle);
    assert_eq!(b.exact(), None);
}

/// Plane and a perpendicular cylinder: a chord sweeps a cone, and a chord width (both
/// meridians lines) a torus of the width's radius.
#[test]
fn a_boss_chord_is_a_cone_and_its_width_a_torus() {
    let b = boss(3.0, 1.0, false, Size::Constant(mm(1.0)), Section::Chord);
    let round = b.exact().unwrap();
    let ExactRound::Cone(c) = round else {
        panic!("{round:?}")
    };
    // The feet are at (4, 0) on the floor and (3, 1) on the wall: 45 degrees.
    assert!((c.half_angle().abs() - core::f64::consts::FRAC_PI_4).abs() < 1e-12);
    stations_on(&b, &round, &[0.0, 2.0, 5.0]);

    let width = 2.0;
    let b = boss(
        3.0,
        width / 2.0_f64.sqrt(),
        false,
        Size::ChordWidth(mm(width)),
        Section::Circle,
    );
    let Some(ExactRound::Torus(t)) = b.exact() else {
        panic!()
    };
    assert!(
        (t.minor().mm() - width / 2.0_f64.sqrt()).abs() < 1e-12,
        "{t:?}"
    );
}

/// The corner of three planes, rounded edge then corner: the plane `x = 0` and the round of
/// the edge between `y = 0` and `z = 0` (the cylinder of radius `r` about `y = z = r`, the
/// ball inside): the sphere about `(r, r, r)`.
#[test]
fn three_planes_give_a_sphere_at_the_corner() {
    for r in [1.0, 2.5] {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let wall = plane(Point3::ORIGIN, x);
        let edge_round = cylinder(Point3::new(0.0, r, r), x, r, Sense::Reversed);
        let b = Blend::new(
            [
                support(
                    wall,
                    Side::Front,
                    rail(Point2::new(r, r), Vec2::new(0.0, 1.0)),
                ),
                support(
                    edge_round,
                    Side::Front,
                    rail(Point2::new(0.0, 0.0), Vec2::new(r, 0.0)),
                ),
            ],
            line(Point3::new(r, r, r), Vec3::new(0.0, 1.0, -1.0)),
            Size::Constant(mm(r)),
            Section::Circle,
        )
        .unwrap();
        let Some(ExactRound::Sphere(s)) = b.exact() else {
            panic!("{:?}", b.exact())
        };
        assert!(
            s.frame().origin().distance(Point3::new(r, r, r)) < 1e-12 * r,
            "{s:?}"
        );
        assert!((s.radius().mm() - r).abs() < 1e-12 * r);
        // The ball is in front of the wall: the round faces the centre.
        assert_eq!(s.sense(), Sense::Reversed);
    }
}

/// A ball inside a cylinder of its own radius, crossed by an oblique plane: the ball cannot
/// move, and its round is the sphere about where the axis meets the offset plane.
#[test]
fn a_collapsed_cylinder_crossed_by_a_plane_is_the_ball() {
    let r = 2.0;
    let (c, s) = (0.8, 0.6);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let tube = cylinder(Point3::ORIGIN, z, r, Sense::Forward);
    let floor = plane(Point3::new(0.0, 0.0, -5.0), Vec3::new(0.0, s, c));
    let b = Blend::new(
        [
            support(
                tube,
                Side::Back,
                rail(Point2::new(0.0, -2.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                floor,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        line(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let Some(ExactRound::Sphere(sp)) = b.exact() else {
        panic!("{:?}", b.exact())
    };
    let expected = Point3::new(0.0, 0.0, r / c - 5.0);
    assert!(sp.frame().origin().distance(expected) < 1e-12, "{sp:?}");
    // The ball behind support 0: the round faces away from the centre.
    assert_eq!(sp.sense(), Sense::Forward);
    // A chord across a ball that does not move is no surface here.
    let chord = Blend::new(
        b.supports().clone(),
        b.spine().clone(),
        b.size(),
        Section::Chord,
    )
    .unwrap();
    assert_eq!(chord.exact(), None);
}

/// The blends that are no exact round.
#[test]
fn the_other_blends_are_none() {
    let w = &WEDGES[1];
    for section in [
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
        Section::Conic(Rho::new(0.5).unwrap()),
    ] {
        assert_eq!(w.blend(Size::Constant(mm(1.0)), section).exact(), None);
    }

    // A plane oblique to a cylinder: the centres sweep a conic, no kind here.
    let z = Vec3::new(0.0, 0.0, 1.0);
    let n = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let tube = cylinder(Point3::ORIGIN, z, 3.0, Sense::Forward);
    let tilted = plane(Point3::ORIGIN, n);
    let oblique = Blend::new(
        [
            support(
                tilted,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                tube,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        line(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0)),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert_eq!(oblique.exact(), None);

    // A plane along a cylinder's axis, cutting it, with a chord width: the radius varies,
    // none.
    let x = Vec3::new(1.0, 0.0, 0.0);
    let along = Blend::new(
        [
            support(
                plane(Point3::new(2.0, 0.0, 0.0), x),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                cylinder(Point3::ORIGIN, z, 3.0, Sense::Forward),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)),
            ),
        ],
        line(Point3::new(3.0, 7.0_f64.sqrt(), 0.0), z),
        Size::ChordWidth(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert_eq!(along.exact(), None);
    // With a constant radius it is the line class's cylinder.
    let constant = Blend::new(
        along.supports().clone(),
        along.spine().clone(),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert!(matches!(constant.exact(), Some(ExactRound::Cylinder(_))));

    // Coaxial cylinders: the centres fill a cylinder, no one round.
    let coaxial = Blend::new(
        [
            support(
                cylinder(Point3::ORIGIN, z, 1.0, Sense::Forward),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                cylinder(Point3::ORIGIN, z, 3.0, Sense::Forward),
                Side::Back,
                rail(Point2::new(0.0, 0.0), Vec2::new(3.0, 0.0)),
            ),
        ],
        line(Point3::new(2.0, 0.0, 0.0), z),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    assert_eq!(coaxial.exact(), None);
}

/// The decision does not depend on where the blend stands: a boss along a tilted axis.
#[test]
fn a_tilted_boss_is_its_torus() {
    let a = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let o = Point3::new(1.0, -2.0, 0.5);
    let floor = plane(o, a);
    let wall = cylinder(o, a, 3.0, Sense::Forward);
    let b = Blend::new(
        [
            support(
                floor,
                Side::Front,
                rail(Point2::new(4.0, 0.0), Vec2::new(0.0, 1.0)),
            ),
            support(
                wall,
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        line(o, a),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    let Some(ExactRound::Torus(t)) = b.exact() else {
        panic!("{:?}", b.exact())
    };
    assert!((t.major().mm() - 4.0).abs() < 1e-12, "{t:?}");
    assert!((t.minor().mm() - 1.0).abs() < 1e-12, "{t:?}");
    assert!(t.frame().origin().distance(o + a) < 1e-12, "{t:?}");
}
