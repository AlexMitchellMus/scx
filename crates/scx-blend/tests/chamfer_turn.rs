// Written for solidcorex. Apache-2.0.
//! The turn of two chamfers whose faces are analytic, with a curved support (row `PF901`, the
//! fillets corpus's `851-chamfer-arc-and-top-front-2`): a cone with a plane or another cone.
//! Their side rails leave at one point of the sharp edge, and the mitre is the conic the two
//! surfaces meet in.
//!
//! The parts, but for the ball of [`ring_turn`], are prisms `0 <= z <= H` over plane profiles, and the chamfers are on the top's
//! edges, all as deep (`d`) below it. At `w` above `z = H - d` a chamfer set back `e` on the
//! top has moved its wall by `e w / d`, so the section there is the profile with each
//! chamfered wall moved, an area in closed form, and the volume is its integral.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Chamfer, CornerError, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

const R: f64 = 10.0;
const H: f64 = 10.0;

fn prism(segs: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The edge through `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The plane face normal to the axis `n` (0, 1 or 2) at `at` along it.
fn plane_at(body: &Brep, n: usize, at: f64) -> FaceId {
    let pick = |x: f64, y: f64, z: f64| match n {
        0 => x,
        1 => y,
        _ => z,
    };
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let (z, o) = (p.frame().z().as_vec(), p.frame().origin());
                pick(z.x, z.y, z.z).abs() > 0.999 && (pick(o.x, o.y, o.z) - at).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// An edge to chamfer: a point on it, the face its first setback is along, and its setbacks
/// on that face and the other.
type Cut = (Point3, FaceId, [f64; 2]);

/// Chamfers `part`'s edges `cuts`, on the part moved by `map`.
fn chamfered(part: &Brep, cuts: &[Cut], map: Option<&Map>) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = cuts
        .iter()
        .map(|&(p, along, [first, second])| BlendAsk {
            edges: vec![edge_at(part, p)],
            size: Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(first),
                second: Length::from_mm(second),
                along,
            }),
            section: Section::Chord,
        })
        .collect();
    let body = map.map_or_else(|| part.clone(), |m| rel::moved(part, m).unwrap());
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend(&body, &asks, &mut cx)?.done.body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    Ok(body)
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The integral of `f` over `[0, to]` (Simpson's rule: the areas are smooth).
fn integral(to: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = to / f64::from(n);
    (0..=n)
        .map(|i| {
            let k = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            k * f(h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// What a solved corner must be.
struct Want<'a> {
    name: &'a str,
    /// The mitre's ends: on the sharp edge, and where the two rails on the shared face cross.
    ends: [Point3; 2],
    /// How far a point is off each chamfer's surface.
    off: &'a dyn Fn(Point3) -> [f64; 2],
    volume: f64,
    /// The body's vertices.
    vertices: usize,
}

/// `body` (moved by `map`) is `want`; gives the mitre's curve.
fn judge(body: &Brep, want: &Want, map: Option<&Map>, within: f64) -> Curve {
    let name = format!("{} {}", want.name, map.map_or("", |m| m.name));
    let put = |p: Point3| map.map_or(p, |m| m.point(p));
    let [x, c] = want.ends.map(|p| {
        let v = body
            .vertices()
            .find(|v| (v.point() - put(p)).length() < within);
        assert!(v.is_some(), "{name}: no vertex at {p:?}");
        v.unwrap().id()
    });
    assert_eq!(body.vertices().count(), want.vertices, "{name}");
    let edge = body
        .edges()
        .find(|e| e.ends() == [x, c] || e.ends() == [c, x])
        .unwrap_or_else(|| panic!("{name}: no mitre"));
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{name}: the mitre has no curve");
    };
    let o = put(Point3::ORIGIN);
    let [ex, ey, ez] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        .map(|e| put(Point3::new(e[0], e[1], e[2])) - o);
    for i in 0..=200 {
        let q = curve.point(interval.min() + interval.length() * f64::from(i) / 200.0) - o;
        let p = Point3::new(q.dot(ex), q.dot(ey), q.dot(ez));
        for off in (want.off)(p) {
            assert!(
                off.abs() < within,
                "{name}: the mitre is {off} off at {p:?}"
            );
        }
        // between the rails of both
        let [a, b] = want.ends.map(|p| p.z);
        assert!(
            p.z > a.min(b) - within && p.z < a.max(b) + within,
            "{name}: past a rail at {p:?}"
        );
    }
    let v = mass(body);
    assert!(
        (v - want.volume).abs() < within * want.volume,
        "{name}: volume {v}, {}",
        want.volume
    );
    curve.clone()
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Wall {
    Hollow,
    Crown,
}

/// The part under the half-plane `y = x` with its front at `y = 0` and its wall about the z
/// axis, the corner at `(R, 0)`: the material outside the wall, to `x = 20`
/// ([`Wall::Hollow`]), or inside it, from `x = near` ([`Wall::Crown`]).
fn arc_and_front(wall: Wall, near: f64) -> Brep {
    let p = Point2::new;
    let (o, start) = (p(0.0, 0.0), p(R, 0.0));
    let end = p(R * FRAC_1_SQRT_2, R * FRAC_1_SQRT_2);
    prism(match wall {
        Wall::Hollow => vec![
            Segment::line(start, p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 20.0)),
            Segment::line(p(20.0, 20.0), end),
            Segment::arc(o, end, start, Sense::Reversed),
        ],
        Wall::Crown => vec![
            Segment::line(p(near, 0.0), start),
            Segment::arc(o, start, end, Sense::Forward),
            Segment::line(end, p(near, near)),
            Segment::line(p(near, near), p(near, 0.0)),
        ],
    })
}

/// Chamfers the front's top edge `e1` back and the arc's `e2`, both `d` deep, in both orders,
/// and gives the mitre's curve.
fn front_turn(wall: Wall, near: f64, [e1, e2, d]: [f64; 3], map: Option<&Map>) -> Curve {
    let s = if wall == Wall::Hollow { 1.0 } else { -1.0 };
    let part = arc_and_front(wall, near);
    // the sector between `y = y0` and `y = x`, inside `rho = q`
    let sector = |y0: f64, q: f64| {
        0.5 * (q * q * (FRAC_PI_4 - fmath::asin(y0 / q)) - y0 * ((q * q - y0 * y0).sqrt() - y0))
    };
    let area = |w: f64| {
        let (y0, q) = (e1 * w / d, R + s * e2 * w / d);
        match wall {
            Wall::Hollow => 0.5 * fmath::powi(20.0 - y0, 2) - sector(y0, q),
            Wall::Crown => sector(y0, q) - 0.5 * fmath::powi(near - y0, 2),
        }
    };
    let q = R + s * e2;
    let want = Want {
        name: &format!("{wall:?} {e1} {e2} {d}"),
        ends: [
            Point3::new(R, 0.0, H - d),
            Point3::new((q * q - e1 * e1).sqrt(), e1, H),
        ],
        off: &|p| {
            let w = p.z - (H - d);
            [
                p.y - e1 * w / d,
                fmath::hypot(p.x, p.y) - (R + s * e2 * w / d),
            ]
        },
        volume: area(0.0) * (H - d) + integral(d, area),
        // of the part's 8, the corner and each chamfer's far end go, and the mitre's two and
        // two at each far end come
        vertices: 11,
    };
    let mid = FRAC_PI_4 / 2.0;
    let arc = Point3::new(R * fmath::cos(mid), R * fmath::sin(mid), H);
    let x = if wall == Wall::Hollow {
        15.0
    } else {
        0.5 * (near + R)
    };
    let on = plane_at(&part, 2, H);
    let at = [(Point3::new(x, 0.0, H), on, [e1, d]), (arc, on, [e2, d])];
    let mut curve = None;
    for at in [at, [at[1], at[0]]] {
        let body = chamfered(&part, &at, map).unwrap_or_else(|e| panic!("{}: {e:?}", want.name));
        assert!(sampled_warnings(&body).is_empty(), "{}", want.name);
        curve = Some(judge(&body, &want, map, 1e-9));
    }
    curve.unwrap()
}

/// The plane as steep as the cone meets it in a parabola, less steep in an ellipse, and
/// steeper in a hyperbola.
#[test]
fn a_front_and_an_arc_mitre_on_the_conic_their_chamfers_meet_in() {
    for wall in [Wall::Hollow, Wall::Crown] {
        for [e1, e2, d] in [[1.0, 1.0, 1.0], [2.0, 2.0, 2.0], [2.0, 2.0, 0.5]] {
            let c = front_turn(wall, 3.0, [e1, e2, d], None);
            assert!(matches!(c, Curve::Parabola(_)), "{c:?}");
        }
        for [e1, e2, d] in [[2.0, 1.0, 1.0], [1.5, 1.4, 2.0], [2.5, 0.2, 1.0]] {
            let c = front_turn(wall, 3.0, [e1, e2, d], None);
            assert!(matches!(c, Curve::Ellipse(_)), "{c:?}");
        }
        for [e1, e2, d] in [[1.0, 2.0, 1.0], [1.4, 1.5, 2.0], [0.2, 2.5, 1.0]] {
            let c = front_turn(wall, 3.0, [e1, e2, d], None);
            assert!(matches!(c, Curve::Hyperbola(_)), "{c:?}");
        }
    }
}

/// The plate of `851-chamfer-arc-and-top-front-2`: a quarter arc of 21 mm from the front to a
/// tip on the back, which it runs into tangent. The case's own volume is 1e-6 mm^3 under the
/// integral here, the one recorded with solidcore's run 1.5e-5; solidcore's solid has the same counts.
#[test]
fn the_851_plate_has_its_volume_and_counts() {
    let (cx, r, e): (f64, f64, f64) = (62.0 + 1.0 / 6.0, 21.0, 2.0);
    let p = Point2::new;
    let part = prism(vec![
        Segment::line(p(0.0, -r), p(cx - r, -r)),
        Segment::arc(p(cx, -r), p(cx - r, -r), p(cx, 0.0), Sense::Reversed),
        Segment::line(p(cx, 0.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(0.0, -r)),
    ]);
    // the plate `y` from `w - 21` to 0 less the disc of `21 + w` about the arc's centre
    let area = |w: f64| {
        let q = r + w;
        let disc =
            |t: f64| 0.5 * (t * (q * q - t * t).max(0.0).sqrt() + q * q * fmath::asin(t / q));
        (r - w) * cx - (disc(r) - disc(w))
    };
    // in `sqrt(w)`, as the tip runs out with it
    let top = integral(e.sqrt(), |s| 2.0 * s * area(s * s));
    let want = Want {
        name: "851",
        ends: [
            Point3::new(cx - r, -r, H - e),
            Point3::new(cx - ((r + e) * (r + e) - e * e).sqrt(), e - r, H),
        ],
        off: &|p| {
            let w = p.z - (H - e);
            [p.y + r - w, fmath::hypot(p.x - cx, p.y + r) - (r + w)]
        },
        volume: area(0.0) * (H - e) + top,
        vertices: 11,
    };
    let on = plane_at(&part, 2, H);
    let h = r * FRAC_1_SQRT_2;
    let at = [
        (Point3::new(0.5 * (cx - r), -r, H), on, [e, e]),
        (Point3::new(cx - h, h - r, H), on, [e, e]),
    ];
    let body = chamfered(&part, &at, None).unwrap();
    assert!(sampled_warnings(&body).is_empty());
    // `analytic_rail` puts the arc's top rail through the traced foot at its middle, 4.3e-9 mm
    // inside the 23 mm circle; the arc chamfered alone has the same rail. A strip that wide
    // along it is 4e-7 mm^3.
    let c = judge(&body, &want, None, 1e-8);
    assert!((mass(&body) - want.volume).abs() < 1e-6, "{}", mass(&body));
    assert!(matches!(c, Curve::Parabola(_)), "{c:?}");
    assert_eq!((body.faces().count(), body.edges().count()), (8, 17));
}

/// The cone's apex is 2 mm above the top and its chamfer 8 mm deep, so the hyperbola's other
/// branch, on the nappe above the apex, is nearer the crossing on the top than the sharp
/// edge's end is, and inside the box the chamfer's surface is read in. The mitre is the branch
/// with both of the corner's points on it.
#[test]
fn the_mitre_is_the_branch_the_corner_is_on() {
    let [e1, e2, d] = [1.0, 8.0, 8.0];
    let c = front_turn(Wall::Crown, 1.2, [e1, e2, d], None);
    assert!(matches!(c, Curve::Hyperbola(_)), "{c:?}");
    // the other branch: past the apex, where the plane is further out than the cone
    let apex = H + d * (R - e2) / e2;
    let end = Point3::new((fmath::powi(R - e2, 2) - e1 * e1).sqrt(), e1, H);
    let far = Point3::new(R, 0.0, H - d);
    let nearest = (1..4000)
        .filter_map(|i| {
            let z = apex + f64::from(i) * 1e-2;
            let (y, q) = (e1 * (z - (H - d)) / d, (z - apex) * e2 / d);
            (q >= y).then(|| {
                let x = (q * q - y * y).sqrt();
                (Point3::new(x, y, z) - end).length()
            })
        })
        .fold(f64::INFINITY, f64::min);
    assert!(nearest < (far - end).length(), "{nearest}");
}

/// A half disc's straight top edge and its arc, chamfered, turn at both ends of the straight
/// one, and the two mitres are on one conic: the two arms of one branch, the ends on the top
/// nearer each other than either is to its own mitre's other end. Each corner has its own arm.
#[test]
fn each_corner_of_a_half_disc_has_its_own_arm() {
    let r = 3.0;
    let p = Point2::new;
    let part = prism(vec![
        Segment::line(p(-r, 0.0), p(r, 0.0)),
        Segment::arc(p(0.0, 0.0), p(r, 0.0), p(-r, 0.0), Sense::Forward),
    ]);
    for ([e1, e2, d], kind) in [
        ([1.0, 1.5, 1.0], "hyperbola"),
        ([1.4, 1.4, 1.5], "parabola"),
        ([1.6, 1.1, 1.0], "ellipse"),
    ] {
        let area = |w: f64| {
            let (y0, q) = (e1 * w / d, r - e2 * w / d);
            q * q * fmath::acos(y0 / q) - y0 * (q * q - y0 * y0).sqrt()
        };
        let q = r - e2;
        let x = (q * q - e1 * e1).sqrt();
        assert!(2.0 * x < Point3::new(r - x, e1, d).to_vec().length());
        let on = plane_at(&part, 2, H);
        let at = [
            (Point3::new(0.0, 0.0, H), on, [e1, d]),
            (Point3::new(0.0, r, H), on, [e2, d]),
        ];
        for at in [at, [at[1], at[0]]] {
            let body = chamfered(&part, &at, None).unwrap();
            assert!(sampled_warnings(&body).is_empty());
            for side in [1.0, -1.0] {
                let want = Want {
                    name: kind,
                    ends: [
                        Point3::new(side * r, 0.0, H - d),
                        Point3::new(side * x, e1, H),
                    ],
                    off: &|p| {
                        let w = p.z - (H - d);
                        let arm = if side * p.x > 0.0 { 0.0 } else { f64::INFINITY };
                        [
                            p.y - e1 * w / d + arm,
                            fmath::hypot(p.x, p.y) - (r - e2 * w / d),
                        ]
                    },
                    volume: area(0.0) * (H - d) + integral(d, area),
                    vertices: 6,
                };
                let c = judge(&body, &want, None, 1e-9);
                assert!(
                    match kind {
                        "hyperbola" => matches!(c, Curve::Hyperbola(_)),
                        "parabola" => matches!(c, Curve::Parabola(_)),
                        _ => matches!(c, Curve::Ellipse(_)),
                    },
                    "{kind}: {c:?}"
                );
            }
        }
    }
}

/// The arc's top edge and the upright at its end, the wall their shared face: the mitre is on
/// the wall's side of the top, a hyperbola of the cone and the upright's plane. An upright set
/// back `e` on the front and the chord `c` round the wall (pin #25592: a distance on a face
/// that curves in the section is measured along it, as the straight line from the edge to its
/// foot) is the line between those feet; its rail on the front is where the cone's on the top
/// reaches it (`e` from the corner). The wall's foot is that of the point `b` off the front on
/// the circle `rho` from the axis that the front's foot is on.
#[test]
fn an_arc_and_the_upright_at_its_end_mitre_across_the_wall() {
    for (wall, s) in [(Wall::Hollow, 1.0), (Wall::Crown, -1.0)] {
        let part = arc_and_front(wall, 3.0);
        let mid = FRAC_PI_4 / 2.0;
        let arc = Point3::new(R * fmath::cos(mid), R * fmath::sin(mid), H);
        let up = Point3::new(R, 0.0, 0.5 * H);
        let (on, front) = (plane_at(&part, 2, H), plane_at(&part, 1, 0.0));
        for [e, b, d] in [[1.0, 1.0, 1.0], [1.0, 2.0, 0.5], [2.0, 1.0, 1.5]] {
            let xa = R + s * e;
            let rho = fmath::hypot(xa, b);
            // the upright's rail on the wall, and its line from the front's
            let (xp, yp) = (xa * R / rho, b * R / rho);
            let c = fmath::hypot(xp - R, yp);
            let m = (xp - xa) / yp;
            // what the two take where the cone is at `q` from the axis: the strip to `q`, and
            // the upright's part past it, up to where its line is at `q` too
            let taken = |q: f64| {
                let disc = fmath::powi(xa * m, 2) - (1.0 + m * m) * (xa * xa - q * q);
                let y = (-xa * m - s * disc.max(0.0).sqrt()) / (1.0 + m * m);
                let line = xa * y + 0.5 * m * y * y;
                let circle = 0.5 * (y * (q * q - y * y).sqrt() + q * q * fmath::asin(y / q));
                s * (0.5 * FRAC_PI_4 * (q * q - R * R) + line - circle)
            };
            let area = match wall {
                Wall::Hollow => 200.0 - 0.5 * FRAC_PI_4 * R * R,
                Wall::Crown => 0.5 * FRAC_PI_4 * R * R - 4.5,
            };
            let want = Want {
                name: &format!("{wall:?} upright {e} {b} {d}"),
                ends: [Point3::new(xa, 0.0, H), Point3::new(xp, yp, H - d)],
                off: &|p| {
                    [
                        fmath::hypot(p.x, p.y) - (R + s * e * (p.z - (H - d)) / d),
                        (p.x - xa - m * p.y) / fmath::hypot(1.0, m),
                    ]
                },
                volume: area * H - taken(R) * (H - d) - integral(d, |w| taken(R + s * e * w / d)),
                vertices: 11,
            };
            let at = [(arc, on, [e, d]), (up, front, [e, c])];
            for at in [at, [at[1], at[0]]] {
                let body =
                    chamfered(&part, &at, None).unwrap_or_else(|e| panic!("{}: {e:?}", want.name));
                assert!(sampled_warnings(&body).is_empty(), "{}", want.name);
                let c = judge(&body, &want, None, 1e-9);
                assert!(matches!(c, Curve::Hyperbola(_)), "{c:?}");
            }
            // a little more on the front, and the rails reach the top's edge apart, the
            // plane the deeper: it is cut by the top in a line (row `BL22b`, as the pin
            // builds it; `the_arc_and_the_upright_build_whichever_is_deeper` holds the pin's
            // volumes), taking a little more than the meeting chamfers
            let apart = chamfered(
                &part,
                &[(arc, on, [e, d]), (up, front, [e + 1e-3, c])],
                None,
            )
            .unwrap_or_else(|e| panic!("{} apart: {e:?}", want.name));
            let (v, meet) = (mass(&apart), want.volume);
            assert!(
                v < meet && meet - v < 5e-2,
                "{}: {v} against {meet}",
                want.name
            );
        }
    }
}

/// The lens of two discs of radii `a` and `b` whose centres are `c` apart.
fn lens(a: f64, b: f64, c: f64) -> f64 {
    let (x, y) = (
        (c * c + a * a - b * b) / (2.0 * c),
        (c * c + b * b - a * a) / (2.0 * c),
    );
    let h = (a * a - x * x).sqrt();
    a * a * fmath::acos(x / a) + b * b * fmath::acos(y / b) - c * h
}

/// The half over `y = 0` of the lens of two discs of radius 10 about `(-6, 0)` and `(6, 0)`,
/// or (`horn`) of the disc of radius 10 about the z axis less the one of radius 8 about
/// `(12, 0)`, the top's two arcs set back `e1` (the first disc's) and `e2`.
fn arcs_turn(horn: bool, [e1, e2, d]: [f64; 3], within: f64, map: Option<&Map>) -> Curve {
    let p = Point2::new;
    let (c1, c2, r2, s2) = if horn {
        (0.0, 12.0, 8.0, 1.0)
    } else {
        (-6.0, 6.0, 10.0, -1.0)
    };
    let (o1, o2) = (p(c1, 0.0), p(c2, 0.0));
    let c = c2 - c1;
    let cross = |a: f64, b: f64| {
        let x = (c * c + a * a - b * b) / (2.0 * c);
        (c1 + x, (a * a - x * x).sqrt())
    };
    let (kx, ky) = cross(R, r2);
    let k = p(kx, ky);
    let part = prism(if horn {
        vec![
            Segment::line(p(-R, 0.0), p(4.0, 0.0)),
            Segment::arc(o2, p(4.0, 0.0), k, Sense::Reversed),
            Segment::arc(o1, k, p(-R, 0.0), Sense::Forward),
        ]
    } else {
        vec![
            Segment::line(p(-4.0, 0.0), p(4.0, 0.0)),
            Segment::arc(o1, p(4.0, 0.0), k, Sense::Forward),
            Segment::arc(o2, k, p(-4.0, 0.0), Sense::Forward),
        ]
    });
    let radii = |w: f64| (R - e1 * w / d, r2 + s2 * e2 * w / d);
    let area = |w: f64| {
        let (a, b) = radii(w);
        0.5 * if horn {
            PI * a * a - lens(a, b, c)
        } else {
            lens(a, b, c)
        }
    };
    let (tx, ty) = {
        let (a, b) = radii(d);
        cross(a, b)
    };
    let want = Want {
        name: &format!("horn {horn} {e1} {e2} {d}"),
        ends: [Point3::new(kx, ky, H - d), Point3::new(tx, ty, H)],
        off: &|p| {
            let (a, b) = radii(p.z - (H - d));
            [
                fmath::hypot(p.x - c1, p.y) - a,
                fmath::hypot(p.x - c2, p.y) - b,
            ]
        },
        volume: area(0.0) * (H - d) + integral(d, area),
        vertices: 9,
    };
    // each arc's middle on the top, between the corner and its end on `y = 0`
    let on = |c: f64, r: f64, end: f64| {
        let t = 0.5 * (fmath::atan2(ky, kx - c) + end);
        Point3::new(c + r * fmath::cos(t), r * fmath::sin(t), H)
    };
    let (m1, m2) = (on(c1, R, if horn { PI } else { 0.0 }), on(c2, r2, PI));
    let on = plane_at(&part, 2, H);
    let at = [(m1, on, [e1, d]), (m2, on, [e2, d])];
    let mut curve = None;
    for at in [at, [at[1], at[0]]] {
        let body = chamfered(&part, &at, map).unwrap_or_else(|e| panic!("{}: {e:?}", want.name));
        assert_eq!(
            sampled_warnings(&body).is_empty(),
            within < 1e-8,
            "{}",
            want.name
        );
        curve = Some(judge(&body, &want, map, within));
    }
    curve.unwrap()
}

/// Two cones that slope alike meet in a conic: one set back as far as the other.
#[test]
fn two_arcs_as_steep_mitre_on_a_conic() {
    for horn in [false, true] {
        for [e, d] in [[1.0, 1.0], [0.5, 1.5], [1.5, 0.5]] {
            let c = arcs_turn(horn, [e, e, d], 1e-9, None);
            assert!(!matches!(c, Curve::Nurbs(_)), "{c:?}");
        }
    }
}

/// Two that do not have no closed form: the mitre is marched, and the body says it is sampled.
#[test]
fn two_arcs_not_as_steep_are_marched() {
    for horn in [false, true] {
        for [e1, e2, d] in [[1.0, 2.0, 1.0], [1.5, 0.5, 1.0]] {
            let c = arcs_turn(horn, [e1, e2, d], 1e-5, None);
            assert!(matches!(c, Curve::Nurbs(_)), "{c:?}");
        }
    }
}

/// A moved part's chamfers are the moved chamfers, whichever order they are asked in.
#[test]
fn a_mirrored_and_a_turned_part_chamfer_the_same() {
    for m in [rel::mirrored(), rel::turned()] {
        for e in [[1.0, 1.0, 1.0], [2.0, 1.0, 1.0], [1.0, 2.0, 1.0]] {
            for wall in [Wall::Hollow, Wall::Crown] {
                front_turn(wall, 3.0, e, Some(&m));
            }
        }
        arcs_turn(false, [1.0, 1.0, 1.0], 1e-9, Some(&m));
        arcs_turn(true, [1.0, 2.0, 1.0], 1e-5, Some(&m));
    }
}

/// `a` and `b` joined by `op`.
fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The integral of `f` from `lo` to `hi`, for an `f` with square-root ends: the midpoint rule
/// over a parameter that leaves both ends flat.
fn between(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400;
    let h = 1.0 / f64::from(n);
    (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * h;
            let x = t * t * t * (10.0 - 15.0 * t + 6.0 * t * t);
            let d = 30.0 * t * t * (1.0 - t) * (1.0 - t);
            f(lo + (hi - lo) * x) * d * (hi - lo) * h
        })
        .sum()
}

/// What [`ring_turn`] gives and should.
struct Ring {
    body: Result<Brep, InsertError>,
    /// The volume it should have, where its mitre stays on the ring.
    volume: f64,
    /// The mitre's least distance from the bore's axis. It starts 4 from it.
    least: f64,
}

/// A piece of a ball of radius 10: over `z = 2`, past `y = -3`, with a countersunk bore up the
/// z axis. The bore's rim is chamfered to a flat ring at one height, from radius 4 to 7, and
/// the ball's edge on the cut `y = -3` to a cone about the y axis, which leaves the cut at
/// the ring's inner circle. `off` is how far the point over the cone's two feet is from the
/// cut, so a larger one is a larger chamfer. The two chamfers share the ball, about different axes, and
/// turn round the bore's edge on the cut.
fn ring_turn(off: f64) -> Ring {
    let (big, floor, cut, inner, outer): (f64, f64, f64, f64, f64) = (10.0, 2.0, -3.0, 4.0, 7.0);
    let height = (big * big - outer * outer).sqrt();
    // the bore's radius at a height
    let wall = |z: f64| inner + 0.5 * (z - height);
    let doc = Document::default();
    let mm = Length::from_mm;
    let (ex, ez) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let frame = |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap();
    let ball = made::sphere(&frame(Point3::ORIGIN, ex, -ez), mm(big), &doc)
        .unwrap()
        .body;
    let kept = made::block(
        &frame(Point3::new(0.0, cut, floor), ez, ex),
        [mm(20.0); 3],
        &doc,
    )
    .unwrap()
    .body;
    let bore = made::cone(
        &frame(Point3::new(0.0, 0.0, 1.0), ez, -ex),
        [mm(wall(1.0)), mm(wall(12.0))],
        mm(11.0),
        &doc,
    )
    .unwrap()
    .body;
    let part = joined(&ball, &kept, BooleanOp::Intersect);
    let part = joined(&part, &bore, BooleanOp::Subtract);

    // the sizes, each measured on its face from the edge to the chamfer's foot (pin #25592: on
    // the ball, the chord to its foot). The rim, in (distance from the z axis, z), is `t`
    // above the ring, and its chamfer is the ring itself: from the bore's wall at the ring's
    // height out to the ball at radius `outer`
    let t = {
        let (a, b) = (1.25, inner + 2.0 * height);
        let c = inner * inner + height * height - big * big;
        (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a)
    };
    let rim = [inner + 0.5 * t, height + t];
    let rim_back = [
        fmath::hypot(rim[0] - outer, rim[1] - height),
        fmath::hypot(rim[0] - inner, rim[1] - height),
    ];
    // the cut's edge, in (distance from the y axis, y): its chamfer runs from the bore's edge
    // on the cut to the ball on its radius through the point `off` past the cut over it
    let near = (inner * inner - cut * cut + height * height).sqrt();
    let reach = fmath::hypot(near, cut + off);
    let round = (big * big - cut * cut).sqrt();
    // the cone's radius at a `y`, up to its far circle on the ball
    let (far, end) = (near * big / reach, (cut + off) * big / reach);
    let side_back = [fmath::hypot(round - far, cut - end), round - near];
    let cone = |y: f64| near + (far - near) * (y - cut) / (end - cut);

    let sphere = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    // the middle of the one edge whose points are all `on`
    let middle = |on: &dyn Fn(Point3) -> f64| {
        let found: Vec<Point3> = part
            .edges()
            .filter_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let at =
                    |i: i32| curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                (0..=8).all(|i| on(at(i)).abs() < 1e-6).then(|| at(4))
            })
            .collect();
        assert_eq!(found.len(), 1);
        *found.first().unwrap()
    };
    let cuts = [
        (middle(&|p| p.z - rim[1]), sphere, rim_back),
        (
            middle(&|p| (p.y - cut).abs() + (fmath::hypot(p.x, p.z) - round).abs()),
            sphere,
            side_back,
        ),
    ];

    // the section at a height: from the bore out to the cone or the ball, over `y`
    let area = |z: f64| {
        let (w, r) = (wall(z), (big * big - z * z).sqrt());
        let across = |y: f64| {
            let out = if y < end {
                fmath::powi(cone(y), 2) - z * z
            } else {
                r * r - y * y
            };
            out.max(0.0).sqrt() - (w * w - y * y).max(0.0).sqrt()
        };
        let mut at = vec![cut, end, w, r];
        // where the bore is inside the cut, its far side too
        if w < -cut {
            at.push(-w);
        }
        at.sort_by(f64::total_cmp);
        at.iter()
            .zip(at.iter().skip(1))
            .map(|(&lo, &hi)| between(lo, hi, across))
            .sum::<f64>()
    };
    let touches = height + 2.0 * (-cut - inner);
    let least = (0..=1000)
        .map(|i| {
            let y = cut + (end - cut) * f64::from(i) / 1000.0;
            (fmath::powi(cone(y), 2) - height * height + y * y).sqrt()
        })
        .fold(f64::INFINITY, f64::min);
    Ring {
        body: chamfered(&part, &cuts, None),
        volume: between(floor, touches, area) + between(touches, height, area),
        least,
    }
}

/// A flat ring and a cone about another axis (both chamfers of one ball): the cone's climb
/// says nothing of the ring, so a mitre that climbs all along the cone can still cut across
/// the ring's inner circle, over the bore. Where it stays on the ring the part is the one
/// the two cuts leave; where it doesn't, the corner is refused.
#[test]
fn a_mitre_stays_on_the_flat_ring_it_crosses() {
    for off in [1.0, 2.0, 4.0, 4.5] {
        let ring = ring_turn(off);
        assert!(ring.least > 4.0 - 1e-9, "{off}: {}", ring.least);
        let body = ring.body.unwrap();
        let got = mass(&body);
        assert!(
            (got - ring.volume).abs() < 1e-6,
            "{off}: {got}, not {}",
            ring.volume
        );
        let counts = [
            body.faces().count(),
            body.edges().count(),
            body.vertices().count(),
        ];
        assert_eq!(counts, [8, 17, 11], "{off}");
        assert!(sampled_warnings(&body).is_empty(), "{off}");
    }
    for off in [5.0, 6.0] {
        let ring = ring_turn(off);
        assert!(ring.least < 4.0 - 1e-3, "{off}: {}", ring.least);
        assert!(
            matches!(
                ring.body,
                Err(InsertError::CornerSolve {
                    cause: CornerError::Leaves { .. },
                    ..
                })
            ),
            "{off}: {:?}",
            ring.body
        );
    }
}

/// Row `BL22b`: the arc's chamfer (a cone) and the upright's (a plane) on the wall, of one
/// pair of distances as SolidCraft asks them (1 along the top and the upright's face named
/// first, `second` on the other), so their rails reach the top's front edge apart either way
/// round. The deeper is cut by the other's side face, a plane: the cone by the front on a
/// generator, the plane by the top in a line. The pin builds every one (its recorded
/// volumes, `chamfer_sides` on the same part at pin ba1011fe0d with all its fixes, 8 faces,
/// the upright's distance on the wall measured along the wall's circle, #25592); scx builds
/// the same solid to 1e-12 of them. Before the row, the plane the deeper was refused (`Corner`).
#[test]
fn the_arc_and_the_upright_build_whichever_is_deeper() {
    // (wall, second distance, the pin's volumes with the upright's first distance on the
    // front and on the wall)
    let pin = [
        (Wall::Hollow, 0.5, [1602.866224152231, 1602.959392762130]),
        (Wall::Hollow, 1.0, [1598.661456848055, 1598.661456848055]),
        (Wall::Hollow, 2.0, [1591.161926448603, 1590.110660705536]),
        (Wall::Crown, 0.5, [343.374971477020, 343.327922189051]),
        (Wall::Crown, 1.0, [339.162985470830, 339.162985470830]),
        (Wall::Crown, 2.0, [330.880962123371, 330.871975736476]),
    ];
    for (wall, d2, want) in pin {
        let part = arc_and_front(wall, 3.0);
        let mid = FRAC_PI_4 / 2.0;
        let arc = Point3::new(R * fmath::cos(mid), R * fmath::sin(mid), H);
        let up = Point3::new(R, 0.0, 0.5 * H);
        let (on, front) = (plane_at(&part, 2, H), plane_at(&part, 1, 0.0));
        let side = part
            .edge(edge_at(&part, up))
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|&f| f != front)
            .unwrap();
        for (along, want) in [front, side].into_iter().zip(want) {
            let name = format!("{wall:?} {d2} {along:?}");
            let body = chamfered(&part, &[(arc, on, [1.0, d2]), (up, along, [1.0, d2])], None)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let v = mass(&body);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{name}: {v} against {want}"
            );
            assert_eq!(body.faces().count(), 8, "{name}");
        }
    }
}
