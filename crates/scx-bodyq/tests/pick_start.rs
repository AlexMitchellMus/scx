// Written for solidcorex. Apache-2.0.
//! `pick` (ray) beside the ray's start: the ray is a half-line, so what lies behind its start is
//! as far from it as from the start itself, and an edge, a face or a vertex is a hit where that
//! distance is within the aperture and nowhere else. Judged against distances sampled along each
//! edge and along the ray, whose steps bound what they can miss.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::common;

use scx_bodyq::{BodyqError, BodyqUnsupported, RayPicked, pick, pick_at};
use scx_brep::{Brep, Document, Edge, EdgeShape, Entity, EntityKind};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::wire;

/// More than any coincidence of these bodies.
const CLEAR: f64 = 1e-4;

fn ray(b: &Brep, o: Point3, d: Vec3, want: EntityKind, a: f64) -> Vec<RayPicked> {
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    pick(b, o, d, want, Length::from_mm(a), &mut w, &stop).unwrap()
}

/// What a ray up from the origin picks of the one edge `curve` over `[from, to]`.
fn up(curve: &Curve, [from, to]: [f64; 2], aperture: f64) -> Vec<RayPicked> {
    let over = Extent1d::new(from, to).unwrap();
    let body = wire(curve, over, &Document::default()).unwrap();
    ray(&body, Point3::ORIGIN, Vec3::Z, EntityKind::Edge, aperture)
}

/// A circle in the plane y = 0 about `(0, 0, z)`, its parameter from its lowest place.
fn hoop(z: f64, radius: f64) -> Curve {
    let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Y, -Vec3::Z).unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(radius), Sense::Forward).unwrap())
}

/// The distance from `q` to the ray from `o` along the unit `d`.
fn off(o: Point3, d: Vec3, q: Point3) -> f64 {
    let w = q - o;
    (w - d * w.dot(d).max(0.0)).length()
}

/// An edge that comes within the aperture from behind the start and goes back there, never as far
/// from the ray's own line as the aperture: circles narrower than it, their ends out of its reach.
#[test]
fn an_edge_that_comes_from_behind_the_start_and_goes_back_is_picked_there() {
    for radius in [0.2, 0.5, 0.9, 0.99, 1.0, 1.3, 7.0] {
        for (gap, hit) in [(0.3, true), (0.95, true), (1.05, false)] {
            let whole = [0.0, core::f64::consts::TAU];
            let hits = up(&hoop(-gap - radius, radius), whole, 1.0);
            assert_eq!(hits.len(), usize::from(hit), "{radius} {gap}: {hits:?}");
            for h in hits {
                assert_eq!(h.depth, 0.0);
                assert!((h.distance - gap).abs() < 1e-9, "{radius}: {h:?}");
            }
        }
    }
}

/// The least distance from the ray to `edge` lies in the range given: the least of its distances
/// at places along it, less half the step between two.
fn to_edge(edge: Edge<'_>, o: Point3, d: Vec3) -> Option<[f64; 2]> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at = |k: u32| {
        let f = f64::from(k) / 4000.0;
        curve.point(interval.min() + f * (interval.max() - interval.min()))
    };
    let places: Vec<Point3> = (0..=4000).map(at).collect();
    let step = places.windows(2).map(|w| w[0].distance(w[1]));
    let step = step.fold(0.0, f64::max);
    let least = places.iter().map(|&q| off(o, d, q));
    let least = least.fold(f64::INFINITY, f64::min);
    // An arc is a little longer than its chord.
    Some([least - 0.51 * step, least])
}

/// Numbers in [-1, 1) that are the same on every run.
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        #[allow(clippy::cast_precision_loss)]
        let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 52) as f64;
        unit - 1.0
    }

    fn vector(&mut self) -> Vec3 {
        Vec3::new(self.next(), self.next(), self.next())
    }
}

/// The one primitive called `name`, or its NURBS twin.
fn primitive(name: &str, twin: bool) -> Brep {
    let mut all = common::primitives().into_iter();
    let (_, body, _) = all.find(|p| p.0 == name).unwrap();
    if twin {
        common::nurbs_twin(&body)
    } else {
        body
    }
}

/// Every primitive in every frame, and its NURBS twin.
fn bodies() -> Vec<(String, Brep)> {
    let all = common::primitives().into_iter();
    all.flat_map(|(name, body, _)| {
        let twin = common::nurbs_twin(&body);
        [(format!("{name}, NURBS"), twin), (name, body)]
    })
    .collect()
}

/// Rays that start near an edge of `body`, any way they point, each with an aperture.
fn starts(body: &Brep, draws: &mut Draws, each: usize) -> Vec<(Point3, Vec3, f64)> {
    let mut out = Vec::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        for _ in 0..each {
            let f = 0.5 + 0.5 * draws.next();
            let q = curve.point(interval.min() + f * (interval.max() - interval.min()));
            let o = q + draws.vector() * 1.2;
            let d = draws.vector();
            out.push((o, d * (1.0 / d.length()), 1.0 + draws.next()));
        }
    }
    out
}

#[test]
fn the_edges_picked_are_those_within_the_aperture_of_the_half_line() {
    let mut draws = Draws(1);
    let (mut held, mut out, mut wrong) = (0, 0, Vec::new());
    for (name, body) in bodies() {
        for (o, d, a) in starts(&body, &mut draws, 60) {
            let hits = ray(&body, o, d, EntityKind::Edge, a);
            for edge in body.edges() {
                let Some([low, high]) = to_edge(edge, o, d) else {
                    continue;
                };
                let got = hits.iter().any(|h| h.entity == Entity::Edge(edge.id()));
                if high < a && !got {
                    wrong.push(format!("{name}: missed at {high}, {a}: {o:?} {d:?}"));
                } else if low > a + CLEAR && got {
                    wrong.push(format!("{name}: picked at {low}, {a}: {o:?} {d:?}"));
                }
                held += usize::from(high < a);
                out += usize::from(low > a + CLEAR);
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} {:#?}",
        wrong.len(),
        &wrong[..wrong.len().min(12)]
    );
    assert!(held > 1000 && out > 1000, "{held} {out}");
}

/// The faces by their distances from places along the ray ([`pick_at`]), a step apart.
#[test]
fn the_faces_picked_are_those_within_the_aperture_of_the_half_line() {
    const STEP: f64 = 0.05;
    let mut draws = Draws(2);
    let (mut held, mut out, mut wrong) = (0, 0, Vec::new());
    let (mut asked, mut undecided) = (0, Vec::new());
    for (name, body) in bodies() {
        for (o, d, a) in starts(&body, &mut draws, 4) {
            let (mut w, stop) = (Budget::unlimited(), Stop::new());
            let hits = pick(
                &body,
                o,
                d,
                EntityKind::Face,
                Length::from_mm(a),
                &mut w,
                &stop,
            );
            let hits = match hits {
                Ok(hits) => hits,
                // A box the certified search of a NURBS face cannot prove is refused by name.
                Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided { at }))
                    if name.ends_with("NURBS") =>
                {
                    undecided.push(format!("{name}: {at:?}: {o:?} {d:?}, {a}"));
                    continue;
                }
                Err(e) => panic!("{name}: {e:?}: {o:?} {d:?}, {a}"),
            };
            asked += 1;
            let places: Vec<Point3> = (0..300).map(|k| o + d * (STEP * f64::from(k))).collect();
            let far = Length::from_mm(100.0);
            let (mut w, stop) = (Budget::unlimited(), Stop::new());
            let rows = pick_at(&body, &places, EntityKind::Face, far, &mut w, &stop).unwrap();
            for face in body.faces() {
                let id = Entity::Face(face.id());
                let high = rows.iter().flatten().filter(|h| h.entity == id);
                let high = high.map(|h| h.distance).fold(f64::INFINITY, f64::min);
                let low = high - 0.5 * STEP;
                let got = hits.iter().any(|h| h.entity == id);
                if high < a && !got {
                    wrong.push(format!("{name}: missed at {high}, {a}: {o:?} {d:?}"));
                } else if low > a + CLEAR && got {
                    wrong.push(format!("{name}: picked at {low}, {a}: {o:?} {d:?}"));
                }
                held += usize::from(high < a);
                out += usize::from(low > a + CLEAR);
            }
        }
    }
    // One ray in seven is not decided at a NURBS face, the same ones as before the ray's start was
    // looked at.
    assert!(undecided.len() * 6 < asked, "{asked} {undecided:#?}");
    assert!(
        wrong.is_empty(),
        "{} {:#?}",
        wrong.len(),
        &wrong[..wrong.len().min(12)]
    );
    assert!(held > 100 && out > 100, "{held} {out}");
}

/// The face `which` of `body` is within the aperture `a` of the ray's start but nearer to the ray
/// further along, at an edge: the nearer place is picked, not the start.
fn picked_past_its_start(body: &Brep, which: usize, (o, d): ([f64; 3], [f64; 3]), a: f64) {
    const STEP: f64 = 0.001;
    let (o, d) = (Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2]));
    let face = Entity::Face(body.faces().nth(which).unwrap().id());
    let along: Vec<Point3> = (0..2000).map(|k| o + d * (STEP * f64::from(k))).collect();
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    let far = Length::from_mm(10.0);
    let rows = pick_at(body, &along, EntityKind::Face, far, &mut w, &stop).unwrap();
    let far_off: Vec<f64> = rows
        .iter()
        .map(|row| row.iter().find(|h| h.entity == face).unwrap().distance)
        .collect();
    let least = far_off.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(least + 0.02 < far_off[0] && far_off[0] < a, "{least}");
    let hits = ray(body, o, d, EntityKind::Face, a);
    let hit = hits.iter().find(|h| h.entity == face).unwrap();
    assert!(hit.distance < least + CLEAR, "{least} {hit:?}");
    assert!(hit.distance > least - STEP, "{least} {hit:?}");
}

/// The aperture is wider than the torus's tube can grow, so no offset surface says where the ray
/// dips toward it.
#[test]
fn a_torus_is_not_picked_at_the_start_where_its_edge_is_nearer() {
    picked_past_its_start(
        &primitive("torus turned", false),
        0,
        (
            [
                4.791_035_452_527_568,
                -0.987_412_782_929_838_3,
                -0.589_914_006_754_866_7,
            ],
            [
                -0.881_085_654_569_415_3,
                0.217_271_956_274_515_18,
                0.420_096_377_428_596_9,
            ],
        ),
        1.999_61,
    );
}

#[test]
fn a_nurbs_face_is_not_picked_at_the_start_where_its_edge_is_nearer() {
    picked_past_its_start(
        &primitive("cylinder turned", true),
        1,
        (
            [
                2.850_620_838_929_973_6,
                -3.364_835_607_852_125_3,
                3.191_337_915_512_543,
            ],
            [
                -0.704_310_572_856_786,
                0.683_142_591_413_108_1,
                -0.193_035_791_395_090_92,
            ],
        ),
        1.800_62,
    );
    picked_past_its_start(
        &primitive("block turned", true),
        1,
        (
            [
                6.817_811_814_557_283,
                -3.543_727_193_965_330_5,
                1.870_672_401_499_050_6,
            ],
            [
                -0.971_235_808_615_509_8,
                -0.228_157_472_192_215_47,
                0.068_155_498_280_293_55,
            ],
        ),
        1.531_62,
    );
}
