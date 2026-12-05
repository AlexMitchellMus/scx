// Written for solidcorex. Apache-2.0.
//! The pin's #18411 tests (`tangent_rollover.rs`: `both_pocket_rims_roll_onto_their_floor_rounds_in_one_fillet`,
//! `the_pocket_rim_area_oracle_agrees_with_a_polygon`,
//! `pocket_rim_rounds_meeting_another_round_build_valid_or_are_refused`): a block with a
//! pocket cut into its top, the pocket's two floor edges along `z` rounded 3, each wall
//! keeping a 1 wide flat above its floor round, which runs on into it tangentially. A rim
//! round of 2.5 reaches past the flat, so it rolls over the flat's smooth lower edge onto the
//! floor round the whole length (row `PF80`). The wall and the top are planes, so the
//! roll is proved in closed form (`tangent_roll::prismatic_off`, the pin's lone-straight
//! closed form); both rims in one blend take the same route (the pin's `round_apart`). The
//! volume is the input's less the section [`pocket_rim_area`] along the pocket's 11.8 per
//! rim, by Green's theorem over the section's lines and arcs.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(at(lo), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    made::block(&frame, size.map(mm), &doc).unwrap().body
}

/// The edge through `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 480.0;
                (curve.point(t) - at(p)).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-6, "no edge at {p:?}: {d}");
    e
}

fn round(b: &Brep, edges: &[EdgeId], radii: &[f64]) -> Result<Brep, scx_blend::InsertError> {
    let doc = Document::default();
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(radii)
        .map(|(&e, &r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    blend(b, &asks, &mut PlainCx::new().cx(&doc)).map(|got| got.done.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut plain.cx(&doc), Contacts::Refused).unwrap();
}

/// The pin's `pocket_with_floor_rounds`: the block `[1.5, 58] x [0, 10] x [0, 27.5]` less the
/// pocket `[12.8, 41] x [6, 11] x [7.4, 19.2]`, its floor edges along `z` (at `x = 12.8` and
/// `x = 41`, `y = 6`) rounded 3.
fn pocket_with_floor_rounds() -> Brep {
    let doc = Document::default();
    let block = boxed([1.5, 0.0, 0.0], [56.5, 10.0, 27.5]);
    let pocket = boxed([12.8, 6.0, 7.4], [28.2, 5.0, 11.8]);
    let b = boolean(
        &block,
        &pocket,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let floor: Vec<EdgeId> = [12.8, 41.0]
        .iter()
        .map(|&x| edge_at(&b, [x, 6.0, 13.3]))
        .collect();
    round(&b, &floor, &[3.0; 2]).unwrap()
}

/// The section area a rim round `r` takes past the 1 wide flat (the pin's `pocket_rim_area`):
/// in the wall's frame (the wall `x = 0`, the top `y = 0`, the material `x > 0, y < 0`), the
/// floor round's centre is `(-3, -1)` and the ball's `(c, -r)`, `(c + 3)^2 + (1 - r)^2 =
/// (3 + r)^2`; the region bounded by the top from the wall to the ball's contact `(c, 0)`, the
/// ball to its contact on the floor round, the floor round up to the flat's end `(0, -1)` and
/// the flat.
fn pocket_rim_area(r: f64) -> f64 {
    let c = ((3.0 + r) * (3.0 + r) - (r - 1.0) * (r - 1.0)).sqrt() - 3.0;
    let to_floor = fmath::atan2(-1.0 + r, -3.0 - c);
    let floor_contact = (
        -3.0 - 3.0 * fmath::cos(to_floor),
        -1.0 - 3.0 * fmath::sin(to_floor),
    );
    let on_floor = fmath::atan2(floor_contact.1 + 1.0, floor_contact.0 + 3.0);
    let arc = |cx: f64, cy: f64, rad: f64, from: f64, to: f64| {
        0.5 * (rad * rad * (to - from) + cx * rad * (fmath::sin(to) - fmath::sin(from))
            - cy * rad * (fmath::cos(to) - fmath::cos(from)))
    };
    let ball_to = fmath::atan2(floor_contact.1 + r, floor_contact.0 - c).rem_euclid(2.0 * PI);
    let total = arc(c, -r, r, PI / 2.0, ball_to) + arc(-3.0, -1.0, 3.0, on_floor, 0.0);
    total.abs()
}

/// The pin's `assert_pocket_rims_round`: the rims along `z` of the walls at `xs` rounded 2.5 in
/// one blend: built, sound, the input's face, edge and vertex counts (each rim's round takes its
/// wall's flat), each round the cylinder of radius 2.5 along `z` about `(41 + c, 7.5)` or `(12.8 - c, 7.5)`,
/// and the volume the input's less [`pocket_rim_area`] along 11.8 for each.
fn assert_pocket_rims_round(xs: &[f64]) {
    let r = 2.5;
    let b = pocket_with_floor_rounds();
    let before = vol(&b);
    let rims: Vec<EdgeId> = xs.iter().map(|&x| edge_at(&b, [x, 10.0, 13.3])).collect();
    let got = round(&b, &rims, &vec![r; xs.len()]).unwrap_or_else(|e| panic!("{xs:?}: {e:?}"));
    sound(&got);
    let counts = |x: &Brep| (x.faces().count(), x.edges().count(), x.vertices().count());
    assert_eq!(
        counts(&got),
        counts(&b),
        "rims {xs:?}: faces, edges, vertices"
    );
    let c = ((3.0 + r) * (3.0 + r) - (r - 1.0) * (r - 1.0)).sqrt() - 3.0;
    for &x in xs {
        let axis_x = if x > 20.0 { x + c } else { x - c };
        let rounds = got
            .faces()
            .filter(|f| match f.surface() {
                Surface::Cylinder(cyl) => {
                    let (o, z) = (cyl.frame().origin(), *cyl.frame().z());
                    (cyl.radius().mm() - r).abs() < 1e-9
                        && {
                            let (dx, dy) = (o.x - axis_x, o.y - (10.0 - r));
                            (dx * dx + dy * dy).sqrt() < 1e-9
                        }
                        && (z.x * z.x + z.y * z.y).sqrt() < 1e-9
                }
                _ => false,
            })
            .count();
        assert_eq!(rounds, 1, "rims {xs:?}: the round's cylinder at x {x}");
    }
    let expected = before - xs.len() as f64 * 11.8 * pocket_rim_area(r);
    let v = vol(&got);
    assert!(
        (v - expected).abs() < 1e-6,
        "rims {xs:?}: volume {v}, expected {expected}"
    );
}

/// The pin's #18411: R2.5 on either rim along `z` of the pocket alone, and on both in one
/// blend. The 1 wide flat under each rim is narrower than the ball reaches, so each round
/// rolls over the flat's smooth lower edge onto the floor round, the whole length.
/// Each rolled round runs out at the pocket's end walls (row `PF1186`): the end wall's plane,
/// continued past the wall it shares the corner with, cuts it.
#[test]
fn both_pocket_rims_roll_onto_their_floor_rounds_in_one_fillet() {
    assert_pocket_rims_round(&[41.0]);
    assert_pocket_rims_round(&[12.8]);
    assert_pocket_rims_round(&[41.0, 12.8]);
}

/// The pin's oracle check: [`pocket_rim_area`] against a fine polygon of the same boundary.
#[test]
fn the_pocket_rim_area_oracle_agrees_with_a_polygon() {
    for r in [1.5_f64, 2.0, 2.5, 3.0] {
        let c = ((3.0 + r) * (3.0 + r) - (r - 1.0) * (r - 1.0)).sqrt() - 3.0;
        let ball = (c, -r);
        let to_floor = fmath::atan2(ball.1 + 1.0, ball.0 + 3.0);
        let contact = (
            -3.0 + 3.0 * fmath::cos(to_floor),
            -1.0 + 3.0 * fmath::sin(to_floor),
        );
        let (from, to) = (
            PI / 2.0,
            fmath::atan2(contact.1 - ball.1, contact.0 - ball.0).rem_euclid(2.0 * PI),
        );
        let mut pts = vec![(0.0, -1.0), (0.0, 0.0)];
        let n = 20000;
        for i in 0..=n {
            let t = from + (to - from) * f64::from(i) / f64::from(n);
            pts.push((ball.0 + r * fmath::cos(t), ball.1 + r * fmath::sin(t)));
        }
        for i in 1..n {
            let t = to_floor + (0.0 - to_floor) * f64::from(i) / f64::from(n);
            pts.push((-3.0 + 3.0 * fmath::cos(t), -1.0 + 3.0 * fmath::sin(t)));
        }
        let mut twice = 0.0;
        for (i, p) in pts.iter().enumerate() {
            let q = pts[(i + 1) % pts.len()];
            twice += p.0 * q.1 - q.0 * p.1;
        }
        let polygon = twice.abs() / 2.0;
        let closed = pocket_rim_area(r);
        assert!(
            (polygon - closed).abs() < 1e-6,
            "r {r}: {polygon} vs {closed}"
        );
    }
}

/// The pin's controls for #18411: a rim rounded 2.5 with a round that meets it, at its edge (a
/// rim along `x`, 2.5 or 1) or on a face it may roll off or onto (the floor round's end arc at
/// `z = 7.4`, 1). The pin refuses each; the check here, as there, is that none builds an
/// unsound body.
#[test]
fn pocket_rim_rounds_meeting_another_round_build_sound_or_are_refused() {
    let arc = [38.0 + 3.0 * FRAC_1_SQRT_2, 9.0 - 3.0 * FRAC_1_SQRT_2, 7.4];
    let cases: [(&[[f64; 3]], &[f64]); 4] = [
        (
            &[[41.0, 10.0, 13.3], [12.8, 10.0, 13.3], [26.9, 10.0, 7.4]],
            &[2.5; 3],
        ),
        (&[[41.0, 10.0, 13.3], [26.9, 10.0, 19.2]], &[2.5, 1.0]),
        (&[[41.0, 10.0, 13.3], arc], &[2.5, 1.0]),
        (
            &[[41.0, 10.0, 13.3], [12.8, 10.0, 13.3], arc],
            &[2.5, 2.5, 1.0],
        ),
    ];
    let b = pocket_with_floor_rounds();
    for (points, radii) in cases {
        let edges: Vec<EdgeId> = points.iter().map(|&p| edge_at(&b, p)).collect();
        if let Ok(got) = round(&b, &edges, radii) {
            sound(&got);
        }
    }
}
