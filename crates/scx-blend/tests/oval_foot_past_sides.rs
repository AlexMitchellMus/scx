// Written for solidcorex. Apache-2.0.
//! Row PF10786: an oval boss on a block, its foot rounded so wide that the contact runs out over the
//! block's sides. The round is the one of a wide floor, kept within the block's sides carried on up.
//!
//! The volume it adds is read along the rays square to the foot ([`added`]): the ball's height over
//! the floor, less the boss's own, is a function of the way `s` from the foot alone, and is cut at
//! the side the ray meets. No kernel is asked.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;
use scx_taper::{Corner, Span, Taper};
use scx_testkit::bodies::made;

/// The foot's semi-axes, along x and y.
const OVAL: [f64; 2] = [3.0, 6.0];
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The oval boss 10 high on `z = 0`, its foot in four pieces, its walls leaning in by `lean`
/// degrees (out, where negative).
fn boss(lean: f64) -> Brep {
    let at = [[3.0, 0.0], [0.0, 6.0], [-3.0, 0.0], [0.0, -6.0]].map(|[x, y]| Point2::new(x, y));
    let quarter = |i: usize| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(0.0, OVAL[1]),
        ratio: OVAL[0] / OVAL[1],
        start: at[i],
        end: at[(i + 1) % 4],
        sense: Sense::Forward,
    };
    let resolution = Document::default().resolution();
    let foot = Region::new((0..4).map(quarter).collect(), Vec::new(), resolution).unwrap();
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
    with_cx(Proofs::Prove, |cx| {
        let taper = Taper::new(lean.to_radians(), Corner::Extend);
        let span = Span::new(mm(0.0), mm(10.0));
        scx_taper::extrude(&foot, &frame, span, taper, cx)
            .unwrap()
            .body
    })
}

/// The pieces of the foot: the edges on the ellipse.
fn foot(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                let on = fmath::powi(m.x / OVAL[0], 2) + fmath::powi(m.y / OVAL[1], 2);
                m.z.abs() < 1e-9 && (on - 1.0).abs() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(body: &Brep, r: f64, proofs: Proofs) -> Result<scx_blend::Blended, InsertError> {
    let ask = BlendAsk {
        edges: foot(body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    assert_eq!(ask.edges.len(), 4);
    with_cx(proofs, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
}

/// What the round `r` adds to a boss leaning in by `lean` degrees on a floor `|x|, |y| <= 10`.
///
/// Per step of the ellipse's angle the outline `s` out of the foot is `l + s bend` long. The ball
/// stands on the floor `t` out and touches the wall at `s = from <= 0`; its underside is
/// `r - sqrt(r^2 - (t - s)^2)` high. Both integrals over `s` are in closed form; the sum over the
/// angle is within 3e-8 of an integral over the heights at 2000 steps.
fn added(r: f64, lean: f64) -> f64 {
    let lean = lean.to_radians();
    let (t, tan) = (r * fmath::tan((PI / 2.0 - lean) / 2.0), fmath::tan(lean));
    let from = t - r * fmath::cos(lean);
    let steps = 4000;
    let step = 2.0 * PI / f64::from(steps);
    let ray = |i: i32| {
        let at = step * (f64::from(i) + 0.5);
        let (c, s) = (fmath::cos(at), fmath::sin(at));
        let l = fmath::hypot(OVAL[0] * s, OVAL[1] * c);
        let bend = OVAL[0] * OVAL[1] / (l * l);
        let across = (10.0 - OVAL[0] * c.abs()) * l / (OVAL[1] * c.abs());
        let along = (10.0 - OVAL[1] * s.abs()) * l / (OVAL[0] * s.abs());
        let end = t.min(across).min(along);
        let (a, b) = (t - end, t - from);
        let high = |w: f64| (r * r - w * w).max(0.0).sqrt();
        let part = |w: f64| (w * high(w) + r * r * fmath::asin((w / r).min(1.0))) / 2.0;
        let disc = part(b) - part(a);
        let mut area = r * (end - from) - disc;
        let mut moment = r * (end * end - from * from) / 2.0 - t * disc
            + (fmath::powi(high(a), 3) - fmath::powi(high(b), 3)) / 3.0;
        if tan > 0.0 {
            // the boss's own height over the inside of its foot
            area -= from * from / (2.0 * tan);
            moment -= fmath::powi(from, 3) / (3.0 * tan);
        }
        (l * area + bend * moment) * step
    };
    (0..steps).map(ray).sum()
}

/// The volume of `body`, a solid the full check finds nothing against in the mode it was made in.
fn checked(body: &Brep, proofs: Proofs) -> f64 {
    with_cx(proofs, |cx| {
        let report = scx_check::check(body, cx, Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{report:?}"
        );
    });
    vol(body)
}

/// At 5 the contact is past the two sides near the oval's tips, at 9 past all four and the boss is
/// in the middle of a floor of which only the corners are left.
#[test]
fn an_oval_foot_is_rounded_past_the_blocks_sides() {
    let cube = block([-10.0, -10.0, -20.0], [20.0; 3]);
    for (lean, r, floor) in [(0.0, 5.0, 2), (5.0, 6.5, 2), (0.0, 9.0, 4)] {
        let body = joined(&cube, &boss(lean));
        for proofs in BOTH {
            let made = rounded(&body, r, proofs).unwrap();
            let out = &made.done.body;
            let (got, want) = (checked(out, proofs) - vol(&body), added(r, lean));
            assert!(
                (got - want).abs() < 1e-4,
                "{lean} {r} {proofs:?}: {got} {want}"
            );
            // the four rounds, what is left of the floor, the boss's top and walls, the sides and
            // the bottom
            assert_eq!(out.faces().count(), 4 + floor + 5 + 5, "{lean} {r}");
            assert_eq!(made.made.len(), 4);
            // the slab and the cut are the blend's own affair: nothing is told of an operand
            let changes = &made.done.changes;
            let of = changes.faces.created.iter().flat_map(|(_, o)| o.iter());
            assert!(of.clone().count() > 0);
            assert!(!of.into_iter().any(|o| matches!(o, Origin::Operand(..))));
        }
    }
}

/// At 7 the straight boss's contact touches the two sides at `x = 10` and does not cross them.
#[test]
fn a_contact_that_touches_a_side_is_no_end() {
    let body = joined(&block([-10.0, -10.0, -20.0], [20.0; 3]), &boss(0.0));
    for proofs in BOTH {
        let made = rounded(&body, 7.0, proofs).unwrap();
        let (got, want) = (
            checked(&made.done.body, proofs) - vol(&body),
            added(7.0, 0.0),
        );
        assert!((got - want).abs() < 1e-4, "{proofs:?}: {got} {want}");
    }
}

/// The body as NURBS faces, the block's among them: read as the planes they are.
#[test]
fn a_floor_that_is_a_net_is_the_plane_it_is() {
    let body = joined(&block([-10.0, -10.0, -20.0], [20.0; 3]), &boss(5.0));
    let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    for proofs in BOTH {
        let made = rounded(&net, 6.5, proofs).unwrap();
        let (got, want) = (
            checked(&made.done.body, proofs) - vol(&body),
            added(6.5, 5.0),
        );
        assert!((got - want).abs() < 1e-4, "{proofs:?}: {got} {want}");
    }
}

/// At 4 it touches the other two sides and is past none: the foot is on its floor, a net that is not
/// read as a plane too, and is rounded there.
#[test]
fn a_contact_that_only_touches_sides_is_on_the_floor() {
    let body = joined(&block([-10.0, -10.0, -20.0], [20.0; 3]), &boss(0.0));
    let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let doc = Document::default();
    for proofs in BOTH {
        let ask = BlendAsk {
            edges: foot(&net),
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        };
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(&net, &[ask], &BlendOptions::default(), &mut cx).unwrap();
        let (got, want) = (
            checked(&made.done.body, proofs) - vol(&body),
            added(4.0, 0.0),
        );
        assert!((got - want).abs() < 1e-4, "{proofs:?}: {got} {want}");
    }
}

/// The block's side is 1 deep, and a wider foot plate stands out under it: the plate stays as it
/// is.
#[test]
fn what_stands_out_under_the_floor_stays() {
    let plate = block([-15.0, -15.0, -5.0], [30.0, 30.0, 4.0]);
    let step = block([-10.0, -10.0, -1.0], [20.0, 20.0, 1.0]);
    let body = joined(&joined(&plate, &step), &boss(5.0));
    for proofs in BOTH {
        let made = rounded(&body, 6.5, proofs).unwrap();
        let (got, want) = (
            checked(&made.done.body, proofs) - vol(&body),
            added(6.5, 5.0),
        );
        assert!((got - want).abs() < 1e-4, "{proofs:?}: {got} {want}");
    }
}

/// Where the block's sides carried on up do not bound the round alone, it is refused: a post beside
/// the block, which the round would run into past the side; and a boss that widens out over the
/// block's sides, which the cut would take from.
#[test]
fn a_part_past_the_side_is_never_cut() {
    let cube = block([-10.0, -10.0, -20.0], [20.0; 3]);
    let beside = joined(
        &block([-10.0, -13.0, -20.0], [20.0, 30.0, 5.0]),
        &block([-3.0, 11.0, -16.0], [6.0, 2.0, 26.0]),
    );
    let post = joined(&joined(&cube, &beside), &boss(5.0));
    let wide = joined(&cube, &boss(-30.0));
    for body in [post, wide] {
        for proofs in BOTH {
            let refused = rounded(&body, 6.5, proofs);
            assert!(
                refused.is_err(),
                "{proofs:?}: {}",
                vol(&refused.unwrap().done.body) - vol(&body)
            );
        }
    }
}
