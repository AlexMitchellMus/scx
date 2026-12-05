// Written for solidcorex. Apache-2.0.
//! The pin's slot roots beside a hole's seam (SolidCraft #18830, #19242): a block with a
//! blind hole whose cylinder's seam runs along `x > 0`, and radial slots cut to the hole's
//! floor. A slot side a few degrees past the seam leaves a strip of wall narrower than the
//! ball reaches, so its root's round rolls over the seam onto the rest of the wall (row
//! `PF80`), decided in closed form ([`scx_blend`]'s `prismatic_off`: a plane and a cylinder
//! on an axis it holds). Each round is then the exact cylinder about its ball's centre, and
//! each takes `root_area` of the section along the hole's depth.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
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

/// The hole's radius, the slots' width and the heights of the hole's floor and the block's
/// top.
const HOLE_R: f64 = 2.94;
const SLOT_W: f64 = 1.0;
const HOLE_FLOOR: f64 = 4.4;
const BLOCK_TOP: f64 = 8.0;
/// The rounds' radius.
const R: f64 = 0.5;

/// The world frame moved to `(x, y, z)`.
fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn sq(x: f64) -> f64 {
    x * x
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn subtract(a: &Brep, b: &Brep, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The pin's `slotted_hole`: a block 20 x 20 x 8 with a blind hole of radius 2.94 down to
/// `z = 4.4` (its cylinder's seam along `x > 0`), and a radial slot 1 wide cut to the hole's
/// floor at each angle of `slots` (degrees from x), each reaching 0.5 past the hole with a
/// round end. A slot at 14.8 degrees has its sides at 5 and 24.6 degrees on the hole's wall,
/// so the seam leaves a strip of wall 0.26 wide (5 degrees) beside the slot.
fn slotted_hole(slots: &[f64]) -> Brep {
    let doc = Document::default();
    let block = made::block(
        &at(-10.0, -10.0, 0.0),
        [mm(20.0), mm(20.0), mm(BLOCK_TOP)],
        &doc,
    )
    .unwrap()
    .body;
    let hole = made::cylinder(&at(0.0, 0.0, HOLE_FLOOR), mm(HOLE_R), mm(4.0), &doc)
        .unwrap()
        .body;
    let mut b = subtract(&block, &hole, doc);
    for &deg in slots {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        let pt =
            |along: f64, across: f64| Point2::new(along * c - across * s, along * s + across * c);
        let reach = HOLE_R + 0.5;
        let h = SLOT_W / 2.0;
        let segs = vec![
            Segment::line(pt(0.0, -h), pt(reach, -h)),
            Segment::arc(pt(reach, 0.0), pt(reach, -h), pt(reach, h), Sense::Forward),
            Segment::line(pt(reach, h), pt(0.0, h)),
            Segment::line(pt(0.0, h), pt(0.0, -h)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let slot = made::extrude(
            &region,
            &at(0.0, 0.0, HOLE_FLOOR),
            Span::new(mm(0.0), mm(4.0)),
            &doc,
        )
        .unwrap()
        .body;
        b = subtract(&b, &slot, doc);
    }
    b
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The edges where the slot at `deg` meets the hole's wall, on its side at `+0.5` across and
/// at `-0.5`.
fn slot_roots(b: &Brep, deg: f64) -> [EdgeId; 2] {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let along = (HOLE_R * HOLE_R - SLOT_W * SLOT_W / 4.0).sqrt();
    let mid = (HOLE_FLOOR + BLOCK_TOP) / 2.0;
    [SLOT_W / 2.0, -SLOT_W / 2.0].map(|across| {
        edge_at(
            b,
            Point3::new(along * c - across * s, along * s + across * c, mid),
        )
    })
}

/// The section area a round `r` takes where a slot's side (a plane `h` from the slot's middle)
/// meets the hole's wall (a circle of radius `big_r`, the material outside it): the ball's
/// centre is `r` from the side, into the material, and `big_r + r` from the hole's axis; the
/// area is the triangle of the corner and the ball's two contacts, less the ball's segment and
/// the hole's segment between them.
fn root_area(big_r: f64, r: f64, h: f64) -> f64 {
    let corner = ((big_r * big_r - h * h).sqrt(), h);
    let centre = ((sq(big_r + r) - sq(h + r)).sqrt(), h + r);
    let on_side = (centre.0, h);
    let on_hole = (
        centre.0 * big_r / (big_r + r),
        centre.1 * big_r / (big_r + r),
    );
    let triangle = ((on_side.0 - corner.0) * (on_hole.1 - corner.1)
        - (on_hole.0 - corner.0) * (on_side.1 - corner.1))
        .abs()
        / 2.0;
    let segment = |rad: f64, p: (f64, f64), q: (f64, f64)| {
        let chord = fmath::hypot(p.0 - q.0, p.1 - q.1);
        let angle = 2.0 * fmath::asin(chord / (2.0 * rad));
        rad * rad / 2.0 * (angle - fmath::sin(angle))
    };
    triangle - segment(r, on_side, on_hole) - segment(big_r, on_hole, corner)
}

/// The angle on the hole's wall between a slot's middle and its side, in degrees.
fn slot_half_angle() -> f64 {
    fmath::asin(SLOT_W / 2.0 / HOLE_R).to_degrees()
}

fn run(body: &Brep, edges: Vec<EdgeId>) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The cylinders of radius `R` along z about `(x, y)` in `b`.
fn rounds_about(b: &Brep, x: f64, y: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) if (c.radius().mm() - R).abs() < 1e-9 => {
                let (o, a) = (c.frame().origin(), c.frame().z());
                fmath::hypot(o.x - x, o.y - y) < 1e-9 && fmath::hypot(a.x, a.y) < 1e-9
            }
            _ => false,
        })
        .count()
}

/// The roots of every slot of `slots` in `b`, in order.
fn roots_of(b: &Brep, slots: &[f64]) -> Vec<EdgeId> {
    slots.iter().flat_map(|&deg| slot_roots(b, deg)).collect()
}

/// The blend of `edges` is refused because the ball has no room: the pin's `NoRoom`, here
/// `TooLarge` with the size that fits, smaller than the asked radius.
fn no_room(result: Result<Blended, InsertError>, what: &str) {
    match result {
        Err(InsertError::TooLarge { fits, .. }) if fits < R => {}
        other => panic!("{what}: {:?}", other.map(|_| "built")),
    }
}

/// The pin's #18830: R0.5 on both edges where a slot meets the hole, in one fillet, the slot's
/// side at 5 degrees past the hole's seam. The 0.26 wide strip of wall between that side and
/// the seam is narrower than the ball reaches, so that round rolls over the seam onto the rest
/// of the wall, the whole length. The rounds are apart (the slot's two sides), each takes
/// [`root_area`] along the hole's depth, and each is a cylinder of radius 0.5 along z about
/// its ball's centre. Both slants (the strip on either side of the seam).
#[test]
fn slot_roots_beside_a_hole_s_seam_round_in_one_fillet() {
    for deg in [14.8, -14.8] {
        let b = slotted_hole(&[deg]);
        let before = vol(&b);
        let got = run(&b, roots_of(&b, &[deg]))
            .unwrap_or_else(|e| panic!("slot at {deg}: {e:?}"))
            .done
            .body;
        sound(&got);
        let want = before - 2.0 * (BLOCK_TOP - HOLE_FLOOR) * root_area(HOLE_R, R, SLOT_W / 2.0);
        let v = vol(&got);
        assert!(
            (v - want).abs() < 1e-6,
            "slot at {deg}: volume {v}, the closed form {want}"
        );
        let along = (sq(HOLE_R + R) - sq(SLOT_W / 2.0 + R)).sqrt();
        let (s, c) = fmath::sin_cos(deg.to_radians());
        for across in [SLOT_W / 2.0 + R, -(SLOT_W / 2.0 + R)] {
            let (x, y) = (along * c - across * s, along * s + across * c);
            assert_eq!(
                rounds_about(&got, x, y),
                1,
                "slot at {deg}: the round about ({x}, {y})"
            );
        }
    }
}

/// The pin's controls for #18830: a second slot on the far side of the hole's seam, all four
/// roots of both slots rounded R0.5 in one fillet. The first slot (at 14.8 degrees) rolls one
/// round over the seam onto the wall the second slot's near side stands on, `past` degrees
/// the other way from the seam. The bands overlap below about 9.2 degrees: at 8 and 9 the
/// fillet is refused as having no room; at 12 and 20 all four rounds build, each its exact
/// [`root_area`] along the hole's depth.
#[test]
fn slot_roots_on_both_sides_of_a_hole_s_seam_build_apart_or_are_refused_overlapping() {
    for past in [8.0, 9.0, 12.0, 20.0] {
        let slots = [14.8, -(past + slot_half_angle())];
        let b = slotted_hole(&slots);
        let before = vol(&b);
        let result = run(&b, roots_of(&b, &slots));
        let what = format!("side {past} degrees past the seam");
        if past < 10.0 {
            no_room(result, &what);
            continue;
        }
        let got = result.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
        sound(&got);
        let want = before - 4.0 * (BLOCK_TOP - HOLE_FLOOR) * root_area(HOLE_R, R, SLOT_W / 2.0);
        let v = vol(&got);
        assert!(
            (v - want).abs() < 1e-6,
            "{what}: volume {v}, the closed form {want}"
        );
    }
}

/// The pin's controls for #18830: slots at 14.8 and -14.8 degrees put a side 5 degrees either
/// side of the hole's seam, and both those rounds roll over the seam, from opposite sides, so
/// their bands overlap: refused as having no room, in either order of the edges.
#[test]
fn slot_roots_rolling_over_one_seam_from_both_sides_are_not_apart() {
    let slots = [14.8, -14.8];
    for reversed in [false, true] {
        let b = slotted_hole(&slots);
        let mut edges = roots_of(&b, &slots);
        if reversed {
            edges.reverse();
        }
        no_room(run(&b, edges), &format!("edges reversed {reversed}"));
    }
}

/// The pin's #19242: the slots of the two tests above. The round that rolls over the seam is
/// taken as apart although another round stands on the wall it rolls onto, so only the
/// bands' check compares the two: where they overlap (the second slot's near side 8 or 9
/// degrees past the seam) the fillet is refused as having no room; where they don't, it
/// builds, sound.
#[test]
fn slot_roots_beside_a_hole_s_seam_have_their_bands_checked() {
    let one = |deg: f64| (vec![deg], true);
    let two = |past: f64| (vec![14.8, -(past + slot_half_angle())], past > 10.0);
    for (slots, builds) in [
        one(14.8),
        one(-14.8),
        two(8.0),
        two(9.0),
        two(12.0),
        two(20.0),
    ] {
        let b = slotted_hole(&slots);
        let result = run(&b, roots_of(&b, &slots));
        let what = format!("slots {slots:?}");
        if builds {
            let got = result.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
            sound(&got);
            assert!(vol(&got) < vol(&b), "{what}");
        } else {
            no_room(result, &what);
        }
    }
}
