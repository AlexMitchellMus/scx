// Written for solidcorex. Apache-2.0.
//! A box whose top round reaches its hole, shelled open at its top (the pin's #17892,
//! solidcraft#17882; row `PF70`): the pin's closed-form test at r 3, 3.5 and 4, and seed 12's
//! boss touching the round's tangent edge on the open face (built) and crossing it (the pin
//! refuses by name).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::sqrt;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The seam turn of SolidCraft's cylinders.
const SEAM: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn turned(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(turn), sin(turn), 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &turned(o, 0.0),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &turned(o, SEAM),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edge whose midpoint is nearest `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn rounded(b: &Brep, q: [f64; 3], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge_at(b, q)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The plane face at height `z` whose normal is along z.
fn flat_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The pin's quadrature (`offset/tests.rs` `integral`): five-point Gauss-Legendre on 400
/// pieces after the smoothstep substitution, which takes the square-root ends.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let inner = sqrt(5.0 - 2.0 * sqrt(10.0 / 7.0)) / 3.0;
    let outer = sqrt(5.0 + 2.0 * sqrt(10.0 / 7.0)) / 3.0;
    let w_inner = (322.0 + 13.0 * sqrt(70.0)) / 900.0;
    let w_outer = (322.0 - 13.0 * sqrt(70.0)) / 900.0;
    let nodes = [
        (0.0, 128.0 / 225.0),
        (inner, w_inner),
        (-inner, w_inner),
        (outer, w_outer),
        (-outer, w_outer),
    ];
    let pieces = 400;
    let h = 1.0 / f64::from(pieces);
    let mut sum = 0.0;
    for i in 0..pieces {
        let mid = (f64::from(i) + 0.5) * h;
        for (x, w) in nodes {
            let u = mid + 0.5 * h * x;
            let at = a + (b - a) * u * u * (3.0 - 2.0 * u);
            sum += 0.5 * h * w * f(at) * (b - a) * 6.0 * u * (1.0 - u);
        }
    }
    sum
}

/// The box 0 <= x <= 10, |y| <= 6, 0 <= z <= 14, its top edge at y = 6 rounded `r`, less the
/// hole of radius 2.5 through it about x = 5, y = 0.
fn rounded_box_with_a_hole(r: f64) -> Brep {
    let b = rounded(
        &block([0.0, -6.0, 0.0], [10.0, 12.0, 14.0]),
        [5.0, 6.0, 14.0],
        r,
    );
    op(
        &b,
        &cylinder([5.0, 0.0, -1.0], 2.5, 16.0),
        BooleanOp::Subtract,
    )
}

/// solidcraft#17882: the box shelled 1 inward, open at its top, for a round that keeps clear of
/// the hole on the top face (r 3), touches it at one point (r 3.5) or is cut into by it (r 4).
/// The pin's closed form (its doc gives the derivation): the part, 10 12 14 less the round's
/// corner and the hole, the hole's part inside the corner given back; the cavity, the section
/// x = const between the walls less the inner round's corner, 8 long, less the hole's wall
/// tube of radius 3.5, its part inside the corner given back. The pin builds 867.724484031,
/// 866.317646007 and 863.932065608.
fn shelled_to_its_closed_form(r: f64) -> Result<(), String> {
    let a = 6.0 - r;
    let hole_in_corner = if a < 2.5 {
        integral(a, 2.5, |y| {
            let chord = 2.0 * sqrt((2.5 * 2.5 - y * y).max(0.0));
            let below = sqrt((r * r - (y - a) * (y - a)).max(0.0));
            chord * (r - below)
        })
    } else {
        0.0
    };
    let part = 1680.0 - 10.0 * (1.0 - PI / 4.0) * r * r - PI * 2.5 * 2.5 * 14.0 + hole_in_corner;
    let section = 130.0 - r * (r - 1.0) + PI * (r - 1.0) * (r - 1.0) / 4.0;
    let back = integral(a, 3.5, |y| {
        let chord = 2.0 * sqrt((3.5 * 3.5 - y * y).max(0.0));
        let below = sqrt(((r - 1.0) * (r - 1.0) - (y - a) * (y - a)).max(0.0));
        chord * (r - below)
    });
    let cavity = 8.0 * section - 13.0 * PI * 3.5 * 3.5 + back;
    let b = rounded_box_with_a_hole(r);
    assert!(rel(vol(&b), part) < 1e-9, "r {r}: part {}", vol(&b));
    let top = flat_at(&b, 14.0);
    let done = with_cx(|cx| shell(&b, &[top], mm(-1.0), Join::Extend, cx))
        .map_err(|e| format!("r {r}: {e:?}"))?;
    let v = vol(&done.body);
    if rel(v, part - cavity) >= 1e-9 || class(&done.body) != Class::Solid {
        return Err(format!("r {r}: {v} vs {}", part - cavity));
    }
    Ok(())
}

#[test]
fn a_box_rounded_clear_of_its_hole_shells_open_at_its_top_to_its_closed_form() {
    shelled_to_its_closed_form(3.0).unwrap();
}

/// r 3.5 (the hole touches the round's tangent line) and r 4 (it cuts into the round). The pin
/// builds both (866.317646007, 863.932065608). At r 3.5 the touch is parted (`scx_local`
/// part), the tangent edge's two pieces joined into one again, and the step runs its whole
/// length; at r 4 each piece of the tangent edge steps up to the hole's tube, its end on the
/// tube's ruling in the step wall.
#[test]
fn a_box_rounded_to_its_hole_s_edge_shells_open_at_its_top_to_its_closed_form() {
    for r in [3.5, 4.0] {
        shelled_to_its_closed_form(r).unwrap();
    }
}

/// solidcraft#17882, seed 12's assembly: the box 11.2 <= x <= 35.1, |y| <= 7.15, 0 <= z <= 11,
/// its top edge at y = 7.15 rounded 3.3, joined to the boss of radius 4.3 about x = 16.5,
/// y = 0 from z = 10.5 to 19.8, which crosses that edge, shelled 1.1 inward open at the top.
/// The pin refuses it by name (`TangentGapUncertified`); a refusal here, typed, never another
/// body.
#[test]
fn a_boss_crossing_a_rounds_edge_on_the_open_face_is_refused() {
    let b = rounded(
        &block([11.2, -7.15, 0.0], [23.9, 14.3, 11.0]),
        [23.15, 7.15, 11.0],
        3.3,
    );
    let b = op(&b, &cylinder([16.5, 0.0, 10.5], 4.3, 9.3), BooleanOp::Union);
    let top = flat_at(&b, 11.0);
    let made = with_cx(|cx| shell(&b, &[top], mm(-1.1), Join::Extend, cx));
    assert!(made.is_err(), "{:?}", made.map(|d| vol(&d.body)));
}

/// solidcraft#17882 (seed 12's shape): the box 0 <= x <= 24, |y| <= 7, 0 <= z <= 11, its top edge
/// at y = 7 rounded 3, joined to the boss of radius 4 about x = 6, y = 0 from z = 10.5 to 19.5,
/// which touches the round's tangent edge y = 4 on the top at one point, shelled 1 inward open at
/// the top (z = 11). The pin's closed form: the part is the box less the round's corner,
/// 24 (1 - pi/4) 3^2, plus the boss above the top, pi 4^2 8.5; the cavity is the box's, 22 long,
/// its section |y| <= 6, 1 <= z <= 11 less the inner round's corner (3 * 2 - pi 2^2 / 4), and the
/// boss's, radius 3 from the open top to 1 under the boss's top, pi 3^2 7.5. The pin builds
/// 1287.730061686.
#[test]
fn a_boss_touching_a_rounds_edge_on_the_open_face_shells_to_its_closed_form() {
    let b = rounded(
        &block([0.0, -7.0, 0.0], [24.0, 14.0, 11.0]),
        [12.0, 7.0, 11.0],
        3.0,
    );
    let b = op(&b, &cylinder([6.0, 0.0, 10.5], 4.0, 9.0), BooleanOp::Union);
    let part = 24.0 * 14.0 * 11.0 - 24.0 * (1.0 - PI / 4.0) * 9.0 + PI * 16.0 * 8.5;
    assert!(rel(vol(&b), part) < 1e-9, "part {}", vol(&b));
    let cavity = 22.0 * (12.0 * 10.0 - (6.0 - PI)) + PI * 9.0 * 7.5;
    let top = flat_at(&b, 11.0);
    let done = with_cx(|cx| shell(&b, &[top], mm(-1.0), Join::Extend, cx)).unwrap();
    let v = vol(&done.body);
    assert!(rel(v, part - cavity) < 1e-9, "{v} vs {}", part - cavity);
    assert!(rel(v, 1287.730061686) < 1e-9, "{v}");
    assert_eq!(class(&done.body), Class::Solid);
}
