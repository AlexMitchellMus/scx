// Written for solidcorex. Apache-2.0.
//! A crease-trimmed round whose other end lies on a curved end face (the pin's
//! `fillet_cliff_overflow::cut_fillet_at_open_end` route with `continued_surface`,
//! tangency-labs/smlib@db4a655, and its Nx1 end on the curved face).
//!
//! The slab of `curved_end_face.rs`: `0 <= y <= 6`, height 4, its right side the arc of
//! radius `sqrt 18` about `(c, 3)` from `(10, 0)` to `(10, 6)`, bulging out (`c = 7`) or in
//! (`c = 13`). A notch `x < 3, y < 0.5, z < 3.5` is cut from its front at the left end. The
//! front top edge `y = 0, z = 4` is rounded `r` (more than 0.5): the rail on the front face, at
//! `z = 4 - r`, leaves it at `x = 3` onto the notch's end wall, so the round is trimmed at its
//! creases with the notch ([`scx_blend`]'s crease trim), and at `x = 10` it ends on the
//! cylinder with both rails on their faces. Before row `PF1964` scx took the leave at
//! `x = 3` for the rail leaving before the curved end too, ran the region on past the
//! cylinder and refused the notch's faces it cut as "farther off" (`Cap`); the pin builds
//! every body here.
//!
//! The truth: the round takes off its corner section `h(y)` along the whole edge up to the
//! wall (`curved_end_face.rs`'s integral), less, over the notch's length 3, the part of the
//! section in the notch's air, `int_0^0.5 max(0, 3.5 - (4 - r) - sqrt(r^2 - (r - y)^2)) dy`.
//! The pin builds each body within 2e-10 of it (its volume at 1e-12).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The notch: `x < NX`, `y < NY`, `z < NZ`.
const NX: f64 = 3.0;
const NY: f64 = 0.5;
const NZ: f64 = 3.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn prism(outline: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The notched slab, its wall about `(c, 3)`.
fn body(c: f64) -> Brep {
    let sense = if c < 10.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let slab = prism(
        vec![
            Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
            Segment::arc(q(c, 3.0), q(10.0, 0.0), q(10.0, 6.0), sense),
            Segment::line(q(10.0, 6.0), q(0.0, 6.0)),
            Segment::line(q(0.0, 6.0), q(0.0, 0.0)),
        ],
        0.0,
        4.0,
    );
    let notch = prism(
        vec![
            Segment::line(q(-1.0, -1.0), q(NX, -1.0)),
            Segment::line(q(NX, -1.0), q(NX, NY)),
            Segment::line(q(NX, NY), q(-1.0, NY)),
            Segment::line(q(-1.0, NY), q(-1.0, -1.0)),
        ],
        -1.0,
        NZ,
    );
    with_cx(|cx| boolean(&slab, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The front top edge, through `(5, 0, 4)`.
fn front_top(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.x - 5.0).abs() < 1e-9 && m.y.abs() < 1e-9 && (m.z - 4.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .expect("the front top edge")
        .id()
}

/// Composite Simpson of `f` over `[a, b]` with `n` (even) panels.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let step = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(a + f64::from(i) * step)
        })
        .sum();
    sum * step / 3.0
}

/// The volume the round `r` takes off the notched slab, the wall about `(c, 3)`.
fn taken_off(c: f64, r: f64) -> f64 {
    let x_wall = |y: f64| {
        let s = (18.0 - (y - 3.0) * (y - 3.0)).sqrt();
        if c < 10.0 { c + s } else { c - s }
    };
    // the whole edge's: with y = r (1 - cos phi), smooth on [0, pi/2]
    let whole = simpson(
        |phi| {
            let y = r * (1.0 - fmath::cos(phi));
            x_wall(y) * (r - r * fmath::sin(phi)) * r * fmath::sin(phi)
        },
        0.0,
        FRAC_PI_2,
        20_000,
    );
    // the section's part in the notch's air, from y = 0 to where the arc reaches z = NZ;
    // with y = r (1 - cos phi) the arc is z = 4 - r + r sin phi
    let top = ((NZ - (4.0 - r)) / r).clamp(0.0, 1.0);
    let phi_top = fmath::asin(top).min(fmath::acos((1.0 - NY / r).clamp(-1.0, 1.0)));
    let air = simpson(
        |phi| (NZ - (4.0 - r) - r * fmath::sin(phi)) * r * fmath::sin(phi),
        0.0,
        phi_top,
        20_000,
    );
    whole - NX * air
}

/// The pin's volumes of the rounded bodies (`blend` Round, Corners Filled, volume at 1e-12),
/// by `(c, r)`.
const PIN: [(f64, f64, f64); 6] = [
    (7.0, 0.75, 254.083_637_623_135),
    (7.0, 1.0, 253.175_102_455_523),
    (7.0, 1.5, 250.693_891_513_494),
    (13.0, 0.75, 213.023_286_844_493),
    (13.0, 1.0, 212.163_026_379_954),
    (13.0, 1.5, 209.869_262_193_609),
];

#[test]
fn a_crease_trimmed_round_ends_on_its_curved_end_face_as_the_pin() {
    for (c, r, pin) in PIN {
        let b = body(c);
        let asks = [BlendAsk {
            edges: vec![front_top(&b)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let out = with_cx(|cx| blend(&b, &asks, cx)).unwrap().done.body;
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "c {c} r {r}: {report:?}");
        let want = vol(&b) - taken_off(c, r);
        let got = vol(&out);
        assert!(
            (got - want).abs() <= 1e-12 * want,
            "c {c} r {r}: {got} vs the truth {want}"
        );
        assert!(
            (pin - want).abs() <= 1e-12 * want,
            "c {c} r {r}: the pin's {pin} vs the truth {want}"
        );
    }
}
