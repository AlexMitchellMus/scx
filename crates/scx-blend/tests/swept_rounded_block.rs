// Written for solidcorex. Apache-2.0.
//! A block with every edge rounded slid aslant (the pin's `swept_volume` envelope shell, the
//! brep-bench case `swept/rounded-block-slid-aslant`): a convex body with curved faces on
//! many quadrics, which `sweep_solid` builds as its envelope.
//!
//! The rounded block of size `a x b x c` and radius `r` is the inner block `a' x b' x c'`
//! (each side less `2r`) grown by the ball of radius `r`. A convex body moved by `v` fills
//! its volume plus `|v|` times the area of its shadow along `u = v / |v|` (Cauchy-Cavalieri):
//!
//! - its volume, by Steiner's formula for a box: `a'b'c' + 2(a'b' + b'c' + c'a') r +
//!   pi (a' + b' + c') r^2 + 4/3 pi r^3`;
//! - its shadow, the inner block's (a hexagon of area `a'b'|u_z| + b'c'|u_x| + c'a'|u_y|`
//!   and perimeter `2 (a' sqrt(1 - u_x^2) + b' sqrt(1 - u_y^2) + c' sqrt(1 - u_z^2))`) grown
//!   by the disc of radius `r`: area plus perimeter times `r` plus `pi r^2`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Motion, Route, Span, extrude, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The block `[0, a] x [0, b] x [0, c]` with every edge rounded to `r`.
fn rounded_block(a: f64, b: f64, c: f64, r: f64) -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(a, 0.0)),
        Segment::line(p(a, 0.0), p(a, b)),
        Segment::line(p(a, b), p(0.0, b)),
        Segment::line(p(0.0, b), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let block = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(c)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let ask = BlendAsk {
        edges: block.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(&block, &[ask], &mut cx).unwrap().done.body
}

/// The closed form of [`rounded_block`] slid by `v` (module docs).
fn block_swept(a: f64, b: f64, c: f64, r: f64, v: Vec3) -> f64 {
    let (a, b, c) = (a - 2.0 * r, b - 2.0 * r, c - 2.0 * r);
    let own = a * b * c
        + 2.0 * (a * b + b * c + c * a) * r
        + PI * (a + b + c) * r * r
        + 4.0 / 3.0 * PI * r * r * r;
    let len = v.length();
    let u = v * (1.0 / len);
    let area = a * b * u.z.abs() + b * c * u.x.abs() + c * a * u.y.abs();
    let perimeter = 2.0
        * (a * (1.0 - u.x * u.x).sqrt()
            + b * (1.0 - u.y * u.y).sqrt()
            + c * (1.0 - u.z * u.z).sqrt());
    own + len * (area + perimeter * r + PI * r * r)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The bench case (block 10 x 6 x 4, radius 1, slid by (8, 5, 3)) and two more slides: the
/// envelope route, a solid, at the closed form.
#[test]
fn a_rounded_block_slid_aslant_is_its_envelope() {
    let body = rounded_block(10.0, 6.0, 4.0, 1.0);
    let doc = Document::default();
    for v in [
        Vec3::new(8.0, 5.0, 3.0),
        Vec3::new(-4.0, 2.0, -6.0),
        Vec3::new(3.0, -7.0, 0.0),
    ] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let swept = sweep_solid(&body, &Motion::Translate(v), &mut cx).unwrap();
        assert_eq!(swept.route, Route::Envelope, "slid by {v:?}");
        let class = scx_check::check(&swept.body, &mut cx, Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "slid by {v:?}");
        let (got, want) = (volume(&swept.body), block_swept(10.0, 6.0, 4.0, 1.0, v));
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "slid by {v:?}: volume {got}, closed form {want}, off by {:e}",
            (got - want) / want
        );
    }
}
