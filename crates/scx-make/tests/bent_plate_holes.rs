// Written for solidcorex. Apache-2.0.
//! Holes through a sheet's bend and through a tab that lies on a wall take what they cover and no
//! more (the pin's #38815 and #37377), and a wall folded back on itself is one solid.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
    Frame::new(v(o).to_point(), v(z), v(x)).unwrap()
}

fn extruded(outline: Vec<Segment>, on: &Frame, length: f64) -> Result<Brep, String> {
    let doc = Document::default();
    let region =
        Region::new(outline, Vec::new(), doc.resolution()).map_err(|e| format!("{e:?}"))?;
    let span = Span::new(Length::ZERO, Length::from_mm(length));
    let made = scx_make::extrude(&region, on, span, &mut PlainCx::new().cx(&doc));
    Ok(made.map_err(|e| format!("{e:?}"))?.body)
}

/// The lines through `q`, closed.
fn polygon(q: &[Point2]) -> Vec<Segment> {
    let next = q.iter().skip(1).chain(q.first());
    q.iter()
        .zip(next)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

fn arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Segment {
    Segment::Arc {
        centre,
        start,
        end,
        sense,
    }
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let q = [
        p(lo[0], lo[1]),
        p(hi[0], lo[1]),
        p(hi[0], hi[1]),
        p(lo[0], hi[1]),
    ];
    let on = frame([0.0, 0.0, lo[2]], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    extruded(polygon(&q), &on, hi[2] - lo[2]).unwrap()
}

/// The rod of radius `r` from `o` along `z`.
fn rod(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, length: f64) -> Brep {
    let (a, b) = (p(r, 0.0), p(-r, 0.0));
    let round = vec![
        arc(Point2::ORIGIN, a, b, Sense::Forward),
        arc(Point2::ORIGIN, b, a, Sense::Forward),
    ];
    extruded(round, &frame(o, z, x), length).unwrap()
}

fn drill([x, y]: [f64; 2], r: f64, length: f64) -> Brep {
    rod([x, y, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r, length)
}

/// A 100 x 60 plate `t` thick with a flange 30 high on y = 0, bent with the inner radius `r`.
fn bent(t: f64, r: f64) -> Brep {
    let c = r + t;
    let (centre, x) = (p(c, c), 60.0);
    let outline = vec![
        Segment::line(p(c, 0.0), p(x, 0.0)),
        Segment::line(p(x, 0.0), p(x, t)),
        Segment::line(p(x, t), p(c, t)),
        arc(centre, p(c, t), p(t, c), Sense::Reversed),
        Segment::line(p(t, c), p(t, 30.0)),
        Segment::line(p(t, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, c)),
        arc(centre, p(0.0, c), p(c, 0.0), Sense::Forward),
    ];
    extruded(
        outline,
        &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        100.0,
    )
    .unwrap()
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let done = boolean(a, b, op, &mut PlainCx::new().cx(&doc));
    Ok(done.map_err(|e| format!("{e:?}"))?.body)
}

fn volume_of(b: &Brep) -> f64 {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = plain.cx(&doc);
    let (acc, stop) = (RelAccuracy::new(1e-9).unwrap(), Stop::new());
    volume(b, acc, cx.scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn clean(b: &Brep) -> bool {
    let doc = Document::default();
    scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full)
        .unwrap()
        .is_clean()
}

/// `got` is a whole body of the volume `want`.
fn is(name: &str, got: Result<Brep, String>, want: f64) -> Brep {
    let body = got.unwrap_or_else(|e| panic!("{name}: {e}"));
    let got = volume_of(&body);
    assert!((got - want).abs() < 1e-3, "{name}: {got} of {want}");
    assert!(clean(&body), "{name}");
    body
}

fn cut(body: &Brep, tools: &[Brep]) -> Result<Brep, String> {
    let mut left = tools.iter();
    left.try_fold(body.clone(), |b, t| op(&b, t, BooleanOp::Subtract))
}

/// Two holes that overlap inside a wide bend, and one of 0.2 in a tight one, take what is in the drill's
/// way, integrated over the drill's section apart from the kernel; boxes over the whole bend take it all.
#[test]
fn holes_through_a_bend_take_no_more_than_themselves() {
    let wide = bent(1.0, 10.0);
    let two = [
        drill([30.0, 3.441], 2.19, 51.0),
        drill([34.945, 3.441], 2.76, 51.0),
    ];
    is("two holes", cut(&wide, &two), 8_375.878_909);
    let tight = bent(1.0, 2.0);
    let small = drill([70.893_751, 2.240_544_87], 0.2, 43.0);
    is("small hole", cut(&tight, &[small]), 8_792.566_707);
    // The boxes take the bend and the flange's foot to z = 6 or 5, 100 long but for the last's 14.
    let boxes = [(-5.0, 45.0, 6.0), (50.0, 55.0, 6.0), (38.0, 14.0, 5.0)]
        .map(|(x, l, to)| cuboid([x, -5.0, -5.0], [x + l, to, to]));
    is("bend taken", cut(&tight, &boxes), 7820.0);
}

/// A tab that lies on a wall, or stands 0.01 off it, is drilled through with the wall.
#[test]
fn a_hole_through_a_tab_on_a_wall_goes_through_both() {
    for gap in [0.0, 0.01] {
        let wall = cuboid([102.5, -2.5, 0.0], [105.0, 80.0, 40.0]);
        let x = 102.5 - gap;
        let front = cuboid([50.0, -2.5, 0.0], [102.5, 0.0, 40.0]);
        let tab = cuboid([x - 2.5, 0.0, 10.0], [x, 15.0, 30.0]);
        let lapped =
            op(&front, &tab, BooleanOp::Union).and_then(|b| op(&wall, &b, BooleanOp::Union));
        let whole = 8250.0 + 52.5 * 100.0 + 750.0;
        let body = is("lap", lapped, whole);
        let bore = rod(
            [90.0, 6.0, 20.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            1.65,
            20.0,
        );
        is("hole", cut(&body, &[bore]), whole - PI * 1.65 * 1.65 * 5.0);
    }
}

/// A sheet folded back on itself over a gap of 0.0001 is one solid; over one below the resolution its
/// bend has no radius left, and it is refused.
#[test]
fn a_hem_is_one_solid_or_refused() {
    let (t, width, length) = (1.5, 100.0, 20.0);
    let hem = |gap: f64| {
        let r = gap / 2.0;
        let (c, end) = (p(0.0, t + r), length - r - t);
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(80.0, 0.0)),
            Segment::line(p(80.0, 0.0), p(80.0, t)),
            Segment::line(p(80.0, t), p(0.0, t)),
            arc(c, p(0.0, t), p(0.0, t + gap), Sense::Reversed),
            Segment::line(p(0.0, t + gap), p(end, t + gap)),
            Segment::line(p(end, t + gap), p(end, 2.0 * t + gap)),
            Segment::line(p(end, 2.0 * t + gap), p(0.0, 2.0 * t + gap)),
            arc(c, p(0.0, 2.0 * t + gap), p(0.0, 0.0), Sense::Forward),
        ];
        let want = width * (80.0 * t + PI / 2.0 * t * (t + gap) + end * t);
        (extruded(outline, &Frame::WORLD, width), want)
    };
    let (body, want) = hem(1e-4);
    is("hem", body, want);
    let refused = hem(1e-6).0.unwrap_err();
    assert!(refused.contains("Radius"), "{refused}");
}
