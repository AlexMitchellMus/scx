// Written for solidcorex. Apache-2.0.
//! Row `BL40`'s truth: a round or chamfer whose face reaches past a thin wall into the
//! hollow behind it is refused as `blend_breaks_through`, with the radius at which the round
//! reaches the hollow where it has a closed form; a set of rounds that fill each other's
//! way builds, with its volume in closed form. The bodies are those of the pin's
//! `blend_hollow.rs` (a 2 mm walled box hollow, a stepped hollow, a blind hole), built here.
//!
//! The fits: the top edge's round centre runs `C(r) = E + r(-1, -1)` in the section
//! (`|d|^2 = 2`), and it reaches a hollow corner `q` at `|C(r) - q| = r`, the larger root of
//! `r^2 + 2 r (w.d) + |w|^2 = 0`, `w = E - q`. With the corner at `(2, 2)` below the edge
//! that is `4 + 2 sqrt 2`; at `(1.5, 2)` (the step's 1.5 mm wall), `3.5 + sqrt 6`. Against a
//! concave round of radius `rho` centred `c`, `|C(r) - c| = r - rho`: for R1 at `(3, 3)`,
//! `5 + sqrt 8`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Breaker, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn bx(lo: [f64; 3], d: [f64; 3]) -> Brep {
    made::block(
        &frame(lo[0], lo[1], lo[2]),
        [mm(d[0]), mm(d[1]), mm(d[2])],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(
        &frame(base[0], base[1], base[2]),
        mm(r),
        mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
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

fn thin() -> Brep {
    minus(
        &bx([-52.0, -32.0, 0.0], [104.0, 64.0, 42.0]),
        &bx([-50.0, -30.0, -1.0], [100.0, 60.0, 41.0]),
    )
}

fn stepped() -> Brep {
    let part = minus(
        &bx([-52.0, -32.0, 0.0], [104.0, 64.0, 42.0]),
        &bx([-50.0, -30.0, -1.0], [98.6, 60.0, 41.0]),
    );
    minus(&part, &bx([48.6, -30.0, -1.0], [1.4, 60.5, 41.0]))
}

const TOP: [f64; 3] = [0.0, 32.0, 42.0];
const INSIDE: [f64; 3] = [0.0, 30.0, 40.0];
const END: [f64; 3] = [50.0, 0.0, 40.0];

/// The fillet's section area `(1 - pi/4) r^2`.
fn area(r: f64) -> f64 {
    (1.0 - std::f64::consts::FRAC_PI_4) * r * r
}

/// What a blend answers: the body built (checked against the contract and for crossings)
/// or the refusal.
fn run(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(b, asks, &mut cx)?;
    let out = done.done.body;
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    let f = scx_check::faces_cross(&out, &mut cx).unwrap();
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    Ok(out)
}

/// The refusal's fit, after checking its name and that it names the top edge's round.
fn broken(b: &Brep, asks: &[BlendAsk]) -> Option<f64> {
    let e = run(b, asks).expect_err("built");
    assert_eq!(e.name(), "blend_breaks_through", "{e}");
    let InsertError::BreaksThrough(t) = e else {
        unreachable!()
    };
    let Breaker::Round { edge, .. } = t.by() else {
        panic!("{t:?}")
    };
    assert_eq!(edge, edge_at(b, TOP));
    assert!(t.depth().mm() > 0.0);
    t.fit().map(Length::mm)
}

fn r(es: Vec<EdgeId>, s: f64) -> BlendAsk {
    BlendAsk {
        edges: es,
        size: Size::Radius(mm(s)),
        section: Section::Circle,
    }
}

fn near(got: Option<f64>, want: f64) {
    let got = got.expect("no fit");
    assert!((got - want).abs() < 1e-9, "{got} vs {want}");
}

#[test]
fn a_round_inside_the_wall_builds() {
    let w = thin();
    for s in [5.0, 6.8] {
        let out = run(&w, &[r(vec![edge_at(&w, TOP)], s)]).unwrap();
        let want = 39552.0 - 104.0 * area(s);
        assert!((vol(&out) - want).abs() < 1e-6, "{s}");
    }
}

#[test]
fn a_round_past_the_wall_is_refused_with_its_fit() {
    let w = thin();
    near(
        broken(&w, &[r(vec![edge_at(&w, TOP)], 7.0)]),
        4.0 + 2.0 * 2f64.sqrt(),
    );
}

#[test]
fn a_chamfer_past_the_wall_is_refused() {
    let w = thin();
    let ask = |d: f64| BlendAsk {
        edges: vec![edge_at(&w, TOP)],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let out = run(&w, &[ask(2.5)]).unwrap();
    assert!((vol(&out) - (39552.0 - 104.0 * 2.5 * 2.5 / 2.0)).abs() < 1e-6);
    assert_eq!(broken(&w, &[ask(7.0)]), None);
}

#[test]
fn an_inside_round_filling_the_way_builds() {
    let w = thin();
    let out = run(
        &w,
        &[
            r(vec![edge_at(&w, TOP)], 7.0),
            r(vec![edge_at(&w, INSIDE)], 7.0),
        ],
    )
    .unwrap();
    let want = 39552.0 + area(7.0) * (100.0 - 104.0);
    assert!((vol(&out) - want).abs() < 1e-6);
}

#[test]
fn an_inside_round_too_small_is_refused_with_its_fit() {
    let w = thin();
    let asks = [
        r(vec![edge_at(&w, TOP)], 8.0),
        r(vec![edge_at(&w, INSIDE)], 1.0),
    ];
    near(broken(&w, &asks), 5.0 + 8f64.sqrt());
}

/// The pin refuses this (an inside round meeting another round is no fill there); the body
/// is well defined and valid: the top round's arc lies in the concave round's material
/// along the whole hollow, and the two concave rounds meet in a mitre at the hollow's
/// corner. The volume: each concave round adds its section `A` over its run to the mitre
/// plane, `100` and `60` less the mitre's offset at the section's centroid, `x = (10 - 3
/// pi) / (3 (4 - pi))` of `r` from the corner, twice; the top round takes `A` over `104`.
#[test]
fn an_inside_round_meeting_another_round_builds() {
    let w = thin();
    let edges = vec![edge_at(&w, TOP), edge_at(&w, INSIDE), edge_at(&w, END)];
    let out = run(&w, &[r(edges, 7.0)]).unwrap();
    let pi = std::f64::consts::PI;
    let x = (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
    let want = 39552.0 + area(7.0) * (160.0 - 2.0 * 7.0 * x - 104.0);
    assert!((vol(&out) - want).abs() < 1e-6, "{} vs {want}", vol(&out));
}

#[test]
fn a_stepped_hollow_refuses_past_its_thinner_wall() {
    let s = stepped();
    let fit = 3.5 + 6f64.sqrt();
    near(broken(&s, &[r(vec![edge_at(&s, TOP)], 7.0)]), fit);
    near(broken(&s, &[r(vec![edge_at(&s, TOP)], 6.5)]), fit);
    run(&s, &[r(vec![edge_at(&s, TOP)], 5.9)]).unwrap();
    let bl = minus(&s, &cyl([0.0, 20.0, 39.0], 1.0, 1.5));
    near(broken(&bl, &[r(vec![edge_at(&bl, TOP)], 6.5)]), fit);
    run(&bl, &[r(vec![edge_at(&bl, TOP)], 5.9)]).unwrap();
}

/// A stadium prism: straight sides `60` long, end arcs of radius `ro`, from `z0` up `h`.
fn stadium(ro: f64, z0: f64, h: f64) -> Brep {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    let doc = Document::default();
    let p = Point2::new;
    let region = made::Region::new(
        vec![
            made::Segment::line(p(0.0, -ro), p(60.0, -ro)),
            made::Segment::arc(p(60.0, 0.0), p(60.0, -ro), p(60.0, ro), Sense::Forward),
            made::Segment::line(p(60.0, ro), p(0.0, ro)),
            made::Segment::arc(p(0.0, 0.0), p(0.0, ro), p(0.0, -ro), Sense::Forward),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    made::extrude(
        &region,
        &frame(0.0, 0.0, z0),
        made::Span::new(mm(0.0), mm(h)),
        &doc,
    )
    .unwrap()
    .body
}

/// A stadium hollow behind a 2 mm wall (`BL40`, #21937): the outer stadium (radius 20, 42
/// tall) less the open stadium cavity of radius 18 that stops 2 below its top. The outer
/// top rim is a chain of two lines and two arcs. The round's centre runs out of the rim in
/// the meridian plane, the same on the lines and on the arcs (the cavity is coaxial with
/// the end arcs), so the box's fit `4 + 2 sqrt 2` holds: 7 breaks through, 5 builds. The
/// volume of the build is by Pappus: the stadium less the cavity less, on the lines, the
/// section `A = (1 - pi/4) r^2` over `120`, and, on the arcs, over a full turn at the
/// section's centroid `x r` in from the wall, `x = (10 - 3 pi) / (3 (4 - pi))`.
#[test]
fn a_stadium_hollow_behind_a_2_mm_wall_refuses_at_7_and_builds_at_5() {
    use core::f64::consts::PI;
    let part = minus(&stadium(20.0, 0.0, 42.0), &stadium(18.0, -1.0, 41.0));
    let rim: Vec<EdgeId> = part
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                (curve.point(t).z - 42.0).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 4);
    let e = run(&part, &[r(rim.clone(), 7.0)]).expect_err("built");
    assert_eq!(e.name(), "blend_breaks_through", "{e}");
    let InsertError::BreaksThrough(t) = e else {
        unreachable!()
    };
    let Breaker::Round { edge, ask } = t.by() else {
        panic!("{t:?}")
    };
    assert!(rim.contains(&edge) && ask == 0);
    assert!(t.depth().mm() > 0.0);
    // The pin's own bound on the radius, below which the wall holds.
    if let Some(fit) = t.fit() {
        assert!(
            (fit.mm() - (4.0 + 2.0 * 2f64.sqrt())).abs() < 1e-9,
            "{fit:?}"
        );
    }
    let s = 5.0;
    let out = run(&part, &[r(rim, s)]).unwrap();
    let (a, x) = (area(s), (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)));
    let solid = 42.0 * (60.0 * 40.0 + PI * 400.0);
    let cavity = 40.0 * (60.0 * 36.0 + PI * 324.0);
    let want = solid - cavity - a * 120.0 - a * 2.0 * PI * (20.0 - x * s);
    assert!(
        (vol(&out) - want).abs() < 1e-8 * want,
        "{} vs {want}",
        vol(&out)
    );
}
