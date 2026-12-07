// Written for solidcorex. Apache-2.0.
//! Rounds on a roof's two slopes converging onto a narrow cap (pin #21345,
//! `fit_size::bands_meet_past_an_end`): built mitred where the pin refuses, against a
//! closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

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
        RelAccuracy::new(1e-11).unwrap(),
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
/// The edge of `b` through `p`: a sample of its curve within half a step of `p` (the edges
/// sought are lines), `p` not at either end.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The roof of #21345: a 10 high prism on the hexagon (-45, 0) (45, 0) (45, 13) (w, 70)
/// (-w, 70) (-45, 13), its two slopes converging onto a cap 2w wide at y = 70 (a pentagon for
/// w = 0), with the four edges along its slopes.
fn roof(w: f64) -> (Brep, Vec<EdgeId>) {
    let mut corners = vec![
        [-45.0, 0.0],
        [45.0, 0.0],
        [45.0, 13.0],
        [w, 70.0],
        [-w, 70.0],
        [-45.0, 13.0],
    ];
    corners.dedup();
    let body = prism(&corners, 10.0);
    let edges = [(-1.0, 0.0), (-1.0, 10.0), (1.0, 0.0), (1.0, 10.0)]
        .iter()
        .map(|&(s, z)| edge_at(&body, [s * (45.0 + w) / 2.0, 41.5, z]))
        .collect();
    (body, edges)
}

/// The length of the roof's slope from (-45, 13) to (-w, 70).
fn slope(w: f64) -> f64 {
    scx_num::fmath::hypot(45.0 - w, 57.0)
}

/// What R`r` rounds on the roof's four slope edges take off, mitred where they meet: each
/// round's spandrel (its section `0 <= s, t <= r` outside the ball, `s` in from the slope, `t`
/// in from the top or bottom) runs along its edge from the wall x = -45 (x = 45) to the
/// mitre x = 0 or the cap y = 70, whichever it meets first. The planes are all upright, so
/// along a section's line the length depends on `s` alone, and the spandrel's height at `s`
/// is `r - sqrt(r^2 - (r - s)^2)`. With `s = r (1 - cos phi)` that is `r (1 - sin phi)` and
/// `ds = r sin phi dphi`, smooth on `[0, pi/2]` but for the kink where the mitre gives way to
/// the cap: a midpoint sum of 100000 steps is within 1e-8 of the integral.
fn mitred(w: f64, r: f64) -> f64 {
    let l = slope(w);
    let (ux, uy) = ((45.0 - w) / l, 57.0 / l);
    let (nx, ny) = (uy, -ux);
    let n = 100_000;
    let h = core::f64::consts::FRAC_PI_2 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let phi = (f64::from(i) + 0.5) * h;
        let (sin, cos) = (scx_num::fmath::sin(phi), scx_num::fmath::cos(phi));
        let s = r * (1.0 - cos);
        let (px, py) = (-45.0 + s * nx, 13.0 + s * ny);
        let lo = (-45.0 - px) / ux;
        let hi = ((0.0 - px) / ux).min((70.0 - py) / uy);
        if hi > lo {
            sum += (hi - lo) * r * (1.0 - sin) * r * sin * h;
        }
    }
    4.0 * sum
}

fn rounded(body: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).map(|d| d.done.body)
}

/// #21345: rounds on the roof's slopes run on past their edges' ends onto the cap and, past
/// the radius `57 w / L` (`L` the slope's length, the distance from the cap's middle to either
/// slope), their bands meet on it. The pin refuses every size past that, naming it
/// (`BandsOverlap`): 0.0061957732 on the issue's cap 2w = 0.0158 wide, 1.59663 on a cap 4
/// wide. scx builds them mitred at x = 0, each round cut by the cap or the mitre, to the
/// closed form [`mitred`], as at the apex of the pentagon (w = 0), where the pin builds 2 to
/// 37100.642. On the wide cap scx refuses a size past `w L / 57`, where the top rail's end
/// on the cap reaches the mitre, naming that size, which builds.
#[test]
fn rounds_converging_onto_a_narrow_cap_build_mitred() {
    let thin = 45.0 * 0.01 / 57.01;
    let cases: [(f64, &[f64]); 3] = [
        (0.0, &[2.0, 0.5]),
        (thin, &[2.0, 0.9, 0.5, 0.1, 0.01, 0.0063, 0.006]),
        (2.0, &[1.5966, 2.0, 2.505]),
    ];
    for (w, radii) in cases {
        let (body, edges) = roof(w);
        let before = vol(&body);
        for &r in radii {
            let case = format!("w {w} r {r}");
            let made = rounded(&body, &edges, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            assert_eq!(class(&made), Class::Solid, "{case}");
            let took = before - vol(&made);
            let want = mitred(w, r);
            assert!(
                (took - want).abs() < 1e-6,
                "{case}: took {took}, want {want}"
            );
        }
    }
    let (apex, edges) = roof(0.0);
    let v = vol(&rounded(&apex, &edges, 2.0).unwrap());
    assert!((v - 37_100.642).abs() < 1e-3, "{v}");
    let (wide, edges) = roof(2.0);
    let limit = 2.0 * slope(2.0) / 57.0;
    match rounded(&wide, &edges, 3.0) {
        Err(scx_blend::InsertError::TooLarge { fits, .. }) => {
            assert!((fits - limit).abs() < 1e-6, "{fits} vs {limit}");
            let made = rounded(&wide, &edges, fits).unwrap();
            assert_eq!(class(&made), Class::Solid);
        }
        other => panic!("w 2 r 3: {other:?}"),
    }
}
