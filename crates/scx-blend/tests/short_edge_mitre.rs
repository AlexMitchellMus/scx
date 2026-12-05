// Written for solidcorex. Apache-2.0.
//! A 10 x 10 x 3 block, its top-front edge and the upright at its front-left corner rounded
//! (row `PF1151`). Past 3 the top round runs off the front face across the floor (a cliff),
//! and the upright, 3 long, is shorter than its round: the mitre between the two rounds, the
//! plane `x + z = 3` through which their cylinders cross, meets the floor inside the
//! upright's section, so the upright's region is the wedge between the floor and the mitre.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::knife_tip_loop::gauss_legendre;

/// The block's height, and its side.
const H: f64 = 3.0;
const L: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block() -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [L, L, H].map(mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

/// The block with its top-front edge and its front-left upright rounded at `r`: its volume,
/// the body checked clean.
fn rounded(r: f64) -> f64 {
    let body = block();
    let edges = vec![
        edge_at(&body, Point3::new(0.5 * L, 0.0, H)),
        edge_at(&body, Point3::new(0.0, 0.0, 0.5 * H)),
    ];
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(&body, &asks, &mut cx).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let out = &done.done.body;
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Import).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    volume(
        out,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `f` over `[a, b]` by composite Gauss-Legendre.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let nodes = gauss_legendre(24);
    let panels = 64;
    let step = (b - a) / f64::from(panels);
    (0..panels)
        .map(|k| {
            let mid = a + step * (f64::from(k) + 0.5);
            nodes
                .iter()
                .map(|&(u, w)| 0.5 * step * w * f(mid + 0.5 * step * u))
                .sum::<f64>()
        })
        .sum()
}

/// The block rounded at `r` by another route: what each round takes away, cut at the mitre
/// `x + z = H` (the two cylinders' crossing, `(x - r)^2 = (z - H + r)^2`). At `(x, z)` on the
/// front face the top round takes `y1(z) = r - sqrt(r^2 - (z - H + r)^2)` deep on the mitre's
/// far side, the upright `y2(x) = r - sqrt(r^2 - (x - r)^2)` on its near side. The top
/// round's depth is integrated over `z` in closed form (`f`); over `x` the substitution
/// `x = r (1 - cos t)` takes both square roots' ends smooth.
fn mitred(r: f64) -> f64 {
    use core::f64::consts::FRAC_PI_2;
    let f = |u: f64| {
        let u = u.clamp(-r, r);
        r * u - 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r))
    };
    // the top round's depth from `z0` up to the top
    let top = |z0: f64| f(r) - f(z0.max(H - r) - (H - r));
    let upright = |x: f64| {
        if x <= r {
            r - (r * r - (x - r) * (x - r)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    // the area taken at `x`: the upright below the mitre, the top round above it
    let taken = |x: f64| {
        let c = (H - x).clamp(0.0, H);
        upright(x) * c + top(c)
    };
    let in_t = |t: f64| taken(r * (1.0 - fmath::cos(t))) * r * fmath::sin(t);
    let mut gone = if H < r {
        let th = fmath::acos(1.0 - H / r);
        integral(in_t, 0.0, th) + integral(in_t, th, FRAC_PI_2)
    } else {
        integral(in_t, 0.0, FRAC_PI_2) + integral(taken, r, H)
    };
    gone += integral(taken, r.max(H), L);
    L * L * H - gone
}

/// Below 3 the front face keeps a strip under the top round and the two rounds meet at a
/// mitre that ends on it: the pin builds these, 289.607667 and 278.875763, and the other
/// route agrees.
#[test]
fn a_top_round_and_an_upright_short_of_the_floor_mitre_as_the_pin_does() {
    for (r, pin) in [(2.0, 289.607_667), (2.9, 278.875_763)] {
        let (v, truth) = (rounded(r), mitred(r));
        assert!((v - pin).abs() < 1e-6, "r {r}: {v} != pin {pin}");
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
}

/// Past 3 the top round takes the whole front face and the mitre meets the floor inside the
/// upright's round. Before `PF1151` the upright's region was refused as too short for its two
/// cuts; it is the wedge between them, and the block's volume is the other route's. The pin
/// drops the upright there (its front face is gone once the top round is made, so the blend
/// reports it removed whole) and builds the top round alone: 273.770982 at 3.5, 3.8 more than
/// the mitred round, where the mitre runs on from the 277.48 it gives at 3.
#[test]
fn an_upright_shorter_than_its_round_mitres_into_the_top_round_past_the_floor() {
    for r in [3.5, 4.0, 5.0] {
        let (v, truth) = (rounded(r), mitred(r));
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
}
