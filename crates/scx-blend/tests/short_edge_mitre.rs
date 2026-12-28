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

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, EdgeOverflow, Size, blend, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

use crate::knife_tip_loop::gauss_legendre;

/// The block's height, and its side.
const H: f64 = 3.0;
const L: f64 = 10.0;

/// The 50 x 50 x 20 block's height and side (row `PF2782`).
const H20: f64 = 20.0;
const L50: f64 = 50.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Options rolling past a face's far edge (row `PF3892`, [`EdgeOverflow::RollPast`]).
fn rolling_past() -> BlendOptions {
    BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    }
}

fn block(l: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [l, l, h].map(mm), &Document::default())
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

/// The 10 x 10 x 3 block with its top-front edge and its front-left upright rounded at `r`:
/// its volume, the body checked clean.
fn rounded(r: f64) -> f64 {
    rounded_on(L, H, H, r)
}

/// The `l` x `l` x `h` block with its front edge at height `z` (its top or its floor) and its
/// front-left upright rounded at `r` in one ask: its volume, the body checked Full-clean.
fn rounded_on(l: f64, h: f64, z: f64, r: f64) -> f64 {
    volume_of(&round_on(l, h, z, r, Pick::Both))
}

/// Which of the two edges an ask picks.
#[derive(Clone, Copy)]
enum Pick {
    /// The front edge alone.
    Front,
    /// Both, in one ask.
    Both,
}

fn volume_of(out: &Brep) -> f64 {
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

/// The `l` x `l` x `h` block with its front edge at height `z` (and, by `pick`, its front-left
/// upright) rounded at `r` in one ask: the body, checked Full-clean.
fn round_on(l: f64, h: f64, z: f64, r: f64, pick: Pick) -> Brep {
    let body = block(l, h);
    let mut edges = vec![edge_at(&body, Point3::new(0.5 * l, 0.0, z))];
    if let Pick::Both = pick {
        edges.push(edge_at(&body, Point3::new(0.0, 0.0, 0.5 * h)));
    }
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
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out.clone()
}

/// The body's faces by kind: planes, cylinders of radius `r` along the front edge (x) and
/// along the upright (z); any other face fails.
fn kinds(body: &Brep, r: f64) -> [usize; 3] {
    let mut n = [0; 3];
    for f in body.faces() {
        let slot = match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9 => {
                let z = Vec3::from(c.frame().z());
                if (z.x.abs() - 1.0).abs() < 1e-12 {
                    1
                } else if (z.z.abs() - 1.0).abs() < 1e-12 {
                    2
                } else {
                    panic!("r {r}: a cylinder along {z:?}")
                }
            }
            other => panic!("r {r}: a face on {other:?}"),
        };
        if let Some(k) = n.get_mut(slot) {
            *k += 1;
        }
    }
    n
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
/// `x = r (1 - cos t)` takes both square roots' ends smooth. Past the height the top round keeps
/// the floor's front edge (PF7336, Brett D123): its ball stands `c = sqrt(r^2 - (r - H)^2)` in, not
/// `r`, and the two cross where `(c - y2(x))^2 = r^2 - (z - H + r)^2`.
fn mitred(r: f64) -> f64 {
    mitred_on(L, H, r)
}

/// [`mitred`] on the `l` x `l` x `h` block; the floor's front edge with the upright is the
/// same body mirrored top to bottom.
fn mitred_on(l: f64, h: f64, r: f64) -> f64 {
    use core::f64::consts::FRAC_PI_2;
    let past = (r - h).max(0.0);
    let c = (r * r - past * past).sqrt();
    let f = |u: f64| {
        let u = u.clamp(-r, r);
        c * u - 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r))
    };
    // the top round's depth from `z0` up to the top
    let top = |z0: f64| f(r) - f(z0.max(h - r) - (h - r));
    let upright = |x: f64| {
        if x <= r {
            r - (r * r - (x - r) * (x - r)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    // the area taken at `x`: the upright below the mitre, the top round above it
    let taken = |x: f64| {
        let d = upright(x);
        let in_by = (c - d).max(0.0);
        let half = (r * r - in_by * in_by).max(0.0).sqrt();
        let z = (h - r + half).clamp(0.0, h);
        d * z + top(z)
    };
    let in_t = |t: f64| taken(r * (1.0 - fmath::cos(t))) * r * fmath::sin(t);
    let mut gone = if h < r {
        // where the upright's round is as deep as the top round is at the top
        let th = fmath::acos((1.0 - (1.0 - c / r) * (1.0 - c / r)).sqrt());
        integral(in_t, 0.0, th) + integral(in_t, th, FRAC_PI_2)
    } else {
        integral(in_t, 0.0, FRAC_PI_2) + integral(taken, r, h)
    };
    gone += integral(taken, r.max(h), l);
    l * l * h - gone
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

/// Row `PF2782` (the owner's pick-warnings ruling, 12-12): at `r` = the block's height the
/// top round's rail on the front face is the floor's front edge, and the mitre meets the floor
/// on the upright's rail there, which has no length below it. Both picks are honoured: the
/// body is the two single rounds' `A ∩ B`, 277.480084 (the pin refuses, its code 1001, and so
/// did scx, `CornerSolve`/`Trim`), and the other route's.
#[test]
fn a_top_round_as_wide_as_the_front_face_mitres_with_the_upright() {
    let (v, truth) = (rounded(H), mitred(H));
    assert!(
        (v - 277.480_084).abs() < 1e-6,
        "r 3: {v} != A ∩ B 277.480084"
    );
    assert!((v - truth).abs() < 1e-6, "r 3: {v} != {truth}");
}

/// Row `PF2782`: the 50 x 50 x 20 block's floor front edge and its front-left upright, both
/// rounded at 20, the block's height: `A ∩ B` of the single rounds, 44758.111294, and the
/// other route's (the floor's edge is the top's mirrored). The upright's pick is honoured,
/// not swallowed (the owner, 12-12): the body is the floor round's alone less the upright's
/// round, 45707.963268 less 949.85, and the left side carries a round face along the
/// upright, as at R19.9 and R21 either side of the cliff, with the same faces.
#[test]
fn a_floor_round_as_high_as_the_block_mitres_with_the_upright() {
    let both = round_on(L50, H20, 0.0, H20, Pick::Both);
    let (v, truth) = (volume_of(&both), mitred_on(L50, H20, H20));
    assert!(
        (v - 44_758.111_294).abs() < 1e-5,
        "R20: {v} != A ∩ B 44758.111294"
    );
    assert!((v - truth).abs() < 1e-6 * truth, "R20: {v} != {truth}");
    let alone = volume_of(&round_on(L50, H20, 0.0, H20, Pick::Front));
    assert!(
        (alone - 45_707.963_268).abs() < 1e-5,
        "R20 front alone: {alone}"
    );
    assert!(v < alone - 900.0, "R20: {v}, the front round alone {alone}");
    let at = kinds(&both, H20);
    assert_eq!(at[1], 1, "R20: one round along the front edge: {at:?}");
    assert_eq!(at[2], 1, "R20: one round along the upright: {at:?}");
    for r in [19.9, 21.0] {
        let k = kinds(&round_on(L50, H20, 0.0, r, Pick::Both), r);
        assert_eq!(k[1..], at[1..], "R{r} rounds {k:?}, R20's {at:?}");
    }
}

/// Row `PF2782`: the joint round is continuous through `r` = the height: within the zone
/// short of it (the rail resting on the floor's edge, read off the face) and just past it
/// (the round off the front face, row `PF1151`) each builds the other route's body.
#[test]
fn the_mitre_is_continuous_through_the_height() {
    for d in [-1e-6, -1e-9, 1e-9, 1e-6] {
        let r = H + d;
        let (v, truth) = (rounded(r), mitred(r));
        assert!((v - truth).abs() < 1e-6, "r 3{d:+e}: {v} != {truth}");
        let r = H20 + d;
        let (v, truth) = (rounded_on(L50, H20, 0.0, r), mitred_on(L50, H20, r));
        assert!(
            (v - truth).abs() < 1e-6 * truth,
            "R20{d:+e}: {v} != {truth}"
        );
    }
}

/// Row `PF3679` (from `PF3138`): both rounds at `r` from 8.5e-6 to the zone short of the
/// height. The crease trim's Boolean leaves the front face a strip under the zone wide, whose
/// ends main built as edges shorter than the resolution and refused (`ShorterThanResolution`,
/// 9e-6 to 1e-5 short); the strip is gone with a warning now, and the two rounds' `A ∩ B` is
/// the mitre (7 faces, the closed form), as just within the zone.
#[test]
fn a_mitre_short_of_the_height_by_the_zone_builds_without_the_strip() {
    for d in [-1e-5, -9.9e-6, -9.5e-6, -9e-6, -8.5e-6] {
        let r = H + d;
        let both = round_on(L, H, H, r, Pick::Both);
        let (v, truth) = (volume_of(&both), mitred(r));
        assert!((v - truth).abs() < 1e-6, "r 3{d:+e}: {v} != {truth}");
        assert_eq!(both.faces().count(), 7, "r 3{d:+e}");
        let r = H20 + d;
        let both = round_on(L50, H20, 0.0, r, Pick::Both);
        let (v, truth) = (volume_of(&both), mitred_on(L50, H20, r));
        assert!((v - truth).abs() < 1e-6, "R20{d:+e}: {v} != {truth}");
        assert_eq!(both.faces().count(), 7, "R20{d:+e}");
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and its left face's top
/// edge at 5, two asks in one call (row `PF3151`): the body checked Full-clean, or the
/// refusal.
fn front_and_left_top(r: f64) -> Result<Brep, scx_blend::InsertError> {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.0, 0.5 * L50, H20), 5.0),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)?.done.body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    Ok(out)
}

/// How far in along the floor the floor round's ball stands: its radius, or past the block's
/// height where it keeps the front face's top edge (PF7336, Brett D123), tangent to the floor and
/// through that edge.
fn centre(r: f64) -> f64 {
    let past = (r - H20).max(0.0);
    (r * r - past * past).sqrt()
}

/// [`front_and_left_top`]'s body by another route, for `r` from 15: the block less the
/// floor round's section along the block, less the top round's along it, plus what both take
/// (the top round's section at height `z` reaches `5 - sqrt(25 - (z - 15)^2)` in from the
/// left, the floor round `r - sqrt(r^2 - (z - r)^2)` in from the front below `r`).
fn front_and_left_top_by_parts(r: f64) -> f64 {
    let corner = |s: f64| s * s * (1.0 - core::f64::consts::FRAC_PI_4);
    let top = |z: f64| 5.0 - (25.0 - (z - 15.0) * (z - 15.0)).max(0.0).sqrt();
    let floor = |z: f64| {
        if z < r {
            centre(r) - (r * r - (z - r) * (z - r)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    let both = integral(|z| top(z) * floor(z), 15.0, r.min(H20));
    // from the floor up: the section ends in a square root there, `z = u^2` takes it smooth
    let front = integral(|u| 2.0 * u * floor(u * u), 0.0, r.min(H20).sqrt());
    L50 * L50 * H20 - L50 * front - L50 * corner(5.0) + both
}

/// Row `PF3151`: the floor round at the block's height uses up the front face, on which the
/// left top edge's round ends. Main built a body with a vertex 5 wide there (the round's end
/// was cut by the front face's plane, which the floor round takes whole); now within the zone
/// of 20 the floor round is read off the face, as past 20, and the two build their single
/// rounds' `A ∩ B`, continuous through 20 (45439.997400 at 20; the pin refuses there,
/// `NotSolid`). At 21 the floor round keeps the front face's top edge (PF7336, Brett D123), where the
/// pin rolls past it, 45000.862785.
#[test]
fn a_floor_round_as_high_as_the_block_meets_the_left_top_round_as_both_alone() {
    for r in [H20 - 1e-6, H20, 21.0] {
        let v = volume_of(&front_and_left_top(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let truth = front_and_left_top_by_parts(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
    let at = volume_of(&front_and_left_top(H20).unwrap());
    assert!((at - 45_439.997_400).abs() < 1e-6, "R20: {at}");
    let past = volume_of(&front_and_left_top(H20 + 1e-6).unwrap());
    assert!((past - at).abs() < 1e-3, "R20+1e-6: {past}, R20 {at}");
}

/// Row `PF3151`: short of the reach the front face keeps a strip under the floor round's rail
/// narrower than the top round's end, which the end crosses: refused by name (`Trim`), as the
/// pin refuses it (`TrimLeaks`), never built with a vertex as wide as the gap. Within the
/// insert's vertex reach (row `PF3138`, 2e-5 here) the floor round is read off the face, as
/// within the zone: [`a_floor_round_within_the_reach_of_the_height_meets_the_left_top_round_as_both_alone`].
/// Owed: the strip's corner itself (row suggested in 88).
#[test]
fn a_floor_round_just_short_of_the_height_refuses_the_left_top_round_by_name() {
    for r in [19.9, H20 - 1e-4, H20 - 3e-5, H20 - 2.001e-5] {
        match front_and_left_top(r) {
            Err(scx_blend::InsertError::Trim { .. }) => {}
            other => panic!("r {r}: {:?}", other.map(|b| b.faces().count())),
        }
    }
}

/// Row `PF3138`: from the zone to the insert's vertex reach short of 20 (here 1e-5 to 2e-5)
/// the front face keeps a strip as narrow, which main refused (`Trim`, as the pin's
/// `TrimLeaks`; the strip's ends were one vertex). Read off the face, as within the zone, the
/// two build what both alone build, continuous with either side: the other route's volume.
#[test]
fn a_floor_round_within_the_reach_of_the_height_meets_the_left_top_round_as_both_alone() {
    for r in [H20 - 2e-5, H20 - 1.5e-5, H20 - 1.2e-5, H20 - 1.001e-5] {
        let v = volume_of(&front_and_left_top(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let truth = front_and_left_top_by_parts(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and, at 5 each, the
/// floor's left edge and (with `upright`) the front-left upright, one ask each, in one call
/// (rows `PF3152`, `PF3176`): the body checked Full-clean.
fn floor_corner(r: f64, upright: bool) -> Brep {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut asks = vec![
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.0, 0.5 * L50, 0.0), 5.0),
    ];
    if upright {
        asks.push(ask(Point3::new(0.0, 0.0, 0.5 * H20), 5.0));
    }
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out
}

/// [`floor_corner`]'s body without the upright, for `r` past the height, by another route: the
/// block less the floor round's section (clipped by the top) along the block, less the left
/// floor round's, plus what both take (the left round's section at height `z` below 5 reaches
/// `5 - sqrt(25 - (z - 5)^2)` in from the left, the floor round's
/// `r - sqrt(r^2 - (z - r)^2)` in from the front).
fn floor_corner_by_parts(r: f64) -> f64 {
    let left = |z: f64| 5.0 - (25.0 - (z - 5.0) * (z - 5.0)).max(0.0).sqrt();
    let floor = |z: f64| centre(r) - (r * r - (z - r) * (z - r)).max(0.0).sqrt();
    // both sections end in a square root at the floor: `z = u^2` takes it smooth
    let smooth = |f: &dyn Fn(f64) -> f64, b: f64| integral(|u| 2.0 * u * f(u * u), 0.0, b.sqrt());
    let front = smooth(&floor, H20);
    let side = 25.0 * (1.0 - core::f64::consts::FRAC_PI_4);
    let both = smooth(&|z| left(z) * floor(z), 5.0);
    L50 * L50 * H20 - L50 * front - L50 * side + both
}

/// What the upright's round of 5 takes that the floor round `r` leaves: at height `z` the section
/// past the floor round's depth `b`, `5 - sqrt(25 - (x - 5)^2) > b`, from where `b` falls to 5 (the
/// left floor round, 5 high, ends below that).
fn upright_left_by(r: f64) -> f64 {
    let c = centre(r);
    let from = r - (r * r - (c - 5.0) * (c - 5.0)).sqrt();
    assert!(from > 5.0);
    // the area under the upright's round from its face to `x`
    let under = |x: f64| {
        let at = |x: f64| {
            let u = x - 5.0;
            5.0 * x - 0.5 * (u * (25.0 - u * u).max(0.0).sqrt() + 25.0 * fmath::asin(u / 5.0))
        };
        at(x) - at(0.0)
    };
    let left = |z: f64| {
        let b = (c - (r * r - (z - r) * (z - r)).max(0.0).sqrt()).clamp(0.0, 5.0);
        let x = 5.0 - (25.0 - (5.0 - b) * (5.0 - b)).max(0.0).sqrt();
        under(x) - b * x
    };
    integral(left, from, H20)
}

/// Row `PF3176`: at `r = 25`, five times the left floor round, the left round's rail on the
/// left face stops where the trace's reach ends, on the floor round's arc there, (0, 10, 5),
/// and the arc's circle runs through (0, 40, 5), where the run-out scan starts: main took that
/// one by the sign of a rounding and built a Full-clean body 71.2 too large, from about 1e-13
/// either side of 25. Now the rail ends where it stopped, continuous with 25 +- 1e-6 and equal
/// to the integral, the floor round keeping the front face's top edge (PF7336, Brett D123; rolled
/// past it, 43165.883404 at 25, the pin's too). With the upright, the three-edge corner keeps its
/// single rounds' `A ∩ B ∩ C` (43153.844851 rolled past), as either side.
#[test]
fn a_floor_round_five_times_the_left_floor_round_ends_it_on_its_arc() {
    for r in [25.0 - 1e-6, 25.0 - 1e-13, 25.0, 25.0 + 1e-14, 25.0 + 1e-6] {
        let v = volume_of(&floor_corner(r, false));
        let truth = floor_corner_by_parts(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
    let at = volume_of(&floor_corner(25.0, false));
    assert!((at - floor_corner_by_parts(25.0)).abs() < 1e-6, "R25: {at}");
    for r in [25.0 - 1e-13, 25.0] {
        let v = volume_of(&floor_corner(r, true));
        let abc = floor_corner_by_parts(r) - upright_left_by(r);
        assert!((v - abc).abs() < 1e-5, "r {r} three edges: {v} != {abc}");
    }
}

/// Row `PF3177`: a zone or two short of the height, the floor round leaves the front face a
/// strip whose short side, the upright round's rail, collapsed to one point while the
/// upright's round kept a piece as narrow beside it: main left the front face a loop of one
/// edge of no area (`LoopOrientation` at check, from 2e-5 to 1e-5 short of 20), then refused
/// it by name (`Consumed`); the pin refuses the band (`NoRoom`, 1e-4 short of 20 to 1e-5
/// past). Row `PF3138`: the strip is narrower than the insert's vertex reach (2e-5 here), so
/// the floor round is read off the face, as within the zone: the corner builds its single
/// rounds' `A ∩ B ∩ C` (by scx Boolean, to 1e-6) as at 1e-5 short. Past the reach (2.001e-5
/// and 3e-5 short) it keeps the setback fill.
#[test]
fn a_floor_round_within_the_reach_of_the_height_builds_the_corner_as_all_three_alone() {
    for (r, v) in [
        (H20 - 3e-5, 45_387.888_858),
        (H20 - 2.001e-5, 45_387.884_593),
        (H20 - 2e-5, 45_483.588_455),
        (H20 - 1.5e-5, 45_483.586_354),
        (H20 - 1.2e-5, 45_483.585_094),
        (H20 - 1e-5, 45_483.584_254),
    ] {
        let got = volume_of(&floor_corner(r, true));
        assert!((got - v).abs() < 1e-5, "r {r}: {got} != {v}");
    }
}

/// [`floor_and_upright`]'s body by another route, for `r` from 5 to 20 and the upright's round
/// `s` = 5: the block less the floor round's section along the block, less the upright's
/// along it, plus what both take. At height `z` below `r` the floor round takes
/// `y1 = r - sqrt(r^2 - (r - z)^2)` deep from the front, and of that the upright's corner
/// region `x < s - sqrt(s^2 - (y - s)^2)` for `y` up to `min(y1, s)`, in closed form; over
/// `z` the substitution `z = r (1 - cos t)` takes the square root's end smooth.
fn floor_and_upright_by_parts(r: f64) -> f64 {
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
    let s = 5.0;
    let f = |u: f64| {
        let u = u.clamp(-s, s);
        0.5 * (u * (s * s - u * u).max(0.0).sqrt() + s * s * fmath::asin(u / s))
    };
    let both = |a: f64| s * a - (f(a - s) - f(-s));
    let at = |t: f64| both((r - r * fmath::sin(t)).min(s)) * r * fmath::sin(t);
    // where `y1` reaches `s`
    let kink = fmath::asin((r - s) / r);
    let corner = 1.0 - FRAC_PI_4;
    L50 * L50 * H20 - L50 * r * r * corner - H20 * s * s * corner
        + integral(at, 0.0, kink)
        + integral(at, kink, FRAC_PI_2)
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and its front-left
/// upright at 5, two asks in one call (row `PF3138`): the body checked Full-clean.
fn floor_and_upright(r: f64) -> Brep {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.0, 0.0, 0.5 * H20), 5.0),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out
}

/// Row `PF3138`: from the zone to the insert's vertex reach short of the height (1e-5 to
/// 2e-5 on the 50 x 50 x 20 block, the same on the 10 x 10 x 3 one) the floor round leaves
/// the front face a strip as narrow beside the upright's round, whose ends the insert made one
/// vertex: main refused (`Consumed`, `LoopOrientation` before row `PF3177`; at 10 x 10 x 3
/// r = 3 - 1.5e-5 a Full-clean body whose volume refused `NoBox`). The pin refuses the band
/// (its code 1001, from 3e-5 short of the height up). Read off the face, as within the zone,
/// each builds the other route's body, continuous with either side: with the upright at `r`
/// the strip is kept (8 faces, the mitred volume), with the upright at 5 the two rounds'
/// volume by parts. The band's ends: 2.001e-5 short built before, as it does now.
#[test]
fn a_round_within_the_reach_of_the_face_mitres_with_the_upright() {
    for d in [-2.001e-5, -2e-5, -1.5e-5, -1.2e-5, -1.001e-5] {
        let r = H + d;
        let both = round_on(L, H, H, r, Pick::Both);
        let (v, truth) = (volume_of(&both), mitred(r));
        assert!((v - truth).abs() < 1e-6, "r 3{d:+e}: {v} != {truth}");
        assert_eq!(both.faces().count(), 8, "r 3{d:+e}: the strip kept");
        let r = H20 + d;
        let both = round_on(L50, H20, 0.0, r, Pick::Both);
        let (v, truth) = (volume_of(&both), mitred_on(L50, H20, r));
        assert!((v - truth).abs() < 1e-6, "R20{d:+e}: {v} != {truth}");
        assert_eq!(both.faces().count(), 8, "R20{d:+e}: the strip kept");
        let (v, truth) = (
            volume_of(&floor_and_upright(r)),
            floor_and_upright_by_parts(r),
        );
        assert!(
            (v - truth).abs() < 1e-6,
            "R20{d:+e} with R5: {v} != {truth}"
        );
    }
    // at and within the zone with the upright at 5, as before
    for d in [-1e-5, -5e-6, 0.0] {
        let r = H20 + d;
        let (v, truth) = (
            volume_of(&floor_and_upright(r)),
            floor_and_upright_by_parts(r),
        );
        assert!(
            (v - truth).abs() < 1e-6,
            "R20{d:+e} with R5: {v} != {truth}"
        );
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and its top front edge at
/// 5, two asks in one call (row `PF3185`): the body checked Full-clean, or the refusal.
fn front_and_top_front(r: f64) -> Result<Brep, scx_blend::InsertError> {
    front_and_top_front_at(r, 5.0)
}

/// [`front_and_top_front`] with the top front edge rounded at `t`.
fn front_and_top_front_at(r: f64, t: f64) -> Result<Brep, scx_blend::InsertError> {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.5 * L50, 0.0, H20), t),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)?.done.body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    Ok(out)
}

/// [`front_and_top_front`]'s body one round after the other, in closed form, for `r` within a
/// little of the height or past it: the floor round first (section `r^2 (1 - pi/4)`), then the top round
/// on the edge it leaves between the top and the floor round's cylinder (or the strip of the
/// front face above it). Its ball (radius 5, centre 5 under the top) lies `r - 5` from the
/// cylinder's axis, so it touches the cylinder, not the strip; the section it takes is bounded
/// by the top, the strip, the cylinder's arc and the ball's arc, its area by Green's theorem
/// (`(y dz - z dy) / 2` round the boundary, exact on lines and arcs).
fn front_then_top_front(r: f64) -> f64 {
    let seg = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |c: (f64, f64), s: f64, a: f64, b: f64| {
        0.5 * (s * s * (b - a)
            + s * (c.0 * (fmath::sin(b) - fmath::sin(a)) - c.1 * (fmath::cos(b) - fmath::cos(a))))
    };
    let axis = (r, r);
    let ball = (
        r - ((r - 5.0) * (r - 5.0) - (15.0 - r) * (15.0 - r)).sqrt(),
        15.0,
    );
    let q = (ball.0, H20);
    // the ball's foot on the cylinder, on the ray from the axis through its centre
    let k = r / (r - 5.0);
    let t = (
        axis.0 + (ball.0 - axis.0) * k,
        axis.1 + (ball.1 - axis.1) * k,
    );
    let at = |c: (f64, f64), p: (f64, f64)| fmath::atan2(p.1 - c.1, p.0 - c.0);
    let to_pi = |a: f64| {
        if a < 0.0 {
            a + core::f64::consts::TAU
        } else {
            a
        }
    };
    let mut area = 0.0;
    let start = if r < H20 {
        // the strip of the front face above the cylinder
        area += seg(q, (0.0, H20)) + seg((0.0, H20), (0.0, r));
        (0.0, r)
    } else {
        let y0 = r - (r * r - (r - H20) * (r - H20)).sqrt();
        area += seg(q, (y0, H20));
        (y0, H20)
    };
    area += arc(axis, r, to_pi(at(axis, start)), to_pi(at(axis, t)));
    area += arc(ball, 5.0, to_pi(at(ball, t)), at(ball, q));
    // past the height the floor round's corner square stands above the top by `d = r - 20`;
    // what of it lies outside the circle there, `int (r - sqrt(r^2 - u^2)) du` over `u` in
    // `[0, d]`, was never material
    let d = (r - H20).max(0.0);
    let above = r * d - 0.5 * (d * (r * r - d * d).sqrt() + r * r * fmath::asin(d / r));
    let front = r * r * (1.0 - core::f64::consts::FRAC_PI_4) - above;
    L50 * L50 * H20 - L50 * front - L50 * area.abs()
}

/// Row `PF3185`: the floor round at the block's height uses up the front face, whose top edge
/// is asked too. Main refused it (`BandsCross`) at 20 and 20 - 1e-6, where 20 + 1e-6 builds
/// the two one after the other; the pin refuses all three (`NoRoom`) and builds the same body
/// one after the other (45271.506899 at 20). Now within the zone of 20 the floor round is read
/// off the face, as past 20, and the floor round goes first: the body one round after the
/// other, continuous through 20.
#[test]
fn a_floor_round_as_high_as_the_block_with_the_top_front_round_goes_first() {
    for (r, pin) in [
        (H20 - 1e-6, 45_271.507_375),
        (H20, 45_271.506_899),
        (H20 + 1e-6, 45_271.506_423),
    ] {
        let v = volume_of(&front_and_top_front(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let truth = front_then_top_front(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
        assert!(
            (v - pin).abs() < 1e-6,
            "r {r}: {v} != the pin's one after the other {pin}"
        );
    }
}

/// The 50 x 50 x 20 block less a notch 10 x 10 along its top left (its front face L-shaped,
/// the reflex vertex at (10, 0, 10)), its floor's front edge rounded at `r` and the notch's
/// inner edge at 2, two asks in one call (row `PF3187`): the body checked Full-clean.
fn notched_front_and_inner(r: f64) -> Brep {
    let body = notched(10.0);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(10.0, 0.5 * L50, 10.0), 2.0),
    ];
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out
}

/// Row `PF3187`: on the notched block the floor round leaves the front face where the face
/// drops to the notch's floor, and the notch's inner edge, concave, is asked too: the crease
/// trim that ends the floor round takes rounds of one bend only, so main refused it
/// (`Unrolled`, `Concave`) short of 20, and the pin refuses it too (`TooLarge`, 9.99). Now the
/// floor round goes first and the inner round rounds what it leaves: the body the two build
/// one after the other, in either order, in scx and in the pin (40876.227422 at 19.9),
/// continuous with 20 (40835.571087, built before as the two one after the other).
#[test]
fn a_floor_round_leaving_a_notched_front_goes_before_the_notch_round() {
    for (r, pin) in [
        (19.9, 40_876.227_422),
        (H20 - 1e-6, 40_835.571_494),
        (H20, 40_835.571_087),
    ] {
        let v = volume_of(&notched_front_and_inner(r));
        assert!(
            (v - pin).abs() < 1e-6,
            "r {r}: {v} != the pin's one after the other {pin}"
        );
    }
}

/// The 50 x 50 x 20 block less a notch `x < 10, z > nz` through the depth: its front face
/// L-shaped, the tall part's top front edge running `x` 10..50 at the height.
fn notched(nz: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(-1.0, -1.0, nz),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let notch = made::block(&frame, [11.0, 52.0, H20 + 1.0 - nz].map(mm), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(
        &block(L50, H20),
        &notch,
        scx_boolean::BooleanOp::Subtract,
        &mut cx,
    )
    .unwrap()
    .body
}

/// [`notched`]'s block with its floor front edge rounded at `r` and the tall part's top front
/// edge at `t` (row `PF3185`'s stepped front), two asks in one call: the body checked
/// Full-clean.
fn notched_rounds(nz: f64, r: f64, t: f64) -> Brep {
    let body = notched(nz);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(30.0, 0.0, H20), t),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("nz {nz} r {r} t {t}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.list.is_empty(),
        "nz {nz} r {r} t {t}: {:?}",
        found.list
    );
    out
}

/// Row `PF3185`'s narrowing (review r20-review-1): on the notched block the front face is
/// L-shaped and, at the height, used up, and the tall part's top front edge, its own far
/// edge, is asked; but that edge runs over only part of the rail (`x` 10..50), so the face
/// keeps the rest beside it and is not read as off. The joint ask builds the two single
/// rounds' `A ∩ B` (by scx Boolean, equal to 1e-11), as before `PF3185`, where reading it off
/// refused `PastSideEdge` (fits 4.0 / 6.67) or built the one-after-the-other body. The pin
/// refuses these joint asks (`NoRoom`), and one after the other too.
#[test]
fn a_stepped_front_upper_edge_with_the_floor_round_at_the_height_builds_a_and_b() {
    for (nz, t, r, a_and_b) in [
        (10.0, 3.0, H20 - 1e-6, 40_722.181_793),
        (10.0, 3.0, H20, 40_722.181_390),
        (10.0, 5.0, H20 - 1e-6, 40_598.815_065),
        (10.0, 5.0, H20, 40_598.814_668),
        (10.0, 8.0, H20 - 1e-6, 40_310.347_450),
        (10.0, 8.0, H20, 40_310.347_065),
        (15.0, 3.0, H20 - 1e-6, 43_145.921_335),
        (15.0, 3.0, H20, 43_145.920_917),
        (15.0, 5.0, H20 - 1e-6, 43_022.554_607),
        (15.0, 5.0, H20, 43_022.554_195),
        (15.0, 8.0, H20 - 1e-6, 42_734.086_993),
        (15.0, 8.0, H20, 42_734.086_592),
    ] {
        let v = volume_of(&notched_rounds(nz, r, t));
        assert!(
            (v - a_and_b).abs() < 1e-6,
            "nz {nz} t {t} r {r}: {v} != A and B {a_and_b}"
        );
    }
}

/// [`notched`]'s block with its floor front edge rounded at `r` and the notch's inner edge
/// (concave, at `x` 10, `z` `nz`) at `s`, asked in `order` (`true`: the floor first): one call
/// with both asks, or (`apart`) one call each, one after the other, the inner edge found again
/// on the first's body. The body checked Full-clean.
fn notched_floor_and_inner(nz: f64, r: f64, s: f64, floor_first: bool, apart: bool) -> Brep {
    let body = notched(nz);
    let floor = Point3::new(0.5 * L50, 0.0, 0.0);
    let inner = Point3::new(10.0, 0.5 * L50, nz);
    let ask = |b: &Brep, at: Point3, r: f64| BlendAsk {
        edges: vec![edge_through(b, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut steps = vec![(floor, r), (inner, s)];
    if !floor_first {
        steps.reverse();
    }
    let what = format!("nz {nz} r {r} s {s} floor first {floor_first} apart {apart}");
    let out = if apart {
        let mut at = body;
        for (p, size) in steps {
            let asks = [ask(&at, p, size)];
            at = blend(&at, &asks, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
        }
        at
    } else {
        let asks: Vec<BlendAsk> = steps.iter().map(|&(p, size)| ask(&body, p, size)).collect();
        blend(&body, &asks, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body
    };
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    out
}

/// Row `PF3272`: on the block notched at 15 the notch's inner round of 5 is exactly as wide as
/// the notch's wall, so it takes the wall whole. With the floor's front round first (its rail
/// cuts into the notch's floor, so the wall runs on a little past the inner edge's end there,
/// beside the floor round), main read the wall as not used up, so the inner round as off it,
/// and refused (`Unrolled`, `Concave`): the joint ask and the floor round first refused while
/// the inner round first built. Now every order builds the same body, the pin's one after the
/// other in either order (its joint ask refuses `TooLarge`, 14.99).
#[test]
fn a_notch_round_as_wide_as_its_wall_builds_in_every_order_beside_the_floor_round() {
    for (r, pin) in [(15.5, 45_190.355_818), (H20, 43_484.566_261)] {
        for (floor_first, apart) in [(true, false), (false, false), (true, true), (false, true)] {
            let v = volume_of(&notched_floor_and_inner(15.0, r, 5.0, floor_first, apart));
            assert!(
                (v - pin).abs() < 1e-6,
                "r {r} floor first {floor_first} apart {apart}: {v} != the pin's {pin}"
            );
        }
    }
}

/// The straight edge of `body` through `q` (within 1e-9), found again on a later body whose
/// edge may have been cut back at an end.
fn edge_through(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                let ab = b - a;
                let t = ((q - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
                (a + ab * t - q).length() < 1e-9
                    && (curve.point(interval.mid()) - (a + ab * 0.5)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge through {q:?}"))
        .id()
}

/// A prism along `x`, 0..40, over the polygon `p` in (`y`, `z`).
fn prism_x(p: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let q = |i: usize| scx_num::vector2d::Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    let sides = (0..p.len())
        .map(|i| made::Segment::line(q(i), q(i + 1)))
        .collect();
    let region = made::Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    made::extrude(&region, &frame, made::Span::new(mm(0.0), mm(40.0)), &doc)
        .unwrap()
        .body
}

/// Review fix of row `PF3272`: a prism along `x` whose profile's side `y` 23, `z` 0..10 is
/// followed by a slanted side, its front face (`x` 0) running on 42 past the edge's span. The
/// front edge on that side rounded at 7, the front face's width there: the rail lands on the
/// front face's far edge (`y` 16), and the front face's far vertex at `z` 52 lies on the
/// slanted end face's plane (or on its side of the edge, with a further bend). The round's
/// end there is square to the edge (the region does not run on through the slanted face),
/// so the front face above `z` 10 stays, and the face is not used up: the round is read as
/// off it (row `PF835`), not as taking it whole. Main built these Full-clean; the first
/// PF3272 reading kept a strip of no width on the front face (`EdgesOverlap`). The pin builds
/// the same volumes, valid: the prism less the round's corner, 10 long.
#[test]
fn a_ledge_round_as_wide_as_its_face_beside_a_slanted_end_face_leaves_the_face_above() {
    let corner = 10.0 * 49.0 * (1.0 - core::f64::consts::FRAC_PI_4);
    for (p, prism) in [
        (
            &[[16.0, 0.0], [23.0, 0.0], [23.0, 10.0], [16.0, 52.0]][..],
            8680.0,
        ),
        (
            &[
                [16.0, 0.0],
                [23.0, 0.0],
                [23.0, 10.0],
                [20.0, 29.0],
                [16.2, 52.0],
                [16.0, 52.0],
            ][..],
            8912.0,
        ),
    ] {
        let body = prism_x(p);
        let asks = [BlendAsk {
            edges: vec![edge_at(&body, Point3::new(0.0, 23.0, 5.0))],
            size: Size::Radius(mm(7.0)),
            section: Section::Circle,
        }];
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend(&body, &asks, &mut cx)
            .unwrap_or_else(|e| panic!("{p:?}: {e:?}"))
            .done
            .body;
        let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{p:?}: {:?}", found.list);
        let (v, pin) = (volume_of(&out), prism - corner);
        assert!((v - pin).abs() < 1e-6, "{p:?}: {v} != the pin's {pin}");
    }
}

/// Row `PF3138` on a front face leaning in (a prism over `(0, 0) (50, 0) (50, 20) (5, 20)`
/// in `(y, z)`), its floor edge rounded beside the end's upright at 5: the strip a round
/// leaves is `d / tan(a / 2)` wide for a round `d` short of the face (`a` the floor's angle
/// with the face), 1.28e-5 and 1.92e-5 here, past the zone and within the reach. Main refused
/// both (`Consumed`); read off the face they build Full-clean and equal the two single
/// rounds' `A ∩ B` by scx Boolean.
#[test]
fn a_floor_round_within_the_reach_of_a_leaning_face_builds_both_rounds_alone() {
    let prism = || prism_x(&[[0.0, 0.0], [50.0, 0.0], [50.0, 20.0], [5.0, 20.0]]);
    // the round as wide as the face: `|(5, 20)| tan(a / 2)`, `tan a = 20 / 5`
    let h = fmath::hypot(5.0, 20.0) * fmath::tan(0.5 * fmath::atan2(20.0, 5.0));
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let round = |asks: &[(Point3, f64)], cx: &mut Cx<'_>| {
        let body = prism();
        let asks: Vec<BlendAsk> = asks
            .iter()
            .map(|&(at, r)| BlendAsk {
                edges: vec![edge_through(&body, at)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        blend(&body, &asks, cx)
            .unwrap_or_else(|e| panic!("{e:?}"))
            .done
            .body
    };
    let (floor, up) = (Point3::new(20.0, 0.0, 0.0), Point3::new(0.0, 2.5, 10.0));
    for d in [-1.5e-5, -1e-5] {
        let r = h + d;
        let both = round(&[(floor, r), (up, 5.0)], &mut cx);
        let found = scx_check::check(&both, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "d {d}: {:?}", found.list);
        let a = round(&[(floor, r)], &mut cx);
        let b = round(&[(up, 5.0)], &mut cx);
        let and = scx_boolean::boolean(&a, &b, scx_boolean::BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body;
        let (v, w) = (volume_of(&both), volume_of(&and));
        assert!((v - w).abs() < 1e-6, "d {d}: {v} != A ∩ B {w}");
    }
}

/// The 50 x 50 x 20 block less a notch 10 x 10 through its front, x from 20 to 30 (its front
/// face two pieces, the left one 20 wide, ending at the notch's left wall), its floor front
/// edge from 0 to 20 rounded at `r` and, at `s`, the upright through `at`, two asks in one call
/// (row `PF3138`, review fix): the body checked Full-clean.
fn notched_front_floor_and(r: f64, at: Point3, s: f64) -> Brep {
    let doc = Document::default();
    let p = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [30.0, 10.0],
        [30.0, 0.0],
        [50.0, 0.0],
        [50.0, 50.0],
        [0.0, 50.0],
    ];
    let q = |i: usize| scx_num::vector2d::Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    let sides = (0..p.len())
        .map(|i| made::Segment::line(q(i), q(i + 1)))
        .collect();
    let region = made::Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = made::extrude(&region, &frame, made::Span::new(mm(0.0), mm(H20)), &doc)
        .unwrap()
        .body;
    let asks = [(Point3::new(10.0, 0.0, 0.0), r), (at, s)].map(|(at, r)| BlendAsk {
        edges: vec![edge_through(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    });
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}, {s} at {at:?}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.list.is_empty(),
        "r {r}, {s} at {at:?}: {:?}",
        found.list
    );
    out
}

/// Row `PF3138` (review fix): within the insert's vertex reach of 20 (1e-5 to 2e-5 short) the
/// floor round leaves the left piece of a notched front a strip that narrow, ending at the
/// notch's wall, and the upright beside it (the front-left one at 5, or the notch's convex
/// side edge at 3) a piece as short, tangent at its foot to the floor round's cylinder. The
/// floor round goes first; the upright's piece is read as taken away and its round alone
/// carried, as within the zone: both build their single rounds' `A ∩ B` (by scx Boolean, to
/// 1e-6), Full-clean, continuous with either side, as main's insert built them. The slice
/// before the fix refused the band (`ThinnerThanResolution` on the upright's region, and
/// `Corner { End(RunsOut) }`: its rail on the notch wall ran out short of the cylinder).
#[test]
fn a_floor_round_within_the_reach_of_a_notched_front_builds_both_rounds_alone() {
    let left = Point3::new(0.0, 0.0, 10.0);
    let side = Point3::new(20.0, 0.0, 10.0);
    for (d, up, by_side) in [
        (-2.001e-5, 46_251.472_732_735, 46_274.273_004_565),
        (-2e-5, 46_251.472_731_064, 46_274.273_002_865),
        (-1.5e-5, 46_251.471_895_357, 46_274.272_152_974),
        (-1.2e-5, 46_251.471_393_932, 46_274.271_643_040),
        (-1e-5, 46_251.471_059_649, 46_274.271_303_083),
    ] {
        let r = H20 + d;
        let v = volume_of(&notched_front_floor_and(r, left, 5.0));
        assert!((v - up).abs() < 1e-6, "R20{d:+e} with 5: {v} != A ∩ B {up}");
        let v = volume_of(&notched_front_floor_and(r, side, 3.0));
        assert!(
            (v - by_side).abs() < 1e-6,
            "R20{d:+e} with the notch side 3: {v} != A ∩ B {by_side}"
        );
    }
}

/// Row `PF3138` (review): within the insert's vertex reach of 20 the floor round is read off
/// the front face beside the asked top front edge too (row `PF3185`'s reading): main refused
/// the band (`BandsCross`); the floor round now goes first and the two build the body one
/// after the other, continuous with 20 - 1e-6 ([`a_floor_round_as_high_as_the_block_with_the_top_front_round_goes_first`]).
#[test]
fn a_floor_round_within_the_reach_of_the_height_with_the_top_front_round_goes_first() {
    for r in [H20 - 2e-5, H20 - 1.5e-5, H20 - 1.2e-5, H20 - 1.001e-5] {
        let v = volume_of(&front_and_top_front(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let truth = front_then_top_front(r);
        assert!((v - truth).abs() < 1e-8, "r {r}: {v} != {truth}");
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and, at 5 each, its top
/// front edge and (with `left`) its left face's top edge, in one call (row `PF3186`): the
/// body checked Full-clean.
fn front_top_front_left(r: f64, left: bool) -> Brep {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut asks = vec![
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.5 * L50, 0.0, H20), 5.0),
    ];
    if left {
        asks.push(ask(Point3::new(0.0, 0.5 * L50, H20), 5.0));
    }
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out
}

/// [`front_top_front_left`]'s body one round after the other, for `r` past the height: the
/// floor round alone, then (one call) the edge it leaves between the top and its cylinder,
/// `r - sqrt(r^2 - (r - 20)^2)` behind the front, and the left top edge, at 5 each.
fn front_then_top_front_left(r: f64) -> f64 {
    let body = block(L50, H20);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // (rolling past, as the rounds of the one call of several edges do: row PF3892)
    let first = blend_with(
        &body,
        &[BlendAsk {
            edges: vec![edge_at(&body, Point3::new(0.5 * L50, 0.0, 0.0))],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }],
        &rolling_past(),
        &mut cx,
    )
    .unwrap()
    .done
    .body;
    let y0 = r - (r * r - (r - H20) * (r - H20)).sqrt();
    let edges = vec![
        edge_at(&first, Point3::new(0.5 * L50, y0, H20)),
        edge_at(&first, Point3::new(0.0, 0.5 * (L50 + y0), H20)),
    ];
    let out = blend(
        &first,
        &[BlendAsk {
            edges,
            size: Size::Radius(mm(5.0)),
            section: Section::Circle,
        }],
        &mut cx,
    )
    .unwrap()
    .done
    .body;
    volume_of(&out)
}

/// Row `PF3186` (ruled 12-12, the selection-intent rule): past the height the floor round
/// takes the front face whole, and with it the top front edge; the top keeps a line edge
/// the floor round made along it, a little behind it. The top front ask goes to that edge,
/// so the top front is rounded: the body one round after the other, continuous with 20 + 1e-6
/// (where the edge still lives on a strip of the front face). Main carried the top front's
/// round alone instead (`A ∩ B`, row `PF2798`): 45421.382515 at 20.1, a jump of about 150 from
/// 20 + 1e-6 (and 45165.146022 with the left top edge too). The pin refuses the joint ask
/// (`NoRoom`; it drops the top front past 20) and builds 45223.787847 (44972.279908 with the
/// left top) one after the other.
#[test]
fn a_floor_round_past_the_height_rounds_the_top_front_edge_it_leaves() {
    for r in [H20 + 1e-6, H20 + 1e-4, 20.01, 20.1, 20.5, 21.0] {
        let v = volume_of(&front_top_front_left(r, false));
        let truth = front_then_top_front(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
    let v = volume_of(&front_top_front_left(20.1, false));
    assert!((v - 45_223.787_847).abs() < 1e-6, "R20.1: {v} != the pin's");
    // with the left top edge: the floor round, then the other two in one call
    for r in [H20 + 1e-6, 20.1, 21.0] {
        let v = volume_of(&front_top_front_left(r, true));
        let truth = front_then_top_front_left(r);
        assert!((v - truth).abs() < 1e-6, "r {r} with LT: {v} != {truth}");
    }
    let v = volume_of(&front_top_front_left(20.1, true));
    assert!(
        (v - 44_972.279_908).abs() < 1e-6,
        "R20.1 with LT: {v} != the pin's"
    );
}

/// Row `PF3186` (band-review-1 F1): the back top round past the height also takes its face
/// whole and shares the top with the top front edge, so its tangent rail on the top runs
/// along the top front's span. Only the floor round, which took the front face, replaced the
/// top front edge, so the top front ask goes to the floor round's edge on the top whatever
/// the order of the asks: the body one round after the other, 40888.723861 (the closed form
/// one after the other at 20.1 and 5, less the back top round's removal), Full-clean; since PF7336
/// (Brett D123) the back top round keeps its face's floor edge and takes
/// `50 * 20 (20.1 - sqrt(20.1^2 - 0.1^2))` less. The floor round's far edge is the top front one,
/// itself picked, so it is not kept. Before,
/// with the back top round first the ask went to its tangent rail and the call refused
/// (`Plan(Read { Smooth })`); main carried the top front (`A ∩ B`, 41086.318529).
#[test]
fn a_round_sharing_only_a_kept_face_is_not_the_successor() {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let ff = || ask(Point3::new(0.5 * L50, 0.0, 0.0), 20.1);
    let tf = || ask(Point3::new(0.5 * L50, 0.0, H20), 5.0);
    let bt = || ask(Point3::new(0.5 * L50, L50, H20), 20.1);
    let both = BlendAsk {
        edges: [bt().edges, ff().edges].concat(),
        size: Size::Radius(mm(20.1)),
        section: Section::Circle,
    };
    let want = 40_888.723_861 + L50 * H20 * (20.1 - centre(20.1));
    for (name, asks) in [
        ("FF, TF, BT", vec![ff(), tf(), bt()]),
        ("BT, FF, TF", vec![bt(), ff(), tf()]),
        ("BT, TF, FF", vec![bt(), tf(), ff()]),
        ("TF, BT, FF", vec![tf(), bt(), ff()]),
        ("{BT, FF}, TF", vec![both.clone(), tf()]),
    ] {
        let v = volume_of(&built(&body, &asks));
        assert!((v - want).abs() < 1e-6, "{name}: {v}");
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `floor` and its top front
/// edge at `t`, two asks in one call (rows `PF3324`, `PF3325`): the body checked Full-clean.
fn floor_and_top_front(floor: impl Fn(&Brep, EdgeId) -> Size, t: f64) -> Brep {
    let body = block(L50, H20);
    let (ff, tf) = (
        edge_at(&body, Point3::new(0.5 * L50, 0.0, 0.0)),
        edge_at(&body, Point3::new(0.5 * L50, 0.0, H20)),
    );
    let asks = [
        BlendAsk {
            edges: vec![ff],
            size: floor(&body, ff),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![tf],
            size: Size::Radius(mm(t)),
            section: Section::Circle,
        },
    ];
    built(&body, &asks)
}

/// `asks` on `body` in one call: the body checked Full-clean.
fn built(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, asks, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    out
}

/// A radius law from `a` at `edge`'s start to `b` at its end.
fn law(body: &Brep, edge: EdgeId, a: f64, b: f64) -> Size {
    let from = body.edge(edge).unwrap().start().id();
    Size::law(
        EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[mm(a), mm(b)],
            from,
        )
        .unwrap(),
    )
}

/// Row `PF3324` (pf3186-review-1 F1): the top front round one after the other lies on the
/// top and inside the floor round's cylinder, and the larger it is the lower it touches the
/// cylinder; at half the height it reaches the floor. Past it there is no such round, and
/// the ask had been sent to the edge behind the top front all the same (refused,
/// `Plan(Trace Station Undecided)`, where main built `A ∩ B`). Now the room is read from the
/// floor round's body before the ask is sent, and past it the top front's round alone is
/// carried as main does. Truths: the 2-D sections, exact (pf3186-review-1's `sec.py`,
/// integrated piece by piece): `A ∩ B` 44651.716125 at 10.5 and 44359.074527 at 12, the one
/// after the other 39607.543399 at 9.9 (and 42671.458676 with the floor round at 25).
#[test]
fn a_top_front_round_past_the_room_the_floor_round_leaves_is_carried() {
    for (t, truth) in [
        (9.9, 39_607.543_399),
        (10.5, 44_651.716_125),
        (12.0, 44_359.074_527),
    ] {
        let v = volume_of(&floor_and_top_front(|_, _| Size::Radius(mm(20.1)), t));
        assert!((v - truth).abs() < 1e-6, "t {t}: {v} != {truth}");
    }
    let v = volume_of(&floor_and_top_front(|_, _| Size::Radius(mm(25.0)), 10.5));
    assert!((v - 42_584.020_734).abs() < 1e-6, "R25 t 10.5: {v}");
}

/// Row `PF3325` (pf3186-review-1 F2): a floor round by a law leaves the top an edge that is
/// no line at one offset, and was read as no edge at all: the top front carried (`A ∩ B`,
/// 45400.476576 for the law 20.1..20.2), about 177 off the constant 20.1's one after the
/// other (45223.787847). Now the edge is found along the round's spine, whatever its shape:
/// the law 20.1..20.1 is the constant's body, and 20.1..20.2 lies between the constant
/// 20.1's and 20.2's one after the other (45175.861840), not near `A ∩ B`.
#[test]
fn a_floor_round_by_a_law_rounds_the_top_front_edge_it_leaves() {
    let v = volume_of(&floor_and_top_front(|b, e| law(b, e, 20.1, 20.1), 5.0));
    assert!((v - 45_223.787_847).abs() < 1e-6, "law 20.1..20.1: {v}");
    let v = volume_of(&floor_and_top_front(|b, e| law(b, e, 20.1, 20.2), 5.0));
    assert!(
        v < 45_223.787_847 && v > 45_175.861_840,
        "law 20.1..20.2: {v} not between the constants' one after the other"
    );
}

/// The disc of radius 50 and height 20 with its floor rim rounded at `r` and its top rim at
/// `t` (each rim found by its middle, opposite the seam), two asks in one call (row `PF3325`'s curved plan): the body checked Full-clean.
fn disc_rims(r: f64, t: f64) -> Brep {
    let body = made::cylinder(&Frame::WORLD, mm(50.0), mm(H20), &Document::default())
        .unwrap()
        .body;
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(-50.0, 0.0, 0.0), r),
        ask(Point3::new(-50.0, 0.0, H20), t),
    ];
    built(&body, &asks)
}

/// Row `PF3325`: on a curved plan the floor rim's round past the height leaves the top an
/// arc (a circle) along the old top rim, which the line test missed (the top rim carried).
/// Now the top rim is rounded one after the other there, and past the room carried. Truths:
/// the 2-D sections revolved (Pappus), exact: one after the other 129594.871766 at 20.1 and
/// 115961.499451 at 25; `A ∩ B` 126263.642488 with the top rim at 10.5.
#[test]
fn a_disc_floor_rim_round_past_the_height_rounds_the_top_rim_it_leaves() {
    for (r, t, truth) in [
        (20.1, 5.0, 129_594.871_766),
        (25.0, 5.0, 115_961.499_451),
        (20.1, 10.5, 126_263.642_488),
    ] {
        let v = volume_of(&disc_rims(r, t));
        assert!((v - truth).abs() < 1e-6, "r {r} t {t}: {v} != {truth}");
    }
}

/// Row `PF3281` (rule B, rows `PF3326`): short of the height the floor front round and the top
/// front round take parallel strips of the front face that overlap all along (`r + 5 > 20`):
/// no joint body has both on the face, and main refused the pair (`BandsCross`; the pin
/// `NoRoom`). The larger round now goes first and the smaller rounds what it leaves, its
/// ball on the top and the floor round's cylinder: the body the pin builds one after the
/// other (45319.016469 at 19.9, 45276.267325 at 19.99), the closed form, continuous with 20
/// ([`a_floor_round_as_high_as_the_block_with_the_top_front_round_goes_first`]). At 15 the
/// strips only touch and the two build together, as before.
#[test]
fn a_floor_round_whose_band_crosses_the_top_front_band_goes_first() {
    for (r, pin) in [
        (15.5, Some(47_150.917_213)),
        (17.0, Some(46_592.025_756)),
        (19.5, Some(45_506.907_493)),
        (19.9, Some(45_319.016_469)),
        (19.99, Some(45_276.267_325)),
        (19.999, None),
        (H20 - 1e-4, None),
        (15.0, None),
    ] {
        let v = volume_of(&front_and_top_front(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let truth = front_then_top_front(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
        if let Some(pin) = pin {
            assert!(
                (v - pin).abs() < 1e-6,
                "r {r}: {v} != the pin's one after the other {pin}"
            );
        }
    }
}

/// Row `PF3281` (rule B): the larger of two crossing parallel bands goes first whichever edge
/// it rounds. The floor round 12 with the top round 9, and the floor round 9 with the top
/// round 12, build the same body, the pin's larger-first build (47502.567734 both; the pin
/// refuses them smaller first, `TooLarge`, `RailLeavesFace`). Equal rounds have no larger
/// ([`two_equal_crossing_front_bands_build_a_and_b`]).
#[test]
fn the_larger_of_two_crossing_front_bands_goes_first() {
    for (r, t) in [(12.0, 9.0), (9.0, 12.0)] {
        let v = volume_of(
            &front_and_top_front_at(r, t).unwrap_or_else(|e| panic!("r {r} t {t}: {e:?}")),
        );
        assert!(
            (v - 47_502.567_734).abs() < 1e-6,
            "r {r} t {t}: {v} != the pin's larger first 47502.567734"
        );
    }
}

/// The 50 x 50 x 20 block with the edge through `at` rounded alone at `r`, rolling past a
/// face's far edge as every round of a request of several edges does (row `PF3892`, the pin's
/// `blend_session`: only a request of one edge keeps it).
fn block_round_alone(at: Point3, r: f64, cx: &mut Cx<'_>) -> Brep {
    let body = block(L50, H20);
    let asks = [BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend_with(&body, &asks, &rolling_past(), cx)
        .unwrap_or_else(|e| panic!("{r} at {at:?} alone: {e:?}"))
        .done
        .body
}

/// Row `PF3326` (rule B, approved by the owner 12-13): two equal rounds whose bands cross on
/// the front face (the floor and top front rounds at `r`, `2r > 20`) have no one-after-the-
/// other body (the second's ball, as large as the first's cylinder, fits neither on the strip
/// left nor inside the cylinder), so the joint ask builds the two single rounds' `A ∩ B` (by
/// scx Boolean, to 1e-6), Full-clean, with a crease where the two cylinders meet. Main refused
/// them: `TooLarge` (fits 10) at 11 to 15, `Unrolled` (both rounds off the face) at 21 and
/// 25. The pin refuses 11 (`TooLarge`).
#[test]
fn two_equal_crossing_front_bands_build_a_and_b() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for r in [10.5, 11.0, 15.0, 21.0, 25.0] {
        let v = volume_of(&front_and_top_front_at(r, r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let w = front_and_top_front_a_and_b(r, &mut cx);
        assert!((v - w).abs() < 1e-6, "r {r}: {v} != A ∩ B {w}");
    }
    let v = volume_of(&front_and_top_front_at(11.0, 11.0).unwrap());
    assert!((v - 47_404.834_812).abs() < 1e-5, "R11 twice: {v}");
}

/// The 50 x 50 x 20 block's floor and top front edges, each rounded alone at `r`,
/// intersected by scx Boolean: their `A ∩ B` (row `PF3326`).
fn front_and_top_front_a_and_b(r: f64, cx: &mut Cx<'_>) -> f64 {
    let a = block_round_alone(Point3::new(0.5 * L50, 0.0, 0.0), r, cx);
    let b = block_round_alone(Point3::new(0.5 * L50, 0.0, H20), r, cx);
    let and = scx_boolean::boolean(&a, &b, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    volume_of(&and)
}

/// Row `PF3326` (ruled 12-13, the carry is per edge): one ask holding both the floor and the
/// top front edges at one radius builds as the two asks do. At 11 and 21 the bands cross: the
/// floor round goes first and the top front edge alone is carried, `A ∩ B` (by scx Boolean,
/// to 1e-6); at 5 they do not cross and build together, equal to `A ∩ B` too (the rounds
/// apart). Each body Full-clean.
#[test]
fn one_ask_holding_both_crossing_front_edges_builds_a_and_b() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for r in [11.0, 21.0, 5.0] {
        let body = block(L50, H20);
        let asks = [BlendAsk {
            edges: vec![
                edge_at(&body, Point3::new(0.5 * L50, 0.0, 0.0)),
                edge_at(&body, Point3::new(0.5 * L50, 0.0, H20)),
            ],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let out = blend(&body, &asks, &mut cx)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
            .done
            .body;
        let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
        let (v, w) = (volume_of(&out), front_and_top_front_a_and_b(r, &mut cx));
        assert!((v - w).abs() < 1e-6, "r {r}: {v} != A ∩ B {w}");
    }
}

/// Row `PF3326` (ruled 12-13, the carry is per edge): a prism along `x`, 40 long, the
/// 50 x 20 block's section in front of a step up to 40 at `y` 25. Its floor front edge is
/// asked at 11; the top front edge, whose band crosses the floor round's, is asked at 11 in
/// one ask with the step's root, concave, which crosses nothing. Only the top front edge is
/// carried: the step's root is rounded in the pass after the floor round (carried, a concave
/// edge is refused, `Swallowed` `Adds`). The body is the floor round and the root round
/// together, less what the top front round alone takes from the prism (two scx Booleans, to
/// 1e-6), Full-clean.
#[test]
fn a_carried_edge_takes_only_itself_out_of_its_ask() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let step = || {
        prism_x(&[
            [0.0, 0.0],
            [L50, 0.0],
            [L50, 40.0],
            [25.0, 40.0],
            [25.0, H20],
            [0.0, H20],
        ])
    };
    let body = step();
    let ff = edge_at(&body, Point3::new(20.0, 0.0, 0.0));
    let tf = edge_at(&body, Point3::new(20.0, 0.0, H20));
    let root = edge_at(&body, Point3::new(20.0, 25.0, H20));
    let ask = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: Size::Radius(mm(11.0)),
        section: Section::Circle,
    };
    let out = blend(&body, &[ask(vec![ff]), ask(vec![tf, root])], &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    let both = blend(&body, &[ask(vec![ff]), ask(vec![root])], &mut cx)
        .unwrap()
        .done
        .body;
    let top = blend(&body, &[ask(vec![tf])], &mut cx).unwrap().done.body;
    let taken = scx_boolean::boolean(&step(), &top, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let truth = scx_boolean::boolean(&both, &taken, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let (v, w) = (volume_of(&out), volume_of(&truth));
    assert!((v - w).abs() < 1e-6, "{v} != {w}");
}
