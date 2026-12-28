// Written for solidcorex. Apache-2.0.
//! A wall edge its rim's larger rounds use up (row `PF10876`): the smaller round goes on along their
//! mitre to where the edge ended, in one blend with them. Held to integrals without a kernel.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_PI_2, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CreaseError, EdgeOverflow, InsertError, RollRefusedWhy, Size,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Origin};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, mirrored, moved, turned};

use crate::leaning_rim::{drafted, gauss};
use crate::sc::{block, cut, cylinder, edges_at, mm, sound, vol};

/// Two walls leaning alike meet at 127 degrees seen from above under a flat top at this height, their
/// edge over x = y.
const RISE: f64 = 30.0;
/// The walls' horizontal normals, (1, 3) and (3, 1) over this.
const PLAN: f64 = 3.162_277_660_168_379_5;

/// x and y of a bore's axis back from the edge's top end, 12.513 along the diagonal.
const AXIS: f64 = 8.848_076_211_353_316;

/// The report's lean in radians, 24.1 degrees.
fn reported() -> f64 {
    fmath::asin(1.0 / 6.0_f64.sqrt())
}

/// The walls' solid with its edge ended.
#[derive(Debug, Clone, Copy)]
pub struct Part {
    /// How far the walls lean from upright, in radians.
    pub lean: f64,
    pub end: End,
}

/// What ends the walls' edge: an upright bore, or an upright flat square to the edge seen from above.
#[derive(Debug, Clone, Copy)]
pub enum End {
    /// The bore's radius; its axis stands [`AXIS`] from the edge's top end, as in the report.
    Bore(f64),
    /// How far short of the edge's top end, along the diagonal seen from above, the flat stands.
    Flat(f64),
}

impl Part {
    /// x and y where the walls' edge meets the top.
    fn top(self) -> f64 {
        RISE * fmath::tan(self.lean) / 1.6_f64.sqrt()
    }

    /// How far the point over `(x, y)` stands clear of what is cut away; negative within it.
    fn clear(self, x: f64, y: f64) -> f64 {
        let top = self.top();
        match self.end {
            End::Bore(r) => {
                let o = top - AXIS;
                fmath::hypot(x - o, y - o) - r
            }
            End::Flat(short) => (x + y) / SQRT_2 - (top * SQRT_2 - short),
        }
    }

    /// The part: the walls' solid with this end cut.
    pub fn body(self) -> Brep {
        let (lean, top) = (self.lean, self.top());
        let foot = [[0.0, 0.0], [90.0, -30.0], [100.0, 100.0], [-30.0, 90.0]];
        let whole = drafted(&foot, lean, RISE, 1.0);
        let tool = match self.end {
            End::Bore(r) => {
                let o = top - AXIS;
                cylinder([o, o, -1.0], [0.0, 0.0, 1.0], r, RISE + 10.0)
            }
            End::Flat(short) => {
                let c = top * SQRT_2 - short;
                let p = [
                    [c * SQRT_2 + 80.0, -80.0],
                    [-80.0, c * SQRT_2 + 80.0],
                    [-200.0, -200.0],
                ];
                crate::sc::extrude_xy(crate::sc::polygon(&p), vec![], -1.0, RISE + 10.0)
            }
        };
        cut(&whole, &tool)
    }
}

/// The height of the top and the walls rounded at `big_r`, over a point.
fn height(part: Part, x: f64, y: f64, big_r: f64) -> f64 {
    let (lean, top) = (part.lean, part.top());
    let (p, q) = (x - top, y - top);
    let u = ((p + 3.0 * q) / PLAN).min((3.0 * p + q) / PLAN);
    let rail = big_r * fmath::tan((FRAC_PI_2 - lean) / 2.0);
    if u < rail - big_r * fmath::cos(lean) {
        RISE + u / fmath::tan(lean)
    } else if u < rail {
        RISE - big_r + (big_r * big_r - (u - rail) * (u - rail)).max(0.0).sqrt()
    } else {
        RISE
    }
}

/// A point of the ball of `r` rolled along the two rounds' mitre, and before it (`f` under the lean)
/// down the walls: `p` runs over the contact fan from one side's foot, 0, to its middle, 1.
fn rolled(part: Part, f: f64, p: f64, [big_r, r]: [f64; 2]) -> [f64; 3] {
    let (lean, top) = (part.lean, part.top());
    let (q, a) = (big_r - r, f.max(lean));
    let (ca, sa) = (fmath::cos(a), fmath::sin(a));
    let down = (lean - f).max(0.0);
    let u = big_r * fmath::tan((FRAC_PI_2 - lean) / 2.0) - q * ca - down;
    let z = RISE - big_r + q * sa - down / fmath::tan(lean);
    let c = top + u * PLAN / 4.0;
    let n = [-ca / PLAN, -3.0 * ca / PLAN, sa];
    let m = [n[1], n[0], n[2]];
    let cos = n[0] * m[0] + n[1] * m[1] + n[2] * m[2];
    let wide = fmath::acos(cos.clamp(-1.0, 1.0));
    let e: [f64; 3] = if wide < 1e-9 {
        n
    } else {
        let t = p * wide / 2.0;
        let (ct, st) = (fmath::cos(t), fmath::sin(t) / fmath::sin(wide));
        std::array::from_fn(|i| ct * n[i] + st * (m[i] - cos * n[i]))
    };
    [c + r * e[0], c + r * e[1], z + r * e[2]]
}

/// What the smaller round takes off the part with `end` and its top rounded at `big_r`, by an
/// `n`-point rule: over the plan of the ball's band, clear of the end, the height it takes off.
pub fn taken_by(part: Part, sizes: [f64; 2], n: u32) -> f64 {
    let lean = part.lean;
    let nodes = gauss(n);
    let mut sum = 0.0;
    for &(x, w) in &nodes {
        let p = f64::midpoint(x, 1.0);
        let clear = |f: f64| {
            let s = rolled(part, f, p, sizes);
            part.clear(s[0], s[1])
        };
        let (mut a, mut b) = (lean - 8.0, FRAC_PI_2);
        for _ in 0..80 {
            let m = f64::midpoint(a, b);
            if clear(m) < 0.0 { a = m } else { b = m }
        }
        for (lo, hi) in [(b, lean), (b.max(lean), FRAC_PI_2)] {
            if hi - lo < 1e-12 {
                continue;
            }
            for &(y, g) in &nodes {
                let f = f64::midpoint(lo, hi) + (hi - lo) / 2.0 * y;
                let h = 1e-5_f64.min((hi - lo) * (1.0 - y.abs()) / 4.0);
                let k = 1e-5;
                let by = |a: [f64; 3], b: [f64; 3], h: f64| {
                    [(b[0] - a[0]) / (2.0 * h), (b[1] - a[1]) / (2.0 * h)]
                };
                let d = by(
                    rolled(part, f - h, p, sizes),
                    rolled(part, f + h, p, sizes),
                    h,
                );
                let e = by(
                    rolled(part, f, p - k, sizes),
                    rolled(part, f, p + k, sizes),
                    k,
                );
                let s = rolled(part, f, p, sizes);
                sum += w / 2.0 * g * (hi - lo) / 2.0
                    * (d[0] * e[1] - d[1] * e[0]).abs()
                    * (height(part, s[0], s[1], sizes[0]) - s[2]);
            }
        }
    }
    // the other half of the fan is its mirror image in x = y
    2.0 * sum
}

pub fn taken(part: Part, sizes: [f64; 2]) -> f64 {
    let fine = taken_by(part, sizes, 30);
    let off = (fine - taken_by(part, sizes, 20)).abs();
    assert!(off < 1e-5, "{part:?}, {sizes:?}: {off}");
    fine
}

/// The report's shape with this end.
fn with(end: End) -> Part {
    Part {
        lean: reported(),
        end,
    }
}

/// The top edges over the two walls, and the edge between the walls.
pub fn picks(part: Part, b: &Brep) -> (Vec<EdgeId>, EdgeId) {
    let t = part.top();
    let rim = edges_at(b, &[[t + 45.0, t - 15.0, RISE], [t - 15.0, t + 45.0, RISE]]);
    let c = t * 29.9 / RISE;
    (rim, edges_at(b, &[[c, c, 29.9]])[0])
}

pub fn asked(rim: &[EdgeId], wall: EdgeId, [big_r, r]: [f64; 2]) -> Vec<BlendAsk> {
    [(rim.to_vec(), big_r), (vec![wall], r)]
        .into_iter()
        .map(|(edges, r)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

pub fn blended(b: &Brep, asks: &[BlendAsk], settings: &Settings) -> Result<Brep, InsertError> {
    blended_by(b, asks, &BlendOptions::default(), settings)
}

fn blended_by(
    b: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    settings: &Settings,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, asks, opts, &mut cx).map(|d| d.done.body)
}

/// The tops alone and both sizes in one blend: the volume the smaller round takes off.
fn off(part: Part, b: &Brep, at: &str, sizes: [f64; 2], proofs: Proofs) -> f64 {
    let settings = Settings::new().with_proofs(proofs);
    let (rim, wall) = picks(part, b);
    let asks = asked(&rim, wall, sizes);
    let tops = blended(b, &asks[..1], &settings).unwrap();
    let one = blended(b, &asks, &settings).unwrap_or_else(|e| panic!("{at}: {e:?}"));
    sound(at, &one);
    vol(&tops) - vol(&one)
}

/// How far a body may be from the integral, mm3: `Sample` fits the round within 1e-5 over at most 10 mm2;
/// under `Prove` it is the ball's own surface, and the integral's rule is what is left.
fn allowed(proofs: Proofs) -> f64 {
    if proofs == Proofs::Prove { 2e-6 } else { 1e-4 }
}

/// The case lab's two-blend bodies less those without the small round, 0.672140 and 0.599279: the
/// integral is that round's, clipped by the bore.
#[test]
fn the_integral_is_the_round_made_before_the_bore() {
    for (top, two) in [(8.0, 0.672_140), (10.0, 0.599_279)] {
        let one = taken(with(End::Bore(10.5)), [top, 3.0]);
        assert!((one - two).abs() < 1e-5, "top {top}: {one}");
    }
}

/// The report's sizes and both sides of every place the shape changes: the edge between the walls is used
/// up at 6.8045; the round's middle leaves the walls at 8.08 and its feet at 9.2.
#[test]
fn the_round_runs_on_along_the_mitre_as_its_edge_is_used_up() {
    let part = with(End::Bore(10.5));
    let b = part.body();
    let mut wrong = Vec::new();
    for top in [
        6.0, 6.7, 6.8, 6.804, 6.8045, 6.805, 6.81, 7.0, 7.5, 8.0, 8.05, 8.1, 8.5, 9.0, 9.1, 9.2,
        9.3, 9.5, 9.7, 9.8, 10.0,
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = off(
                part,
                &b,
                &format!("top {top}, {proofs:?}"),
                [top, 3.0],
                proofs,
            );
            let want = taken(part, [top, 3.0]);
            if (got - want).abs() > allowed(proofs) {
                wrong.push(format!("top {top}, {proofs:?}: {got} for {want}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Other small rounds and bores, and an upright flat in the bore's place.
#[test]
fn other_sizes_and_a_flat_end_run_on_too() {
    let mut wrong = Vec::new();
    for (end, top, r) in [
        (End::Bore(10.5), 7.5, 1.0),
        (End::Bore(10.5), 8.0, 5.0),
        (End::Bore(10.5), 8.0, 7.0),
        (End::Bore(11.5), 5.0, 3.0),
        (End::Bore(11.5), 8.0, 2.0),
        (End::Bore(9.0), 14.0, 4.0),
        (End::Flat(2.0), 6.7, 3.0),
        (End::Flat(2.0), 7.0, 3.0),
        (End::Flat(2.0), 8.5, 3.0),
        (End::Flat(1.0), 7.0, 2.0),
        (End::Flat(2.0), 14.0, 5.0),
    ] {
        let part = with(end);
        let at = format!("{end:?}, {top} and {r}");
        let b = part.body();
        let want = taken(part, [top, r]);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = off(part, &b, &at, [top, r], proofs);
            if (got - want).abs() > allowed(proofs) {
                wrong.push(format!("{at}, {proofs:?}: {got} for {want}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The order of the asks and of the edges in one, and where the part stands, change nothing.
#[test]
fn the_order_of_the_picks_and_the_part_s_place_change_nothing() {
    let part = with(End::Bore(10.5));
    let b = part.body();
    let (rim, wall) = picks(part, &b);
    let settings = Settings::new();
    let turn = turned();
    let out = |by: f64| {
        let map = Map {
            name: "out",
            affine: Affine::translation(Vec3::new(by, -by, by)) * turn.affine,
            scale: 1.0,
        };
        moved(&b, &map).unwrap()
    };
    for top in [6.0, 6.81, 8.0, 10.0] {
        let want = taken(part, [top, 3.0]);
        let asks = asked(&rim, wall, [top, 3.0]);
        let tops = vol(&blended(&b, &asks[..1], &settings).unwrap());
        let mut turned_about = asked(&[rim[1], rim[0]], wall, [top, 3.0]);
        turned_about.reverse();
        for (what, on, asks) in [
            ("reversed", b.clone(), &turned_about),
            ("turned", moved(&b, &turned()).unwrap(), &asks),
            ("mirrored", moved(&b, &mirrored()).unwrap(), &asks),
            ("ten metres out", out(1.0e4), &asks),
            ("a hundred metres out", out(1.0e5), &asks),
        ] {
            let one = blended(&on, asks, &settings).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            // a hundred metres out the check calls this round nearly singular where it closes, with the
            // straight part of its edge there too
            if !what.starts_with("a hundred") {
                sound(what, &one);
            }
            let got = tops - vol(&one);
            assert!(
                (got - want).abs() < 1e-4,
                "{what}, top {top}: {got}, want {want}"
            );
        }
    }
}

/// On NURBS copies of the faces: the same round, or refused; never another body.
#[test]
fn on_nets_the_round_is_the_same_or_refused() {
    let part = with(End::Bore(10.5));
    let b = scx_bodyq::nurbs_twin(&part.body(), &[]).unwrap().body;
    let (rim, wall) = picks(part, &b);
    let settings = Settings::new();
    for top in [6.0, 6.81, 8.0, 10.0] {
        let asks = asked(&rim, wall, [top, 3.0]);
        let tops = blended(&b, &asks[..1], &settings).unwrap();
        match blended(&b, &asks, &settings) {
            Ok(one) => {
                let got = vol(&tops) - vol(&one);
                let want = taken(part, [top, 3.0]);
                assert!((got - want).abs() < 1e-4, "top {top}: {got}, want {want}");
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Unsupported, "top {top}: {e:?}"),
        }
    }
}

/// A pocket cut up from below into the part beside the bore: the wedge would cover it, and the blend is refused by name.
#[test]
fn another_opening_past_the_edge_s_end_is_refused_by_name() {
    let part = with(End::Bore(10.5));
    let t = part.top();
    let b = cut(
        &part.body(),
        &block([t + 0.4, t + 0.4, -1.0], [2.0, 2.0, 28.0]),
    );
    let (rim, wall) = picks(part, &b);
    let refused = blended(&b, &asked(&rim, wall, [8.0, 3.0]), &Settings::new()).unwrap_err();
    assert!(
        matches!(refused, InsertError::EdgeUsedUp { edge, cause: CreaseError::PastEnds } if edge == wall),
        "{refused:?}"
    );
}

/// An opening the top rounds reach, across their mitre: the body without it with the opening cut out,
/// or, where a hole from below leaves the mitre in two pieces, refused at the corner. The small round is
/// never made on one of the pieces.
#[test]
fn an_opening_across_the_mitre_is_cut_out_or_refused_by_name() {
    let part = with(End::Bore(10.5));
    let settings = Settings::new();
    let plain = {
        let b = part.body();
        let (rim, wall) = picks(part, &b);
        blended(&b, &asked(&rim, wall, [10.0, 3.0]), &settings).unwrap()
    };
    // the mitre's middle is 0.82 in from the corner on x and y, 1.61 under the top
    let at = part.top() + 0.72;
    for (what, hole, whole) in [
        ("closed", block([at, at, 28.0], [0.2, 0.2, 1.0]), true),
        ("slot", block([at, at - 3.0, 28.2], [0.2, 6.0, 0.2]), true),
        ("tunnel", block([at, -60.0, 28.2], [0.2, 180.0, 0.2]), true),
        ("from below", block([at, at, -1.0], [0.2, 0.2, 30.0]), false),
        (
            "drilled",
            cylinder([at, at, -1.0], [0.0, 0.0, 1.0], 0.1, 29.9),
            false,
        ),
    ] {
        let b = cut(&part.body(), &hole);
        let (rim, wall) = picks(part, &b);
        let asks = asked(&rim, wall, [10.0, 3.0]);
        let mut turned_about = asked(&[rim[1], rim[0]], wall, [10.0, 3.0]);
        turned_about.reverse();
        blended(&b, &asks[..1], &settings).expect("the top rounds alone");
        for asks in [asks, turned_about] {
            match blended(&b, &asks, &settings) {
                Ok(x) => {
                    let (got, want) = (vol(&x), vol(&cut(&plain, &hole)));
                    assert!(
                        whole && (got - want).abs() < 1e-5,
                        "{what}: {got}, want {want}"
                    );
                }
                Err(e) => assert!(
                    !whole
                        && matches!(
                            e,
                            InsertError::RollRefused {
                                why: RollRefusedWhy::NoArc,
                                ..
                            }
                        ),
                    "{what}: {e:?}"
                ),
            }
        }
    }
}

/// `x, y >= 0` over the plane `z = 0.2 x`, up to the one `end` above it: the two walls lean apart, so
/// the rails of the pair's rounds of 10 end at 10.198 and 12.198 on the edge between them.
fn uneven(end: f64) -> Brep {
    let side = [[0.0, 0.0], [60.0, 12.0], [60.0, 12.0 + end], [0.0, end]];
    let f = crate::sc::frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    crate::sc::extrude_in(&f, crate::sc::polygon(&side), vec![], -60.0, 0.0)
}

/// Walls that lean apart: the round ends as on a longer part cut to length afterwards, also where the
/// end lies between the two rails and one wall still carries the ball. The pair's rounds are asked to
/// roll past the end: by default a round wider than its wall keeps that wall's far edge (row `PF7336`),
/// which is another shape ([`rounds_wider_than_their_walls_keep_the_far_edges`]).
#[test]
fn walls_that_lean_apart_end_as_a_longer_part_cut_to_length() {
    let settings = Settings::new();
    let asks_on = |b: &Brep| {
        let rim = edges_at(b, &[[30.0, 0.0, 6.0], [0.0, 30.0, 0.0]]);
        let wall = edges_at(b, &[[0.0, 0.0, 5.0]])[0];
        let mut turned_about = asked(&[rim[1], rim[0]], wall, [10.0, 3.0]);
        turned_about.reverse();
        [asked(&rim, wall, [10.0, 3.0]), turned_about]
    };
    let past = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let long = uneven(40.0);
    let long = blended(&long, &asks_on(&long)[0], &settings).unwrap();
    let mut wrong = Vec::new();
    for end in [9.0, 10.0, 10.5, 11.2, 12.0, 13.0] {
        let b = uneven(end);
        let want = vol(&crate::sc::common(&long, &b));
        for asks in asks_on(&b) {
            match blended_by(&b, &asks, &past, &settings) {
                Ok(one) => {
                    sound("uneven", &one);
                    if (vol(&one) - want).abs() > 1e-4 {
                        wrong.push(format!("{end}: {} for {want}", vol(&one)));
                    }
                }
                Err(e) => wrong.push(format!("{end}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same walls 10 high under rounds of 10, which need 12.2 and 10.2 of them: by default each round
/// keeps its wall's far edge (row `PF7336`). The pair alone is held to an integral over the plan of
/// how deep the deeper of the two rounds takes the slab from below; the smaller round then takes some
/// more, on the piece of the walls' edge that is left.
#[test]
fn rounds_wider_than_their_walls_keep_the_far_edges() {
    const END: f64 = 10.0;
    const R: f64 = 10.0;
    let l = 1.04_f64.sqrt();
    // the ball's centre from each wall: 10 from the bottom plane and 10 from the wall's far edge
    let ay = (R * R - fmath::powi(R - END / l, 2)).sqrt();
    let (mut lo, mut hi) = (0.0, R);
    for _ in 0..100 {
        let x = 0.5 * (lo + hi);
        let short = x * x + fmath::powi(0.2 * x + R * l - END, 2) < R * R;
        *(if short { &mut lo } else { &mut hi }) = x;
    }
    let (ax, az) = (lo, 0.2 * lo + R * l);
    let foot = ax + 0.2 * R / l;
    // under a circle's arc from its middle to `t`, and the round at y = 0 taken from 0 to `y`
    let arc = |t: f64| 0.5 * (t * (R * R - t * t).sqrt() + R * R * fmath::asin(t / R));
    let taken = |y: f64| l * (R * y - arc(y - ay) + arc(-ay));
    let mut off = (60.0 - foot) * taken(ay);
    for (t, w) in gauss(60) {
        let x = 0.5 * foot * (1.0 + t);
        let deep = az - (R * R - fmath::powi(x - ax, 2)).sqrt() - 0.2 * x;
        let level = ay - (R * R - fmath::powi(R - deep / l, 2)).sqrt();
        off += 0.5 * foot * w * (taken(level) + (60.0 - level) * deep);
    }
    let want = 60.0 * 60.0 * END - off;
    assert!((want - 32_952.882_012).abs() < 1e-5, "{want}");

    let b = uneven(END);
    let rim = edges_at(&b, &[[30.0, 0.0, 6.0], [0.0, 30.0, 0.0]]);
    let wall = edges_at(&b, &[[0.0, 0.0, 5.0]])[0];
    let settings = Settings::new();
    for rim in [[rim[0], rim[1]], [rim[1], rim[0]]] {
        let asks = asked(&rim, wall, [R, 3.0]);
        let pair = blended(&b, &asks[..1], &settings).unwrap();
        sound("the pair", &pair);
        assert!(
            (vol(&pair) - want).abs() < 1e-4,
            "{} for {want}",
            vol(&pair)
        );
        let turned_about: Vec<BlendAsk> = asks.iter().rev().cloned().collect();
        for asks in [asks, turned_about] {
            let all = blended(&b, &asks, &settings).unwrap();
            sound("all three", &all);
            assert_eq!(all.faces().count(), 7);
            let less = want - vol(&all);
            assert!(less > 0.0 && less < 5.0, "{less}");
        }
    }
}

/// The history with a second corner in the same blend, one that keeps its edge: every list in order, and
/// from each asked edge a face, the small round's from its wall edge and the pair's both.
#[test]
fn the_history_names_every_asked_edge() {
    let part = with(End::Bore(10.5));
    let b = part.body();
    // the corner across, over (100, 100), its walls' edge leaning as steeply
    let top_corner = |b: &Brep| {
        let mut on_top = b
            .vertices()
            .map(scx_brep::Vertex::point)
            .filter(|p| (p.z - RISE).abs() < 1e-6 && (p.x - p.y).abs() < 1e-6)
            .collect::<Vec<_>>();
        on_top.sort_by(|p, q| p.x.total_cmp(&q.x));
        *on_top.last().unwrap()
    };
    let c = top_corner(&b);
    let (near, wall) = picks(part, &b);
    let across = {
        let v = crate::sc::vertex_at(&b, [c.x, c.y, c.z]);
        let at: Vec<EdgeId> = b
            .vertex(v)
            .unwrap()
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        let level = |e: &EdgeId| {
            let ends = b.edge(*e).unwrap().ends();
            ends.iter()
                .all(|v| (b.vertex(*v).unwrap().point().z - RISE).abs() < 1e-6)
        };
        let rim: Vec<EdgeId> = at.iter().copied().filter(level).collect();
        let up = at.iter().copied().find(|e| !level(e)).unwrap();
        (rim, up)
    };
    let rim: Vec<EdgeId> = near.iter().chain(&across.0).copied().collect();
    let doc = Document::default();
    let settings = Settings::new();
    // 8 goes through the wedge, 10 along the mitre alone
    for top in [8.0, 10.0] {
        let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let asks = vec![ask(rim.clone(), top), ask(vec![wall, across.1], 3.0)];
        let back = |v: &[EdgeId]| v.iter().rev().copied().collect::<Vec<_>>();
        let turned_about = vec![ask(vec![across.1, wall], 3.0), ask(back(&rim), top)];
        let alone = vec![ask(rim.clone(), top), ask(vec![across.1], 3.0)];
        let made = |asks: &[BlendAsk]| {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(&b, asks, &BlendOptions::default(), &mut cx).unwrap()
        };
        let without = made(&alone);
        let before = vol(&without.done.body);
        for asks in [asks, turned_about] {
            let done = made(&asks);
            let (body, changes) = (&done.done.body, &done.done.changes);
            let off = before - vol(body);
            let want = taken(part, [top, 3.0]);
            assert!((off - want).abs() < 1e-4, "{top}: {off} for {want}");
            assert!(
                changes.edges.created.is_sorted_by(|a, b| a.0 < b.0),
                "{top}"
            );
            assert!(
                changes.faces.created.is_sorted_by(|a, b| a.0 < b.0),
                "{top}"
            );
            for &e in &rim {
                let of = origins(&done, e);
                assert!(of.contains(&Origin::Edge(e)), "{top}: {e:?}: {of:?}");
            }
            // the round comes of its edge, and of the edge's vertex along the mitre
            let v = crate::sc::vertex_at(&b, [part.top(), part.top(), RISE]);
            let of = origins(&done, wall);
            assert_eq!(of, [Origin::Edge(wall), Origin::Vertex(v)], "{top}");
            // and the corner that keeps its edge has the history it has without this one
            assert_eq!(
                origins(&done, across.1),
                origins(&without, across.1),
                "{top}"
            );
        }
    }
}

/// What the faces made for the asked edge `e` come of.
fn origins(done: &Blended, e: EdgeId) -> Vec<Origin> {
    let created = &done.done.changes.faces.created;
    let mut all = Vec::new();
    for m in done.made.iter().filter(|m| m.edge() == e) {
        let (_, of) = created.iter().find(|(f, _)| *f == m.face()).unwrap();
        all.extend_from_slice(of.as_slice());
    }
    all.sort_unstable();
    all.dedup();
    all
}

/// Top rounds of two sizes meet in no plane mitre: that corner is not this row's, and is refused as
/// it was, in either order of the picks.
#[test]
fn an_unequal_pair_is_still_refused() {
    let part = with(End::Bore(10.5));
    let b = part.body();
    let (rim, wall) = picks(part, &b);
    for (one, other) in [(8.0, 9.0), (9.0, 8.0), (10.0, 9.5)] {
        let mut asks = asked(&rim[..1], wall, [one, 3.0]);
        asks.extend(asked(&rim[1..], wall, [other, 3.0]).into_iter().take(1));
        for turn in [false, true] {
            if turn {
                asks.reverse();
            }
            let refused = blended(&b, &asks, &Settings::new()).unwrap_err();
            assert_eq!(
                refused.kind(),
                ErrorKind::Refused,
                "{one} and {other}: {refused:?}"
            );
            assert!(
                !matches!(refused, InsertError::EdgeUsedUp { .. }),
                "{refused:?}"
            );
        }
    }
}

/// A budget that runs out anywhere on the way is said as that, never as a refusal.
#[test]
fn a_short_budget_is_never_a_refusal() {
    let part = with(End::Bore(10.5));
    let b = part.body();
    let (rim, wall) = picks(part, &b);
    let asks = asked(&rim, wall, [8.0, 3.0]);
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let work = blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .report
        .work;
    for i in 1..24 {
        let short = settings.with_budget(work * i / 24);
        let e = blended(&b, &asks, &short).expect_err("a short budget is noticed");
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{i} of 24: {e:?}");
    }
}
