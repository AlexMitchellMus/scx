// Written for solidcorex. Apache-2.0.
//! Two edges of a slanted face blended together where both end beside a shallow slope (row `PF13424`).
//!
//! A block 96 x 36 x 18 whose top falls behind `y` = 8 right of `x` = 66; a slanted face through the slope's
//! side ends it there. The slanted face's top and back edges meet in a corner, and both end on the foot of the
//! slope. What the blend leaves is the block cut by the slanted face alone, its two edges blended, joined with
//! all that stands under the slope's own plane: the blend ends on that plane, carried on under the face.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Span};

use crate::sc::b3::{chamfer_ask, edge_at, round_ask};
use crate::sc::{common, cut, mm, polygon, sound, union, vol, with_cx};

/// The profile `ring` in `y` and `z` along `x`, from `x[0]` to `x[1]`.
fn along_x(ring: &[[f64; 2]], x: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(polygon(ring), Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    made::extrude(&region, &frame, Span::new(mm(x[0]), mm(x[1])), &doc)
        .unwrap()
        .body
}

/// The slope of `degrees`, turned over the middle of the block where `turned`.
struct Part {
    fall: f64,
    turned: bool,
}

impl Part {
    fn new(degrees: f64, turned: bool) -> Self {
        let fall = scx_num::fmath::tan(degrees.to_radians());
        Self { fall, turned }
    }

    fn at(&self, x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(if self.turned { 96.0 - x } else { x }, y, z)
    }

    /// All that stands under the slanted face's plane.
    fn under_the_face(&self) -> Brep {
        let down = Vec3::from(Vec3::new(0.0, 1.0, -self.fall).normalized().unwrap());
        let level = self.at(42.0, 42.0, 18.0) - self.at(66.0, 8.0, 18.0);
        let up = Vec3::from(down.cross(level).normalized().unwrap());
        let up = if up.z < 0.0 { -up } else { up };
        let corner = self.at(66.0, 8.0, 18.0) - (up + down + up.cross(down)) * 200.0;
        let frame = Frame::new(corner, up, down).unwrap();
        let size = [400.0, 400.0, 200.0].map(mm);
        with_cx(|cx| scx_make::block(&frame, size, cx))
            .unwrap()
            .body
    }

    /// The part, the block cut by the slanted face alone, and the block under the slope.
    fn bodies(&self) -> [Brep; 3] {
        let end = 18.0 - 28.0 * self.fall;
        let block = along_x(
            &[[0.0, 0.0], [36.0, 0.0], [36.0, 18.0], [0.0, 18.0]],
            [0.0, 96.0],
        );
        let sloped = along_x(
            &[
                [0.0, 0.0],
                [36.0, 0.0],
                [36.0, end],
                [8.0, 18.0],
                [0.0, 18.0],
            ],
            [0.0, 96.0],
        );
        let cut_off = common(&block, &self.under_the_face());
        let far = 18.0 - 48.0 * self.fall;
        let over = along_x(
            &[[8.0, 18.0], [56.0, far], [56.0, 33.0], [8.0, 33.0]],
            if self.turned {
                [-20.0, 76.0]
            } else {
                [20.0, 116.0]
            },
        );
        let part = cut(&block, &cut(&over, &self.under_the_face()));
        [part, cut_off, sloped]
    }

    /// The slanted face's top and back edges.
    fn picks(&self) -> [Point3; 2] {
        // the back edge starts where the top one meets the block's back, at `x` = 46.2353
        let corner = 42.0 + 24.0 * 6.0 / 34.0;
        let middle = 0.5 * (corner + 66.0);
        [
            self.at(middle, 22.0, 18.0),
            self.at(middle, 36.0, 18.0 - 14.0 * self.fall),
        ]
    }
}

fn ask(body: &Brep, picks: [Point3; 2], size: f64, round: bool) -> BlendAsk {
    let edges = picks.map(|p| edge_at(body, p)).to_vec();
    if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    }
}

/// `body` with the two edges blended, checked in full; what it takes.
fn takes(body: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<(Brep, f64), String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(body, &[ask], &BlendOptions::default(), &mut cx);
    let made = made.map_err(|e| e.to_string())?.done.body;
    sound("blended", &made);
    let taken = vol(body) - vol(&made);
    Ok((made, taken))
}

/// What the blend leaves, built without one that ends beside the slope: see the module.
fn left(part: &Part, size: f64, round: bool) -> Brep {
    let [_, cut_off, sloped] = part.bodies();
    let ask = ask(&cut_off, part.picks(), size, round);
    union(&takes(&cut_off, ask, Proofs::Sample).unwrap().0, &sloped)
}

/// The blend of both edges of `body` against what it should leave: the volume, and every corner.
fn holds(
    part: &Part,
    (what, body): (&str, &Brep),
    (size, round): (f64, bool),
    proofs: Proofs,
) -> Result<f64, String> {
    let want = left(part, size, round);
    let mut takes_so = f64::NAN;
    for turned in [false, true] {
        let mut ask = ask(body, part.picks(), size, round);
        if turned {
            ask.edges.reverse();
        }
        let (made, taken) = takes(body, ask, proofs).map_err(|e| format!("{what}: {e}"))?;
        let off = vol(&made) - vol(&want);
        if off.abs() > 1e-4 {
            return Err(format!("{what}: {off:e} more than it should leave"));
        }
        for v in made.vertices() {
            let near = |w: scx_brep::Vertex<'_>| (w.point() - v.point()).length() < 1e-4;
            if !want.vertices().any(near) {
                return Err(format!("{what}: a corner at {:?}", v.point()));
            }
        }
        takes_so = taken;
    }
    Ok(takes_so)
}

/// Slopes of 3 to 7 degrees, where the slope's foot runs back over the back edge's end: both edges end on the
/// slope's plane, in either order of the picks, on planes and on nets, and on the part turned over.
#[test]
fn two_edges_of_a_slanted_face_end_on_the_slope_beside_it() {
    let mut wrong = Vec::new();
    for degrees in [3.0, 5.0, 7.0] {
        for turned in [false, true] {
            let part = Part::new(degrees, turned);
            let [planes, ..] = part.bodies();
            let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
            for (size, round) in [
                (0.4, true),
                (1.0, true),
                (2.0, true),
                (0.4, false),
                (2.0, false),
            ] {
                let bodies = [
                    ("planes", &planes, Proofs::Sample),
                    ("planes, proved", &planes, Proofs::Prove),
                    ("nets", &nets, Proofs::Sample),
                ];
                for (on, body, proofs) in bodies {
                    let what = format!("{on} {degrees} {size} round {round} turned {turned}");
                    let got = holds(&part, (&what, body), (size, round), proofs);
                    wrong.extend(got.err());
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// What the round takes, by an integral over columns worked out apart from the kernel (to 5e-5).
#[test]
fn the_round_takes_what_the_integral_says() {
    for (degrees, r, want) in [
        (3.0, 1.0, 3.73468),
        (5.0, 0.4, 0.55632),
        (5.0, 1.0, 3.46184),
        (5.0, 2.0, 13.74647),
        (7.0, 1.0, 3.22276),
    ] {
        let part = Part::new(degrees, false);
        let [body, ..] = part.bodies();
        let got = holds(&part, ("planes", &body), (r, true), Proofs::Sample).unwrap();
        assert!((got - want).abs() < 5e-5, "{degrees} {r}: {got} for {want}");
    }
}

/// On a slope of 1 or 2 degrees the slope's plane cuts a large blend many sizes on, past the corner where the
/// picked edges meet: it holds the blend there too.
#[test]
fn a_slight_slope_holds_a_large_blend_past_the_corner() {
    for (degrees, size) in [(1.0, 1.0), (1.0, 2.0), (2.0, 2.0), (2.0, 3.0)] {
        let part = Part::new(degrees, false);
        let [body, ..] = part.bodies();
        for round in [true, false] {
            let what = format!("{degrees} {size} round {round}");
            holds(&part, (&what, &body), (size, round), Proofs::Sample).unwrap();
        }
    }
}

/// The block from `lo` to `hi`.
fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(|cx| scx_make::block(&frame, size, cx))
        .unwrap()
        .body
}

/// The picks of a request, each with whether the sloping or leaning wall ends it.
type Held = [(Point3, bool)];

/// `plain` with `wall` joined, and then `block` where there is one, its edges at `picks` blended in either order.
/// What is left should be the blend of them all on `plain` alone, with what the blend of the picks `wall` doesn't
/// end leaves of the wall, and the block. `None` where it is, else how it is not.
fn beside_a_wall(
    plain: &Brep,
    (wall, block): (&Brep, Option<&Brep>),
    picks: &Held,
    (size, round): (f64, bool),
) -> Option<String> {
    let ask = |body: &Brep, all: bool, turned: bool| {
        let of = picks.iter().filter(|(_, held)| all || !held);
        let mut edges: Vec<_> = of.map(|&(p, _)| edge_at(body, p)).collect();
        if turned {
            edges.reverse();
        }
        if round {
            round_ask(edges, size)
        } else {
            chamfer_ask(edges, size)
        }
    };
    let on_plain = |all: bool| {
        let made = takes(plain, ask(plain, all, false), Proofs::Sample);
        made.unwrap().0
    };
    let kept = if picks.iter().all(|&(_, held)| held) {
        wall.clone()
    } else {
        // (the wall itself stands outside `plain`; under the face it keeps what the other picks leave)
        union(&cut(wall, plain), &common(wall, &on_plain(false)))
    };
    let (mut part, mut want) = (union(plain, wall), union(&on_plain(true), &kept));
    if let Some(block) = block {
        (part, want) = (union(&part, block), union(&want, block));
    }
    [false, true].into_iter().find_map(|turned| {
        let made = match takes(&part, ask(&part, true, turned), Proofs::Sample) {
            Ok((made, _)) => made,
            Err(e) => return Some(format!("turned {turned}: {e}")),
        };
        let off = vol(&made) - vol(&want);
        let near = |p: Point3| want.vertices().any(|w| (w.point() - p).length() < 1e-4);
        let stray = made.vertices().find(|v| !near(v.point()));
        (off.abs() > 1e-4 || stray.is_some()).then(|| {
            format!(
                "turned {turned}: {off:.6}, {:?}",
                stray.map(scx_brep::Vertex::point)
            )
        })
    })
}

const SIZES: [(f64, bool); 4] = [(0.5, true), (1.0, true), (2.0, true), (1.0, false)];

/// A ledge in the corner of a block, both its outer edges ended by one wall on one foot: a flat wall at 30 to 120
/// degrees holds both blends on its plane, a round post on its arc holds each past its own end.
#[test]
fn a_ledge_before_a_flat_wall_or_a_round_post() {
    let mut wrong = Vec::new();
    let plain = boxed([0.0; 3], [20.0, 20.0, 10.0]);
    let tall = boxed([0.0; 3], [20.0, 20.0, 20.0]);
    let ledge = [[20.0, 17.0], [17.0, 20.0]].map(|[x, y]| (Point3::new(x, y, 10.0), true));
    let mut walls = Vec::new();
    for lean in [30.0_f64, 60.0, 80.0, 90.0, 100.0, 120.0] {
        let angle = lean.to_radians();
        let (s, c) = (scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let (out, along) = (Vec3::new(h * s, h * s, c), Vec3::new(h, -h, 0.0));
        let foot = Point3::new(16.0, 16.0, 10.0);
        let corner = foot - (out + along + out.cross(along)) * 100.0;
        let frame = Frame::new(corner, out, along).unwrap();
        let half = with_cx(|cx| scx_make::block(&frame, [200.0, 200.0, 100.0].map(mm), cx));
        walls.push((format!("flat {lean}"), half.unwrap().body));
    }
    let upright = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let post = with_cx(|cx| scx_make::cylinder(&upright, mm(24.0), mm(20.0), cx));
    walls.push(("post".to_owned(), post.unwrap().body));
    for (what, wall) in &walls {
        let wall = common(&tall, wall);
        for set in SIZES {
            let got = beside_a_wall(&plain, (&wall, None), &ledge, set);
            wrong.extend(got.map(|got| format!("{what} {set:?}: {got}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The slope ends the slanted face's top edge alone: the other pick meets that one at the corner and turns away, the
/// back edge onto an upright block, or the block's own back edge, which shares the corner's vertex and not the face.
/// The slope holds no blend but the top edge's. Blends shallower than the slope falls in all.
#[test]
fn a_slope_holds_no_pick_that_ends_elsewhere() {
    let mut wrong = Vec::new();
    let corner = 42.0 + 24.0 * 6.0 / 34.0;
    for degrees in [1.0, 3.0, 5.0, 12.0] {
        let part = Part::new(degrees, false);
        let [_, cut_off, sloped] = part.bodies();
        let [top, _] = part.picks();
        let block = boxed([60.0, 30.0, 0.0], [96.0, 36.0, 30.0]);
        let down = 28.0 * part.fall * (50.0 - corner) / (66.0 - corner);
        let back = Point3::new(50.0, 36.0, 18.0 - down);
        let behind = Point3::new(20.0, 36.0, 18.0);
        for set in SIZES {
            for (what, other, block) in [("block", back, Some(&block)), ("behind", behind, None)] {
                // (a blend as deep as the slope falls there runs out over the slope itself, or takes too much at
                // the corner, here as before this rule: not asked)
                if set.0 > 24.0 * part.fall {
                    continue;
                }
                let picks = [(top, true), (other, false)];
                let got = beside_a_wall(&cut_off, (&sloped, block), &picks, set);
                wrong.extend(got.map(|got| format!("{what} {degrees} {set:?}: {got}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
