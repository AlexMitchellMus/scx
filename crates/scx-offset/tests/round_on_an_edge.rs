// Written for solidcorex. Apache-2.0.
//! Row `PF11200` (the pin's #42682): a round at the foot of a wall that is wider than the ledge it
//! stands over rests on the ledge's edge. The wall moved by itself, the round follows it at its
//! radius, as it does on a wide floor.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, Join, Offset, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// How long the part is along the wall.
const LONG: f64 = 40.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Where the part stands: at the origin, turned, and turned far out.
fn places() -> [Frame; 3] {
    let far = |k: f64, z: [f64; 3], x: [f64; 3]| {
        let [z, x] = [z, x].map(|v| Vec3::new(v[0], v[1], v[2]));
        Frame::new(Point3::new(k, -k, k), z, x).unwrap()
    };
    [
        far(0.0, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        far(0.0, [0.3, -0.5, 0.8], [1.0, 0.2, 0.1]),
        far(1e5, [0.3, -0.5, 0.8], [1.0, 0.2, 0.1]),
    ]
}

/// A rib over a block with a slot beside it: the rib's sides, the slot's, all across the part, the
/// ledge between them at height 0.
#[derive(Clone, Copy)]
struct Part {
    rib: [f64; 2],
    slot: [f64; 2],
    /// How high the block's top is before the rib and past the slot.
    tops: [f64; 2],
}

const PART: Part = Part {
    rib: [-3.0, 3.0],
    slot: [5.0, 13.0],
    tops: [0.0, 0.0],
};

impl Part {
    fn sharp(&self, at: &Frame) -> Brep {
        let ([a, b], [c, d], [f, g]) = (self.rib, self.slot, self.tops);
        let ring = [
            [-30.0, -12.0],
            [30.0, -12.0],
            [30.0, g],
            [d, g],
            [d, -6.0],
            [c, -6.0],
            [c, 0.0],
            [b, 0.0],
            [b, 10.0],
            [a, 10.0],
            [a, f],
            [-30.0, f],
        ];
        let p = |i: usize| Point2::new(ring[i % ring.len()][0], ring[i % ring.len()][1]);
        let sides = (0..ring.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect();
        let doc = Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(LONG));
        extrude(&region, at, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn area(&self) -> f64 {
        let ([a, b], [c, d]) = (self.rib, self.slot);
        let [f, g] = self.tops;
        let block = 720.0 - 6.0 * (d - c) + (a + 30.0) * f + (30.0 - d) * g;
        block + 10.0 * (b - a)
    }

    /// The part's volume with a round of `r` at the rib's foot beside the slot: made after all else.
    fn rounded(&self, r: f64) -> f64 {
        LONG * (self.area() + filling(self.slot[0] - self.rib[1], r))
    }
}

/// What a ball of `r` leaves open between a wall and a ledge `w` wide, across: its centre `r` from the
/// wall, and over the ledge's edge where it does not reach down to the ledge before it.
fn filling(w: f64, r: f64) -> f64 {
    if w >= r {
        return (1.0 - PI / 4.0) * r * r;
    }
    let (past, high) = (r - w, (r * r - (r - w) * (r - w)).sqrt());
    let turn = fmath::atan2(high, past);
    w * high - 0.5 * r * r * turn + 0.5 * past * high
}

/// Whether the edges of `f` that run along the part all pass `on`, across it, and there are some.
fn along(b: &Brep, at: &Frame, f: FaceId, on: impl Fn(f64, f64) -> bool) -> bool {
    let mut any = false;
    for e in b.edges().filter(|e| e.fins().any(|x| x.face == f)) {
        let ends = e.ends().map(|v| at.to_local(b.vertex(v).unwrap().point()));
        if (ends[0].z - ends[1].z).abs() < 1.0 {
            continue;
        }
        any = true;
        if !ends.iter().all(|p| on(p.x, p.y)) {
            return false;
        }
    }
    any
}

/// The flat across the part at `x`.
fn wall(b: &Brep, at: &Frame, x: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .filter(|&f| along(b, at, f, |px, _| (px - x).abs() < 1e-6))
        .collect();
    assert_eq!(found.len(), 1, "one wall at {x}");
    found[0]
}

/// `b` with the edge along the part at `(x, 0)` rounded by `r`.
fn footed(b: &Brep, at: &Frame, x: f64, r: f64) -> Brep {
    let edges = b
        .edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { .. }) && {
                let m = at.to_local(e.middle().unwrap());
                (m.x - x).abs() + m.y.abs() + (m.z - 0.5 * LONG).abs() < 1e-6
            }
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut cx = PlainCx::new();
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx.cx(&doc))
        .unwrap()
        .done
        .body
}

fn moved(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    let doc = Document::default();
    offset_faces(b, &asks, Join::Extend, &mut PlainCx::new().cx(&doc))
}

fn size(b: &Brep) -> f64 {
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

fn clean(b: &Brep) -> bool {
    let doc = Document::default();
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    report.class == Class::Solid && report.is_clean()
}

/// The face the body has on a cylinder of radius `r`, where it has one alone.
fn round(b: &Brep, r: f64) -> Option<FaceId> {
    let on = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9);
    let mut found = b
        .faces()
        .filter(|f| on(f.surface()))
        .map(scx_brep::Face::id);
    found.next().filter(|_| found.next().is_none())
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let op = scx_boolean::BooleanOp::Subtract;
    scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let op = scx_boolean::BooleanOp::Union;
    scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn rod(at: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn slab(o: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// `b` with its edges that keep to `pick` rounded by `r`.
fn blended(b: &Brep, pick: impl Fn(Point3) -> bool, r: f64) -> Brep {
    let edges: Vec<_> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .all(|i| pick(curve.point(interval.min() + interval.length() * f64::from(i) / 4.0)))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    blend_with(
        b,
        &[ask],
        &BlendOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .done
    .body
}

/// `made` is a clean body of `want`, with the round on one face, the one it was on, and nothing more
/// said of it.
fn follows(b: &Brep, made: Result<Done<Offset>, OffsetError>, r: f64, want: f64, what: &str) {
    let d = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let got = size(&d.body);
    assert!((got - want).abs() < 1e-4, "{what}: {got} for {want}");
    assert!(clean(&d.body), "{what}");
    assert!(
        d.report.warnings.is_empty(),
        "{what}: {:?}",
        d.report.warnings
    );
    let was = round(b, r).unwrap();
    let is = round(&d.body, r).unwrap_or_else(|| panic!("{what}: no round of {r}"));
    let kept = d.changes.faces.kept(was);
    assert!(
        is == was || kept.contains(&is),
        "{what}: {was:?} is not {is:?}"
    );
}

/// A rib beside a slot, a ledge of 2 between them, its foot rounded wider than that: the rib's
/// side moved out and in, then the slot's. The volumes are the row's, worked out by hand.
#[test]
fn a_round_on_a_slot_s_edge_follows_the_wall() {
    let rows = [
        (3.0, 3.0, 0.5, 29_525.331_3),
        (3.0, 3.0, 1.0, 29_707.493_1),
        (3.0, 3.0, -0.5, 29_152.781_7),
        (3.0, 3.0, -1.0, 28_957.256_7),
        (4.0, 3.0, 0.5, 29_536.862_2),
        (4.0, 3.0, 1.0, 29_713.300_2),
        (4.0, 3.0, -0.5, 29_182.405_1),
        (4.0, 3.0, -1.0, 29_000.420_5),
        (3.0, 5.0, 0.5, 29_472.781_7),
        (3.0, 5.0, 1.0, 29_597.256_7),
        (4.0, 5.0, 0.5, 29_502.405_1),
        (4.0, 5.0, 1.0, 29_640.420_5),
    ];
    for at in &places() {
        for (r, x, by, want) in rows {
            let b = footed(&PART.sharp(at), at, 3.0, r);
            let what = format!("round {r}, the side at {x} by {by}");
            let mut to = PART;
            if x == 3.0 {
                to.rib[1] += by;
            } else {
                to.slot[0] += by;
            }
            assert!((to.rounded(r) - want).abs() < 1e-4, "{what}");
            follows(&b, moved(&b, &[(wall(&b, at, x), by)]), r, want, &what);
        }
    }
}

/// The rib moved back until the ledge is as wide as the ball, and wider: the round lies on it, and
/// the ledge shows again.
#[test]
fn a_round_on_an_edge_comes_to_lie_on_its_ledge() {
    for at in &places() {
        for (by, more) in [(-1.0, 0), (-2.0, 1)] {
            let b = footed(&PART.sharp(at), at, 3.0, 3.0);
            let to = Part {
                rib: [-3.0, 3.0 + by],
                ..PART
            };
            let made = moved(&b, &[(wall(&b, at, 3.0), by)]);
            let faces = made.as_ref().map(|d| d.body.faces().count()).unwrap();
            assert_eq!(faces, b.faces().count() + more);
            follows(&b, made, 3.0, to.rounded(3.0), &format!("{by}"));
        }
    }
}

/// The rib moved out as far as the slot leaves no ledge and no foot: the two walls are one, without a
/// round. Farther, it would stand over the slot, and the round is refused by name.
#[test]
fn a_wall_over_its_ledge_has_no_round() {
    for at in &places() {
        let b = footed(&PART.sharp(at), at, 3.0, 3.0);
        let side = wall(&b, at, 3.0);
        let d = moved(&b, &[(side, 2.0)]).unwrap();
        let want = LONG * (720.0 - 48.0 + 80.0);
        assert!((size(&d.body) - want).abs() < 1e-4);
        assert!(clean(&d.body) && round(&d.body, 3.0).is_none());
        no_round(
            moved(&b, &[(side, 2.5)]),
            round(&b, 3.0).unwrap(),
            BlendWhy::NoEdge,
        );
    }
}

fn no_round(made: Result<Done<Offset>, OffsetError>, on: FaceId, for_: BlendWhy) {
    match made {
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend { face, why, .. })) => {
            assert_eq!((face, why), (on, for_));
        }
        made => panic!("{:?}", made.map(|d| size(&d.body))),
    }
}

/// The rib's side and the slot's moved in one step, picked in either order.
#[test]
fn the_wall_and_the_slot_move_together() {
    for at in &places() {
        let b = footed(&PART.sharp(at), at, 3.0, 4.0);
        let (rib, slot) = (wall(&b, at, 3.0), wall(&b, at, 5.0));
        for (out, on) in [(0.5, 0.25), (1.0, -0.5), (-0.5, 1.0)] {
            let to = Part {
                rib: [-3.0, 3.0 + out],
                slot: [5.0 + on, 13.0],
                ..PART
            };
            for asks in [[(rib, out), (slot, on)], [(slot, on), (rib, out)]] {
                let what = format!("{out} and {on}");
                follows(&b, moved(&b, &asks), 4.0, to.rounded(4.0), &what);
            }
        }
    }
}

/// The ledge under the round is as high as the block on either side of rib and slot, or nothing tells
/// how high it is: then the wall's move is refused by the round's name.
#[test]
fn a_ledge_the_part_does_not_tell_is_refused() {
    for (tops, told) in [
        ([0.0, -1.0], true),
        ([-1.0, 0.0], true),
        ([-1.0, -1.0], false),
        ([-1.0, 0.5], false),
    ] {
        let part = Part { tops, ..PART };
        for at in &places() {
            let b = footed(&part.sharp(at), at, 3.0, 3.0);
            for by in [-0.5, 0.5] {
                let made = moved(&b, &[(wall(&b, at, 3.0), by)]);
                if told {
                    let to = Part {
                        rib: [-3.0, 3.0 + by],
                        ..part
                    };
                    follows(&b, made, 3.0, to.rounded(3.0), &format!("{tops:?} by {by}"));
                } else {
                    no_round(made, round(&b, 3.0).unwrap(), BlendWhy::Unread);
                }
            }
        }
    }
}

/// A round boss with a ring slot round it, its ledge narrower than the round: no plane is laid in place
/// of a round that closes on itself yet, so the boss's side is refused by the round's name, not moved
/// without it.
#[test]
fn a_boss_s_round_on_a_ring_ledge_is_not_left_behind() {
    let (flat, at) = (
        |v: f64, at: f64| (v - at).abs() < 1e-6,
        |p: Point3| fmath::hypot(p.x, p.y - 20.0),
    );
    let sharp = cut(
        &joined(
            &slab([-30.0, 0.0, -12.0], [60.0, 40.0, 12.0]),
            &rod([0.0, 20.0, -1.0], 5.0, 11.0),
        ),
        &cut(
            &rod([0.0, 20.0, -6.0], 13.0, 7.0),
            &rod([0.0, 20.0, -7.0], 7.0, 9.0),
        ),
    );
    let b = blended(&sharp, |p| flat(at(p), 5.0) && flat(p.z, 0.0), 3.0);
    let one = |on: &dyn Fn(&Surface) -> bool| {
        let mut f = b
            .faces()
            .filter(|f| on(f.surface()))
            .map(scx_brep::Face::id);
        let first = f.next().unwrap();
        assert!(f.next().is_none());
        first
    };
    let side = one(&|s| matches!(s, Surface::Cylinder(c) if flat(c.radius().mm(), 5.0)));
    let foot = one(&|s| matches!(s, Surface::Torus(_)));
    for by in [-0.5, 0.5, 1.0] {
        no_round(moved(&b, &[(side, by)]), foot, BlendWhy::Unread);
    }
}

/// The same rib of solids joined and cut: its floor's plane runs the other way from the round's face,
/// and the first corner read stands square to it.
#[test]
fn a_joined_rib_s_round_follows_it() {
    let sharp = |out: f64| {
        let b = joined(
            &slab([-30.0, 0.0, -12.0], [60.0, 40.0, 12.0]),
            &slab([-3.0, 0.0, 0.0], [6.0 + out, 40.0, 10.0]),
        );
        cut(&b, &slab([5.0, -1.0, -6.0], [8.0, 42.0, 7.0]))
    };
    let flat = |v: f64, at: f64| (v - at).abs() < 1e-6;
    let b = blended(&sharp(0.0), |p| flat(p.x, 3.0) && flat(p.z, 0.0), 3.0);
    let side: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.uses()
                .all(|u| u.edge().middle().is_some_and(|p| flat(p.x, 3.0)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(side.len(), 1);
    for (by, want) in [(0.5, 29_525.331_3), (-1.0, 28_957.256_7)] {
        follows(&b, moved(&b, &[(side[0], by)]), 3.0, want, &format!("{by}"));
    }
}

/// On a short grant the move is told as out of work or made right, and a stop as one: never a wall
/// moved with its round left behind, and never a round refused for want of work.
#[test]
fn a_short_grant_or_a_stop_leaves_no_round_behind() {
    use scx_num::error::ErrorKind;
    let at = places()[0];
    let b = footed(&PART.sharp(&at), &at, 3.0, 4.0);
    let (side, doc) = (wall(&b, &at, 3.0), Document::default());
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&b, &[(side, mm(-0.5))], Join::Extend, &mut own.cx(&doc));
        (made, own.charged())
    };
    let want = Part {
        rib: [-3.0, 2.5],
        ..PART
    }
    .rounded(4.0);
    let (free, whole) = run(1 << 40);
    assert!((size(&free.unwrap().body) - want).abs() < 1e-6 * want);
    for i in 0..60 {
        let grant = if i < 30 { i } else { whole * (i - 29) / 31 };
        let (made, spent) = run(grant);
        assert_eq!(made.is_ok(), grant >= whole, "{grant} of {whole}");
        // what is read of the round is paid to the last unit; a later step may end before it spends
        // a block that is more than is left
        let least = if i < 30 { grant } else { 30 };
        assert!(
            (least..=whole).contains(&spent),
            "{grant}: {spent} of {whole}"
        );
        match made {
            Ok(done) => {
                let got = size(&done.body);
                assert!(
                    (got - want).abs() < 1e-6 * want,
                    "{grant}: {got} for {want}"
                );
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {whole}: {e:?}"),
        }
    }
    let stop = Stop::new();
    stop.set();
    let mut own = PlainCx::new();
    let asks = [(side, mm(-0.5))];
    let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx_stopping(&doc, &stop));
    assert_eq!(made.unwrap_err().kind(), ErrorKind::Cancelled);
}

/// What the look for a resting round costs is in the work said, and what it leaves is all the move
/// has, whether there is none (a lid of many sides), a hollow that is no round (a groove across the
/// face), a round between two faces, or one that rests on its edge.
#[test]
fn the_look_for_a_round_is_paid_for_once() {
    use scx_num::error::ErrorKind;
    let at = places()[0];
    let doc = Document::default();
    let made = |ring: Vec<Segment>| {
        let region = Region::new(ring, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(LONG));
        extrude(&region, &at, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let p = Point2::new;
    let turned = |i: u32| {
        let (y, x) = fmath::sin_cos(2.0 * PI * f64::from(i % 90) / 90.0);
        p(50.0 * x, 50.0 * y)
    };
    let many = made(
        (0..90)
            .map(|i| Segment::line(turned(i), turned(i + 1)))
            .collect(),
    );
    let lid = many.faces().find(|f| f.uses().count() == 90).unwrap().id();
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
    let grooved = made(vec![
        line([-20.0, -10.0], [20.0, -10.0]),
        line([20.0, -10.0], [20.0, 0.0]),
        line([20.0, 0.0], [3.0, 0.0]),
        Segment::arc(
            p(0.0, 0.0),
            p(3.0, 0.0),
            p(-3.0, 0.0),
            scx_planar::Sense::Reversed,
        ),
        line([-3.0, 0.0], [-20.0, 0.0]),
        line([-20.0, 0.0], [-20.0, -10.0]),
    ]);
    let beside = wall_at(&grooved, |q| q.y.abs() < 1e-9 && q.x > 2.0);
    let wide = Part {
        slot: [9.0, 13.0],
        ..PART
    };
    let carried = footed(&wide.sharp(&at), &at, 3.0, 3.0);
    let resting = footed(&PART.sharp(&at), &at, 3.0, 3.0);
    let rows = [
        ("many sides", &many, lid, 0.5, None),
        ("a groove", &grooved, beside, -0.5, None),
        (
            "a round",
            &carried,
            wall(&carried, &at, 3.0),
            0.5,
            Some(Part {
                rib: [-3.0, 3.5],
                ..wide
            }),
        ),
        (
            "a round on an edge",
            &resting,
            wall(&resting, &at, 3.0),
            0.5,
            Some(Part {
                rib: [-3.0, 3.5],
                ..PART
            }),
        ),
    ];
    for (what, b, face, by, to) in rows {
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_faces(b, &[(face, mm(by))], Join::Extend, &mut own.cx(&doc));
            (made, own.charged())
        };
        let (free, whole) = run(1 << 40);
        let free = free.unwrap();
        if let Some(to) = to {
            assert!((size(&free.body) - to.rounded(3.0)).abs() < 1e-4, "{what}");
        }
        let uses = b.face(face).unwrap().uses().count() as u64;
        assert!(whole > uses, "{what}: {whole}");
        assert_eq!(free.report.work, whole, "{what}");
        for grant in (0..=uses + 8).chain([whole / 2, whole - 1]) {
            let (made, spent) = run(grant);
            let kind = made.map(|_| ()).map_err(|e| e.kind());
            assert_eq!(
                kind,
                Err(ErrorKind::Exhausted),
                "{what}: {grant} of {whole}"
            );
            // the looks overrun by a unit at most, and nothing spends more than the whole move does
            let most = if grant <= uses { grant + 1 } else { whole };
            assert!(spent <= most, "{what}: {grant}: {spent} of {whole}");
        }
        // and what it says it takes is enough, but for the round made again on an edge: `blend_step`
        // says 303 units for that and builds from a grant of 1929 on (row PF11395)
        let enough = if what == "a round on an edge" {
            whole + 1929
        } else {
            whole
        };
        let (made, spent) = run(enough);
        let made = made.unwrap_or_else(|e| panic!("{what}: {enough}: {e:?}"));
        assert_eq!((made.report.work, spent), (whole, whole), "{what}");
    }
}

/// The one flat face with the middles of all its edges that run along the part, and no others, `on`.
fn wall_at(b: &Brep, on: impl Fn(Point3) -> bool) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| u.edge().middle().is_some_and(&on))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// The slot's wall under the edge in two pieces, one of them sloped under the ledge: both turned about
/// the edge leave the round where it is, and one that goes off its edge does not take it along.
#[test]
fn two_faces_past_the_edge_are_each_asked_of_their_own_piece() {
    use scx_local::Motion;
    let at = places()[0];
    let doc = Document::default();
    let half = |z: [f64; 2]| {
        let p = Point2::new;
        let ring = [p(5.0, 0.0), p(4.0, -6.0), p(6.0, -6.0)];
        let sides = (0..3).map(|i| Segment::line(ring[i], ring[(i + 1) % 3]));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(z[0]), mm(z[1]));
        extrude(&region, &at, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let b = cut(
        &footed(&PART.sharp(&at), &at, 3.0, 3.0),
        &half([20.0, 41.0]),
    );
    let off = |f: &scx_brep::Face<'_>, z: f64| {
        let m = f.uses().map(|u| at.to_local(u.edge().middle().unwrap()));
        let m: Vec<_> = m.collect();
        matches!(f.surface(), Surface::Plane(_))
            && m.iter().all(|m| (3.9..5.1).contains(&m.x) && m.y < 1e-6)
            && m.iter().any(|m| m.y.abs() < 1e-6 && (m.z - z).abs() < 1e-6)
            && m.iter().any(|m| (m.y + 6.0).abs() < 1e-6)
    };
    let one = |z: f64| {
        let found: Vec<_> = b
            .faces()
            .filter(|f| off(f, z))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(found.len(), 1, "{z}");
        found[0]
    };
    let picks = [one(10.0), one(30.0)];
    let was = size(&b);
    let edge = Motion::Rotate {
        point: at.to_world(Point3::new(5.0, 0.0, 0.0)),
        axis: at.z(),
        angle: 0.02,
    };
    let run =
        |by: Motion| scx_offset::direct::move_faces(&b, &picks, by, &mut PlainCx::new().cx(&doc));
    let turned = run(edge).unwrap();
    // the edge at x = 5 stays, and the foot of each wall at -6 goes out: 1 in from it, or under it
    let foot = |x: f64| 6.0 * fmath::tan(fmath::atan2(x, 6.0) + 0.02);
    let more = 0.5 * 6.0 * 20.0 * (foot(0.0) + foot(-1.0) + 1.0);
    let got = size(&turned.body) - was;
    assert!((got - more).abs() < 1e-6, "{got} for {more}");
    assert!(clean(&turned.body));
    assert_eq!(round(&turned.body, 3.0), round(&b, 3.0));
    let away = Motion::Translate(Vec3::new(0.1, 0.0, 0.0));
    match run(away) {
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend { face, why, .. })) => {
            assert_eq!((Some(face), why), (round(&b, 3.0), BlendWhy::Unread));
        }
        made => panic!("{:?}", made.map(|d| size(&d.body))),
    }
}
