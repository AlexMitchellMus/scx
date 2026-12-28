// Written for solidcorex. Apache-2.0.
//! Bodies sunk into one another by about the resolution (row PF6252): under it a touch, two solids;
//! from it on, or where the rounding of the depth leaves it open, a true crossing, one solid less
//! the lens once. The rule two parallel cylinders are read by (row PF6232), for a cylinder and a
//! cone lying along a plane, a cylinder in a ring torus, and a bore that breaks through a wall.
//! Every figure is the closed form's, at home and in a copy turned and moved far off.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{
    BooleanDefect, BooleanError, BooleanOp, BooleanUnsupported, Faces, Membership, Rule, boolean,
    combine,
};
use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The resolution.
const ZONE: f64 = 1e-5;
/// The depths asked, in resolutions, and the solids their union has. The third is a recorded
/// depth, the resolution less 3.8e-16: less than its own rounding, so not proved under it.
const DEPTHS: [(f64, usize); 5] = [
    (0.5, 2),
    (0.99, 2),
    (0.999_999_999_962, 1),
    (1.0, 1),
    (1.1, 1),
];
const BLOCK: [f64; 2] = [16_000.0, 4_800.0];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// At home, or turned by 0.7 about (1, 2, 3) and moved a metre off.
#[derive(Clone, Copy, Debug)]
enum Place {
    Home,
    Away,
}

impl Place {
    fn frame(self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let u = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
        let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
        let turn = |[x, y, z]: [f64; 3]| {
            let v = Vec3::new(x, y, z);
            match self {
                Self::Home => v,
                Self::Away => v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c)),
            }
        };
        let to = match self {
            Self::Home => Vec3::new(0.0, 0.0, 0.0),
            Self::Away => Vec3::new(1000.0, -777.0, 333.0),
        };
        let p = turn(o) + to;
        Frame::new(Point3::new(p.x, p.y, p.z), turn(z), turn(x)).unwrap()
    }

    /// The block 40 x 40 x 10, its top at height 0.
    fn block(self, doc: Document) -> Brep {
        let f = self.frame([-20.0, -20.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        made::block(&f, [40.0, 40.0, 10.0].map(mm), &doc)
            .unwrap()
            .body
    }
}

/// The segment a line `d` deep cuts from a circle of radius `r`: its area, its half chord and its
/// arc. The area's `phi - sin phi` is taken as its series, which loses nothing for a thin segment.
fn segment(r: f64, d: f64) -> [f64; 3] {
    let h = (d * (2.0 * r - d)).sqrt();
    let phi = 2.0 * fmath::atan2(h, r - d);
    let p2 = phi * phi;
    let lens = phi * p2 / 6.0 * (1.0 - p2 / 20.0 * (1.0 - p2 / 42.0));
    [0.5 * r * r * lens, h, r * phi]
}

/// The integral of `f` over `[a, b]` by Simpson's rule.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// `[volume, area]` to `1e-12` of each.
fn measure(b: &Brep) -> [f64; 2] {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut scratch = Scratch::new();
    [
        scx_mass::volume(b, acc, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value,
        scx_mass::area(b, acc, &mut scratch, &mut budget, &stop)
            .unwrap()
            .value,
    ]
}

/// Holds `op` of `a` and `b` to `solids`, a Full check with nothing found and nothing undecided, and
/// `want`'s volume and area, the volume to a tenth of the `lens` in question and the area to 2e-6
/// (end segments thinner than the resolution may stay).
fn hold(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    solids: usize,
    want: [f64; 2],
    lens: f64,
    doc: Document,
    what: &str,
) -> Brep {
    let body = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    let n = body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(n, solids, "{what}");
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.is_clean() && found.undecided.is_empty(),
        "{what}: {found:?}"
    );
    let got = measure(&body);
    assert!(
        (got[0] - want[0]).abs() <= 0.1 * lens && (got[1] - want[1]).abs() <= 2e-6,
        "{what}: {got:?}, want {want:?}, lens {lens:e}"
    );
    body
}

/// The union of `a` and `b`, in both orders, at a depth whose union has `solids`: `apart` is the two
/// bodies' summed volume and area, `shared` the lens's volume and the area of both walls inside it.
fn hold_union(
    [a, b]: [&Brep; 2],
    solids: usize,
    apart: [f64; 2],
    shared: [f64; 2],
    doc: Document,
    what: &str,
) {
    let want = if solids == 1 {
        [apart[0] - shared[0], apart[1] - shared[1]]
    } else {
        apart
    };
    for (pair, order) in [([a, b], "a b"), ([b, a], "b a")] {
        let what = format!("{what}, {order}");
        hold(pair, BooleanOp::Union, solids, want, shared[0], doc, &what);
    }
}

/// A rod of radius 9, 30 long, lying on the block's top: level, and leaning so that it is as deep as
/// asked at one end and 2e-6 less at the other. Read as a touch at the resolution, the level one was two
/// solids that cross, 1.61 too much area (`rod-sunk-just-under-the-zone-two-lumps` in docs/12). From
/// the resolution on either cut from the other loses the lens too.
#[test]
fn a_rod_sunk_into_a_block_joins_it_from_the_resolution_on() {
    let doc = Document::default();
    let (r, l) = (9.0, 30.0);
    for place in [Place::Home, Place::Away] {
        for (zones, solids) in DEPTHS {
            for fall in [0.0, 2e-6] {
                let (d, lean) = (zones * ZONE, fall / l);
                let at = |x: f64| segment(r, d - lean * x);
                let f = place.frame([-15.0, 0.0, r - d], [1.0, 0.0, lean], [-lean, 0.0, 1.0]);
                let rod = made::cylinder(&f, mm(r), mm(l), &doc).unwrap().body;
                let ends = at(0.0)[0] + at(l)[0];
                let shared = [
                    integral(0.0, l, |x| at(x)[0]),
                    integral(0.0, l, |x| 2.0 * at(x)[1] + at(x)[2]) + ends,
                ];
                let apart = [BLOCK[0] + PI * r * r * l, BLOCK[1] + 2.0 * PI * r * (l + r)];
                let what = format!("rod {zones} zones, falling {fall}, {place:?}");
                let block = place.block(doc);
                hold_union([&block, &rod], solids, apart, shared, doc, &what);
                if zones < 1.0 {
                    continue;
                }
                // Cut from each other, either leaves the lens out of itself: nothing is kept back for
                // the result to record as removed.
                let flat = integral(0.0, l, |x| 2.0 * at(x)[1]);
                let round = integral(0.0, l, |x| at(x)[2]);
                let cut = [
                    [BLOCK[0] - shared[0], BLOCK[1] - flat + round + ends],
                    [
                        PI * r * r * l - shared[0],
                        2.0 * PI * r * (l + r) + flat - round - ends,
                    ],
                ];
                for ([a, b], want) in [[&block, &rod], [&rod, &block]].into_iter().zip(cut) {
                    let op = BooleanOp::Subtract;
                    let body = hold([a, b], op, 1, want, shared[0], doc, &what);
                    assert!(body.removed().is_empty(), "{what}");
                }
            }
        }
    }
}

/// The level rod a few 1e-14 deeper than the resolution, no more than the rounding of copies the
/// block's top is held to besides: its end arc is as far off that top as the two may stand apart, and no
/// search tells which side of that it is on. The arc's distance is recorded, not refused.
#[test]
fn a_rod_as_deep_as_the_resolution_and_its_rounding_joins_the_block() {
    let doc = Document::default();
    let (r, l) = (9.0, 30.0);
    let block = Place::Home.block(doc);
    for past in [2e-14, 3.5e-14, 5e-14] {
        let d = ZONE + past;
        let f = Place::Home.frame([-15.0, 0.0, r - d], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let rod = made::cylinder(&f, mm(r), mm(l), &doc).unwrap().body;
        let [area, half, arc] = segment(r, d);
        let shared = [area * l, (2.0 * half + arc) * l + 2.0 * area];
        let apart = [BLOCK[0] + PI * r * r * l, BLOCK[1] + 2.0 * PI * r * (l + r)];
        let what = format!("rod the resolution and {past:e} deep");
        hold_union([&block, &rod], 1, apart, shared, doc, &what);
        let want = [
            BLOCK[0] - shared[0],
            BLOCK[1] + (arc - 2.0 * half) * l + 2.0 * area,
        ];
        let op = BooleanOp::Subtract;
        let body = hold([&block, &rod], op, 1, want, shared[0], doc, &what);
        assert!(body.removed().is_empty(), "{what}");
        // The end arcs hang below the top by the depth as built. What is recorded for them bounds that,
        // by no more than the search's width there: 4e-12 of one and the largest coordinate.
        let gap = r - f.origin().z;
        let recorded: Vec<f64> = body
            .edges()
            .filter_map(|e| e.accuracy().map(|a| a.acc.length().mm()))
            .collect();
        assert!(!recorded.is_empty(), "{what}");
        for bound in recorded {
            let past = bound - gap;
            assert!(
                (0.0..=4e-12 * (1.0 + 20.0)).contains(&past),
                "{what}: {past:e} past the gap"
            );
        }
    }
}

/// A round bar of radius 7 and the depth, standing in a ring torus (10, 3) on its axis: their
/// meridians are a line and a circle. Unturned and at the resolution itself the pair is refused by
/// name (`Unsupported(Nurbs)`, before this rule as after it): only the turned copy is asked for its
/// body there. The ring's cut, a circle of the tube that dips into the bar as deep as the walls do, is
/// turned a quarter away from the bar's, on it, and 1e-3 beside it: no answer hangs on it.
#[test]
fn a_bar_driven_into_a_ring_joins_it_from_the_resolution_on() {
    let doc = Document::default();
    let (big, small, h) = (10.0, 3.0, 10.0);
    for (place, cut) in [Place::Home, Place::Away]
        .into_iter()
        .flat_map(|p| [0.5 * PI, 0.0, 1e-3].map(|cut| (p, cut)))
    {
        for (zones, solids) in DEPTHS {
            let d = zones * ZONE;
            let r = big - small + d;
            let bar = place.frame([0.0, 0.0, -0.5 * h], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
            let bar = made::cylinder(&bar, mm(r), mm(h), &doc).unwrap().body;
            let ring = place.frame(
                [0.0; 3],
                [0.0, 0.0, 1.0],
                [fmath::sin(cut), fmath::cos(cut), 0.0],
            );
            let ring = made::torus(&ring, mm(big), mm(small), &doc).unwrap().body;
            // The segment of the tube's section inside the bar, turned about the axis (Pappus): its
            // centroid stands `(2 half)^3 / (12 area)` from the tube's centre.
            let [area, half, arc] = segment(small, d);
            let turned = 2.0 * PI * (big * area - 2.0 * half * half * half / 3.0);
            let phi = arc / small;
            let shared = [
                turned,
                4.0 * PI * r * half
                    + 2.0 * PI * small * (big * phi - 2.0 * small * fmath::sin(0.5 * phi)),
            ];
            let apart = [
                PI * r * r * h + 2.0 * PI * PI * big * small * small,
                2.0 * PI * r * (r + h) + 4.0 * PI * PI * big * small,
            ];
            let what = format!("bar {zones} zones, {place:?}, the ring cut {cut} from the bar's");
            if matches!(place, Place::Home) && (zones - 1.0_f64).abs() < 1e-9 {
                for (x, y) in [(&ring, &bar), (&bar, &ring)] {
                    let told = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc));
                    assert!(
                        matches!(
                            told,
                            Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs { .. }))
                        ),
                        "{what}: {told:?}"
                    );
                }
                continue;
            }
            hold_union([&ring, &bar], solids, apart, shared, doc, &what);
        }
    }
}

/// A round rod of radius 4 standing beside a ring torus (10, 3), sunk into its outside. The lens is
/// a small oval about one point: the walls part there with radii 3 up the tube and `1 / (1/13 + 1/4)`
/// round it, so either wall inside the other is `2 pi d sqrt` of their product. The ring's cut runs
/// through the middle of it, 1e-3 beside, or a quarter away, and no answer hangs on it.
#[test]
fn a_rod_beside_a_ring_joins_it_wherever_the_ring_is_cut() {
    let doc = Document::default();
    let (big, small, r, h) = (10.0, 3.0, 4.0, 10.0);
    let round = 1.0 / (1.0 / (big + small) + 1.0 / r);
    let apart = 2.0 * PI * r * (r + h) + 4.0 * PI * PI * big * small;
    for place in [Place::Home, Place::Away] {
        for zones in [1.0, 1.1] {
            for cut in [0.0, 1e-3, 0.5 * PI] {
                let d = zones * ZONE;
                let up = [0.0, 0.0, 1.0];
                let x = [fmath::cos(cut), fmath::sin(cut), 0.0];
                let ring = place.frame([0.0; 3], up, x);
                let ring = made::torus(&ring, mm(big), mm(small), &doc).unwrap().body;
                let foot = [big + small + r - d, 0.0, -0.5 * h];
                let rod = place.frame(foot, up, [0.0, 1.0, 0.0]);
                let rod = made::cylinder(&rod, mm(r), mm(h), &doc).unwrap().body;
                let want = apart - 4.0 * PI * d * (small * round).sqrt();
                for (a, b, order) in [(&ring, &rod, "ring first"), (&rod, &ring, "rod first")] {
                    let what = format!("{zones} zones, {place:?}, cut {cut} off, {order}");
                    let body = boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .body;
                    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
                    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full);
                    // At the resolution the check may leave the pair undecided, a quarter away and far off.
                    assert!(found.as_ref().unwrap().list.is_empty(), "{what}: {found:?}");
                    let [_, area] = measure(&body);
                    assert!((area - want).abs() <= 1e-8, "{what}: {area}, want {want}");
                }
            }
        }
    }
}

/// A cone frustum of radii 4 and 6, 20 high, lying on the block's top along a generator: it leans off
/// the plane's depth nowhere, and its section is two arms of one parabola.
#[test]
fn a_cone_sunk_into_a_block_joins_it_from_the_resolution_on() {
    let doc = Document::default();
    let (r0, k, h) = (4.0, 0.1, 20.0);
    let cos = 1.0 / fmath::hypot(1.0, k);
    let (r1, slant) = (r0 + k * h, h / cos);
    for place in [Place::Home, Place::Away] {
        for (zones, solids) in DEPTHS {
            let d = zones * ZONE;
            let at = |v: f64| segment(r0 + k * v, d / cos);
            let f = place.frame(
                [-10.0, 0.0, r0 * cos - d],
                [cos, 0.0, k * cos],
                [-k * cos, 0.0, cos],
            );
            let cone = made::cone(&f, [mm(r0), mm(r1)], mm(h), &doc).unwrap().body;
            let shared = [
                integral(0.0, h, |v| at(v)[0]),
                integral(0.0, h, |v| 2.0 * at(v)[1] + at(v)[2]) / cos + at(0.0)[0] + at(h)[0],
            ];
            let apart = [
                BLOCK[0] + PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
                BLOCK[1] + PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1),
            ];
            let what = format!("cone {zones} zones, {place:?}");
            hold_union(
                [&place.block(doc), &cone],
                solids,
                apart,
                shared,
                doc,
                &what,
            );
        }
    }
}

/// A bore of radius 4 along the block, breaking through its top by as much as the resolution, opens
/// it in its own two lines, not in the wider mouth a wall under the resolution is opened by (0.44 more of
/// the top gone).
#[test]
fn a_bore_through_a_wall_by_the_resolution_opens_it_at_its_own_width() {
    let doc = Document::default();
    let (r, l) = (4.0, 40.0);
    for place in [Place::Home, Place::Away] {
        for zones in [0.999_999_999_962, 1.0, 1.1] {
            let d = zones * ZONE;
            let f = place.frame([-20.0, 0.0, d - r], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
            let rod = made::cylinder(&f, mm(r), mm(l), &doc).unwrap().body;
            let [area, half, arc] = segment(r, d);
            let gone = PI * r * r - area;
            let want = [
                BLOCK[0] - gone * l,
                BLOCK[1] - 2.0 * gone - 2.0 * half * l + (2.0 * PI * r - arc) * l,
            ];
            let what = format!("bore {zones} zones, {place:?}");
            let pair = [&place.block(doc), &rod];
            hold(pair, BooleanOp::Subtract, 1, want, area * l, doc, &what);
        }
    }
}

/// A boss of radius 2.4 on the block's top, over its side by the resolution, stood into the top by
/// less and by more than the two tolerances of height up to which the side and the boss's wall are
/// read as touching whatever the depth. One solid either side of that, in both orders; and the boss
/// less the block leaves its overhang out, named.
#[test]
fn a_boss_over_the_side_by_the_resolution_joins_the_block_however_little_height_they_share() {
    let doc = Document::default();
    let (r, h) = (2.4, 4.8);
    let [area, half, arc] = segment(r, ZONE);
    for place in [Place::Home, Place::Away] {
        for shared in [0.0, 1.9, 2.1, 3.0] {
            let sunk = shared * ZONE;
            let f = place.frame(
                [20.0 - r + ZONE, 0.0, -sunk],
                [0.0, 0.0, 1.0],
                [0.0, 1.0, 0.0],
            );
            let boss = made::cylinder(&f, mm(r), mm(h), &doc).unwrap().body;
            let inside = PI * r * r - area;
            let want = [
                BLOCK[0] + PI * r * r * h - inside * sunk,
                BLOCK[1] + 2.0 * PI * r * h - (2.0 * PI * r - arc) * sunk - 2.0 * half * sunk
                    + 2.0 * area,
            ];
            let block = place.block(doc);
            for (pair, order) in [([&block, &boss], "a b"), ([&boss, &block], "b a")] {
                let what = format!("boss sharing {shared} zones, {place:?}, {order}");
                hold(pair, BooleanOp::Union, 1, want, 1e-5, doc, &what);
            }
            // The boss less the block: what hangs over the side is a wall as thin as the resolution, left
            // out and recorded.
            if shared > 2.0 {
                let top = [
                    PI * r * r * h - inside * sunk,
                    2.0 * PI * r * (h - sunk + r),
                ];
                let what = format!("boss sharing {shared} zones less the block, {place:?}");
                let op = BooleanOp::Subtract;
                let body = hold([&boss, &block], op, 1, top, 1e-5, doc, &what);
                assert!(!body.removed().is_empty(), "{what}");
            }
        }
    }
}

/// That boss, flush on the top, at the one stored place 7e-14 past the resolution where its depth is the
/// edges' reach to the last digit, and the places next to it (row PF10330, open). There both orders are
/// refused by name, each in its own way. The block given first is `Defect(Trace)`: its union, its
/// difference and what the two share, which is nothing. The boss given first is `Unsupported(Pcurve)`
/// at the block's side: an edge stands off it by its ends' reach, to the last digits, and an edge is
/// given that beside a merged end alone (PF10078). No body is wrong. A step to either side the union is
/// right in both orders.
#[test]
fn a_boss_at_the_very_reach_past_the_side_is_refused_and_a_step_beside_it_joins() {
    let doc = Document::default();
    let (r, h) = (2.4, 4.8);
    let [area, _, _] = segment(r, ZONE);
    let want = [
        BLOCK[0] + PI * r * r * h,
        BLOCK[1] + 2.0 * PI * r * h + 2.0 * area,
    ];
    let block = Place::Home.block(doc);
    let at: f64 = 20.0 - r + 1.000_000_007e-5;
    let beside = [at.to_bits() - 1, at.to_bits() + 1].map(f64::from_bits);
    let boss = |x: f64| {
        let f = Place::Home.frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        made::cylinder(&f, mm(r), mm(h), &doc).unwrap().body
    };
    for x in beside {
        let b = boss(x);
        for pair in [[&block, &b], [&b, &block]] {
            let what = format!("boss at {x:.17}");
            hold(pair, BooleanOp::Union, 1, want, 1e-5, doc, &what);
        }
    }
    let b = boss(at);
    let got = boolean(&b, &block, BooleanOp::Union, &mut PlainCx::new().cx(&doc));
    assert!(
        matches!(
            &got,
            Err(BooleanError::Unsupported(BooleanUnsupported::Pcurve { .. }))
        ),
        "boss first: {:?}",
        got.map(|d| d.body.faces().count())
    );
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let got = boolean(&block, &b, op, &mut PlainCx::new().cx(&doc));
        assert!(
            matches!(&got, Err(BooleanError::Defect(BooleanDefect::Trace { .. }))),
            "{op:?}: {:?}",
            got.map(|d| d.body.faces().count())
        );
    }
}

/// A rod 513 long and all but level over a block 1/16 wide, the resolution and 1e-13 deep in its top at
/// one side and 2e-6 less at the other: its axis climbs by 1/32768, so 512 back along it is under the
/// block's top though it runs above it wherever the two meet. What the rod shares with the block is a
/// film, left out and recorded; the rod less the block loses the lens and records nothing. Neither
/// hangs on the end the rod is made from, nor on which body is given first. Asked at the cylinder's
/// origin, the side of the top was the wrong one from the far end, and the two answers changed places.
#[test]
fn a_rod_made_from_far_off_shares_a_film_and_loses_a_lens_as_one_made_from_near() {
    let doc = Document::default();
    let (r, l, m, wide) = (0.01, 513.0, 1.0 / 32_768.0, 0.0625);
    let long = fmath::hypot(1.0, m);
    let below = ZONE + 1e-13;
    let block = Place::Home.frame([0.0, -0.1, -0.05], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let block = made::block(&block, [wide, 0.2, 0.05].map(mm), &doc)
        .unwrap()
        .body;
    // Cut upright at `x` the rod is an ellipse, `long` times as high as it is wide.
    let lens = long * integral(0.0, wide, |x| segment(r, (below - m * x) / long)[0]);
    let whole = PI * r * r * l;
    for (from, along) in [(-512.0, 1.0), (1.0, -1.0)] {
        let o = [from / long, 0.0, r * long - below + from * m / long];
        let z = [along / long, 0.0, along * m / long];
        let f = Place::Home.frame(o, z, [0.0, 1.0, 0.0]);
        let rod = made::cylinder(&f, mm(r), mm(l), &doc).unwrap().body;
        for rod_first in [true, false] {
            let pair = if rod_first {
                [&rod, &block]
            } else {
                [&block, &rod]
            };
            let ask = |solid: &dyn Fn(Membership) -> bool, what: &str| {
                let rule = Rule {
                    solid,
                    faces: Faces::Boundary,
                };
                let what = format!("{what}, from {from}, rod first {rod_first}");
                let body = combine(pair[0], pair[1], &rule, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full);
                let found = found.unwrap();
                assert!(
                    found.is_clean() && found.undecided.is_empty(),
                    "{what}: {found:?}"
                );
                (body, what)
            };
            let (body, what) = ask(&|c| c == Membership::BOTH, "shared");
            assert_eq!(body.faces().count(), 0, "{what}");
            let [film] = body.removed() else {
                panic!("{what}: {:?}", body.removed())
            };
            assert!(
                film.owed.is_none() && film.bound >= lens && film.bound <= 3.0 * lens,
                "{what}: {film:?}, lens {lens:e}"
            );
            let mine = if rod_first {
                Membership::A
            } else {
                Membership::B
            };
            let (body, what) = ask(&|c| c == mine, "rod less block");
            assert!(body.removed().is_empty(), "{what}: {:?}", body.removed());
            assert_eq!(body.faces().count(), 4, "{what}");
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            let got = measure(&body)[0];
            assert!(
                (got - (whole - lens)).abs() <= 0.1 * lens,
                "{what}: {got:?}, whole {whole}, lens {lens:e}"
            );
        }
    }
}

/// Two rods side by side, the longer leaning away by 5e-7, so that the lens they share is as deep as
/// asked at the foot of the shorter and 3e-6 less at its top (row PF9413). Near the contact the
/// walls part by `y^2 (1 / r + 1 / s) / 2`, so at a depth `d` the lens is `2 h` wide,
/// `h^2 = 2 d r s / (r + s)`, and `4 h d / 3` in section. In both orders alike, and on nets: read off
/// the long rod's axis the pair was parallel and the lens as deep all along, 0.02 of area out, or
/// was refused. The end of the lens less deep than the resolution is closed and recorded, so the
/// area tells, not the volume; to 1e-5, what the traced edges leave of 0.2.
#[test]
fn two_leaning_rods_share_a_narrowing_lens_from_the_resolution_on() {
    let doc = Document::default();
    let (lean, tall, r) = (5e-7, 6.0, 12.5_f64);
    let cases = [Place::Home, Place::Away]
        .into_iter()
        .flat_map(|p| [12.5, 5.0].map(|s| (p, s)))
        .flat_map(|(p, s)| [1.0, 1.0001, 1.1].map(|z| (p, s, z)));
    for (place, s, zones) in cases {
        let k = (2.0 * r * s / (r + s)).sqrt();
        let [d0, d1] = [zones * ZONE, zones * ZONE - lean * tall];
        let (up, side, foot) = ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0], -17.0);
        let short = place.frame([0.0, 0.0, 0.0], up, side);
        let long = place.frame(
            [r + s - d0 + lean * foot, 0.0, foot],
            [lean, 0.0, 1.0],
            side,
        );
        let a = made::cylinder(&short, mm(r), mm(tall), &doc).unwrap().body;
        let b = made::cylinder(&long, mm(s), mm(40.0), &doc).unwrap().body;
        let whole = |r: f64, h: f64| 2.0 * PI * r * (r + h);
        let p = |d: f64| d * d.sqrt();
        let walls = 8.0 / 3.0 * k * (p(d0) - p(d1)) / lean;
        let ends = 4.0 / 3.0 * k * (p(d0) + p(d1));
        let want = whole(r, tall) + whole(s, 40.0) - walls - ends;
        let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for (form, a, b) in [("plain", a.clone(), b.clone()), ("nets", net(&a), net(&b))] {
            for (x, y, order) in [(&a, &b, "a b"), (&b, &a, "b a")] {
                let what =
                    format!("radii {r}, {s}, {zones} resolutions, {place:?}, {form}, {order}");
                let body = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
                let found =
                    scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                assert!(found.is_clean(), "{what}: {found:?}");
                let [_, area] = measure(&body);
                assert!((area - want).abs() <= 1e-5, "{what}: {area}, want {want}");
            }
        }
    }
}

/// A rod leaning in a disc, out of its wall by the resolution at one end of the heights they share and
/// 3e-6 less at the other (row PF9413): bored out, the hole is open along a strip narrowing with the
/// height. The walls part by `y^2 (1 / s - 1 / r) / 2`, so the strip is `2 h` wide,
/// `h^2 = 2 d r s / (r - s)`, and it is gone from the disc's wall and from the bore's. The rod's section
/// stands outside the disc's rim there, and is no edge of its cap. The disc is the shorter or the
/// longer, and the strip is widest at the foot or at the top: read as parallel, the long disc given
/// first, the strip was as wide all along, 0.025 of area out.
#[test]
fn a_bore_leaning_out_of_a_disc_by_the_resolution_opens_its_wall() {
    let doc = Document::default();
    let (lean, tall, r, s) = (5e-7, 6.0, 12.5_f64, 5.0_f64);
    let (d0, d1) = (ZONE, ZONE - lean * tall);
    let k = (2.0 * r * s / (r - s)).sqrt();
    let p = |d: f64| d * d.sqrt();
    let strips = 8.0 / 3.0 * k * (p(d0) - p(d1)) / lean;
    let ends = 4.0 / 3.0 * k * (p(d0) + p(d1));
    for (place, disc_long, wide_at_foot) in [Place::Home, Place::Away]
        .into_iter()
        .flat_map(|p| [(p, false), (p, true)])
        .flat_map(|(p, l)| [(p, l, true), (p, l, false)])
    {
        // The two share heights 0 to `tall` from the strip's wide end, `way` up or down.
        let way = if wide_at_foot { 1.0 } else { -1.0 };
        let (up, side, foot) = ([0.0, 0.0, way], [0.0, 1.0, 0.0], -17.0);
        let [from, rise] = if disc_long { [foot, 40.0] } else { [0.0, tall] };
        let disc = place.frame([0.0, 0.0, way * from], up, side);
        let [from, reach] = if disc_long { [0.0, tall] } else { [foot, 40.0] };
        let rod = place.frame(
            [r - s + d0 - lean * from, 0.0, way * from],
            [-lean, 0.0, way],
            side,
        );
        let a = made::cylinder(&disc, mm(r), mm(rise), &doc).unwrap().body;
        let b = made::cylinder(&rod, mm(s), mm(reach), &doc).unwrap().body;
        // Through the short disc the bore takes a round from each cap, less the strip's end; in the long
        // one it is a hollow with two ends of its own.
        let caps = if disc_long {
            2.0 * PI * s * s - ends
        } else {
            ends - 2.0 * PI * s * s
        };
        let want = 2.0 * PI * (r * (r + rise) + s * tall) - strips + caps;
        let what = format!("{place:?}, the disc {rise} long, widest at the foot {wide_at_foot}");
        let body = boolean(&a, &b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        let [_, area] = measure(&body);
        assert!((area - want).abs() <= 1e-5, "{what}: {area}, want {want}");
    }
}

/// Two rods of radius 10 leaning 4e-7, the one 0.01 tall and 10 up along the other, overlapping by 3.2
/// resolutions there and by 3.6 at the other's foot (row PF9413). In both orders, with the long rod made
/// from either end, the union has lost the walls of the lens where they are, 0.0358 wide, not of the
/// one at the foot of the long rod, 0.0379: 8.7e-5 of area apart.
#[test]
fn a_short_rod_far_up_a_leaning_one_shares_the_lens_where_it_stands() {
    let doc = Document::default();
    let (r, lean, up, tall, long) = (10.0, 4e-7, 10.0, 0.01, 11.0);
    let whole = |h: f64| 2.0 * PI * r * (r + h);
    let depth = |z: f64| 3.6 * ZONE - lean * z;
    // Each wall's strip is `2 h` wide, `h^2 = r d - d^2 / 4`, and the arc is that to 1e-9 of it; the
    // two ends are lenses `4 h d / 3` in area, on both faces of the short rod.
    let half = |z: f64| (depth(z) * (r - 0.25 * depth(z))).sqrt();
    let strips = integral(up, up + tall, |z| 4.0 * half(z));
    let ends = 4.0 / 3.0 * (half(up) * depth(up) + half(up + tall) * depth(up + tall));
    let want = whole(tall) + whole(long) - strips - ends;
    for place in [Place::Home, Place::Away] {
        let side = [0.0, 1.0, 0.0];
        let short = place.frame([0.0, 0.0, up], [0.0, 0.0, 1.0], side);
        let a = made::cylinder(&short, mm(r), mm(tall), &doc).unwrap().body;
        for (from, way) in [(0.0, 1.0), (long, -1.0)] {
            let foot = [2.0 * r - depth(from), 0.0, from];
            let f = place.frame(foot, [way * lean, 0.0, way], side);
            let b = made::cylinder(&f, mm(r), mm(long), &doc).unwrap().body;
            for (x, y, order) in [(&a, &b, "short first"), (&b, &a, "long first")] {
                let what = format!("{place:?}, {order}, the long one from {from}");
                let body = boolean(x, y, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full);
                assert!(found.as_ref().unwrap().is_clean(), "{what}: {found:?}");
                let [_, area] = measure(&body);
                assert!((area - want).abs() <= 2e-6, "{what}: {area}, want {want}");
            }
        }
    }
}
