// Written for solidcorex. Apache-2.0.
//! Full rounds on wedges and rings of other sizes than issue 669's (PR 839, row PF11268), each
//! against a volume of its own: wedges with slanting ends and walls of unequal length, walls all
//! but parallel, a tip close to the end, and rings with their two seams at any angle.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendedFull, EdgeLaw, FullAsk, FullError, Size, blend_full};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::b3::{
    block, cut, cylinder, edge_near, extrude_on, frame, full_clean, mm, p3, plane_xy, polygon, vol,
    with_cx,
};

/// The walls over the edges nearest `picks`, and the face between them.
fn picked(b: &Brep, picks: [Point3; 2]) -> ([FaceId; 2], FaceId) {
    let rims = picks.map(|p| b.edge(edge_near(b, p, 1e-3)).unwrap());
    let on = |k: usize| rims[k].fins().map(|f| f.face);
    let middle = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let wall = |k: usize| on(k).find(|f| *f != middle).unwrap();
    ([wall(0), wall(1)], middle)
}

fn run(b: &Brep, walls: [FaceId; 2], middle: FaceId) -> Result<BlendedFull, FullError> {
    let ask = FullAsk {
        sides: walls.map(|w| vec![w]),
        middle: vec![middle],
    };
    with_cx(|cx| blend_full(b, &[ask], cx))
}

/// Built in both orders of the walls: clean, the middle gone, `added` more volume to `within`.
fn built(
    b: &Brep,
    (walls, middle): ([FaceId; 2], FaceId),
    (added, within): (f64, f64),
    what: &str,
) {
    for walls in [walls, [walls[1], walls[0]]] {
        let out = run(b, walls, middle).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let body = &out.done.body;
        full_clean(body, what);
        assert!(body.face(middle).is_none(), "{what}: the middle stays");
        let got = vol(body) - vol(b);
        assert!((got - added).abs() < within, "{what}: {got} for {added}");
        let [[least, most]] = out.radii[..] else {
            panic!("{what}")
        };
        let [[low, high]] = out.construction_radii[..] else {
            panic!("{what}")
        };
        assert!(low <= least && least <= most && most <= high, "{what}");
    }
}

fn turned(b: &Brep) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let map = Affine::translation(Vec3::new(100.0, -200.0, 30.0)) * turn;
    draft.transform(&map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The middle of a wedge seen from above: its two ends, each from side A to side B.
type Ends = [[[f64; 2]; 2]; 2];

fn between(p: [f64; 2], q: [f64; 2], z: f64) -> Point3 {
    p3((p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, z)
}

/// The rib over `ends`, 40 high, or the pocket of that outline in a block, and its picks.
fn wedge([[a, b], [c, d]]: Ends, pocket: bool) -> (Brep, ([FaceId; 2], FaceId)) {
    let outline = |z0, z1| extrude_on(&plane_xy(), polygon(&[a, b, d, c]), Vec::new(), z0, z1);
    let (body, z) = if pocket {
        let stock = block([-100.0, -100.0, -10.0], [200.0, 100.0, 40.0]);
        (cut(&stock, &outline(0.0, 41.0)), 0.0)
    } else {
        (outline(0.0, 40.0), 40.0)
    };
    let faces = picked(&body, [between(a, c, z), between(b, d, z)]);
    (body, faces)
}

/// What the round takes off a wedge whose walls meet in `tip`, `half` to each side of the
/// direction x.
///
/// The ball's centre at `u` from the tip lies `u sin(half)` deep, so the balls fill a cone from
/// the tip whose surface over a point `(x, y)` is the smaller root `z` of
/// `(x + z s)² = x² + y² + z²`, with `s = sin(half)`. That is `z = d g(t)` at the distance `d`
/// and the angle `t`. Between the two ends each ray gives `g (d2³ - d1³) / 3`, added up over the
/// angles by Simpson's rule in `t = half sin(p)`, which takes the root at the walls away.
fn taken(ends: Ends, tip: [f64; 2], half: f64) -> f64 {
    let (s, c) = (fmath::sin(half), fmath::cos(half));
    let along = |t: f64, [p, q]: [[f64; 2]; 2]| {
        let (p, run) = ([p[0] - tip[0], p[1] - tip[1]], [q[0] - p[0], q[1] - p[1]]);
        (p[0] * run[1] - p[1] * run[0]) / (fmath::cos(t) * run[1] - fmath::sin(t) * run[0])
    };
    let slice = |p: f64| {
        let t = half * fmath::sin(p);
        let (x, y) = (fmath::cos(t), fmath::sin(t));
        let root = (x * s * x * s - c * y * c * y).max(0.0).sqrt();
        let [d, e] = ends.map(|end| {
            let far = along(t, end);
            far * far * far
        });
        y * y / (x * s + root) * (d - e).abs() / 3.0 * half * fmath::cos(p)
    };
    let n = 4000_i32;
    let step = PI / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * slice(step * f64::from(i) - FRAC_PI_2)
        })
        .sum();
    sum * step / 3.0
}

/// The formula against the wedge of the issue.
#[test]
fn the_formula_gives_the_volume_of_the_issue() {
    let ends = [[[0.0, 15.0], [0.0, -15.0]], [[60.0, 9.0], [60.0, -9.0]]];
    let v = taken(ends, [150.0, 0.0], fmath::atan2(0.1, 1.0));
    assert!((v - 3_804.457_195).abs() < 1e-6, "{v}");
}

/// Ends that slant, walls of unequal length and steep wedges, as a rib and as a pocket, whose
/// ends rise from the middle too.
#[test]
fn wedges_with_slanting_ends_and_unequal_walls_are_built() {
    let line = |x: f64, k: f64, tip: f64| (tip - x) * k;
    for (k, tip, [a, b, c, d], what) in [
        (0.1, 100.0, [0.0, 0.0, 50.0, 50.0], "square ends"),
        (0.08, 125.0, [0.0, 6.0, 50.0, 38.0], "slanting ends"),
        (
            0.09,
            110.0,
            [0.0, 20.0, 60.0, 35.0],
            "a long and a short wall",
        ),
        (2.0 / 3.0, 37.5, [0.0, 0.0, 30.0, 30.0], "steep"),
    ] {
        let side = |x: f64, up: f64| [x, up * line(x, k, tip)];
        let ends = [[side(a, 1.0), side(b, -1.0)], [side(c, 1.0), side(d, -1.0)]];
        let v = taken(ends, [tip, 0.0], fmath::atan2(k, 1.0));
        for pocket in [false, true] {
            let (body, faces) = wedge(ends, pocket);
            let added = if pocket { v } else { -v };
            built(
                &body,
                faces,
                (added, 1e-7),
                &format!("{what}, pocket {pocket}"),
            );
            if !pocket {
                built(
                    &turned(&body),
                    faces,
                    (added, 1e-7),
                    &format!("{what}, turned"),
                );
            }
        }
    }
}

/// Walls that run together by a hair over their length pass over into parallel ones without a
/// gap. The section's part is `(2 - π / 2) r²`, and `r²` is added up along the run.
#[test]
fn walls_all_but_parallel_are_built_at_every_angle() {
    for less in [
        0.0, 9e-7, 1.1e-6, 2e-6, 5e-6, 1e-5, 1.1e-5, 2e-5, 4e-5, 1e-4, 1e-3,
    ] {
        let (wide, narrow) = (10.0, 10.0 - less / 2.0);
        let ends = [
            [[0.0, wide], [0.0, -wide]],
            [[60.0, narrow], [60.0, -narrow]],
        ];
        let square = (wide * wide + wide * narrow + narrow * narrow) / 3.0;
        let v = (2.0 - FRAC_PI_2) * 60.0 * square;
        for pocket in [false, true] {
            let (body, faces) = wedge(ends, pocket);
            // taken for parallel up to a tenth of the resolution: one radius, half of that off
            // at an end, which is 1.3e-4 mm³ here
            let added = if pocket { v } else { -v };
            built(
                &body,
                faces,
                (added, 1.5e-4),
                &format!("{less:e}, pocket {pocket}"),
            );
        }
    }
}

/// The narrow end may come as close to the tip as the smallest ball allows.
#[test]
fn a_tip_close_to_the_end_is_built_down_to_the_smallest_ball() {
    let ends = |narrow: f64| {
        [
            [[0.0, 15.0], [0.0, -15.0]],
            [[60.0, narrow], [60.0, -narrow]],
        ]
    };
    for narrow in [0.05, 5e-4, 8.5e-5] {
        let k = (15.0 - narrow) / 60.0;
        let v = taken(ends(narrow), [15.0 / k, 0.0], fmath::atan2(k, 1.0));
        let (body, faces) = wedge(ends(narrow), false);
        built(&body, faces, (-v, 1e-6), &format!("{narrow}"));
    }
    let (body, (walls, middle)) = wedge(ends(7.5e-5), false);
    let e = run(&body, walls, middle).unwrap_err();
    assert!(matches!(e, FullError::TooNarrow { .. }), "{e:?}");
}

/// A ring 10 high from `r` to `rr`, or the groove of that section, the bore's seam turned by
/// `seam`, its axis moved by `off` and leaning by `lean`.
fn ring(
    [r, rr]: [f64; 2],
    groove: bool,
    seam: f64,
    turned: [f64; 2],
) -> (Brep, ([FaceId; 2], FaceId)) {
    ring_of(10.0 + rr - r, [r, rr], groove, seam, turned)
}

/// [`ring`], `high` high.
fn ring_of(
    high: f64,
    [r, rr]: [f64; 2],
    groove: bool,
    seam: f64,
    [off, lean]: [f64; 2],
) -> (Brep, ([FaceId; 2], FaceId)) {
    const UP: [f64; 3] = [0.0, 0.0, 1.0];
    let axis = Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean));
    let way = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let on = frame(p3(off, 0.0, -1.0), axis, way - axis * way.dot(axis));
    let bore = with_cx(|cx| scx_make::cylinder(&on, mm(r), mm(high + 3.0), cx))
        .unwrap()
        .body;
    let tube = cut(&cylinder([0.0; 3], UP, rr, high + f64::from(groove)), &bore);
    let (body, z) = if groove {
        let stock = cylinder([0.0, 0.0, -5.0], UP, rr + 10.0, high + 5.0);
        (cut(&stock, &tube), 0.0)
    } else {
        (tube, high)
    };
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() <= rr))
        .collect();
    let [a, b] = walls[..] else {
        panic!("{} walls", walls.len())
    };
    let middle = body
        .faces()
        .find(|f| {
            let meets = |w: FaceId| f.uses().any(|u| u.edge().fins().any(|x| x.face == w));
            let flat = matches!(f.surface(), Surface::Plane(_));
            let level = f
                .uses()
                .all(|u| (u.edge().start().point().z - z).abs() < 0.1);
            flat && level && meets(a.id()) && meets(b.id())
        })
        .unwrap()
        .id();
    let faces = ([a.id(), b.id()], middle);
    (body, faces)
}

/// Both seams stay where they are, at any angle to each other. The section `(2 - π / 2) r²` runs
/// round on the circle midway between the walls.
#[test]
fn a_ring_is_built_with_its_seams_at_any_angle() {
    for [r, rr] in [[14.0, 18.0], [1.0, 20.0]] {
        for seam in [0.0, 1e-7, 1e-5, -2e-5, 1e-3, 1.0, PI, -1.7] {
            for groove in [false, true] {
                let ball = (rr - r) / 2.0;
                let v = (2.0 - FRAC_PI_2) * ball * ball * PI * (r + rr);
                let (body, faces) = ring([r, rr], groove, seam, [0.0; 2]);
                let what = format!("{r} to {rr}, seam {seam:e}, groove {groove}");
                let added = if groove { v } else { -v };
                built(&body, faces, (added, 1e-7), &what);
                if !groove {
                    built(
                        &turned(&body),
                        faces,
                        (added, 1e-7),
                        &format!("{what}, turned"),
                    );
                }
            }
        }
    }
}

/// Walls about two axes bound no ring of one section: each is refused by name.
#[test]
fn a_ring_bored_off_centre_or_leaning_is_refused() {
    for off in [[2e-5, 0.0], [0.5, 0.0], [0.0, 1e-3], [0.0, 0.02]] {
        for groove in [false, true] {
            let (body, (walls, middle)) = ring([14.0, 18.0], groove, 1.0, off);
            let e = run(&body, walls, middle).unwrap_err();
            assert!(matches!(e, FullError::NotFlat { .. }), "{off:?}: {e:?}");
        }
    }
}

/// A bore that leans by a hair, its rims still round with the ring's within the resolution, builds
/// as if upright. At this height the check leaves the two halves of the round undecided against each
/// other, so these four are not among the clean rings. A larger lean is refused.
#[test]
fn a_ring_whose_bore_leans_by_a_hair_is_built_with_one_pair_undecided() {
    let v = (2.0 - FRAC_PI_2) * 4.0 * PI * 32.0;
    let mut missed = Vec::new();
    for groove in [false, true] {
        for lean in [1e-8, 3e-7, 1e-6] {
            let what = format!("lean {lean:e}, groove {groove}");
            let (b, (walls, middle)) = ring_of(10.0, [14.0, 18.0], groove, 1.0, [0.0, lean]);
            let out = run(&b, walls, middle);
            if lean > 5e-7 {
                assert!(matches!(out, Err(FullError::NotFlat { .. })), "{what}");
                continue;
            }
            let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let body = &out.done.body;
            let added = if groove { v } else { -v };
            let got = vol(body) - vol(&b);
            assert!((got - added).abs() < 1e-6, "{what}: {got} for {added}");
            let found = with_cx(|cx| scx_check::check(body, cx, scx_check::Scope::Full)).unwrap();
            assert!(found.list.is_empty(), "{what}: {found:?}");
            let [scx_check::Undecided::SsiRefused { a, b, .. }] = found.undecided[..] else {
                missed.push(what);
                continue;
            };
            for f in [a, b] {
                assert!(out.made.iter().any(|m| m.face() == f), "{what}: {f:?}");
            }
        }
    }
    assert!(missed.is_empty(), "not one pair undecided: {missed:?}");
}

/// Two walls whose edges have unlike lengths along each other, the one straight and the other
/// leaning in by `d` over 60, are parallel or a wedge whichever is named first: at `d` a hair
/// under a tenth of the resolution, where their own spreads fall on either side of it, and at
/// a control to each side.
#[test]
fn the_walls_order_does_not_choose_between_parallel_and_wedge() {
    for (d, laws) in [
        (9e-7, false),
        (9.999_999_98e-7, true),
        (1.1e-6, true),
        (-9e-7, false),
        (-1.1e-6, true),
    ] {
        let ends = [[[0.0, 20.0], [0.0, 0.0]], [[60.0, 20.0 - d], [60.0, 0.0]]];
        let (body, (walls, middle)) = wedge(ends, false);
        let both = [walls, [walls[1], walls[0]]].map(|w| run(&body, w, middle).unwrap());
        let volumes = both.each_ref().map(|out| {
            full_clean(&out.done.body, &format!("{d:e}"));
            assert!(out.done.body.face(middle).is_none(), "{d:e}");
            vol(&out.done.body)
        });
        assert!((volumes[0] - volumes[1]).abs() < 1e-9, "{d:e}: {volumes:?}");
        let ranges = both.each_ref().map(|out| {
            let ranges = [out.radii[0], out.construction_radii[0]];
            ranges.map(|r| r.map(scx_num::units::Length::mm))
        });
        for (x, y) in ranges[0].iter().flatten().zip(ranges[1].iter().flatten()) {
            assert!((x - y).abs() < 1e-12, "{d:e}: {ranges:?}");
        }
        for ranges in ranges {
            let [[least, most], _] = ranges;
            assert_eq!(least < most, laws, "{d:e}: {ranges:?}");
        }
    }
}

/// A round along one ordinary edge whose radius rises by one resolution, either way: each rail
/// ends where the ball of the end's radius touches, not half the rise beside it.
#[test]
fn a_radius_that_rises_by_the_resolution_ends_on_both_rails() {
    let b = block([0.0; 3], [40.0, 20.0, 10.0]);
    let edge = b.edge(edge_near(&b, p3(20.0, 0.0, 10.0), 1e-6)).unwrap();
    for radii in [[3.0, 3.000_01], [3.000_01, 3.0]] {
        let at = [edge.start(), edge.end()];
        let from = usize::from(at[0].point().x > 1.0);
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &radii.map(mm),
            at[from].id(),
        )
        .unwrap();
        let ask = BlendAsk {
            edges: vec![edge.id()],
            size: Size::law(law),
            section: Section::Circle,
        };
        let out = with_cx(|cx| scx_blend::blend(&b, &[ask], cx)).unwrap();
        let body = &out.done.body;
        full_clean(body, "a small rise");
        for (x, r) in [0.0, 40.0].into_iter().zip(radii) {
            // the ball of an end touches the walls 7.5e-7 along from its centre, its radius
            // times the slope: within the resolution of the end, and the radius is read across
            for foot in [p3(x, r, 10.0), p3(x, 0.0, 10.0 - r)] {
                let off = body
                    .vertices()
                    .map(|v| v.point() - foot)
                    .min_by(|a, b| a.length().total_cmp(&b.length()))
                    .unwrap();
                assert!(off.x.abs() < 1e-6, "{radii:?}: {off:?} from {foot:?}");
                let across = off.y.abs().max(off.z.abs());
                assert!(across < 1e-9, "{radii:?}: {off:?} from {foot:?}");
            }
        }
    }
}

/// The joining of a ring's rails at two seams is paid for: a spent budget and a stop end the
/// round as what they are, at any point of it.
#[test]
fn a_ring_with_its_seams_apart_ends_on_a_short_grant_and_a_stop() {
    let (body, (walls, middle)) = ring([14.0, 18.0], false, 1.0, [0.0; 2]);
    let ask = FullAsk {
        sides: walls.map(|w| vec![w]),
        middle: vec![middle],
    };
    let within = |limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_full(&body, std::slice::from_ref(&ask), &mut cx)
    };
    let free = Stop::new();
    // the least grant that builds it
    let (mut short, mut enough) = (0, 1_u64 << 40);
    while enough - short > 1 {
        let limit = u64::midpoint(short, enough);
        match within(limit, &free) {
            Ok(_) => enough = limit,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                short = limit;
            }
        }
    }
    full_clean(&within(enough, &free).unwrap().done.body, "just enough");
    for k in 0..64 {
        let limit = short * k / 64;
        let e = within(limit, &free).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
    }
    let set = Stop::new();
    set.set();
    let e = within(u64::MAX, &set).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}
