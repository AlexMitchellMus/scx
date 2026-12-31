// Written for solidcorex. Apache-2.0.
//! Both ends of a short bar blended in one call, one of them under a boss that hangs over the blend
//! (issue #4102). What stands under the boss is put back by a column of its foot. On a short bar the
//! column runs through the other end's blend too, and must leave that one as it is.
//!
//! The bar of radius 12 and height `h` has a boss of radius 7 on its upper end, 3 high above it and its
//! axis at `x = -2`: its foot reaches to 9 from the bar's axis. The volumes are integrated by hand: what
//! a blend takes of a rim, less what of it stays under the boss.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Chamfer, InsertError, KeepError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{block, cut, edges_at, frame, mm, sound, union, vol, with_cx};

/// The bar's radius, the boss's, and how far apart their axes are.
const BAR: f64 = 12.0;
const BOSS: f64 = 7.0;
const OFF: f64 = 2.0;

/// The integral of `f` over `[a, b]`, smooth but for square roots at its ends.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000_u32;
    let step = PI / f64::from(n);
    let at = |i: u32| {
        let t = (f64::from(i) + 0.5) * step;
        f(0.5 * (a + b) - 0.5 * (b - a) * fmath::cos(t)) * fmath::sin(t)
    };
    (0..n).map(at).sum::<f64>() * 0.5 * (b - a) * step
}

/// What a blend of `r` takes of a rim of the bar, under a boss (`held`) what does not stay there.
fn taken(r: f64, bevel: bool, held: bool) -> f64 {
    let contact = BAR - r;
    let down = |rho: f64| {
        let t = rho - contact;
        if bevel {
            t
        } else {
            r - (r * r - t * t).max(0.0).sqrt()
        }
    };
    let whole = integral(contact, BAR, |rho| 2.0 * PI * rho * down(rho));
    if !held || contact >= BOSS + OFF {
        return whole;
    }
    // the arc of the circle of `rho` inside the boss's foot
    let arc = |rho: f64| {
        let c = (rho * rho + OFF * OFF - BOSS * BOSS) / (2.0 * rho * OFF);
        2.0 * fmath::acos(c.clamp(-1.0, 1.0)) * rho
    };
    whole
        - integral(contact.max(BOSS - OFF), BOSS + OFF, |rho| {
            arc(rho) * down(rho)
        })
}

/// Where a bar stands: `frame`'s z along its axis, its boss towards `frame`'s -x, and its seam `seam`
/// degrees from `frame`'s x.
struct Placed {
    frame: Frame,
    seam: f64,
}

impl Placed {
    fn upright(seam: f64) -> Self {
        let frame = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        Self { frame, seam }
    }

    /// Along no axis of the world.
    fn askew(seam: f64) -> Self {
        let s = FRAC_1_SQRT_2;
        let frame = frame([3.0, -4.0, 5.0], [0.6 * s, s, 0.8 * s], [0.8, 0.0, -0.6]);
        Self { frame, seam }
    }

    /// The point `x`, `y`, `z` in the frame.
    fn at(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let f = &self.frame;
        let along = |a: UnitVec3, by: f64| Vec3::from(a) * by;
        let p = f.origin() + along(f.x(), x) + along(f.y(), y) + along(f.z(), z);
        [p.x, p.y, p.z]
    }

    fn cylinder(&self, base: [f64; 3], r: f64, h: f64) -> Brep {
        let [o, z, x] = {
            let a = self.seam.to_radians();
            let [bx, by, bz] = base;
            let seam = self.at([bx + fmath::cos(a), by + fmath::sin(a), bz]);
            let o = self.at(base);
            let z = Vec3::from(self.frame.z());
            [o, [z.x, z.y, z.z], [0, 1, 2].map(|i| seam[i] - o[i])]
        };
        with_cx(|cx| {
            scx_make::cylinder(&frame(o, z, x), mm(r), mm(h), cx)
                .unwrap()
                .body
        })
    }

    /// The bar `h` high with its boss on the upper end, and one on the lower end where `both`.
    fn bar(&self, h: f64, both: bool) -> Brep {
        let bar = self.cylinder([0.0; 3], BAR, h);
        let one = union(&bar, &self.cylinder([-OFF, 0.0, h - 3.0], BOSS, 6.0));
        if both {
            union(&one, &self.cylinder([-OFF, 0.0, -3.0], BOSS, 6.0))
        } else {
            one
        }
    }

    /// A point of the upper rim of a bar `h` high, and one of its lower rim.
    fn rims(&self, h: f64) -> [[f64; 3]; 2] {
        [h, 0.0].map(|z| self.at([0.0, BAR, z]))
    }
}

/// The volume of the bar `h` high with its boss, and one on the lower end where `both`, its rims blended.
fn volume(h: f64, [up, low]: [f64; 2], bevel: bool, both: bool) -> f64 {
    let bosses = if both { 2.0 } else { 1.0 };
    PI * (BAR * BAR * h + 3.0 * BOSS * BOSS * bosses)
        - taken(up, bevel, true)
        - taken(low, bevel, both)
}

/// `sizes` of the edges through each point, in one call, all in one ask where `together`.
fn asked(
    b: &Brep,
    sizes: &[([f64; 3], f64)],
    (bevel, together): (bool, bool),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = |ps: &[[f64; 3]], r: f64| BlendAsk {
        edges: edges_at(b, ps),
        size: if bevel {
            Size::Chamfer(Chamfer::Equal(mm(r)))
        } else {
            Size::Radius(mm(r))
        },
        section: if bevel {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    let asks: Vec<BlendAsk> = if together {
        let ps: Vec<_> = sizes.iter().map(|s| s.0).collect();
        vec![ask(&ps, sizes[0].1)]
    } else {
        sizes.iter().map(|&(p, r)| ask(&[p], r)).collect()
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &asks, cx).map(|d| d.done.body)
}

fn is(what: &str, got: Result<Brep, InsertError>, want: f64) {
    let body = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(what, &body);
    let got = vol(&body);
    assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
}

/// The issue's table: the bar's height, both sizes and the chamfered volume. With the bar 60 high, or the
/// upper blend clear of the boss, both ends were built in one call before.
#[test]
fn both_ends_of_a_bar_are_blended_in_one_call() {
    for (h, up, low, chamfered) in [
        (24.0, 5.0, 5.0, 9_718.774_722),
        (24.0, 5.0, 1.0, 10_493.700_910),
        (24.0, 5.0, 0.1, 10_529.976_880),
        (24.0, 4.0, 4.0, 10_250.955_647),
        (24.0, 2.0, 5.0, 10_365.161_362),
        (60.0, 5.0, 5.0, 26_004.791_038),
    ] {
        let place = Placed::upright(0.0);
        let b = place.bar(h, false);
        let [t, l] = place.rims(h);
        assert!((volume(h, [up, low], true, false) - chamfered).abs() < 1e-5);
        for (bevel, proofs) in [
            (true, Proofs::Prove),
            (true, Proofs::Sample),
            (false, Proofs::Prove),
            (false, Proofs::Sample),
        ] {
            let what = format!("h {h}, {up} and {low}, bevel {bevel}, {proofs:?}");
            let want = volume(h, [up, low], bevel, false);
            let sizes = [(t, up), (l, low)];
            is(&what, asked(&b, &sizes, (bevel, false), proofs), want);
            if up == low {
                let one = asked(&b, &sizes, (bevel, true), proofs);
                is(&format!("{what}, one ask"), one, want);
            }
            let in_turn = asked(&b, &sizes[..1], (bevel, false), proofs)
                .and_then(|b| asked(&b, &sizes[1..], (bevel, false), proofs));
            is(&format!("{what}, in turn"), in_turn, want);
        }
    }
}

/// The seam in three places, on planes and on nets, and the bar along no axis of the world: there the
/// boxes of the two ends' blends met on the bar 60 high too, and it was refused.
#[test]
fn wherever_the_seam_is_and_however_the_bar_stands() {
    for (h, place) in [
        (24.0, Placed::upright(90.0)),
        (24.0, Placed::upright(180.0)),
        (24.0, Placed::askew(0.0)),
        (24.0, Placed::askew(90.0)),
        (60.0, Placed::askew(180.0)),
    ] {
        let b = place.bar(h, false);
        let sizes = place.rims(h).map(|p| (p, 5.0));
        for bevel in [true, false] {
            let what = format!("h {h}, seam {}, bevel {bevel}", place.seam);
            let want = volume(h, [5.0; 2], bevel, false);
            is(
                &what,
                asked(&b, &sizes, (bevel, false), Proofs::Sample),
                want,
            );
        }
    }
    for seam in [90.0, 180.0] {
        let place = Placed::upright(seam);
        let net = scx_bodyq::nurbs_twin(&place.bar(24.0, false), &[]).unwrap();
        let sizes = place.rims(24.0).map(|p| (p, 5.0));
        let made = asked(&net.body, &sizes, (true, false), Proofs::Sample);
        let want = volume(24.0, [5.0; 2], true, false);
        is(&format!("nets, seam {seam}"), made, want);
    }
}

/// A boss on each end, each kept beside the other's blend; and bars so short that little or nothing of
/// the wall is left between the two blends.
#[test]
fn a_boss_on_each_end_and_a_bar_with_no_wall_left() {
    let place = Placed::upright(0.0);
    for (h, both) in [
        (24.0, true),
        (10.5, false),
        (10.5, true),
        (10.0, false),
        (10.0, true),
    ] {
        let b = place.bar(h, both);
        let sizes = place.rims(h).map(|p| (p, 5.0));
        for bevel in [true, false] {
            let what = format!("h {h}, two bosses {both}, bevel {bevel}");
            let want = volume(h, [5.0; 2], bevel, both);
            is(
                &what,
                asked(&b, &sizes, (bevel, false), Proofs::Sample),
                want,
            );
        }
    }
}

/// The edge of a step in a bore from below, chamfered up into the heights the upper rim's chamfer is at,
/// right under the boss: what the two take stays apart.
#[test]
fn a_step_under_the_boss_is_chamfered_beside_the_rim() {
    let place = Placed::upright(0.0);
    let bored = cut(
        &place.bar(24.0, false),
        &place.cylinder([0.0, 0.0, -1.0], 6.0, 19.0),
    );
    let b = cut(&bored, &place.cylinder([0.0, 0.0, 17.0], 2.0, 5.0));
    let bar = PI * (144.0 * 24.0 + 147.0 - 36.0 * 18.0 - 4.0 * 4.0) - taken(5.0, true, true);
    for d in [0.5_f64, 3.0] {
        let sizes = [([0.0, BAR, 24.0], 5.0), ([0.0, 2.0, 18.0], d)];
        // the frustum about the bore, less the bore
        let step = PI * d * ((2.0 + d) * (2.0 + d) + 2.0 * (2.0 + d) + 4.0) / 3.0 - PI * 4.0 * d;
        let made = asked(&b, &sizes, (true, false), Proofs::Sample);
        is(&format!("step {d}"), made, bar - step);
    }
}

/// A block's top edge rounded 2 under a boss and its upright edge beside it rounded 5. Where the boss
/// stands over what the upright edge's round takes, which runs on into what the top edge's does, a
/// column would fill both down to the block's foot: that round is in the way, and is named. Further
/// along the edge the boss is kept, and without it both are rounded.
#[test]
fn a_round_that_runs_on_under_the_boss_is_in_the_way() {
    let plain = block([0.0; 3], [20.0; 3]);
    let sizes = [([10.0, 0.0, 20.0], 2.0), ([0.0, 0.0, 10.0], 5.0)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let rounds = vol(&asked(&plain, &sizes, (false, false), proofs).unwrap());
        // between y = 0.8 and the contact line at y = 2, what the top edge's round takes of a section
        let u: f64 = 1.2;
        let under = 2.0 * u - 0.5 * (u * (4.0 - u * u).sqrt() + 4.0 * fmath::asin(u / 2.0));
        for (x, clear) in [(0.8, false), (8.0, true)] {
            let boss = block([x, 0.8, 19.0], [5.0, 5.0, 4.0]);
            let made = asked(&union(&plain, &boss), &sizes, (false, false), proofs);
            if clear {
                let want = rounds + 5.0 * 5.0 * 3.0 + 5.0 * under;
                is(&format!("boss at {x}, {proofs:?}"), made, want);
            } else {
                assert!(
                    matches!(
                        &made,
                        Err(InsertError::Kept {
                            cause: KeepError::OtherRound { .. },
                            ..
                        })
                    ),
                    "{proofs:?}: {made:?}"
                );
            }
        }
    }
}

/// The front edges of a slab 40 by 24 and `h` high blended by `r`, above and below.
fn front(h: f64, r: f64) -> [([f64; 3], f64); 2] {
    [h, 0.0].map(|z| ([30.0, 0.0, z], r))
}

/// Such a slab with blocks 3 high on it, each over `x` and `y`.
fn slab(h: f64, bosses: &[[[f64; 2]; 2]]) -> Brep {
    bosses
        .iter()
        .fold(block([0.0; 3], [40.0, 24.0, h]), |b, [x, y]| {
            let size = [x[1] - x[0], y[1] - y[0], 4.0];
            union(&b, &block([x[0], y[0], h - 1.0], size))
        })
}

/// A slab's two front edges under one block or two that touch, down to where the two blends of 4 meet at half
/// its height. Either edge first, on planes and on nets, each made face is in the body, once, and names its
/// edge. By hand: what a blend takes of a section 4 deep, and what of it stays under a block from `y = a` on.
#[test]
fn a_slab_s_front_edges_are_blended_under_one_block_or_two_in_either_order() {
    let r: f64 = 4.0;
    // what the blend takes of a section from its contact out to `t` from there
    let taken = |bevel: bool, t: f64| {
        if bevel {
            0.5 * t * t
        } else {
            r * t - 0.5 * (t * (r * r - t * t).max(0.0).sqrt() + r * r * fmath::asin(t / r))
        }
    };
    let one = [[[10.0, 20.0], [1.0, 9.0]]];
    let two = [[[4.0, 12.0], [1.0, 9.0]], [[12.0, 22.0], [2.0, 9.0]]];
    for (h, bosses) in [(20.0, &one[..]), (8.0, &one), (20.0, &two), (8.0, &two)] {
        let b = slab(h, bosses);
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for bevel in [true, false] {
            let kept = bosses
                .iter()
                .map(|[x, y]| (x[1] - x[0]) * (3.0 * (y[1] - y[0]) + taken(bevel, r - y[0])));
            let want = 40.0 * 24.0 * h - 2.0 * 40.0 * taken(bevel, r) + kept.sum::<f64>();
            let [up, low] = front(h, r);
            for (on, b, proofs) in [
                ("planes", &b, Proofs::Prove),
                ("planes", &b, Proofs::Sample),
                ("nets", &net, Proofs::Sample),
            ] {
                for sizes in [[up, low], [low, up]] {
                    let what = format!(
                        "h {h}, {} blocks, {on}, bevel {bevel}, {proofs:?}",
                        bosses.len()
                    );
                    let made = whole(
                        b,
                        &sizes,
                        bevel,
                        &Settings::new().with_proofs(proofs),
                        &Stop::new(),
                    );
                    let made = made.0.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let faces: Vec<_> = made.made.iter().map(scx_blend::MadeFace::face).collect();
                    for (p, _) in sizes {
                        let edge = edges_at(b, &[p])[0];
                        let of = made.made.iter().filter(|m| m.edge() == edge);
                        let of: Vec<_> = of.map(scx_blend::MadeFace::face).collect();
                        assert!(!of.is_empty(), "{what}: {faces:?}");
                        for f in of {
                            assert_eq!(faces.iter().filter(|&&g| g == f).count(), 1, "{what}");
                            let on = made.done.body.face(f).unwrap().bounding_box().unwrap();
                            let near = (on.min().z + on.max().z) / 2.0 - p[2];
                            assert!(near.abs() < 3.0, "{what}: {near}");
                        }
                    }
                    is(&what, Ok(made.done.body), want);
                }
            }
        }
    }
}

/// [`blend`] of `sizes`, each an ask, and the work it charged.
fn whole(
    b: &Brep,
    sizes: &[([f64; 3], f64)],
    bevel: bool,
    settings: &Settings,
    stop: &Stop,
) -> (Result<scx_blend::Blended, InsertError>, u64) {
    let asks: Vec<BlendAsk> = sizes
        .iter()
        .map(|&(p, r)| BlendAsk {
            edges: edges_at(b, &[p]),
            size: if bevel {
                Size::Chamfer(Chamfer::Equal(mm(r)))
            } else {
                Size::Radius(mm(r))
            },
            section: if bevel {
                Section::Chord
            } else {
                Section::Circle
            },
        })
        .collect();
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let made = blend(
        b,
        &asks,
        &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace),
    );
    (made, scratch.charged())
}

/// A small boss near the upright edge of a block that stands on a wider foot. All of its column is in what the
/// upright edge's round of 5 takes and never comes to that round's face, so nothing below the boss would tell
/// that a pillar down to the foot fills it. The round is in the way, whichever edge is first.
#[test]
fn a_boss_all_inside_what_an_upright_round_takes_is_no_pillar() {
    let part = union(
        &block([0.0; 3], [40.0, 24.0, 20.0]),
        &block([-10.0, -10.0, -5.0], [60.0, 44.0, 5.0]),
    );
    let b = union(&part, &block([0.2, 0.2, 19.0], [0.7, 0.7, 4.0]));
    let sizes = [([20.0, 0.0, 20.0], 2.0), ([0.0, 0.0, 10.0], 5.0)];
    for bevel in [true, false] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for sizes in [sizes, [sizes[1], sizes[0]]] {
                let made = asked(&b, &sizes, (bevel, false), proofs);
                assert!(
                    matches!(
                        &made,
                        Err(InsertError::Kept {
                            cause: KeepError::OtherRound { .. },
                            ..
                        })
                    ),
                    "bevel {bevel}, {proofs:?}: {:?}",
                    made.map(|b| vol(&b))
                );
            }
        }
    }
}

/// The whole of it on the work it charges, on less, and stopped: what parts the column is counted, and a
/// spent budget and a stop are said as that.
#[test]
fn a_bar_s_two_ends_on_a_short_budget_or_stopped_say_so() {
    let b = slab(8.0, &[[[10.0, 20.0], [1.0, 9.0]]]);
    let sizes = front(8.0, 4.0);
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = match limit {
            Some(limit) => settings.with_budget(limit),
            None => settings,
        };
        whole(&b, &sizes, true, &settings, stop)
    };
    let (made, work) = run(None, &Stop::new());
    assert!(made.is_ok());
    assert!(run(Some(work), &Stop::new()).0.is_ok());
    for limit in (0..16).map(|k| work * k / 16).chain([work - 1]) {
        let (made, _) = run(Some(limit), &Stop::new());
        let e = made.map(|d| d.done.report.work).unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit} of {work}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let (made, _) = run(None, &stop);
    assert!(
        matches!(made, Err(InsertError::Stopped)),
        "{:?}",
        made.map(|d| d.made)
    );
}
