// Written for solidcorex. Apache-2.0.
//! Row `PF11898`: the round at a rib's foot, wider than the floor between the rib and a slot
//! beside it. The ball rests on the slot's edge instead of the floor, though the floor runs on past the
//! slot and past the rib, so it is no strip along the foot.
//!
//! **The body.** The slab `x` -30..30, `y` -16..0, `z` 0..20; on its face `y` = 0 the rib `x`
//! -4..4, 9 high, `z` 0..8; in that face a slot from `x` = 4 + `G`, 9 wide and 6 deep, open at `z` = 0 and
//! up to `z` = 11, past the rib's top. The foot `x` = 4, `y` = 0 is rounded by `r`.
//!
//! **Truth**, by hand. In the section square to the foot, `u` out from the rib and `y` up, the ball
//! touches the rib, so its centre is at `u` = `r`, and the slot's edge `(G, 0)`, so its height is
//! `h = sqrt(r² - (r - G)²)`. The fill is the trapezoid of the foot, the edge, the centre and the
//! ball's foot `(0, h)`, less the ball's sector between the two contacts, of angle
//! `acos((r - G) / r)`: `h (G + r) / 2 - r² acos((r - G) / r) / 2`, times the rib's 8. A ball no wider
//! than `G` rests on the floor: `(1 - π/4) r²`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{cut, cylinder, edge_at, extrude_in, frame, mm, rect, sound, union, vol};

/// The floor between the rib and the slot.
const G: f64 = 1.5;

/// Where the part stands: its origin, a turn (radians) of its tilted axes, and a scale.
#[derive(Clone, Copy, Debug)]
struct Place {
    at: [f64; 3],
    turn: f64,
    scale: f64,
}

const HOME: Place = Place {
    at: [0.0; 3],
    turn: 0.0,
    scale: 1.0,
};

impl Place {
    fn axes(&self) -> [Vec3; 3] {
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        let x = Vec3::new(c, 0.6 * s, 0.8 * s);
        let y = Vec3::new(-s, 0.6 * c, 0.8 * c);
        // unturned, the part's axes are the world's
        if self.turn == 0.0 {
            [Vec3::X, Vec3::Y, Vec3::Z]
        } else {
            [x, y, x.cross(y)]
        }
    }

    /// The scale of volumes.
    fn volume(&self) -> f64 {
        self.scale * self.scale * self.scale
    }

    fn point(&self, p: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = self.axes();
        let q = Point3::new(self.at[0], self.at[1], self.at[2])
            + (x * p[0] + y * p[1] + z * p[2]) * self.scale;
        [q.x, q.y, q.z]
    }

    /// The box from `lo` to `hi`.
    fn block(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let [x, _, z] = self.axes().map(|v| [v.x, v.y, v.z]);
        let k = self.scale;
        extrude_in(
            &frame(self.point(lo), z, x),
            rect([0.0, 0.0], [(hi[0] - lo[0]) * k, (hi[1] - lo[1]) * k]),
            vec![],
            0.0,
            (hi[2] - lo[2]) * k,
        )
    }
}

/// The slot: its width, its depth, and where it runs along the foot.
#[derive(Clone, Copy, Debug)]
struct Slot {
    wide: f64,
    deep: f64,
    z: [f64; 2],
}

const SLOT: Slot = Slot {
    wide: 9.0,
    deep: 6.0,
    z: [-1.0, 11.0],
};

/// The slab with a slot on each side in `sides` (1 right, -1 left) and the rib up to `top`, with
/// its volume.
fn part(at: &Place, slot: Slot, sides: &[f64], top: f64) -> (Brep, f64) {
    let mut b = at.block([-30.0, -16.0, 0.0], [30.0, 0.0, 20.0]);
    let mut v = 60.0 * 16.0 * 20.0;
    for side in sides {
        let (p, q) = (4.0 + G, 4.0 + G + slot.wide);
        let (p, q) = if *side > 0.0 { (p, q) } else { (-q, -p) };
        b = cut(
            &b,
            &at.block([p, -slot.deep, slot.z[0]], [q, 1.0, slot.z[1]]),
        );
        v -= slot.wide * slot.deep * (slot.z[1].min(20.0) - slot.z[0].max(0.0));
    }
    b = union(&b, &at.block([-4.0, -1.0, 0.0], [4.0, 9.0, top]));
    (b, (v + 8.0 * 9.0 * top) * at.volume())
}

/// The fill's section.
fn fill(r: f64) -> f64 {
    if r <= G {
        return (1.0 - PI / 4.0) * r * r;
    }
    let h = (r * r - (r - G) * (r - G)).sqrt();
    0.5 * h * (G + r) - 0.5 * r * r * fmath::acos((r - G) / r)
}

fn feet(b: &Brep, at: &Place, sides: &[f64]) -> Vec<EdgeId> {
    sides
        .iter()
        .map(|s| edge_at(b, at.point([4.0 * s, 0.0, 4.0])))
        .collect()
}

fn asked(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// `b`'s feet on `sides` rounded by `r`, in both proof modes: a clean solid, `len` of fill a side.
fn rounds(what: &str, b: &Brep, before: f64, at: &Place, sides: &[f64], r: f64, len: f64) {
    let want = before + sides.len() as f64 * len * fill(r) * at.volume();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = asked(b, feet(b, at, sides), r * at.scale, proofs)
            .unwrap_or_else(|e| panic!("{what}, r {r}, {proofs:?}: {e}"));
        let off = (vol(&done) - want).abs();
        // a coordinate's rounding over the part's faces, at the part's distance out
        let far = 1.0 + at.at.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let bound = 1e-10 * want + 1e4 * at.scale * at.scale * far * f64::EPSILON * 8.0;
        assert!(
            off <= bound,
            "{what}, r {r}, {proofs:?}: off by {off:e} of {want}"
        );
        sound(&format!("{what}, r {r}, {proofs:?}"), &done);
    }
}

#[test]
fn a_rib_s_foot_round_rests_on_the_slot_s_edge() {
    let (b, v) = part(&HOME, SLOT, &[1.0], 8.0);
    for r in [1.0, G, 1.501, 2.0, 3.25, 5.0, 5.9] {
        rounds("one slot", &b, v, &HOME, &[1.0], r, 8.0);
    }
}

#[test]
fn both_feet_rest_each_on_its_slot() {
    let (b, v) = part(&HOME, SLOT, &[1.0, -1.0], 8.0);
    rounds("both feet", &b, v, &HOME, &[1.0, -1.0], 3.25, 8.0);
    rounds("one foot of two", &b, v, &HOME, &[-1.0], 3.25, 8.0);
}

#[test]
fn a_slot_level_with_the_rib_s_top_or_through_the_slab_is_the_same() {
    for z in [[-1.0, 8.0], [-1.0, 21.0]] {
        let (b, v) = part(&HOME, Slot { z, ..SLOT }, &[1.0], 8.0);
        rounds(&format!("slot {z:?}"), &b, v, &HOME, &[1.0], 3.25, 8.0);
    }
}

#[test]
fn the_round_is_the_same_wherever_the_part_stands_and_at_any_scale() {
    for at in [
        Place {
            turn: 0.6131,
            ..HOME
        },
        Place {
            turn: PI / 2.0,
            ..HOME
        },
        Place { turn: PI, ..HOME },
        Place {
            at: [1e5, -1e5, 1e5],
            ..HOME
        },
        Place {
            scale: 1000.0,
            ..HOME
        },
        Place {
            scale: 0.01,
            turn: 0.6131,
            ..HOME
        },
    ] {
        let (b, v) = part(&at, SLOT, &[1.0], 8.0);
        for r in [2.0, 5.0] {
            rounds(&format!("{at:?}"), &b, v, &at, &[1.0], r, 8.0);
        }
    }
}

#[test]
fn a_part_of_nets_rounds_as_its_planes_do() {
    let (b, v) = part(&HOME, SLOT, &[1.0], 8.0);
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for r in [2.0, 5.0] {
        rounds("nets", &nets, v, &HOME, &[1.0], r, 8.0);
    }
    // the slot's floor holds the ball on nets as on planes
    let shallow = Slot { deep: 0.3, ..SLOT };
    let nets = scx_bodyq::nurbs_twin(&part(&HOME, shallow, &[1.0], 8.0).0, &[]);
    let nets = nets.unwrap().body;
    let e = asked(&nets, feet(&nets, &HOME, &[1.0]), 3.25, Proofs::Prove);
    assert!(matches!(e, Err(InsertError::TooLarge { .. })), "{e:?}");
}

/// A hole or a pin of radius 0.3 in the fill's band goes on through the fill: the fill over its disc,
/// read by strips along the foot, is neither filled twice nor sealed.
#[test]
fn a_hole_or_a_pin_in_the_band_goes_through_the_fill() {
    let (b, v) = part(&HOME, SLOT, &[1.0], 8.0);
    let (r, a) = (3.25_f64, 0.3_f64);
    let h = (r * r - (r - G) * (r - G)).sqrt();
    // the fill over the disc of radius `a` about `m` on a face `far` from the ball's centre, `m` out
    // from the other
    let over = |m: f64, side: f64, far: f64| {
        let n = 20_000;
        (0..n)
            .map(|i| {
                let t = -1.0 + (f64::from(i) + 0.5) * 2.0 / f64::from(n);
                let d = side - (m + a * t);
                2.0 * a * (1.0 - t * t).sqrt() * (far - (r * r - d * d).sqrt()) * 2.0 * a
                    / f64::from(n)
            })
            .sum::<f64>()
    };
    let (floor, wall) = (over(0.75, r, h), over(0.75, h, r));
    let disc = PI * a * a;
    let bore = |at: [f64; 3], axis: [f64; 3], len| cylinder(at, axis, a, len);
    let out = [0.0, 1.0, 0.0];
    for (what, body, before) in [
        (
            "a hole in the floor",
            cut(&b, &bore([4.75, -7.0, 4.0], out, 9.0)),
            v - 7.0 * disc - floor,
        ),
        (
            "a pin on the floor",
            union(&b, &bore([4.75, -1.0, 4.0], out, 6.0)),
            v + 5.0 * disc - floor,
        ),
        (
            "a hole through the rib",
            cut(&b, &bore([-9.0, 0.75, 4.0], [1.0, 0.0, 0.0], 18.0)),
            v - 8.0 * disc - wall,
        ),
    ] {
        let foot = edge_at(&body, [4.0, 0.0, 7.0]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = asked(&body, vec![foot], r, proofs)
                .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"));
            let off = (vol(&done) - before - 8.0 * fill(r)).abs();
            assert!(off < 1e-6, "{what}, {proofs:?}: off by {off:e}");
            sound(what, &done);
        }
    }
}

/// Held higher by the slot's far side or by its floor, the ball does not rest on the near edge:
/// refused as too large, the size it names built, for a slot beside the rib and for one along the whole slab, which leaves a strip.
#[test]
fn a_slot_too_narrow_or_too_shallow_for_the_ball_is_refused() {
    for (wide, deep) in [(1.2, 6.0), (9.0, 0.3)] {
        for (z, top) in [([-1.0, 11.0], 8.0), ([-1.0, 21.0], 20.0)] {
            let (b, v) = part(&HOME, Slot { wide, deep, z }, &[1.0], top);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{wide} wide, {deep} deep, {z:?}, {proofs:?}");
                let ask = |r| asked(&b, feet(&b, &HOME, &[1.0]), r, proofs);
                let Err(InsertError::TooLarge { fits, .. }) = ask(3.25) else {
                    panic!("{what}: not refused as too large");
                };
                assert!(fits > 1.4 && fits < 3.25, "{what}: {fits}");
                let done = ask(fits).unwrap_or_else(|e| panic!("{what}, {fits}: {e}"));
                assert!((vol(&done) - v - top * fill(fits)).abs() < 1e-6, "{what}");
                sound(&what, &done);
            }
        }
    }
}

/// A slot that ends inside the round's length leaves the ball half on the floor, half on the edge.
#[test]
fn a_slot_that_ends_inside_the_round_s_length_is_refused() {
    let (b, _) = part(
        &HOME,
        Slot {
            z: [-1.0, 5.0],
            ..SLOT
        },
        &[1.0],
        8.0,
    );
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(asked(&b, feet(&b, &HOME, &[1.0]), 3.25, proofs).is_err());
    }
}
