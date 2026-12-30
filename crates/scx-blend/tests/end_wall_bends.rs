// Written for solidcorex. Apache-2.0.
//! A pocket's floor edge blended between end walls that bend below the blend's top (row `PF12871`): the blend
//! ends on each wall's lower part and, past the bend, on its upper part. Ended on the lower part's plane
//! carried on it stands off the wall, or runs into it, and the body still passes its check.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, extrude_in, frame, mm, polygon, sound, vol, with_cx};

/// Half the pocket's width at its floor, and its depth.
const HALF: f64 = 8.0;
const DEEP: f64 = 9.0;

/// A wall that leans out at the first angle for `short`, measured along the wall itself, not up, then at the second.
#[derive(Clone, Copy)]
struct Wall {
    angles: [f64; 2],
    short: f64,
}

impl Wall {
    const UPRIGHT: Self = Self {
        angles: [90.0; 2],
        short: 1.5,
    };

    fn per_height(self) -> [f64; 2] {
        self.angles.map(|a| {
            let (s, c) = fmath::sin_cos(a.to_radians());
            c / s
        })
    }

    /// Where it bends: out from its foot, and up.
    fn bend(self) -> [f64; 2] {
        let (s, c) = fmath::sin_cos(self.angles[0].to_radians());
        [self.short * c, self.short * s]
    }

    /// How far out it stands at the height `z`.
    fn out(self, z: f64) -> f64 {
        let ([x, up], [low, high]) = (self.bend(), self.per_height());
        if z < up { z * low } else { x + (z - up) * high }
    }

    /// The channel between two such walls, seen along it.
    fn channel(self) -> Vec<[f64; 2]> {
        let mut heights = vec![0.0, DEEP];
        if (self.angles[0] - self.angles[1]).abs() > 0.0 {
            heights.insert(1, self.bend()[1]);
        }
        let right: Vec<_> = heights.iter().map(|&z| [HALF + self.out(z), z]).collect();
        let left = right.iter().rev().map(|&[x, z]| [-x, z]);
        right.iter().copied().chain(left).collect()
    }
}

/// The block 80 x 80 with the pocket between two walls `side` across x and two walls `end` across y.
fn pocket(side: Wall, end: Wall) -> Brep {
    let run = |z, x, wall: Wall| {
        let on = frame([0.0; 3], z, x);
        extrude_in(&on, polygon(&wall.channel()), Vec::new(), -40.0, 40.0)
    };
    let along_y = run([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], side);
    let along_x = run([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], end);
    let both = with_cx(|cx| {
        boolean(&along_y, &along_x, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    cut(
        &block([-40.0, -40.0, -5.0], [80.0, 80.0, DEEP + 5.0]),
        &both,
    )
}

/// The size of the blend, a chamfer's or a round's.
#[derive(Debug, Clone, Copy)]
enum Blend {
    Flat(f64),
    Round(f64),
}

/// What the blend of one floor edge along y adds: at each height the way from its face to the side wall,
/// times the pocket's length there. A quadratic between the heights where a wall bends for a flat; a round,
/// asked only between square faces, is summed over its angle by Simpson's rule.
fn adds(side: Wall, end: Wall, blend: Blend) -> f64 {
    let long = |z: f64| 2.0 * (HALF + end.out(z));
    let simpson = |f: &dyn Fn(f64) -> f64, [a, b]: [f64; 2], n: u32| -> f64 {
        let h = (b - a) / f64::from(n);
        (0..n)
            .map(|i| {
                let l = a + h * f64::from(i);
                h / 6.0 * (f(l) + 4.0 * f(l + 0.5 * h) + f(l + h))
            })
            .sum()
    };
    match blend {
        Blend::Flat(size) => {
            let (s, c) = fmath::sin_cos(side.angles[0].to_radians());
            let top = size * s;
            let at = |z: f64| (side.out(z) + size - (size * c + size) * z / top) * long(z);
            let bend = end.bend()[1].min(top);
            simpson(&at, [0.0, bend], 1) + simpson(&at, [bend, top], 1)
        }
        Blend::Round(r) => {
            // at the angle `t` from the foot on the floor: `r (1 - cos t)` up, `r (1 - sin t)` off the wall
            let at = |t: f64| {
                let (s, c) = fmath::sin_cos(t);
                r * (1.0 - s) * long(r * (1.0 - c)) * r * s
            };
            let bend = fmath::acos((1.0 - end.bend()[1] / r).max(0.0));
            simpson(&at, [0.0, bend], 400) + simpson(&at, [bend, core::f64::consts::FRAC_PI_2], 400)
        }
    }
}

fn blended(body: &Brep, by: Blend, proofs: Proofs) -> Result<Brep, InsertError> {
    let (size, section) = match by {
        Blend::Flat(d) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Blend::Round(r) => (Size::Radius(mm(r)), Section::Circle),
    };
    let ask = BlendAsk {
        edges: vec![edge_at(body, [HALF, 0.0, 0.0])],
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], &mut cx).map(|b| b.done.body)
}

/// The end walls bend above the blend's top, where it is built, or below it: right, or refused. `builds` says
/// for each pair of end angles whether a refusal is a failure.
#[test]
fn a_blend_past_the_bend_of_its_end_walls_is_right_or_refused() {
    let leaning = Wall {
        angles: [80.0, 72.0],
        short: 1.5,
    };
    let upright = Wall::UPRIGHT;
    for (what, side, short, by, builds) in [
        ("above it", upright, 3.0, Blend::Flat(2.5), [true; 3]),
        ("above it", upright, 3.0, Blend::Round(2.5), [true; 3]),
        ("below its top", upright, 1.5, Blend::Flat(2.5), [false; 3]),
        ("below its top", upright, 1.5, Blend::Round(2.5), [false; 3]),
        (
            "far below its top",
            upright,
            1.0,
            Blend::Flat(4.0),
            [false; 3],
        ),
        (
            "far below its top",
            upright,
            1.0,
            Blend::Round(4.0),
            [false; 3],
        ),
        (
            "beside a side that bends higher",
            leaning,
            1.0,
            Blend::Flat(1.4),
            [true, false, true],
        ),
    ] {
        for (angles, builds) in [[80.0, 72.0], [90.0, 60.0], [80.0, 90.0]]
            .into_iter()
            .zip(builds)
        {
            let end = Wall { angles, short };
            let part = pocket(side, end);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{by:?}, bend {what}, {angles:?}, {proofs:?}");
                match blended(&part, by, proofs) {
                    Ok(made) => {
                        let (got, want) = (vol(&made) - vol(&part), adds(side, end, by));
                        assert!((got - want).abs() < 1e-6, "{case}: {got} for {want}");
                        sound(&case, &made);
                    }
                    Err(e) => assert!(!builds, "{case}: {e:?}"),
                }
            }
        }
    }
}
