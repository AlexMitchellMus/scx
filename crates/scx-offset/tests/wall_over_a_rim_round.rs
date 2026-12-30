// Written for solidcorex. Apache-2.0.
//! A pipe standing on the side of a rounded disc, hollowed outwards (issue 2622). The pipe's wall grows
//! by the thickness on both sides, the flat of the disc's side stays as high as it is, so from a
//! certain wall on the foot of the pipe runs out over the rounds of the rims.
//!
//! What is right is worked out here by quadrature, from the sizes alone: the same shape grown by the wall,
//! less the shape.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::Brep;
use scx_num::fmath::{acos, asin, cos, sin};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, shell};

use crate::issue_walls::issue_kit::{
    BOTH, Kit, Wrong, X, Y, Z, edge_at, face_at, frame, mm, short,
};

/// The disc's radius.
const DISC: f64 = 50.0;
/// Its height, from z = 0 on.
const HIGH: f64 = 40.0;
/// The radius of the rounds on its rims.
const ROUND: f64 = 6.0;
/// Where a pipe ends along y.
const LONG: f64 = 90.0;

/// A pipe of radius `r` along y from (`x`, 0, `z`).
#[derive(Debug, Clone, Copy)]
struct Pipe {
    x: f64,
    z: f64,
    r: f64,
}

/// The issue's own, its foot over both rounds at once: from a wall of 2 on.
const ISSUE: Pipe = Pipe {
    x: 35.0,
    z: 20.0,
    r: 12.0,
};

/// One nearer to the lower rim, its foot over that round alone: from a wall of 1 on.
const LOW: Pipe = Pipe {
    x: 20.0,
    z: 17.0,
    r: 10.0,
};

/// Which rims of the disc are rounded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Rims {
    Both,
    /// The upper one is sharp, for a disc open at its top.
    Lower,
}

impl Rims {
    /// The volume of the disc grown by `w`, by Pappus: under a round a quarter circle about the disc's
    /// radius less the round's. An open top stays where it is.
    fn disc(self, w: f64) -> f64 {
        let (disc, round) = (DISC + w, ROUND + w);
        let flat = disc - round;
        let rim = PI
            * (flat * flat * round
                + 0.5 * PI * flat * round * round
                + 2.0 / 3.0 * round * round * round);
        match self {
            Self::Both => PI * disc * disc * (HIGH - 2.0 * ROUND) + 2.0 * rim,
            Self::Lower => PI * disc * disc * (HIGH - ROUND) + rim,
        }
    }

    /// The heights between which the disc's side is flat, whatever it has grown by.
    fn flat(self) -> [f64; 2] {
        match self {
            Self::Both => [ROUND, HIGH - ROUND],
            Self::Lower => [ROUND, HIGH],
        }
    }

    /// The area at the height `z` of a strip `half` to each side of `x`, from the circle of the disc grown
    /// by `w` to the pipe's end.
    fn strip(self, w: f64, z: f64, x: f64, half: f64) -> f64 {
        let [low, high] = self.flat();
        let (round, off) = (ROUND + w, (low - z).max(z - high).max(0.0));
        let a = DISC - ROUND + (round * round - off * off).max(0.0).sqrt();
        let under = |x: f64| 0.5 * (x * (a * a - x * x).sqrt() + a * a * asin(x / a));
        2.0 * half * LONG - under(x + half) + under(x - half)
    }

    /// The volume of `pipe` outside the disc, both grown by `w`: by the angle in the pipe's section, in
    /// pieces that end where the rounds begin.
    fn outside(self, pipe: Pipe, w: f64) -> f64 {
        let r = pipe.r + w;
        let level = |z: f64| asin(((z - pipe.z) / r).clamp(-1.0, 1.0));
        let [low, high] = self.flat().map(level);
        [[-FRAC_PI_2, low], [low, high], [high, FRAC_PI_2]]
            .map(|ends| {
                simpson(ends, |a| {
                    let half = r * cos(a);
                    self.strip(w, pipe.z + r * sin(a), pipe.x, half) * half
                })
            })
            .iter()
            .sum()
    }

    /// What a wall of `w` round the disc with `pipes` on it takes, their ends open.
    fn wall(self, pipes: &[Pipe], w: f64) -> f64 {
        let whole = |w| self.disc(w) + pipes.iter().map(|&p| self.outside(p, w)).sum::<f64>();
        whole(w) - whole(0.0)
    }
}

/// The integral of `f` between `ends`, by Simpson's rule.
fn simpson([a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let x = a + h * f64::from(i);
            h / 6.0 * (f(x) + 4.0 * f(x + 0.5 * h) + f(x + h))
        })
        .sum()
}

/// The disc with its `rims` rounded, its seam at the angle `seam`.
fn disc(k: Kit, rims: Rims, seam: f64) -> Brep {
    let round = |a: f64| [cos(seam + a), sin(seam + a), 0.0];
    let disc = k.rod(&frame([0.0; 3], Z, round(0.0)), DISC, HIGH);
    let [x, y, _] = round(2.0).map(|c| c * DISC);
    let mut edges = vec![edge_at(&disc, [x, y, 0.0])];
    if rims == Rims::Both {
        edges.push(edge_at(&disc, [x, y, HIGH]));
    }
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(ROUND)),
        section: scx_surface::blend::Section::Circle,
    };
    k.cx(|cx| blend(&disc, &[ask], cx).unwrap().done.body)
}

/// The pipe on its own, from the disc's middle on.
fn rod(k: Kit, pipe: Pipe) -> Brep {
    k.rod(&frame([pipe.x, 0.0, pipe.z], Y, X), pipe.r, LONG)
}

/// `b` hollowed outwards by `wall`, open at the faces through `open`.
fn hollowed(k: Kit, b: &Brep, open: &[[f64; 3]], wall: f64) -> Result<Brep, OffsetError> {
    let open: Vec<_> = open.iter().map(|&at| face_at(b, at)).collect();
    k.cx(|cx| shell(b, &open, mm(wall), Join::Extend, cx).map(|d| d.body))
}

/// The middle of the pipe's end.
fn end(pipe: Pipe) -> [f64; 3] {
    [pipe.x, LONG, pipe.z]
}

/// The table of the issue, so that the quadrature here is held to numbers worked out apart from it.
#[test]
fn the_quadrature_gives_the_issue_s_volumes() {
    for (w, want) in [
        (1.0, 30893.2000),
        (2.0, 63151.5797),
        (2.1, 66452.7243),
        (3.0, 96781.2034),
        (4.0, 131_789.966_8),
    ] {
        let got = Rims::Both.wall(&[ISSUE], w);
        assert!((got - want).abs() < 6e-5, "wall {w}: {got}, not {want}");
    }
}

/// Up to the wall at which the foot reaches the rounds the shell is as it was.
#[test]
fn a_wall_within_the_flat_of_the_side_is_right() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (pipe, walls) in [(ISSUE, [1.0, 1.99, 2.0]), (LOW, [0.5, 0.99, 1.0])] {
            let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, pipe));
            for w in walls {
                let made = hollowed(k, &b, &[end(pipe)], w).map_err(|e| short(&e));
                let want = Rims::Both.wall(&[pipe], w);
                let what = format!("{pipe:?} by {w}");
                wrong.solid((&what, k), made, (want, 1e-5), None);
            }
        }
    }
    wrong.done();
}

/// Past it the foot's edge has left the face it was on. A shell that is given back is the right one, and
/// one that is not is refused with the cause, on the disc's side: its edges cross, or its seam between the
/// foot and a rim is used up. Never is there a shell whose edges cross, wherever the disc's seam is.
#[test]
fn a_wall_past_the_flat_of_the_side_is_right_or_refused_by_name() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (pipe, walls) in [(ISSUE, [2.01, 2.1, 4.0]), (LOW, [1.01, 2.0, 4.0])] {
            // beside the pipe, away from it, and through the middle of its foot
            for seam in [0.0, 2.5, acos(pipe.x / DISC)] {
                let b = k.union(&disc(k, Rims::Both, seam), &rod(k, pipe));
                let side = face_at(&b, [-DISC, 0.0, pipe.z]);
                for w in walls {
                    let what = format!("{pipe:?} by {w}, the seam at {seam}");
                    match hollowed(k, &b, &[end(pipe)], w) {
                        Ok(made) => {
                            let want = Rims::Both.wall(&[pipe], w);
                            wrong.solid((&what, k), Ok(made), (want, 1e-5), None);
                        }
                        Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                            faces,
                            cause: Some(_),
                        })) if faces.contains(&side) => {}
                        Err(e) => wrong.say(&what, k, short(&e)),
                    }
                }
            }
        }
    }
    wrong.done();
}

/// A pipe under the open top of the disc: the rim there is sharp and stays, so past it the pipe's wall
/// would stand over the opening's side with nothing of the disc's behind it. It is refused for the edges
/// that cross, and is right before that.
#[test]
fn a_pipe_grown_past_an_open_rim_is_refused_by_name() {
    let pipe = Pipe {
        x: 20.0,
        z: 27.0,
        r: 9.0,
    };
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.union(&disc(k, Rims::Lower, 0.0), &rod(k, pipe));
        let side = face_at(&b, [-DISC, 0.0, pipe.z]);
        let open = [end(pipe), [-20.0, 0.0, HIGH]];
        let made = hollowed(k, &b, &open, 3.9).map_err(|e| short(&e));
        let want = Rims::Lower.wall(&[pipe], 3.9);
        wrong.solid(("by 3.9", k), made, (want, 1e-5), None);
        for w in [4.1, 6.0] {
            match hollowed(k, &b, &open, w) {
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces,
                    cause: Some(TopologyCause::LoopCrossesItself { face }),
                })) if face == side && faces == [side] => {}
                made => wrong.say(
                    &format!("by {w}"),
                    k,
                    made.map_or_else(|e| short(&e), |_| "a shell".into()),
                ),
            }
        }
    }
    wrong.done();
}
