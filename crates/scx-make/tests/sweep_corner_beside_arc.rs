// Written for solidcorex. Apache-2.0.
//! A sweep through a sharp corner between a line and an arc, or two arcs, keeps what lies
//! inside the corner (PF10913, the pin's #40620): its two runs meet where they are equally far
//! from the path's two sides, not on the plane that halves the corner.
//!
//! Truth, from no kernel code: a profile point `d` inside the path runs on the path moved `d`
//! square to itself, from the last place that is no nearer the other side of a corner than its
//! own, found by bisection on the distances; on the outside it goes on `d tan(turn / 2)`
//! straight past the corner. The volume is that length integrated over the profile.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_check::Scope;
use scx_make::{MakeError, Path, PathFrame, Piece, sweep};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// `warnings`, a sweep's along `path`, name as cut on its plane (`CornerCutFlat`) every corner
/// beside an arc that bends out of the corner's plane, but one kept whole (`CornerNotMitred`),
/// and no other corner.
#[track_caller]
pub(crate) fn assert_cut_flat(path: &Path, warnings: &[Warning]) {
    let joints: Vec<_> = path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
    let mut corners: Vec<_> = (1..joints.len())
        .filter_map(|i| {
            let c = joints[i].1?;
            Some((c.from, c.to, joints[i - 1].0, joints[i].0))
        })
        .collect();
    let (first, last) = (joints[0].0, joints[joints.len() - 1].0);
    if path.is_closed(Resolution::DEFAULT) {
        let (from, to) = (last.tangents().unwrap().1, first.tangents().unwrap().0);
        if (from.as_vec() - to.as_vec()).length() > 1e-6 {
            corners.push((from, to, last, first));
        }
    }
    let tilted = corners.iter().map(|(from, to, before, after)| {
        let normal = from.as_vec().cross(to.as_vec()).normalized().unwrap();
        [before, after].iter().any(|p| match **p {
            Piece::Arc {
                centre,
                axis,
                start,
                ..
            } => axis.as_vec().cross(normal.as_vec()).length() * (start - centre).length() > 1e-5,
            _ => false,
        })
    });
    let mut tilted: Vec<usize> = tilted
        .enumerate()
        .filter_map(|(k, t)| t.then_some(k))
        .collect();
    let (mut flat, mut kept) = (Vec::new(), Vec::new());
    for w in warnings {
        match w.kind {
            WarningKind::CornerCutFlat { corner } => flat.push(corner),
            WarningKind::CornerNotMitred { corner } => kept.push(corner),
            _ => {}
        }
    }
    tilted.retain(|c| !kept.contains(c));
    assert_eq!(
        flat, tilted,
        "corners cut on their plane, {kept:?} kept whole"
    );
}

/// A path drawn in the plane from the origin along `+x`; angles are positive to the left.
#[derive(Clone, Copy, Debug)]
enum Go {
    Line(f64),
    /// Radius and turn.
    Arc(f64, f64),
    Corner(f64),
}

/// A drawn piece: its start, its direction there, its length and its signed curvature.
#[derive(Clone, Copy)]
struct Bit {
    at: [f64; 2],
    way: f64,
    length: f64,
    bend: f64,
}

impl Bit {
    /// The place `s` along it moved `d` to the left, and the direction there.
    fn place(&self, s: f64, d: f64) -> ([f64; 2], f64) {
        let way = self.way + s * self.bend;
        let (sin, cos) = fmath::sin_cos(way);
        let (sin0, cos0) = fmath::sin_cos(self.way);
        let on = if self.bend == 0.0 {
            [self.at[0] + s * cos0, self.at[1] + s * sin0]
        } else {
            let r = 1.0 / self.bend;
            [self.at[0] + r * (sin - sin0), self.at[1] - r * (cos - cos0)]
        };
        ([on[0] - d * sin, on[1] + d * cos], way)
    }

    /// How far `q` is from it.
    fn distance(&self, q: [f64; 2]) -> f64 {
        self.near(q).0
    }

    /// [`Bit::distance`], and how far along it the nearest place lies, not held to its ends.
    fn near(&self, q: [f64; 2]) -> (f64, f64) {
        let (sin, cos) = fmath::sin_cos(self.way);
        let v = [q[0] - self.at[0], q[1] - self.at[1]];
        let s = if self.bend == 0.0 {
            v[0] * cos + v[1] * sin
        } else {
            // the angle from the start's spoke to the point's, along the way it turns
            let r = 1.0 / self.bend;
            let spoke = [r * sin, -r * cos];
            let to = [v[0] + r * sin, v[1] - r * cos];
            let turn = fmath::atan2(
                spoke[0] * to[1] - spoke[1] * to[0],
                spoke[0] * to[0] + spoke[1] * to[1],
            ) * self.bend.signum();
            let whole = self.length * self.bend.abs();
            // off the arc the nearer end, halfway round what is left
            let turn = if turn < 0.0 && turn + 2.0 * PI < PI + 0.5 * whole {
                turn + 2.0 * PI
            } else {
                turn
            };
            turn / self.bend.abs()
        };
        let (p, _) = self.place(s.clamp(0.0, self.length), 0.0);
        (fmath::hypot(q[0] - p[0], q[1] - p[1]), s)
    }
}

/// The smooth sides of `path`, each with the corner before it and after it (its turn), the way
/// round a closed one.
fn sides(path: &[Go], closed: bool) -> Vec<(f64, Vec<Bit>, f64)> {
    let (mut at, mut way) = ([0.0, 0.0], 0.0);
    let mut out: Vec<(f64, Vec<Bit>, f64)> = vec![(0.0, Vec::new(), 0.0)];
    for go in path {
        let (length, bend) = match *go {
            Go::Corner(t) => {
                out.last_mut().unwrap().2 = t;
                out.push((t, Vec::new(), 0.0));
                way += t;
                continue;
            }
            Go::Line(l) => (l, 0.0),
            Go::Arc(r, t) => (r * t.abs(), t.signum() / r),
        };
        let bit = Bit {
            at,
            way,
            length,
            bend,
        };
        out.last_mut().unwrap().1.push(bit);
        (at, way) = bit.place(length, 0.0);
    }
    if closed {
        assert!(fmath::hypot(at[0], at[1]) < 1e-9, "the path closes");
        // it ends with the corner at its start
        let last = out.pop().unwrap();
        assert!(last.1.is_empty());
        out[0].0 = last.0;
    }
    out
}

/// How long the curve `d` to the left of the path is.
fn moved(sides: &[(f64, Vec<Bit>, f64)], closed: bool, d: f64) -> f64 {
    let n = sides.len();
    let mut all = 0.0;
    for (k, (before, bits, after)) in sides.iter().enumerate() {
        let lengths: Vec<f64> = bits.iter().map(|b| b.length * (1.0 - d * b.bend)).collect();
        let total: f64 = lengths.iter().sum();
        let place = |mut s: f64| {
            for (i, (b, l)) in bits.iter().zip(&lengths).enumerate() {
                if s < 0.0 && i == 0 {
                    // straight on before its start
                    let (p, way) = b.place(0.0, d);
                    let (sin, cos) = fmath::sin_cos(way);
                    return [p[0] + s * cos, p[1] + s * sin];
                }
                if s <= *l {
                    return b.place(s / (1.0 - d * b.bend), d).0;
                }
                s -= l;
            }
            let (p, way) = bits.last().unwrap().place(bits.last().unwrap().length, d);
            let (sin, cos) = fmath::sin_cos(way);
            [p[0] + s * cos, p[1] + s * sin]
        };
        // outside a corner it goes straight on to the plane that halves it
        let on = |turn: f64| {
            let inside = d * turn.signum();
            if turn == 0.0 || inside >= 0.0 {
                0.0
            } else {
                d.abs() * fmath::tan(0.5 * turn.abs())
            }
        };
        let mut left = total + on(*before) + on(*after);
        for (turn, other, from_end, reach) in [
            (
                *before,
                &sides[(k + n - 1) % n].1,
                false,
                total + on(*after),
            ),
            (*after, &sides[(k + 1) % n].1, true, total + on(*before)),
        ] {
            let inside = d * turn.signum();
            if turn == 0.0 || inside <= 0.0 {
                continue;
            }
            // the other side is swept straight on past its far end, but where the path ends
            // there: beside nothing
            let open = !closed && (if from_end { k + 2 == n } else { k == 1 });
            let far = if from_end {
                let l = other.last().unwrap();
                let (at, way) = l.place(l.length, 0.0);
                Bit {
                    at,
                    way,
                    length: 1e4,
                    bend: 0.0,
                }
            } else {
                let f = other[0];
                Bit {
                    at: f.at,
                    way: f.way + PI,
                    length: 1e4,
                    bend: 0.0,
                }
            };
            let nearer = |s: f64| {
                let q = place(if from_end { total - s } else { s });
                let far_bit = if from_end { other.len() - 1 } else { 0 };
                let to = other.iter().enumerate().map(|(i, b)| {
                    let (off, s) = b.near(q);
                    let gone = if from_end { s > b.length } else { s < 0.0 };
                    if open && i == far_bit && gone {
                        f64::INFINITY
                    } else {
                        off
                    }
                });
                let past = if open { f64::INFINITY } else { far.distance(q) };
                to.fold(past, f64::min) < inside * (1.0 - 1e-13)
            };
            let steps = 256;
            let first = (1..=steps).find(|&i| !nearer(reach * f64::from(i) / f64::from(steps)));
            left -= first.map_or(reach, |i| {
                let mut lo = reach * f64::from(i - 1) / f64::from(steps);
                let mut hi = reach * f64::from(i) / f64::from(steps);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if nearer(mid) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                hi
            });
        }
        all += left.max(0.0);
    }
    all
}

/// The integral of `f` over `[a, b]` by Simpson's rule, halved where two halves say otherwise.
fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    fn half(
        f: &dyn Fn(f64) -> f64,
        [a, b]: [f64; 2],
        [fa, fm, fb]: [f64; 3],
        whole: f64,
        tol: f64,
        deep: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (fl, fr) = (f(0.5 * (a + m)), f(0.5 * (m + b)));
        let h = (b - a) / 12.0;
        let (l, r) = (h * (fa + 4.0 * fl + fm), h * (fm + 4.0 * fr + fb));
        let off = l + r - whole;
        if deep == 0 || off.abs() <= 15.0 * tol {
            return l + r + off / 15.0;
        }
        half(f, [a, m], [fa, fl, fm], l, 0.5 * tol, deep - 1)
            + half(f, [m, b], [fm, fr, fb], r, 0.5 * tol, deep - 1)
    }
    // eighths, so a kink in the middle is not missed
    (0..8)
        .map(|i| {
            let at = |i: i32| a + (b - a) * f64::from(i) / 8.0;
            let (a, b) = (at(i), at(i + 1));
            let v = [f(a), f(0.5 * (a + b)), f(b)];
            let whole = (b - a) / 6.0 * (v[0] + 4.0 * v[1] + v[2]);
            half(f, [a, b], v, whole, 1e-8, 26)
        })
        .sum()
}

/// A profile: `x` to the left of the path, `y` up.
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// From, to, height.
    Bar(f64, f64, f64),
    /// Centre, outer and inner radius (0 for a rod).
    Tube(f64, f64, f64),
    /// A polygon and its holes.
    Poly(&'static [[f64; 2]], &'static [&'static [[f64; 2]]]),
}

impl Shape {
    fn region(self, res: Resolution) -> Region {
        let q = Point2::new;
        match self {
            Self::Bar(a, b, h) => {
                let c = [q(a, 0.0), q(b, 0.0), q(b, h), q(a, h)];
                let segs = (0..4)
                    .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                    .collect();
                Region::new(segs, vec![], res).unwrap()
            }
            Self::Poly(outer, holes) => {
                let ring = |c: &[[f64; 2]]| {
                    (0..c.len())
                        .map(|i| {
                            let (a, b) = (c[i], c[(i + 1) % c.len()]);
                            Segment::line(q(a[0], a[1]), q(b[0], b[1]))
                        })
                        .collect::<Vec<_>>()
                };
                Region::new(ring(outer), holes.iter().map(|h| ring(h)).collect(), res).unwrap()
            }
            Self::Tube(c, outer, inner) => {
                let ring = |r: f64| {
                    let (a, b) = (q(c + r, 0.0), q(c - r, 0.0));
                    vec![
                        Segment::arc(q(c, 0.0), a, b, Sense::Forward),
                        Segment::arc(q(c, 0.0), b, a, Sense::Forward),
                    ]
                };
                let holes = if inner > 0.0 {
                    vec![ring(inner)]
                } else {
                    vec![]
                };
                Region::new(ring(outer), holes, res).unwrap()
            }
        }
    }

    fn volume(self, length: &dyn Fn(f64) -> f64) -> f64 {
        match self {
            Self::Bar(a, b, h) => {
                // the path itself is a kink
                let at = 0.0f64.clamp(a, b);
                h * (integral(length, a, at) + integral(length, at, b))
            }
            Self::Poly(outer, holes) => {
                // between two vertices the width is straight in the level
                let ring = |c: &[[f64; 2]]| {
                    let mut stops: Vec<f64> = c.iter().map(|p| p[0]).chain([0.0]).collect();
                    stops.sort_by(f64::total_cmp);
                    let (lo, hi) = c
                        .iter()
                        .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p[0]), h.max(p[0])));
                    stops
                        .windows(2)
                        .filter(|w| w[1] - w[0] > 1e-12 && w[0] >= lo && w[1] <= hi)
                        .map(|w| {
                            let wide = |d: f64| {
                                (0..c.len())
                                    .map(|i| {
                                        let (a, b) = (c[i], c[(i + 1) % c.len()]);
                                        if (a[0] < d) == (b[0] < d) {
                                            return 0.0;
                                        }
                                        let y = a[1] + (b[1] - a[1]) * (d - a[0]) / (b[0] - a[0]);
                                        if a[0] < b[0] { -y } else { y }
                                    })
                                    .sum::<f64>()
                                    .abs()
                            };
                            let (p, q) = (w[0], w[1]);
                            let (l, r) = (0.75 * p + 0.25 * q, 0.25 * p + 0.75 * q);
                            let (wl, wr) = (wide(l), wide(r));
                            let at = |d: f64| wl + (wr - wl) * (d - l) / (r - l);
                            integral(&|d| at(d) * length(d), p, q)
                        })
                        .sum::<f64>()
                };
                ring(outer) - holes.iter().map(|h| ring(h)).sum::<f64>()
            }
            Self::Tube(c, outer, inner) => {
                let disc = |r: f64| {
                    let f = |t: f64| {
                        let (sin, cos) = fmath::sin_cos(t);
                        2.0 * r * r * cos * cos * length(c + r * sin)
                    };
                    let at = fmath::asin((-c / r).clamp(-1.0, 1.0));
                    integral(&f, -FRAC_PI_2, at) + integral(&f, at, FRAC_PI_2)
                };
                disc(outer) - if inner > 0.0 { disc(inner) } else { 0.0 }
            }
        }
    }
}

struct Built {
    volume: f64,
    /// What the full check says, empty where it is clean.
    found: String,
}

fn built(path: &[Go], closed: bool, shape: Shape, proofs: Proofs) -> Result<Built, MakeError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bits: Vec<Bit> = sides(path, closed).into_iter().flat_map(|s| s.1).collect();
    let on = |q: [f64; 2]| Point3::new(q[0], q[1], 0.0);
    let pieces: Vec<Piece> = bits
        .iter()
        .enumerate()
        .map(|(k, b)| {
            let to = match bits.get(k + 1) {
                Some(next) => next.at,
                None if closed => [0.0, 0.0],
                None => b.place(b.length, 0.0).0,
            };
            if b.bend == 0.0 {
                Piece::Line {
                    from: on(b.at),
                    to: on(to),
                }
            } else {
                Piece::Arc {
                    centre: on(b.place(0.0, 1.0 / b.bend).0),
                    axis: if b.bend > 0.0 {
                        UnitVec3::Z
                    } else {
                        -UnitVec3::Z
                    },
                    start: on(b.at),
                    angle: b.length * b.bend.abs(),
                }
            }
        })
        .collect();
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let made = sweep(
        &shape.region(doc.resolution()),
        &plane,
        &path,
        &PathFrame::Shaped(scx_make::Shape::PLAIN),
        cx,
    )?;
    let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-9).unwrap());
    let mass = scx_mass::mass(
        &made.body,
        &spec,
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Ok(Built {
        volume: mass.volume,
        found: if found.is_clean() {
            String::new()
        } else {
            format!("{:?}", found.list)
        },
    })
}

fn truth(path: &[Go], closed: bool, shape: Shape) -> f64 {
    let sides = sides(path, closed);
    shape.volume(&|d| moved(&sides, closed, d))
}

/// A half disc of radius `r` closed by its diameter.
fn half_disc(r: f64) -> Vec<Go> {
    let c = Go::Corner(FRAC_PI_2);
    vec![Go::Line(2.0 * r), c, Go::Arc(r, PI), c]
}

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// A sheet 1e-4 high with a tongue on it 0.001 wide and 1 high, from 0.499 inside the path on.
const TONGUE: Shape = Shape::Poly(
    &[
        [0.0, 0.0],
        [0.5, 0.0],
        [0.5, 1.0],
        [0.499, 1.0],
        [0.499, 1e-4],
        [0.0, 1e-4],
    ],
    &[],
);

/// A bar from -7 to 0 with a bore along it.
const HOLLOW: Shape = Shape::Poly(
    &[[-7.0, 0.0], [0.0, 0.0], [0.0, 3.0], [-7.0, 3.0]],
    &[&[[-6.0, 0.5], [-6.0, 2.5], [-1.0, 2.5], [-1.0, 0.5]]],
);

/// The profile reaches inside a corner beside an arc: a sweep cut on the plane there was short
/// (a half disc of radius 30 under a bar 14 wide by 2 % of its volume) without a word. It is
/// refused by the corner's name, whatever the profile and the way the arc bends.
#[test]
fn a_corner_whose_walls_meet_on_a_curve_is_refused_by_name() {
    let c = Go::Corner(FRAC_PI_2);
    let bar = Shape::Bar(0.0, 14.0, 3.0);
    for proofs in MODES {
        for (path, closed, shape, at) in [
            (half_disc(30.0), true, bar, None),
            (half_disc(30.0), true, Shape::Bar(-4.0, 14.0, 3.0), None),
            (
                vec![Go::Line(24.0), c, Go::Arc(33.0, -1.4)],
                false,
                Shape::Bar(0.0, 9.0, 4.0),
                Some(0),
            ),
            (
                vec![Go::Arc(33.0, 1.1), c, Go::Arc(47.0, 0.9)],
                false,
                Shape::Tube(0.0, 6.0, 5.0),
                Some(0),
            ),
            // the little there is of the profile at the level that loses the most: 7.3e-5 of 2.1
            (
                vec![Go::Line(2000.0), c, Go::Arc(2.0, FRAC_PI_2)],
                false,
                TONGUE,
                Some(0),
            ),
            (
                vec![Go::Arc(2.0, FRAC_PI_2), c, Go::Line(2000.0)],
                false,
                TONGUE,
                Some(0),
            ),
            // a side shorter than its mitre, then the other way
            (
                vec![
                    Go::Arc(90.0, 0.4),
                    c,
                    Go::Line(4.0),
                    Go::Corner(-FRAC_PI_2),
                    Go::Line(25.0),
                ],
                false,
                Shape::Bar(5.0, 9.0, 3.0),
                Some(0),
            ),
        ] {
            match built(&path, closed, shape, proofs) {
                Err(MakeError::Unsupported(scx_make::Unsupported::CornerCurved { corner })) => {
                    assert!(
                        at.is_none_or(|at| at == corner),
                        "{proofs:?} {path:?}: {corner}"
                    );
                }
                other => panic!(
                    "{proofs:?} {path:?} {shape:?}: {:?}, truth {}",
                    other.map(|b| b.volume),
                    truth(&path, closed, shape)
                ),
            }
        }
    }
}

/// An arc that turns back past the plane halving the corner: the cut there takes its end off
/// (R 40 beside a line at 175 degrees, by 1.6e-3 of the volume). At 120
/// degrees the cut does not reach so far round the same arc, and it is built.
#[test]
fn an_arc_that_turns_back_behind_the_corner_is_refused_by_name() {
    let outside = Shape::Bar(-3.0, 0.0, 1.5);
    let path = |deg: f64| {
        let c = Go::Corner(deg.to_radians());
        vec![Go::Line(20.0), c, Go::Arc(40.0, 1.2)]
    };
    for proofs in MODES {
        assert!(
            matches!(
                built(&path(175.0), false, outside, proofs),
                Err(MakeError::Unsupported(
                    scx_make::Unsupported::CornerCurved { corner: 0 }
                ))
            ),
            "{proofs:?}"
        );
        let b = built(&path(120.0), false, outside, proofs).unwrap();
        let want = truth(&path(120.0), false, outside);
        assert_eq!(b.found, "", "{proofs:?}");
        assert!(
            (b.volume - want).abs() < 1e-8 * want,
            "{proofs:?}: {} for {want}",
            b.volume
        );
    }
}

/// What the flat cut builds right is built as before: the profile outside the corner, arcs that
/// mirror each other in the plane, corners between lines away from an arc, and a bar from the
/// path in whose short side ends inside the mitre: what is cut from either run lies in the other.
#[test]
fn a_corner_whose_walls_meet_on_the_plane_is_built() {
    let c = Go::Corner(FRAC_PI_2);
    let outside = Shape::Bar(-7.0, 0.0, 3.0);
    let across = Shape::Bar(-4.0, 6.0, 3.0);
    for proofs in MODES {
        for (path, closed, shape) in [
            (half_disc(30.0), true, outside),
            (vec![Go::Line(24.0), c, Go::Arc(33.0, 1.1)], false, outside),
            (vec![Go::Line(24.0), c, Go::Arc(33.0, 1.1)], false, HOLLOW),
            (
                vec![Go::Arc(33.0, 1.1), c, Go::Arc(33.0, 1.1)],
                false,
                Shape::Tube(0.0, 6.0, 5.0),
            ),
            (vec![Go::Line(24.0), c, Go::Arc(33.0, -1.4)], false, outside),
            (
                vec![Go::Arc(33.0, 1.1), c, Go::Arc(33.0, 1.1)],
                false,
                across,
            ),
            (
                vec![Go::Arc(33.0, -0.8), c, Go::Arc(33.0, -0.8)],
                false,
                across,
            ),
            (
                vec![Go::Line(24.0), c, Go::Line(18.0), Go::Arc(33.0, 0.7)],
                false,
                across,
            ),
            (
                vec![Go::Line(15.0), c, Go::Line(0.5), Go::Arc(8.0, 1.2)],
                false,
                Shape::Bar(0.0, 2.0, 1.5),
            ),
        ] {
            let b = built(&path, closed, shape, proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} {path:?} {shape:?}: {e}"));
            assert_eq!(b.found, "", "{proofs:?} {path:?}");
            let want = truth(&path, closed, shape);
            assert!(
                (b.volume - want).abs() < 1e-8 * want,
                "{proofs:?} {path:?} {shape:?}: {} for {want}",
                b.volume
            );
        }
    }
}

/// The reference itself, against closed forms: a half disc of radius `r` moved `d` in is the
/// line `y = d` and an arc of radius `r - d`, which cross `sqrt((r - d)^2 - d^2)` either side.
#[test]
fn the_reference_is_the_half_disc_s_closed_form() {
    let (r, w, h) = (30.0f64, 14.0f64, 3.0f64);
    let left = {
        let (q, d) = (r - w, w);
        let x = ((q - d) * (q + d)).sqrt();
        q * q * fmath::acos(d / q) - d * x
    };
    let want = h * (FRAC_PI_2 * r * r - left);
    let got = truth(&half_disc(r), true, Shape::Bar(0.0, w, h));
    assert!((got - want).abs() < 1e-6 * want, "{got} for {want}");
}
