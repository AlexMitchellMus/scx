// Written for solidcorex. Apache-2.0.
//! Row `PF12152`: rounds along several edges in one request, the last of which ends
//! on a face lower than the round is deep.
//!
//! **A notch's rim** (`PF12152`). A block with a notch in its back, the notch's three walls leaning
//! out by a draft and its two upright inside corners rounded, so that the rim's corners are arcs of
//! ellipses. The block's top is bevelled along the back. A round of the whole rim ends on the bevel
//! at both sides, and where it is deeper than the bevel it goes on over the back face below.
//!
//! The round keeps its section to the part's end, so the volumes are integrals over that section,
//! worked here from the sizes alone ([`rim_volume`]).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::polyhedron;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose middle is nearest `p`.
fn near(b: &Brep, p: Point3) -> EdgeId {
    let far = |e: &scx_brep::Edge<'_>| e.middle().map_or(f64::INFINITY, |m| m.distance(p));
    let e = b.edges().min_by(|x, y| far(x).total_cmp(&far(y))).unwrap();
    assert!(far(&e) < 0.5, "no edge near {p:?}");
    e.id()
}

fn asked(b: &Brep, picks: &[Point3], size: Size) -> BlendAsk {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    BlendAsk {
        edges: picks.iter().map(|p| near(b, *p)).collect(),
        size,
        section,
    }
}

fn blended(b: &Brep, picks: &[Point3], size: Size, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = asked(b, picks, size);
    within(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx)
    })
    .map(|m| m.done.body)
}

/// `b` rounded at `r` along `picks`: clean under a full check, of volume `want` to `off`.
fn rounds(b: &Brep, picks: &[Point3], r: f64, want: f64, off: f64, proofs: Proofs) -> Brep {
    let out = blended(b, picks, Size::Radius(mm(r)), proofs)
        .unwrap_or_else(|e| panic!("{r} under {proofs:?}: {e}"));
    let full = within(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{r} under {proofs:?}: {full:?}");
    let got = vol(&out);
    assert!(
        (got - want).abs() <= off,
        "{r} under {proofs:?}: {got}, not {want}"
    );
    out
}

/// `int_a^b f`, five-point Gauss on `n` pieces.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    const X: [f64; 3] = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664];
    const W: [f64; 3] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let m = a + h * (f64::from(i) + 0.5);
            let at = |x: f64| f(m + x * h / 2.0);
            let pairs = W[1] * (at(X[1]) + at(-X[1])) + W[2] * (at(X[2]) + at(-X[2]));
            (W[0] * at(0.0) + pairs) * h / 2.0
        })
        .sum()
}

/// `int f(w) dw` over the depths `0..deep` of a round of radius `r`, by the angle `w = r - r cos t`,
/// with a break at the depth `at`.
fn over_depth(f: impl Fn(f64) -> f64, r: f64, deep: f64, at: f64) -> f64 {
    let angle = |w: f64| fmath::acos((1.0 - w / r).clamp(-1.0, 1.0));
    let g = |t: f64| f(r * (1.0 - fmath::cos(t))) * r * fmath::sin(t);
    let [k, end] = [angle(at.min(deep)), angle(deep)];
    gauss(g, 0.0, k, 40) + gauss(g, k, end, 40)
}

// ---- a notch's rim

/// The block `140 x 90 x 50`, the notch from `x = 45` to `95` and `y = 55` to the back at `z = 0`, its
/// walls leaning out by `lean` degrees, its inside corners rounded `corner`, and the top bevelled
/// along the back: `run` in, `drop` down.
#[derive(Debug, Clone, Copy)]
struct Notch {
    lean: f64,
    corner: f64,
    run: f64,
    drop: f64,
}

const LONG: f64 = 140.0;
const BACK: f64 = 90.0;
const TOP: f64 = 50.0;
const NOTCH: Notch = Notch {
    lean: 3.0,
    corner: 12.0,
    run: 9.0,
    drop: 3.25,
};

impl Notch {
    fn slope(self) -> f64 {
        let a = self.lean.to_radians();
        fmath::sin(a) / fmath::cos(a)
    }

    /// The leaning corner's round: its unit normals run from one wall's to the other's.
    fn normal(self, q: f64) -> Vec3 {
        let a = self.lean.to_radians();
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let (nx, ny) = (Vec3::new(c, 0.0, s), Vec3::new(0.0, c, s));
        let across = ny - nx * nx.dot(ny);
        nx * fmath::cos(q) + across * (fmath::sin(q) / across.length())
    }

    fn turn(self) -> f64 {
        fmath::acos(self.normal(0.0).dot(Vec3::new(
            0.0,
            fmath::cos(self.lean.to_radians()),
            fmath::sin(self.lean.to_radians()),
        )))
    }

    /// Its axis at height `z`, in from where the two walls meet at `z = 0`, the same along `x` and `y`.
    fn axis(self, z: f64) -> f64 {
        self.corner / fmath::cos(self.lean.to_radians()) - z * self.slope()
    }

    /// The point at height `z` on the cylinder of radius `rho` about that axis, of normal `q`.
    fn on(self, q: f64, z: f64, rho: f64) -> [f64; 2] {
        let n = self.normal(q);
        let a = self.axis(z + rho * n.z);
        [a - rho * n.x, a - rho * n.y]
    }

    fn body(self) -> Brep {
        let out = |z: f64| z * self.slope();
        let level = |z: f64, y: f64| {
            let d = out(z);
            [
                Point3::new(0.0, 0.0, z),
                Point3::new(LONG, 0.0, z),
                Point3::new(LONG, y, z),
                Point3::new(95.0 + d, y, z),
                Point3::new(95.0 + d, 55.0 - d, z),
                Point3::new(45.0 - d, 55.0 - d, z),
                Point3::new(45.0 - d, y, z),
                Point3::new(0.0, y, z),
            ]
        };
        let mut at = level(0.0, BACK).to_vec();
        at.extend(level(TOP, BACK - self.run));
        let mid = level(TOP - self.drop, BACK);
        at.extend([mid[2], mid[3], mid[6], mid[7]]);
        let rings: [&[usize]; 12] = [
            &[7, 6, 5, 4, 3, 2, 1, 0],
            &[8, 9, 10, 11, 12, 13, 14, 15],
            &[0, 1, 9, 8],
            &[1, 2, 16, 10, 9],
            &[2, 3, 17, 16],
            &[16, 17, 11, 10],
            &[3, 4, 12, 11, 17],
            &[4, 5, 13, 12],
            &[5, 6, 18, 14, 13],
            &[6, 7, 19, 18],
            &[18, 19, 15, 14],
            &[7, 0, 8, 15, 19],
        ];
        let doc = Document::default();
        let block = polyhedron(&at, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let d = out(TOP / 2.0);
        let uprights = [
            Point3::new(45.0 - d, 55.0 - d, TOP / 2.0),
            Point3::new(95.0 + d, 55.0 - d, TOP / 2.0),
        ];
        blended(
            &block,
            &uprights,
            Size::Radius(mm(self.corner)),
            Proofs::Prove,
        )
        .unwrap()
    }

    /// The middles of the rim's five edges, from the left side round to the right.
    fn rim(self) -> [Point3; 5] {
        let d = TOP * self.slope();
        let c = self.on(self.turn() / 2.0, TOP, self.corner)[0];
        let start = 55.0 + self.on(0.0, TOP, self.corner)[1];
        let half = f64::midpoint(start, BACK - self.run);
        [
            Point3::new(45.0 - d, half, TOP),
            Point3::new(45.0 + c, 55.0 + c, TOP),
            Point3::new(70.0, 55.0 - d, TOP),
            Point3::new(95.0 - c, 55.0 + c, TOP),
            Point3::new(95.0 + d, half, TOP),
        ]
    }

    /// What a round of radius `r` takes along the whole rim.
    ///
    /// Beside a straight wall its section is the same all along: at the depth `w` it is `wide(w)` across,
    /// from the leaning wall to the ball's arc, down to the ball's foot `r (1 - sin lean)`. Along the back it
    /// runs between the corners, along each side to the bevel's plane, `run (1 - w / drop)` short of the back
    /// face, or to that face where `w` is deeper than the bevel. At a corner the ball's centre runs on the
    /// ellipse the round's cylinder, grown by `r`, cuts at the height `TOP - r`. In the upright plane across that
    /// path, what is taken lies between the ball and the notch, and a piece `s` out from the path is
    /// carried `1 - s k` as far as the centre, `k` the path's curvature.
    fn taken(self, r: f64) -> f64 {
        let a = self.lean.to_radians();
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let arc = |w: f64| (r * r - (r - w) * (r - w)).max(0.0).sqrt();
        let wide = |w: f64| r * (1.0 - sin) / cos - arc(w) + w * self.slope();
        let deep = r * (1.0 - sin);
        let (high, grown) = (TOP - r, self.corner + r);
        let begin = self.on(0.0, high, grown)[1];
        let side = |w: f64| BACK - (self.run * (1.0 - w / self.drop)).max(0.0) - 55.0 - begin;
        let straight = over_depth(
            |w| wide(w) * (50.0 - 2.0 * begin + 2.0 * side(w)),
            r,
            deep,
            self.drop,
        );
        // the level direction out of the material at `q`
        let level = |q: f64| {
            let n = self.normal(q);
            let l = (n.x * n.x + n.y * n.y).sqrt();
            [n.x / l, n.y / l]
        };
        let axis = Vec3::new(-self.slope(), -self.slope(), 1.0);
        let axis = axis / axis.length();
        // how far from `c` along `m` the corner's cylinder is, at the height `z`
        let round = |c: [f64; 2], m: [f64; 2], z: f64| {
            let o = self.axis(z);
            let square = |v: Vec3| v - axis * v.dot(axis);
            let p = square(Vec3::new(c[0] - o, c[1] - o, 0.0));
            let v = square(Vec3::new(m[0], m[1], 0.0));
            let (aa, b, c) = (v.dot(v), p.dot(v), p.dot(p) - self.corner * self.corner);
            (-b - (b * b - aa * c).sqrt()) / aa
        };
        // and how far the notch is: past the line where the cylinder touches a wall, that wall
        let touch = |z: f64| self.on(0.0, z, self.corner)[1];
        let reach = |c: [f64; 2], m: [f64; 2], z: f64| {
            let wall = |k: usize| {
                let s = (-z * self.slope() - c[k]) / m[k];
                (m[k] > 1e-9 && c[1 - k] + s * m[1 - k] >= touch(z)).then_some(s)
            };
            wall(0)
                .or_else(|| wall(1))
                .unwrap_or_else(|| round(c, m, z))
        };
        // the corner's cylinder leans, so lower down it touches the wall past the corner's end
        let beside = |t: f64| {
            let z = TOP - r * (1.0 - fmath::cos(t));
            let x = self.on(0.0, high, grown)[0];
            let over = |y: f64| round([x, y], [1.0, 0.0], z) + z * self.slope() + x;
            let extra = gauss(over, begin, touch(z).max(begin), 3);
            extra * r * fmath::sin(t)
        };
        let beside = gauss(beside, 0.0, fmath::acos(sin), 200);
        let h = 1e-5;
        let bend = |q: f64| {
            let [c0, c, c1] = [q - h, q, q + h].map(|q| self.on(q, high, grown));
            let [m0, m, m1] = [q - h, q, q + h].map(level);
            let step = |a: [f64; 2], b: [f64; 2]| {
                let d = [b[0] - a[0], b[1] - a[1]];
                (d[0] * d[0] + d[1] * d[1]).sqrt() / (2.0 * h)
            };
            let (along, turned) = (step(c0, c1), step(m0, m1));
            let section = |t: f64| {
                let w = r * (1.0 - fmath::cos(t));
                let (near, far) = (r * fmath::sin(t), reach(c, m, TOP - w));
                ((far - near) * along - (far * far - near * near) / 2.0 * turned)
                    * r
                    * fmath::sin(t)
            };
            gauss(section, 0.0, fmath::acos(self.normal(q).z), 40)
        };
        straight + 2.0 * (beside + gauss(bend, 0.0, self.turn(), 40))
    }
}

/// The volume of `n`'s part with a round of radius `r` along the whole rim.
fn rim_volume(n: Notch, r: f64) -> f64 {
    vol(&n.body()) - n.taken(r)
}

/// Rounds shallower and deeper than the bevel, the draft, the corner and the bevel each changed. A round
/// deeper than the bevel was refused (`blend_unrolled`).
#[test]
fn a_leaning_notchs_rim_is_rounded_past_the_bevel_behind_it() {
    let bends = [
        NOTCH,
        Notch { lean: 1.0, ..NOTCH },
        Notch { lean: 8.0, ..NOTCH },
        Notch {
            corner: 7.0,
            ..NOTCH
        },
        Notch {
            run: 3.0,
            drop: 3.0,
            ..NOTCH
        },
    ];
    for n in bends {
        let body = n.body();
        for r in [2.5, 4.0, 5.5] {
            rounds(&body, &n.rim(), r, rim_volume(n, r), 1e-3, Proofs::Sample);
        }
    }
}

/// The answer does not depend on the order of the picks, nor on the proofs.
#[test]
fn a_leaning_notchs_rim_is_one_blend_in_any_order() {
    let (body, want) = (NOTCH.body(), rim_volume(NOTCH, 4.0));
    let mut picks = NOTCH.rim();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        rounds(&body, &picks, 4.0, want, 1e-3, proofs);
        picks.reverse();
        rounds(&body, &picks, 4.0, want, 1e-3, proofs);
        picks.rotate_left(2);
        rounds(&body, &picks, 4.0, want, 1e-3, proofs);
    }
}
