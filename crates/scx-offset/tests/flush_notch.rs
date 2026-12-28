// Written for solidcorex. Apache-2.0.
//! Closed shells at a corner of four faces with one edge unlike the other three (row `PF11003`, the
//! notch beside the side in the lab's `acid_3_padded_block`): a blind notch whose wall comes flush
//! with a block's side, so that the side, the front, the notch's floor and its wall meet in one
//! corner. Moved, the floor and the side meet in a new edge. The truth is worked out from the
//! dimensions.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Class, Scope, check};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;

use crate::sc_b11::{
    block, cut, cylinder, extrude_in, frame, mm, polygon, solid_shells, union, vol, with_cx,
};

/// The block, `L` by `L` by `H`, and its notch: radius `R`, from the top down to `FLOOR`.
const L: f64 = 20.0;
const H: f64 = 10.0;
const FLOOR: f64 = 6.0;
const R: f64 = 1.5;
/// How far the bigger block stands round the hole in [`Part::Hole`].
const ROUND: f64 = 7.0;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Part {
    /// The notch a half bore, its wall tangent to the side: three edges convex, one concave.
    Bore,
    /// The notch at the block's other side.
    Right,
    /// The block with the bored notch as a hole in a bigger one: three edges concave, one convex.
    Hole,
    /// The notch a wedge, its wall leaning out from the block's upright edge; a bore stands beside
    /// it, so that the block is not all planes.
    Wedge,
}

/// Where a body stands: turned about z and leant by the same angle, `away` from the origin.
#[derive(Clone, Copy)]
struct Place {
    turn: f64,
    away: f64,
}

const HERE: Place = Place {
    turn: 0.0,
    away: 0.0,
};

impl Place {
    fn at(self, [x, y, z]: [f64; 3]) -> Frame {
        let (s, c) = fmath::sin_cos(self.turn.to_radians());
        let (ex, ey, ez) = ([c, s, 0.0], [-s * c, c * c, s], [s * s, -c * s, c]);
        let p = [0, 1, 2].map(|i| x * ex[i] + y * ey[i] + z * ez[i]);
        frame([p[0] + self.away, p[1] + 0.5 * self.away, p[2]], ez, ex)
    }

    fn block(self, corner: [f64; 3], size: [f64; 3]) -> Brep {
        with_cx(|cx| {
            scx_make::block(&self.at(corner), size.map(mm), cx)
                .unwrap()
                .body
        })
    }

    fn bore(self, base: [f64; 3], r: f64, h: f64) -> Brep {
        with_cx(|cx| {
            scx_make::cylinder(&self.at(base), mm(r), mm(h), cx)
                .unwrap()
                .body
        })
    }
}

/// `part` with its notch `clear` of the side.
fn body(part: Part, clear: f64, on: Place) -> Brep {
    let whole = on.block([0.0; 3], [L, L, H]);
    match part {
        Part::Bore => cut(&whole, &on.bore([R + clear, 0.0, FLOOR], R, H)),
        Part::Right => cut(&whole, &on.bore([L - R - clear, 0.0, FLOOR], R, H)),
        Part::Hole => {
            let big = on.block(
                [-ROUND; 3],
                [L + 2.0 * ROUND, L + 2.0 * ROUND, H + 2.0 * ROUND],
            );
            cut(&big, &body(Part::Bore, clear, on))
        }
        Part::Wedge => {
            let wedge = polygon(&[[clear, 0.0], [4.0, -3.0], [8.0, 0.0], [4.0, 5.0]]);
            let tool = extrude_in(&on.at([0.0, 0.0, FLOOR]), wedge, vec![], 0.0, H);
            cut(
                &cut(&whole, &tool),
                &on.bore([14.0, 13.0, -1.0], 2.0, H + 2.0),
            )
        }
    }
}

/// The part of the disc of radius `r` about the origin with `y > low` and `x > -left`, `0 <= left`.
fn piece(r: f64, low: f64, left: f64) -> f64 {
    let under = |y: f64| 0.5 * (y * (r * r - y * y).max(0.0).sqrt() + r * r * fmath::asin(y / r));
    let whole = 2.0 * (under(r) - under(low));
    let top = (r * r - left * left).max(0.0).sqrt();
    if left >= r || top <= low {
        return whole;
    }
    whole - (under(top) - under(low) - left * (top - low))
}

/// The volume of `part` with every face moved by `w` into the material.
fn solid(part: Part, clear: f64, w: f64) -> f64 {
    // the notch's depth stays: its floor and the top move alike
    let (deep, side) = (H - FLOOR, L - 2.0 * w);
    let whole = side * side * (H - 2.0 * w);
    match part {
        Part::Bore | Part::Right => whole - deep * piece(R + w, w, R + clear - w),
        Part::Hole => {
            let big = L + 2.0 * (ROUND - w);
            big * big * (H + 2.0 * (ROUND - w)) - solid(Part::Bore, clear, -w)
        }
        Part::Wedge => {
            // the walls y = 5 (x - clear) / (4 - clear) and y = 5 (8 - x) / 4 moved out, above y = w
            let (a, b) = (5.0 / (4.0 - clear), 1.25);
            let (ra, rb) = (w * fmath::hypot(a, 1.0), w * fmath::hypot(b, 1.0));
            // their feet and their meet: y = a (x - clear) + ra, y = b (8 - x) + rb
            let foot = |y: f64| [clear + (y - ra) / a, 8.0 - (y - rb) / b];
            let peak = {
                let x = (b * 8.0 + rb + a * clear - ra) / (a + b);
                a * (x - clear) + ra
            };
            let [x0, x1] = foot(w);
            let grown = 0.5 * (x1 - x0) * (peak - w);
            // what of it lies past the moved side x = w
            let past = if x0 < w {
                let y = a * (w - clear) + ra;
                0.5 * (w - x0) * (y - w)
            } else {
                0.0
            };
            whole - deep * (grown - past) - PI * (2.0 + w) * (2.0 + w) * (H - 2.0 * w)
        }
    }
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `body` shelled closed by `w`, inward, outward below 0.
fn shelled(body: &Brep, w: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    with(proofs, |cx| {
        shell(body, &[], mm(-w), Join::Extend, cx).map(|d| d.body)
    })
}

/// What is wrong with the shell of a row in both modes, `None` for the body by hand, clean.
fn wrong(part: Part, clear: f64, w: f64, on: Place) -> Option<String> {
    let within = if part == Part::Hole { 4 } else { 2 };
    let b = body(part, clear, on);
    let want = (solid(part, clear, 0.0) - solid(part, clear, w)).abs();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = match shelled(&b, w, proofs) {
            Ok(made) => made,
            Err(e) => return Some(format!("{proofs:?} refused: {e:?}")),
        };
        let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
        if !report.is_clean() || report.class != Class::Solid {
            return Some(format!("{proofs:?} unclean: {report:?}"));
        }
        let (got, shells) = (vol(&made), solid_shells(&made));
        if (got - want).abs() >= 1e-6 || shells != within {
            return Some(format!(
                "{proofs:?}: {shells} shells, volume {got} for {want}"
            ));
        }
    }
    None
}

/// What is wrong with the bigger block whose hole's faces all move by `w` into the hole.
fn wrong_hole(clear: f64, w: f64, on: Place) -> Option<String> {
    let b = body(Part::Hole, clear, on);
    // the hole's faces are those of the second shell of the solid
    let hole = body(Part::Bore, clear, on);
    let asks: Vec<_> = b
        .faces()
        .filter(|f| hole.faces().any(|g| same(f.surface(), g.surface())))
        .map(|f| (f.id(), mm(w)))
        .collect();
    assert_eq!(asks.len(), 8);
    let big = L + 2.0 * ROUND;
    let want = big * big * (H + 2.0 * ROUND) - solid(Part::Bore, clear, w);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = match with(proofs, |cx| offset_faces(&b, &asks, Join::Extend, cx)) {
            Ok(made) => made.body,
            Err(e) => return Some(format!("{proofs:?} refused: {e:?}")),
        };
        let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
        if !report.is_clean() || report.class != Class::Solid {
            return Some(format!("{proofs:?} unclean: {report:?}"));
        }
        let got = vol(&made);
        if (got - want).abs() >= 1e-6 {
            return Some(format!("{proofs:?}: volume {got} for {want}"));
        }
    }
    None
}

/// Whether two of the block's surfaces are one: planes alike, or both the notch's wall.
fn same(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let (n, m) = (p.frame().z().as_vec(), q.frame().z().as_vec());
            n.cross(m).length() < 1e-9
                && n.dot(p.frame().origin() - q.frame().origin()).abs() < 1e-6
        }
        (Surface::Cylinder(_), Surface::Cylinder(_)) => true,
        _ => false,
    }
}

/// Every row of `rows`, clearance and wall, at `places`; what is wrong is listed together. A sample of
/// the whole table, which is in docs/research/88 (row `PF11003`).
fn table(places: &[Place], rows: &[[f64; 2]], wrong: impl Fn(f64, f64, Place) -> Option<String>) {
    let mut found = Vec::new();
    for &on in places {
        for &[clear, w] in rows {
            if let Some(what) = wrong(clear, w, on) {
                let Place { turn, away } = on;
                found.push(format!(
                    "clear {clear:e}, {w}, turned {turn}, {away} out: {what:.300}"
                ));
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

const PLACES: [Place; 4] = [
    HERE,
    Place {
        turn: 33.0,
        away: 0.0,
    },
    Place {
        turn: 117.0,
        away: 0.0,
    },
    Place {
        turn: 201.0,
        away: 5000.0,
    },
];

/// Less than the resolution clear of the side, the cut takes the strip beside the notch away, and the four faces meet;
/// wider, the strip stays. The grown wall crosses the moved side twice, as far from the old corner to
/// each side of it, so a pick by nearness alone turned with the body's place.
#[test]
fn a_notch_flush_with_the_side_shells_as_by_hand() {
    let rows = [[0.0, 1.2], [1e-6, 0.1], [9e-6, 1.2], [9e-6, 0.1]];
    for part in [Part::Bore, Part::Right] {
        table(&PLACES, &rows, |clear, w, on| wrong(part, clear, w, on));
        table(&[HERE], &[[1.01e-5, 1.2], [1e-3, 0.5]], |clear, w, on| {
            wrong(part, clear, w, on)
        });
    }
}

/// The other way round: three edges concave, one convex.
#[test]
fn a_hole_with_a_flush_notch_fills_as_by_hand() {
    table(&PLACES, &[[0.0, 0.5], [9e-6, 0.1], [9e-6, 1.2]], wrong_hole);
}

/// Four plane faces meet so beside a bore.
#[test]
fn a_wedge_from_the_corner_shells_as_by_hand() {
    table(&PLACES[..2], &[[0.0, 1.2], [0.0, 0.1]], |clear, w, on| {
        wrong(Part::Wedge, clear, w, on)
    });
}

/// Outward the wall leaves the side, and a strip of the front comes between them all the way up. That
/// is no new edge at one corner; it is refused by name.
#[test]
fn a_flush_notch_shelled_outward_is_refused() {
    let e = shelled(&body(Part::Bore, 0.0, HERE), -0.5, Proofs::Sample).unwrap_err();
    assert_eq!(e.name(), "offset_unsupported_topology_change");
}

/// A block and a tower that leans out over its corner (0, 0, 6), its leaning wall
/// `-x + y + z = 6` through the corner: two edges convex and two concave.
fn leaning() -> Brep {
    let [t, u, v] = [3.0, 2.0, 6.0_f64].map(|x: f64| 1.0 / x.sqrt());
    let off = frame(
        [-50.0 * (u + v), 50.0 * (v - u), 6.0 - 100.0 * v],
        [t, -t, -t],
        [u, u, 0.0],
    );
    let under = with_cx(|cx| {
        scx_make::block(&off, [100.0, 100.0, 60.0].map(mm), cx)
            .unwrap()
            .body
    });
    let tower = cut(&block([-6.0, -6.0, 2.0], [16.0, 18.0, 12.0]), &under);
    union(&block([0.0; 3], [20.0, 20.0, 6.0]), &tower)
}

/// The volume of [`leaning`] with every face moved by `w` into the material: the two bodies moved
/// each by itself, section by section over the height (Simpson's rule).
fn leaning_solid(w: f64) -> f64 {
    // the part of a rectangle with `y - x > c`
    let over = |[x0, x1, y0, y1]: [f64; 4], c: f64| {
        if x1 <= x0 || y1 <= y0 {
            return 0.0;
        }
        let n = |d: f64| d.max(0.0) * d.max(0.0) * 0.5;
        n(y1 - x0 - c) - n(y0 - x0 - c) - n(y1 - x1 - c) + n(y0 - x1 - c)
    };
    let section = |z: f64| {
        let low = [w, 20.0 - w, w, 20.0 - w];
        let tower = [-6.0 + w, 10.0 - w, -6.0 + w, 12.0 - w];
        let both = [w, 10.0 - w, w, 12.0 - w];
        let c = 6.0 - z + w * 3.0_f64.sqrt();
        let (in_low, in_tower) = (z > w && z < 6.0 - w, z > 2.0 + w && z < 14.0 - w);
        let mut area = 0.0;
        if in_low {
            area += (low[1] - low[0]) * (low[3] - low[2]);
        }
        if in_tower {
            area += over(tower, c);
        }
        if in_low && in_tower {
            area -= over(both, c);
        }
        area
    };
    let cuts = [w, 2.0 + w, 6.0 - w, 14.0 - w];
    let n = 4000;
    cuts.windows(2)
        .map(|c| {
            let h = (c[1] - c[0]) / f64::from(n);
            (0..n)
                .map(|i| {
                    let z = c[0] + h * f64::from(i);
                    let at = |t: f64| section((z + t * h).clamp(c[0] + 1e-12, c[1] - 1e-12));
                    h / 6.0 * (at(0.0) + 4.0 * at(0.5) + at(1.0))
                })
                .sum::<f64>()
        })
        .sum()
}

/// Two edges of each kind: this rule tells nothing, and the shells are what they were.
#[test]
fn a_corner_with_two_edges_of_each_kind_shells_as_by_hand() {
    let whole = leaning();
    let bore = cut(
        &whole,
        &cylinder([16.0, 5.0, -1.0], [0.0, 0.0, 1.0], 1.5, 12.0),
    );
    let mut found = Vec::new();
    for w in [0.3, 1.0, -0.3, -1.0] {
        for (b, r) in [(&whole, 0.0), (&bore, 1.5)] {
            let hole = |w: f64| {
                if r > 0.0 {
                    PI * (r + w) * (r + w) * (6.0 - 2.0 * w)
                } else {
                    0.0
                }
            };
            let want = (leaning_solid(0.0) - hole(0.0) - leaning_solid(w) + hole(w)).abs();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = match shelled(b, w, proofs) {
                    Ok(made) => {
                        let clean =
                            with(proofs, |cx| check(&made, cx, Scope::Full).unwrap()).is_clean();
                        let got = vol(&made);
                        if clean && (got - want).abs() < 1e-5 {
                            continue;
                        }
                        format!("clean {clean}, {got} for {want}")
                    }
                    Err(e) => format!("refused {e:?}"),
                };
                found.push(format!("wall {w}, bore {r}, {proofs:?}: {what:.200}"));
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}
