// Written for solidcorex. Apache-2.0.
//! Row PF13512 (#4219): the joints between a pyramid and a disc a little wider than its corners.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, atan, atan2, cos, sin, tan};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper, extrude};

use crate::sc::{cylinder, edge_at, frame, mm, polygon, union, vol};

fn under<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// How far a wall stands from the axis at height `z`.
fn wall(n: usize, z: f64) -> f64 {
    24.0 * cos(PI / n as f64) * (1.0 - z / 36.0)
}

fn pyramid(n: usize, disc: f64) -> Brep {
    let pts: Vec<[f64; 2]> = (0..n)
        .map(|i| TAU / n as f64 * i as f64)
        .map(|a| [24.0 * cos(a), 24.0 * sin(a)])
        .collect();
    let bare = under(Proofs::Prove, |cx| {
        let region = Region::new(polygon(&pts), vec![], cx.doc.resolution()).unwrap();
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let taper = Taper::new(atan(wall(n, 0.0) / 36.0), Corner::Extend);
        extrude(&region, &f, Span::new(mm(0.0), mm(35.0)), taper, cx)
            .unwrap()
            .body
    });
    union(
        &bare,
        &cylinder([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], disc, 4.0),
    )
}

/// Every edge between the pyramid and the disc.
fn joints(b: &Brep, n: usize, disc: f64) -> Vec<EdgeId> {
    let tip = 36.0 - 1.5 * disc;
    let mut at = vec![];
    for i in 0..n {
        let a = TAU / n as f64 * (i as f64 + 0.5);
        for z in [10.0, 14.0] {
            at.push([wall(n, z) * cos(a), wall(n, z) * sin(a), z]);
        }
        if tip > 10.0 {
            let z = 10.0 + 0.6 * (tip - 10.0);
            let u = acos(wall(n, z) / disc);
            at.extend([a - u, a + u].map(|v| [disc * cos(v), disc * sin(v), z]));
        }
    }
    at.into_iter().map(|p| edge_at(b, p)).collect()
}

/// What stands between a wall and a round of `r` (or a chamfer of legs `r`) along the disc's side at
/// `z`, `up` over it or below it, no farther out than `disc`: each slice across the wall is as long as
/// the pyramid's corners and the disc let it be.
fn fills(n: usize, disc: f64, r: f64, z: f64, up: bool, chamfer: bool) -> f64 {
    let half = PI / n as f64;
    let slope = wall(n, 0.0) / 36.0;
    let s = if up { 1.0 } else { -1.0 };
    // the angle in the air between the disc's side and the wall
    let open = PI / 2.0 + s * atan(slope);
    let leg = if chamfer { r } else { r / tan(open / 2.0) };
    // the area between the axis and `x`, no farther out than the disc
    let area = |x: f64| {
        let corner = disc * cos(half);
        let x = x.min(disc);
        if x <= corner {
            return x * x * tan(half);
        }
        let y = (disc * disc - x * x).max(0.0).sqrt();
        disc * disc * (half - atan2(y, x)) + x * y
    };
    let high = leg * sin(open);
    // the outer side of the fill at `h` off the disc
    let out = |h: f64| {
        let foot = wall(n, z) + leg;
        if chamfer {
            return foot - h / high * (leg - leg * cos(open));
        }
        foot - (r * r - (r - h) * (r - h)).max(0.0).sqrt()
    };
    let slice = |h: f64| area(out(h)) - area(wall(n, z + s * h));
    // split where the outer side passes the disc and the line between the corners
    let mut at = vec![0.0, high];
    for limit in [disc, disc * cos(half)] {
        if out(0.0) > limit && out(high) < limit {
            let (mut lo, mut hi) = (0.0, high);
            for _ in 0..200 {
                let mid = f64::midpoint(lo, hi);
                if out(mid) > limit {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            at.push(lo);
        }
    }
    let line = (z - 36.0 + 36.0 * disc * cos(half) / wall(n, 0.0)) * -s;
    if line > 0.0 && line < high {
        at.push(line);
    }
    at.sort_by(f64::total_cmp);
    let steps = 4000;
    let mut sum = 0.0;
    for w in at.windows(2) {
        let long = w[1] - w[0];
        // h = w0 + long * t^2 (3 - 2 t): smooth at both ends
        let f = |i: usize| {
            let t = i as f64 / f64::from(steps);
            slice(w[0] + long * t * t * (3.0 - 2.0 * t)) * 6.0 * t * (1.0 - t)
        };
        let n = steps as usize;
        let inner: f64 = (1..n)
            .map(|i| f(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        sum += (f(0) + f(n) + inner) * long / (3.0 * f64::from(steps));
    }
    sum * n as f64
}

fn made(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    chamfer: bool,
    proofs: Proofs,
) -> Result<Brep, scx_blend::InsertError> {
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    } else {
        (Size::Radius(mm(r)), Section::Circle)
    };
    under(proofs, |cx| {
        blend(
            b,
            &[BlendAsk {
                edges,
                size,
                section,
            }],
            cx,
        )
        .map(|d| d.done.body)
    })
}

fn look(n: usize, disc: f64, r: f64, chamfer: bool, low: bool, proofs: Proofs) {
    let b = pyramid(n, disc);
    let mut e = joints(&b, n, disc);
    if low {
        e.retain(|e| {
            let v = b.edge(*e).unwrap().ends();
            v.iter().all(|v| b.vertex(*v).unwrap().point().z < 13.9)
        });
    }
    let by = fills(n, disc, r, 10.0, false, chamfer)
        + if low {
            0.0
        } else {
            fills(n, disc, r, 14.0, true, chamfer)
        };
    let name = format!("n{n} R{disc} r{r} chamfer={chamfer} low={low} {proofs:?}");
    match made(&b, e, r, chamfer, proofs) {
        Ok(d) => {
            let c = under(proofs, |cx| {
                scx_check::check(&d, cx, Scope::Full).unwrap().is_clean()
            });
            let v = vol(&d) - vol(&b);
            println!(
                "{name}: adds {v:.9} hand {by:.9} diff {:.2e} clean={c} faces {}",
                v - by,
                d.faces().count()
            );
        }
        Err(e) => {
            let w: String = format!("{e}").chars().take(230).collect();
            println!("{name}: REFUSED {w} (hand {by:.6})");
        }
    }
}

#[test]
fn zz_pyramid_disc_table() {
    for disc in [
        17.2, 17.3, 17.334, 17.34, 17.4, 17.6, 17.8, 17.83, 17.9, 18.0, 18.2, 18.36, 18.4, 20.0,
    ] {
        look(5, disc, 0.5, false, false, Proofs::Prove);
        look(5, disc, 0.5, false, true, Proofs::Prove);
        look(5, disc, 0.5, true, true, Proofs::Prove);
    }
    for n in [3, 4, 6, 8] {
        for disc in [17.34, 17.6, 18.0, 20.0] {
            look(n, disc, 0.5, false, true, Proofs::Prove);
        }
    }
}
