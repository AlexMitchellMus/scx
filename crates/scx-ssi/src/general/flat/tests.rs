// Written for solidcorex. Apache-2.0.
//! Which edges are flat, and what setting them to zero does (`PF817`).

use super::*;

const ERR: f64 = 1e-14;

/// The cell `[i, i + 1] x [j, j + 1]`.
fn cell(i: f64, j: f64) -> Extent2d {
    Extent2d::from_bounds(i, j, i + 1.0, j + 1.0).unwrap()
}

/// Noise well within the bound, of signs that change from place to place and cell to cell.
fn noise(k: usize) -> f64 {
    let x = (k as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    ((x >> 40) as f64 / (1_u64 << 24) as f64 - 0.5) * ERR
}

/// The degree 2 by 3 field over `uv` with the coefficients `f` of the places' parameters.
fn field(id: usize, uv: &Extent2d, f: impl Fn(f64, f64) -> f64) -> Bounded {
    let mut c = Vec::new();
    for i in 0..3_u32 {
        for j in 0..4_u32 {
            let u = uv.x_min() + f64::from(i) / 2.0 * (uv.x_max() - uv.x_min());
            let v = uv.y_min() + f64::from(j) / 3.0 * (uv.y_max() - uv.y_min());
            c.push(f(u, v) + noise(id * 12 + c.len()));
        }
    }
    let f = Bernstein2::new(2, 3, c).unwrap();
    Bounded { f, err: ERR }
}

fn settled(cells: &[(Extent2d, Bounded)]) -> Vec<Bounded> {
    let uvs: Vec<Extent2d> = cells.iter().map(|c| c.0).collect();
    let mut flat = FlatEdges::new(&uvs, |k| cells.get(k).map(|c| c.1.clone()));
    cells
        .iter()
        .enumerate()
        .map(|(k, c)| flat.settle(k, c.1.clone()))
        .collect()
}

/// A grid of `nu` by `nv` unit cells, column by column, with the field `f`.
fn grid(nu: u32, nv: u32, f: impl Fn(f64, f64) -> f64) -> Vec<(Extent2d, Bounded)> {
    let mut out = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let uv = cell(f64::from(i), f64::from(j));
            out.push((uv, field(out.len(), &uv, &f)));
        }
    }
    out
}

fn at(g: &Bounded, i: usize, j: usize) -> f64 {
    *g.f.coefficients().get(i * 4 + j).unwrap()
}

#[test]
fn a_line_of_rounding_is_zero_in_the_cells_on_both_its_sides() {
    let cells = grid(5, 2, |_, v| v - 1.0);
    let out = settled(&cells);
    for (k, (g, (_, was))) in out.iter().zip(&cells).enumerate() {
        let line = if k % 2 == 0 { 3 } else { 0 };
        let mut most = 0.0_f64;
        for i in 0..3 {
            for j in 0..4 {
                if j == line {
                    assert_eq!(at(g, i, j).to_bits(), 0.0_f64.to_bits(), "cell {k}");
                    most = most.max(at(was, i, j).abs());
                } else {
                    assert_eq!(at(g, i, j).to_bits(), at(was, i, j).to_bits(), "cell {k}");
                }
            }
        }
        assert!(
            g.err >= ERR + most && g.err <= 1.6 * ERR,
            "cell {k}: {}",
            g.err
        );
    }
}

/// The bound is raised by enough for the whole cell, not only its edge: at no point does the
/// settled field differ from the computed one by more than the bound's growth.
#[test]
fn the_raised_bound_covers_the_change_over_the_whole_cell() {
    let cells = grid(3, 3, |u, v| (v - 1.0) * (u - 2.0));
    let mut changed = 0;
    for (g, (_, was)) in settled(&cells).iter().zip(&cells) {
        let grown = g.err - was.err;
        changed += usize::from(grown > 0.0);
        // The change as a polynomial: the settled coefficients are 0 or the computed ones,
        // so its coefficients are exact.
        let d: Vec<f64> =
            g.f.coefficients()
                .iter()
                .zip(was.f.coefficients())
                .map(|(a, b)| a - b)
                .collect();
        let d = Bernstein2::new(2, 3, d).unwrap();
        for i in 0..=16_u32 {
            for j in 0..=16_u32 {
                let x = d.eval(f64::from(i) / 16.0, f64::from(j) / 16.0).abs();
                assert!(x <= grown * (1.0 + 1e-12), "{x} over {grown}");
            }
        }
    }
    assert_eq!(
        changed, 8,
        "two crossing lines reach all of the nine but the far cell"
    );
}

#[test]
fn the_flat_edges_do_not_depend_on_the_order_of_the_cells() {
    let cells = grid(4, 3, |u, v| (v - 1.0) * (u - 2.0));
    let want = settled(&cells);
    assert!(want.iter().zip(&cells).any(|(a, b)| *a != b.1));
    let n = cells.len();
    for step in [5, 7, 11] {
        for first in 0..n {
            let order: Vec<usize> = (0..n).map(|k| (first + k * step) % n).collect();
            let moved: Vec<_> = order
                .iter()
                .map(|&k| cells.get(k).unwrap().clone())
                .collect();
            for (g, &k) in settled(&moved).iter().zip(&order) {
                assert_eq!(Some(g), want.get(k), "cell {k}, from {first} by {step}");
            }
        }
    }
}

/// Along `v = 1` the field is rounding for `u <= 2` and grows past it there: the edges beyond
/// are not flat, and the edges that end at a flat one have one sign there in all their cells.
#[test]
fn every_cell_at_a_flat_edges_end_has_the_same_sign_there() {
    let cells = grid(4, 2, |u, v| v - 1.0 + (u - 2.0).max(0.0) * 1e-3);
    let out = settled(&cells);
    let mut signs: BTreeMap<Place, Vec<f64>> = BTreeMap::new();
    for (g, (uv, _)) in out.iter().zip(&cells) {
        for (p, i) in corners(uv).into_iter().zip(corner_indices((2, 3))) {
            signs
                .entry(p)
                .or_default()
                .push(*g.f.coefficients().get(i).unwrap());
        }
    }
    for u in [0.0_f64, 1.0, 2.0] {
        let here = signs.get(&[u.to_bits(), 1.0_f64.to_bits()]).unwrap();
        assert_eq!(here.len(), if u == 0.0 { 2 } else { 4 });
        assert!(here.iter().all(|x| x.to_bits() == 0), "at {u}: {here:?}");
    }
    // The cells past u = 2 change at that corner only.
    for (g, (_, was)) in out.iter().zip(&cells).skip(4) {
        let moved =
            g.f.coefficients()
                .iter()
                .zip(was.f.coefficients())
                .filter(|(a, b)| a != b);
        assert!(moved.count() <= 1);
    }
}

/// A raised bound is not read back: with the second cell's value on its other edge between its
/// bound and the raised one, that edge stays as it is.
#[test]
fn a_raised_bound_makes_no_other_edge_flat() {
    let cells: Vec<_> = grid(3, 3, |_, v| if v == 2.0 { 1.2 * ERR } else { v - 1.0 })
        .into_iter()
        .map(|(uv, g)| {
            // Without the noise, so that the two lines are exactly as given.
            let c = g.f.coefficients().iter().map(|x| {
                if x.abs() < 0.6 * ERR {
                    0.5 * ERR
                } else if x.abs() < 2.0 * ERR {
                    1.2 * ERR
                } else {
                    *x
                }
            });
            (
                uv,
                Bounded {
                    f: Bernstein2::new(2, 3, c.collect()).unwrap(),
                    err: ERR,
                },
            )
        })
        .collect();
    for (k, g) in settled(&cells).iter().enumerate() {
        if k % 3 == 1 {
            assert!(g.err > 1.2 * ERR);
            assert_eq!([at(g, 1, 0), at(g, 1, 3)], [0.0, 1.2 * ERR]);
        }
    }
}

#[test]
fn a_cell_of_rounding_alone_and_its_edges_stay_as_they_are() {
    // The middle column lies in the surface; the columns beside it leave it.
    let cells = grid(3, 3, |u, _| {
        if u < 1.0 {
            u - 1.0
        } else if u > 2.0 {
            u - 2.0
        } else {
            0.0
        }
    });
    for (g, (_, was)) in settled(&cells).iter().zip(&cells) {
        assert_eq!(g, was);
    }
}

#[test]
fn a_sign_past_the_bound_at_an_edges_end_keeps_the_edge() {
    let mut cells = grid(2, 2, |_, v| v - 1.0);
    // Cell 2 is [1, 2] x [0, 1]: its corner (1, 1) is past its bound.
    let (_, g) = cells.get_mut(2).unwrap();
    let mut c = g.f.coefficients().to_vec();
    *c.get_mut(3).unwrap() = -3.0 * ERR;
    g.f = Bernstein2::new(2, 3, c).unwrap();
    for (g, (_, was)) in settled(&cells).iter().zip(&cells) {
        assert_eq!(g, was);
    }
}

/// The pieces of a trace are the cells of one grid, so two that share part of an edge share
/// all of it. Were one split further, its edges are not its neighbour's, and stay as they are.
#[test]
fn cells_that_share_part_of_an_edge_stay_as_they_are() {
    let f = |_: f64, v: f64| v - 1.0;
    let mut cells = vec![(cell(0.0, 0.0), field(0, &cell(0.0, 0.0), f))];
    for (k, u) in [0.0, 0.5].into_iter().enumerate() {
        let uv = Extent2d::from_bounds(u, 1.0, u + 0.5, 2.0).unwrap();
        cells.push((uv, field(k + 1, &uv, f)));
    }
    for (g, (_, was)) in settled(&cells).iter().zip(&cells) {
        assert_eq!(g, was);
    }
}

/// The rim's edges belong to one cell and stay with the rim's own rule (research 73 §34).
#[test]
fn an_edge_of_one_cell_stays_as_it_is() {
    let cells = grid(3, 1, |_, v| v);
    for (g, (_, was)) in settled(&cells).iter().zip(&cells) {
        assert_eq!(g, was);
    }
}
