// Written for solidcorex. Apache-2.0.
//! Cell edges along which the field is zero to rounding (research 73 §39).
//!
//! Where the zero set runs along a knot line (a plane's section of a wall at a height the
//! wall's net has a knot at), the field on that line is nothing but its rounding, and its
//! signs are noise: they change from cell to cell, so the curve changes sides of the line at
//! the cells' corners, several crossings lie at one corner, and linking by place cannot pair
//! them. Such an edge is **flat**, and its coefficients are set to zero in both cells. The
//! trace counts a zero as positive ([`super::zeros`]), so every cell sees the curve on the
//! same side of the line.
//!
//! An edge is flat when all of these hold, read from the fields as computed:
//! - exactly two cells have it as a whole edge, and neither is within its bound over the
//!   whole cell (a region of zeros has its own answer);
//! - every coefficient of both cells on it is within that cell's own bound;
//! - every cell with a corner at one of its ends has that corner's value within its own bound
//!   (a sign past the bound is certain, and would be at odds with the zero).
//!
//! The answer is the set of flat edges, so it does not depend on the order of the cells, and
//! the bounds raised below do not make another edge flat. A flat edge's ends are set to zero
//! in every cell with a corner there, so the edges that end there, flat or not, have the same
//! sign there in all their cells.
//!
//! **The bound.** The Bernstein basis is non-negative and sums to one, so changing the
//! coefficients by at most `d` changes the polynomial by at most `d` anywhere in the cell,
//! and a cell's bound grows by the largest change made in it.

use std::collections::BTreeMap;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::extent2d::Extent2d;

use super::net::up;

/// A corner of a cell, by the bits of its parameters.
type Place = [u64; 2];

/// Each corner of a cell, the place in [`corners`]' order of the two its edges lead to.
const NEXT: [[usize; 2]; 4] = [[1, 2], [0, 3], [0, 3], [1, 2]];

/// The flat edges of the cells of one surface, found as they are asked for: a cell whose
/// field is past its bound at all four corners, as nearly every cell's is, looks no further.
pub(super) struct FlatEdges<'a, F> {
    cells: &'a [Extent2d],
    /// The field of a cell as computed, `None` when it has none.
    field: F,
    /// The cells with a corner at each place, made when a cell first asks.
    at: Option<BTreeMap<Place, Vec<usize>>>,
    /// The fields asked for, as computed.
    fields: BTreeMap<usize, Option<Bounded>>,
    /// Whether the edge between two places (the lower first) is flat.
    flat: BTreeMap<[Place; 2], bool>,
}

/// The corners of `uv`, in the order of [`corner_indices`].
fn corners(uv: &Extent2d) -> [Place; 4] {
    let [x0, x1, y0, y1] = [uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max()].map(f64::to_bits);
    [[x0, y0], [x0, y1], [x1, y0], [x1, y1]]
}

/// Where the corners' values are among the coefficients of degrees `du`, `dv`.
const fn corner_indices((du, dv): (usize, usize)) -> [usize; 4] {
    let w = dv + 1;
    [0, dv, du * w, du * w + dv]
}

/// The coefficients on the edge between the corners `a` and `b` (neighbours).
fn edge_indices((du, dv): (usize, usize), a: usize, b: usize) -> Vec<usize> {
    let w = dv + 1;
    let (lo, hi) = (a.min(b), a.max(b));
    let from = corner_indices((du, dv)).get(lo).copied().unwrap_or(0);
    if hi - lo == 1 {
        (0..w).map(|j| from + j).collect()
    } else {
        (0..=du).map(|i| from + i * w).collect()
    }
}

/// Whether the coefficients of `g` at `indices` are all within its bound.
fn within(g: &Bounded, indices: &[usize]) -> bool {
    let c = g.f.coefficients();
    indices
        .iter()
        .all(|&i| c.get(i).is_some_and(|x| x.abs() <= g.err))
}

fn within_whole(g: &Bounded) -> bool {
    g.f.coefficients().iter().all(|x| x.abs() <= g.err)
}

impl<'a, F: Fn(usize) -> Option<Bounded>> FlatEdges<'a, F> {
    pub(super) const fn new(cells: &'a [Extent2d], field: F) -> Self {
        Self {
            cells,
            field,
            at: None,
            fields: BTreeMap::new(),
            flat: BTreeMap::new(),
        }
    }

    /// The field of cell `id` as computed, when a neighbour asked for it.
    pub(super) fn asked(&self, id: usize) -> Option<Bounded> {
        self.fields.get(&id).cloned().flatten()
    }

    /// `g`, the field of cell `id` as computed, zero on the cell's flat edges and at the ends
    /// of its neighbours' (module docs).
    pub(super) fn settle(&mut self, id: usize, g: Bounded) -> Bounded {
        let degrees = g.f.degrees();
        let at = corner_indices(degrees);
        let near = at.map(|i| within(&g, &[i]));
        if !near.contains(&true) || within_whole(&g) {
            return g;
        }
        let Some(places) = self.cells.get(id).map(corners) else {
            return g;
        };
        self.fields.entry(id).or_insert_with(|| Some(g.clone()));
        let mut zero = Vec::new();
        for (a, next) in NEXT.iter().enumerate() {
            let (Some(true), Some(&p), Some(&i)) = (near.get(a), places.get(a), at.get(a)) else {
                continue;
            };
            for &b in next {
                if b > a
                    && let Some(&q) = places.get(b)
                    && self.is_flat(p, q)
                {
                    zero.extend(edge_indices(degrees, a, b));
                }
            }
            if self.ends_flat(p) {
                zero.push(i);
            }
        }
        let mut c = g.f.coefficients().to_vec();
        let mut most = 0.0_f64;
        for i in zero {
            if let Some(x) = c.get_mut(i) {
                most = most.max(x.abs());
                *x = 0.0;
            }
        }
        if most == 0.0 {
            return g;
        }
        match Bernstein2::new(degrees.0, degrees.1, c) {
            Ok(f) => Bounded {
                f,
                err: up(g.err + most),
            },
            Err(_) => g,
        }
    }

    /// The cells with a corner at `p`.
    fn around(&mut self, p: Place) -> Vec<usize> {
        let cells = self.cells;
        let at = self.at.get_or_insert_with(|| {
            let mut at: BTreeMap<Place, Vec<usize>> = BTreeMap::new();
            for (k, uv) in cells.iter().enumerate() {
                for c in corners(uv) {
                    at.entry(c).or_default().push(k);
                }
            }
            at
        });
        at.get(&p).cloned().unwrap_or_default()
    }

    /// Whether a flat edge, of any cell, ends at `p`.
    fn ends_flat(&mut self, p: Place) -> bool {
        self.around(p).into_iter().any(|k| {
            let Some(places) = self.cells.get(k).map(corners) else {
                return false;
            };
            let Some(next) = places
                .iter()
                .position(|c| *c == p)
                .and_then(|a| NEXT.get(a))
            else {
                return false;
            };
            next.iter()
                .any(|&b| places.get(b).is_some_and(|&q| self.is_flat(p, q)))
        })
    }

    /// Whether the edge from `p` to `q` is flat (module docs).
    fn is_flat(&mut self, p: Place, q: Place) -> bool {
        let key = [p.min(q), p.max(q)];
        if let Some(&known) = self.flat.get(&key) {
            return known;
        }
        let flat = self.ask(p, q);
        self.flat.insert(key, flat);
        flat
    }

    fn ask(&mut self, p: Place, q: Place) -> bool {
        let (ps, qs) = (self.around(p), self.around(q));
        if ps.iter().filter(|k| qs.contains(k)).count() != 2 {
            return false;
        }
        ps.iter().chain(&qs).all(|&k| {
            let Some(places) = self.cells.get(k).map(corners) else {
                return false;
            };
            if !self.fields.contains_key(&k) {
                let g = (self.field)(k);
                self.fields.insert(k, g);
            }
            let Some(Some(g)) = self.fields.get(&k) else {
                return false;
            };
            let place = |x: Place| places.iter().position(|c| *c == x);
            let degrees = g.f.degrees();
            match (place(p), place(q)) {
                (Some(a), Some(b)) => !within_whole(g) && within(g, &edge_indices(degrees, a, b)),
                (Some(a), None) | (None, Some(a)) => corner_indices(degrees)
                    .get(a)
                    .is_some_and(|&i| within(g, &[i])),
                (None, None) => false,
            }
        })
    }
}

#[cfg(test)]
mod tests;
