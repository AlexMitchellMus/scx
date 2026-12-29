// Written for solidcorex. Apache-2.0.
//! Which loops of the body as given change nothing on a plane that no face of the raw offset is on
//! (row `PF11837`).
//!
//! What is left of a move all one way is the raw offset with the body as given, or their common part
//! ([`Given`]). On a plane that the raw offset has no polygon on, only a loop of the body as given can
//! part what is left, and only where the raw offset leaves it to: not where the raw offset is stock on
//! both sides of it and the faces go out, nor where it is none and they go in. A post that a face
//! raised past its top has swallowed is such a one, every side of it.
//!
//! No plane is read for that. Where each polygon of the raw offset stands apart from a loop's box, or
//! keeps to one side of the loop's corners, it does not cut their hull, and the raw offset is the same
//! all over the hull. Loops that nothing of it touches and that share a corner lie in the same part of
//! space, so one reading does for all of them: the sum of the solid angles the raw offset's polygons
//! are seen under. A loop that a polygon may cut is not decided here, and its plane is read in full.

use scx_base::union_find;

use super::{
    APART, BTreeMap, Budget, CORNERS, Given, OffsetError, Pl, Poly, Ring, Soup, Stop, Vec3, ZERO,
    get, read, solid_angle,
};

/// The box of some corners.
#[derive(Clone, Copy)]
struct Reach {
    lo: Vec3,
    hi: Vec3,
}

impl Reach {
    fn of(pts: impl Iterator<Item = Vec3>) -> Self {
        let far = f64::INFINITY;
        let none = Self {
            lo: Vec3::new(far, far, far),
            hi: Vec3::new(-far, -far, -far),
        };
        pts.fold(none, |b, p| Self {
            lo: Vec3::new(b.lo.x.min(p.x), b.lo.y.min(p.y), b.lo.z.min(p.z)),
            hi: Vec3::new(b.hi.x.max(p.x), b.hi.y.max(p.y), b.hi.z.max(p.z)),
        })
    }

    /// Whether some axis parts the two by more than `by`.
    fn apart(&self, o: &Self, by: f64) -> bool {
        let gap = |lo: f64, hi: f64, lo2: f64, hi2: f64| (lo2 - hi).max(lo - hi2) > by;
        gap(self.lo.x, self.hi.x, o.lo.x, o.hi.x)
            || gap(self.lo.y, self.hi.y, o.lo.y, o.hi.y)
            || gap(self.lo.z, self.hi.z, o.lo.z, o.hi.z)
    }
}

/// How a loop stands to the raw offset.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stands {
    /// Nothing of it touches the loop.
    Clear,
    /// It touches the loop from one side.
    Beside,
    /// It may cut the loop, or runs along it too near for its middle to be read.
    Cut,
}

impl Soup {
    /// Of `rings`, loops of `given` on planes that no polygon is on, whether each changes nothing there
    /// ([the module](self)). Each corner of the raw offset is charged, each loop a unit for each
    /// polygon and its corners for each one near it, and each reading the raw offset's corners.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn idle(
        &self,
        given: &Given,
        rings: &[&Ring],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, OffsetError> {
        if rings.is_empty() {
            return Ok(Vec::new());
        }
        let mut sheets: Vec<(Reach, Pl)> = Vec::with_capacity(self.polys.len());
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            read(budget, poly.pts.len(), stop)?;
            let reach = Reach::of(poly.pts.iter().map(|&p| self.point(p)));
            sheets.push((reach, get(&self.planes, key, Pl { n: ZERO, c: 0.0 })));
        }
        let mut stands: Vec<Stands> = Vec::with_capacity(rings.len());
        for ring in rings {
            stands.push(stands_to(ring, &sheets, tol, budget, stop)?);
        }
        // The loops nothing touches, those that share a corner together.
        let mut part: Vec<usize> = (0..rings.len()).collect();
        let mut at: BTreeMap<_, usize> = BTreeMap::new();
        for (i, ring) in rings.iter().enumerate() {
            if get(&stands, i, Stands::Cut) != Stands::Clear {
                continue;
            }
            read(budget, ring.ids.len(), stop)?;
            for &id in &ring.ids {
                let first = *at.entry((ring.of, id)).or_insert(i);
                union_find::join(&mut part, first, i);
            }
        }
        // A root is the first of its part, so it is read before the others ask.
        let mut idle: Vec<bool> = Vec::with_capacity(rings.len());
        for (i, ring) in rings.iter().enumerate() {
            let root = union_find::root(&mut part, i);
            idle.push(if get(&stands, i, Stands::Cut) == Stands::Cut {
                false
            } else if root < i {
                get(&idle, root, false)
            } else {
                let turns = self.turns_round(ring, budget, stop)?;
                let whole = (turns - turns.round()).abs() < 0.25;
                let stock = turns.round() >= 1.0;
                whole && stock == given.out
            });
        }
        Ok(idle)
    }

    /// How often the polygons of the solid that `ring` is of wind round the middle of its corners.
    fn turns_round(
        &self,
        ring: &Ring,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, OffsetError> {
        let q = middle(ring);
        let mut sum = 0.0;
        for poly in self.polys.iter().filter(|p| p.of == ring.of) {
            sum += self.seen(poly, q, budget, stop)?;
        }
        Ok(sum / (4.0 * std::f64::consts::PI))
    }

    /// The solid angle `poly` is seen under from `q`, by the fan from its first corner. [`CORNERS`] at
    /// most are walked between two polls.
    fn seen(
        &self,
        poly: &Poly,
        q: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, OffsetError> {
        let to = |p: usize| self.point(p) - q;
        let Some((&first, rest)) = poly.pts.split_first() else {
            return Ok(0.0);
        };
        let (o, mut last, mut sum) = (to(first), None, 0.0);
        for some in rest.chunks(CORNERS) {
            read(budget, some.len(), stop)?;
            for &p in some {
                let p = to(p);
                if let Some(before) = last {
                    sum += solid_angle(o, before, p);
                }
                last = Some(p);
            }
        }
        Ok(sum)
    }
}

fn middle(ring: &Ring) -> Vec3 {
    let sum = ring.pts.iter().fold(ZERO, |s, &p| s + p);
    sum * (1.0 / ring.pts.len().max(1) as f64)
}

/// How `ring` stands to the raw offset's polygons, each with its box and its plane.
fn stands_to(
    ring: &Ring,
    sheets: &[(Reach, Pl)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stands, OffsetError> {
    read(budget, ring.pts.len(), stop)?;
    let (reach, q) = (Reach::of(ring.pts.iter().copied()), middle(ring));
    let mut stands = Stands::Clear;
    for some in sheets.chunks(CORNERS) {
        read(budget, some.len(), stop)?;
        for (sheet, pl) in some {
            // The raw offset's corners stand within a zone of their planes.
            if reach.apart(sheet, 2.0 * tol) {
                continue;
            }
            read(budget, ring.pts.len(), stop)?;
            let (lo, hi) = ring
                .pts
                .iter()
                .map(|&p| pl.n.dot(p) - pl.c)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
                    (lo.min(s), hi.max(s))
                });
            if lo > 2.0 * tol || hi < -2.0 * tol {
                continue;
            }
            let one_side = lo >= -tol || hi <= tol;
            if !one_side || (pl.n.dot(q) - pl.c).abs() <= APART * tol {
                return Ok(Stands::Cut);
            }
            stands = Stands::Beside;
        }
    }
    Ok(stands)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::{FaceId, RegionId};

    use super::super::Src;
    use super::*;

    /// The block from the origin to `(10, 10, 10)` as a raw offset.
    fn cube() -> Soup {
        let points = (0..8_u32)
            .map(|i| [i & 1, i >> 1 & 1, i >> 2].map(|b| 10.0 * f64::from(b)))
            .map(|[x, y, z]| Vec3::new(x, y, z))
            .collect();
        let sides = [
            (-Vec3::Z, 0.0, [0, 2, 3, 1]),
            (Vec3::Z, 10.0, [4, 5, 7, 6]),
            (-Vec3::Y, 0.0, [0, 1, 5, 4]),
            (Vec3::Y, 10.0, [2, 6, 7, 3]),
            (-Vec3::X, 0.0, [0, 4, 6, 2]),
            (Vec3::X, 10.0, [1, 3, 7, 5]),
        ];
        Soup {
            planes: sides.iter().map(|&(n, c, _)| Pl { n, c }).collect(),
            points,
            polys: (1..)
                .zip(&sides)
                .map(|(i, s)| Poly {
                    pts: s.2.to_vec(),
                    src: Src::Face(FaceId::from_raw(i)),
                    of: RegionId::OUTSIDE,
                })
                .collect(),
            on: (0..sides.len()).collect(),
            joined: BTreeMap::new(),
            welded: None,
            swept: Vec::new(),
            ways: Vec::new(),
            given: None,
            looks: BTreeMap::new(),
        }
    }

    /// A level square from `(x, x)` to `(y, y)` at the height `z`, its corners numbered from `id`.
    fn level(id: usize, [x, y]: [f64; 2], z: f64) -> Ring {
        Ring {
            ids: (id..id + 4).collect(),
            pts: [(x, x), (y, x), (y, y), (x, y)]
                .map(|(x, y)| Vec3::new(x, y, z))
                .to_vec(),
            src: Src::Face(FaceId::from_raw(9)),
            of: RegionId::OUTSIDE,
            n: Vec3::Z,
        }
    }

    /// In the block, filling its section and beside it: stock all over, and none. Across a side of
    /// it, a hair over one, and around it: not told. One that shares a corner with the first goes with it and
    /// pays no reading of its own.
    #[test]
    fn a_loop_in_stock_or_clear_of_it_is_told() {
        let (cube, stop) = (cube(), Stop::new());
        let rings = [
            (level(0, [2.0, 8.0], 5.0), Some(true)),
            (level(3, [4.0, 6.0], 5.0), Some(true)),
            (level(10, [0.0, 10.0], 5.0), Some(true)),
            (level(20, [12.0, 14.0], 5.0), Some(false)),
            (level(30, [10.0, 14.0], 5.0), Some(false)),
            (level(40, [5.0, 14.0], 5.0), None),
            (level(50, [5.0, 10.0 + 1e-4], 5.0), None),
            (level(60, [-1.0, 11.0], 5.0), None),
            (level(70, [2.0, 8.0], 11.0), Some(false)),
        ];
        let of: Vec<&Ring> = rings.iter().map(|r| &r.0).collect();
        for out in [true, false] {
            let given = Given {
                out,
                rings: Vec::new(),
            };
            let told = |rings: &[&Ring], budget: &mut Budget, stop: &Stop| {
                cube.idle(&given, rings, 1e-6, budget, stop)
            };
            let mut all = Budget::unlimited();
            let want: Vec<bool> = rings.iter().map(|r| r.1 == Some(out)).collect();
            assert_eq!(told(&of, &mut all, &stop), Ok(want), "{out}");
            for limit in 0..all.used() {
                let short = told(&of, &mut Budget::new(limit), &stop);
                assert_eq!(short, Err(OffsetError::Exhausted), "{limit}");
            }
            let used = |rings: &[&Ring]| {
                let mut all = Budget::unlimited();
                told(rings, &mut all, &stop).unwrap();
                all.used()
            };
            // 24 corners of the block, 18 of them walked from the first of each side.
            assert_eq!(used(&of[..1]), 24 + 4 + 6 + 4 + 18);
            assert_eq!(used(&of[..2]), 24 + 2 * (4 + 6 + 4) + 18);
            let set = Stop::new();
            set.set();
            let late = told(&of, &mut Budget::unlimited(), &set);
            assert_eq!(late, Err(OffsetError::Stopped));
        }
    }
}
