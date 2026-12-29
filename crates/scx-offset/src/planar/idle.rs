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
//! No plane is read for that. The raw offset is the same all over the hull of a loop's corners where
//! none of its polygons cuts the hull, and one winding number at one point of the hull then tells it.
//!
//! The full reading lays a loop on the plane through the first corner of the first loop there
//! ([`Soup::groups`]), and a corner may stand a 64th of a zone off its face's plane. So how far the corners
//! are off the plane they would be laid on is counted with the rounding everywhere below: where a polygon
//! leans little against the loop's plane, that alone may bring a wide strip of the loop past it (t2 1388Q).
//!
//! - **Clear.** The polygon's box is apart from the loop's, or every corner of the loop is on one side of
//!   the polygon's plane, by two zones more than the polygon's own corners are off that plane and all of it
//!   may be rounded ([`off_plane`]). A corner of the loop is the point asked at, as it is stored.
//!   Loops with nothing but such polygons round them that share a corner are in one part of space, and one
//!   reading does for all of them.
//! - **Touching.** The loop is on one side but for what the polygon's corners and the rounding leave open,
//!   and the planes lean enough that what may be past it is a strip of the loop's plane less than [`ON`] of
//!   a zone wide, in which there is no face. The point asked at is the middle of the corners, its own
//!   rounding counted, and is well off each polygon touched.
//! - **All else** may be a cut, as is a loop that goes past a polygon's plane by less than the zone:
//!   where that leans little against the loop's it may run well inside the loop. The loop's plane is read in full.
//!
//! The winding number is the sum of the solid angles the polygons of the loop's solid are seen under. It
//! is a whole number where those polygons close by themselves, which is asked for each solid. What
//! rounding can do to each angle is summed with it; where that leaves the number open, or the polygons do
//! not close, the plane is read in full too.

use scx_base::union_find;

use super::{
    APART, BTreeMap, BTreeSet, Budget, CORNERS, Given, ON, OffsetError, Pl, Poly, RegionId, Ring,
    SAME_DIR, Soup, Stop, Vec3, ZERO, canonical, get, read,
};

/// The box of some corners.
#[derive(Clone, Copy)]
struct Reach {
    lo: Vec3,
    hi: Vec3,
}

impl Reach {
    const NONE: Self = Self {
        lo: Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        hi: Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    };

    const fn with(self, p: Vec3) -> Self {
        let (lo, hi) = (self.lo, self.hi);
        Self {
            lo: Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            hi: Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        }
    }

    /// Whether some axis parts the two by more than `by`.
    fn apart(&self, o: &Self, by: f64) -> bool {
        let gap = |lo: f64, hi: f64, lo2: f64, hi2: f64| (lo2 - hi).max(lo - hi2) > by;
        gap(self.lo.x, self.hi.x, o.lo.x, o.hi.x)
            || gap(self.lo.y, self.hi.y, o.lo.y, o.hi.y)
            || gap(self.lo.z, self.hi.z, o.lo.z, o.hi.z)
    }
}

/// A polygon of the raw offset: its box, its plane, and how far its corners may be off that.
struct Sheet {
    reach: Reach,
    pl: Pl,
    off: f64,
}

/// How a loop stands to the raw offset.
#[derive(Clone, Copy)]
enum Stands {
    /// Nothing of it is near the loop.
    Clear,
    /// It touches the loop from one side, well off this point of the loop's hull.
    Touched(Vec3),
    /// It may cut the loop.
    Cut,
}

/// How far `p` is along the normal from `pl`, and a bound on the rounding of that: three products and
/// three sums, each good to half an `EPSILON` of the terms' sizes.
fn off_plane(pl: &Pl, p: Vec3) -> (f64, f64) {
    let size = (pl.n.x * p.x).abs() + (pl.n.y * p.y).abs() + (pl.n.z * p.z).abs() + pl.c.abs();
    (pl.n.dot(p) - pl.c, 4.0 * f64::EPSILON * size)
}

/// The planes that some loops alone on theirs are read on, and which of them each is laid on.
struct Laid {
    planes: Vec<Pl>,
    of: Vec<usize>,
}

/// The planes the full reading has for `rings`, all of them alone on theirs, in its order: each through the first
/// corner of the first loop on it. A loop goes to the first plane that is within the zone of its own: which
/// one that is hangs on all the loops before it. Each is charged the planes it is looked for among.
fn laid(rings: &[&Ring], tol: f64, budget: &mut Budget, stop: &Stop) -> Result<Laid, OffsetError> {
    let mut planes: Vec<Pl> = Vec::new();
    let mut of: Vec<usize> = Vec::with_capacity(rings.len());
    for ring in rings {
        read(budget, 1, stop)?;
        let c = get(&ring.pts, 0, ZERO).dot(ring.n);
        let (n, c) = canonical(Pl { n: ring.n, c });
        let mut first = None;
        for (k, some) in planes.chunks(CORNERS).enumerate() {
            read(budget, some.len(), stop)?;
            let same = |g: &Pl| (g.n - n).max_dimension() <= SAME_DIR && (g.c - c).abs() <= tol;
            first = some.iter().position(same).map(|i| k * CORNERS + i);
            if first.is_some() {
                break;
            }
        }
        of.push(first.unwrap_or_else(|| {
            planes.push(Pl { n, c });
            planes.len() - 1
        }));
    }
    Ok(Laid { planes, of })
}

/// `each` of `items`, [`CORNERS`] at most between two polls, each charged before it is read.
fn walk<T>(
    items: impl ExactSizeIterator<Item = T>,
    budget: &mut Budget,
    stop: &Stop,
    mut each: impl FnMut(T),
) -> Result<(), OffsetError> {
    let mut left = items.len();
    for (i, item) in items.enumerate() {
        if i % CORNERS == 0 {
            read(budget, left.min(CORNERS), stop)?;
            left = left.saturating_sub(CORNERS);
        }
        each(item);
    }
    Ok(())
}

impl Soup {
    /// The planes the full reading has for `rings`, loops of `given` on planes that no polygon is on, but for
    /// those on which no loop may change anything: the same planes, in its order. A loop told to do
    /// nothing still sets the plane of the others laid on it, which is not theirs to a hair (t2 1389M).
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    pub(super) fn needed(
        &self,
        given: &Given,
        rings: &[&Ring],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Pl>, OffsetError> {
        let on = laid(rings, tol, budget, stop)?;
        let idle = self.idle(given, rings, &on, tol, budget, stop)?;
        let mut needs = vec![false; on.planes.len()];
        walk(on.of.iter().zip(idle), budget, stop, |(&k, still)| {
            if let Some(n) = needs.get_mut(k) {
                *n |= !still;
            }
        })?;
        let mut planes = Vec::new();
        walk(on.planes.iter().zip(needs), budget, stop, |(pl, need)| {
            planes.extend(need.then_some(*pl));
        })?;
        Ok(planes)
    }

    /// Of `rings`, each laid as `on` has it, whether each changes nothing there
    /// ([the module](self)). Each walk over the raw offset's corners is charged, each loop a unit for each
    /// polygon and its corners for each one near it.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
    fn idle(
        &self,
        given: &Given,
        rings: &[&Ring],
        on: &Laid,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, OffsetError> {
        if rings.is_empty() {
            return Ok(Vec::new());
        }
        let mut sheets: Vec<Sheet> = Vec::with_capacity(self.polys.len());
        for (poly, &key) in self.polys.iter().zip(&self.on) {
            let pl = get(&self.planes, key, Pl { n: ZERO, c: 0.0 });
            let (mut reach, mut off) = (Reach::NONE, 0.0_f64);
            walk(poly.pts.iter(), budget, stop, |&p| {
                let p = self.point(p);
                let (s, by) = off_plane(&pl, p);
                reach = reach.with(p);
                off = off.max(s.abs() + by);
            })?;
            sheets.push(Sheet { reach, pl, off });
        }
        let open = self.open(budget, stop)?;
        let mut stands: Vec<Stands> = Vec::with_capacity(rings.len());
        for (ring, &k) in rings.iter().zip(&on.of) {
            let pl = get(&on.planes, k, Pl { n: ZERO, c: 0.0 });
            stands.push(if open.contains(&ring.of) {
                read(budget, 1, stop)?;
                Stands::Cut
            } else {
                stands_to(ring, pl, &sheets, tol, budget, stop)?
            });
        }
        // The loops nothing is near, those that share a corner together.
        let mut part: Vec<usize> = (0..rings.len()).collect();
        let mut at: BTreeMap<(RegionId, usize), usize> = BTreeMap::new();
        for (i, ring) in rings.iter().enumerate() {
            read(budget, 1, stop)?;
            if matches!(stands.get(i), Some(Stands::Clear)) {
                walk(ring.ids.iter(), budget, stop, |&id| {
                    let first = *at.entry((ring.of, id)).or_insert(i);
                    union_find::join(&mut part, first, i);
                })?;
            }
        }
        // A root is the first of its part, so it is read before the others ask.
        let mut idle: Vec<bool> = Vec::with_capacity(rings.len());
        for (i, (ring, how)) in rings.iter().zip(&stands).enumerate() {
            read(budget, 1, stop)?;
            let root = union_find::root(&mut part, i);
            let q = match how {
                Stands::Cut => None,
                Stands::Clear => ring.pts.first().copied(),
                Stands::Touched(q) => Some(*q),
            };
            idle.push(match q {
                Some(_) if root < i => get(&idle, root, false),
                Some(q) => {
                    let turns = self.turns_round(ring.of, q, tol, budget, stop)?;
                    turns.is_some_and(|n| (n >= 1.0) == given.out)
                }
                None => false,
            });
        }
        Ok(idle)
    }

    /// The solids whose own polygons do not close: [`Soup::closed`] asks it of all together.
    fn open(&self, budget: &mut Budget, stop: &Stop) -> Result<BTreeSet<RegionId>, OffsetError> {
        let mut count: BTreeMap<(RegionId, usize, usize), i64> = BTreeMap::new();
        for poly in &self.polys {
            let mut from = poly.pts.last().copied().unwrap_or(0);
            walk(poly.pts.iter(), budget, stop, |&to| {
                let way = if from < to { 1 } else { -1 };
                *count
                    .entry((poly.of, from.min(to), from.max(to)))
                    .or_insert(0) += way;
                from = to;
            })?;
        }
        let mut open = BTreeSet::new();
        walk(count.iter(), budget, stop, |(&(of, ..), &n)| {
            if n != 0 {
                open.insert(of);
            }
        })?;
        Ok(open)
    }

    /// How often the polygons of the solid `of` wind round `q`; `None` where the rounding leaves it open.
    fn turns_round(
        &self,
        of: RegionId,
        q: Vec3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, OffsetError> {
        let mut seen = Seen::default();
        for poly in &self.polys {
            read(budget, 1, stop)?;
            if poly.of == of {
                self.see(poly, q, &mut seen, budget, stop)?;
            }
        }
        let whole = 4.0 * std::f64::consts::PI;
        let turns = seen.sum / whole;
        let nearest = turns.round();
        // Each corner is seen from `q` to the rounding of one difference: as if it stood that much off its
        // place, alike in every polygon it is of, so what is seen is closed too. That may not bring it to `q`.
        let steady = seen.far * f64::EPSILON <= ON * tol;
        let sure = (turns - nearest).abs() + seen.open / whole < 0.25;
        Ok((steady && sure).then_some(nearest))
    }

    /// Adds `poly` as seen from `q`, by the fan from its first corner.
    fn see(
        &self,
        poly: &Poly,
        q: Vec3,
        seen: &mut Seen,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        let mut first: Option<(Vec3, f64)> = None;
        let mut last: Option<(Vec3, f64)> = None;
        walk(poly.pts.iter(), budget, stop, |&p| {
            let to = self.point(p) - q;
            let to = (to, to.length());
            seen.far = seen.far.max(to.1);
            if let (Some(a), Some(b)) = (first, last) {
                seen.add(a, b, to);
            }
            if first.is_none() {
                first = Some(to);
            } else {
                last = Some(to);
            }
        })
    }
}

/// Solid angles summed, what rounding may have done to them, and the farthest corner seen.
#[derive(Default)]
struct Seen {
    sum: f64,
    open: f64,
    far: f64,
}

impl Seen {
    /// The triangle of three corners, each with its distance (Van Oosterom and Strackee 1983, as
    /// [`super::solid_angle`]). Its two parts are sums of products no larger than the three distances
    /// together, good to 32 `EPSILON` of that. Where the numerator may be of either sign and the
    /// denominator is not surely positive, the triangle may be on either side: that leaves it open.
    fn add(&mut self, (a, la): (Vec3, f64), (b, lb): (Vec3, f64), (c, lc): (Vec3, f64)) {
        let size = la * lb * lc;
        let num = a.dot(b.cross(c));
        let den = size + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
        let by = 32.0 * f64::EPSILON * size;
        let clear = num.abs().max(den) - by;
        // The sum's own rounding, too: a turn at most each time.
        self.open += if clear > 0.0 && clear.is_finite() {
            2.0 * by / clear + 32.0 * f64::EPSILON
        } else {
            f64::INFINITY
        };
        self.sum += 2.0 * scx_num::fmath::atan2(num, den);
    }
}

/// The middle of `ring`'s corners and how far rounding may have put it from there: summed from the first
/// corner, so that how far out the loop lies counts once.
fn middle(ring: &Ring, budget: &mut Budget, stop: &Stop) -> Result<(Vec3, f64), OffsetError> {
    let o = get(&ring.pts, 0, ZERO);
    let (mut sum, mut span) = (ZERO, 0.0_f64);
    walk(ring.pts.iter(), budget, stop, |&p| {
        sum += p - o;
        span = span.max((p - o).length());
    })?;
    let k = ring.pts.len().max(1) as f64;
    let q = o + sum * (1.0 / k);
    let out = o.length() + span;
    Ok((q, 2.0 * f64::EPSILON * ((k + 4.0) * span + out)))
}

/// How `ring`, laid on `on`, stands to the raw offset's polygons.
fn stands_to(
    ring: &Ring,
    on: Pl,
    sheets: &[Sheet],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stands, OffsetError> {
    // How far a corner goes as it is laid there, or any point of the hull.
    let (mut reach, mut goes) = (Reach::NONE, 0.0_f64);
    walk(ring.pts.iter(), budget, stop, |&p| {
        let (s, by) = off_plane(&on, p);
        reach = reach.with(p);
        goes = goes.max(s.abs() + by);
    })?;
    if goes > tol {
        return Ok(Stands::Cut);
    }
    let far = 2.0 * tol + goes;
    let mut touched: Option<(Vec3, f64)> = None;
    for some in sheets.chunks(CORNERS) {
        read(budget, some.len(), stop)?;
        for sheet in some.iter().filter(|s| !reach.apart(&s.reach, far)) {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            walk(ring.pts.iter(), budget, stop, |&p| {
                let (s, by) = off_plane(&sheet.pl, p);
                (lo, hi) = (lo.min(s - by), hi.max(s + by));
            })?;
            if lo.max(-hi) > sheet.off + far {
                continue;
            }
            // How far the loop may be past the polygon, on the side it has less of.
            let side = if hi > -lo { 1.0 } else { -1.0 };
            let past = (-lo).min(hi).max(0.0) + sheet.off + goes;
            let lean = on.n.cross(sheet.pl.n).length();
            let (q, by) = match touched {
                Some(q) => q,
                None => middle(ring, budget, stop)?,
            };
            let (s, round) = off_plane(&sheet.pl, q);
            let clear = side * s - round - by - sheet.off - goes > APART * tol;
            // Not the other way round: what is no number is a cut.
            if past <= ON * tol * lean && by <= tol && clear {
                touched = Some((q, by));
            } else {
                return Ok(Stands::Cut);
            }
        }
    }
    Ok(touched.map_or(Stands::Clear, |t| Stands::Touched(t.0)))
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

    fn asked(
        soup: &Soup,
        given: &Given,
        rings: &[&Ring],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<bool>, OffsetError> {
        let on = laid(rings, tol, budget, stop)?;
        soup.idle(given, rings, &on, tol, budget, stop)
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
            (level(80, [5.0, 10.0 + 9e-7], 5.0), None),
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
                asked(&cube, &given, rings, 1e-6, budget, stop)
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
            // The block's 24 corners by box and by edge, its 12 edges; then for each loop a unit, its box, the
            // 6 sides, a unit and its corners and a unit; and one reading of the 6 sides for the two.
            let (block, each, reading) = (24 + 24 + 12, 1 + 4 + 6 + 1 + 4 + 1, 6 + 24);
            assert_eq!(used(&of[..1]), block + each + reading);
            // The second looks for its plane among one.
            assert_eq!(used(&of[..2]), block + 2 * each + 1 + reading);
            let set = Stop::new();
            set.set();
            let late = told(&of, &mut Budget::unlimited(), &set);
            assert_eq!(late, Err(OffsetError::Stopped));
        }
    }

    /// The block from `lo` to `hi`, as a raw offset.
    fn brick(lo: Vec3, hi: Vec3) -> Soup {
        let mut s = cube();
        let at = |t: f64, lo: f64, hi: f64| if t > 5.0 { hi } else { lo };
        for p in &mut s.points {
            *p = Vec3::new(
                at(p.x, lo.x, hi.x),
                at(p.y, lo.y, hi.y),
                at(p.z, lo.z, hi.z),
            );
        }
        let c = [-lo.z, hi.z, -lo.y, hi.y, -lo.x, hi.x];
        for (pl, c) in s.planes.iter_mut().zip(c) {
            pl.c = c;
        }
        s
    }

    fn ring(pts: Vec<Vec3>, n: Vec3) -> Ring {
        Ring {
            ids: (0..pts.len()).collect(),
            pts,
            src: Src::Face(FaceId::from_raw(9)),
            of: RegionId::OUTSIDE,
            n,
        }
    }

    fn told(soup: &Soup, out: bool, rings: &[&Ring], tol: f64) -> Vec<bool> {
        let given = Given {
            out,
            rings: Vec::new(),
        };
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        asked(soup, &given, rings, tol, &mut all, &stop).unwrap()
    }

    /// 2^30 out a loop of 1,600 corners stands 2.4e-5 over a block's top, and the sum of its corners' places
    /// is rounded by more. It is out of the block, whichever loop on its plane is asked first; and one as
    /// much under the top is in it.
    #[test]
    fn a_loop_far_out_is_not_moved_by_the_sum_of_its_corners() {
        let z = 1_073_741_825.0 + 511.0 / 4_194_304.0;
        let round = |z: f64| {
            let at = |k: u32| {
                let t = std::f64::consts::TAU * f64::from(k) / 1600.0;
                let (s, c) = scx_num::fmath::sin_cos(t);
                Vec3::new(5.0 + 2.0 * c, 5.0 + 2.0 * s, z)
            };
            ring((0..1600).map(at).collect(), Vec3::Z)
        };
        let top = |h: f64| brick(Vec3::new(0.0, 0.0, h - 10.0), Vec3::new(10.0, 10.0, h));
        let (far, mut other) = (round(z), level(5000, [6.5, 7.5], z));
        let (above, below) = (top(z - 0.000_024), top(z + 0.000_024));
        for rings in [[&far, &other], [&other, &far]] {
            assert_eq!(told(&above, true, &rings, 1e-5), [false; 2]);
            assert_eq!(told(&above, false, &rings, 1e-5), [true; 2]);
            assert_eq!(told(&below, true, &rings, 1e-5), [true; 2]);
            assert_eq!(told(&below, false, &rings, 1e-5), [false; 2]);
        }
        // Sharing a corner's number, the two are read once.
        other.ids = vec![0, 5001, 5002, 5003];
        assert_eq!(told(&above, true, &[&other, &far], 1e-5), [false; 2]);
        assert_eq!(told(&below, true, &[&other, &far], 1e-5), [true; 2]);
    }

    /// A rectangle that leans by 2e-4 over 6 comes up to the block's top at its high side. Touching it, it
    /// is in the block. Past it by less than the zone it is not told, as the top runs well inside
    /// it; nor under it by less than that beside a corner of the top that stands off its plane.
    #[test]
    fn a_shallow_crossing_is_a_cut() {
        let mut cube = cube();
        let lean = |d: f64| {
            let (low, high) = (10.0 - 2e-4, 10.0 + d);
            let pts = vec![
                Vec3::new(2.0, 2.0, low),
                Vec3::new(8.0, 2.0, high),
                Vec3::new(8.0, 8.0, high),
                Vec3::new(2.0, 8.0, low),
            ];
            let n = Vec3::new(low - high, 0.0, 6.0);
            ring(pts, n / n.length())
        };
        for (d, want) in [
            (0.0, true),
            (1e-9, false),
            (1e-6, false),
            (9e-6, false),
            (1e-5, false),
            (1.1e-5, false),
            (3e-5, false),
            (1e-3, false),
        ] {
            assert_eq!(told(&cube, true, &[&lean(d)], 1e-5), [want], "{d}");
            assert_eq!(told(&cube, false, &[&lean(d)], 1e-5), [false], "{d}");
        }
        cube.points[7].z -= 5e-6;
        assert_eq!(told(&cube, true, &[&lean(0.0)], 1e-5), [false]);
    }

    /// The same rectangle as the top of a box, its high corners touching the block's top and a hair off the
    /// plane of its own face. Laid on the plane through its first corner it crosses the block's top elsewhere
    /// than its corners say: with that plane 1e-7 over them the full reading finds a strip 0.003 wide.
    /// Whichever corner is first, and to either side, a loop is told to do nothing only where that
    /// reading finds nothing.
    #[test]
    fn a_loop_is_told_as_the_full_reading_lays_it() {
        let read_full = |d: f64, first: usize| {
            let (low, high) = (10.0 - 2e-4, 10.0);
            let feet = [(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0)];
            let tops = [low, high, high, low];
            let at = |i: usize| {
                let (x, y) = feet[i % 4];
                Vec3::new(x, y, if i < 4 { 0.0 } else { tops[i - 4] })
            };
            let side = |ids: Vec<usize>, n: Vec3| Ring {
                pts: ids.iter().map(|&i| at(i)).collect(),
                ids,
                ..ring(Vec::new(), n)
            };
            // The face's plane rises to `10 + d` where the corners are at 10.
            let n = Vec3::new(low - (10.0 + d), 0.0, 6.0);
            let top = side(
                (0..4).map(|i| 4 + (i + first) % 4).collect(),
                n / n.length(),
            );
            let mut rings = vec![side(vec![3, 2, 1, 0], -Vec3::Z)];
            for (i, n) in [-Vec3::Y, Vec3::X, Vec3::Y, -Vec3::X]
                .into_iter()
                .enumerate()
            {
                let next = (i + 1) % 4;
                rings.push(side(vec![i, next, 4 + next, 4 + i], n));
            }
            let mut soup = cube();
            let idle = told(&soup, true, &[&top], 1e-5)[0];
            let c = top.pts[0].dot(top.n);
            let (m, c) = canonical(Pl { n: top.n, c });
            rings.push(top);
            soup.given = Some(Given { out: true, rings });
            let group = super::super::Group {
                m,
                c,
                polys: Vec::new(),
                gap: 0.0,
            };
            let mut all = Budget::unlimited();
            let made = soup.faces_on(&group, 1e-5, &[], &mut all, &Stop::new());
            (idle, made.unwrap().faces.len())
        };
        for first in 0..4 {
            assert_eq!(read_full(0.0, first), (true, 0), "{first}");
            for d in [1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1.5e-7, 1e-6, 5e-6] {
                for d in [d, -d] {
                    let (idle, faces) = read_full(d, first);
                    assert!(!idle || faces == 0, "{d} {first}: {faces}");
                }
            }
            for d in [1e-7, -1e-7] {
                assert!(!read_full(d, first).0, "{d} {first}");
            }
        }
        assert_eq!(read_full(1e-7, 0), (false, 1));
    }

    /// Two treads of one solid that lean by one in 30,000 and lie on one plane but for a hair, `h` and `j`
    /// over the block's top at x = 8. The first is in the block and told to do nothing; where the second is not,
    /// it is read on the plane of the first, as the full reading has it, and not on its own: that finds a
    /// strip 0.003 wide where it should not, or misses it.
    #[test]
    fn a_loop_that_does_nothing_still_sets_the_plane() {
        let lean = Vec3::new(-1.0, 0.0, 30_000.0);
        let lean = lean / lean.length();
        let tops = |h: f64, j: f64| {
            let z = |x: f64, d: f64| 10.0 + (x - 8.0) / 30_000.0 + d;
            let profile = [
                (2.0, 0.0),
                (8.0, 0.0),
                (8.0, z(8.0, j)),
                (5.0, z(5.0, j)),
                (5.0, 2.0),
                (4.0, 2.0),
                (4.0, z(4.0, h)),
                (2.0, z(2.0, h)),
            ];
            // The profile's corners at y = 2, then at y = 8.
            let side = |ids: Vec<usize>, n: Vec3| Ring {
                pts: ids
                    .iter()
                    .map(|&i| {
                        let (x, z) = profile[i % 8];
                        Vec3::new(x, if i < 8 { 2.0 } else { 8.0 }, z)
                    })
                    .collect(),
                ids,
                ..ring(Vec::new(), n)
            };
            let mut rings: Vec<Ring> = [6, 2, 0, 1, 3, 4, 5, 7]
                .into_iter()
                .map(|i| {
                    let k = (i + 1) % 8;
                    let ((x, z), (x2, z2)) = (profile[i], profile[k]);
                    let n = Vec3::new(z2 - z, 0.0, x - x2);
                    let n = if i == 6 || i == 2 {
                        lean
                    } else {
                        n / n.length()
                    };
                    side(vec![i, i + 8, k + 8, k], n)
                })
                .collect();
            rings.push(side((0..8).collect(), -Vec3::Y));
            rings.push(side((8..16).rev().collect(), Vec3::Y));
            rings
        };
        let sloping = |n: Vec3| n.x.abs() > 1e-9 && n.z.abs() > 0.5;
        for (h, j, needed, faces) in [
            (0.0, 0.0, false, 0),
            (1e-7, 0.0, true, 1),
            (0.0, 1e-7, true, 0),
            (-1e-7, 0.0, true, 0),
            (1e-7, 1e-7, true, 1),
            (1e-6, 0.0, true, 1),
            (0.0, 1e-6, true, 0),
        ] {
            let mut soup = cube();
            let rings = tops(h, j);
            let own = rings[0].pts[0].dot(lean);
            soup.given = Some(Given { out: true, rings });
            let (mut all, stop) = (Budget::unlimited(), Stop::new());
            let mut read_on = |c: f64| {
                let group = super::super::Group {
                    m: lean,
                    c,
                    polys: Vec::new(),
                    gap: 0.0,
                };
                let made = soup.faces_on(&group, 1e-5, &[], &mut all, &stop);
                made.unwrap().faces.len()
            };
            assert_eq!(read_on(own), faces, "{h} {j}");
            let made = soup.groups(1e-5, &mut Budget::unlimited(), &stop).unwrap();
            let on: Vec<f64> = made.iter().filter(|g| sloping(g.m)).map(|g| g.c).collect();
            let want = if needed { vec![own] } else { vec![] };
            assert_eq!(on, want, "{h} {j}");
            // Every plane left out holds nothing, and the others are those of the full reading, in its order.
            let rings: Vec<&Ring> = soup.given.iter().flat_map(|g| &g.rings).collect();
            let raw = made.iter().filter(|g| !g.polys.is_empty());
            let raw: Vec<Pl> = raw.map(|g| Pl { n: g.m, c: g.c }).collect();
            let same = |a: &Pl, b: &Pl| {
                (a.n - b.n).max_dimension() <= SAME_DIR && (a.c - b.c).abs() <= 1e-5
            };
            let mut full: Vec<Pl> = Vec::new();
            for r in rings {
                let pl = canonical_of(r);
                if !raw.iter().chain(&full).any(|g| same(g, &pl)) {
                    full.push(pl);
                }
            }
            let mut left = made.iter().filter(|g| g.polys.is_empty()).peekable();
            for pl in full {
                if left
                    .next_if(|g| g.m == pl.n && g.c.to_bits() == pl.c.to_bits())
                    .is_none()
                {
                    let group = super::super::Group {
                        m: pl.n,
                        c: pl.c,
                        polys: Vec::new(),
                        gap: 0.0,
                    };
                    let mut all = Budget::unlimited();
                    let read = soup.faces_on(&group, 1e-5, &[], &mut all, &stop).unwrap();
                    assert!(read.faces.is_empty(), "{h} {j}");
                }
            }
            assert!(left.next().is_none(), "{h} {j}");
        }
    }

    fn canonical_of(ring: &Ring) -> Pl {
        let c = ring.pts[0].dot(ring.n);
        let (n, c) = canonical(Pl { n: ring.n, c });
        Pl { n, c }
    }

    /// Two solids that close only together: neither's winding number is whole, and nothing is told of
    /// either. A third that closes by itself is told.
    #[test]
    fn a_solid_that_does_not_close_by_itself_is_not_told() {
        let mut soup = cube();
        let [left, whole] = [1, 2].map(RegionId::from_raw);
        soup.polys[0].of = left;
        let second = cube().polys.into_iter().map(|p| Poly { of: whole, ..p });
        soup.polys.extend(second);
        soup.on.extend(0..6);
        assert!(soup.closed());
        for (of, want) in [(RegionId::OUTSIDE, false), (left, false), (whole, true)] {
            let mut inner = level(0, [2.0, 8.0], 5.0);
            inner.of = of;
            assert_eq!(told(&soup, true, &[&inner], 1e-6), [want]);
        }
    }

    /// Loops drawn at random, level and leaning, near the sides of a block that is turned and set far out,
    /// their corners a few zones to either side of the planes. One told to do nothing going out has every
    /// corner in the block but for a 64th of a zone, and going in has no point of its hull in it.
    #[test]
    fn no_loop_near_a_side_is_told_wrongly() {
        let mut draw = scx_base::hash::Rng::new(11_837);
        let mut some = move || draw.next_f64();
        let (tol, mut told_in, mut told_out) = (1e-5, 0, 0);
        for i in 0..40_000_u32 {
            let far = [0.0, 1e3, 1e5, 1e7][(i % 4) as usize];
            let o = Vec3::new(some() - 0.5, some() - 0.5, some() - 0.5) * (2.0 * far);
            let t = if i % 8 < 4 { 0.0 } else { some() };
            let (s, c) = scx_num::fmath::sin_cos(t);
            // Turned about z, then about x.
            let turn = |p: Vec3| {
                let p = Vec3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z);
                Vec3::new(p.x, c * p.y - s * p.z, s * p.y + c * p.z)
            };
            let mut soup = cube();
            for p in &mut soup.points {
                *p = o + turn(*p);
            }
            for (pl, poly) in soup.planes.iter_mut().zip(&soup.polys) {
                pl.n = turn(pl.n);
                pl.c = pl.n.dot(get(&soup.points, poly.pts[0], ZERO));
            }
            // A corner on the bottom or the top of the box the loop is drawn in, or a hair to a side of it.
            let hair = |r: f64| (r - 0.5) * [0.0, 1e-8, 4e-6, 4e-5, 1.0][(i / 8 % 5) as usize];
            let end = |r: f64| if r < 0.5 { 0.0 } else { 10.0 };
            let (a, b) = (some() * 4.0, 6.0 + some() * 4.0);
            let base = end(some());
            let heights = [
                base + hair(some()),
                base + hair(some()),
                if some() < 0.5 { base } else { 5.0 } + hair(some()),
            ];
            let b = if some() < 0.3 { 10.0 + hair(some()) } else { b };
            // Three corners set the plane, and the fourth is on it.
            let [p, q, r] = [
                Vec3::new(a, a, heights[0]),
                Vec3::new(b, a, heights[1]),
                Vec3::new(b, b, heights[2]),
            ];
            let own = [p, q, r, p + (r - q)];
            let n = (q - p).cross(r - q);
            let loop_ = ring(own.map(|p| o + turn(p)).to_vec(), turn(n / n.length()));
            // How far in the block a place is, by its planes: less than none outside.
            let deep = |p: Vec3| {
                let to = soup.planes.iter().map(|pl| pl.c - pl.n.dot(p));
                to.fold(f64::INFINITY, f64::min)
            };
            let slack = tol / 64.0 + 1e-15 * far * 8.0;
            if told(&soup, true, &[&loop_], tol)[0] {
                told_in += 1;
                let least = loop_.pts.iter().map(|&p| deep(p)).fold(1.0, f64::min);
                assert!(least >= -slack, "{i}: {least:e}");
            }
            if told(&soup, false, &[&loop_], tol)[0] {
                told_out += 1;
                let [p, q, _, r] = loop_.pts[..] else {
                    unreachable!()
                };
                for k in 0..=20 {
                    for l in 0..=20 {
                        let to = [k, l].map(|k| f64::from(k) / 20.0);
                        let at = p + (q - p) * to[0] + (r - p) * to[1];
                        assert!(deep(at) <= slack, "{i}: {:e}", deep(at));
                    }
                }
            }
        }
        assert!(told_in > 1000 && told_out > 300, "{told_in} {told_out}");
    }

    /// A stop that comes while one long loop is walked is heard within [`CORNERS`] of its corners, and the
    /// walk is paid as it goes.
    #[test]
    fn a_long_loop_is_paid_and_heard_on_the_way() {
        let n = 5 * CORNERS;
        let (stop, mut read) = (Stop::new(), 0);
        let made = walk(0..n, &mut Budget::unlimited(), &stop, |i| {
            read += 1;
            if i == 1500 {
                stop.set();
            }
        });
        assert_eq!((made, read), (Err(OffsetError::Stopped), 2 * CORNERS));
        let (mut short, mut read) = (Budget::new(1500), 0);
        let made = walk(0..n, &mut short, &Stop::new(), |_| read += 1);
        assert_eq!((made, read), (Err(OffsetError::Exhausted), CORNERS));
        // Every walk over a loop goes by it: no more of a long one is paid at once.
        let round = |k: usize| {
            let (s, c) = scx_num::fmath::sin_cos(std::f64::consts::TAU * k as f64 / n as f64);
            Vec3::new(5.0 + 5.0 * c, 5.0 + 5.0 * s, 5.0)
        };
        let long = ring((0..n).map(round).collect(), Vec3::Z);
        let given = Given {
            out: true,
            rings: Vec::new(),
        };
        let cube = cube();
        let ask = |budget: &mut Budget| asked(&cube, &given, &[&long], 1e-6, budget, &Stop::new());
        let mut all = Budget::unlimited();
        assert_eq!(ask(&mut all), Ok(vec![true]));
        for part in 1..60 {
            let limit = all.used() * part / 60;
            let mut short = Budget::new(limit);
            assert_eq!(ask(&mut short), Err(OffsetError::Exhausted));
            assert!(short.used() <= limit + 1);
        }
    }
}
