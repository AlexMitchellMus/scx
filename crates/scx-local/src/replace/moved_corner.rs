// Written for solidcorex. Apache-2.0.
//! Where a move takes a corner (row `PF10145`): the place its new crossing is looked for from.
//!
//! Three faces moved along their normals keep a corner between them, and the corner runs along
//! a path as they go. Their new surfaces may cross at other places too: the flat end of a
//! thread's groove cuts the flank once a turn. The crossing nearest the *old* corner is then the
//! wrong one as soon as the move carries the corner past half way to the next turn (from a wall of
//! about 0.43 at pitch 1), and each such corner still lies on all its faces.
//!
//! **The path.** With `f_i(x)` the signed gap of `x` from face `i`'s new surface along that
//! surface's normal `n_i`, and `d_i` the face's move along it, the corner after the part `s` of
//! the move is where `f_i(x) = (s - 1) d_i`. It is followed from the old corner, `f_i = -d_i`, in
//! `N` equal steps, each solving `n_i . dx = (target - f_i)` at the last place, and closed by the
//! same solve at the new surfaces until it stands still. Only the new surfaces are read, so a
//! face that must run on past its end to the corner is read where it does.
//!
//! **How far a step may be off.** A step of length `v` turns the normals by at most `K_i v`, `K_i`
//! the larger principal curvature of face `i`'s parallel surface through the place. With `c_i` the
//! columns of the inverse of the three normals, `h = v sum |c_i| K_i` is Newton's `h` of
//! Kantorovich's theorem: under one half the solve goes to the crossing it started beside. `N` is
//! taken up front so that `h` is at most [`STEP`] at the old corner, and a step that finds it over
//! [`HOLD`] ends the reading. The curvatures are read at the places, not bounded between them, so
//! this is a reading, not a proof.
//!
//! **What it decides.** Nothing but which of the crossings found is the corner. A crossing is
//! within the tolerance of its three surfaces, so within `sqrt(3) |c| tol` of the corner they
//! share, `|c|` the inverse's Frobenius norm. The crossings that near the place are kept, where
//! every other is farther by that much again; else, and wherever the path is not read (a face
//! whose move the caller does not give, normals with a triple product under [`SQUARE`], more than
//! [`MOST`] steps, a surface that ends first), the old corner decides as it does without it.
//!
//! The pin takes the crossing nearest the old corner (`trim_extended_edge_ends`), and has this
//! rule for the corners of a rounded thread alone (`thread_land_end_on_original_turn`: "use this
//! end instead of a root on another turn").

use std::collections::BTreeMap;

use scx_brep::{FaceId, VertexId};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{SIDES, SQUARE, Work, absent};
use crate::error::LocalError;

/// Newton's `h` a step is sized to.
const STEP: f64 = 0.125;
/// Newton's `h` past which a step is not taken: half of what the theorem allows.
const HOLD: f64 = 0.25;
/// The most steps the path is followed in.
const MOST: u32 = 64;
/// The most solves that close the path, or find a foot. Each squares the last one's error.
const SOLVES: u32 = 12;

/// How the faces move, as the caller gives it, and the places read from it.
#[derive(Default)]
pub(crate) struct Moves {
    /// Each moved face's distance along its old surface's natural normal; a face not named
    /// here stays. Empty where the caller knows none: no place is read.
    pub(crate) along: BTreeMap<FaceId, f64>,
    places: BTreeMap<(VertexId, [FaceId; 3]), Option<Place>>,
}

impl Moves {
    /// The moves `along`, no place read yet.
    pub(crate) const fn new(along: BTreeMap<FaceId, f64>) -> Self {
        Self {
            along,
            places: BTreeMap::new(),
        }
    }
}

/// Where three moved faces take their corner.
#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    pub(super) at: Point3,
    /// How far a crossing of the three may stand from it.
    pub(super) off: f64,
}

impl Place {
    /// Which of the crossings `far` from the place are the corner: those within reach of it, where
    /// every other is farther than the nearest by the reach again. `None` where that is not told.
    pub(super) fn tells(&self, far: &[f64]) -> Option<Vec<bool>> {
        let near = far.iter().copied().fold(f64::INFINITY, f64::min);
        let kept: Vec<bool> = far.iter().map(|&d| d <= self.off).collect();
        let clear = far
            .iter()
            .zip(&kept)
            .all(|(&d, &kept)| kept || d > near + self.off);
        (kept.contains(&true) && clear).then_some(kept)
    }
}

/// One face of the corner: its new surface, its move along that surface's normal and the foot
/// followed on it.
struct Side {
    surface: Surface,
    move_by: f64,
    uv: Point2,
}

/// A face at a place: the signed gap from its new surface, the normal and the larger curvature
/// of the parallel surface there.
struct Stand {
    gap: f64,
    normal: Vec3,
    bend: f64,
}

impl Side {
    /// The face at `x`, its foot found from the last one; `None` where the surface ends or
    /// folds before it.
    fn stand(&mut self, x: Point3, still: f64) -> Option<Stand> {
        let domain = self.surface.domain();
        for _ in 0..SOLVES {
            let j = self.surface.jet::<2>(self.uv, SIDES);
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            let to = x - j.get(0, 0)?.to_point();
            let (e, f, g) = (
                su.dot(su) - to.dot(j.get(2, 0)?),
                su.dot(sv) - to.dot(j.get(1, 1)?),
                sv.dot(sv) - to.dot(j.get(0, 2)?),
            );
            let (a, b) = (to.dot(su), to.dot(sv));
            let det = e * g - f * f;
            if !(e > 0.0 && det > 0.0) {
                return None;
            }
            let (du, dv) = ((a * g - b * f) / det, (b * e - a * f) / det);
            self.uv = Point2::new(self.uv.x + du, self.uv.y + dv);
            if !(domain.u.holds(self.uv.x) && domain.v.holds(self.uv.y)) {
                return None;
            }
            if (su * du + sv * dv).length() <= still {
                let normal = self.surface.normal(self.uv, SIDES)?.as_vec();
                let gap = (x - self.surface.point(self.uv)).dot(normal);
                let mut bend = 0.0_f64;
                for k in self.surface.principal_curvatures(self.uv, SIDES)? {
                    let room = 1.0 - k * gap;
                    if room <= 0.0 {
                        return None;
                    }
                    bend = bend.max((k / room).abs());
                }
                return Some(Stand { gap, normal, bend });
            }
        }
        None
    }
}

/// The columns of the inverse of three normals; `None` where they are nearly dependent.
fn inverse([a, b, c]: [Vec3; 3]) -> Option<[Vec3; 3]> {
    let det = a.dot(b.cross(c));
    (det.abs() > SQUARE).then(|| [b.cross(c), c.cross(a), a.cross(b)].map(|x| x / det))
}

/// The corner of `sides` followed from `old`, and the Frobenius norm of the inverse there.
fn followed(sides: &mut [Side; 3], old: Point3, still: f64) -> Option<(Point3, f64)> {
    let mut x = old;
    // the solve toward the part `left` of the moves still to go, with its `h`
    let mut solve = |x: Point3, left: f64| -> Option<(Vec3, f64, f64)> {
        let [a, b, c] = sides;
        let (da, db, dc) = (a.move_by, b.move_by, c.move_by);
        let at = [a.stand(x, still)?, b.stand(x, still)?, c.stand(x, still)?];
        let columns = inverse([at[0].normal, at[1].normal, at[2].normal])?;
        let mut dx = Vec3::ZERO;
        let (mut turn, mut norm) = (0.0, 0.0);
        for ((side, column), by) in at.iter().zip(columns).zip([da, db, dc]) {
            dx += column * (-left * by - side.gap);
            turn += column.length() * side.bend;
            norm += column.dot(column);
        }
        Some((dx, dx.length() * turn, norm.sqrt()))
    };
    let (_, h, _) = solve(x, 0.0)?;
    let steps = (h / STEP).ceil().max(1.0);
    if steps > f64::from(MOST) {
        return None;
    }
    let mut k = 1.0;
    while k <= steps {
        let (dx, h, _) = solve(x, 1.0 - k / steps)?;
        if h.is_nan() || h > HOLD {
            return None;
        }
        x += dx;
        k += 1.0;
    }
    for _ in 0..SOLVES {
        let (dx, h, norm) = solve(x, 0.0)?;
        if h.is_nan() || h > HOLD {
            return None;
        }
        x += dx;
        if dx.length() <= still {
            return Some((x, norm));
        }
    }
    None
}

impl Work<'_, '_> {
    /// Where the moves of `faces` take their corner `v`, at `old` (module docs); read once.
    ///
    /// # Errors
    ///
    /// Those of the feet of the old corner and of its images on the new surfaces.
    pub(super) fn moved_corner(
        &mut self,
        v: VertexId,
        old: Point3,
        mut faces: [FaceId; 3],
    ) -> Result<Option<Place>, LocalError> {
        faces.sort_unstable();
        if !faces.iter().any(|f| self.moves.along.contains_key(f)) {
            return Ok(None);
        }
        if let Some(&known) = self.moves.places.get(&(v, faces)) {
            return Ok(known);
        }
        let place = self.read_corner(old, faces)?;
        self.moves.places.insert((v, faces), place);
        Ok(place)
    }

    fn read_corner(
        &mut self,
        old: Point3,
        [a, b, c]: [FaceId; 3],
    ) -> Result<Option<Place>, LocalError> {
        let (Some(a), Some(b), Some(c)) = (
            self.corner_side(a, old)?,
            self.corner_side(b, old)?,
            self.corner_side(c, old)?,
        ) else {
            return Ok(None);
        };
        let still = 1.0e-3 * self.tol;
        Ok(
            followed(&mut [a, b, c], old, still).map(|(at, norm)| Place {
                at,
                off: 3.0_f64.sqrt() * norm.max(1.0) * self.tol,
            }),
        )
    }

    /// Face `f` at its old corner `old`: its new surface, with the foot there of the corner's own
    /// image. `None` where the new surface does not hold that image, so is not the old one moved
    /// by the distance given.
    fn corner_side(&mut self, f: FaceId, old: Point3) -> Result<Option<Side>, LocalError> {
        let by = self.moves.along.get(&f).copied().unwrap_or(0.0);
        let was = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let was = was.surface().clone();
        let (uv, _) = self.foot(&was, old)?;
        let Some(n) = was.normal(uv, SIDES) else {
            return Ok(None);
        };
        let surface = self.surface_of(f)?.clone();
        let (uv, d) = self.foot(&surface, old + n.as_vec() * by)?;
        let Some(m) = surface.normal(uv, SIDES).filter(|_| d <= self.tol) else {
            return Ok(None);
        };
        let move_by = if m.as_vec().dot(n.as_vec()) < 0.0 {
            -by
        } else {
            by
        };
        Ok(Some(Side {
            surface,
            move_by,
            uv,
        }))
    }
}

#[cfg(test)]
mod tests {
    use scx_num::vector3d::{Point3, Vec3};

    use super::{Place, inverse};

    #[test]
    fn a_place_tells_only_where_the_other_crossings_stand_clear() {
        let place = Place {
            at: Point3::new(0.0, 0.0, 0.0),
            off: 0.1,
        };
        assert_eq!(place.tells(&[1.0, 0.05]), Some(vec![false, true]));
        // two at the place: both stay for the old corner to choose from
        assert_eq!(
            place.tells(&[0.05, 0.02, 1.0]),
            Some(vec![true, true, false])
        );
        // one beside it, not clear of the nearest
        assert_eq!(place.tells(&[0.05, 0.12]), None);
        // none of them is the corner
        assert_eq!(place.tells(&[0.5, 1.0]), None);
    }

    #[test]
    fn three_nearly_dependent_normals_have_no_inverse() {
        let lean = |t: f64| Vec3::new(1.0, t, 0.0);
        assert!(inverse([Vec3::X, lean(1.0e-4), Vec3::Z]).is_none());
        let [a, b, c] = inverse([Vec3::X, lean(1.0), Vec3::Z]).unwrap_or([Vec3::ZERO; 3]);
        // x = 2, x + y = 5, z = 7
        let x = a * 2.0 + b * 5.0 + c * 7.0;
        assert!((x - Vec3::new(2.0, 3.0, 7.0)).length() < 1.0e-15);
    }
}
