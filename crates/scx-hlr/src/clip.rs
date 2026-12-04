// Written for solidcorex. Apache-2.0.
//! A strip of a plane where a straight silhouette is suppressed, for example where a cut on
//! either side of a section jog hides an apparent contour between the cut faces (#23856; the
//! pin's `hlr::silhouette::SilhouetteClip`).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `SilhouetteClip::new` (`None` for a bad strip) | [`SilhouetteClip::new`] ([`BadClip`], typed) |
//! | `SilhouetteClip::remaining` | [`SilhouetteClip::remaining`] (whole; the box test `slab` is the strip's two axes: the strip has no extent across its normal) |
//! | `Prepared::clip_silhouettes`, `omit_edges`, `restrict_line_edge` | not here: the scene's drawing takes no per-edge ranges yet |

use core::fmt;

use scx_num::vector3d::{Point3, Vec3};

/// Why a strip is not one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BadClip {
    /// `start` and `end` are the same point, or `up` has no length.
    NoDirection,
    /// The base and `up` are not perpendicular.
    NotPerpendicular,
    /// The tolerance is negative or not finite.
    BadTolerance,
    /// A height range that is not finite and increasing, or ranges that are not sorted and
    /// disjoint.
    BadHeights,
}

impl fmt::Display for BadClip {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoDirection => "a strip of no base or no up direction",
            Self::NotPerpendicular => "the strip's base and up are not perpendicular",
            Self::BadTolerance => "the tolerance must be finite and not negative",
            Self::BadHeights => "the heights must be finite, increasing, sorted and disjoint",
        })
    }
}

impl core::error::Error for BadClip {}

/// A strip of a plane where a straight silhouette is suppressed.
#[derive(Debug, Clone, PartialEq)]
pub struct SilhouetteClip {
    origin: Point3,
    along: Vec3,
    up: Vec3,
    normal: Vec3,
    width: f64,
    heights: Vec<[f64; 2]>,
    tolerance: f64,
}

impl SilhouetteClip {
    /// The strip spans from `start` to `end` along its base, and across sorted disjoint
    /// `heights` along `up`. The two directions must be perpendicular.
    ///
    /// # Errors
    ///
    /// [`BadClip`] for a base or `up` of no length, directions not perpendicular, a tolerance
    /// that is negative or not finite, or heights not finite, increasing, sorted and disjoint.
    pub fn new(
        start: Point3,
        end: Point3,
        up: Vec3,
        heights: Vec<[f64; 2]>,
        tolerance: f64,
    ) -> Result<Self, BadClip> {
        let base = end - start;
        let (Some(along), Some(up)) = (base.normalized(), up.normalized()) else {
            return Err(BadClip::NoDirection);
        };
        let (along, up) = (along.as_vec(), up.as_vec());
        // perpendicular within the pin's 1e-9 (a cosine)
        if along.dot(up).abs() > 1e-9 {
            return Err(BadClip::NotPerpendicular);
        }
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(BadClip::BadTolerance);
        }
        if !heights
            .iter()
            .all(|&[lo, hi]| lo.is_finite() && hi.is_finite() && lo < hi)
            || !heights
                .windows(2)
                .all(|w| matches!(w, [[_, hi], [lo, _]] if hi <= lo))
        {
            return Err(BadClip::BadHeights);
        }
        Ok(Self {
            origin: start,
            along,
            up,
            normal: along.cross(up),
            width: base.length(),
            heights,
            tolerance,
        })
    }

    /// The strip moved by `by` (a scene's offset).
    #[must_use]
    pub fn moved(mut self, by: Vec3) -> Self {
        self.origin += by;
        self
    }

    /// Keep the parts of a line's sorted, disjoint parameter ranges that fall outside the
    /// strip. Parameters run from 0 at `a` to 1 at `b`, with all ranges inside `[0, 1]`.
    #[must_use]
    pub fn remaining(&self, a: Point3, b: Point3, ranges: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        if ranges.is_empty() {
            return ranges;
        }
        let (a, b) = (a - self.origin, b - self.origin);
        if !(self.normal.dot(a).abs() <= self.tolerance
            && self.normal.dot(b).abs() <= self.tolerance)
        {
            return ranges;
        }
        // the line in the strip's plane: (along, up) coordinates
        let local = |p: Vec3| [self.along.dot(p), self.up.dot(p)];
        let (p, d) = (local(a), local(b - a));
        let len = (b - a).length();
        if !(len.is_finite() && len > 0.0) {
            return ranges;
        }
        let tol = self.tolerance;
        let mut cuts: Vec<[f64; 2]> = self
            .heights
            .iter()
            .filter_map(|&[lo, hi]| {
                slab(p, d, [-tol, lo], [self.width + tol, hi]).filter(|&[lo, hi]| lo < hi)
            })
            .collect();
        if cuts.is_empty() {
            return ranges;
        }
        // The heights map to parameters in reverse order when the silhouette runs down.
        if d[1] < 0.0 {
            cuts.reverse();
        }
        let eps = tol / len;
        let mut kept = Vec::new();
        for [lo, hi] in ranges {
            let first = cuts.partition_point(|&[_, end]| end <= lo);
            if cuts.get(first).is_none_or(|&[start, _]| start >= hi) {
                kept.push([lo, hi]);
                continue;
            }
            let mut cursor = lo;
            for &[a, b] in cuts
                .iter()
                .skip(first)
                .take_while(|&&[start, _]| start < hi)
            {
                if a > cursor + eps {
                    kept.push([cursor, a]);
                }
                cursor = cursor.max(b);
            }
            if hi > cursor + eps {
                kept.push([cursor, hi]);
            }
        }
        kept
    }
}

/// The ray parameter range, from 0 on, inside the box `lo`..`hi` (the pin's `slab`, in the
/// strip's two axes).
fn slab(p: [f64; 2], d: [f64; 2], lo: [f64; 2], hi: [f64; 2]) -> Option<[f64; 2]> {
    let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..2 {
        let (Some(&o), Some(&dd), Some(&a), Some(&b)) = (p.get(k), d.get(k), lo.get(k), hi.get(k))
        else {
            return None;
        };
        if dd.abs() < 1e-300 {
            if o < a || o > b {
                return None;
            }
        } else {
            let (x, y) = ((a - o) / dd, (b - o) / dd);
            t0 = t0.max(x.min(y));
            t1 = t1.min(x.max(y));
        }
    }
    (t1 >= t0.max(0.0)).then_some([t0.max(0.0), t1])
}
