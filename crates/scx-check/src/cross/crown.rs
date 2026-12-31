// Written for solidcorex. Apache-2.0.
//! Two rounds whose crowns lie in one plane, asked beside the crossing of their rails (#3604).
//!
//! A round of a disc's rim and a round of a bore's rim, both in the disc's top, are two tori with
//! parallel axes, their crowns (the circles they leave the top on, the rails) in one plane. Where
//! the rails cross both normals are the top's, so no angle is proved between the tori there
//! (module doc of [`super`], "Narrow asks across a crossing"), and they lie within the allowance of
//! each other for some microns to every side. A rim of one face that runs over the other there was scored
//! as inside it, as if the two were one surface. It bounds a wedge that opens with the square of the
//! distance from the crossing.
//!
//! **What the tori share.** At a drop `h` below the plane a torus of radii `R`, `r` is at the
//! distances `R + g` and `R - g` from its axis, `g = sqrt(h (2 r - h))`. With `s = sqrt h`,
//! `g(s) = s sqrt(2 r - s^2)`, so with `a = R_a ± g_a(s)` and `b = R_b ± g_b(s)` the common points
//! at that drop are the two crossings of two circles, their centres `d` apart:
//! `x = (d^2 + a^2 - b^2) / 2 d`, `y = ± sqrt(a^2 - x^2)`. Those eight curves of `s` are all the
//! common points at that drop. `g` grows with `s`, so past both rails there is one, and
//! the height between the tori has one sign on each side of it.
//!
//! **Read as chords.** For `s^2 <= r / 4`: `|g'| <= sqrt(2 r)` and `|g''| = 3 s / q + s^3 / q^3 < 1.2`,
//! `q = sqrt(2 r - s^2)`. These bound the second derivatives of `x` and of `y` (`y` away from 0), and a
//! chord over a step `t` of `s` is within `t^2 / 8` times that of the curve. The stored planes may be
//! `e` apart by rounding: one torus is then read at a drop up to `e` off, which moves its `g` by
//! at most `sqrt(2 r) (sqrt(s^2 + e) - s)`, and the point by that times the rate the crossing moves
//! at. Each chord claims both, and the rounding of its ends.
//!
//! **The rule** ([`Crowns::read`]). The shared piece an ask found on two such tori is a wedge, and no
//! boundary is scored for it, where
//! 1. every chord in the images of both the ask's boxes, widened as the stretches of a boundary scored for
//!    the piece are, scores within the allowance, as any
//!    crossing curve of the pair is scored: no common point there is deeper than that in both faces; and
//! 2. every edge the faces share there is within the allowance of the curve that
//!    leaves the rails on its side of them, and there is one there or by another such piece of the pair. A face's own
//!    seam that the other face ends on is left out: it is no cut of the two. An edge that leaves the
//!    curve is a cut in the wrong place, and the boundaries are scored as before.
//!
//! That is asked as low as the ask's shared pieces reach. A drop is a matter of the tube's angle alone, so the
//! lowest point of a piece is at one of its corners. Lower down the ask names the curves themselves, and
//! they are scored as before.
//!
//! Anything not proved is scored as before, so a crossing deeper than the allowance is found as it was.

use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::SharedRegion;
use scx_surface::{Surface, Torus};

use super::{Bound, Halt, Item, Outcome, Pair, boxed, claim_of, spend};
use crate::error::CheckError;

/// The most chords a curve is read in: a bound on the work. A curve that needs more is not read.
const CHORDS: usize = 64;

/// The most pieces the shared edges are cut into: a bound on the work. Edges that need more are not
/// proved along the curve.
const PIECES: usize = 512;

/// What a bound worked out in a few products and roots is raised by, for their rounding.
const UP: f64 = 1.0 + 1e-9;

/// The curves two such tori share in an ask's images.
pub(super) struct Crowns {
    chords: Vec<Chord>,
    images: [Extent3d; 2],
    /// How far past them the edges are read.
    margin: f64,
    slab: Slab,
    /// Each torus's centre and major radius.
    rings: [(Point3, f64); 2],
    up: Vec3,
}

/// The points no more than `drop` below the plane of the crowns, a point `at` of which is given.
struct Slab {
    up: Vec3,
    at: Point3,
    drop: f64,
}

impl Slab {
    /// The least and the most a point of `bx` is below the crowns.
    fn drops(&self, bx: &[Ivl; 3]) -> [f64; 2] {
        let o = [self.at.x, self.at.y, self.at.z];
        let up = [self.up.x, self.up.y, self.up.z];
        let mut out = [0.0; 2];
        for ((c, i), o) in up.iter().zip(bx).zip(o) {
            let (p, q) = (c * (i.lo - o), c * (i.hi - o));
            out[0] -= p.max(q);
            out[1] -= p.min(q);
        }
        out
    }
}

/// What is proved of an ask's shared piece.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Reading {
    /// It is a wedge: the faces share the edge it opens from there.
    Wedge,
    /// No common point there is deep in both faces, and they share no edge there.
    Clear,
    /// Nothing.
    Open,
}

/// A chord of one of the curves.
struct Chord {
    line: Curve,
    /// How far the curve may be from it.
    off: f64,
    /// Which side of each rail the curve leaves them on: 1 outside the ring's major radius, -1 within.
    sides: [f64; 2],
}

/// A torus as the ring of one of its crowns.
struct Ring {
    major: f64,
    minor: f64,
}

/// `(R + g)`'s share of a ring at `s`, and its bound over `[0, s]`.
fn half_width(r: f64, s: f64) -> f64 {
    s * (2.0 * r - s * s).max(0.0).sqrt()
}

impl Crowns {
    /// Of the surfaces `on`, asked over boxes with these `images`, as low as the pieces `shared` the ask
    /// found on them; `None` where they are not two tori
    /// with one crown plane, or the images reach too low or too near the line of their centres for the
    /// bounds above.
    // perf: up to eight times `CHORDS` chords, a unit each, only for an ask that names a shared piece
    // of two tori whose crowns are in one plane.
    pub(super) fn of(
        on: [&Surface; 2],
        images: [Option<Extent3d>; 2],
        shared: &[SharedRegion],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Halt> {
        let ([Surface::Torus(a), Surface::Torus(b)], [Some(ia), Some(ib)]) = (on, images) else {
            return Ok(None);
        };
        let images = [ia, ib];
        // As far past the images as a boundary near the shared piece is scored.
        let margin = 2.0 * allowed;
        let Some((ring, up, reach, apart)) = crowns(a, b, &images) else {
            return Ok(None);
        };
        let [ra, rb] = &ring;
        let least = ra.minor.min(rb.minor);
        let (oa, ob) = (a.frame().origin(), b.frame().origin());
        // Below the shared piece the ask's own curves are read: this is asked a little past it.
        let drop = 4.0 * reach.min(deepest(on, shared, oa + up * ra.minor, up, budget, stop)?);
        if drop.is_nan() || drop < 0.0 || drop > 0.25 * least {
            return Ok(None);
        }
        let most = drop.sqrt() * UP;
        let between = ob - oa;
        let flat = between - up * between.dot(up);
        let d = flat.length();
        let size = [oa, ob]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(ra.major + rb.major + ra.minor + rb.minor, |m, c| {
                m.max(c.abs())
            });
        let round = 64.0 * f64::EPSILON * size;
        if d <= 1e3 * round {
            return Ok(None);
        }
        let (ex, ey) = (flat / d, up.cross(flat / d));
        // The bounds over `[0, most]` (module doc, "Read as chords").
        let (ga, gb) = (
            half_width(ra.minor, most) * UP,
            half_width(rb.minor, most) * UP,
        );
        let (wide_a, wide_b) = (ra.major + ga, rb.major + gb);
        let x_0 = (d * d + ra.major * ra.major - rb.major * rb.major) / (2.0 * d);
        let x_most = (x_0.abs() + (wide_a * ga + wide_b * gb) / d) * UP + round;
        let low = ra.major - ga;
        let y_least = ((low * low) / UP - x_most * x_most).max(0.0).sqrt() / UP;
        if low <= 0.0 || rb.major <= gb || y_least <= round {
            return Ok(None);
        }
        let (a_1, b_1) = ((2.0 * ra.minor).sqrt(), (2.0 * rb.minor).sqrt());
        let x_1 = (wide_a * a_1 + wide_b * b_1) / d;
        let x_2 = (a_1 * a_1 + b_1 * b_1 + 1.2 * (wide_a + wide_b)) / d;
        let y_1 = (wide_a * a_1 + x_most * x_1) / y_least;
        let y_2 = (a_1 * a_1 + 1.2 * wide_a + x_1 * x_1 + x_most * x_2 + y_1 * y_1) / y_least;
        let bend = (x_2 * x_2 + y_2 * y_2 + 4.0).sqrt() * UP;
        let count = (most * (bend * 8.0 / allowed).sqrt()).ceil().max(1.0);
        if count > CHORDS as f64 {
            return Ok(None);
        }
        let step = most / count;
        let sag = step * step * bend / 8.0 * UP;
        // How far the crossing moves for a change of `b` alone, and of any of its lengths.
        let slope = 1.0 + x_most / y_least;
        let (by_b, by_any) = (
            wide_b / d * slope * UP,
            ((wide_a + wide_b + x_most) / d + 1.0) * slope * UP,
        );
        let at = |s: f64, [i, j, k]: [f64; 3]| {
            let (p, q) = (
                ra.major + i * half_width(ra.minor, s),
                rb.major + j * half_width(rb.minor, s),
            );
            let x = (d * d + p * p - q * q) / (2.0 * d);
            let y = k * (p * p - x * x).max(0.0).sqrt();
            oa + ex * x + ey * y + up * (ra.minor - s * s)
        };
        let mut chords = Vec::new();
        for i in [1.0, -1.0] {
            for j in [1.0, -1.0] {
                for k in [1.0, -1.0] {
                    for n in 0..count as usize {
                        spend(budget, stop)?;
                        let s = step * n as f64;
                        let shift = b_1 * ((s * s + apart).sqrt() - s);
                        let off = (sag + by_b * shift + by_any * round + apart) * UP;
                        // It proves nothing of a point the allowance away.
                        if claim_of(Length::from_mm(off)) > allowed {
                            return Ok(None);
                        }
                        let (p, q) = (at(s, [i, j, k]), at(s + step, [i, j, k]));
                        let meets = |x: &Extent3d| beside(&spanned(p, q), x, off + margin);
                        if images.iter().all(meets)
                            && let Ok(line) = Line::through(p, q)
                        {
                            chords.push(Chord {
                                line: Curve::Line(line),
                                off,
                                sides: [i, j],
                            });
                        }
                    }
                }
            }
        }
        Ok(Some(Self {
            chords,
            images,
            margin,
            slab: Slab {
                up,
                at: oa + up * ra.minor,
                drop,
            },
            rings: [(oa, ra.major), (ob, rb.major)],
            up,
        }))
    }

    /// What the shared piece the ask found is (module doc, "The rule"). `shared` are the
    /// bounds of the edges both faces have.
    pub(super) fn read(
        &self,
        pair: &Pair<'_>,
        shared: &[&Bound<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, CheckError> {
        let faces = pair.faces.map(Face::id);
        let proved = match self.along(pair.body, faces, shared, pair.allowed, budget, stop) {
            Ok(Reading::Open) | Err(Halt::Exhausted | Halt::Enclosure) => return Ok(Reading::Open),
            Ok(proved) => proved,
            Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
        };
        let items: Vec<Item<'_>> = (self.chords.iter())
            .map(|c| Item {
                claim: claim_of(Length::from_mm(c.off)),
                ..Item::on(&c.line, 0.0, 1.0)
            })
            .collect();
        Ok(match pair.verdict(&items, budget, stop)? {
            Outcome::Clean => proved,
            Outcome::Over { .. } | Outcome::Open { .. } => Reading::Open,
        })
    }

    /// How far outside each ring's major radius `p` is.
    fn past(&self, p: Point3) -> [f64; 2] {
        self.rings.map(|(at, major)| {
            let from = p - at;
            (from - self.up * from.dot(self.up)).length() - major
        })
    }

    /// Whether every edge of `shared` that is no seam of either face keeps within `allowed` of the
    /// chords in both images, and there is one there; `Open` where one does not.
    fn along(
        &self,
        body: &Brep,
        faces: [FaceId; 2],
        shared: &[&Bound<'_>],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, Halt> {
        let mut found = Reading::Clear;
        let mut pieces = 0;
        for bound in shared.iter().filter(|b| !a_seam(body, b.edge, faces)) {
            // A round is one side of its rail, so the edge is in one quarter: its middle's.
            let sides = (self.past(bound.curve.point(bound.over.mid()))).map(f64::signum);
            let mut left = vec![(bound.over.min(), bound.over.max())];
            while let Some((lo, hi)) = left.pop() {
                spend(budget, stop)?;
                let bx = boxed(bound.curve.enclose_over(lo, hi));
                let within = |b: &[Ivl; 3]| {
                    self.images.iter().all(|x| beside(b, x, self.margin))
                        && self.slab.drops(b)[0] <= self.slab.drop
                };
                if !within(&bx) {
                    continue;
                }
                pieces += 1;
                if pieces > PIECES {
                    return Ok(Reading::Open);
                }
                let mid = 0.5 * (lo + hi);
                let p = bound.curve.point(mid);
                let far = reach_of(&bx, p);
                let mut near = f64::INFINITY;
                for chord in &self.chords {
                    spend(budget, stop)?;
                    if chord.sides == sides
                        && let Curve::Line(line) = &chord.line
                    {
                        near = near.min(to_chord(p, line) + chord.off);
                    }
                }
                if near + far <= allowed {
                    found = Reading::Wedge;
                } else if (near - far > allowed && within(&spanned(p, p)))
                    || !(lo < mid && mid < hi)
                {
                    return Ok(Reading::Open);
                } else {
                    left.extend([(lo, mid), (mid, hi)]);
                }
            }
        }
        Ok(found)
    }
}

/// The two tori as rings, the way up, how far below the first one's crown plane both images may reach,
/// and how far the second torus may be, up or across, from one whose axis is parallel to the first's
/// and whose crown is in that plane. Of the planes above and below, the one the images are nearer.
fn crowns(a: &Torus, b: &Torus, images: &[Extent3d; 2]) -> Option<([Ring; 2], Vec3, f64, f64)> {
    let (za, zb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let ring = |t: &Torus| Ring {
        major: t.major().mm(),
        minor: t.minor().mm(),
    };
    let (ra, rb) = (ring(a), ring(b));
    let between = ob - oa;
    // Read from one origin to the other: the rounding is of the parts' own size, wherever they are.
    let own = 8.0 * f64::EPSILON * (between.length() + ra.minor + rb.minor);
    // An angle is at most pi / 2 times its sine, and turns a point by that times its distance.
    let tipped = 1.6 * (za.cross(zb).length() + 4.0 * f64::EPSILON) * (rb.major + rb.minor);
    let (up, apart, reach) = [za, -za]
        .into_iter()
        .map(|up| {
            let apart = (between.dot(up) + rb.minor - ra.minor).abs() + tipped + own;
            let drop = |x: &Extent3d| {
                let (lo, hi) = (x.min() - oa, x.max() - oa);
                let least = |c: f64, l: f64, h: f64| (c * l).min(c * h);
                ra.minor
                    - least(up.x, lo.x, hi.x)
                    - least(up.y, lo.y, hi.y)
                    - least(up.z, lo.z, hi.z)
            };
            let [p, q] = images.each_ref().map(drop);
            // Off the images' own rounding too.
            let far = [oa.x, oa.y, oa.z]
                .iter()
                .fold(0.0_f64, |m, c| m.max(c.abs()));
            let reach = p.min(q).max(0.0) + apart + 8.0 * f64::EPSILON * far;
            (up, apart, reach)
        })
        .min_by(|x, y| (x.1 + x.2).total_cmp(&(y.1 + y.2)))?;
    Some(([ra, rb], up, reach, apart))
}

/// How far below the plane of the crowns, a point `at` of it given, the pieces `shared` go: the most of
/// their corners on both surfaces, infinite where one is not bounded. A unit a corner.
fn deepest(
    on: [&Surface; 2],
    shared: &[SharedRegion],
    at: Point3,
    up: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Halt> {
    let mut low = 0.0_f64;
    for piece in shared {
        let SharedRegion::Polygon(o) = piece else {
            return Ok(f64::INFINITY);
        };
        for (surface, corners) in on.iter().zip([&o.on_a, &o.on_b]) {
            for &q in corners {
                spend(budget, stop)?;
                low = low.max(-(surface.point(q) - at).dot(up));
            }
        }
    }
    Ok(low)
}

/// Whether `edge` is a seam of one of `faces`: two of its uses are that face's.
fn a_seam(body: &Brep, edge: EdgeId, faces: [FaceId; 2]) -> bool {
    body.edge(edge).is_some_and(|e| {
        faces
            .iter()
            .any(|&f| e.fins().filter(|fin| fin.face == f).nth(1).is_some())
    })
}

/// The box of two points.
fn spanned(p: Point3, q: Point3) -> [Ivl; 3] {
    [(p.x, q.x), (p.y, q.y), (p.z, q.z)].map(|(a, b)| Ivl::new(a.min(b), a.max(b)))
}

/// Whether the box `bx`, grown by `by`, meets `x`.
fn beside(bx: &[Ivl; 3], x: &Extent3d, by: f64) -> bool {
    let (lo, hi) = (x.min(), x.max());
    let ends = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)];
    bx.iter()
        .zip(ends)
        .all(|(i, (l, h))| i.lo - by <= h && l <= i.hi + by)
}

/// The farthest a point of the box is from `p`.
fn reach_of(bx: &[Ivl; 3], p: Point3) -> f64 {
    let far = |i: &Ivl, c: f64| (i.hi - c).abs().max((c - i.lo).abs());
    let [x, y, z] = bx;
    Vec3::new(far(x, p.x), far(y, p.y), far(z, p.z)).length() * UP
}

/// The distance from `p` to the chord.
fn to_chord(p: Point3, line: &Line) -> f64 {
    let (from, way) = (p - line.origin(), line.direction());
    let t = (from.dot(way) / way.dot(way)).clamp(0.0, 1.0);
    (from - way * t).length() * UP
}

#[cfg(test)]
mod tests {
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;

    use super::*;

    /// The rounds of 0.5 on a disc of 15 and on a bore of 5 at 9.4, `lift` between their crowns; the second's
    /// axis up or down.
    fn rounds(lift: f64, up: bool) -> [Surface; 2] {
        let ring = |x: f64, z: f64, major: f64, up: bool| {
            let axis = if up { Vec3::Z } else { -Vec3::Z };
            let frame = Frame::new(Point3::new(x, 0.0, z), axis, Vec3::X).unwrap();
            let [major, minor] = [major, 0.5].map(Length::from_mm);
            Surface::Torus(Torus::new(frame, major, minor, Sense::Forward).unwrap())
        };
        [ring(0.0, 4.5, 14.5, true), ring(9.4, 4.5 + lift, 5.5, up)]
    }

    /// Where the rails cross: `x = (9.4^2 + 14.5^2 - 5.5^2) / 18.8`.
    fn crossing() -> Point3 {
        let x = 268.36 / 18.8;
        Point3::new(x, (14.5_f64 * 14.5 - x * x).sqrt(), 5.0)
    }

    /// A box about it, `drop` deep.
    fn about(drop: f64) -> [Option<Extent3d>; 2] {
        let p = crossing();
        let half = 1e-4;
        [Extent3d::from_bounds(
            p.x - half,
            p.y - half,
            p.z - drop,
            p.x + half,
            p.y + half,
            p.z,
        ); 2]
    }

    fn read(on: &[Surface; 2], budget: &mut Budget, stop: &Stop) -> Result<Option<Crowns>, Halt> {
        Crowns::of([&on[0], &on[1]], about(1e-8), &[], 1e-5, budget, stop)
    }

    /// How far `p` is off a torus about z.
    fn off(p: Point3, x: f64, major: f64) -> f64 {
        let out = Point2::new(p.x - x, p.y).distance(Point2::ORIGIN) - major;
        (Point2::new(out, p.z - 4.5).distance(Point2::ORIGIN) - 0.5).abs()
    }

    #[test]
    fn the_chords_are_on_both_rounds_and_leave_the_crossing_in_each_quarter() {
        for up in [true, false] {
            let on = rounds(0.0, up);
            let whole = [SharedRegion::InBothFaces(Vec::new())];
            let got = Crowns::of(
                [&on[0], &on[1]],
                about(1e-8),
                &whole,
                1e-5,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            for chord in &got.chords {
                for t in [0.0, 0.5, 1.0] {
                    let p = chord.line.point(t);
                    let far = off(p, 0.0, 14.5).max(off(p, 9.4, 5.5));
                    assert!(far <= chord.off + 1e-14, "{far:e} past {:e}", chord.off);
                }
            }
            for sides in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
                let starts = got
                    .chords
                    .iter()
                    .any(|c| c.sides == sides && c.line.point(0.0).distance(crossing()) < 1e-12);
                assert!(starts, "{sides:?}");
            }
        }
    }

    /// Crowns 1e-3 apart: the claims are past the allowance.
    #[test]
    fn crowns_of_two_planes_are_not_read() {
        let on = rounds(1e-3, true);
        assert!(matches!(
            read(&on, &mut Budget::unlimited(), &Stop::new()),
            Ok(None)
        ));
    }

    /// What it takes is granted, one unit less is refused as such, and a set stop is one before any work.
    #[test]
    fn the_chords_are_paid_for_and_stop() {
        let on = rounds(0.0, true);
        let mut all = Budget::unlimited();
        assert!(matches!(read(&on, &mut all, &Stop::new()), Ok(Some(_))));
        let units = all.used();
        assert!(units > 0);
        assert!(matches!(
            read(&on, &mut Budget::new(units), &Stop::new()),
            Ok(Some(_))
        ));
        for less in 0..units {
            assert!(matches!(
                read(&on, &mut Budget::new(less), &Stop::new()),
                Err(Halt::Exhausted)
            ));
        }
        let stop = Stop::new();
        stop.set();
        let mut none = Budget::unlimited();
        assert!(matches!(read(&on, &mut none, &stop), Err(Halt::Cancelled)));
        assert_eq!(none.used(), 0);
    }
}
