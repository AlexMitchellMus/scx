// Written for solidcorex. Apache-2.0.
//! The orientation check: a closed shell must enclose its region (74 §100).
//!
//! A face's front is the side its natural normal `S_u x S_v` points into, and a shell is the
//! set of face sides naming it. For a closed shell `S`, the volume it encloses with its
//! normals pointing away from its own region is by the divergence theorem
//!
//! ```text
//! V(S) = 1/3 sum over its face sides of the integral of (P - c) . n_away dA,
//! ```
//!
//! `c` any point (the sum is the same whatever it is). It is positive when the region is
//! inside the shell and negative when the region is outside it. So:
//!
//! - the outside region's closed shells must each have `V < 0`;
//! - a bounded region (solid or void) whose shells are all closed must have one with `V > 0`
//!   (its outer shell; a cavity's wall in a solid region has `V < 0`).
//!
//! A body that breaks either is inside out, whatever its topology says. A shell the check
//! cannot decide (a volume the quadrature cannot separate from zero) is refused by name,
//! never guessed.
//!
//! Each face's term is `1/3 times` the integral over its uv domain `D` of `h = (S - c) .
//! (S_u x S_v)`, by Green's theorem on its loops: `integral over D of h = closed integral of
//! H dv`, `H(u, v) = integral from u_ref to u of h(s, v) ds`.
//!
//! - A plane has `h` constant, so its term is `h / 3` times the area of the loops in uv, and
//!   a line pcurve's share is exact: planar bodies cost one pass over their uses.
//! - Any other face is integrated by a Gauss rule, panelled at the surface's breaks (arc
//!   joins, knots) and at most a quarter turn, once with 4 points and once with 6. The two
//!   agree to the rule's accuracy where the face is smooth; their difference, summed over
//!   the shell, is the error the sign has to clear (four times over).
//!
//! Not judged: a shell with a wire, a lone vertex or a face on both sides (no enclosed
//! volume), a region with such a shell, and whether the shell meets itself.

use std::collections::BTreeMap;

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::{Sel, shell_faces};
use crate::finish::OrientationCause;
use crate::id::{RegionId, ShellId};
use crate::record::{EdgeShape, FaceRecord, FaceSide, UseGeom};
use crate::tables::Tables;

type Half = &'static [(f64, f64)];

/// A Gauss rule, by its half.
#[derive(Clone, Copy)]
struct Rule(Half);

/// The 2-point Gauss-Legendre rule on `[-1, 1]`, as its nonnegative node and weight.
const GAUSS2: Half = &[(0.577_350_269_189_625_8, 1.0)];

/// The 4-point Gauss-Legendre rule on `[-1, 1]`, as its nonnegative nodes and weights (the
/// rule is symmetric).
const GAUSS4: Half = &[
    (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_86),
];

/// The 6-point rule, the same way.
const GAUSS6: Half = &[
    (0.238_619_186_083_196_9, 0.467_913_934_572_691),
    (0.661_209_386_466_264_5, 0.360_761_573_048_138_6),
    (0.932_469_514_203_152_1, 0.171_324_492_379_170_35),
];

/// The 10-point rule, the same way.
const GAUSS10: Half = &[
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_87),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_35),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
];

/// How hard a try is: the pair of rules (the second's value is kept, their difference is its
/// error) and how finely the integrals are cut.
#[derive(Clone, Copy)]
struct Level {
    rules: [Half; 2],
    /// A multiplier on the pieces of a face's analytic arcs and net groups.
    split: usize,
    /// The most pieces a net's span run is grouped into.
    groups: usize,
    /// The pieces a smooth curve (a trim or an edge) is cut into.
    curve_parts: usize,
}

/// The tries in turn, each only where the one before could not decide a sign. The first is
/// the cheap one a body of simple faces and a clear volume passes on.
const LEVELS: [Level; 4] = [
    Level {
        rules: [GAUSS2, GAUSS4],
        split: 1,
        groups: 2,
        curve_parts: 2,
    },
    Level {
        rules: [GAUSS4, GAUSS6],
        split: 1,
        groups: 6,
        curve_parts: 8,
    },
    Level {
        rules: [GAUSS6, GAUSS10],
        split: 4,
        groups: 6,
        curve_parts: 32,
    },
    Level {
        rules: [GAUSS6, GAUSS10],
        split: 16,
        groups: 6,
        curve_parts: 128,
    },
];

/// A shell's volume must clear this many times its estimated error.
const SAFETY: f64 = 4.0;

/// A volume and error this small beside the cube of the shell's largest extent are zero: the
/// shell encloses nothing (the rounding of a flat body is of this order, 1e-15 of that cube
/// times a few terms).
const FLAT: f64 = 1e-12;

/// The rounding floor of a volume, relative to the sum of the faces' absolute terms.
const FLOOR: f64 = 1e-12;

/// What the quadrature says of one shell.
#[derive(Debug, Clone, Copy)]
enum Verdict {
    Positive,
    Negative,
    /// No volume, to the arithmetic's precision (a body of two coincident passes): no
    /// side to be wrong about.
    Flat,
    Unknown,
}

/// A shell's volume, its error and its verdict.
#[derive(Debug, Clone, Copy)]
struct Measured {
    volume: f64,
    error: f64,
    verdict: Verdict,
}

/// A value and the difference of the two rules that made it.
#[derive(Debug, Clone, Copy)]
struct Estimate {
    value: f64,
    error: f64,
}

/// Checks the closed shells of the regions the selected shells belong to.
pub(super) fn check(t: &Tables, shells: Sel<'_, ShellId>) -> Result<(), OrientationCause> {
    let wanted = |s: ShellId| match shells {
        Sel::All => true,
        Sel::Only(list) => list.binary_search(&s).is_ok(),
    };
    if matches!(shells, Sel::Only([])) {
        return Ok(());
    }
    // The regions to judge, each with every shell it has.
    let mut regions: BTreeMap<RegionId, Vec<ShellId>> = BTreeMap::new();
    let mut named: Vec<RegionId> = Vec::new();
    for (id, shell) in t.shells.iter() {
        if wanted(id) {
            named.push(shell.region);
        }
    }
    named.sort_unstable();
    named.dedup();
    for (id, shell) in t.shells.iter() {
        if named.binary_search(&shell.region).is_ok() {
            regions.entry(shell.region).or_default().push(id);
        }
    }
    if regions.is_empty() {
        return Ok(());
    }
    let faces = shell_faces(t);
    for (region, ids) in regions {
        let mut measured: Vec<(ShellId, Measured)> = Vec::with_capacity(ids.len());
        let mut judged = true;
        for &id in &ids {
            let closed = t
                .shells
                .get(id)
                .is_some_and(|s| s.wires.is_empty() && s.lone_vertices.is_empty());
            let Some(parts) = faces.get(&id).filter(|_| closed) else {
                judged = false;
                break;
            };
            // A volume the rules cannot separate from zero is tried again, harder.
            let mut result = None;
            for &level in &LEVELS {
                let Some(m) = measure(t, parts, level) else {
                    break;
                };
                let decided = !matches!(m.verdict, Verdict::Unknown);
                result = Some(m);
                if decided {
                    break;
                }
            }
            let Some(m) = result else {
                judged = false;
                break;
            };
            measured.push((id, m));
        }
        if !judged {
            continue;
        }
        let unknown =
            |e: &(ShellId, Measured)| matches!(e.1.verdict, Verdict::Unknown).then(|| undecided(e));
        if region == RegionId::OUTSIDE {
            for entry in &measured {
                match entry.1.verdict {
                    Verdict::Negative | Verdict::Flat => {}
                    Verdict::Positive => {
                        return Err(OrientationCause::Inward {
                            shell: entry.0,
                            region,
                            volume: entry.1.volume,
                        });
                    }
                    Verdict::Unknown => return Err(undecided(entry)),
                }
            }
        } else if !measured
            .iter()
            .any(|(_, m)| matches!(m.verdict, Verdict::Positive | Verdict::Flat))
        {
            if let Some(cause) = measured.iter().find_map(unknown) {
                return Err(cause);
            }
            if let Some((shell, m)) = measured.first() {
                return Err(OrientationCause::Inward {
                    shell: *shell,
                    region,
                    volume: m.volume,
                });
            }
        }
    }
    Ok(())
}

fn undecided((shell, m): &(ShellId, Measured)) -> OrientationCause {
    OrientationCause::Undecided {
        shell: *shell,
        volume: m.volume,
        error: m.error,
    }
}

/// The volume `parts` (a shell's face sides) enclose, its error and verdict; `None` when the
/// shell is not one this check judges (a face on both sides).
fn measure(t: &Tables, parts: &[(crate::id::FaceId, FaceSide)], level: Level) -> Option<Measured> {
    let mut sum = [0.0_f64; 3];
    let mut count = 0.0;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &(face, _) in parts {
        let rec = t.faces.get(face)?;
        if rec.sides[0] == rec.sides[1] {
            return None;
        }
        for u in rec.loops.iter().flat_map(|l| &l.uses) {
            let edge = t.edges.get(u.edge)?;
            let p = t.vertices.get(edge.ends[0])?.point;
            sum[0] += p.x;
            sum[1] += p.y;
            sum[2] += p.z;
            count += 1.0;
            for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
                if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                    *l = l.min(x);
                    *h = h.max(x);
                }
            }
        }
    }
    if count == 0.0 {
        return None;
    }
    let c = Vec3::new(sum[0] / count, sum[1] / count, sum[2] / count);
    let reach = lo
        .iter()
        .zip(&hi)
        .map(|(l, h)| h - l)
        .fold(0.0_f64, f64::max);
    let (mut volume, mut error, mut scale) = (0.0, 0.0, 0.0);
    for &(face, side) in parts {
        let rec = t.faces.get(face)?;
        let flux = face_flux(t, rec, c, level);
        let Some(flux) = flux else {
            return Some(Measured {
                volume: f64::NAN,
                error: f64::INFINITY,
                verdict: Verdict::Unknown,
            });
        };
        // The shell on the front side has its region in front: away from it is against the
        // natural normal.
        let sign = match side {
            FaceSide::Front => -1.0,
            FaceSide::Back => 1.0,
        };
        volume += sign * flux.value;
        error += flux.error;
        scale += flux.value.abs();
    }
    let flat = FLAT * reach * reach * reach;
    let clear = SAFETY * error + FLOOR * scale;
    let verdict = if !(volume.is_finite() && error.is_finite()) {
        Verdict::Unknown
    } else if volume.abs() <= flat && error <= flat {
        Verdict::Flat
    } else if volume > clear {
        Verdict::Positive
    } else if volume < -clear {
        Verdict::Negative
    } else {
        Verdict::Unknown
    };
    Some(Measured {
        volume,
        error,
        verdict,
    })
}

/// One third of the integral of `(S - c) . (S_u x S_v)` over the face's uv domain, by its
/// loops; `None` where a value is not finite or the surface kind is not one this knows.
fn face_flux(t: &Tables, face: &FaceRecord, c: Vec3, level: Level) -> Option<Estimate> {
    let est = match &face.surface {
        Surface::Plane(_) => plane_flux(t, face, c, level)?,
        Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_)
        | Surface::Nurbs(_)
        | Surface::Procedural(_) => {
            let (lo, hi) = (
                curved_flux(face, c, Rule(level.rules[0]), level)?,
                curved_flux(face, c, Rule(level.rules[1]), level)?,
            );
            Estimate {
                value: hi,
                error: (hi - lo).abs(),
            }
        }
        _ => return None,
    };
    (est.value.is_finite() && est.error.is_finite()).then_some(Estimate {
        value: est.value / 3.0,
        error: est.error / 3.0,
    })
}

/// A plane's `h` times the area of its loops. `h` is constant over a plane, and the area is
/// `1/2` of the closed integral of `(p - p0) x p'` along the loops, on the edges' own curves
/// (a straight edge exactly, any other by the rules), counter-clockwise about the normal.
fn plane_flux(t: &Tables, face: &FaceRecord, c: Vec3, level: Level) -> Option<Estimate> {
    let jet = face
        .surface
        .jet::<1>(Point2::new(0.0, 0.0), [Approach::Above; 2]);
    let n = jet.get(1, 0)?.cross(jet.get(0, 1)?);
    let p0 = jet.point();
    let h = (p0 - c).dot(n);
    let at = Point3::new(p0.x, p0.y, p0.z);
    let (mut area, mut error) = (0.0, 0.0);
    for u in face.loops.iter().flat_map(|l| &l.uses) {
        let sign = match u.sense {
            Sense::Forward => 1.0,
            Sense::Reversed => -1.0,
        };
        let edge = t.edges.get(u.edge)?;
        let EdgeShape::Curve { curve, interval } = &edge.shape else {
            continue;
        };
        let (lo, hi) = (interval.min(), interval.max());
        if let Curve::Line(_) = curve {
            let (a, b) = (curve.point(lo) - at, curve.point(hi) - at);
            area += sign * 0.5 * a.cross(b).dot(n);
        } else {
            let sweep = |rule: Rule| {
                edge_panels(curve, lo, hi, level)
                    .into_iter()
                    .try_fold(0.0, |acc, (a, b)| {
                        gauss(rule, a, b, |s| {
                            let j = curve.jet::<1>(s, Approach::Above);
                            Some(0.5 * (j.point - at).cross(j.d[0]).dot(n))
                        })
                        .map(|x| acc + x)
                    })
            };
            let (coarse, fine) = (sweep(Rule(level.rules[0]))?, sweep(Rule(level.rules[1]))?);
            area += sign * fine;
            error += (fine - coarse).abs();
        }
    }
    Some(Estimate {
        value: h * area,
        error: h.abs() * error,
    })
}

/// The pieces of an edge's curve over `[lo, hi]`: a polyline's corners cut, the rest in eighths.
fn edge_panels(curve: &Curve, lo: f64, hi: f64, level: Level) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = Vec::new();
    if let Curve::Nurbs(n) = curve
        && n.degree() < 2
    {
        cuts.extend(n.knots().iter().copied().filter(|&k| k > lo && k < hi));
        cuts.dedup();
    }
    let mut out = Vec::new();
    let mut ends = vec![lo];
    ends.extend(cuts);
    ends.push(hi);
    for w in ends.windows(2) {
        if let [x, y] = *w {
            out.extend(cut(x, y, &[], level.curve_parts));
        }
    }
    out
}

/// The integral of `g` over `[a, b]` by `rule`; `None` when `g` has none.
fn gauss(rule: Rule, a: f64, b: f64, mut g: impl FnMut(f64) -> Option<f64>) -> Option<f64> {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = 0.0;
    for &(x, w) in rule.0 {
        sum += w * (g(mid - half * x)? + g(mid + half * x)?);
    }
    Some(sum * half)
}

/// A surface's break lines, found once per face: an analytic kind's arc joins (each arc is
/// its own formula) and a net's corners, its knots of full multiplicity (between corners a
/// spline is smooth, so its spans are grouped, see [`Net::parts`]).
struct Net<'a> {
    surface: &'a Surface,
    /// The corners of the net, along `u` and `v`, in order.
    corners: [Vec<f64>; 2],
    /// Its distinct knots, in order.
    knots: [Vec<f64>; 2],
}

/// The most corners of a net kept as breaks along one direction of one integral.
const MAX_CORNERS: usize = 12;

/// The net of a NURBS surface or a procedural one.
fn net_of(surface: &Surface) -> Option<&scx_nurbs_surface::NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => Some(p.net()),
        _ => None,
    }
}

impl<'a> Net<'a> {
    fn new(surface: &'a Surface) -> Self {
        let mut corners: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        let mut knots: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
        if let Some(net) = net_of(surface) {
            for (dir, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
                let all = net.knots(axis);
                let degree = net.degree(axis);
                let (Some(c), Some(k)) = (corners.get_mut(dir), knots.get_mut(dir)) else {
                    continue;
                };
                // The knots are sorted: a run of equal ones is one distinct knot.
                for run in all.chunk_by(|a, b| a == b) {
                    if let Some(&x) = run.first() {
                        k.push(x);
                        if run.len() >= degree {
                            c.push(x);
                        }
                    }
                }
            }
        }
        Self {
            surface,
            corners,
            knots,
        }
    }

    /// The break lines across direction `dir` (0 for `u`) strictly inside `(lo, hi)`, in
    /// order. A net with a corner at every span (a polyline, a chain of arcs) would cost a
    /// piece each: a spread of them is kept, and the two rules say if that was enough.
    fn breaks(&self, dir: usize, lo: f64, hi: f64) -> Vec<f64> {
        let domain = self.surface.domain();
        let arcs = match (self.surface, dir) {
            (
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
                0,
            ) => domain.u.period().map(Arcs::turn),
            (Surface::Sphere(_), _) => Some(Arcs::half()),
            (Surface::Torus(_), _) => domain.v.period().map(Arcs::turn),
            (Surface::Nurbs(_) | Surface::Procedural(_), _) => {
                let all = self.corners.get(dir).map_or(&[][..], Vec::as_slice);
                let from = all.partition_point(|&k| k <= lo);
                let to = all.partition_point(|&k| k < hi);
                let inside = all.get(from..to).unwrap_or(&[]);
                let step = inside.len().div_ceil(MAX_CORNERS).max(1);
                return inside.iter().copied().step_by(step).collect();
            }
            _ => None,
        };
        arcs.and_then(|a| a.breaks(lo, hi)).unwrap_or_default()
    }

    /// The pieces a stretch `[lo, hi]` across `dir` is cut into, one of `stretches`: one for
    /// an analytic arc, and for a net one per knot span up to `groups`, so a net of
    /// thousands of spans costs what a small one does.
    fn parts(&self, dir: usize, lo: f64, hi: f64, stretches: usize, groups: usize) -> usize {
        let Some(all) = self.knots.get(dir).filter(|k| !k.is_empty()) else {
            return 1;
        };
        let from = all.partition_point(|&k| k <= lo);
        let to = all.partition_point(|&k| k < hi);
        let spans = 1 + to.saturating_sub(from);
        spans.div_ceil(stretches.max(1)).clamp(1, groups)
    }
}

/// `[lo, hi]` cut at `cuts` (sorted, strictly inside), each stretch in `parts`.
fn cut(lo: f64, hi: f64, cuts: &[f64], parts: usize) -> Vec<(f64, f64)> {
    let mut ends = Vec::with_capacity(cuts.len() + 2);
    ends.push(lo);
    ends.extend_from_slice(cuts);
    ends.push(hi);
    let mut out = Vec::new();
    for w in ends.windows(2) {
        let [x, y] = *w else { continue };
        for i in 0..parts {
            let at = |k: usize| x + (y - x) * k as f64 / parts as f64;
            out.push((at(i), at(i + 1)));
        }
    }
    out
}

/// The pieces of a pcurve over `[lo, hi]`: its own knots end one; a line in uv is cut
/// where it crosses a break of the surface in `v`; any other curve is cut in eighths.
fn panels(
    curve: &Curve2,
    lo: f64,
    hi: f64,
    net: Option<&Net<'_>>,
    level: Level,
) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = Vec::new();
    // A curve of degree 2 or more is smooth enough between its knots (and its sampled
    // pieces are checked by their two rules); a polyline's corners are cut.
    if let Curve2::Nurbs(n) = curve
        && n.degree() < 2
    {
        cuts.extend(n.knots().iter().copied().filter(|&k| k > lo && k < hi));
        cuts.dedup();
    }
    let mut out = Vec::new();
    let mut ends = vec![lo];
    ends.extend(cuts);
    ends.push(hi);
    for w in ends.windows(2) {
        let [x, y] = *w else { continue };
        match (curve, net) {
            (Curve2::Line(_), Some(s)) => {
                let (p, q) = (curve.point(x), curve.point(y));
                let dv = q.y - p.y;
                let mut at: Vec<f64> = if dv == 0.0 {
                    Vec::new()
                } else {
                    s.breaks(1, p.y.min(q.y), p.y.max(q.y))
                        .into_iter()
                        .map(|k| x + (y - x) * (k - p.y) / dv)
                        .collect()
                };
                at.sort_by(f64::total_cmp);
                let parts = level.split
                    * s.parts(1, p.y.min(q.y), p.y.max(q.y), at.len() + 1, level.groups);
                out.extend(cut(x, y, &at, parts));
            }
            (Curve2::Line(_), None) => out.push((x, y)),
            _ => out.extend(cut(x, y, &[], level.curve_parts)),
        }
    }
    out
}

/// The integral of `h` over the face's uv domain, by Green's theorem and `rule`.
fn curved_flux(face: &FaceRecord, c: Vec3, rule: Rule, level: Level) -> Option<f64> {
    let surface = &face.surface;
    let net = Net::new(surface);
    let mut total = 0.0;
    for lp in &face.loops {
        // Any one `u` serves as the reference of a loop: the constant drops from a closed
        // integral of `dv`.
        let uref = lp.uses.first().map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => curve.point(interval.min()).x,
            UseGeom::Point(p) => p.x,
        })?;
        for u in &lp.uses {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                continue;
            };
            let sign = match u.sense {
                Sense::Forward => 1.0,
                Sense::Reversed => -1.0,
            };
            let mut piece = 0.0;
            for (a, z) in panels(curve, interval.min(), interval.max(), Some(&net), level) {
                piece += gauss(rule, a, z, |t| {
                    let jet = curve.jet::<1>(t, Approach::Above);
                    let (p, dv) = (jet.point, jet.d[0].y);
                    if dv == 0.0 {
                        return Some(0.0);
                    }
                    let (lo, hi) = (uref.min(p.x), uref.max(p.x));
                    let cuts = net.breaks(0, lo, hi);
                    let mut inner = 0.0;
                    let parts = level.split * net.parts(0, lo, hi, cuts.len() + 1, level.groups);
                    for (s0, s1) in cut(lo, hi, &cuts, parts) {
                        inner += gauss(rule, s0, s1, |s| {
                            let j = surface.jet::<1>(Point2::new(s, p.y), [Approach::Above; 2]);
                            let n = j.get(1, 0)?.cross(j.get(0, 1)?);
                            Some((j.point() - c).dot(n))
                        })?;
                    }
                    // The integral from `uref` to `u`, signed by which is larger.
                    let inner = if p.x >= uref { inner } else { -inner };
                    Some(inner * dv)
                })?;
            }
            total += sign * piece;
        }
    }
    Some(total)
}
