// Written for solidcorex. Apache-2.0.
//! The feet's proof over a segment (row `FB-b`, the pin's `prove_feet`, #15129).
//!
//! Over each piece `T` of the joint between a side's own stations, Krawczyk's test
//! ([`krawczyk_region`]) on the foot's equations `G₁ = w·e′`, `G₂ = |w|² − z²`, `w = S(x) −
//! e(t)`, with `t` over all of `T` and the unknowns the correction `δ` to the straight path
//! between the piece's ends' feet on the support's own parameters, `x(t) = x̃ + s (t − t̃) +
//! δ` ([`Joint::prove_piece`]). A pass proves, for every `t` of `T`, one foot in the box and
//! no other: the continuation of the ends' feet. A piece not proved is halved, at most
//! [`PROOF_HALVINGS`] times. Then the corner's rise `(n₁ × n₂)·e′` is proved of one sign
//! over the segment ([`Joint::prove_rise`]), each normal over the root's proved place on its
//! support ([`Joint::root_box`]). A segment's stations then solve their feet from the proved
//! pieces ([`Joint::piece_foot`]), checked against the box the proof holds the foot in.
//!
//! A shaped end's zone is proved by the same proof under its leg law ([`LegLaw`], the pin's
//! `prove_law`, row PF591): each piece's leg enclosed between its ends' (the law is monotone
//! over the zone), over the part of the zone from its whole section to where the legs have
//! fallen to [`PROOF_LEG_SHARE`] of the weld's ([`LegLaw::proved`]). Nearer the tip the feet
//! close on the root and the pieces, a share of the leg, on nothing: those stations are
//! searched, sampled and owed (`Owed::FootRamp`), as in the pin.
//!
//! The pin runs the proof on each support's NURBS form, placing the feet on it; here each
//! support is enclosed natively over its own parameters ([`Surface::jet1_over`]), and the
//! feet's parameters are the stations' own, unwrapped across a periodic seam. The pin's
//! chain from the root to the toe (`prove_chain`, `prove_box`: the foot is on the branch
//! that leaves the root along the face) is not ported yet.

use scx_algo::krawczyk::{Invert, krawczyk_region};
use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::patch::Jet1;

use super::{Joint, Miss, Newton, dropped, newton, normal_at, partials};
use crate::error::{BeadError, BeadRefusal, BeadUnsupported};
use crate::run::Ramp;

/// The times a piece not proved is halved before the side is not certified.
const PROOF_HALVINGS: usize = 4;
/// The longest piece, as a share of the smaller leg: over a piece the toe moves along the
/// joint as the root does, and the box encloses the two apart.
const PIECE_OF_LEG: f64 = 0.125;
/// The most pieces between two of a side's stations.
const MAX_PIECES: f64 = 1024.0;
/// The times a piece of the rise not decided is halved.
const RISE_HALVINGS: usize = 10;
/// The share of the weld's legs down to which a shaped end's zone is proved (the pin's
/// `PROOF_LEG_SHARE`, 0.25): nearer the tip the feet close on the root.
const PROOF_LEG_SHARE: f64 = 0.25;

/// The legs along a segment (the pin's `LegLaw`): the weld's at every parameter, or in a
/// shaped end's zone (`ramp`) the weld's times the zone's share there ([`Ramp::share`]).
/// What the feet's proof takes ([`Joint::prove_law`]), so a zone is proved by the same proof
/// as the rest of a span.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct LegLaw {
    pub(super) legs: [f64; 2],
    pub(super) ramp: Option<Ramp>,
}

impl LegLaw {
    /// The same legs at every parameter.
    pub(super) const fn whole(legs: [f64; 2]) -> Self {
        Self { legs, ramp: None }
    }

    /// The legs at `t`.
    pub(super) fn at(&self, t: f64) -> [f64; 2] {
        match self.ramp {
            Some(r) => {
                let share = r.share(t);
                self.legs.map(|z| z * share)
            }
            None => self.legs,
        }
    }

    /// Side `i`'s leg at `t` (0 for no side).
    fn leg(&self, i: usize, t: f64) -> f64 {
        self.at(t).get(i).copied().unwrap_or(0.0)
    }

    /// The part of the segment `a..b` the feet are proved over: all of it, or of a shaped
    /// end's zone the part from its whole section to where the legs have fallen to
    /// [`PROOF_LEG_SHARE`] of the weld's.
    pub(super) fn proved(&self, a: f64, b: f64) -> [f64; 2] {
        let Some(r) = self.ramp else {
            return [a, b];
        };
        let edge = r.at_share(PROOF_LEG_SHARE);
        [r.full.min(edge), r.full.max(edge)]
    }
}

/// No error: the enclosures here answer `None`, never fail.
type Never = core::convert::Infallible;

/// The path a foot's piece is proved about ([`Joint::prove_piece`]): `x(t) = mid + slope
/// (t − t̃) + δ` on the support's parameters, `t̃` the piece's middle, `held` the box of `δ`
/// the test proved the foot in, the only one there, for every `t` of the piece.
#[derive(Debug, Clone, Copy)]
pub(super) struct PiecePath {
    pub(super) mid: [f64; 2],
    pub(super) slope: [f64; 2],
    pub(super) held: [Ivl; 2],
}

/// A piece `from..to` of the joint one side's foot is proved over, and its path.
#[derive(Debug, Clone, Copy)]
pub(super) struct SidePiece {
    pub(super) from: f64,
    pub(super) to: f64,
    pub(super) path: PiecePath,
}

/// What [`Joint::prove_segment`] proved: each side's pieces in order along the joint, the
/// halvings they took and the stations they started from with the halved pieces' middles.
#[derive(Debug, Clone, Default)]
pub(super) struct SegmentProof {
    /// The part of the segment proved ([`LegLaw::proved`]): all of it but in a shaped end's
    /// zone, whose stations nearer the tip are searched.
    pub(super) within: [f64; 2],
    pub(super) sides: [Vec<SidePiece>; 2],
    pub(super) halvings: usize,
    pub(super) stations: usize,
}

/// One side's foot alone at `t` ([`Joint::side_toe`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Toe {
    t: f64,
    root: Point3,
    tangent: Vec3,
    pub(super) foot: Point3,
    pub(super) uv: Point2,
    root_uv: Point2,
}

/// Why one side's feet are not proved over a segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum SideMiss {
    /// One of the side's own stations is not made: where and why.
    Foot { t: f64, miss: Miss },
    /// A piece stays unproved after its halvings; `graze` the end of it where the foot's
    /// equations are near singular (the leg's circle grazes the face's section: its two
    /// toes meet), where one is.
    Unproved {
        halvings: usize,
        stations: usize,
        graze: Option<f64>,
    },
}

/// One side's pieces still to prove, the last the first along the joint, each with its two
/// ends' toes and the times it was halved; and the stations the side started from.
type SideWork = (Vec<(Toe, Toe, usize)>, usize);

/// One side's proved pieces in order along the joint, the halvings they took and the
/// stations they started from with the halved pieces' middles.
type SideProved = (Vec<SidePiece>, usize, usize);

/// The box `u × v` as an extent, `None` where it is not finite.
fn extent(u: Ivl, v: Ivl) -> Option<Extent2d> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// The point and first partials of `surface` over `u × v`.
fn jet1(surface: &Surface, u: Ivl, v: Ivl) -> Option<Jet1> {
    surface.jet1_over(extent(u, v)?)
}

/// The point of `surface` over `u × v`.
pub(super) fn point_over(surface: &Surface, u: Ivl, v: Ivl) -> Option<Vec3<Ivl>> {
    let b = surface.box_over(extent(u, v)?)?;
    let (lo, hi) = (b.min(), b.max());
    Some(Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    ))
}

/// The middle of each component of an enclosure.
fn middle(v: Vec3<Ivl>) -> Vec3<Ivl> {
    v.map(|c| Ivl::from(c.mid()))
}

/// The distance of `p` from an enclosure: 0 inside it.
fn ivl_gap(v: Vec3<Ivl>, p: Point3) -> f64 {
    [(v.x, p.x), (v.y, p.y), (v.z, p.z)]
        .iter()
        .map(|(c, x)| (c.lo - x).max(x - c.hi).max(0.0))
        .map(|d| d * d)
        .sum::<f64>()
        .sqrt()
}

/// The period of a periodic direction.
fn period(d: &ParamDomain) -> Option<f64> {
    match d {
        ParamDomain::Periodic { period, .. } => Some(*period),
        _ => None,
    }
}

/// `x` moved by whole periods `p` nearest `near`.
fn unwrap(x: f64, near: f64, p: Option<f64>) -> f64 {
    match p {
        Some(p) if p > 0.0 => x + p * ((near - x) / p).round(),
        _ => x,
    }
}

/// Krawczyk's test about `δ = 0` for the equations `value` and their Jacobian by columns
/// `jacobian`, preconditioned by the Jacobian's middle at 0 inverted: the box holding the
/// root (the only one in the box the test ran on).
fn krawczyk_zero(
    value: impl Fn([Ivl; 2]) -> Option<[Ivl; 2]>,
    jacobian: impl Fn([Ivl; 2]) -> Option<[[Ivl; 2]; 2]>,
) -> Option<[Ivl; 2]> {
    let j = jacobian([Ivl::from(0.0); 2])?;
    let c = j.map(|col| col.map(Ivl::mid)).inverse_of_columns()?;
    let proved =
        krawczyk_region::<Never, _, _, 2>([0.0; 2], c, |d| Ok(value(d)), |d| Ok(jacobian(d)));
    let Ok(p) = proved;
    p.map(|p| p.root)
}

impl Joint<'_> {
    /// The parameters the proofs over `a..b` start from: its ends and the joint's breaks
    /// inside it, each stretch split evenly so there are at least four, the first stations
    /// [`Joint::segment`] makes its net through.
    pub(super) fn proof_stations(&self, a: f64, b: f64) -> Vec<f64> {
        let breaks = self.segment_breaks(a, b);
        let spans = breaks.len().saturating_sub(1).max(1);
        super::spread(&breaks, 3_usize.div_ceil(spans).max(1))
    }

    /// Proves the feet under the leg law `law` over the segment `a..b` (the pin's
    /// `prove_law`; the joint's whole legs: its `prove_segment`): each side on its own over
    /// the part [`LegLaw::proved`] gives, then the corner's rise over all of `a..b`. The
    /// definition's, not the net's: it reads the joint, the law and the segment only.
    ///
    /// # Errors
    ///
    /// The refusal of a side's station that is not made; for a piece unproved after its
    /// halvings, no toe where the foot's equations are near singular at one of its ends,
    /// else [`BeadUnsupported::NotCertified`]; [`BeadRefusal::NotInsideCorner`] where the
    /// rise is proved of two signs, [`BeadUnsupported::NotCertified`] where its sign is not
    /// decided; budget and stop.
    pub(super) fn prove_law(
        &self,
        law: LegLaw,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<SegmentProof, BeadError> {
        let legs = law.legs;
        let within = law.proved(a, b);
        let [lo, hi] = within;
        // both sides' stations first, then their pieces: a station not made is refused
        // before a piece not proved
        let mut works = Vec::with_capacity(2);
        for i in 0..2 {
            match self.side_pieces(i, law, lo, hi, budget, cx)? {
                Ok(work) => works.push(work),
                Err(miss) => return Err(self.side_refusal(i, miss, legs, budget, cx)?),
            }
        }
        let mut proof = SegmentProof {
            within,
            ..SegmentProof::default()
        };
        for (i, work) in works.into_iter().enumerate() {
            match self.prove_work(i, law, work, budget, cx)? {
                Ok((pieces, halvings, stations)) => {
                    proof.halvings += halvings;
                    proof.stations += stations;
                    if let Some(side) = proof.sides.get_mut(i) {
                        *side = pieces;
                    }
                }
                Err(miss) => return Err(self.side_refusal(i, miss, legs, budget, cx)?),
            }
        }
        self.prove_rise(a, b, budget, cx)?;
        Ok(proof)
    }

    /// The refusal of a corner that is not inside: named by the joint's edge, or by its two
    /// faces for a joint between faces.
    fn not_inside_corner(&self) -> BeadRefusal {
        match self.edge {
            Some(edge) => BeadRefusal::NotInsideCorner { edge },
            None => BeadRefusal::FacesNotInsideCorner {
                faces: self.supports.each_ref().map(|s| s.face),
            },
        }
    }

    /// The refusal of side `i`'s feet not proved for `miss`.
    fn side_refusal(
        &self,
        i: usize,
        miss: SideMiss,
        legs: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        match miss {
            SideMiss::Foot { t, miss } => self.refusal(t, i, legs, miss, budget, cx),
            SideMiss::Unproved { graze: Some(t), .. } => {
                self.refusal(t, i, legs, Miss::NoToe, budget, cx)
            }
            SideMiss::Unproved {
                halvings,
                stations,
                graze: None,
            } => Ok(BeadError::Unsupported(BeadUnsupported::NotCertified {
                halvings,
                stations,
            })),
        }
    }

    /// Side `i`'s foot alone at `t` at the leg `z`, from `near`'s.
    pub(super) fn side_toe(
        &self,
        i: usize,
        t: f64,
        z: f64,
        near: Option<&Toe>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Toe, Miss>, BeadError> {
        budget.charge(1)?;
        let Some((root, tangent)) = self.root_at(t) else {
            return Ok(Err(Miss::Stage));
        };
        let near = near.map(|n| (n.root_uv, n.uv));
        Ok(self
            .foot(i, root, tangent, z, near, budget, cx)?
            .map(|(foot, uv, root_uv)| Toe {
                t,
                root,
                tangent,
                foot,
                uv,
                root_uv,
            }))
    }

    /// Side `i`'s toes at the segment's [`Joint::proof_stations`], each from the one before,
    /// and its pieces between them ([`Joint::side_work`]); or the toe not made.
    pub(super) fn side_pieces(
        &self,
        i: usize,
        law: LegLaw,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<SideWork, SideMiss>, BeadError> {
        let mut solved: Vec<Toe> = Vec::new();
        for t in self.proof_stations(a, b) {
            match self.side_toe(i, t, law.leg(i, t), solved.last(), budget, cx)? {
                Ok(s) => solved.push(s),
                Err(miss) => return Ok(Err(SideMiss::Foot { t, miss })),
            }
        }
        self.side_work(i, law, &solved, budget, cx)
    }

    /// Side `i`'s pieces between its toes `solved`: each stretch cut into pieces no longer
    /// than [`PIECE_OF_LEG`] of the smaller leg under `law` at either end, their ends side
    /// `i`'s own toes, each at its leg under `law`.
    pub(super) fn side_work(
        &self,
        i: usize,
        law: LegLaw,
        solved: &[Toe],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<SideWork, SideMiss>, BeadError> {
        // the smaller leg at a parameter: the weld's, or in a zone the law's there
        let least = |t: f64| law.at(t).iter().fold(f64::INFINITY, |m, leg| m.min(*leg));
        let mut work: Vec<(Toe, Toe, usize)> = Vec::new();
        for pair in solved.windows(2) {
            let &[a, b] = pair else { continue };
            let reach = least(a.t).min(least(b.t)) * PIECE_OF_LEG;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let count = (a.root.distance(b.root) / reach)
                .ceil()
                .clamp(1.0, MAX_PIECES) as usize;
            let mut from = a;
            for j in 1..=count {
                let to = if j == count {
                    b
                } else {
                    let t = a.t + (b.t - a.t) * j as f64 / count as f64;
                    match self.side_toe(i, t, law.leg(i, t), Some(&from), budget, cx)? {
                        Ok(s) => s,
                        Err(miss) => return Ok(Err(SideMiss::Foot { t, miss })),
                    }
                };
                work.push((from, to, 0));
                from = to;
            }
        }
        work.reverse();
        Ok(Ok((work, solved.len())))
    }

    /// Proves side `i`'s feet over its pieces `work` ([`Joint::prove_piece`]) under `law`,
    /// each piece's leg enclosed between its ends' (the law is monotone over a zone),
    /// halving a piece not proved at most [`PROOF_HALVINGS`] times: its pieces, the
    /// halvings and the stations, or the miss.
    pub(super) fn prove_work(
        &self,
        i: usize,
        law: LegLaw,
        work: SideWork,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<SideProved, SideMiss>, BeadError> {
        let (mut work, mut stations) = work;
        let mut pieces = Vec::with_capacity(work.len());
        let mut halvings = 0;
        while let Some((a, b, depth)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let (za, zb) = (law.leg(i, a.t), law.leg(i, b.t));
            let z = Ivl::new(za.min(zb), za.max(zb));
            if let Some(path) = self.prove_piece(i, &a, &b, z) {
                pieces.push(SidePiece {
                    from: a.t.min(b.t),
                    to: a.t.max(b.t),
                    path,
                });
                continue;
            }
            if depth >= PROOF_HALVINGS {
                return Ok(Err(SideMiss::Unproved {
                    halvings,
                    stations,
                    graze: self.graze(i, &a, &b),
                }));
            }
            let m = 0.5 * (a.t + b.t);
            let mid = match self.side_toe(i, m, law.leg(i, m), Some(&a), budget, cx)? {
                Ok(s) => s,
                Err(miss) => return Ok(Err(SideMiss::Foot { t: m, miss })),
            };
            halvings += 1;
            stations += 1;
            work.push((mid, b, depth + 1));
            work.push((a, mid, depth + 1));
        }
        Ok(Ok((pieces, halvings, stations)))
    }

    /// The end of the piece `a..b` at which side `i`'s foot equations are near singular,
    /// where one is: the leg's circle grazes the face's section there.
    fn graze(&self, i: usize, a: &Toe, b: &Toe) -> Option<f64> {
        let sup = self.supports.get(i)?;
        [a, b].into_iter().find_map(|s| {
            let (_, du, dv) = partials(sup.surface, s.uv)?;
            let w = s.foot - s.root;
            let (a11, a12) = (du.dot(s.tangent), dv.dot(s.tangent));
            let (a21, a22) = (2.0 * w.dot(du), 2.0 * w.dot(dv));
            let det = a11 * a22 - a12 * a21;
            let scale = fmath::hypot(a11, a21) * fmath::hypot(a12, a22);
            (det.abs() <= 1e-6 * scale).then_some(s.t)
        })
    }

    /// Krawczyk's test for side `i`'s foot over the piece from `a` to `b` at every leg of `z`,
    /// about the straight path between the ends' feet on the support's parameters plus a
    /// correction `δ`; `w(t) = S(x(t)) − e(t)` in its centred form `w(t̃) + w′ (t − t̃)`, `w′
    /// = S_u s_u + S_v s_v − e′` (the root and the toe move together, and the centred form
    /// keeps them together). The equations `G₁ = w·e′`, `G₂ = |w|² − z²` in their centred
    /// form along the path. The path, or `None` where the test does not pass or its box does
    /// not hold the ends' feet (`δ = 0`).
    pub(super) fn prove_piece(&self, i: usize, a: &Toe, b: &Toe, z: Ivl) -> Option<PiecePath> {
        let sup = self.supports.get(i)?;
        let surface = sup.surface;
        let ua = a.uv;
        let pu = period(&sup.domain.u);
        let pv = period(&sup.domain.v);
        let ub = Point2::new(unwrap(b.uv.x, ua.x, pu), unwrap(b.uv.y, ua.y, pv));
        let span = b.t - a.t;
        if span == 0.0 {
            return None;
        }
        let (lo, hi) = (a.t.min(b.t), a.t.max(b.t));
        let tm = 0.5 * (lo + hi);
        let dt = Ivl::new(lo, hi) - Ivl::from(tm);
        let mid = [0.5 * (ua.x + ub.x), 0.5 * (ua.y + ub.y)];
        let slope = [(ub.x - ua.x) / span, (ub.y - ua.y) / span];
        let at_mid = self.curve.enclose_derivs_over::<1>(Ivl::from(tm));
        let over = self.curve.enclose_derivs_over::<2>(Ivl::new(lo, hi));
        let (em, [dm]) = (at_mid.point.to_vec(), at_mid.d);
        let [d, dd] = over.d;
        let [s0, s1] = slope.map(Ivl::from);
        let [m0, m1] = mid.map(Ivl::from);
        // w over the δ box and the piece, centred at t̃; its rate w′ along the path; S's
        // first partials over the box x(T) + δ; and w at t̃
        let centred = |delta: [Ivl; 2]| {
            let [d0, d1] = delta;
            let here = point_over(surface, m0 + d0, m1 + d1)?;
            let p = jet1(surface, m0 + d0 + s0 * dt, m1 + d1 + s1 * dt)?;
            let rate = p.su * s0 + p.sv * s1 - d;
            let wm = here - em;
            let w = wm + rate * dt;
            Some((w, rate, p.su, p.sv, wm))
        };
        let zz = z * z;
        let two = Ivl::from(2.0);
        // G(t̃) + G′(T) (t − t̃), G′ the total rate along the path (w′·e′ + w·e″, 2 w·w′),
        // which nearly vanishes where the path follows the foot
        let value = |delta: [Ivl; 2]| {
            centred(delta).map(|(w, rate, _, _, wm)| {
                let g1 = wm.dot(dm) + (rate.dot(d) + w.dot(dd)) * dt;
                let g2 = wm.dot(wm) - zz + two * w.dot(rate) * dt;
                [g1, g2]
            })
        };
        let jacobian = |delta: [Ivl; 2]| {
            centred(delta).map(|(w, _, su, sv, _)| {
                [[su.dot(d), two * w.dot(su)], [sv.dot(d), two * w.dot(sv)]]
            })
        };
        // proved: one foot in the box for every t, and the box holds the path's ends (the
        // toes, δ = 0 there), so that foot is theirs
        let held = krawczyk_zero(value, jacobian)
            .filter(|h| h.iter().all(|x| x.lo <= 0.0 && x.hi >= 0.0))?;
        Some(PiecePath { mid, slope, held })
    }

    /// Proves that the corner's rise `(n₁ × n₂)·e′` keeps one sign over `a..b`, each normal
    /// over the root's proved place on its support ([`Joint::root_box`]), the pieces the
    /// stretches between the segment's [`Joint::proof_stations`], each halved where the
    /// sign is not decided (at most [`RISE_HALVINGS`] times). No leg enters it.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::NotInsideCorner`] where it is proved of two signs;
    /// [`BeadUnsupported::NotCertified`] where its sign is not decided; budget and stop.
    pub(super) fn prove_rise(
        &self,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let ts = self.proof_stations(a, b);
        let mut work: Vec<(f64, f64, usize)> = ts
            .windows(2)
            .rev()
            .filter_map(|p| match *p {
                [lo, hi] => Some((lo, hi, 0)),
                _ => None,
            })
            .collect();
        let mut rise: Option<bool> = None;
        let mut halvings = 0;
        while let Some((lo, hi, depth)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let sign = self.rise_over(lo, hi, budget, cx)?;
            match (sign, rise) {
                (Some(s), Some(was)) if s != was => {
                    return Err(BeadError::Refused(self.not_inside_corner()));
                }
                (Some(s), _) => rise = Some(s),
                (None, _) if depth >= RISE_HALVINGS => {
                    return Err(BeadError::Unsupported(BeadUnsupported::NotCertified {
                        halvings,
                        stations: ts.len(),
                    }));
                }
                (None, _) => {
                    let m = 0.5 * (lo + hi);
                    halvings += 1;
                    work.push((m, hi, depth + 1));
                    work.push((lo, m, depth + 1));
                }
            }
        }
        Ok(())
    }

    /// The rise's sign over `lo..hi` (positive or not), `None` where it is not decided.
    fn rise_over(
        &self,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<bool>, BeadError> {
        let (Some(n1), Some(n2)) = (
            self.root_normal_over(0, lo, hi, budget, cx)?,
            self.root_normal_over(1, lo, hi, budget, cx)?,
        ) else {
            return Ok(None);
        };
        let [d] = self.curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d;
        let r = n1.cross(n2).dot(d);
        Ok(if r.lo > 0.0 {
            Some(true)
        } else if r.hi < 0.0 {
            Some(false)
        } else {
            None
        })
    }

    /// Support `i`'s normal `S_u × S_v` over the root's place on it for every `t` of
    /// `lo..hi` ([`Joint::root_box`]), `None` where that is not proved.
    fn root_normal_over(
        &self,
        i: usize,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec3<Ivl>>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(None);
        };
        let (from, to) = (self.curve.point(lo), self.curve.point(hi));
        let Some(ua) = dropped(sup.surface, from, None, budget, cx)? else {
            return Ok(None);
        };
        let Some(ub) = dropped(sup.surface, to, Some(ua), budget, cx)? else {
            return Ok(None);
        };
        Ok(self
            .root_box(i, ua, ub, lo, hi)
            .and_then(|[u, v]| jet1(sup.surface, u, v))
            .map(|j| j.su.cross(j.sv)))
    }

    /// The box of support `i`'s parameters that holds the root's place on it for every `t`
    /// of `lo..hi`, proved: Krawczyk's test about the straight path between the ends'
    /// places `ua`, `ub`, on `w·a = 0`, `w·b = 0`, `w = S(x(t)) − e(t)` in its centred form
    /// and `a`, `b` the support's partials at the path's middle, held fixed: one point, and
    /// no other, at which `S − e(t)` is square to both (the root, or its foot on the
    /// support where the joint lies off it by the edge's tolerance). `None` where the test
    /// does not pass.
    fn root_box(&self, i: usize, ua: Point2, ub: Point2, lo: f64, hi: f64) -> Option<[Ivl; 2]> {
        let sup = self.supports.get(i)?;
        let surface = sup.surface;
        let ub = Point2::new(
            unwrap(ub.x, ua.x, period(&sup.domain.u)),
            unwrap(ub.y, ua.y, period(&sup.domain.v)),
        );
        let span = hi - lo;
        if span == 0.0 {
            return None;
        }
        let tm = 0.5 * (lo + hi);
        let dt = Ivl::new(lo, hi) - Ivl::from(tm);
        let [m0, m1] = [0.5 * (ua.x + ub.x), 0.5 * (ua.y + ub.y)].map(Ivl::from);
        let [s0, s1] = [(ub.x - ua.x) / span, (ub.y - ua.y) / span].map(Ivl::from);
        let em = self
            .curve
            .enclose_derivs_over::<0>(Ivl::from(tm))
            .point
            .to_vec();
        let [rate_e] = self.curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d;
        // the two fixed directions: the partials at the path's middle
        let here = jet1(surface, m0, m1)?;
        let (along_u, along_v) = (middle(here.su), middle(here.sv));
        let centred = |delta: [Ivl; 2]| {
            let [d0, d1] = delta;
            let at = point_over(surface, m0 + d0, m1 + d1)?;
            let p = jet1(surface, m0 + d0 + s0 * dt, m1 + d1 + s1 * dt)?;
            let rate = p.su * s0 + p.sv * s1 - rate_e;
            Some((at - em, rate, p.su, p.sv))
        };
        let value = |delta: [Ivl; 2]| {
            centred(delta).map(|(wm, rate, ..)| {
                [
                    wm.dot(along_u) + rate.dot(along_u) * dt,
                    wm.dot(along_v) + rate.dot(along_v) * dt,
                ]
            })
        };
        let jacobian = |delta: [Ivl; 2]| {
            centred(delta).map(|(_, _, su, sv)| {
                [
                    [su.dot(along_u), su.dot(along_v)],
                    [sv.dot(along_u), sv.dot(along_v)],
                ]
            })
        };
        let [d0, d1] = krawczyk_zero(value, jacobian)?;
        Some([m0 + d0 + s0 * dt, m1 + d1 + s1 * dt])
    }

    /// Side `i`'s foot at `t` (root `root`, unit tangent `tangent`) at the leg `z`, solved
    /// from the proved piece of `pieces` that covers `t`: Newton from the middle of the box
    /// the proof holds the foot in there, the foot found checked against that box enclosed
    /// on the support, within `1e-8 (1 + the root's size + z)`. A miss is never "no toe":
    /// the proof has the foot in that box, so a solve that does not converge is
    /// [`Miss::NotConverged`], and no covering piece, the other branch, a singular point or
    /// a foot off the box is [`Miss::NotProved`].
    #[allow(clippy::too_many_arguments)]
    pub(super) fn piece_foot(
        &self,
        i: usize,
        pieces: &[SidePiece],
        root: Point3,
        tangent: Vec3,
        t: f64,
        z: f64,
        near_root: Option<Point2>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(Point3, Point2, Point2), Miss>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(Err(Miss::Stage));
        };
        let Some(root_uv) = dropped(sup.surface, root, near_root, budget, cx)? else {
            return Ok(Err(Miss::Stage));
        };
        let Some(n) = normal_at(sup.surface, root_uv) else {
            return Ok(Err(Miss::Stage));
        };
        let b = n.cross(tangent) * sup.side;
        let Some(b) = (b - tangent * b.dot(tangent)).normalized() else {
            return Ok(Err(Miss::Stage));
        };
        let size = 1.0 + root.max_dimension() + z;
        let tol = 1e-11 * size;
        let Some(piece) = pieces.iter().find(|p| t <= p.to && t >= p.from) else {
            return Ok(Err(Miss::NotProved));
        };
        // the box the proof holds the foot in at t, and its points
        let dt = Ivl::from(t) - Ivl::from(0.5 * (piece.from + piece.to));
        let [m0, m1] = piece.path.mid.map(Ivl::from);
        let [s0, s1] = piece.path.slope.map(Ivl::from);
        let [h0, h1] = piece.path.held;
        let (u, v) = (m0 + s0 * dt + h0, m1 + s1 * dt + h1);
        let Some(held) = point_over(sup.surface, u, v) else {
            return Ok(Err(Miss::NotProved));
        };
        let start = Point2::new(u.mid(), v.mid());
        Ok(
            match newton(sup.surface, root, tangent, b.as_vec(), z, start, tol) {
                Newton::Found(p, w) if ivl_gap(held, p) <= 1e-8 * size => Ok((p, w, root_uv)),
                Newton::Found(..) | Newton::WrongSide | Newton::Singular => Err(Miss::NotProved),
                Newton::NotConverged { residual, step, .. } => Err(Miss::NotConverged {
                    residual,
                    step,
                    tolerance: tol,
                }),
            },
        )
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::op::PlainCx;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, EdgeId, FaceId};
    use scx_curve::{Curve, Line};
    use scx_make::{Span, extrude};
    use scx_num::budget::Stop;
    use scx_num::cert::Owed;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_planar::{Region, Segment};
    use scx_surface::Plane;

    use super::super::Support;
    use super::*;

    /// The x axis from 0 to 10, the floor z = 0 (natural normal +z, its face toward +y) and
    /// the wall y = 0 (natural normal −y, its face toward +z): a square inside corner.
    fn surfaces() -> (Curve, Surface, Surface) {
        let o = Point3::new(0.0, 0.0, 0.0);
        let curve = Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let floor = Surface::Plane(Plane::new(Frame::WORLD));
        let wall = Surface::Plane(Plane::new(
            Frame::new(o, Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        ));
        (curve, floor, wall)
    }

    /// A unit cube: the body the supports name, whose faces do not include theirs, so no
    /// toe is read off a face's trim.
    fn body(doc: Document) -> Brep {
        let p = |x, y| Point2::new(x, y);
        let r = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        let outer = (0..4)
            .map(|i| Segment::Line {
                start: r[i],
                end: r[(i + 1) % 4],
            })
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(1.0));
        extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn joint<'a>(
        body: &'a Brep,
        curve: &'a Curve,
        floor: &'a Surface,
        wall: &'a Surface,
    ) -> Joint<'a> {
        let support = |raw: u32, surface: &'a Surface| Support {
            body,
            face: FaceId::from_raw(1000 + raw),
            surface,
            domain: surface.domain(),
            side: 1.0,
            solid_front: false,
            leg: 5.0,
        };
        Joint {
            edge: Some(EdgeId::from_raw(0)),
            curve,
            lo: 0.0,
            hi: 10.0,
            closed: false,
            supports: [support(0, floor), support(1, wall)],
            breaks: vec![0.0, 10.0],
            within: vec![[0.0, 10.0]],
            cuts: Vec::new(),
            owed: Owed::FootNet,
        }
    }

    /// A side's proof is not empty. In a square corner the first side's feet at a leg of 5
    /// are proved between three of its stations. With the last station's foot moved onto
    /// the other branch (across the edge, on the plane's continuation) they are not: a piece
    /// stays unproved, a miss, not a pass. A station solved from the proved pieces has the
    /// feet a search finds (the closed form: the leg along each face); with a side's pieces
    /// moved off the foot, that side's foot is not proved, never "no toe" (pin #15129's
    /// `a_foot_on_the_other_branch_is_not_proved`).
    #[test]
    fn a_foot_on_the_other_branch_is_not_proved() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        let law = LegLaw::whole([5.0; 2]);
        let mut toes: Vec<Toe> = Vec::new();
        for t in [0.0, 2.5, 5.0] {
            let toe = j
                .side_toe(0, t, 5.0, toes.last(), &mut budget, &cx)
                .unwrap();
            toes.push(toe.unwrap());
        }
        let work = j
            .side_work(0, law, &toes, &mut budget, &cx)
            .unwrap()
            .unwrap();
        let proved = j.prove_work(0, law, work, &mut budget, &cx).unwrap();
        assert!(proved.as_ref().is_ok_and(|p| p.0.len() >= 2), "{proved:?}");
        let last = toes.last_mut().unwrap();
        last.foot = last.root - (last.foot - last.root);
        last.uv = Point2::new(last.foot.x, last.foot.y);
        let work = j
            .side_work(0, law, &toes, &mut budget, &cx)
            .unwrap()
            .unwrap();
        let moved = j.prove_work(0, law, work, &mut budget, &cx).unwrap();
        assert!(matches!(moved, Err(SideMiss::Unproved { .. })), "{moved:?}");

        let mut proof = j.prove_law(law, 0.0, 10.0, &mut budget, &cx).unwrap();
        let t = 3.7;
        let made = j
            .try_station(t, [5.0; 2], None, Some(&proof), &mut budget, &cx)
            .unwrap()
            .unwrap();
        let want = [Point3::new(t, 5.0, 0.0), Point3::new(t, 0.0, 5.0)];
        for (foot, want) in made.feet.iter().zip(want) {
            assert!(foot.distance(want) < 1e-9, "{foot:?} {want:?}");
        }
        for piece in &mut proof.sides[0] {
            piece.path.mid = piece.path.mid.map(|x| x + 1.0);
        }
        let off = j
            .try_station(t, [5.0; 2], None, Some(&proof), &mut budget, &cx)
            .unwrap();
        assert!(matches!(off, Err((0, Miss::NotProved))), "{off:?}");
    }

    /// The rise of a square inside corner is proved of one sign over the whole joint.
    #[test]
    fn the_rise_of_a_square_corner_is_proved() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        j.prove_rise(0.0, 10.0, &mut budget, &cx).unwrap();
    }

    /// A shaped end's zone is proved under its leg law (PF591, the pin's `prove_law`): a
    /// taper from its whole section at 4 to its tip at 0 is proved from 4 to where the legs
    /// are a quarter of the weld's (1), each side's pieces covering that part; a station
    /// there is solved from the pieces, at the law's legs (the closed form: the leg along
    /// each face), and one nearer the tip than the proof reaches is searched, not refused. A
    /// round's proof reaches `1 - sqrt(1 - 1/16)` of the zone from the tip.
    #[test]
    fn a_shaped_end_s_zone_is_proved_under_its_leg_law() {
        use crate::BeadEnd;
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        let ramp = Ramp {
            full: 4.0,
            tip: 0.0,
            shape: BeadEnd::Taper,
        };
        let law = LegLaw {
            legs: [5.0; 2],
            ramp: Some(ramp),
        };
        let proof = j.prove_law(law, 0.0, 4.0, &mut budget, &cx).unwrap();
        assert_eq!(proof.within, [1.0, 4.0]);
        for side in &proof.sides {
            let from = side.iter().map(|p| p.from).fold(f64::INFINITY, f64::min);
            let to = side.iter().map(|p| p.to).fold(f64::NEG_INFINITY, f64::max);
            assert_eq!([from, to], [1.0, 4.0]);
        }
        for t in [2.5, 0.5] {
            let z = law.at(t)[0];
            let made = j
                .try_station(t, law.at(t), None, Some(&proof), &mut budget, &cx)
                .unwrap()
                .unwrap();
            let want = [Point3::new(t, z, 0.0), Point3::new(t, 0.0, z)];
            for (foot, want) in made.feet.iter().zip(want) {
                assert!(foot.distance(want) < 1e-9, "{t}: {foot:?} {want:?}");
            }
        }
        let round = LegLaw {
            legs: [5.0; 2],
            ramp: Some(Ramp {
                shape: BeadEnd::Round,
                ..ramp
            }),
        };
        let [lo, hi] = round.proved(0.0, 4.0);
        assert_eq!(hi, 4.0);
        assert!((lo - 4.0 * (1.0 - (1.0 - 1.0 / 16.0_f64).sqrt())).abs() < 1e-15);
        assert!((round.at(lo)[0] - 1.25).abs() < 1e-12);
    }
}
