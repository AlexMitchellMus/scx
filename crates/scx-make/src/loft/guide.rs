// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (the station
// loop of the rail loft) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: the rails' maps are the caller's ([`Guides`]), so MK10b's affine and warped
// stations plug in without this loop knowing them; a span still unproved at the wire cap
// raises its walls' accuracy (research 75 §4.6, R6) instead of `RailPastStationCap`; the
// skin is re-made through every wire each round and every span re-certified (below). Errors
// are typed.

//! [`loft_guided`]: a loft held to rails (research 75 §4.1, §4.6; task MK10), by stations.
//!
//! The sections are matched and skinned as [`loft`](super::loft)'s. Each rail of the
//! [`Guides`] passes through each wire (a section, or a station added between two) at a
//! node, its parameter and the wire's `u`. On every span between neighbouring wires, CN4's
//! skin is restricted to the span and `MK10c`'s
//! [`span_bound`](scx_surface::certificate::span_bound) proves how far the rail is from it,
//! the rail and the skin moving together linearly between the nodes. Each span with a bound
//! above the tolerance, or none, gets a station at its middle parameter, made by the guides
//! from the skin's row there, and the skin is made again through every wire. This stops when
//! every span is proved within the tolerance, or at [`MAX_WIRES`] wires, where each wall a
//! span still unproved crosses is [`Raise`]d to the bound reached; a span with no bound at
//! the cap is [`LoftError::Unbounded`]. Nothing loosens the tolerance.
//!
//! **Not local.** 75 §4.4 asked to re-skin only the spans a station changes "where the
//! interpolation is local". A skin of degree 2 or more interpolates globally (a banded solve
//! per control column): a station moves every span a little, and a bound proved before it
//! is not a proof after. So every span is certified again each round; the re-skin itself is
//! one banded solve per column, cheap next to the certificates. A skin of degree 1 is local,
//! but it is only a loft of two free sections without a station.

use scx_brep::op::Raise;
use scx_brep::{Document, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs::{CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, span_bound};

use super::build::{Loft, LoftCertificate, LoftFaces, Plan, RailSpan};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::section::Section;
use crate::Made;
use crate::error::MakeError;

/// The most wires a guided loft skins, its sections included (the pin's
/// `DEFAULT_MAX_WIRES`).
pub const MAX_WIRES: usize = 257;

/// Where a rail passes through a wire.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailNode {
    /// The rail's parameter.
    pub t: f64,
    /// The wire's parameter, `u` of the skin: segment `j` of the matched sections is on
    /// `[j, j + 1]`.
    pub u: f64,
}

/// Which wire.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WireAt {
    /// Section `k`.
    Section(usize),
    /// A station between sections `span` and `span + 1`, at the share `f` of the skin's
    /// parameter step between them.
    Station {
        /// The span.
        span: usize,
        /// The share, in `(0, 1)`.
        f: f64,
    },
}

/// A wire of a guided loft: a matched section or a station, as a curve on `u` in `[0, n]`.
#[derive(Debug, Clone, Copy)]
pub struct Wire<'a> {
    /// The curve.
    pub curve: &'a NurbsCurve<3>,
    /// Which wire it is.
    pub at: WireAt,
}

/// The rails of a guided loft and how its stations follow them (`MK10b`'s affine and warped
/// maps are such guides).
pub trait Guides {
    /// The rails.
    fn rails(&self) -> &[NurbsCurve<3>];

    /// Where each rail passes through `wire`, one node per rail in order.
    ///
    /// # Errors
    ///
    /// The guide's own: a rail that does not reach the wire.
    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError>;

    /// The station between sections `span` and `span + 1` at the share `f` of the step, from
    /// `skin`, the skin's row there: a curve of `skin`'s form (its degree and knots), with
    /// segment `j` on `[j, j + 1]` as every wire's.
    ///
    /// # Errors
    ///
    /// The guide's own.
    fn station(
        &self,
        span: usize,
        f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError>;
}

/// A wire as the loop keeps it.
struct Held {
    curve: NurbsCurve<3>,
    /// The span and share it is at, sections at their span's ends.
    place: (usize, f64),
    v: f64,
    nodes: Vec<RailNode>,
}

/// The loft through `sections`, made `how`, held to the rails of `guides` within `tolerance`
/// (the [module](self)'s loop).
///
/// The work per round is the skin through every wire and one [`span_bound`] per rail and
/// span; the rounds at most double the wires until [`MAX_WIRES`].
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: [`loft`](super::loft)'s; refused for a
/// `tolerance` below the document's resolution, a guide that gives a node per rail short or
/// outside the rail's or the skin's domain, or a station of another form than the skin's
/// rows; [`LoftError::Unbounded`] for a span with no bound at the wire cap; the guides' own.
pub fn loft_guided(
    sections: &[Section],
    how: &Loft,
    guides: &dyn Guides,
    tolerance: Accuracy,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<LoftFaces>, MakeError> {
    let tol = tolerance.length().mm();
    if tol.is_nan() || tol < doc.resolution().zone().mm() {
        return Err(LoftError::Refused(LoftRefusal::Tolerance { value: tol }).into());
    }
    let plan = Plan::new(sections, how, *doc, budget, stop)?;
    let rails = guides.rails();
    let n = plan.pieces() as f64;
    let count = plan.v.len();
    let mut wires: Vec<Held> = Vec::with_capacity(count);
    for (k, &v) in plan.v.iter().enumerate() {
        let curve = plan
            .curves
            .curve(k)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let place = if k + 1 == count {
            (k.saturating_sub(1), 1.0)
        } else {
            (k, 0.0)
        };
        let at = WireAt::Section(k);
        let nodes = checked(guides, rails, &curve, at, k, n)?;
        wires.push(Held {
            curve,
            place,
            v,
            nodes,
        });
    }
    let (skinned, spans) = loop {
        let curves: Vec<NurbsCurve<3>> = wires.iter().map(|w| w.curve.clone()).collect();
        let compatible = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
        let v: Vec<f64> = wires.iter().map(|w| w.v).collect();
        let skinned = plan.skin(&compatible, &v)?;
        let spans = certify(&skinned.surface, rails, &wires, tolerance, budget, stop)?;
        let mut failing: Vec<usize> = spans
            .iter()
            .filter(|s| !within(s.bound, tol))
            .map(|s| s.wires[0])
            .collect();
        failing.dedup();
        if failing.is_empty() || wires.len() >= MAX_WIRES {
            break (skinned, spans);
        }
        failing.truncate(MAX_WIRES - wires.len());
        let mut added = Vec::with_capacity(failing.len());
        for &i in &failing {
            let (Some(a), Some(b)) = (wires.get(i), wires.get(i + 1)) else {
                return Err(LoftError::Defect(LoftDefect::Matching).into());
            };
            let span = a.place.0;
            let f_end = if b.place.0 == span { b.place.1 } else { 1.0 };
            let f = (a.place.1 + f_end) / 2.0;
            let v = (a.v + b.v) / 2.0;
            let row = skinned
                .surface
                .iso(ParamAxis::V, v)
                .map_err(LoftError::from)?;
            let curve = guides.station(span, f, &row)?;
            let wire = i + 1 + added.len();
            if curve.degree() != row.degree() || curve.knots() != row.knots() {
                return Err(LoftError::Refused(LoftRefusal::Guide { wire }).into());
            }
            let at = WireAt::Station { span, f };
            let nodes = checked(guides, rails, &curve, at, wire, n)?;
            added.push(Held {
                curve,
                place: (span, f),
                v,
                nodes,
            });
        }
        wires.extend(added);
        wires.sort_by(|x, y| x.v.total_cmp(&y.v));
    };
    let (body, faces) = plan.body(*doc, &skinned.surface)?;
    let mut worst: Vec<Option<f64>> = vec![None; faces.walls.len()];
    for s in spans.iter().filter(|s| !within(s.bound, tol)) {
        let SpanBound::Bounded(x) = s.bound else {
            return Err(LoftError::Unbounded {
                rail: s.rail,
                span: s.wires[0],
            }
            .into());
        };
        for j in crossed(s.nodes, faces.walls.len()) {
            if let Some(w) = worst.get_mut(j) {
                *w = Some(w.map_or(x.mm(), |y| y.max(x.mm())));
            }
        }
    }
    let mut raised = Vec::new();
    for (face, bound) in faces.walls.iter().zip(worst) {
        if let Some(after) = bound.and_then(|b| Accuracy::new(Length::from_mm(b))) {
            raised.push(Raise {
                entity: Entity::Face(*face),
                before: tolerance,
                after,
            });
        }
    }
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            certificate: LoftCertificate {
                through: skinned.through,
                wires: wires.len(),
                spans,
                raised,
            },
        },
    })
}

/// Whether `bound` is proved within `tol`.
fn within(bound: SpanBound, tol: f64) -> bool {
    matches!(bound, SpanBound::Bounded(x) if x.mm() <= tol)
}

/// The guide's nodes on a wire, one per rail, each inside its rail's domain and `u` in
/// `[0, n]`.
fn checked(
    guides: &dyn Guides,
    rails: &[NurbsCurve<3>],
    curve: &NurbsCurve<3>,
    at: WireAt,
    wire: usize,
    n: f64,
) -> Result<Vec<RailNode>, LoftError> {
    let nodes = guides.nodes(&Wire { curve, at })?;
    if nodes.len() != rails.len() {
        return Err(LoftError::Refused(LoftRefusal::Guide { wire }));
    }
    for (rail, (node, r)) in nodes.iter().zip(rails).enumerate() {
        let d = r.domain();
        if !(d.min() <= node.t && node.t <= d.max() && 0.0 <= node.u && node.u <= n) {
            return Err(LoftError::Refused(LoftRefusal::Node { rail, wire }));
        }
    }
    Ok(nodes)
}

/// Every rail's bound on every span between neighbouring wires of `skin`.
fn certify(
    skin: &NurbsSurface<3>,
    rails: &[NurbsCurve<3>],
    wires: &[Held],
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RailSpan>, LoftError> {
    let dom = skin.domain();
    let mut out = Vec::with_capacity(rails.len() * wires.len());
    for (i, pair) in wires.windows(2).enumerate() {
        let [a, b] = pair else { continue };
        let piece = Extent2d::from_bounds(dom.x_min(), a.v, dom.x_max(), b.v)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let span = skin.restrict(&piece)?;
        for (rail, r) in rails.iter().enumerate() {
            let (Some(na), Some(nb)) = (a.nodes.get(rail), b.nodes.get(rail)) else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            let nodes = [
                Node {
                    t: na.t,
                    uv: Point2::new(na.u, a.v),
                },
                Node {
                    t: nb.t,
                    uv: Point2::new(nb.u, b.v),
                },
            ];
            let bound = span_bound(&span, r, nodes[0], nodes[1], tol, budget, stop)?;
            out.push(RailSpan {
                rail,
                wires: [i, i + 1],
                nodes,
                bound,
            });
        }
    }
    Ok(out)
}

/// The walls of `count` a span between `nodes` crosses: those whose `[j, j + 1]` meets the
/// nodes' `u` range, the seam at `u = 0` and `u = count` being one.
fn crossed(nodes: [Node; 2], count: usize) -> Vec<usize> {
    let (lo, hi) = (
        nodes[0].uv.x.min(nodes[1].uv.x),
        nodes[0].uv.x.max(nodes[1].uv.x),
    );
    let n = count as f64;
    let mut out: Vec<usize> = (0..count)
        .filter(|&j| (j as f64) <= hi && lo <= (j + 1) as f64)
        .collect();
    if count > 0 && (lo <= 0.0 || hi >= n) {
        out.extend([0, count - 1]);
    }
    out.sort_unstable();
    out.dedup();
    out
}
