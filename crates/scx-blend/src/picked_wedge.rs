// Written for solidcorex. Apache-2.0.
//! A blend of one wedge of an edge that more than two faces share (scx#3251).
//!
//! Two blocks that touch along an edge, or two pockets, share it: an edge of four faces. Round it,
//! material and empty space take turns, and a blend of the edge can mean any of these wedges: a
//! wedge of material loses its sharp edge, a wedge of space is filled. [`WedgePick`] says which, by the
//! two uses of the edge that bound it.
//!
//! The edge is split first into one for each wedge on the picked one's side, material or space
//! ([`scx_local::split_touching_edge_keeping`]), so that each picked wedge is an ordinary edge of two
//! faces. The body is blended, and what is left of the touch is joined again, as after
//! [`crate::blended_fans`]. The wedge picked first in the order of its uses keeps the edge's id. The
//! result is told in the ids of the body given: a made face names the shared edge, and a wedge that
//! stays has an edge made from it.
//!
//! All wedges picked of one edge lie on one side. A wedge of material and one of space share a face
//! or leave uses between them that bound no wedge.

use core::fmt;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{
    Across, Brep, EdgeId, EdgePairs, EdgeShape, Entity, Fin, Origin, UsePairs, Vertex, VertexId,
};
use scx_curve::Curve;
use scx_local::TouchSide;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::blended_fans::{Split, Touch, fans, paid};
use crate::ends::BlendEnd;
use crate::plan::BlendAsk;
use crate::{BlendOptions, Blended, InsertError, Size};

/// The sine under which two lines from one vertex leave it the same way.
const ALONG: f64 = 1e-9;

/// The wedge an ask means of an edge that more than two faces share
/// ([`BlendOptions::wedges`]).
///
/// To blend several wedges of one edge give an entry for each: with one ask, which then blends them all
/// alike, or with an ask of its own size for each. A law ([`Size::Law`]) runs along one wedge: give each
/// wedge an ask of its own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WedgePick {
    /// The ask, by its place in the asks given. It lists `edge`.
    pub ask: usize,
    /// The edge.
    pub edge: EdgeId,
    /// The two uses of the edge that bound the wedge, in either order: next to each other round the
    /// edge. An edge of only two uses is one wedge: naming its two is the same as asking the edge.
    pub uses: [Fin; 2],
}

/// A wedge of an edge that more than two faces share, as [`WedgeWhy`] lists them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Wedge {
    /// The two uses that bound it, the one that comes first counter-clockwise about the edge first.
    pub uses: [Fin; 2],
    /// What lies in it: [`Across::Material`] or [`Across::Space`].
    pub across: Across,
}

/// Why the wedge of a shared edge is not taken ([`InsertError::Wedge`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum WedgeWhy {
    /// The ask names no wedge. These are the edge's, those of material first.
    Unnamed {
        /// The edge's wedges.
        wedges: Vec<Wedge>,
    },
    /// The two uses bound no wedge of the edge. These are the ones it has.
    NotAWedge {
        /// The edge's wedges.
        wedges: Vec<Wedge>,
    },
    /// The entry's ask is not given, or does not list the edge.
    NotAsked,
    /// Wedges of material and of space are picked of one edge in one blend.
    BothSides,
    /// The edge has no wedges to pick: the order of its faces round it is not certain, or material and
    /// space do not take turns (a sheet, or a wall between two cells).
    NoOrder,
    /// The wedges on that side can't be parted from each other: the two faces of one leave the edge the
    /// same way, or the split would make one space of two.
    Held,
    /// The blend is so large that it runs past a face beside it, which is not built where another
    /// part of the body stands at the edge's end.
    PastItsFaces {
        /// The two uses that bound the wedge, the one whose faces hold the least of its size.
        uses: [Fin; 2],
        /// A size of its ask that builds, as [`Size::scale`] reads one: the request was blended so before
        /// this was said, with any other wedge too large for its faces brought down in the same way.
        /// `None` where none is known.
        fits: Option<Length>,
    },
    /// The wedge's edge runs on past the touch, and the blend would stop where the touch does: its corner
    /// there would touch the rest of the body in one point.
    EndsAtAPoint {
        /// The two uses that bound the wedge.
        uses: [Fin; 2],
        /// The edges it runs on in, one at each such end: listed in the wedge's ask as well, the blend
        /// runs on along them. Empty where none carries on from it.
        add: Vec<EdgeId>,
    },
}

impl WedgeWhy {
    /// The stable code.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::Unnamed { .. } => "blend_wedge_unnamed",
            Self::NotAWedge { .. } => "blend_wedge_not_a_wedge",
            Self::NotAsked => "blend_wedge_not_asked",
            Self::BothSides => "blend_wedge_both_sides",
            Self::NoOrder => "blend_wedge_no_order",
            Self::Held => "blend_wedge_held",
            Self::PastItsFaces { .. } => "blend_wedge_past_its_faces",
            Self::EndsAtAPoint { .. } => "blend_wedge_ends_at_a_point",
        }
    }
}

impl fmt::Display for WedgeWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unnamed { .. } => "say which wedge to blend",
            Self::NotAWedge { .. } => "the two uses named bound no wedge of it",
            Self::NotAsked => "a wedge is named for an ask that does not list the edge",
            Self::BothSides => {
                "a wedge of material and one of empty space can't be blended at once"
            }
            Self::NoOrder => "its faces bound no wedges in a certain order",
            Self::Held => "the wedge can't be parted from the others",
            Self::EndsAtAPoint { add, .. } => {
                f.write_str(
                    "stopped where the touch ends, the wedge would still touch it in a point",
                )?;
                for (i, e) in add.iter().enumerate() {
                    write!(f, "{}{e}", if i == 0 { ": add " } else { " and " })?;
                }
                return Ok(());
            }
            Self::PastItsFaces { fits: None, .. } => {
                "the blend is too large for the faces beside the wedge"
            }
            Self::PastItsFaces {
                fits: Some(fits), ..
            } => {
                return write!(
                    f,
                    "the blend is too large for the faces beside the wedge: {} mm builds",
                    fits.mm()
                );
            }
        })
    }
}

/// A use's place in an order that does not hang on how the edge holds its uses.
fn place(f: Fin) -> (scx_brep::FaceId, bool) {
    (f.face, matches!(f.sense, Sense::Reversed))
}

/// The use of a wedge that comes first by [`place`].
fn first([a, b]: [Fin; 2]) -> Fin {
    if place(a) <= place(b) { a } else { b }
}

/// The wedges between `fins`, the uses of an edge in order round it, material first; `None` where
/// material and space do not take turns.
fn wedges(body: &Brep, fins: &[Fin]) -> Option<Vec<Wedge>> {
    let mut out = Vec::with_capacity(fins.len());
    for across in [Across::Material, Across::Space] {
        let mut on: Vec<_> = body.fins_across(fins, across == Across::Material)?;
        on.sort_by_key(|u| u.map(place));
        out.extend(on.into_iter().map(|uses| Wedge { uses, across }));
    }
    Some(out)
}

/// A body with the picked wedges' edges split, and the request told in its ids.
struct Parted {
    split: Split,
    asks: Vec<BlendAsk>,
    opts: BlendOptions,
    /// The edge given of each edge made for a wedge.
    back: BTreeMap<EdgeId, EdgeId>,
    /// The two uses of each edge that is a picked wedge's own.
    uses: BTreeMap<EdgeId, [Fin; 2]>,
}

impl Parted {
    /// The edge given that `e` was.
    fn edge(&self, e: EdgeId) -> EdgeId {
        self.back.get(&e).copied().unwrap_or(e)
    }
}

/// Whether `asks` lists an edge of more than two faces.
///
/// One look-up an asked edge, as the request's other checks make.
fn shared(body: &Brep, asks: &[BlendAsk]) -> bool {
    let shared = |&e: &EdgeId| body.edge(e).is_some_and(|e| e.fins().len() > 2);
    asks.iter().flat_map(|a| &a.edges).any(shared)
}

/// Whether the request has a wedge to read: one is named, or an asked edge has several.
fn concerned(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> bool {
    !opts.wedges.is_empty() || shared(body, asks)
}

/// `opts` without the wedges named, for a request whose every edge is one wedge: its steps blend other
/// bodies, on which the entries say nothing.
fn plain(opts: &BlendOptions) -> BlendOptions {
    BlendOptions {
        wedges: Vec::new(),
        ..opts.clone()
    }
}

/// The picked wedges of the asked edges that more than two faces share: of each edge the side they lie
/// on and, for each, its uses and the asks that blend it.
type Picked = BTreeMap<EdgeId, (Across, Vec<([Fin; 2], BTreeSet<usize>)>)>;

/// [`Picked`] of the request, each entry checked.
///
/// # Errors
///
/// [`InsertError::Wedge`]; a spent budget and a stop.
fn picked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Picked, InsertError> {
    let refuse = |edge, why| Err(InsertError::Wedge { edge, why });
    // the body is walked only where an asked edge has more than one wedge
    let pairs = paid(cx, |budget, stop| {
        stop.check()?;
        let named = asks.iter().map(|a| a.edges.len()).sum::<usize>() + opts.wedges.len();
        budget.charge(named as u64)?;
        if !shared(body, asks) {
            return Ok(None);
        }
        let read = UsePairs::read(body, budget, stop).map_err(|e| match e {
            scx_brep::need::Unsettled::Exhausted(x) => InsertError::Exhausted(x),
            scx_brep::need::Unsettled::Stopped => InsertError::Stopped,
        })?;
        Ok(Some(read))
    })?;
    let mut named: BTreeSet<(usize, EdgeId)> = BTreeSet::new();
    let mut out = Picked::new();
    for w in &opts.wedges {
        if !asks.get(w.ask).is_some_and(|a| a.edges.contains(&w.edge)) {
            return refuse(w.edge, WedgeWhy::NotAsked);
        }
        // the plan refuses an edge the body does not have, by name
        let Some(edge) = body.edge(w.edge) else {
            continue;
        };
        let fins: Vec<Fin> = edge.fins().collect();
        let is = |uses: [Fin; 2]| uses == w.uses || uses == [w.uses[1], w.uses[0]];
        if let [a, b] = *fins.as_slice() {
            if is([a, b]) {
                continue;
            }
            return refuse(w.edge, WedgeWhy::NotAWedge { wedges: Vec::new() });
        }
        let list = listed(body, w.edge, &fins, pairs.as_ref())?;
        let Some(wedge) = list.iter().find(|x| is(x.uses)).copied() else {
            return refuse(w.edge, WedgeWhy::NotAWedge { wedges: list });
        };
        let (side, on) = out
            .entry(w.edge)
            .or_insert_with(|| (wedge.across, Vec::new()));
        if *side != wedge.across {
            return refuse(w.edge, WedgeWhy::BothSides);
        }
        match on.iter_mut().find(|(uses, _)| *uses == wedge.uses) {
            Some((_, asks)) => {
                asks.insert(w.ask);
            }
            None => on.push((wedge.uses, BTreeSet::from([w.ask]))),
        }
        named.insert((w.ask, w.edge));
    }
    for (i, a) in asks.iter().enumerate() {
        for &e in &a.edges {
            let Some(edge) = body.edge(e).filter(|e| e.fins().len() > 2) else {
                continue;
            };
            if !named.contains(&(i, e)) {
                let fins: Vec<Fin> = edge.fins().collect();
                let wedges = listed(body, e, &fins, pairs.as_ref())?;
                return refuse(e, WedgeWhy::Unnamed { wedges });
            }
        }
    }
    for (_, on) in out.values_mut() {
        on.sort_by_key(|(uses, _)| place(first(*uses)));
    }
    if let Some(owed) = pairs.and_then(|p| p.owed()).filter(|_| !out.is_empty()) {
        cx.scratch.owe(owed, None);
    }
    Ok(out)
}

/// The wedges of `edge`, whose uses are `fins`.
///
/// # Errors
///
/// [`WedgeWhy::NoOrder`].
fn listed(
    body: &Brep,
    edge: EdgeId,
    fins: &[Fin],
    pairs: Option<&UsePairs<'_>>,
) -> Result<Vec<Wedge>, InsertError> {
    // an uncertain order at another edge leaves this one's certain
    let unsure = matches!(pairs.and_then(|p| p.of(edge)), Some(EdgePairs::Uncertain { edge: at, .. }) if at == edge);
    (wedges(body, fins).filter(|_| !unsure)).ok_or(InsertError::Wedge {
        edge,
        why: WedgeWhy::NoOrder,
    })
}

/// The request on the body whose picked wedges have edges of their own; `None` where no asked edge is
/// shared by more than two faces.
///
/// # Errors
///
/// [`InsertError::Wedge`]; [`InsertError::Fans`] where a split failed; a spent budget and a stop.
fn parted(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, InsertError> {
    let picked = picked(body, asks, opts, cx)?;
    let mut split: Option<Split> = None;
    let mut back: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut uses: BTreeMap<EdgeId, [Fin; 2]> = BTreeMap::new();
    // for each ask, the wedges' edges in the place of the edge given
    let mut now: BTreeMap<(usize, EdgeId), Vec<EdgeId>> = BTreeMap::new();
    for (&edge, (across, wedges)) in &picked {
        let on = split.as_ref().map_or(body, |s| &s.body);
        let (Some(whole), Some(&(kept, _))) = (body.edge(edge), wedges.first()) else {
            continue;
        };
        let vertex = whole.start().id();
        let side = match across {
            Across::Material => TouchSide::Material,
            _ => TouchSide::Void,
        };
        let Some(made) = scx_local::split_touching_edge_keeping(on, edge, side, first(kept), cx)
            .map_err(|cause| fans(vertex, cause, cx))?
        else {
            let why = WedgeWhy::Held;
            return Err(InsertError::Wedge { edge, why });
        };
        for (wedge, by) in wedges {
            let of = |e: &&EdgeId| {
                let e = made.done.body.edge(**e);
                e.is_some_and(|e| wedge.iter().all(|u| e.fins().any(|f| f == *u)))
            };
            let Some(&own) = made.edges.iter().find(of) else {
                let why = WedgeWhy::Held;
                return Err(InsertError::Wedge { edge, why });
            };
            uses.insert(own, *wedge);
            for &ask in by {
                now.entry((ask, edge)).or_default().push(own);
            }
        }
        back.extend(
            made.edges
                .iter()
                .filter(|&&e| e != edge)
                .map(|&e| (e, edge)),
        );
        let points: Vec<_> = (made.made.iter())
            .filter_map(|&v| made.done.body.vertex(v).map(Vertex::point))
            .collect();
        let touch = Touch::new(vertex, &made);
        let next = Split::then(split.take(), made.done);
        let next = split.insert(next);
        next.points.extend(points);
        next.touches.push(touch);
    }
    let Some(split) = split else {
        return Ok(None);
    };
    let ids = Ids {
        given: body,
        split: &split.body,
    };
    // every asked edge as it was and as it is, by ask
    let mut edges: Vec<Vec<[EdgeId; 2]>> = Vec::with_capacity(asks.len());
    for (i, a) in asks.iter().enumerate() {
        let own = |&e: &EdgeId| now.get(&(i, e)).cloned().unwrap_or_else(|| vec![e]);
        let own = a.edges.iter().map(|e| (*e, own(e)));
        edges.push(
            own.flat_map(|(e, own)| own.into_iter().map(move |n| [e, n]))
                .collect(),
        );
    }
    let asks = (asks.iter().zip(&edges))
        .map(|(a, edges)| BlendAsk {
            edges: edges.iter().map(|e| e[1]).collect(),
            size: match &a.size {
                Size::Law(law) => {
                    let from = law.from();
                    let at = edges.iter().find_map(|&e| ids.end(e, from));
                    Size::Law(Arc::new(
                        crate::EdgeLaw::clone(law).starting_at(at.unwrap_or(from)),
                    ))
                }
                size => size.clone(),
            },
            section: a.section,
        })
        .collect();
    let opts = ids.options(opts, &edges.concat());
    Ok(Some(Parted {
        split,
        asks,
        opts,
        back,
        uses,
    }))
}

/// The body given and the one split, to tell an id of the one in the other.
struct Ids<'a> {
    given: &'a Brep,
    split: &'a Brep,
}

impl Ids<'_> {
    /// The vertex of the body split that `v`, an end of `was` in the body given, is on the edge `now`
    /// made of it; `None` where `v` is no end of it.
    fn end(&self, [was, now]: [EdgeId; 2], v: VertexId) -> Option<VertexId> {
        let [was, now] = [self.given.edge(was)?.ends(), self.split.edge(now)?.ends()];
        was.into_iter().zip(now).find(|(w, _)| *w == v).map(|p| p.1)
    }

    /// `opts` on the body split, where the asked edges are `edges`, each as it was and as it is. A choice
    /// for an edge holds for each wedge of it asked; one that names nothing asked is left as given, for
    /// the blend to refuse or to say.
    fn options(&self, opts: &BlendOptions, edges: &[[EdgeId; 2]]) -> BlendOptions {
        let of = |e: EdgeId| {
            let mut own: Vec<[EdgeId; 2]> = edges.iter().filter(|p| p[0] == e).copied().collect();
            own.sort_unstable();
            own.dedup();
            if own.is_empty() {
                own.push([e, e]);
            }
            own
        };
        let end = |p: [EdgeId; 2], v: VertexId| self.end(p, v).unwrap_or(v);
        let mut out = BlendOptions {
            wedges: Vec::new(),
            ..opts.clone()
        };
        out.setbacks = (opts.setbacks.iter())
            .flat_map(|s| {
                of(s.edge).into_iter().map(move |p| crate::SetBack {
                    edge: p[1],
                    vertex: s.vertex.map(|v| end(p, v)),
                    ..*s
                })
            })
            .collect();
        out.edge_turns = (opts.edge_turns.iter())
            .flat_map(|t| {
                of(t.edge).into_iter().map(move |p| crate::EdgeTurn {
                    edge: p[1],
                    vertex: t.vertex.map(|v| end(p, v)),
                    ..*t
                })
            })
            .collect();
        out.edge_extensions = (opts.edge_extensions.iter())
            .flat_map(|x| {
                of(x.edge).into_iter().map(move |p| crate::EdgeExtension {
                    edge: p[1],
                    vertex: x.vertex.map(|v| end(p, v)),
                    ..*x
                })
            })
            .collect();
        out.end_at = (opts.end_at.iter())
            .flat_map(|x| {
                of(x.edge).into_iter().map(move |p| crate::EndAt {
                    edge: p[1],
                    vertex: end(p, x.vertex),
                    ..*x
                })
            })
            .collect();
        out.corner_at = (opts.corner_at.iter())
            .flat_map(|c| {
                let mut at: BTreeSet<VertexId> = edges
                    .iter()
                    .filter_map(|&p| self.end(p, c.vertex))
                    .collect();
                if at.is_empty() {
                    at.insert(c.vertex);
                }
                at.into_iter()
                    .map(move |vertex| crate::CornerAt { vertex, ..*c })
            })
            .collect();
        out
    }
}

/// `blend` of the request, each picked wedge an edge of its own (module docs). The split, the blend and
/// the join are one operation on one budget.
///
/// # Errors
///
/// [`InsertError::Wedge`]; `blend`'s, told in the ids of `body`; [`InsertError::Fans`] where the touch is
/// not parted or joined.
///
/// Where the blend is too large for the faces beside a picked wedge, the size read off them is blended
/// before it is named ([`WedgeWhy::PastItsFaces`]).
pub(crate) fn blended(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    blend: impl Fn(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if !concerned(body, asks, opts) {
        return blend(body, asks, opts, cx);
    }
    let mut left = cx.budget();
    let mut past = None;
    let made = cx.metered(&mut left, |cx| {
        on_its_edges(body, asks, opts, (&blend, &mut past), cx)
    });
    let (Err(_), Some(Past { edge, uses, less })) = (&made, past) else {
        return made;
    };
    let mut fits = None;
    if let Some((asks, to)) = less {
        let tried = cx.metered(&mut left, |cx| {
            on_its_edges(body, &asks, opts, (&blend, &mut None), cx)
        });
        match tried {
            Ok(_) => fits = Some(to),
            Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                return Err(e);
            }
            Err(_) => {}
        }
    }
    let why = WedgeWhy::PastItsFaces { uses, fits };
    Err(InsertError::Wedge { edge, why })
}

/// A blend too large for the faces beside a picked wedge.
struct Past {
    /// The edge given, and the wedge's uses.
    edge: EdgeId,
    uses: [Fin; 2],
    /// The asks with every such size brought to what the faces hold, and the size of the wedge's ask.
    less: Option<(Vec<BlendAsk>, Length)>,
}

/// [`blended`] of a request with a wedge to read, at the sizes asked. `past` is written where it is refused
/// for one too large.
fn on_its_edges(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (blend, past): (
        impl Fn(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>,
        &mut Option<Past>,
    ),
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mark = cx.scratch.owed_mark();
    let mut left = cx.budget();
    let parted = cx.metered(&mut left, |cx| parted(body, asks, opts, cx))?;
    let read = left.used();
    let Some(on) = parted else {
        let mut made = cx.metered(&mut left, |cx| blend(body, asks, &plain(opts), cx))?;
        made.done.report.work += read;
        return Ok(made);
    };
    let mut made = cx
        .metered(&mut left, |cx| {
            blend(&on.split.body, &on.asks, &on.opts, cx)
        })
        .map_err(|e| {
            *past = past_its_faces(asks, &on, &e);
            crate::insert::picked_named(e, &on.back)
        })?;
    for m in &mut made.made {
        m.wedge = on.uses.get(&m.edge).copied();
        m.edge = on.edge(m.edge);
    }
    let mut ends = core::mem::take(&mut made.ends);
    let wedges: Vec<_> = on
        .uses
        .iter()
        .map(|(&e, &uses)| (on.edge(e), uses))
        .collect();
    let Parted { split, back, .. } = on;
    // the vertex given of each made at an end of a shared edge
    let was: BTreeMap<VertexId, VertexId> = (split.changes.vertices.created.iter())
        .filter_map(|(v, from)| match from.as_slice() {
            [Origin::Vertex(from)] => Some((*v, *from)),
            _ => None,
        })
        .collect();
    let edge = |e: EdgeId| back.get(&e).copied().unwrap_or(e);
    let vertex = |v: VertexId| was.get(&v).copied().unwrap_or(v);
    for x in &mut ends {
        (x.edge, x.vertex) = (edge(x.edge), vertex(x.vertex));
    }
    let about = (split.changes, split.points, split.touches);
    let mut made = cx.metered(&mut left, |cx| crate::blended_fans::join(about, made, cx))?;
    made.ends = ends;
    let done = &mut made.done;
    done.report.work += read;
    for w in &mut done.report.warnings {
        given(w, &done.body, edge, vertex);
    }
    done.report.warnings.sort();
    done.report.warnings.dedup();
    done.settle(cx.scratch, mark);
    let before = left.used();
    let point = cx.metered(&mut left, |cx| {
        paid(cx, |budget, stop| {
            ends_at_a_point((body, asks), &wedges, &made.done.body, budget, stop)
        })
    })?;
    made.done.report.work += left.used().saturating_sub(before);
    match point {
        Some(refused) => Err(refused),
        None => Ok(made),
    }
}

/// Whether the blend `out` of the picked `wedges` of `body` touches itself in a point at an end of one,
/// where `body` did not: its fans of faces there, joined by the edge before, are more
/// ([`WedgeWhy::EndsAtAPoint`]).
///
/// # Errors
///
/// A spent budget and a stop.
fn ends_at_a_point(
    (body, asks): (&Brep, &[BlendAsk]),
    wedges: &[(EdgeId, [Fin; 2])],
    out: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<InsertError>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut all = |b: &Brep| -> Result<Vec<(Point3, usize)>, InsertError> {
        stop.check()?;
        let uses = b.faces().map(|f| f.uses().count()).sum::<usize>();
        budget.charge(uses as u64)?;
        Ok(scx_check::pinched(b)
            .into_iter()
            .filter_map(|p| Some((b.vertex(p.vertex)?.point(), p.pieces)))
            .collect())
    };
    let now = all(out)?;
    if now.is_empty() {
        return Ok(None);
    }
    let was = all(body)?;
    let pieces = |of: &[(Point3, usize)], at: Point3| {
        let there = of.iter().filter(|(p, _)| p.distance(at) <= zone);
        there.map(|p| p.1).max().unwrap_or(1)
    };
    let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut first: Option<(EdgeId, [Fin; 2])> = None;
    for &(edge, uses) in wedges {
        let mut add = Vec::new();
        for v in body
            .edge(edge)
            .into_iter()
            .flat_map(|e| [e.start(), e.end()])
        {
            if pieces(&now, v.point()) <= pieces(&was, v.point()) {
                continue;
            }
            first.get_or_insert((edge, uses));
            add.extend(v.edges().map(scx_brep::Edge::id).filter(|e| {
                !asked.contains(e)
                    && (body.edge(*e))
                        .is_some_and(|e| uses.iter().all(|u| e.fins().any(|f| f.face == u.face)))
            }));
        }
        if !add.is_empty() {
            add.sort_unstable();
            add.dedup();
            let why = WedgeWhy::EndsAtAPoint { uses, add };
            return Ok(Some(InsertError::Wedge { edge, why }));
        }
    }
    Ok(first.map(|(edge, uses)| {
        let add = Vec::new();
        let why = WedgeWhy::EndsAtAPoint { uses, add };
        InsertError::Wedge { edge, why }
    }))
}

/// What a blend too large for the faces beside a picked wedge comes down to, where `e` is the refusal of
/// the trim that cuts such a blend: it takes no body with two vertices in one place, as the split leaves
/// them.
fn past_its_faces(asks: &[BlendAsk], on: &Parted, e: &InsertError) -> Option<Past> {
    let InsertError::Crease {
        cause:
            crate::CreaseError::Boolean(scx_boolean::BooleanError::Refused(
                scx_boolean::BooleanRefusal::VerticesWithinCoincidence { vertices, .. },
            )),
        ..
    } = e
    else {
        return None;
    };
    let [a, b] = vertices.map(|v| crate::made_corner::source(&on.split.changes, v));
    if a != b {
        return None;
    }
    // what is held of each wedge's size, as a share of it, the wedge held least first
    let mut held: Vec<(f64, usize, EdgeId, [Fin; 2])> = Vec::new();
    for (i, ask) in on.asks.iter().enumerate() {
        for e in &ask.edges {
            if let Some(uses) = on.uses.get(e) {
                held.push((share(&on.split.body, *e, ask).unwrap_or(1.0), i, *e, *uses));
            }
        }
    }
    held.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(least, ask, edge, uses) = held.first()?;
    let edge = on.edge(edge);
    let mut less = asks.to_vec();
    let mut brought: BTreeSet<usize> = BTreeSet::new();
    for &(k, i, ..) in held.iter().filter(|h| h.0 < 1.0) {
        // the least share of an ask of several wedges comes first
        if brought.insert(i) {
            let ask = less.get_mut(i)?;
            if let Some(size) = crate::corner::size_at(&ask.size, ask.size.scale().mm() * k) {
                ask.size = size;
            }
        }
    }
    let to = less.get(ask).map(|a| a.size.scale());
    let less = to
        .filter(|_| least > 0.0 && least < 1.0)
        .map(|to| (less, to));
    Some(Past { edge, uses, less })
}

/// How much of `ask`'s size the faces beside its edge `e` hold at the edge's ends, as a share of it: how
/// far the straight edge beside it runs from `e` on each, against the size's setback there. `None` where
/// that is not read: a law, an edge that is no line.
fn share(body: &Brep, e: EdgeId, ask: &BlendAsk) -> Option<f64> {
    let edge = body.edge(e)?;
    let faces: Vec<_> = edge.fins().map(|f| f.face).collect();
    let &[f, g] = faces.as_slice() else {
        return None;
    };
    let mut least = f64::INFINITY;
    for v in edge.ends() {
        let into = |f| crate::corner::into_face(body, f, e, v).ok();
        let into = [into(f)?, into(g)?];
        let wedge = scx_num::fmath::acos(into[0].dot(into[1]).clamp(-1.0, 1.0));
        let at = ask.size.at_wedge(e, [f, g], wedge, ask.section).ok()?;
        for ((f, into), setback) in [f, g].into_iter().zip(into).zip(at.setbacks) {
            let side = body.edge(crate::corner::beside(body, f, e, v).ok()?)?;
            if !matches!(
                side.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) {
                return None;
            }
            let far = if side.start().id() == v {
                side.end()
            } else {
                side.start()
            };
            let room = (far.point() - body.vertex(v)?.point()).dot(into);
            least = least.min(room / setback);
        }
    }
    least.is_finite().then_some(least)
}

/// The asks of each pass, and the work it took to tell them.
type Passes = (Vec<Vec<BlendAsk>>, u64);

/// The passes for chamfers of straight edges that leave one vertex the same way: wedges the body touches
/// itself between, which at that end stand on one another's faces (two pockets that touch, at their
/// floors). Each is an ordinary end once the other is cut. Every asked edge that shares a corner with one
/// of them is in its pass, and what shares none is in the first. `None` where no two leave a vertex so,
/// another asked edge ends there too, or they share a corner elsewhere.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Passes>, InsertError> {
    let flat = |a: &BlendAsk| a.section == Section::Chord && !matches!(a.size, Size::Law(_));
    let count = asks.iter().map(|a| a.edges.len()).sum::<usize>();
    if count < 2 || !asks.iter().any(flat) {
        return Ok(None);
    }
    // the asked edges at each vertex, and whether each is a chord or a chamfer
    let mut at: BTreeMap<VertexId, Vec<(EdgeId, bool)>> = BTreeMap::new();
    for a in asks {
        for &e in &a.edges {
            for v in body.edge(e).map_or_else(Vec::new, |e| e.ends().to_vec()) {
                at.entry(v).or_default().push((e, flat(a)));
            }
        }
    }
    let away = |e: EdgeId, v: VertexId| {
        let e = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = e.shape()
        else {
            return None;
        };
        let [a, b] = [e.start(), e.end()];
        let far = if a.id() == v { b } else { a };
        let way = (far.point() - body.vertex(v)?.point()).normalized()?;
        Some(way.as_vec())
    };
    let same_way = |v: VertexId, on: &[(EdgeId, bool)]| {
        let mut ways = on.iter().map(|&(e, flat)| away(e, v).filter(|_| flat));
        let Some(first) = ways.next().flatten() else {
            return false;
        };
        on.len() > 1
            && ways
                .all(|w| w.is_some_and(|w| w.dot(first) > 0.0 && w.cross(first).length() < ALONG))
    };
    let (apart, joined): (Vec<_>, Vec<_>) = at.iter().partition(|(v, on)| same_way(**v, on));
    if apart.is_empty() {
        return Ok(None);
    }
    paid(cx, |budget, stop| {
        stop.check()?;
        budget.charge((count as u64).saturating_mul(1 + apart.len() as u64))?;
        Ok(in_passes(asks, &apart, &joined).map(|turns| (turns, budget.used())))
    })
}

/// The asked edges that meet at a vertex.
type AtVertex<'a> = (&'a VertexId, &'a Vec<(EdgeId, bool)>);

/// `asks` in passes, no two edges of one of `apart` in one pass, those linked by `joined` in one.
fn in_passes(
    asks: &[BlendAsk],
    apart: &[AtVertex<'_>],
    joined: &[AtVertex<'_>],
) -> Option<Vec<Vec<BlendAsk>>> {
    let mut links = Sets::default();
    for (_, on) in joined {
        for pair in on.windows(2) {
            if let [(a, _), (b, _)] = pair {
                links.join(*a, *b);
            }
        }
    }
    let mut pass: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (_, on) in apart {
        let roots: BTreeSet<EdgeId> = on.iter().map(|(e, _)| links.root(*e)).collect();
        let mut taken: BTreeSet<usize> =
            roots.iter().filter_map(|l| pass.get(l).copied()).collect();
        let given = roots.iter().filter(|l| pass.contains_key(l)).count();
        if roots.len() < on.len() || taken.len() < given {
            return None;
        }
        for l in roots {
            if let Entry::Vacant(slot) = pass.entry(l) {
                let free = (0..=taken.len()).find(|k| !taken.contains(k))?;
                taken.insert(free);
                slot.insert(free);
            }
        }
    }
    let of = |e: &EdgeId| pass.get(&links.root(*e)).copied().unwrap_or(0);
    let last = pass.values().max().copied()?;
    let turn = |k: usize| -> Vec<BlendAsk> {
        asks.iter()
            .map(|a| BlendAsk {
                edges: a.edges.iter().filter(|e| of(e) == k).copied().collect(),
                ..a.clone()
            })
            .filter(|a| !a.edges.is_empty())
            .collect()
    };
    Some((0..=last).map(turn).collect())
}

/// `w`, said of a wedge's edge or its end that `out` no longer has, said of the edge or vertex given.
fn given(
    w: &mut Warning,
    out: &Brep,
    edge: impl Fn(EdgeId) -> EdgeId,
    vertex: impl Fn(VertexId) -> VertexId,
) {
    match &mut w.entity {
        Entity::Edge(e) if out.edge(*e).is_none() => *e = edge(*e),
        Entity::Vertex(v) if out.vertex(*v).is_none() => *v = vertex(*v),
        _ => {}
    }
    if let WarningKind::BlendRanPastEnd { end, .. } | WarningKind::BlendStoppedAtEnd { end, .. } =
        &mut w.kind
    {
        *end = vertex(*end);
    }
}

/// `list` of the ends of the request's blend, each picked wedge an edge of its own.
///
/// # Errors
///
/// [`InsertError::Wedge`]; `list`'s.
pub(crate) fn ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    list: impl FnOnce(
        &Brep,
        &[BlendAsk],
        &BlendOptions,
        &mut Cx<'_>,
    ) -> Result<Vec<BlendEnd>, InsertError>,
    cx: &mut Cx<'_>,
) -> Result<Vec<BlendEnd>, InsertError> {
    if !concerned(body, asks, opts) {
        return list(body, asks, opts, cx);
    }
    let mut left = cx.budget();
    let Some(on) = cx.metered(&mut left, |cx| parted(body, asks, opts, cx))? else {
        return cx.metered(&mut left, |cx| list(body, asks, &plain(opts), cx));
    };
    let mut ends = cx
        .metered(&mut left, |cx| list(&on.split.body, &on.asks, &on.opts, cx))
        .map_err(|e| crate::insert::picked_named(e, &on.back))?;
    for x in &mut ends {
        (x.edge, x.piece) = (on.edge(x.edge), on.edge(x.piece));
        x.vertex = crate::made_corner::source(&on.split.changes, x.vertex);
    }
    Ok(ends)
}
