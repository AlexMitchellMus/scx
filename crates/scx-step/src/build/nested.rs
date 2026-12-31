// Written for solidcorex. Apache-2.0.
//! The closed shells of one surface model that touch along edges they share
//! ([`crate::skeleton::touching`]), built as a solid each: [`split`].
//!
//! A shell that lies in another and is written the other way round is its hollow, which touches the
//! skin where they share an edge. As two solids they would hold the hollow's space twice. So the two
//! stay one body, which waits on [`Waits::NonManifold`](crate::import::Waits::NonManifold) where they
//! share an edge, as the body of all the model's shells did. A solid written inside out beside the
//! others is no such shell, and one that lies in another and faces the same way is a solid as read,
//! as in a model whose shells share nothing
//! ([`Note::ClosedShellWithin`]).

use std::borrow::Cow;

use scx_algo::box_tree::BoxTree;
use scx_base::union_find::Sets;
use scx_bodyq::{PointClass, classify_point_under};
use scx_brep::op::{Cx, Proofs};
use scx_brep::{Brep, EdgeShape, Region};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_p21::Exchange;

use super::{Result, build_body};
use crate::import::{BuildError, Built, BuiltBodies, Note};
use crate::{ImportWarning, ImportedBody, ReadOptions, ShellPlan};

/// The bodies of `body`, whose closed shells touch ([`crate::skeleton::touching`]): one of each
/// shell, but one of all those that hollows tie together ([`opposed`]). `number` gives the number of
/// the shell at a place in the list, and a body has that of its first.
pub(super) fn split<'a>(
    ex: &Exchange,
    body: &ImportedBody,
    number: impl Fn(usize) -> usize,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> BuiltBodies<'a> {
    let of = |k: usize, shells: Vec<ShellPlan>| ImportedBody {
        entity: body.entity,
        number: number(k),
        name: body.name.clone(),
        kind: body.kind,
        representation: body.representation,
        context: body.context,
        shells,
        proved_to: body.proved_to,
    };
    let build = |plan: ImportedBody, cx: &mut Cx<'_>| {
        let made = if cx.stop.is_set() {
            Err(BuildError::Cancelled)
        } else {
            build_body(ex, &plan, opts, cx)
        };
        (plan, made)
    };
    let shells = body.shells.iter().enumerate();
    let mut every: Vec<(ImportedBody, Result<Built>)> = shells
        .map(|(k, s)| build(of(k, vec![s.clone()]), cx))
        .collect();
    let (at, solids): (Vec<usize>, Vec<Piece<'_>>) = every
        .iter()
        .enumerate()
        .filter_map(|(k, (_, made))| {
            let b = made.as_ref().ok().filter(|b| b.surfaces.is_none())?;
            let turned = |n: &Note| matches!(n, Note::TurnedShell { .. });
            let turned = b.notes.iter().any(turned);
            let body = &b.body;
            Some((k, Piece { body, turned }))
        })
        .unzip();
    match opposed(&solids, cx) {
        Ok(tied) => {
            // The places in `at` rise, so the lowest of a set is its first shell.
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); body.shells.len()];
            for (i, &k) in at.iter().enumerate() {
                if let Some(of) = at
                    .get(tied.root(i))
                    .and_then(|&first| groups.get_mut(first))
                {
                    of.push(k);
                }
            }
            let mut gone = vec![false; body.shells.len()];
            for of_one in groups.into_iter().filter(|g| g.len() > 1) {
                let (Some(&first), Some((_, others))) = (of_one.first(), of_one.split_first())
                else {
                    continue;
                };
                for &k in others {
                    if let Some(gone) = gone.get_mut(k) {
                        *gone = true;
                    }
                }
                let shells = of_one.iter().filter_map(|&k| body.shells.get(k).cloned());
                if let Some(slot) = every.get_mut(first) {
                    *slot = build(of(first, shells.collect()), cx);
                }
            }
            let mut gone = gone.into_iter();
            every.retain(|_| !gone.next().unwrap_or_default());
        }
        Err(_) => every
            .iter_mut()
            .for_each(|(_, made)| *made = Err(BuildError::Cancelled)),
    }
    let model = body.entity;
    let mut warnings = Vec::new();
    if every.len() > 1 {
        let shells = body.shells.len();
        warnings.push(ImportWarning::ClosedShellsApart { model, shells });
        for (plan, made) in &every {
            warnings.extend(left_out(plan, made));
        }
    }
    let bodies = every.into_iter().map(|(p, m)| (Cow::Owned(p), m)).collect();
    BuiltBodies { bodies, warnings }
}

/// The shells of `body`, one of several bodies of its model, where it was `made` none: not said of
/// a build that was stopped.
pub(super) fn left_out(
    body: &ImportedBody,
    made: &Result<Built>,
) -> impl Iterator<Item = ImportWarning> {
    let refused = matches!(made, Err(why) if !matches!(why, BuildError::Cancelled));
    let shells = body.shells.iter().filter(move |_| refused);
    shells.map(|s| ImportWarning::ShellLeftOut {
        model: body.entity,
        shell: s.entity,
    })
}

/// A closed shell built as a solid of its own.
struct Piece<'a> {
    body: &'a Brep,
    /// Whether the file wrote it inside out ([`Note::TurnedShell`](crate::Note::TurnedShell)).
    turned: bool,
}

/// The `pieces`, each by its place in the list, with those that lie in another written the other way
/// round in one set with that other. So is a pair the budget does not settle. Pieces that all face
/// one way ask nothing.
///
/// # Errors
///
/// [`BuildError::Cancelled`].
fn opposed(pieces: &[Piece<'_>], cx: &mut Cx<'_>) -> Result<Sets<usize>> {
    let turned = pieces.iter().filter(|p| p.turned).count();
    if turned == 0 || turned == pieces.len() {
        return Ok(Sets::default());
    }
    // perf: only a model with a shell inside out pays this: its boxes, and the points of each
    // shell whose box meets that of one the other way round, as far as the first that is outside.
    let mut budget = cx.budget();
    cx.counted(|cx| {
        let found = look(pieces, cx.settings.proofs, &mut budget, cx.stop);
        (found, budget.used().min(budget.limit()))
    })
}

/// [`opposed`] on `budget`; where it does not hold the search for pairs, all of `pieces` in one set.
fn look(
    pieces: &[Piece<'_>],
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sets<usize>> {
    let all = || {
        let mut one = Sets::default();
        (1..pieces.len()).for_each(|k| {
            one.join(0, k);
        });
        one
    };
    let faces: usize = pieces.iter().map(|p| p.body.faces().len()).sum();
    if budget.charge((pieces.len() + faces) as u64).is_err() {
        return Ok(all());
    }
    let (at, boxes): (Vec<usize>, Vec<Extent3d>) = pieces
        .iter()
        .enumerate()
        .filter_map(|(k, p)| Some((k, p.body.bounding_box()?)))
        .unzip();
    // A body with no box may lie in any and any in it.
    if at.len() < pieces.len() {
        return Ok(all());
    }
    let met = BoxTree::new(&boxes).self_pairs_until(0.0, || {
        stop.check().map_err(|_| Some(BuildError::Cancelled))?;
        budget.charge(1).map_err(|_| None)
    });
    let met = match met {
        Ok(met) => met,
        Err(Some(cancelled)) => return Err(cancelled),
        Err(None) => return Ok(all()),
    };
    let mut out = Sets::default();
    // Once the budget has ended nothing more is asked: an unsettled pair stays together.
    let mut spent = false;
    for (a, b) in met {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let (Some(x), Some(y)) = (pieces.get(a), pieces.get(b)) else {
            continue;
        };
        if x.turned == y.turned {
            continue;
        }
        // That the box of one is in the other's is not asked: a slanted face's box is wider than
        // the face.
        for (x, y) in [(x, y), (y, x)] {
            let apart = if spent {
                false
            } else {
                match outside(x.body, y.body, proofs, budget, stop)? {
                    Found::Outside => true,
                    Found::Not => false,
                    Found::Spent => {
                        spent = true;
                        false
                    }
                }
            };
            if !apart {
                out.join(a, b);
            }
        }
    }
    Ok(out)
}

/// What [`outside`] finds.
enum Found {
    Outside,
    Not,
    /// The budget ended first.
    Spent,
}

/// Whether a point of `x` is found outside `y`, a point in each face, and the middles of the edges
/// where every face's is on `y`: then `x` does not lie in `y`.
fn outside(x: &Brep, y: &Brep, proofs: Proofs, budget: &mut Budget, stop: &Stop) -> Result<Found> {
    let mut within = false;
    for f in x.faces() {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let Ok(point) = f.inner_point_by(|n| budget.charge(1 + n)) else {
            return Ok(Found::Spent);
        };
        match side(y, point, proofs, budget, stop)? {
            Side::Out => return Ok(Found::Outside),
            Side::In => within = true,
            Side::Open => {}
            Side::Spent => return Ok(Found::Spent),
        }
    }
    if within {
        return Ok(Found::Not);
    }
    for e in x.edges() {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        if budget.charge(1).is_err() {
            return Ok(Found::Spent);
        }
        let point = match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        };
        match side(y, point, proofs, budget, stop)? {
            Side::Out => return Ok(Found::Outside),
            Side::In => return Ok(Found::Not),
            Side::Spent => return Ok(Found::Spent),
            Side::Open => {}
        }
    }
    Ok(Found::Not)
}

/// Where a point lies against a solid.
enum Side {
    In,
    Out,
    /// On it, or not told of this point: another may tell.
    Open,
    /// The budget is spent.
    Spent,
}

fn side(
    y: &Brep,
    p: Option<Point3>,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Side> {
    let Some(p) = p else {
        return Ok(Side::Open);
    };
    match classify_point_under(y, p, proofs, budget, stop) {
        Ok(PointClass::In(r)) if y.region(r).is_some_and(Region::is_solid) => Ok(Side::In),
        Ok(PointClass::In(_)) => Ok(Side::Out),
        Err(e) if e.kind() == ErrorKind::Cancelled => Err(BuildError::Cancelled),
        Err(e) if e.kind() == ErrorKind::Exhausted => Ok(Side::Spent),
        Ok(_) | Err(_) => Ok(Side::Open),
    }
}
