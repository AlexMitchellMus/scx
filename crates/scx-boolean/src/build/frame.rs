// Written for solidcorex. Apache-2.0.
//! Which faces of a merged group lie on the survivor's surface: read once for a group, paid, and
//! looked up by every step that merges it (PF11801).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::FaceId;
use scx_num::budget::{Budget, Stop};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::Kept;
use super::whole::Pace;
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// How a group's faces lie to the survivor's surface.
pub(super) struct Frame {
    /// The faces whose surface is the survivor's.
    on: BTreeSet<FaceId>,
    /// Whether all are, turned as it is.
    one: bool,
}

impl Frame {
    /// Reads the group `faces`.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: a look ([`Pace::look`]) for each face and for each knot, point
    /// and weight compared; [`BooleanError::Cancelled`].
    pub(super) fn read(
        m: &Imprint,
        faces: &[FaceId],
        survivor: FaceId,
        kept: &BTreeMap<FaceId, Kept>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut pace = Pace::new(budget, stop);
        let mut on = BTreeSet::new();
        let first = m.draft.face(survivor);
        for &f in faces {
            pace.look()?;
            if let (Some(a), Some(b)) = (&first, m.draft.face(f))
                && (f == survivor || same_surface(a.surface(), b.surface(), &mut pace)?)
            {
                on.insert(f);
            }
        }
        let back = |f: FaceId| kept.get(&f).map(|k| k.back);
        let one = faces
            .iter()
            .all(|&f| on.contains(&f) && back(f) == back(survivor));
        Ok(Self { on, one })
    }

    /// Whether `f` lies on the survivor's surface.
    pub(super) fn holds(&self, f: FaceId) -> bool {
        self.on.contains(&f)
    }

    /// Whether every face lies on the survivor's surface, turned as it is: the faces share one uv.
    pub(super) const fn one(&self) -> bool {
        self.one
    }
}

/// `a == b`, a net read a record at a time. Two holders of one net are the same without a look.
fn same_surface(a: &Surface, b: &Surface, pace: &mut Pace<'_>) -> Result<bool, BooleanError> {
    match (a, b) {
        (Surface::Nurbs(a), Surface::Nurbs(b)) => Ok(Arc::ptr_eq(a, b) || same_net(a, b, pace)?),
        // The nets first, which part most that differ. Two of one net are compared whole, their
        // definitions too: once for the group, paid as the net again, the stop flag not looked at
        // inside.
        (Surface::Procedural(a), Surface::Procedural(b)) => {
            if Arc::ptr_eq(a, b) {
                return Ok(true);
            }
            if !same_net(a.net(), b.net(), pace)? {
                return Ok(false);
            }
            for _ in a.net().points().points() {
                pace.look()?;
            }
            Ok(a == b)
        }
        _ => Ok(a == b),
    }
}

/// `a == b` for two nets, a look for each knot, point and weight.
fn same_net(
    a: &NurbsSurface<3>,
    b: &NurbsSurface<3>,
    pace: &mut Pace<'_>,
) -> Result<bool, BooleanError> {
    for axis in [ParamAxis::U, ParamAxis::V] {
        if a.degree(axis) != b.degree(axis)
            || a.period(axis) != b.period(axis)
            || !same(a.knots(axis), b.knots(axis), pace)?
        {
            return Ok(false);
        }
    }
    let nets = |s: &NurbsSurface<3>| (s.points().nrows(), s.points().ncols(), s.is_rational());
    if nets(a) != nets(b) || !same(a.points().points(), b.points().points(), pace)? {
        return Ok(false);
    }
    if let (Some(p), Some(q)) = (a.weights(), b.weights())
        && !same(p.points(), q.points(), pace)?
    {
        return Ok(false);
    }
    match (a.weighted_points(), b.weighted_points()) {
        (Some(p), Some(q)) => same(p.points(), q.points(), pace),
        _ => Ok(true),
    }
}

/// Whether two lists are equal, a look for each pair before it is compared.
fn same<T: PartialEq>(a: &[T], b: &[T], pace: &mut Pace<'_>) -> Result<bool, BooleanError> {
    if a.len() != b.len() {
        return Ok(false);
    }
    for (p, q) in a.iter().zip(b) {
        pace.look()?;
        if p != q {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
