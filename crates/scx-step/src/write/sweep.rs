// Written for solidcorex. Apache-2.0.
//! An extrusion or revolution in a CSG shape representation (issue 705).
//! AP242 takes a swept face here, even when the input swept an area.

use std::sync::Arc;

use super::{Body, Cx, Exchange, Header, Instance, Param, Solid, WriteError, Writer};
use super::{nets, p42, r, s, topology};
use crate::{Resolved, SourceSolid, solids};

/// A sweep and the file that supplies its profile. Keep one shared exchange
/// for all the bodies read from the same file.
#[derive(Clone, Debug, PartialEq)]
pub struct Sweep {
    /// The original construction from [`crate::Built::source_solid`].
    pub source: SourceSolid,
    /// Where its profile and trims are defined.
    pub exchange: Arc<Exchange>,
    /// The representation's units and uncertainty ([`crate::ImportedBody::context`]).
    pub context: Resolved,
}

/// Why the writer did not replace a body's faces with a sweep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepCause {
    /// There is no such part or body.
    NotABody,
    /// The source is not an extrusion or revolution of a planar area or face.
    NotSweep,
    /// A primitive was requested for the same body in the options as well.
    PrimitiveRequested,
    /// Other records can refer to the body's boundary.
    BoundaryNeeded,
    /// The profile or the proposed records could not be verified.
    Unverified,
    /// Rebuilding the records gave a different body, for example after an edit.
    Mismatch,
}

/// Try the entire construction in a fresh section. Only records made here
/// are candidates for the output, never entity numbers or text from the input.
fn trial(
    name: &str,
    sweep: &Sweep,
    uncertainty: f64,
    cx: &mut Cx<'_>,
) -> Result<(Exchange, u64, super::Brep), SweepCause> {
    use SweepCause::Unverified;

    let mut w = Writer::new();
    let mut work = cx.budget();
    let (kind, along, size) = match sweep.source.solid {
        Solid::Extruded {
            direction, depth, ..
        } => (
            "EXTRUDED_FACE_SOLID",
            p42::direction(&mut w, direction),
            depth,
        ),
        // Not the angle the source has written: a whole turn from a rounded degree is a hair
        // off, and a reader could take that for a slit.
        Solid::Revolved { axis, angle, .. } => {
            ("REVOLVED_FACE_SOLID", p42::axis1(&mut w, &axis), angle)
        }
        _ => return Err(SweepCause::NotSweep),
    };
    let along = along.map_err(|_| Unverified)?;
    let sheet = solids::sweep_profile(&sweep.exchange, sweep.source, &sweep.context, cx, &mut work)
        .ok_or(Unverified)?;
    let face =
        topology::profile(&mut w, &sheet, uncertainty, &mut work, cx.stop).ok_or(Unverified)?;
    let item = Instance::simple(kind, vec![s(name), r(face), r(along), Param::Real(size)]);
    let id = w.add_distinct(item).map_err(|_| Unverified)?;
    let ex = Exchange::new(Header::default(), w.finish(None));
    let made = solids::rebuild_sweep(&ex, id, uncertainty, cx, &mut work).ok_or(Unverified)?;
    Ok((ex, id, made))
}

/// Commit exactly the checked records, shifting only their local references.
/// In particular no trial changes the numbering of a fallback file.
pub(super) fn checked(
    w: &mut Writer,
    body: &Body<'_>,
    sweep: &Sweep,
    uncertainty: f64,
    needs_boundary: bool,
    cx: &mut Cx<'_>,
) -> Result<Result<u64, SweepCause>, WriteError> {
    if needs_boundary {
        return Ok(Err(SweepCause::BoundaryNeeded));
    }
    let stopped = || cx.stop.is_set();
    super::scan::go_on(&stopped)?;
    let candidate = trial(body.name, sweep, uncertainty, cx);
    if cx.stop.is_set() {
        return Err(WriteError::Cancelled);
    }
    let (ex, id, made) = match candidate {
        Ok(done) => done,
        Err(cause) => return Ok(Err(cause)),
    };
    if !made.same_content(body.body) {
        return Ok(Err(SweepCause::Mismatch));
    }
    let offset = w.len() as u64;
    for (_, e) in ex.instances() {
        super::scan::go_on(&|| cx.stop.is_set())?;
        w.add_distinct(nets::shifted(e, offset)?)?;
    }
    Ok(Ok(offset + id))
}
