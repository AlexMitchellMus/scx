// Written for solidcorex. Apache-2.0.
//! A surface of linear extrusion's record (row `PF1510`): a procedural [`Extrusion`] stored
//! as its definition, so it reads back as the same procedural surface, to the bit, and not as
//! a bare net. scx makes one where a STEP `SURFACE_OF_LINEAR_EXTRUSION` is on no plane or
//! cylinder (a circle extruded askew, a B-spline profile) and for a curve sweep's walls
//! (scx-boolean `curve_sweep`).
//!
//! The record is the reversals that take the face back to the surface its definition builds
//! (as a revolution's, the `revolution` module), then the generator (the shared generator
//! record), its range in the definition's own `u` (whole quarter arcs for a conic), the
//! extrusion vector and the range of `v`. Nothing derived is stored: the profile and the net
//! are built again by [`Extrusion::from_generator`] and [`Procedural::new`], each through its
//! own checks. A face whose definition, built again, would not give the same bits is
//! [`WriteCause::NoRecord`].

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_surface::{Definition, Extrusion, Procedural, ProceduralError, Surface, SurfaceError};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::generator::{self, put_vec, take_vec};
use crate::geom::{put_all, surface_at, take_n};
use crate::sweep::{FLIPS, built, flipped};
use crate::wire::{Sink, Source};

fn no_record<S: Sink>(w: &S) -> WriteError {
    WriteError::new(
        w.at(),
        WriteCause::NoRecord {
            record: "extrusion",
        },
    )
}

/// An extrusion's face: the reversals that take it back to the surface its definition
/// builds, then that definition, as described in the [module](self) docs. A face no
/// reversal takes back is [`WriteCause::NoRecord`].
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let base = FLIPS
        .iter()
        .find_map(|&f| Some((f, flipped(p, f, false))).filter(|(_, q)| built(q)));
    let Some(([fu, fv], q)) = base else {
        return Err(no_record(w));
    };
    let Definition::Extrusion(e) = q.definition() else {
        return Err(no_record(w));
    };
    w.bool(fu);
    w.bool(fv);
    generator::put(w, &e.generator())?;
    let (range, v) = (e.range(), e.v_range());
    put_all(w, &[range.min(), range.max()])?;
    put_vec(w, e.along())?;
    put_all(w, &[v.min(), v.max()])
}

/// The face [`put_face`] wrote: its definition built, then reversed as the record says. A
/// record that states reversals an earlier choice of [`FLIPS`] would also have reached is
/// not the writer's ([`ReadCause::NonCanonical`]).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let generator = generator::take(r)?;
    let [lo, hi] = take_n::<2, R>(r)?;
    let along = take_vec(r)?;
    let [v0, v1] = take_n::<2, R>(r)?;
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let range = Extent1d::new(lo, hi)
        .ok_or_else(|| refused(ProceduralError::Range { min: lo, max: hi }))?;
    let v = Extent1d::new(v0, v1)
        .ok_or_else(|| refused(ProceduralError::Range { min: v0, max: v1 }))?;
    let e = Extrusion::from_generator(&generator, range, along, v).map_err(refused)?;
    let base = Procedural::new(Definition::Extrusion(e)).map_err(refused)?;
    let p = flipped(&base, flips, true);
    for &f in FLIPS.iter().take_while(|&&f| f != flips) {
        if built(&flipped(&p, f, false)) {
            return Err(ReadError::new(
                at,
                ReadCause::NonCanonical {
                    record: "extrusion",
                },
            ));
        }
    }
    Ok(Surface::Procedural(Arc::new(p)))
}
