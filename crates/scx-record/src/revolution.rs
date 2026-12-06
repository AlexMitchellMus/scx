// Written for solidcorex. Apache-2.0.
//! A surface of revolution's record (row `PF1086`): a procedural [`Revolution`] stored as its
//! definition, so it reads back as the same procedural surface, to the bit, and not as a
//! bare net.
//!
//! The record is the reversals that take the face back to the surface its definition builds
//! (as a screw sweep's, the `sweep` module), then the generator (its kind's tag and data),
//! its range in the generator's own parameter, the axis's point and its unit direction.
//! Nothing derived is stored: the profile and the net are built again by
//! [`Revolution::new`] and [`Procedural::new`], each through its own checks, so none can
//! disagree with the definition.
//!
//! Any generator is written (the shared generator record, `generator` module): a spindle
//! torus's outer arc and an ellipse arc revolved (scx-make `revolve`), a STEP revolution of a
//! B-spline profile, and a STEP revolution of a line or conic on no quadric (a skew line's
//! hyperboloid, a tilted circle's or an ellipse's turn; row `PF1509`). Version 6 to 10 records
//! wrote only the NURBS kind, under the same code. A face whose definition, written and built
//! again, would not give the same bits is [`WriteCause::NoRecord`]: nothing is written that
//! would not read back to the bit.

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Definition, Procedural, ProceduralError, Revolution, Surface, SurfaceError};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::generator;
use crate::geom::{put_all, surface_at, take_n};
use crate::sweep::{FLIPS, built, flipped};
use crate::wire::{Sink, Source};

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), WriteCause::NoRecord { record })
}

/// A revolution's face: the reversals that take it back to the surface its definition
/// builds, then that definition, as described in the [module](self) docs. A face no
/// reversal takes back (its definition does not build again to the same bits) is
/// [`WriteCause::NoRecord`].
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let base = FLIPS
        .iter()
        .find_map(|&f| Some((f, flipped(p, f, false))).filter(|(_, q)| built(q)));
    let Some(([fu, fv], q)) = base else {
        return Err(no_record(w, "revolution"));
    };
    let Definition::Revolution(r) = q.definition() else {
        return Err(no_record(w, "revolution"));
    };
    w.bool(fu);
    w.bool(fv);
    generator::put(w, &r.generator())?;
    let (range, origin, axis) = (r.range(), r.origin(), r.axis().as_vec());
    put_all(w, &[range.min(), range.max()])?;
    put_all(w, &[origin.x, origin.y, origin.z])?;
    put_all(w, &[axis.x, axis.y, axis.z])
}

/// The face [`put_face`] wrote: its definition built, then reversed as the record says. A
/// record whose axis is not unit to the bit, or that states reversals an earlier choice of
/// [`FLIPS`] would also have reached, is not the writer's ([`ReadCause::NonCanonical`]).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let generator = generator::take(r)?;
    let [lo, hi] = take_n::<2, R>(r)?;
    let [ox, oy, oz] = take_n::<3, R>(r)?;
    let [ax, ay, az] = take_n::<3, R>(r)?;
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let not_canonical = || {
        ReadError::new(
            at,
            ReadCause::NonCanonical {
                record: "revolution",
            },
        )
    };
    let axis = UnitVec3::checked(Vec3::new(ax, ay, az)).ok_or_else(not_canonical)?;
    let range = Extent1d::new(lo, hi)
        .ok_or_else(|| refused(ProceduralError::Range { min: lo, max: hi }))?;
    let rev = Revolution::from_generator(&generator, range, Point3::new(ox, oy, oz), axis)
        .map_err(refused)?;
    let base = Procedural::new(Definition::Revolution(rev)).map_err(refused)?;
    let p = flipped(&base, flips, true);
    for &f in FLIPS.iter().take_while(|&&f| f != flips) {
        if built(&flipped(&p, f, false)) {
            return Err(not_canonical());
        }
    }
    Ok(Surface::Procedural(Arc::new(p)))
}
