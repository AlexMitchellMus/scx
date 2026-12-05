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
//! Only a NURBS generator is written: a spindle torus's outer arc and an ellipse arc
//! revolved (scx-make `revolve`), and a STEP revolution of a B-spline profile. A line or a
//! conic generator revolves to an analytic surface wherever scx makes one, and is
//! [`WriteCause::NoRecord`] here, as is a face whose definition, written and built again,
//! would not give the same bits: nothing is written that would not read back to the bit.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::{
    Definition, Generator, Procedural, ProceduralError, Revolution, Surface, SurfaceError,
};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::geom::{Record, put_all, surface_at, take_n};
use crate::sweep::{FLIPS, built, flipped};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A revolution's generator kind: a NURBS curve only, so far ([`Generator`]).
    pub(crate) enum RevolutionGenerator: "revolution_generator" {
        Nurbs = 0, "nurbs";
    }
}

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), WriteCause::NoRecord { record })
}

/// The revolution of `generator` over `range` about the line through `origin` along `axis`,
/// as [`Revolution::new`] builds it.
fn revolution(
    generator: &Arc<NurbsCurve<3>>,
    range: Extent1d,
    origin: Point3,
    axis: Vec3,
) -> Result<Revolution, ProceduralError> {
    Revolution::new(&Curve::Nurbs(Arc::clone(generator)), range, origin, axis)
}

/// A revolution's face: the reversals that take it back to the surface its definition
/// builds, then that definition, as described in the [module](self) docs. A face no
/// reversal takes back, a generator that is no NURBS curve and a definition that does not
/// build again to the same bits are [`WriteCause::NoRecord`].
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
    let Generator::Nurbs(n) = r.generator() else {
        return Err(no_record(w, RevolutionGenerator::RECORD));
    };
    let (range, origin, axis) = (r.range(), r.origin(), r.axis().as_vec());
    if revolution(&n, range, origin, axis).ok().as_ref() != Some(r) {
        return Err(no_record(w, "revolution"));
    }
    w.bool(fu);
    w.bool(fv);
    w.tag(RevolutionGenerator::Nurbs);
    w.line();
    n.put(w)?;
    w.line();
    put_all(w, &[range.min(), range.max()])?;
    put_all(w, &[origin.x, origin.y, origin.z])?;
    put_all(w, &[axis.x, axis.y, axis.z])
}

/// The face [`put_face`] wrote: its definition built, then reversed as the record says. A
/// record whose axis is not unit to the bit, or that states reversals an earlier choice of
/// [`FLIPS`] would also have reached, is not the writer's ([`ReadCause::NonCanonical`]).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let RevolutionGenerator::Nurbs = r.tag()?;
    r.line();
    let generator = Arc::new(NurbsCurve::take(r)?);
    r.line();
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
    let rev =
        revolution(&generator, range, Point3::new(ox, oy, oz), axis.as_vec()).map_err(refused)?;
    if rev.axis() != axis {
        return Err(not_canonical());
    }
    let base = Procedural::new(Definition::Revolution(rev)).map_err(refused)?;
    let p = flipped(&base, flips, true);
    for &f in FLIPS.iter().take_while(|&&f| f != flips) {
        if built(&flipped(&p, f, false)) {
            return Err(not_canonical());
        }
    }
    Ok(Surface::Procedural(Arc::new(p)))
}
