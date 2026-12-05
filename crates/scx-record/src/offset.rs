// Written for solidcorex. Apache-2.0.
//! An offset sheet's record (pin `OffsetDefinition::to_record`): a surface moved along its
//! normal ([`Offset`]) stored as its definition and its net, so it reads back as the same
//! procedural surface, and not as a bare net that has lost what it is the offset of.
//!
//! The record is the reversals, the base (any surface record, a blend's face or another
//! offset included), the distance, the aim the net was fitted within, the bound it is stated
//! within, why its fit stopped (which can only withhold a certificate on read), the placement
//! (its three axes and translation, 12 numbers) and the net, at the base's own parameters and
//! already placed. The net is no function of the definition (a fit
//! stops where it stops), so it is stored, as in the pin's record; its bound is not taken on
//! the writer's word: reading proves the net against the definition again and runs the fold
//! check, as the pin's `OffsetDefinition::recertify` does on read ([`Offset::from_written`]).
//!
//! A reversed offset's net is its unreversed net reversed exactly, so the writer undoes the
//! reversals ([`Procedural::reversed`], an exact involution) and the reader applies them to
//! the offset it proves: the face read is the face written, net, place and bound to the bit.
//!
//! The pin writes the base's NURBS form and a parameter map; scx stores the base as its own
//! record, so an analytic base reads back analytic and the map is the two reversals.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Definition, Ended, Offset, OffsetProof, OffsetWritten, Procedural, ProceduralError, Surface,
    SurfaceError,
};

use crate::error::{ReadError, WriteCause, WriteError};
use crate::geom::{Record, put_all, surface_at, take_n};
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// Why an offset's fit stopped ([`Ended`]).
    pub(crate) enum EndedTag: "offset_ended" {
        Within = 0, "within";
        Cap = 1, "cap";
        Floor = 2, "floor";
        NoRoom = 3, "no_room";
    }
}

const fn ended_tag(e: Ended) -> EndedTag {
    match e {
        Ended::Within => EndedTag::Within,
        Ended::Cap => EndedTag::Cap,
        Ended::Floor => EndedTag::Floor,
        Ended::NoRoom => EndedTag::NoRoom,
    }
}

const fn ended_of(t: EndedTag) -> Ended {
    match t {
        EndedTag::Within => Ended::Within,
        EndedTag::Cap => Ended::Cap,
        EndedTag::Floor => Ended::Floor,
        EndedTag::NoRoom => Ended::NoRoom,
    }
}

/// `p` with each reversal in `[u, v]` applied (`undo` false) or taken back (`undo` true):
/// the same exact involution either way, in the opposite order.
fn flipped(p: &Procedural, [fu, fv]: [bool; 2], undo: bool) -> Procedural {
    let order = if undo {
        [(fv, ParamAxis::V), (fu, ParamAxis::U)]
    } else {
        [(fu, ParamAxis::U), (fv, ParamAxis::V)]
    };
    let mut q = p.clone();
    for (flip, axis) in order {
        if flip {
            q = q.reversed(axis).0;
        }
    }
    q
}

fn put_place<S: Sink>(w: &mut S, a: &Affine) -> Result<(), WriteError> {
    for v in [a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part()] {
        put_all(w, &[v.x, v.y, v.z])?;
    }
    Ok(())
}

fn take_place<R: Source>(r: &mut R) -> Result<Affine, ReadError> {
    let mut v = [Vec3::new(0.0, 0.0, 0.0); 4];
    for slot in &mut v {
        let [x, y, z] = take_n::<3, R>(r)?;
        *slot = Vec3::new(x, y, z);
    }
    let [x, y, z, o] = v;
    Ok(Affine::from_axes(x, y, z, Point3::ORIGIN + o))
}

/// An offset's face, as described in the [module](self) docs. `p`'s definition is an
/// [`Offset`]; a base with no record refuses with its own [`WriteCause::NoRecord`].
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let Definition::Offset(o) = p.definition() else {
        return Err(WriteError::new(
            w.at(),
            WriteCause::NoRecord { record: "offset" },
        ));
    };
    let flips = o.flip();
    let q = flipped(p, flips, true);
    let Definition::Offset(o) = q.definition() else {
        return Err(WriteError::new(
            w.at(),
            WriteCause::NoRecord { record: "offset" },
        ));
    };
    w.bool(flips[0]);
    w.bool(flips[1]);
    w.line();
    o.base().put(w)?;
    w.line();
    put_all(w, &[o.distance().mm(), o.aim(), o.bound()])?;
    w.tag(ended_tag(match o.proof() {
        OffsetProof::Certified => Ended::Within,
        OffsetProof::Unproven { ended, .. } => ended,
    }));
    put_place(w, o.place())?;
    w.line();
    o.net().put(w)
}

/// The face [`put_face`] wrote: the offset proved from its record ([`Offset::from_written`]),
/// then reversed as the record says. A net the definition does not hold within the stated
/// bound is refused with that constructor's cause, not refitted.
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    r.line();
    let base = Surface::take(r)?;
    r.line();
    let [distance, aim, stated] = take_n::<3, R>(r)?;
    let ended = ended_of(r.tag()?);
    let place = take_place(r)?;
    r.line();
    let net = NurbsSurface::take(r)?;
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    // No budget: the record was proved once within one where the offset was made.
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let written = OffsetWritten {
        place,
        aim,
        stated,
        ended,
    };
    let o = Offset::from_written(
        base,
        Length::from_mm(distance),
        net,
        written,
        &mut budget,
        &stop,
    )
    .map_err(refused)?;
    let p = Procedural::new(o).map_err(refused)?;
    Ok(Surface::Procedural(Arc::new(flipped(&p, flips, false))))
}
