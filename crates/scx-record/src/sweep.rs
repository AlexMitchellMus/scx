// Written for solidcorex. Apache-2.0.
//! A screw sweep's record (pin #23522, #23561): a thread's or coil's wall stored as its
//! definition, so it reads back as the same procedural surface, to the bit, and not as a
//! bare net.
//!
//! The record is the generator (its kind's tag and data), its range in the surface's `v`,
//! then the motion's tag and the screw: origin, unit axis, pitch, the radial law if any
//! (unit direction, angles, offsets) and the stations. Nothing derived is stored: the net,
//! its bound and the screw's gap are built again by [`Screw::stationed`],
//! [`Sweep::from_generator`] and [`Procedural::new`], each through its own checks, so none
//! can disagree with the definition. The pin also stores each span's half angle, the
//! parameter map and the bound, because its kernel keeps the net as the face's geometry and
//! the definition as a label beside it; here the definition is the surface and those follow
//! from it.
//!
//! A path sweep has no record yet ([`WriteCause::NoRecord`](crate::WriteCause::NoRecord)),
//! as in the pin, which keeps those walls as their nets.

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Definition, Generator, Motion, Procedural, ProceduralError, RadialLaw, Screw, Surface,
    SurfaceError, Sweep,
};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::geom::{Record, put_all, surface_at, take_n};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A sweep's generator kind ([`Generator`]).
    pub(crate) enum GeneratorTag: "sweep_generator" {
        Line = 0, "line";
        Conic = 1, "conic";
        Nurbs = 2, "nurbs";
    }
}

tags! {
    /// A sweep's motion kind: a screw only, so far ([`Motion`]).
    pub(crate) enum MotionTag: "sweep_motion" {
        Screw = 0, "screw";
    }
}

fn put_vec<S: Sink>(w: &mut S, v: Vec3) -> Result<(), WriteError> {
    put_all(w, &[v.x, v.y, v.z])
}

fn take_vec<R: Source>(r: &mut R) -> Result<Vec3, ReadError> {
    let [x, y, z] = take_n::<3, R>(r)?;
    Ok(Vec3::new(x, y, z))
}

fn put_point<S: Sink>(w: &mut S, p: Point3) -> Result<(), WriteError> {
    put_all(w, &[p.x, p.y, p.z])
}

fn take_point<R: Source>(r: &mut R) -> Result<Point3, ReadError> {
    let [x, y, z] = take_n::<3, R>(r)?;
    Ok(Point3::new(x, y, z))
}

fn put_f64s<S: Sink>(w: &mut S, xs: &[f64]) -> Result<(), WriteError> {
    w.count(xs.len())?;
    put_all(w, xs)
}

fn take_f64s<R: Source>(r: &mut R) -> Result<Vec<f64>, ReadError> {
    let n = r.count()?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(r.f64()?);
    }
    Ok(out)
}

/// Which reversals of a sweep its record states, in the order a writer tries them: none, `u`,
/// `v`, both.
pub(crate) const FLIPS: [[bool; 2]; 4] =
    [[false, false], [true, false], [false, true], [true, true]];

/// `p` reversed by `flips` (`u` first): an exact involution, its own inverse in the other
/// order.
pub(crate) fn flipped(p: &Procedural, [fu, fv]: [bool; 2], undo: bool) -> Procedural {
    let mut q = p.clone();
    let order = if undo {
        [(fv, ParamAxis::V), (fu, ParamAxis::U)]
    } else {
        [(fu, ParamAxis::U), (fv, ParamAxis::V)]
    };
    for (flip, axis) in order {
        if flip {
            q = q.reversed(axis).0;
        }
    }
    q
}

/// Whether `q` is the surface its definition builds, to the bit.
pub(crate) fn built(q: &Procedural) -> bool {
    Procedural::new(q.definition().clone()).is_ok_and(|b| b == *q)
}

/// A screw sweep's face: the reversals that take it back to the surface its definition
/// builds (a reversed sweep's net is the net reversed, which can differ from the reversed
/// definition's own net in the last bit), then that definition, as described in the
/// [module](self) docs. A face no reversal takes back, and a path sweep, are
/// [`WriteCause::NoRecord`]: nothing is written that would not read back to the bit.
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let base = FLIPS
        .iter()
        .find_map(|&f| Some((f, flipped(p, f, false))).filter(|(_, q)| built(q)));
    let (Some(([fu, fv], q)), Definition::Sweep(_)) = (base, p.definition()) else {
        return Err(no_record(w, "sweep"));
    };
    let Definition::Sweep(s) = q.definition() else {
        return Err(no_record(w, "sweep"));
    };
    w.bool(fu);
    w.bool(fv);
    put_sweep(w, s)
}

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), WriteCause::NoRecord { record })
}

/// The face [`put_face`] wrote: its definition built, then reversed as the record says. A
/// record that states reversals an earlier choice of [`FLIPS`] would also have reached is
/// not the writer's ([`ReadCause::NonCanonical`]).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let base = take_sweep(r, at)?;
    let p = flipped(&base, flips, true);
    for &f in FLIPS.iter().take_while(|&&f| f != flips) {
        if built(&flipped(&p, f, false)) {
            return Err(ReadError::new(
                at,
                ReadCause::NonCanonical { record: "sweep" },
            ));
        }
    }
    Ok(Surface::Procedural(Arc::new(p)))
}

/// A screw sweep's definition, as described in the [module](self) docs; a path sweep is
/// [`WriteCause::NoRecord`].
fn put_sweep<S: Sink>(w: &mut S, s: &Sweep) -> Result<(), WriteError> {
    let Motion::Screw(screw) = s.motion() else {
        return Err(WriteError::new(
            w.at(),
            WriteCause::NoRecord {
                record: "sweep_motion",
            },
        ));
    };
    match s.generator() {
        Generator::Line { origin, direction } => {
            w.tag(GeneratorTag::Line);
            put_point(w, origin)?;
            put_vec(w, direction)?;
        }
        Generator::Conic { origin, a, b } => {
            w.tag(GeneratorTag::Conic);
            put_point(w, origin)?;
            put_vec(w, a)?;
            put_vec(w, b)?;
        }
        Generator::Nurbs(n) => {
            w.tag(GeneratorTag::Nurbs);
            w.line();
            n.put(w)?;
        }
        _ => {
            return Err(WriteError::new(
                w.at(),
                WriteCause::NoRecord {
                    record: GeneratorTag::RECORD,
                },
            ));
        }
    }
    let range = s.range();
    w.f64(range.min())?;
    w.f64(range.max())?;
    w.line();
    w.tag(MotionTag::Screw);
    put_point(w, screw.origin())?;
    put_vec(w, screw.axis().as_vec())?;
    w.f64(screw.pitch())?;
    match screw.law() {
        None => w.bool(false),
        Some(l) => {
            w.bool(true);
            put_vec(w, l.direction().as_vec())?;
            put_f64s(w, l.angles())?;
            put_f64s(w, l.offsets())?;
        }
    }
    w.line();
    put_f64s(w, screw.stations())
}

/// The surface of the definition [`put_sweep`] wrote, its screw, sweep and net built and
/// checked again.
fn take_sweep<R: Source>(r: &mut R, at: usize) -> Result<Procedural, ReadError> {
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let generator = match r.tag()? {
        GeneratorTag::Line => Generator::Line {
            origin: take_point(r)?,
            direction: take_vec(r)?,
        },
        GeneratorTag::Conic => Generator::Conic {
            origin: take_point(r)?,
            a: take_vec(r)?,
            b: take_vec(r)?,
        },
        GeneratorTag::Nurbs => {
            r.line();
            Generator::Nurbs(Arc::new(NurbsCurve::take(r)?))
        }
    };
    let (lo, hi) = (r.f64()?, r.f64()?);
    r.line();
    let at_screw = r.at();
    let MotionTag::Screw = r.tag()?;
    let origin = take_point(r)?;
    let axis = take_vec(r)?;
    let pitch = r.f64()?;
    // A unit vector is kept to the bit ([`UnitVec3::checked`]); one a constructor would
    // normalize again would write back as another record, so it is refused.
    let not_canonical = || {
        ReadError::new(
            at_screw,
            ReadCause::NonCanonical {
                record: MotionTag::RECORD,
            },
        )
    };
    let axis = UnitVec3::checked(axis).ok_or_else(not_canonical)?;
    let law = if r.bool()? {
        let direction = take_vec(r)?;
        let direction = UnitVec3::checked(direction).ok_or_else(not_canonical)?;
        let angles = take_f64s(r)?;
        let offsets = take_f64s(r)?;
        Some(RadialLaw::along(direction, angles, offsets).map_err(refused)?)
    } else {
        None
    };
    r.line();
    let stations = take_f64s(r)?;
    let range = Extent1d::new(lo, hi)
        .ok_or_else(|| refused(ProceduralError::Range { min: lo, max: hi }))?;
    let screw = Screw::stationed(origin, axis, pitch, law, stations).map_err(refused)?;
    let sweep = Sweep::from_generator(&generator, range, screw).map_err(refused)?;
    Procedural::new(sweep).map_err(refused)
}
