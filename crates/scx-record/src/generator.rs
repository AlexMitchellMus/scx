// Written for solidcorex. Apache-2.0.
//! A procedural surface's generator ([`Generator`]) as its definition holds it: its kind's
//! tag, then a line's point and direction, a conic's centre and two semi-diameters, or a
//! NURBS curve's record. Shared by the records of a revolution, an extrusion and a drafted
//! wall. The NURBS kind keeps code 0, the only kind a revolution's record wrote before line
//! and conic generators had records.

use std::sync::Arc;

use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::Generator;

use crate::error::{ReadError, WriteCause, WriteError};
use crate::geom::{Record, put_all, take_n};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A procedural surface's generator kind ([`Generator`]).
    pub(crate) enum GeneratorKind: "generator" {
        Nurbs = 0, "nurbs";
        Line = 1, "line";
        Conic = 2, "conic";
    }
}

pub(crate) fn put_vec<S: Sink>(w: &mut S, v: Vec3) -> Result<(), WriteError> {
    put_all(w, &[v.x, v.y, v.z])
}

pub(crate) fn take_vec<R: Source>(r: &mut R) -> Result<Vec3, ReadError> {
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

/// `g`'s tag and data, then a line break. A kind with no record is
/// [`WriteCause::NoRecord`].
pub(crate) fn put<S: Sink>(w: &mut S, g: &Generator) -> Result<(), WriteError> {
    match g {
        Generator::Line { origin, direction } => {
            w.tag(GeneratorKind::Line);
            put_point(w, *origin)?;
            put_vec(w, *direction)?;
        }
        Generator::Conic { origin, a, b } => {
            w.tag(GeneratorKind::Conic);
            put_point(w, *origin)?;
            put_vec(w, *a)?;
            put_vec(w, *b)?;
        }
        Generator::Nurbs(n) => {
            w.tag(GeneratorKind::Nurbs);
            w.line();
            n.put(w)?;
        }
        _ => {
            return Err(WriteError::new(
                w.at(),
                WriteCause::NoRecord {
                    record: GeneratorKind::RECORD,
                },
            ));
        }
    }
    w.line();
    Ok(())
}

/// The generator [`put`] wrote.
pub(crate) fn take<R: Source>(r: &mut R) -> Result<Generator, ReadError> {
    let g = match r.tag()? {
        GeneratorKind::Line => Generator::Line {
            origin: take_point(r)?,
            direction: take_vec(r)?,
        },
        GeneratorKind::Conic => Generator::Conic {
            origin: take_point(r)?,
            a: take_vec(r)?,
            b: take_vec(r)?,
        },
        GeneratorKind::Nurbs => {
            r.line();
            Generator::Nurbs(Arc::new(NurbsCurve::take(r)?))
        }
    };
    r.line();
    Ok(g)
}
