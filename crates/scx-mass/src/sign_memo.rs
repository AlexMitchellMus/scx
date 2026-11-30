// Written for solidcorex. Apache-2.0.
//! The shell sign memo (research 84 RB4): a shell's certified volume sign
//! ([`crate::volume_sign`]), kept in the caller's [`Scratch`] and keyed by the bits the
//! enclosure reads, so a rebuild that leaves a shell as it was certifies it once.
//!
//! The enclosure is a function of the weighted faces in face-id order and nothing else of the
//! body (the `enclose` module). The input is their bits, written by the record format's own
//! writers ([`scx_record::Record`]), so every bit counts:
//!
//! - whether a procedural face is refused or read as its net (`volume_sign` against
//!   `net_volume_sign`);
//! - the number of faces; per face in id order, its weight (`+1`, `-1`, `+2`, ...) and its
//!   surface, sense included (the walk's patches, domain and break lines);
//! - each loop's uses in order: the use's sense, its pcurve and interval (or its point);
//!   the edge's slot, numbered by first appearance in the set (the balance check reads edge
//!   identity across faces, not the ids themselves); the edge's box as the body grows it
//!   (it places `z0` and bounds the strips: it holds the edge's accuracy and the body's
//!   resolution); the edge's shape (the strip's target); the use's end vertices' points
//!   (the caps and a collapsed edge's target).
//!
//! Left out on purpose: face, edge and shell ids (each appears only in an error, and an error
//! is never kept) and the face sides past the weight they give. So a shell a Boolean keeps or
//! renumbers hits.
//!
//! **A hit is the recompute**, as the face integral memo (`memo`): the entry holds the full
//! bits and a hit needs them equal; a hit charges the recorded work first, so a budget runs
//! out on a hit where the recompute does, as `Exhausted`. Only a decided sign is kept. A set
//! whose bits cannot be written (a value not finite, a kind with no record) is certified
//! without the memo.

use std::collections::BTreeMap;

use scx_brep::op::{Memo, Scratch, Weigh};
use scx_brep::{EdgeId, EdgeShape, Entity, Face, ShellId, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_record::{Record, Sink, WriteError, Writer};

use crate::enclose::{Nets, Sign};
use crate::error::MassError;
use crate::face::fail;
use crate::kronrod::Meter;

impl Weigh for Sign {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// The sign of the weighted `faces` of `shell` read under `nets`, from `scratch` when the
/// same bits were certified before, else by `certify` and kept.
pub(crate) fn sign(
    faces: &[(Face<'_>, f64)],
    shell: ShellId,
    nets: Nets,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
    certify: impl FnOnce(&mut Budget) -> Result<Sign, MassError>,
) -> Result<Sign, MassError> {
    let Some(bits) = bits(faces, nets) else {
        return certify(budget);
    };
    let key = crate::memo::key(&bits);
    let miss = match scratch.memo::<Vec<u8>, Sign>(key, bits) {
        Memo::Hit(hit) => {
            return hit
                .charge(|w| Meter::new(budget, stop).charge(w))
                .map_err(|f| fail(Entity::from(shell), f));
        }
        Memo::Miss(miss) => miss,
    };
    let before = budget.used();
    let s = certify(budget)?;
    let work = budget.used().saturating_sub(before);
    miss.keep(scratch, s, work);
    Ok(s)
}

/// The bits the enclosure of `faces` reads; `None` when they cannot be written.
fn bits(faces: &[(Face<'_>, f64)], nets: Nets) -> Option<Vec<u8>> {
    let mut w = Writer::new();
    w.u8(match nets {
        Nets::Refused => 0,
        Nets::Read => 1,
    });
    write(&mut w, faces).ok()?;
    Some(w.finish())
}

fn sense(w: &mut Writer, s: Sense) {
    w.u8(match s {
        Sense::Forward => 0,
        Sense::Reversed => 1,
    });
}

fn point(w: &mut Writer, p: scx_num::vector3d::Point3) -> Result<(), WriteError> {
    w.f64(p.x)?;
    w.f64(p.y)?;
    w.f64(p.z)
}

fn write(w: &mut Writer, faces: &[(Face<'_>, f64)]) -> Result<(), WriteError> {
    let mut slots: BTreeMap<EdgeId, u64> = BTreeMap::new();
    w.u64(faces.len() as u64);
    for &(f, weight) in faces {
        w.f64(weight)?;
        f.surface().put(w)?;
        w.u64(f.loops().len() as u64);
        for lp in f.loops() {
            w.u64(lp.len() as u64);
            for u in lp.uses() {
                sense(w, u.sense());
                match u.geom() {
                    UseGeom::Pcurve { curve, interval } => {
                        w.u8(0);
                        curve.put(w)?;
                        w.f64(interval.min())?;
                        w.f64(interval.max())?;
                    }
                    UseGeom::Point(p) => {
                        w.u8(1);
                        w.f64(p.x)?;
                        w.f64(p.y)?;
                    }
                }
                let e = u.edge();
                let next = slots.len() as u64;
                w.u64(*slots.entry(e.id()).or_insert(next));
                match e.bounding_box() {
                    Some(b) => {
                        w.u8(1);
                        point(w, b.min())?;
                        point(w, b.max())?;
                    }
                    None => w.u8(0),
                }
                match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        w.u8(0);
                        curve.put(w)?;
                        w.f64(interval.min())?;
                        w.f64(interval.max())?;
                    }
                    EdgeShape::Collapsed => w.u8(1),
                }
                point(w, u.start().point())?;
                point(w, u.end().point())?;
            }
        }
    }
    Ok(())
}
