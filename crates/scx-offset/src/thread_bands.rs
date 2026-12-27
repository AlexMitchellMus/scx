// Written for solidcorex. Apache-2.0.
//! A thread whose grown turns run into each other, taken off in bands (row `PF10713`).
//!
//! A thread's groove grown by a wall gets wider along the axis with the wall. From some wall on
//! (0.2157 for an M6x1 bore) it is wider than the pitch: each turn runs into the next, faces and
//! edges of the groove are used up in part, and no move of the faces one by one gives the body.
//! The grown groove is a union all the same, and a union can be taken off a body piece by piece.
//!
//! **The bands.** At a radius `r` the groove grown by `w` reaches over an interval of heights,
//! from the lower flank moved by `w` to the upper one moved by `w`. A band is the same groove with
//! its bore, floor and ends moved by `w` and its flanks by `a` and `b`, neither past `w`, so it lies
//! inside the grown groove. The first band has `a = w`, the last `b = w`, and from each band to
//! the next `a` falls and `b` rises by the same step. So the bands together are the grown groove
//! where, at every radius from the moved bore to the moved floor,
//! - each band is narrower than the pitch, so its own turns stand apart and it is a body the
//!   moves give, and
//! - the lower side of each band's successor lies under the upper side of the band: no gap is
//!   left between them.
//!
//! Both are proved over the whole range of radii, from the screw sweeps themselves
//! ([`scx_surface::ThreadGroove`]), each flank's stored net allowed for by its own distance from
//! the sweep. The outermost flanks are the true ones, moved by `w`; every other flank lies
//! inside a neighbour and is gone.
//!
//! **How many.** With `P` the pitch, `D` how much wider the grown groove is at its widest
//! radius than at its narrowest, and `X` how far its greatest width passes the pitch, `k + 1`
//! bands of equal width share the room `P - D` evenly between the strip left between the turns
//! of one band and the overlap of two when each is `((P - D) k - X) / (2 k + 1)`. The count is
//! the least with a tenth of the room in each: fewer bands leave thinner strips, more cost
//! more Booleans, and the body is the same.
//!
//! **Where.** Whether the turns meet is read up front ([`Turns`]), never from an offset's
//! refusal. A thread not read (a flank that is no line's sweep, one in pieces, several starts,
//! a groove without a floor, whose room is nought) goes the way of any other body.
//!
//! The pin refuses such a thread: its section certificate finds that the land between two turns
//! is "replaced by a helical crossing" and asks for other adjacency (`section_order::Band::certify`).

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_num::budget::{Stop, Stopped};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_surface::{OverRadii, ScrewLine, Surface, ThreadGroove, as_screw, screw_line};

use crate::error::OffsetError;

/// The least share of the room each strip and each overlap has (module docs, **How many**).
const SHARE: f64 = 0.1;

/// The turns of a thread's groove once its faces have moved.
pub(crate) enum Turns {
    /// They stand apart: the move is any other body's.
    Apart,
    /// They run into each other, or are not proved apart: the bands the groove is taken off in,
    /// each with how far the two flanks move out of the groove.
    Meet {
        /// The groove's two flanks.
        flanks: [FaceId; 2],
        /// The two moves of each band.
        bands: Vec<[f64; 2]>,
    },
}

/// Which side of its faces a thread's groove is.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Groove {
    /// The space a body's thread leaves; it grows as the faces move into the body.
    Space,
    /// The material of a tool, which grows as its faces move out.
    Material,
}

/// Whether the solid is on the front of `face`; `None` with solid on both sides or neither.
fn solid_in_front(face: Face<'_>) -> Option<bool> {
    let solid = |side| face.shell(side).region().is_solid();
    let (front, back) = (solid(FaceSide::Front), solid(FaceSide::Back));
    (front != back).then_some(front)
}

/// One flank: its face, its line, which way along the line's normal the groove grows, and how
/// far the face's stored surface may stand from the line's sweep.
struct Flank {
    face: FaceId,
    line: ScrewLine,
    grows: f64,
    gap: f64,
}

impl Flank {
    fn of(face: Face<'_>, groove: Groove) -> Option<Self> {
        let line = screw_line(face.surface())?;
        let (read, gap) = as_screw(face.surface())?;
        let gap = match (gap, &read) {
            (Some(gap), _) => gap,
            (None, Surface::Procedural(p)) => p.bound(),
            _ => return None,
        };
        // Out of the solid is to the front where the solid is behind.
        let front = solid_in_front(face)? == (groove == Groove::Space);
        Some(Self {
            face: face.id(),
            line,
            grows: if front { 1.0 } else { -1.0 },
            gap,
        })
    }
}

/// The radii about the screw of `line` of the cylinders beside `face`, each moved as `moved`
/// says a face goes out of the solid.
fn beside(
    body: &Brep,
    face: Face<'_>,
    line: &ScrewLine,
    moved: &impl Fn(FaceId) -> f64,
    zone: f64,
) -> Vec<f64> {
    let (origin, axis) = (line.screw.origin(), line.screw.axis().as_vec());
    let mut seen = BTreeSet::new();
    let mut radii = Vec::new();
    for x in face.uses().flat_map(|u| u.edge().fins()) {
        if x.face == face.id() || !seen.insert(x.face) {
            continue;
        }
        let Some(other) = body.face(x.face) else {
            continue;
        };
        let Surface::Cylinder(c) = other.surface() else {
            continue;
        };
        let along = c.frame().z().as_vec();
        let w = c.frame().origin() - origin;
        if along.cross(axis).length() > 1.0e-9 || (w - axis * w.dot(axis)).length() > zone {
            continue;
        }
        let out = if crate::features::hollow_round(other) {
            -1.0
        } else {
            1.0
        };
        radii.push(c.radius().mm() + out * moved(x.face));
    }
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| (*a - *b).abs() <= zone);
    radii
}

/// The turns of the thread in `body` once each face `f` has moved `moved(f)` out of the solid;
/// `None` where `body` has no thread read (module docs, **Where**), or its bands are not proved.
///
/// # Errors
///
/// [`OffsetError::Stopped`].
pub(crate) fn turns(
    body: &Brep,
    groove: Groove,
    moved: impl Fn(FaceId) -> f64,
    stop: &Stop,
) -> Result<Option<Turns>, OffsetError> {
    let mut flanks = body.faces().filter_map(|f| Flank::of(f, groove));
    let (Some(a), Some(b), None) = (flanks.next(), flanks.next(), flanks.next()) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let beside = [&a, &b].map(|x| {
        body.face(x.face)
            .map_or_else(Vec::new, |f| beside(body, f, &x.line, &moved, zone))
    });
    let ([r0, r1], [s0, s1]) = (beside[0].as_slice(), beside[1].as_slice()) else {
        return Ok(None);
    };
    let radii = [r0.min(*s0), r1.max(*s1)];
    let sign = if groove == Groove::Material {
        1.0
    } else {
        -1.0
    };
    let wall = [sign * moved(a.face), sign * moved(b.face)];
    if radii[0] <= 0.0 || radii[0] >= radii[1] || wall[0] != wall[1] || wall[0] <= 0.0 {
        return Ok(None);
    }
    let Some(read) = ThreadGroove::new([(&a.line, a.grows), (&b.line, b.grows)]) else {
        return Ok(None);
    };
    let thread = Thread {
        groove: read,
        radii,
        wall: wall[0],
        slack: a.gap.max(b.gap) * grown_by(&a.line, radii[1]) + zone,
        stop,
    };
    // Less than a turn, its ends moved out too, has nothing over it to run into.
    let round = |x: &Flank| x.line.screw.turn().max() - x.line.screw.turn().min();
    let round = round(&a).max(round(&b));
    let ends = 2.0 * fmath::asin((thread.wall / radii[0]).min(1.0));
    if round + ends < TAU * (1.0 - 1.0e-9) {
        return Ok(Some(Turns::Apart));
    }
    (thread.turns([a.face, b.face])).map_err(|_| OffsetError::Stopped)
}

/// How much farther from the axis a net's rows may come to stand, moved out to the radius `far`:
/// a net's distance from its screw grows with its radius.
fn grown_by(line: &ScrewLine, far: f64) -> f64 {
    let (origin, axis) = (line.screw.origin(), line.screw.axis().as_vec());
    let least = line
        .points
        .iter()
        .map(|&p| {
            let v = p - origin;
            (v - axis * v.dot(axis)).length()
        })
        .fold(f64::INFINITY, f64::min);
    1.0 + far / least
}

/// A thread read for its bands.
struct Thread<'a> {
    groove: ThreadGroove,
    /// The radii of the moved bore and floor, the lesser first.
    radii: [f64; 2],
    wall: f64,
    /// How far a stored flank may stand from the sweep it is of, before the move and after.
    slack: f64,
    stop: &'a Stop,
}

impl Thread<'_> {
    /// The turns of the thread with the flanks `flanks`; `None` where its bands are not proved.
    fn turns(&self, flanks: [FaceId; 2]) -> Result<Option<Turns>, Stopped> {
        let (w, pitch) = (self.wall, self.groove.pitch());
        if self.groove.turns_apart([w, w], self.radii, self.stop)? == OverRadii::Everywhere {
            return Ok(Some(Turns::Apart));
        }
        let Some(bands) = self.planned(pitch)? else {
            return Ok(None);
        };
        // The plan is reckoned at the two ends of the radii; here it is proved between them too.
        for (i, &[a, b]) in bands.iter().enumerate() {
            let wide = [a + self.slack, b + self.slack];
            if self.groove.turns_apart(wide, self.radii, self.stop)? != OverRadii::Everywhere {
                return Ok(None);
            }
            if let Some(&[next, _]) = bands.get(i + 1) {
                let shared = [next - self.slack, b - self.slack];
                if self.groove.open(shared, self.radii, self.stop)? != OverRadii::Everywhere {
                    return Ok(None);
                }
            }
        }
        Ok(Some(Turns::Meet { flanks, bands }))
    }

    /// The moves of the bands, reckoned from the widths at the two ends of the radii (module
    /// docs, **How many**).
    fn planned(&self, pitch: f64) -> Result<Option<Vec<[f64; 2]>>, Stopped> {
        let w = self.wall;
        let at = |moves: [f64; 2], r: f64| {
            (self.groove.width(moves, Ivl::from(r), self.stop)).map(|x| x.map(Ivl::mid))
        };
        let [near, far] = self.radii;
        let (Some(a), Some(b)) = (at([w, w], near)?, at([w, w], far)?) else {
            return Ok(None);
        };
        let (widest, most, least) = if a >= b { (near, a, b) } else { (far, b, a) };
        let (room, over) = (pitch - (most - least), most - pitch);
        if room <= 0.0 {
            return Ok(None);
        }
        let steps = ((over + SHARE * room) / (room * (1.0 - 2.0 * SHARE)))
            .ceil()
            .max(1.0);
        let strip = (room * steps - over) / (2.0 * steps + 1.0);
        // The upper move of the first band, for its width to be the pitch less the strip; the
        // width runs almost evenly with the move, so a few secants give it.
        let want = pitch - strip;
        let (mut from, mut high) = ((w, most), 0.0);
        for _ in 0..4 {
            let Some(got) = at([w, high], widest)? else {
                return Ok(None);
            };
            let rate = (from.1 - got) / (from.0 - high);
            if !(rate.is_finite() && rate > 0.0) {
                break;
            }
            from = (high, got);
            if (want - got).abs() <= 1.0e-9 * pitch {
                break;
            }
            high += (want - got) / rate;
        }
        if !(high.is_finite() && high < w) {
            return Ok(None);
        }
        let step = (w - high) / steps;
        let mut bands = Vec::new();
        let mut done = 0.0;
        while done < steps {
            bands.push([w - step * done, high + step * done]);
            done += 1.0;
        }
        bands.push([high, w]);
        Ok(Some(bands))
    }
}

/// The moves `asks` of a tool with those of its thread's `flanks` as `band` says.
pub(crate) fn band_of(
    asks: &[(FaceId, Length)],
    flanks: [FaceId; 2],
    band: [f64; 2],
) -> Vec<(FaceId, Length)> {
    asks.iter()
        .map(|&(f, d)| {
            let of = flanks.iter().zip(band).find(|(g, _)| **g == f);
            (f, of.map_or(d, |(_, by)| Length::from_mm(by)))
        })
        .collect()
}
