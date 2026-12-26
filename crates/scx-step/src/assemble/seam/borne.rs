// Written for solidcorex. Apache-2.0.
//! Whether a flat, a cylinder or a cone is borne out by those beside it (row PF8940).
//!
//! A face whose loops agree with its sense tells the rim of a ball beside it
//! ([`Assembler::rim_contradicted`]). With its sense and its loops both turned over it still
//! agrees with itself, and then runs every edge it shares the wrong way: the rim of the ball and
//! the edges of the other faces beside it. So of two faces that contradict each other the one is
//! taken as wrong that leaves the fewer mistakes in the file ([`Neighbours::wrong_itself`]),
//! counted over the planes, cylinders and cones beside the face asked. With none beside it, or as
//! many for it as against it, it is taken at its word. So is it where the ball would be hollowed
//! out by a body that sticks out of it ([`Assembler::sticks_out`]).
//!
//! The same contradiction also fits the other body with its whole shell inside out. The volume's
//! sign tells the two apart: where two faces or more contradict the one asked and it comes out
//! against the choice made here, and no more of those
//! faces bear the face out than do not, the file is refused by name ([`Neighbours::unsettled`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::beside::{Neighbours, Seen};
use super::{Work, poles};
use crate::assemble::{Assembler, Result, reversed};

/// How many planes, cylinders and cones beside a face, right in themselves, run the edges they
/// share with it against it, and how many the same way.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Standing {
    borne: usize,
    denied: usize,
    /// How many faces beside it of any kind run an edge the same way as it.
    contradicted: usize,
}

/// A face that a decision about a rim rests on alone.
#[derive(Debug, Clone, Copy)]
pub(super) struct Contested {
    /// The face with the rim.
    rim: usize,
    /// Whether the decision has the face itself turned over.
    turned: bool,
}

/// What is known of the faces that tell others, kept over the seam pass.
#[derive(Default)]
pub(super) struct Trust {
    /// Of each plane, cylinder or cone, right in itself, that some face contradicts.
    standing: BTreeMap<usize, Standing>,
    contested: BTreeMap<usize, Contested>,
}

impl Neighbours {
    /// Whether face `gi`, right in itself, is the one turned over where a face without a say of
    /// its own `agrees` with it along their edge, or does not. If `gi` is wrong, so is every face
    /// that agrees with it; if it is right, so is every one that does not.
    pub(super) fn wrong_itself(&self, gi: usize, agrees: bool) -> bool {
        self.trust
            .standing
            .get(&gi)
            .is_some_and(|s| 1 + s.borne + usize::from(agrees) < s.denied + usize::from(!agrees))
    }

    /// The first contested face that did not come out as decided, `came_out` telling whether a face
    /// is turned over in the body (`None`: its shell has no sign), after the face with the rim it
    /// was asked about.
    pub(in crate::assemble) fn unsettled(
        &self,
        mut came_out: impl FnMut(usize) -> Option<bool>,
    ) -> Option<(usize, usize)> {
        self.trust
            .contested
            .iter()
            .find(|&(&gi, c)| came_out(gi).is_some_and(|turned| turned != c.turned))
            .map(|(&gi, c)| (c.rim, gi))
    }
}

impl Assembler<'_> {
    /// The [`Standing`] of every plane, cylinder and cone that is right in itself and runs an edge
    /// the same way as a face beside it.
    pub(super) fn standings(&self, work: &mut Work<'_>) -> Result<Trust> {
        let mut out = Trust::default();
        for fi in self.neighbours.contradicted() {
            let Some(f) = self.neighbours.face(fi).filter(|f| self.may_turn(f)) else {
                continue;
            };
            let edges: BTreeSet<EdgeId> = f.loops.iter().flatten().map(|&(e, _)| e).collect();
            if self.runs_right(fi, &edges, work)? != Some(true) {
                continue;
            }
            let mut beside: BTreeMap<usize, [bool; 2]> = BTreeMap::new();
            for &(e, way) in f.loops.iter().flatten() {
                if let Some((gi, theirs)) = self.neighbours.across(fi, e) {
                    let [against, same] = beside.entry(gi).or_default();
                    *against |= theirs != way;
                    *same |= theirs == way;
                }
            }
            let mut standing = Standing::default();
            for (gi, ways) in beside {
                let tells = self
                    .neighbours
                    .face(gi)
                    .is_some_and(|g| g.shell == f.shell && self.may_turn(g));
                standing.contradicted += usize::from(ways[1]);
                if !tells || self.runs_right(gi, &edges, work)? != Some(true) {
                    continue;
                }
                match ways {
                    [true, false] => standing.borne += 1,
                    [false, true] => standing.denied += 1,
                    _ => {}
                }
            }
            out.standing.insert(fi, standing);
        }
        Ok(out)
    }

    /// Whether face `gi` beside the rim of face `fi` is turned over as a whole
    /// ([`Neighbours::wrong_itself`]), and the body that leaves can be one.
    pub(super) fn turned_whole(&self, fi: usize, gi: usize, agrees: bool) -> bool {
        self.neighbours.wrong_itself(gi, agrees) && !self.sticks_out(fi, gi)
    }

    /// Whether a wall `gi`, a cylinder or a cone, runs from the rim of a sphere's face `fi` into
    /// the ball, and the faces beyond come out of it again where that face lies as the file has it.
    /// The face is then not all of the ball but the hole: a rod with a domed end would cross it.
    ///
    /// They come out there where a corner of theirs, or a cone's tip, lies outside the ball, on the
    /// face's side of the rim as seen from the ball's centre.
    fn sticks_out(&self, fi: usize, gi: usize) -> bool {
        self.comes_out(fi, gi).unwrap_or(false)
    }

    fn comes_out(&self, fi: usize, gi: usize) -> Option<bool> {
        let (f, g) = (self.neighbours.face(fi)?, self.neighbours.face(gi)?);
        let (Surface::Sphere(ball), [rim]) = (&f.surface, f.loops.as_slice()) else {
            return None;
        };
        let (centre, reach) = (ball.frame().origin(), self.allowance());
        let corners = |k: &Seen| -> Vec<Point3> {
            let edges = k.loops.iter().flatten();
            let ends = edges.filter_map(|&u| self.point_of(self.start_of(u)?));
            // A cone bounded by one rim runs on to its tip.
            let tip = (k.loops.len() == 1 && matches!(k.surface, Surface::Cone(_)))
                .then(|| poles(&k.surface))
                .into_iter()
                .flatten()
                .map(|p| p.point);
            ends.chain(tip).collect()
        };
        let at = self.point_of(self.start_of(*rim.first()?)?)?;
        // The wall's straight line at the rim, towards the rest of the wall.
        let line = match &g.surface {
            Surface::Cylinder(c) => c.frame().z().as_vec(),
            Surface::Cone(_) => poles(&g.surface).first()?.point - at,
            _ => return None,
        };
        let own = corners(g);
        let along: f64 = own.iter().map(|&p| (p - at).dot(line)).sum();
        if along * (at - centre).dot(line) >= 0.0 {
            return Some(false);
        }
        // About the ball's normal away from its centre, which the face's loops may run against.
        let out = (ball.sense() == Sense::Forward) == f.natural;
        let rim = if out { rim.clone() } else { reversed(rim) };
        let shell = self.neighbours.of_shell(f.shell);
        Some(shell.flat_map(corners).any(|p| {
            let to = p - centre;
            to.length() > ball.radius().mm() + reach
                && self
                    .ends_held(&rim, centre, to)
                    .is_some_and(|[there, _]| there)
        }))
    }

    /// Notes which of the faces that contradict the rim of face `fi` the decision about it rests
    /// on alone: those that no more of the others bear out than do not.
    pub(super) fn contest(&mut self, fi: usize) {
        let Some(f) = self.neighbours.face(fi) else {
            return;
        };
        let mut found = Vec::new();
        for (gi, against) in f.loops.iter().flat_map(|l| self.neighbours.beside(fi, l)) {
            if let Some(s) = self.neighbours.trust.standing.get(&gi)
                && !against
                && s.borne <= s.denied
                && s.contradicted > 1
            {
                let turned = self.turned_whole(fi, gi, false);
                found.push((gi, Contested { rim: fi, turned }));
            }
        }
        self.neighbours.trust.contested.extend(found);
    }
}
