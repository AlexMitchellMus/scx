// Written for solidcorex. Apache-2.0.
//! The locally refined curves and surfaces that a face or an edge is made of, given to the reader as
//! the ordinary splines they are.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::units::Accuracy;
use scx_p21::part42::geom::{Curve, Surface};
use scx_p21::part42::read::{MAX_GEOM_DEPTH, made_from};

use super::{CURVE, Entity, Exchange, Fault, Halt, Instance, Reader, Recognize, SURFACE};
use super::{curve, surface};
use crate::geom::bounded::Refined;
use crate::{BuildError, Note};

/// What a locally refined curve or surface is used by.
#[derive(Clone, Copy, Debug)]
pub(crate) enum User {
    /// A face, by its surface.
    Face(u64),
    /// An edge or a free curve.
    Curve(u64),
}

/// What became of one: the size of its grid and how far its rounding moves it, or why there is none.
type Known = Result<([usize; 2], f64), Refused>;

#[derive(Clone, Debug)]
struct Refused {
    name: &'static str,
    /// The file's kind of refinement.
    form: String,
    cause: Fault,
}

/// What reading a surface or a curve has lost of the refinement below it.
#[derive(Debug, Default)]
pub(crate) struct Given {
    pub(crate) note: Option<Note>,
    /// How far (mm) the rounding of the locally refined one moves it. An offset is one of the spline as
    /// it was read.
    pub(crate) moved: f64,
}

/// Those a reader was given. Each is made once.
#[derive(Debug, Default)]
pub(crate) struct Locals(BTreeMap<u64, Known>);

impl Locals {
    /// Gives `reader` the locally refined curve or surface that the curve or surface `id` is, or is made
    /// from. An unsupported one must never fall through to a simpler record in the same instance.
    pub(crate) fn give(
        &mut self,
        ex: &Exchange,
        reader: &mut Reader<'_>,
        id: u64,
        user: User,
        rec: &mut Recognize<'_>,
    ) -> Result<Given, BuildError> {
        let Some((local, e, of)) = below(ex, id) else {
            return Ok(Given::default());
        };
        let known = if let Some(known) = self.0.get(&local) {
            known.clone()
        } else {
            let known = made(ex, reader, (local, e, of), rec)?;
            self.0.insert(local, known.clone());
            known
        };
        let (grid, moved) = known.map_err(|why| why.of(user, local, of))?;
        if moved > rec.accuracy.length().mm() {
            return Err(Refused::new(of, e, Fault::Rounding).of(user, local, of));
        }
        let note = match (user, of.local == SURFACE.local) {
            (User::Face(face), true) => Note::LocalRefinementLost {
                face,
                surface: local,
                grid,
                moved,
            },
            (User::Face(user) | User::Curve(user), _) => Note::CurveRefinementLost {
                user,
                curve: local,
                points: grid[0],
                moved,
            },
        };
        Ok(Given {
            note: Some(note),
            moved,
        })
    }

    /// [`Self::give`] for one that looks at the curve or surface `id` before the face or edge on it is
    /// made. That one says what is lost, or why there is none, so nothing of it is said here.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
    pub(crate) fn offer(
        &mut self,
        ex: &Exchange,
        reader: &mut Reader<'_>,
        id: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BuildError> {
        let mut rec = Recognize {
            accuracy: Accuracy::ZERO,
            hull: None,
            budget,
            stop,
        };
        match self.give(ex, reader, id, User::Curve(id), &mut rec) {
            Err(why @ (BuildError::Exhausted(_) | BuildError::Cancelled)) => Err(why),
            _ => Ok(()),
        }
    }

    /// The surface of the face `face`.
    pub(crate) fn on_face(
        &mut self,
        ex: &Exchange,
        reader: &mut Reader<'_>,
        face: u64,
        surface: u64,
        rec: &mut Recognize<'_>,
    ) -> Result<(Arc<Surface>, Given), BuildError> {
        let given = self.give(ex, reader, surface, User::Face(face), rec)?;
        let read = reader.surface(surface).map_err(|e| e.within(face))?;
        Ok((read, given))
    }

    /// The curve of the edge `edge`.
    pub(crate) fn on_edge(
        &mut self,
        ex: &Exchange,
        reader: &mut Reader<'_>,
        edge: u64,
        curve: u64,
        rec: &mut Recognize<'_>,
    ) -> Result<(Arc<Curve>, Given), BuildError> {
        let given = self.give(ex, reader, curve, User::Curve(edge), rec)?;
        let read = reader.curve(curve).map_err(|e| e.within(edge))?;
        Ok((read, given))
    }
}

/// Gives `reader` the entity `id`, and says what became of it. An error where the work ends.
fn made(
    ex: &Exchange,
    reader: &mut Reader<'_>,
    (id, e, of): (u64, &Instance, &'static Entity),
    rec: &mut Recognize<'_>,
) -> Result<Known, BuildError> {
    let done = if of.local == SURFACE.local {
        surface(ex, reader, e, rec).map(|s| {
            reader.give_surface(id, Surface::BSpline(Box::new(s.spline)));
            (s.grid, s.moved)
        })
    } else {
        curve(ex, reader, e, rec).map(|c| {
            reader.give_curve(id, Curve::BSpline(Box::new(c.spline)));
            (c.grid, c.moved)
        })
    };
    match done {
        Ok(known) => Ok(Ok(known)),
        Err(Halt::Fault(cause)) => Ok(Err(Refused::new(of, e, cause))),
        Err(Halt::Exhausted(why)) => Err(BuildError::Exhausted(why)),
        Err(Halt::Cancelled) => Err(BuildError::Cancelled),
    }
}

impl Given {
    /// The locally refined curve, where it is one.
    pub(crate) fn curve(&self) -> Option<Refined> {
        match self.note {
            Some(Note::CurveRefinementLost {
                curve,
                points,
                moved,
                ..
            }) => Some(Refined {
                curve,
                points,
                moved,
            }),
            _ => None,
        }
    }
}

impl Refused {
    fn new(of: &Entity, e: &Instance, cause: Fault) -> Self {
        Self {
            name: of.name(e),
            form: of.kind(e).chars().take(80).collect(),
            cause,
        }
    }

    fn of(self, user: User, id: u64, of: &Entity) -> BuildError {
        let Self { name, form, cause } = self;
        match (user, of.local == SURFACE.local) {
            (User::Face(face), true) => BuildError::LocalSpline {
                face,
                surface: id,
                entity_name: name,
                form,
                cause,
            },
            (User::Face(user) | User::Curve(user), _) => BuildError::LocalCurve {
                user,
                curve: id,
                entity_name: name,
                form,
                cause,
            },
        }
    }
}

/// The locally refined surface that the surface `id` is, or is made from.
pub(crate) fn surface_below(ex: &Exchange, id: u64) -> Option<u64> {
    let (local, _, of) = below(ex, id)?;
    (of.local == SURFACE.local).then_some(local)
}

/// The locally refined curve or surface that `id` is: itself, or the one it is trimmed from, offset
/// from, a copy or a sweep of, as deep as the reader goes. Each of these is of one.
fn below(ex: &Exchange, mut id: u64) -> Option<(u64, &Instance, &'static Entity)> {
    for _ in 0..=MAX_GEOM_DEPTH {
        let e = ex.get(id)?;
        if let Some(of) = [&SURFACE, &CURVE].into_iter().find(|of| of.is(e)) {
            return Some((id, e, of));
        }
        id = made_from(e)?;
    }
    None
}
