// Written for solidcorex. Apache-2.0.
//! A quadric tool of [`split_faces`](crate::split_faces) as a sheet to meet: one face on the
//! cylinder, cone, sphere or ring torus, cut down to reach past the body's box; and the same
//! tool of [`split`](crate::split) as the solid it bounds there ([`solid`]).
//!
//! The tool is the surface itself, so the sheet's one face lies on it, void on both sides
//! (a sheet), and stage 1 to 4 meet it with the body as they meet any sheet. What the sheet
//! covers is chosen so no cut of the body is lost to its edges:
//!
//! - **a cylinder** is the wall from twice the box's reach below the box's middle to twice
//!   above it along the axis, so both rims clear the box;
//! - **a cone** is the nappe the surface's domain holds ([`scx_surface::Cone::domain`]):
//!   from the apex out to a rim twice the box's reach past the box's middle (an apex's
//!   collapsed edge, the one seam ruling and the rim circle). The other nappe is not the
//!   surface the type names;
//! - **a sphere** is the whole surface: its seam meridian and two poles;
//! - **a ring torus** is the whole surface: its outer equator and the meridian through the
//!   frame's x axis, meeting at one vertex, as scx-make's torus. A horn torus's sheet is the
//!   `iso_tool` module's (its exact image, the pole an iso-line inside the face); its solid
//!   ([`horn_solid`]) is two faces, the halves above and below the equator plane, each from
//!   the outer equator to the pole, so a body face through the pole and the equator meets
//!   the solid along an edge and at a vertex, which divide it (PF1249).
//!
//! **The solid** ([`solid`]) is the same face with the solid it bounds behind it (the face
//! is written with its normal outward, away from the axis or the centre): a sphere's ball, a
//! torus's ring, and for a cylinder and a cone the face closed by a flat disc at each rim, so
//! the block is the material inside the surface out to past the box. The discs lie past the
//! box, so only the curved face meets the body, as [`section`](crate::section)'s block is cut
//! down from a half-space. The pin's `split_body` takes a sphere or a whole torus as this solid
//! (`by_closed_tool`: the body's intersection with it behind, their difference in front); here
//! every quadric tool is, so a closed and an open one go the one way.
//!
//! The sheet is written on the surface re-framed so its axis is the frame's z, whichever
//! sense the given surface has: the point set is the same, and only the sheet's own parameters
//! differ, which nothing reads. Poles and the seam are the writer scx-make's cylinder, cone and
//! sphere use, with the same loops (counter-clockwise in uv).

use core::f64::consts::PI;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use crate::error::{BooleanDefect, BooleanError};

fn defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}

fn built() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// The sheet of `by` over `body`'s reach, `None` for a surface that is not a cylinder, a cone,
/// a sphere or a ring torus, or a body without a box.
pub(crate) fn sheet(
    body: &Brep,
    by: &Surface,
    doc: Document,
) -> Result<Option<Brep>, BooleanError> {
    written(body, by, doc, false)
}

/// The solid `by` bounds over `body`'s reach (module docs), its curved face's normal outward;
/// `None` as for [`sheet`].
pub(crate) fn solid(
    body: &Brep,
    by: &Surface,
    doc: Document,
) -> Result<Option<Brep>, BooleanError> {
    written(body, by, doc, true)
}

/// The solid a horn torus bounds (module docs), its face's normal outward when `by` is
/// [`Sense::Forward`]; `None` for any other surface.
pub(crate) fn horn_solid(by: &Surface, doc: Document) -> Result<Option<Brep>, BooleanError> {
    let Surface::Torus(t) = by else {
        return Ok(None);
    };
    if t.pole().is_none() {
        return Ok(None);
    }
    let mut w = Writer::new(doc, true)?;
    horn(&mut w, t)?;
    w.finish().map(Some)
}

/// Whether `by` is a surface [`sheet`] and [`solid`] take.
pub(crate) fn takes(by: &Surface) -> bool {
    match by {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => true,
        Surface::Torus(t) => t.pole().is_none(),
        _ => false,
    }
}

/// Whether `by`'s normal points away from its axis or centre: the side [`solid`]'s face has in
/// front. `None` for a surface [`takes`] refuses.
pub(crate) fn outward(by: &Surface) -> Option<bool> {
    let sense = match by {
        Surface::Cylinder(s) => s.sense(),
        Surface::Cone(s) => s.sense(),
        Surface::Sphere(s) => s.sense(),
        Surface::Torus(s) if s.pole().is_none() => s.sense(),
        _ => return None,
    };
    Some(sense == Sense::Forward)
}

fn written(
    body: &Brep,
    by: &Surface,
    doc: Document,
    solid: bool,
) -> Result<Option<Brep>, BooleanError> {
    if !takes(by) {
        return Ok(None);
    }
    let Some(bx) = body.bounding_box() else {
        return Ok(None);
    };
    let zone = doc.resolution().zone().mm();
    let c = bx.mid();
    // Every point of the box lies within `reach` of `c`; twice that clears it.
    let reach = 2.0 * bx.max_distance_to_point(c).max(zone);
    let mut w = Writer::new(doc, solid)?;
    match by {
        Surface::Cylinder(s) => cylinder(&mut w, s, c, reach)?,
        Surface::Cone(s) => cone(&mut w, s, c, reach)?,
        Surface::Sphere(s) => sphere(&mut w, s)?,
        Surface::Torus(s) => torus(&mut w, s)?,
        _ => return Ok(None),
    }
    w.finish().map(Some)
}

/// A sheet or a solid being written: the outside in front of every face, and behind it the
/// outside too (a sheet) or the one solid region's shell.
struct Writer {
    draft: Draft,
    doc: Document,
    outside: scx_brep::ShellId,
    behind: scx_brep::ShellId,
}

impl Writer {
    fn new(doc: Document, solid: bool) -> Result<Self, BooleanError> {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .map_err(defect)?;
        let behind = if solid {
            let region = draft.add_region(true).map_err(defect)?;
            draft.add_shell(ShellRecord::new(region)).map_err(defect)?
        } else {
            outside
        };
        Ok(Self {
            draft,
            doc,
            outside,
            behind,
        })
    }

    fn solid(&self) -> bool {
        self.behind != self.outside
    }

    /// For a solid, the flat disc closing a rim: `rim`, the closed circle about `frame`'s z,
    /// used in `sense` by the curved face; the disc's normal is `outward` along that z (+1 or
    /// -1), away from the solid. Nothing for a sheet.
    fn disc(
        &mut self,
        frame: Frame,
        rim: EdgeId,
        sense: Sense,
        outward: f64,
    ) -> Result<(), BooleanError> {
        if !self.solid() {
            return Ok(());
        }
        let plane = Frame::new(
            frame.origin(),
            frame.z().as_vec() * outward,
            frame.x().as_vec(),
        )
        .ok_or_else(built)?;
        self.face(
            Surface::Plane(Plane::new(plane)),
            vec![(rim, sense.reversed())],
        )
    }

    fn vertex(&mut self, p: Point3) -> Result<VertexId, BooleanError> {
        self.draft.add_vertex(VertexRecord::new(p)).map_err(defect)
    }

    fn edge(
        &mut self,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
    ) -> Result<EdgeId, BooleanError> {
        self.draft
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .map_err(defect)
    }

    fn collapsed(&mut self, v: VertexId) -> Result<EdgeId, BooleanError> {
        self.draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .map_err(defect)
    }

    /// The closed edge round the circle of `radius` about `frame`'s z axis, from its one
    /// vertex on the frame's x axis.
    fn circle(&mut self, frame: Frame, radius: f64) -> Result<(EdgeId, VertexId), BooleanError> {
        let v = self.vertex(frame.origin() + *frame.x() * radius)?;
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).map_err(defect)?;
        let turn = Extent1d::new(0.0, core::f64::consts::TAU).ok_or_else(built)?;
        Ok((self.edge(Curve::Circle(circle), turn, [v, v])?, v))
    }

    /// The straight edge from `a` to `b` and the sense of a use that runs from `a` to `b`.
    fn line(&mut self, a: VertexId, b: VertexId) -> Result<(EdgeId, Sense), BooleanError> {
        let (lo, hi, sense) = if a < b {
            (a, b, Sense::Forward)
        } else {
            (b, a, Sense::Reversed)
        };
        let p = self.draft.vertex(lo).ok_or_else(built)?.point();
        let q = self.draft.vertex(hi).ok_or_else(built)?.point();
        let line = Line::new(p, q - p).map_err(defect)?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(built)?;
        Ok((self.edge(Curve::Line(line), unit, [lo, hi])?, sense))
    }

    fn face(&mut self, surface: Surface, uses: Vec<(EdgeId, Sense)>) -> Result<(), BooleanError> {
        let loops = self
            .draft
            .exact_loops(&surface, &[uses], &self.doc)
            .map_err(defect)?;
        self.draft
            .add_face(FaceRecord::new(surface, [self.outside, self.behind], loops))
            .map_err(defect)?;
        Ok(())
    }

    fn finish(self) -> Result<Brep, BooleanError> {
        self.draft
            .finish(&self.doc)
            .map(|(b, _)| b)
            .map_err(|_| built())
    }
}

/// The frame at `o` with z along `axis` and x along `x` (which is across `axis`).
fn frame(o: Point3, axis: Vec3, x: Vec3) -> Result<Frame, BooleanError> {
    Frame::new(o, axis, x).ok_or_else(built)
}

/// A frame of the surface's point set with the sense folded in: its z the surface's axis as
/// the points run along it, its x the surface's `u = 0` direction.
fn upright(f: &Frame, sense: Sense) -> Result<Frame, BooleanError> {
    frame(f.origin(), f.z().as_vec() * sense.sign(), f.x().as_vec())
}

fn cylinder(w: &mut Writer, s: &Cylinder, c: Point3, reach: f64) -> Result<(), BooleanError> {
    let f = upright(s.frame(), s.sense())?;
    let r = s.radius().mm();
    let a = f.z().as_vec();
    let mid = (c - f.origin()).dot(a);
    let (lo, hi) = (mid - reach, mid + reach);
    let low = frame(f.origin() + a * lo, a, f.x().as_vec())?;
    let high = frame(f.origin() + a * hi, a, f.x().as_vec())?;
    let surface =
        Surface::Cylinder(Cylinder::new(low, s.radius(), Sense::Forward).map_err(defect)?);
    let (bottom, b) = w.circle(low, r)?;
    let (top, t) = w.circle(high, r)?;
    let (seam, up) = w.line(b, t)?;
    // Along the bottom rim, up the seam, back along the top rim, down the seam: counter-
    // clockwise in uv over one period.
    w.face(
        surface,
        vec![
            (bottom, Sense::Forward),
            (seam, up),
            (top, Sense::Reversed),
            (seam, up.reversed()),
        ],
    )?;
    w.disc(low, bottom, Sense::Forward, -1.0)?;
    w.disc(high, top, Sense::Reversed, 1.0)
}

fn cone(w: &mut Writer, s: &Cone, c: Point3, reach: f64) -> Result<(), BooleanError> {
    let f = upright(s.frame(), s.sense())?;
    let a = f.z().as_vec();
    let slope = fmath::tan(s.half_angle());
    let r = s.radius().mm();
    // The apex's height, and the way the nappe of the surface's domain runs from it.
    let apex_v = -r / slope;
    let apex = f.origin() + a * apex_v;
    let away = slope.signum();
    // The rim's distance from the apex along the nappe: past the box on the far side of
    // its middle, and at least `reach` so a box behind the apex still meets a sheet.
    let along = away * (c - apex).dot(a);
    let span = (along + reach).max(reach);
    let rim_at = apex + a * (away * span);
    let rim = frame(rim_at, a, f.x().as_vec())?;
    let surface =
        Surface::Cone(Cone::new(f, s.radius(), s.half_angle(), Sense::Forward).map_err(defect)?);
    let (ring, v) = w.circle(rim, slope.abs() * span)?;
    let tip = w.vertex(apex)?;
    let pole = w.collapsed(tip)?;
    let ring_sense = if away < 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let uses = if away < 0.0 {
        // The apex above the rim: along the rim, up the seam, round the apex backwards in
        // u, down the seam.
        let (seam, up) = w.line(v, tip)?;
        vec![
            (ring, Sense::Forward),
            (seam, up),
            (pole, Sense::Forward),
            (seam, up.reversed()),
        ]
    } else {
        // The apex below the rim: back along the rim, down the seam, round the apex
        // forwards in u, up the seam.
        let (seam, up) = w.line(tip, v)?;
        vec![
            (ring, Sense::Reversed),
            (seam, up.reversed()),
            (pole, Sense::Forward),
            (seam, up),
        ]
    };
    w.face(surface, uses)?;
    // The disc faces away from the apex.
    w.disc(rim, ring, ring_sense, away)
}

fn sphere(w: &mut Writer, s: &Sphere) -> Result<(), BooleanError> {
    let f = upright(s.frame(), s.sense())?;
    let r = s.radius().mm();
    let (o, z) = (f.origin(), f.z().as_vec());
    let surface = Surface::Sphere(Sphere::new(f, s.radius(), Sense::Forward).map_err(defect)?);
    let south = w.vertex(o - z * r)?;
    let north = w.vertex(o + z * r)?;
    // The half circle from the south pole (t = 0) through the frame's x axis (t = pi/2) to
    // the north (t = pi): its x is -z and its y the frame's x, so its z is -y.
    let plane = frame(o, -f.y().as_vec(), -z)?;
    let half = Extent1d::new(0.0, PI).ok_or_else(built)?;
    let circle = Circle::new(plane, s.radius(), Sense::Forward).map_err(defect)?;
    let meridian = w.edge(Curve::Circle(circle), half, [south, north])?;
    let (sp, np) = (w.collapsed(south)?, w.collapsed(north)?);
    // Down the seam, forwards round the south pole, up the seam a period on, backwards
    // round the north pole: counter-clockwise in uv over one period.
    w.face(
        surface,
        vec![
            (meridian, Sense::Reversed),
            (sp, Sense::Forward),
            (meridian, Sense::Forward),
            (np, Sense::Forward),
        ],
    )
}

/// A horn torus as two faces: `v` over `[0, 1/2]` (the outer equator up to the pole) and
/// over `[1/2, 1]` (the pole down to the equator), each with its own collapsed edge at the
/// pole, as the sphere's poles are; the outer equator and the two halves of the meridian
/// through the frame's x axis are shared.
fn horn(w: &mut Writer, s: &Torus) -> Result<(), BooleanError> {
    let f = upright(s.frame(), s.sense())?;
    let r = s.major().mm();
    let surface = Surface::Torus(Torus::horn(f, s.major(), Sense::Forward).map_err(defect)?);
    let (equator, e) = w.circle(f, 2.0 * r)?;
    let pole = w.vertex(f.origin())?;
    // The meridian about the tube's centre on the x axis, from the equator (t = 0) up over
    // the top to the pole (t = pi) and down under it back (scx-make's torus meridian).
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    let plane = frame(f.origin() + x * r, -y, x)?;
    let circle = Circle::new(plane, s.major(), Sense::Forward).map_err(defect)?;
    let up = Extent1d::new(0.0, PI).ok_or_else(built)?;
    let down = Extent1d::new(PI, core::f64::consts::TAU).ok_or_else(built)?;
    let over = w.edge(Curve::Circle(circle), up, [e, pole])?;
    let under = w.edge(Curve::Circle(circle), down, [pole, e])?;
    let (top, bottom) = (w.collapsed(pole)?, w.collapsed(pole)?);
    // Each counter-clockwise in uv: along its low side, up the meridian a period on in u,
    // back along its high side, down the meridian.
    w.face(
        surface.clone(),
        vec![
            (equator, Sense::Forward),
            (over, Sense::Forward),
            (top, Sense::Forward),
            (over, Sense::Reversed),
        ],
    )?;
    w.face(
        surface,
        vec![
            (bottom, Sense::Forward),
            (under, Sense::Forward),
            (equator, Sense::Reversed),
            (under, Sense::Reversed),
        ],
    )
}

fn torus(w: &mut Writer, s: &Torus) -> Result<(), BooleanError> {
    let f = upright(s.frame(), s.sense())?;
    let (big, small) = (s.major().mm(), s.minor().mm());
    let surface =
        Surface::Torus(Torus::new(f, s.major(), s.minor(), Sense::Forward).map_err(defect)?);
    // The outer equator (v = 0), from the vertex on the frame's x axis counter-clockwise about
    // z; the meridian (u = 0) about the tube's centre on the x axis, from the vertex upward:
    // its x is the frame's and its z is -y, so its y is the frame's z (scx-make's torus).
    let (equator, v) = w.circle(f, big + small)?;
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    let plane = frame(f.origin() + x * big, -y, x)?;
    let turn = Extent1d::new(0.0, core::f64::consts::TAU).ok_or_else(built)?;
    let circle = Circle::new(plane, s.minor(), Sense::Forward).map_err(defect)?;
    let meridian = w.edge(Curve::Circle(circle), turn, [v, v])?;
    // Along the equator, up the meridian a period on in u, back along the equator a period
    // on in v, down the meridian: counter-clockwise over one period each way.
    w.face(
        surface,
        vec![
            (equator, Sense::Forward),
            (meridian, Sense::Forward),
            (equator, Sense::Reversed),
            (meridian, Sense::Reversed),
        ],
    )
}
