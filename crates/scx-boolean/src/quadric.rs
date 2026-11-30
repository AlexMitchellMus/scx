// Written for solidcorex. Apache-2.0.
//! A quadric tool of [`split_faces`](crate::split_faces) as a sheet to meet: one face on the
//! cylinder, cone or sphere, cut down to reach past the body's box.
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
//! - **a sphere** is the whole surface: its seam meridian and two poles.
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
use scx_surface::{Cone, Cylinder, Sphere, Surface};

use crate::error::{BooleanDefect, BooleanError};

fn defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}

fn built() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// The sheet of `by` over `body`'s reach, `None` for a surface that is not a cylinder, a cone
/// or a sphere, or a body without a box.
pub(crate) fn sheet(
    body: &Brep,
    by: &Surface,
    doc: Document,
) -> Result<Option<Brep>, BooleanError> {
    let Some(bx) = body.bounding_box() else {
        return Ok(None);
    };
    let zone = doc.resolution().zone().mm();
    let c = bx.mid();
    // Every point of the box lies within `reach` of `c`; twice that clears it.
    let reach = 2.0 * bx.max_distance_to_point(c).max(zone);
    let mut w = Writer::new(doc)?;
    match by {
        Surface::Cylinder(s) => cylinder(&mut w, s, c, reach)?,
        Surface::Cone(s) => cone(&mut w, s, c, reach)?,
        Surface::Sphere(s) => sphere(&mut w, s)?,
        _ => return Ok(None),
    }
    w.finish().map(Some)
}

/// A sheet being written: one shell, the outside, on both sides of every face.
struct Writer {
    draft: Draft,
    doc: Document,
    outside: scx_brep::ShellId,
}

impl Writer {
    fn new(doc: Document) -> Result<Self, BooleanError> {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .map_err(defect)?;
        Ok(Self {
            draft,
            doc,
            outside,
        })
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
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                loops,
            ))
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
    )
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
    w.face(surface, uses)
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
