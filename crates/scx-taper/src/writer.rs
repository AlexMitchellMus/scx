// Written for solidcorex. Apache-2.0.
//! The draft a taper is written into: one solid, straight edges shared by their ends, and
//! faces whose loops get their exact pcurves from `Draft::exact_loops` (as `scx-make`'s own
//! writer, which is that crate's).

use std::collections::BTreeMap;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_make::Defect;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::error::TaperError;

pub(crate) struct Writer<'d> {
    draft: Draft,
    doc: &'d Document,
    sides: [ShellId; 2],
    lines: BTreeMap<(VertexId, VertexId), EdgeId>,
}

impl<'d> Writer<'d> {
    pub(crate) fn new(doc: &'d Document) -> Result<Self, TaperError> {
        let mut draft = Draft::new();
        let outside = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        let region = draft.add_region(true)?;
        let solid = draft.add_shell(ShellRecord::new(region))?;
        Ok(Self {
            draft,
            doc,
            sides: [outside, solid],
            lines: BTreeMap::new(),
        })
    }

    pub(crate) fn vertex(&mut self, p: Point3) -> Result<VertexId, TaperError> {
        Ok(self.draft.add_vertex(VertexRecord::new(p))?)
    }

    pub(crate) fn point(&self, v: VertexId) -> Result<Point3, TaperError> {
        self.draft
            .vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(|| Defect::Absent(scx_brep::Absent { entity: v.into() }).into())
    }

    /// An edge along `curve` over `interval` from `ends[0]` to `ends[1]`, not shared.
    pub(crate) fn edge(
        &mut self,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
    ) -> Result<EdgeId, TaperError> {
        Ok(self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?)
    }

    /// The collapsed edge at `v`, a cone's apex, used once by the face round it.
    pub(crate) fn collapsed(&mut self, v: VertexId) -> Result<EdgeId, TaperError> {
        Ok(self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?)
    }

    /// The straight edge between `a` and `b`, made the first time, with the sense of a use
    /// from `a` to `b`.
    pub(crate) fn line(&mut self, a: VertexId, b: VertexId) -> Result<(EdgeId, Sense), TaperError> {
        let (lo, hi, sense) = if a < b {
            (a, b, Sense::Forward)
        } else {
            (b, a, Sense::Reversed)
        };
        if let Some(&e) = self.lines.get(&(lo, hi)) {
            return Ok((e, sense));
        }
        let (p, q) = (self.point(lo)?, self.point(hi)?);
        let line = Line::new(p, q - p)?;
        let unit = Extent1d::new(0.0, 1.0).ok_or(Defect::Interval)?;
        let e = self.edge(Curve::Line(line), unit, [lo, hi])?;
        self.lines.insert((lo, hi), e);
        Ok((e, sense))
    }

    /// The face on `surface`, the outside in front and the solid behind.
    pub(crate) fn face(
        &mut self,
        surface: Surface,
        loops: &[Vec<(EdgeId, Sense)>],
    ) -> Result<FaceId, TaperError> {
        let records = self.draft.exact_loops(&surface, loops, self.doc)?;
        self.face_records(surface, records)
    }

    /// The face on `surface` with loops whose pcurves the caller gives (a drafted wall's,
    /// which `exact_loops` has no closed form on), the outside in front.
    pub(crate) fn face_records(
        &mut self,
        surface: Surface,
        loops: Vec<LoopRecord>,
    ) -> Result<FaceId, TaperError> {
        Ok(self
            .draft
            .add_face(FaceRecord::new(surface, self.sides, loops))?)
    }

    pub(crate) fn finish(self) -> Result<Brep, TaperError> {
        match self.draft.finish(self.doc) {
            Ok((body, _)) => Ok(body),
            Err(un) => Err(Defect::Finish(un.cause).into()),
        }
    }
}
