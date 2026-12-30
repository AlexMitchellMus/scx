// Written for solidcorex. Apache-2.0.
//! No-splice areas (CAx-IF Composite Materials 4.4, section 4.3, figure 34).

use std::collections::BTreeMap;

use scx_p21::part42::geom::Placement;
use scx_p21::part42::write as p42;

use super::{
    Basis, Composite, CompositeCause, Held, Outline, PlyKind, Record, WriteError, Writing,
    has_form, joinable, r, refs, s, writable,
};

/// A caller-assigned identity of one shape of one ply. Keep it with the shape across edits.
/// Do not reuse the key of a deleted shape. It is not a sequence number or a STEP entity id.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct PlyShapeId(pub u64);

/// An edition 4 no-splice area. Missing links may be supplied as `None` to have planning
/// and writing report them individually. Other areas and the laminate can still be written.
#[derive(Clone, Debug)]
pub struct NoSpliceArea<'a> {
    /// The area's product definition id.
    pub id: &'a str,
    /// The key of the exact [`PlyShape`](super::PlyShape) to which the area applies.
    pub target: Option<PlyShapeId>,
    /// The local boundary in mm. Its input entity number is not used.
    pub outline: Option<Outline>,
    /// The area's own spatial frame in the part, before any assembly placement.
    pub frame: Option<Placement>,
}

impl Held {
    /// Check once table omissions have propagated, before choosing the edition. Count
    /// duplicate keys even on omitted plies: dropping one must never disambiguate another.
    pub(crate) fn check_areas(&mut self, c: &Composite<'_>) {
        if c.no_splice_areas.is_empty() {
            return;
        }
        let parts = c.owners(|i| self.holds(i));
        let mut targets = BTreeMap::new();
        for (i, p) in c.plies.iter().enumerate() {
            let part = parts
                .get(&i)
                .copied()
                .flatten()
                .filter(|_| p.kind == PlyKind::Ply);
            for key in p.shapes.iter().filter_map(|shape| shape.key) {
                targets.entry(key).and_modify(|v| *v = None).or_insert(part);
            }
        }
        for (area, a) in c.no_splice_areas.iter().enumerate() {
            let part = a.target.and_then(|k| targets.get(&k).copied().flatten());
            let mut keep = part;
            let mut omit = |cause| {
                self.left.push((part, Record::NoSpliceArea(area), cause));
                keep = None;
            };
            if part.is_none() {
                omit(CompositeCause::NoSplicePly { area });
            }
            if !a
                .outline
                .as_ref()
                .is_some_and(|o| joinable(o) && has_form(o))
            {
                omit(CompositeCause::NoSpliceOutline { area });
            }
            if !a.frame.is_some_and(|p| writable(&Basis::Placement(p))) {
                omit(CompositeCause::NoSpliceFrame { area });
            }
            self.areas.push(keep);
        }
    }
}

impl Writing<'_, '_> {
    /// Use the same representation as the ply, even if another ply looks identical.
    /// The location belongs to an aspect of the area's shape, not the ply's.
    pub(super) fn no_splice_areas(
        &mut self,
        owner: &BTreeMap<usize, Option<usize>>,
    ) -> Result<(), WriteError> {
        for (area, a) in self.c.no_splice_areas.iter().enumerate() {
            let &(ply, target) = a
                .target
                .and_then(|k| self.targets.get(&k))
                .ok_or(CompositeCause::NoSplicePly { area })?;
            let formation = owner
                .get(&ply)
                .copied()
                .flatten()
                .and_then(|p| self.at.formations.get(p))
                .ok_or(CompositeCause::NoSplicePly { area })?;
            let outline = a
                .outline
                .as_ref()
                .ok_or(CompositeCause::NoSpliceOutline { area })?;
            let frame = a
                .frame
                .as_ref()
                .ok_or(CompositeCause::NoSpliceFrame { area })?;
            let d = self.definition("NO_SPLICE_AREA", a.id, "", *formation)?;
            let shape = self.simple("PRODUCT_DEFINITION_SHAPE", vec![s(""), s(""), r(d)])?;
            self.simple("SHAPE_DEFINITION_REPRESENTATION", vec![r(shape), r(target)])?;
            let items = [p42::placement(self.w, frame)?, self.outline(outline)?];
            let location = self.simple(
                "SHAPE_REPRESENTATION",
                vec![s(""), refs(&items), r(self.at.ctx)],
            )?;
            self.aspect(shape, "", location)?;
        }
        Ok(())
    }
}
