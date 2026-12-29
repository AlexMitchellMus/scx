// Written for solidcorex. Apache-2.0.
//! No-splice areas (CAx-IF Composite Materials 4.4, section 4.3, figure 34).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::geom::Placement;

use super::super::Outline;
use super::super::shape::is_curve;
use super::{PlyKind, Reading, UnreadKind, representation};
use crate::skeleton;
use crate::unused::PLY_RULES;

/// A `NO_SPLICE_AREA`. Its product definition shape names a target representation.
/// We can identify the ply when that very representation is given to one ply alone.
/// A table, similar material or a relationship to a specification is no substitute.
///
/// The location is an aspect of the area's own shape. The outline and frame below
/// are its own items, in the units of their representation converted to mm. No
/// assembly placement is applied. None of the ply's own geometry fills a gap here.
#[derive(Clone, Debug, PartialEq)]
pub struct NoSpliceArea {
    /// The area instruction (entity id).
    pub entity: u64,
    /// Its distinct target representations (entity ids), including broken links.
    pub targets: Vec<u64>,
    /// The definitions (entity ids) giving the same shape, even if a definition is missing.
    pub definitions: Vec<u64>,
    /// Index into [`Composites::plies`](crate::composite::Composites::plies), if unambiguous.
    pub ply: Option<usize>,
    /// The distinct aspect and representation pairs locating it, empty where none is given.
    pub locations: Vec<AreaLocation>,
    /// The single curve, if it reads. This does not certify a closed or planar boundary.
    pub outline: Option<Arc<Outline>>,
    /// The single `AXIS2_PLACEMENT_3D` (entity id and placement), if it reads.
    pub frame: Option<(u64, Placement)>,
}

/// One shape aspect and its representation locating a no-splice area.
#[derive(Clone, Debug, PartialEq)]
pub struct AreaLocation {
    /// The shape aspect (entity id).
    pub aspect: u64,
    /// Its representation (entity id).
    pub representation: u64,
    /// The item references as written, even to missing entities. A representation has a
    /// set of items: position alone cannot tell a missing frame from a missing curve.
    pub items: Vec<u64>,
}

fn shape(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        r.name.ends_with("SHAPE_REPRESENTATION") || r.name == "COMPOSITE_SHEET_REPRESENTATION"
    })
}

/// Whether `e` is an instruction for a region of a ply, of any kind.
fn instruction(e: &Instance) -> bool {
    PLY_RULES.iter().any(|n| e.has(n))
}

impl Reading<'_> {
    pub(super) fn no_splice_areas(&mut self) {
        let graph = self.graph;
        // The import gives no areas, so its own walk leaves their records to be named as unread.
        if graph.no_splice.is_empty() || self.geometry.dry {
            return;
        }

        // Index even dangling definitions. Filtering these out before checking uniqueness
        // could move an instruction to another ply that happens to share its shape. Another
        // instruction for the same ply gives that shape too, and is no ply.
        let mut owners = BTreeMap::<u64, BTreeSet<u64>>::new();
        for &d in graph.shapes.keys() {
            if !self.ex.get(d).is_some_and(instruction) {
                for (_, property) in graph.shapes_of(d).filter(|(_, p)| p.shape_definition) {
                    owners.entry(property.representation).or_default().insert(d);
                }
            }
        }
        for &entity in &graph.no_splice {
            let mut area = NoSpliceArea {
                entity,
                targets: Vec::new(),
                definitions: Vec::new(),
                ply: None,
                locations: Vec::new(),
                outline: None,
                frame: None,
            };
            let mut shapes = BTreeSet::new();
            let mut links = BTreeSet::new();
            for (shape, aspect, property) in graph
                .shape_links(entity)
                .filter(|(_, _, p)| p.shape_definition)
            {
                shapes.insert(shape);
                let rep = property.representation;
                // Count every contributing shape, but read and charge each link's items once.
                if !links.insert((aspect, rep)) {
                    continue;
                }
                let instance = match skeleton::get(self.ex, rep) {
                    Ok(e) => Some(e),
                    Err(why) => {
                        self.unread.say(rep, UnreadKind::of(why));
                        None
                    }
                };
                let Some(aspect) = aspect else {
                    area.targets.push(rep);
                    continue;
                };
                let mut location = AreaLocation {
                    aspect,
                    representation: rep,
                    items: Vec::new(),
                };
                if let Some(list) = instance
                    .and_then(representation)
                    .and_then(|p| p.get(1))
                    .and_then(Param::as_list)
                {
                    // A partial list could make the first of several frames look unique.
                    if self.items.take(list.len()) {
                        location
                            .items
                            .extend(list.iter().filter_map(Param::as_ref_id));
                    } else {
                        self.unread.say(entity, UnreadKind::TooMany);
                    }
                }
                area.locations.push(location);
            }
            area.targets.sort_unstable();
            self.identify_ply(&mut area, &owners);
            // Never combine a target on one product definition shape with a location on another.
            self.locate_area(&mut area, shapes.len() == 1);
            if area.ply.is_none() {
                self.unread.say(entity, UnreadKind::NoSplicePly);
            }
            if area.outline.is_none() {
                self.unread.say(entity, UnreadKind::NoSpliceOutline);
            }
            if area.frame.is_none() {
                self.unread.say(entity, UnreadKind::NoSpliceFrame);
            }
            self.out.no_splice_areas.push(area);
        }
    }

    fn identify_ply(&mut self, area: &mut NoSpliceArea, owners: &BTreeMap<u64, BTreeSet<u64>>) {
        let mut found = BTreeSet::new();
        for rep in &area.targets {
            if let Some(definitions) = owners.get(rep) {
                if !self.steps.take(definitions.len()) {
                    self.unread.say(area.entity, UnreadKind::TooMany);
                    return;
                }
                found.extend(definitions);
            }
        }
        area.definitions = found.into_iter().collect();
        if let ([rep], [d]) = (area.targets.as_slice(), area.definitions.as_slice())
            && self.ex.get(*rep).is_some_and(shape)
            && let Some(&i) = self.plies.get(d)
            && self
                .out
                .plies
                .get(i)
                .is_some_and(|p| p.kind == PlyKind::Ply)
        {
            area.ply = Some(i);
        }
    }

    fn locate_area(&mut self, area: &mut NoSpliceArea, one_shape: bool) {
        let location = match area.locations.as_slice() {
            [location] if one_shape => Some(location),
            _ => None,
        };
        // Even when the location is ambiguous, each broken item link can be named.
        let mut curves = BTreeSet::new();
        let mut frames = BTreeSet::new();
        for &id in area.locations.iter().flat_map(|l| &l.items) {
            match skeleton::get(self.ex, id) {
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
                Ok(_) if location.is_none() => {}
                Ok(item) if item.has("AXIS2_PLACEMENT_3D") => {
                    frames.insert(id);
                }
                Ok(item) if is_curve(item) => {
                    curves.insert(id);
                }
                Ok(_) => {}
            }
        }
        let Some(location) = location else {
            return;
        };
        let rep = location.representation;
        let Some(e) = self.ex.get(rep).filter(|e| shape(e)) else {
            return;
        };
        let context = representation(e)
            .and_then(|p| p.get(2))
            .and_then(Param::as_ref_id);
        if let Some(&id) = curves.first().filter(|_| curves.len() == 1) {
            match self.geometry.outline(context, id) {
                Ok(outline) => area.outline = Some(outline),
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
            }
        }
        if let Some(&id) = frames.first().filter(|_| frames.len() == 1) {
            match self.geometry.placement(context, id) {
                Ok(frame) => area.frame = Some((id, frame)),
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
            }
        }
    }
}
