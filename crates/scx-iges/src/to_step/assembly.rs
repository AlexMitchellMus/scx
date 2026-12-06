// Written for solidcorex. Apache-2.0.
//! IGES groups (402 forms 1, 7, 14 and 15) and subfigures (308 definitions, 408 instances),
//! restated as STEP product structure (KS-64, the pin's `iges_in/assembly.rs`).
//!
//! Each definition (a group or a subfigure definition) becomes a product whose shape lists the
//! solids it holds and the surfaces it holds sewn into shells; a synthetic root product,
//! `Import`, holds what no definition holds. Each member that is itself a definition, or an
//! instance of one, becomes a `NEXT_ASSEMBLY_USAGE_OCCURRENCE` of that definition's product,
//! placed by a transformation operator: geometry is never copied, so a definition used twice
//! is one body placed twice ([`scx_step::ProductTree`]).
//!
//! An instance (408) places its definition by its own transformation chain, then its
//! translation and scale, then the definition's own chain; a member definition by its own
//! chain. Malformed structure (a reference to nothing, a cycle, nesting past [`MAX_DEPTH`], a
//! list past the work limits) refuses the file before any geometry is read, as the pin does.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Writer;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::part42::write as p42;
use scx_p21::product::Operator;

use super::{Item, MAX_DEPTH, MAX_LIST, R, Tr, Xf, mul, norm, r, refs, s, sew_surfaces};
use crate::error::{IgesError, Malformed};
use crate::file::{Entity, File, MAX_ENTITIES, int, num};

/// The most definitions read (the pin's `MAX_GROUPS`).
const MAX_GROUPS: usize = 10_000;
/// The most instances, and placements of definitions, read (the pin's `MAX_INSTANCES`).
const MAX_INSTANCES: usize = 100_000;
/// The most member references read over all definitions (the pin's `MAX_REFERENCES`).
const MAX_REFERENCES: usize = 4 * MAX_ENTITIES;

/// Surface entities with no reader of their own: a root of one of these is named in
/// [`super::Translated::skipped`], not read.
const UNREAD_SURFACES: [i64; 11] = [108, 114, 118, 120, 122, 140, 190, 192, 194, 196, 198];

/// The parameter index of the surface pointer of an entity that has one: SURF of a face (510),
/// PTS of a trimmed surface (144), SPTR of a bounded surface (143) and of a curve on a surface
/// (142), SPTR of a boundary (141), and SURFACE of an offset surface (140).
const fn surface_pointer(typ: i64) -> Option<usize> {
    match typ {
        144 | 510 => Some(1),
        143 | 142 => Some(2),
        141 => Some(3),
        140 => Some(5),
        _ => None,
    }
}

/// A definition: a group (402) or a subfigure definition (308), and its members.
struct Group {
    seq: usize,
    members: Vec<usize>,
}

/// A subfigure instance (408): the definition it places and how.
struct Placed {
    definition: usize,
    transform: Xf,
}

/// The file's product structure and the entities other entities use.
pub(super) struct Assembly {
    groups: Vec<Group>,
    /// Each definition's index in `groups`, by directory entry.
    indices: BTreeMap<usize, usize>,
    instances: BTreeMap<usize, Placed>,
    /// Entities a definition holds or an instance places: not roots of `Import`.
    referenced: BTreeSet<usize>,
    /// Entities another entity's surface pointer names: read through that entity.
    surface_references: BTreeSet<usize>,
}

impl Assembly {
    /// Reads the definitions, instances and surface pointers of the file, and checks the
    /// structure is a tree within the work limits.
    pub(super) fn read(t: &Tr<'_>) -> R<Self> {
        let mut out = Self {
            groups: Vec::new(),
            indices: BTreeMap::new(),
            instances: BTreeMap::new(),
            referenced: BTreeSet::new(),
            surface_references: BTreeSet::new(),
        };
        let mut references = 0usize;
        for de in t.f.entities() {
            let seq = de.de;
            if de.typ == 308 || (de.typ == 402 && matches!(de.form, 1 | 7 | 14 | 15)) {
                if out.groups.len() >= MAX_GROUPS {
                    return Err(IgesError::Limit {
                        what: "assembly definitions",
                    });
                }
                let field = if de.typ == 308 { 3 } else { 1 };
                let count =
                    usize::try_from(de.int(field)?).map_err(|_| de.refuse(Malformed::Count))?;
                references = references.saturating_add(count);
                if count > MAX_LIST || references > MAX_REFERENCES {
                    return Err(IgesError::Limit {
                        what: "assembly references",
                    });
                }
                let entries = de
                    .params
                    .get(field + 1..field + 1 + count)
                    .ok_or_else(|| de.refuse(Malformed::Missing))?;
                let mut members = Vec::with_capacity(count);
                for entry in entries {
                    let child = int(entry)
                        .and_then(|x| usize::try_from(x).ok())
                        .filter(|x| *x > 0 && t.f.entity(*x as i64).is_some())
                        .ok_or_else(|| de.refuse(Malformed::Pointer))?;
                    members.push(child);
                    out.referenced.insert(child);
                }
                out.indices.insert(seq, out.groups.len());
                out.groups.push(Group { seq, members });
            } else if de.typ == 408 {
                if out.instances.len() >= MAX_INSTANCES {
                    return Err(IgesError::Limit {
                        what: "assembly instances",
                    });
                }
                let definition = usize::try_from(de.int(1)?)
                    .ok()
                    .filter(|d| t.f.entity(*d as i64).is_some())
                    .ok_or_else(|| de.refuse(Malformed::Pointer))?;
                if t.de(definition as i64)?.typ != 308 {
                    return Err(de.refuse(Malformed::WrongType));
                }
                let scale = match de.params.get(5).map(|s| s.trim()) {
                    None | Some("") => 1.0,
                    Some(s) => match num(s) {
                        Some(k) if k != 0.0 => k,
                        Some(_) => return Err(de.refuse(Malformed::Degenerate)),
                        None => return Err(de.refuse(Malformed::Number)),
                    },
                };
                let [x, y, z] = t.pt(seq as i64, 2)?;
                let local = Xf([
                    [scale, 0.0, 0.0, x],
                    [0.0, scale, 0.0, y],
                    [0.0, 0.0, scale, z],
                ]);
                let transform = t
                    .own_xf(seq as i64)?
                    .then(&local)
                    .then(&t.own_xf(definition as i64)?);
                if !transform.0.iter().flatten().all(|v| v.is_finite()) {
                    return Err(de.refuse(Malformed::Degenerate));
                }
                out.instances.insert(
                    seq,
                    Placed {
                        definition,
                        transform,
                    },
                );
                out.referenced.insert(definition);
            }
        }
        // Only the pointer fields the specification defines are surface references; other
        // integers, such as a B-spline's degrees and indices, are not.
        for e in t.f.entities() {
            let Some(field) = surface_pointer(e.typ) else {
                continue;
            };
            if let Some(id) = e
                .params
                .get(field)
                .and_then(|s| int(s))
                .and_then(|x| usize::try_from(x).ok())
                && id != e.de
                && t.f.entity(id as i64).is_some()
            {
                out.surface_references.insert(id);
            }
        }
        let mut heights = BTreeMap::new();
        let unreferenced = |s: &usize| !out.referenced.contains(s);
        let mut placements = out
            .groups
            .iter()
            .map(|g| g.seq)
            .filter(unreferenced)
            .count()
            + out.instances.keys().filter(|s| unreferenced(s)).count();
        for group in &out.groups {
            placements += group
                .members
                .iter()
                .filter(|s| out.indices.contains_key(*s) || out.instances.contains_key(*s))
                .count();
            if placements > MAX_INSTANCES {
                return Err(IgesError::Limit {
                    what: "assembly placements",
                });
            }
            out.height(t.f, group.seq, 0, &mut heights)?;
        }
        Ok(out)
    }

    /// The nesting height under the definition `seq`, refusing a cycle or nesting past
    /// [`MAX_DEPTH`].
    fn height(
        &self,
        f: &File,
        seq: usize,
        depth: usize,
        seen: &mut BTreeMap<usize, Option<usize>>,
    ) -> R<usize> {
        let bad = |what| match f.entity(seq as i64) {
            Some(e) => e.refuse(what),
            None => super::missing(seq as i64),
        };
        if depth >= MAX_DEPTH {
            return Err(IgesError::Limit {
                what: "assembly nesting",
            });
        }
        if let Some(height) = seen.get(&seq) {
            return height.ok_or_else(|| bad(Malformed::Cycle));
        }
        seen.insert(seq, None);
        let group = self
            .indices
            .get(&seq)
            .and_then(|i| self.groups.get(*i))
            .ok_or_else(|| bad(Malformed::Pointer))?;
        let mut height = 1;
        for child in &group.members {
            let definition = self.instances.get(child).map_or(*child, |i| i.definition);
            if self.indices.contains_key(&definition) {
                height = height.max(1 + self.height(f, definition, depth + 1, seen)?);
            }
        }
        if height > MAX_DEPTH {
            return Err(IgesError::Limit {
                what: "assembly nesting",
            });
        }
        seen.insert(seq, Some(height));
        Ok(height)
    }

    /// Writes one product per definition and the root `Import` (each listing its solids from
    /// `solids` and its surfaces sewn), then each placement of a definition in its parent.
    /// Returns how many solids and surface models the products list (a solid listed by two
    /// products counts twice, as the pin counts them).
    ///
    /// # Errors
    ///
    /// The first entity skipped, or [`IgesError::NoGeometry`], when no product lists anything;
    /// [`Malformed::Degenerate`] for a placement with no regular map; and the writer's
    /// refusals.
    pub(super) fn write(
        &self,
        t: &mut Tr<'_>,
        w: &mut Writer,
        solids: &BTreeMap<usize, u64>,
        cxs: &Contexts,
    ) -> R<usize> {
        let f = t.f;
        let all: Vec<usize> = f.entities().map(|e| e.de).collect();
        let origin = p42::placement(
            w,
            &scx_p21::part42::geom::Placement {
                origin: [0.0; 3],
                axis: Some([0.0, 0.0, 1.0]),
                ref_direction: Some([1.0, 0.0, 0.0]),
            },
        )?;
        let mut products: BTreeMap<usize, (u64, u64)> = BTreeMap::new();
        let mut made = 0usize;
        // The synthetic root (0) holds loose geometry and top-level definitions and instances.
        for group in std::iter::once(None).chain(self.groups.iter().map(Some)) {
            let seq = group.map_or(0, |g| g.seq);
            let name = if seq == 0 {
                "Import".to_owned()
            } else {
                f.entity(seq as i64)
                    .and_then(|e| entity_name(f, e))
                    .unwrap_or_else(|| format!("Group {seq}"))
            };
            let members = group.map_or(all.as_slice(), |g| g.members.as_slice());
            let roots: Vec<usize> = members
                .iter()
                .copied()
                .filter(|s| seq != 0 || !self.referenced.contains(s))
                .collect();
            let mut items: Vec<Item> = roots
                .iter()
                .filter_map(|s| solids.get(s).map(|id| Item::Solid(*id)))
                .collect();
            let mut surfaces = Vec::new();
            for &s in &roots {
                let Some(d) = f.entity(s as i64) else {
                    continue;
                };
                let used = self.surface_references.contains(&s);
                match d.typ {
                    143 | 144 => surfaces.push(s as i64),
                    128 if !used => surfaces.push(s as i64),
                    typ if UNREAD_SURFACES.contains(&typ) && !used => {
                        t.skip(t.unsupported(s as i64));
                    }
                    _ => {}
                }
            }
            let body = if seq == 0 { "Body1" } else { name.as_str() };
            items.extend(sew_surfaces(t, w, &surfaces, body)?);
            made += items.len();
            products.insert(seq, product(w, &name, &items, origin, cxs)?);
        }
        if made == 0 {
            return Err(t.skipped.first().cloned().unwrap_or(IgesError::NoGeometry));
        }
        for group in std::iter::once(None).chain(self.groups.iter().map(Some)) {
            let parent = group.map_or(0, |g| g.seq);
            let members = group.map_or(all.as_slice(), |g| g.members.as_slice());
            for &child in members {
                if parent == 0 && self.referenced.contains(&child) {
                    continue;
                }
                let (definition, transform) = match self.instances.get(&child) {
                    Some(i) => (i.definition, i.transform),
                    None if self.indices.contains_key(&child) => (child, t.own_xf(child as i64)?),
                    None => continue,
                };
                let missing = || super::missing(definition as i64);
                let (parent_pd, parent_rep) = *products.get(&parent).ok_or_else(missing)?;
                let (child_pd, child_rep) = *products.get(&definition).ok_or_else(missing)?;
                let label = f
                    .entity(child as i64)
                    .and_then(|e| entity_name(f, e))
                    .unwrap_or_default();
                let nauo = w.add_distinct(Instance::simple(
                    "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
                    vec![
                        s(&child.to_string()),
                        s(&label),
                        s(""),
                        r(parent_pd),
                        r(child_pd),
                        Param::Unset,
                    ],
                ))?;
                let shape = w.add_distinct(Instance::simple(
                    "PRODUCT_DEFINITION_SHAPE",
                    vec![s(""), s(""), r(nauo)],
                ))?;
                let op = operator(t, w, child, transform)?;
                let rr = w.add_distinct(Instance::complex(vec![
                    Record::new(
                        "REPRESENTATION_RELATIONSHIP",
                        vec![s(""), s(""), r(child_rep), r(parent_rep)],
                    ),
                    Record::new(
                        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                        vec![r(op)],
                    ),
                    Record::new("SHAPE_REPRESENTATION_RELATIONSHIP", vec![]),
                ]))?;
                w.add_distinct(Instance::simple(
                    "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
                    vec![r(rr), r(shape)],
                ))?;
            }
        }
        Ok(made)
    }
}

/// The contexts every product shares: product, product definition and geometric.
pub(super) struct Contexts {
    pub(super) product: u64,
    pub(super) definition: u64,
    pub(super) geometry: u64,
}

/// A product named `name` whose shape lists `items` (solids in an advanced B-rep
/// representation, surface models in a manifold surface one, both linked to its shape
/// representation): its product definition and shape representation.
fn product(
    w: &mut Writer,
    name: &str,
    items: &[Item],
    origin: u64,
    cxs: &Contexts,
) -> R<(u64, u64)> {
    let prod = w.add_distinct(Instance::simple(
        "PRODUCT",
        vec![s(name), s(name), s(""), refs(&[cxs.product])],
    ))?;
    let pdf = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION_FORMATION",
        vec![s(""), s(""), r(prod)],
    ))?;
    let pd = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION",
        vec![s("design"), s(""), r(pdf), r(cxs.definition)],
    ))?;
    let pds = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION_SHAPE",
        vec![s(""), s(""), r(pd)],
    ))?;
    let srep = w.add_distinct(Instance::simple(
        "SHAPE_REPRESENTATION",
        vec![s(name), refs(&[origin]), r(cxs.geometry)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![r(pds), r(srep)],
    ))?;
    let solids: Vec<u64> = items
        .iter()
        .filter_map(|i| match i {
            Item::Solid(id) => Some(*id),
            Item::Sheet(_) => None,
        })
        .collect();
    let sheets: Vec<u64> = items
        .iter()
        .filter_map(|i| match i {
            Item::Sheet(id) => Some(*id),
            Item::Solid(_) => None,
        })
        .collect();
    for (kind, list) in [
        ("ADVANCED_BREP_SHAPE_REPRESENTATION", solids),
        ("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", sheets),
    ] {
        if list.is_empty() {
            continue;
        }
        let all: Vec<u64> = list.into_iter().chain([origin]).collect();
        let rep = w.add_distinct(Instance::simple(
            kind,
            vec![s(name), refs(&all), r(cxs.geometry)],
        ))?;
        w.add_distinct(Instance::simple(
            "SHAPE_REPRESENTATION_RELATIONSHIP",
            vec![s(""), s(""), r(srep), r(rep)],
        ))?;
    }
    Ok((pd, srep))
}

/// The placement `xf` of the member `seq` as a non-uniform transformation operator: each axis
/// the image of a unit axis, normalised, with its length as its scale (the pin's
/// `transformation`).
fn operator(t: &Tr<'_>, w: &mut Writer, seq: usize, xf: Xf) -> R<u64> {
    let degenerate = || t.bad(seq as i64, Malformed::Degenerate);
    if !xf.0.iter().flatten().all(|v| v.is_finite()) {
        return Err(degenerate());
    }
    let [x, y, z] = [
        xf.dir([1.0, 0.0, 0.0]),
        xf.dir([0.0, 1.0, 0.0]),
        xf.dir([0.0, 0.0, 1.0]),
    ];
    let [sx, sy, sz] = [norm(x), norm(y), norm(z)];
    // The pin's floor for a singular placement.
    if [sx, sy, sz, xf.scale()]
        .iter()
        .any(|k| !k.is_finite() || *k <= 1e-300)
    {
        return Err(degenerate());
    }
    let op = Operator {
        axis1: Some(mul(x, 1.0 / sx)),
        axis2: Some(mul(y, 1.0 / sy)),
        axis3: Some(mul(z, 1.0 / sz)),
        origin: xf.point([0.0; 3]),
        scale: Some(sx),
        scale2: Some(sy),
        scale3: Some(sz),
    };
    Ok(p42::operator(w, &op)?)
}

/// The entity's name: a name property (406 form 15) its associativity pointers name (member
/// pointers are not properties), else a subfigure definition's own name, else its label.
pub(super) fn entity_name(f: &File, de: &Entity) -> Option<String> {
    let p = &de.params;
    let count = |i: usize| {
        p.get(i)
            .and_then(|s| int(s))
            .and_then(|x| usize::try_from(x).ok())
            .filter(|n| *n <= MAX_LIST)
    };
    let end = match de.typ {
        186 => count(3)?.checked_mul(2)?.checked_add(4)?,
        308 => count(3)?.checked_add(4)?,
        402 => count(1)?.checked_add(2)?,
        408 => 6,
        _ => p.len(),
    };
    let property = (|| {
        let after = end.checked_add(count(end)?)?.checked_add(1)?;
        let n = count(after)?;
        p.get(after + 1..after + 1 + n)?.iter().find_map(|s| {
            let id = int(s)?;
            let d = f.entity(id)?;
            if d.typ != 406 || d.form != 15 {
                return None;
            }
            name_text(d.text(2))
        })
    })();
    property
        .or_else(|| (de.typ == 308).then(|| name_text(de.text(2))).flatten())
        .or_else(|| name_text(&de.label))
}

/// A name of at most 128 characters (the component-name limit), or none when blank.
fn name_text(s: &str) -> Option<String> {
    let name: String = s.chars().take(128).collect();
    let name = name.trim();
    (!name.is_empty()).then(|| name.to_owned())
}
