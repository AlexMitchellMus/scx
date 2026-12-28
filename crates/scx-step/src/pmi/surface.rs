// Written for solidcorex. Apache-2.0.
//! Surface texture and hardness stated as data, beside the file's own text.
//!
//! The AP242 representations identify the kind of observation. The subset of explicit item
//! names read here is illustrated in the STEP PMI research notes (issue 938). This is a reader
//! for self-described values, not a writing convention. No symbol supplies a missing field.
//!
//! Two shapes are read. In the schema's own (ISO/TS 10303-1110, the rules of the two entities) a
//! texture has one measure or `VALUE_RANGE` for each parameter, by the parameter's name, and a
//! `measuring method`; a hardness has `hardness` and `depth`, `measuring method` and `measuring
//! position`. The other names one parameter and its limits in items of their own.
//!
//! A text is compared by its values alone. What else it says (the lay, the cut-off, the machining
//! allowance, a dwell time the scale does not have) is in the text and in no field.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Instance, Param};
use scx_p21::product::representation_params;

use super::losses::{Room, attributes};
use super::notes::{Budget, described, is_aspect};
use super::{FileItem, NoteOn, Pmi, Reader, RecordIds, Skip, Skipped, Symbol, Why};

/// One requirement, on all the faces of the named feature.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface<I> {
    /// File faces, or their images after import.
    pub faces: Vec<I>,
    /// What the file says, independent of how its faces are numbered on import.
    pub requirement: Requirement,
}

/// One property-to-representation link. All entity numbers refer to the source file.
#[derive(Clone, Debug, PartialEq)]
pub struct Requirement {
    /// The `PROPERTY_DEFINITION_REPRESENTATION`.
    pub link: u64,
    /// Its `PROPERTY_DEFINITION`.
    pub property: u64,
    /// The feature the property names, if present.
    pub aspect: Option<u64>,
    /// Its texture or hardness representation.
    pub representation: u64,
    /// The values, read from typed items only.
    pub kind: Kind,
    /// The measuring method as stated.
    pub method: Option<String>,
    /// The indication standard.
    pub standard: Option<String>,
    /// Its edition as stated.
    pub edition: Option<String>,
    /// The texts beside the values, as given: the notes on the feature, the descriptive items of
    /// the representation that fill no field, and any other note on the same faces that
    /// contradicts the values.
    pub text: Vec<Indication>,
    /// What could not be established or disagrees.
    pub findings: Vec<Finding>,
}

/// A text beside the values.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Indication {
    /// The note's property, or the descriptive item.
    pub source: u64,
    /// The descriptive item's name; empty for a note.
    pub name: String,
    /// The text, a line break between two items of a note.
    pub text: String,
}

/// Dimensional texture parameters or a hardness observation.
#[derive(Clone, Debug, PartialEq)]
pub enum Kind {
    /// Named profile parameters such as Ra, each once.
    Texture(Vec<Texture>),
    /// A number on a hardness scale.
    Hardness(Hardness),
}

/// A texture limit or pair of limits.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Texture {
    /// The parameter's own name.
    pub parameter: Option<String>,
    /// The lower limit, if given.
    pub lower: Option<Length>,
    /// The upper limit, if given.
    pub upper: Option<Length>,
    /// A single value with no assertion about which limit it is.
    pub value: Option<Length>,
}

/// A hardness value is never scaled with the model.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Hardness {
    /// The number as stated, even for an unfamiliar scale.
    pub value: Option<f64>,
    /// The lower limit, where the file states a range.
    pub lower: Option<f64>,
    /// The upper limit, where the file states a range.
    pub upper: Option<f64>,
    /// The name of its scale, with the load and the dwell time where the file writes them there
    /// (`HV30/20`).
    pub scale: Option<String>,
    /// The unit entity and its name, if the number came with a unit.
    pub unit: Option<(u64, String)>,
    /// The depth of the observation.
    pub depth: Option<Length>,
    /// Where it is measured, as stated.
    pub position: Option<String>,
}

/// A length with both the source and converted readings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Length {
    /// The measure representation item.
    pub item: u64,
    /// The file's number.
    pub value: f64,
    /// The file's length unit.
    pub unit: u64,
    /// The length in millimetres.
    pub mm: f64,
}

/// An observation about a requirement. An item the reader cannot use stays identifiable.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Finding {
    /// An item of unknown role, unreadable value or wrong units, or a relationship of the
    /// representation, such as to a measuring direction.
    Unread(u64),
    /// A second item states the same field. The first is retained.
    Duplicate(u64),
    /// No usable value, or no parameter for a texture value, or a parameter without a value.
    Incomplete,
    /// A lower limit greater than the upper limit.
    ReversedLimits,
    /// A single value outside the limits stated beside it.
    OutsideLimits,
    /// No scale or a scale this reader does not know.
    UnknownScale,
    /// The entity contradicts the typed value: an indication, a unit of another scale, or the
    /// property link of another requirement on the same faces.
    Disagreement(u64),
    /// The indication cannot be compared to the typed value.
    NotCompared(u64),
}

const TEXTURE: &str = "SURFACE_TEXTURE_REPRESENTATION";
const HARDNESS: &str = "HARDNESS_REPRESENTATION";
const RANGE: &str = "VALUE_RANGE";

/// Surface observations belong to PMI, even if a property also carries user attributes.
pub(crate) fn is_surface(e: &Instance) -> bool {
    e.has(TEXTURE) || e.has(HARDNESS)
}

/// A hardness scale taken apart: its letters, and what is written after them.
struct Scale {
    letters: String,
    /// The ball, the load and the dwell time of a Vickers, Knoop or Brinell scale, as written.
    conditions: String,
}

impl Scale {
    /// The scales of ISO 6506 (Brinell), 6507 (Vickers), 6508 (Rockwell) and 4545 (Knoop).
    fn parse(name: &str) -> Option<Self> {
        let name = joined(name);
        for letters in ["HBW", "HV", "HK"] {
            let Some(conditions) = name.strip_prefix(letters) else {
                continue;
            };
            let each = |c: &str| decimal(c).is_some() && !c.starts_with(['+', '-']);
            return (conditions.is_empty() || conditions.split('/').all(each)).then(|| Self {
                letters: letters.to_owned(),
                conditions: conditions.to_owned(),
            });
        }
        let rockwell = ball(name.strip_prefix("HR")?);
        let superficial = ["15", "30", "45"]
            .iter()
            .find_map(|load| rockwell.strip_prefix(load));
        let known = match superficial {
            Some(letter) => ["N", "T", "W", "X", "Y"].contains(&letter),
            None => ["A", "B", "C", "D", "E", "F", "G", "H", "K"].contains(&rockwell),
        };
        known.then_some(Self {
            letters: name,
            conditions: String::new(),
        })
    }

    /// Whether the two are one scale; `None` where one says more than the other.
    fn is(&self, other: &Self) -> Option<bool> {
        if self.letters != other.letters {
            return (ball(&self.letters) != ball(&other.letters)).then_some(false);
        }
        let (a, b) = (&self.conditions, &other.conditions);
        if a == b {
            return Some(true);
        }
        let more = |a: &str, b: &str| {
            a.strip_prefix(b)
                .is_some_and(|rest| b.is_empty() || rest.starts_with('/'))
        };
        (!more(a, b) && !more(b, a)).then_some(false)
    }
}

/// `text` in capitals and without spaces.
fn joined(text: &str) -> String {
    let marks = text.chars().filter(|c| !c.is_whitespace());
    marks.map(|c| c.to_ascii_uppercase()).collect()
}

/// A Rockwell scale without the sign of its ball (`W` tungsten carbide, `S` steel).
fn ball(scale: &str) -> &str {
    let bare = scale.strip_suffix(['W', 'S']).unwrap_or(scale);
    // `HR30W` is a scale, its W no ball.
    if bare.ends_with(|c: char| c.is_ascii_alphabetic()) {
        bare
    } else {
        scale
    }
}

/// What follows the profile's letter (R, W or P) in the names of the parameters that are heights
/// (ISO 21920-2, ISO 13565). ISO 1302 and ISO 21920-1 indicate those in micrometres.
const HEIGHTS: [&str; 12] = [
    "a", "q", "z", "t", "p", "v", "c", "x", "k", "pk", "vk", "max",
];

fn is_height(name: &str) -> bool {
    let name = name.trim().to_ascii_lowercase();
    name.strip_prefix(['r', 'w', 'p'])
        .is_some_and(|rest| HEIGHTS.contains(&rest))
}

/// Whether an item's name is a texture parameter that is a length: a height, a spacing or one of
/// the motif parameters.
fn is_parameter(name: &str) -> bool {
    let name = name.trim();
    is_height(name)
        || ["Rsm", "Wsm", "Psm", "AR", "AW", "Wte"]
            .iter()
            .any(|n| name.eq_ignore_ascii_case(n))
}

/// Whether `name` is a standard whose symbols give heights in micrometres, with or without its
/// year and the bodies that took it over (`DIN EN ISO 1302:2002`).
fn is_iso(name: &str) -> bool {
    let name = name.split(':').next().unwrap_or("").to_ascii_uppercase();
    let mut words: Vec<&str> = name.split_whitespace().collect();
    words.reverse();
    match words[..] {
        ["1302" | "21920-1", "ISO", ref by @ ..] => by.len() <= 2,
        _ => false,
    }
}

/// A dimensionless reading and, if its unit names the scale, the unit and its name.
type Reading<'a> = (f64, Option<(u64, &'a str)>);

type Parts = BTreeMap<u64, (Pmi<FileItem>, RecordIds)>;

/// A requirement on its way to its part, or why it is on none.
type Placed = (Requirement, Why<(u64, Vec<FileItem>)>);

/// What a [`Budget`] of this reader ran out of.
fn no_room(why: Skip) -> Skip {
    match why {
        Skip::TooManyNotes => Skip::TooManySurfaces,
        why => why,
    }
}

impl Reader<'_> {
    /// Take each link separately: a representation can be shared by different features.
    pub(super) fn surfaces(
        &self,
        parts: &mut Parts,
        skipped: &mut Vec<Skipped>,
        room: &mut Room,
    ) -> Vec<Requirement> {
        if !self.all.iter().any(|(_, e)| is_surface(e)) {
            return Vec::new();
        }
        let mut related = BTreeMap::<u64, Vec<u64>>::new();
        for (id, e) in self.all.iter() {
            let from = e
                .record("REPRESENTATION_RELATIONSHIP")
                .and_then(|p| p.get(2)?.as_ref_id());
            if let Some(rep) = from.filter(|&r| self.find(r).is_some_and(is_surface)) {
                related.entry(rep).or_default().push(id);
            }
        }
        let mut notes = BTreeMap::<u64, Vec<u64>>::new();
        for (id, aspect) in self.note_properties() {
            if let Some(aspect) = aspect {
                notes.entry(aspect).or_default().push(id);
            }
        }
        let mut links = self.gather_notes(BTreeMap::new());
        let mut placed: Vec<Placed> = Vec::new();
        for (link, e) in self.all.iter() {
            let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
                continue;
            };
            let Some(representation) = p.get(1).and_then(Param::as_ref_id) else {
                continue;
            };
            let Some(rep) = self.find(representation) else {
                continue;
            };
            let mut leave = |why| {
                skipped.push(Skipped {
                    entity: link,
                    why,
                    lost: Vec::new(),
                });
            };
            let kind = match (rep.has(TEXTURE), rep.has(HARDNESS)) {
                (true, false) => Kind::Texture(vec![Texture::default()]),
                (false, true) => Kind::Hardness(Hardness::default()),
                (false, false) => continue,
                (true, true) => {
                    leave(Skip::Broken);
                    continue;
                }
            };
            let Some(property) = p.first().and_then(Param::as_ref_id) else {
                leave(Skip::Broken);
                continue;
            };
            let definition = self
                .find(property)
                .and_then(|d| d.record("PROPERTY_DEFINITION"));
            let aspect = definition.and_then(|d| d.get(2)?.as_ref_id());
            let mut requirement = Requirement {
                link,
                property,
                aspect,
                representation,
                kind,
                method: None,
                standard: None,
                edition: None,
                text: Vec::new(),
                findings: Vec::new(),
            };
            let read = self.surface_items(rep, &mut requirement, &mut links.budget);
            if let Err(why) = read {
                leave(no_room(why));
                continue;
            }
            for &id in related.get(&representation).into_iter().flatten() {
                requirement.findings.push(Finding::Unread(id));
            }
            // Only a note on this very aspect can qualify the observation. In particular a
            // general note or a symbol on a neighbouring face cannot fill in the value.
            if let Some(ids) = aspect.and_then(|a| notes.get(&a)) {
                for &id in ids {
                    let reps = links
                        .representations
                        .get(&id)
                        .map_or(&[][..], Vec::as_slice);
                    if self
                        .indication(id, reps, &mut links.budget, &mut requirement)
                        .is_err()
                    {
                        requirement.findings.push(Finding::Unread(id));
                        break;
                    }
                }
            }
            requirement.check();
            let faces = self.surface_faces(aspect, room);
            if let Err(why) = &faces {
                leave(why.clone());
            }
            placed.push((requirement, faces));
        }
        compare_texts(&mut placed);
        compare_notes(&mut placed, parts, &mut links.budget);
        compare_requirements(&mut placed);
        let mut unbound = Vec::new();
        for (requirement, faces) in placed {
            let Ok((shape, faces)) = faces else {
                unbound.push(requirement);
                continue;
            };
            let (pmi, ids) = parts.entry(shape).or_default();
            ids.surfaces.push(requirement.link);
            pmi.surfaces.push(Surface { faces, requirement });
        }
        unbound
    }

    /// Adds the text of the note `id`, whose representations are `reps`.
    fn indication(
        &self,
        id: u64,
        reps: &[u64],
        budget: &mut Budget,
        data: &mut Requirement,
    ) -> Why<()> {
        budget.take(1 + reps.len(), 0)?;
        let mut lines = Vec::new();
        for &rep in reps {
            let items = members(self.get(rep)?)?;
            budget.take(items.len(), 0)?;
            for item in items {
                if let Some((_, text)) = item
                    .as_ref_id()
                    .and_then(|i| self.find(i))
                    .and_then(described)
                {
                    budget.take(0, text.len())?;
                    lines.push(text);
                }
            }
        }
        if !lines.is_empty() {
            data.text.push(Indication {
                source: id,
                name: String::new(),
                text: lines.join("\n"),
            });
        }
        Ok(())
    }

    fn surface_faces(&self, aspect: Option<u64>, room: &mut Room) -> Why<(u64, Vec<FileItem>)> {
        let aspect = aspect.ok_or(Skip::Broken)?;
        // The part itself, a dimension or a tolerance is there, but it is no feature with faces.
        if !is_aspect(self.get(aspect)?) {
            return Err(Skip::NotFaces);
        }
        let shape = self
            .shape(aspect)
            .filter(|&s| self.is_part_shape(s))
            .ok_or(Skip::Broken)?;
        let faces = self.items_on_part(self.part_of(aspect), aspect, room)?;
        if !faces.iter().all(|i| matches!(i, FileItem::Face(_))) {
            return Err(Skip::NotFaces);
        }
        Ok((shape, faces))
    }

    fn surface_items(
        &self,
        rep: &Instance,
        data: &mut Requirement,
        budget: &mut Budget,
    ) -> Why<()> {
        let items = members(rep)?;
        budget.take(items.len(), 0)?;
        for p in items {
            let Some(id) = p.as_ref_id() else {
                data.findings.push(Finding::Unread(data.representation));
                continue;
            };
            let Some(e) = self.find(id) else {
                data.findings.push(Finding::Unread(id));
                continue;
            };
            if let Some((label, text)) = described(e) {
                budget.take(0, label.len().saturating_add(text.len()))?;
                data.description(id, label, text);
                continue;
            }
            let name = attributes(e, "REPRESENTATION_ITEM", 0)
                .first()
                .and_then(Param::as_str)
                .unwrap_or("");
            // Bound even the work on a label shared by many records.
            if name.len() > 128 {
                data.findings.push(Finding::Unread(id));
                continue;
            }
            let role = name.trim().to_ascii_lowercase();
            let findings = &mut data.findings;
            match &mut data.kind {
                Kind::Texture(all) if is_parameter(name) => {
                    let read = self.named_parameter(id, e, name);
                    let known = |t: &Texture| t.names(name);
                    if let Some(parameter) = read {
                        if all.iter().skip(1).any(known) {
                            findings.push(Finding::Duplicate(id));
                        } else {
                            all.push(parameter);
                        }
                    } else {
                        findings.push(Finding::Unread(id));
                    }
                }
                Kind::Texture(all) => {
                    // The first is the one without a name of its own.
                    let slot = all.first_mut().and_then(|t| match role.as_str() {
                        "lower limit" => Some(&mut t.lower),
                        "upper limit" => Some(&mut t.upper),
                        "value" | "texture value" => Some(&mut t.value),
                        _ => None,
                    });
                    if let Some((slot, length)) = slot.zip(self.surface_length(id)) {
                        set(slot, length, id, findings);
                    } else {
                        findings.push(Finding::Unread(id));
                    }
                }
                Kind::Hardness(h) if role == "depth" => {
                    if let Some(depth) = self.surface_length(id) {
                        set(&mut h.depth, depth, id, findings);
                    } else {
                        findings.push(Finding::Unread(id));
                    }
                }
                Kind::Hardness(h)
                    if matches!(role.as_str(), "hardness" | "hardness value" | "value") =>
                {
                    if e.has(RANGE) {
                        let limits = self.value_range(e).and_then(|[lower, upper]| {
                            let lower = self.hardness_number(lower, self.find(lower)?)?;
                            let upper = self.hardness_number(upper, self.find(upper)?)?;
                            (lower.1 == upper.1).then_some((lower, upper.0))
                        });
                        let Some(((lower, scale), upper)) = limits else {
                            findings.push(Finding::Unread(id));
                            continue;
                        };
                        if h.lower.is_some() || h.upper.is_some() {
                            findings.push(Finding::Duplicate(id));
                            continue;
                        }
                        (h.lower, h.upper) = (Some(lower), Some(upper));
                        h.of_unit(scale, findings);
                        continue;
                    }
                    let Some((number, scale)) = self.hardness_number(id, e) else {
                        findings.push(Finding::Unread(id));
                        continue;
                    };
                    if h.value.is_none() {
                        h.of_unit(scale, findings);
                    }
                    set(&mut h.value, number, id, findings);
                }
                Kind::Hardness(_) => findings.push(Finding::Unread(id)),
            }
        }
        Ok(())
    }

    /// The texture parameter the item `id` is by its own `name`: a value, or both its limits.
    fn named_parameter(&self, id: u64, e: &Instance, name: &str) -> Option<Texture> {
        let mut out = Texture {
            parameter: Some(name.trim().to_owned()),
            ..Texture::default()
        };
        if e.has(RANGE) {
            let [lower, upper] = self.value_range(e)?;
            out.lower = Some(self.surface_length(lower)?);
            out.upper = Some(self.surface_length(upper)?);
        } else {
            out.value = Some(self.surface_length(id)?);
        }
        Some(out)
    }

    /// The two items of a `VALUE_RANGE`, the lower limit first: exactly one of each name, as the
    /// schema has it.
    fn value_range(&self, e: &Instance) -> Option<[u64; 2]> {
        let element = if e.is_complex() {
            e.record("COMPOUND_REPRESENTATION_ITEM")?.first()?
        } else {
            e.params().get(1)?
        };
        let Param::Typed { value, .. } = element else {
            return None;
        };
        let [a, b] = value.as_list()? else {
            return None;
        };
        let (a, b) = (a.as_ref_id()?, b.as_ref_id()?);
        let is = |id: u64, role: &str| {
            let name = attributes(self.find(id)?, "REPRESENTATION_ITEM", 0).first()?;
            Some(name.as_str()?.trim().eq_ignore_ascii_case(role))
        };
        let pair = |lower, upper| Some(is(lower, "lower limit")? && is(upper, "upper limit")?);
        if pair(a, b)? {
            Some([a, b])
        } else {
            pair(b, a)?.then_some([b, a])
        }
    }

    fn surface_length(&self, item: u64) -> Option<Length> {
        if !self.find(item)?.has("MEASURE_REPRESENTATION_ITEM") {
            return None;
        }
        let (Param::Typed { value, .. }, unit) = self.measured(item)? else {
            return None;
        };
        if !matches!(value.as_ref(), Param::Real(_) | Param::Int(_)) {
            return None;
        }
        let (mm, _, angle) = self.measure(item).ok()?;
        if angle || mm < 0.0 {
            return None;
        }
        Some(Length {
            item,
            value: value.as_f64()?,
            unit,
            mm,
        })
    }

    fn hardness_number(&self, id: u64, e: &Instance) -> Option<Reading<'_>> {
        if e.has("MEASURE_REPRESENTATION_ITEM") {
            let (raw, unit) = self.measured(id)?;
            let unit_entity = self.find(unit)?;
            // One that is a length or a pressure too is no hardness scale.
            let plain = |r: &str| matches!(r, "CONTEXT_DEPENDENT_UNIT" | "NAMED_UNIT");
            if !unit_entity.records().iter().all(|r| plain(&r.name)) {
                return None;
            }
            let name = unit_entity
                .record("CONTEXT_DEPENDENT_UNIT")?
                .last()?
                .as_str()?;
            return (name.len() <= 128 && !name.trim().is_empty())
                .then_some((number(raw)?, Some((unit, name))));
        }
        for kind in [
            "VALUE_REPRESENTATION_ITEM",
            "REAL_REPRESENTATION_ITEM",
            "INTEGER_REPRESENTATION_ITEM",
        ] {
            if e.has(kind) {
                let raw = attributes(e, kind, 1)
                    .first()
                    .or_else(|| e.record("LITERAL_NUMBER")?.first())?;
                return Some((number(raw)?, None));
            }
        }
        None
    }
}

fn members(rep: &Instance) -> Why<&[Param]> {
    representation_params(rep)
        .and_then(|p| p.get(1)?.as_list())
        .ok_or(Skip::Broken)
}

fn number(raw: &Param) -> Option<f64> {
    match raw {
        Param::Real(_) | Param::Int(_) => raw.as_f64(),
        Param::Typed { name, value }
            if matches!(
                name.as_str(),
                "NUMERIC_MEASURE" | "COUNT_MEASURE" | "RATIO_MEASURE"
            ) =>
        {
            match value.as_ref() {
                Param::Real(_) | Param::Int(_) => value.as_f64(),
                _ => None,
            }
        }
        _ => None,
    }
}

fn set<T>(slot: &mut Option<T>, value: T, id: u64, findings: &mut Vec<Finding>) {
    if slot.is_some() {
        findings.push(Finding::Duplicate(id));
    } else {
        *slot = Some(value);
    }
}

impl Requirement {
    fn description(&mut self, id: u64, name: &str, text: &str) {
        let role = name.trim().to_ascii_lowercase();
        let slot = match (role.as_str(), &mut self.kind) {
            ("method" | "measuring method" | "measurement method", _) => Some(&mut self.method),
            ("standard" | "indication standard", _) => Some(&mut self.standard),
            ("edition", _) => Some(&mut self.edition),
            ("parameter" | "texture parameter", Kind::Texture(all)) => {
                all.first_mut().map(|t| &mut t.parameter)
            }
            ("scale" | "hardness scale", Kind::Hardness(h)) => Some(&mut h.scale),
            ("measuring position", Kind::Hardness(h)) => Some(&mut h.position),
            _ => None,
        };
        let Some(slot) = slot else {
            self.text.push(Indication {
                source: id,
                name: name.to_owned(),
                text: text.to_owned(),
            });
            return;
        };
        if text.trim().is_empty() {
            self.findings.push(Finding::Unread(id));
        } else {
            set(slot, text.to_owned(), id, &mut self.findings);
        }
    }

    /// What the values say of one another.
    fn check(&mut self) {
        let findings = &mut self.findings;
        match &mut self.kind {
            Kind::Texture(all) => {
                if all.len() > 1 && all.first() == Some(&Texture::default()) {
                    all.remove(0);
                }
                // One parameter in both shapes of the data: neither is taken over the other.
                if let [first, rest @ ..] = &all[..]
                    && let Some(name) = first.parameter.as_deref()
                    && let Some(again) = rest.iter().find(|t| t.names(name))
                    && let Some(length) = again.value.or(again.upper)
                {
                    findings.push(Finding::Duplicate(length.item));
                }
                for t in &*all {
                    let mm = |l: Option<Length>| l.map(|l| l.mm);
                    let (value, lower, upper) = (mm(t.value), mm(t.lower), mm(t.upper));
                    if t.parameter.is_none() || value.or(lower).or(upper).is_none() {
                        findings.push(Finding::Incomplete);
                    }
                    check_limits(value, lower, upper, findings);
                }
            }
            Kind::Hardness(h) => {
                if h.value.or(h.lower).is_none() {
                    findings.push(Finding::Incomplete);
                }
                check_limits(h.value, h.lower, h.upper, findings);
                if let Some((unit, name)) = &h.unit {
                    let scale = h.scale.get_or_insert_with(|| name.clone());
                    let agree = joined(scale) == joined(name)
                        || Scale::parse(scale)
                            .zip(Scale::parse(name))
                            .is_some_and(|(a, b)| a.is(&b) != Some(false));
                    if !agree {
                        findings.push(Finding::Disagreement(*unit));
                    }
                }
                if h.scale.as_deref().and_then(Scale::parse).is_none() {
                    findings.push(Finding::UnknownScale);
                }
            }
        }
    }

    /// Whether `text` says the same; `None` where that is not certain.
    fn agrees(&self, text: &str) -> Option<bool> {
        match &self.kind {
            Kind::Texture(all) => {
                let iso = self.standard.as_deref().is_some_and(is_iso);
                texture_agrees(all, text, iso)
            }
            Kind::Hardness(h) => every(
                text.lines()
                    .filter(|l| !l.trim().is_empty())
                    .map(|l| h.agrees(l)),
            ),
        }
    }

    /// Whether `other` gives another value for the same quantity, taken the same way.
    fn contradicts(&self, other: &Self) -> bool {
        let differ = |a: Option<f64>, b: Option<f64>| a.zip(b).is_some_and(|(a, b)| !same(a, b));
        let mm = |l: Option<Length>| l.map(|l| l.mm);
        match (&self.kind, &other.kind) {
            (Kind::Texture(a), Kind::Texture(b)) => a.iter().any(|a| {
                let Some(name) = a.parameter.as_deref() else {
                    return false;
                };
                b.iter().filter(|b| b.names(name)).any(|b| {
                    differ(mm(a.value), mm(b.value))
                        || differ(mm(a.lower), mm(b.lower))
                        || differ(mm(a.upper), mm(b.upper))
                })
            }),
            (Kind::Hardness(a), Kind::Hardness(b)) => {
                let scale = |h: &Hardness| h.scale.as_deref().and_then(Scale::parse);
                let one = scale(a).zip(scale(b)).and_then(|(a, b)| a.is(&b)) == Some(true);
                let depth = match (a.depth, b.depth) {
                    (None, None) => true,
                    (Some(a), Some(b)) => same(a.mm, b.mm),
                    _ => false,
                };
                one && depth
                    && a.position == b.position
                    && (differ(a.value, b.value)
                        || differ(a.lower, b.lower)
                        || differ(a.upper, b.upper))
            }
            _ => false,
        }
    }
}

fn check_limits(
    value: Option<f64>,
    lower: Option<f64>,
    upper: Option<f64>,
    findings: &mut Vec<Finding>,
) {
    if lower.zip(upper).is_some_and(|(lo, hi)| lo > hi) {
        findings.push(Finding::ReversedLimits);
    } else if let Some(v) = value
        && (lower.is_some_and(|lo| v < lo && !same(v, lo))
            || upper.is_some_and(|hi| v > hi && !same(v, hi)))
    {
        findings.push(Finding::OutsideLimits);
    }
}

/// Compares each requirement with its own texts. One feature may have two requirements and a note
/// for each: a note that agrees with one of them is not held against the other.
fn compare_texts(placed: &mut [Placed]) {
    let mut agreed = BTreeSet::new();
    let mut said = Vec::with_capacity(placed.len());
    for (requirement, _) in &*placed {
        let each = |i: &Indication| (i.source, requirement.agrees(&i.text));
        let texts: Vec<_> = requirement.text.iter().map(each).collect();
        agreed.extend(texts.iter().filter(|t| t.1 == Some(true)).map(|t| t.0));
        said.push(texts);
    }
    for ((requirement, _), texts) in placed.iter_mut().zip(said) {
        for (source, agrees) in texts {
            if !agreed.contains(&source) {
                requirement.findings.push(match agrees {
                    Some(false) => Finding::Disagreement(source),
                    _ => Finding::NotCompared(source),
                });
            }
        }
    }
}

/// The faces in one order, to find the requirements and notes on the same ones.
fn on_faces(shape: u64, faces: &[FileItem]) -> (u64, Vec<FileItem>) {
    let mut faces = faces.to_vec();
    faces.sort_unstable();
    faces.dedup();
    (shape, faces)
}

/// The requirements on each set of faces.
fn by_faces(placed: &[Placed]) -> BTreeMap<(u64, Vec<FileItem>), Vec<usize>> {
    let mut out = BTreeMap::<_, Vec<usize>>::new();
    for (k, (_, on)) in placed.iter().enumerate() {
        if let Ok((shape, faces)) = on {
            out.entry(on_faces(*shape, faces)).or_default().push(k);
        }
    }
    out
}

/// Compares the requirements with the notes that are on the same faces by a feature of their own,
/// as systems write that give each annotation one. Only one that contradicts is added: any other
/// may be about something else.
fn compare_notes(placed: &mut [Placed], parts: &Parts, budget: &mut Budget) {
    let known: BTreeSet<u64> = placed
        .iter()
        .flat_map(|(r, _)| r.text.iter().map(|i| i.source))
        .collect();
    let by_faces = by_faces(placed);
    for (&shape, (pmi, ids)) in parts {
        for (note, &source) in pmi.notes.iter().zip(&ids.notes) {
            let NoteOn::Items(items) = &note.on else {
                continue;
            };
            if known.contains(&source) {
                continue;
            }
            let Some(at) = by_faces.get(&on_faces(shape, items)) else {
                continue;
            };
            let text = note.text();
            if budget
                .take(at.len(), text.len().saturating_mul(at.len()))
                .is_err()
            {
                for &k in at {
                    if let Some((r, _)) = placed.get_mut(k) {
                        r.findings.push(Finding::NotCompared(source));
                    }
                }
                continue;
            }
            let says = |&k: &usize| placed.get(k).and_then(|(r, _)| r.agrees(&text));
            let answers: Vec<_> = at.iter().map(says).collect();
            if answers.contains(&Some(true)) {
                continue;
            }
            for (&k, agrees) in at.iter().zip(answers) {
                if agrees == Some(false)
                    && let Some((r, _)) = placed.get_mut(k)
                {
                    r.findings.push(Finding::Disagreement(source));
                    r.text.push(Indication {
                        source,
                        name: String::new(),
                        text: text.clone(),
                    });
                }
            }
        }
    }
}

/// How many requirements on the same faces each one is compared with, the nearest before it.
const NEAR: usize = 16;

/// Finds two requirements on the same faces that contradict each other. Two methods may well give
/// two values, so only those by one method are compared.
fn compare_requirements(placed: &mut [Placed]) {
    let mut found = Vec::new();
    for at in by_faces(placed).into_values() {
        for (n, &b) in at.iter().enumerate() {
            for &a in at.iter().take(n).rev().take(NEAR) {
                let (Some((x, _)), Some((y, _))) = (placed.get(a), placed.get(b)) else {
                    continue;
                };
                let method = |r: &Requirement| r.method.as_deref().map(joined);
                if x.representation != y.representation
                    && method(x) == method(y)
                    && x.contradicts(y)
                {
                    found.extend([(a, y.link), (b, x.link)]);
                }
            }
        }
    }
    for (k, link) in found {
        if let Some((r, _)) = placed.get_mut(k) {
            r.findings.push(Finding::Disagreement(link));
        }
    }
}

/// Only the rounding of the two unit conversions is allowed here.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 4.0 * f64::EPSILON * a.abs().max(b.abs())
}

fn decimal(text: &str) -> Option<f64> {
    text.parse::<f64>().ok().filter(|v| v.is_finite())
}

/// Whether all agree; one that does not is enough for `Some(false)`, and one that cannot be told,
/// or none at all, leaves the rest uncertain.
fn every(answers: impl IntoIterator<Item = Option<bool>>) -> Option<bool> {
    let (mut any, mut unsure) = (false, false);
    for answer in answers {
        match answer {
            Some(false) => return Some(false),
            Some(true) => any = true,
            None => unsure = true,
        }
    }
    (any && !unsure).then_some(true)
}

/// Compares what a text gives for each parameter with the typed values. Text never supplies a
/// typed value, and a line of it that is not understood leaves the answer open.
fn texture_agrees(all: &[Texture], text: &str, iso: bool) -> Option<bool> {
    let mut lines: Vec<Option<(String, f64)>> = Vec::new();
    if let Ok(Symbol::Surface(symbol)) = Symbol::parse(text) {
        // The symbol carries no unit. Only use the ISO convention when stated, and for heights.
        if !iso {
            return None;
        }
        for line in symbol.values() {
            lines.push(match line {
                // A lay alone says nothing of a value.
                Some(p) if p.name.is_empty() => continue,
                Some(p) if is_height(&p.name) => p.value.map(|v| (p.name, v * 0.001)),
                _ => None,
            });
        }
    } else {
        let written = text.lines().filter(|l| !l.trim().is_empty());
        lines.extend(written.map(parameter_line));
    }
    let mut said = BTreeMap::<String, Vec<f64>>::new();
    let mut unsure = false;
    for line in lines {
        match line {
            Some((name, mm)) => said.entry(name.to_ascii_lowercase()).or_default().push(mm),
            None => unsure = true,
        }
    }
    let answers = said.iter().map(|(name, mm)| {
        let typed = all.iter().find(|t| t.names(name))?;
        typed.is_said(mm)
    });
    every(answers.chain(unsure.then_some(None)))
}

/// `Ra 0.8 µm` and nothing else.
fn parameter_line(line: &str) -> Option<(String, f64)> {
    let mut words = line.split_whitespace();
    let name = words.next()?;
    let value = decimal(words.next()?)?;
    let mm = match words.next()? {
        "mm" => value,
        "\u{b5}m" | "\u{3bc}m" | "um" => value * 0.001,
        _ => return None,
    };
    words.next().is_none().then(|| (name.to_owned(), mm))
}

impl Texture {
    /// Whether it is the parameter `name`.
    fn names(&self, name: &str) -> bool {
        let own = self.parameter.as_deref();
        own.is_some_and(|p| p.trim().eq_ignore_ascii_case(name.trim()))
    }

    /// Compares with the values a text gives this parameter, in mm. One is the upper limit where
    /// no other is said, and says nothing about a separate lower one; two are both limits.
    fn is_said(&self, mm: &[f64]) -> Option<bool> {
        let of = |l: Option<Length>| l.map(|l| l.mm);
        match (mm, of(self.value), of(self.lower), of(self.upper)) {
            (&[said], Some(value), _, None) => Some(same(said, value)),
            (&[said], None, _, Some(upper)) => Some(same(said, upper)),
            (&[said], Some(value), _, Some(upper)) => {
                let (a, b) = (same(said, value), same(said, upper));
                (a == b).then_some(a)
            }
            (&[a, b], None, Some(lower), Some(upper)) => {
                Some(same(a.min(b), lower) && same(a.max(b), upper))
            }
            _ => None,
        }
    }
}

impl Hardness {
    /// Keeps the unit that names the scale. A value and a range may each have one.
    fn of_unit(&mut self, scale: Option<(u64, &str)>, findings: &mut Vec<Finding>) {
        let Some((unit, name)) = scale else {
            return;
        };
        if let Some((_, known)) = &self.unit {
            if joined(known) != joined(name) {
                findings.push(Finding::Disagreement(unit));
            }
        } else {
            self.unit = Some((unit, name.to_owned()));
        }
    }

    /// Compares one line: `60 HRC`, `HRC 60`, or `640 HV 30/20` with the load and the dwell time.
    fn agrees(&self, line: &str) -> Option<bool> {
        let words: Vec<&str> = line.split_whitespace().collect();
        let (value, scale) = match words[..] {
            [value, ref scale @ ..] if let Some(v) = decimal(value) => (v, scale.concat()),
            // In `HV 30` the number may be the load.
            [scale, value] if joined(scale).starts_with("HR") => (decimal(value)?, scale.into()),
            _ => return None,
        };
        let said = Scale::parse(&scale)?;
        let one = said.is(&Scale::parse(self.scale.as_deref()?)?);
        if one == Some(false) {
            return one;
        }
        let equal = match (self.value, self.lower, self.upper) {
            (Some(typed), _, _) => same(value, typed),
            (None, Some(lo), Some(hi)) if value < lo || value > hi => false,
            _ => return None,
        };
        if equal { one } else { Some(false) }
    }
}
