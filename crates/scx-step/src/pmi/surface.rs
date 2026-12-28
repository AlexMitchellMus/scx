// Written for solidcorex. Apache-2.0.
//! Surface texture and hardness stated as data, beside the file's own text.
//!
//! The AP242 representations identify the kind of observation. The subset of explicit item
//! names read here is illustrated in the STEP PMI research notes (issue 938). This is a reader
//! for self-described values, not a writing convention. No symbol supplies a missing field.

use std::collections::BTreeMap;

use scx_p21::exchange::{Instance, Param};
use scx_p21::product::representation_params;

use super::losses::{Room, attributes};
use super::notes::{Budget, described, is_aspect};
use super::{FileItem, Pmi, Reader, RecordIds, Skip, Skipped, Symbol, Why};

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
    /// Original indications, paired with the descriptive item's or semantic note's id.
    pub text: Vec<(u64, String)>,
    /// What could not be established or disagrees.
    pub findings: Vec<Finding>,
}

/// A dimensional texture parameter or a hardness observation.
#[derive(Clone, Debug, PartialEq)]
pub enum Kind {
    /// A named profile parameter such as Ra.
    Texture(Texture),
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
    /// The name of its scale.
    pub scale: Option<String>,
    /// The unit entity and its name, if the number came with a unit.
    pub unit: Option<(u64, String)>,
    /// The depth of the observation.
    pub depth: Option<Length>,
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
    /// An item of unknown role, unreadable value or wrong units.
    Unread(u64),
    /// A second item states the same field. The first is retained.
    Duplicate(u64),
    /// No usable value, or no parameter for a texture value.
    Incomplete,
    /// A lower limit greater than the upper limit.
    ReversedLimits,
    /// No scale or a scale this reader does not know.
    UnknownScale,
    /// An indication contradicts the typed value, or two stated scales differ.
    Disagreement(u64),
    /// The indication cannot be compared to the typed value.
    NotCompared(u64),
}

const TEXTURE: &str = "SURFACE_TEXTURE_REPRESENTATION";
const HARDNESS: &str = "HARDNESS_REPRESENTATION";

/// Surface observations belong to PMI, even if a property also carries user attributes.
pub(crate) fn is_surface(e: &Instance) -> bool {
    e.has(TEXTURE) || e.has(HARDNESS)
}

fn known_scale(name: &str) -> bool {
    ["HRA", "HRB", "HRC", "HV", "HBW", "HK"]
        .iter()
        .any(|s| name.trim().eq_ignore_ascii_case(s))
}

/// A dimensionless reading and, if its unit names the scale, the unit and its name.
type Reading<'a> = (f64, Option<(u64, &'a str)>);

type Parts = BTreeMap<u64, (Pmi<FileItem>, RecordIds)>;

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
        let mut notes = BTreeMap::<u64, Vec<u64>>::new();
        for (id, aspect) in self.note_properties() {
            if let Some(aspect) = aspect {
                notes.entry(aspect).or_default().push(id);
            }
        }
        let mut links = self.gather_notes(BTreeMap::new());
        let mut unbound = Vec::new();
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
                (true, false) => Kind::Texture(Texture::default()),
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
                leave(why);
                continue;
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
            match self.surface_faces(aspect, room) {
                Ok((shape, faces)) => {
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.surfaces.push(Surface { faces, requirement });
                    ids.surfaces.push(link);
                }
                Err(why) => {
                    leave(why);
                    unbound.push(requirement);
                }
            }
        }
        unbound
    }

    fn indication(
        &self,
        id: u64,
        reps: &[u64],
        budget: &mut Budget,
        data: &mut Requirement,
    ) -> Why<()> {
        budget.take(1 + reps.len(), 0)?;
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
                    data.text.push((id, text.to_owned()));
                }
            }
        }
        Ok(())
    }

    fn surface_faces(&self, aspect: Option<u64>, room: &mut Room) -> Why<(u64, Vec<FileItem>)> {
        let aspect = aspect.ok_or(Skip::Broken)?;
        let shape = self
            .shape(aspect)
            .filter(|&s| self.is_part_shape(s))
            .ok_or(Skip::Broken)?;
        if !is_aspect(self.get(aspect)?) {
            return Err(Skip::Broken);
        }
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
                Kind::Texture(t) => {
                    let slot = match role.as_str() {
                        "lower limit" => Some(&mut t.lower),
                        "upper limit" => Some(&mut t.upper),
                        "value" | "texture value" => Some(&mut t.value),
                        _ => None,
                    };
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
                    let Some((number, scale)) = self.hardness_number(id, e) else {
                        findings.push(Finding::Unread(id));
                        continue;
                    };
                    if h.value.is_none()
                        && let Some((unit, name)) = scale
                    {
                        h.unit = Some((unit, name.to_owned()));
                    }
                    set(&mut h.value, number, id, findings);
                }
                Kind::Hardness(_) => findings.push(Finding::Unread(id)),
            }
        }
        Ok(())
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
            let name = self
                .find(unit)?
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
            ("method" | "measuring method" | "measurement method", _) => &mut self.method,
            ("standard" | "indication standard", _) => &mut self.standard,
            ("edition", _) => &mut self.edition,
            ("parameter" | "texture parameter", Kind::Texture(t)) => &mut t.parameter,
            ("scale" | "hardness scale", Kind::Hardness(h)) => &mut h.scale,
            _ => {
                self.text.push((id, text.to_owned()));
                return;
            }
        };
        if text.trim().is_empty() {
            self.findings.push(Finding::Unread(id));
        } else {
            set(slot, text.to_owned(), id, &mut self.findings);
        }
    }

    fn check(&mut self) {
        match &mut self.kind {
            Kind::Texture(t) => {
                if t.parameter.is_none()
                    || (t.value.is_none() && t.upper.is_none() && t.lower.is_none())
                {
                    self.findings.push(Finding::Incomplete);
                }
                if let (Some(lo), Some(hi)) = (t.lower, t.upper)
                    && lo.mm > hi.mm
                {
                    self.findings.push(Finding::ReversedLimits);
                }
            }
            Kind::Hardness(h) => {
                if h.value.is_none() {
                    self.findings.push(Finding::Incomplete);
                }
                if let Some((unit, name)) = &h.unit {
                    let scale = h.scale.get_or_insert_with(|| name.clone());
                    if !scale.trim().eq_ignore_ascii_case(name.trim()) {
                        self.findings.push(Finding::Disagreement(*unit));
                    }
                }
                let scale = h.scale.as_deref().unwrap_or("").trim();
                if !known_scale(scale) {
                    self.findings.push(Finding::UnknownScale);
                }
            }
        }
        // The SRF symbol carries no unit. Only use the ISO convention when stated.
        let standard = self.standard.as_deref().map_or("", str::trim);
        let iso = ["ISO 21920-1", "ISO 1302"]
            .iter()
            .any(|s| standard.eq_ignore_ascii_case(s));
        for (source, text) in &self.text {
            let agrees = match &self.kind {
                Kind::Texture(t) => t.agrees(text, iso),
                Kind::Hardness(h) => h.agrees(text),
            };
            match agrees {
                Some(true) => (),
                Some(false) => self.findings.push(Finding::Disagreement(*source)),
                None => self.findings.push(Finding::NotCompared(*source)),
            }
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

impl Texture {
    /// Compare only a value of this parameter. An indication of the upper value says
    /// nothing about a separate lower limit. Text never supplies a typed value.
    fn agrees(&self, text: &str, iso: bool) -> Option<bool> {
        let parameter = self.parameter.as_deref()?.trim();
        let expected = self.value.or(self.upper)?.mm;
        if iso && let Ok(Symbol::Surface(symbol)) = Symbol::parse(text) {
            // Profile heights in the ISO notation are in micrometres (see symbol::Parameter).
            let mut matching = symbol
                .values()
                .into_iter()
                .flatten()
                .filter(|p| p.name.eq_ignore_ascii_case(parameter))
                .filter_map(|p| p.value);
            let first = matching.next()?;
            return matching
                .next()
                .is_none()
                .then(|| same(first * 0.001, expected));
        }
        let mut words = text.split_whitespace();
        if !words.next()?.eq_ignore_ascii_case(parameter) {
            return None;
        }
        let value = decimal(words.next()?)?;
        let mm = match words.next()? {
            "mm" => value,
            "µm" | "μm" | "um" => value * 0.001,
            _ => return None,
        };
        words.next().is_none().then(|| same(mm, expected))
    }
}

impl Hardness {
    fn agrees(&self, text: &str) -> Option<bool> {
        let mut words = text.split_whitespace();
        let (one, two) = (words.next()?, words.next()?);
        let (value, scale) = if let Some(v) = decimal(one) {
            (v, two)
        } else {
            (decimal(two)?, one)
        };
        let expected = self.scale.as_deref()?.trim();
        if words.next().is_some() || !known_scale(scale) || !known_scale(expected) {
            return None;
        }
        Some(scale.eq_ignore_ascii_case(expected) && same(value, self.value?))
    }
}
