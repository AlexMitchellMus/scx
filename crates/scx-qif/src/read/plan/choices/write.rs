// Written for solidcorex. Apache-2.0.
//! Edit the checked source by element position. Never substitute by spelling:
//! two occurrences of the very same number can have different owners.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Write};

use quick_xml::{Reader, events::Event};

use super::{At, PlanFile, Reference, UnreadPlanForm, id};

/// How much of a plan file to write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlanScope {
    /// Keep all definitions, used or not.
    WholeDocument,
    /// The plan and its local dependencies in the supported subset.
    Dependencies,
}

/// Why the requested edit or selection could not be made.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlanWriteError {
    /// No such method in this file.
    Method(u32),
    /// No such fixture in this file.
    Fixture(u32),
    /// No local resource at this position in the method's list.
    Choice(usize),
    /// A dependency needed for the selection was not found.
    Missing(u32),
    /// Cannot safely select dependencies through this form.
    Unsupported(String),
    /// The source does not have the expected list or identifier structure.
    Structure,
}

impl fmt::Display for PlanWriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Method(n) => write!(f, "no local method {n}"),
            Self::Fixture(n) => write!(f, "no local fixture {n}"),
            Self::Choice(n) => write!(f, "no local resource at index {n}"),
            Self::Missing(n) => write!(f, "missing local dependency {n}"),
            Self::Unsupported(name) => write!(f, "cannot select dependencies through {name}"),
            Self::Structure => f.write_str("unexpected QIF list or identifier structure"),
        }
    }
}

impl std::error::Error for PlanWriteError {}

type Error = PlanWriteError;
type Changes = BTreeMap<usize, Change>;

enum Change {
    Remove,
    Attribute(&'static str, usize),
    Resource(u32),
}

impl PlanFile<'_> {
    /// Change one local fixture in a method's chosen list (zero-based).
    /// The action's preferences and the other methods do not change.
    ///
    /// # Errors
    ///
    /// [`PlanWriteError`] if the method, list entry or either fixture is absent or external.
    pub fn set_fixture(&mut self, method: u32, index: usize, fixture: u32) -> Result<(), Error> {
        let c = &mut self.choices;
        let entry = c
            .methods
            .get_mut(&method)
            .ok_or(Error::Method(method))?
            .chosen_resources
            .get_mut(index)
            .filter(|r| r.document.is_none())
            .ok_or(Error::Choice(index))?;
        for key in [entry.id, fixture] {
            if c.resources.get(&key).is_none_or(|form| form != "Fixture") {
                return Err(Error::Fixture(key));
            }
        }
        entry.id = fixture;
        Ok(())
    }

    /// Write the current choices to UTF-8. Whole-document output preserves
    /// untouched XML. Selection supports specified measurements with local
    /// characteristic items, methods and fixtures. A characteristic group
    /// can stay only if all its members are selected. External rule documents
    /// remain the caller's responsibility. This never updates signatures.
    ///
    /// # Errors
    ///
    /// [`PlanWriteError`] for an unsupported dependency, a missing local target
    /// or an unexpected source structure.
    pub fn write(&self, scope: PlanScope) -> Result<String, Error> {
        let root = self.tree.root();
        let mut changes = Changes::new();
        if scope == PlanScope::Dependencies {
            self.select(root, &mut changes)?;
        }
        for method in root
            .child("Plan")
            .and_then(|p| p.child("ActionMethods"))
            .into_iter()
            .flat_map(At::children)
        {
            let key = method.number().ok_or(Error::Structure)?;
            let choices = self.choices.methods.get(&key).ok_or(Error::Method(key))?;
            let entries = method
                .child("ChosenResourceIds")
                .into_iter()
                .flat_map(At::children);
            for (at, target) in entries.zip(&choices.chosen_resources) {
                if target.document.is_none() && id(at.text()) != Some(target.id) {
                    changes.insert(at.offset(), Change::Resource(target.id));
                }
            }
        }
        if !changes.is_empty() && root.child("Signature").is_some() {
            return Err(Error::Unsupported("Signature".to_owned()));
        }
        apply(self.tree.text(), changes)
    }

    fn select(&self, root: At<'_, '_>, changes: &mut Changes) -> Result<(), Error> {
        for form in &self.unread {
            let name = match form {
                // Feature rules do not reference resources. Check their
                // enclosing section below, since DME selection rules can.
                UnreadPlanForm::Rule(..) => continue,
                UnreadPlanForm::Method(_, name)
                | UnreadPlanForm::Resource(_, name)
                | UnreadPlanForm::Step(name) => name,
            };
            return Err(Error::Unsupported(name.clone()));
        }
        let plan = root.child("Plan").ok_or(Error::Structure)?;
        let c = &self.choices;
        let mut methods = BTreeSet::new();
        let mut fixtures = BTreeSet::new();
        let mut items = BTreeSet::new();
        for action in &c.actions {
            for r in action.preferred_method.iter().chain(&action.alternatives) {
                methods.insert(local(r)?);
            }
            for r in &action.preferred_resources {
                fixtures.insert(local(r)?);
            }
            for r in &action.characteristics {
                items.insert(local(r)?);
            }
        }
        for key in &methods {
            let method = c.methods.get(key).ok_or(Error::Method(*key))?;
            for r in &method.chosen_resources {
                fixtures.insert(local(r)?);
            }
        }
        for section in root.children() {
            match section.name() {
                "QPId"
                | "Version"
                | "Header"
                | "FileUnits"
                | "Plan"
                | "MeasurementResources"
                | "StandardsDefinitions" => {}
                "Characteristics" => check_groups(section, &items)?,
                "Rules" => {
                    let instance = self.rules.as_ref().and_then(|r| r.instance.as_ref());
                    if !c
                        .rules_used
                        .iter()
                        .chain(&c.rules_to_use)
                        .any(|r| Some(&r.item) == instance)
                    {
                        changes.insert(section.offset(), Change::Remove);
                    } else if let Some(other) = section
                        .children()
                        .find(|r| !matches!(r.name(), "Version" | "RulesUnits" | "FeatureRules"))
                    {
                        return Err(Error::Unsupported(other.name().to_owned()));
                    }
                }
                other => return Err(Error::Unsupported(other.to_owned())),
            }
        }
        keep(plan.child("ActionMethods"), methods, changes)?;
        let resources = root.child("MeasurementResources");
        if let Some(section) = resources
            && fixtures.is_empty()
        {
            changes.insert(section.offset(), Change::Remove);
        } else {
            keep(
                resources.and_then(|r| r.child("Fixtures")),
                fixtures,
                changes,
            )?;
        }
        let chars = root.child("Characteristics");
        let group = |name| chars.and_then(|at| at.child(name));
        let item_group = group("CharacteristicItems");
        let nominal_group = group("CharacteristicNominals");
        let nominals = targets(item_group, &items, "CharacteristicNominalId")?;
        let definitions = targets(nominal_group, &nominals, "CharacteristicDefinitionId")?;
        keep(item_group, items, changes)?;
        keep(nominal_group, nominals, changes)?;
        keep(group("CharacteristicDefinitions"), definitions, changes)?;

        let mut standards = BTreeSet::new();
        visit_kept(root, changes, |e| {
            if matches!(e.name(), "FormalStandardId" | "StandardId") {
                standards.insert(id(e.text()).ok_or(Error::Structure)?);
            }
            if e.given("xId").is_some() || e.name() == "SizeCharacteristicDefinitionId" {
                return Err(Error::Unsupported(e.name().to_owned()));
            }
            Ok(())
        })?;
        keep(root.child("StandardsDefinitions"), standards, changes)?;
        let mut highest = 0;
        visit_kept(root, changes, |e| {
            highest = highest.max(e.number().unwrap_or_default());
            Ok(())
        })?;
        if root.given("idMax").and_then(id) != Some(highest) {
            changes.insert(root.offset(), Change::Attribute("idMax", highest as usize));
        }
        Ok(())
    }
}

// A removed definition can itself have numbered children. Only count a
// number or a dependency if all its ancestors survived the selection.
fn visit_kept(
    root: At<'_, '_>,
    changes: &Changes,
    mut visit: impl FnMut(At<'_, '_>) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut pending = vec![root];
    while let Some(at) = pending.pop() {
        if !matches!(changes.get(&at.offset()), Some(Change::Remove)) {
            visit(at)?;
            pending.extend(at.children());
        }
    }
    Ok(())
}

fn keep(
    group: Option<At<'_, '_>>,
    mut wanted: BTreeSet<u32>,
    changes: &mut Changes,
) -> Result<(), Error> {
    let count = wanted.len();
    if let Some(group) = group {
        if count == 0 {
            changes.insert(group.offset(), Change::Remove);
            return Ok(());
        }
        for entry in group.children() {
            let n = entry.number().ok_or(Error::Structure)?;
            if !wanted.remove(&n) {
                changes.insert(entry.offset(), Change::Remove);
            }
        }
        if group.given("n").and_then(id).map(|n| n as usize) != Some(count) {
            changes.insert(group.offset(), Change::Attribute("n", count));
        }
    }
    if let Some(n) = wanted.first() {
        return Err(Error::Missing(*n));
    }
    Ok(())
}

// Groups are retained intact. Sharing a nominal with a selected item does
// not keep another item alive, and trimming a group would change its meaning.
fn check_groups(chars: At<'_, '_>, items: &BTreeSet<u32>) -> Result<(), Error> {
    for group in chars
        .children()
        .filter(|c| c.name() == "CharacteristicGroups")
        .flat_map(At::children)
    {
        let members = group
            .only("CharacteristicItemIds")
            .map_err(|_| Error::Structure)?
            .ok_or(Error::Structure)?;
        for member in members.children() {
            let item = id(member.text()).ok_or(Error::Structure)?;
            if member.given("xId").is_some() || !items.contains(&item) {
                return Err(Error::Unsupported(group.name().to_owned()));
            }
        }
    }
    Ok(())
}

fn local(r: &Reference) -> Result<u32, Error> {
    if r.document.is_some() {
        return Err(Error::Unsupported("xId".to_owned()));
    }
    Ok(r.id)
}

fn targets(
    group: Option<At<'_, '_>>,
    wanted: &BTreeSet<u32>,
    link: &str,
) -> Result<BTreeSet<u32>, Error> {
    let mut ids = BTreeSet::new();
    for entry in group.into_iter().flat_map(At::children) {
        if entry.number().is_some_and(|n| wanted.contains(&n)) {
            let target = entry.child(link).ok_or(Error::Structure)?;
            if target.given("xId").is_some() || target.given("asmPathId").is_some() {
                return Err(Error::Unsupported(link.to_owned()));
            }
            ids.insert(id(target.text()).ok_or(Error::Structure)?);
        }
    }
    Ok(ids)
}

// Offsets come only from the bounded, namespace-aware reader. Consume each
// changed element once. Removing a collection subsumes all changes inside it.
fn apply(text: &str, changes: Changes) -> Result<String, Error> {
    let mut out = String::new();
    let mut cursor = 0;
    for (start, change) in changes {
        if start < cursor {
            continue;
        }
        out.push_str(text.get(cursor..start).ok_or(Error::Structure)?);
        let mut reader = Reader::from_str(text.get(start..).ok_or(Error::Structure)?);
        let event = reader.read_event().map_err(|_| Error::Structure)?;
        let empty = matches!(event, Event::Empty(_));
        let (Event::Start(tag) | Event::Empty(tag)) = event else {
            return Err(Error::Structure);
        };
        let name = tag.name().into_inner();
        match change {
            Change::Remove => {
                if !empty {
                    reader
                        .read_to_end(tag.name())
                        .map_err(|_| Error::Structure)?;
                }
            }
            Change::Resource(n) => {
                reader
                    .read_to_end(tag.name())
                    .map_err(|_| Error::Structure)?;
                let open = &*tag;
                write!(out, "<{open}>{n}</{name}>").map_err(|_| Error::Structure)?;
            }
            Change::Attribute(key, n) => {
                out.push('<');
                out.push_str(name);
                for attr in tag.attributes() {
                    let attr = attr.map_err(|_| Error::Structure)?;
                    let k = attr.key.into_inner();
                    if k != key {
                        let v = attr.value;
                        write!(out, " {k}=\"{}\"", v.replace('"', "&quot;"))
                            .map_err(|_| Error::Structure)?;
                    }
                }
                write!(out, " {key}=\"{n}\">").map_err(|_| Error::Structure)?;
            }
        }
        cursor = start + usize::try_from(reader.buffer_position()).map_err(|_| Error::Structure)?;
    }
    out.push_str(text.get(cursor..).ok_or(Error::Structure)?);
    Ok(out)
}
