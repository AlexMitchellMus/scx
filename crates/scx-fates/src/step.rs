// Written for solidcorex. Apache-2.0.
//! One edit of a history: its [`Changes`], and what each entity it started with became, found
//! once when the step is made.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Changes, Entity, EntityChanges, Origin, Tracked};

use crate::{Fate, Roles};

/// One edit in a [`History`](crate::History): the [`Changes`] its operation returned.
///
/// Only the `Changes` are kept as given; what follows from them (each entity's heirs) is
/// found once here, so a walk through many steps reads each step in logarithmic time and
/// nothing is stored twice.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Step {
    changes: Changes,
    /// For each entity the edit started with whose heirs are not just itself: the entities
    /// of its own kind it lives on in, ascending. Empty for one deleted outright.
    heirs: BTreeMap<Entity, Vec<Entity>>,
    /// The parts the faces it made play, when a maker made it.
    roles: Option<Roles>,
}

impl Step {
    /// The step that made `changes`.
    #[must_use]
    pub fn new(changes: Changes) -> Self {
        let mut heirs = BTreeMap::new();
        index(&changes.faces, &mut heirs);
        index(&changes.edges, &mut heirs);
        index(&changes.vertices, &mut heirs);
        Self {
            changes,
            heirs,
            roles: None,
        }
    }

    /// The step with the roles of the faces it made recorded.
    #[must_use]
    pub fn with_roles(mut self, roles: Roles) -> Self {
        self.roles = Some(roles);
        self
    }

    /// The roles recorded with the step, if any.
    #[must_use]
    pub const fn roles(&self) -> Option<&Roles> {
        self.roles.as_ref()
    }

    /// What the edit changed.
    #[must_use]
    pub const fn changes(&self) -> &Changes {
        &self.changes
    }

    /// What the edit changed, by value.
    #[must_use]
    pub fn into_changes(self) -> Changes {
        self.changes
    }

    /// Whether the edit made `e`.
    pub(crate) fn made(&self, e: Entity) -> bool {
        match e {
            Entity::Face(f) => self.changes.faces.origins(f).is_some(),
            Entity::Edge(x) => self.changes.edges.origins(x).is_some(),
            Entity::Vertex(v) => self.changes.vertices.origins(v).is_some(),
            Entity::Region(_) | Entity::Shell(_) => false,
        }
    }

    /// Whether `e`, an entity the edit started with, is gone after it.
    pub(crate) fn gone(&self, e: Entity) -> bool {
        self.heirs.get(&e).is_some_and(|h| !h.contains(&e))
    }

    /// The entities of its kind that `e`, which the edit started with, lives on in, added to
    /// `out`.
    pub(crate) fn heirs_into(&self, e: Entity, out: &mut BTreeSet<Entity>) {
        match self.heirs.get(&e) {
            Some(h) => out.extend(h.iter().copied()),
            None => {
                out.insert(e);
            }
        }
    }

    /// Where `e`, an entity of the edit's result, came from, in the terms of the body the
    /// edit started with: a new entity's origins; a kept one itself, the entities it
    /// absorbed and what the new entities merged into it came from.
    pub(crate) fn back(&self, e: Entity) -> Vec<Origin> {
        match e {
            Entity::Face(f) => back(&self.changes.faces, f),
            Entity::Edge(x) => back(&self.changes.edges, x),
            Entity::Vertex(v) => back(&self.changes.vertices, v),
            Entity::Region(_) | Entity::Shell(_) => vec![Origin::Free],
        }
    }

    /// What became of `id`, an entity the edit started with.
    pub(crate) fn fate<I: Tracked>(&self, id: I) -> Fate<I> {
        let e: Entity = id.into();
        let (split, touch) = match e {
            Entity::Face(f) => (pieces(&self.changes.faces, f), self.changes.faces.touch(f)),
            Entity::Edge(x) => (pieces(&self.changes.edges, x), self.changes.edges.touch(x)),
            Entity::Vertex(v) => (
                pieces(&self.changes.vertices, v),
                self.changes.vertices.touch(v),
            ),
            Entity::Region(_) | Entity::Shell(_) => (None, None),
        };
        let kept = || touch.map_or(Fate::Kept, Fate::Modified);
        if let Some(p) = split {
            return Fate::Split(p.into_iter().filter_map(I::of).collect());
        }
        let Some(heirs) = self.heirs.get(&e) else {
            return kept();
        };
        let heirs: Vec<I> = heirs.iter().copied().filter_map(I::of).collect();
        match heirs.as_slice() {
            [] => Fate::Deleted,
            [one] if *one == id => kept(),
            [one] => Fate::Merged { into: *one },
            _ => Fate::Split(heirs),
        }
    }
}

/// The pieces of `from`'s split, as entities, in the split's order.
fn pieces<I: Tracked>(k: &EntityChanges<I>, from: I) -> Option<Vec<Entity>> {
    k.split_of(from)
        .map(|s| s.pieces.iter().map(|&p| p.into()).collect())
}

/// One kind's heirs, added to `heirs`.
fn index<I: Tracked>(k: &EntityChanges<I>, heirs: &mut BTreeMap<Entity, Vec<Entity>>) {
    let mut named: BTreeMap<I, Vec<I>> = BTreeMap::new();
    let mut gone: BTreeSet<I> = k.removed.iter().copied().collect();
    for &r in &k.removed {
        named.entry(r).or_default();
    }
    for m in &k.merged {
        for &a in &m.absorbed {
            named.entry(a).or_default().push(m.survivor);
            gone.insert(a);
        }
        for x in m.taken.iter().filter_map(|o| I::of(o.part_of()?)) {
            named.entry(x).or_default().push(m.survivor);
        }
    }
    for (y, origins) in &k.created {
        for x in origins.iter().filter_map(|o| I::of(o.part_of()?)) {
            named.entry(x).or_default().push(*y);
        }
    }
    for (x, mut to) in named {
        if !gone.contains(&x) {
            to.push(x);
        }
        to.sort_unstable();
        to.dedup();
        heirs.insert(x.into(), to.into_iter().map(Into::into).collect());
    }
}

/// [`Step::back`] for one kind.
fn back<I: Tracked>(k: &EntityChanges<I>, id: I) -> Vec<Origin> {
    if let Some(o) = k.origins(id) {
        return o.as_slice().to_vec();
    }
    let mut own = vec![id.origin()];
    if let Ok(at) = k.merged.binary_search_by(|m| m.survivor.cmp(&id))
        && let Some(m) = k.merged.get(at)
    {
        own.extend(m.absorbed.iter().map(|a| a.origin()));
        own.extend(m.taken.iter().copied());
    }
    own
}
