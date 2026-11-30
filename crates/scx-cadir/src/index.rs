// Written for solidcorex. Apache-2.0.
//! The model's ids, each kind's indexed once (one hash per entity), so every reference is
//! resolved in constant expected time and the read stays linear in the model.

use std::collections::HashMap;

use crate::Model;
use crate::cause::Cause;
use crate::key::Kind;

/// One kind's ids: the index of the entity with each, or `None` where the model repeats it.
type Ids<'m> = HashMap<&'m str, Option<usize>>;

fn ids<'m, T>(list: &'m [T], id: impl Fn(&'m T) -> &'m str) -> Ids<'m> {
    let mut m = HashMap::with_capacity(list.len());
    for (i, e) in list.iter().enumerate() {
        m.entry(id(e)).and_modify(|v| *v = None).or_insert(Some(i));
    }
    m
}

/// Every kind's ids.
pub(crate) struct Index<'m> {
    by: [Ids<'m>; 10],
}

impl<'m> Index<'m> {
    pub(crate) fn new(m: &'m Model) -> Self {
        Self {
            by: [
                ids(&m.bodies, |e| &e.id),
                ids(&m.regions, |e| &e.id),
                ids(&m.shells, |e| &e.id),
                ids(&m.faces, |e| &e.id),
                ids(&m.loops, |e| &e.id),
                ids(&m.coedges, |e| &e.id),
                ids(&m.edges, |e| &e.id),
                ids(&m.vertices, |e| &e.id),
                ids(&m.curves, |e| &e.id),
                ids(&m.surfaces, |e| &e.id),
            ],
        }
    }

    /// The index of the `kind` entity with `id`.
    pub(crate) fn get(&self, kind: Kind, id: &str) -> Result<usize, Cause> {
        match self.by.get(kind as usize).and_then(|m| m.get(id)) {
            Some(Some(i)) => Ok(*i),
            Some(None) => Err(Cause::Ambiguous {
                kind,
                id: id.to_owned(),
            }),
            None => Err(Cause::Missing {
                kind,
                id: id.to_owned(),
            }),
        }
    }
}
