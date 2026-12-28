// Written for solidcorex.
//! Entity links across Part 21 exchanges (§9 ANCHOR and §10 REFERENCE).
//!
//! [`anchors`] and [`references`] read the sections without binding them. [`Resolver`]
//! follows a local reference through the exchanges the caller supplies. Document keys
//! and fragments match exactly, with no path handling, URI decoding or I/O.
//! An empty document in `<#name>` means the exchange containing the reference.
//!
//! The original sections stay on the exchange for writing. This view concerns entity
//! names (`#n`). It leaves value names (`@n`) and signatures alone. Only an anchor
//! whose entire item is a single `#n` can supply an entity. Tags after the item
//! (`<tip>=#42{unit:'mm'};`) don't change what it names, and are not listed here.
//!
//! ```
//! use std::collections::BTreeMap;
//! use scx_p21::{Exchange, links::Resolver};
//!
//! fn target_id(caller: &Exchange, part: &Exchange) -> Option<u64> {
//!     let files = BTreeMap::from([("root.stp", caller), ("part.stp", part)]);
//!     let resolver = Resolver::new(files);
//!     // For #91=<part.stp#tip>, look up <tip> in part.stp alone.
//!     resolver.resolve("root.stp", 91).ok().map(|target| target.id)
//! }
//! ```

use std::collections::{BTreeMap, BTreeSet};

use crate::{Exchange, Instance};

/// A name exported by an ANCHOR section.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Anchor<'a> {
    /// Text between the angle brackets.
    pub name: &'a str,
    /// The local entity name, or `None` for an item other than a single entity name.
    pub id: Option<u64>,
}

/// An entity name supplied by a REFERENCE section.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Reference<'a> {
    /// Local name on the left of the equals sign.
    pub id: u64,
    /// Text before the fragment separator.
    pub document: &'a str,
    /// Text after the separator, if present.
    pub fragment: Option<&'a str>,
}

/// The exchange and local DATA instance at the end of a reference chain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Target<'a> {
    /// Key in the caller's map.
    pub document: &'a str,
    /// Id within that exchange.
    pub id: u64,
    /// The instance in that exchange, without copying or renumbering it.
    pub instance: &'a Instance,
}

/// Why one reference could not be bound. Other references can still be resolved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Finding<'a> {
    /// The id the caller asked about.
    pub source: u64,
    /// The exchange at the failed step.
    pub document: &'a str,
    /// Local id at that step.
    pub id: u64,
    /// What stopped the search.
    pub problem: Problem<'a>,
}

/// A failure to resolve an entity link.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Problem<'a> {
    /// This document key was not supplied.
    MissingDocument(&'a str),
    /// The resource has no non-empty fragment naming an anchor.
    MissingFragment,
    /// No anchor with this name.
    MissingAnchor(&'a str),
    /// More than one anchor with this name, even if they agree.
    RepeatedAnchor(&'a str),
    /// The anchor does not identify a single entity.
    NotEntity(&'a str),
    /// No such local name.
    MissingInstance,
    /// A REFERENCE id is defined twice or also names a DATA instance. (Of an id that two
    /// DATA sections define, the instance is the first, as [`Exchange::get`] finds it.)
    RepeatedId,
    /// This reference has already been followed in this search. A cycle of more than
    /// [`MAX_HOPS`] references is [`Self::TooDeep`].
    Cycle,
    /// Following another reference would exceed [`MAX_HOPS`].
    TooDeep,
}

/// Maximum number of REFERENCE entries followed by one [`Resolver::resolve`].
pub const MAX_HOPS: usize = 64;

/// Index of exchanges supplied by the caller. Build once for any number of lookups.
pub struct Resolver<'a> {
    documents: BTreeMap<&'a str, Document<'a>>,
}

struct Document<'a> {
    exchange: &'a Exchange,
    // None marks a repeated key. Never choose a winner according to file order.
    anchors: BTreeMap<&'a str, Option<Anchor<'a>>>,
    references: BTreeMap<u64, Option<Reference<'a>>>,
}

fn index<K: Ord, V>(entries: impl Iterator<Item = (K, V)>) -> BTreeMap<K, Option<V>> {
    let mut by_key = BTreeMap::new();
    for (key, entry) in entries {
        by_key
            .entry(key)
            .and_modify(|v| *v = None)
            .or_insert(Some(entry));
    }
    by_key
}

impl<'a> Resolver<'a> {
    /// Index the names within each exchange separately.
    pub fn new(exchanges: BTreeMap<&'a str, &'a Exchange>) -> Self {
        let documents = exchanges
            .into_iter()
            .map(|(key, exchange)| {
                let doc = Document {
                    exchange,
                    anchors: index(anchors(exchange).map(|a| (a.name, a))),
                    references: index(references(exchange).map(|r| (r.id, r))),
                };
                (key, doc)
            })
            .collect();
        Self { documents }
    }

    /// Look up an entity by its local id. Follow references iteratively, including
    /// an anchor that names another reference. A DATA id is local to its exchange.
    pub fn resolve<'s>(
        &'s self,
        document: &'s str,
        source: u64,
    ) -> Result<Target<'a>, Finding<'s>> {
        let mut seen = BTreeSet::new();
        let mut id = source;
        let (mut key, mut doc) = self.documents.get_key_value(document).ok_or(Finding {
            source,
            document,
            id,
            problem: Problem::MissingDocument(document),
        })?;
        loop {
            let finding = |problem| Finding {
                source,
                document: key,
                id,
                problem,
            };
            let instance = doc.exchange.get(id);
            let Some(reference) = doc.references.get(&id) else {
                return instance
                    .map(|instance| Target {
                        document: key,
                        id,
                        instance,
                    })
                    .ok_or_else(|| finding(Problem::MissingInstance));
            };
            let (Some(reference), None) = (reference, instance) else {
                return Err(finding(Problem::RepeatedId));
            };
            if !seen.insert((key, id)) {
                return Err(finding(Problem::Cycle));
            }
            if seen.len() > MAX_HOPS {
                return Err(finding(Problem::TooDeep));
            }
            let target = if reference.document.is_empty() {
                *key
            } else {
                reference.document
            };
            let (next_key, next) = self
                .documents
                .get_key_value(target)
                .ok_or_else(|| finding(Problem::MissingDocument(target)))?;
            let name = reference
                .fragment
                .filter(|s| !s.is_empty())
                .ok_or_else(|| finding(Problem::MissingFragment))?;
            let anchor = next
                .anchors
                .get(name)
                .ok_or_else(|| finding(Problem::MissingAnchor(name)))?
                .ok_or_else(|| finding(Problem::RepeatedAnchor(name)))?;
            id = anchor.id.ok_or_else(|| finding(Problem::NotEntity(name)))?;
            key = next_key;
            doc = next;
        }
    }
}

/// Named anchors in file order, including repeated names.
pub fn anchors(exchange: &Exchange) -> impl Iterator<Item = Anchor<'_>> {
    entries(exchange.anchor.as_deref().unwrap_or_default()).filter_map(|(left, right)| {
        let Token::Resource(name) = left else {
            return None;
        };
        let id = if let Token::Id(id) = right {
            Some(id)
        } else {
            None
        };
        Some(Anchor { name, id })
    })
}

/// Entity references in file order, before any lookup.
pub fn references(exchange: &Exchange) -> impl Iterator<Item = Reference<'_>> {
    entries(exchange.reference.as_deref().unwrap_or_default()).filter_map(|(left, right)| {
        let (Token::Id(id), Token::Resource(resource)) = (left, right) else {
            return None;
        };
        let (document, fragment) = resource
            .split_once('#')
            .map_or((resource, None), |(doc, name)| (doc, Some(name)));
        Some(Reference {
            id,
            document,
            fragment,
        })
    })
}

#[derive(Clone, Copy)]
enum Token<'a> {
    Resource(&'a str),
    Id(u64),
    Equals,
    /// `{`, which begins a tag.
    Open,
    /// `}`, which ends it.
    Close,
    End,
    Other,
}

/// Read whole assignments only. A compound value must never bind to its first #id.
/// Tags (`{name:value}`, §9) may follow the value; they hold no tag themselves.
fn entries(mut text: &str) -> impl Iterator<Item = (Token<'_>, Token<'_>)> {
    core::iter::from_fn(move || {
        loop {
            let mut fields = [Token::Other; 3];
            let mut slots = fields.iter_mut();
            let mut extra = false;
            let mut in_tag = false;
            loop {
                let t = token(&mut text)?;
                if matches!(t, Token::End) {
                    break;
                }
                if let Some(slot) = slots.next() {
                    *slot = t;
                    continue;
                }
                match (in_tag, t) {
                    (false, Token::Open) => in_tag = true,
                    (true, Token::Close) => in_tag = false,
                    (true, Token::Open) | (false, _) => extra = true,
                    (true, _) => {}
                }
            }
            if let [key, Token::Equals, value] = fields {
                let whole = !extra && !in_tag;
                return Some((key, if whole { value } else { Token::Other }));
            }
        }
    })
}

/// Skip comments and consume quoted text as a unit, including semicolons and
/// doubled apostrophes (two adjacent quoted spans). As in the exchange reader,
/// `<...>` is one resource.
fn token<'a>(text: &mut &'a str) -> Option<Token<'a>> {
    loop {
        *text = text.trim_ascii_start();
        if let Some(comment) = text.strip_prefix("/*") {
            *text = comment.split_once("*/")?.1;
        } else {
            break;
        }
    }
    let c = text.chars().next()?;
    *text = text.get(c.len_utf8()..)?;
    Some(match c {
        '=' => Token::Equals,
        '{' => Token::Open,
        '}' => Token::Close,
        ';' => Token::End,
        '<' => {
            let (name, rest) = text.split_once('>')?;
            *text = rest;
            Token::Resource(name)
        }
        '#' => {
            let rest = text.trim_start_matches(|c: char| c.is_ascii_digit());
            let digits = text.get(..text.len() - rest.len())?;
            *text = rest;
            digits.parse().map_or(Token::Other, Token::Id)
        }
        '\'' | '"' => {
            *text = text.split_once(c)?.1;
            Token::Other
        }
        _ => Token::Other,
    })
}
