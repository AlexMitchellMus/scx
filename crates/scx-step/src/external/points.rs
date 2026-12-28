// Written for solidcorex. Apache-2.0.
//! Part 21 deliveries whose REFERENCE entries supply Cartesian points (issue 931).
//!
//! A point has no references of its own. Its coordinates take their units from the
//! representation using it, just as for a local point. Copying an arbitrary entity
//! this way would let its references pick up unrelated records of the same number.
//!
//! ```
//! use std::collections::BTreeMap;
//! use scx_p21::Exchange;
//! use scx_step::{external::points::Delivery, read, ReadOptions};
//!
//! fn read_pair(root: &Exchange, points: &Exchange) {
//!     let files = BTreeMap::from([("root.stp", root), ("part.stp", points)]);
//!     if let Some(delivery) = Delivery::new("root.stp", files) {
//!         let bound = delivery.bind_points();
//!         // Keep the findings even if reading the model itself fails.
//!         let _model = read(&bound.exchange, &ReadOptions::default());
//!     }
//! }
//! ```

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::{DataSection, Exchange, Instance, Param, links};

/// One member to read and the caller's index of supplied exchanges.
pub struct Delivery<'a> {
    name: &'a str,
    root: &'a Exchange,
    resolver: links::Resolver<'a>,
}

/// A working copy for [`crate::read()`] or [`crate::import()`], with the findings for this member.
#[derive(Debug)]
#[must_use]
pub struct Bound<'a> {
    /// Local DATA with the point definitions at their local REFERENCE numbers.
    /// No source signature or REFERENCE section is carried into this copy.
    pub exchange: Exchange,
    /// One per failed local name, in id order.
    pub findings: Vec<Finding<'a>>,
}

/// Where a point reference failed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Finding<'a> {
    /// REFERENCE id in the root.
    pub source: u64,
    /// Document at the failed step.
    pub document: &'a str,
    /// Id there.
    pub id: u64,
    /// Why the point was left out.
    pub problem: Problem<'a>,
}

/// Why a point could not be supplied.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Problem<'a> {
    /// The Part 21 lookup failed.
    Link(links::Problem<'a>),
    /// The target is of this type instead of `CARTESIAN_POINT`.
    WrongType(&'a str),
    /// Something other than a name and one to three finite coordinates.
    InvalidPoint,
    /// Copying the name would pass [`super::MAX_EXTERNAL_TEXT`] bytes of point names.
    NameLimit,
}

// Check the whole record, including that it has no foreign ids. Do not copy
// arbitrary extra parameters or typed wrappers once per use of the same anchor.
pub(crate) fn point_name(instance: &Instance) -> Option<&str> {
    let [Param::Str(name), Param::List(coords)] = instance.params() else {
        return None;
    };
    (!instance.is_complex()
        && instance.name() == "CARTESIAN_POINT"
        && (1..=3).contains(&coords.len())
        && coords
            .iter()
            .all(|c| matches!(c, Param::Int(_) | Param::Real(_)) && c.as_f64().is_some()))
    .then_some(name)
}

impl<'a> Delivery<'a> {
    /// Index the supplied files once. None if the caller did not supply the root.
    /// Names match exactly. Nothing is opened and no path is interpreted.
    pub fn new(name: &'a str, files: BTreeMap<&'a str, &'a Exchange>) -> Option<Self> {
        let root = *files.get(name)?;
        Some(Self {
            name,
            root,
            resolver: links::Resolver::new(files),
        })
    }

    /// Take each entity reference of the root as a point. Use only for deliveries
    /// with this convention, such as [`crate::write::Written::into_point_files`].
    /// The original exchanges retain the links and any signatures.
    ///
    /// One [`links::Resolver::resolve`] per distinct local name, at most
    /// [`links::MAX_HOPS`] links each. Only the root and the points are copied.
    /// The caller bounds the supplied files and keys as for [`links::Resolver`].
    pub fn bind_points(&self) -> Bound<'_> {
        let ids: BTreeSet<_> = links::references(self.root).map(|r| r.id).collect();
        let mut findings = Vec::new();
        let mut points = Vec::new();
        let mut left = super::MAX_EXTERNAL_TEXT;
        for &source in &ids {
            let target = match self.resolver.resolve(self.name, source) {
                Ok(target) => target,
                Err(f) => {
                    findings.push(Finding {
                        source,
                        document: f.document,
                        id: f.id,
                        problem: Problem::Link(f.problem),
                    });
                    continue;
                }
            };
            let instance = target.instance;
            let problem = if instance.name() != "CARTESIAN_POINT" {
                Problem::WrongType(instance.name())
            } else if let Some(name) = point_name(instance) {
                if name.len() <= left {
                    left -= name.len();
                    points.push((source, instance.clone()));
                    continue;
                }
                Problem::NameLimit
            } else {
                Problem::InvalidPoint
            };
            findings.push(Finding {
                source,
                document: target.document,
                id: target.id,
                problem,
            });
        }

        // A name given by both DATA and REFERENCE is ambiguous. Keep neither
        // definition, or the ordinary import would silently use the local one.
        let mut sections = Vec::new();
        for section in &self.root.sections {
            let local = section
                .instances()
                .iter()
                .filter(|(id, _)| !ids.contains(id))
                .cloned()
                .collect();
            sections.push(DataSection::new(section.params.clone(), local).0);
        }
        if !points.is_empty() {
            sections.push(DataSection::new(None, points).0);
        }
        let exchange = Exchange {
            sections: sections.into(),
            header: self.root.header.clone(),
            anchor: self.root.anchor.clone(),
            ends_early: self.root.ends_early,
            ..Exchange::default()
        };
        Bound { exchange, findings }
    }
}
