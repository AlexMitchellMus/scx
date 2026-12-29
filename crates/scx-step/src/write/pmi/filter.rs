// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The GPS filters of one tolerance frame. Check the whole list before writing any
//! part of it. A prefix, or a filter with a measure missing, is another requirement.

use std::collections::BTreeSet;

use scx_p21::exchange::Param;
use scx_p21::protocol::Ap242Edition;

use super::super::edition::{Element, Needs, Taken};
use super::super::nets::Frame;
use super::super::{FilterLoss, r, refs};
use super::{Held, Out, PmiCause, R, Records};
use crate::nets::PmiEntity;
use crate::pmi::{FilterKind, FilterParameter, Filtration, GpsFilter, Record};

const FIRST: Ap242Edition = Ap242Edition::Second;

fn word(kind: FilterKind) -> Option<&'static str> {
    match kind {
        FilterKind::Gaussian => Some("GAUSSIAN"),
        FilterKind::CutoffLength => Some("CUTOFF_LENGTH"),
        FilterKind::Unread => None,
    }
}

fn check(filters: &[GpsFilter]) -> Result<(), FilterLoss> {
    if filters.is_empty() {
        return Err(FilterLoss::Missing);
    }
    for f in filters {
        if f.truncated {
            return Err(FilterLoss::Truncated);
        }
        let unread = |p: &FilterParameter| matches!(p, FilterParameter::Unread(_));
        if word(f.kind).is_none() || f.parameters.is_empty() || f.parameters.iter().any(unread) {
            return Err(FilterLoss::Unread);
        }
    }
    Ok(())
}

impl<'p> Records<'p> {
    /// In the order of the writer and of the anchors of preserved records.
    pub(crate) fn filtrations(
        &self,
    ) -> impl Iterator<Item = (Record, PmiEntity, &'p Filtration)> + '_ {
        self.every_tolerance().flat_map(|(record, top)| {
            let own = (record, PmiEntity::Own, &top.filtration);
            let mut frames = Vec::new();
            let mut open = Vec::new();
            if !top.lower.is_empty() {
                open.push(top);
            }
            while let Some(t) = open.pop() {
                for lower in &t.lower {
                    let entity = PmiEntity::Lower(frames.len());
                    frames.push((record, entity, &lower.filtration));
                    open.push(lower);
                }
            }
            core::iter::once(own).chain(frames)
        })
    }

    pub(super) fn filter_needs(&self, part: usize, needs: &mut Needs) {
        let mut last = None;
        for (record, _, filtration) in self.filtrations() {
            if Some(record) != last
                && let Filtration::Filters(filters) = filtration
                && check(filters).is_ok()
            {
                needs.add(Element::Filter { part, record }, FIRST);
                last = Some(record);
            }
        }
    }
}

impl Held<'_> {
    /// Called once both the edition and the surviving nets are known, before output.
    pub(crate) fn check_filters(
        &mut self,
        part: usize,
        preserved: &BTreeSet<(Frame, u64)>,
        offered: &BTreeSet<Frame>,
        taken: &Taken,
    ) {
        self.records.filters = taken.holds(FIRST);
        for (record, frame, filtration) in self.records.filtrations() {
            let key = (part, record, frame);
            let reason = match filtration {
                Filtration::None if !offered.contains(&key) => continue,
                Filtration::FromFile { specifications, .. }
                    if !specifications.is_empty()
                        && specifications
                            .iter()
                            .all(|&id| preserved.contains(&(key, id))) =>
                {
                    continue;
                }
                Filtration::FromFile { .. } if !self.records.filters && offered.contains(&key) => {
                    FilterLoss::Edition
                }
                Filtration::None | Filtration::FromFile { .. } => FilterLoss::Missing,
                Filtration::Filters(filters) => match check(filters) {
                    Err(reason) => reason,
                    Ok(()) if self.records.filters => continue,
                    Ok(()) => FilterLoss::Edition,
                },
            };
            self.filter_losses
                .push((record, PmiCause::Filter { frame, reason }));
        }
    }
}

impl Out<'_, '_, '_> {
    pub(super) fn filters(&mut self, tolerance: u64, filtration: &Filtration) -> R<()> {
        let Filtration::Filters(filters) = filtration else {
            return Ok(());
        };
        if !self.filters || check(filters).is_err() {
            return Ok(());
        }
        // A source id groups a list on this frame only. Never reuse an old entity id
        // or key an edited value by the reference it came from.
        for group in filters.chunk_by(|a, b| a.specification == b.specification) {
            let mut ids = Vec::with_capacity(group.len());
            for filter in group {
                let Some(kind) = word(filter.kind) else {
                    continue;
                };
                let mut values = Vec::with_capacity(filter.parameters.len());
                for p in &filter.parameters {
                    if let FilterParameter::Length(length) = p {
                        values.push(self.length(length.mm())?);
                    }
                }
                let choice = Param::Enum(kind.to_owned());
                let name = Param::typed("GPS_FILTRATION_ENUMERATION", choice);
                ids.push(self.add("GPS_FILTER", vec![name, refs(&values)])?);
            }
            let params = vec![r(tolerance), refs(&ids)];
            self.add("GPS_FILTRATION_SPECIFICATION", params)?;
        }
        Ok(())
    }
}
