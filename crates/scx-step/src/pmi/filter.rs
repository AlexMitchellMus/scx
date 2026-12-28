// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The filters of a frame, in the order of the two lists in AP242 edition 4.

use scx_p21::exchange::Param;

use super::losses::{FILTRATION, Room, members};
use super::{FrameIds, Reader};

/// One entry of a frame's filtration specification. The owning tolerance is
/// [`FrameIds::entity`](super::FrameIds::entity). A missing or unreadable list still
/// gives an entry, so it cannot mean the frame has no filter.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GpsFilter {
    /// The `GPS_FILTRATION_SPECIFICATION`.
    pub specification: u64,
    /// The reference as given, even where it does not lead to a `GPS_FILTER`.
    pub filter: Option<u64>,
    /// What filter the file names.
    pub kind: FilterKind,
    /// The measures in list order, including a place for each unread one.
    pub parameters: Vec<FilterParameter>,
    /// The reader had no room for this entry's measures or for the rest of the list.
    /// The reference and kind are still given. See [`FrameIds::filters_truncated`].
    pub truncated: bool,
}

/// The choices of `GPS_FILTRATION_ENUMERATION` this reader recognises.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FilterKind {
    /// `GAUSSIAN`.
    Gaussian,
    /// `CUTOFF_LENGTH`.
    CutoffLength,
    /// An unsupported choice or broken record.
    Unread,
}

/// One measure of a filter. Its place alone gives it no further meaning.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FilterParameter {
    /// A length in the unit the measure names.
    Length(FilterLength),
    /// A broken or unsupported measure, with its reference where given.
    Unread(Option<u64>),
}

/// A length as stated and in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FilterLength {
    /// The `MEASURE_WITH_UNIT`.
    pub measure: u64,
    /// Its unit in the file.
    pub unit: u64,
    value: f64,
    mm_per_unit: f64,
}

// Both numbers are private and finite by construction.
impl Eq for FilterLength {}

impl FilterLength {
    /// The number in the file.
    #[must_use]
    pub const fn value(self) -> f64 {
        self.value
    }

    /// The size of one unit in millimetres.
    #[must_use]
    pub const fn mm_per_unit(self) -> f64 {
        self.mm_per_unit
    }

    /// The length in millimetres.
    #[must_use]
    pub fn mm(self) -> f64 {
        self.value * self.mm_per_unit
    }
}

impl FrameIds {
    /// Whether a reader limit left out filters or their measures on this frame.
    /// An unknown type or broken reference alone does not count as truncation.
    #[must_use]
    pub fn filters_truncated(&self) -> bool {
        self.filters.iter().any(|f| f.truncated)
    }
}

impl FilterKind {
    fn of(params: &[Param]) -> Self {
        let [Param::Typed { name, value }, Param::List(values)] = params else {
            return Self::Unread;
        };
        if name != "GPS_FILTRATION_ENUMERATION" || values.is_empty() {
            return Self::Unread;
        }
        match value.as_enum() {
            Some("GAUSSIAN") => Self::Gaussian,
            Some("CUTOFF_LENGTH") => Self::CutoffLength,
            _ => Self::Unread,
        }
    }
}

impl Reader<'_> {
    /// Each specification belongs to one target, but any number of them may name the
    /// same filter. Charge each occurrence and each copy of its measures separately.
    pub(super) fn frame_filters(&self, frame: &mut FrameIds, room: &mut Room) {
        let Some(specifications) = self.filters.get(&frame.entity) else {
            return;
        };
        for &specification in specifications {
            let spec = self.find(specification).and_then(|e| e.record(FILTRATION));
            let list = spec.and_then(|p| p.get(1));
            let given = members(list);
            // An empty or broken specification still has a place of its own.
            for k in 0..given.len().max(1) {
                let filter = given.get(k).and_then(Param::as_ref_id);
                let record = filter.and_then(|id| self.find(id)?.record("GPS_FILTER"));
                let params = record.unwrap_or(&[]);
                let kind = if list.and_then(Param::as_list).is_some() {
                    FilterKind::of(params)
                } else {
                    FilterKind::Unread
                };
                let mut entry = GpsFilter {
                    specification,
                    filter,
                    kind,
                    parameters: Vec::new(),
                    truncated: true,
                };
                let Some(left) = room.filter_entries.checked_sub(1) else {
                    // Keep the first omitted reference, at most one extra per frame.
                    frame.filters.push(entry);
                    return;
                };
                room.filter_entries = left;
                let values = members(params.get(1));
                if let Some(left) = room.filter_values.checked_sub(values.len()) {
                    room.filter_values = left;
                    entry.parameters = values.iter().map(|p| self.filter_parameter(p)).collect();
                    entry.truncated = false;
                }
                frame.filters.push(entry);
            }
        }
    }

    fn filter_parameter(&self, p: &Param) -> FilterParameter {
        let id = p.as_ref_id();
        let length = |measure| {
            let (value, unit, mm_per_unit, angle) = self.quantity(measure).ok()?;
            (!angle).then_some(FilterLength {
                measure,
                unit,
                value,
                mm_per_unit,
            })
        };
        match id.and_then(length) {
            Some(l) => FilterParameter::Length(l),
            None => FilterParameter::Unread(id),
        }
    }
}
