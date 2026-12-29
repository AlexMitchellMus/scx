// Written for solidcorex. Apache-2.0.
//! The reports named by a simple study (QIF 3.0 `QIFStatistics`, issue 2534).

use super::{At, BTreeMap, BTreeSet, ReadError, Results, Skipped, Status, Unread, Wrong, id};
use crate::read::xml;

/// A `SimpleStudyResults` in this document.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct SimpleStudy {
    /// The study result's own number, distinct from the plan's `StudyId`.
    pub id: u32,
    /// The reported evaluation, even when some of the inputs are unavailable.
    pub status: Option<Status>,
    /// The reported positive sample count, independent of the number of reports.
    /// A missing or unreadable count is named in [`Results::skipped`].
    pub number_of_samples: Option<u64>,
    /// The source choice, in the order the study gives it.
    pub inputs: StudyInputs,
}

/// Which reports a study names. No address or other document is opened.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyInputs {
    /// The optional source choice was absent.
    Omitted,
    /// The list was present, even if empty or damaged.
    ResultsIds {
        /// The list's own `n`, if readable. Never used to allocate storage.
        declared: Option<u32>,
        /// One answer per entry, including repetitions.
        entries: Vec<StudyInput>,
    },
    /// References by persistent identifier, not resolved.
    ResultsQPIds,
    /// References to external files, not resolved.
    ResultsFiles,
    /// More than one source choice. None was selected.
    Conflicting,
}

/// One entry in `ResultsIds`. Only [`Self::ResultSet`] establishes a local link.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyInput {
    /// The [`ResultSet::id`](super::ResultSet::id) of a report in this document.
    ResultSet(u32),
    /// No QIF element has this number.
    Missing(u32),
    /// The number belongs to something other than a report in the results table.
    WrongKind(u32),
    /// A second element in a section passed over by the reader has this number.
    Ambiguous(u32),
    /// A reference into another document, left unresolved.
    External {
        /// Number of the external document reference in this file.
        document: u32,
        /// Number of the object in that document (`xId`).
        id: u32,
    },
    /// An unreadable number or a list member other than `Id`.
    Invalid,
}

impl StudyInputs {
    /// Whether a nonempty list names exactly its declared number of distinct local reports.
    /// This does not evaluate the study, its sample count or any of the readings.
    pub fn is_complete(&self) -> bool {
        let Self::ResultsIds {
            declared: Some(n),
            entries,
        } = self
        else {
            return false;
        };
        let mut seen = BTreeSet::new();
        !entries.is_empty()
            && entries.len() == *n as usize
            && entries
                .iter()
                .all(|e| matches!(e, StudyInput::ResultSet(i) if seen.insert(i)))
    }
}

pub(super) fn read(
    stats: At<'_, '_>,
    unread: &mut Unread,
    skipped: &mut Vec<Skipped>,
) -> Result<Vec<SimpleStudy>, Wrong> {
    let mut studies = Vec::new();
    if stats.children().next().is_none() {
        unread.add(None, "Statistics", None);
    }
    for child in stats.children() {
        if child.name() != "StatisticalStudiesResults" {
            unread.add(Some(stats.name()), child.name(), None);
        }
    }
    let Some(list) = stats.only("StatisticalStudiesResults")? else {
        return Ok(studies);
    };
    for study in list.children() {
        if study.name() != "SimpleStudyResults" {
            unread.add(Some(list.name()), study.name(), study.number());
            continue;
        }
        let number = study.id()?;
        let mut inputs = StudyInputs::Omitted;
        for part in study.children() {
            match part.name() {
                "Status" | "NumberOfSamples" => continue,
                "ResultsIds" if inputs == StudyInputs::Omitted => {
                    inputs = StudyInputs::ResultsIds {
                        declared: part.given("n").and_then(|n| n.parse().ok()),
                        entries: part.children().map(input).collect(),
                    };
                    continue;
                }
                "ResultsQPIds"
                    if matches!(inputs, StudyInputs::Omitted | StudyInputs::ResultsQPIds) =>
                {
                    inputs = StudyInputs::ResultsQPIds;
                }
                "ResultsFiles" if inputs == StudyInputs::Omitted => {
                    inputs = StudyInputs::ResultsFiles;
                }
                "ResultsIds" | "ResultsQPIds" | "ResultsFiles" => inputs = StudyInputs::Conflicting,
                _ => {}
            }
            unread.add(Some(study.name()), part.name(), Some(number));
        }
        let count = study
            .only("NumberOfSamples")?
            .and_then(|c| c.text().parse().ok())
            .filter(|n| *n > 0);
        if count.is_none() {
            unread.add(Some(study.name()), "NumberOfSamples", Some(number));
        }
        studies.push(SimpleStudy {
            id: number,
            status: status(study.only("Status")?, number, skipped),
            number_of_samples: count,
            inputs,
        });
    }
    Ok(studies)
}

fn status(at: Option<At<'_, '_>>, of: u32, skipped: &mut Vec<Skipped>) -> Option<Status> {
    let mut words = at.into_iter().flat_map(At::children);
    let mut text = "";
    if let (Some(word), None) = (words.next(), words.next()) {
        text = word.text();
        match (word.name(), text) {
            ("StatsEvalStatusEnum", "PASS") => return Some(Status::Pass),
            ("StatsEvalStatusEnum", "FAIL") => return Some(Status::Fail),
            ("StatsEvalStatusEnum", "INFORMATIONAL") => return Some(Status::Informational),
            ("StatsEvalStatusEnum", "UNDEFINED") => return Some(Status::Undefined),
            ("OtherStatsEvalStatus", value) => return Some(Status::Other(value.to_owned())),
            _ => {}
        }
    }
    skipped.push(Skipped::Status {
        of,
        text: text.to_owned(),
    });
    None
}

fn input(entry: At<'_, '_>) -> StudyInput {
    let Some(number) = id(entry.text()).filter(|_| entry.name() == "Id") else {
        return StudyInput::Invalid;
    };
    match entry.given("xId") {
        None => StudyInput::Missing(number),
        Some(other) => match id(other) {
            Some(target) => StudyInput::External {
                document: number,
                id: target,
            },
            None => StudyInput::Invalid,
        },
    }
}

/// Check all requested local numbers in one bounded scan. Even a link to a report
/// we read can be ambiguous: the model or another skipped section can reuse its ID.
pub(super) fn resolve(text: &str, nodes: usize, out: &mut Results) -> Result<(), ReadError> {
    let mut targets = BTreeMap::new();
    for study in &out.studies {
        if let StudyInputs::ResultsIds { entries, .. } = &study.inputs {
            for entry in entries {
                if let StudyInput::Missing(n) = *entry {
                    targets.insert(n, *entry);
                }
            }
        }
    }
    if targets.is_empty() {
        return Ok(());
    }
    let mut reader = xml::Reader::new(text, nodes);
    while let Some(event) = reader.next_event()? {
        let xml::Event::Start(e) = event else {
            continue;
        };
        if !e.ours {
            reader.skip_element()?;
        } else if let Some((_, value)) = e.given.iter().find(|(name, _)| name == "id")
            && let Some(n) = id(value.trim_matches(xml::SPACES))
            && let Some(target) = targets.get_mut(&n)
        {
            *target = match target {
                StudyInput::Missing(_) => StudyInput::WrongKind(n),
                _ => StudyInput::Ambiguous(n),
            };
        }
    }
    for set in &out.sets {
        if let Some(target @ StudyInput::WrongKind(_)) = targets.get_mut(&set.id) {
            *target = StudyInput::ResultSet(set.id);
        }
    }
    for study in &mut out.studies {
        if let StudyInputs::ResultsIds { entries, .. } = &mut study.inputs {
            for entry in entries {
                if let StudyInput::Missing(n) = *entry
                    && let Some(target) = targets.get(&n)
                {
                    *entry = *target;
                }
            }
        }
    }
    Ok(())
}
