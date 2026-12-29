// Written for solidcorex. Apache-2.0.
//! The three independent resource references of a reading (QIF 3.0, issue 2426).

use super::{At, BTreeSet, ReadError, Reader, Skipped, Work, id};
use crate::read::xml;

/// A device in this document's `MeasurementResources/MeasurementDevices`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeviceId(pub u32);

/// A traceability in this document's `ManufacturingProcessTraceabilities`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProcessId(pub u32);

/// Where a reference belongs and the kind of target it requires.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResourceRole {
    /// A measurement device permitted by the characteristic item.
    PermittedDevice,
    /// A measurement device used for this reading.
    UsedDevice,
    /// A manufacturing process traceability named by this reading.
    ManufacturingProcess,
}

/// Why a local device or process could not be identified.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ResourceError {
    /// The number has no target in this document.
    Missing(u32),
    /// The number identifies something other than the required kind.
    WrongKind(u32),
    /// The number has a target of the required kind, and another device, process,
    /// characteristic or part of the results has the same number. None was chosen.
    Ambiguous(u32),
    /// The reference names another document. No local lookup was made.
    External {
        /// Local number of the external document.
        document: u32,
        /// The number in that document (`xId`).
        id: u32,
    },
    /// The reference names another document by a number that `ExternalQIFReferences` does
    /// not list.
    UnlistedDocument(u32),
    /// An invalid reference or a list member other than `Id`.
    Invalid,
    /// The list was present without any entries. QIF requires at least one.
    EmptyList,
    /// More than one list or more than one process reference. None was chosen.
    Repeated,
    /// Readings that share an item each repeat its permitted devices and what is wrong with
    /// them. Together these copies take more bytes than
    /// [`Limits::work`](crate::read::Limits::work), so this reading has no list of them.
    Limit,
}

/// The sections of the two tables. A fault in their numbers makes a link unreadable, never the
/// readings.
pub(super) const SECTIONS: [&str; 2] =
    ["MeasurementResources", "ManufacturingProcessTraceabilities"];

/// The head of the QIF 3.0 substitution group and its members, including the
/// substitutions for `CMM` and `ManualMeasurementDevice` (`QIFMeasurementResources`).
pub(super) fn is_device(name: &str) -> bool {
    matches!(
        name,
        "MeasurementDevice"
            | "CMM"
            | "AACMM"
            | "CartesianCMM"
            | "MultipleCarriageCartesianCMM"
            | "ParallelLinkCMM"
            | "LightPenCMM"
            | "ManualMeasurementDevice"
            | "Microscope"
            | "Autocollimator"
            | "OpticalComparator"
            | "UniversalLengthMeasuring"
            | "LaserRadar"
            | "LaserTracker"
            | "ComputedTomography"
            | "Theodolite"
            | "Caliper"
            | "CaliperDial"
            | "CaliperDigital"
            | "Micrometer"
            | "MicrometerAnalog"
            | "MicrometerDigital"
            | "GageDevice"
            | "SineBar"
    )
}

/// Only direct members of the two tables are targets. An element's name alone
/// says nothing about where in the document it was found.
pub(super) struct Tables {
    devices: BTreeSet<u32>,
    processes: BTreeSet<u32>,
    /// The numbers that two of them have.
    twice: BTreeSet<u32>,
    /// The bytes of the copies of permitted devices, counted apart from the reader's work so
    /// that they take no reading.
    copies: Work,
}

impl Tables {
    pub(super) fn read(root: At<'_, '_>, most: usize) -> Self {
        let section = |name: &'static str| {
            root.children()
                .filter(move |e| e.name() == name)
                .flat_map(At::children)
        };
        let [resources, traceabilities] = SECTIONS;
        let mut out = Self {
            devices: BTreeSet::new(),
            processes: BTreeSet::new(),
            twice: BTreeSet::new(),
            copies: Work::new(most),
        };
        // Of the resources only `MeasurementDevices` is kept.
        let devices = section(resources).flat_map(At::children);
        for number in devices
            .filter(|e| is_device(e.name()))
            .filter_map(At::number)
        {
            if !out.devices.insert(number) {
                out.twice.insert(number);
            }
        }
        for number in section(traceabilities)
            .filter(|e| e.name() == "ManufacturingProcessTraceability")
            .filter_map(At::number)
        {
            if out.devices.contains(&number) || !out.processes.insert(number) {
                out.twice.insert(number);
                out.processes.insert(number);
            }
        }
        out
    }
}

impl Reader<'_, '_> {
    fn local(&self, link: At<'_, '_>, targets: &BTreeSet<u32>) -> Result<u32, ResourceError> {
        let number = id(link.text()).ok_or(ResourceError::Invalid)?;
        if let Some(other) = link.given("xId") {
            let id = id(other).ok_or(ResourceError::Invalid)?;
            return Err(if self.others.contains_key(&number) {
                ResourceError::External {
                    document: number,
                    id,
                }
            } else {
                ResourceError::UnlistedDocument(number)
            });
        }
        let tables = &self.resources;
        let elsewhere = self.by_id.contains_key(&number);
        if targets.contains(&number) {
            if elsewhere || tables.twice.contains(&number) {
                Err(ResourceError::Ambiguous(number))
            } else {
                Ok(number)
            }
        } else if elsewhere
            || tables.devices.contains(&number)
            || tables.processes.contains(&number)
        {
            Err(ResourceError::WrongKind(number))
        } else {
            Err(ResourceError::Missing(number))
        }
    }

    pub(super) fn devices(
        &mut self,
        owner: At<'_, '_>,
        role: ResourceRole,
        set: u32,
        measurement: u32,
        lost: &mut Vec<Skipped>,
    ) -> Option<Vec<DeviceId>> {
        let problem = |why| Skipped::Resource {
            set,
            measurement,
            role,
            why,
        };
        let list = owner
            .only("MeasurementDeviceIds")
            .map_err(|_| lost.push(problem(ResourceError::Repeated)))
            .ok()??;
        if list.children().next().is_none() {
            lost.push(problem(ResourceError::EmptyList));
        }
        let before = lost.len();
        let mut devices = Vec::new();
        for entry in list.children() {
            let link = if entry.name() == "Id" {
                self.local(entry, &self.resources.devices)
            } else {
                Err(ResourceError::Invalid)
            };
            // Only an item is read again for each reading that names it.
            if role == ResourceRole::PermittedDevice {
                let bytes = link.map_or(size_of::<Skipped>(), |_| size_of::<DeviceId>());
                if self.resources.copies.spend(bytes).is_none() {
                    lost.truncate(before);
                    lost.push(problem(ResourceError::Limit));
                    return None;
                }
            }
            match link {
                Ok(number) => devices.push(DeviceId(number)),
                Err(why) => lost.push(problem(why)),
            }
        }
        Some(devices)
    }

    pub(super) fn process(
        &self,
        reading: At<'_, '_>,
        set: u32,
        measurement: u32,
        lost: &mut Vec<Skipped>,
    ) -> Option<ProcessId> {
        let mut report = |why| {
            lost.push(Skipped::Resource {
                set,
                measurement,
                role: ResourceRole::ManufacturingProcess,
                why,
            });
        };
        let link = reading
            .only("ManufacturingProcessId")
            .map_err(|_| report(ResourceError::Repeated))
            .ok()??;
        self.local(link, &self.resources.processes)
            .map(ProcessId)
            .map_err(report)
            .ok()
    }
}

/// A number absent from the results tree may belong to a section we passed over,
/// such as the model. Only on that error path, check all such numbers in one
/// bounded scan, without keeping the rest of the document in memory.
pub(super) fn check_missing(
    text: &str,
    nodes: usize,
    skipped: &mut [Skipped],
) -> Result<(), ReadError> {
    let mut missing: BTreeSet<_> = skipped
        .iter()
        .filter_map(|s| match s {
            Skipped::Resource {
                why: ResourceError::Missing(n),
                ..
            } => Some(*n),
            _ => None,
        })
        .collect();
    if missing.is_empty() {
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
            && let Some(number) = id(value.trim())
        {
            missing.remove(&number);
            if missing.is_empty() {
                break;
            }
        }
    }
    for entry in skipped {
        if let Skipped::Resource { why, .. } = entry
            && let ResourceError::Missing(number) = *why
            && !missing.contains(&number)
        {
            *why = ResourceError::WrongKind(number);
        }
    }
    Ok(())
}
