// Written for solidcorex. Apache-2.0.
//! The three independent resource references of a reading (QIF 3.0, issue 2426).

use super::{At, BTreeSet, ReadError, Reader, Skipped, Wrong, id};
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
    /// The reference names another document. No local lookup was made.
    External {
        /// Local number of the external document.
        document: u32,
        /// The number in that document (`xId`).
        id: u32,
    },
    /// An invalid reference or a list member other than `Id`.
    Invalid,
    /// The list was present without any entries. QIF requires at least one.
    EmptyList,
    /// More than one list or more than one process reference. None was chosen.
    Repeated,
}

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
}

impl Tables {
    pub(super) fn read(root: At<'_, '_>) -> Result<Self, Wrong> {
        let mut devices = BTreeSet::new();
        if let Some(resources) = root.only("MeasurementResources")?
            && let Some(list) = resources.only("MeasurementDevices")?
        {
            devices.extend(
                list.children()
                    .filter(|e| is_device(e.name()))
                    .filter_map(At::number),
            );
        }
        let mut processes = BTreeSet::new();
        if let Some(list) = root.only("ManufacturingProcessTraceabilities")? {
            processes.extend(
                list.children()
                    .filter(|e| e.name() == "ManufacturingProcessTraceability")
                    .filter_map(At::number),
            );
        }
        Ok(Self { devices, processes })
    }
}

impl Reader<'_, '_> {
    fn local(&self, link: At<'_, '_>, targets: &BTreeSet<u32>) -> Result<u32, ResourceError> {
        let number = id(link.text()).ok_or(ResourceError::Invalid)?;
        if let Some(other) = link.given("xId") {
            return Err(ResourceError::External {
                document: number,
                id: id(other).ok_or(ResourceError::Invalid)?,
            });
        }
        if targets.contains(&number) {
            Ok(number)
        } else if self.by_id.contains_key(&number) {
            Err(ResourceError::WrongKind(number))
        } else {
            Err(ResourceError::Missing(number))
        }
    }

    pub(super) fn devices(
        &self,
        owner: At<'_, '_>,
        role: ResourceRole,
        set: u32,
        measurement: u32,
        lost: &mut Vec<Skipped>,
    ) -> Option<Vec<DeviceId>> {
        let mut report = |why| {
            lost.push(Skipped::Resource {
                set,
                measurement,
                role,
                why,
            });
        };
        let list = owner
            .only("MeasurementDeviceIds")
            .map_err(|_| report(ResourceError::Repeated))
            .ok()??;
        if list.children().next().is_none() {
            report(ResourceError::EmptyList);
        }
        let mut devices = Vec::new();
        for entry in list.children() {
            if entry.name() != "Id" {
                report(ResourceError::Invalid);
                continue;
            }
            match self.local(entry, &self.resources.devices) {
                Ok(number) => devices.push(DeviceId(number)),
                Err(why) => report(why),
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
