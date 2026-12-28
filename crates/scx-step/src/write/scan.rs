// Written for solidcorex. Apache-2.0.
//! Plain point clouds (AP242 editions 2 to 4). Only scanned data items belong in a
//! `SCAN_DATA_SHAPE_REPRESENTATION`, and a `SCANNED_DATA_ITEM` may only be used in such a
//! representation (WR1). The part's shape carries the placements.

use core::fmt;
use std::collections::BTreeMap;

use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_p21::Writer;
use scx_p21::exchange::{Instance, Param};
use scx_p21::protocol::Ap242Edition;

use super::{WriteError, WriteOptions, r, refs, s};
use crate::tessellated::{MAX_CLOUD_POINTS, MAX_COORDINATE};

/// The first edition with both `POINT_CLOUD_DATASET` and `SCAN_DATA_SHAPE_REPRESENTATION`.
pub(super) const FIRST: Ap242Edition = Ap242Edition::Second;

/// A plain point cloud in a part's frame. To place it independently of a body, give it
/// a part of its own and place that part with one or more [children](super::Child).
/// Each occurrence shares the same local samples. A scan contributes no body or volume.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Scan {
    /// The name of the `POINT_CLOUD_DATASET`.
    pub name: String,
    /// The part in the list of parts.
    pub part: usize,
    /// The samples in order, in local millimetres.
    pub points: Vec<Point3>,
}

impl Scan {
    /// One dataset of `part`, with no channels or scanner record.
    #[must_use]
    pub fn new(name: impl Into<String>, part: usize, points: Vec<Point3>) -> Self {
        Self {
            name: name.into(),
            part,
            points,
        }
    }
}

/// Why a scan does not write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScanCause {
    /// The scan has no part in the list.
    NotAPart,
    /// A dataset must have at least one sample.
    Empty,
    /// A coordinate is non-finite or at least 1e9 mm in magnitude.
    Coordinate {
        /// The sample, counted from zero.
        point: usize,
    },
    /// The dataset exceeds the remaining point budget.
    TooMany {
        /// How many samples it has.
        count: usize,
        /// How many more are allowed.
        left: usize,
    },
    /// The chosen edition cannot hold scans.
    Edition {
        /// The first edition that holds them.
        first: Ap242Edition,
    },
}

impl ScanCause {
    /// The class of the cause.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooMany { .. } => ErrorKind::Exhausted,
            Self::Edition { .. } => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotAPart => "step_write_scan_not_a_part",
            Self::Empty => "step_write_scan_empty",
            Self::Coordinate { .. } => "step_write_scan_coordinate",
            Self::TooMany { .. } => "step_write_scan_too_many",
            Self::Edition { .. } => "step_write_scan_edition",
        }
    }
}

impl fmt::Display for ScanCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAPart => f.write_str("its part is not one of the parts"),
            Self::Empty => f.write_str("it has no samples"),
            Self::Coordinate { point } => write!(
                f,
                "sample {point} has a non-finite coordinate or one of magnitude 1e9 mm or more"
            ),
            Self::TooMany { count, left } => write!(f, "it has {count} points with {left} left"),
            Self::Edition { first } => write!(f, "it needs edition {} of AP242", first.number()),
        }
    }
}

impl std::error::Error for ScanCause {}

/// Count each reachable dataset once, before making any instances or splitting into files.
pub(super) fn check(
    opts: &WriteOptions,
    reach: &[bool],
) -> Result<BTreeMap<usize, Vec<usize>>, WriteError> {
    let mut by_part = BTreeMap::<_, Vec<_>>::new();
    let mut left = opts.max_scan_points.min(MAX_CLOUD_POINTS);
    for (scan, cloud) in opts.scans.iter().enumerate() {
        let fault = |cause| WriteError::Scan { scan, cause };
        match reach.get(cloud.part) {
            None => return Err(fault(ScanCause::NotAPart)),
            Some(false) => continue,
            Some(true) => {}
        }
        let count = cloud.points.len();
        if count == 0 {
            return Err(fault(ScanCause::Empty));
        }
        if count > left {
            return Err(fault(ScanCause::TooMany { count, left }));
        }
        left -= count;
        let inside = |p: &Point3| p.to_array().iter().all(|c| c.abs() < MAX_COORDINATE);
        if let Some(point) = cloud.points.iter().position(|p| !inside(p)) {
            return Err(fault(ScanCause::Coordinate { point }));
        }
        by_part.entry(cloud.part).or_default().push(scan);
    }
    Ok(by_part)
}

/// Write distinct datasets, even for two equal lists. Their context gives millimetres.
pub(super) fn write(
    w: &mut Writer,
    scans: &[Scan],
    indices: &[usize],
    name: &str,
    shape: u64,
    ctx: u64,
    stop: &Stop,
) -> Result<Vec<(usize, u64)>, WriteError> {
    let mut written = Vec::new();
    for (k, scan) in indices.iter().filter_map(|&k| Some((k, scans.get(k)?))) {
        if stop.is_set() {
            return Err(WriteError::Cancelled);
        }
        let points = scan
            .points
            .iter()
            .map(|p| Param::List(vec![Param::Real(p.x), Param::Real(p.y), Param::Real(p.z)]));
        let id = w.add_distinct(Instance::simple(
            "POINT_CLOUD_DATASET",
            vec![s(&scan.name), Param::List(points.collect())],
        ))?;
        written.push((k, id));
    }
    let items: Vec<_> = written.iter().map(|&(_, id)| id).collect();
    let rep = w.add_distinct(Instance::simple(
        "SCAN_DATA_SHAPE_REPRESENTATION",
        vec![s(name), refs(&items), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_REPRESENTATION_RELATIONSHIP",
        vec![s(""), s(""), r(shape), r(rep)],
    ))?;
    Ok(written)
}
