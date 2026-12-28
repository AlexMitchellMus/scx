// Written for solidcorex. Apache-2.0.
//! Plain point clouds (AP242 editions 2 to 4). Only scanned data items belong in a
//! `SCAN_DATA_SHAPE_REPRESENTATION`, and a `SCANNED_DATA_ITEM` may only be used in such a
//! representation (WR1). The part's shape carries the placements.

use core::fmt;
use std::collections::BTreeMap;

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

/// How many samples are looked at or written between two looks at the caller's stop.
const BLOCK: usize = 4096;

/// [`WriteError::Cancelled`] once the caller asks to stop. `stopped` is
/// [`Stop::is_set`](scx_num::budget::Stop::is_set).
pub(super) fn go_on(stopped: &dyn Fn() -> bool) -> Result<(), WriteError> {
    if stopped() {
        return Err(WriteError::Cancelled);
    }
    Ok(())
}

/// Count each reachable dataset once, before making any instances or splitting into files.
/// Hears a stop before each scan, also one of a part that is in no place, and in each block of
/// samples.
pub(super) fn check(
    opts: &WriteOptions,
    reach: &[bool],
    stopped: &dyn Fn() -> bool,
) -> Result<BTreeMap<usize, Vec<usize>>, WriteError> {
    let mut by_part = BTreeMap::<_, Vec<_>>::new();
    let mut left = opts.max_scan_points.min(MAX_CLOUD_POINTS);
    for (scan, cloud) in opts.scans.iter().enumerate() {
        go_on(stopped)?;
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
        for (k, block) in cloud.points.chunks(BLOCK).enumerate() {
            go_on(stopped)?;
            if let Some(at) = block.iter().position(|p| !inside(p)) {
                let point = k * BLOCK + at;
                return Err(fault(ScanCause::Coordinate { point }));
            }
        }
        by_part.entry(cloud.part).or_default().push(scan);
    }
    Ok(by_part)
}

/// Write distinct datasets, even for two equal lists. Their context gives millimetres. Hears a
/// stop before each dataset and in each block of samples.
pub(super) fn write(
    w: &mut Writer,
    scans: &[Scan],
    indices: &[usize],
    name: &str,
    shape: u64,
    ctx: u64,
    stopped: &dyn Fn() -> bool,
) -> Result<Vec<(usize, u64)>, WriteError> {
    let mut written = Vec::new();
    for (k, scan) in indices.iter().filter_map(|&k| Some((k, scans.get(k)?))) {
        go_on(stopped)?;
        let mut points = Vec::with_capacity(scan.points.len());
        for block in scan.points.chunks(BLOCK) {
            go_on(stopped)?;
            points.extend(
                block
                    .iter()
                    .map(|p| Param::List(p.to_array().map(Param::Real).to_vec())),
            );
        }
        let id = w.add_distinct(Instance::simple(
            "POINT_CLOUD_DATASET",
            vec![s(&scan.name), Param::List(points)],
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::sync::atomic::{AtomicUsize, Ordering};

    use super::*;

    /// Three blocks of samples, the last sample `last`.
    fn large(part: usize, last: f64) -> Scan {
        let mut points = vec![Point3::ORIGIN; 3 * BLOCK - 1];
        points.push(Point3::new(last, 0.0, 0.0));
        Scan::new("large", part, points)
    }

    /// What `f` gives with a stop that is set after `free` looks at it, and how many looks it took.
    fn stopping<T>(free: usize, f: impl FnOnce(&dyn Fn() -> bool) -> T) -> (T, usize) {
        let looks = AtomicUsize::new(0);
        let out = f(&|| looks.fetch_add(1, Ordering::Relaxed) >= free);
        (out, looks.into_inner())
    }

    /// The bad sample is in the last block: a stop set while the earlier ones are looked at is
    /// heard before it.
    #[test]
    fn a_late_stop_is_heard_inside_the_check_of_one_scan() {
        let opts = WriteOptions::default().with_scans([large(0, f64::NAN)], 3 * BLOCK);
        for free in 0..4 {
            let (got, looks) = stopping(free, |stopped| check(&opts, &[true], stopped));
            assert_eq!(got.unwrap_err(), WriteError::Cancelled, "{free}");
            assert_eq!(looks, free + 1);
        }
        let (got, _) = stopping(4, |stopped| check(&opts, &[true], stopped));
        let cause = ScanCause::Coordinate {
            point: 3 * BLOCK - 1,
        };
        assert_eq!(got.unwrap_err(), WriteError::Scan { scan: 0, cause });
    }

    /// A scan of a part in no place counts for nothing, but the stop is looked at before it.
    #[test]
    fn a_stop_is_heard_between_scans_that_are_skipped() {
        let skipped = vec![large(0, 0.0); 3];
        let opts = WriteOptions::default().with_scans(skipped, 0);
        for free in 0..3 {
            let (got, _) = stopping(free, |stopped| check(&opts, &[false], stopped));
            assert_eq!(got.unwrap_err(), WriteError::Cancelled, "{free}");
        }
        let (got, looks) = stopping(3, |stopped| check(&opts, &[false], stopped));
        assert!(got.unwrap().is_empty());
        assert_eq!(looks, 3);
    }

    #[test]
    fn a_late_stop_is_heard_while_one_scan_is_written() {
        let scans = [large(0, 1.0)];
        for free in 0..=4 {
            let mut w = Writer::new();
            let (got, _) = stopping(free, |stopped| {
                write(&mut w, &scans, &[0], "part", 1, 2, stopped)
            });
            if free < 4 {
                assert_eq!(got.unwrap_err(), WriteError::Cancelled, "{free}");
            } else {
                assert_eq!(got.unwrap().len(), 1);
            }
        }
    }
}
