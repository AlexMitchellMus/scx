// Moved from solidcore `solidcore/crates/solidcore/src/geom/hash_table.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/inc/SmHashTable.h`.
// Changes: `ObjsInVoxels::find_coincident_pairs` takes no `&Kernel` (it read only
// `xsect_tol3d`, whose one reading of the kernel, the `SM_USE_DEFAULT` sentinel, is gone:
// the tolerances are `tol3d` of the sums); `SolidError::InvalidInput` became `NumError::InvalidInput`
// (same operation, reason and text). `ObjsInVoxels::map_point_to_voxel` and
// `ObjsInVoxels::map_voxel_index_to_bbox` read the box's corner by `Extent3d::min()` (the
// field is the crate's own at the pin). The tests that built a kernel
// (`add_neighbours_and_find_pairs`,
// `wr12_single_voxel_clusters_report_all_unique_pairs_without_mutation`,
// `wr12_voxel_boundary_deduplication_and_limit_index_and_histogram`,
// `wr13_auto_growth_and_voxel_reuse`) build none. Paths otherwise
// (`Extent3d`, `tol3d`, `Point3`, `Vec3` from `scx-num`). A `PointItem`'s position and
// tolerance are one `Option<Placed>`, `None` once removed (upstream: `Vec3::UNDEF` and
// `SM_UNDEF_DOUBLE`); `ObjsInVoxels::add`, `ObjsInVoxels::remove`,
// `ObjsInVoxels::find_coincident_pairs` and the test helper `point_item_bits` follow.
// Results unchanged.
// Then the transcendental functions became `fmath`'s (correctly rounded, the same bits on every
// platform) in place of the C library's, so results may differ from the pin's in the last bit.
// Then `tol3d` went (`f64::abs` in its place): the pair tolerance is the sum's `abs()`.
// Then the inside-out empty box went: an unsized model's box is `None` (`bbox()` answers
// `Option<Extent3d>`), and `map_voxel_index_to_bbox` answers `None` where it answered `Init()`.
// Then an extent's ends became finite: `map_voxel_index_to_bbox` closes the last voxel on each
// axis on the box's max where upstream's `min + n * step` rounds to infinity, and answers `None`
// for a voxel past the counts with an end past the `f64` range; other ends are unchanged.
//! Voxel bucket hash of point-located items for fast coincident-pair searches
//!
//! Iteration order is deterministic and documented: [`ObjsInVoxels::find_coincident_pairs`]
//! walks the used buckets in the order they were first used, and each bucket's chain in
//! insertion order (a removal unlinks, it never reorders). Nothing is hashed by address
//! or by a seeded hasher, so the same calls give the same pairs in the same order on
//! every run and platform. The module stays public: the healing passes that find
//! coincident vertices and edges build on it.
//! (`SmObjsInVoxels`), over the linked-bucket hash table it is built on
//! (`SmHashTable`).
//!
//! Upstream: `source/SMLib/inc/SmHashTable.h`.
//!
//! | Rust                                        | Upstream                                         |
//! |---------------------------------------------|--------------------------------------------------|
//! | [`ObjsInVoxels`]                            | `SmObjsInVoxels<TYPE>`                           |
//! | [`ObjsInVoxels::new`]                       | `SmObjsInVoxels::SmObjsInVoxels`                 |
//! | `Drop` (implicit)                           | `SmObjsInVoxels::~SmObjsInVoxels`                |
//! | [`ObjsInVoxels::set_size`]                  | `SmObjsInVoxels::SetSize`                        |
//! | `inc_max_item_count` (private)              | `SmObjsInVoxels::IncMaxItemCount`                |
//! | [`ObjsInVoxels::map_indices_to_voxel_index`] | `SmObjsInVoxels::MapIndicesToVoxelIndex`        |
//! | [`ObjsInVoxels::map_voxel_index_to_indices`] | `SmObjsInVoxels::MapVoxelIndexToIndices`        |
//! | [`ObjsInVoxels::map_point_to_voxel`]        | `SmObjsInVoxels::MapPointToVoxel`                |
//! | [`ObjsInVoxels::map_voxel_index_to_bbox`]   | `SmObjsInVoxels::MapVoxelIndexToBBox`            |
//! | [`ObjsInVoxels::find_point_items`]          | `SmObjsInVoxels::FindPointItems`                 |
//! | [`ObjsInVoxels::add`] | `SmObjsInVoxels::Add`                |
//! | [`ObjsInVoxels::remove`]                    | `SmObjsInVoxels::Remove`                         |
//! | [`ObjsInVoxels::find_coincident_pairs`]     | `SmObjsInVoxels::FindCoincidentPairs`            |
//! | [`ObjsInVoxels::point_items`], [`ObjsInVoxels::hash_table`], ... | `GetPointItems`, `m_sHashTable`, ... |
//! | [`PointItem`]                               | `SmPointItem<TYPE>`                              |
//! | [`HashTable`]                               | `SmHashTable<TYPE>` (template bodies this unit needs) |
//! | [`HashTable::inc_max_item_count`] | `SmHashTable::IncMaxItemCount` |
//! | [`HashTable::add`] | `SmHashTable::Add`                         |
//! | [`HashTable::remove`]                       | `SmHashTable::Remove`                            |
//! | [`BucketItem`]                              | `SmBucketItem<TYPE>`                             |
//! | [`gap_histogram_index`]                     | `SM_HISTOGRAM_GAPSIZE_INDEX`                     |
//! | `voxel_along` (private)                     | the `(ULONG)double` conversions of `MapPointToVoxel` (clamped, not wrapped) |
//!
//! Deviations:
//! * Pointers become indices: a bucket item's `m_sItem` (a `SmPointItem*` into
//!   `m_sPointItems`) is the point-item index, the bucket / used-bucket links are
//!   bucket-item indices, `SM_UNDEF_ULONG` bucket indices and voxel indices are
//!   `None`. Growing the arrays therefore never invalidates anything. Capacities
//!   (`GetDataSize`) are still tracked so growth happens at the same moments, and the
//!   all-removed growth path preserves existing records instead of zeroing them (WR-13).
//! * Upstream undefined behaviour (a bucket index past the table, a voxel model
//!   with a box but zero voxels in `Add`, an empty explicit bucket list, a zero
//!   divisor in `MapVoxelIndexToIndices`) returns [`NumError::InvalidInput`]
//!   (or, for an empty bucket list, checks no bucket).
//! * `Add` enters an item in every voxel that its tolerance reaches. Upstream enters it only
//!   across one face on each axis, and so loses a pair across an edge's or a corner's
//!   opposite voxels, or with a tolerance that reaches both sides of a voxel
//!   (`bug:voxel-corner-pair-lost`). A refused placement leaves no point item without a
//!   voxel.
//! * Voxel dimension products are checked before changing the model; overflow
//!   returns `InvalidInput` instead of silently wrapping as upstream does.
//! * `FindCoincidentPairs` on a bucket item without a point item skips it (upstream
//!   dereferences `NULL`).
//! * Debug-only code (`SM_DEBUG_CODE`, asserts, `pOptBrep` drawing), `Dump`,
//!   `Draw`, `AssertValid`, `operator=` / `operator==` are not ported (`Clone`
//!   covers assignment).

use std::collections::BTreeSet;

use scx_num::error::{Invalid, Limit};
use scx_num::extent3d::Extent3d;
use scx_num::math::Point3;
use scx_num::{NumError, Result};

/// Number of gap-size histogram buckets (`SM_HISTOGRAM_GAPSIZE_BUCKETCNT`).
pub const GAP_HISTOGRAM_BUCKETS: usize = 11;

/// The room [`ObjsInVoxels::add`] makes before it places an item (upstream's centre + 6
/// neighbours); more placements make their own.
const MAX_ITEMS_PER_ADD: usize = 7;

/// Histogram bucket of a gap length (`SM_HISTOGRAM_GAPSIZE_INDEX`):
/// `10` above `10`, `floor(log10(gap)) + 9` above `1e-6`, then `2`, `1`, `0`.
#[must_use]
pub fn gap_histogram_index(gap: f64) -> usize {
    if gap > 10.0 {
        10
    } else if gap > 1e-6 {
        (scx_num::fmath::log10(gap).floor() + 9.0) as usize
    } else if gap > 1e-8 {
        2
    } else {
        usize::from(gap > 1e-10)
    }
}

/// The voxel along one axis of `n >= 1` voxels each `step` wide, for a point `offset` past the
/// box's near side: a point before the near side is in the first voxel, one past the far side in
/// the last. The sign test is on the offset, not the quotient, so a zero-width axis (`step` of
/// `0.0` or `-0.0`) still puts a point before the box in the first voxel. NaN (a NaN
/// coordinate, or `0 / 0` at the near side of a zero-width axis) is the first voxel, the same as
/// the saturating cast gives; it is stated so the answer does not rest on that rule. Upstream
/// casts the quotient to `unsigned long` first, which is undefined for a negative value and
/// wrapped to the last voxel on the reference build.
fn voxel_along(offset: f64, step: f64, n: usize) -> usize {
    if offset.is_nan() || offset < 0.0 {
        0
    } else {
        ((offset / step.abs()) as usize).min(n - 1)
    }
}

/// Growth rule of the item arrays (`SmHashTable::InitSize` / `IncMaxItemCount`):
/// `max((ULONG)(1.5 * n), n + 64)`.
fn grown_capacity(n: usize) -> usize {
    ((1.5 * n as f64) as usize).max(n.wrapping_add(64))
}

/// One entry of a [`HashTable`] bucket (`SmBucketItem`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BucketItem {
    /// First item of the next used bucket; only set on a bucket's first item
    /// (`m_pNextUsedBucket`).
    pub next_used_bucket: Option<usize>,
    /// Next item in the same bucket (`m_pNextBucketItem`).
    pub next_bucket_item: Option<usize>,
    /// Bucket holding the item; `None` marks a removed item (`m_lBucketIndex`
    /// `== SM_UNDEF_ULONG`).
    pub bucket_index: Option<usize>,
    /// The hashed item: for [`ObjsInVoxels`] the index of its [`PointItem`]
    /// (`m_sItem`).
    pub item: Option<usize>,
    /// Caller id stored with the item (`m_lItemId`).
    pub item_id: usize,
}

impl BucketItem {
    /// A removed bucket item (`IsRemovedBucketItem`).
    #[must_use]
    pub fn is_removed(&self) -> bool {
        self.bucket_index.is_none()
    }
}

/// Bucket sort of items into linked buckets with a linked list of the used
/// buckets (`SmHashTable`, the members [`ObjsInVoxels`] needs).
///
/// Items are appended to one array and never moved: removed items stay as
/// unlinked records.
#[derive(Debug, Clone, Default)]
pub struct HashTable {
    /// First item of each bucket (`m_sBuckets`).
    buckets: Vec<Option<usize>>,
    /// Every added item, removed ones included (`m_sBucketItems`).
    bucket_items: Vec<BucketItem>,
    /// Allocated item slots (`m_sBucketItems.GetDataSize()`).
    capacity: usize,
    /// Removed items still in `bucket_items` (`m_lRemovedBucketItemCount`).
    removed_bucket_item_count: usize,
    /// First item of the most recently used bucket (`m_pUsedBuckets`).
    used_buckets: Option<usize>,
    /// Length of the used-bucket list (`m_lUsedBucketCount`).
    used_bucket_count: usize,
}

impl HashTable {
    /// Empties the table and sizes it (`SmHashTable(lItemEstimate, lBucketCount)`).
    ///
    /// # Errors
    ///
    /// As [`HashTable::init_size`].
    pub fn new(item_estimate: usize, bucket_count: usize) -> Result<Self> {
        let mut t = Self::default();
        t.init_size(item_estimate, bucket_count)?;
        Ok(t)
    }

    /// Empties every bucket, sets `bucket_count` buckets and reserves item slots
    /// for `item_estimate` items (`InitSize`).
    ///
    /// # Errors
    ///
    /// [`NumError::Exhausted`] when `bucket_count` buckets cannot be allocated.
    pub fn init_size(&mut self, item_estimate: usize, bucket_count: usize) -> Result<()> {
        self.used_buckets = None;
        self.buckets.clear();
        self.buckets
            .try_reserve_exact(bucket_count)
            .map_err(|_| NumError::Exhausted {
                operation: "geom::hash_table::HashTable::init_size",
                limit: Limit::Allocation {
                    count: bucket_count,
                },
            })?;
        self.buckets.resize(bucket_count, None);
        self.bucket_items.clear();
        self.capacity = 0;
        if item_estimate > 0 {
            self.capacity = grown_capacity(item_estimate);
        }
        self.used_bucket_count = 0;
        self.removed_bucket_item_count = 0;
        Ok(())
    }

    /// Grows the item capacity without changing existing records or links
    /// (`IncMaxItemCount`); unlike upstream, this preserves removed records.
    pub fn inc_max_item_count(&mut self) {
        self.capacity = grown_capacity(self.capacity);
    }

    /// Bucket heads (`GetBuckets`).
    #[must_use]
    pub fn buckets(&self) -> &[Option<usize>] {
        &self.buckets
    }

    /// Every item record, removed ones included (`GetBucketItems`).
    #[must_use]
    pub fn bucket_items(&self) -> &[BucketItem] {
        &self.bucket_items
    }

    /// Allocated item slots (`GetBucketItems().GetDataSize()`).
    #[must_use]
    pub fn capacity(&self) -> usize {
        self.capacity
    }

    /// First item of the most recently used bucket (`GetUsedBucket(0)`).
    #[must_use]
    pub fn first_used_bucket(&self) -> Option<usize> {
        self.used_buckets
    }

    /// Number of buckets (`GetBucketCount`).
    #[must_use]
    pub fn bucket_count(&self) -> usize {
        self.buckets.len()
    }

    /// Number of used buckets (`GetUsedBucketCount`).
    #[must_use]
    pub fn used_bucket_count(&self) -> usize {
        self.used_bucket_count
    }

    /// Item records, removed ones included (`GetTotalBucketItemCount`).
    #[must_use]
    pub fn total_bucket_item_count(&self) -> usize {
        self.bucket_items.len()
    }

    /// Items still in buckets (`GetUsedBucketItemCount`; wraps like the
    /// upstream `ULONG`).
    #[must_use]
    pub fn used_bucket_item_count(&self) -> usize {
        self.bucket_items
            .len()
            .wrapping_sub(self.removed_bucket_item_count)
    }

    /// Removed item records (`GetRemovedBucketItemCount`).
    #[must_use]
    pub fn removed_bucket_item_count(&self) -> usize {
        self.removed_bucket_item_count
    }

    /// Adds `item` to bucket `bucket_index` with id `item_id` (`Add`):
    /// the first item of an empty bucket is pushed on the used-bucket list,
    /// later items go second in their bucket.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when `bucket_index` is not a bucket.
    pub fn add(&mut self, item: usize, bucket_index: usize, item_id: usize) -> Result<()> {
        let Some(&head) = self.buckets.get(bucket_index) else {
            return Err(NumError::InvalidInput {
                operation: "geom::hash_table::HashTable::add",
                reason: Invalid::IndexOutside,
            });
        };
        if self.bucket_items.len() == self.capacity {
            self.inc_max_item_count();
        }
        let new = self.bucket_items.len();
        let mut rec = BucketItem {
            next_used_bucket: None,
            next_bucket_item: None,
            bucket_index: Some(bucket_index),
            item: Some(item),
            item_id,
        };
        match head {
            None => {
                rec.next_used_bucket = self.used_buckets;
                self.used_buckets = Some(new);
                self.used_bucket_count = self.used_bucket_count.wrapping_add(1);
                rec.next_bucket_item = None;
                if let Some(b) = self.buckets.get_mut(bucket_index) {
                    *b = Some(new);
                }
            }
            Some(h) => {
                if let Some(hr) = self.bucket_items.get_mut(h) {
                    rec.next_bucket_item = hr.next_bucket_item;
                    hr.next_bucket_item = Some(new);
                }
                rec.next_used_bucket = None;
            }
        }
        self.bucket_items.push(rec);
        Ok(())
    }

    fn rec(&mut self, i: usize) -> Option<&mut BucketItem> {
        self.bucket_items.get_mut(i)
    }

    /// Unlinks the items at `indices` from their buckets and marks them removed
    /// (`Remove`); already removed (or out-of-range) entries are skipped.
    /// Returns the number of items removed.
    pub fn remove(&mut self, indices: &[usize]) -> usize {
        let mut removed = 0usize;
        for &idx in indices {
            let Some(bi) = self.bucket_items.get(idx).copied() else {
                continue;
            };
            let Some(b) = bi.bucket_index.filter(|&b| b < self.buckets.len()) else {
                continue;
            };
            let head = self.buckets.get(b).copied().flatten();
            if head != Some(idx) {
                // linear search of the bucket for the item pointing at idx
                let mut cur = head;
                while let Some(c) = cur {
                    let Some(cr) = self.rec(c) else { break };
                    if cr.next_bucket_item == Some(idx) {
                        cr.next_bucket_item = bi.next_bucket_item;
                        break;
                    }
                    cur = cr.next_bucket_item;
                }
            } else if self.used_buckets == Some(idx) {
                if let Some(n) = bi.next_bucket_item {
                    if let Some(nr) = self.rec(n) {
                        nr.next_used_bucket = bi.next_used_bucket;
                    }
                    self.used_buckets = Some(n);
                    if let Some(s) = self.buckets.get_mut(b) {
                        *s = Some(n);
                    }
                } else {
                    self.used_buckets = bi.next_used_bucket;
                    if let Some(s) = self.buckets.get_mut(b) {
                        *s = None;
                    }
                    self.used_bucket_count = self.used_bucket_count.wrapping_sub(1);
                }
            } else {
                // linear search of the used-bucket list for the bucket before idx
                let mut cur = self.used_buckets;
                while let Some(c) = cur {
                    let Some(cr) = self.bucket_items.get(c).copied() else {
                        break;
                    };
                    if cr.next_used_bucket == Some(idx) {
                        if let Some(n) = bi.next_bucket_item {
                            if let Some(nr) = self.rec(n) {
                                nr.next_used_bucket = bi.next_used_bucket;
                            }
                            if let Some(pr) = self.rec(c) {
                                pr.next_used_bucket = Some(n);
                            }
                            if let Some(s) = self.buckets.get_mut(b) {
                                *s = Some(n);
                            }
                        } else {
                            if let Some(pr) = self.rec(c) {
                                pr.next_used_bucket = bi.next_used_bucket;
                            }
                            if let Some(s) = self.buckets.get_mut(b) {
                                *s = None;
                            }
                            self.used_bucket_count = self.used_bucket_count.wrapping_sub(1);
                        }
                        break;
                    }
                    cur = cr.next_used_bucket;
                }
            }
            self.removed_bucket_item_count = self.removed_bucket_item_count.wrapping_add(1);
            removed += 1;
            if let Some(r) = self.rec(idx) {
                r.next_used_bucket = None;
                r.next_bucket_item = None;
                r.bucket_index = None;
            }
        }
        removed
    }
}

/// An item placed into a voxel with its position and tolerance (`SmPointItem`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointItem<T> {
    /// The hashed object (`m_sTgtItem`).
    pub item: T,
    /// Where it was placed; `None` once [removed](ObjsInVoxels::remove).
    pub placed: Option<Placed>,
}

/// A point item's position and tolerance (`m_sTgtPoint3d`, `m_sTgtZoneTol3d`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placed {
    /// Its position.
    pub point: Point3,
    /// Its zone tolerance.
    pub zone_tol: f64,
}

/// The voxel a point maps to ([`ObjsInVoxels::map_point_to_voxel`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VoxelHit {
    /// Voxel (bucket) index `iz * (nx * ny) + iy * nx + ix`.
    pub index: usize,
    /// The voxel's box (`pOptFoundVoxelExtent3d`).
    pub extent: Extent3d,
    /// Voxel x index.
    pub ix: usize,
    /// Voxel y index.
    pub iy: usize,
    /// Voxel z index.
    pub iz: usize,
}

/// Options of [`ObjsInVoxels::find_coincident_pairs`].
#[derive(Debug, Default)]
pub struct FindPairsOptions<'a> {
    /// Skip pairs whose two items both have an id (point-item index) below this
    /// (`pOptLimitIndx`; checked on a previous call); `None` checks all pairs.
    pub limit_index: Option<usize>,
    /// Buckets to check (`pOptBucketIndices`); `None` walks every used bucket.
    pub buckets: Option<&'a [usize]>,
    /// Gap-size histogram accumulator (`pOptHistogram`).
    pub histogram: Option<&'a mut [u64; GAP_HISTOGRAM_BUCKETS]>,
}

/// Coincident pairs found by [`ObjsInVoxels::find_coincident_pairs`], as
/// point-item indices (`rCoin1`, `rCoin2`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CoincidentPairs {
    /// First member of each pair.
    pub first: Vec<usize>,
    /// Second member of each pair.
    pub second: Vec<usize>,
}

/// Items hashed into a regular grid of voxels by position; an item is also entered in
/// every other voxel that its tolerance reaches, so coincident items always share a voxel
/// (`SmObjsInVoxels`).
#[derive(Debug, Clone)]
pub struct ObjsInVoxels<T> {
    /// One bucket per voxel (`m_sHashTable`).
    hash: HashTable,
    /// Voxels along x (`m_lXCnt`).
    x_cnt: usize,
    /// Voxels along y (`m_lYCnt`).
    y_cnt: usize,
    /// Voxels along z (`m_lZCnt`).
    z_cnt: usize,
    /// Box of all voxels (`m_sBBox`).
    bbox: Option<Extent3d>,
    /// Removed point items (`m_lRemovedPointItemCount`; never reset, as upstream).
    removed_point_item_count: usize,
    /// One entry per (item, voxel) placement (`m_sPointItems`).
    point_items: Vec<PointItem<T>>,
    /// Allocated point-item slots (`m_sPointItems.GetDataSize()`).
    point_capacity: usize,
}

impl<T> Default for ObjsInVoxels<T> {
    /// An unsized, empty model (`SetSize(0, 0, 0, NULL, 0)`).
    fn default() -> Self {
        Self {
            hash: HashTable::default(),
            x_cnt: 0,
            y_cnt: 0,
            z_cnt: 0,
            bbox: None,
            removed_point_item_count: 0,
            point_items: Vec::new(),
            point_capacity: 0,
        }
    }
}

impl<T: Copy + PartialEq> ObjsInVoxels<T> {
    /// A model of `x_cnt * y_cnt * z_cnt` voxels over `bbox` (`None`: not sized)
    /// with room for `item_estimate` items (`SmObjsInVoxels(...)`).
    ///
    /// # Errors
    ///
    /// As [`ObjsInVoxels::set_size`] (one bucket per voxel).
    pub fn new(
        x_cnt: usize,
        y_cnt: usize,
        z_cnt: usize,
        bbox: Option<&Extent3d>,
        item_estimate: usize,
    ) -> Result<Self> {
        let mut v = Self {
            hash: HashTable::default(),
            x_cnt: 0,
            y_cnt: 0,
            z_cnt: 0,
            bbox: None,
            removed_point_item_count: 0,
            point_items: Vec::new(),
            point_capacity: 0,
        };
        v.set_size(x_cnt, y_cnt, z_cnt, bbox, item_estimate)?;
        Ok(v)
    }

    fn voxel_count(&self) -> usize {
        self.x_cnt.wrapping_mul(self.y_cnt).wrapping_mul(self.z_cnt)
    }

    /// Empties the model and redefines its voxels (`SetSize`).
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when the voxel dimensions overflow, leaving
    /// the model unchanged. Otherwise, as [`HashTable::init_size`] (one bucket
    /// per voxel).
    pub fn set_size(
        &mut self,
        x_cnt: usize,
        y_cnt: usize,
        z_cnt: usize,
        bbox: Option<&Extent3d>,
        item_estimate: usize,
    ) -> Result<()> {
        // A zero factor makes the mathematical voxel product zero; preserve the
        // pre-existing behaviour (upstream's wrapped product is also zero) instead of
        // letting an intermediate overflow reject it.
        let voxel_count = if x_cnt == 0 || y_cnt == 0 || z_cnt == 0 {
            0
        } else {
            x_cnt
                .checked_mul(y_cnt)
                .and_then(|xy| xy.checked_mul(z_cnt))
                .ok_or(NumError::InvalidInput {
                    operation: "geom::hash_table::ObjsInVoxels::set_size",
                    reason: Invalid::Overflows,
                })?
        };
        self.x_cnt = x_cnt;
        self.y_cnt = y_cnt;
        self.z_cnt = z_cnt;
        self.bbox = bbox.copied();
        self.hash.init_size(item_estimate, voxel_count)?;
        self.point_items.clear();
        self.point_capacity = 0;
        if item_estimate > 0 {
            self.point_capacity = self.hash.capacity();
        }
        Ok(())
    }

    /// Grows the point-item and bucket-item capacities together
    /// (`IncMaxItemCount`).
    fn inc_max_item_count(&mut self) {
        self.hash.inc_max_item_count();
        self.point_capacity = self.hash.capacity();
    }

    /// The placed items (`GetPointItems`).
    #[must_use]
    pub fn point_items(&self) -> &[PointItem<T>] {
        &self.point_items
    }

    /// Number of placed items, removed ones included (`GetSize`).
    #[must_use]
    pub fn len(&self) -> usize {
        self.point_items.len()
    }

    /// True when no item was placed.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.point_items.is_empty()
    }

    /// The voxel bucket table (`m_sHashTable`).
    #[must_use]
    pub fn hash_table(&self) -> &HashTable {
        &self.hash
    }

    /// Voxel counts along x, y and z.
    #[must_use]
    pub fn counts(&self) -> (usize, usize, usize) {
        (self.x_cnt, self.y_cnt, self.z_cnt)
    }

    /// Box of all voxels, `None` when the model is not sized.
    #[must_use]
    pub const fn bbox(&self) -> Option<Extent3d> {
        self.bbox
    }

    /// Removed point items (`m_lRemovedPointItemCount`).
    #[must_use]
    pub fn removed_point_item_count(&self) -> usize {
        self.removed_point_item_count
    }

    /// Allocated point-item slots (`GetPointItems().GetDataSize()`).
    #[must_use]
    pub fn point_capacity(&self) -> usize {
        self.point_capacity
    }

    /// Voxel index of voxel `(ix, iy, iz)` (`MapIndicesToVoxelIndex`).
    #[must_use]
    pub fn map_indices_to_voxel_index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        iz.wrapping_mul(self.x_cnt.wrapping_mul(self.y_cnt))
            .wrapping_add(iy.wrapping_mul(self.x_cnt))
            .wrapping_add(ix)
    }

    /// `(ix, iy, iz)` of voxel `index` (`MapVoxelIndexToIndices`).
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when `x_cnt * y_cnt` is zero (a division by zero
    /// upstream).
    pub fn map_voxel_index_to_indices(&self, index: usize) -> Result<(usize, usize, usize)> {
        let xy = self.x_cnt.wrapping_mul(self.y_cnt);
        if xy == 0 {
            return Err(NumError::InvalidInput {
                operation: "geom::hash_table::ObjsInVoxels::map_voxel_index_to_indices",
                reason: Invalid::NoVoxels,
            });
        }
        let iz = index / xy;
        let iy = index.wrapping_sub(iz.wrapping_mul(xy)) / self.x_cnt;
        let ix = index
            .wrapping_sub(iz.wrapping_mul(xy))
            .wrapping_sub(iy.wrapping_mul(self.x_cnt));
        Ok((ix, iy, iz))
    }

    /// The voxel containing `p` (`MapPointToVoxel`); points outside the box map
    /// to a boundary voxel. `None` when the model has no box or no voxels.
    #[must_use]
    pub fn map_point_to_voxel(&self, p: Point3) -> Option<VoxelHit> {
        let bbox = self.bbox?;
        if self.voxel_count() == 0 {
            return None;
        }
        let dx = bbox.x_length() / self.x_cnt as f64;
        let dy = bbox.y_length() / self.y_cnt as f64;
        let dz = bbox.z_length() / self.z_cnt as f64;
        let ix = voxel_along(p.x - bbox.min().x, dx, self.x_cnt);
        let iy = voxel_along(p.y - bbox.min().y, dy, self.y_cnt);
        let iz = voxel_along(p.z - bbox.min().z, dz, self.z_cnt);
        let index = self.map_indices_to_voxel_index(ix, iy, iz);
        Some(VoxelHit {
            index,
            extent: self.map_voxel_index_to_bbox(index)?,
            ix,
            iy,
            iz,
        })
    }

    /// Box of voxel `index` (`MapVoxelIndexToBBox`); `None` when the model has no box
    /// or no voxels, the index is out of range, or a corner is not finite or out of order
    /// (where upstream ignores the `SetMinMax` failure and answers the `Init()` box).
    ///
    /// Each end is upstream's `min + i * step`, save that the last voxel on each axis closes
    /// on the box's max where that rounds to infinity (a box that reaches the end of the `f64`
    /// range). An index past the counts extrapolates the grid, as upstream does, and has no
    /// box where an end is past the `f64` range.
    #[must_use]
    pub fn map_voxel_index_to_bbox(&self, index: usize) -> Option<Extent3d> {
        let bbox = self.bbox?;
        if self.voxel_count() == 0 {
            return None;
        }
        let (ix, iy, iz) = self.map_voxel_index_to_indices(index).ok()?;
        let (lo, hi) = (bbox.min(), bbox.max());
        // The end after `i` steps of `1 / n` of `[lo, hi]`; the grid's last end is the box's
        // max where the steps round past the `f64` range.
        let end = |lo: f64, hi: f64, i: usize, n: usize| {
            let e = lo + i as f64 * ((hi - lo) / n as f64);
            if i == n && !e.is_finite() { hi } else { e }
        };
        let (nx, ny, nz) = (self.x_cnt, self.y_cnt, self.z_cnt);
        Extent3d::from_bounds(
            end(lo.x, hi.x, ix, nx),
            end(lo.y, hi.y, iy, ny),
            end(lo.z, hi.z, iz, nz),
            end(lo.x, hi.x, ix + 1, nx),
            end(lo.y, hi.y, iy + 1, ny),
            end(lo.z, hi.z, iz + 1, nz),
        )
    }

    /// Indices of every point item (removed ones included) holding `item`
    /// (`FindPointItems`).
    #[must_use]
    pub fn find_point_items(&self, item: T) -> Vec<usize> {
        self.point_items
            .iter()
            .enumerate()
            .filter(|(_, pi)| pi.item == item)
            .map(|(i, _)| i)
            .collect()
    }

    /// Places `item` at `point` in its voxel and in every voxel that `zone_tol`
    /// reaches (`Add`). Returns the voxel index, or `None` with no box;
    /// used voxels are added once to `updated`.
    ///
    /// The voxels are a block: on each axis, those from `point - zone_tol` to
    /// `point + zone_tol`. Two items no farther apart than the sum of their tolerances have
    /// ranges that overlap on each axis, so they share a voxel. A tolerance of many voxels
    /// takes as many placements as the block has voxels.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when the model has a box but no voxels.
    pub fn add(
        &mut self,
        item: T,
        point: Point3,
        zone_tol: f64,
        mut updated: Option<&mut Vec<usize>>,
    ) -> Result<Option<usize>> {
        let Some(bbox) = self.bbox else {
            return Ok(None);
        };
        let Some(hit) = self.map_point_to_voxel(point) else {
            return Err(NumError::InvalidInput {
                operation: "geom::hash_table::ObjsInVoxels::add",
                reason: Invalid::NoVoxels,
            });
        };
        while self.point_items.len() + MAX_ITEMS_PER_ADD > self.point_capacity {
            self.inc_max_item_count();
        }
        let v = hit.index;
        let pi = PointItem {
            item,
            placed: Some(Placed { point, zone_tol }),
        };
        // The voxels of one call are all different: only the caller's entries can repeat one.
        let held: BTreeSet<usize> = updated.iter().flat_map(|u| u.iter().copied()).collect();
        let mut note = |voxel: usize| {
            if let Some(u) = updated.as_deref_mut()
                && !held.contains(&voxel)
            {
                u.push(voxel);
            }
        };
        self.place(pi, v)?;
        note(v);
        let [xs, ys, zs] = self.reached(&bbox, point, zone_tol);
        for iz in zs {
            for iy in ys.clone() {
                for ix in xs.clone() {
                    let voxel = self.map_indices_to_voxel_index(ix, iy, iz);
                    if voxel == v {
                        continue;
                    }
                    if self.point_items.len() == self.point_capacity {
                        self.inc_max_item_count();
                    }
                    self.place(pi, voxel)?;
                    note(voxel);
                }
            }
        }
        Ok(Some(v))
    }

    /// The voxels of [`ObjsInVoxels::add`] on each axis of `bbox`, for a point in a model
    /// that has voxels.
    fn reached(
        &self,
        bbox: &Extent3d,
        point: Point3,
        zone_tol: f64,
    ) -> [core::ops::RangeInclusive<usize>; 3] {
        // a pair is compared with the size of its tolerances' sum; a NaN gives no pair
        let tol = if zone_tol.is_nan() {
            0.0
        } else {
            zone_tol.abs()
        };
        // Each end is rounded outward and `voxel_along` never decreases, so ranges that meet
        // exactly meet here too.
        let along = |c: f64, near: f64, length: f64, n: usize| {
            let step = length / n as f64;
            let lo = voxel_along((c - tol).next_down() - near, step, n);
            let hi = voxel_along((c + tol).next_up() - near, step, n);
            lo..=hi
        };
        let near = bbox.min();
        [
            along(point.x, near.x, bbox.x_length(), self.x_cnt),
            along(point.y, near.y, bbox.y_length(), self.y_cnt),
            along(point.z, near.z, bbox.z_length(), self.z_cnt),
        ]
    }

    /// Appends one point item and enters it in `voxel`.
    fn place(&mut self, pi: PointItem<T>, voxel: usize) -> Result<()> {
        // the bucket first: a refusal leaves no point item without a voxel
        let idx = self.point_items.len();
        self.hash.add(idx, voxel, idx)?;
        self.point_items.push(pi);
        Ok(())
    }

    /// Takes every placement of `item` out of its voxel and marks its point
    /// items removed (their [`PointItem::placed`] becomes `None`); the records stay in
    /// place (`Remove`). Returns the number of bucket items
    /// removed.
    pub fn remove(&mut self, item: T) -> usize {
        let found = self.find_point_items(item);
        let n = self.hash.remove(&found);
        self.removed_point_item_count = self.removed_point_item_count.wrapping_add(n);
        for i in found {
            if let Some(pi) = self.point_items.get_mut(i) {
                pi.placed = None;
            }
        }
        n
    }

    /// Pairs of point items sharing a voxel whose distance is below the
    /// intersection tolerance `SmXSectTol3d(tolA + tolB)` (compared squared),
    /// each pair of items listed once (`FindCoincidentPairs`).
    ///
    /// Every pair of items within a bucket is compared, except, with
    /// `opts.limit_index`, a pair whose two items are both below it. The histogram,
    /// when given, accumulates every gap compared.
    ///
    /// # Errors
    ///
    /// [`NumError::InvalidInput`] when `opts.buckets` names a bucket index past the
    /// table (undefined behaviour upstream).
    pub fn find_coincident_pairs(&mut self, opts: FindPairsOptions<'_>) -> Result<CoincidentPairs> {
        let FindPairsOptions {
            limit_index,
            buckets,
            mut histogram,
        } = opts;
        let mut out = CoincidentPairs::default();
        let mut heads: Vec<Option<usize>> = Vec::new();
        if let Some(list) = buckets {
            for &b in list {
                let Some(&h) = self.hash.buckets.get(b) else {
                    return Err(NumError::InvalidInput {
                        operation: "geom::hash_table::ObjsInVoxels::find_coincident_pairs",
                        reason: Invalid::IndexOutside,
                    });
                };
                heads.push(h);
            }
        } else {
            let mut cur = self.hash.used_buckets;
            while let Some(c) = cur {
                heads.push(Some(c));
                cur = self
                    .hash
                    .bucket_items
                    .get(c)
                    .and_then(|r| r.next_used_bucket);
            }
        }
        for head in heads {
            let mut beg = head.and_then(|h| self.hash.bucket_items.get(h).copied());
            while let Some(b) = beg {
                beg = b
                    .next_bucket_item
                    .and_then(|n| self.hash.bucket_items.get(n).copied());
                // this beg entry's point item
                let Some(beg_pi) = b.item else {
                    continue;
                };
                let mut end = b
                    .next_bucket_item
                    .and_then(|n| self.hash.bucket_items.get(n).copied());
                while let Some(e) = end {
                    end = e
                        .next_bucket_item
                        .and_then(|n| self.hash.bucket_items.get(n).copied());
                    // when asked - skip pairs with both point items below the limit index
                    // (presumably checked for coincidence on a previous call)
                    if limit_index.is_some_and(|lim| b.item_id < lim && e.item_id < lim) {
                        continue;
                    }
                    let Some(end_pi) = e.item else {
                        continue;
                    };
                    // (a removed item is unlinked from its bucket, so both are placed)
                    let (Some(end_item), Some(beg_item)) = (
                        self.point_items.get(end_pi).copied(),
                        self.point_items.get(beg_pi).copied(),
                    ) else {
                        continue;
                    };
                    let (Some(end_at), Some(beg_at)) = (end_item.placed, beg_item.placed) else {
                        continue;
                    };
                    let xs = (beg_at.zone_tol + end_at.zone_tol).abs();
                    let xs_sq = xs * xs;
                    let gap_sq = (beg_at.point - end_at.point).length_squared();
                    if let Some(h) = histogram.as_deref_mut()
                        && let Some(c) = h.get_mut(gap_histogram_index(gap_sq.sqrt()))
                    {
                        *c = c.wrapping_add(1);
                    }
                    if gap_sq < xs_sq {
                        let mut known = false;
                        for (&c1, &c2) in out.first.iter().zip(&out.second) {
                            let (Some(i1), Some(i2)) = (
                                self.point_items.get(c1).map(|p| p.item),
                                self.point_items.get(c2).map(|p| p.item),
                            ) else {
                                continue;
                            };
                            if i1 != beg_item.item && i1 != end_item.item {
                                continue;
                            }
                            if (i1 == beg_item.item && i2 == end_item.item)
                                || (i2 == beg_item.item && i1 == end_item.item)
                            {
                                known = true;
                                break;
                            }
                        }
                        if !known {
                            out.first.push(beg_pi);
                            out.second.push(end_pi);
                        }
                    }
                }
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::math::Point3;

    fn unit_box() -> Extent3d {
        Extent3d::spanning(Point3::ORIGIN, Point3::new(1.0, 1.0, 1.0)).unwrap()
    }

    fn sorted_item_pairs(v: &ObjsInVoxels<u32>, p: &CoincidentPairs) -> Vec<(u32, u32)> {
        assert_eq!(p.first.len(), p.second.len());
        let items = v.point_items();
        let mut pairs = Vec::new();
        for (&i, &j) in p.first.iter().zip(&p.second) {
            let a = items[i].item;
            let b = items[j].item;
            pairs.push((a.min(b), a.max(b)));
        }
        pairs.sort_unstable();
        pairs
    }

    fn point_item_bits(v: &ObjsInVoxels<u32>) -> Vec<[u64; 4]> {
        let mut out = Vec::new();
        for pi in v.point_items() {
            let Some(p) = pi.placed else {
                out.push([0; 4]);
                continue;
            };
            let x = p.point.x.to_bits();
            let y = p.point.y.to_bits();
            let z = p.point.z.to_bits();
            let t = p.zone_tol.to_bits();
            out.push([x, y, z, t]);
        }
        out
    }

    #[test]
    fn new_rejects_voxel_dimension_overflow() {
        assert!(matches!(
            ObjsInVoxels::<usize>::new(usize::MAX, usize::MAX, 1, None, 0),
            Err(NumError::InvalidInput {
                operation: "geom::hash_table::ObjsInVoxels::set_size",
                reason: Invalid::Overflows,
            })
        ));
    }

    #[test]
    fn new_keeps_zero_dimension_success_despite_intermediate_overflow() {
        // pre-existing behaviour: a zero factor makes the product zero, so even
        // MAX x MAX x 0 succeeds with zero buckets instead of rejecting
        let v = ObjsInVoxels::<usize>::new(usize::MAX, usize::MAX, 0, None, 0).unwrap();
        assert_eq!(v.counts(), (usize::MAX, usize::MAX, 0));
        assert_eq!(v.hash_table().bucket_count(), 0);
    }

    #[test]
    fn new_rejects_third_voxel_factor_overflow() {
        assert!(matches!(
            ObjsInVoxels::<usize>::new(1, usize::MAX, 2, None, 0),
            Err(NumError::InvalidInput {
                operation: "geom::hash_table::ObjsInVoxels::set_size",
                reason: Invalid::Overflows,
            })
        ));
    }

    #[test]
    fn overflowing_set_size_preserves_model() {
        let mut v = ObjsInVoxels::<usize>::new(2, 3, 4, Some(&unit_box()), 0).unwrap();
        v.add(7, Point3::new(0.2, 0.2, 0.2), 0.0, None).unwrap();
        let before = v.clone();

        assert!(matches!(
            v.set_size(usize::MAX, usize::MAX, 1, None, 10),
            Err(NumError::InvalidInput {
                operation: "geom::hash_table::ObjsInVoxels::set_size",
                reason: Invalid::Overflows,
            })
        ));
        assert_eq!(v.counts(), before.counts());
        assert_eq!(v.bbox(), before.bbox());
        assert_eq!(v.hash.bucket_count(), before.hash.bucket_count());
        assert_eq!(v.hash.buckets, before.hash.buckets);
        assert_eq!(v.hash.bucket_items, before.hash.bucket_items);
        assert_eq!(v.hash.capacity, before.hash.capacity);
        assert_eq!(v.hash.used_buckets, before.hash.used_buckets);
        assert_eq!(v.hash.used_bucket_count, before.hash.used_bucket_count);
        assert_eq!(
            v.hash.removed_bucket_item_count,
            before.hash.removed_bucket_item_count
        );
        assert_eq!(v.point_items(), before.point_items());
        assert_eq!(v.point_capacity(), before.point_capacity());
        assert_eq!(
            v.removed_point_item_count(),
            before.removed_point_item_count()
        );
    }

    #[test]
    fn voxel_dimensions_match_bucket_count() {
        let v = ObjsInVoxels::<usize>::new(2, 3, 4, None, 0).unwrap();
        assert_eq!(v.counts(), (2, 3, 4));
        assert_eq!(v.hash_table().bucket_count(), 24);
    }

    #[test]
    fn voxel_along_clamps_to_the_axis() {
        assert_eq!(voxel_along(-0.5, 0.25, 4), 0);
        assert_eq!(voxel_along(-3.2, 0.25, 4), 0);
        assert_eq!(voxel_along(f64::NEG_INFINITY, 0.25, 4), 0);
        assert_eq!(voxel_along(f64::NAN, 0.25, 4), 0);
        assert_eq!(voxel_along(0.975, 0.25, 4), 3);
        assert_eq!(voxel_along(1.0, 0.25, 4), 3);
        assert_eq!(voxel_along(1e19, 0.25, 4), 3);
        assert_eq!(voxel_along(f64::INFINITY, 0.25, 4), 3);
        assert_eq!(voxel_along(2.5, 1.0, 1), 0);
        // a zero-width axis, either sign of zero
        for w in [0.0, -0.0] {
            assert_eq!(voxel_along(-0.1, w, 4), 0);
            assert_eq!(voxel_along(0.0, w, 4), 0);
            assert_eq!(voxel_along(0.1, w, 4), 3);
        }
    }

    #[test]
    fn histogram_index() {
        assert_eq!(gap_histogram_index(0.0), 0);
        assert_eq!(gap_histogram_index(1e-9), 1);
        assert_eq!(gap_histogram_index(1e-7), 2);
        assert_eq!(gap_histogram_index(0.5), 8);
        assert_eq!(gap_histogram_index(10.0), 10);
        assert_eq!(gap_histogram_index(11.0), 10);
    }

    #[test]
    fn map_point_and_bbox() {
        let v: ObjsInVoxels<u32> = ObjsInVoxels::new(4, 2, 1, Some(&unit_box()), 0).unwrap();
        let h = v.map_point_to_voxel(Point3::new(0.6, 0.7, 0.5)).unwrap();
        assert_eq!((h.ix, h.iy, h.iz, h.index), (2, 1, 0, 6));
        assert_eq!(
            Some(h.extent),
            Extent3d::from_bounds(0.5, 0.5, 0.0, 0.75, 1.0, 1.0)
        );
        // before the box: the first voxel; past it: the last
        let h = v.map_point_to_voxel(Point3::new(-2.0, 0.1, 0.1)).unwrap();
        assert_eq!(h.ix, 0);
        let h = v.map_point_to_voxel(Point3::new(2.0, 0.1, 0.1)).unwrap();
        assert_eq!(h.ix, 3);
        assert_eq!(v.map_voxel_index_to_indices(6).unwrap(), (2, 1, 0));
        let u: ObjsInVoxels<u32> = ObjsInVoxels::new(2, 2, 2, None, 0).unwrap();
        assert!(u.map_point_to_voxel(Point3::ORIGIN).is_none());
        assert_eq!(u.map_voxel_index_to_bbox(0), None);
    }

    /// Voxels tile the model box with finite ends, including a box out to the end of the
    /// `f64` range, where `min + n * step` rounds past the max.
    #[test]
    fn voxels_tile_the_box_to_the_f64_range() {
        for (lo, hi) in [(0.0, f64::MAX), (f64::MAX / 2.0, f64::MAX), (0.0, 1.0)] {
            let b = Extent3d::from_bounds(lo, lo, lo, hi, hi, hi).unwrap();
            for n in 1..=7 {
                let v: ObjsInVoxels<u32> = ObjsInVoxels::new(n, 1, 1, Some(&b), 0).unwrap();
                let boxes: Vec<_> = (0..n)
                    .map(|i| v.map_voxel_index_to_bbox(i).unwrap())
                    .collect();
                assert_eq!(boxes[0].min().x, lo);
                assert_eq!(boxes[n - 1].max().x, hi);
                for w in boxes.windows(2) {
                    assert_eq!(w[0].max().x, w[1].min().x);
                }
            }
        }
    }

    #[test]
    fn add_neighbours_and_find_pairs() {
        let mut v: ObjsInVoxels<u32> = ObjsInVoxels::new(2, 1, 1, Some(&unit_box()), 0).unwrap();
        let mut upd = Vec::new();
        assert_eq!(
            v.add(1, Point3::new(0.5, 0.5, 0.5), 1e-3, Some(&mut upd))
                .unwrap(),
            Some(1)
        );
        assert_eq!(upd, vec![1, 0]);
        assert_eq!(v.len(), 2);
        assert_eq!(v.point_capacity(), 64);
        v.add(2, Point3::new(0.2, 0.5, 0.5), 1e-3, None).unwrap();
        v.add(3, Point3::new(0.2005, 0.5, 0.5), 1e-3, None).unwrap();
        let p = v
            .find_coincident_pairs(FindPairsOptions::default())
            .unwrap();
        // bucket 0 holds [item1, item3, item2]: every pair is compared, item3 and
        // item2 coincide
        assert_eq!(p.first.len(), 1);
        assert_eq!(v.hash_table().used_bucket_count(), 2);
        assert_eq!(v.remove(1), 2);
        assert_eq!(v.removed_point_item_count(), 2);
        assert_eq!(v.hash_table().removed_bucket_item_count(), 2);
        assert_eq!(v.hash_table().used_bucket_count(), 1);
        let mut hist = [0u64; GAP_HISTOGRAM_BUCKETS];
        let p = v
            .find_coincident_pairs(FindPairsOptions {
                histogram: Some(&mut hist),
                ..FindPairsOptions::default()
            })
            .unwrap();
        assert_eq!(p.first.len(), 1);
        assert_eq!(hist.iter().sum::<u64>(), 1);
        assert!(v.add(9, Point3::ORIGIN, 0.0, None).is_ok());
    }

    /// Two points on the two sides of a voxel's face, edge or corner, 3.5e-7 apart or less,
    /// are a pair with tolerances of 1e-6.
    #[test]
    fn a_pair_across_a_voxel_corner_is_found() {
        let d = 1e-7;
        for sides in 1..8_u8 {
            let at = |side: f64| {
                let on = |axis: u8| {
                    if sides & (1 << axis) == 0 {
                        0.3
                    } else {
                        0.5 + side * d
                    }
                };
                Point3::new(on(0), on(1), on(2))
            };
            let mut v = ObjsInVoxels::new(2, 2, 2, Some(&unit_box()), 0).unwrap();
            v.add(1_u32, at(-1.0), 1e-6, None).unwrap();
            v.add(2, at(1.0), 1e-6, None).unwrap();
            let p = v.find_coincident_pairs(FindPairsOptions::default());
            assert_eq!(sorted_item_pairs(&v, &p.unwrap()), [(1, 2)], "{sides:03b}");
        }
    }

    /// The pairs are those of a comparison of every item with every other, for tolerances
    /// from nothing to more than the whole box, and points in the box, past it and on the
    /// sides of the voxels.
    #[test]
    fn the_pairs_are_those_of_every_comparison() {
        let mut rng = scx_num::hash::Rng::new(0x0ce1);
        for round in 0..200 {
            let size = [1e-3, 1.0, 1e5][round % 3];
            let dims = [(); 3].map(|()| 1 + (rng.next_f64() * 5.0) as usize);
            let bbox = Extent3d::from_bounds(-size, 0.0, 0.0, size, size, 2.0 * size).unwrap();
            let mut v = ObjsInVoxels::new(dims[0], dims[1], dims[2], Some(&bbox), 0).unwrap();
            let mut placed: Vec<(Point3, f64)> = Vec::new();
            for item in 0..40_u32 {
                let [x, y, z] = [(); 3].map(|()| {
                    let eighth = (rng.next_f64() * 20.0).floor() / 8.0 - 1.25;
                    (eighth + rng.next_signed_unit() * 1e-3) * size
                });
                let p = Point3::new(x, y, z);
                let tol = size * [0.0, 1e-3, 0.1, 0.7][(rng.next_f64() * 4.0) as usize];
                v.add(item, p, tol, None).unwrap();
                placed.push((p, tol));
            }
            let mut want = Vec::new();
            for (j, (q, s)) in placed.iter().enumerate() {
                for (i, (p, t)) in placed.iter().enumerate().take(j) {
                    if (*p - *q).length_squared() < (t + s) * (t + s) {
                        want.push((i as u32, j as u32));
                    }
                }
            }
            want.sort_unstable();
            let p = v.find_coincident_pairs(FindPairsOptions::default());
            assert_eq!(sorted_item_pairs(&v, &p.unwrap()), want, "round {round}");
        }
    }

    /// A placement that the table refuses leaves no point item without a voxel.
    #[test]
    fn a_refused_placement_leaves_no_point_item() {
        let mut v = ObjsInVoxels::new(1, 1, 1, Some(&unit_box()), 0).unwrap();
        v.x_cnt = 2; // a voxel with no bucket, as a resize that failed leaves it
        assert!(v.add(1_u32, Point3::new(0.9, 0.5, 0.5), 0.0, None).is_err());
        assert!(v.is_empty());
        assert_eq!(v.hash_table().total_bucket_item_count(), 0);
    }

    /// The entries of the caller stay, and each voxel reached is in the list once.
    #[test]
    fn a_wide_placement_lists_each_voxel_once() {
        let n = 40;
        let mut v = ObjsInVoxels::new(n, n, n, Some(&unit_box()), 0).unwrap();
        let mut updated = vec![7, 3];
        let middle = Point3::new(0.5, 0.5, 0.5);
        for item in [1_u32, 2] {
            let at = v.add(item, middle, 1.0, Some(&mut updated)).unwrap();
            assert_eq!(updated[..3], [7, 3, at.unwrap()]);
            let mut all = updated.clone();
            all.sort_unstable();
            assert!(all.into_iter().eq(0..n * n * n));
        }
    }

    #[test]
    fn unsized_model_ignores_adds() {
        let mut v: ObjsInVoxels<u32> = ObjsInVoxels::new(0, 0, 0, None, 5).unwrap();
        assert_eq!(v.add(1, Point3::ORIGIN, 0.1, None).unwrap(), None);
        assert_eq!(v.point_capacity(), 69);
        let mut w: ObjsInVoxels<u32> = ObjsInVoxels::new(0, 1, 1, Some(&unit_box()), 0).unwrap();
        assert!(w.add(1, Point3::ORIGIN, 0.1, None).is_err());
    }

    #[test]
    fn wr12_single_voxel_clusters_report_all_unique_pairs_without_mutation() {
        // 3 coincident items in a single voxel: bucket 0 holds [10, 30, 20], so
        // (20, 30) does not involve the bucket head 10.
        let mut v3: ObjsInVoxels<u32> = ObjsInVoxels::new(1, 1, 1, Some(&unit_box()), 0).unwrap();
        let pts3 = [
            (10, Point3::new(0.25, 0.25, 0.25)),
            (20, Point3::new(0.2504, 0.25, 0.25)),
            (30, Point3::new(0.2508, 0.25, 0.25)),
        ];
        for (id, pt) in pts3 {
            v3.add(id, pt, 1e-3, None).unwrap();
        }
        assert_eq!(v3.len(), 3);
        let before3_items = v3.point_items().to_vec();
        let before3_bits = point_item_bits(&v3);
        let p3 = v3
            .find_coincident_pairs(FindPairsOptions::default())
            .unwrap();
        assert_eq!(p3.first, vec![0, 0, 2]);
        assert_eq!(p3.second, vec![2, 1, 1]);
        assert_eq!(sorted_item_pairs(&v3, &p3), [(10, 20), (10, 30), (20, 30)]);
        assert_eq!(v3.point_items(), before3_items.as_slice());
        assert_eq!(point_item_bits(&v3), before3_bits);

        // 4 coincident items in one voxel -> all 4 * 3 / 2 = 6 unique pairs, and a
        // 5-item voxel whose head (item 1) is far away still reports all 6 pairs.
        let cluster4 = [
            (4, Point3::new(0.75, 0.75, 0.75)),
            (5, Point3::new(0.7503, 0.75, 0.75)),
            (6, Point3::new(0.75, 0.7504, 0.75)),
            (7, Point3::new(0.75, 0.75, 0.7505)),
        ];
        let exp4 = [(4, 5), (4, 6), (4, 7), (5, 6), (5, 7), (6, 7)];

        let mut v4: ObjsInVoxels<u32> = ObjsInVoxels::new(1, 1, 1, Some(&unit_box()), 0).unwrap();
        for (id, pt) in cluster4 {
            v4.add(id, pt, 1e-3, None).unwrap();
        }
        let before4_items = v4.point_items().to_vec();
        let before4_bits = point_item_bits(&v4);
        let p4 = v4
            .find_coincident_pairs(FindPairsOptions::default())
            .unwrap();
        assert_eq!(sorted_item_pairs(&v4, &p4), exp4);
        assert_eq!(v4.point_items(), before4_items.as_slice());
        assert_eq!(point_item_bits(&v4), before4_bits);

        let mut v5: ObjsInVoxels<u32> = ObjsInVoxels::new(1, 1, 1, Some(&unit_box()), 0).unwrap();
        v5.add(1, Point3::new(0.1, 0.1, 0.1), 1e-3, None).unwrap();
        for (id, pt) in cluster4 {
            v5.add(id, pt, 1e-3, None).unwrap();
        }
        let before5_items = v5.point_items().to_vec();
        let before5_bits = point_item_bits(&v5);
        let p5 = v5
            .find_coincident_pairs(FindPairsOptions::default())
            .unwrap();
        assert_eq!(sorted_item_pairs(&v5, &p5), exp4);
        assert_eq!(v5.point_items(), before5_items.as_slice());
        assert_eq!(point_item_bits(&v5), before5_bits);
    }

    #[test]
    fn wr12_voxel_boundary_deduplication_and_limit_index_and_histogram() {
        // 3 coincident items straddling x = 0.5 and y = 0.5 on a 2x2x1 grid: each
        // item is placed into all 4 buckets, so every pair shares 4 buckets, yet each
        // coincident item pair is reported once while the histogram counts all 12
        // bucket-level comparisons (and accumulates across calls).
        let mut v: ObjsInVoxels<u32> = ObjsInVoxels::new(2, 2, 1, Some(&unit_box()), 0).unwrap();
        let mut upd1 = Vec::new();
        let mut upd2 = Vec::new();
        let mut upd3 = Vec::new();
        let p1 = Point3::new(0.4998, 0.4998, 0.5);
        let p2 = Point3::new(0.5002, 0.4998, 0.5);
        let p3 = Point3::new(0.4998, 0.5002, 0.5);
        assert_eq!(v.add(1, p1, 1e-3, Some(&mut upd1)).unwrap(), Some(0));
        assert_eq!(v.add(2, p2, 1e-3, Some(&mut upd2)).unwrap(), Some(1));
        assert_eq!(v.add(3, p3, 1e-3, Some(&mut upd3)).unwrap(), Some(2));
        assert_eq!(upd1, vec![0, 1, 2, 3]);
        assert_eq!(upd2, vec![1, 0, 2, 3]);
        assert_eq!(upd3, vec![2, 0, 1, 3]);
        assert_eq!(v.len(), 12);
        assert_eq!(v.hash_table().used_bucket_count(), 4);

        let mut hist = [0u64; GAP_HISTOGRAM_BUCKETS];
        let all = v
            .find_coincident_pairs(FindPairsOptions {
                histogram: Some(&mut hist),
                ..FindPairsOptions::default()
            })
            .unwrap();
        assert_eq!(sorted_item_pairs(&v, &all), [(1, 2), (1, 3), (2, 3)]);
        assert_eq!(hist, [0, 0, 0, 0, 0, 12, 0, 0, 0, 0, 0]);

        let subset_buckets = [1, 3];
        let sub = v
            .find_coincident_pairs(FindPairsOptions {
                buckets: Some(&subset_buckets),
                histogram: Some(&mut hist),
                ..FindPairsOptions::default()
            })
            .unwrap();
        assert_eq!(sorted_item_pairs(&v, &sub), [(1, 2), (1, 3), (2, 3)]);
        assert_eq!(hist, [0, 0, 0, 0, 0, 18, 0, 0, 0, 0, 0]);

        let empty = v
            .find_coincident_pairs(FindPairsOptions {
                buckets: Some(&[]),
                histogram: Some(&mut hist),
                ..FindPairsOptions::default()
            })
            .unwrap();
        assert!(empty.first.is_empty());
        assert_eq!(hist, [0, 0, 0, 0, 0, 18, 0, 0, 0, 0, 0]);
        assert!(matches!(
            v.find_coincident_pairs(FindPairsOptions {
                buckets: Some(&[4]),
                ..FindPairsOptions::default()
            },),
            Err(NumError::InvalidInput {
                operation: "geom::hash_table::ObjsInVoxels::find_coincident_pairs",
                reason: Invalid::IndexOutside,
            })
        ));

        // limit_index: items 1 (id 0) and 2 (id 1) are below lim = 2; items 3
        // (id 2), 4 (id 3) and non-coincident 5 (id 4) are >= lim. Bucket 0 order
        // is [0, 4, 3, 2, 1], exercising <lim vs >=lim, >=lim vs <lim, >=lim vs
        // >=lim, and skipping only (0, 1).
        let mut w: ObjsInVoxels<u32> = ObjsInVoxels::new(1, 1, 1, Some(&unit_box()), 0).unwrap();
        w.add(1, Point3::new(0.5, 0.5, 0.5), 1e-3, None).unwrap();
        w.add(2, Point3::new(0.5, 0.5, 0.5), 1e-3, None).unwrap();
        let lim = w.len();
        assert_eq!(lim, 2);
        let q3 = Point3::new(0.5 + 5e-7, 0.5, 0.5);
        let q4 = Point3::new(0.5 + 5e-5, 0.5, 0.5);
        let q5 = Point3::new(0.9, 0.5, 0.5);
        w.add(3, q3, 1e-3, None).unwrap();
        w.add(4, q4, 1e-3, None).unwrap();
        w.add(5, q5, 1e-3, None).unwrap();

        let mut lim_hist = [0u64; GAP_HISTOGRAM_BUCKETS];
        let inc = w
            .find_coincident_pairs(FindPairsOptions {
                limit_index: Some(lim),
                histogram: Some(&mut lim_hist),
                ..FindPairsOptions::default()
            })
            .unwrap();
        let exp_inc = [(1, 3), (1, 4), (2, 3), (2, 4), (3, 4)];
        assert_eq!(sorted_item_pairs(&w, &inc), exp_inc);
        assert_eq!(lim_hist, [0, 0, 2, 0, 3, 0, 0, 0, 4, 0, 0]);

        let mut full_hist = [0u64; GAP_HISTOGRAM_BUCKETS];
        let full = w
            .find_coincident_pairs(FindPairsOptions {
                histogram: Some(&mut full_hist),
                ..FindPairsOptions::default()
            })
            .unwrap();
        let exp_full = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)];
        assert_eq!(sorted_item_pairs(&w, &full), exp_full);
        assert_eq!(full_hist, [1, 0, 2, 0, 3, 0, 0, 0, 4, 0, 0]);
    }

    /// Capacity growth preserves removed records and every table link and count.
    #[test]
    fn wr13_default_growth_preserves_all_removed_records() {
        let mut table = HashTable::new(0, 4).unwrap();
        table.add(101, 0, 11).unwrap();
        table.add(202, 2, 22).unwrap();
        assert_eq!(table.remove(&[0, 1]), 2);
        let records = table.bucket_items().to_vec();
        let buckets = table.buckets().to_vec();
        let used = table.first_used_bucket();
        let counts = (
            table.total_bucket_item_count(),
            table.removed_bucket_item_count(),
            table.used_bucket_item_count(),
            table.used_bucket_count(),
        );
        table.inc_max_item_count();
        assert_eq!(table.capacity(), 128);
        assert_eq!(table.bucket_items(), records);
        assert_eq!(table.buckets(), buckets);
        assert_eq!(table.first_used_bucket(), used);
        assert_eq!(
            (
                table.total_bucket_item_count(),
                table.removed_bucket_item_count(),
                table.used_bucket_item_count(),
                table.used_bucket_count()
            ),
            counts
        );
        assert_eq!(table.remove(&[0, 1]), 0);
    }

    /// Removed handles remain inert after growth and subsequent bucket reuse.
    #[test]
    fn wr13_removed_handles_remain_inert_after_growth() {
        let mut ht = HashTable::new(1, 4).unwrap();
        ht.add(101, 2, 11).unwrap();
        ht.add(202, 3, 22).unwrap();
        ht.add(303, 2, 33).unwrap();
        assert_eq!(ht.remove(&[0, 1, 2]), 3);
        let before_grow = ht.bucket_items().to_vec();

        ht.inc_max_item_count();
        assert_eq!(ht.capacity(), 129);
        assert_eq!(ht.bucket_items(), before_grow.as_slice());
        assert!(ht.bucket_items().iter().all(BucketItem::is_removed));
        assert_eq!(ht.buckets(), &[None, None, None, None]);

        // Re-removing already-removed handles skips them without walking bucket 0 or
        // perturbing counters.
        assert_eq!(ht.remove(&[1]), 0);
        assert_eq!(ht.remove(&[0, 1, 2]), 0);
        assert_eq!(ht.total_bucket_item_count(), 3);
        assert_eq!(ht.removed_bucket_item_count(), 3);
        assert_eq!(ht.used_bucket_item_count(), 0);
        assert_eq!(ht.used_bucket_count(), 0);

        // Subsequent additions (including into bucket 0) and removals keep exact counts.
        ht.add(404, 0, 44).unwrap();
        ht.add(505, 0, 55).unwrap();
        ht.add(606, 2, 66).unwrap();
        assert_eq!(ht.remove(&[0, 1, 2]), 0);
        assert_eq!(ht.total_bucket_item_count(), 6);
        assert_eq!(ht.removed_bucket_item_count(), 3);
        assert_eq!(ht.used_bucket_item_count(), 3);
        assert_eq!(ht.used_bucket_count(), 2);
        assert_eq!(ht.buckets(), &[Some(3), None, Some(5), None]);

        assert_eq!(ht.remove(&[3, 4, 5]), 3);
        assert_eq!(ht.total_bucket_item_count(), 6);
        assert_eq!(ht.removed_bucket_item_count(), 6);
        assert_eq!(ht.used_bucket_item_count(), 0);
        assert_eq!(ht.used_bucket_count(), 0);
        assert_eq!(ht.first_used_bucket(), None);
        assert!(ht.bucket_items().iter().all(BucketItem::is_removed));
    }

    /// Repeated automatic growth preserves historical records and voxel reuse.
    #[test]
    fn wr13_auto_growth_and_voxel_reuse() {
        let mut ht = HashTable::new(0, 4).unwrap();
        for i in 0..64 {
            ht.add(1000 + i, i % 4, i).unwrap();
        }
        assert_eq!(ht.remove(&(0..64).collect::<Vec<_>>()), 64);
        let old = ht.bucket_items().to_vec();
        ht.add(9999, 0, 0).unwrap();
        assert_eq!(ht.capacity(), 128);
        assert_eq!(&ht.bucket_items()[..64], old);
        assert_eq!(ht.remove(&[0]), 0);
        for i in 65..128 {
            ht.add(1000 + i, i % 4, i).unwrap();
        }
        // The first four additions are bucket heads; subsequent ones are
        // inserted immediately after their head, in reverse insertion order.
        let expected: Vec<_> = (0..128)
            .map(|i| {
                if i < 64 {
                    BucketItem {
                        next_used_bucket: None,
                        next_bucket_item: None,
                        bucket_index: None,
                        item: Some(1000 + i),
                        item_id: i,
                    }
                } else {
                    let next_bucket_item = match i {
                        64 => Some(124),
                        65 => Some(125),
                        66 => Some(128), // the new item is inserted here
                        67 => Some(127),
                        68..=71 => None,
                        _ => Some(i - 4),
                    };
                    BucketItem {
                        next_used_bucket: if (65..=67).contains(&i) {
                            Some(i - 1)
                        } else {
                            None
                        },
                        next_bucket_item,
                        bucket_index: Some(i % 4),
                        item: Some(if i == 64 { 9999 } else { 1000 + i }),
                        item_id: if i == 64 { 0 } else { i },
                    }
                }
            })
            .collect();
        ht.add(1234, 2, 1).unwrap();
        assert_eq!(ht.capacity(), 192);
        assert_eq!(&ht.bucket_items()[..128], expected);
        assert_eq!(&ht.bucket_items()[..64], old);
        assert_eq!(
            ht.bucket_items()[128],
            BucketItem {
                next_used_bucket: None,
                next_bucket_item: Some(126),
                bucket_index: Some(2),
                item: Some(1234),
                item_id: 1,
            }
        );
        assert_eq!(ht.buckets(), &[Some(64), Some(65), Some(66), Some(67)]);
        assert_eq!(ht.first_used_bucket(), Some(67));
        assert_eq!(ht.used_bucket_count(), 4);
        assert_eq!(ht.removed_bucket_item_count(), 64);
        assert_eq!(ht.total_bucket_item_count(), 129);
        assert_eq!(ht.remove(&[0]), 0);
        assert_eq!(ht.used_bucket_item_count(), 65);

        let mut voxels = ObjsInVoxels::<u32>::new(2, 2, 1, Some(&unit_box()), 0).unwrap();
        for id in 0..58 {
            voxels
                .add(id, Point3::new(0.2, 0.2, 0.5), 0.0, None)
                .unwrap();
        }
        for id in 0..58 {
            assert_eq!(voxels.remove(id), 1);
        }
        voxels
            .add(0, Point3::new(0.75, 0.75, 0.5), 1e-3, None)
            .unwrap();
        voxels
            .add(100, Point3::new(0.7502, 0.75, 0.5), 1e-3, None)
            .unwrap();
        assert_eq!(voxels.point_capacity(), 128);
        let pairs = voxels
            .find_coincident_pairs(FindPairsOptions::default())
            .unwrap();
        assert_eq!(sorted_item_pairs(&voxels, &pairs), [(0, 100)]);
        assert_eq!(voxels.find_point_items(0), vec![0, 58]);
        assert_eq!(voxels.remove(0), 1);
        assert_eq!(voxels.removed_point_item_count(), 59);
        assert_eq!(voxels.hash_table().used_bucket_item_count(), 1);
    }

    /// Empty and mixed tables retain records, heads, links and counts on growth.
    #[test]
    fn wr13_fresh_empty_and_mixed_growth() {
        let mut empty = HashTable::new(0, 4).unwrap();
        empty.inc_max_item_count();
        assert_eq!(empty.capacity(), 64);
        assert!(empty.bucket_items().is_empty());
        assert_eq!(empty.buckets(), &[None; 4]);
        assert_eq!(empty.first_used_bucket(), None);
        assert_eq!(
            (
                empty.used_bucket_count(),
                empty.used_bucket_item_count(),
                empty.removed_bucket_item_count()
            ),
            (0, 0, 0)
        );
        let mut mixed = HashTable::new(1, 4).unwrap();
        for (item, bucket, id) in [(10, 0, 1), (20, 2, 2), (30, 0, 3), (40, 3, 4)] {
            mixed.add(item, bucket, id).unwrap();
        }
        assert_eq!(mixed.remove(&[0, 3]), 2);
        let records = mixed.bucket_items().to_vec();
        let heads = mixed.buckets().to_vec();
        let used = mixed.first_used_bucket();
        mixed.inc_max_item_count();
        assert_eq!(mixed.capacity(), 129);
        assert_eq!(mixed.bucket_items(), records);
        assert_eq!(mixed.buckets(), heads);
        assert_eq!(mixed.first_used_bucket(), used);
        assert_eq!(
            (
                mixed.total_bucket_item_count(),
                mixed.used_bucket_item_count(),
                mixed.removed_bucket_item_count(),
                mixed.used_bucket_count()
            ),
            (4, 2, 2, 2)
        );
    }
}
