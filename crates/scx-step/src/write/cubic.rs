// Written for solidcorex. Apache-2.0.
//! Standalone cubic triangles. One face holds all the rows that index the same control net.

use core::fmt;

use scx_brep::op::Cx;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_p21::Writer;
use scx_p21::exchange::{FileName, Instance, Param};
use scx_p21::protocol::Ap242Edition;

use super::{
    File, Part, WriteError, application, context, finish, mesh, product, product_name, r, refs, s,
    units,
};
use crate::tessellated::{Counted, CubicOrder, MAX_COORDINATE, MAX_TRIANGLES, MAX_VERTICES};

/// Why [`write_cubic_face`] refused a control net or its destination.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CubicCause {
    /// Edition 1 has no cubic Bézier triangulated face.
    Edition,
    /// The point list or the list of patches is empty.
    Empty,
    /// A count is above the corresponding reader limit.
    TooMany(Counted),
    /// A point has a non-finite coordinate or one of magnitude 1e9 mm or more.
    Coordinate {
        /// Its zero-based position in the point list.
        point: usize,
    },
    /// A pole names a missing point. All three numbers are zero-based, before permutation.
    Index {
        /// The patch in the input.
        patch: usize,
        /// The pole in barycentric order.
        pole: usize,
        /// The index given for that pole.
        index: u32,
    },
}

impl CubicCause {
    /// The class of the error.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Edition => ErrorKind::Unsupported,
            Self::TooMany(_) => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Edition => "step_write_cubic_edition",
            Self::Empty => "step_write_cubic_empty",
            Self::TooMany(_) => "step_write_cubic_too_many",
            Self::Coordinate { .. } => "step_write_cubic_coordinate",
            Self::Index { .. } => "step_write_cubic_index",
        }
    }
}

impl fmt::Display for CubicCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Edition => f.write_str("a cubic face needs AP242 edition 2 or later"),
            Self::Empty => f.write_str("the face needs points and at least one patch"),
            Self::TooMany(_) => f.write_str("the face has too many points or patches"),
            Self::Coordinate { point } => write!(
                f,
                "point {point} has a coordinate outside the reader's range"
            ),
            Self::Index { patch, pole, index } => write!(
                f,
                "pole {pole} of patch {patch} names missing point {index}"
            ),
        }
    }
}

impl std::error::Error for CubicCause {}

/// Write one `CUBIC_BEZIER_TRIANGULATED_FACE` as a part's entire shape in AP242 editions
/// 2 to 4. Returns the file and the entity number to pass to
/// [`cubic_mesh`](crate::tessellated::cubic_mesh) with scale 1 and the same `order`.
///
/// Each patch indexes `points` (in millimetres) **from zero**, in the barycentric order
/// 300, 210, 120, 030, 021, 012, 003, 102, 201, 111. Use the same four indices in reverse
/// for a neighbouring patch's opposite edge. [`CubicOrder`] places the poles into the
/// ten file slots. The indices in the file start at one. It records no pole order.
///
/// All poles are written as given. The writer neither facets the patches nor checks that
/// they meet or bound a volume. The context states the document resolution.
///
/// # Errors
///
/// [`WriteError::Cubic`] for edition 1, missing points or patches, an invalid coordinate
/// or index, or more than [`MAX_VERTICES`] points or [`MAX_TRIANGLES`] patches.
/// [`WriteError::Cancelled`] if stopped and [`WriteError::Exchange`] for a Part 21 error.
pub fn write_cubic_face(
    name: &str,
    points: &[Point3],
    patches: &[[u32; 10]],
    order: CubicOrder,
    edition: Ap242Edition,
    cx: &Cx<'_>,
) -> Result<(File, u64), WriteError> {
    let running = || super::scan::go_on(&|| cx.stop.is_set());
    running()?;
    if edition == Ap242Edition::First {
        return Err(WriteError::Cubic(CubicCause::Edition));
    }
    if points.is_empty() || patches.is_empty() {
        return Err(WriteError::Cubic(CubicCause::Empty));
    }
    if points.len() > MAX_VERTICES {
        return Err(WriteError::Cubic(CubicCause::TooMany(Counted::Points)));
    }
    if patches.len() > MAX_TRIANGLES {
        return Err(WriteError::Cubic(CubicCause::TooMany(Counted::Triangles)));
    }
    // Check the whole input before allocating any of the lists in the exchange.
    for (point, p) in points.iter().enumerate() {
        if !p.to_array().iter().all(|v| v.abs() < MAX_COORDINATE) {
            return Err(WriteError::Cubic(CubicCause::Coordinate { point }));
        }
    }
    for (patch, row) in patches.iter().enumerate() {
        running()?;
        for (pole, &index) in row.iter().enumerate() {
            if index as usize >= points.len() {
                return Err(WriteError::Cubic(CubicCause::Index { patch, pole, index }));
            }
        }
    }

    let mut w = Writer::new();
    let (pctx, pdctx) = application(&mut w, edition)?;
    let unit_ids = units(&mut w)?;
    let ctx = context(&mut w, unit_ids, cx.doc.resolution().zone().mm())?;
    let part = Part {
        name,
        ..Part::default()
    };
    let label = product_name(&part);
    let [prod, _, _, shape] = product(&mut w, &part, &label, pctx, pdctx)?;
    let list = mesh::coordinates(&mut w, points)?;
    let mut rows = Vec::with_capacity(patches.len());
    for patch in patches {
        running()?;
        let row = order.in_slots(patch).map(|i| Param::Int(i64::from(i) + 1));
        rows.push(Param::List(row.into()));
    }
    let face = w.add_distinct(Instance::simple(
        "CUBIC_BEZIER_TRIANGULATED_FACE",
        vec![
            s(name),
            r(list),
            Param::Int(points.len() as i64),
            Param::List(Vec::new()),
            Param::Unset,
            Param::List(rows),
        ],
    ))?;
    let rep = w.add_distinct(Instance::simple(
        "TESSELLATED_SHAPE_REPRESENTATION",
        vec![s(&label), refs(&[face]), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![r(shape), r(rep)],
    ))?;
    w.add_distinct(Instance::simple(
        "PRODUCT_RELATED_PRODUCT_CATEGORY",
        vec![s("part"), s(""), refs(&[prod])],
    ))?;
    running()?;
    let file_name = FileName {
        name: label,
        author: vec![String::new()],
        organization: vec![String::new()],
        ..FileName::default()
    };
    let file = finish(
        w,
        edition,
        &file_name,
        vec!["Cubic Bezier triangles".to_owned()],
    )?;
    running()?;
    Ok((file, face))
}
