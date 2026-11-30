// Written for solidcorex. Apache-2.0.
//! The normal of a NURBS patch with no tangent plane (the pin's `degenerate_normal_is_an_error`,
//! `nurbs/srf_adv/p2.rs`): a bilinear net whose two rows coincide is a line, its `u`
//! derivative is zero everywhere, and the cross of its tangents has no direction. The answer
//! is `None` (no normal), never a vector made of rounding; a proper patch gives one.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

fn bilinear(points: Vec<[f64; 3]>) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::from(NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap())
}

#[test]
fn a_patch_collapsed_to_a_line_has_no_normal_and_a_flat_one_has() {
    let line = bilinear(vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ]);
    let below = [Approach::Below; 2];
    let above = [Approach::Above; 2];
    for side in [below, above] {
        assert!(line.normal(Point2::new(0.3, 0.6), side).is_none());
    }
    let flat = bilinear(vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ]);
    let n = flat.normal(Point2::new(0.3, 0.6), above).unwrap();
    assert_eq!(n.as_vec().z.abs(), 1.0);
}
