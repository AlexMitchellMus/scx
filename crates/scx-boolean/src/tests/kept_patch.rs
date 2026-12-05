// Written for solidcorex. Apache-2.0.
//! `Labels::kept_patch`, the pin's `resolve_tangent_patch` and `kept_patch_region` (#17118,
//! #21931), over the cells of a plane face `g` of `a` with `a`'s material behind it (front
//! the void, back `a`) and a lone piece of `b` on it, worked by hand from the pin's rule:
//! with one copy kept the piece is kept exactly when its partner goes; with none, exactly
//! when its partner stays; a kept piece lies in the cell of `g` where the operation keeps
//! `b`'s faces. `Labels::kept_patch_of_a`, the same rule for a lone piece of `a` on a face of
//! `b`: a kept piece lies in the tool or out of it, where the operation keeps it.

use crate::BooleanOp;
use crate::build::other_kinds;
use crate::cells::{Labels, Membership, Partner, Rule, pick};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Cylinder, Plane, Sphere, Surface};

const G: [Membership; 2] = [Membership::NONE, Membership::A];

fn patch(op: BooleanOp, same: bool, back: bool, partner_kept: bool) -> Option<[Membership; 2]> {
    let partner = Partner {
        cells: G,
        back: true,
        kept: partner_kept,
    };
    Labels::PLAIN.kept_patch(&Rule::of(op), partner, same, back)
}

/// The wedge's cut: `b`'s material on `a`'s side (same, both behind), no copy of the pair
/// kept by a subtraction. `g` is kept, so the piece closes the film: in `a`'s cell, the tool
/// behind it, its material in front once kept (the cut's leftover is on `g`'s side).
#[test]
fn a_cut_keeps_the_piece_beside_a_kept_partner_in_a_s_cell() {
    let cells = patch(BooleanOp::Subtract, true, true, true);
    assert_eq!(cells, Some([Membership::A, Membership::BOTH]));
    let p = pick(&Rule::of(BooleanOp::Subtract), cells.unwrap(), true).unwrap();
    assert!(!p.back);
    // A partner that goes takes the piece with it.
    assert_eq!(patch(BooleanOp::Subtract, true, true, false), None);
}

/// The wedge's intersection: one copy kept, `g` (outside `b`) goes, so the piece is the copy.
#[test]
fn an_intersection_keeps_the_piece_as_the_copy_of_a_partner_that_goes() {
    let cells = patch(BooleanOp::Intersect, true, true, false);
    assert_eq!(cells, Some([Membership::A, Membership::BOTH]));
    assert!(pick(&Rule::of(BooleanOp::Intersect), cells.unwrap(), true).is_some());
    // A kept partner is the copy, so the piece goes.
    assert_eq!(patch(BooleanOp::Intersect, true, true, true), None);
}

/// A union of faces facing the same way keeps one copy: the partner's when it stays. A
/// partner that goes leaves the piece, which bounds the union in the void beside `g`.
#[test]
fn a_union_keeps_the_piece_only_for_a_partner_that_goes() {
    assert_eq!(patch(BooleanOp::Union, true, true, true), None);
    let cells = patch(BooleanOp::Union, true, true, false);
    assert_eq!(cells, Some([Membership::NONE, Membership::B]));
}

/// `a`'s lone piece on `b`'s face, between `a`'s cells [`G`] (the void in front, `a` behind),
/// beside `b`'s partner piece (the pin's `resolve_tangent_patch`, not `reverse`): kept iff
/// whether the pair keeps a copy differs from whether the partner is kept.
fn a_patch(op: BooleanOp, same: bool, partner_kept: bool) -> Option<[Membership; 2]> {
    Labels::PLAIN.kept_patch_of_a(&Rule::of(op), G, partner_kept, same, true)
}

/// A union of `a` and `b` touching from outside (facing opposite ways) keeps no copy. A kept
/// partner of `b` covers the piece with no edge round it, so the piece closes `a` out of the
/// tool, its material behind as `a`'s; a partner that goes takes it.
#[test]
fn a_union_touching_from_outside_keeps_a_s_piece_beside_a_kept_partner() {
    let cells = a_patch(BooleanOp::Union, false, true);
    assert_eq!(cells, Some(G));
    let p = pick(&Rule::of(BooleanOp::Union), G, true).unwrap();
    assert!(p.back);
    assert_eq!(a_patch(BooleanOp::Union, false, false), None);
}

/// A cut of faces facing the same way keeps no copy either; beside a kept partner the piece
/// stays out of the tool (in it, every cell is void).
#[test]
fn a_cut_of_faces_facing_alike_keeps_a_s_piece_beside_a_kept_partner() {
    assert_eq!(a_patch(BooleanOp::Subtract, true, true), Some(G));
    assert_eq!(a_patch(BooleanOp::Subtract, true, false), None);
}

/// An intersection of faces facing opposite ways keeps no copy; beside a kept partner the
/// piece lies in the tool, the only place the intersection keeps a face.
#[test]
fn an_intersection_of_opposite_faces_keeps_a_s_piece_in_the_tool() {
    let cells = a_patch(BooleanOp::Intersect, false, true);
    assert_eq!(cells, Some([Membership::B, Membership::BOTH]));
    assert_eq!(a_patch(BooleanOp::Intersect, false, false), None);
}

/// Where one copy is kept, a kept partner is the copy, so `a`'s piece goes; a partner that
/// goes leaves `a`'s piece as the copy, in the one of tool or not where the rule keeps it.
#[test]
fn one_copy_kept_is_a_s_piece_only_for_a_partner_that_goes() {
    for (op, same, cells) in [
        (BooleanOp::Union, true, G),
        (
            BooleanOp::Intersect,
            true,
            [Membership::B, Membership::BOTH],
        ),
        (BooleanOp::Subtract, false, G),
    ] {
        assert_eq!(a_patch(op, same, true), None, "{op:?}");
        assert_eq!(a_patch(op, same, false), Some(cells), "{op:?}");
    }
}

#[test]
fn only_faces_of_other_analytic_kinds_make_a_tangent_patch() {
    // The pin's `is_other_analytic_kind`: plane, cylinder or cone, sphere or torus.
    let r = Length::from_mm(2.0);
    let plane = Surface::from(Plane::new(Frame::WORLD));
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
    let ball = Surface::Sphere(Sphere::new(Frame::WORLD, r, Sense::Forward).unwrap());
    assert!(other_kinds(&plane, &wall));
    assert!(other_kinds(&wall, &ball));
    assert!(other_kinds(&ball, &plane));
    assert!(!other_kinds(&plane, &plane));
    assert!(!other_kinds(&wall, &wall));
    assert!(!other_kinds(&ball, &ball));
}
