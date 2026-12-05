// Written for solidcorex. Apache-2.0.
//! `Labels::kept_patch`, the pin's `resolve_tangent_patch` and `kept_patch_region` (#17118,
//! #21931), over the cells of a plane face `g` of `a` with `a`'s material behind it (front
//! the void, back `a`) and a lone piece of `b` on it, worked by hand from the pin's rule:
//! with one copy kept the piece is kept exactly when its partner goes; with none, exactly
//! when its partner stays; a kept piece lies in the cell of `g` where the operation keeps
//! `b`'s faces.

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
