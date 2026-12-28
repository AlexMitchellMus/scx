// Written for solidcorex. Apache-2.0.
//! A drafted wall read piece by piece from its definition (row PF7701): the pieces its
//! generator's formula changes cut `u` into, and the wall's partials on one of them enclosed over a box,
//! as [`NurbsSurface::partials_over_piece`](scx_nurbs_surface::NurbsSurface::partials_over_piece)
//! gives a net's. A proof along an edge of the wall reads these, never the fitted net, whose
//! second partials say nothing of the wall's.
//!
//! **What is exact.** `S(u, v) = G(u) + v (k + t n(u))` is affine in `v`, so every partial of
//! order two or more in `v` is zero. The others take `G` and its derivatives to one order past
//! the partial's (`n` is the direction of `k x G'`): a NURBS generator's from its own piece's
//! polynomial, a conic's from its quarter arc's formula, each continued past the piece where
//! the box reaches out of it, as a net's piece is.

use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::Point3;

use super::super::generator_pieces::MAX_WALL_ORDER;
use super::{DraftWall, affine_in_v};
use crate::approximate::BoxJet;

/// The storage of the generator's jet: its derivatives to order [`MAX_WALL_ORDER`]` + 1`.
const V: usize = MAX_WALL_ORDER + 2;

/// The storage of the wall's: its partials to order [`MAX_WALL_ORDER`].
const W: usize = MAX_WALL_ORDER + 1;

impl DraftWall {
    /// The lines of constant `u` the wall's formula changes at, increasing, each once: two
    /// neighbours bound one analytic piece, in all of `v`. They are its generator's
    /// ([`Profile::pieces`](super::super::Profile)), on the copies beside its own where the wall
    /// closes.
    #[must_use]
    pub fn pieces(&self) -> Vec<f64> {
        self.profile.pieces(self.turn())
    }

    /// The partials `S^(i,j)`, `i + j <= N`, over the box `u` x `v` of the piece `piece` of the
    /// wall (two neighbours of [`DraftWall::pieces`], or a stretch between them), certified:
    /// each interval holds that partial of the piece's formula, continued past the
    /// piece where the box reaches out of it, at every point of the box.
    ///
    /// `None` for `N` above [`MAX_WALL_ORDER`], a box that is not finite or a `piece` the
    /// generator's formula changes inside of. An end of an interval may be infinite where the
    /// generator's tangent may run along the direction over the box.
    #[must_use]
    pub fn partials_over_piece<const N: usize>(
        &self,
        piece: (f64, f64),
        u: Ivl,
        v: Ivl,
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let finite = [u.lo, u.hi, v.lo, v.hi].iter().all(|x| x.is_finite());
        if N > MAX_WALL_ORDER || !finite || piece.0 >= piece.1 {
            return None;
        }
        let g: Point3<BoxJet<V>> =
            (self.profile).on_piece::<V, { V - 1 }>(self.turn(), piece, u, 0)?;
        let (g, w): (Point3<BoxJet<W>>, _) = self.line_of(g);
        let p = self.at(g, w, BoxJet::variable(v, 1));
        Some(affine_in_v(&BoxJet::partials(&[p.x, p.y, p.z])))
    }
}
