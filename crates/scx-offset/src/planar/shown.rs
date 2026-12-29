// Written for solidcorex. Apache-2.0.
//! A piece the raw offset counts wrong where nothing hides it (row `PF11636`).
//!
//! A pocket's wall moves out beside a roof that folds. The next wall leans, so the edge between the two
//! runs under the fold, and past it the edge comes out the other way round: the moved wall and the next one
//! still end at the planes that ended them. The four planes bound a tetrahedron that the raw offset counts
//! once too often or once too little. Often that does not show: stock counted twice is stock, and air
//! counted less than nothing is air. Where it shows, the body would be off by that piece, and the move is
//! refused.
//!
//! Where one of the edge's two faces moves alone, the ends are not taken for granted: the roof may fold
//! again, and what ends the piece is then another face. The moved face's own outline tells. Past the edge's
//! other end nothing of that face is left; the raw outline runs there along the edge that turned and back
//! along the folds. Where it goes round what lies between the wrong way, that is less than nothing, and the
//! clean-up drops it. Where it goes round it the right way, a piece of the wall is left that bounds what must
//! not be there. It is asked beside every stretch of the edge between two corners or crossings of the outline,
//! so no such piece lies between two places. The tetrahedron is asked only where both faces move.
//!
//! An edge between two faces that stay turns too, where the moved wall that ends it passes its other end: the
//! next wall's edge with the roof, where the wall moves in along it past a fold. There both faces are asked
//! by their own outlines. A piece left of one of them may be what was asked: a tread raised past the next one
//! turns its riser over and leaves a piece of the side beside it. The tread had an edge with the riser. So one
//! piece is enough only where the wall had no edge with the other face, the one that turns over: it touched it
//! at a corner of four at most, and nothing asked for that face the other way round. Two pieces always are:
//! nothing turns over there, both go on past where they end. An edge of a moved face with another moved face
//! at its end is not looked at.
//!
//! The piece is read at five places. Where it shows at one of them the body is wrong there. They vouch for
//! no body: a piece that shows at none, or where the number lies too near a half to be told, leaves the
//! move as it was.

use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use super::{Pl, Src, meet3};

/// A face at an edge that turned, asked whether a piece of it is left there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Asked {
    pub src: Src,
    /// The way it looks.
    pub out: Vec3,
    /// Whether its piece alone tells that the body would be wrong; else both faces must have one.
    pub enough: bool,
}

/// An edge of the raw offset that comes out the other way round.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turned {
    /// The planes of the two faces at it: the one whose loop is read, and the one across.
    pub sides: [Pl; 2],
    /// The planes at its start and at its end, where they are known.
    pub ends: [Option<Pl>; 2],
    /// Where those are, in the loop's order.
    pub to: [Vec3; 2],
    /// Whether the loop runs the other way round the face's outward normal.
    pub back: bool,
    /// Which of its two faces are asked by their outlines; the tetrahedron is, where none.
    pub asked: [Option<Asked>; 2],
}

/// The plane of a face with an edge of it that comes out the other way round: the edge along the first axis,
/// from 0, the face's outline anticlockwise.
#[derive(Debug, Clone, Copy)]
pub(super) struct Line {
    from: Vec3,
    along: Vec3,
    up: Vec3,
    long: f64,
}

impl Line {
    /// `None` where the edge has no length. `out` is the way the face looks.
    pub(super) fn new([from, to]: [Vec3; 2], out: Vec3) -> Option<Self> {
        let along = (to - from).normalized()?.as_vec();
        let up = out.cross(along).normalized()?.as_vec();
        let long = (to - from).length();
        Some(Self {
            from,
            along,
            up,
            long,
        })
    }

    pub(super) fn at(&self, p: Vec3) -> Point2 {
        let v = p - self.from;
        Point2::new(v.dot(self.along), v.dot(self.up))
    }

    pub(super) fn ends(&self) -> Vec<f64> {
        vec![0.0, self.long]
    }

    /// Adds where along the edge the outline `pts` turns or crosses the edge's line.
    pub(super) fn cuts(&self, pts: &[Point2], cuts: &mut Vec<f64>) {
        let next = pts.iter().cycle().skip(1);
        for (a, b) in pts.iter().zip(next) {
            let over = (a.y < 0.0) != (b.y < 0.0);
            let over = over.then(|| a.x + (b.x - a.x) * (a.y / (a.y - b.y)));
            let on = |x: &f64| (0.0..=self.long).contains(x);
            cuts.extend([Some(a.x), over].into_iter().flatten().filter(on));
        }
    }

    /// The places `by` off the edge on either side, one pair to each stretch between two `cuts` that is
    /// longer than `by`. The outline runs straight there, so none thicker than twice `by` is missed.
    pub(super) fn beside(mut cuts: Vec<f64>, by: f64) -> impl Iterator<Item = Point2> {
        cuts.sort_by(f64::total_cmp);
        let next = cuts.clone().into_iter().skip(1);
        let runs = cuts.into_iter().zip(next).filter(move |(a, b)| b - a > by);
        runs.flat_map(move |(a, b)| [by, -by].map(|y| Point2::new(0.5 * (a + b), y)))
    }
}

/// The tetrahedron counted beside the body.
#[derive(Debug, Clone, Copy)]
pub(super) struct Piece {
    at: [Vec3; 4],
    /// Whether it is counted once more, not once less.
    pub more: bool,
}

impl Turned {
    /// `None` where three of the planes meet in no point, and where the piece is no thicker than `tol`.
    pub(super) fn piece(&self, tol: f64) -> Option<Piece> {
        let ([on, over], [Some(c), Some(d)], [p, q]) = (self.sides, self.ends, self.to) else {
            return None;
        };
        let end = |a: Pl| meet3((a.n, a.c), (c.n, c.c), (d.n, d.c));
        let (r, s) = (end(on)?, end(over)?);
        let six = (p - r).cross(q - r).dot(s - r);
        let six = if self.back { -six } else { six };
        let sides = [[p, q, r], [p, q, s], [p, r, s], [q, r, s]];
        let twice = sides.map(|[a, b, c]| (b - a).cross(c - a).length());
        let thin = six.abs() / twice.into_iter().fold(0.0, f64::max);
        (thin > tol).then_some(Piece {
            at: [p, q, r, s],
            more: six < 0.0,
        })
    }
}

impl Piece {
    /// The middle, and halfway from there to each corner.
    pub(super) fn places(&self) -> [Vec3; 5] {
        let [a, b, c, d] = self.at;
        let middle = (a + b + c + d) * 0.25;
        [middle, a, b, c, d].map(|x| (middle + x) * 0.5)
    }

    /// Whether counting it changes what is stock where the raw offset winds `w` times.
    pub(super) fn shows(&self, w: f64) -> bool {
        (w - if self.more { 1.0 } else { 0.0 }).abs() < 0.25
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn turned(back: bool) -> Turned {
        let pl = |x, y, z, c| Pl {
            n: Vec3::new(x, y, z),
            c,
        };
        Turned {
            sides: [pl(0.0, 0.0, 1.0, 0.0), pl(0.0, 1.0, 0.0, 0.0)],
            ends: [pl(1.0, 0.0, 0.0, 0.0), pl(1.0, 1.0, 1.0, 3.0)].map(Some),
            to: [Vec3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)],
            back,
            asked: [None; 2],
        }
    }

    #[test]
    fn an_outline_is_asked_between_its_corners_and_its_crossings() {
        let line = Line::new([Vec3::ZERO, Vec3::X * 4.0], Vec3::Z).unwrap();
        // Over the edge up to 1, under it from there to 3, over it again.
        let pts = [[0.0, 1.0], [2.0, -1.0], [4.0, 1.0], [4.0, 3.0], [0.0, 3.0]];
        let pts = pts.map(|[x, y]| line.at(Vec3::new(x, y, 0.0)));
        let mut cuts = line.ends();
        line.cuts(&pts, &mut cuts);
        let xs: Vec<f64> = Line::beside(cuts, 0.01).map(|p| p.x).step_by(2).collect();
        assert_eq!(xs, [0.5, 1.5, 2.5, 3.5]);
    }

    #[test]
    fn a_loop_read_backwards_counts_its_piece_the_other_way() {
        let [a, b] = [false, true].map(|back| turned(back).piece(1e-5).unwrap());
        assert_ne!(a.more, b.more);
        assert_eq!(a.places()[0], Vec3::new(0.75, 0.75, 0.75));
    }

    #[test]
    fn a_piece_shows_only_where_it_alone_makes_or_takes_stock() {
        let it = turned(false).piece(1e-5).unwrap();
        let [more, less] = [true, false].map(|more| Piece { more, ..it });
        assert_eq!(
            [0.0, 1.0, 2.0, 0.5].map(|w| more.shows(w)),
            [false, true, false, false]
        );
        assert_eq!(
            [-1.0, 0.0, 1.0, 0.5].map(|w| less.shows(w)),
            [false, true, false, false]
        );
    }

    #[test]
    fn a_piece_no_thicker_than_the_resolution_is_none() {
        assert!(turned(false).piece(2.0).is_none());
    }
}
