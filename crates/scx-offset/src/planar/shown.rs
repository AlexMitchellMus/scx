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
    /// The moved wall that ends it, where one does and the face at its other end stays.
    pub wall: Option<Pl>,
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

    /// The place `p` of its plane.
    pub(super) fn point(&self, p: Point2) -> Vec3 {
        self.from + self.along * p.x + self.up * p.y
    }

    pub(super) fn at(&self, p: Vec3) -> Point2 {
        let v = p - self.from;
        Point2::new(v.dot(self.along), v.dot(self.up))
    }

    pub(super) fn ends(&self) -> Vec<f64> {
        vec![0.0, self.long]
    }

    /// Adds the sides of the outline `pts`, and where along the edge it turns or crosses the edge's line.
    pub(super) fn sides(&self, pts: &[Point2], sides: &mut Vec<[Point2; 2]>, cuts: &mut Vec<f64>) {
        let next = pts.iter().cycle().skip(1);
        for (&a, &b) in pts.iter().zip(next) {
            sides.push([a, b]);
            let over = (a.y < 0.0) != (b.y < 0.0);
            let over = over.then(|| a.x + (b.x - a.x) * (a.y / (a.y - b.y)));
            let on = |x: &f64| (0.0..=self.long).contains(x);
            cuts.extend([Some(a.x), over].into_iter().flatten().filter(on));
        }
    }
}

/// What an outline goes round immediately beside the edge's line, over the stretch `from..to` between two of
/// its corners and crossings, in which its `sides` run straight and none crosses the line: for the left of the
/// line and for its right, how high what is gone round is at the two ends of the stretch, at most.
///
/// A band beside the line that is nowhere `tol` high is no piece: it is passed over, and what lies beyond it
/// is asked. Such bands on both sides of the line are one, and asked where they come to `tol` together.
pub(super) fn round_beside(
    sides: &[[Point2; 2]],
    [from, to]: [f64; 2],
    tol: f64,
) -> [Option<[f64; 2]>; 2] {
    let mid = 0.5 * (from + to);
    let mut low = Vec::new();
    // The winding there, and the nearest side beyond, by its height amid the stretch.
    let mut above = (0, None::<[f64; 2]>);
    let mut below = (0, None::<[f64; 2]>);
    let sum = |[a, b]: [f64; 2]| a + b;
    for &[a, b] in sides {
        if (a.x < mid) == (b.x < mid) {
            continue;
        }
        // Anticlockwise, what lies under a side that runs back is within, and over one that runs on.
        let way = if b.x < a.x { 1 } else { -1 };
        let at = |x: f64| a.y + (b.y - a.y) * ((x - a.x) / (b.x - a.x));
        let ends = [at(from), at(to)];
        if ends.iter().all(|y| y.abs() < tol) {
            low.push((ends, way));
            continue;
        }
        let (near, way) = if sum(ends) > 0.0 {
            (&mut above, way)
        } else {
            (&mut below, -way)
        };
        near.0 += way;
        if near.1.is_none_or(|n| sum(ends).abs() < sum(n).abs()) {
            near.1 = Some(ends);
        }
    }
    low.sort_by(|(a, _), (b, _)| sum(*b).total_cmp(&sum(*a)));
    let mut round = above.0;
    let mut thick = false;
    for (i, (top, way)) in low.iter().enumerate() {
        round += way;
        if let Some((next, _)) = low.get(i + 1) {
            let high = (top[0] - next[0]).max(top[1] - next[1]);
            thick |= round > 0 && high >= tol;
        }
    }
    let gone = |(round, high): (i32, Option<[f64; 2]>)| {
        if round > 0 {
            Some(high.unwrap_or([f64::INFINITY; 2]))
        } else {
            thick.then_some([tol; 2])
        }
    };
    [gone(above), gone(below)]
}

/// How long a piece has gone on beside the edge, on its left and on its right.
#[derive(Debug, Default, Clone, Copy)]
pub(super) struct Runs([f64; 2]);

impl Runs {
    /// Whether, with the stretch `from..to`, a piece has gone on for `tol`: stretches shorter than that add
    /// up, and one with no piece ends it.
    pub(super) fn reach(&mut self, [from, to]: [f64; 2], piece: [bool; 2], tol: f64) -> bool {
        for (long, piece) in self.0.iter_mut().zip(piece) {
            *long = if piece { *long + (to - from) } else { 0.0 };
        }
        self.0.iter().any(|&long| long >= tol)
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
            wall: None,
        }
    }

    type Beside = ([f64; 2], [Option<[f64; 2]>; 2]);

    /// The stretches of an edge from 0 to 4, and what the outline `pts` goes round beside each.
    fn beside(pts: &[[f64; 2]], tol: f64) -> Vec<Beside> {
        let line = Line::new([Vec3::ZERO, Vec3::X * 4.0], Vec3::Z).unwrap();
        let pts = pts.iter().map(|p| line.at(Vec3::new(p[0], p[1], 0.0)));
        let pts: Vec<_> = pts.collect();
        let (mut sides, mut cuts) = (Vec::new(), line.ends());
        line.sides(&pts, &mut sides, &mut cuts);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let runs = cuts.iter().zip(cuts.iter().skip(1));
        let runs = runs.map(|(&a, &b)| ([a, b], round_beside(&sides, [a, b], tol)));
        runs.collect()
    }

    #[test]
    fn an_outline_is_asked_between_its_corners_and_its_crossings() {
        // Over the edge up to 1, under it from there to 3, over it again.
        let pts = [[0.0, 1.0], [2.0, -1.0], [4.0, 1.0], [4.0, 3.0], [0.0, 3.0]];
        let far = Some([3.0, 3.0]);
        let want = [
            ([0.0, 1.0], [None, None]),
            ([1.0, 2.0], [far, Some([0.0, -1.0])]),
            ([2.0, 3.0], [far, Some([-1.0, 0.0])]),
            ([3.0, 4.0], [None, None]),
        ];
        assert_eq!(beside(&pts, 1e-5), want);
    }

    #[test]
    fn a_strip_along_the_edge_is_seen_from_the_resolution_on() {
        for (high, seen) in [(0.9e-5, false), (1.1e-5, true), (3.9e-5, true), (1.0, true)] {
            for h in [high, -high] {
                // Anticlockwise where it lies under the edge.
                let mut pts = [[4.0, 0.0], [0.0, 0.0], [0.0, -h], [4.0, -h]];
                for right in [h > 0.0, h < 0.0] {
                    let any = beside(&pts, 1e-5)
                        .iter()
                        .any(|r| r.1.iter().any(Option::is_some));
                    assert_eq!(any, seen && right, "{h} {right}");
                    pts.reverse();
                }
            }
        }
    }

    #[test]
    fn short_stretches_of_a_piece_add_up() {
        // `teeth` of a quarter of the resolution each, a unit high, on the edge from 1 on.
        let q = 0.25 / 1024.0;
        for (teeth, seen) in [(3_u8, false), (4, true), (5, true)] {
            let end = 1.0 + q * f64::from(teeth);
            let mut pts = vec![[1.0, 0.0]];
            pts.extend((1..=teeth).map(|i| [1.0 + q * f64::from(i), 0.0]));
            pts.extend(
                (1..=teeth)
                    .rev()
                    .map(|i| [1.0 + q * f64::from(i), 1.0 + 0.1 * f64::from(i % 2)]),
            );
            pts.push([1.0, 1.0]);
            let mut runs = Runs::default();
            let mut last = 1.0;
            let mut any = false;
            for (run, gone) in beside(&pts, 4.0 * q) {
                any |= runs.reach(run, gone.map(|g| g.is_some()), 4.0 * q);
                if gone.iter().any(Option::is_some) {
                    assert!(run[1] - run[0] == q && run[0] == last);
                    last = run[1];
                }
            }
            assert_eq!((any, last), (seen, end), "{teeth}");
        }
    }

    #[test]
    fn a_stretch_with_no_piece_parts_two() {
        let mut runs = Runs::default();
        for (run, piece, seen) in [
            ([0.0, 0.75], [true, false], false),
            ([0.75, 1.5], [false, true], false),
            ([1.5, 1.625], [true, false], false),
            ([1.625, 2.5], [true, false], true),
        ] {
            assert_eq!(runs.reach(run, piece, 1.0), seen, "{run:?}");
        }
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
