// Written for solidcorex. Apache-2.0.
//! A ball and a post that touches it from inside, or passes a hair off touching (issue #800, rows
//! PF10296 and PF10944): the common part, the cut and the join are the same body wherever the
//! seam of either stands, exact quarter turns among them.
//!
//! The volumes are `4 x sqrt(R^2 - x^2) phi(x)` summed over the distance `x` from the ball's axis,
//! `phi` half the angle the post takes there, by a double exponential rule; for a post that
//! touches, of half the ball's radius, it is Viviani's `(2 pi / 3 - 8 / 9) R^3`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

/// Turns of the post's seam: one that is not a quarter's, and the four that are.
const SEAMS: [f64; 5] = [0.0, 0.6131, FRAC_PI_2, PI, 3.0 * FRAC_PI_2];

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A ball of radius `big` about `centre` and a post of radius `r`, three balls' radii long, whose
/// axis stands `gap` past `big - r` from it.
struct Pair {
    big: f64,
    r: f64,
    gap: f64,
    centre: [f64; 3],
    /// Whether the two stand aslant to the axes of space.
    turned: bool,
}

impl Pair {
    /// The ball with its seam at `seams[0]` and the post with its seam at `seams[1]`, both counted
    /// from the direction of the post.
    fn bodies(&self, seams: [f64; 2]) -> [Brep; 2] {
        let [x, y, z] = if self.turned {
            let z = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
            let x = Vec3::new(3.0, 0.0, -1.0).normalized().unwrap().as_vec();
            [x, z.cross(x), z]
        } else {
            [Vec3::X, Vec3::Y, Vec3::Z]
        };
        let [cx, cy, cz] = self.centre;
        let centre = Point3::new(cx, cy, cz);
        let at = |o: Point3, seam: f64| {
            let (s, c) = fmath::sin_cos(seam);
            Frame::new(o, z, x * c + y * s).unwrap()
        };
        let (mm, doc) = (Length::from_mm, Document::default());
        let foot = centre + x * (self.big - self.r + self.gap) - z * (1.5 * self.big);
        [
            sphere(&at(centre, seams[0]), mm(self.big), &doc)
                .unwrap()
                .body,
            cylinder(&at(foot, seams[1]), mm(self.r), mm(3.0 * self.big), &doc)
                .unwrap()
                .body,
        ]
    }

    /// The operations `ops` in both modes: each body is clean under the Full check and has its
    /// volume within `slack`, `common` for the common part, which has `faces` faces.
    fn holds(&self, ops: &[BooleanOp], seams: [f64; 2], (common, slack): (f64, f64), faces: usize) {
        let [ball, post] = self.bodies(seams);
        let balls = 4.0 * PI / 3.0 * self.big * self.big * self.big;
        let posts = 3.0 * PI * self.big * self.r * self.r;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for &op in ops {
                let want = match op {
                    BooleanOp::Intersect => common,
                    BooleanOp::Subtract => balls - common,
                    BooleanOp::Union => balls + posts - common,
                };
                let what = format!(
                    "ball {}, post {}, gap {:e}, at {:?}, turned {}, seams {seams:?}, {op:?}, {proofs:?}",
                    self.big, self.r, self.gap, self.centre, self.turned
                );
                let body = with(proofs, |cx| boolean(&ball, &post, op, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                assert!(found.is_clean(), "{what}: {found:?}");
                if op == BooleanOp::Intersect {
                    assert_eq!(body.faces().count(), faces, "{what}");
                }
                let v = volume(
                    &body,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let (v, stated) = (v.value, v.error);
                assert!((v - want).abs() < slack, "{what}: {v} against {want}");
                // As near as it states, past the digits `common` is given to. Far out the post's own
                // place is rounded, and the pair is not quite the one `common` is of.
                if self.centre == [0.0; 3] {
                    let off = (v - want).abs();
                    assert!(
                        off <= stated + 1e-9 * want,
                        "{what}: {off:e} past {stated:e}"
                    );
                }
            }
        }
    }
}

/// The three operations.
const ALL: [BooleanOp; 3] = [BooleanOp::Intersect, BooleanOp::Subtract, BooleanOp::Union];

/// A ball of 10 and a post of radius `r` that stands `gap` past touching it, at every seam.
fn alike(r: f64, gap: f64, common: f64, faces: usize) {
    let pair = Pair {
        big: 10.0,
        r,
        gap,
        centre: [0.0; 3],
        turned: false,
    };
    for seam in SEAMS {
        let ops: &[BooleanOp] = if gap == -1e-6 || (gap == -1e-5 && seam == 0.0) {
            &[BooleanOp::Intersect, BooleanOp::Union]
        } else {
            &ALL
        };
        pair.holds(ops, [0.0, seam], (common, 1e-6), faces);
    }
}

/// A post that stops a hair short of the ball's wall. One of half the ball's radius passes the
/// ball's pole as near. One 1e-6 short is not cut out of the ball here: that leaves a wall thinner
/// than the resolution ([`a_wall_thinner_than_the_resolution_is_refused_alike_at_every_seam`]). Nor
/// is one 1e-5 short where both seams run up that wall: they stand the
/// resolution itself apart, and whether that is one place is left undecided, as the numbers leave
/// it.
#[test]
fn a_post_a_hair_short_of_a_balls_wall_meets_it_alike_at_every_seam() {
    alike(5.0, -1e-5, 1_205.507_546_824, 3);
    alike(5.0, -1e-6, 1_205.506_346_838, 3);
    alike(3.0, -1e-5, 372.567_329_598, 3);
}

/// A post that comes a hair through the ball's wall.
#[test]
fn a_post_a_hair_through_a_balls_wall_meets_it_alike_at_every_seam() {
    alike(5.0, 1e-6, 1_205.506_080_171, 2);
    alike(5.0, 1e-5, 1_205.504_880_157, 2);
    // the pin's volumes are wrong here (bug: `post-a-hair-through-a-small-ball-negative-cut`)
    let small = Pair {
        big: 0.1,
        r: 0.05,
        gap: 1e-6,
        centre: [0.0; 3],
        turned: false,
    };
    for seam in SEAMS {
        small.holds(&ALL, [0.0, seam], (1.205_492_879e-3, 1e-11), 2);
    }
}

/// The pair turned aslant to the axes of space: each coordinate then carries a rounding, which the
/// ball's chart magnifies beside its pole. The volume is found there too.
#[test]
fn a_turned_pair_a_hair_off_touching_has_its_volume() {
    for (gap, common, faces) in [(-1e-5, 1_205.507_546_824, 3), (1e-5, 1_205.504_880_157, 2)] {
        let pair = Pair {
            big: 10.0,
            r: 5.0,
            gap,
            centre: [0.0; 3],
            turned: true,
        };
        for seam in SEAMS {
            let ops = [BooleanOp::Intersect, BooleanOp::Union];
            pair.holds(&ops, [0.0, seam], (common, 1e-6), faces);
        }
    }
}

/// A ball of 0.1 and a post of half its radius that touches it, where a coordinate is stored to
/// 1.5e-11 only (row PF10944): the axis stands that far off touching, as designed it touches. The
/// common part and the join are those of the pair that touches, Viviani's volume. It was refused
/// for the sharp bend of the section the stored numbers have there.
#[test]
fn a_small_post_touching_a_ball_far_out_meets_it_as_at_the_origin() {
    let common = (2.0 * PI / 3.0 - 8.0 / 9.0) * 1e-3;
    for centre in [
        [0.0; 3],
        [100_000.0, -200_000.0, 50_000.0],
        [131_072.0, -262_144.0, 65_536.0],
    ] {
        let pair = Pair {
            big: 0.1,
            r: 0.05,
            gap: 0.0,
            centre,
            turned: false,
        };
        for seam in SEAMS {
            let ops = [BooleanOp::Intersect, BooleanOp::Union];
            pair.holds(&ops, [0.0, seam], (common, 1e-10), 3);
        }
    }
}

/// A post short of the ball's wall by less than the resolution, cut out of the ball, would leave a
/// wall that counts as absent, and a ball cut out of a post through that wall one of the post. The
/// answer may not turn on where the seams lie, on the order or on the place: the wall is refused by
/// name, never kept in a body, and the text says what is too thin and what to change.
#[test]
fn a_wall_thinner_than_the_resolution_is_refused_alike_at_every_seam() {
    let far = [100_000.0, -200_000.0, 50_000.0];
    for (big, gap, centre, turned) in [
        (10.0, -1e-6, [0.0; 3], false),
        (10.0, -3e-6, [0.0; 3], true),
        (0.1, -1e-6, [0.0; 3], false),
        (10.0, -1e-6, far, true),
        (10.0, -1e-6, far, false),
        (10.0, 1e-6, [0.0; 3], true),
        (0.1, 1e-6, [0.0; 3], false),
        (10.0, 1e-6, far, false),
    ] {
        let pair = Pair {
            big,
            r: 0.5 * big,
            gap,
            centre,
            turned,
        };
        for seams in [[0.0, 0.0], [0.0, 2.5], [0.6131, 2.5], [FRAC_PI_2, 0.0]] {
            let [ball, post] = pair.bodies(seams);
            let [from, tool] = if gap < 0.0 {
                [&ball, &post]
            } else {
                [&post, &ball]
            };
            let got = with(Proofs::Sample, |cx| {
                boolean(from, tool, BooleanOp::Subtract, cx)
            });
            let what = format!("ball {big}, gap {gap:e}, turned {turned}, seams {seams:?}");
            match got {
                Err(e) => {
                    let named = matches!(
                        e,
                        BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
                    );
                    assert!(named, "{what}: {e}");
                    let text = e.to_string();
                    assert!(text.contains("0.00001 mm") && text.contains("move them apart"));
                }
                Ok(done) => panic!("{what}: built, {} faces", done.body.faces().count()),
            }
        }
    }
}

/// A wall of exactly the resolution stays: a ball of 10 cut out of a post that comes 1e-5 through
/// its wall leaves one body, whose two ends that skin of the post joins, at every seam. The other
/// order is among the operations of [`a_post_a_hair_short_of_a_balls_wall_meets_it_alike_at_every_seam`].
#[test]
fn a_wall_of_the_resolution_itself_stays() {
    for turned in [false, true] {
        let pair = Pair {
            big: 10.0,
            r: 5.0,
            gap: 1e-5,
            centre: [0.0; 3],
            turned,
        };
        for seam in SEAMS {
            let what = format!("turned {turned}, seam {seam}");
            let [ball, post] = pair.bodies([0.0, seam]);
            let body = with(Proofs::Sample, |cx| {
                boolean(&post, &ball, BooleanOp::Subtract, cx)
            })
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .body;
            let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            let v = volume(
                &body,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let want = 750.0 * PI - 1_205.504_880_157;
            assert!((v - want).abs() < 1e-6, "{what}: {v} against {want}");
        }
    }
}

/// Far out, a post cut out of a ball exactly the resolution short of its wall is not built at every
/// seam yet (PF11102). Its wall is not thinner than the resolution, and is never called so.
#[test]
fn a_wall_of_the_resolution_far_out_is_not_called_thinner() {
    for turned in [false, true] {
        let pair = Pair {
            big: 10.0,
            r: 5.0,
            gap: -1e-5,
            centre: [100_000.0, -200_000.0, 50_000.0],
            turned,
        };
        for seam in [0.6131, FRAC_PI_2] {
            let [ball, post] = pair.bodies([0.0, seam]);
            let got = with(Proofs::Sample, |cx| {
                boolean(&ball, &post, BooleanOp::Subtract, cx)
            });
            let what = format!("turned {turned}, seam {seam}");
            match got {
                Ok(done) => assert_eq!(done.body.faces().count(), 2, "{what}"),
                Err(e) => assert!(
                    matches!(
                        e,
                        BooleanError::Unsupported(BooleanUnsupported::SsiPair { .. })
                    ),
                    "{what}: {e}"
                ),
            }
        }
    }
}
