// Written for solidcorex. Apache-2.0.
//! A corner that touches a line of its own wall, between planes (row PF11531).
//!
//! A bar stands on a wall, and one corner of its foot is on the wall's edge to a floor: one vertex of
//! four faces and five edges. Moved, the floor's line and the bar's corner go apart, though by no more
//! than the tolerance both are still on every face there. [`super::shared_corner`] would keep them
//! one vertex, and a body that has lost its touch would carry it on. So its choice is not asked
//! where the corner is seen to part ([`parts`]).
//!
//! Both places are read from the planes, before the move and after it: the corner of the wall and the
//! bar's two sides, and how far that stands over the floor. The vertex's own point only fixes where
//! they are measured from. A plane is known up to the rounding of its place, so each height is an
//! interval ([`over`]), wide where the three planes are close to dependent.

use std::collections::BTreeSet;

use scx_brep::{FaceId, Vertex};
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

/// Whether the corner `v`, of planes alone, parts from the line it touches as its faces move to
/// `now`: where the move takes it a resolution or more over the floor, or under it, and it then stands
///
/// - inside the wall, a resolution or more off the line; or
/// - on the line's other side, no farther off than it stood before. A corner past the line by less than
///   the resolution is the line's own, but the one vertex already stood off by as much the other way.
///
/// `zone` is the resolution, which a gap may be exactly. `false` wherever a face is not a plane, before
/// the move or after it, and wherever the last digits leave open which side of the line the corner is on.
pub(super) fn parts<'s>(
    v: Vertex<'_>,
    was: impl Fn(FaceId) -> Option<&'s Surface>,
    now: impl Fn(FaceId) -> Option<&'s Surface>,
    zone: f64,
) -> bool {
    try_parts(v, was, now, zone).unwrap_or(false)
}

fn try_parts<'s>(
    v: Vertex<'_>,
    was: impl Fn(FaceId) -> Option<&'s Surface>,
    now: impl Fn(FaceId) -> Option<&'s Surface>,
    zone: f64,
) -> Option<bool> {
    let touch = Touch::of(v)?;
    // Every surface is seen to be a plane before any of them decides.
    let [before, after] = [
        touch.planes(|f| plane(was(f)?))?,
        touch.planes(|f| plane(now(f)?))?,
    ];
    let at = v.point();
    let inner = touch.inner(before[3], zone)?;
    let (old, new) = (over(before, at)? * inner, over(after, at)? * inner);
    // The corner is on the wall, so its way to the line there is at least the height over the floor.
    let through = tells(old) && tells(new) && old.is_positive() != new.is_positive();
    let stands = if through {
        new.mig() <= old.mag()
    } else {
        new.is_positive() && new.hi >= zone
    };
    Some(stands && (new - old).mag() >= zone)
}

/// The side of the line is told: the height is not 0 for any place the planes may have.
fn tells(height: Ivl) -> bool {
    height.is_finite() && height.mig() > 0.0
}

/// The faces of a corner that touches a line of its own wall, and the edges of its foot.
struct Touch {
    /// The wall, the bar's two sides and the floor.
    faces: [FaceId; 4],
    /// The ways the foot's edges on the wall leave the corner.
    foot: Vec<Vec3>,
}

impl Touch {
    /// The four faces of `v`'s five edges, where two of those are one line that runs on through it.
    fn of(v: Vertex<'_>) -> Option<Self> {
        let mut edges: Vec<([FaceId; 2], Vec3)> = Vec::with_capacity(5);
        for e in v.edges() {
            let mut fins = e.fins().map(|f| f.face);
            let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
                return None;
            };
            if edges.len() == 5 || a == b {
                return None;
            }
            let far = [e.start(), e.end()]
                .into_iter()
                .find(|w| w.id() != v.id())?;
            edges.push(([a.min(b), a.max(b)], far.point() - v.point()));
        }
        if edges.len() != 5 {
            return None;
        }
        // The line runs on through the corner, two edges on the same two faces.
        let on = |pair: [FaceId; 2]| edges.iter().filter(move |e| e.0 == pair);
        let pair = edges.iter().find(|e| on(e.0).count() == 2)?.0;
        let foot: Vec<&([FaceId; 2], Vec3)> = edges.iter().filter(|e| e.0 != pair).collect();
        let round: BTreeSet<FaceId> = foot.iter().flat_map(|e| e.0).collect();
        let (wall, floor) = match pair.map(|f| round.contains(&f)) {
            [true, false] => (pair[0], pair[1]),
            [false, true] => (pair[1], pair[0]),
            _ => return None,
        };
        let sides: Vec<FaceId> = round.into_iter().filter(|&f| f != wall).collect();
        let &[g, h] = sides.as_slice() else {
            return None;
        };
        let foot = (foot.iter().filter(|e| e.0.contains(&wall)))
            .map(|e| e.1)
            .collect();
        Some(Self {
            faces: [wall, g, h, floor],
            foot,
        })
    }

    fn planes<'s>(&self, of: impl Fn(FaceId) -> Option<&'s Plane>) -> Option<[&'s Plane; 4]> {
        let [w, g, h, floor] = self.faces;
        Some([of(w)?, of(g)?, of(h)?, of(floor)?])
    }

    /// The side of the floor's line the foot is on, `1` along the floor's normal or `-1`; `None`
    /// where no edge of the foot goes more than `zone` from the line.
    fn inner(&self, floor: &Plane, zone: f64) -> Option<Ivl> {
        let up = floor.frame().z().as_vec();
        let far =
            (self.foot.iter().map(|e| e.dot(up))).max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
        (far.abs() > zone).then(|| Ivl::from(far.signum()))
    }
}

const fn plane(s: &Surface) -> Option<&Plane> {
    match s {
        Surface::Plane(p) => Some(p),
        _ => None,
    }
}

/// How far the common point of the first three planes stands over the fourth, along its normal, for
/// every place the planes may have; `None` where the three may be dependent. Measured about `at`, so
/// that no coordinate far from the origin is multiplied.
fn over([w, g, h, floor]: [&Plane; 4], at: Point3) -> Option<Ivl> {
    let [a, b, c, d] = [w, g, h, floor].map(|p| held(p, at));
    let (bc, ca, ab) = (b.0.cross(c.0), c.0.cross(a.0), a.0.cross(b.0));
    let det = a.0.dot(bc);
    if !tells(det) {
        return None;
    }
    let times = |v: Vec3<Ivl>, k: Ivl| v.map(|x| x * k);
    let tip = times(bc, a.1) + times(ca, b.1) + times(ab, c.1);
    let height = d.0.dot(tip) / det - d.1;
    height.is_finite().then_some(height)
}

/// The plane's normal and its height over `at`, each with what rounding leaves open of it: a coordinate of
/// the plane's place by its own size ([`rounding_of_copies`]), a normal by two units of 1.
fn held(p: &Plane, at: Point3) -> (Vec3<Ivl>, Ivl) {
    let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
    let about = |by: f64| Ivl::new(-by, by);
    let normal = n.map(|x| Ivl::from(x) + about(2.0 * f64::EPSILON));
    let from = |o: f64, at: f64| Ivl::difference(o, at) + about(rounding_of_copies(o).mm());
    let from = Vec3::new(from(o.x, at.x), from(o.y, at.y), from(o.z, at.z));
    (normal, normal.dot(from))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::collections::BTreeMap;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    const TOL: f64 = 1e-5;

    /// A block of 20 with a bar through its end wall that rises `slope`, its lowest corner on the
    /// floor's edge.
    struct Bar {
        body: Brep,
        o: Point3,
    }

    impl Bar {
        fn new(o: Point3, slope: f64) -> Self {
            let doc = Document::default();
            let mut set = PlainCx::new();
            let cx = &mut set.cx(&doc);
            let (sin, cos) = (scx_num::fmath::sin(slope), scx_num::fmath::cos(slope));
            let mut block = |o: Point3, x: Vec3, z: Vec3, size: [f64; 3]| {
                let at = Frame::new(o, z, x).unwrap();
                scx_make::block(&at, size.map(Length::from_mm), cx)
                    .unwrap()
                    .body
            };
            let base = block(o, Vec3::X, Vec3::Z, [20.0; 3]);
            let (along, up) = (Vec3::new(cos, 0.0, sin), Vec3::new(-sin, 0.0, cos));
            let bar = block(o + Vec3::new(9.0, 9.0, 0.0), along, up, [7.0, 15.0, 3.0]);
            let body = boolean(&base, &bar, BooleanOp::Union, cx).unwrap().body;
            Self { body, o }
        }

        /// The corner, and its wall, the bar's two sides there and the floor.
        fn corner(&self) -> (Vertex<'_>, [FaceId; 4]) {
            let at = self.o + Vec3::new(9.0, 20.0, 0.0);
            let v = (self.body.vertices())
                .find(|v| v.point().distance(at) < 1e-6)
                .unwrap();
            (v, Touch::of(v).unwrap().faces)
        }

        fn normal(&self, f: FaceId) -> Vec3 {
            plane(self.surface(f)).unwrap().frame().z().as_vec()
        }

        fn surface(&self, f: FaceId) -> &Surface {
            self.body.face(f).unwrap().surface()
        }

        /// The plane of `f` moved up by `by`.
        fn raised(&self, f: FaceId, by: f64) -> Surface {
            let at = plane(self.surface(f)).unwrap().frame();
            let to = Frame::new(at.origin() + Vec3::Z * by, at.z().as_vec(), at.x().as_vec());
            Surface::Plane(Plane::new(to.unwrap()))
        }

        /// Whether the corner parts as the floor goes from `was` over the block's floor to `now`, with
        /// `other` in place of some faces' surfaces after the move, or before it as well.
        fn parts(&self, [was, now]: [f64; 2], other: &[(FaceId, Surface)], both: bool) -> bool {
            let (v, [.., floor]) = self.corner();
            let make = |h: f64, swap: bool| {
                let mut all: BTreeMap<FaceId, Surface> = (self.corner().1.into_iter())
                    .map(|f| (f, self.surface(f).clone()))
                    .collect();
                all.insert(floor, self.raised(floor, h));
                if swap {
                    all.extend(other.iter().cloned());
                }
                all
            };
            let (a, b) = (make(was, both), make(now, true));
            parts(v, |f| a.get(&f), |f| b.get(&f), TOL)
        }
    }

    /// Near the origin, off it by no round numbers, and so far out that a step of a coordinate is
    /// `1.5e-11` and `1.2e-10`.
    fn places() -> [Point3; 4] {
        [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.3, -7.7, 2.1),
            Point3::new(1e5, -3.5e4, 1.1e5),
            Point3::new(1e6, 1e6, -1e6),
        ]
    }

    #[test]
    fn a_corner_a_resolution_clear_of_its_line_parts_wherever_the_part_stands() {
        for o in places() {
            for slope in [0.03, 0.2, 0.8] {
                let bar = Bar::new(o, slope);
                let parts = |from: f64, to: f64| bar.parts([from * TOL, to * TOL], &[], false);
                let name = format!("{o:?} {slope}");
                // The floor drawn back by the resolution or more, and through the corner.
                assert!(parts(0.0, -1.0), "{name}: back");
                assert!(parts(0.0, -3.0), "{name}: well back");
                assert!(parts(-0.5, 0.5), "{name}: through");
                assert!(parts(0.5, -0.5), "{name}: back through");
                assert!(parts(-0.9, 0.1), "{name}: through to less");
                assert!(parts(-0.5, -1.5), "{name}: from off the line");
                // Still on the line, short of the resolution, or on past the corner; through to farther off
                // than before, and off by a resolution but not by this move.
                for (from, to) in [
                    (0.0, 0.0),
                    (0.0, -0.5),
                    (-0.2, 0.2),
                    (-0.5, 0.0),
                    (0.0, 1.0),
                    (-0.1, 0.9),
                    (-0.2, -1.1),
                ] {
                    assert!(!parts(from, to), "{name}: {from} {to}");
                }
            }
        }
    }

    /// The step of the last digit at the place is no displacement.
    #[test]
    fn what_rounding_leaves_is_on_the_line() {
        for o in places() {
            let bar = Bar::new(o, 0.2);
            let last = o.z.abs().max(1.0) * f64::EPSILON;
            for by in [-last, last] {
                assert!(!bar.parts([by, by], &[], false), "{o:?}");
                assert!(!bar.parts([by, 1e-5], &[], false), "{o:?}");
            }
        }
    }

    /// So far out that one step of a coordinate is a tenth of the resolution, no side is told.
    #[test]
    fn where_rounding_is_as_large_as_the_gap_no_corner_parts() {
        let bar = Bar::new(Point3::new(1e10, 1.1e10, -1e10), 0.2);
        for (from, to) in [(0.0, -1.0), (0.0, 0.0), (-0.5, 0.5)] {
            assert!(
                !bar.parts([from * TOL, to * TOL], &[], false),
                "{from} {to}"
            );
        }
    }

    /// Any curved face, before the move or after it, leaves the corner to the choice among its
    /// crossings, whichever face the ids put first and however far another stands off.
    #[test]
    fn no_curved_face_is_passed_over() {
        let bar = Bar::new(Point3::new(0.0, 0.0, 0.0), 0.2);
        let (_, [wall, g, h, floor]) = bar.corner();
        let through = [-0.5 * TOL, 0.5 * TOL];
        assert!(bar.parts(through, &[], false), "all planes");
        for (off, curved) in [(g, h), (h, g), (g, wall), (h, wall), (g, floor), (floor, h)] {
            let at = plane(bar.surface(curved)).unwrap().frame();
            let round = Cylinder::new(*at, Length::from_mm(5.0), Sense::Forward).unwrap();
            let round = (curved, Surface::Cylinder(round));
            let away = (off, bar.raised(off, 0.02 * TOL));
            for both in [false, true] {
                assert!(
                    !bar.parts(through, std::slice::from_ref(&round), both),
                    "{both}"
                );
                let swapped = [away.clone(), round.clone()];
                assert!(!bar.parts(through, &swapped, both), "{both}");
            }
        }
    }

    /// Sides so close to one plane that the last digits move their corner by more than the gap.
    #[test]
    fn a_corner_the_planes_do_not_fix_does_not_part() {
        let bar = Bar::new(Point3::new(1e5, -3.5e4, 1.1e5), 0.2);
        let (v, [_, g, h, _]) = bar.corner();
        assert!(bar.parts([0.0, -TOL], &[], false));
        for lean in [1e-7, 1e-12, 0.0] {
            let n = bar.normal(g) + bar.normal(h) * lean;
            let at = Frame::new(v.point(), n, Vec3::Y).unwrap();
            let near = (h, Surface::Plane(Plane::new(at)));
            assert!(!bar.parts([0.0, -TOL], &[near], true), "{lean:e}");
        }
    }
}
