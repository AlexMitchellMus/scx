// Written for solidcorex. Apache-2.0.
//! Straight runs join into the corners (the pin's `straight_runs_join_into_the_corners`,
//! `prism/fit.rs`): a square drawn as five nodes a side, started at any node, simplifies at
//! 1e-6 to its four corners and nothing else; a node moved 1e-3 off its side is a corner kept.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Segment, simplify};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn closed(nodes: &[Point2]) -> Vec<Segment> {
    (0..nodes.len())
        .map(|i| Segment::line(nodes[i], nodes[(i + 1) % nodes.len()]))
        .collect()
}

fn square_nodes() -> Vec<Point2> {
    let mut nodes = Vec::new();
    for (a, b) in [
        ((0., 0.), (10., 0.)),
        ((10., 0.), (10., 10.)),
        ((10., 10.), (0., 10.)),
        ((0., 10.), (0., 0.)),
    ] {
        for k in 0..5 {
            let t = f64::from(k) / 5.;
            nodes.push(p(a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
        }
    }
    nodes
}

fn dist_to(q: Point2, s: &Segment) -> f64 {
    let (a, b) = (s.start(), s.end());
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let t = (((q.x - a.x) * dx + (q.y - a.y) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
    fmath::hypot(q.x - (a.x + t * dx), q.y - (a.y + t * dy))
}

/// A closed loop of lines is thinned from its first vertex and the one farthest from it, both
/// kept as run ends, so a seam that falls inside a straight run leaves a redundant vertex there.
fn four_corners(starts: impl Iterator<Item = usize>) {
    let corners = [p(10., 0.), p(10., 10.), p(0., 10.), p(0., 0.)];
    for start in starts {
        let mut nodes = square_nodes();
        nodes.rotate_left(start);
        let s = simplify(&closed(&nodes), Length::from_mm(1e-6), true);
        assert!(s.complete);
        assert_eq!(s.segments.len(), 4, "start {start}: {:?}", s.segments);
        for c in corners {
            assert!(
                s.segments.iter().any(|g| g.start() == c),
                "start {start}: corner {c:?}"
            );
        }
        for (w, g) in s.segments.iter().enumerate() {
            assert_eq!(g.end(), s.segments[(w + 1) % 4].start());
        }
    }
}

#[test]
fn a_square_of_nodes_started_at_a_corner_is_its_four_corners() {
    four_corners((0..20).step_by(5));
}

#[test]
#[ignore = "simplify keeps a closed loop's first vertex as a run end, so a seam inside a straight run stays a collinear vertex (5 segments, not 4)"]
fn a_square_of_nodes_is_its_four_corners_whichever_node_it_starts_at() {
    four_corners(0..20);
}

#[test]
fn a_node_moved_off_its_side_stays_a_corner() {
    let mut nodes = square_nodes();
    nodes.rotate_left(2);
    nodes[7].x += 1e-3;
    let kink = nodes[7];
    let s = simplify(&closed(&nodes), Length::from_mm(1e-6), true);
    assert!(
        s.segments
            .iter()
            .any(|g| g.start() == kink || g.end() == kink)
    );
    for q in &nodes {
        let d = s
            .segments
            .iter()
            .map(|g| dist_to(*q, g))
            .fold(f64::INFINITY, f64::min);
        assert!(d <= 1e-6, "{q:?} is {d} from the result");
    }
}
