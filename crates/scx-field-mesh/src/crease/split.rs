// Written for solidcorex.
//! Keep the segment between inserts on a two-cut triangle as an edge.
use super::{Edge, Face, Marks, Vec3, dot, norm, normal, over, sides, size, sub, unit};

#[derive(Clone, Copy)]
pub(super) struct Vertex {
    pub key: Edge,
    pub p: Vec3,
}

type Triangle = [Vertex; 3];

// Use the same orientation and projected area limits when ranking a
// diagonal as when screening its children against the field.
pub(super) fn child_direction(m: Vec3, axis: Vec3, area: f64) -> Option<Vec3> {
    let dir = unit(m)?;
    (dot(dir, axis) > 0.05 && dot(m, axis) > 1e-5 * area).then_some(dir)
}

fn quality(t: Triangle, axis: Vec3, area: f64, size: f64) -> f64 {
    let p = t.map(|v| v.p);
    let m = normal(p, size);
    if child_direction(m, axis, area).is_none() {
        return 0.;
    }
    let [a, b, c] = p;
    let sum = [sub(a, b), sub(b, c), sub(c, a)]
        .map(|v| over(v, size))
        .map(|v| dot(v, v))
        .into_iter()
        .sum::<f64>();
    norm(m) / sum
}

pub(super) fn children(ids: Face, points: [Vec3; 3], marks: &Marks) -> Vec<Triangle> {
    let [a, b, c] = ids;
    let [x, y, z] = points;
    let mut vertices = [
        Vertex { key: [a, a], p: x },
        Vertex { key: [b, b], p: y },
        Vertex { key: [c, c], p: z },
    ];
    let mut cuts = sides(ids).map(|key| marks.get(&key).map(|&p| Vertex { key, p }));
    // Start at the first crossed side after an untouched one.
    let shift = match cuts {
        [None, Some(_), _] => 1,
        [_, None, Some(_)] => 2,
        _ => 0,
    };
    cuts.rotate_left(shift);
    vertices.rotate_left(shift);
    let [a, b, c] = vertices;
    match cuts {
        [Some(p), Some(q), Some(r)] => vec![[a, p, r], [p, b, q], [r, q, c], [p, q, r]],
        [Some(p), Some(q), None] => {
            let first = [[a, p, q], [a, q, c]];
            let second = [[a, p, c], [p, q, c]];
            let size = size(points);
            let n = normal(points, size);
            let area = norm(n);
            let axis = unit(n).unwrap_or([0.; 3]);
            let worse = |[x, y]: [Triangle; 2]| {
                quality(x, axis, area, size).min(quality(y, axis, area, size))
            };
            let [x, y] = if worse(first) >= worse(second) {
                first
            } else {
                second
            };
            vec![[p, b, q], x, y]
        }
        [Some(p), None, None] => vec![[a, p, c], [p, b, c]],
        _ => vec![[a, b, c]],
    }
}
