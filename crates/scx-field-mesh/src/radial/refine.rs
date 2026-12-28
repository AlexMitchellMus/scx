// Written for solidcorex.
use super::{
    BTreeMap, Build, Edge, Face, Mesh, Miss, Preview, Refusal, Result, Vec3, advance, blend, cross,
    dot, length, sub,
};

use crate::slivers::unit;
use scx_num::{predicates::orient3d, vector3d::Point3};
use std::cmp::Ordering;

type Splits = BTreeMap<Edge, u32>;
fn edge(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}

fn chart(p: Vec3, c: Vec3) -> Result<Vec3> {
    let d = sub(p, c);
    let h = d[0].abs() + d[1].abs() + d[2].abs();
    if !h.is_normal() {
        return Err(Refusal::Precision);
    }
    Ok(d.map(|x| x / h))
}
fn lookup(points: &[Vec3], id: u32) -> Result<Vec3> {
    points.get(id as usize).copied().ok_or(Refusal::Topology)
}
fn vertices(points: &[Vec3], [a, b, c]: Face) -> Result<[Vec3; 3]> {
    Ok([lookup(points, a)?, lookup(points, b)?, lookup(points, c)?])
}
fn longest(mut face: Face, uv: &[Vec3]) -> Result<(Face, f64)> {
    let [a, b, c] = vertices(uv, face)?;
    let norm = |d: Vec3| d[0] * d[0] + d[1] * d[1];
    let lengths = [norm(sub(a, b)), norm(sub(b, c)), norm(sub(c, a))];
    let (k, value) = lengths
        .into_iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .ok_or(Refusal::Topology)?;
    face.rotate_left(k);
    Ok((face, value))
}

// The first edge of each parent is a longest chart edge. Propagation
// guarantees it is marked whenever either of the other two is marked.
fn split(tr: &mut Vec<Face>, [a, b, c]: Face, marks: &Splits) -> Result<bool> {
    let x = marks.get(&edge(a, b)).copied();
    let y = marks.get(&edge(b, c)).copied();
    let z = marks.get(&edge(c, a)).copied();
    match [x, y, z] {
        [None, None, None] => {
            tr.push([a, b, c]);
            return Ok(false);
        }
        [Some(p), None, None] => tr.extend([[a, p, c], [p, b, c]]),
        [Some(p), Some(q), None] => tr.extend([[p, b, q], [p, q, c], [a, p, c]]),
        [Some(p), None, Some(r)] => tr.extend([[r, a, p], [c, r, p], [c, p, b]]),
        [Some(p), Some(q), Some(r)] => tr.extend([[a, p, r], [b, q, p], [c, r, q], [p, q, r]]),
        _ => return Err(Refusal::Topology),
    }
    Ok(true)
}

enum Check {
    Done(u8),
    Split { reversed: bool },
}

impl Build<'_> {
    // Screen the final coordinate precision. Probe both sides at the face
    // centroid and three positions close to the edges. A single long probe
    // may cross a second surface. A smaller offset can settle such a case.
    fn screen(&mut self, tri: [Vec3; 3], final_report: bool) -> Result<Check> {
        let tri = tri.map(|p| self.cfg.cast(p));
        let [a, b, c] = tri;
        // The squared norm of a cross product scales as the fourth power
        // of face size. Remove the common edge scale before forming it.
        let ab = sub(b, a);
        let ac = sub(c, a);
        let scale = ab.into_iter().chain(ac).map(f64::abs).fold(0., f64::max);
        if scale == 0. || !scale.is_finite() {
            return Err(Refusal::Orientation);
        }
        let scaled = |edge: Vec3| edge.map(|x| x / scale);
        let (ab, ac) = (scaled(ab), scaled(ac));
        // Scaling rounds, and the normal of a thin face can come out on the
        // wrong side. Ask the corners themselves whether the center lies
        // strictly behind the face. That also refuses three on a line.
        let point = |[x, y, z]: Vec3| Point3::new(x, y, z);
        if orient3d(point(a), point(b), point(c), point(self.cfg.center)) != Ordering::Greater {
            return Err(Refusal::Orientation);
        }
        let n = unit(cross(ab, ac)).ok_or(Refusal::Orientation)?;
        let facing = dot(n, sub(a, self.cfg.center));
        if !facing.is_finite() || facing <= 0. {
            return Err(Refusal::Orientation);
        }
        let min = length(ab).min(length(scaled(sub(b, c)))).min(length(ac)) * scale;
        let target = self.cfg.probe * (5. / 6.);
        let mut mask = 0;
        let centroid = |x: f64, y: f64, z: f64| (x + y + z) / 3.;
        let center = [
            centroid(a[0], b[0], c[0]),
            centroid(a[1], b[1], c[1]),
            centroid(a[2], b[2], c[2]),
        ];
        let near = |u: Vec3, v: Vec3, w: Vec3| {
            let value = |x: f64, y: f64, z: f64| 0.1 * x + 0.45 * (y + z);
            [
                value(u[0], v[0], w[0]),
                value(u[1], v[1], w[1]),
                value(u[2], v[2], w[2]),
            ]
        };
        for (j, p) in [center, near(a, b, c), near(b, c, a), near(c, a, b)]
            .into_iter()
            .enumerate()
        {
            let mut reverse = false;
            let mut pass = false;
            for level in 0..6 {
                let step = self.cfg.probe / f64::from(1u32 << (2 * level));
                let l = advance(p, n, -step);
                let r = advance(p, n, step);
                if l == p || r == p {
                    return Err(Refusal::Precision);
                }
                let x = self.sample(l)?;
                let y = self.sample(r)?;
                if x < 0. && y > 0. {
                    pass = true;
                    break;
                }
                reverse |= x > 0. && y < 0.;
                if !final_report && level == 0 && min > target * 2. && x <= y {
                    break;
                }
            }
            if !pass {
                if reverse || !final_report {
                    return Ok(Check::Split { reversed: reverse });
                }
                mask |= 1 << j;
            }
        }
        Ok(Check::Done(mask))
    }

    fn seed(&mut self) -> Result<Mesh> {
        if self.sample(self.cfg.center)? >= 0. {
            return Err(Refusal::Seed);
        }
        let mut m = Mesh::default();
        for d in [
            [1., 0., 0.],
            [0., 1., 0.],
            [-1., 0., 0.],
            [0., -1., 0.],
            [0., 0., 1.],
            [0., 0., -1.],
        ] {
            m.vertices.push(self.radial(d)?);
        }
        for a in 0..4 {
            let b = (a + 1) % 4;
            m.triangles.extend([[a, b, 4], [b, a, 5]]);
        }
        Ok(m)
    }

    fn finish(
        &mut self,
        mut mesh: Mesh,
        rounds: usize,
        checks: &[Option<u8>],
        at_round_limit: bool,
    ) -> Result<Preview> {
        let mut misses = vec![];
        let mut count = 0;
        for (face, mask) in checks.iter().copied().enumerate() {
            self.step(1)?;
            let mask = mask.ok_or(Refusal::Topology)?;
            if mask != 0 {
                count += mask.count_ones() as usize;
                if count > self.cfg.limits.misses {
                    return Err(Refusal::ProbeLimit);
                }
                misses.push(Miss { face, mask });
            }
        }
        for v in &mut mesh.vertices {
            self.step(1)?;
            *v = self.cfg.cast(*v);
        }
        // The initial octahedron is closed. Each globally split edge adds
        // one vertex and two faces without changing the Euler characteristic.
        if mesh.triangles.len() + 4 != mesh.vertices.len() * 2 {
            return Err(Refusal::Topology);
        }
        self.step(1)?;
        Ok(Preview {
            geometry: mesh,
            misses,
            rounds,
            at_round_limit,
            samples: self.samples,
            zero_then_inside_rays: self.zero_then_inside_rays,
            repeated_zero_rays: self.repeated_zero_rays,
            observed_zero_span: self.observed_zero_span,
        })
    }

    fn propagate(&mut self, triangles: &[Face], marks: &mut Splits) -> Result<()> {
        loop {
            let mut changed = false;
            for &[a, b, c] in triangles {
                self.step(1)?;
                let e = edge(a, b);
                if !marks.contains_key(&e)
                    && (marks.contains_key(&edge(b, c)) || marks.contains_key(&edge(c, a)))
                {
                    marks.insert(e, 0);
                    changed = true;
                }
            }
            if !changed {
                return Ok(());
            }
        }
    }

    // The first two coordinates of each octahedral chart form a right
    // triangle. Selecting a longest side in this chart avoids chasing a
    // projection fold with increasingly skinny physical-space triangles.
    pub(super) fn build(mut self) -> Result<Preview> {
        let mut mesh = self.seed()?;
        let mut checks = vec![None; mesh.triangles.len()];
        for level in 0..=self.cfg.limits.rounds {
            self.step(1)?;
            let mut uv = allocated(mesh.vertices.len())?;
            for &p in &mesh.vertices {
                self.step(1)?;
                uv.push(chart(p, self.cfg.center)?);
            }
            let mut marks = Splits::new();
            let mut at_limit = false;
            for (tri, status) in mesh.triangles.iter_mut().zip(&mut checks) {
                self.step(1)?;
                let (rotated, sq) = longest(*tri, &uv)?;
                let outcome = if level < 7 {
                    Check::Split { reversed: false }
                } else if let Some(mask) = *status {
                    Check::Done(mask)
                } else {
                    let p = vertices(&mesh.vertices, *tri)?;
                    let initial = self.screen(p, false)?;
                    if level == self.cfg.limits.rounds
                        && self.cfg.limits.report_at_limit
                        && matches!(initial, Check::Split { .. })
                    {
                        at_limit = true;
                        match self.screen(p, true)? {
                            Check::Done(mask) => Check::Done(mask),
                            Check::Split { .. } => return Err(Refusal::Reversed),
                        }
                    } else {
                        initial
                    }
                };
                match outcome {
                    Check::Done(mask) => *status = Some(mask),
                    Check::Split { reversed } => {
                        if sq <= 4e-12 {
                            return Err(if reversed {
                                Refusal::Reversed
                            } else {
                                Refusal::Precision
                            });
                        }
                        marks.insert(edge(rotated[0], rotated[1]), 0);
                    }
                }
                // Preserve the face order in the final round. The next round
                // rotates unresolved masks together with the vertex indices.
            }
            if marks.is_empty() {
                return self.finish(mesh, level, &checks, at_limit);
            }
            if level == self.cfg.limits.rounds {
                return Err(Refusal::RoundLimit);
            }
            for (tri, status) in mesh.triangles.iter_mut().zip(&mut checks) {
                self.step(1)?;
                let old = *tri;
                *tri = longest(old, &uv)?.0;
                if let Some(mask) = status {
                    let m = *mask;
                    *mask = m & 1;
                    for (k, &v) in tri.iter().enumerate() {
                        let j = old.iter().position(|&x| v == x).ok_or(Refusal::Topology)?;
                        *mask |= ((m >> (j + 1)) & 1) << (k + 1);
                    }
                }
            }
            self.propagate(&mesh.triangles, &mut marks)?;
            let count = mesh.triangles.len() + 2 * marks.len();
            if count > self.cfg.limits.triangles {
                return Err(Refusal::TriangleLimit);
            }
            mesh.vertices
                .try_reserve(marks.len())
                .map_err(|_| Refusal::Allocation)?;
            for (&(a, b), i) in &mut marks {
                self.step(1)?;
                let d = blend(lookup(&uv, a)?, lookup(&uv, b)?, 0.5);
                *i = mesh.vertices.len() as u32;
                mesh.vertices.push(self.radial(d)?);
            }
            let mut triangles = allocated(count)?;
            let mut next = allocated(count)?;
            for (&face, &status) in mesh.triangles.iter().zip(&checks) {
                self.step(1)?;
                if split(&mut triangles, face, &marks)? {
                    next.resize(triangles.len(), None);
                } else {
                    next.push(status);
                }
            }
            if triangles.len() != count || next.len() != count {
                return Err(Refusal::Topology);
            }
            mesh.triangles = triangles;
            checks = next;
        }
        Err(Refusal::RoundLimit)
    }
}

fn allocated<T>(n: usize) -> Result<Vec<T>> {
    let mut vec = Vec::new();
    vec.try_reserve_exact(n).map_err(|_| Refusal::Allocation)?;
    Ok(vec)
}

#[cfg(test)]
mod tests {
    use super::super::{Budget, Coordinates, Error, Field, Limits, Refusal, Settings, Stop, Vec3};
    use super::{Build, Check, length};
    struct Ball;
    impl Field for Ball {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(length(p) - 1.)
        }
        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 1)?;
            self.sample(p)
        }
    }
    #[test]
    fn a_short_side_cannot_settle_a_failed_chord() {
        let mut budget = Budget::new(4096);
        let mut builder = Build {
            field: &Ball,
            budget: &mut budget,
            stop: &Stop::new(),
            cfg: Settings {
                center: [0.; 3],
                radius: 2.,
                probe: 0.03,
                coordinates: Coordinates::Binary32,
                limits: Limits::default(),
            },
            samples: 0,
            repeated_zero_rays: 0,
            zero_then_inside_rays: 0,
            observed_zero_span: 0.,
        };
        let d = 0.0002_f64;
        let tri = [[0., 0., 1.], [d, 0., (1. - d * d).sqrt()], [0., 1., 0.]];
        // All three vertices are on the unit sphere. A long chord still
        // passes well inside the sphere despite the short first edge.
        assert!(matches!(
            builder.screen(tri, false),
            Ok(Check::Split { reversed: false })
        ));
        assert!(matches!(builder.screen(tri,true),Ok(Check::Done(mask)) if mask!=0));
    }

    fn screened(tri: [Vec3; 3]) -> super::Result<Check> {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut build = Build {
            field: &Ball,
            budget: &mut budget,
            stop: &stop,
            cfg: Settings {
                center: [0.; 3],
                radius: 2.,
                probe: 0.03,
                coordinates: Coordinates::Native,
                limits: Limits::default(),
            },
            samples: 0,
            repeated_zero_rays: 0,
            zero_then_inside_rays: 0,
            observed_zero_span: 0.,
        };
        build.screen(tri, false)
    }

    // Three points on a line have no side. Dividing their edges by a
    // length that is no power of two can leave a normal made of rounding.
    #[test]
    fn a_face_of_three_points_on_a_line_is_refused() {
        for i in 0..2000 {
            let [x, y, z] = [i % 13 - 6, i % 11 - 5, i % 7 + 1].map(f64::from);
            let (m, n) = (f64::from(i % 5 + 1), f64::from(i % 17 + 6));
            let at = |t: f64| [0.5 + x * t / 64., 0.25 + y * t / 64., 1. + z * t / 64.];
            for tri in [[at(0.), at(m), at(n)], [at(0.), at(n), at(m)]] {
                let answer = screened(tri);
                assert!(matches!(answer, Err(Refusal::Orientation)), "{tri:?}");
            }
        }
    }

    // The exact cross product of the edges is (0, 0, -k^2): the face looks at
    // the center. In doubles its z comes out as +5.6e-17, and with that normal
    // all four probes would pass.
    #[test]
    fn a_thin_face_that_looks_inward_is_refused() {
        let k = 1. / f64::from(1u32 << 17) / f64::from(1u32 << 17);
        let a = [0., 0., 1.];
        let b = [701_408_733. * k, 1_134_903_170. * k, 1.];
        let c = [433_494_437. * k, 701_408_733. * k, 1.];
        let answer = screened([a, b, c]);
        assert!(matches!(answer, Err(Refusal::Orientation)));
        // A well-shaped face there passes, and turned round it does not.
        let (b, c) = ([0.05, 0., 1.], [0., 0.05, 1.]);
        assert!(matches!(screened([a, b, c]), Ok(Check::Done(0))));
        let answer = screened([a, c, b]);
        assert!(matches!(answer, Err(Refusal::Orientation)));
    }
}
