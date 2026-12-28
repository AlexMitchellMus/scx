// Written for solidcorex. Apache-2.0.
//! One polynomial quadratic Bézier span, in the direction and over the part swept.

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use crate::geom::bounded::CurvePiece;

/// C(t) = origin + v t + q t², 0 ≤ t ≤ 1 after trimming.
pub(crate) struct Quadratic {
    pub origin: Vec3<Ivl>,
    pub v: Vec3<Ivl>,
    pub q: Vec3<Ivl>,
    /// Unit binormal, constant over the whole parabola.
    pub up: Vec3<Ivl>,
    /// Least speed and radius of curvature on this part.
    pub speed: Ivl,
    pub bend: Ivl,
}

impl Quadratic {
    pub(crate) fn of(piece: &CurvePiece) -> Option<Self> {
        let Curve::Nurbs(n) = &piece.curve else {
            return None;
        };
        let [a, b, c] = n.points() else { return None };
        if n.degree() != 2
            || !n.knot_vector().is_clamped()
            || n.weights()
                .is_some_and(|w| w.windows(2).any(|s| matches!(s, [a, b] if a != b)))
        {
            return None;
        }
        let [a, b, c] = [*a, *b, *c].map(|x| Vec3::from_array(x.map(Ivl::from)));
        let two = Ivl::from(2.);
        let (v, q) = ((b - a) * two, (c - b) - (b - a));
        let (start, end) = (n.domain().min(), n.domain().max());
        let span = Ivl::from(end) - Ivl::from(start);
        let from = (Ivl::from(piece.range.min()) - Ivl::from(start)) / span;
        let dt = (Ivl::from(piece.range.max()) - Ivl::from(piece.range.min())) / span;
        let origin = a + (v + q * from) * from;
        let v = (v + q * (two * from)) * dt;
        let q = q * dt.square();
        // |C' × C''| is constant. The slowest point is the foot on the
        // velocity segment, including either endpoint when the foot lies outside.
        let axis = v.cross(q);
        let size = axis.norm();
        if size.lo <= 0. || !size.is_finite() {
            return None;
        }
        let up = axis.map(|x| x / size);
        let foot = -v.dot(q) / (two * q.norm_squared());
        let t = Ivl::new(foot.lo.clamp(0., 1.), foot.hi.clamp(0., 1.));
        let speed = (v + q * (two * t)).norm();
        let bend = speed.square() * speed / (two * size);
        (bend.lo > 0. && bend.is_finite()).then_some(Self {
            origin,
            v,
            q,
            up,
            speed,
            bend,
        })
    }

    /// Speed of any point of the disc per unit of the original parameter.
    pub(super) fn pace(&self, radius: f64, piece: &CurvePiece) -> f64 {
        let fastest = self.v.norm().hull((self.v + self.q * Ivl::from(2.)).norm());
        let duration = Ivl::from(piece.range.max()) - Ivl::from(piece.range.min());
        (fastest * (Ivl::from(1.) + Ivl::from(radius) / self.bend) / duration).hi
    }
}
