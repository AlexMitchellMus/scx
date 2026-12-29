// Written for solidcorex. Apache-2.0.
//! One piece of a parabola, in the direction and over the part swept: a polynomial quadratic Bézier
//! span, or a parabola as such.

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

/// The least speed of `v + 2 q t` for t in `over`: at the foot of zero on the velocities, or at the end
/// that is nearest where that lies outside.
fn slowest(v: Vec3<Ivl>, q: Vec3<Ivl>, over: Ivl) -> Ivl {
    let two = Ivl::from(2.);
    let foot = -v.dot(q) / (two * q.norm_squared());
    let t = Ivl::new(
        foot.lo.clamp(over.lo, over.hi),
        foot.hi.clamp(over.lo, over.hi),
    );
    (v + q * (two * t)).norm()
}

impl Quadratic {
    pub(crate) fn of(piece: &CurvePiece) -> Option<Self> {
        let two = Ivl::from(2.);
        let vec = |a: [f64; 3]| Vec3::from_array(a.map(Ivl::from));
        let (min, max) = (Ivl::from(piece.range.min()), Ivl::from(piece.range.max()));
        // C(t) = a + v t + q t², and the piece from `from` over `dt`.
        let (a, v, q, from, dt) = match &piece.curve {
            Curve::Nurbs(n) => {
                let [a, b, c] = n.points() else { return None };
                if n.degree() != 2
                    || !n.knot_vector().is_clamped()
                    || n.weights()
                        .is_some_and(|w| w.windows(2).any(|s| matches!(s, [a, b] if a != b)))
                {
                    return None;
                }
                let [a, b, c] = [*a, *b, *c].map(vec);
                let (start, end) = (n.domain().min(), n.domain().max());
                let span = Ivl::from(end) - Ivl::from(start);
                let from = (min - Ivl::from(start)) / span;
                (
                    a,
                    (b - a) * two,
                    (c - b) - (b - a),
                    from,
                    (max - min) / span,
                )
            }
            Curve::Parabola(p) => {
                let frame = p.frame();
                let focal = Ivl::from(p.focal().mm());
                let across = two * focal * Ivl::from(p.sense().sign());
                (
                    frame.origin().to_vec().map(Ivl::from),
                    frame.y().as_vec().map(Ivl::from) * across,
                    frame.x().as_vec().map(Ivl::from) * focal,
                    min,
                    max - min,
                )
            }
            _ => return None,
        };
        let origin = a + (v + q * from) * from;
        let v = (v + q * (two * from)) * dt;
        let q = q * dt.square();
        // |C' × C''| is constant.
        let axis = v.cross(q);
        let size = axis.norm();
        if size.lo <= 0. || !size.is_finite() {
            return None;
        }
        let up = axis.map(|x| x / size);
        let speed = slowest(v, q, Ivl::new(0., 1.));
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

    /// How far (mm) any point of the disc of `radius` goes at most over so much (`part`, 1 for all) of
    /// the piece at either end of it, or as much past that end.
    pub(super) fn reaches(&self, part: f64, radius: f64) -> f64 {
        let two = Ivl::from(2.);
        let over = Ivl::new((-part).next_down(), (1. + part).next_up());
        let at = |t: f64| (self.v + self.q * (two * Ivl::from(t))).norm();
        let fastest = at(over.lo).hull(at(over.hi));
        // The turn for one of t is |C' × C''| / |C'|².
        let turn = two * self.v.cross(self.q).norm() / slowest(self.v, self.q, over).square();
        ((fastest + turn * Ivl::from(radius)) * Ivl::from(part)).hi
    }
}
