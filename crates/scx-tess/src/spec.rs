// Written for solidcorex. Apache-2.0.
//! The spec ([`TessSpec`], scx-tess-model's) and its size field as a face's rules read it.

use scx_num::vector3d::Point3;
pub use scx_tess_model::spec::*;

/// A spec's size field with its zone ([`Ask`]).
pub(crate) trait SpecAsk {
    /// The size field with the zone it is read against.
    fn ask(&self) -> Ask;
}

impl SpecAsk for TessSpec {
    fn ask(&self) -> Ask {
        Ask {
            field: self.size_field().cloned(),
            zone: self.resolution().zone().mm(),
        }
    }
}

/// A spec's size field with its resolution's zone, as a face's rules read it.
#[derive(Clone, Debug)]
pub(crate) struct Ask {
    field: Option<SizeField>,
    zone: f64,
}

impl Ask {
    /// The side asked at `p`, in mm; `None` for no field or no ask there.
    pub(crate) fn at(&self, p: Point3) -> Option<f64> {
        self.field.as_ref().and_then(|f| f.at(p, self.zone))
    }

    /// Whether `a` and `b`, a triangle side or segment, are longer than the field asks at
    /// their middle (within `slack`, a relative room).
    pub(crate) fn exceeded_by(&self, a: Point3, b: Point3, slack: f64) -> bool {
        self.excess(a, b, slack).is_some()
    }

    fn excess(&self, a: Point3, b: Point3, slack: f64) -> Option<(f64, f64)> {
        let d = b - a;
        let limit = self.at(a + d * 0.5)?;
        let length = d.length();
        (length > limit * (1.0 + slack)).then_some((length, limit))
    }

    /// The side length and local limit of the largest relative field violation: of equal ones
    /// the longer side's, whichever corner the triangle starts at.
    pub(crate) fn long_corners(&self, [a, b, c]: [Point3; 3], slack: f64) -> Option<(f64, f64)> {
        [(a, b), (b, c), (c, a)]
            .into_iter()
            .filter_map(|(p, q)| self.excess(p, q, slack))
            .max_by(|&(a, x), &(b, y)| (a / x).total_cmp(&(b / y)).then(a.total_cmp(&b)))
    }

    /// Whether a field is set.
    pub(crate) const fn is_set(&self) -> bool {
        self.field.is_some()
    }
}
