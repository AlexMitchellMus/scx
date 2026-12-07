// Written for solidcorex. Apache-2.0.
//! The surface tangent to a developed piece along a ruling, laid in the flat edge to edge with
//! it: the plane tangent along the ruling, and the cylinder of a given radius touching the
//! piece along it (ported from the pin's `develop/tangent.rs`). Both are closed forms on the
//! piece's [`FaceChart`].
//!
//! A developable surface's normal is constant along each ruling (do Carmo §5-8, Pottmann and
//! Wallner §6.1), so the plane through a ruling with that normal, and a cylinder whose axis runs
//! parallel to the ruling at its radius along that normal, touch the piece along the whole
//! ruling. Their offsets at the piece's depth touch its neutral surface along the offset ruling,
//! so the development of the piece and the new surface together is one isometry: the new chart
//! is placed so that the ruling's flat image is shared and the flat continues across it without
//! a turn.
//!
//! The flat of a development is `P(M^m(chart))`: the chart, mirrored by `M (x, y) = (x, -y)`
//! when the surface's natural normal runs against the flat's `+z`, then placed by the rigid
//! motion `P`. A tangent plane keeps the piece's normal, so its mirror; a cylinder's natural
//! normal points out from its axis ([`Sense::Forward`]), so it is mirrored exactly when its axis
//! lies on the flat's `+z` side, and its depth along that normal is the sheet depth with its
//! sign.
//!
//! | pin (`develop/tangent.rs`) | here |
//! |---|---|
//! | `Laid { surface: eval::Surface, depth, placement, mirrored }` | [`Laid`], data, the surface scx-surface's |
//! | `AxisSide` | [`AxisSide`] |
//! | `tangent_plane`, `tangent_cylinder` | [`tangent_plane`], [`tangent_cylinder`], refusing with [`TangentRefusal`] |
//! | `ruling`, `place`, `mirror`, `fail` | private `ruling`, `place`, `mirror`; the refusal typed |
//! | the cylinder's ruling: the chart's `(0, 1)` | the same (scx-surface's `v` runs along the axis) |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §4-2,
//! §5-8; H. Pottmann, J. Wallner, *Computational Line Geometry* (2001), §6.1; N. J. Higham,
//! *Accuracy and Stability of Numerical Algorithms* (2002), §3.1 (`γ_n`).

use core::fmt;

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::motion2::Rigid2;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use crate::face_chart::{ChartRefusal, FaceChart};

/// A surface laid in the flat: the surface, its depth along its natural normal, the motion that
/// places its (mirrored) chart, and whether the chart is mirrored (`flat = placement(M^m(chart))`).
#[derive(Clone, Debug, PartialEq)]
pub struct Laid {
    /// The surface.
    pub surface: Surface,
    /// The depth along its natural normal of the neutral surface.
    pub depth: f64,
    /// Where its chart lies in the flat.
    pub placement: Rigid2,
    /// Whether the flat is the chart's mirror image.
    pub mirrored: bool,
}

/// The side of the flat a cylinder's axis lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AxisSide {
    /// The flat's `+z` side, the side the sheet's positive depth runs to.
    Plus,
    /// The other side.
    Minus,
}

/// Why no tangent surface is laid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TangentRefusal {
    /// A line end, the slack or the radius is not finite, or the slack is below 0.
    NotFinite,
    /// The line lies off the ruling through its near end by `off`, more than `allowed` (the
    /// slack and the test's rounding).
    NotRuling {
        /// How far the far end lies off the ruling.
        off: f64,
        /// The most allowed.
        allowed: f64,
    },
    /// A cone line from or through the apex.
    AtApex,
    /// The line, or its ruling in space, has no length.
    EdgeNoLength,
    /// A cylinder's radius is not above 0.
    Radius {
        /// The radius.
        radius: f64,
    },
    /// The chart refused (the piece's, or the new surface's at its depth).
    Chart(ChartRefusal),
}

impl fmt::Display for TangentRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a line end, slack or radius is not finite"),
            Self::NotRuling { off, allowed } => {
                write!(f, "the line lies {off} off a ruling, more than {allowed}")
            }
            Self::AtApex => f.write_str("the line runs from or through the cone's apex"),
            Self::EdgeNoLength => f.write_str("the line has no length"),
            Self::Radius { radius } => write!(f, "the radius {radius} is not above 0"),
            Self::Chart(c) => write!(f, "{c}"),
        }
    }
}

impl core::error::Error for TangentRefusal {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Chart(c) => Some(c),
            _ => None,
        }
    }
}

impl From<ChartRefusal> for TangentRefusal {
    fn from(c: ChartRefusal) -> Self {
        Self::Chart(c)
    }
}

/// `M`: the mirror `(x, y) -> (x, -y)` when `mirrored`.
fn mirror(p: Point2, mirrored: bool) -> Point2 {
    if mirrored { Point2::new(p.x, -p.y) } else { p }
}

/// [`mirror`] of a vector.
fn mirror_vec(v: Vec2, mirrored: bool) -> Vec2 {
    if mirrored { Vec2::new(v.x, -v.y) } else { v }
}

/// The ruling of the piece through the flat line's near end, and the piece's normal there.
struct Ruling {
    /// The near end on the source surface.
    at: Point3,
    /// The unit direction of the ruling in space, toward the far end.
    along: Vec3,
    /// The source's unit natural normal along the ruling.
    normal: Vec3,
    /// The unit direction of the ruling in the flat, toward the far end.
    flat: Vec2,
}

/// The ruling through `line[0]` of the piece `chart` laid by `placement` (mirrored or not),
/// once `line[1]` is proved on it within `slack` and the rounding of the test.
fn ruling(
    chart: &FaceChart,
    placement: &Rigid2,
    mirrored: bool,
    line: [Point2; 2],
    slack: f64,
) -> Result<Ruling, TangentRefusal> {
    let [a, b] = line;
    if !([a.x, a.y, b.x, b.y].iter().all(|c| c.is_finite()) && slack.is_finite() && slack >= 0.0) {
        return Err(TangentRefusal::NotFinite);
    }
    let cone = matches!(chart.surface(), Surface::Cone(_));
    // Every line of a plane is a ruling. A cylinder's rulings are the chart's lines of one x, so
    // their flat direction is the placed (mirrored) `(0, 1)`; a cone's run through its apex, the
    // chart's origin, which the motion carries to its shift.
    let off = match chart.surface() {
        Surface::Cylinder(_) => {
            let j = placement.vector(mirror_vec(Vec2::new(0.0, 1.0), mirrored));
            let lj = fmath::hypot(j.x, j.y);
            let d = Vec2::new(b.x - a.x, b.y - a.y);
            // `d` rounds each coordinate once and the cross product `γ_2` more (`γ_3` of its
            // terms); the turn is a few units off unit length, so the quotient by its length
            // (`γ_3` with the root) bounds both: `γ_6` of the terms over the length.
            let size = (d.x * j.y).abs() + (d.y * j.x).abs();
            Some(((d.x * j.y - d.y * j.x).abs() / lj, gamma(6) * size / lj))
        }
        Surface::Cone(_) => {
            let apex = placement.shift();
            let (p, q) = (
                Vec2::new(a.x - apex.x, a.y - apex.y),
                Vec2::new(b.x - apex.x, b.y - apex.y),
            );
            let lp = fmath::hypot(p.x, p.y);
            if lp.is_nan() || lp <= 0.0 {
                return Err(TangentRefusal::AtApex);
            }
            // The differences round once, the cross product `γ_2` more (`γ_4` of its terms), and
            // the quotient by the length `γ_3`: `γ_7` of the terms over the length bounds both.
            let size = (p.x * q.y).abs() + (p.y * q.x).abs();
            Some(((p.x * q.y - p.y * q.x).abs() / lp, gamma(7) * size / lp))
        }
        _ => None,
    };
    if let Some((off, rounding)) = off {
        let allowed = slack + rounding;
        if off.is_nan() || off > allowed {
            return Err(TangentRefusal::NotRuling { off, allowed });
        }
    }
    // A cone's ruling is a ray from the apex: a line on its line but through the apex is none.
    if cone {
        let s = placement.shift();
        let dot = (a.x - s.x) * (b.x - s.x) + (a.y - s.y) * (b.y - s.y);
        if dot.is_nan() || dot <= 0.0 {
            return Err(TangentRefusal::AtApex);
        }
    }

    let back = placement.inverse();
    let ca = mirror(back.point(a), mirrored);
    let cb = mirror(back.point(b), mirrored);
    let uv_a = chart.param(ca, 0.0)?;
    let uv_b = chart.param(cb, uv_a.x)?;
    // The far end taken on the ruling through the near one: one u on a cylinder or a cone.
    let uv_e = match chart.surface() {
        Surface::Cylinder(_) | Surface::Cone(_) => Point2::new(uv_a.x, uv_b.y),
        _ => uv_b,
    };
    let at = chart.lift(uv_a, 0.0)?;
    let along = (chart.lift(uv_e, 0.0)? - at)
        .length_and_unit()
        .map(|(_, u)| *u)
        .ok_or(TangentRefusal::EdgeNoLength)?;
    let normal = chart.normal(uv_a)?;
    let far = placement.point(mirror(chart.point(uv_e)?, mirrored));
    let flat = Vec2::new(far.x - a.x, far.y - a.y)
        .normalized()
        .ok_or(TangentRefusal::EdgeNoLength)?;
    Ok(Ruling {
        at,
        along,
        normal,
        flat: *flat,
    })
}

/// The motion that places a chart whose ruling leaves its origin along the unit `dir` (mirrored
/// or not) so that the origin lands on `a` and the ruling runs along the flat's unit `flat`.
fn place(dir: Vec2, mirrored: bool, a: Point2, flat: Vec2) -> Result<Rigid2, TangentRefusal> {
    Rigid2::onto(Point2::ORIGIN, mirror_vec(dir, mirrored), a, flat)
        .ok_or(TangentRefusal::EdgeNoLength)
}

/// The plane tangent to the piece (`chart` laid by `placement`, `mirrored` or not) along the
/// ruling the flat line `line` folds to, laid edge to edge with the piece: its chart's origin at
/// `line[0]`, its first axis along the ruling. `slack` is the most `line[1]` may lie off the
/// ruling through `line[0]` (the bounds of the line's ends; 0 for exact ends).
///
/// # Errors
/// [`TangentRefusal::NotFinite`] for a number not finite or a slack below 0;
/// [`TangentRefusal::NotRuling`] for a line that is no ruling of a cylinder or a cone;
/// [`TangentRefusal::EdgeNoLength`] for a line with no length; [`TangentRefusal::AtApex`] for a
/// cone line from or through the apex; the chart's refusals.
pub fn tangent_plane(
    chart: &FaceChart,
    placement: &Rigid2,
    mirrored: bool,
    line: [Point2; 2],
    slack: f64,
) -> Result<Laid, TangentRefusal> {
    let r = ruling(chart, placement, mirrored, line, slack)?;
    // x along the ruling, z the normal, y = z x x.
    let frame = Frame::new(r.at, r.normal, r.along).ok_or(TangentRefusal::EdgeNoLength)?;
    let surface = Surface::Plane(Plane::new(frame));
    FaceChart::of(&surface, chart.depth())?;
    Ok(Laid {
        surface,
        depth: chart.depth(),
        placement: place(Vec2::new(1.0, 0.0), mirrored, line[0], r.flat)?,
        mirrored,
    })
}

/// The cylinder of `radius` touching the piece (`chart` laid by `placement`, `mirrored` or not)
/// along the ruling the flat line `line` folds to, its axis on `side` of the flat, laid edge to
/// edge with the piece: its chart's origin at `line[0]`, its rulings along the line. Its depth is
/// the piece's neutral surface's, along the cylinder's own (outward) normal. `slack` as
/// [`tangent_plane`].
///
/// # Errors
/// As [`tangent_plane`]; [`TangentRefusal::Radius`] for a radius not above 0; the chart's
/// [`ChartRefusal::NeutralRadius`] where the depth takes the neutral cylinder onto or past its
/// axis.
pub fn tangent_cylinder(
    chart: &FaceChart,
    placement: &Rigid2,
    mirrored: bool,
    line: [Point2; 2],
    slack: f64,
    radius: f64,
    side: AxisSide,
) -> Result<Laid, TangentRefusal> {
    if !radius.is_finite() {
        return Err(TangentRefusal::NotFinite);
    }
    if radius <= 0.0 {
        return Err(TangentRefusal::Radius { radius });
    }
    let r = ruling(chart, placement, mirrored, line, slack)?;
    // The flat's `+z` side in space, and the sheet's depth along it.
    let (up, sheet_depth) = if mirrored {
        (-r.normal, -chart.depth())
    } else {
        (r.normal, chart.depth())
    };
    let (sign, cylinder_mirrored) = match side {
        AxisSide::Plus => (1.0, true),
        AxisSide::Minus => (-1.0, false),
    };
    // From the axis to the touching ruling: the cylinder's outward normal there, `-sign up`.
    let x = up * -sign;
    let frame =
        Frame::new(r.at + up * (sign * radius), r.along, x).ok_or(TangentRefusal::EdgeNoLength)?;
    let cylinder = Cylinder::new(frame, Length::from_mm(radius), Sense::Forward)
        .map_err(|_| TangentRefusal::Radius { radius })?;
    let surface = Surface::Cylinder(cylinder);
    let depth = -sign * sheet_depth;
    FaceChart::of(&surface, depth)?;
    Ok(Laid {
        surface,
        depth,
        placement: place(Vec2::new(0.0, 1.0), cylinder_mirrored, line[0], r.flat)?,
        mirrored: cylinder_mirrored,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::FRAC_PI_2;
    use scx_surface::Cone;

    /// The point of space the flat point `p` of a laid surface folds to, on its neutral surface.
    fn fold(l: &Laid, p: Point2) -> Point3 {
        let chart = FaceChart::of(&l.surface, l.depth).unwrap();
        let c = mirror(l.placement.inverse().point(p), l.mirrored);
        let uv = chart.param(c, 0.0).unwrap();
        chart.lift(uv, l.depth).unwrap()
    }

    fn near(a: Point3, b: Point3) {
        assert!(
            (a.x - b.x).abs() <= 1e-12 && (a.y - b.y).abs() <= 1e-12 && (a.z - b.z).abs() <= 1e-12,
            "{a:?} != {b:?}"
        );
    }

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn floor() -> Laid {
        Laid {
            surface: Surface::Plane(Plane::new(Frame::WORLD)),
            depth: 0.5,
            placement: Rigid2::IDENTITY,
            mirrored: false,
        }
    }

    fn next_plane(l: &Laid, line: [Point2; 2]) -> Laid {
        let chart = FaceChart::of(&l.surface, l.depth).unwrap();
        tangent_plane(&chart, &l.placement, l.mirrored, line, 0.0).unwrap()
    }

    fn next_cylinder(l: &Laid, line: [Point2; 2], radius: f64, side: AxisSide) -> Laid {
        let chart = FaceChart::of(&l.surface, l.depth).unwrap();
        tangent_cylinder(&chart, &l.placement, l.mirrored, line, 0.0, radius, side).unwrap()
    }

    fn turned(angle: f64, by: Vec2) -> Rigid2 {
        Rigid2::new(angle, by).unwrap()
    }

    /// The plane tangent to a plane along any line is the plane itself.
    #[test]
    fn a_plane_tangent_to_a_plane_folds_as_it() {
        let f = floor();
        let t = next_plane(&f, [p(1.0, 0.0), p(3.0, 2.0)]);
        assert!(!t.mirrored);
        for q in [p(1.0, 0.0), p(4.0, -2.0), p(-3.0, 7.5)] {
            near(fold(&t, q), fold(&f, q));
        }
    }

    /// A cylinder of radius 2 under a plane along x = 1, at depth 0.5: the flat past the line
    /// rolls down round the axis (1, y, -2) at the neutral radius 2.5.
    #[test]
    fn a_cylinder_below_a_plane_rolls_the_flat_down() {
        let k = next_cylinder(&floor(), [p(1.0, 0.0), p(1.0, 2.0)], 2.0, AxisSide::Minus);
        assert!(!k.mirrored);
        assert_eq!(k.depth, 0.5);
        near(fold(&k, p(1.0, 3.0)), Point3::new(1.0, 3.0, 0.5));
        near(
            fold(&k, p(1.0 + 2.5 * FRAC_PI_2, 3.0)),
            Point3::new(3.5, 3.0, -2.0),
        );
        let t = 0.3;
        let (s, c) = fmath::sin_cos(t);
        near(
            fold(&k, p(1.0 + 2.5 * t, -4.0)),
            Point3::new(1.0 + 2.5 * s, -4.0, -2.0 + 2.5 * c),
        );
    }

    /// A cylinder above the plane is mirrored, at depth -0.5 along its outward normal: the flat
    /// rolls up round the axis (1, y, 2) at the neutral radius 1.5.
    #[test]
    fn a_cylinder_above_a_plane_is_mirrored_and_rolls_up() {
        let k = next_cylinder(&floor(), [p(1.0, 0.0), p(1.0, 2.0)], 2.0, AxisSide::Plus);
        assert!(k.mirrored);
        assert_eq!(k.depth, -0.5);
        near(fold(&k, p(1.0, 3.0)), Point3::new(1.0, 3.0, 0.5));
        near(
            fold(&k, p(1.0 + 1.5 * FRAC_PI_2, 3.0)),
            Point3::new(2.5, 3.0, 2.0),
        );
    }

    /// Plane, quarter cylinder below, then the tangent plane at the bend's end: the flange runs
    /// straight down from (3.5, y, -2), both for a bend down and, mirrored, for a bend up.
    #[test]
    fn a_ninety_degree_bend_lays_its_flange_edge_to_edge() {
        let w = 1.0 + 2.5 * FRAC_PI_2;
        let k = next_cylinder(&floor(), [p(1.0, 0.0), p(1.0, 2.0)], 2.0, AxisSide::Minus);
        let f = next_plane(&k, [p(w, 0.0), p(w, 2.0)]);
        assert!(!f.mirrored);
        near(fold(&f, p(w, 1.0)), Point3::new(3.5, 1.0, -2.0));
        near(fold(&f, p(w + 4.0, 1.0)), Point3::new(3.5, 1.0, -6.0));

        let w = 1.0 + 1.5 * FRAC_PI_2;
        let k = next_cylinder(&floor(), [p(1.0, 0.0), p(1.0, 2.0)], 2.0, AxisSide::Plus);
        let f = next_plane(&k, [p(w, 0.0), p(w, 2.0)]);
        assert!(f.mirrored);
        near(fold(&f, p(w + 4.0, 1.0)), Point3::new(2.5, 1.0, 6.0));
    }

    fn cylinder10(placement: Rigid2) -> Laid {
        Laid {
            surface: Surface::Cylinder(
                Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap(),
            ),
            depth: 0.0,
            placement,
            mirrored: false,
        }
    }

    /// The tangent plane of a cylinder of radius 10 along its ruling at angle 0 is x = 10: the
    /// flat across the ruling runs along the cylinder's y.
    #[test]
    fn a_cylinder_tangent_plane_along_a_ruling() {
        let c = cylinder10(turned(0.7, Vec2::new(3.0, -1.0)));
        let a = c.placement.point(p(0.0, 0.0));
        let b = c.placement.point(p(0.0, 5.0));
        let t = next_plane(&c, [a, b]);
        let q = c.placement.point(p(-6.0, 2.0));
        near(fold(&t, q), Point3::new(10.0, -6.0, 2.0));
    }

    /// A line given far end first lays the same tangent plane.
    #[test]
    fn a_reversed_line_lays_the_same_plane() {
        let c = cylinder10(turned(-2.1, Vec2::new(-4.0, 9.0)));
        let a = c.placement.point(p(0.0, 5.0));
        let b = c.placement.point(p(0.0, 0.0));
        let t = next_plane(&c, [a, b]);
        let q = c.placement.point(p(-6.0, 2.0));
        near(fold(&t, q), Point3::new(10.0, -6.0, 2.0));
    }

    /// A line across a cylinder's rulings is refused with its distance off the ruling.
    #[test]
    fn a_line_off_the_ruling_is_refused() {
        let chart = FaceChart::of(&cylinder10(Rigid2::IDENTITY).surface, 0.0).unwrap();
        let line = [p(0.0, 0.0), p(1.0, 5.0)];
        match tangent_plane(&chart, &Rigid2::IDENTITY, false, line, 0.5) {
            Err(TangentRefusal::NotRuling { off, allowed }) => {
                assert_eq!(off, 1.0);
                assert!((0.5..0.5 + 1e-12).contains(&allowed));
            }
            r => panic!("{r:?}"),
        }
        assert!(tangent_plane(&chart, &Rigid2::IDENTITY, false, line, 1.0).is_ok());
    }

    /// An S bend: up round (1, y, 2) at neutral radius 1.5 for a quarter, then off the mirrored
    /// bend round (5, y, 2) at neutral radius 2.5, which is not mirrored and rolls on upward.
    #[test]
    fn a_bend_off_a_mirrored_bend_rolls_on() {
        let up = next_cylinder(&floor(), [p(1.0, 0.0), p(1.0, 2.0)], 2.0, AxisSide::Plus);
        let w = 1.0 + 1.5 * FRAC_PI_2;
        let k = next_cylinder(&up, [p(w, 0.0), p(w, 2.0)], 2.0, AxisSide::Minus);
        assert!(!k.mirrored);
        assert_eq!(k.depth, 0.5);
        near(fold(&k, p(w, 1.0)), Point3::new(2.5, 1.0, 2.0));
        let t = 0.4;
        let (s, c) = fmath::sin_cos(t);
        near(
            fold(&k, p(w + 2.5 * t, 1.0)),
            Point3::new(5.0 - 2.5 * c, 1.0, 2.0 + 2.5 * s),
        );
        near(
            fold(&k, p(w + 2.5 * FRAC_PI_2, -3.0)),
            Point3::new(5.0, -3.0, 4.5),
        );
    }

    fn cone() -> Laid {
        Laid {
            surface: Surface::Cone(
                Cone::new(Frame::WORLD, Length::from_mm(5.0), 0.3, Sense::Forward).unwrap(),
            ),
            depth: 0.0,
            placement: Rigid2::IDENTITY,
            mirrored: false,
        }
    }

    /// The cone's parameter at angle `phi`, its ruling there, its natural normal, and the
    /// flat's unit way across the ruling (a quarter turn on from its way out from the apex).
    fn cone_ruling(phi: f64) -> (f64, Vec3, Vec3, Vec2) {
        let (s, c) = fmath::sin_cos(phi);
        let (sa, ca) = fmath::sin_cos(0.3);
        let radial = Vec3::new(c, s, 0.0);
        let along = *(Vec3::Z + radial * fmath::tan(0.3)).normalized().unwrap();
        let normal = radial * ca - Vec3::Z * sa;
        let (fs, fc) = fmath::sin_cos(-phi * sa);
        (
            Cone::arcs().parameter(phi),
            along,
            normal,
            Vec2::new(-fs, fc),
        )
    }

    /// A cone's tangent plane along the ruling at angle 0.4 holds the ruling, and a flat point 2
    /// across it folds 2 along `normal x along` from the ruling's point.
    #[test]
    fn a_cone_tangent_plane_is_the_plane_of_its_ruling_and_normal() {
        let k = cone();
        let chart = FaceChart::of(&k.surface, 0.0).unwrap();
        let (u, along, normal, across) = cone_ruling(0.4);
        let a = chart.point(p(u, 0.0)).unwrap();
        let b = chart.point(p(u, 3.0)).unwrap();
        let t = next_plane(&k, [a, b]);
        let m = chart.point(p(u, 1.5)).unwrap();
        let on = chart.lift(p(u, 1.5), 0.0).unwrap();
        near(fold(&t, m), on);
        let q = Point2::new(m.x + across.x * 2.0, m.y + across.y * 2.0);
        near(fold(&t, q), on + normal.cross(along) * 2.0);
    }

    /// The cylinder of radius 3 under a cone's ruling at angle 0.4 (depth 0): a flat point at
    /// arc 1 across folds `3 sin(1/3)` across and `3 (1 - cos(1/3))` down the normal.
    #[test]
    fn a_cylinder_under_a_cone_ruling_rolls_away_from_it() {
        let k = cone();
        let chart = FaceChart::of(&k.surface, 0.0).unwrap();
        let (u, along, normal, across) = cone_ruling(0.4);
        let a = chart.point(p(u, 0.0)).unwrap();
        let b = chart.point(p(u, 3.0)).unwrap();
        let cyl = next_cylinder(&k, [a, b], 3.0, AxisSide::Minus);
        assert!(!cyl.mirrored);
        let m = chart.point(p(u, 1.5)).unwrap();
        let on = chart.lift(p(u, 1.5), 0.0).unwrap();
        near(fold(&cyl, m), on);
        let (s, c) = fmath::sin_cos(1.0 / 3.0);
        let want = on + normal.cross(along) * (3.0 * s) - normal * (3.0 * (1.0 - c));
        near(
            fold(&cyl, Point2::new(m.x + across.x, m.y + across.y)),
            want,
        );
    }

    /// A cone line through the apex is no ruling: its ends lie on opposite rays.
    #[test]
    fn a_cone_line_through_the_apex_is_refused() {
        let chart = FaceChart::of(&cone().surface, 0.0).unwrap();
        let a = chart.point(p(cone_ruling(0.4).0, 0.0)).unwrap();
        let line = [a, Point2::new(a.x * -2.0, a.y * -2.0)];
        assert_eq!(
            tangent_plane(&chart, &Rigid2::IDENTITY, false, line, 0.0).map(|_| ()),
            Err(TangentRefusal::AtApex)
        );
    }
}
