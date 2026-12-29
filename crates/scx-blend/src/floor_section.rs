// Written for solidcorex. Apache-2.0.
//! The walls of a body cut just under a flat floor (row `PF10873`). Where a foot's round is joined to a
//! floor that another blend covers in part, the floor's outline is carried on under that blend from the
//! sides beside it. No rim of the floor says whether that is where the body's walls run there: a tab of the
//! plate, a notch, a corner or an opening may lie wholly under the blend. The section does say it, however
//! the walls are divided and whatever stands on them: it is read from every face of the body, none reached
//! by steps from the blend.
//!
//! The outline is taken only where, within the ring the round passes over, the section is exactly the
//! outline's own sides ([`Section::is_told`]): no wall but those the floor's rims show and the lines carried
//! on, and a wall all along each of those lines. A wall is told by where it is, never by which face it is on:
//! another loop or a further piece of a face whose rim is known is a wall like any other. What is not read in
//! closed form (a net, a surface about another axis, a curved edge where it is cut) is held by its box, and
//! denies the outline if that comes within the ring; so does a body with no level to cut it at.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Finished, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Generator, Surface};

use crate::chain::outward;
use crate::fill_past_rim::{SQUARE, any_square_to};
use crate::foot_on_foot::Paced;
use crate::swath::{Swath, Trace};

/// A piece of a plane wall where it meets the floor's plane.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Flat {
    /// The way out of the material, in the floor's plane.
    out: Vec3,
    ends: [Point3; 2],
}

impl Flat {
    /// The line it lies on.
    fn support(&self, centre: Point3) -> Line {
        Line {
            out: self.out,
            far: self.out.dot(self.ends[0] - centre),
        }
    }
}

/// The line of a plane wall in the floor's plane: the way out of the material, and how far along that it passes
/// from the swath's centre.
#[derive(Clone, Copy, Debug)]
struct Line {
    out: Vec3,
    far: f64,
}

impl Line {
    /// Its values, each told from every other.
    fn bits(self) -> [u64; 4] {
        [self.out.x, self.out.y, self.out.z, self.far].map(f64::to_bits)
    }

    /// Whether the whole of `piece` lies on it within `tol`, the material on the same side: the piece is then
    /// gathered on it. The piece's own line need not run along the whole of what else is.
    fn gathers(self, piece: &Flat, centre: Point3, tol: f64) -> bool {
        piece.out.dot(self.out) > 0.0
            && piece.out.cross(self.out).length() <= SQUARE
            && (piece.ends.iter()).all(|p| (self.out.dot(*p - centre) - self.far).abs() <= tol)
    }
}

/// A piece of a cylinder or a cone about the floor's normal where it meets the floor's plane.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Bent {
    /// Whether the way out of the material is away from the axis.
    outside: bool,
    centre: Point3,
    radius: f64,
    /// Where it starts, as a direction from the axis, and the angle it runs on from there round the floor's
    /// normal, a whole turn at most.
    from: Vec3,
    turn: f64,
}

/// The section of a body just under a floor, each wall of it read where it meets the floor's plane.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Section {
    flat: Vec<Flat>,
    bent: Vec<Bent>,
    /// For each face it cuts that is not read, a box that holds it (`None`: it has none).
    held: Vec<Option<Extent3d>>,
    /// The body has no level to cut it at.
    unread: bool,
}

/// A side of the outline: the rim of the floor it lies on, and where the outline runs along that rim's line
/// past the rim.
pub(crate) type CarriedOn = (EdgeId, [Point3; 2]);

/// The cap on the estimated price of one box, in reads of a curve's or a surface's own data, paid for ahead: the
/// stop is not asked while they are done.
const MOST_READS: usize = 1 << 18;

/// The steps an analytic curve's box, or a face's of one use, is paid as.
const BOX: usize = 8;

/// The heights an edge's curve or a face's surface may take, and a box that holds it.
type Reach = ([f64; 2], Option<Extent3d>);

/// Heights that are not known.
const ANY: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

/// The least and the most of `points` along `up` from `on`.
fn heights(points: &[Point3], (on, up): (Point3, Vec3)) -> [f64; 2] {
    points
        .iter()
        .map(|p| (*p - on).dot(up))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
            [lo.min(h), hi.max(h)]
        })
}

/// The heights a box takes in, every height where there is none.
fn held(of: Option<Extent3d>, floor: (Point3, Vec3)) -> [f64; 2] {
    of.map_or(ANY, |b| heights(&b.corners(), floor))
}

/// The box of two points.
fn box_of([a, b]: [Point3; 2]) -> Option<Extent3d> {
    Extent3d::from_bounds(
        a.x.min(b.x),
        a.y.min(b.y),
        a.z.min(b.z),
        a.x.max(b.x),
        a.y.max(b.y),
        a.z.max(b.z),
    )
}

fn along(a: Vec3, up: Vec3) -> bool {
    a.cross(up).length() <= SQUARE
}

/// How far the edge `e` reaches, paid for before it is read: its ends where it is straight, else its curve's
/// box, met for a circle and an ellipse with the heights of the whole of it, which are no wider where the floor
/// is level with no axis. A curve of too many
/// points is not read.
fn edge_reach<E: From<Exhausted> + From<Stopped>>(
    e: Edge<'_, Finished>,
    floor: (Point3, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reach, E> {
    let ends = [e.start().point(), e.end().point()];
    let curve = match e.shape() {
        EdgeShape::Curve { curve, .. } => curve,
        EdgeShape::Collapsed => return Ok((heights(&ends, floor), box_of(ends))),
    };
    let round = |f: &scx_num::frame::Frame, [a, b]: [f64; 2]| {
        let up = floor.1;
        let wide = fmath::hypot(a * Vec3::from(f.x()).dot(up), b * Vec3::from(f.y()).dot(up));
        let at = (f.origin() - floor.0).dot(up);
        [at - wide, at + wide]
    };
    let whole = match curve {
        Curve::Line(_) => return Ok((heights(&ends, floor), box_of(ends))),
        Curve::Circle(c) => round(c.frame(), [c.radius().mm(); 2]),
        Curve::Ellipse(c) => round(c.frame(), [c.semi_x().mm(), c.semi_y().mm()]),
        _ => ANY,
    };
    let steps = match curve {
        Curve::Nurbs(n) => n.points().len().saturating_mul(n.degree() + 1),
        _ => BOX,
    };
    if steps > MOST_READS {
        return Ok((ANY, None));
    }
    paced.pay::<E>(steps, budget, stop)?;
    let bx = e.curve_box();
    let [lo, hi] = held(bx, floor);
    Ok(([lo.max(whole[0]), hi.min(whole[1])], bx))
}

/// What reading a box of the surface costs: `None` where that is not known before it is done, a fitted net
/// saying nothing of its definition's size (a sweep, an offset, a surface carried through a map).
fn surface_price(s: &Surface) -> Option<usize> {
    let net = |n: &NurbsSurface<3>| {
        [ParamAxis::U, ParamAxis::V]
            .iter()
            .fold(n.points().points().len(), |c, a| {
                c.saturating_mul(n.degree(*a) + 1)
            })
    };
    let p = match s {
        Surface::Nurbs(n) => return Some(net(n)),
        Surface::Procedural(p) => p,
        _ => return Some(BOX),
    };
    match p.definition() {
        // it is its net
        Definition::Blend(_) => Some(net(p.net())),
        // its net, and its generator over each part of each quarter of the turn
        Definition::Revolution(r) => {
            let g = match r.generator() {
                Generator::Nurbs(g) => g.points().len().saturating_mul(g.degree() + 1),
                Generator::Line { .. } | Generator::Conic { .. } => BOX,
                _ => return None,
            };
            Some(net(p.net()).saturating_add(g.saturating_mul(16)))
        }
        _ => None,
    }
}

/// What reading the boxes of a pcurve costs: `None` for one read through the chart of a curve in space, whose
/// own points it does not show.
fn pcurve_price(c: &Curve2) -> Option<usize> {
    match c {
        // its points are read for the box of each part of it, and twice whole
        Curve2::Nurbs(n) => {
            Some((n.points().len().saturating_mul(n.degree() + 1)).saturating_mul(BOX))
        }
        Curve2::Line(_)
        | Curve2::Circle(_)
        | Curve2::Ellipse(_)
        | Curve2::Parabola(_)
        | Curve2::Hyperbola(_)
        | Curve2::AngleLine(_)
        | Curve2::AngleWave(_)
        | Curve2::BoostLine(_) => Some(BOX),
        _ => None,
    }
}

/// What reading the box of the face `f` costs, its boundary's and its surface's reads counted, `None` where
/// one of them has no known price.
fn price<E: From<Exhausted> + From<Stopped>>(
    f: Face<'_, Finished>,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, E> {
    let Some(mut all) = surface_price(f.surface()) else {
        return Ok(None);
    };
    for u in f.uses() {
        paced.pay::<E>(1, budget, stop)?;
        let one = match u.geom() {
            UseGeom::Pcurve { curve, .. } => pcurve_price(curve),
            UseGeom::Point(_) => Some(BOX),
        };
        let Some(one) = one else {
            return Ok(None);
        };
        all = all.saturating_add(one);
    }
    Ok(Some(all))
}

/// The heights and a box of a whole sphere or torus: `None` for any other surface.
fn whole_reach(s: &Surface, (on, up): (Point3, Vec3)) -> Option<Reach> {
    // the way from the centre to the farthest place along `d`
    let (centre, far): (Point3, Box<dyn Fn(Vec3) -> f64>) = match s {
        Surface::Sphere(s) => {
            let r = s.radius().mm();
            (s.frame().origin(), Box::new(move |_| r))
        }
        Surface::Torus(t) => {
            let (z, major, minor) = (Vec3::from(t.frame().z()), t.major().mm(), t.minor().mm());
            let far = move |d: Vec3| major * d.cross(z).length() + minor;
            (t.frame().origin(), Box::new(far))
        }
        _ => return None,
    };
    let half = Vec3::new(far(Vec3::X), far(Vec3::Y), far(Vec3::Z));
    let (at, h) = ((centre - on).dot(up), far(up));
    Some(([at - h, at + h], box_of([centre - half, centre + half])))
}

/// How far the surface of the face `f` reaches over the face, paid for before it is read ([`price`]). One of no
/// known price, or of too high a one, is not read: a sphere or a torus then counts whole, any other anywhere.
fn face_reach<E: From<Exhausted> + From<Stopped>>(
    f: Face<'_, Finished>,
    floor: (Point3, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reach, E> {
    let whole = whole_reach(f.surface(), floor);
    let steps = price::<E>(f, paced, budget, stop)?.filter(|n| *n <= MOST_READS);
    let Some(steps) = steps else {
        return Ok(whole.unwrap_or((ANY, None)));
    };
    paced.pay::<E>(steps, budget, stop)?;
    let bx = f.surface_box();
    let own = held(bx, floor);
    Ok(match whole {
        Some(([lo, hi], all)) => ([lo.max(own[0]), hi.min(own[1])], bx.or(all)),
        None => (own, bx),
    })
}

/// The level a body is cut at under a floor (a height below 0), from the heights its edges start and end at.
/// Those within the resolution under the floor belong to it: the level lies midway between the lowest of them
/// and the highest further down, so that no edge ends at it, and no wall that comes up to the floor ends
/// above it.
#[derive(Clone, Copy, Debug)]
struct Level {
    tol: f64,
    /// The lowest end that belongs to the floor, and the highest under those.
    floor: f64,
    under: f64,
}

impl Level {
    /// The least part of the resolution those two lie apart: rounding is far below it.
    const APART: f64 = 1.0 / 1024.0;

    const fn new(tol: f64) -> Self {
        Self {
            tol,
            floor: 0.0,
            under: f64::NEG_INFINITY,
        }
    }

    fn add(&mut self, h: f64) {
        if h < -self.tol {
            self.under = self.under.max(h);
        } else {
            self.floor = self.floor.min(h);
        }
    }

    /// `None` where nothing lies under the floor, or the two are too near one another.
    fn at(self) -> Option<f64> {
        (self.under.is_finite() && self.floor - self.under > self.tol * Self::APART)
            .then_some(0.5 * (self.floor + self.under))
    }
}

/// How a face is read where the section cuts it.
#[derive(Clone, Copy)]
enum Wall {
    /// A plane, its way out of the material in the floor's plane.
    Flat(Vec3),
    /// A cylinder or cone about the floor's normal: which side is out, a point of the axis in the floor's
    /// plane and the radius there.
    Bent(bool, Point3, f64),
    /// Straight along a direction, so within its edges' hull, and not read.
    Ruled,
    Other,
}

impl Wall {
    fn of(body: &Brep, f: Face<'_, Finished>, (on, up): (Point3, Vec3)) -> Self {
        let bent = |frame: &scx_num::frame::Frame, radius: f64, slope: f64, sense: f64| {
            let z = Vec3::from(frame.z());
            if !along(z, up) {
                return Self::Ruled;
            }
            let h = (frame.origin() - on).dot(up);
            let radius = radius - slope * h * z.dot(up);
            // the side the natural normal is on, seen along the frame's x
            match outward(body, f.id(), Vec3::X * sense) {
                Some(out) if radius > 0.0 => {
                    Self::Bent(out.x > 0.0, frame.origin() - up * h, radius)
                }
                _ => Self::Ruled,
            }
        };
        match f.surface() {
            Surface::Plane(p) => outward(body, f.id(), p.frame().z().into())
                .map(|n| n - up * n.dot(up))
                .filter(|n| n.length() > SQUARE)
                .and_then(crate::crease::unit)
                .map_or(Self::Ruled, Self::Flat),
            Surface::Cylinder(c) => bent(c.frame(), c.radius().mm(), 0.0, c.sense().sign()),
            Surface::Cone(c) => bent(
                c.frame(),
                c.radius().mm(),
                c.slope_along_z(),
                c.sense().sign(),
            ),
            // straight along its direction, at any lean
            Surface::Procedural(p)
                if matches!(
                    p.definition(),
                    Definition::Extrusion(_) | Definition::DraftWall(_)
                ) =>
            {
                Self::Ruled
            }
            _ => Self::Other,
        }
    }
}

/// The circle's arc `c` over `turn` from its parameter `a` to `b`, as a piece of the wall `outside`, `centre`,
/// `radius` run round `up`.
fn arc(
    (outside, centre, radius): (bool, Point3, f64),
    (c, [a, b]): (&scx_curve::Circle, [f64; 2]),
    up: Vec3,
) -> Bent {
    let t = if Vec3::from(c.frame().z()).dot(up) * c.sense().sign() > 0.0 {
        a
    } else {
        b
    };
    Bent {
        outside,
        centre,
        radius,
        from: (c.point(t) - c.frame().origin()) * (1.0 / c.radius().mm()),
        turn: (b - a).min(TAU),
    }
}

impl Bent {
    /// The point `turn` on from its start.
    fn at(&self, up: Vec3, turn: f64) -> Point3 {
        let way = self.from * fmath::cos(turn) + up.cross(self.from) * fmath::sin(turn);
        self.centre + way * self.radius
    }

    /// Its trace in `swath`'s plane.
    fn trace(&self, up: Vec3, swath: &Swath) -> Trace {
        let ends = [0.0, 0.5 * self.turn, self.turn].map(|t| self.at(up, t));
        swath.circle((self.centre, self.radius), ends, self.turn >= TAU)
    }

    /// The values of its circle and its side, each told from every other.
    fn bits(&self) -> (bool, [u64; 4]) {
        let c = self.centre;
        (self.outside, [c.x, c.y, c.z, self.radius].map(f64::to_bits))
    }

    /// Whether `other` lies on its circle, the material on the same side, within `tol`.
    fn joins(&self, other: &Self, tol: f64) -> bool {
        other.outside == self.outside
            && other.centre.distance(self.centre) <= tol
            && (other.radius - self.radius).abs() <= tol
    }

    /// The angles from its start that the pieces `of` its circle run over, on the turn before, its own and
    /// the next, so that a piece across the start is whole.
    fn beside<E: From<Exhausted> + From<Stopped>>(
        &self,
        of: &[Self],
        (up, tol): (Vec3, f64),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, E> {
        let side = up.cross(self.from);
        let mut on: Vec<[f64; 2]> = Vec::new();
        for o in of {
            paced.pay::<E>(1, budget, stop)?;
            if self.joins(o, tol) {
                let a = fmath::atan2(o.from.dot(side), o.from.dot(self.from)).rem_euclid(TAU);
                on.extend([a - TAU, a, a + TAU].map(|a| [a, a + o.turn]));
            }
        }
        Ok(on)
    }
}

/// The intervals of the line that `of` cover and `by` do not, each a connected one: `of` counts as one piece
/// over a joint no wider than `join`, however it is divided.
fn uncovered<E: From<Exhausted> + From<Stopped>>(
    of: Vec<[f64; 2]>,
    by: Vec<[f64; 2]>,
    join: f64,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, E> {
    let mut one = |mut all: Vec<[f64; 2]>, join: f64| -> Result<Vec<[f64; 2]>, E> {
        all.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]));
        let mut out: Vec<[f64; 2]> = Vec::new();
        for [lo, hi] in all {
            paced.pay::<E>(1, budget, stop)?;
            match out.last_mut() {
                Some(last) if lo <= last[1] + join => last[1] = last[1].max(hi),
                _ => out.push([lo, hi]),
            }
        }
        Ok(out)
    };
    let (of, by) = (one(of, join)?, one(by, 0.0)?);
    let mut out = Vec::new();
    let mut by = by.into_iter().peekable();
    for [mut from, to] in of {
        paced.pay::<E>(1, budget, stop)?;
        while let Some(&[lo, hi]) = by.peek() {
            if lo >= to {
                break;
            }
            if lo > from {
                out.push([from, lo]);
            }
            from = from.max(hi);
            // one that runs on past the end may cover the next too
            if hi > to {
                break;
            }
            paced.pay::<E>(1, budget, stop)?;
            by.next();
        }
        if from < to {
            out.push([from, to]);
        }
    }
    Ok(out)
}

/// Whether the round walls `of` run nowhere in `swath` but where the pieces `by` do: all that lies on one
/// circle, its material on one side, is taken together, and each connected part left over is judged once.
///
/// Each circle that a wall of `of` lies on is read once, by its own values alone and round from one direction:
/// no reading stands for a circle that differs from it in any bit, and none depends on which wall comes first
/// or on how the walls are divided there.
fn bent_told<E: From<Exhausted> + From<Stopped>>(
    of: &[Bent],
    by: &[Bent],
    (swath, up): (&Swath, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, E> {
    let tol = swath.tol();
    let Some(start) = any_square_to(up) else {
        return Ok(of.is_empty());
    };
    let mut read: BTreeSet<(bool, [u64; 4])> = BTreeSet::new();
    for b in of {
        paced.pay::<E>(1, budget, stop)?;
        if read.contains(&b.bits()) || !swath.enters(&b.trace(up, swath), 0.0) {
            continue;
        }
        read.insert(b.bits());
        let b = &Bent {
            from: start,
            turn: TAU,
            ..*b
        };
        let at = (up, 2.0 * tol);
        let walls = b.beside::<E>(of, at, paced, budget, stop)?;
        let rims = b.beside::<E>(by, at, paced, budget, stop)?;
        for [from, to] in uncovered::<E>(walls, rims, tol / b.radius, paced, budget, stop)? {
            paced.pay::<E>(1, budget, stop)?;
            // the way round is not to be told from the ends of one shorter than the resolution
            if to <= 0.0 || from >= TAU || (to - from) * b.radius <= tol {
                continue;
            }
            let side = up.cross(b.from);
            let left = Bent {
                from: b.from * fmath::cos(from) + side * fmath::sin(from),
                turn: (to - from).min(TAU),
                ..*b
            };
            if swath.enters(&left.trace(up, swath), tol) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// [`bent_told`] for the pieces of plane walls, all that lies on one line taken together: each line read once,
/// by its own values alone, along it from the place nearest the swath's centre.
fn flat_told<E: From<Exhausted> + From<Stopped>>(
    of: &[Flat],
    by: &[Flat],
    (swath, up): (&Swath, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, E> {
    let tol = swath.tol();
    let centre = swath.centre();
    let mut lines = [Lines::default(), Lines::default()];
    for (l, pieces) in lines.iter_mut().zip([of, by]) {
        for w in pieces {
            paced.pay::<E>(1, budget, stop)?;
            l.add(*w, centre);
        }
    }
    let [walls, rims] = lines;
    let mut read: BTreeSet<[u64; 4]> = BTreeSet::new();
    for w in of {
        paced.pay::<E>(1, budget, stop)?;
        let line = w.support(centre);
        let out = |t: Trace| !swath.enters(&t, 0.0);
        if read.contains(&line.bits()) || swath.line(w.ends[0], w.ends[1]).is_some_and(out) {
            continue;
        }
        read.insert(line.bits());
        let at = (up, centre, 2.0 * tol);
        let on = walls.beside::<E>(line, at, paced, budget, stop)?;
        let covers = rims.beside::<E>(line, at, paced, budget, stop)?;
        let (foot, way) = (centre + line.out * line.far, up.cross(line.out));
        for [from, to] in uncovered::<E>(on, covers, tol, paced, budget, stop)? {
            paced.pay::<E>(1, budget, stop)?;
            let ends = [from, to].map(|t| foot + way * t);
            if (swath.line(ends[0], ends[1])).is_some_and(|t| swath.enters(&t, tol)) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

impl Section {
    /// The section of `body` under the floor through `on`, whose normal out of the material is `up`, at the
    /// level that lies nearest under it and at no edge's end ([`Level`]). Each wall is read where it meets the
    /// floor's plane.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    // perf: PF10873: every edge and face of the body read once for a floor where a foot meets another blend
    pub(crate) fn under<E: From<Exhausted> + From<Stopped>>(
        body: &Brep,
        floor: (Point3, Vec3),
        tol: f64,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, E> {
        let mut edges: BTreeMap<EdgeId, Reach> = BTreeMap::new();
        let mut level = Level::new(tol);
        for e in body.edges() {
            paced.pay::<E>(1, budget, stop)?;
            let reach = edge_reach::<E>(e, floor, paced, budget, stop)?;
            for h in reach.0 {
                level.add(h);
            }
            edges.insert(e.id(), reach);
        }
        let mut out = Self::default();
        let Some(level) = level.at() else {
            out.unread = true;
            return Ok(out);
        };
        for f in body.faces() {
            paced.pay::<E>(1, budget, stop)?;
            out.cut::<E>(body, f, (floor, level), &edges, paced, budget, stop)?;
        }
        Ok(out)
    }

    /// Reads the face `f` where `level` cuts it.
    fn cut<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        body: &Brep,
        f: Face<'_, Finished>,
        (floor, level): ((Point3, Vec3), f64),
        edges: &BTreeMap<EdgeId, Reach>,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), E> {
        let (on, up) = floor;
        let cuts = |[lo, hi]: [f64; 2]| lo <= level && level <= hi;
        let wall = Wall::of(body, f, floor);
        if matches!(wall, Wall::Other) {
            let (span, bx) = face_reach::<E>(f, floor, paced, budget, stop)?;
            if cuts(span) {
                self.held.push(bx);
            }
            return Ok(());
        }
        // highest and lowest on its edges, and within their hull
        let mut span = [f64::INFINITY, f64::NEG_INFINITY];
        let mut hull: Option<Option<Extent3d>> = None;
        // every edge cut is straight; every edge is a line or a circle round `up`
        let (mut straight, mut plain) = (true, true);
        let mut at: Vec<Point3> = Vec::new();
        let mut arcs: Vec<Bent> = Vec::new();
        // the edges cut that the face lies on one side of
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        for u in f.uses() {
            paced.pay::<E>(1, budget, stop)?;
            let e = u.edge();
            let (own, bx) = edges.get(&e.id()).copied().unwrap_or((ANY, None));
            span = [span[0].min(own[0]), span[1].max(own[1])];
            hull = Some(match hull {
                None => bx,
                Some(h) => h.zip(bx).map(|(a, b)| a.union(b)),
            });
            let curve = match e.shape() {
                EdgeShape::Curve { curve, interval } => Some((curve, interval)),
                EdgeShape::Collapsed => None,
            };
            match curve {
                Some((Curve::Line(_), _)) if cuts(own) => {
                    // where it meets the floor's plane, or ends within the resolution under it
                    let (a, b) = (e.start().point(), e.end().point());
                    let (ha, hb) = ((a - on).dot(up), (b - on).dot(up));
                    let t = (ha.max(hb).min(0.0) - ha) / (hb - ha);
                    at.push(a + (b - a) * t);
                    if !once.remove(&e.id()) {
                        once.insert(e.id());
                    }
                }
                Some((Curve::Line(_), _)) => {}
                Some((Curve::Circle(c), i)) if !cuts(own) && along(c.frame().z().into(), up) => {
                    if let Wall::Bent(outside, centre, radius) = wall {
                        let wall = (outside, centre, radius);
                        arcs.push(arc(wall, (c, [i.min(), i.max()]), up));
                    }
                }
                _ => {
                    straight &= !cuts(own);
                    plain = false;
                }
            }
        }
        if !cuts(span) {
            return Ok(());
        }
        match wall {
            Wall::Flat(out) if straight && at.len().is_multiple_of(2) => {
                let way = up.cross(out);
                paced.pay::<E>(at.len(), budget, stop)?;
                at.sort_unstable_by(|a, b| (*a - on).dot(way).total_cmp(&(*b - on).dot(way)));
                let pieces = at.as_chunks::<2>().0;
                self.flat
                    .extend(pieces.iter().map(|&ends| Flat { out, ends }));
            }
            // cut across no edge but its own seam, it goes all the way round
            Wall::Bent(outside, centre, radius)
                if straight
                    && once.is_empty()
                    && let Some(from) = any_square_to(up) =>
            {
                self.bent.push(Bent {
                    outside,
                    centre,
                    radius,
                    from,
                    turn: TAU,
                });
            }
            // cut across its own generators alone, it shows all it is round the axis on its other edges
            Wall::Bent(..) if straight && plain && !arcs.is_empty() => self.bent.append(&mut arcs),
            _ => self.held.push(hull.flatten()),
        }
        Ok(())
    }

    /// Whether, within `swath` over the floor `f`, the section is the outline's own sides: the walls across the
    /// rims of `f` that `up` does not hold, each along its rim, and the lines `on` carried on from those.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(crate) fn is_told<E: From<Exhausted> + From<Stopped>>(
        &self,
        body: &Brep,
        (f, up): (FaceId, &BTreeSet<EdgeId>),
        on: &[CarriedOn],
        (swath, axis): (&Swath, Vec3),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, E> {
        if self.unread {
            return Ok(false);
        }
        let floor = (swath.centre(), axis);
        let mut rims: Vec<Flat> = Vec::new();
        let mut arcs: Vec<Bent> = Vec::new();
        // the way out of the upright plane wall across a rim, which the lines carried on from it have too
        let mut ways: BTreeMap<EdgeId, Vec3> = BTreeMap::new();
        for u in body.face(f).into_iter().flat_map(Face::uses) {
            paced.pay::<E>(1, budget, stop)?;
            let e = u.edge();
            if up.contains(&e.id()) {
                continue;
            }
            for g in e.fins().map(|x| x.face) {
                paced.pay::<E>(1, budget, stop)?;
                let Some(g) = body.face(g).filter(|_| g != f) else {
                    continue;
                };
                match (Wall::of(body, g, floor), e.shape()) {
                    (
                        Wall::Flat(out),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        },
                    ) => {
                        let ends = [e.start().point(), e.end().point()];
                        rims.push(Flat { out, ends });
                        if matches!(g.surface(), Surface::Plane(p)
                            if Vec3::from(p.frame().z()).dot(axis).abs() <= SQUARE)
                        {
                            ways.insert(e.id(), out);
                        }
                    }
                    (
                        Wall::Bent(outside, centre, radius),
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            interval: i,
                        },
                    ) if along(c.frame().z().into(), axis) => {
                        let wall = (outside, centre, radius);
                        arcs.push(arc(wall, (c, [i.min(), i.max()]), axis));
                    }
                    _ => {}
                }
            }
        }
        let mut carried: Vec<Flat> = Vec::with_capacity(on.len());
        for (e, ends) in on {
            paced.pay::<E>(1, budget, stop)?;
            let Some(out) = ways.get(e) else {
                return Ok(false);
            };
            carried.push(Flat {
                out: *out,
                ends: *ends,
            });
        }
        rims.extend(&carried);
        // no wall but those, and a wall all along each line carried on
        let at = (swath, axis);
        if !flat_told::<E>(&self.flat, &rims, at, paced, budget, stop)?
            || !flat_told::<E>(&carried, &self.flat, at, paced, budget, stop)?
            || !bent_told::<E>(&self.bent, &arcs, at, paced, budget, stop)?
        {
            return Ok(false);
        }
        for held in &self.held {
            paced.pay::<E>(1, budget, stop)?;
            if !held.is_some_and(|b| swath.misses(&b.corners())) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Pieces of plane walls or rims in the floor's plane, found by how far their line passes from a centre.
#[derive(Default)]
struct Lines {
    at: BTreeMap<i64, Vec<Flat>>,
}

impl Lines {
    /// How wide a cell of distances is (mm), wide against how far two readings of one line are apart.
    const CELL: f64 = 1e-2;

    fn cell(far: f64) -> i64 {
        #[allow(clippy::cast_possible_truncation)] // a saturated cell is one like any other
        let cell = (far / Self::CELL).floor() as i64;
        cell
    }

    fn add(&mut self, piece: Flat, centre: Point3) {
        self.at
            .entry(Self::cell(piece.support(centre).far))
            .or_default()
            .push(piece);
    }

    /// Where the pieces on `line` within `tol`, their material on the same side, run along it from the place
    /// nearest `centre`, towards `up x out`.
    fn beside<E: From<Exhausted> + From<Stopped>>(
        &self,
        line: Line,
        (up, centre, tol): (Vec3, Point3, f64),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, E> {
        let way = up.cross(line.out);
        let cell = Self::cell(line.far);
        let mut on: Vec<[f64; 2]> = Vec::new();
        for o in (cell.saturating_sub(1)..=cell.saturating_add(1))
            .filter_map(|c| self.at.get(&c))
            .flatten()
        {
            paced.pay::<E>(1, budget, stop)?;
            if line.gathers(o, centre, tol) {
                let [a, b] = o.ends.map(|p| (p - centre).dot(way));
                on.push([a.min(b), a.max(b)]);
            }
        }
        Ok(on)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::{made, spline_block};

    use super::*;
    use crate::TraceError;

    const TOL: f64 = 1e-5;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The section of `body` under the floor at the height `z`, and its cost.
    fn read(body: &Brep, z: f64, limit: u64, stop: &Stop) -> (Result<Section, TraceError>, u64) {
        let mut budget = Budget::new(limit);
        let floor = (Point3::new(0.0, 0.0, z), Vec3::Z);
        let got = Section::under(body, floor, TOL, &mut Paced::default(), &mut budget, stop);
        (got, budget.used())
    }

    /// The level lies at no end of an edge, the ends within the resolution under the floor included: a wall
    /// split there, or at the heights next to it, is cut as the whole one is.
    #[test]
    fn the_level_is_at_no_end_of_an_edge() {
        let d: f64 = 1.0 / 131_072.0; // under the resolution, and twice it is over it
        let half: f64 = 0.5 * (d + 2.0 * d);
        for split in [
            d,
            d.next_up(),
            d.next_down(),
            0.5 * d,
            half,
            half.next_up(),
            half.next_down(),
        ] {
            let mut level = Level::new(TOL);
            for h in [1.0, 0.0, -10.0, -2.0 * d, -split] {
                level.add(h);
            }
            let at = level.at().unwrap();
            let pieces = [[-10.0, -split], [-split, 1.0]];
            let cut = pieces.iter().filter(|[lo, hi]| *lo < at && at < *hi);
            assert_eq!(cut.count(), 1, "{split} at {at}");
        }
        let mut near = Level::new(TOL);
        for h in [-TOL, (-TOL).next_down()] {
            near.add(h);
        }
        assert!(near.at().is_none());
        assert!(Level::new(TOL).at().is_none());
    }

    /// Four walls that end within the resolution under the floor are all in its section, whichever height there
    /// they end at, with a body elsewhere whose top is the highest edge further down.
    #[test]
    fn walls_that_end_at_half_the_next_depth_are_read() {
        let d: f64 = 1.0 / 131_072.0;
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let block = |x: f64, top: f64| {
            let on = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            made::block(&on, [4.0, 4.0, top].map(mm), &doc)
                .unwrap()
                .body
        };
        for under in [d, d.next_up(), d.next_down(), 0.5 * d, 1.25 * d] {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let (near, far) = (block(0.0, 10.0 - under), block(50.0, 10.0 - 2.0 * d));
            let both = boolean(&near, &far, BooleanOp::Union, &mut cx)
                .unwrap()
                .body;
            let got = read(&both, 10.0, u64::MAX, &Stop::new()).0.unwrap();
            assert!(!got.unread && got.held.is_empty() && got.bent.is_empty());
            assert_eq!(got.flat.len(), 4, "{under}");
            let near = |f: &Flat| f.ends.iter().all(|p| p.x < 5.0);
            assert!(got.flat.iter().all(near), "{under}");
        }
    }

    /// A block whose front wall stands on a spline of `n` points.
    fn wavy(n: usize) -> Brep {
        let doc = Document::default();
        let net: Vec<[f64; 2]> = (0..n)
            .map(|k| [k as f64, if k % 2 == 0 { 0.0 } else { 0.25 }])
            .collect();
        let inner = (1..n - 1).map(|k| k as f64);
        let mut knots = vec![0.0; 2];
        knots.extend(inner);
        knots.extend([(n - 1) as f64; 2]);
        let block = spline_block((1, &knots), &net, 20.0, [0.0, 10.0], &doc).unwrap();
        block.draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// A long spline and its net are paid for before they are read, and not read past [`MOST_READS`]: the
    /// wall may then lie anywhere.
    #[test]
    fn a_long_spline_is_paid_for_before_it_is_read() {
        let (short, long) = (wavy(500), wavy(1000));
        let used = [&short, &long].map(|b| {
            let (got, used) = read(b, 5.0, u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert_eq!((got.flat.len(), got.held.len()), (3, 1));
            assert!(got.held.iter().all(Option::is_some) && !got.unread);
            used
        });
        // two rims of the wall, each point at its degree and one more, and the net
        assert!(used[1] >= 3 * 2 * 1000, "{used:?}");
        assert!(used[1] <= 2 * used[0] + 64, "{used:?}");
        // bodies not read before, so that nothing of them is known
        for limit in (0..used[1]).step_by(977).chain([used[1] - 1]) {
            let (got, _) = read(&wavy(1000), 5.0, limit, &Stop::new());
            assert!(matches!(got, Err(TraceError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, _) = read(&wavy(1000), 5.0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");

        let (got, used) = read(&wavy(MOST_READS / 2 + 2), 5.0, u64::MAX, &Stop::new());
        // the caps are as unknown as the wall: their rims are the same splines
        assert_eq!(got.unwrap().held, [None; 3]);
        assert!(used < 1000, "{used}");
    }

    /// A cylinder in many arcs is one wall all the way round, each use of it paid for once.
    #[test]
    fn a_wall_of_many_arcs_is_read_once() {
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let doc = Document::default();
        let on = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let round = |times: u32| {
            let made = made::cylinder(&on, mm(5.0), mm(10.0), &doc);
            let mut body = made.unwrap().body;
            for _ in 0..times {
                let rims: Vec<_> = body
                    .edges()
                    .filter_map(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            interval,
                        } => Some((e.id(), interval.mid())),
                        _ => None,
                    })
                    .collect();
                for (e, t) in rims {
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    body = scx_local::split_edge(&body, e, t, &mut cx)
                        .unwrap()
                        .done
                        .body;
                }
            }
            body
        };
        let (few, many) = (round(4), round(5));
        let used = [&few, &many].map(|b| {
            let (got, used) = read(b, 5.0, u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert!(got.flat.is_empty() && got.held.is_empty() && !got.unread);
            let [b] = got.bent[..] else {
                panic!("{got:?}");
            };
            assert!(b.outside && b.turn == TAU && (b.radius - 5.0).abs() < 1e-12);
            used
        });
        assert!(used[1] <= 2 * used[0], "{used:?}");
        for limit in 0..used[1] {
            let (got, _) = read(&many, 5.0, limit, &Stop::new());
            assert!(matches!(got, Err(TraceError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, used) = read(&many, 5.0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");
        assert!(used <= 80, "{used}");
    }

    /// The search for what is left over of a long line of pieces pays for each, finds a gap at the very end, and
    /// is stopped within a block.
    #[test]
    fn a_late_gap_is_found_and_paid_for() {
        let by: Vec<[f64; 2]> = (0..1000)
            .map(|k| {
                [
                    f64::from(k),
                    f64::from(k) + if k == 998 { 0.5 } else { 1.0 },
                ]
            })
            .collect();
        let look = |to: f64, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let (of, by) = (vec![[0.0, to]], by.clone());
            let mut paced = Paced::default();
            let got = uncovered::<TraceError>(of, by, TOL, &mut paced, &mut budget, stop);
            (got, budget.used())
        };
        let go = Stop::new();
        let (got, used) = look(1000.0, u64::MAX, &go);
        assert_eq!(got.unwrap(), [[998.5, 999.0]]);
        assert!((1000..1010).contains(&used), "{used}");
        assert!(look(998.5, u64::MAX, &go).0.unwrap().is_empty());
        for limit in 0..used {
            let short = look(1000.0, limit, &go).0;
            assert!(matches!(short, Err(TraceError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, used) = look(1000.0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");
        assert_eq!(used, Paced::BLOCK as u64);
    }

    /// A ring about the origin from 5 to 20 on the plane `z = 10`.
    fn ring() -> Swath {
        let at = |x: f64| Point3::new(x, 0.0, 10.0);
        Swath::new(at(0.0), Vec3::Z, (at(5.0), at(20.0)), None, 5e-6).unwrap()
    }

    fn told(walls: &[Bent], rims: &[Bent]) -> bool {
        let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
        let at = (&ring(), Vec3::Z);
        bent_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
    }

    /// Round `(12, 0)` at the radius 1, inside the ring: from the angle `a` to `b`.
    fn round(a: f64, b: f64) -> Bent {
        Bent {
            outside: true,
            centre: Point3::new(12.0, 0.0, 10.0),
            radius: 1.0,
            from: Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
            turn: b - a,
        }
    }

    /// One gap in the rims over a round wall is one gap however the wall is divided there, across the start of
    /// the circle too.
    #[test]
    fn a_gap_over_a_divided_round_wall_is_judged_once() {
        let h = 7.5e-6;
        for at in [1.0, 0.0, 3.0, TAU] {
            let p = |a: f64, b: f64| round(at + a, at + b);
            let rims = [p(-1.0, -h), p(h, 1.0)];
            let covers = [p(-1.0, 1e-3), p(-1e-3, 1.0)];
            for walls in [
                vec![p(-1.0, 1.0)],
                vec![p(-1.0, 0.0), p(0.0, 1.0)],
                vec![p(0.0, 1.0), p(-1.0, -0.5 * h), p(-0.5 * h, 0.0)],
            ] {
                assert!(!told(&walls, &rims), "{at} {walls:?}");
                assert!(told(&walls, &covers), "{at} {walls:?}");
                assert!(!told(&walls, &[]), "{at}");
            }
        }
        // short pieces alone are no less a wall
        let bits: Vec<Bent> = (0..8)
            .map(|k| round(f64::from(k) * 4e-6, f64::from(k + 1) * 4e-6))
            .collect();
        assert!(!told(&bits, &[]));
        // a rim just within the limit of the one wall, just past it for the other
        let h = 1.0 / f64::from(1 << 28);
        let (first, mut second) = (round(-1.0, 0.0), round(0.0, 1.0));
        second.centre.x += h;
        second.radius -= h;
        for (d, holds) in [
            (0.0, true),
            (9.99e-6, true),
            (9.999e-6, false),
            (1.001e-5, false),
        ] {
            let mut rim = round(-1.0, 1.0);
            rim.radius += d;
            assert_eq!(told(&[first, second], &[rim]), holds, "{d}");
            assert_eq!(told(&[second, first], &[rim]), holds, "{d}");
        }
        let h = 7.5e-6;
        // a whole turn, its start in the gap
        let whole = [round(0.5, 0.5 + TAU)];
        assert!(!told(&whole, &[round(0.5 + h, 0.5 + TAU - h)]));
        assert!(told(&whole, &[round(2.0, 2.0 + TAU)]));
        assert!(!told(&whole, &[]));
    }

    /// The same along a straight wall, and where a gap runs out over the ring's edge.
    #[test]
    fn a_gap_over_a_divided_straight_wall_is_judged_once() {
        let line = |a: f64, b: f64| Flat {
            out: Vec3::Y,
            ends: [a, b].map(|x| Point3::new(x, 0.0, 10.0)),
        };
        let told = |walls: &[Flat], rims: &[Flat]| {
            let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
            let at = (&ring(), Vec3::Z);
            flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
        };
        let h = 4e-6;
        // the ring's outer edge, which the swath is grown past by its resolution
        let edge = 20.0 + 5e-6;
        for (at, rims) in [
            (12.0, vec![line(8.0, 12.0 - h), line(12.0 + h, 25.0)]),
            (edge - h, vec![line(8.0, edge - 2.0 * h)]),
        ] {
            for walls in [
                vec![line(8.0, 25.0)],
                vec![line(8.0, at), line(at, 25.0)],
                vec![line(at, 25.0), line(at, 8.0)],
            ] {
                assert!(!told(&walls, &rims), "{walls:?}");
                assert!(told(&walls, &[line(7.0, 26.0)]), "{walls:?}");
            }
        }
        assert!(told(&[line(8.0, 25.0)], &[line(8.0, 20.0 + h)]));
        assert!(told(&[line(21.0, 25.0)], &[]));

        // a short wall on the line of a long one, which leaves the short one's line far out: the long one is
        // judged for itself, whichever comes first
        let slant = |a: f64, b: f64| {
            let k = 1.0 / f64::from(1 << 30);
            Flat {
                out: Vec3::new(-k, 1.0, 0.0),
                ends: [a, b].map(|x| Point3::new(x, (x - 10.0) * k, 10.0)),
            }
        };
        let (short, far) = (line(8.0, 10.0), 16394.0);
        let (long, parts) = (slant(10.0, far), [slant(10.0, 15.0), slant(15.0, far)]);
        assert_eq!(long.ends[1].y, 1.0 / f64::from(1 << 16));
        assert!(told(&[short, long], &[short, long]) && told(&[long, short], &[long, short]));
        for walls in [
            vec![short, long],
            vec![long, short],
            vec![short, parts[0], parts[1]],
            vec![parts[1], short, parts[0]],
            vec![parts[0], parts[1], short],
        ] {
            assert!(!told(&walls, &[short]), "{walls:?}");
            assert!(!told(&walls, &[short, parts[0]]), "{walls:?}");
            assert!(told(&walls, &[short, parts[0], parts[1]]), "{walls:?}");
        }

        // a rim that runs along the short wall just within the limit is just past it for the other's far end
        for (d, holds) in [
            (0.0, true),
            (9.99e-6, true),
            (9.999e-6, false),
            (1.001e-5, false),
        ] {
            let rim = Flat {
                out: Vec3::Y,
                ends: [8.0, 15.0].map(|x| Point3::new(x, -d, 10.0)),
            };
            assert_eq!(told(&[short, parts[0]], &[rim]), holds, "{d}");
            assert_eq!(told(&[parts[0], short], &[rim]), holds, "{d}");
        }
    }

    /// The answer is one of the set of walls, in whatever order they come: near every limit at once, on circles
    /// and on lines that differ by less than it.
    #[test]
    fn the_order_of_the_walls_changes_nothing() {
        const ORDERS: [[usize; 3]; 6] = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        // a joint in the walls near the resolution, which a circle's own radius bridges or not
        let mut first = round(-1.0, 0.0);
        first.radius += 2e-6;
        for (g, holds) in [
            (4.99998e-6, false),
            (4.999995e-6, false),
            (5.00002e-6, true),
        ] {
            let second = round(g, 1.0);
            let rims = [round(-1.0, -2e-9), round(g + 2e-9, 1.0)];
            assert_eq!(told(&[first, second], &rims), holds, "{g}");
            assert_eq!(told(&[second, first], &rims), holds, "{g}");
        }
        let flat = |walls: &[Flat], rims: &[Flat]| {
            let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
            let at = (&ring(), Vec3::Z);
            flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
        };
        let line = |a: f64, b: f64, y: f64, k: f64| Flat {
            out: Vec3::new(-k, 1.0, 0.0),
            ends: [a, b].map(|x| Point3::new(x, y + (x - 12.0) * k, 10.0)),
        };
        let mut answers = [0_u32; 2];
        for g in [4.99998e-6, 4.999995e-6, 5e-6, 5.00002e-6] {
            for off in [0.0, 2e-9, 2e-6, 9.999e-6, 1.0001e-5] {
                for rim in [0.0, 2e-9, 2.6e-6, 9.999e-6] {
                    let mut walls = [round(-1.0, 0.0), round(g, 0.5), round(0.5, 1.0)];
                    walls[0].radius += off;
                    walls[2].centre.x -= 0.5 * off;
                    let mut rims = [round(-1.0, -rim), round(g + rim, 1.0)];
                    rims[1].radius -= rim;
                    let got = ORDERS.map(|o| told(&o.map(|k| walls[k]), &rims));
                    assert!(got.iter().all(|x| *x == got[0]), "{g} {off} {rim} {got:?}");
                    answers[usize::from(got[0])] += 1;

                    let k = off * 1e-4;
                    let walls = [
                        line(8.0, 12.0, off, 0.0),
                        line(12.0 + g, 15.0, 0.0, k),
                        line(15.0, 25.0, -0.5 * off, -k),
                    ];
                    let rims = [
                        line(8.0, 12.0 - rim, 0.0, 0.0),
                        line(12.0 + g + rim, 25.0, -rim, 0.0),
                    ];
                    let got = ORDERS.map(|o| flat(&o.map(|k| walls[k]), &rims));
                    assert!(got.iter().all(|x| *x == got[0]), "{g} {off} {rim} {got:?}");
                    answers[usize::from(got[0])] += 1;
                }
            }
        }
        assert!(answers.iter().all(|n| *n > 10), "{answers:?}");
    }

    /// A wall divided into many pieces is read once, and walls on as many lines once for each; both paid for as
    /// they are walked.
    #[test]
    fn a_wall_of_many_pieces_is_read_once_and_each_line_for_itself() {
        let line = |a: f64, b: f64, y: f64| Flat {
            out: Vec3::Y,
            ends: [a, b].map(|x| Point3::new(x, y, 10.0)),
        };
        let look = |n: u32, step: f64, limit: u64| {
            let at = |k: u32| 6.0 + 12.0 * f64::from(k) / f64::from(n);
            let walls: Vec<Flat> = (0..n)
                .map(|k| line(at(k), at(k + 1), step * f64::from(k)))
                .collect();
            let (mut paced, mut budget) = (Paced::default(), Budget::new(limit));
            let (at, stop) = ((&ring(), Vec3::Z), Stop::new());
            let rims = [line(5.0, 19.0, 0.0)];
            let got = flat_told::<TraceError>(&walls, &rims, at, &mut paced, &mut budget, &stop);
            (got, budget.used())
        };
        for (step, most) in [(0.0, 2), (1e-9, 4)] {
            let [few, many] = [100, 200].map(|n| {
                let (got, used) = look(n, step, u64::MAX);
                assert!(got.unwrap(), "{step}");
                used
            });
            assert!(
                many <= most * few + 64 && many >= 2 * few - 64,
                "{step} {few} {many}"
            );
            for limit in [0, 1, few / 2, few - 1] {
                let short = look(100, step, limit).0;
                assert!(
                    matches!(short, Err(TraceError::Exhausted(_))),
                    "{step} {limit}"
                );
            }
        }
        let (once, each) = (look(200, 0.0, u64::MAX).1, look(200, 1e-9, u64::MAX).1);
        assert!(once < 3000 && each > 40_000, "{once} {each}");
    }

    /// A pcurve through the chart of a curve in space has no price, nor has a surface whose fitted net is
    /// small beside its definition: a sphere with such a pcurve counts whole, and none of it is read.
    #[test]
    fn what_has_no_price_is_not_read() {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let frame = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let ball = made::sphere(&frame(0.0, 10.0), mm(5.0), &doc).unwrap().body;
        let bar = made::cylinder(&frame(2.0, 0.0), mm(1.5), mm(30.0), &doc);
        let body = boolean(&ball, &bar.unwrap().body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let round = |f: &Face<'_, Finished>| matches!(f.surface(), Surface::Sphere(_));
        let f = body.faces().find(round).unwrap();
        let charted = f.uses().any(|u| {
            matches!(u.geom(), UseGeom::Pcurve { curve: c @ Curve2::OnChart(_), .. }
                if pcurve_price(c).is_none())
        });
        assert!(
            charted,
            "{:?}",
            f.uses().map(scx_brep::Use::geom).collect::<Vec<_>>()
        );
        let floor = (Point3::new(0.0, 0.0, 9.0), Vec3::Z);
        let look = |limit: u64, stop: &Stop| {
            let (mut paced, mut budget) = (Paced::default(), Budget::new(limit));
            let got = face_reach::<TraceError>(f, floor, &mut paced, &mut budget, stop);
            (got, budget.used())
        };
        let ((span, held), used) = {
            let (got, used) = look(u64::MAX, &stop);
            (got.unwrap(), used)
        };
        assert!((span[0] + 4.0).abs() < 1e-9 && (span[1] - 6.0).abs() < 1e-9);
        assert!((held.unwrap().min().x + 5.0).abs() < 1e-9);
        assert!(used <= f.uses().count() as u64, "{used}");
        assert!(matches!(look(0, &stop).0, Err(TraceError::Exhausted(_))));

        let range = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let from = Point3::new(47.0, 0.0, -2.5);
        let flank = scx_curve::Line::through(from, Point3::new(50.0, 0.0, -0.4)).unwrap();
        let turn = scx_num::extent1d::Extent1d::new(0.0, 9.0).unwrap();
        let axis = Point3::new(0.0, 0.0, 0.0);
        let screw = scx_surface::Screw::new(axis, Vec3::Z, 6.0, turn, None, doc.resolution());
        let sweep = scx_surface::Sweep::new(&Curve::Line(flank), range, screw.unwrap()).unwrap();
        let swept: Surface = scx_surface::Procedural::new(sweep).unwrap().into();
        assert!(swept.net().is_some() && surface_price(&swept).is_none());
    }

    /// A round wall is told by the arcs of the floor's rim over it alone: another piece of the same circle, or
    /// one with its material on the other side, is not.
    #[test]
    fn a_round_wall_is_told_only_where_a_rim_runs() {
        let rims = [round(3.0, 4.0), round(4.0, 5.5)];
        let other = Bent {
            outside: false,
            ..round(3.2, 5.2)
        };
        assert!(told(&[round(3.2, 5.2)], &rims));
        assert!(!told(&[other], &rims));
        assert!(!told(&[round(5.2, 5.7)], &rims));
        assert!(!told(&[round(0.0, 1.0)], &rims));
        // from within the rims, round the rest of the turn and back into them
        assert!(!told(&[round(5.4, 3.2 + TAU)], &rims));
        assert!(!told(&[round(0.0, TAU)], &rims));
        assert!(told(&[round(0.0, TAU)], &[round(2.0, 2.0 + TAU)]));
    }
}
