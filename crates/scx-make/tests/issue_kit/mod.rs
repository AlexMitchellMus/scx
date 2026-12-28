// Written for solidcorex. Apache-2.0.
//! The parts the reported shapes of the `issue_*` tests are put together from, in either proof
//! mode, and what is asked of each: it builds, the full check finds nothing, and its volume and
//! faces are the ones worked out by hand. The tests of `scx-offset`, `scx-paths` and `scx-taper`
//! take this file by its path.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

pub const X: [f64; 3] = [1.0, 0.0, 0.0];
pub const Y: [f64; 3] = [0.0, 1.0, 0.0];
pub const Z: [f64; 3] = [0.0, 0.0, 1.0];
/// Both proof modes.
pub const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The frame at `o` with normal `z` and x axis `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// The world's axes.
pub fn world() -> Frame {
    frame([0.0; 3], Z, X)
}

/// The closed polygon through `c`.
pub fn polygon(c: &[[f64; 2]]) -> Vec<Segment> {
    c.iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(p(a[0], a[1]), p(b[0], b[1])))
        .collect()
}

/// The circle of radius `r` about the origin.
pub fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)]
}

/// Bodies made and joined in one proof mode.
#[derive(Clone, Copy, Debug)]
pub struct Kit(pub Proofs);

impl Kit {
    pub fn cx<T>(self, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(self.0);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    pub fn region(self, outer: Vec<Segment>) -> Region {
        self.cx(|cx| Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap())
    }

    /// The box from `lo`, `size` along the axes.
    pub fn block(self, lo: [f64; 3], size: [f64; 3]) -> Brep {
        self.cx(|cx| {
            scx_make::block(&frame(lo, Z, X), size.map(mm), cx)
                .unwrap()
                .body
        })
    }

    /// The cylinder of radius `r`, `h` along the z of `f`.
    pub fn rod(self, f: &Frame, r: f64, h: f64) -> Brep {
        self.cx(|cx| scx_make::cylinder(f, mm(r), mm(h), cx).unwrap().body)
    }

    /// `outer` in the plane of `f`, extruded `h` along its z.
    pub fn prism(self, f: &Frame, outer: Vec<Segment>, h: f64) -> Brep {
        let region = self.region(outer);
        self.cx(|cx| {
            scx_make::extrude(&region, f, Span::new(mm(0.0), mm(h)), cx)
                .unwrap()
                .body
        })
    }

    /// `outer`, drawn in the plane of `f`, turned all the way round the y of `f`.
    pub fn turned(self, f: &Frame, outer: Vec<Segment>) -> Brep {
        let region = self.region(outer);
        self.cx(|cx| scx_make::revolve(&region, f, Turn::Full, cx).unwrap().body)
    }

    pub fn join(self, a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
        self.cx(|cx| boolean(a, b, op, cx).map(|d| d.body).map_err(|e| short(&e)))
    }

    pub fn union(self, a: &Brep, b: &Brep) -> Brep {
        self.join(a, b, BooleanOp::Union).unwrap()
    }

    pub fn cut(self, a: &Brep, b: &Brep) -> Brep {
        self.join(a, b, BooleanOp::Subtract).unwrap()
    }

    /// What is wrong with `b` as a body of class `class` the full check finds nothing in.
    pub fn unsound(self, b: &Brep, class: Class) -> Option<String> {
        let r = self.cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
        (!r.is_clean() || r.class != class).then(|| format!("{r:?}").chars().take(400).collect())
    }
}

/// The start of what an error says.
pub fn short(e: &impl core::fmt::Debug) -> String {
    format!("refused: {e:?}").chars().take(400).collect()
}

/// Whether `got` misses `want` by more than `by`, or is no number.
pub fn misses(got: f64, want: f64, by: f64) -> bool {
    let off = (got - want).abs();
    !off.is_finite() || off > by
}

/// The area of the face through `q`.
pub fn area_at(b: &Brep, q: [f64; 3]) -> f64 {
    scx_mass::face_area(
        b.face(face_at(b, q)).unwrap(),
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

pub fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The member of `faces` and `edges` through `q`.
fn at(b: &Brep, faces: &[FaceId], edges: &[EdgeId], q: [f64; 3]) -> Entity {
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let near = scx_bodyq::closest_to_point(b, faces, edges, Point3::from(q), budget, &stop)
        .unwrap()
        .unwrap();
    assert!(
        near.distance.mm() < 1e-3,
        "nothing at {q:?}, the nearest is {near:?}"
    );
    near.member
}

/// The face through `q`.
pub fn face_at(b: &Brep, q: [f64; 3]) -> FaceId {
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    match at(b, &all, &[], q) {
        Entity::Face(f) => f,
        e => panic!("no face at {q:?}: {e:?}"),
    }
}

/// The edge through `q`, a seam (one face on both sides) left out; a sheet's rim has one side.
pub fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let all: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let mut on = e.fins().map(|f| f.face);
            e.fins().count() < 2 || on.next().is_none_or(|f| on.any(|g| g != f))
        })
        .map(scx_brep::Edge::id)
        .collect();
    match at(b, &[], &all, q) {
        Entity::Edge(e) => e,
        e => panic!("no edge at {q:?}: {e:?}"),
    }
}

/// Every case of a test that went wrong, said together.
#[derive(Default)]
pub struct Wrong(Vec<String>);

impl Wrong {
    pub fn say(&mut self, what: &str, k: Kit, why: impl core::fmt::Display) {
        self.0.push(format!("{what}, {:?}: {why}", k.0));
    }

    /// `r` is one clean solid of volume `want` to `by`, of `faces` faces where that is told.
    pub fn solid(
        &mut self,
        (what, k): (&str, Kit),
        r: Result<Brep, String>,
        (want, by): (f64, f64),
        faces: Option<usize>,
    ) -> Option<Brep> {
        let b = match r {
            Ok(b) => b,
            Err(e) => {
                self.say(what, k, e);
                return None;
            }
        };
        let got = volume(&b);
        if misses(got, want, by) {
            self.say(what, k, format!("volume {got}, not {want}"));
        }
        if let Some(n) = faces.filter(|&n| n != b.faces().count()) {
            self.say(what, k, format!("{} faces, not {n}", b.faces().count()));
        }
        let solids = b.regions().filter(|r| r.is_solid()).count();
        if solids != 1 {
            self.say(what, k, format!("{solids} solids"));
        }
        if let Some(e) = k.unsound(&b, Class::Solid) {
            self.say(what, k, e);
        }
        Some(b)
    }

    pub fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}
