// Written for solidcorex. Apache-2.0.
//! What the drawing tests and the perf example share (research 74 §55): the named part list,
//! a summary of a drawing's spans, and a few closed-form helpers.
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_hlr::{Drawing, DrawnLine, HlrError, Scene, Source, View, Visibility, prepare};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Hole};
use scx_testkit::recipe::{self, Op, Outcome};

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

pub fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn at(o: Point3) -> Frame {
    Frame::new(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap()
}

/// A view along `d`, with an up direction that is not along it.
pub fn view(d: Vec3) -> View {
    let up = if d.cross(v(0.0, 0.0, 1.0)).length() > 0.1 * d.length() {
        v(0.0, 0.0, 1.0)
    } else {
        v(1.0, 0.0, 0.0)
    };
    View::new(d, up).unwrap()
}

pub fn unit(d: Vec3) -> Vec3 {
    d / d.length()
}

/// The views the named parts are drawn in: three oblique, two near an axis, one along an axis.
pub fn views() -> Vec<Vec3> {
    vec![
        v(-1.0, -1.0, -1.0),
        v(1.0, -2.0, 0.5),
        v(-0.3, 0.7, -2.0),
        v(0.05, -0.02, 1.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
    ]
}

pub fn settings_with(budget: u64) -> Settings {
    Settings::new().with_budget(budget)
}

pub fn draw_with(
    bodies: &[(&Brep, Frame)],
    view: &View,
    settings: &Settings,
) -> Result<Drawing, HlrError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let scene: Scene<'_> = prepare(bodies, &mut cx)?;
    scene.hidden_lines(view, &mut cx)
}

pub fn draw(bodies: &[(&Brep, Frame)], view: &View) -> Drawing {
    draw_with(bodies, view, &Settings::new()).unwrap()
}

/// The world point of a drawn line at `t`.
pub fn point(bodies: &[(&Brep, Frame)], line: &DrawnLine, t: f64) -> Point3 {
    let (body, frame) = &bodies[line.body];
    let q = match &line.source {
        Source::Edge(e) => {
            let scx_brep::EdgeShape::Curve { curve, .. } = body.edge(*e).unwrap().shape() else {
                panic!("a drawn edge has a curve")
            };
            curve.point(t)
        }
        Source::Silhouette { curve, .. } => curve.point(t),
    };
    let o = frame.origin();
    o + *frame.x() * q.x + *frame.y() * q.y + *frame.z() * q.z
}

/// The length in mm of a unit of the line's parameter: a straight edge's direction, a
/// circle's radius.
fn per_unit(bodies: &[(&Brep, Frame)], line: &DrawnLine) -> f64 {
    let curve = match &line.source {
        Source::Edge(e) => match bodies[line.body].0.edge(*e).unwrap().shape() {
            scx_brep::EdgeShape::Curve { curve, .. } => curve.clone(),
            scx_brep::EdgeShape::Collapsed => panic!("a collapsed edge is not drawn"),
        },
        Source::Silhouette {
            curve: scx_hlr::SilhouetteCurve::Line(l),
            ..
        } => scx_curve::Curve::Line(*l),
        Source::Silhouette {
            curve: scx_hlr::SilhouetteCurve::Circle(c),
            ..
        } => scx_curve::Curve::Circle(*c),
        Source::Silhouette { .. } => panic!("a contour has no single scale"),
    };
    match curve {
        scx_curve::Curve::Line(l) => l.direction().length(),
        scx_curve::Curve::Circle(c) => c.radius().mm(),
        _ => panic!("a curve this test does not measure"),
    }
}

/// The hidden length of a line in mm.
pub fn hidden_length(bodies: &[(&Brep, Frame)], line: &DrawnLine) -> f64 {
    length_where(bodies, line, |s| matches!(s, Visibility::Hidden { .. }))
}

/// The seen length of a line in mm.
pub fn visible_length(bodies: &[(&Brep, Frame)], line: &DrawnLine) -> f64 {
    length_where(bodies, line, |s| s == Visibility::Visible)
}

fn length_where(
    bodies: &[(&Brep, Frame)],
    line: &DrawnLine,
    f: impl Fn(Visibility) -> bool,
) -> f64 {
    let k = per_unit(bodies, line);
    k * line
        .spans
        .iter()
        .filter(|s| f(s.visibility))
        .map(|s| s.t.length())
        .sum::<f64>()
}

/// A line's spans with neighbours of one kind (hidden by whichever face, or not) joined, as
/// `(from, to, hidden)`: what the drawing says, whichever face it names as the occluder.
pub fn merged(line: &DrawnLine) -> Vec<(f64, f64, bool)> {
    let mut out: Vec<(f64, f64, bool)> = Vec::new();
    for s in &line.spans {
        let hidden = matches!(s.visibility, Visibility::Hidden { .. });
        match out.last_mut() {
            Some(last) if last.2 == hidden => last.1 = s.t.max(),
            _ => out.push((s.t.min(), s.t.max(), hidden)),
        }
    }
    out
}

pub fn span_mid(e: Extent1d) -> f64 {
    e.mid()
}

/// What a drawing's spans are, counted.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Report {
    pub lines: usize,
    pub spans: usize,
    pub visible: usize,
    pub hidden: usize,
    /// Spans the budget ran out before: what "drawings are done" says there are none of.
    pub uncertain: usize,
    /// Spans waiting on step 5, by cause.
    pub pending: BTreeMap<String, usize>,
    /// Faces whose silhouettes are not found.
    pub unsupported: usize,
    pub exhausted: bool,
}

impl Report {
    pub fn of(d: &Drawing) -> Self {
        let mut r = Self {
            lines: d.lines.len(),
            unsupported: d.unsupported.len(),
            exhausted: d.exhausted.is_some(),
            ..Self::default()
        };
        for s in d.lines.iter().flat_map(|l| &l.spans) {
            r.spans += 1;
            match s.visibility {
                Visibility::Visible => r.visible += 1,
                Visibility::Hidden { .. } => r.hidden += 1,
                Visibility::Uncertain => r.uncertain += 1,
                Visibility::Pending(c) => {
                    let name = format!("{c:?}");
                    let name = name.split(['(', ' ', '{']).next().unwrap_or("").to_string();
                    *r.pending.entry(name).or_default() += 1;
                }
                _ => panic!("a visibility this test does not know"),
            }
        }
        r
    }

    pub fn add(&mut self, o: &Self) {
        self.lines += o.lines;
        self.spans += o.spans;
        self.visible += o.visible;
        self.hidden += o.hidden;
        self.uncertain += o.uncertain;
        self.unsupported += o.unsupported;
        self.exhausted |= o.exhausted;
        for (k, n) in &o.pending {
            *self.pending.entry(k.clone()).or_default() += n;
        }
    }

    pub fn pending_total(&self) -> usize {
        self.pending.values().sum()
    }
}

/// A part of the named list: its bodies, each in the world.
pub struct Named {
    pub name: String,
    pub bodies: Vec<(Brep, Frame)>,
}

impl Named {
    pub fn scene(&self) -> Vec<(&Brep, Frame)> {
        self.bodies.iter().map(|(b, f)| (b, *f)).collect()
    }
}

fn one(name: &str, body: Brep) -> Named {
    Named {
        name: name.to_string(),
        bodies: vec![(body, Frame::WORLD)],
    }
}

/// The names of [`primitives`].
pub const PRIMITIVES: [&str; 9] = [
    "block",
    "cylinder",
    "cone",
    "cone to an apex",
    "sphere",
    "torus",
    "plate with 6 holes",
    "ball cut by a plane",
    "wire edge",
];

/// The testkit primitives, and the bodies 74 §55 adds to them: a plate with round holes, a
/// ball cut by a plane (its face has an inner loop) and a wire edge.
pub fn primitives() -> Vec<Named> {
    let doc = Document::default();
    let w = &Frame::WORLD;
    let holes: Vec<Hole> = (0..6)
        .map(|k| Hole {
            centre: [8.0 + 12.0 * f64::from(k % 3), 8.0 + 12.0 * f64::from(k / 3)],
            radius: 2.0,
        })
        .collect();
    let wire =
        scx_curve::Curve::Line(scx_curve::Line::new(p(-3.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap());
    vec![
        one(
            "block",
            made::block(w, [mm(4.0), mm(3.0), mm(2.0)], &doc)
                .unwrap()
                .body,
        ),
        one(
            "cylinder",
            made::cylinder(w, mm(2.0), mm(5.0), &doc).unwrap().body,
        ),
        one(
            "cone",
            made::cone(w, [mm(2.0), mm(0.5)], mm(4.0), &doc)
                .unwrap()
                .body,
        ),
        one(
            "cone to an apex",
            made::cone(w, [mm(2.0), mm(0.0)], mm(4.0), &doc)
                .unwrap()
                .body,
        ),
        one("sphere", made::sphere(w, mm(2.5), &doc).unwrap().body),
        one(
            "torus",
            made::torus(w, mm(4.0), mm(1.0), &doc).unwrap().body,
        ),
        one(
            "plate with 6 holes",
            made::plate(w, [36.0, 24.0], mm(3.0), &holes, &doc)
                .unwrap()
                .body,
        ),
        one(
            "ball cut by a plane",
            made::cut_sphere(w, mm(2.5), mm(1.0), &doc).unwrap().body,
        ),
        one(
            "wire edge",
            made::wire(&wire, Extent1d::new(0.0, 6.0).unwrap(), &doc).unwrap(),
        ),
    ]
}

fn op(o: Op) -> BooleanOp {
    match o {
        Op::Union => BooleanOp::Union,
        Op::Intersection => BooleanOp::Intersect,
        Op::Difference => BooleanOp::Subtract,
    }
}

/// The result of every testkit Boolean recipe that is built, each as one body.
pub fn booleans() -> Vec<Named> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut out = Vec::new();
    for r in recipe::all(doc.resolution().zone().mm()) {
        if !matches!(r.outcome, Outcome::Built(_)) || r.steps.is_empty() {
            continue;
        }
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut body = made::part(&r.base, &doc).unwrap();
        for s in &r.steps {
            let tool = made::part(&s.tool, &doc).unwrap();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            body = boolean(&body, &tool, op(s.op), &mut cx)
                .unwrap_or_else(|e| panic!("{}: {e:?}", r.name))
                .body;
        }
        if body.faces().len() == 0 && body.edges().len() == 0 {
            continue;
        }
        out.push(one(r.name, body));
    }
    out
}

/// The faces of a body, for the perf table.
pub fn face_count(b: &Brep) -> usize {
    b.faces().count()
}
