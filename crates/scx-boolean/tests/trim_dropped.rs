// Written for solidcorex. Apache-2.0.
//! [`trim_by_dropped_curves`] (`BO16b`) judged against closed forms: the kept regions' areas,
//! a pick on a cut refused, and what bounds nothing or lands nowhere refused. Ported as truths
//! from the pin's `tests/trim.rs` (`trim_by_dropped_curves`): the square cut out of a sheet,
//! a line across it, crossing lines and a chain that ends on another's line in either order,
//! a triangle with a line past its edge and the chains that bound nothing beside it, a floor
//! and wall where the wall stays whole, and a cut that splits a shared edge. The pin's slot
//! on a cylinder needs the drop of an arc onto a cylinder, which waits for the fitter; its
//! refusals are tested here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{
    BooleanError, BooleanRefusal, BooleanUnsupported, Cut, CutUnsupported, DroppedRefusal,
    DroppedUnsupported, NoItems, Source, TrimRefusal, trim_by_dropped_curves,
};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::block;

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The segment from `a` to `b`.
fn line(a: [f64; 3], b: [f64; 3]) -> Cut {
    Cut::over(
        Curve::Line(Line::new(pt(a), pt(b) - pt(a)).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The closed polygon through `pts`.
fn polygon(pts: &[[f64; 3]]) -> Vec<Cut> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The square from `lo` to `hi` along x and y at height `z`.
fn square(lo: f64, hi: f64, z: f64) -> Vec<Cut> {
    polygon(&[[lo, lo, z], [hi, lo, z], [hi, hi, z], [lo, hi, z]])
}

fn circle(c: [f64; 3], r: f64) -> Cut {
    Cut::whole(Curve::Circle(
        Circle::new(
            frame(c, [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    ))
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn dropped(
    body: &Brep,
    chains: &[Vec<Cut>],
    keep: &[[f64; 3]],
) -> Result<Done<NoItems>, BooleanError> {
    let keep: Vec<Point3> = keep.iter().copied().map(pt).collect();
    run(|cx| trim_by_dropped_curves(body, chains, &keep, cx))
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            scx_mass::face_area(
                f,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// Kept area and face count, to 1e-9 relative.
fn kept(body: &Brep, chains: &[Vec<Cut>], keep: &[[f64; 3]], want: f64, faces: usize) {
    let done = dropped(body, chains, keep).unwrap();
    let got = area(&done.body);
    assert!(
        (got - want).abs() <= 1e-9 * want.max(1.0),
        "{keep:?}: area {got}, want {want}"
    );
    assert_eq!(done.body.faces().len(), faces, "{keep:?}: faces");
}

fn refusal(r: Result<Done<NoItems>, BooleanError>) -> DroppedRefusal {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::Dropped(d))) => d,
        other => panic!(
            "not a dropped refusal: {:?}",
            other.map(|d| d.body.faces().len())
        ),
    }
}

fn trim_refusal(r: Result<Done<NoItems>, BooleanError>) -> TrimRefusal {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::Trim(t))) => t,
        other => panic!(
            "not a trim refusal: {:?}",
            other.map(|d| d.body.faces().len())
        ),
    }
}

/// A sheet written by hand: faces with both sides in one shell of the outside, edges shared
/// where two faces name the same ends.
struct SheetDraft {
    draft: Draft,
    outside: ShellId,
    vertices: BTreeMap<[u64; 3], VertexId>,
    lines: BTreeMap<([u64; 3], [u64; 3]), EdgeId>,
    doc: Document,
}

impl SheetDraft {
    fn new() -> Self {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        Self {
            draft,
            outside,
            vertices: BTreeMap::new(),
            lines: BTreeMap::new(),
            doc: Document::default(),
        }
    }

    fn key(p: [f64; 3]) -> [u64; 3] {
        p.map(|x| ((x * 1e9).round() / 1e9 + 0.0).to_bits())
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexId {
        let k = Self::key(p);
        if let Some(&v) = self.vertices.get(&k) {
            return v;
        }
        let v = self.draft.add_vertex(VertexRecord::new(pt(p))).unwrap();
        self.vertices.insert(k, v);
        v
    }

    fn line(&mut self, p: [f64; 3], q: [f64; 3]) -> (EdgeId, Sense) {
        let (kp, kq) = (Self::key(p), Self::key(q));
        if let Some(&e) = self.lines.get(&(kq, kp)) {
            return (e, Sense::Reversed);
        }
        if let Some(&e) = self.lines.get(&(kp, kq)) {
            return (e, Sense::Forward);
        }
        let (a, b) = (self.vertex(p), self.vertex(q));
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(pt(p), pt(q) - pt(p)).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let e = self.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap();
        self.lines.insert((kp, kq), e);
        (e, Sense::Forward)
    }

    fn polygon(&mut self, corners: &[[f64; 3]], n: [f64; 3]) {
        let uses: Vec<(EdgeId, Sense)> = (0..corners.len())
            .map(|i| self.line(corners[i], corners[(i + 1) % corners.len()]))
            .collect();
        let surface = Surface::Plane(Plane::new(frame(corners[0], n)));
        let loops = self
            .draft
            .exact_loops(&surface, &[uses], &self.doc)
            .unwrap();
        self.draft
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                loops,
            ))
            .unwrap();
    }

    fn finish(self) -> Brep {
        self.draft.finish(&self.doc).unwrap().0
    }
}

fn polygons(polys: &[(&[[f64; 3]], [f64; 3])]) -> Brep {
    let mut s = SheetDraft::new();
    for &(c, n) in polys {
        s.polygon(c, n);
    }
    s.finish()
}

/// The square [0, 20]^2 at z = 0.
fn sheet() -> Brep {
    polygons(&[(
        &[
            [0.0, 0.0, 0.0],
            [20.0, 0.0, 0.0],
            [20.0, 20.0, 0.0],
            [0.0, 20.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )])
}

/// The triangle (0, 0), (20, 0), (0, 20) at z = 0.
fn triangle() -> Brep {
    polygons(&[(
        &[[0.0, 0.0, 0.0], [20.0, 0.0, 0.0], [0.0, 20.0, 0.0]],
        [0.0, 0.0, 1.0],
    )])
}

/// The floor z = 0 over x, y in [0, 10] and the wall x = 0 over y in [0, 10], z in [0, 10],
/// meeting along the y axis.
fn floor_and_wall() -> Brep {
    polygons(&[
        (
            &[
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
                [10.0, 10.0, 0.0],
                [0.0, 10.0, 0.0],
            ],
            [0.0, 0.0, 1.0],
        ),
        (
            &[
                [0.0, 0.0, 0.0],
                [0.0, 10.0, 0.0],
                [0.0, 10.0, 10.0],
                [0.0, 0.0, 10.0],
            ],
            [1.0, 0.0, 0.0],
        ),
    ])
}

/// A cylinder sheet of radius 10 about z from 0 to 40, as one face on a seam.
fn tube() -> Brep {
    let r = 10.0;
    let mut s = SheetDraft::new();
    let arc = |s: &mut SheetDraft, z: f64| {
        let a = s.vertex([r, 0.0, z]);
        let c = Circle::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: Extent1d::new(0.0, 2.0 * PI).unwrap(),
        };
        s.draft.add_edge(EdgeGeom::new(shape, [a, a])).unwrap()
    };
    let low = arc(&mut s, 0.0);
    let high = arc(&mut s, 40.0);
    let (seam, up) = s.line([r, 0.0, 0.0], [r, 0.0, 40.0]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let surface = Surface::Cylinder(cyl);
    let uses = vec![
        (low, Sense::Forward),
        (seam, up),
        (high, Sense::Reversed),
        (seam, up.reversed()),
    ];
    let loops = s.draft.exact_loops(&surface, &[uses], &s.doc).unwrap();
    s.draft
        .add_face(FaceRecord::new(surface, [s.outside, s.outside], loops))
        .unwrap();
    s.finish()
}

/// A closed curve cuts a sheet in two: inside 100 and outside 300; both picked keep 400 in two
/// faces.
#[test]
fn a_closed_chain_cuts_a_sheet_in_two() {
    let b = sheet();
    let chains = [square(5.0, 15.0, 5.0)];
    kept(&b, &chains, &[[10.0, 10.0, 0.0]], 100.0, 1);
    kept(&b, &chains, &[[1.0, 1.0, 0.0]], 300.0, 1);
    kept(&b, &chains, &[[10.0, 10.0, 0.0], [1.0, 1.0, 0.0]], 400.0, 2);
    assert_eq!(b.faces().len(), 1, "the sheet is as it was");
}

/// A whole circle: the disc `pi r^2` and the rest.
#[test]
fn a_circle_cuts_a_disc_out_of_a_sheet() {
    let b = sheet();
    let chains = [vec![circle([10.0, 10.0, 7.0], 4.0)]];
    kept(&b, &chains, &[[10.0, 10.0, 0.0]], 16.0 * PI, 1);
    kept(&b, &chains, &[[1.0, 1.0, 0.0]], 400.0 - 16.0 * PI, 1);
}

/// A line past the sheet on both sides halves it.
#[test]
fn a_line_across_a_sheet_halves_it() {
    let b = sheet();
    let chains = [vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])]];
    kept(&b, &chains, &[[10.0, 3.0, 0.0]], 200.0, 1);
    kept(&b, &chains, &[[10.0, 17.0, 0.0]], 200.0, 1);
}

/// Two crossing lines, each a chain: four squares of 100; two picks keep two.
#[test]
fn crossing_chains_part_every_region() {
    let b = sheet();
    let chains = [
        vec![line([10.0, -5.0, 5.0], [10.0, 25.0, 5.0])],
        vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])],
    ];
    for p in [
        [5.0, 5.0, 0.0],
        [15.0, 5.0, 0.0],
        [15.0, 15.0, 0.0],
        [5.0, 15.0, 0.0],
    ] {
        kept(&b, &chains, &[p], 100.0, 1);
    }
    kept(&b, &chains, &[[5.0, 5.0, 0.0], [15.0, 15.0, 0.0]], 200.0, 2);
}

/// A chain that ends on another chain's line cuts with it, whichever is listed first: the lower
/// half 200 and the upper pieces 100 each.
#[test]
fn a_chain_that_ends_on_another_chains_line_cuts_in_either_order() {
    let b = sheet();
    let across = vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])];
    let up = vec![line([10.0, 10.0, 5.0], [10.0, 25.0, 5.0])];
    for chains in [[across.clone(), up.clone()], [up, across]] {
        for (p, want) in [
            ([5.0, 5.0, 0.0], 200.0),
            ([5.0, 15.0, 0.0], 100.0),
            ([15.0, 15.0, 0.0], 100.0),
        ] {
            kept(&b, &chains, &[p], want, 1);
        }
    }
}

/// The drop is cut where the face ends, not at its box: the line y = 5 across the triangle
/// leaves the strip 87.5 below and 112.5 above.
#[test]
fn a_line_past_a_triangles_edge_is_cut_at_the_edge() {
    let b = triangle();
    let chains = [vec![line([-5.0, 5.0, 5.0], [25.0, 5.0, 5.0])]];
    kept(&b, &chains, &[[2.0, 1.0, 0.0]], 87.5, 1);
    kept(&b, &chains, &[[2.0, 9.0, 0.0]], 112.5, 1);
}

/// A chain that bounds nothing is refused beside one that cuts, in either order: one off the
/// triangle but in its box, one that ends inside it.
#[test]
fn a_chain_that_bounds_nothing_is_refused_beside_one_that_cuts() {
    let b = triangle();
    let across = vec![line([-5.0, 5.0, 5.0], [25.0, 5.0, 5.0])];
    let off_the_face = vec![line([12.0, 12.0, 5.0], [15.0, 12.0, 5.0])];
    let slit = vec![line([2.0, 8.0, 5.0], [4.0, 8.0, 5.0])];
    let keep = [[2.0, 1.0, 0.0]];
    for stray in [off_the_face, slit] {
        for (chains, at) in [
            ([across.clone(), stray.clone()], 1),
            ([stray.clone(), across.clone()], 0),
        ] {
            assert_eq!(
                refusal(dropped(&b, &chains, &keep)),
                DroppedRefusal::DoesNotCut(at)
            );
        }
    }
    assert_eq!(b.faces().len(), 1, "the triangle is as it was");
}

/// The floor's square drops onto the wall as a segment that bounds nothing, so the wall stays
/// whole: the square's inside 16, or the floor round it (84) with the whole wall (100).
#[test]
fn a_face_the_chain_bounds_nothing_on_stays_whole() {
    let b = floor_and_wall();
    let chains = [polygon(&[
        [3.0, 3.0, 5.0],
        [7.0, 3.0, 5.0],
        [7.0, 7.0, 5.0],
        [3.0, 7.0, 5.0],
    ])];
    kept(&b, &chains, &[[5.0, 5.0, 0.0]], 16.0, 1);
    kept(&b, &chains, &[[0.0, 5.0, 8.0]], 184.0, 2);
}

/// A cut that ends on an edge two faces share splits it, and both pieces still join the faces:
/// the floor in two halves of 50 and the wall, one region.
#[test]
fn a_cut_that_splits_a_shared_edge_leaves_its_faces_joined() {
    let b = floor_and_wall();
    let chains = [vec![line([-5.0, 5.0, 5.0], [15.0, 5.0, 5.0])]];
    for p in [[5.0, 2.0, 0.0], [5.0, 8.0, 0.0], [0.0, 5.0, 8.0]] {
        kept(&b, &chains, &[p], 200.0, 3);
    }
}

/// A disc dropped onto the top of a unit cube also lands on its bottom. Picking the top disc
/// keeps `pi r^2`; picking the top round it keeps the other five faces and the top less its
/// disc, less the bottom's disc, which is a region of its own: `6 - 2 pi r^2` in six faces.
#[test]
fn a_disc_over_a_cube_cuts_its_top_and_its_bottom() {
    let doc = Document::default();
    let b = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [1.0; 3].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let r = 0.3;
    let chains = [vec![circle([0.5, 0.5, 3.0], r)]];
    let disc = PI * r * r;
    kept(&b, &chains, &[[0.5, 0.5, 1.0]], disc, 1);
    kept(&b, &chains, &[[0.5, 0.5, 0.0]], disc, 1);
    kept(&b, &chains, &[[0.1, 0.1, 1.0]], 6.0 - 2.0 * disc, 6);
    kept(
        &b,
        &chains,
        &[[0.5, 0.5, 1.0], [0.1, 0.1, 1.0]],
        6.0 - disc,
        7,
    );
}

/// A square over a cube lands on the top and the bottom as itself and on the sides as a
/// segment bounding nothing: the inside of the top is its area, 0.25.
#[test]
fn a_square_over_a_cube_keeps_its_area() {
    let doc = Document::default();
    let b = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [1.0; 3].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let chains = [square(0.25, 0.75, 3.0)];
    kept(&b, &chains, &[[0.5, 0.5, 1.0]], 0.25, 1);
    kept(&b, &chains, &[[0.1, 0.1, 1.0]], 6.0 - 0.5, 6);
}

/// What is refused: no chain, an empty one, a line with no interval, no point, a point not
/// finite, a curve beside the body, a point on a cut, two chains sharing a stretch.
#[test]
fn what_cannot_be_dropped_or_picked_is_refused() {
    let b = sheet();
    let inner = square(5.0, 15.0, 5.0);
    let on = [10.0, 10.0, 0.0];
    let none: [Vec<Cut>; 0] = [];
    assert_eq!(refusal(dropped(&b, &none, &[on])), DroppedRefusal::NoChains);
    assert_eq!(
        refusal(dropped(&b, &[inner.clone(), vec![]], &[on])),
        DroppedRefusal::EmptyChain(1)
    );
    let whole = Cut::whole(Curve::Line(
        Line::new(pt([0.0, 10.0, 5.0]), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    assert_eq!(
        refusal(dropped(&b, &[vec![whole]], &[on])),
        DroppedRefusal::Unbounded(Source { chain: 0, curve: 0 })
    );
    assert_eq!(
        trim_refusal(dropped(&b, std::slice::from_ref(&inner), &[])),
        TrimRefusal::NoPicks
    );
    assert_eq!(
        trim_refusal(dropped(
            &b,
            std::slice::from_ref(&inner),
            &[on, [f64::NAN, 0.0, 0.0]]
        )),
        TrimRefusal::NotFinite(1)
    );
    let off = vec![line([30.0, 30.0, 5.0], [40.0, 30.0, 5.0])];
    assert_eq!(
        refusal(dropped(&b, &[inner.clone(), off], &[on])),
        DroppedRefusal::LandsNowhere(Source { chain: 1, curve: 0 })
    );
    assert_eq!(
        trim_refusal(dropped(
            &b,
            std::slice::from_ref(&inner),
            &[[5.0, 10.0, 0.0]]
        )),
        TrimRefusal::AmbiguousPick(0)
    );
    assert_eq!(
        trim_refusal(dropped(
            &b,
            std::slice::from_ref(&inner),
            &[on, [10.0, 15.0, 0.0]]
        )),
        TrimRefusal::AmbiguousPick(1)
    );
    let slit = vec![line([5.0, 10.0, 5.0], [15.0, 10.0, 5.0])];
    assert_eq!(
        refusal(dropped(&b, &[slit], &[on])),
        DroppedRefusal::DoesNotCut(0)
    );
    let twice = [
        vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])],
        vec![line([-5.0, 10.0, 6.0], [25.0, 10.0, 6.0])],
    ];
    assert_eq!(
        refusal(dropped(&b, &twice, &[on])),
        DroppedRefusal::Overlap([Source { chain: 0, curve: 0 }, Source { chain: 1, curve: 0 }])
    );
    assert_eq!(b.faces().len(), 1, "the sheet is as it was");
}

/// Curved faces: a circle dropped onto a cylinder has no closed drop here (the fitter's), a
/// line in a plane through the axis drops onto rulings that cannot be imprinted on the wall
/// yet, and a curve at other heights than the wall's is not on it.
#[test]
fn a_cylinder_is_read_only_as_far_as_its_drop() {
    let b = tube();
    let ring = [vec![circle([0.0, 0.0, 20.0], 12.0)]];
    match dropped(&b, &ring, &[[10.0, 0.0, 10.0]]) {
        Err(BooleanError::Unsupported(BooleanUnsupported::Dropped(
            DroppedUnsupported::NeedsFitter { source, .. },
        ))) => assert_eq!(source, Source { chain: 0, curve: 0 }),
        other => panic!("{:?}", other.map(|d| d.body.faces().len())),
    }
    let ruling = [vec![line([0.0, 20.0, 12.0], [0.0, 20.0, 28.0])]];
    assert!(matches!(
        dropped(&b, &ruling, &[[0.0, 10.0, 20.0]]),
        Err(BooleanError::Unsupported(BooleanUnsupported::Cut(
            CutUnsupported::Surface(_)
        )))
    ));
    let high = [vec![circle([0.0, 0.0, 90.0], 12.0)]];
    assert_eq!(
        refusal(dropped(&b, &high, &[[10.0, 0.0, 10.0]])),
        DroppedRefusal::LandsNowhere(Source { chain: 0, curve: 0 })
    );
}

/// The same ask gives the same faces and work; the cut lines name the body's face, and the
/// kept faces come from it.
#[test]
fn the_same_ask_gives_the_same_answer() {
    let b = sheet();
    let chains = [square(5.0, 15.0, 5.0)];
    let one = dropped(&b, &chains, &[[10.0, 10.0, 0.0]]).unwrap();
    let two = dropped(&b, &chains, &[[10.0, 10.0, 0.0]]).unwrap();
    assert_eq!(one.report.work, two.report.work);
    assert_eq!(one.body.faces().len(), two.body.faces().len());
    assert!(!one.changes.faces.is_empty());
    assert!(one.report.work > 0);
}
