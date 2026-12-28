// Written for solidcorex. Apache-2.0.
//! The proved mesh of a cube of side 100 with one edge rounded by circles square to it whose
//! radius eases between a very small and a large one (row `PF9976`, issue #701): the same solid
//! whichever end is the small one, so both mesh. At zero (#700) the section closes to a
//! single vertex shared by the round, the two walls and the end face.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, EdgeLaw, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Contacts;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_tess::{Mesh, TessError, TessSpec, TessUnsupported, tessellate};
use scx_testkit::mesh as oracle;

/// The cube's edge along x rounded from radius `p` at x = 0 to `q` at x = 100, the radius level
/// at both ends (`p + (q - p)(3 u^2 - 2 u^3)`), meshes closed at a chord of 0.02 and a turn of 0.05,
/// facing out, and its volume is the closed form's within the chord.
fn meshes(p: f64, q: f64, angle: Option<f64>) {
    let mm = Length::from_mm;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let cube = block(&Frame::WORLD, [mm(100.0); 3], cx).unwrap().body;
    let edge = cube
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                m.y.abs() + m.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let from = [edge.start(), edge.end()]
        .into_iter()
        .find(|v| v.point().x.abs() < 1e-9)
        .unwrap()
        .id();
    let radii = [p, p, q, q].map(mm);
    let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, from).unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::law(law),
        section: Section::Circle,
    };
    let body = blend(&cube, &[ask], cx).unwrap().done.body;
    let chord = TessSpec::new(mm(0.02), body.resolution()).unwrap();
    let spec = match angle {
        Some(a) => chord.with_angle(a).unwrap(),
        None => chord,
    };
    // Give each pointed case a deterministic work bound. A regression
    // must report the input and the size of the wire before the host
    // runs out of memory retaining successive triangulations.
    let limit = if p == 0.0 || q == 0.0 {
        1 << 21
    } else {
        1 << 32
    };
    let mut budget = Budget::new(limit);
    let m = tessellate(&body, &spec, &mut budget, &Stop::new()).unwrap_or_else(|e| {
        // With no faces requested the same eager grids have to bound
        // the edges, but no face has yet had to insert a crease.
        let mut wire_work = Budget::new(limit);
        let wire = scx_tess::tessellate_faces(&body, &spec, &[], &mut wire_work, &Stop::new())
            .map(|w| w.edges.iter().map(|edge| edge.points.len()).collect::<Vec<_>>());
        // With just one unit after the identical wire, a section join
        // charges its whole first pass. A CDT charges one point at a time.
        // Never repeat the entire failed refinement to get this number.
        let probe = body.faces().find(|f| f.surface().exact_net().is_some()).map(|f| {
            let curves = f.uses().map(|u| match u.geom() {
                scx_brep::UseGeom::Point(_) => None,
                scx_brep::UseGeom::Pcurve { curve, interval } =>
                    Some((matches!(curve, scx_curve::Curve2::Line(_)), curve.point(interval.min()),
                          curve.point(interval.mid()), curve.point(interval.max()))),
            }).collect::<Vec<_>>();
            let mut work = Budget::new((wire_work.used() + 1).min(limit));
            let hit = scx_tess::tessellate_faces(&body, &spec, &[f.id()], &mut work, &Stop::new())
                .map(|m| m.triangles.len());
            (work.used().saturating_sub(wire_work.used()), hit, curves)
        });
        let ends = body.faces().find_map(|f| {
            let net = f.surface().exact_net()?;
            let row = |i, at| {
                let pts = net.points().row(i)?;
                let same = pts.windows(2).all(|p| p.first() == p.last());
                let rounded = net
                    .rows_rounding(scx_nurbs_surface::ParamAxis::V, &[at])
                    .is_some();
                Some((same, rounded))
            };
            let n = net.points().nrows();
            Some((
                n,
                row(0, net.domain().min().x)?,
                row(n - 1, net.domain().max().x)?,
            ))
        });
        panic!("{p} to {q}, turn {angle:?}: {e:?}, work {}, wire {wire:?} in {}, first face charge and trims {probe:?}, U rows (equal, rounded) {ends:?}", budget.used(), wire_work.used())
    });
    let cut = 100.0 * (1.0 - FRAC_PI_4) * (p * q + 13.0 * (p - q) * (p - q) / 35.0);
    if p == 0.0 || q == 0.0 {
        for contact in [Contacts::Manifold, Contacts::Radial] {
            scx_check::contract(&body, cx, contact).unwrap();
        }
        let v = volume(
            &body,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!((v.value - (1e6 - cut)).abs() <= v.error, "{p} to {q}");
        check_tip(&body, &m, p, q, angle);
        if p.max(q) >= 20.0 {
            check_plan(
                &body,
                &spec,
                &m,
                limit,
                &format!("{p} to {q}, turn {angle:?}"),
            );
        }
    }
    // A few needles stand edge on to the surface at the small end, none higher than the
    // resolution's few-fold: what does not face out has no area to speak of.
    let at = |i: u32| m.positions.get(i as usize).copied().unwrap();
    let mut back = 0.0;
    for (&[a, b, c], normals) in m.triangles.iter().zip(&m.normals) {
        let n = (at(b) - at(a)).cross(at(c) - at(a));
        if normals.iter().any(|k| n.dot(*k) <= 0.0) {
            back += 0.5 * n.length();
        }
    }
    assert!(back < 1e-5, "{p} to {q}: {back} mm2 facing in");
    check_closed(&m, p, q, cut);
}

/// A display plan can succeed by leaving out a failed face. Here it
/// must keep the same proved mesh, including the tip.
fn check_plan(body: &Brep, spec: &TessSpec, mesh: &Mesh, limit: u64, at: &str) {
    let (mut shown, stats) = scx_tess::plan(body, spec, &mut Budget::new(limit), &Stop::new())
        .unwrap_or_else(|e| panic!("{at}: failed to plan: {e:?}"));
    assert!(
        stats.unmeshed.is_empty()
            && stats.unsampled_edges.is_empty()
            && stats.lenient.is_empty()
            && stats.averaged_poles.is_empty()
            && stats.grid == 1
            && stats.over_chord.is_empty()
            && stats.sampled_edges.is_empty()
            && stats.owed.is_none(),
        "{at}: {stats:?}"
    );
    // PF4707: only the certified mesh carries the collapsed polyline.
    // Check both representations before restoring that one record for
    // an exact comparison of the entire mesh, including all real edges.
    let mut collapsed = body
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed));
    let pole = collapsed.next().unwrap();
    assert!(collapsed.next().is_none(), "{at}");
    let i = mesh
        .edges
        .iter()
        .position(|l| l.edge.index() == pole.id().index())
        .unwrap();
    let line = mesh.edges.get(i).unwrap();
    let tip = body
        .vertices()
        .position(|v| v.id() == pole.start().id())
        .unwrap();
    assert_eq!(line.points, [u32::try_from(tip).unwrap(); 2], "{at}");
    assert_eq!(line.chord, Length::ZERO, "{at}");
    assert!(shown.edges.iter().all(|l| l.edge != line.edge), "{at}");
    assert_eq!(shown.edges.len() + 1, mesh.edges.len(), "{at}");
    shown.edges.insert(i, line.clone());
    assert!(&shown == mesh, "{at}: display plan differs");
}

fn check_closed(m: &Mesh, p: f64, q: f64, cut: f64) {
    let mesh = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::violations(&mesh, oracle::Limits::default());
    assert!(bad.is_empty(), "{p} to {q}: {:?}", bad.first());
    let gap = oracle::volume_gap(&mesh, 1e6 - cut, oracle::chord_bound(0.02, mesh.area()));
    assert!(gap.holds(), "{p} to {q}: {gap:?}");
}

/// Check the corner normals within each triangle, including those meeting the tip. They
/// need not agree across the whole fan: each triangle approaches its own limit normal.
fn check_tip(body: &Brep, mesh: &Mesh, p: f64, q: f64, angle: Option<f64>) {
    let at = format!("{p} to {q}, turn {angle:?}");
    let covered = mesh.faces_with_triangles(body.face_slots());
    assert!(
        body.faces()
            .all(|f| covered.get(f.id().index()) == Some(&true)),
        "{at}"
    );
    assert_eq!(mesh.chord_bound.len(), body.faces().count(), "{at}");
    assert!(mesh.chord_bound.iter().all(|(_, d)| d.mm() <= 0.02), "{at}");
    assert_eq!(mesh.normals.len(), mesh.triangles.len(), "{at}");
    assert_eq!(mesh.face_of.len(), mesh.triangles.len(), "{at}");
    let x = if p == 0.0 { 0.0 } else { 100.0 };
    let mut tips = mesh
        .positions
        .iter()
        .enumerate()
        .filter(|(_, v)| (v.x - x).abs() + v.y.abs() + v.z.abs() < 1e-9);
    let tip = u32::try_from(tips.next().unwrap().0).unwrap();
    assert!(tips.next().is_none(), "{at}: split tip");
    // The final wire, after any common cuts, must still be a fan
    // followed by complete strips. Checking the counts on the real
    // blend catches falling back to an unrelated triangulation.
    let round = body
        .faces()
        .find(|f| f.surface().exact_net().is_some())
        .unwrap();
    let mut rim = round
        .uses()
        .map(|u| {
            let line = mesh
                .edges
                .iter()
                .find(|l| l.edge.index() == u.edge().id().index())
                .unwrap();
            (
                matches!(u.edge().shape(), EdgeShape::Collapsed),
                line.points.len() - 1,
            )
        })
        .collect::<Vec<_>>();
    let start = rim.iter().position(|(pole, _)| *pole).unwrap();
    rim.rotate_left(start);
    let [(true, 1), (false, m), (false, n), (false, other)] = rim.as_slice() else {
        panic!("{at}: unexpected round rim {rim:?}")
    };
    assert_eq!(m, other, "{at}: unmatched rails");
    let mut strip = mesh
        .triangles
        .iter()
        .zip(&mesh.face_of)
        .filter_map(|(tri, f)| (f.index() == round.id().index()).then_some(tri));
    assert_eq!(strip.clone().count(), (2 * m - 1) * n, "{at}: {rim:?}");
    assert!(
        strip.by_ref().take(*n).all(|tri| tri.contains(&tip)),
        "{at}"
    );
    assert!(strip.all(|tri| !tri.contains(&tip)), "{at}");
    let mut faces = std::collections::BTreeSet::new();
    let limit = angle.map(fmath::cos);
    for ((tri, &[a, b, c]), face) in mesh.triangles.iter().zip(&mesh.normals).zip(&mesh.face_of) {
        if tri.contains(&tip) {
            faces.insert(face.index());
        }
        if let Some(limit) = limit {
            for cos in [a.dot(b), b.dot(c), c.dot(a)] {
                assert!(cos >= limit, "{at}: {tri:?} turn cosine {cos}");
            }
        }
    }
    let vertex = body
        .vertices()
        .find(|v| v.point() == *mesh.positions.get(tip as usize).unwrap())
        .unwrap();
    let expected: std::collections::BTreeSet<_> = vertex
        .edges()
        .flat_map(scx_brep::Edge::uses)
        .map(|u| u.face().id().index())
        .collect();
    assert_eq!(expected.len(), 4, "{at}: round, walls and end face");
    assert_eq!(
        faces, expected,
        "{at}: every incident face must share the tip"
    );
}

fn both_ends(r: f64, angle: Option<f64>) {
    meshes(r, 0.0, angle);
    meshes(0.0, r, angle);
}

#[test]
fn a_cubic_round_to_a_point_meshes_from_either_end() {
    both_ends(20.0, Some(0.05));
}

#[test]
fn a_cubic_round_of_radius_thirty_meshes_to_a_point_from_either_end() {
    both_ends(30.0, Some(0.05));
}

// A chord alone lays a coarser lattice and can expose a different fold.
#[test]
fn a_cubic_round_to_a_point_meshes_at_the_chord_alone() {
    both_ends(20.0, None);
    both_ends(30.0, None);
}

#[test]
fn smaller_cubic_rounds_mesh_to_a_point_with_and_without_a_turn_limit() {
    for r in [1.0, 2.0, 10.0] {
        both_ends(r, Some(0.05));
        both_ends(r, None);
    }
}

/// Folds at the small end moved along the rim a cell a round until the rounds ran out.
#[test]
fn a_round_from_a_thousandth_meshes_from_either_end() {
    meshes(0.001, 20.0, Some(0.05));
    meshes(20.0, 0.001, Some(0.05));
}

/// The small end's samples lie within the resolution of its corners and turn more than asked.
#[test]
fn a_round_to_ten_times_the_resolution_meshes_from_either_end() {
    meshes(0.0001, 20.0, Some(0.05));
    meshes(20.0, 0.0001, Some(0.05));
}

/// On a corner of 60 degrees the round turns 120, more than one arc span: its two spans meet
/// along a line from the tip down the round. The sections keep that line as their own side.
/// Meshed another way, points went in toward the tip without end.
#[test]
fn a_round_of_two_arcs_meshes_to_a_point_under_a_turn_limit() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let cube = block(&Frame::WORLD, [mm(100.0); 3], cx).unwrap().body;
    // The wall z = 0 stays, the other leans over it by 60 degrees: a block of side 600 on it,
    // its corner 300 back along x and down the wall, takes off all that is above.
    let (sin, cos) = (0.75_f64.sqrt(), 0.5);
    let wall = Frame::from_axes(
        Point3::new(-300.0, -300.0 * cos, -300.0 * sin),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -sin, cos),
    )
    .unwrap();
    let tool = block(&wall, [mm(600.0); 3], cx).unwrap().body;
    let wedge = boolean(&cube, &tool, BooleanOp::Subtract, cx).unwrap().body;
    let edge = wedge
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().y.abs() + v.point().z.abs() < 1e-9)
        })
        .unwrap();
    for (r, turn) in [(1.0, 0.2), (10.0, 0.2), (10.0, 0.05)] {
        for from in [edge.start().id(), edge.end().id()] {
            let radii = [r, r, 0.0, 0.0].map(mm);
            let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, from).unwrap();
            let ask = BlendAsk {
                edges: vec![edge.id()],
                size: Size::law(law),
                section: Section::Circle,
            };
            let body = blend(&wedge, &[ask], cx).unwrap().done.body;
            let spec = TessSpec::new(mm(0.02), body.resolution())
                .unwrap()
                .with_angle(turn)
                .unwrap();
            let m = tessellate(&body, &spec, &mut Budget::new(1 << 20), &Stop::new()).unwrap();
            let mesh = oracle::Mesh {
                vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
                triangles: m.triangles.clone(),
            };
            let bad = oracle::violations(&mesh, oracle::Limits::default());
            assert!(bad.is_empty(), "{r}, {turn}: {:?}", bad.first());
            // A section takes r^2 (cot 30 - pi / 3) off the corner; the square of the radius law
            // integrates to 13 r^2 / 35 of the length.
            let root = 3_f64.sqrt();
            let taken = (root - 4.0 * FRAC_PI_4 / 3.0) * 100.0 * 13.0 * r * r / 35.0;
            let volume = 1e6 - 5e5 / root - taken;
            let gap = oracle::volume_gap(&mesh, volume, oracle::chord_bound(0.02, mesh.area()));
            assert!(gap.holds(), "{r}, {turn}: {gap:?}");
            let least = fmath::cos(turn);
            for [a, b, c] in &m.normals {
                for cos in [a.dot(*b), b.dot(*c), c.dot(*a)] {
                    assert!(cos >= least, "{r}, {turn}: turn cosine {cos}");
                }
            }
        }
    }
}

/// The cube with the edges of `picks` (their ends, the pointed one second) rounded from `r` to
/// a point.
fn pointed(r: f64, picks: &[[[f64; 3]; 2]]) -> Brep {
    let mm = Length::from_mm;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let cube = block(&Frame::WORLD, [mm(100.0); 3], cx).unwrap().body;
    let vertex = |p: [f64; 3]| {
        let at = Point3::new(p[0], p[1], p[2]);
        let mut all = cube.vertices();
        all.find(|v| (v.point() - at).length() < 1e-9).unwrap().id()
    };
    let asks = picks.iter().map(|&[thick, tip]| {
        let ends = [vertex(thick), vertex(tip)];
        let edge = cube.edges().find(|e| {
            let on = [e.start().id(), e.end().id()];
            on == ends || on == [ends[1], ends[0]]
        });
        let radii = [0.0, 0.0, r, r].map(mm);
        let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, ends[1]).unwrap();
        BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: Size::law(law),
            section: Section::Circle,
        }
    });
    let asks: Vec<_> = asks.collect();
    blend(&cube, &asks, cx).unwrap().done.body
}

fn is_face_kind(e: &TessError) -> bool {
    matches!(e, TessError::Unsupported(TessUnsupported::FaceKind { .. }))
}

/// A round of 0.01 along 100 needs over four million triangles at a turn of 0.05. It is refused
/// by name with most of the work still there, so a drawing keeps every other face.
#[test]
fn a_round_too_fine_for_its_share_leaves_the_rest_of_the_drawing() {
    let ends = [[0.0; 3], [100.0, 0.0, 0.0]];
    for pick in [ends, [ends[1], ends[0]]] {
        let body = pointed(0.01, &[pick]);
        let spec = TessSpec::new(Length::from_mm(0.02), body.resolution())
            .unwrap()
            .with_angle(0.05)
            .unwrap();
        let mut work = Budget::new(1 << 23);
        let (mesh, stats) = scx_tess::plan(&body, &spec, &mut work, &Stop::new()).unwrap();
        assert!(work.used() < 1 << 22, "{}", work.used());
        let [out] = stats.unmeshed.as_slice() else {
            panic!("{stats:?}");
        };
        assert!(is_face_kind(&out.reason), "{:?}", out.reason);
        for (i, f) in body.faces().enumerate() {
            let round = f.surface().exact_net().is_some();
            assert_eq!(out.face.index() == f.id().index(), round, "{i}");
            let drawn = mesh.face_of.iter().any(|k| k.index() == f.id().index());
            assert_eq!(drawn, !round, "{i}");
        }
        assert_eq!(body.faces().count(), 7);
        let whole = tessellate(&body, &spec, &mut Budget::new(1 << 23), &Stop::new());
        assert!(is_face_kind(&whole.unwrap_err()));
        // A grant that is really too short, and a stop, end the drawing as ever.
        let limit = 100_000;
        let short = scx_tess::plan(&body, &spec, &mut Budget::new(limit), &Stop::new());
        assert_eq!(short.unwrap_err(), TessError::Exhausted { limit });
        let stop = Stop::new();
        stop.set();
        let stopped = scx_tess::plan(&body, &spec, &mut Budget::new(1 << 23), &stop);
        assert_eq!(stopped.unwrap_err(), TessError::Cancelled);
    }
}

/// Two rounds whose thick ends meet at a corner have no end arc from wall to wall, so no whole
/// sections. Under a turn limit they are refused by name at once, not filled.
#[test]
fn rounds_to_a_point_without_whole_sections_are_refused_by_name() {
    let corner = [100.0, 0.0, 0.0];
    let body = pointed(20.0, &[[corner, [0.0; 3]], [corner, [100.0, 100.0, 0.0]]]);
    let spec = TessSpec::new(Length::from_mm(0.02), body.resolution())
        .unwrap()
        .with_angle(0.05)
        .unwrap();
    let mut work = Budget::new(1 << 23);
    let whole = tessellate(&body, &spec, &mut work, &Stop::new());
    assert!(is_face_kind(&whole.unwrap_err()));
    assert!(work.used() < 1 << 16, "{}", work.used());
}
