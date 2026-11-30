// Written for solidcorex. Apache-2.0.
//! Opening records (research 86 `IS3`): exact records open with no raise and their closed-form
//! measures; recorded tolerances become stated accuracies; a vertex off its edges is refused
//! exactly and healed by one measured raise; a face turned against its neighbours (with its own
//! copies of their edges) is refused exactly and stitched and oriented by a heal.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::expect_used
)]

mod common;

use common::fixtures::*;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FinishCause, GeometryCause};
use scx_import_sc::build::BuildCause;
use scx_import_sc::record::{self, Region, Site, StructureCause};
use scx_import_sc::{OpenCause, OpenError, Opened, Trust, open};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

use scx_num::budget::Stop;

fn opened(r: &record::Brep, trust: Trust) -> Result<Opened, OpenError> {
    run(|cx| open(r, trust, cx))
}

/// (volume, area) of `b`.
fn measures(b: &Brep) -> (f64, f64) {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
        let m = mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        (m.volume, m.area)
    })
}

fn near(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} against {b}");
}

const TETRA_AREA: f64 = 1.5 + 0.866_025_403_784_438_6;

#[test]
fn an_exact_record_opens_with_nothing_healed_at_either_trust() {
    for trust in [Trust::Exact, Trust::Heal] {
        let o = opened(&tetra(), trust).unwrap();
        assert!(o.report.raised.is_empty() && o.report.warnings.is_empty());
        assert!(o.changes.is_empty() && o.stitched.is_none());
        let (v, a) = measures(&o.body);
        near(v, 1.0 / 6.0, 1e-12, "volume");
        near(a, TETRA_AREA, 1e-12, "area");
        // The index reads back both ways.
        for (k, &f) in o.index.faces.iter().enumerate() {
            assert_eq!(o.index.face_of(f), Some(k as u32));
        }
        for (k, &v) in o.index.vertices.iter().enumerate() {
            assert_eq!(
                o.index.site_of(Entity::Vertex(v)),
                Some(Site::Vertex(k as u32))
            );
        }
    }
    let o = opened(&hollow(), Trust::Exact).unwrap();
    near(
        measures(&o.body).0,
        (1.0 - 1e-3) / 6.0,
        1e-12,
        "hollow volume",
    );
}

#[test]
fn a_tolerance_past_the_zone_is_a_stated_accuracy_of_half_of_it() {
    let mut r = tetra();
    r.vertices[1].tolerance = 1e-3;
    r.edges[0].tolerance = 4e-4;
    // The default zone's diameter, written with rounding: within the zone.
    r.vertices[2].tolerance = 2.000_000_000_1e-5;
    let o = opened(&r, Trust::Exact).unwrap();
    let v = o.body.vertex(o.index.vertices[1]).unwrap();
    let acc = v.accuracy().unwrap();
    assert_eq!(acc.basis, Basis::Stated);
    near(acc.acc.length().mm(), 5e-4, 0.0, "vertex accuracy");
    let e = o.body.edge(o.index.edges[0]).unwrap();
    near(
        e.accuracy().unwrap().acc.length().mm(),
        2e-4,
        0.0,
        "edge accuracy",
    );
    assert!(
        o.body
            .vertex(o.index.vertices[2])
            .unwrap()
            .accuracy()
            .is_none()
    );
    assert!(
        o.body
            .vertex(o.index.vertices[0])
            .unwrap()
            .accuracy()
            .is_none()
    );
    assert!(o.report.raised.is_empty());
}

/// The tetrahedron with vertex 3 (the apex) moved `by` along z, its edges left where they were.
fn apex_off(by: f64) -> record::Brep {
    let mut r = tetra();
    let apex = r
        .vertices
        .iter()
        .position(|v| v.point == [0., 0., 1.])
        .unwrap();
    r.vertices[apex].point[2] += by;
    r
}

#[test]
fn a_vertex_off_its_edges_is_refused_exactly_and_raised_once_by_a_heal() {
    let r = apex_off(3e-4);
    let e = opened(&r, Trust::Exact).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    assert!(
        matches!(
            e.cause,
            OpenCause::Finish(FinishCause::Geometry(
                GeometryCause::EdgeEndOffVertex { .. }
            ))
        ),
        "{e:?}"
    );
    assert!(matches!(e.site, Some(Site::Edge(_))), "{e:?}");

    let o = opened(&r, Trust::Heal).unwrap();
    assert_eq!(o.report.raised.len(), 1, "{:?}", o.report.raised);
    let raise = o.report.raised[0];
    let Entity::Vertex(v) = raise.entity else {
        panic!("{raise:?}")
    };
    let apex = o.index.vertex_of(v).unwrap();
    assert_eq!(r.vertices[apex as usize].point[2], 1.0 + 3e-4);
    near(raise.after.length().mm(), 3e-4, 1e-12, "raised to the gap");
    let rec = o.body.vertex(v).unwrap().accuracy().unwrap();
    assert_eq!(rec.basis, Basis::Measured);
    assert_eq!(
        o.report
            .warnings
            .iter()
            .map(|w| (w.entity, w.kind))
            .collect::<Vec<_>>(),
        vec![(raise.entity, WarningKind::AccuracyRaised)]
    );
    assert!(o.changes.is_empty() && o.stitched.is_none());
    near(measures(&o.body).0, 1.0 / 6.0, 1e-9, "volume");
}

#[test]
fn a_face_turned_against_its_neighbours_is_stitched_and_oriented_by_a_heal() {
    // The last face wound the other way: its normal points into the material and it has its
    // own copies of the edges its neighbours run the same way.
    let faces: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[2, 3, 0]];
    let r = faceted(
        &TETRA,
        &[&faces],
        vec![
            infinite(vec![0]),
            Region {
                shells: vec![0],
                void: false,
            },
        ],
    );
    // Its three edges used once each leave the shell open, though the record encloses a solid.
    let e = opened(&r, Trust::Exact).unwrap_err();
    assert!(
        matches!(
            e.cause,
            OpenCause::Build(BuildCause::Structure(StructureCause::ShellRegions {
                closed: false
            }))
        ),
        "{e:?}"
    );
    let o = opened(&r, Trust::Heal).unwrap();
    let s = o.stitched.as_ref().unwrap();
    assert!(!s.joined.is_empty(), "{s:?}");
    assert!(!o.changes.is_empty());
    let (v, a) = measures(&o.body);
    near(v, 1.0 / 6.0, 1e-12, "volume");
    near(a, TETRA_AREA, 1e-12, "area");
    // Every record face is still a face of the body.
    assert_eq!(o.body.faces().count(), 4);
}

#[test]
fn a_record_that_does_not_build_is_refused_with_its_site_at_either_trust() {
    let mut r = tetra();
    r.edges[0].vertices[1] = 99;
    for trust in [Trust::Exact, Trust::Heal] {
        let e = opened(&r, trust).unwrap_err();
        assert!(matches!(e.cause, OpenCause::Build(_)), "{e:?}");
        assert!(e.site.is_some());
    }
}

#[test]
fn opening_twice_gives_the_same_body() {
    let r = apex_off(3e-4);
    let a = opened(&r, Trust::Heal).unwrap();
    let b = opened(&r, Trust::Heal).unwrap();
    assert_eq!(a.report.raised, b.report.raised);
    assert_eq!(format!("{:?}", a.body), format!("{:?}", b.body));
}

/// The record of a solid cone of radius 1 at `z = 0` with its apex at `(0, 0, 1)`: the cylinder
/// record with its top circle and cap gone, its seam run to the apex and its wall a cone whose
/// form's top row is the apex. The wall's loop jumps from `(4, 1)` to `(0, 1)` along the apex
/// with no edge, as the pin writes a pole.
fn cone() -> record::Brep {
    let mut b = cylinder(1.0, 1.0);
    b.vertices[1].point = [0., 0., 1.];
    // Edge 0 is the bottom circle, 1 the seam, 2 the top circle.
    b.edges[1].curve = record::Curve::Line {
        start: [1., 0., 0.],
        end: [0., 0., 1.],
    };
    b.edges.truncate(2);
    b.faces.truncate(2);
    let wall = &mut b.faces[0];
    wall.surface = record::Surface::Cone {
        frame: frame([0., 0., 0.]),
        radius_at_origin: 1.0,
        half_angle: -std::f64::consts::FRAC_PI_4,
    };
    if let Some(record::Surface::RationalSpline { homogeneous, .. }) = &mut wall.nurbs {
        for row in homogeneous.iter_mut() {
            let w = row[1][3];
            row[1] = [0., 0., w, w];
        }
    }
    if let record::Loop::Edges { edges } = &mut wall.loops[0] {
        edges.remove(2);
    }
    if let record::Shell::Faces { faces, .. } = &mut b.shells[0] {
        faces.truncate(2);
    }
    list_uses(&mut b);
    b
}

#[test]
fn an_apex_the_record_passes_with_no_edge_is_a_collapsed_edge() {
    let o = opened(&cone(), Trust::Exact).unwrap();
    assert!(o.report.raised.is_empty());
    // The seam and the circle, and the edge the build adds at the apex.
    assert_eq!(o.body.edges().len(), 3);
    let (v, _) = measures(&o.body);
    near(v, std::f64::consts::PI / 3.0, 1e-9, "volume");
}
