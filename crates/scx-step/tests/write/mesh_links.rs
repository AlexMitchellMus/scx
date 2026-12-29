// Written for solidcorex. Apache-2.0.
//! #2346. Selection probes, not a claim that the enclosing model passes every WHERE rule.
//! The public AP242 MIM long forms give these attributes in all four editions:
//! TESSELLATED_FACE.geometric_link : OPTIONAL face_or_surface;
//! TESSELLATED_EDGE.geometric_link : OPTIONAL edge_or_curve;
//!
//! E1 (v1.36) and E2 (v1.101):
//! TYPE face_or_surface = SELECT (face, surface); END_TYPE;
//! TYPE edge_or_curve = SELECT (curve, edge); END_TYPE;
//! <https://www.mbx-if.org/home/wp-content/uploads/2024/07/ap242_is_mim_lf_v1.36.zip>
//! <https://www.mbx-if.org/home/wp-content/uploads/2024/07/ap242ed2_mim_lf_v1.101.zip>
//!
//! E3 (v1.152) and E4 (ISO/TS 10303-442 ed. 7):
//! TYPE face_or_surface = SELECT (face_surface, surface); END_TYPE;
//! TYPE edge_or_curve = SELECT (curve, edge_curve); END_TYPE;
//! <https://www.mbx-if.org/home/wp-content/uploads/2024/07/ap242ed3_mim_lf_v1.152.zip>
//! <https://standards.iso.org/iso/ts/10303/-442/ed-7/tech/express/mim_lf.exp>
//! ADVANCED_FACE is a FACE_SURFACE. A PLANE is a SURFACE and a LINE a CURVE.

use super::*;
use scx_brep::EdgeId;
use scx_p21::protocol::{Ap242Edition as Edition, Protocol, of_exchange};
use scx_step::write::{
    FileNames, Mesh, MeshCause, MeshEdge, MeshLinkIssue, MeshLinkProblem as Problem, MeshLinks,
    UnresolvedMeshLink, plan, write_files,
};
use std::collections::BTreeSet;

const EDITIONS: [(Edition, u8); 4] = [
    (Edition::First, 1),
    (Edition::Second, 3),
    (Edition::Third, 4),
    (Edition::Fourth, 7),
];

fn read_mesh(ex: &Exchange, edges: bool) -> Import {
    let mut opts = ReadOptions::default();
    if edges {
        opts.tessellated_edges = scx_step::tessellated::MeshEdges::IncludeBoundaries;
    }
    run(|cx| import(ex, &opts, cx)).unwrap()
}

// One 8 by 6 sheet, its lower edge and the geometry of each. Keep the numbers
// far from those the writer will allocate. #83 and #84 probe the SELECT alone.
fn source(version: u8, outer: &str, face: &str, edge: &str) -> Exchange {
    let text = format!("ISO-10303-21;
HEADER;FILE_DESCRIPTION(('links'),'2;1');FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 {version} 1 4 }}'));
ENDSEC;DATA;
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#3))REPRESENTATION_CONTEXT('',''));
#3=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#10=TESSELLATED_SHAPE_REPRESENTATION('',(#11),#2);
#11={outer};
#12=COORDINATES_LIST('',4,((0.,0.,0.),(8.,0.,0.),(8.,6.,0.),(0.,6.,0.)));
#13=TRIANGULATED_FACE('sheet',#12,4,(),{face},(),((1,2,3),(1,3,4)));
#14=TESSELLATED_EDGE('rim',#12,{edge},(1,2));
#15=TESSELLATED_EDGE('unlinked',#12,$,(2,3));
#16=TESSELLATED_EDGE('other',#12,#90005,(3,4));
#17=TESSELLATED_EDGE('wrong',#12,#71,(4,1));
#18=TESSELLATED_EDGE('missing',#12,#99999,(1,2));
#71=CARTESIAN_POINT('',(0.,0.,0.));
#72=CARTESIAN_POINT('',(8.,0.,0.));
#73=DIRECTION('',(1.,0.,0.));
#74=DIRECTION('',(0.,0.,1.));
#75=VECTOR('',#73,1.);
#76=AXIS2_PLACEMENT_3D('',#71,#74,#73);
#77=VERTEX_POINT('',#71);
#78=VERTEX_POINT('',#72);
#83=FACE('',());
#84=EDGE('',#77,#78);
#90001=FACE_SURFACE('',(),#90003,.T.);
#90002=EDGE_CURVE('',#77,#78,#90004,.T.);
#90003=PLANE('',#76);
#90004=LINE('',#71,#75);
#90005=EDGE_CURVE('',#77,#78,#90004,.T.);
#90006=ADVANCED_FACE('',(),#90003,.T.);
ENDSEC;END-ISO-10303-21;");
    parse(&text).unwrap().exchange
}

const MIXED: &str = "TESSELLATED_GEOMETRIC_SET('sheet',(#13,#14,#15))";

fn sheet() -> (Brep, FaceId, EdgeId) {
    let b = run(|cx| scx_make::sheet(&[rectangle(0., 0., 8., 6.)], &at([0.; 3]), cx))
        .unwrap()
        .body;
    let face = b.faces().next().unwrap().id();
    let edge = b
        .edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&id| b.vertex(id).unwrap().point().y == 0.)
        })
        .unwrap()
        .id();
    (b, face, edge)
}

fn issue(item: u64, target: u64, problem: Problem) -> MeshLinkIssue {
    MeshLinkIssue {
        link: UnresolvedMeshLink { item, target },
        problem,
    }
}

#[test]
fn topology_and_geometry_keep_distinct_targets_in_all_sixteen_pairs() {
    let (b, f, e) = sheet();
    let other = block([10., 0., 0.], [1.; 3]);
    let bodies = [Body::new("other", &other), Body::new("S", &b)];
    let mut links = MeshLinks::default();
    links.add_face(90001, 1, f);
    links.add_face(90006, 1, f);
    links.add_edge(90002, 1, e);
    links.add_plane(90003, 1, f);
    links.add_line(90004, 1, e);
    for (from, version) in EDITIONS {
        for (face, edge, geometry) in [
            ("#90001", "#90002", false),
            ("#90006", "#90002", false),
            ("#90003", "#90004", true),
        ] {
            let input = source(version, MIXED, face, edge);
            assert_eq!(of_exchange(&input).protocol, Protocol::Ap242(Some(from)));
            let first = read_mesh(&input, false);
            let src = &first.meshes[0];
            assert_eq!(src.mesh.as_ref().unwrap().curves.len(), 2);
            for (to, _) in EDITIONS {
                let mut m = Mesh::of_import_for_edition(src, 0, &links, &input, to).unwrap();
                assert!(m.unresolved_links().is_empty());
                assert_eq!(m.body, Some(1));
                m.colour = Some(Colour::opaque([0., 0., 1.]).unwrap());
                let opts = WriteOptions::default()
                    .without_validation()
                    .in_edition(to)
                    .with_meshes([m])
                    .refusing_unwritable();
                let w = run(|cx| write_bodies("P", &bodies, &opts, cx)).unwrap();
                assert_eq!(w.edition, to);
                assert!(w.omitted.is_empty());
                let face_id = w.faces[0][1].iter().find(|p| p.0 == f).unwrap().1;
                let edge_id = w.edges[0][1].iter().find(|p| p.0 == e).unwrap().1;
                let file = w.into_parts().0;
                let ex = parse(&file.text).unwrap().exchange;
                assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(to)));
                let face_geometry = rid(&get(&ex, face_id).params()[2]);
                let edge_geometry = rid(&get(&ex, edge_id).params()[3]);
                let (want_face, want_edge) = if geometry {
                    assert_eq!(get(&ex, face_geometry).name(), "PLANE");
                    assert_eq!(get(&ex, edge_geometry).name(), "LINE");
                    (face_geometry, edge_geometry)
                } else {
                    assert_eq!(get(&ex, face_id).name(), "ADVANCED_FACE");
                    assert_eq!(get(&ex, edge_id).name(), "EDGE_CURVE");
                    (face_id, edge_id)
                };
                assert!(want_face < 90000 && want_edge < 90000);
                let again = read_mesh(&ex, true);
                let got = &again.meshes[0];
                assert_eq!(got.link, None);
                assert_eq!(got.style.as_ref().unwrap().colour, [0., 0., 1.]);
                let mesh = got.mesh.as_ref().unwrap();
                assert_eq!(
                    (mesh.faces.len(), mesh.triangles.len(), mesh.curves.len()),
                    (1, 2, 2)
                );
                assert_eq!(mesh.faces[0].link, Some(want_face));
                assert_eq!(mesh.curves[0].link, Some(want_edge));
                assert_eq!(mesh.curves[1].link, None);
                assert_eq!(rid(&get(&ex, mesh.faces[0].entity).params()[4]), want_face);
                assert_eq!(rid(&get(&ex, mesh.curves[0].entity).params()[2]), want_edge);
                assert_eq!(get(&ex, mesh.curves[1].entity).params()[2], Param::Unset);
                let points: Vec<_> = mesh.curves[0]
                    .points
                    .iter()
                    .map(|&i| mesh.positions[i as usize].to_array())
                    .collect();
                assert_eq!(points, [[0., 0., 0.], [8., 0., 0.]]);
            }
        }
    }
}

#[test]
fn a_wider_destination_never_repairs_an_invalid_source() {
    let (b, f, e) = sheet();
    let mut chosen = MeshLinks::default();
    chosen.add_face(83, 0, f);
    chosen.add_edge(84, 0, e);
    for (from, version) in EDITIONS {
        let ex = source(version, MIXED, "#83", "#84");
        let imp = read_mesh(&ex, false);
        let src = &imp.meshes[0];
        for (to, _) in EDITIONS {
            let convert =
                |map: &MeshLinks| Mesh::of_import_for_edition(src, 0, map, &ex, to).unwrap();
            let empty = convert(&MeshLinks::default());
            let why = match (from, to) {
                (Edition::Third | Edition::Fourth, _) => Problem::InvalidSource,
                (_, Edition::Third | Edition::Fourth) => Problem::Narrowed,
                _ => Problem::Unmapped,
            };
            let lost = [issue(13, 83, why), issue(14, 84, why)];
            assert_eq!(empty.unresolved_links(), lost, "{from:?} to {to:?}");
            let m = convert(&chosen);
            if matches!(from, Edition::First | Edition::Second) {
                assert!(m.unresolved_links().is_empty());
                assert_eq!((m.faces[0].face, m.edges[0].edge), (Some(f), Some(e)));
            } else {
                assert_eq!(m.unresolved_links(), lost);
                assert_eq!((m.faces[0].face, m.edges[0].edge), (None, None));
            }
            let opts = WriteOptions::default().in_edition(to).with_meshes([m]);
            let bodies = [Body::new("sheet", &b)];
            let w = run(|cx| write_bodies("P", &bodies, &opts, cx)).unwrap();
            let text = w.into_parts().0.text;
            let file = parse(&text).unwrap().exchange;
            let again = read_mesh(&file, true);
            let got = again.meshes[0].mesh.as_ref().unwrap();
            let kind = |id: Option<u64>| id.map(|id| get(&file, id).name());
            let expected = matches!(from, Edition::First | Edition::Second);
            assert_eq!(kind(got.faces[0].link), expected.then_some("ADVANCED_FACE"));
            assert_eq!(kind(got.curves[0].link), expected.then_some("EDGE_CURVE"));
        }
    }
}

#[test]
fn a_point_is_never_an_arm_and_unset_stays_absent_in_every_pair() {
    let links = MeshLinks::default();
    for (_, version) in EDITIONS {
        for target in ["#71", "$"] {
            let input = source(version, MIXED, target, target);
            let imp = read_mesh(&input, false);
            let invalid = [
                issue(13, 71, Problem::InvalidSource),
                issue(14, 71, Problem::InvalidSource),
            ];
            let lost = if target == "$" { &[][..] } else { &invalid[..] };
            for (to, _) in EDITIONS {
                let mesh =
                    Mesh::of_import_for_edition(&imp.meshes[0], 0, &links, &input, to).unwrap();
                assert_eq!(mesh.unresolved_links(), lost);
                assert_eq!((mesh.faces[0].face, mesh.faces[0].plane), (None, None));
                assert_eq!((mesh.edges[0].edge, mesh.edges[0].line), (None, None));
            }
        }
    }
}

#[test]
fn the_plan_and_the_file_list_every_failure_and_strict_refuses() {
    let ex = source(
        4,
        "TESSELLATED_GEOMETRIC_SET('',(#13,#14,#15,#16,#17,#18))",
        "#90003",
        "#90002",
    );
    let imp = read_mesh(&ex, false);
    let src = &imp.meshes[0];
    let (b, f, e) = sheet();
    let other = b.edges().find(|edge| edge.id() != e).unwrap().id();
    let mut links = MeshLinks::default();
    links.add_face(90003, 0, f); // a plane cannot silently become a face
    links.add_edge(90002, 0, e);
    links.add_edge(90002, 0, other);
    links.add_edge(71, 0, e); // a point is never an edge
    links.add_edge(99999, 0, e); // a map is no proof that an entity exists
    let m = Mesh::of_import_for_edition(src, 0, &links, &ex, Edition::First).unwrap();
    let lost = [
        issue(13, 90003, Problem::WrongKind),
        issue(14, 90002, Problem::Ambiguous),
        issue(16, 90005, Problem::Unmapped),
        issue(17, 71, Problem::InvalidSource),
        issue(18, 99999, Problem::MissingTarget),
    ];
    assert_eq!(m.unresolved_links(), lost);
    assert_eq!(m.edges.len(), 5);
    let bodies = [Body::new("sheet", &b)];
    let opts = WriteOptions::default()
        .without_validation()
        .in_edition(Edition::First)
        .with_meshes([m]);
    let parts = [Part {
        name: "P",
        bodies: bodies.to_vec(),
        ..Part::default()
    }];
    let want = lost.map(|issue| (0, Omitted::UnresolvedMeshLink { mesh: 0, issue }));
    let planned = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, want);
    let w = run(|cx| write_bodies("P", &bodies, &opts, cx)).unwrap();
    assert_eq!(w.omitted, want);
    let file = parse(&w.into_parts().0.text).unwrap().exchange;
    let read = read_mesh(&file, true);
    let got = read.meshes[0].mesh.as_ref().unwrap();
    assert_eq!((got.faces.len(), got.curves.len()), (1, 5));
    assert_eq!(got.faces[0].link, None);
    assert!(got.curves.iter().all(|edge| edge.link.is_none()));
    let strict = opts.refusing_unwritable();
    let err = WriteError::Mesh {
        mesh: 0,
        cause: MeshCause::Unresolved(lost[0]),
    };
    assert_eq!(run(|cx| plan(&parts, 0, &strict, cx)).unwrap_err(), err);
    assert_eq!(
        run(|cx| write_bodies("P", &bodies, &strict, cx)).unwrap_err(),
        err
    );
}

#[test]
fn wires_keep_edges_without_inventing_triangles_or_an_outer_link() {
    let ex = source(7, "TESSELLATED_WIRE('wire',(#14,#15),$)", "$", "#90004");
    let imp = read_mesh(&ex, false);
    let src = &imp.meshes[0];
    assert!(Mesh::of_import(src, 0).is_none());
    let (b, _, e) = sheet();
    let mut links = MeshLinks::default();
    links.add_edge(90004, 0, e);
    let convert = |links: &MeshLinks| {
        Mesh::of_import_for_edition(src, 0, links, &ex, Edition::Second).unwrap()
    };
    assert_eq!(
        convert(&links).unresolved_links(),
        [issue(14, 90004, Problem::WrongKind)]
    );
    let mut lines = MeshLinks::default();
    lines.add_line(90004, 0, e);
    let m = convert(&lines);
    assert!(m.unresolved_links().is_empty());
    assert!(m.faces.is_empty());
    let opts = WriteOptions::default()
        .in_edition(Edition::Second)
        .with_meshes([m])
        .refusing_unwritable();
    let w = run(|cx| write_bodies("P", &[Body::new("S", &b)], &opts, cx)).unwrap();
    assert!(w.mesh_validation.is_empty());
    let wire = w.meshes[0].1;
    let out = parse(&w.into_parts().0.text).unwrap().exchange;
    assert_eq!(get(&out, wire).name(), "TESSELLATED_WIRE");
    assert_eq!(get(&out, wire).params()[2], Param::Unset);
    let again = read_mesh(&out, false);
    let got = again.meshes[0].mesh.as_ref().unwrap();
    assert!(got.triangles.is_empty());
    assert_eq!(got.curves.len(), 2);
    assert_eq!(get(&out, got.curves[0].link.unwrap()).name(), "LINE");
    assert_eq!(got.curves[1].link, None);
}

#[test]
fn staged_shell_reads_keep_the_same_boundary_links_as_import() {
    use scx_step::tessellated::{self, MeshEdges};

    let ex = source(
        3,
        "TESSELLATED_SHELL('sheet',(#13,#14,#15),$)",
        "$",
        "#90002",
    );
    let (doc, stop) = (Document::default(), Stop::new());
    let mut opts = ReadOptions::default();
    opts.tessellated_edges = MeshEdges::IncludeBoundaries;
    let listed = read(&ex, &opts).unwrap().meshes;
    let staged = tessellated::read_with_options(&ex, &listed, &opts, &doc, &stop);
    assert_eq!(staged, read_mesh(&ex, true).meshes);
    let curves = &staged[0].mesh.as_ref().unwrap().curves;
    assert_eq!(curves.len(), 2);
    assert_eq!((curves[0].link, curves[1].link), (Some(90002), None));
    let default = tessellated::read(&ex, &listed, &doc, &stop);
    assert_eq!(default, read_mesh(&ex, false).meshes);
    assert!(default[0].mesh.as_ref().unwrap().curves.is_empty());
}

#[test]
fn a_caller_can_write_an_unlinked_wire_without_importing_one() {
    let points = vec![Point3::new(0., 0., 0.), Point3::new(8., 0., 0.)];
    let mut mesh = Mesh::new("wire", points, Vec::new());
    let edge = MeshEdge::new(vec![0, 1]);
    assert_eq!((edge.edge, edge.line), (None, None));
    mesh.edges.push(edge);
    let opts = WriteOptions::default().with_meshes([mesh]);
    let w = run(|cx| write_bodies("P", &[], &opts, cx)).unwrap();
    let wire = w.meshes[0].1;
    let out = parse(&w.into_parts().0.text).unwrap().exchange;
    assert_eq!(get(&out, wire).name(), "TESSELLATED_WIRE");
    let imp = read_mesh(&out, false);
    let curves = &imp.meshes[0].mesh.as_ref().unwrap().curves;
    assert_eq!(curves.len(), 1);
    assert_eq!(curves[0].points, [0, 1]);
    assert_eq!(curves[0].link, None);
}

/// A stop that is set already is the answer of every public call, not the fault in a strip.
#[test]
fn a_stop_ends_the_check_of_a_wire() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let body = block([0.; 3], [8., 6., 5.]);
    let points = vec![Point3::new(0., 0., 0.), Point3::new(8., 0., 0.)];
    let mut mesh = Mesh::new("wire", points, Vec::new());
    mesh.body = Some(0);
    mesh.edges.push(MeshEdge::new(vec![0, 1, 2]));
    let opts = WriteOptions::default().with_meshes([mesh]);
    let parts = [Part {
        bodies: vec![Body::new("S", &body)],
        ..Part::default()
    }];
    let names = FileNames::of_parts("wire.stp", &parts);
    for set in [false, true] {
        if set {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for err in [
            write(&parts, 0, &opts, &mut cx).unwrap_err(),
            plan(&parts, 0, &opts, &mut cx).unwrap_err(),
            write_files(&parts, 0, &names, &opts, &mut cx).unwrap_err(),
        ] {
            let cause = MeshCause::Index;
            let expected = if set {
                WriteError::Cancelled
            } else {
                WriteError::Mesh { mesh: 0, cause }
            };
            assert_eq!(err, expected);
        }
    }
}

#[test]
fn only_the_sphere_named_by_the_mesh_keeps_its_seam() {
    let other = ball(&at([30., 0., 0.]), 5.);
    for x in [[1., 0., 0.], [0., 1., 0.]] {
        let f = frame([0.; 3], [0., 0., 1.], x);
        let sphere = ball(&f, 5.);
        let seam = sphere
            .edges()
            .find(|e| e.ends()[0] != e.ends()[1])
            .unwrap()
            .id();
        let points = vec![
            Point3::new(0., 0., -5.),
            f.origin() + *f.x() * 5.,
            Point3::new(0., 0., 5.),
        ];
        let mut mesh = Mesh::new("meridian", points, Vec::new());
        mesh.body = Some(1);
        let mut edge = MeshEdge::new(vec![0, 1, 2]);
        edge.edge = Some(seam);
        mesh.edges.push(edge);
        let bodies = [Body::new("other", &other), Body::new("linked", &sphere)];
        let parts = [Part {
            name: "P",
            bodies: bodies.to_vec(),
            ..Part::default()
        }];
        let opts = WriteOptions::default()
            .without_validation()
            .with_meshes([mesh]);
        assert!(
            run(|cx| plan(&parts, 0, &opts, cx))
                .unwrap()
                .omitted
                .is_empty()
        );
        let w = run(|cx| write_bodies("P", &bodies, &opts, cx)).unwrap();
        assert!(w.edges[0][0].is_empty());
        let target = w.edges[0][1].iter().find(|p| p.0 == seam).unwrap().1;
        let out = parse(&w.into_parts().0.text).unwrap().exchange;
        assert_eq!(get(&out, target).name(), "EDGE_CURVE");
        let imp = read_mesh(&out, false);
        assert_eq!(
            imp.meshes[0].mesh.as_ref().unwrap().curves[0].link,
            Some(target)
        );
    }
}

#[test]
fn a_skipped_boundary_is_different_from_an_unlinked_edge() {
    let ex = source(
        3,
        "TESSELLATED_SHELL('sheet',(#13,#14,#15),$)",
        "$",
        "#90002",
    );
    let (_, _, e) = sheet();
    let mut links = MeshLinks::default();
    links.add_edge(90002, 0, e);
    links.add_edge(90002, 0, e);
    for edges in [false, true] {
        let imp = read_mesh(&ex, edges);
        let m =
            Mesh::of_import_for_edition(&imp.meshes[0], 0, &links, &ex, Edition::Fourth).unwrap();
        assert_eq!(m.faces[0].face, None);
        if edges {
            assert_eq!(m.edges.len(), 2);
            assert_eq!((m.edges[0].edge, m.edges[1].edge), (Some(e), None));
            assert!(m.unresolved_links().is_empty());
        } else {
            assert!(m.edges.is_empty());
            assert_eq!(
                m.unresolved_links(),
                [issue(14, 90002, Problem::SkippedEdge)]
            );
        }
    }
    let unknown = source(99, MIXED, "$", "#90002");
    let imp = read_mesh(&unknown, false);
    let m =
        Mesh::of_import_for_edition(&imp.meshes[0], 0, &links, &unknown, Edition::First).unwrap();
    assert_eq!(
        m.unresolved_links(),
        [issue(14, 90002, Problem::UnknownEdition)]
    );
}

#[test]
fn the_built_edges_supply_the_map_on_the_next_save() {
    // Following the SELECT probes, make the second source a complete file:
    // its face and edge are the ones the reader actually built on this sheet.
    let input = source(3, MIXED, "#90001", "#90002");
    let (b, f, e) = sheet();
    let mut links = MeshLinks::default();
    links.add_face(90001, 0, f);
    links.add_edge(90002, 0, e);
    let first = read_mesh(&input, false);
    let m =
        Mesh::of_import_for_edition(&first.meshes[0], 0, &links, &input, Edition::Third).unwrap();
    let opts = WriteOptions::default()
        .in_edition(Edition::Third)
        .with_meshes([m]);
    let w = run(|cx| write_bodies("P", &[Body::new("S", &b)], &opts, cx)).unwrap();
    let file = w.into_parts().0;
    let (ex, imp) = read_back(&file.text);
    let built = &imp.built[0];
    let src = &imp.meshes[0];
    let old = src.mesh.as_ref().unwrap();
    assert_eq!(old.curves.len(), 2);
    let edge_number = old.curves[0].link.unwrap();
    let face_number = old.faces[0].link.unwrap();
    let mut mapped = MeshLinks::default();
    for &(entity, face) in &built.faces {
        mapped.add_face(entity, 1, face);
    }
    for &(entity, edge) in &built.edges {
        mapped.add_edge(entity, 1, edge);
    }
    let mut mesh = Mesh::of_import_for_edition(src, 0, &mapped, &ex, Edition::First).unwrap();
    assert!(mesh.unresolved_links().is_empty());
    let face = built.faces.iter().find(|p| p.0 == face_number).unwrap().1;
    let edge = built.edges.iter().find(|p| p.0 == edge_number).unwrap().1;
    assert_eq!(
        (mesh.faces[0].face, mesh.edges[0].edge),
        (Some(face), Some(edge))
    );
    mesh.colour = Some(Colour::opaque([1., 0., 0.]).unwrap());
    let other = block([10., 0., 0.], [1.; 3]);
    let bodies = [Body::new("other", &other), Body::new("S", &built.body)];
    let opts = WriteOptions::default()
        .in_edition(Edition::First)
        .with_meshes([mesh]);
    let w = run(|cx| write_bodies("P", &bodies, &opts, cx)).unwrap();
    let new_edge = w.edges[0][1].iter().find(|p| p.0 == edge).unwrap().1;
    let new_face = w.faces[0][1].iter().find(|p| p.0 == face).unwrap().1;
    assert_ne!(edge_number, new_edge);
    assert_ne!(face_number, new_face);
    let (_, back) = read_back(&w.into_parts().0.text);
    let got = &back.meshes[0];
    assert_eq!(got.style.as_ref().unwrap().colour, [1., 0., 0.]);
    let mesh = got.mesh.as_ref().unwrap();
    assert_eq!(mesh.faces[0].link, Some(new_face));
    assert_eq!(mesh.curves[0].link, Some(new_edge));
    assert_eq!(mesh.curves[1].link, None);
}

#[test]
fn edge_owners_and_strip_indices_are_checked_before_writing() {
    let ex = source(4, MIXED, "#90001", "#90002");
    let imp = read_mesh(&ex, false);
    let (b, f, e) = sheet();
    let convert = |links: &MeshLinks| {
        Mesh::of_import_for_edition(&imp.meshes[0], 0, links, &ex, Edition::Fourth).unwrap()
    };
    let mut two = MeshLinks::default();
    two.add_face(90001, 0, f);
    two.add_edge(90002, 1, e);
    let m = convert(&two);
    assert_eq!(m.body, None);
    assert_eq!(
        m.unresolved_links(),
        [
            issue(13, 90001, Problem::Owner),
            issue(14, 90002, Problem::Owner)
        ]
    );
    let mut one = MeshLinks::default();
    one.add_face(90001, 0, f);
    one.add_edge(90002, 0, e);
    let ok = convert(&one);
    let refuse = |m| {
        let opts = WriteOptions::default().with_meshes([m]);
        run(|cx| write_bodies("P", &[Body::new("S", &b)], &opts, cx)).unwrap_err()
    };
    let mut bad = ok.clone();
    bad.edges[0].line = Some(e);
    assert_eq!(
        refuse(bad),
        WriteError::Mesh {
            mesh: 0,
            cause: MeshCause::TwoTargets
        }
    );
    let mut bad = ok.clone();
    bad.edges[0].points[0] = u32::MAX;
    assert_eq!(
        refuse(bad),
        WriteError::Mesh {
            mesh: 0,
            cause: MeshCause::Index
        }
    );
    let mut bad = ok;
    bad.edges[0].points.truncate(1);
    assert_eq!(
        refuse(bad),
        WriteError::Mesh {
            mesh: 0,
            cause: MeshCause::Empty
        }
    );
}

#[test]
fn one_edge_written_for_two_solids_does_not_pick_the_first_sector() {
    // Two blocks share the bottom edge of the source sheet along x.
    let a = block([0., 0., 0.], [8., 1., 1.]);
    let b = block([0., -1., -1.], [8., 1., 1.]);
    let both = run(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let shared = both.edges().find(|e| e.fins().len() == 4).unwrap().id();
    let ex = source(3, "TESSELLATED_WIRE('wire',(#14),$)", "$", "#90002");
    let imp = read_mesh(&ex, false);
    let mut links = MeshLinks::default();
    links.add_edge(90002, 0, shared);
    let mesh =
        Mesh::of_import_for_edition(&imp.meshes[0], 0, &links, &ex, Edition::Fourth).unwrap();
    assert!(mesh.unresolved_links().is_empty());
    let opts = WriteOptions::default()
        .in_edition(Edition::Fourth)
        .with_meshes([mesh]);
    let error = run(|cx| write_bodies("P", &[Body::new("two", &both)], &opts, cx)).unwrap_err();
    assert_eq!(
        error,
        WriteError::Mesh {
            mesh: 0,
            cause: MeshCause::AmbiguousEdge {
                at: scx_brep::Entity::Edge(shared)
            },
        }
    );

    let ex = source(3, "TESSELLATED_WIRE('wire',(#14),$)", "$", "#90004");
    let imp = read_mesh(&ex, false);
    let mut links = MeshLinks::default();
    links.add_line(90004, 0, shared);
    let mesh =
        Mesh::of_import_for_edition(&imp.meshes[0], 0, &links, &ex, Edition::Fourth).unwrap();
    assert!(mesh.unresolved_links().is_empty());
    let opts = WriteOptions::default()
        .in_edition(Edition::Fourth)
        .with_meshes([mesh]);
    let bodies = [Body::new("two", &both)];
    let parts = [Part {
        name: "P",
        bodies: bodies.to_vec(),
        ..Part::default()
    }];
    run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    let w = run(|cx| write_bodies("P", &bodies, &opts, cx)).unwrap();
    let sectors: Vec<_> = w.edges[0][0]
        .iter()
        .filter(|p| p.0 == shared)
        .map(|p| p.1)
        .collect();
    assert_eq!(sectors.len(), 2);
    assert_ne!(sectors[0], sectors[1]);
    let out = parse(&w.into_parts().0.text).unwrap().exchange;
    let line = rid(&get(&out, sectors[0]).params()[3]);
    assert_eq!(rid(&get(&out, sectors[1]).params()[3]), line);
    assert_eq!(get(&out, line).name(), "LINE");
    let imp = read_mesh(&out, false);
    assert_eq!(
        imp.meshes[0].mesh.as_ref().unwrap().curves[0].link,
        Some(line)
    );
}

/// The mesh in `text` has one face of two triangles and its four sides. Each is tied to what is
/// where it is: the face to the exact face with its corners, each side to the exact edge between
/// its ends.
fn tied_in_place(text: &str, edition: Edition) {
    let ex = parse(text).unwrap().exchange;
    assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
    let imp = read_mesh(&ex, true);
    let [built] = imp.built.as_slice() else {
        panic!("{:?}", imp.unbuilt);
    };
    let [imported] = imp.meshes.as_slice() else {
        panic!("one mesh")
    };
    assert_eq!(imported.style.as_ref().unwrap().colour, [0., 0., 1.]);
    let mesh = imported.mesh.as_ref().unwrap();
    let vertex = |id| built.body.vertex(id).unwrap().point();
    let near = |a: Point3, b: Point3| (a - b).length() < 1e-9;
    let [face] = mesh.faces.as_slice() else {
        panic!("one face")
    };
    let link = face.link.unwrap();
    assert_eq!(get(&ex, link).name(), "ADVANCED_FACE");
    let exact = built.faces.iter().find(|f| f.0 == link).unwrap().1;
    let uses = built.body.face(exact).unwrap();
    let mut sides = BTreeSet::new();
    for l in uses.loops() {
        sides.extend(l.uses().map(|u| u.edge().id()));
    }
    assert_eq!((sides.len(), mesh.curves.len()), (4, 4));
    for side in &mesh.curves {
        let link = side.link.unwrap();
        assert_eq!(get(&ex, link).name(), "EDGE_CURVE");
        let edge = built.edges.iter().find(|e| e.0 == link).unwrap().1;
        assert!(sides.remove(&edge), "a side of the face, once");
        let [a, b] = [0, 1].map(|k| mesh.positions[side.points[k] as usize]);
        let ends = built.body.edge(edge).unwrap().ends();
        let [p, q] = [0, 1].map(|k| vertex(ends[k]));
        assert!(near(a, p) && near(b, q) || near(a, q) && near(b, p));
    }
}

/// A part used twice, its file in inches, taken to another edition with the links of its mesh: in
/// one file and with a file for each part.
#[test]
fn the_links_of_a_placed_part_in_inches_hold_in_another_edition() {
    fn twice<'a>(body: &'a Brep, other: &'a Brep) -> [Part<'a>; 3] {
        let place = |part, x| Child::new(part, at([x, 0., 0.]));
        let part = |name, body| Part {
            name,
            bodies: vec![Body::new(name, body)],
            ..Part::default()
        };
        let top = Part {
            name: "Top",
            children: vec![place(2, 0.), place(2, 500.), place(1, 900.)],
            ..Part::default()
        };
        [top, part("Other", other), part("Block", body)]
    }
    let size = [8., 6., 2.];
    let b = block([0.; 3], size);
    let other = block([0.; 3], [1.; 3]);
    let corners = [[0., 0.], [8., 0.], [8., 6.], [0., 6.]].map(|[x, y]| Point3::new(x, y, 2.));
    let between = |a: Point3, c: Point3| {
        let has = |e: &EdgeId, p| {
            let ends = b.edge(*e).unwrap().ends();
            ends.iter().any(|&v| b.vertex(v).unwrap().point() == p)
        };
        let mut all = b.edges().map(|e| e.id());
        all.find(|e| has(e, a) && has(e, c)).unwrap()
    };
    let top = b.faces().find(|f| {
        let mut uses = f.loops().flat_map(scx_brep::Loop::uses);
        uses.all(|u| {
            let ends = u.edge().ends();
            ends.iter().all(|&v| b.vertex(v).unwrap().point().z == 2.)
        })
    });
    let mut face = scx_step::write::MeshFace::new(vec![[0, 1, 2], [0, 2, 3]]);
    face.face = Some(top.unwrap().id());
    let mut mesh = Mesh::new("top", corners.to_vec(), vec![face]);
    (mesh.part, mesh.body) = (2, Some(0));
    mesh.colour = Some(Colour::opaque([1., 0., 0.]).unwrap());
    for k in 0..4 {
        let next = (k + 1) % 4;
        let mut side = MeshEdge::new(vec![k as u32, next as u32]);
        side.edge = Some(between(corners[k], corners[next]));
        mesh.edges.push(side);
    }
    for (from, to) in [
        (Edition::First, Edition::Fourth),
        (Edition::Fourth, Edition::First),
    ] {
        let opts = WriteOptions::default()
            .in_edition(from)
            .with_meshes([mesh.clone()])
            .refusing_unwritable();
        let w = run(|cx| write(&twice(&b, &other), 0, &opts, cx)).unwrap();
        let text = ball_rims::in_inches(&w.into_parts().0.text);
        let ex = parse(&text).unwrap().exchange;
        let imp = read_mesh(&ex, true);
        // The block is the greater one.
        let volume = |k: usize| measure(&imp.built[k].body).0;
        let (own, small) = if volume(0) > volume(1) {
            (0, 1)
        } else {
            (1, 0)
        };
        close(volume(own), 96. * 25.4 * 25.4 * 25.4, 1e-6);
        let built = &imp.built[own];
        let mut links = MeshLinks::default();
        for &(entity, face) in &built.faces {
            links.add_face(entity, 0, face);
        }
        for &(entity, edge) in &built.edges {
            links.add_edge(entity, 0, edge);
        }
        let convert = |links: &MeshLinks| {
            let mut m = Mesh::of_import_for_edition(&imp.meshes[0], 2, links, &ex, to).unwrap();
            m.colour = Some(Colour::opaque([0., 0., 1.]).unwrap());
            m
        };
        let parts = twice(&built.body, &imp.built[small].body);
        let m = convert(&links);
        assert!(m.unresolved_links().is_empty());
        let opts = WriteOptions::default()
            .in_edition(to)
            .with_meshes([m])
            .refusing_unwritable();
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert!(w.omitted.is_empty());
        let text = w.into_parts().0.text;
        let whole = read_mesh(&parse(&text).unwrap().exchange, true);
        assert_eq!(
            whole
                .read
                .products
                .placements_of_mesh(whole.meshes[0].entity)
                .count(),
            2
        );
        let names = FileNames::of_parts("top.stp", &parts);
        let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
        assert!(files.structure.omitted.is_empty());
        let block = files.parts.iter().find(|p| p.part == 2).unwrap();
        assert!(block.written.omitted.is_empty());
        tied_in_place(&block.written.clone().into_parts().0.text, to);
        let alone = [
            Part {
                children: vec![Child::new(1, at([500., 0., 0.]))],
                name: "Top",
                ..Part::default()
            },
            parts[2].clone(),
        ];
        let mut m = convert(&links);
        m.part = 1;
        let one = WriteOptions::default().in_edition(to).with_meshes([m]);
        let w = run(|cx| write(&alone, 0, &one, cx)).unwrap();
        assert!(w.omitted.is_empty());
        tied_in_place(&w.into_parts().0.text, to);

        // A link that is lost is told by the mesh, in whichever file it is.
        let (gone, _) = built
            .edges
            .iter()
            .find(|e| {
                let curves = &imp.meshes[0].mesh.as_ref().unwrap().curves;
                curves[0].link == Some(e.0)
            })
            .unwrap();
        let mut fewer = MeshLinks::default();
        for &(entity, face) in &built.faces {
            fewer.add_face(entity, 0, face);
        }
        for &(entity, edge) in built.edges.iter().filter(|e| e.0 != *gone) {
            fewer.add_edge(entity, 0, edge);
        }
        let opts = WriteOptions::default()
            .in_edition(to)
            .with_meshes([convert(&fewer)]);
        let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
        let block = files.parts.iter().find(|p| p.part == 2).unwrap();
        let [(0, Omitted::UnresolvedMeshLink { mesh: 0, issue })] = &block.written.omitted[..]
        else {
            panic!("{:?}", block.written.omitted);
        };
        assert_eq!(
            (issue.link.target, issue.problem),
            (*gone, Problem::Unmapped)
        );
        let strict = opts.refusing_unwritable();
        let refused = run(|cx| write_files(&parts, 0, &names, &strict, cx)).unwrap_err();
        assert!(matches!(
            refused,
            WriteError::Mesh {
                mesh: 0,
                cause: MeshCause::Unresolved(_)
            }
        ));
    }
}
