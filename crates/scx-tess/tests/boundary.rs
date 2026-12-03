// Written for solidcorex. Apache-2.0.
//! Boundaries whose samples make a bad mesh out of sound faces: a sample on its own edge's end
//! vertex, a corner both its faces cut off, two edges that touch with no vertex for both, and faces far
//! thinner than their bend between two samples.
//! Each body is a blend's result (`tests/data`), meshed at a chord of 0.5% of its size.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_record::{Limits, read_text};
use scx_surface::Surface;
use scx_tess::{Mesh, TessDefect, TessError, TessSpec, tessellate, tessellate_faces};
use scx_testkit::mesh as oracle;

fn body(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

fn spec(b: &Brep) -> TessSpec {
    let bx = b.bounding_box().unwrap();
    let chord = 0.005 * (bx.max() - bx.min()).length();
    TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap()
}

fn mesh(b: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    tessellate(b, spec, &mut Budget::unlimited(), &Stop::new())
}

fn violations(m: &Mesh) -> Vec<oracle::Violation> {
    let plain = oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let on = oracle::Surfaces {
        face: m.face_of.iter().map(|f| f.index()).collect(),
        normals: m
            .normals
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    oracle::body_violations(&plain, &on, oracle::Limits::default())
}

#[test]
fn no_sample_is_its_edges_own_end_vertex() {
    let b = body(include_str!("data/break_beside_end_vertex.txt"));
    let m = mesh(&b, &spec(&b)).unwrap();
    assert_eq!(violations(&m), vec![]);
    let zone = b.resolution().zone().mm();
    for line in &m.edges {
        let at = |i: &u32| m.positions[*i as usize];
        let [first, inner @ .., last] = line.points.as_slice() else {
            panic!("{}: no polyline", line.edge);
        };
        for p in inner {
            let d = (at(p) - at(first))
                .length()
                .min((at(p) - at(last)).length());
            assert!(d > zone, "{}: a sample {d} from its end", line.edge);
        }
    }
}

/// Each face's triangles by their corners' positions, bit for bit.
fn by_face(m: &Mesh) -> BTreeMap<FaceId, Vec<[[u64; 3]; 3]>> {
    let mut out: BTreeMap<FaceId, Vec<_>> = BTreeMap::new();
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        let at = t.map(|i| {
            let p = m.positions[i as usize];
            [p.x, p.y, p.z].map(f64::to_bits)
        });
        out.entry(*f).or_default().push(at);
    }
    out
}

#[test]
fn a_corner_both_faces_cut_off_is_split_in_one_of_them() {
    let b = body(include_str!("data/corner_cut_by_both_faces.txt"));
    let spec = spec(&b);
    let m = mesh(&b, &spec).unwrap();
    assert_eq!(violations(&m), vec![]);
    // The mesh keeps its order: the faces' triangles and bounds by face id.
    assert!(m.face_of.is_sorted());
    assert!(m.chord_bound.is_sorted_by_key(|c| c.0));
    assert_eq!(m.chord_bound.len(), b.faces().count());

    // Alone, a face has no other to share a chord with, so it is meshed once. The whole body
    // differs from that only in the curved faces the mend meshed again, by two more triangles
    // for each chord split.
    let whole = by_face(&m);
    let mut mended = 0;
    for f in b.faces() {
        let one =
            tessellate_faces(&b, &spec, &[f.id()], &mut Budget::unlimited(), &Stop::new()).unwrap();
        let one = &by_face(&one)[&f.id()];
        let all = &whole[&f.id()];
        if one != all {
            assert!(all.len() > one.len(), "{}", f.id());
            assert!(!matches!(f.surface(), Surface::Plane(_)), "{}", f.id());
            mended += 1;
        }
    }
    assert!((1..b.faces().count()).contains(&mended), "{mended}");
}

#[test]
fn edges_touching_with_no_vertex_for_both_are_refused() {
    let b = body(include_str!("data/rails_touch_at_a_seam.txt"));
    let touched = |e: &TessError| match e {
        TessError::Defect(TessDefect::Duplicate { face }) => {
            assert!(matches!(
                b.face(*face).unwrap().surface(),
                Surface::Plane(_)
            ));
            assert_eq!(e.name(), "duplicate");
        }
        _ => panic!("{e}"),
    };
    touched(&mesh(&b, &spec(&b)).unwrap_err());
    // Shaped, the plane goes another way to the same refusal.
    let shaped = spec(&b).with_min_angle(0.2).unwrap();
    touched(&mesh(&b, &shaped).unwrap_err());
}

/// Meshes `b` with no fold and every triangle within the chord.
fn unfolded(b: &Brep, spec: &TessSpec) {
    let m = mesh(b, spec).unwrap();
    assert_eq!(violations(&m), vec![]);
    for (face, bound) in &m.chord_bound {
        assert!(bound.mm() <= spec.chord().mm() * 1.01, "{face}: {bound:?}");
    }
}

#[test]
fn an_inner_point_out_of_step_with_a_strips_sides_is_left_out() {
    let b = body(include_str!("data/strip_at_a_near_straight_corner.txt"));
    unfolded(&b, &spec(&b));
}

#[test]
fn a_strip_whose_two_sides_samples_do_not_match_gets_points_between() {
    let b = body(include_str!("data/strips_rounds_leave_between.txt"));
    unfolded(&b, &spec(&b));
    unfolded(&b, &spec(&b).with_min_angle(0.2).unwrap());
}
