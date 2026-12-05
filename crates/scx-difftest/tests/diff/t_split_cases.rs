// Written for solidcorex. Apache-2.0.
//! The pin's corpus split cases (`O/split/tests.rs:572-617`): the traced split of the traced
//! operand, its two sides' volume and area summed against the rig's measured values. scx
//! keeps both sides in one body, so a wall between them counts once per side here, as it
//! closes each of the pin's two bodies.
//!
//! The pin's counts are not compared: two of the cases' rig counts are after a later merge of
//! faces, and scx's split keeps the tool's walls as faces of one body.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::io::Read as _;

use serde_json::Value as Json;

use scx_boolean::{Sides, Tool, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::pin_record::tree;

/// The case's json and its bodies' records (the pin's corpus, synced into kernel_cases/booleans).
fn case(name: &str) -> (Json, serde_json::Map<String, Json>) {
    let dir = super::pin_cases::kernel_cases().join("booleans");
    let e: Json =
        serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap())
            .unwrap();
    let gz = std::fs::File::open(dir.join(format!("{name}.bodies.json.gz"))).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    (e, serde_json::from_str(&text).unwrap())
}

/// The record opened as built, and its faces in record order.
fn open(record: &Json, doc: &Document) -> (Brep, Vec<FaceId>) {
    let r = scx_import_sc::record::Brep::from_value(&tree(record).unwrap()).unwrap();
    let built =
        scx_import_sc::build::build(&r, doc, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let faces = built.index.faces.clone();
    (built.draft.finish(doc).unwrap().0, faces)
}

fn point(j: &Json) -> [f64; 3] {
    [0, 1, 2].map(|i| j[i].as_f64().unwrap())
}

/// The rig's measured volume and area.
fn rig(e: &Json) -> (f64, f64) {
    let m = &e["rig"]["measured"];
    assert_eq!(e["rig"]["status"], "pass");
    (
        m["volume_mm3"].as_f64().unwrap(),
        m["area_mm2"].as_f64().unwrap(),
    )
}

fn face_area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area of every side: each face once per solid region beside it.
fn sides_area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            let n = [FaceSide::Front, FaceSide::Back]
                .iter()
                .filter(|&&s| f.shell(s).region().is_solid())
                .count();
            face_area(b, f.id()) * n as f64
        })
        .sum()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

fn split_by(body: &Brep, tool: &Tool<'_>, doc: &Document) -> Sides {
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    let s = split(body, tool, &mut cx).unwrap();
    // The sides are the body's solid regions, each once (the contract refuses the wall
    // between them, a face with solid on both sides, so it is not the check here).
    let mut solid: Vec<_> = s
        .done
        .body
        .regions()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect();
    let mut both: Vec<_> = s.front.iter().chain(&s.back).copied().collect();
    solid.sort_unstable();
    both.sort_unstable();
    assert_eq!(both, solid, "the sides are the solid regions, each once");
    assert!(
        !s.front.is_empty() && !s.back.is_empty(),
        "both sides hold material"
    );
    s
}

/// A split by the case's plane tool: its record plane's frame, normal along `x × y`.
fn plane_case(name: &str, operand: &str) {
    let doc = Document::default();
    let (e, recs) = case(name);
    let call = e["calls"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["op"] == "split_body")
        .unwrap();
    let p = &call["params"]["tool"]["plane"];
    let (o, x, y) = (point(&p["origin"]), point(&p["xaxis"]), point(&p["yaxis"]));
    let (x, y) = (Vec3::new(x[0], x[1], x[2]), Vec3::new(y[0], y[1], y[2]));
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), x.cross(y), x).unwrap();
    let plane = Surface::Plane(Plane::new(frame));
    let (body, _) = open(&recs[operand], &doc);
    let s = split_by(&body, &Tool::Surface(&plane), &doc);
    let (v, a) = (volume(&s.done.body), sides_area(&s.done.body));
    let (rv, ra) = rig(&e);
    assert!(
        rel(v, rv) < 1e-9,
        "{name}: volume {v} against the rig's {rv}"
    );
    assert!(rel(a, ra) < 1e-9, "{name}: area {a} against the rig's {ra}");
}

/// Split body where the splitting plane contains an end face (with a boss on it and an R1
/// fillet on the face's edge): two bodies, 17116.19 and 3434.0.
#[test]
fn corpus_split_along_plane_of_a_face() {
    plane_case("3447-split-along-plane-of-a-face", "b17");
}

/// An L-shaped body split by its own face x = 15 extended through the base: 9000 + 5000.
#[test]
fn corpus_split_body_by_its_own_face_extended() {
    plane_case("4654-split-body-by-its-own-face-extended", "b12");
}

/// A thin-walled cup split by an extruded spline sheet extended at both ends: the two parts
/// add up to the cup (closed form 3349.04); the sheet stays, a third body, its area in the
/// rig's. The volume is held to the pin's own (3348.9377686825783: the rig's integrator leaks
/// through the cup's tolerant edges, 1.3e-9 below, `CLOSED_GAP_VOLUMES`).
#[test]
fn corpus_split_cup_by_extended_spline_surface() {
    let name = "3830-split-cup-by-extended-spline-surface";
    let doc = Document::default();
    let (e, recs) = case(name);
    let call = e["calls"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["op"] == "split_body_by_sheet")
        .unwrap();
    let face = usize::try_from(call["params"]["face"].as_u64().unwrap()).unwrap();
    let (cup, _) = open(&recs["b25"], &doc);
    let (sheet, faces) = open(&recs["b24"], &doc);
    let tool = Tool::Sheet {
        sheet: &sheet,
        facing: faces[face],
    };
    let s = split_by(&cup, &tool, &doc);
    let v = volume(&s.done.body);
    let sheet_area: f64 = sheet.faces().map(|f| face_area(&sheet, f.id())).sum();
    let a = sides_area(&s.done.body) + sheet_area;
    let (_, ra) = rig(&e);
    let want = 3_348.937_768_682_578_3;
    assert!(rel(v, want) < 1e-9, "{name}: volume {v} against {want}");
    // The rig's area of the spline faces with tolerant edges reads 1.24e-8 below scx's
    // (MEASURED 2026-12-05: 10947.828151233 against 10947.828015686), as its volume leaks;
    // held to 1e-7.
    assert!(rel(a, ra) < 1e-7, "{name}: area {a} against the rig's {ra}");
}
