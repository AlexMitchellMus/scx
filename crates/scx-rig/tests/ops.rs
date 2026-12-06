// Written for solidcorex. Apache-2.0.
//! The rig's traced calls through scx, on closed forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_3, FRAC_PI_4, PI, TAU};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_rig::json::parse;
use scx_rig::ops::run;
use scx_rig::{Land, Operand};

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The traced call `op` with the JSON `params` on `inputs` (scx's own bodies).
fn go(op: &str, params: &str, inputs: &[&Brep]) -> Result<Brep, Land> {
    let doc = Document::default();
    let ins: Vec<Operand<'_>> = inputs.iter().map(|b| Operand::built(b)).collect();
    let p = parse(params).unwrap();
    run(op, &p, &ins, &mut PlainCx::new().cx(&doc)).map(|r| r.body)
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() < 1e-6 * want.abs(),
        "{got} against {want}"
    );
}

fn line(a: [f64; 3], b: [f64; 3]) -> String {
    format!(
        r#"{{"line": {{"start": [{:?}, {:?}, {:?}], "end": [{:?}, {:?}, {:?}]}}}}"#,
        a[0], a[1], a[2], b[0], b[1], b[2]
    )
}

/// The square `[o, o + s]^2` at height `z`, as four lines.
fn square(o: f64, s: f64, z: f64) -> Vec<String> {
    let p = [[o, o], [o + s, o], [o + s, o + s], [o, o + s]];
    (0..4)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % 4]);
            line([a[0], a[1], z], [b[0], b[1], z])
        })
        .collect()
}

fn list(items: &[String]) -> String {
    format!("[{}]", items.join(", "))
}

fn extrude(profile: &[String], distance: f64) -> String {
    format!(
        r#"{{"cap": true, "corner": "curvature", "direction": [0.0, 0.0, 1.0],
        "distance": {distance:?}, "draft": 0.0, "profile": {}}}"#,
        list(profile)
    )
}

#[test]
fn a_square_extruded_is_its_prism() {
    let b = go("extrude", &extrude(&square(0.0, 10.0, 0.0), 5.0), &[]).unwrap();
    close(volume(&b), 500.0);
}

#[test]
fn a_square_in_a_square_extrudes_as_the_ring_between_them() {
    let mut p = square(0.0, 10.0, 0.0);
    p.extend(square(3.0, 4.0, 0.0));
    let b = go("extrude", &extrude(&p, 2.0), &[]).unwrap();
    close(volume(&b), 2.0 * (100.0 - 16.0));
}

#[test]
fn a_whole_circle_extruded_is_its_cylinder() {
    let arc = format!(
        r#"{{"arc": {{"axis": [0.0, 0.0, 1.0], "center": [1.0, 2.0, 0.0], "radius": 3.0,
        "reference": [1.0, 0.0, 0.0], "start": 0.0, "end": {TAU:?}}}}}"#
    );
    let b = go("extrude", &extrude(&[arc], 4.0), &[]).unwrap();
    close(volume(&b), PI * 9.0 * 4.0);
}

#[test]
fn a_rectangle_revolved_whole_is_its_ring() {
    // the rectangle 8..12 x -1..1 in the x, z plane about z
    let p = list(&[
        line([8.0, 0.0, -1.0], [12.0, 0.0, -1.0]),
        line([12.0, 0.0, -1.0], [12.0, 0.0, 1.0]),
        line([12.0, 0.0, 1.0], [8.0, 0.0, 1.0]),
        line([8.0, 0.0, 1.0], [8.0, 0.0, -1.0]),
    ]);
    let whole = format!(
        r#"{{"angle": {TAU:?}, "cap": true, "direction": [0.0, 0.0, 1.0],
        "origin": [0.0, 0.0, 0.0], "profile": {p}}}"#
    );
    let want = PI * (144.0 - 64.0) * 2.0;
    close(volume(&go("revolve", &whole, &[]).unwrap()), want);
    let sixth = format!(
        r#"{{"angle": {FRAC_PI_3:?}, "cap": true, "direction": [0.0, 0.0, -1.0],
        "origin": [0.0, 0.0, 0.0], "profile": {p}}}"#
    );
    close(volume(&go("revolve", &sixth, &[]).unwrap()), want / 6.0);
}

#[test]
fn a_sphere_less_a_box_corner_is_seven_eighths() {
    let s = go(
        "make_sphere",
        r#"{"center": [0.0, 0.0, 0.0], "radius": 2.0}"#,
        &[],
    )
    .unwrap();
    let corner = go("extrude", &extrude(&square(0.0, 5.0, 0.0), 5.0), &[]).unwrap();
    let b = go("boolean", r#"{"op": "subtract"}"#, &[&s, &corner]).unwrap();
    close(volume(&b), 4.0 / 3.0 * PI * 8.0 * 7.0 / 8.0);
}

#[test]
fn an_op_with_no_scx_mapping_names_itself() {
    assert_eq!(
        go("extend_sheet", "{}", &[]).err(),
        Some(Land::Unsupported("op extend_sheet".into()))
    );
    assert_eq!(
        go(
            "extrude",
            r#"{"draft": 0.1, "direction": [0.0, 0.0, 1.0], "distance": 1.0}"#,
            &[]
        )
        .err(),
        Some(Land::Unsupported("extrude draft".into()))
    );
}

/// The cube `[0, 10]^3`.
fn cube() -> Brep {
    go("extrude", &extrude(&square(0.0, 10.0, 0.0), 10.0), &[]).unwrap()
}

#[test]
fn an_edge_picked_by_its_ends_on_a_built_body_is_rounded() {
    let c = cube();
    let p = r#"{"edges": {"kind": "edge", "picked": [{"at": [[10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0]], "index": 99}], "points": [[10.0, 5.0, 10.0]], "tolerance": 0.5},
        "kind": "round", "sizes": [1.0]}"#;
    let b = go("blend_dropping", p, &[&c]).unwrap();
    close(volume(&b), 1000.0 - (1.0 - FRAC_PI_4) * 10.0);
    let nowhere = r#"{"edges": {"kind": "edge", "picked": [{"at": [[1.0, 1.0, 1.0],
        [2.0, 2.0, 2.0]], "index": 0}], "points": [], "tolerance": 0.5},
        "kind": "round", "sizes": [1.0]}"#;
    assert_eq!(
        go("blend_dropping", nowhere, &[&c]).err(),
        Some(Land::Input("blend_dropping: no edge at its place".into()))
    );
}

#[test]
fn a_cube_shelled_open_at_its_top_face_picked_by_a_point_is_its_wall() {
    let c = cube();
    let p = r#"{"open_faces": {"kind": "face", "picked": [{"at": [], "index": 99}],
        "points": [[5.0, 5.0, 10.0]], "tolerance": 0.1}, "thickness": -1}"#;
    let b = go("shell", p, &[&c]).unwrap();
    close(volume(&b), 1000.0 - 8.0 * 8.0 * 9.0);
}

#[test]
fn a_closed_cube_stitched_stays_the_cube() {
    let b = go("stitch", r#"{"tolerance": 0.0002}"#, &[&cube()]).unwrap();
    close(volume(&b), 1000.0);
    assert_eq!(
        go("stitch", "{}", &[&cube()]).err(),
        Some(Land::Input("stitch: tolerance".into()))
    );
}

#[test]
fn two_squares_lofted_at_degree_one_are_their_frustum() {
    let sections = list(&[list(&square(0.0, 2.0, 0.0)), list(&square(-1.0, 4.0, 3.0))]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    // h / 3 (A1 + A2 + sqrt(A1 A2))
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        3.0 / 3.0 * (4.0 + 16.0 + 8.0),
    );
    let p = format!(r#"{{"cap": true, "degree": 3, "sections": {sections}}}"#);
    assert_eq!(
        go("loft", &p, &[]).err(),
        Some(Land::Unsupported("loft degree".into()))
    );
}

#[test]
fn json_text_reads_as_the_record_tree_reads_it() {
    use scx_import_sc::Value;
    let v = parse(r#" {"b": [1, -2, 0.5e1, "xé\n"], "a": null, "c": true} "#).unwrap();
    let o = v.as_object().unwrap();
    assert_eq!(o.keys().collect::<Vec<_>>(), ["a", "b", "c"]);
    assert_eq!(
        o.get("b").unwrap().as_array().unwrap(),
        [
            Value::Unsigned(1),
            Value::Negative(-2),
            Value::Float(5.0),
            Value::Text("x\u{e9}\n".into())
        ]
    );
    assert!(parse(r#"{"a": 1, "a": 2}"#).is_err());
    assert!(parse("[1, 2").is_err());
    assert!(parse("1 2").is_err());
}

fn circle(r: f64, z: f64) -> String {
    format!(
        r#"{{"arc": {{"center": [0.0, 0.0, {z:?}], "axis": [0.0, 0.0, 1.0],
        "reference": [1.0, 0.0, 0.0], "radius": {r:?}, "start": 0.0, "end": {TAU:?}}}}}"#
    )
}

#[test]
fn two_whole_circles_lofted_are_their_frustum() {
    // a whole circle's points all lie on its plane: the section's plane is its axis's
    let sections = list(&[list(&[circle(2.0, 0.0)]), list(&[circle(1.0, 3.0)])]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    // pi h / 3 (r1^2 + r1 r2 + r2^2)
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        PI * 3.0 / 3.0 * (4.0 + 2.0 + 1.0),
    );
}

#[test]
fn a_section_in_no_plane_is_lofted_curve_by_curve() {
    // the second square's corner lifted: in no plane, so the loft takes the sections as
    // curves in space; capped, its end section has no plane cap, open it is a sheet
    let bent = list(&[
        line([0.0, 0.0, 3.0], [2.0, 0.0, 3.0]),
        line([2.0, 0.0, 3.0], [2.0, 2.0, 4.0]),
        line([2.0, 2.0, 4.0], [0.0, 2.0, 3.0]),
        line([0.0, 2.0, 3.0], [0.0, 0.0, 3.0]),
    ]);
    let sections = list(&[list(&square(0.0, 2.0, 0.0)), bent]);
    let open = format!(r#"{{"cap": false, "degree": 1, "sections": {sections}}}"#);
    assert!(go("loft", &open, &[]).is_ok());
    let capped = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    assert_eq!(
        go("loft", &capped, &[]).err(),
        Some(Land::Refused("loft_cap_off_plane".into()))
    );
}

#[test]
fn a_square_swept_through_three_stations_capped_is_its_prism() {
    // the pin's sweep_stations_prism through the rig: m holds the images of the axes
    let at = |z: f64| {
        format!(
            r#"{{"m": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], "t": [0.0, 0.0, {z:?}]}}"#
        )
    };
    let p = format!(
        r#"{{"ends": "capped", "profile": {}, "stations": [{}, {}, {}]}}"#,
        list(&square(-1.0, 2.0, 0.0)),
        at(0.0),
        at(5.0),
        at(10.0)
    );
    close(volume(&go("sweep_stations", &p, &[]).unwrap()), 40.0);
}

#[test]
fn ring_sections_loft_keep_their_hole() {
    // SolidCraft #1184: each section an outer circle and a hole drawn the other way
    // with the angle noise SolidCraft traced: whole turns a hair off
    let arc = |r: f64, z: f64, down: bool, start: f64, end: f64| {
        let axis = if down { -1.0 } else { 1.0 };
        format!(
            r#"{{"arc": {{"center": [0.0, 0.0, {z:?}], "axis": [0.0, 0.0, {axis:?}],
            "reference": [1.0, 0.0, 0.0], "radius": {r:?}, "start": {start:?}, "end": {end:?}}}}}"#
        )
    };
    let sections = list(&[
        list(&[
            arc(20.0, 0.0, false, -3.756837589507936e-17, TAU),
            arc(12.0, 0.0, true, -TAU, 0.0),
        ]),
        list(&[
            arc(20.0, 20.0, false, -7.513380663682734e-17, TAU),
            arc(12.0, 20.0, true, -6.283185307179585, 8.881784197001252e-16),
        ]),
    ]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        PI * (400.0 - 144.0) * 20.0,
    );
}

/// A whole circle of radius `r` at height `z` as the rig traces a NURBS: the rational
/// quadratic on four quarter spans, points `[x, y, z, w]` (each point and its weight).
fn nurbs_circle(r: f64, z: f64) -> String {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let at = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, w),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
        (1.0, 0.0, 1.0),
    ];
    let points: Vec<String> = at
        .iter()
        .map(|&(x, y, w)| format!("[{:?}, {:?}, {z:?}, {w:?}]", x * r, y * r))
        .collect();
    format!(
        r#"{{"nurbs": {{"degree": 2, "knots": [0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75,
        1.0, 1.0, 1.0], "points": {}}}}}"#,
        list(&points)
    )
}

#[test]
fn rational_circles_lofted_are_their_frustum() {
    // SolidCraft #201's sections: points with their weights, not weighted
    let sections = list(&[
        list(&[nurbs_circle(5.0, 0.0)]),
        list(&[nurbs_circle(10.0, 20.0)]),
    ]);
    let p = format!(r#"{{"cap": true, "degree": 1, "sections": {sections}}}"#);
    close(
        volume(&go("loft", &p, &[]).unwrap()),
        PI * 20.0 / 3.0 * (25.0 + 50.0 + 100.0),
    );
}
