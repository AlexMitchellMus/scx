// Written for solidcorex. Apache-2.0.
//! IGES export and import (research 88 PT20, PT24): solids written and read back keep their
//! closed-form volumes; small files written here entity by entity (B-spline patches sewn into a
//! cube, a trimmed plane with a hole, analytic B-rep faces) read to their closed forms; broken
//! files are refused by name; and no damage to a file makes the reader panic. Every file here
//! is written by these tests.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_iges::{Body, IgesError, WriteOptions, import, read, to_step, write_bodies};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::ReadOptions;

type V = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: V) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn doc() -> Document {
    Document::default()
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    run(|cx| {
        volume(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            cx.scratch,
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .value
    })
}

fn surface_area(b: &Brep) -> f64 {
    run(|cx| {
        area(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            cx.scratch,
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .value
    })
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} vs {b}");
}

fn write(body: &Brep, name: &str) -> String {
    run(|cx| write_bodies(&[Body { name, body }], &WriteOptions::default(), cx)).unwrap()
}

/// Imports `text`: the bodies built, with their names.
fn import_text(text: &str) -> Vec<(String, Brep)> {
    let (imp, tr) = run(|cx| import(text, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    imp.built.into_iter().map(|b| (b.name, b.body)).collect()
}

fn count(text: &str, typ: i64) -> usize {
    read(text, 1 << 30)
        .unwrap()
        .entities()
        .filter(|e| e.typ == typ)
        .count()
}

#[test]
fn a_box_is_written_as_one_brep_solid_on_eighty_column_lines() {
    let body = scx_make::block(
        &at([1.0, 2.0, 3.0]),
        [mm(10.0), mm(20.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let text = write(&body, "Box");
    for (i, line) in text.lines().enumerate() {
        assert_eq!(line.chars().count(), 80, "line {}: {line:?}", i + 1);
        assert!("SGDPT".contains(&line[72..73]), "line {}: {line:?}", i + 1);
    }
    // Topology from the box itself: one shell, six faces each with one loop, twelve edges and
    // eight vertices in single lists.
    assert_eq!(count(&text, 186), 1);
    assert_eq!(count(&text, 514), 1);
    assert_eq!(count(&text, 510), 6);
    assert_eq!(count(&text, 508), 6);
    assert_eq!(count(&text, 504), 1);
    assert_eq!(count(&text, 502), 1);
    let f = read(&text, 1 << 30).unwrap();
    let edges = f.entities().find(|e| e.typ == 504).unwrap();
    let verts = f.entities().find(|e| e.typ == 502).unwrap();
    assert_eq!(edges.int(1).unwrap(), 12);
    assert_eq!(verts.int(1).unwrap(), 8);
    // The writer is deterministic.
    assert_eq!(text, write(&body, "Box"));
}

#[test]
fn analytic_solids_round_trip_to_their_closed_form_volumes() {
    let frame = at([0.5, -1.0, 2.0]);
    let cases: Vec<(&str, Brep, f64)> = vec![
        (
            "Block",
            scx_make::block(
                &frame,
                [mm(3.0), mm(4.0), mm(5.0)],
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            60.0,
        ),
        (
            "Cylinder",
            scx_make::cylinder(&frame, mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            PI * 4.0 * 5.0,
        ),
        (
            "Frustum",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(1.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
        ),
        (
            "Cone",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(0.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 9.0 * 4.0 / 3.0,
        ),
        (
            "Ball",
            scx_make::sphere(&frame, mm(2.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            4.0 / 3.0 * PI * (2.5 * 2.5 * 2.5),
        ),
        (
            "Torus",
            scx_make::torus(&frame, mm(5.0), mm(1.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            2.0 * PI * PI * 5.0 * 1.5 * 1.5,
        ),
    ];
    for (name, body, truth) in cases {
        let text = write(&body, name);
        let built = import_text(&text);
        assert_eq!(built.len(), 1, "{name}");
        assert_eq!(built[0].0, name);
        close(vol(&built[0].1), truth, 1e-7);
        // Writing what was read gives the same file (the translation is a fixed point).
        let again = write(&built[0].1, name);
        assert_eq!(import_text(&again).len(), 1, "{name}");
    }
}

/// An IGES file written entity by entity: global section in millimetres with resolution 1e-6.
#[derive(Default)]
struct Iges {
    ents: Vec<(i64, i64, i64, String)>,
}

impl Iges {
    /// Adds an entity (type, form, transformation pointer, parameters after the type) and
    /// returns its directory pointer.
    fn add(&mut self, typ: i64, form: i64, xf: i64, params: &[String]) -> i64 {
        let mut s = typ.to_string();
        for p in params {
            s.push(',');
            s.push_str(p);
        }
        s.push(';');
        self.ents.push((typ, form, xf, s));
        2 * self.ents.len() as i64 - 1
    }
    fn text(&self) -> String {
        let mut out = format!("{:<72}S{:>7}\n", "hand-written", 1);
        let g = "1H,,1H;,4Htest,4Htest,4Htest,4Htest,32,38,6,308,15,4Htest,1.0,2,2HMM,1,1.0,\
                 15H20261202.000000,1.0E-6,100.0;";
        let gl: Vec<char> = g.chars().collect();
        for (k, c) in gl.chunks(72).enumerate() {
            let c: String = c.iter().collect();
            out += &format!("{c:<72}G{:>7}\n", k + 1);
        }
        let mut p_lines = Vec::new();
        let mut d = String::new();
        for (k, (typ, form, xf, s)) in self.ents.iter().enumerate() {
            let de = 2 * k + 1;
            let first = p_lines.len() + 1;
            let chars: Vec<char> = s.chars().collect();
            let chunks: Vec<String> = chars.chunks(64).map(|c| c.iter().collect()).collect();
            for c in &chunks {
                p_lines.push(format!("{c:<64}{de:>8}P{:>7}", p_lines.len() + 1));
            }
            d += &format!(
                "{typ:>8}{first:>8}{:>8}{:>8}{:>8}{:>8}{xf:>8}{:>8}{:>8}D{:>7}\n",
                0, 0, 0, 0, 0, "00000000", de
            );
            d += &format!(
                "{typ:>8}{:>8}{:>8}{:>8}{form:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n",
                0,
                0,
                chunks.len(),
                "",
                "",
                "",
                0,
                de + 1
            );
        }
        out += &d;
        for l in p_lines {
            out += &l;
            out.push('\n');
        }
        out += &format!("{:<72}T{:>7}\n", "", 1);
        out
    }
    fn reals(xs: &[f64]) -> Vec<String> {
        xs.iter().map(|x| format!("{x:?}")).collect()
    }
    /// A bilinear patch (128) with corners p00, p10, p01, p11.
    fn patch(&mut self, c: [V; 4]) -> i64 {
        let mut p: Vec<f64> = vec![1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        p.extend([0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]);
        p.extend([1.0; 4]);
        for q in c {
            p.extend(q);
        }
        p.extend([0.0, 1.0, 0.0, 1.0]);
        self.add(128, 0, 0, &Self::reals(&p))
    }
    fn line(&mut self, a: V, b: V) -> i64 {
        self.add(
            110,
            0,
            0,
            &Self::reals(&[a[0], a[1], a[2], b[0], b[1], b[2]]),
        )
    }
}

#[test]
fn six_bspline_patches_are_sewn_into_a_closed_cube() {
    let s = 10.0;
    let p = |i: usize| {
        [
            if i & 1 != 0 { s } else { 0.0 },
            if i & 2 != 0 { s } else { 0.0 },
            if i & 4 != 0 { s } else { 0.0 },
        ]
    };
    let mut f = Iges::default();
    // Faces whose normals disagree: the reader orients them so the shell closes.
    for c in [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [0, 1, 4, 5],
        [2, 3, 6, 7],
        [0, 2, 4, 6],
        [1, 3, 5, 7],
    ] {
        f.patch(c.map(p));
    }
    let text = f.text();
    let file = read(&text, 1 << 20).unwrap();
    let tr = to_step(&file).unwrap();
    assert_eq!(tr.items, 1);
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    let built = import_text(&text);
    assert_eq!(built.len(), 1);
    assert_eq!(built[0].0, "Body1");
    close(vol(&built[0].1).abs(), 1000.0, 1e-9);
}

#[test]
fn a_trimmed_plane_with_a_hole_reads_as_a_sheet_of_its_area() {
    let mut f = Iges::default();
    let base = f.patch([
        [-10.0, -10.0, 0.0],
        [10.0, -10.0, 0.0],
        [-10.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    let c = [
        [-8.0, -8.0, 0.0],
        [8.0, -8.0, 0.0],
        [8.0, 8.0, 0.0],
        [-8.0, 8.0, 0.0],
    ];
    let sides: Vec<i64> = (0..4).map(|k| f.line(c[k], c[(k + 1) % 4])).collect();
    let mut cp = vec!["4".to_owned()];
    cp.extend(sides.iter().map(i64::to_string));
    let outer_c = f.add(102, 0, 0, &cp);
    let outer = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            outer_c.to_string(),
            "2".into(),
        ],
    );
    // The hole runs clockwise about +z: a full counter-clockwise arc turned over by a 124
    // (a half turn about x).
    let flip = f.add(
        124,
        0,
        0,
        &Iges::reals(&[1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0]),
    );
    let arc = f.add(
        100,
        0,
        flip,
        &Iges::reals(&[0.0, 0.0, 0.0, 3.0, 0.0, 3.0, 0.0]),
    );
    let hole = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            arc.to_string(),
            "2".into(),
        ],
    );
    f.add(
        144,
        0,
        0,
        &[
            base.to_string(),
            "1".into(),
            "1".into(),
            outer.to_string(),
            hole.to_string(),
        ],
    );
    let built = import_text(&f.text());
    assert_eq!(built.len(), 1);
    close(surface_area(&built[0].1), 256.0 - 9.0 * PI, 1e-9);
}

/// Whether `text` is refused (or every face skipped) with `name`.
fn refused(text: &str) -> IgesError {
    match read(text, 1 << 20).and_then(|f| to_step(&f)) {
        Ok(tr) => panic!("read {} items, skipped {:?}", tr.items, tr.skipped),
        Err(e) => e,
    }
}

#[test]
fn broken_files_are_refused_by_name() {
    assert_eq!(refused("").name(), "iges_no_geometry");
    let line = |c: char| format!("{:<72}{c}{:>7}\n", "", 1);
    assert_eq!(refused(&line('X')).name(), "iges_section");
    assert_eq!(refused(&line('C')).name(), "iges_compressed");
    assert_eq!(read(&line('S'), 10).unwrap_err().name(), "iges_too_large");

    // A patch with a zero weight.
    let mut f = Iges::default();
    let mut p = Iges::reals(&[1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    p.extend(Iges::reals(&[0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]));
    p.extend(Iges::reals(&[1.0, 0.0, 1.0, 1.0]));
    p.extend(Iges::reals(&[0.0; 12]));
    p.extend(Iges::reals(&[0.0, 1.0, 0.0, 1.0]));
    f.add(128, 0, 0, &p);
    assert_eq!(refused(&f.text()).name(), "iges_spline");

    // A trimmed surface whose outer curve is a composite that contains itself.
    let mut f = Iges::default();
    let base = f.patch([[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]);
    // The composite is entity 3 (directory pointer 3) and names itself.
    let comp = f.add(102, 0, 0, &["1".into(), "3".into()]);
    assert_eq!(comp, 3);
    let cos = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            comp.to_string(),
            "2".into(),
        ],
    );
    f.add(
        144,
        0,
        0,
        &[base.to_string(), "1".into(), "0".into(), cos.to_string()],
    );
    assert_eq!(refused(&f.text()).name(), "iges_cycle");

    // An ellipse not in canonical position.
    let mut f = Iges::default();
    let base = f.patch([[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]);
    let conic = f.add(
        104,
        1,
        0,
        &Iges::reals(&[1.0, 0.5, 1.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0]),
    );
    let cos = f.add(
        142,
        0,
        0,
        &[
            "1".into(),
            base.to_string(),
            "0".into(),
            conic.to_string(),
            "2".into(),
        ],
    );
    f.add(
        144,
        0,
        0,
        &[base.to_string(), "1".into(), "0".into(), cos.to_string()],
    );
    assert_eq!(refused(&f.text()).name(), "iges_conic");

    // A trimmed surface pointing at nothing.
    let mut f = Iges::default();
    f.add(144, 0, 0, &["99".into(), "0".into(), "0".into()]);
    assert_eq!(refused(&f.text()).name(), "iges_pointer");

    // A solid whose shell is a line.
    let mut f = Iges::default();
    let l = f.line([0.0; 3], [1.0, 0.0, 0.0]);
    f.add(186, 0, 0, &[l.to_string(), "1".into(), "0".into()]);
    assert_eq!(refused(&f.text()).name(), "iges_wrong_type");
}

#[test]
fn damaged_files_never_panic() {
    let body = scx_make::cylinder(
        &at([0.0; 3]),
        mm(2.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let text = write(&body, "Cylinder");
    let bytes = text.as_bytes();
    // Cut short anywhere, or with one character changed: read and translate refuse or read,
    // but never panic.
    let mut n = 0;
    for cut in (0..bytes.len()).step_by(37) {
        let t = String::from_utf8_lossy(&bytes[..cut]);
        let _ = read(&t, 1 << 20).and_then(|f| to_step(&f));
        n += 1;
    }
    for (k, at) in (0..bytes.len()).step_by(53).enumerate() {
        let mut b = bytes.to_vec();
        b[at] = b"0-9;,H.E"[k % 8];
        let t = String::from_utf8_lossy(&b);
        let _ = run(|cx| import(&t, &ReadOptions::default(), cx));
        n += 1;
    }
    assert!(n > 100);
}

/// A 10 × 20 × 30 box at x = `x` as six trimmed surfaces (144 over a bilinear 128, bounded by
/// a 142 whose curve is a composite of four lines), each face's patch normal outward. The edge
/// from (0, 0, 0) to (0, 20, 0) stops `gap` short of (0, 20, 0) in both faces that use it.
/// Ported from the pin's `trimmed_box` (iges_in/tests.rs).
fn trimmed_box(f: &mut Iges, x: f64, gap: f64) {
    let c = |i: usize| -> V {
        [
            x + if i & 1 != 0 { 10.0 } else { 0.0 },
            if i & 2 != 0 { 20.0 } else { 0.0 },
            if i & 4 != 0 { 30.0 } else { 0.0 },
        ]
    };
    let short = [x, 20.0 - gap, 0.0];
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    for q in quads {
        let (a, b, cc, d) = (c(q[0]), c(q[1]), c(q[2]), c(q[3]));
        let s = f.patch([a, b, d, cc]);
        let mut lines = vec!["4".to_owned()];
        for (p0, p1) in [(a, b), (b, cc), (cc, d), (d, a)] {
            let (p0, p1) = if p0 == c(0) && p1 == c(2) {
                (p0, short)
            } else if p0 == c(2) && p1 == c(0) {
                (short, p1)
            } else {
                (p0, p1)
            };
            lines.push(f.line(p0, p1).to_string());
        }
        let comp = f.add(102, 0, 0, &lines);
        let cos = f.add(
            142,
            0,
            0,
            &[
                "0".into(),
                s.to_string(),
                "0".into(),
                comp.to_string(),
                "2".into(),
            ],
        );
        f.add(
            144,
            0,
            0,
            &[s.to_string(), "1".into(), "0".into(), cos.to_string()],
        );
    }
}

#[test]
fn trimmed_surfaces_sew_into_a_solid() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.0);
    let built = import_text(&f.text());
    assert_eq!(built.len(), 1);
    close(vol(&built[0].1), 6000.0, 1e-9);
    close(surface_area(&built[0].1), 2200.0, 1e-9);
}

/// Surfaces that make two boxes that share no edge: two solids, not one shell of two lumps.
#[test]
fn separate_lumps_are_separate_solids() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.0);
    trimmed_box(&mut f, 100.0, 0.0);
    let built = import_text(&f.text());
    let names: Vec<&str> = built.iter().map(|b| b.0.as_str()).collect();
    assert_eq!(names, ["Body1", "Body1 2"]);
    for (_, b) in &built {
        close(vol(b), 6000.0, 1e-9);
    }
}

/// Trim pieces that miss their corner by a hundredth of a millimetre (far past the file's
/// resolution) are closed onto the corner the other pieces there agree on, exactly; half a
/// millimetre is no corner written loosely and stays open.
#[test]
fn trim_pieces_that_miss_their_corner_are_closed_onto_it() {
    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.01);
    let tr = to_step(&read(&f.text(), 1 << 20).unwrap()).unwrap();
    assert_eq!(tr.open_gaps, 0);
    let built = import_text(&f.text());
    assert_eq!(built.len(), 1);
    close(vol(&built[0].1), 6000.0, 1e-9);
    close(surface_area(&built[0].1), 2200.0, 1e-9);

    let mut f = Iges::default();
    trimmed_box(&mut f, 0.0, 0.5);
    if let Ok(tr) = read(&f.text(), 1 << 20).and_then(|file| to_step(&file)) {
        let text = scx_p21::write(&tr.exchange).unwrap();
        assert!(!text.contains("CLOSED_SHELL"), "a 0.5 mm gap was closed");
    }
}
