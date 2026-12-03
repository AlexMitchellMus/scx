// Written for solidcorex. Apache-2.0.
//! The pin's CADIR tests (research 81 §58, row `PR9`) replayed through `scx_cadir`:
//! `solidcore-cadir/src/tests.rs` (34 tests, the reader) and `src/write/tests.rs` (27 tests,
//! the writer): 61 rows.
//!
//! **What a case is.** One pin test, or one labelled body of it (`<file>::<test>[#step]`). The
//! body the test writes is built in scx from its stated inputs (`scx_make`, `scx_boolean`,
//! `scx_blend`), written with `scx_cadir::write`, read back with `scx_cadir::read`, written and
//! read again, and judged against closed forms: one built body, no face refused, the vertex,
//! edge and face counts of the body written, volume and boundary area at 1e-6 of the closed form
//! (area where the pin's test states a surface), and the second round trip equal to the first.
//! The pin is not run and its numbers are never an expectation.
//!
//! **Classes.**
//! - `match-truth`: replayed here and the closed forms hold;
//! - `covered`: a test of `scx-cadir/tests/` proves the same hazard against a closed form or a
//!   named typed cause (the test is named in the row);
//! - `differs`: scx built, wrote and read and missed the truth (a named finding);
//! - `unsupported`: the pin's input is a record or an internal that scx has no entry for, or
//!   data outside the corpus licence bar (`not-replayed-<why>`).
//!
//! **The gate.** The test fails when any line differs from `cadir_replay_count.txt`.
//! `SCX_BLESS_CADIR_REPLAY=1` rewrites it; `SCX_CADIR_REPLAY_ONLY=text` runs the cases whose id
//! holds `text` and prints them.

#![allow(clippy::disallowed_methods)]

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_blend::{BlendAsk, BlendOptions, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_cadir::{BodyKind, Gaps, Model, SurfaceCarrier, read, write};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Budget;
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const BLESS: &str = "SCX_BLESS_CADIR_REPLAY";
const COUNT: &str = include_str!("cadir_replay_count.txt");
const COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/cadir_replay_count.txt"
);
const REL: f64 = 1e-6;

const R: &str = "cadir/src/tests.rs";
const W: &str = "cadir/src/write/tests.rs";

#[derive(Clone, Debug, PartialEq)]
enum Out {
    MatchTruth(String),
    Covered(String),
    Differs(String),
    Unsupported(String),
}

impl Out {
    fn line(&self) -> String {
        let (c, w) = match self {
            Self::MatchTruth(w) => ("match-truth", w),
            Self::Covered(w) => ("covered", w),
            Self::Differs(w) => ("differs", w),
            Self::Unsupported(w) => ("unsupported", w),
        };
        format!("{c} {}", if w.is_empty() { "-" } else { w })
    }
}

type Rs<X> = Result<X, Out>;
type Build = Box<dyn Fn() -> Rs<Brep> + Send + Sync>;

fn unsup(what: &str, e: impl core::fmt::Debug) -> Out {
    let s = format!("{e:?}");
    let n: String = s
        .chars()
        .take_while(|c| c.is_alphanumeric() || *c == '_')
        .collect();
    Out::Unsupported(format!("input_{what}_{n}"))
}

/// What the test states: closed forms of the body.
#[derive(Clone, Copy, Default)]
struct Want {
    vol: Option<f64>,
    area: Option<f64>,
    faces: Option<usize>,
}

fn with_cx<X>(f: impl FnOnce(&mut Cx<'_>) -> X) -> X {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn measure(b: &Brep) -> Result<(f64, f64), String> {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).map_err(|e| e.to_string())?)
        .with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|m| (m.volume, m.area))
    .map_err(|e| format!("{e:?}"))
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.vertices().count(), b.edges().count(), b.faces().len())
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= REL * b.abs().max(1.0)
}

/// Writes `b`, reads the model, writes and reads again; judges each step.
fn round_trip(b: &Brep, want: &Want) -> Out {
    let go = |b: &Brep| -> Result<(Model, Brep), String> {
        let w = with_cx(|cx| write(b, cx)).map_err(|e| format!("write_{e:?}"))?;
        let r =
            with_cx(|cx| read(&w.model, Gaps::AsWritten, cx)).map_err(|e| format!("read_{e:?}"))?;
        if r.bodies.len() != 1 {
            return Err(format!("bodies{}", r.bodies.len()));
        }
        let body = r.bodies.into_iter().next().ok_or("none")?;
        let o = body.outcome.map_err(|c| format!("refused_{c:?}"))?;
        if o.regions.len() != 1 {
            return Err(format!("regions{}", o.regions.len()));
        }
        let g = o.regions.into_iter().next().ok_or("none")?;
        if !g.refused.is_empty() {
            return Err(format!("faces_refused{}", g.refused.len()));
        }
        let l = g.outcome.map_err(|c| format!("region_{c:?}"))?;
        Ok((w.model, l.body))
    };
    let fail = |s: String| Out::Differs(s.chars().take(60).collect::<String>().replace(' ', "_"));
    let (m1, b1) = match go(b) {
        Ok(x) => x,
        Err(e) => return fail(e),
    };
    if counts(&b1) != counts(b) {
        return fail(format!("counts{:?}_was{:?}", counts(&b1), counts(b)));
    }
    if let Some(n) = want.faces
        && b1.faces().len() != n
    {
        return fail(format!("faces{}_want{n}", b1.faces().len()));
    }
    let (v1, a1) = match measure(&b1) {
        Ok(x) => x,
        Err(e) => return fail(format!("mass_{e}")),
    };
    if let Some(v) = want.vol
        && !near(v1, v)
    {
        return fail(format!("volume{v1:.9}_want{v:.9}"));
    }
    if let Some(a) = want.area
        && !near(a1, a)
    {
        return fail(format!("area{a1:.9}_want{a:.9}"));
    }
    let (_, b2) = match go(&b1) {
        Ok(x) => x,
        Err(e) => return fail(format!("second_{e}")),
    };
    match measure(&b2) {
        Ok((v2, a2)) if near(v2, v1) && near(a2, a1) && counts(&b2) == counts(&b1) => {}
        other => return fail(format!("second_trip_{other:?}")),
    }
    let solid = m1.bodies.iter().all(|b| b.kind == BodyKind::Solid);
    Out::MatchTruth(format!(
        "faces{}_edges{}_{}",
        counts(&b1).2,
        counts(&b1).1,
        if solid { "solid" } else { "other" }
    ))
}

// ---------------------------------------------------------------------------------------
// Builders

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(n[0], n[1], n[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn world(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn made<X>(r: Result<scx_make::Made<X>, scx_make::MakeError>, what: &str) -> Rs<Brep> {
    r.map(|m| m.body).map_err(|e| unsup(what, e))
}

fn bx(lo: [f64; 3], d: [f64; 3]) -> Rs<Brep> {
    made(
        scx_make::block(
            &world(lo),
            d.map(mm),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "block",
    )
}

fn cyl(r: f64, h: f64) -> Rs<Brep> {
    made(
        scx_make::cylinder(
            &world([0.0; 3]),
            mm(r),
            mm(h),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "cylinder",
    )
}

fn ball(c: [f64; 3], r: f64) -> Rs<Brep> {
    made(
        scx_make::sphere(
            &world(c),
            mm(r),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "sphere",
    )
}

fn cone(r0: f64, r1: f64, h: f64) -> Rs<Brep> {
    made(
        scx_make::cone(
            &world([0.0; 3]),
            [mm(r0), mm(r1)],
            mm(h),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "cone",
    )
}

fn torus(major: f64, minor: f64) -> Rs<Brep> {
    made(
        scx_make::torus(
            &world([0.0; 3]),
            mm(major),
            mm(minor),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "torus",
    )
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Rs<Brep> {
    with_cx(|cx| boolean(a, b, o, cx))
        .map(|d| d.body)
        .map_err(|e| unsup("boolean", e))
}

fn p2(p: (f64, f64)) -> Point2 {
    Point2::new(p.0, p.1)
}

fn ln(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p2(a), p2(b))
}

fn arc(c: (f64, f64), a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::arc(p2(c), p2(a), p2(b), Sense::Forward)
}

fn extruded(segs: Vec<Segment>, h: f64) -> Rs<Brep> {
    let region = Region::new(segs, vec![], Document::default().resolution())
        .map_err(|e| unsup("region", e))?;
    made(
        scx_make::extrude(
            &region,
            &world([0.0; 3]),
            scx_make::Span::new(mm(0.0), mm(h)),
            &mut PlainCx::new().cx(&Document::default()),
        ),
        "extrude",
    )
}

/// The slot (stadium) of half-width `r` and straight length `l`, as lines and two half circles.
fn slot(l: f64, r: f64) -> Vec<Segment> {
    vec![
        ln((0.0, -r), (l, -r)),
        arc((l, 0.0), (l, -r), (l, r)),
        ln((l, r), (0.0, r)),
        arc((0.0, 0.0), (0.0, r), (0.0, -r)),
    ]
}

fn rounded_cube(a: f64, r: f64) -> Rs<Brep> {
    let b = bx([0.0; 3], [a, a, a])?;
    let edges: Vec<_> = b
        .edges()
        .filter_map(|e| matches!(e.shape(), EdgeShape::Curve { .. }).then_some(e.id()))
        .collect();
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    scx_blend::blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
        .map(|d| d.done.body)
        .map_err(|e| unsup("blend", e.name()))
}

// ---------------------------------------------------------------------------------------
// Cases

struct Case {
    id: String,
    run: Box<dyn Fn() -> Out + Send + Sync>,
}

fn id(file: &str, test: &str, step: &str) -> String {
    if step.is_empty() {
        format!("{file}::{test}")
    } else {
        format!("{file}::{test}#{step}")
    }
}

fn one(
    cs: &mut Vec<Case>,
    id: String,
    want: Want,
    build: impl Fn() -> Rs<Brep> + Send + Sync + 'static,
) {
    cs.push(Case {
        id,
        run: Box::new(move || match build() {
            Ok(b) => round_trip(&b, &want),
            Err(o) => o,
        }),
    });
}

fn fixed(cs: &mut Vec<Case>, file: &str, test: &str, out: Out) {
    cs.push(Case {
        id: id(file, test, ""),
        run: Box::new(move || out.clone()),
    });
}

fn skips(cs: &mut Vec<Case>, file: &str, tests: &[&str], why: &str) {
    for t in tests {
        fixed(cs, file, t, Out::Unsupported(format!("not-replayed-{why}")));
    }
}

fn covered(cs: &mut Vec<Case>, file: &str, tests: &[&str], by: &str) {
    for t in tests {
        fixed(cs, file, t, Out::Covered(by.to_owned()));
    }
}

fn v(vol: f64, area: f64) -> Want {
    Want {
        vol: Some(vol),
        area: Some(area),
        faces: None,
    }
}

fn all_cases() -> Vec<Case> {
    let mut cs = Vec::new();
    let c = &mut cs;

    // The example cube and the primitives: closed volume, closed boundary area, counts.
    one(
        c,
        id(
            R,
            "the_example_cube_is_a_closed_solid_record_of_its_volume",
            "",
        ),
        Want {
            faces: Some(6),
            ..v(1000.0, 600.0)
        },
        || bx([0.0; 3], [10.0; 3]),
    );
    let prims: [(&str, Build, Want); 6] = [
        (
            "box",
            Box::new(|| bx([1.0, 2.0, 3.0], [10.0, 20.0, 5.0])),
            v(1000.0, 2.0 * (200.0 + 50.0 + 100.0)),
        ),
        (
            "cylinder",
            Box::new(|| cyl(4.0, 10.0)),
            v(PI * 160.0, 2.0 * PI * 4.0 * 14.0),
        ),
        (
            "sphere",
            Box::new(|| ball([1.0; 3], 6.0)),
            v(4.0 / 3.0 * PI * 216.0, 4.0 * PI * 36.0),
        ),
        (
            "cone",
            Box::new(|| cone(5.0, 0.0, 8.0)),
            v(PI * 25.0 * 8.0 / 3.0, PI * 5.0 * (5.0 + 89f64.sqrt())),
        ),
        (
            "frustum",
            Box::new(|| cone(5.0, 2.0, 8.0)),
            v(
                PI * 8.0 / 3.0 * (25.0 + 10.0 + 4.0),
                PI * 7.0 * 73f64.sqrt() + PI * 29.0,
            ),
        ),
        (
            "torus",
            Box::new(|| torus(10.0, 3.0)),
            v(2.0 * PI * PI * 10.0 * 9.0, 4.0 * PI * PI * 30.0),
        ),
    ];
    for (name, build, want) in prims {
        one(
            c,
            id(W, "the_kernels_primitives_read_back_as_written", name),
            want,
            build,
        );
    }
    one(
        c,
        id(W, "records_the_reader_made_read_back_as_written", ""),
        v(1000.0, 600.0),
        || bx([0.0; 3], [10.0; 3]),
    );
    one(
        c,
        id(R, "a_sphere_face_with_no_boundary_is_the_whole_ball", ""),
        v(4.0 / 3.0 * PI * 27.0, 4.0 * PI * 9.0),
        || ball([0.0; 3], 3.0),
    );

    // Carriers of the primitives: the kind and size on the written model.
    c.push(Case {
        id: id(
            W,
            "the_kernels_primitives_are_written_on_their_exact_surfaces",
            "",
        ),
        run: Box::new(carriers),
    });

    // Cavities: second shell of the one region, sides kept.
    one(
        c,
        id(
            R,
            "a_face_on_a_plane_facing_the_other_way_keeps_its_side",
            "cavity",
        ),
        v(216.0 - 8.0, 216.0 + 24.0),
        || {
            op(
                &bx([0.0; 3], [6.0; 3])?,
                &bx([2.0; 3], [2.0; 3])?,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        c,
        id(
            W,
            "a_hollow_solid_beside_a_sheet_reads_back_with_its_void",
            "cavity-only",
        ),
        v(216.0 - 8.0, 216.0 + 24.0),
        || {
            op(
                &bx([0.0; 3], [6.0; 3])?,
                &bx([2.0; 3], [2.0; 3])?,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        c,
        id(
            W,
            "a_hollow_solid_of_a_general_body_missing_a_face_keeps_its_cavity_a_void",
            "cavity-only",
        ),
        v(1000.0 - 4.0 / 3.0 * PI * 8.0, 600.0 + 4.0 * PI * 4.0),
        || {
            op(
                &bx([0.0; 3], [10.0; 3])?,
                &ball([5.0; 3], 2.0)?,
                BooleanOp::Subtract,
            )
        },
    );
    one(
        c,
        id(
            W,
            "a_general_bodys_whole_sphere_cavity_stays_a_void_when_a_face_is_left_out",
            "whole-sphere",
        ),
        v(1000.0 - 4.0 / 3.0 * PI * 27.0, 600.0 + 4.0 * PI * 9.0),
        || {
            op(
                &bx([0.0; 3], [10.0; 3])?,
                &ball([5.0; 3], 3.0)?,
                BooleanOp::Subtract,
            )
        },
    );

    // Arcs: circle edges whole, half and in a turn.
    one(
        c,
        id(
            W,
            "a_circle_edge_on_its_form_keeps_the_arc_the_form_runs_along",
            "slot",
        ),
        v(
            (16.0 + 4.0 * PI) * 3.0,
            2.0 * (16.0 + 4.0 * PI) + 3.0 * (8.0 + 4.0 * PI),
        ),
        || extruded(slot(4.0, 2.0), 3.0),
    );
    one(
        c,
        id(
            W,
            "a_closed_circle_edge_winding_twice_is_written_as_its_form",
            "cylinder",
        ),
        v(PI * 4.0 * 3.0, 2.0 * PI * 2.0 * 5.0),
        || cyl(2.0, 3.0),
    );
    one(
        c,
        id(W, "a_line_named_against_its_edge_is_written_turned", "box"),
        v(24.0, 52.0),
        || bx([1.0, 2.0, 3.0], [2.0, 3.0, 4.0]),
    );
    one(
        c,
        id(
            W,
            "a_procedural_blends_net_is_written_with_its_bound_as_its_tolerance",
            "rounded-cube",
        ),
        {
            let (a, r) = (10.0_f64, 2.0_f64);
            let vol = a.powi(3)
                - 12.0 * (1.0 - PI / 4.0) * r * r * (a - 2.0 * r)
                - 8.0 * (r.powi(3) - PI * r.powi(3) / 6.0);
            Want {
                vol: Some(vol),
                ..Want::default()
            }
        },
        || rounded_cube(10.0, 2.0),
    );

    // Covered by `scx-cadir/tests/read.rs` and `write.rs`.
    covered(
        c,
        R,
        &["a_missing_coedge_leaves_its_face_out_without_a_panic"],
        "read.rs::a_face_with_a_dangling_surface_is_refused_and_the_rest_is_a_sheet",
    );
    covered(
        c,
        R,
        &["a_face_or_loop_used_twice_in_a_region_refuses_it"],
        "read.rs::a_face_listed_twice_is_read_once",
    );
    covered(
        c,
        R,
        &[
            "an_edge_collapsed_between_two_vertices_at_one_point_keeps_its_loops_closed",
            "a_chain_of_joined_vertices_is_walked_once",
        ],
        "read.rs::a_collapsed_edge_joins_its_vertices_within_the_allowance_only",
    );
    covered(
        c,
        R,
        &[
            "a_solid_refused_for_one_face_comes_in_as_an_open_surface_of_the_others",
            "a_solid_refused_for_several_faces_leaves_them_all_out_in_one_read",
            "a_face_named_by_its_model_id_is_left_out_of_an_open_surface",
        ],
        "read.rs::each_hostile_reference_is_its_own_typed_cause",
    );
    covered(
        c,
        R,
        &[
            "a_body_placed_by_a_scale_or_mirror_is_refused_and_a_rigid_one_moves_it",
            "a_placement_scaling_unevenly_is_refused",
        ],
        "read.rs::a_rigid_body_placement_is_given_back_checked_and_not_applied",
    );
    skips(
        c,
        W,
        &["sheets_apart_are_written_as_regions_of_their_own"],
        "two_sheets_in_one_body_no_scx_make_entry_for_a_body_of_sheets_apart",
    );
    covered(
        c,
        W,
        &["a_procedural_blends_net_is_written_with_its_bound_as_its_tolerance#screw"],
        "write.rs::a_screws_procedural_walls_are_nets_with_a_certified_bound",
    );

    // Not replayable.
    skips(
        c,
        W,
        &[
            "the_kernel_cases_records_read_back_as_written_first_share",
            "the_kernel_cases_records_read_back_as_written_second_share",
            "the_kernel_cases_records_read_back_as_written_third_share",
            "the_kernel_cases_records_read_back_as_written_fourth_share",
        ],
        "application_data_outside_the_corpus_licence_bar",
    );
    skips(
        c,
        W,
        &[
            "a_curve_is_written_on_an_image_of_its_parameter",
            "a_surface_is_written_with_an_image_of_its_parameters",
            "a_pcurve_is_bound_to_a_range_inside_its_own_knots",
            "a_circle_edge_on_an_unevenly_parameterized_form_keeps_its_arc",
            "a_circle_edge_whose_form_turns_between_its_samples_keeps_its_arc",
            "a_circle_edge_whose_forms_rounding_cannot_be_bounded_is_written_as_its_form",
            "an_arc_moved_a_turn_past_its_tolerance_is_written_as_its_form",
            "the_comparison_tells_an_arc_from_the_rest_of_its_circle",
        ],
        "cadmpeg_parameter_images_and_arc_comparison_scx_carriers_hold_their_own_frames",
    );
    skips(
        c,
        W,
        &[
            "a_broken_record_is_refused_with_its_reason_and_writes_nothing",
            "a_wire_edge_two_shells_list_is_refused",
        ],
        "broken_record_input_scx_brep_cannot_be_made_broken",
    );
    skips(
        c,
        W,
        &[
            "a_general_bodys_cavity_stays_a_void_when_its_outer_shell_writes_an_edge_twice",
            "a_general_region_of_a_box_and_a_sheet_missing_a_face_keeps_the_box_material",
        ],
        "general_body_with_faces_left_out_needs_a_record_assembly_entry",
    );
    skips(
        c,
        R,
        &[
            "an_edge_whose_vertices_are_written_the_other_way_round_is_turned_and_noted",
            "a_regions_shells_faces_and_loops_are_refused_past_their_caps",
            "a_vertex_far_from_its_edges_leaves_the_faces_at_it_out",
            "a_coedge_on_a_curve_of_its_own_leaves_its_face_out",
            "a_shells_wire_edge_and_free_vertex_are_noted_and_its_faces_kept",
        ],
        "hand_edited_model_hazards_wanting_scx_model_inputs",
    );
    skips(
        c,
        R,
        &[
            "a_negative_radius_turns_the_surface_side_as_the_normals_say",
            "a_nurbs_surface_marked_normal_reversed_turns_the_side",
            "a_polyline_with_decreasing_parameters_keeps_its_parameters",
            "a_polylines_chordal_deflection_is_its_edges_tolerance",
            "a_fitted_procedural_cache_is_held_to_its_fit_not_taken_as_exact",
            "a_cone_of_nearly_a_right_angle_is_read_as_its_plane",
            "an_edge_across_a_periodic_splines_seam_is_read_with_its_points",
            "an_extruded_ellipse_without_a_solved_form_is_read_by_its_definition",
            "a_procedural_revolution_states_its_normal_against_the_definitions",
            "a_region_is_built_at_the_largest_tolerance_its_faces_carry",
        ],
        "cadmpeg_carrier_forms_scx_model_has_no_matching_input",
    );
    skips(
        c,
        R,
        &[
            "a_placement_off_a_similarity_is_refused_on_a_carrier_too_large_for_its_rounding",
            "a_chain_of_placements_is_refused_when_their_rounding_together_is_past_the_tolerance",
            "a_chain_of_placements_on_a_curve_is_held_to_the_tolerance_as_a_whole",
            "a_chain_of_placements_is_held_to_the_tolerance_in_the_models_frame",
            "a_placed_lines_bound_counts_the_rounding_of_its_direction",
        ],
        "placement_rounding_bounds_scx_checks_placements_exactly_see_read_rs",
    );
    skips(
        c,
        R,
        &[
            "a_spindle_torus_is_its_meridian_circle_revolved",
            "a_placed_spindle_torus_is_its_meridian_circle_revolved_and_placed",
        ],
        "spindle_torus_scx_make_refuses_self_intersecting_torus",
    );

    cs.sort_by(|a, b| a.id.cmp(&b.id));
    cs
}

/// The carriers the writer chooses for the primitives: a box on six planes, then the kind and
/// the size on a cylinder, sphere, torus and cone.
fn carriers() -> Out {
    let model = |b: Rs<Brep>| -> Result<Model, Out> {
        let b = b?;
        with_cx(|cx| write(&b, cx))
            .map(|w| w.model)
            .map_err(|e| Out::Differs(format!("write_{e:?}")))
    };
    let bad = |s: &str| Out::Differs(s.to_owned());
    let m = match model(bx([1.0, 2.0, 3.0], [10.0, 20.0, 5.0])) {
        Ok(m) => m,
        Err(o) => return o,
    };
    if m.bodies.len() != 1 || m.bodies[0].kind != BodyKind::Solid {
        return bad("box_not_one_solid");
    }
    let planes = m
        .surfaces
        .iter()
        .filter(|s| matches!(s.carrier, SurfaceCarrier::Plane { .. }))
        .count();
    if planes != 6 || m.faces.len() != 6 || m.edges.len() != 12 || m.vertices.len() != 8 {
        return bad("box_counts");
    }
    let find = |m: &Model, f: &dyn Fn(&SurfaceCarrier) -> Option<f64>| -> Vec<f64> {
        m.surfaces.iter().filter_map(|s| f(&s.carrier)).collect()
    };
    let one = |x: Vec<f64>, want: f64| x.len() == 1 && (x[0].abs() - want).abs() < 1e-12;
    let Ok(m) = model(cyl(4.0, 10.0)) else {
        return bad("cyl");
    };
    let cylr = find(&m, &|c| match c {
        SurfaceCarrier::Cylinder { radius, .. } => Some(*radius),
        _ => None,
    });
    if !one(cylr, 4.0) {
        return bad("cylinder_radius");
    }
    let Ok(m) = model(ball([1.0; 3], 6.0)) else {
        return bad("sphere");
    };
    let sr = find(&m, &|c| match c {
        SurfaceCarrier::Sphere { radius, .. } => Some(*radius),
        _ => None,
    });
    if !one(sr, 6.0) {
        return bad("sphere_radius");
    }
    let Ok(m) = model(torus(10.0, 3.0)) else {
        return bad("torus");
    };
    let tr = find(&m, &|c| match c {
        SurfaceCarrier::Torus { major, .. } => Some(*major),
        _ => None,
    });
    let tm = find(&m, &|c| match c {
        SurfaceCarrier::Torus { minor, .. } => Some(*minor),
        _ => None,
    });
    if !(one(tr, 10.0) && one(tm, 3.0)) {
        return bad("torus_radii");
    }
    let Ok(m) = model(cone(5.0, 0.0, 8.0)) else {
        return bad("cone");
    };
    let ca = find(&m, &|c| match c {
        SurfaceCarrier::Cone { half_angle, .. } => Some(half_angle.tan()),
        _ => None,
    });
    if !one(ca, 5.0 / 8.0) {
        return bad("cone_half_angle");
    }
    Out::MatchTruth("box6planes_cyl_sphere_torus_cone_exact".to_owned())
}

fn guarded(f: &(dyn Fn() -> Out + Send + Sync)) -> Out {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(o) => o,
        Err(_) => Out::Differs("panic".to_owned()),
    }
}

#[test]
fn cadir_replay_count() {
    let only = std::env::var("SCX_CADIR_REPLAY_ONLY").ok();
    let cs: Vec<Case> = all_cases()
        .into_iter()
        .filter(|c| only.as_deref().is_none_or(|f| c.id.contains(f)))
        .collect();
    let rows: Vec<(String, Out)> = std::thread::scope(|s| {
        let hs: Vec<_> = cs
            .iter()
            .map(|c| {
                std::thread::Builder::new()
                    .stack_size(64 << 20)
                    .spawn_scoped(s, || (c.id.clone(), guarded(&*c.run)))
                    .unwrap()
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let text: String = rows
        .iter()
        .map(|(id, o)| format!("{id} {}\n", o.line()))
        .collect();
    let mut tally: BTreeMap<String, usize> = BTreeMap::new();
    for (_, o) in &rows {
        *tally
            .entry(o.line().split(' ').next().unwrap_or("").to_owned())
            .or_default() += 1;
    }
    println!("cadir replay: {} cases {tally:?}", rows.len());
    if only.is_some() {
        print!("{text}");
        return;
    }
    if std::env::var(BLESS).is_ok() {
        std::fs::write(COUNT_FILE, &text).unwrap();
        return;
    }
    let was: BTreeMap<&str, &str> = COUNT.lines().filter_map(|l| l.split_once(' ')).collect();
    let mut bad = Vec::new();
    for (id, o) in &rows {
        let now = o.line();
        match was.get(id.as_str()) {
            None => bad.push(format!("{id}: not in the count file ({now})")),
            Some(w) if **w != now => bad.push(format!("{id}: was {w}, now {now}")),
            _ => {}
        }
    }
    for id in was.keys() {
        if !rows.iter().any(|(i, _)| i == id) {
            bad.push(format!("{id}: recorded but not run"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
