// Written for solidcorex. Apache-2.0.
//! Hidden lines on SolidCraft's own bodies: every body recorded in the rig's traced cases (the
//! pin's `kernel_cases`, as `t_rig` opens them), drawn alone in three views by
//! `scx_hlr::Scene::hidden_lines`, the call SolidCraft's drawings make (`solidcore_ops::hlr::
//! hidden_lines` at the pin). The census counts the drawn lines and those with a span still
//! [`Visibility::Pending`], by reason: the swap needs none where the pin draws the body.
//!
//! `hlr_census` is ignored (it is a census, not a gate): run it with `--ignored --no-capture`.
//! `SCX_HLR_ONLY=<text>` keeps the cases whose key holds the text, `SCX_HLR_EVERY=<n>` every
//! n-th case, `SCX_HLR_BUDGET=<units>` sets each drawing's budget.
//!
//! A SolidCraft-shaped part (rows `PF1462`, `PF1463`; here as `scx-hlr` may not use
//! `scx-make` or `scx-blend`): a profile closed by a cubic, extruded and its top cubic edge
//! rounded, so its edges are NURBS curves and its round a procedural face.

use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};

use serde_json::Value as Json;

use super::pin_record::tree;
use super::t_booleans::records;
use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_hlr::{Drawing, Pending, Source, View, Visibility, prepare};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// Each drawing's budget.
const BUDGET: u64 = 200_000_000;

fn views() -> Vec<(&'static str, View)> {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    vec![
        ("top", View::new(Vec3::new(0.0, 0.0, -1.0), x).unwrap()),
        ("front", View::new(Vec3::new(0.0, 1.0, 0.0), z).unwrap()),
        ("iso", View::new(Vec3::new(-1.0, 1.0, -1.0), z).unwrap()),
    ]
}

/// The reason's name, for the tally.
fn reason(p: &Pending) -> String {
    let s = format!("{p:?}");
    match p {
        Pending::Silhouette(w) => format!(
            "Silhouette({})",
            format!("{w:?}")
                .split(['{', '('])
                .next()
                .unwrap_or("")
                .trim()
        ),
        Pending::Crossing(e) => format!("Crossing({e})"),
        _ => s.split(['{', '(']).next().unwrap_or("").trim().to_owned(),
    }
}

#[derive(Default)]
struct Tally {
    bodies: usize,
    drawings: usize,
    lines: usize,
    pending_lines: usize,
    errors: BTreeMap<String, usize>,
    reasons: BTreeMap<String, usize>,
    /// The same, on bodies whose faces are all analytic (no NURBS or procedural face): the
    /// pin draws these with `freeform: false`, as SolidCraft calls it, so every one is a swap gap.
    analytic: BTreeMap<String, usize>,
    /// Bodies with at least one pending line, by case.
    worst: Vec<(String, usize)>,
}

fn draw(body: &Brep, view: &View, doc: &Document, t: &mut Tally) -> usize {
    let budget = std::env::var("SCX_HLR_BUDGET")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(BUDGET);
    let settings = Settings::new().with_budget(budget);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = catch_unwind(AssertUnwindSafe(|| {
        let scene = prepare(&[(body, Frame::WORLD)], &mut cx)?;
        scene.hidden_lines(view, &mut cx)
    }));
    t.drawings += 1;
    match got {
        Err(_) => {
            *t.errors.entry("panicked".into()).or_default() += 1;
            0
        }
        Ok(Err(e)) => {
            *t.errors.entry(e.to_string()).or_default() += 1;
            0
        }
        Ok(Ok(d)) => {
            let mut pending = 0;
            let analytic = body
                .faces()
                .all(|f| !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)));
            for l in &d.lines {
                t.lines += 1;
                let mut seen = false;
                for s in &l.spans {
                    if let Visibility::Pending(p) = &s.visibility {
                        *t.reasons.entry(reason(p)).or_default() += 1;
                        if analytic {
                            *t.analytic.entry(reason(p)).or_default() += 1;
                        }
                        seen = true;
                    }
                }
                if seen {
                    pending += 1;
                }
            }
            if d.exhausted.is_some() {
                *t.errors.entry("exhausted".into()).or_default() += 1;
            }
            t.pending_lines += pending;
            pending
        }
    }
}

#[test]
#[ignore = "a census, run by hand"]
fn hlr_census() {
    let only = std::env::var("SCX_HLR_ONLY").ok();
    let every: usize = std::env::var("SCX_HLR_EVERY")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
        .max(1);
    let views = views();
    let doc = Document::default();
    let mut t = Tally::default();
    for (n, (key, path)) in super::t_rig::case_files().into_iter().enumerate() {
        if only.as_deref().is_some_and(|o| !key.contains(o)) || n % every != 0 {
            continue;
        }
        eprintln!("hlr census: {key}");
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let recs = records(path.parent().unwrap(), &case);
        for (k, r) in &recs {
            let Ok(tr) = tree(r) else { continue };
            let Ok(o) = scx_rig::record::open(&tr, &mut PlainCx::new().cx(&doc)) else {
                continue;
            };
            t.bodies += 1;
            let mut n = 0;
            for (_, v) in &views {
                n += draw(&o.body, v, &doc, &mut t);
            }
            if n > 0 {
                t.worst.push((format!("{key}:{k}"), n));
            }
        }
    }
    t.worst.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    eprintln!(
        "hlr census: {} bodies, {} drawings, {} lines, {} with a pending span",
        t.bodies, t.drawings, t.lines, t.pending_lines
    );
    for (r, n) in &t.reasons {
        eprintln!("  pending {r}: {n} spans");
    }
    for (r, n) in &t.analytic {
        eprintln!("  pending on an all-analytic body {r}: {n} spans");
    }
    for (e, n) in &t.errors {
        eprintln!("  error {e}: {n}");
    }
    for (k, n) in t.worst.iter().take(40) {
        eprintln!("  {k}: {n} pending lines");
    }
}

/// Phase times of one drawing, printed as each phase ends.
#[allow(clippy::disallowed_types)] // a timing probe: it prints the wall clock, decides nothing
struct Clock(std::sync::Mutex<(std::time::Instant, &'static str)>);

#[allow(clippy::disallowed_types)] // as above
impl scx_brep::op::Trace for Clock {
    fn event(&self, e: scx_brep::op::Event) {
        if let scx_brep::op::Event::Phase(p) = e
            && let Ok(mut g) = self.0.lock()
        {
            eprintln!("  phase {} {:.3}s", g.1, g.0.elapsed().as_secs_f64());
            *g = (std::time::Instant::now(), p);
        }
    }
}

/// What one body's views cost (SD154, PF1870): `SCX_HLR_BODIES=<case>:<body>,...` (the case's
/// key as `t_rig` names it, e.g. `threads/3311-two-tapped-holes-both-modelled-threaded:b50`),
/// `SCX_HLR_VIEWS=top,front` (all three when unset). Each view is a fresh scene (prepare
/// timed apart), one thread, wall time, with the lines and the pending spans by reason.
/// `SCX_HLR_DUMP=<dir>` writes each view's spans there, one per row, to compare two builds.
#[test]
#[ignore = "a timing probe, run by hand"]
#[allow(clippy::disallowed_types)] // a timing probe: it prints the wall clock, decides nothing
fn hlr_times() {
    let bodies = std::env::var("SCX_HLR_BODIES").unwrap_or_default();
    let only_views = std::env::var("SCX_HLR_VIEWS").ok();
    let budget = std::env::var("SCX_HLR_BUDGET")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(u64::MAX >> 2);
    let files: BTreeMap<String, std::path::PathBuf> =
        super::t_rig::case_files().into_iter().collect();
    let doc = Document::default();
    for want in bodies.split(',').filter(|s| !s.is_empty()) {
        let (case, key) = want.rsplit_once(':').unwrap();
        let path = files
            .iter()
            .find(|(k, _)| k.contains(case))
            .map(|(_, p)| p.clone())
            .unwrap();
        let json: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let recs = records(path.parent().unwrap(), &json);
        let o = scx_rig::record::open(&tree(&recs[key]).unwrap(), &mut PlainCx::new().cx(&doc))
            .unwrap();
        for (name, v) in views() {
            if only_views
                .as_deref()
                .is_some_and(|o| !o.split(',').any(|x| x == name))
            {
                continue;
            }
            let settings = Settings::new().with_budget(budget);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let clock = Clock(std::sync::Mutex::new((std::time::Instant::now(), "start")));
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &clock);
            let t0 = std::time::Instant::now();
            let scene = prepare(&[(&o.body, Frame::WORLD)], &mut cx).unwrap();
            let t1 = std::time::Instant::now();
            let d = scene.hidden_lines(&v, &mut cx);
            let t2 = std::time::Instant::now();
            scx_brep::op::Trace::event(&clock, scx_brep::op::Event::Phase("end"));
            let what = match &d {
                Ok(d) => {
                    if let Ok(dir) = std::env::var("SCX_HLR_DUMP") {
                        let mut out = String::new();
                        for (n, l) in d.lines.iter().enumerate() {
                            for s in &l.spans {
                                out.push_str(&format!(
                                    "{n} {:?} {:.12} {:.12} {:?}\n",
                                    l.source,
                                    s.t.min(),
                                    s.t.max(),
                                    s.visibility
                                ));
                            }
                        }
                        let file = format!("{dir}/{}-{name}.txt", want.replace(['/', ':'], "_"));
                        std::fs::write(file, out).unwrap();
                    }
                    let mut why: BTreeMap<String, usize> = BTreeMap::new();
                    for s in d.lines.iter().flat_map(|l| &l.spans) {
                        if let Visibility::Pending(p) = &s.visibility {
                            *why.entry(reason(p)).or_default() += 1;
                        }
                    }
                    format!(
                        "lines={} exhausted={} pending={why:?} unsupported={:?}",
                        d.lines.len(),
                        d.exhausted.is_some(),
                        d.unsupported
                    )
                }
                Err(e) => format!("err {e}"),
            };
            eprintln!(
                "SCX {want} {name} prepare {:.3}s view {:.3}s {what}",
                (t1 - t0).as_secs_f64(),
                (t2 - t1).as_secs_f64()
            );
        }
    }
}

/// A view along `d`, with an up direction that is not along it.
fn view(d: Vec3) -> View {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let up = if d.cross(z).length() > 0.1 * d.length() {
        z
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    View::new(d, up).unwrap()
}

fn drawn(bodies: &[(&Brep, Frame)], view: &View) -> Drawing {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    prepare(bodies, &mut cx)
        .unwrap()
        .hidden_lines(view, &mut cx)
        .unwrap()
}

/// The extruded part's height.
const H: f64 = 10.0;

/// The profile closed by three lines above the cubic, extruded to `H`, its top cubic edge
/// rounded by `r` (none for 0).
fn part(r: f64) -> Brep {
    let doc = Document::default();
    let p = |a: [f64; 2]| Point2::new(a[0], a[1]);
    let segs = vec![
        Segment::cubic(
            p([0.0, 0.0]),
            p([10.0, 4.0]),
            p([20.0, -4.0]),
            p([30.0, 0.0]),
        ),
        Segment::line(p([30.0, 0.0]), p([30.0, 20.0])),
        Segment::line(p([30.0, 20.0]), p([0.0, 20.0])),
        Segment::line(p([0.0, 20.0]), p([0.0, 0.0])),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(H));
    let mut plain = PlainCx::new();
    let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
        .unwrap()
        .body;
    if r == 0.0 {
        return body;
    }
    let edge = body
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Nurbs(n), .. }
                if n.points().iter().all(|q| q[2] == H))
        })
        .unwrap()
        .id();
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(&body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body
}

fn dirs() -> Vec<Vec3> {
    vec![
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 1.0, -1.0),
        Vec3::new(1.0, 0.3, -0.5),
    ]
}

/// Every view's spans that wait, with their line's source.
fn pending(body: &Brep, dir: Vec3) -> Vec<(Source, Pending)> {
    let bodies = [(body, Frame::WORLD)];
    let d = drawn(&bodies, &view(dir));
    let mut out = Vec::new();
    for l in &d.lines {
        for s in &l.spans {
            if let Visibility::Pending(p) = &s.visibility {
                out.push((l.source.clone(), *p));
            }
        }
    }
    out
}

/// The cubic edges (NURBS) are drawn and decided in every view. Seen along the extrusion
/// (the top view), the rays from the bottom cubic edge lie in the NURBS wall and are judged
/// along it; the wall itself is edge-on there, so the lines on it wait only for its outline
/// (`Outline`, as on main: an edge-on NURBS face has no traced outline).
#[test]
fn an_extruded_cubic_draws_its_spline_edges() {
    let body = part(0.0);
    for dir in dirs() {
        let got = pending(&body, dir);
        let top = dir == Vec3::new(0.0, 0.0, -1.0);
        assert!(
            got.iter()
                .all(|(_, p)| top && matches!(p, Pending::Outline { .. })),
            "{dir:?}: {got:?}"
        );
    }
}

/// The same part with its top cubic edge rounded: the round is a procedural face, read
/// through its net. Ignored: it passes, but takes about 40 s, nearly all in the views' ray
/// hits on the round (`Work::classify`, `nurbs_hits`); the tight box that ran for minutes is
/// fixed (PF1504, the test above).
#[test]
#[ignore = "the hidden-line passes on the round take about 40 s (PF1504 fixed the tight box)"]
fn a_rounded_extruded_cubic_draws() {
    let body = part(2.0);
    assert!(
        body.faces()
            .any(|f| matches!(f.surface(), Surface::Procedural(_)))
    );
    for dir in dirs() {
        let got = pending(&body, dir);
        assert!(
            got.iter().all(|(_, p)| !matches!(p, Pending::Curve)),
            "{dir:?}: {got:?}"
        );
    }
}

/// The round's tight box (PF1504): the round is exactly its net, so its partials bound the
/// interior search and the box takes a few thousand cells (2^12 work; on main it ran for
/// minutes). The round only takes material off, and the part's extremes lie on unrounded
/// edges, so the box is the unrounded part's.
#[test]
fn a_rounded_extruded_cubic_has_its_tight_box_within_a_small_budget() {
    let doc = Document::default();
    let tight = |body: &Brep| {
        let settings = Settings::new().with_budget(1 << 14);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_bodyq::tight_body_boxes(body, &mut cx).unwrap()
    };
    let (round, plain) = (tight(&part(2.0)), tight(&part(0.0)));
    let corners = |b: scx_num::extent3d::Extent3d| {
        let (lo, hi) = (b.min(), b.max());
        [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
    };
    for (r, p) in corners(round.outer).into_iter().zip(corners(plain.outer)) {
        assert!(
            (r - p).abs() < 1e-6,
            "{:?} vs {:?}",
            round.outer,
            plain.outer
        );
    }
    for (i, (r, p)) in corners(round.inner)
        .into_iter()
        .zip(corners(round.outer))
        .enumerate()
    {
        assert!(if i < 3 { p <= r } else { r <= p }, "{round:?}");
    }
}
