// Written for solidcorex. Apache-2.0.
//! The README's pictures: a few bodies built with scx, meshed with `scx-tess` and drawn as
//! flat-shaded isometric SVGs (painter's order, two lights, the body's edges on top of the
//! faces they bound). Nothing here is a check; the pictures are reproducible from the
//! repository with
//!
//! ```text
//! cargo run --release -p scx-bench --example render_svg -- [OUT_DIR]
//! ```
//!
//! `OUT_DIR` defaults to `docs/assets`. Each scene prints its face, triangle and edge counts.

// A command-line tool over fixed inputs: printing is its output.
#![allow(
    clippy::print_stdout,
    clippy::print_stderr,
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::missing_docs_in_private_items,
    clippy::too_many_lines,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::float_cmp,
    missing_docs
)]

use std::fmt::Write as _;
use std::path::PathBuf;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::pick_at;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, EntityKind, FaceId};
use scx_make::{block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;
use scx_tess::{Mesh, TessSpec, tessellate};

type R<T> = Result<T, String>;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .expect("frame")
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn bx(o: [f64; 3], size: [f64; 3], doc: Document) -> R<Brep> {
    block(&at(o), size.map(mm), &doc)
        .map(|m| m.body)
        .map_err(|e| format!("block: {e:?}"))
}

fn cyl(f: &Frame, r: f64, h: f64, doc: Document) -> R<Brep> {
    cylinder(f, mm(r), mm(h), &doc)
        .map(|m| m.body)
        .map_err(|e| format!("cylinder: {e:?}"))
}

/// Runs `f` with a fresh operation context on `doc`.
fn with_cx<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp, doc: Document) -> R<Brep> {
    with_cx(doc, |cx| boolean(a, b, o, cx))
        .map(|d| d.body)
        .map_err(|e| format!("boolean {o:?}: {e:?}"))
}

fn round(body: &Brep, edges: Vec<scx_brep::EdgeId>, r: f64, doc: Document) -> R<Brep> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(doc, |cx| blend(body, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("blend: {e:?}"))
}

/// The face of `body` nearest `p`.
fn face_at(body: &Brep, p: [f64; 3]) -> R<FaceId> {
    let q = [Point3::new(p[0], p[1], p[2])];
    let picked = pick_at(
        body,
        &q,
        EntityKind::Face,
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("pick: {e:?}"))?;
    match picked.first().and_then(|v| v.first()).map(|p| p.entity) {
        Some(Entity::Face(f)) => Ok(f),
        _ => Err("pick: no face".into()),
    }
}

/// A 60 x 40 x 25 block with all twelve edges rounded at 6: cylinder rounds and
/// sphere corners.
fn rounded_block(doc: Document) -> R<Brep> {
    let b = bx([0.0; 3], [60.0, 40.0, 25.0], doc)?;
    let edges = b.edges().map(scx_brep::Edge::id).collect();
    round(&b, edges, 6.0, doc)
}

/// A 90 x 60 x 12 plate joined to a 16-radius boss, bored through, with four corner holes.
fn bracket(doc: Document) -> R<Brep> {
    let plate = bx([0.0; 3], [90.0, 60.0, 12.0], doc)?;
    let boss = cyl(&at([45.0, 30.0, 0.0]), 16.0, 36.0, doc)?;
    let mut body = op(&plate, &boss, BooleanOp::Union, doc)?;
    let bore = cyl(&at([45.0, 30.0, -5.0]), 9.0, 50.0, doc)?;
    body = op(&body, &bore, BooleanOp::Subtract, doc)?;
    for (x, y) in [(12.0, 12.0), (78.0, 12.0), (12.0, 48.0), (78.0, 48.0)] {
        let hole = cyl(&at([x, y, -5.0]), 5.0, 30.0, doc)?;
        body = op(&body, &hole, BooleanOp::Subtract, doc)?;
    }
    Ok(body)
}

/// A 60 x 40 x 30 block, its four upright edges rounded at 8, hollowed to a 2.5 wall with
/// the top open.
fn tray(doc: Document) -> R<Brep> {
    let b = bx([0.0; 3], [60.0, 40.0, 30.0], doc)?;
    let upright: Vec<_> = b
        .edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    let rounded = round(&b, upright, 8.0, doc)?;
    let top = face_at(&rounded, [30.0, 20.0, 30.0])?;
    with_cx(doc, |cx| shell(&rounded, &[top], mm(-2.5), Join::Round, cx))
        .map(|d| d.body)
        .map_err(|e| format!("shell: {e:?}"))
}

fn p3(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let l = dot(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// One thing to paint: a filled triangle or an edge segment, at its depth.
enum Item {
    Tri([[f64; 2]; 3], [u8; 3]),
    Seg([[f64; 2]; 2]),
}

/// The mesh drawn from `eye` (a direction towards the viewer) as an SVG of `width` pixels.
/// A coarse depth buffer, one cell per pixel: the nearest depth drawn there (larger is nearer).
struct Zbuf {
    w: usize,
    h: usize,
    z: Vec<f64>,
}

impl Zbuf {
    fn new(w: f64, h: f64) -> Self {
        let (w, h) = (w as usize + 1, h as usize + 1);
        Self {
            w,
            h,
            z: vec![f64::NEG_INFINITY; w * h],
        }
    }

    /// Whether depth `d` at `(x, y)` is within `eps` of the nearest surface drawn around it.
    fn visible(&self, x: f64, y: f64, d: f64, eps: f64) -> bool {
        let (cx, cy) = (x as usize, y as usize);
        let mut near = f64::NEG_INFINITY;
        for j in cy.saturating_sub(1)..=(cy + 1).min(self.h - 1) {
            for i in cx.saturating_sub(1)..=(cx + 1).min(self.w - 1) {
                near = near.max(self.z[j * self.w + i]);
            }
        }
        d + eps >= near
    }
}

/// Rasterises one screen triangle `[x, y, depth]` into the buffer.
fn zfill(zb: &mut Zbuf, t: [[f64; 3]; 3]) {
    let [a, b, c] = t;
    let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    if area.abs() < 1e-12 {
        return;
    }
    let x0 = a[0].min(b[0]).min(c[0]).floor().max(0.0) as usize;
    let y0 = a[1].min(b[1]).min(c[1]).floor().max(0.0) as usize;
    let x1 = (a[0].max(b[0]).max(c[0]).ceil() as usize).min(zb.w - 1);
    let y1 = (a[1].max(b[1]).max(c[1]).ceil() as usize).min(zb.h - 1);
    for y in y0..=y1 {
        for x in x0..=x1 {
            let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
            let w1 = ((px - a[0]) * (c[1] - a[1]) - (py - a[1]) * (c[0] - a[0])) / area;
            let w2 = ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0])) / area;
            let w0 = 1.0 - w1 - w2;
            if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 {
                let d = w0 * a[2] + w1 * b[2] + w2 * c[2];
                let z = &mut zb.z[y * zb.w + x];
                *z = z.max(d);
            }
        }
    }
}

fn svg(mesh: &Mesh, eye: [f64; 3], width: f64) -> String {
    let e = unit(eye);
    let right = unit(cross([0.0, 0.0, 1.0], e));
    let up = cross(e, right);
    let proj = |p: [f64; 3]| [dot(p, right), -dot(p, up), dot(p, e)];
    let pts: Vec<[f64; 3]> = mesh.positions.iter().map(|&p| proj(p3(p))).collect();
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for p in &pts {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let pad = 0.04 * (hi[0] - lo[0]).max(hi[1] - lo[1]);
    let s = width / (hi[0] - lo[0] + 2.0 * pad);
    let height = ((hi[1] - lo[1] + 2.0 * pad) * s).ceil();
    let xy = |p: [f64; 3]| [(p[0] - lo[0] + pad) * s, (p[1] - lo[1] + pad) * s];
    let key = unit([0.5, -0.25, 0.83]);
    let base = [0.42, 0.56, 0.78];
    let span = hi[0] - lo[0];
    let split = 0.1 * span;
    let mut items: Vec<(f64, Item)> = Vec::new();
    let mut zbuf = Zbuf::new(width, height);
    for (t, ns) in mesh.triangles.iter().zip(&mesh.normals) {
        let [a, b, c] = t.map(|i| p3(mesh.positions[i as usize]));
        let g = cross(sub(b, a), sub(c, a));
        if dot(g, e) <= 0.0 {
            continue;
        }
        let n = unit(
            ns.iter()
                .fold([0.0; 3], |m, v| [m[0] + v.x, m[1] + v.y, m[2] + v.z]),
        );
        let n = if dot(n, g) < 0.0 { unit(g) } else { n };
        let lum = 0.3 + 0.75 * dot(n, key).max(0.0);
        let spec = dot(unit([key[0] + e[0], key[1] + e[1], key[2] + e[2]]), n)
            .max(0.0)
            .powi(40)
            * 0.35;
        let rgb = base.map(|c| (((c * lum + spec).min(1.0)) * 255.0).round() as u8);
        let q3 = t.map(|i| pts[i as usize]);
        zfill(
            &mut zbuf,
            q3.map(|p| {
                let [x, y] = xy(p);
                [x, y, p[2]]
            }),
        );
        let mut stack = vec![q3];
        while let Some(q) = stack.pop() {
            // Painter's order needs pieces small against the body: split at the longest edge.
            let len = |i: usize, j: usize| (0..3).map(|k| (q[i][k] - q[j][k]).powi(2)).sum::<f64>();
            let ls = [len(0, 1), len(1, 2), len(2, 0)];
            let m = (0..3).fold(0, |m, k| if ls[k] > ls[m] { k } else { m });
            if ls[m] > split * split {
                let (i, j, o) = (m, (m + 1) % 3, (m + 2) % 3);
                let h = [0, 1, 2].map(|k| (q[i][k] + q[j][k]) / 2.0);
                stack.push([q[i], h, q[o]]);
                stack.push([h, q[j], q[o]]);
                continue;
            }
            let depth = (q[0][2] + q[1][2] + q[2][2]) / 3.0;
            items.push((depth, Item::Tri(q.map(xy), rgb)));
        }
    }
    for ed in &mesh.edges {
        for w in ed.points.windows(2) {
            let (a, b) = (pts[w[0] as usize], pts[w[1] as usize]);
            let len = (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt();
            // Short pieces, like the triangles, so each sorts against what hides it.
            let n = (len / (0.25 * split)).ceil().max(1.0);
            let lerp = |s: f64| [0, 1, 2].map(|k| a[k] + (b[k] - a[k]) * s);
            for k in 0..n as u32 {
                let (p, q) = (lerp(f64::from(k) / n), lerp(f64::from(k + 1) / n));
                let m = [0, 1, 2].map(|k| (p[k] + q[k]) / 2.0);
                let [x, y] = xy(m);
                if zbuf.visible(x, y, m[2], 0.01 * span) {
                    items.push((f64::INFINITY, Item::Seg([xy(p), xy(q)])));
                }
            }
        }
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Coordinates in tenths of a pixel, written as integers: small files, same picture.
    let mut out = String::new();
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {:.0} {:.0}\"><g stroke-width=\"10\" stroke-linejoin=\"round\" stroke-linecap=\"round\">",
        width * 10.0,
        height * 10.0
    );
    for (_, it) in &items {
        match it {
            Item::Tri(q, [r, g, b]) => {
                let _ = writeln!(
                    out,
                    "<path d=\"M{:.0} {:.0}L{:.0} {:.0}L{:.0} {:.0}z\" fill=\"#{r:02x}{g:02x}{b:02x}\" stroke=\"#{r:02x}{g:02x}{b:02x}\"/>",
                    q[0][0] * 10.0,
                    q[0][1] * 10.0,
                    q[1][0] * 10.0,
                    q[1][1] * 10.0,
                    q[2][0] * 10.0,
                    q[2][1] * 10.0
                );
            }
            Item::Seg(q) => {
                let _ = writeln!(
                    out,
                    "<path d=\"M{:.0} {:.0}L{:.0} {:.0}\" stroke=\"#1d2735\" stroke-width=\"13\"/>",
                    q[0][0] * 10.0,
                    q[0][1] * 10.0,
                    q[1][0] * 10.0,
                    q[1][1] * 10.0
                );
            }
        }
    }
    out.push_str("</g></svg>\n");
    out
}

type Scene = (&'static str, fn(Document) -> R<Brep>, [f64; 3], f64);

fn main() {
    let dir = std::env::args()
        .nth(1)
        .map_or_else(|| PathBuf::from("docs/assets"), PathBuf::from);
    std::fs::create_dir_all(&dir).unwrap();
    let doc = Document::default();
    let scenes: [Scene; 3] = [
        (
            "render-rounded-block",
            rounded_block,
            [1.0, -1.25, 0.95],
            0.5,
        ),
        ("render-bracket", bracket, [1.0, -1.4, 1.1], 0.4),
        ("render-tray", tray, [1.0, -1.3, 1.5], 0.4),
    ];
    for (name, build, eye, chord) in scenes {
        let t0 = std::time::Instant::now();
        let body = match build(doc) {
            Ok(b) => b,
            Err(e) => {
                eprintln!("{name}: {e}");
                continue;
            }
        };
        let built = t0.elapsed().as_secs_f64();
        let spec = TessSpec::new(mm(chord), doc.resolution())
            .and_then(|s| s.with_angle(0.2))
            .unwrap();
        let mesh = match tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()) {
            Ok(m) => m,
            Err(e) => {
                eprintln!("{name}: tessellate: {e:?}");
                continue;
            }
        };
        let text = svg(&mesh, eye, 720.0);
        let path = dir.join(format!("{name}.svg"));
        std::fs::write(&path, &text).unwrap();
        println!(
            "{name}: {} faces, {} edges, {} triangles, built in {built:.2} s, {} bytes",
            body.faces().count(),
            body.edges().count(),
            mesh.triangles.len(),
            text.len()
        );
    }
}
