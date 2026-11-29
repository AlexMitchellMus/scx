// Written for solidcorex. Apache-2.0.
//! HL6 (research 74 §55): the analytic part of the MFCAD gate sample, drawn. Every body that
//! imports is drawn in three views by `scx-hlr`, and no span may be `uncertain`, no drawing
//! short of budget, and every face's silhouettes found. With the corpus not fetched
//! (`SCX_CORPUS_CACHE` unset or the files absent) the test says so and passes: the sample is
//! fetched by `cargo xtask corpus fetch mfcad`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stderr
)]

use std::collections::BTreeMap;
use std::path::PathBuf;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_hlr::{View, Visibility, prepare};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_p21::parse;
use scx_step::{ReadOptions, import};

const MANIFEST: &str = include_str!("../../../corpus/manifest.tsv");

fn sample() -> Vec<String> {
    MANIFEST
        .lines()
        .skip(1)
        .filter_map(|l| l.split('\t').next())
        .filter(|n| {
            n.starts_with("mfcad/")
                && std::path::Path::new(n)
                    .extension()
                    .is_some_and(|e| e.eq_ignore_ascii_case("step"))
        })
        .map(str::to_string)
        .collect()
}

#[test]
fn the_mfcad_sample_draws_with_no_uncertain_span() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the MFCAD sample is not drawn");
        return;
    };
    let names = sample();
    assert!(names.len() >= 400, "{}", names.len());
    let views = [
        (Vec3::new(-1.0, -1.0, -1.0), Vec3::new(0.0, 0.0, 1.0)),
        (Vec3::new(1.0, -2.0, 0.5), Vec3::new(0.0, 0.0, 1.0)),
        (Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 1.0, 0.0)),
    ];
    let doc = Document::default();
    let (mut files, mut drawn, mut spans, mut hidden) = (0usize, 0usize, 0usize, 0usize);
    let mut unbuilt = 0usize;
    let mut bad: Vec<String> = Vec::new();
    let mut pending: BTreeMap<String, usize> = BTreeMap::new();
    for name in &names {
        let Ok(text) = std::fs::read_to_string(dir.join(name)) else {
            eprintln!("{name} is not in the cache: the MFCAD sample is not drawn");
            return;
        };
        files += 1;
        let exchange = parse(&text)
            .unwrap_or_else(|e| panic!("{name}: {}", e.one_line()))
            .exchange;
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let Ok(got) = import(&exchange, &ReadOptions::default(), &mut cx) else {
            unbuilt += 1;
            continue;
        };
        unbuilt += got.unbuilt.len();
        for built in &got.built {
            let bodies = [(&built.body, Frame::WORLD)];
            for (d, up) in views {
                let view = View::new(d, up).unwrap();
                let scene = prepare(&bodies, &mut cx).unwrap();
                match scene.hidden_lines(&view, &mut cx) {
                    Ok(drawing) => {
                        drawn += 1;
                        if drawing.exhausted.is_some() || !drawing.unsupported.is_empty() {
                            bad.push(format!("{name}: exhausted or unsupported faces"));
                        }
                        for s in drawing.lines.iter().flat_map(|l| &l.spans) {
                            spans += 1;
                            match s.visibility {
                                Visibility::Visible => {}
                                Visibility::Hidden { .. } => hidden += 1,
                                Visibility::Pending(p) => {
                                    *pending.entry(format!("{p:?}")).or_default() += 1;
                                }
                                _ => bad.push(format!("{name}: an uncertain span in {d:?}")),
                            }
                        }
                    }
                    Err(e) => bad.push(format!("{name}: {e:?}")),
                }
            }
        }
    }
    eprintln!(
        "MFCAD sample: {files} files, {drawn} drawings, {spans} spans ({hidden} hidden), {unbuilt} bodies not built, pending {pending:?}"
    );
    assert!(
        bad.is_empty(),
        "{} failures: {:?}",
        bad.len(),
        &bad[..bad.len().min(10)]
    );
    assert!(pending.is_empty(), "{pending:?}");
}
