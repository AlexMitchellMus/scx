// Written for solidcorex. Apache-2.0.
//! One-off recorder (blend-misc9 slice 2): the pin's `blend.feature_executive` golden fixtures
//! (`solidcore/fixtures/blend.feature_executive/*.json`, 149 scripts on SMLib `.smb` solids),
//! run once through the pinned solidcore's `FeatureExecutive`, and written for scx's
//! `t_feature_executive_replay`:
//! - each `.smb` the scripts read, as the pin's B-rep record with its face and edge orders, to
//!   `crates/scx-difftest/tests/data/defeature-inputs/fe-<stem>.json.gz`
//!   (`{"b0": record, "faces": [..], "edges": [..]}`: `faces[i]` is the record face of the pin's
//!   `i`th face, `edges[i]` the record edge of its `i`th edge, the `p1` orders the scripts index);
//! - every script with the pin's outcome, to
//!   `crates/scx-difftest/tests/data/defeature-inputs/feature_executive_pin.json`: whether each
//!   `AddFeature` made a feature, each op's error (or none), the features left, and the volumes
//!   of the base and of every feature B-rep afterwards (`brep_volume_default`, 1e-9).
//!
//! The SMLib file format itself is not read by scx (Brett 12-04); this runs only at the pin.
//! Run: `cargo run --release --manifest-path crates/scx-pin-record/Cargo.toml --example feature_executive_record`.

// A one-off recorder run by hand at the pin: a missing input or a failed read ends it.
#![allow(clippy::expect_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::io::Write as _;
use std::path::Path;

use serde_json::{Value, json};
use solidcore::Brep;
use solidcore::blend::feature_executive::{FeatureExecutive, FeatureLoop, RebuildBrepType};
use solidcore::geom::attribute::AttributeStore;
use solidcore::kernel::Kernel;
use solidcore::mass::integrator::properties::brep_volume_default;
use solidcore::topology::brep::p1 as bp1;
use solidcore::topology::brep::p7::read_from_file;
use solidcore::topology::brep::p10::TopologyEnv;
use solidcore::topology::database_io::FileType;
use solidcore::topology::topology::NotifyRecords;
use solidcore::topology::{EdgeId, FaceId};

/// The volume accuracy asked of the pin.
const ACCURACY: f64 = 1e-9;

/// The fixture files, under the pin's `solidcore/fixtures/blend.feature_executive`.
const FIXTURES: [&str; 3] = ["upstream.json", "generated.json", "mitred_rounds.json"];

#[expect(
    clippy::expect_used,
    reason = "a one-off recorder: any failure stops it"
)]
fn read(path: &Path) -> (Kernel, Brep) {
    let bytes = std::fs::read(path).expect("the .smb file");
    let mut k = Kernel::default();
    let mut b = Brep::new_with_infinite_region().expect("brep");
    let mut records = NotifyRecords::new();
    let mut attributes = AttributeStore::default();
    let key = solidcore::topology::loopuse::notify_ref;
    let mut env = TopologyEnv {
        all_attributes: &[],
        attributes: &mut attributes,
        key_of: &key,
        records: &mut records,
        next_key: 1 << 50,
    };
    read_from_file(&mut k, &mut b, bytes, FileType::Ascii, false, &mut env).expect("read");
    (k, b)
}

/// The input name a script's file is written under.
fn stem(file: &str) -> String {
    let name = file.rsplit('/').next().unwrap_or(file);
    format!("fe-{}", name.trim_end_matches(".smb").to_lowercase())
}

#[expect(
    clippy::expect_used,
    reason = "a one-off recorder: any failure stops it"
)]
fn write_input(path: &Path, out: &Path, name: &str) {
    let (mut k, mut b) = read(path);
    b.use_arena_naming().expect("arena naming");
    let kernel_faces = bp1::faces(&b, None).expect("faces");
    let kernel_edges = bp1::edges(&b, None).expect("edges");
    let (record, order) = solidcore_convert::brep::to_record(&mut k, &mut b).expect("record");
    let at = |f: &FaceId| order.faces.iter().position(|g| g == f);
    let faces: Vec<Option<usize>> = kernel_faces.iter().map(at).collect();
    let edges: Vec<Option<usize>> = kernel_edges
        .iter()
        .map(|e| order.edges.iter().position(|g| g == e))
        .collect();
    let j = json!({ "b0": record, "faces": faces, "edges": edges });
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::best());
    gz.write_all(j.to_string().as_bytes()).expect("gzip");
    let file = out.join(format!("{name}.json.gz"));
    std::fs::write(&file, gz.finish().expect("gzip")).expect("write");
    println!("{name}: {} faces, {} edges", faces.len(), edges.len());
}

fn rb(t: u64) -> Option<RebuildBrepType> {
    Some(match t {
        0 => RebuildBrepType::None,
        1 => RebuildBrepType::PlanarCap,
        2 => RebuildBrepType::ExtendSurface,
        3 => RebuildBrepType::FromOtherBrep,
        _ => return None,
    })
}

fn u(v: &Value, key: &str, default: u64) -> u64 {
    v.get(key).and_then(Value::as_u64).unwrap_or(default)
}

fn list(v: &Value, key: &str) -> Vec<usize> {
    v.get(key)
        .and_then(Value::as_array)
        .map_or_else(Vec::new, |a| {
            a.iter()
                .filter_map(|x| x.as_u64().and_then(|x| usize::try_from(x).ok()))
                .collect()
        })
}

fn volume(k: &Kernel, b: &mut Brep) -> Value {
    match brep_volume_default(k, b, ACCURACY) {
        Ok(v) => json!(v),
        Err(e) => json!(format!("error: {e}")),
    }
}

/// The pin's outcome of one script (`blend_feature_executive.rs`'s `run_script`, attributes
/// left out: scripts with attributes are recorded but not run).
fn run(path: &Path, inputs: &Value) -> Value {
    if inputs
        .get("attributes")
        .and_then(Value::as_array)
        .is_some_and(|a| !a.is_empty())
    {
        return json!({ "skipped": "attributes" });
    }
    let (mut k, mut b) = read(path);
    let faces = bp1::faces(&b, None).unwrap_or_default();
    let edges = bp1::edges(&b, None).unwrap_or_default();
    let face_at = |i: usize| faces.get(i).copied();
    let edge_list =
        |v: &[usize]| -> Option<Vec<EdgeId>> { v.iter().map(|&i| edges.get(i).copied()).collect() };
    let mut made = Vec::new();
    let mut ops = Vec::new();
    let breps = {
        let Ok(mut ex) = FeatureExecutive::new(&mut k, &mut b) else {
            return json!({ "skipped": "executive" });
        };
        let empty = Vec::new();
        for f in inputs
            .get("features")
            .and_then(Value::as_array)
            .unwrap_or(&empty)
        {
            let kind = f.get("kind").and_then(Value::as_str).unwrap_or("faces");
            let (Some(base), Some(feat)) = (rb(u(f, "base_rb", 2)), rb(u(f, "feat_rb", 3))) else {
                return json!({ "skipped": "rebuild type" });
            };
            let got = match kind {
                "faces" => {
                    let Some(fs) = list(f, "faces")
                        .into_iter()
                        .map(face_at)
                        .collect::<Option<Vec<FaceId>>>()
                    else {
                        return json!({ "skipped": "past the fixture" });
                    };
                    ex.add_feature(&mut k, &fs, base, feat)
                }
                "edges" => {
                    let (Some(es), Some(face)) = (
                        edge_list(&list(f, "edges")),
                        face_at(usize::try_from(u(f, "face", 0)).unwrap_or(usize::MAX)),
                    ) else {
                        return json!({ "skipped": "past the fixture" });
                    };
                    ex.add_feature_with_edges(&mut k, face, &es, base, feat)
                }
                _ => {
                    let mut loops = Vec::new();
                    for l in f.get("loops").and_then(Value::as_array).unwrap_or(&empty) {
                        let (Some(es), Some(lb), Some(lf)) = (
                            edge_list(&list(l, "edges")),
                            rb(u(l, "base_rb", 0)),
                            rb(u(l, "feat_rb", 0)),
                        ) else {
                            return json!({ "skipped": "past the fixture" });
                        };
                        loops.push(FeatureLoop::new(es, lb, lf));
                    }
                    let Some(face) =
                        face_at(usize::try_from(u(f, "face", 0)).unwrap_or(usize::MAX))
                    else {
                        return json!({ "skipped": "past the fixture" });
                    };
                    ex.add_feature_with_loops(&mut k, face, &loops)
                }
            };
            made.push(match got {
                Ok(Some(_)) => json!(true),
                Ok(None) => json!(false),
                Err(e) => json!(format!("error: {e}")),
            });
        }
        for op in inputs
            .get("ops")
            .and_then(Value::as_array)
            .unwrap_or(&empty)
        {
            let name = op.get("op").and_then(Value::as_str).unwrap_or("");
            let t = rb(u(op, "t", 9));
            let d = op.get("d").and_then(Value::as_f64).unwrap_or(0.0);
            let status = |r: solidcore::Result<()>| match r {
                Ok(()) => Value::Null,
                Err(e) => json!(format!("{e}")),
            };
            match (name, t) {
                ("defeature", _) => {
                    let r = ex.do_defeature(&mut k).map(|kept| kept.len());
                    let kept = r.as_ref().ok().copied();
                    ops.push(json!({
                        "op": name,
                        "error": status(r.map(drop)),
                        "kept": kept,
                        "features": ex.features().len(),
                    }));
                }
                ("restore", _) => {
                    let r = ex.restore_features(&mut k);
                    ops.push(json!({ "op": name, "error": status(r) }));
                }
                ("set_base_rb", Some(t)) => ex.set_base_rb_type(t),
                ("set_feature_rb", Some(t)) => ex.set_feature_rb_type(t),
                ("set_base_ext_dist", _) => ex.set_base_ext_dist(d),
                ("set_feature_ext_dist", _) => ex.set_feature_ext_dist(d),
                _ => return json!({ "skipped": format!("op {name}") }),
            }
        }
        ex.into_feature_breps()
    };
    let base = volume(&k, &mut b);
    let features: Vec<Value> = breps
        .into_iter()
        .map(|fb| fb.map_or(Value::Null, |mut fb| volume(&k, &mut fb)))
        .collect();
    json!({ "made": made, "ops": ops, "base_volume": base, "feature_volumes": features })
}

#[expect(
    clippy::expect_used,
    reason = "a one-off recorder: any failure stops it"
)]
fn main() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let pin = root.join("../../../sc-wt/scx-pin-303f928276/solidcore");
    let fixtures = pin.join("fixtures/blend.feature_executive");
    let files = pin.join("upstream/TestFiles/pt_TestFiles");
    let out = root.join("../scx-difftest/tests/data/defeature-inputs");
    let mut inputs: BTreeMap<String, std::path::PathBuf> = BTreeMap::new();
    let mut cases = Vec::new();
    for fixture in FIXTURES {
        let text = std::fs::read_to_string(fixtures.join(fixture)).expect("fixture");
        let j: Value = serde_json::from_str(&text).expect("fixture json");
        for case in j["cases"].as_array().expect("cases") {
            let name = case["name"].as_str().expect("case name").to_owned();
            let i = &case["inputs"];
            let file = i["file"].as_str().unwrap_or("Defeature/defillet.smb");
            let path = if let Some(own) = file.strip_prefix("fixtures/") {
                pin.join("fixtures").join(own)
            } else {
                files.join(file)
            };
            let input = stem(file);
            inputs.entry(input.clone()).or_insert_with(|| path.clone());
            let outcome = run(&path, i);
            println!("{fixture} {name}: {outcome}");
            let mut inputs_kept = i.clone();
            if let Some(o) = inputs_kept.as_object_mut() {
                o.remove("file");
            }
            cases.push(json!({
                "name": name,
                "fixture": fixture,
                "input": input,
                "inputs": inputs_kept,
                "pin": outcome,
            }));
        }
    }
    for (name, path) in &inputs {
        write_input(path, &out, name);
    }
    let text = serde_json::to_string_pretty(&json!({ "cases": cases })).expect("json");
    std::fs::write(out.join("feature_executive_pin.json"), text + "\n").expect("write");
}
