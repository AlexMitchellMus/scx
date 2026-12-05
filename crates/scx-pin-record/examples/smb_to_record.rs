// Written for solidcorex. Apache-2.0.
//! One-off converter (record-small slice 4, PT302): the four SMLib `.smb` bodies the defeature
//! replay needs, read by the pinned solidcore and written once as the pin's B-rep record, which
//! `scx-import-sc` opens. The format is not kernel work in scx (Brett 12-04); this runs only at
//! the pin, to make `crates/scx-difftest/tests/data/defeature-inputs/*.json.gz`.
//!
//! Run: `cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example smb_to_record -- <TestFiles/pt_TestFiles dir>`.
//! Each output is gzip of `{"b0": <record>, "faces": [..]}`: `faces[i]` is the record face of the
//! pin's `i`th face (`topology::brep::p1::faces` order, which the pin's tests index by).

// A one-off converter run by hand at the pin: a missing input or a failed read ends it.
#![allow(clippy::expect_used)]

use std::io::Write as _;
use std::path::{Path, PathBuf};

use solidcore::Brep;
use solidcore::geom::attribute::AttributeStore;
use solidcore::kernel::Kernel;
use solidcore::topology::brep::p1 as bp1;
use solidcore::topology::brep::p7::read_from_file;
use solidcore::topology::brep::p10::TopologyEnv;
use solidcore::topology::database_io::FileType;
use solidcore::topology::topology::NotifyRecords;

/// The files the pin's `issue_3218_defeature_limits.rs` and `issue_3093_extrusion_defeature.rs`
/// read, and the name each is written under.
const FILES: [(&str, &str); 4] = [
    ("box_with_large_fillet", "box_with_large_fillet.smb"),
    ("fillet1019", "Fillet/fillet1019.smb"),
    ("cyl_on_box_w_fillet", "Fillet/cyl_on_box_w_fillet.smb"),
    ("defeature_extrusion", "Defeature/extrusion.smb"),
];

fn main() {
    let dir = PathBuf::from(std::env::args().nth(1).expect("the pt_TestFiles directory"));
    let out =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../scx-difftest/tests/data/defeature-inputs");
    std::fs::create_dir_all(&out).expect("output directory");
    for (name, file) in FILES {
        let bytes = std::fs::read(dir.join(file)).expect("the .smb file");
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
        b.use_arena_naming().expect("arena naming");
        let kernel_faces = bp1::faces(&b, None).expect("faces");
        let (record, order) = solidcore_convert::brep::to_record(&mut k, &mut b).expect("record");
        let faces: Vec<usize> = kernel_faces
            .iter()
            .map(|f| {
                order
                    .faces
                    .iter()
                    .position(|g| g == f)
                    .expect("face in record")
            })
            .collect();
        let json = serde_json::json!({ "b0": record, "faces": faces });
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::best());
        gz.write_all(json.to_string().as_bytes()).expect("gzip");
        let path = out.join(format!("{name}.json.gz"));
        std::fs::write(&path, gz.finish().expect("gzip")).expect("write");
        println!("{name}: {} faces -> {}", faces.len(), path.display());
    }
}
