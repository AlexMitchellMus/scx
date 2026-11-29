// Written for solidcorex. Apache-2.0.
//! The file around the entities (research 79 DX10): what a DXF file needs besides its
//! entities for `AutoCAD` to open it without repair.
//!
//! - **R12 (`AC1009`)** keeps its minimal form: a header (`$ACADVER`, `$INSBASE`, `$CLAYER`,
//!   `$INSUNITS`), `TABLES` with the three tables an entity needs to name (`LTYPE` with the
//!   continuous line type, `LAYER` with layer `0` and the entities' layer, `STYLE` with the
//!   standard text style), `ENTITIES`, `EOF`. R12 has no handles.
//! - **R2000 (`AC1015`)** is the reference's minimal complete drawing: the header with
//!   `$HANDSEED`; an empty `CLASSES`; the nine tables (`VPORT` with `*Active`, `LTYPE` with
//!   `ByBlock`, `ByLayer` and `Continuous`, `LAYER`, `STYLE` with `Standard`, `VIEW` and `UCS`
//!   empty, `APPID` with `ACAD`, `DIMSTYLE` with `Standard`, `BLOCK_RECORD` with
//!   `*Model_Space` and `*Paper_Space`); the two blocks; the entities, each owned (group 330)
//!   by the model-space block record; and `OBJECTS`: the root dictionary with `ACAD_GROUP`
//!   and `ACAD_LAYOUT`, and the layouts `Model` and `Layout1` (each pointing at its block
//!   record, which points back).
//!
//! Every handle of the file model is fixed below `0x100` (the layers after the first from
//! `0x30`), the entities' handles run from `0x100`, and `$HANDSEED` is the next free one.

use core::fmt::Write as _;

use crate::units::Units;
use crate::write::Version;

/// How much of a file is written around the entities.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FileModel {
    /// `HEADER` (`$ACADVER`, and `$HANDSEED` for R2000), `ENTITIES`, `EOF`: DX4's file.
    Entities,
    /// The complete file of the version (see the module).
    Complete,
}

/// The handle of the model-space block record, the owner of every entity.
pub(crate) const MODEL_RECORD: u64 = 0x1F;
/// The first handle a layer after layer `0` takes.
const FIRST_LAYER: u64 = 0x30;
/// The `Normal` plot style placeholder, which every layer names.
const NORMAL_STYLE: u64 = 0x1E;
/// The plot style name dictionary.
const PLOT_STYLES: u64 = 0x19;

fn g(t: &mut String, code: i32, v: &str) {
    let _ = write!(t, "{code:>3}\n{v}\n");
}

fn real(t: &mut String, code: i32, x: f64) {
    g(
        t,
        code,
        &crate::spell_real(x).unwrap_or_else(|| "0.0".to_string()),
    );
}

/// `$MEASUREMENT`: 0 for English units (inch, foot, mile, microinch, mil, yard and the US
/// survey units), 1 for metric and the rest of the table; none for unitless or unknown.
fn measurement(units: &Units) -> Option<&'static str> {
    match units {
        Units::Known { code, .. } => Some(if matches!(code, 1 | 2 | 3 | 8 | 9 | 10 | 21..=24) {
            "0"
        } else {
            "1"
        }),
        _ => None,
    }
}

fn gh(t: &mut String, code: i32, h: u64) {
    let _ = write!(t, "{code:>3}\n{h:X}\n");
}

fn section(t: &mut String, name: &str) {
    g(t, 0, "SECTION");
    g(t, 2, name);
}

fn end(t: &mut String) {
    g(t, 0, "ENDSEC");
}

/// The layers of the file: `0` and the entities' layer (the same name, ASCII case aside,
/// is one layer).
fn layers(layer: &str) -> Vec<&str> {
    if layer.eq_ignore_ascii_case("0") {
        vec!["0"]
    } else {
        vec!["0", layer]
    }
}

fn header(
    t: &mut String,
    version: Version,
    units: &Units,
    layer: &str,
    seed: Option<u64>,
    extent: Option<[f64; 4]>,
) {
    section(t, "HEADER");
    g(t, 9, "$ACADVER");
    g(t, 1, version.acadver());
    if version == Version::R2000 {
        g(t, 9, "$DWGCODEPAGE");
        g(t, 3, "ANSI_1252");
    }
    g(t, 9, "$INSBASE");
    g(t, 10, "0.0");
    g(t, 20, "0.0");
    g(t, 30, "0.0");
    if let Some(s) = seed {
        g(t, 9, "$HANDSEED");
        gh(t, 5, s);
    }
    g(t, 9, "$CLAYER");
    g(t, 8, layer);
    g(t, 9, "$INSUNITS");
    g(t, 70, &units.code().to_string());
    // Imperial or metric, where the units say (an unstated unit says nothing).
    if let Some(m) = measurement(units) {
        g(t, 9, "$MEASUREMENT");
        g(t, 70, m);
    }
    if let Some([x0, y0, x1, y1]) = extent {
        for (name, x, y) in [("$EXTMIN", x0, y0), ("$EXTMAX", x1, y1)] {
            g(t, 9, name);
            real(t, 10, x);
            real(t, 20, y);
            g(t, 30, "0.0");
        }
    }
    end(t);
}

fn table(t: &mut String, name: &str, handle: u64, records: usize, extra: Option<usize>) {
    g(t, 0, "TABLE");
    g(t, 2, name);
    gh(t, 5, handle);
    g(t, 330, "0");
    g(t, 100, "AcDbSymbolTable");
    g(t, 70, &records.to_string());
    if let Some(n) = extra {
        g(t, 100, "AcDbDimStyleTable");
        g(t, 71, &n.to_string());
    }
}

fn record_head(t: &mut String, kind: &str, handle: u64, owner: u64, class: &str) {
    g(t, 0, kind);
    gh(t, 5, handle);
    gh(t, 330, owner);
    g(t, 100, "AcDbSymbolTableRecord");
    g(t, 100, class);
}

fn endtab(t: &mut String) {
    g(t, 0, "ENDTAB");
}

fn tables_r2000(t: &mut String, layer: &str, extent: Option<[f64; 4]>) {
    section(t, "TABLES");
    // VPORT
    table(t, "VPORT", 8, 1, None);
    record_head(t, "VPORT", 0x13, 8, "AcDbViewportTableRecord");
    g(t, 2, "*Active");
    g(t, 70, "0");
    // Looking down on the drawing's extent, so it opens zoomed to fit (the pin's lesson).
    let (centre, height) = match extent {
        Some([x0, y0, x1, y1]) => {
            let h = ((y1 - y0).max((x1 - x0) / 1.5) * 1.1).max(1.0);
            (
                [(x0 + x1) * 0.5, (y0 + y1) * 0.5],
                if h.is_finite() { h } else { 100.0 },
            )
        }
        None => ([0.0, 0.0], 100.0),
    };
    real(t, 12, centre[0]);
    real(t, 22, centre[1]);
    for (c, v) in [
        (10, "0.0"),
        (20, "0.0"),
        (11, "1.0"),
        (21, "1.0"),
        (13, "0.0"),
        (23, "0.0"),
        (14, "10.0"),
        (24, "10.0"),
        (15, "10.0"),
        (25, "10.0"),
        (16, "0.0"),
        (26, "0.0"),
        (36, "1.0"),
        (17, "0.0"),
        (27, "0.0"),
        (37, "0.0"),
        (41, "1.5"),
        (42, "50.0"),
        (43, "0.0"),
        (44, "0.0"),
        (50, "0.0"),
        (51, "0.0"),
        (71, "0"),
        (72, "1000"),
        (73, "1"),
        (74, "3"),
        (75, "0"),
        (76, "0"),
        (77, "0"),
        (78, "0"),
    ] {
        g(t, c, v);
    }
    real(t, 40, height);
    endtab(t);
    // LTYPE
    table(t, "LTYPE", 5, 3, None);
    for (h, name, desc) in [
        (0x14, "ByBlock", ""),
        (0x15, "ByLayer", ""),
        (0x16, "Continuous", "Solid line"),
    ] {
        record_head(t, "LTYPE", h, 5, "AcDbLinetypeTableRecord");
        g(t, 2, name);
        g(t, 70, "0");
        g(t, 3, desc);
        g(t, 72, "65");
        g(t, 73, "0");
        g(t, 40, "0.0");
    }
    endtab(t);
    // LAYER
    let ls = layers(layer);
    table(t, "LAYER", 2, ls.len(), None);
    for (k, name) in ls.iter().enumerate() {
        let h = if k == 0 { 0x10 } else { FIRST_LAYER + k as u64 };
        record_head(t, "LAYER", h, 2, "AcDbLayerTableRecord");
        g(t, 2, name);
        g(t, 70, "0");
        g(t, 62, "7");
        g(t, 6, "Continuous");
        // R2000 wants a lineweight and a plot style on every layer (-3: the default weight;
        // the style is the `Normal` placeholder in OBJECTS).
        g(t, 370, "-3");
        gh(t, 390, NORMAL_STYLE);
    }
    endtab(t);
    // STYLE
    table(t, "STYLE", 3, 1, None);
    record_head(t, "STYLE", 0x11, 3, "AcDbTextStyleTableRecord");
    for (c, v) in [
        (2, "Standard"),
        (70, "0"),
        (40, "0.0"),
        (41, "1.0"),
        (50, "0.0"),
        (71, "0"),
        (42, "2.5"),
        (3, "txt"),
        (4, ""),
    ] {
        g(t, c, v);
    }
    endtab(t);
    // VIEW, UCS: empty
    table(t, "VIEW", 6, 0, None);
    endtab(t);
    table(t, "UCS", 7, 0, None);
    endtab(t);
    // APPID
    table(t, "APPID", 9, 1, None);
    record_head(t, "APPID", 0x12, 9, "AcDbRegAppTableRecord");
    g(t, 2, "ACAD");
    g(t, 70, "0");
    endtab(t);
    // DIMSTYLE (the record's handle is group 105)
    table(t, "DIMSTYLE", 0xA, 1, Some(1));
    g(t, 0, "DIMSTYLE");
    gh(t, 105, 0x17);
    gh(t, 330, 0xA);
    g(t, 100, "AcDbSymbolTableRecord");
    g(t, 100, "AcDbDimStyleTableRecord");
    g(t, 2, "Standard");
    g(t, 70, "0");
    endtab(t);
    // BLOCK_RECORD
    table(t, "BLOCK_RECORD", 1, 2, None);
    record_head(t, "BLOCK_RECORD", 0x1F, 1, "AcDbBlockTableRecord");
    g(t, 2, "*Model_Space");
    gh(t, 340, 0x22);
    record_head(t, "BLOCK_RECORD", 0x1B, 1, "AcDbBlockTableRecord");
    g(t, 2, "*Paper_Space");
    gh(t, 340, 0x23);
    endtab(t);
    end(t);
}

fn blocks_r2000(t: &mut String) {
    section(t, "BLOCKS");
    for (name, record, begin, endblk, paper) in [
        ("*Model_Space", 0x1F, 0x20, 0x21, false),
        ("*Paper_Space", 0x1B, 0x1C, 0x1D, true),
    ] {
        g(t, 0, "BLOCK");
        gh(t, 5, begin);
        gh(t, 330, record);
        g(t, 100, "AcDbEntity");
        if paper {
            g(t, 67, "1");
        }
        g(t, 8, "0");
        g(t, 100, "AcDbBlockBegin");
        g(t, 2, name);
        g(t, 70, "0");
        g(t, 10, "0.0");
        g(t, 20, "0.0");
        g(t, 30, "0.0");
        g(t, 3, name);
        g(t, 1, "");
        g(t, 0, "ENDBLK");
        gh(t, 5, endblk);
        gh(t, 330, record);
        g(t, 100, "AcDbEntity");
        if paper {
            g(t, 67, "1");
        }
        g(t, 8, "0");
        g(t, 100, "AcDbBlockEnd");
    }
    end(t);
}

fn layout(t: &mut String, handle: u64, name: &str, model: bool, tab: i32, record: u64) {
    g(t, 0, "LAYOUT");
    gh(t, 5, handle);
    g(t, 102, "{ACAD_REACTORS");
    gh(t, 330, 0x1A);
    g(t, 102, "}");
    gh(t, 330, 0x1A);
    g(t, 100, "AcDbPlotSettings");
    for (c, v) in [
        (1, ""),
        (2, "none_device"),
        (4, ""),
        (6, ""),
        (40, "0.0"),
        (41, "0.0"),
        (42, "0.0"),
        (43, "0.0"),
        (44, "420.0"),
        (45, "297.0"),
        (46, "0.0"),
        (47, "0.0"),
        (48, "0.0"),
        (49, "0.0"),
        (140, "0.0"),
        (141, "0.0"),
        (142, "1.0"),
        (143, "1.0"),
    ] {
        g(t, c, v);
    }
    g(t, 70, if model { "1024" } else { "0" });
    for (c, v) in [
        (72, "0"),
        (73, "0"),
        (74, "5"),
        (7, ""),
        (75, "16"),
        (147, "1.0"),
        (148, "0.0"),
        (149, "0.0"),
    ] {
        g(t, c, v);
    }
    g(t, 100, "AcDbLayout");
    g(t, 1, name);
    g(t, 70, "1");
    g(t, 71, &tab.to_string());
    for (c, v) in [
        (10, "0.0"),
        (20, "0.0"),
        (11, "420.0"),
        (21, "297.0"),
        (12, "0.0"),
        (22, "0.0"),
        (32, "0.0"),
        (14, "1.0E20"),
        (24, "1.0E20"),
        (34, "1.0E20"),
        (15, "-1.0E20"),
        (25, "-1.0E20"),
        (35, "-1.0E20"),
        (146, "0.0"),
        (13, "0.0"),
        (23, "0.0"),
        (33, "0.0"),
        (16, "1.0"),
        (26, "0.0"),
        (36, "0.0"),
        (17, "0.0"),
        (27, "1.0"),
        (37, "0.0"),
        (76, "0"),
    ] {
        g(t, c, v);
    }
    gh(t, 330, record);
}

fn objects_r2000(t: &mut String) {
    section(t, "OBJECTS");
    // The root dictionary.
    g(t, 0, "DICTIONARY");
    gh(t, 5, 0xC);
    g(t, 330, "0");
    g(t, 100, "AcDbDictionary");
    g(t, 281, "1");
    g(t, 3, "ACAD_GROUP");
    gh(t, 350, 0xD);
    g(t, 3, "ACAD_LAYOUT");
    gh(t, 350, 0x1A);
    g(t, 3, "ACAD_PLOTSTYLENAME");
    gh(t, 350, PLOT_STYLES);
    // ACAD_GROUP: empty.
    g(t, 0, "DICTIONARY");
    gh(t, 5, 0xD);
    gh(t, 330, 0xC);
    g(t, 100, "AcDbDictionary");
    g(t, 281, "1");
    // ACAD_LAYOUT: the two layouts.
    g(t, 0, "DICTIONARY");
    gh(t, 5, 0x1A);
    gh(t, 330, 0xC);
    g(t, 100, "AcDbDictionary");
    g(t, 281, "1");
    g(t, 3, "Layout1");
    gh(t, 350, 0x23);
    g(t, 3, "Model");
    gh(t, 350, 0x22);
    // The plot style names, `Normal` the default.
    g(t, 0, "ACDBDICTIONARYWDFLT");
    gh(t, 5, PLOT_STYLES);
    gh(t, 330, 0xC);
    g(t, 100, "AcDbDictionary");
    g(t, 281, "1");
    g(t, 3, "Normal");
    gh(t, 350, NORMAL_STYLE);
    g(t, 100, "AcDbDictionaryWithDefault");
    gh(t, 340, NORMAL_STYLE);
    g(t, 0, "ACDBPLACEHOLDER");
    gh(t, 5, NORMAL_STYLE);
    gh(t, 330, PLOT_STYLES);
    layout(t, 0x22, "Model", true, 0, 0x1F);
    layout(t, 0x23, "Layout1", false, 1, 0x1B);
    end(t);
}

fn tables_r12(t: &mut String, layer: &str) {
    section(t, "TABLES");
    g(t, 0, "TABLE");
    g(t, 2, "LTYPE");
    g(t, 70, "1");
    g(t, 0, "LTYPE");
    g(t, 2, "CONTINUOUS");
    g(t, 70, "0");
    g(t, 3, "Solid line");
    g(t, 72, "65");
    g(t, 73, "0");
    g(t, 40, "0.0");
    endtab(t);
    let ls = layers(layer);
    g(t, 0, "TABLE");
    g(t, 2, "LAYER");
    g(t, 70, &ls.len().to_string());
    for name in &ls {
        g(t, 0, "LAYER");
        g(t, 2, name);
        g(t, 70, "0");
        g(t, 62, "7");
        g(t, 6, "CONTINUOUS");
    }
    endtab(t);
    g(t, 0, "TABLE");
    g(t, 2, "STYLE");
    g(t, 70, "1");
    for (c, v) in [
        (0, "STYLE"),
        (2, "STANDARD"),
        (70, "0"),
        (40, "0.0"),
        (41, "1.0"),
        (50, "0.0"),
        (71, "0"),
        (42, "0.2"),
        (3, "txt"),
        (4, ""),
    ] {
        g(t, c, v);
    }
    endtab(t);
    end(t);
}

/// The text before the entities: the header, and for a complete file the tables and blocks.
/// `seed` is `$HANDSEED` (R2000), known only after the entities are written.
fn classes(t: &mut String) {
    section(t, "CLASSES");
    // The object types OBJECTS holds that are not built in: record name, class, application,
    // proxy flags, was-a-proxy, is-an-entity.
    for (record, class) in [
        ("ACDBDICTIONARYWDFLT", "AcDbDictionaryWithDefault"),
        ("ACDBPLACEHOLDER", "AcDbPlaceHolder"),
        ("LAYOUT", "AcDbLayout"),
    ] {
        g(t, 0, "CLASS");
        g(t, 1, record);
        g(t, 2, class);
        g(t, 3, "ObjectDBX Classes");
        g(t, 90, "0");
        g(t, 280, "0");
        g(t, 281, "0");
    }
    end(t);
}

pub(crate) fn before(
    version: Version,
    model: FileModel,
    units: &Units,
    layer: &str,
    seed: Option<u64>,
    extent: Option<[f64; 4]>,
) -> String {
    let mut t = String::new();
    header(&mut t, version, units, layer, seed, extent);
    if model == FileModel::Complete {
        match version {
            Version::R2000 => {
                classes(&mut t);
                tables_r2000(&mut t, layer, extent);
                blocks_r2000(&mut t);
            }
            Version::R12 => tables_r12(&mut t, layer),
        }
    }
    section(&mut t, "ENTITIES");
    t
}

/// The text after the entities, from `ENDSEC` of `ENTITIES` to `EOF`.
pub(crate) fn after(version: Version, model: FileModel) -> String {
    let mut t = String::new();
    end(&mut t);
    if model == FileModel::Complete && version == Version::R2000 {
        objects_r2000(&mut t);
    }
    g(&mut t, 0, "EOF");
    t
}
