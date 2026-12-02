# 88-data

Raw data behind `../88-pin-port-inventory.md` (task PI1, 2026-12-02). Pin paths are relative to the pin's kernel crate
(`solidcore/crates/solidcore/src/`) unless the column says otherwise.

| File | What it is | Trust |
|---|---|---|
| `pt_rows.tsv` | the PT rows: id, tier, area, what, pin paths, pin LOC, estimated scx LOC, home, dependencies, app use, corpus cases, 81 test counts, notes | LOC and case counts MEASURED; estimates and homes JUDGED |
| `pin_kernel_files.tsv` | every non-test file of the pin's kernel crate with its research-56 crate and non-test lines (lines before the first `#[cfg(test)]`) | MEASURED |
| `ops_pub_fns.tsv` | every `pub fn` of the pin's `solidcore-ops` (639), with the count of identifier hits in the app crates outside tests (`app_refs`) and in scx outside tests (`scx_same_name`) | MEASURED as name matches only: a rename or a name collision misleads, so use it as a checklist, never as a verdict |
