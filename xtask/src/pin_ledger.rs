// Written for solidcorex. Apache-2.0.
//! `cargo xtask pin-ledger`: the function-level ledger of the pin (research 88, "§7 function ledger").
//!
//! Every non-test function of the pin's kernel crates (free functions, inherent and trait impl
//! methods, trait default methods and functions nested in a function body) has one row in
//! `docs/research/88-data/pin_fn_ledger.tsv`, saying whether its logic has landed in scx.
//!
//! Each crate is parsed with `syn` from its `lib.rs` down its module tree (inline and file
//! modules, `#[path]`); items under `#[cfg(test)]` and `#[test]` functions are skipped, and so are
//! `tests/`, `benches/`, `examples/` and binaries, which the walk never reaches. A function's key is
//! `crate::module::path::Owner::name`, where the owner is the impl's self type (`Type`), or
//! `<Type as Trait>` for a trait impl, or the trait for a default method, or the enclosing
//! function for a nested one; a repeated key gets `#2`, `#3`, ... in source order. Its lines run
//! from the `fn` signature to the closing brace, less the lines of functions nested in it.
//!
//! - `--check <pin-dir>` fails when a pin function has no ledger row, a row names a state outside
//!   the vocabulary, or a `ported`, `partial` or `duplicate` row names an scx function (`scx_...`)
//!   or pin function (`pin:...`) that does not exist. Rows for functions the pin no longer has are
//!   counted, not checked. With no pin at `<pin-dir>` it prints why and succeeds.
//! - `--list <pin-dir>` prints the pin's function table (TSV), the input the ledger is built from.
//! - `--list-scx` prints the same table for scx's library crates.
//!
//! `--list` and `--list-scx` also take `--tokens <file>`, which writes each function's body as
//! a shape token stream (identifiers other than keywords and called names abstracted to `$`,
//! literals to `L`) for duplicate detection.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use proc_macro2::{Delimiter, TokenStream, TokenTree};
use quote::ToTokens;
use syn::ext::IdentExt;
use syn::spanned::Spanned;
use syn::visit::Visit;

use super::read;

/// The ledger, relative to the workspace root.
const LEDGER: &str = "docs/research/88-data/pin_fn_ledger.tsv";

/// The pin's kernel crates, under `solidcore/crates/` of the pin checkout, each with the path its
/// keys start with. The goldens runner, the diagnostics tool and the pin's xtask are tools, not
/// kernel. The kernel and the blend, offset and sweep crates split from it (#25327, #25442,
/// #25505) are keyed by the `solidcore` facade that re-exports them, so a function keeps its key
/// when it moves between them; a key two of them share takes `#n` in this order. The neutral
/// crates split out after 303f928276 (`cad-nurbs` #27589, `cad-geom` #27813, `cad-mesh` #27538,
/// `cad-refusals`, `solidcore-failure` #26861) are keyed by their own names; a crate the pin
/// checkout lacks is skipped.
const PIN_CRATES: &[(&str, &str)] = &[
    ("solidcore-kernel", "solidcore"),
    ("solidcore-blend", "solidcore"),
    ("solidcore-offset", "solidcore"),
    ("solidcore-sweep", "solidcore"),
    ("solidcore", "solidcore"),
    ("solidcore-ops", "solidcore_ops"),
    ("solidcore-ssi", "solidcore_ssi"),
    ("solidcore-tess", "solidcore_tess"),
    ("solidcore-step", "solidcore_step"),
    ("solidcore-step-export", "solidcore_step_export"),
    ("solidcore-record", "solidcore_record"),
    ("solidcore-convert", "solidcore_convert"),
    ("solidcore-cadir", "solidcore_cadir"),
    ("cad-values", "cad_values"),
    ("cad-nurbs", "cad_nurbs"),
    ("cad-geom", "cad_geom"),
    ("cad-mesh", "cad_mesh"),
    ("cad-refusals", "cad_refusals"),
    ("solidcore-failure", "solidcore_failure"),
];

/// The states a ledger row may take (research 88 PI2 as built); `unmapped` is Open.
const STATES: &[&str] = &[
    "ported",
    "partial",
    "not-ported",
    "duplicate",
    "replaced",
    "not-needed",
    "unmapped",
];

const KEYWORDS: &[&str] = &[
    "as", "async", "await", "break", "const", "continue", "crate", "dyn", "else", "enum", "extern",
    "false", "fn", "for", "if", "impl", "in", "let", "loop", "match", "mod", "move", "mut", "pub",
    "ref", "return", "self", "Self", "static", "struct", "super", "trait", "true", "type",
    "unsafe", "use", "where", "while", "Some", "None", "Ok", "Err",
];

/// One function of a parsed crate.
pub(crate) struct Func {
    krate: String,
    file: String,
    key: String,
    kind: &'static str,
    line: usize,
    body: usize,
    end: usize,
    loc: usize,
    exact: u64,
    shape: u64,
    ntok: usize,
    refs: BTreeSet<String>,
    tokens: String,
}

struct Walk {
    krate: String,
    krate_ident: String,
    src: PathBuf,
    out: Vec<Func>,
    seen: BTreeMap<String, usize>,
    /// Keys and lines only (`--check`): skip the body hashes and tokens.
    light: bool,
}

pub(crate) fn is_test(attrs: &[syn::Attribute]) -> bool {
    attrs.iter().any(|a| {
        if a.path().is_ident("test") {
            return true;
        }
        if !a.path().is_ident("cfg") {
            return false;
        }
        let syn::Meta::List(l) = &a.meta else {
            return false;
        };
        let t = l.tokens.to_string().replace(' ', "");
        t == "test"
            || t == "doctest"
            || (t.starts_with("all(") && t.contains("test") && !t.contains("not(test)"))
    })
}

pub(crate) fn path_attr(attrs: &[syn::Attribute]) -> Option<String> {
    attrs.iter().find_map(|a| {
        if !a.path().is_ident("path") {
            return None;
        }
        match &a.meta {
            syn::Meta::NameValue(nv) => match &nv.value {
                syn::Expr::Lit(syn::ExprLit {
                    lit: syn::Lit::Str(s),
                    ..
                }) => Some(s.value()),
                _ => None,
            },
            _ => None,
        }
    })
}

/// Where a file module's children live: beside `lib.rs` / `mod.rs`, else in a directory named
/// after the file.
pub(crate) fn child_dir(file: &Path) -> PathBuf {
    let stem = file.file_stem().and_then(|s| s.to_str()).unwrap_or("");
    let dir = file.parent().map_or_else(PathBuf::new, Path::to_path_buf);
    if stem == "lib" || stem == "mod" || stem == "main" {
        dir
    } else {
        dir.join(stem)
    }
}

fn type_name(ty: &syn::Type) -> String {
    match ty {
        syn::Type::Path(p) => p
            .path
            .segments
            .last()
            .map_or_else(|| "?".to_string(), |s| s.ident.to_string()),
        syn::Type::Reference(r) => type_name(&r.elem),
        syn::Type::Slice(s) => format!("[{}]", type_name(&s.elem)),
        syn::Type::Array(s) => format!("[{}]", type_name(&s.elem)),
        syn::Type::Tuple(t) => format!(
            "({})",
            t.elems.iter().map(type_name).collect::<Vec<_>>().join(",")
        ),
        syn::Type::Ptr(p) => type_name(&p.elem),
        other => other.to_token_stream().to_string().replace(' ', ""),
    }
}

fn impl_owner(i: &syn::ItemImpl) -> String {
    let ty = type_name(&i.self_ty);
    match &i.trait_ {
        Some((_, path, _)) => {
            let tr = path
                .segments
                .last()
                .map_or_else(|| "?".to_string(), |s| s.ident.to_string());
            format!("<{ty} as {tr}>")
        }
        None => ty,
    }
}

/// FNV-1a over the text: a stable body fingerprint across runs and hosts.
fn hash(t: &str) -> u64 {
    t.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// Every identifier in a token stream (macro bodies included): the names a function refers to.
fn idents(ts: TokenStream, out: &mut BTreeSet<String>) {
    for t in ts {
        match t {
            TokenTree::Ident(i) => {
                out.insert(i.to_string());
            }
            TokenTree::Group(g) => idents(g.stream(), out),
            _ => {}
        }
    }
}

/// The shape of a body: keywords, punctuation and called names kept; other names `$`, literals `L`.
fn shape(ts: TokenStream, out: &mut Vec<String>) {
    let toks: Vec<TokenTree> = ts.into_iter().collect();
    for (k, t) in toks.iter().enumerate() {
        match t {
            TokenTree::Ident(i) => {
                let s = i.to_string();
                let called = matches!(toks.get(k + 1), Some(TokenTree::Group(g)) if g.delimiter() == Delimiter::Parenthesis)
                    || matches!(toks.get(k + 1), Some(TokenTree::Punct(p)) if p.as_char() == '!');
                if called || KEYWORDS.contains(&s.as_str()) {
                    out.push(s);
                } else {
                    out.push("$".to_string());
                }
            }
            TokenTree::Literal(_) => out.push("L".to_string()),
            TokenTree::Punct(p) => out.push(p.as_char().to_string()),
            TokenTree::Group(g) => {
                let (o, c) = match g.delimiter() {
                    Delimiter::Parenthesis => ("(", ")"),
                    Delimiter::Brace => ("{", "}"),
                    Delimiter::Bracket => ("[", "]"),
                    Delimiter::None => ("", ""),
                };
                if !o.is_empty() {
                    out.push(o.to_string());
                }
                shape(g.stream(), out);
                if !c.is_empty() {
                    out.push(c.to_string());
                }
            }
        }
    }
}

/// The items nested in a function body (functions, impls, traits, modules), not descending into
/// them: each is walked as its own scope.
#[derive(Default)]
struct Nested<'a> {
    items: Vec<&'a syn::Item>,
}

impl<'a> Visit<'a> for Nested<'a> {
    fn visit_item(&mut self, i: &'a syn::Item) {
        self.items.push(i);
    }
}

impl Walk {
    fn rel(&self, p: &Path) -> String {
        p.strip_prefix(&self.src)
            .unwrap_or(p)
            .to_string_lossy()
            .replace('\\', "/")
    }

    fn file(&mut self, file: &Path, modpath: &[String]) -> Result<(), String> {
        let text = read(file)?;
        let ast = syn::parse_file(&text).map_err(|e| format!("{}: {e}", file.display()))?;
        if is_test(&ast.attrs) {
            return Ok(());
        }
        self.items(&ast.items, file, &child_dir(file), modpath, &[])
    }

    fn items(
        &mut self,
        items: &[syn::Item],
        file: &Path,
        dir: &Path,
        modpath: &[String],
        owner: &[String],
    ) -> Result<(), String> {
        for it in items {
            self.item(it, file, dir, modpath, owner)?;
        }
        Ok(())
    }

    fn item(
        &mut self,
        it: &syn::Item,
        file: &Path,
        dir: &Path,
        modpath: &[String],
        owner: &[String],
    ) -> Result<(), String> {
        match it {
            syn::Item::Fn(f) if !is_test(&f.attrs) => {
                self.func(&f.sig, &f.block, file, dir, modpath, owner, None, "fn")?;
            }
            syn::Item::Impl(i) if !is_test(&i.attrs) => {
                let o = impl_owner(i);
                let kind = if i.trait_.is_some() {
                    "trait-impl"
                } else {
                    "method"
                };
                for ii in &i.items {
                    if let syn::ImplItem::Fn(m) = ii
                        && !is_test(&m.attrs)
                    {
                        self.func(&m.sig, &m.block, file, dir, modpath, owner, Some(&o), kind)?;
                    }
                }
            }
            syn::Item::Trait(t) if !is_test(&t.attrs) => {
                let o = t.ident.to_string();
                for ti in &t.items {
                    if let syn::TraitItem::Fn(m) = ti
                        && let Some(b) = &m.default
                        && !is_test(&m.attrs)
                    {
                        self.func(
                            &m.sig,
                            b,
                            file,
                            dir,
                            modpath,
                            owner,
                            Some(&o),
                            "trait-default",
                        )?;
                    }
                }
            }
            syn::Item::Mod(m) if !is_test(&m.attrs) => {
                let mut p = modpath.to_vec();
                p.push(m.ident.unraw().to_string());
                if let Some((_, inner)) = &m.content {
                    self.items(
                        inner,
                        file,
                        &dir.join(m.ident.unraw().to_string()),
                        &p,
                        owner,
                    )?;
                } else {
                    let here = file.parent().map_or_else(PathBuf::new, Path::to_path_buf);
                    let target = if let Some(pa) = path_attr(&m.attrs) {
                        here.join(pa)
                    } else {
                        let a = dir.join(format!("{}.rs", m.ident.unraw()));
                        if a.exists() {
                            a
                        } else {
                            dir.join(m.ident.unraw().to_string()).join("mod.rs")
                        }
                    };
                    if target.exists() {
                        self.file(&target, &p)?;
                    } else {
                        return Err(format!(
                            "{}: module {} has no file",
                            file.display(),
                            m.ident
                        ));
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn func(
        &mut self,
        sig: &syn::Signature,
        block: &syn::Block,
        file: &Path,
        dir: &Path,
        modpath: &[String],
        outer: &[String],
        owner: Option<&str>,
        kind: &'static str,
    ) -> Result<usize, String> {
        let mut path = vec![self.krate_ident.clone()];
        path.extend(modpath.iter().cloned());
        path.extend(outer.iter().cloned());
        if let Some(o) = owner {
            path.push(o.to_string());
        }
        path.push(sig.ident.unraw().to_string());
        let mut key = path.join("::");
        let n = self.seen.entry(key.clone()).or_insert(0);
        *n += 1;
        if *n > 1 {
            key = format!("{key}#{n}");
        }
        let line = sig.span().start().line;
        let body = block.brace_token.span.open().start().line;
        let end = block.brace_token.span.close().end().line;
        let idx = self.out.len();
        let mut refs = BTreeSet::new();
        let mut sh = Vec::new();
        let mut exact = 0;
        if !self.light {
            let ts = block.to_token_stream();
            idents(ts.clone(), &mut refs);
            shape(ts.clone(), &mut sh);
            exact = hash(&ts.to_string());
        }
        self.out.push(Func {
            krate: self.krate.clone(),
            file: self.rel(file),
            key: key.clone(),
            kind: if outer.is_empty() { kind } else { "nested" },
            line,
            body,
            end,
            loc: end + 1 - line.min(end),
            exact,
            shape: hash(&sh.join(" ")),
            ntok: sh.len(),
            refs,
            tokens: sh.join(" "),
        });
        // Nested items: a nested fn's lines are its own, not its parent's.
        let mut nested = Nested::default();
        for s in &block.stmts {
            nested.visit_stmt(s);
        }
        let mut inner_outer = outer.to_vec();
        if let Some(o) = owner {
            inner_outer.push(o.to_string());
        }
        inner_outer.push(sig.ident.unraw().to_string());
        let before = self.out.len();
        for it in nested.items {
            self.item(it, file, dir, modpath, &inner_outer)?;
        }
        let nested_loc: usize = self.out.get(before..).map_or(0, |s| {
            s.iter()
                .filter(|f| f.key.starts_with(&key))
                .map(|f| f.loc)
                .sum()
        });
        if let Some(f) = self.out.get_mut(idx) {
            f.loc = f.loc.saturating_sub(nested_loc);
        }
        Ok(idx)
    }
}

/// Parse one crate from `src/lib.rs`.
fn parse_crate(dir: &Path, name: &str, ident: &str, light: bool) -> Result<Vec<Func>, String> {
    let src = dir.join("src");
    let mut w = Walk {
        krate: name.to_string(),
        krate_ident: ident.to_string(),
        src: src.clone(),
        out: Vec::new(),
        seen: BTreeMap::new(),
        light,
    };
    w.file(&src.join("lib.rs"), &[])?;
    Ok(w.out)
}

/// Parse several crates in parallel, one worker per crate, results in the given order.
fn parse_crates(crates: &[(PathBuf, String, String)], light: bool) -> Result<Vec<Func>, String> {
    let parts: Vec<Result<Vec<Func>, String>> = std::thread::scope(|s| {
        let handles: Vec<_> = crates
            .iter()
            .map(|(d, n, i)| s.spawn(move || parse_crate(d, n, i, light)))
            .collect();
        handles
            .into_iter()
            .map(|h| {
                h.join()
                    .unwrap_or_else(|_| Err("parser thread panicked".to_string()))
            })
            .collect()
    });
    let mut all = Vec::new();
    for p in parts {
        all.extend(p?);
    }
    // Crates that share a key path: a key's `#n` counts across them, in the given order.
    let mut seen: BTreeMap<String, usize> = BTreeMap::new();
    for f in &mut all {
        let base = match f.key.rsplit_once('#') {
            Some((b, n)) if n.parse::<usize>().is_ok() => b.to_string(),
            _ => f.key.clone(),
        };
        let n = seen.entry(base.clone()).or_insert(0);
        *n += 1;
        f.key = if *n > 1 { format!("{base}#{n}") } else { base };
    }
    Ok(all)
}

fn pin_funcs(pin: &Path, light: bool) -> Result<Vec<Func>, String> {
    let crates: Vec<(PathBuf, String, String)> = PIN_CRATES
        .iter()
        .map(|(c, i)| {
            (
                pin.join("solidcore/crates").join(c),
                (*c).to_string(),
                (*i).to_string(),
            )
        })
        .filter(|(d, _, _)| d.join("Cargo.toml").exists())
        .collect();
    parse_crates(&crates, light)
}

fn scx_funcs(root: &Path, light: bool) -> Result<Vec<Func>, String> {
    let mut dirs: Vec<PathBuf> = fs::read_dir(root.join("crates"))
        .map_err(|e| e.to_string())?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.join("src/lib.rs").exists())
        .collect();
    dirs.sort();
    let crates: Vec<(PathBuf, String, String)> = dirs
        .into_iter()
        .map(|d| {
            let name = d
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("")
                .to_string();
            let ident = name.replace('-', "_");
            (d, name, ident)
        })
        .collect();
    parse_crates(&crates, light)
}

fn table(funcs: &[Func], tokens: Option<&Path>) -> Result<String, String> {
    let mut s =
        String::from("key\tcrate\tfile\tkind\tline\tbody\tend\tloc\texact\tshape\tntok\trefs\n");
    let mut tk = String::new();
    for f in funcs {
        let refs: Vec<&str> = f.refs.iter().map(String::as_str).collect();
        let _ = writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:016x}\t{:016x}\t{}\t{}",
            f.key,
            f.krate,
            f.file,
            f.kind,
            f.line,
            f.body,
            f.end,
            f.loc,
            f.exact,
            f.shape,
            f.ntok,
            refs.join(",")
        );
        if tokens.is_some() {
            let _ = writeln!(tk, "{}\t{}", f.key, f.tokens);
        }
    }
    if let Some(p) = tokens {
        fs::write(p, tk).map_err(|e| format!("{}: {e}", p.display()))?;
    }
    Ok(s)
}

/// The targets a row's `target` cell names: `a + b` lists several.
fn targets(cell: &str) -> impl Iterator<Item = &str> {
    cell.split(" + ").map(str::trim).filter(|t| !t.is_empty())
}

fn check(root: &Path, pin: &Path) -> Result<String, String> {
    if !pin.join("solidcore/crates/solidcore/src/lib.rs").exists() {
        return Ok(format!("pin-ledger: skipped, no pin at {}", pin.display()));
    }
    let (pin_f, scx_f) = std::thread::scope(|s| {
        let h = s.spawn(|| scx_funcs(root, true));
        let p = pin_funcs(pin, true);
        (
            p,
            h.join()
                .unwrap_or_else(|_| Err("parser thread panicked".to_string())),
        )
    });
    let pin_f = pin_f?;
    let scx: BTreeSet<String> = scx_f?.into_iter().map(|f| f.key).collect();
    let pin_keys: BTreeSet<&str> = pin_f.iter().map(|f| f.key.as_str()).collect();
    let text = read(&root.join(LEDGER))?;
    let mut rows: BTreeMap<&str, (&str, &str)> = BTreeMap::new();
    let mut bad = Vec::new();
    for (n, line) in text.lines().enumerate().skip(1) {
        let cells: Vec<&str> = line.split('\t').collect();
        let (Some(key), Some(state), Some(target)) = (cells.first(), cells.get(6), cells.get(7))
        else {
            bad.push(format!("line {}: fewer than 8 cells", n + 1));
            continue;
        };
        if !STATES.contains(state) {
            bad.push(format!(
                "line {}: {key}: state `{state}` is not one of {}",
                n + 1,
                STATES.join(", ")
            ));
        }
        if rows.insert(key, (state, target)).is_some() {
            bad.push(format!("line {}: {key}: listed twice", n + 1));
        }
    }
    let mut missing = 0usize;
    for k in &pin_keys {
        if !rows.contains_key(k) {
            missing += 1;
            if missing <= 20 {
                bad.push(format!("{k}: pin function has no ledger row"));
            }
        }
    }
    if missing > 20 {
        bad.push(format!(
            "... {} more pin functions without a row",
            missing - 20
        ));
    }
    for (key, (state, target)) in &rows {
        // A stale row is reported in the count below, not checked: what it names may have
        // left the pin with it.
        if !matches!(*state, "ported" | "partial" | "duplicate") || !pin_keys.contains(key) {
            continue;
        }
        for t in targets(target) {
            if let Some(p) = t.strip_prefix("pin:") {
                if !pin_keys.contains(p) {
                    bad.push(format!(
                        "{key}: {state} names pin fn {p}, which does not exist"
                    ));
                }
            } else if t.starts_with("scx_") {
                if !scx.contains(t) {
                    bad.push(format!(
                        "{key}: {state} names scx fn {t}, which does not exist"
                    ));
                }
            } else if *state != "duplicate" {
                bad.push(format!("{key}: {state} target `{t}` is not an scx_ path"));
            }
        }
    }
    let stale = rows.keys().filter(|k| !pin_keys.contains(*k)).count();
    if bad.is_empty() {
        Ok(format!(
            "pin-ledger: {} pin functions, {} rows, all present; {} rows for functions the pin no longer has",
            pin_keys.len(),
            rows.len(),
            stale
        ))
    } else {
        Err(format!("pin-ledger:\n{}", bad.join("\n")))
    }
}

pub(crate) fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let tokens = args
        .iter()
        .position(|a| a == "--tokens")
        .and_then(|i| args.get(i + 1))
        .map(PathBuf::from);
    match args {
        [flag, pin, ..] if flag == "--check" => check(root, Path::new(pin)),
        [flag, pin, ..] if flag == "--list" => {
            let p = Path::new(pin);
            if !p.join("solidcore/crates/solidcore/src/lib.rs").exists() {
                return Err(format!("no pin at {pin}"));
            }
            table(&pin_funcs(p, false)?, tokens.as_deref())
        }
        [flag, ..] if flag == "--list-scx" => table(&scx_funcs(root, false)?, tokens.as_deref()),
        _ => Err("usage: cargo xtask pin-ledger <--check <pin-dir> | --list <pin-dir> | --list-scx> [--tokens file]".to_string()),
    }
}
