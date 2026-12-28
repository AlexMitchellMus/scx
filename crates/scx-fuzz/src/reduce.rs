// Written for solidcorex. Apache-2.0.
//! Making a finding's input smaller while it stays the same finding.

use std::fs;
use std::io::{ErrorKind, Seek, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};

use scx_fuzz::mutate::{records, tokens};
use scx_fuzz::target::Target;

/// The finding `file` gives in a process of its own: its name, or the signal it ended by.
fn finding(target: Target, file: &Path) -> Result<Option<String>, String> {
    let me = std::env::current_exe().map_err(|e| e.to_string())?;
    let out = Command::new(me)
        .args(["replay", target.name()])
        .arg(file)
        .output()
        .map_err(|e| e.to_string())?;
    match out.status.code() {
        Some(0) => Ok(None),
        Some(1) => String::from_utf8_lossy(&out.stdout)
            .lines()
            .find_map(|line| line.strip_prefix("FOUND ")?.split_once(": "))
            .filter(|(name, _)| !name.is_empty())
            .map(|(name, _)| Some(name.to_owned()))
            .ok_or_else(|| "replay exited 1 without naming a finding".to_owned()),
        // A crash: a signal has no exit code, and where there are no signals (Windows) the code
        // is outside what a program gives itself.
        None => Ok(Some(out.status.to_string())),
        Some(code) if !(0..=255).contains(&code) => Ok(Some(out.status.to_string())),
        // In particular, 2 means replay itself failed.
        Some(code) => {
            let detail = String::from_utf8_lossy(&out.stderr);
            let mut error = format!("replay exited {code}");
            if !detail.trim().is_empty() {
                error.push_str(": ");
                error.push_str(detail.trim());
            }
            Err(error)
        }
    }
}

/// Leaves out runs of `pieces`, shorter and shorter, while `same` holds of the rest.
fn without(
    mut pieces: Vec<String>,
    same: &mut impl FnMut(&str) -> Result<bool, String>,
) -> Result<Vec<String>, String> {
    let mut run = pieces.len().div_ceil(2);
    while run > 0 {
        let mut i = 0;
        while i < pieces.len() {
            let mut rest = pieces.clone();
            rest.drain(i..(i + run).min(pieces.len()));
            if same(&rest.concat())? {
                pieces = rest;
            } else {
                i += run;
            }
        }
        run /= 2;
    }
    Ok(pieces)
}

/// Keep the scratch file on the same filesystem as the output for the final rename.
fn scratch(out: &Path) -> Result<(PathBuf, fs::File), String> {
    let mut options = fs::OpenOptions::new();
    options.write(true).create_new(true);
    for n in 0..100 {
        let mut name = out.as_os_str().to_owned();
        name.push(format!(".reduce-{}-{n}", std::process::id()));
        let path = PathBuf::from(name);
        match options.open(&path) {
            Ok(file) => return Ok((path, file)),
            Err(e) if e.kind() == ErrorKind::AlreadyExists => {}
            Err(e) => return Err(format!("{}: {e}", path.display())),
        }
    }
    Err(format!("no free scratch file for {}", out.display()))
}

/// Leave out records, then tokens. Only the scratch file sees the rejected candidates.
fn smaller(
    target: Target,
    mut text: String,
    path: &Path,
    mut file: fs::File,
) -> Result<(String, usize), String> {
    let mut replay = |t: &str| {
        file.rewind()
            .and_then(|()| file.set_len(0))
            .and_then(|()| file.write_all(t.as_bytes()))
            .map_err(|e| format!("{}: {e}", path.display()))?;
        finding(target, path)
    };
    let want = replay(&text)?.ok_or("no finding in this file")?;
    println!("{want}: {} bytes", text.len());
    let mut same = |t: &str| Ok(replay(t)?.as_ref() == Some(&want));
    let cut = |t: &str, ends: Vec<usize>| {
        let mut from = 0;
        let mut v = Vec::new();
        // Not inside a character: a token is bytes.
        for end in ends.into_iter().chain([t.len()]) {
            if !t.is_char_boundary(end) {
                continue;
            }
            v.push(t.get(from..end).unwrap_or("").to_owned());
            from = end;
        }
        v
    };
    let ends = records(text.as_bytes()).iter().map(|r| r.end).collect();
    text = without(cut(&text, ends), &mut same)?.concat();
    let ends = tokens(text.as_bytes()).iter().map(|(_, r)| r.end).collect();
    text = without(cut(&text, ends), &mut same)?.concat();
    // The last attempt may have failed. Check the exact bytes about to be kept.
    if !same(&text)? {
        return Err(format!("the reduced input no longer reproduces {want}"));
    }
    Ok((want, text.len()))
}

/// Replace `out` only once the reduced input has reproduced the original finding.
pub fn reduce(target: Target, file: &Path, out: &Path) -> Result<ExitCode, String> {
    let bytes = fs::read(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let text = String::from_utf8_lossy(&bytes).into_owned();
    let (path, scratch) = scratch(out)?;
    let result = smaller(target, text, &path, scratch).and_then(|(want, len)| {
        fs::rename(&path, out).map_err(|e| format!("{}: {e}", out.display()))?;
        println!("{want}: {len} bytes in {}", out.display());
        Ok(ExitCode::SUCCESS)
    });
    if result.is_err() {
        let _ = fs::remove_file(&path);
    }
    result
}
