// Written for solidcorex. Apache-2.0.
//! How far a sharp corner's mitre cuts a pipe next to a bend (PF6806, PF6845).
//!
//! A disc of diameter `d` is swept along x, round a bend of radius 50, along y from a square
//! corner, and round a last bend. The corner's mitre plane `y + z = 50` runs along the first
//! line, `50 / sqrt 2` from it: it reaches that line's pipe from `d = 50 sqrt 2` on. Up to there
//! the corner is mitred. Past it the mitre would cut a third piece of the path, so the corner
//! keeps all its swept points and says so (`CornerNotMitred`, PF3722). Neither answer may turn on
//! the cutter's padding, on a kink of 2.3e-5 rad where the line meets the bend, on which end the
//! path starts from, or on the line being drawn in two.
//!
//! The volumes are integrals made without the kernel. Mitred: over the disc, the length of each
//! point's own path up to the mitre planes, in closed form, by Gauss's rule, and on
//! [`Bend::Drawn`] 0.1299 more: at its last bend's corner the runs meet on the curve equally far
//! from both, not on the plane, over up to 0.107 (PF11426). Unmitred: the union
//! of the swept tubes on a grid of columns, each column's intervals in closed form.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, SQRT_2};

use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Document, Entity};
use scx_check::{Class, Scope};
use scx_make::{Made, Path, PathFrame, Piece, Shape, SweepFaces, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

use crate::sc_b13::inside;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(from: Point3, to: Point3) -> Piece {
    Piece::Line { from, to }
}

/// How the bends are drawn.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Bend {
    /// Quarter circles, the first smooth with the line before it.
    Exact,
    /// The first bend through SolidCraft's points rounded to 1e-3 (#30355): a corner of
    /// 2.3e-5 rad with the line.
    Rounded,
    /// SolidCraft's own path: the last bend through its rounded points too, an arc of radius
    /// 1046 that leaves the line before it at 43 degrees.
    Drawn,
}

/// Where on the disc its circle starts: a pipe's seam.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Seam {
    /// Along y, square to the first bend's plane, as SolidCraft places it.
    Side,
    /// In the first bend's plane.
    Bottom,
}

/// The arc through three points.
fn through(start: Point3, mid: Point3, end: Point3) -> Piece {
    let (vb, vc) = (mid - start, end - start);
    let n = vb.cross(vc);
    let centre = start + (n.cross(vb) * vc.dot(vc) + vc.cross(n) * vb.dot(vb)) * (0.5 / n.dot(n));
    let axis = n.normalized().unwrap();
    let (u, v) = (start - centre, end - centre);
    Piece::Arc {
        centre,
        axis,
        start,
        angle: atan2(u.cross(v).dot(*axis), u.dot(v)),
    }
}

/// The path; with `split`, its first line drawn in two.
fn pieces(bend: Bend, split: bool) -> Vec<Piece> {
    let (start, end) = (p3(100.0, 0.0, 0.0), p3(150.0, 0.0, 50.0));
    let first = if bend == Bend::Exact {
        Piece::Arc {
            centre: p3(100.0, 0.0, 50.0),
            axis: -UnitVec3::Y,
            start,
            angle: FRAC_PI_2,
        }
    } else {
        through(start, p3(135.355, 0.0, 14.645), end)
    };
    let next = p3(150.0, 80.0, 50.0);
    let last = if bend == Bend::Drawn {
        through(next, p3(150.0, 95.355, 64.645), p3(150.0, 130.0, 100.0))
    } else {
        Piece::Arc {
            centre: p3(150.0, 80.0, 100.0),
            axis: UnitVec3::X,
            start: next,
            angle: FRAC_PI_2,
        }
    };
    let mut out = Vec::new();
    let mut from = Point3::ORIGIN;
    if split {
        let mid = p3(40.0, 0.0, 0.0);
        out.push(line(from, mid));
        from = mid;
    }
    out.extend([line(from, start), first, line(end, next), last]);
    out
}

/// The path run the other way.
fn reversed(pieces: &[Piece]) -> Vec<Piece> {
    let back = |p: &Piece| match *p {
        Piece::Line { from, to } => line(to, from),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let (k, v) = (axis.as_vec(), start - centre);
            Piece::Arc {
                centre,
                axis: -axis,
                start: centre + v * cos(angle) + k.cross(v) * sin(angle),
                angle,
            }
        }
        Piece::Helix { .. } => panic!("no helix here"),
    };
    pieces.iter().rev().map(back).collect()
}

/// The disc of diameter `d` swept along `pieces`: its volume, its solid's class with what the
/// check of `scope` finds wrong, the corners said to be unmitred, and whether it holds each of
/// [`WITNESSES`].
struct Pipe {
    volume: f64,
    wrong: String,
    unmitred: Vec<usize>,
    holds: [bool; 2],
}

/// Points past the mitre plane that the disc of 80 sweeps along the first line and round the
/// first bend.
const WITNESSES: [[f64; 3]; 2] = [[90.0, 26.0, 27.0], [110.0, 26.0, 27.0]];

fn swept(d: f64, pieces: &[Piece], seam: Seam) -> Result<Made<SweepFaces>, String> {
    let doc = Document::default();
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let (at, t) = match pieces.first() {
        Some(&Piece::Line { from, to }) => (from, to - from),
        Some(&Piece::Arc {
            centre,
            axis,
            start,
            ..
        }) => (start, axis.as_vec().cross(start - centre)),
        _ => panic!("a line or an arc first"),
    };
    let side = if t.x.abs() > t.y.abs() {
        Vec3::Y
    } else {
        Vec3::X
    };
    let x = match seam {
        Seam::Side => side,
        Seam::Bottom => side.cross(t),
    };
    let plane = Frame::new(at, t, x).unwrap();
    let disc = Region::new(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            d / 2.0,
            Sense::Forward,
        )],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let made = run(|cx| sweep(&disc, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx))
        .map_err(|e| format!("{e:?}"))?;
    crate::sweep_corner_beside_arc::assert_cut_flat(&path, &made.faces.warnings);
    Ok(made)
}

fn pipe(d: f64, pieces: &[Piece], seam: Seam, scope: Scope) -> Result<Pipe, String> {
    let made = swept(d, pieces, seam)?;
    let b = &made.body;
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let volume = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let r = run(|cx| scx_check::check(b, cx, scope)).unwrap();
    let wrong = if r.list.is_empty() && r.class == Class::Solid {
        String::new()
    } else {
        format!("{:?} {:?}", r.class, r.list)
    };
    Ok(Pipe {
        volume,
        wrong,
        unmitred: made
            .faces
            .warnings
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::CornerNotMitred { corner } => Some(corner),
                _ => None,
            })
            .collect(),
        holds: WITNESSES.map(|[x, y, z]| inside(b, p3(x, y, z))),
    })
}

/// What a pipe must be: its volume within `rel`, sound, its unmitred corners.
fn expect(
    what: &str,
    got: Result<Pipe, String>,
    (want, rel): (f64, f64),
    unmitred: &[usize],
) -> Vec<String> {
    let p = match got {
        Ok(p) => p,
        Err(e) => return vec![format!("{what}: {e}")],
    };
    let mut out = Vec::new();
    if (p.volume - want).abs() > rel * want {
        out.push(format!("{what}: volume {}, want {want}", p.volume));
    }
    if !p.wrong.is_empty() {
        out.push(format!("{what}: {}", p.wrong));
    }
    if p.unmitred != unmitred {
        out.push(format!(
            "{what}: unmitred {:?}, want {unmitred:?}",
            p.unmitred
        ));
    }
    if !unmitred.is_empty() && p.holds != [true, true] {
        out.push(format!("{what}: holds the witnesses {:?}", p.holds));
    }
    out
}

/// The full check, of a body or two a test: it takes most of the time.
fn scope(d: f64) -> Scope {
    if d == 62.0 || d == 80.0 {
        Scope::Full
    } else {
        Scope::Import
    }
}

/// By diameter, the mitred volume with the exact and with the rounded first bend.
const MITRED: [(f64, f64, f64); 6] = [
    (60.0, 952_471.875_2, 952_470.510_8),
    (62.0, 1_016_939.271_8, 1_016_937.823_2),
    (64.0, 1_083_497.765_6, 1_083_496.233_2),
    (66.0, 1_152_140.546_0, 1_152_138.931_9),
    (68.0, 1_222_857.499_8, 1_222_855.809_6),
    (70.0, 1_295_630.698_8, 1_295_628.948_7),
];

/// Below `50 sqrt 2` the mitre plane misses the first line's pipe: mitred, nothing to say. (With
/// the exact bend these sizes but 60 were left unmitred, up to 0.1 % too large, because the
/// cutter's padded box reached the line.)
#[test]
fn a_mitre_short_of_the_line_before_the_bend_is_cut() {
    let mut failed = Vec::new();
    for (d, exact, rounded) in MITRED {
        for (bend, want) in [(Bend::Exact, exact), (Bend::Rounded, rounded)] {
            let what = format!("d = {d}, {bend:?}");
            failed.extend(expect(
                &what,
                pipe(d, &pieces(bend, false), Seam::Side, scope(d)),
                (want, 1e-8),
                &[],
            ));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// At `50 sqrt 2` the plane touches the line's pipe along a line and takes nothing of it: the
/// mitre stays.
#[test]
fn a_mitre_touching_the_line_before_the_bend_is_cut() {
    let mut failed = Vec::new();
    for (bend, want) in [
        (Bend::Exact, 1_321_977.314_7),
        (Bend::Rounded, 1_321_975.559_5),
    ] {
        let what = format!("{bend:?}");
        let got = pipe(
            50.0 * SQRT_2,
            &pieces(bend, false),
            Seam::Side,
            Scope::Import,
        );
        failed.extend(expect(&what, got, (want, 1e-8), &[]));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// By diameter, the volume of all the swept points with the exact and with the rounded first
/// bend, integrated on a grid of columns to about 2 mm3.
const SWEPT: [(f64, f64, f64); 2] = [
    (71.0, 1_334_283.7, 1_334_281.8),
    (80.0, 1_693_818.6, 1_693_816.2),
];

/// Past `50 sqrt 2` the plane cuts the first line's pipe: every swept point is kept, on the line
/// and round the bend, and the corner is named. (With the rounded bend the kink hid the
/// line: the bend was cut back to a ledge of 117 mm2 where the line ends, with no warning.)
#[test]
fn a_mitre_reaching_the_line_before_the_bend_keeps_the_sweep() {
    let mut failed = Vec::new();
    for (d, exact, rounded) in SWEPT {
        // the kink is corner 0 where there is one
        for (bend, want, corner) in [(Bend::Exact, exact, 0), (Bend::Rounded, rounded, 1)] {
            let what = format!("d = {d}, {bend:?}");
            let mut got = pipe(d, &pieces(bend, false), Seam::Side, scope(d));
            // the first witness is the disc of 80's
            if let Ok(p) = &mut got
                && d < 80.0
            {
                p.holds = [true, true];
            }
            failed.extend(expect(&what, got, (want, 5e-6), &[corner]));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The mitre stops at the touch, `d = 50 sqrt 2`. Under it: mitred. Past it, by less than the
/// resolution too: every swept point kept, 1,456 mm3 more (the mitred integral and, on the grid,
/// what the mitre would take). A mitre let go on past the touch by up to the resolution was
/// refused from 1e-5 to 1.9e-5 (`SsiPair`, the bend's torus and the mitre plane 5e-6 into it).
#[test]
fn a_mitre_stops_at_the_touch_of_the_line_before_the_bend() {
    let mut failed = Vec::new();
    for (past, want, corners) in [
        (-1.8e-5, (1_321_976.644_2, 1e-8), &[][..]),
        (1e-6, (1_323_433.5, 1e-6), &[0][..]),
        (1.5e-5, (1_323_434.1, 1e-6), &[0][..]),
        (2.2e-5, (1_323_434.3, 1e-6), &[0][..]),
    ] {
        let mut got = pipe(
            50.0 * SQRT_2 + past,
            &pieces(Bend::Exact, false),
            Seam::Side,
            Scope::Import,
        );
        // the witnesses are the disc of 80's
        if let Ok(p) = &mut got
            && !corners.is_empty()
        {
            p.holds = [true, true];
        }
        failed.extend(expect(&format!("{past} past"), got, want, corners));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// `pieces` moved by `shift`.
fn moved(pieces: &[Piece], shift: Vec3) -> Vec<Piece> {
    let on = |p: &Piece| match *p {
        Piece::Line { from, to } => line(from + shift, to + shift),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => Piece::Arc {
            centre: centre + shift,
            axis,
            start: start + shift,
            angle,
        },
        Piece::Helix { .. } => panic!("no helix here"),
    };
    pieces.iter().map(on).collect()
}

/// What is wrong with the pipes a hair to either side of the touch, from either end of the path,
/// all moved by `shift`: mitred at `50 sqrt 2` and under it, every swept point kept past it.
fn told_at(shift: Vec3, hair: f64) -> Vec<String> {
    let mut failed = Vec::new();
    let path = pieces(Bend::Exact, false);
    for (how, path) in [("as drawn", path.clone()), ("reversed", reversed(&path))] {
        let far = moved(&path, shift);
        for (past, want, corners) in [
            (-hair, (1_321_977.314_7, 1e-8), &[][..]),
            (0.0, (1_321_977.314_7, 1e-8), &[][..]),
            (hair, (1_323_433.5, 1e-6), &[0][..]),
        ] {
            let mut got = pipe(50.0 * SQRT_2 + past, &far, Seam::Side, Scope::Import);
            // the witnesses are the disc of 80's, in place
            if let Ok(p) = &mut got {
                p.holds = [true, true];
            }
            failed.extend(expect(&format!("{past} past, {how}"), got, want, corners));
        }
    }
    failed
}

/// The touch is told 65,536 mm along the first line as in place. (The rounding allowed for grew
/// with the coordinates, whichever way they ran, and there the 5e-10 past it read as a touch: the
/// review's 1225F.)
#[test]
fn a_mitre_stops_at_the_touch_far_along_the_line() {
    let failed = told_at(Vec3::new(65536.0, 0.0, 0.0), 1e-9);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same moved along the mitre plane, where every difference of the path's places is as in
/// place too: 2.5e-10 past it is past it (the review's 1226Q).
#[test]
fn a_mitre_stops_at_the_touch_far_along_its_plane() {
    let failed = told_at(Vec3::new(65536.0, -65536.0, 65536.0), 5e-10);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The volume at `d` = 62 (mitred) and at 80 (every swept point) of a path drawn as `bend`,
/// with its relative accuracy. The figures at 80 differ by the path: [`Bend::Drawn`]'s last arc
/// is nearly straight, the others' a quarter turn.
fn volume_at(bend: Bend, d: f64) -> (f64, f64) {
    match (bend, d < 71.0) {
        (Bend::Exact, true) => (1_016_939.271_8, 1e-8),
        (Bend::Rounded, true) => (1_016_937.823_2, 1e-8),
        (Bend::Drawn, true) => (993_330.921_5, 1e-8),
        (Bend::Exact, false) => (1_693_818.6, 5e-6),
        (Bend::Rounded, false) => (1_693_816.2, 5e-6),
        (Bend::Drawn, false) => (1_654_498.0, 5e-6),
    }
}

/// The ways one path is drawn, with the number of the square corner on each: the kink where the
/// first line meets a rounded bend is a corner too, and so is [`Bend::Drawn`]'s last bend's start.
fn drawings(bend: Bend) -> [(&'static str, Vec<Piece>, usize); 4] {
    let on = usize::from(bend != Bend::Exact);
    let back = usize::from(bend == Bend::Drawn);
    [
        ("as drawn", pieces(bend, false), on),
        ("split", pieces(bend, true), on),
        ("reversed", reversed(&pieces(bend, false)), back),
        ("split, reversed", reversed(&pieces(bend, true)), back),
    ]
}

/// What is wrong with the pipes of 62 and 80 on `bend`'s path, however it is drawn.
fn however_drawn(bend: Bend, seam: Seam) -> Vec<String> {
    let mut failed = Vec::new();
    for (how, path, corner) in drawings(bend) {
        for d in [62.0, 80.0] {
            let what = format!("d = {d}, {bend:?}, {how}, seam {seam:?}");
            let got = pipe(d, &path, seam, Scope::Import);
            let corner = [corner];
            let unmitred: &[usize] = if d < 71.0 { &[] } else { &corner };
            failed.extend(expect(&what, got, volume_at(bend, d), unmitred));
        }
    }
    failed
}

/// The path run the other way, its first line in two, or both.
#[test]
fn a_mitre_s_reach_does_not_turn_on_how_an_exact_path_is_drawn() {
    let failed = however_drawn(Bend::Exact, Seam::Side);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same with the kink between the line and the bend.
#[test]
fn a_mitre_s_reach_does_not_turn_on_how_a_rounded_path_is_drawn() {
    let failed = however_drawn(Bend::Rounded, Seam::Side);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same on SolidCraft's own points: 80 among them, where the bend was cut back to a ledge
/// with no warning.
#[test]
fn a_mitre_s_reach_does_not_turn_on_how_solidcraft_s_path_is_drawn() {
    let failed = however_drawn(Bend::Drawn, Seam::Side);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same with the pipe's seam in the first bend's plane.
#[test]
fn a_mitre_s_reach_does_not_turn_on_where_the_seam_lies() {
    let mut failed = Vec::new();
    for bend in [Bend::Exact, Bend::Rounded, Bend::Drawn] {
        failed.extend(however_drawn(bend, Seam::Bottom));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// With the seam in the first bend's plane, the same mitred sizes: a seam moves no volume.
/// (Four were refused where the mitre's rim, an ellipse closed on the seam, was crossed past its
/// own end, PF7004.)
#[test]
fn a_pipe_with_its_seam_in_the_bends_plane_is_mitred_the_same() {
    let mut failed = Vec::new();
    for (d, exact, rounded) in MITRED {
        for (bend, want) in [(Bend::Exact, exact), (Bend::Rounded, rounded)] {
            let what = format!("d = {d}, {bend:?}");
            let got = pipe(d, &pieces(bend, false), Seam::Bottom, Scope::Import);
            failed.extend(expect(&what, got, (want, 1e-8), &[]));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// PF11426: a drawn pipe says once, of its solid, that a sliver thinner than the resolution is gone
/// (PF3679). It is where the line meets the first bend, a kink of 2.3e-5 rad: the first two pieces
/// alone say it, the last two alone do not. It is no face of the drawing: at the last bend's corner,
/// 80 along y and cut on the curve where the two runs meet, no flat face is left, where a cut on the
/// plane left one. The flat faces are the pipe's two ends and those of the square corner at y = 0,
/// whose bend leaves the corner's plane, so that it is cut flat.
#[test]
fn a_drawn_pipe_s_sliver_is_at_its_first_bend_and_no_flat_face_is_left_at_its_last() {
    let all = pieces(Bend::Drawn, false);
    let gone = |d: f64, part: &[Piece]| {
        let made = swept(d, part, Seam::Side).unwrap();
        let said: Vec<bool> = (made.faces.warnings.iter())
            .filter(|w| {
                let how = Removal::Collapsed;
                w.kind == WarningKind::FeatureRemoved { how }
            })
            .map(|w| match w.entity {
                Entity::Region(r) => made.body.region(r).is_some_and(|r| !r.is_outside()),
                _ => false,
            })
            .collect();
        (made, said)
    };
    for d in [33.8, 40.0] {
        let (made, said) = gone(d, &all);
        assert_eq!(said, [true], "{d}");
        assert_eq!(gone(d, &all[..2]).1, [true], "{d}");
        assert_eq!(gone(d, &all[2..]).1, [], "{d}");
        // by flat face, how far along y its rim reaches
        let flat = (made.body.faces())
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .map(|f| {
                let rim = f.loops().flat_map(scx_brep::Loop::uses);
                rim.map(|u| u.edge().start().point().y)
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), y| {
                        (lo.min(y), hi.max(y))
                    })
            });
        // the ends, at x = 0 and y = 130, and the square corner's
        let (last, first): (Vec<_>, Vec<_>) = flat.partition(|&(_, hi)| hi > 0.5 * d + 1e-3);
        assert!(!first.is_empty(), "{d}");
        assert_eq!(last.len(), 1, "{d}: {last:?}");
        assert!(last.iter().all(|&(lo, _)| lo > 100.0), "{d}: {last:?}");
    }
}

/// By diameter, the mitred volume with exact bends, integrated without the kernel.
const SEAM_SIZES: [(f64, f64); 10] = [
    (31.5, 262_671.455_0),
    (33.8, 302_424.879_0),
    (36.1, 344_976.535_5),
    (38.4, 390_325.729_0),
    (43.0, 489_413.229_0),
    (45.3, 543_149.343_6),
    (47.6, 599_678.537_2),
    (49.9, 658_999.085_0),
    (52.2, 721_108.897_2),
    (59.1, 924_145.140_4),
];

/// PF7391: with its seam in the first bend's plane an exact pipe of these sizes was refused
/// (`CornerJoin`, `Nurbs`), while the same pipe with its seam to the side was built.
#[test]
fn an_exact_pipe_with_its_seam_in_the_bends_plane_is_built_at_every_size() {
    let mut failed = Vec::new();
    for (d, want) in SEAM_SIZES {
        let got = pipe(d, &pieces(Bend::Exact, false), Seam::Bottom, Scope::Import);
        failed.extend(expect(&format!("d = {d}"), got, (want, 1e-8), &[]));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A run past a cut corner is framed square to its path though the profile leans (the review's
/// 1233B): the disc of 40, leaning 8e-9 at the start, comes round past the corner at the origin
/// to a free end whose rim stands 5.7e-8 past the corner's mitre plane, or 2e-7 short of it. The
/// corner is cut where its own two runs meet, out to where they are swept and no farther, so the
/// later run's rim is no matter of it: both ends give one body but for their 2.8e-7 of disc,
/// whichever way the profile leans. (Cut on the plane, the corner kept every swept point with the
/// rim past it, and with the rim short of it was 210 short of where the runs meet, of 147,224 for
/// the first two pieces alone, PF11426.)
#[test]
fn a_corner_is_mitred_whatever_rim_a_later_run_ends_on() {
    let half = 21.0 * core::f64::consts::FRAC_1_SQRT_2;
    let (a, b) = (p3(half, 21.0 - half, 0.0), p3(1.0 + half, 22.0 - half, 0.0));
    let arc = |centre, start, eighths: f64| Piece::Arc {
        centre,
        axis: UnitVec3::Z,
        start,
        angle: eighths * core::f64::consts::FRAC_PI_4,
    };
    let start = p3(0.0, -100.0, 0.0);
    let mut wrong = Vec::new();
    for lean in [8e-9, -8e-9] {
        let mut volumes = Vec::new();
        for end in [-23.000_000_08, -22.999_999_8] {
            let path = [
                line(start, Point3::ORIGIN),
                arc(p3(0.0, 21.0, 0.0), Point3::ORIGIN, 1.0),
                line(a, b),
                arc(p3(1.0, 22.0, 0.0), b, 3.0),
                line(p3(1.0, 43.0, 0.0), p3(end, 43.0, 0.0)),
            ];
            let doc = Document::default();
            let path = Path::new(&path, doc.resolution()).unwrap();
            let x = Vec3::new(cos(lean), sin(lean), 0.0);
            let plane = Frame::new(start, x.cross(-Vec3::Z), x).unwrap();
            let disc = Region::new(
                vec![Segment::circle(Point2::new(0.0, 0.0), 20.0, Sense::Forward)],
                vec![],
                doc.resolution(),
            )
            .unwrap();
            let made = run(|cx| sweep(&disc, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx));
            let got = made.map(|m| {
                let named = |k| match k {
                    WarningKind::CornerNotMitred { corner } => Some(corner),
                    _ => None,
                };
                let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mass = mass(
                    &m.body,
                    &spec,
                    &mut scratch,
                    &mut Budget::unlimited(),
                    &stop,
                );
                volumes.push(mass.unwrap().volume);
                m.faces
                    .warnings
                    .iter()
                    .filter_map(|w| named(w.kind))
                    .collect::<Vec<_>>()
            });
            if !matches!(&got, Ok(v) if v.is_empty()) {
                wrong.push(format!("{lean} {end}: {got:?}"));
            }
        }
        let disc = core::f64::consts::PI * 400.0 * 2.8e-7;
        if !matches!(volumes[..], [a, b] if (a - b - disc).abs() < 1e-4) {
            wrong.push(format!("{lean}: {volumes:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A run that goes on through the closing corner of a closed path sweeps its first line with the
/// section as the way round has turned it (the review's 1234V): a bar of 90 by 2, a line and the
/// bend and corner above, and home by lines, a quarter turn on the first line. Drawn there the bar
/// stands along the mitre plane `y + z = 50` and reaches 1 of the 35.36 to it; swept there it
/// stands square to it and reaches 45. The corner keeps every swept point, whichever of the
/// path's pieces it is started at.
#[test]
fn a_corner_is_not_mitred_through_a_run_that_comes_home_turned() {
    let mut wrong = Vec::new();
    let whole = bar_round(0).map_or(0.0, |b| b.0);
    // by the piece started at, that corner's number, and whether the run past the corner starts
    // on the first one's section too: started between the two cut corners it starts a way round on
    let starts = [
        (0, true),
        (0, true),
        (4, true),
        (3, false),
        (2, false),
        (2, true),
        (1, true),
    ];
    for (s, (corner, same)) in starts.into_iter().enumerate() {
        let got = bar_round(s);
        let right = matches!(&got, Ok((volume, unmitred, holds, check))
            if *unmitred == [corner] && *holds && check == "Solid []"
                && (!same || (volume - whole).abs() < 1e-9 * whole));
        if !right {
            wrong.push(format!("{s}: {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The bar's sweep started at piece `s`: its volume, the corners not mitred, whether it holds a
/// point of the first line past the mitre plane, and what the check finds.
fn bar_round(s: usize) -> Result<(f64, Vec<usize>, bool, String), String> {
    let doc = Document::default();
    let res = doc.resolution();
    let mut pieces = pieces(Bend::Exact, false);
    pieces.truncate(2);
    let far = p3(150.0, 300.0, -200.0);
    pieces.extend([
        line(p3(150.0, 0.0, 50.0), p3(150.0, 300.0, 50.0)),
        line(p3(150.0, 300.0, 50.0), far),
        Piece::Arc {
            centre: p3(150.0, 150.0, -200.0),
            axis: UnitVec3::Z,
            start: far,
            angle: FRAC_PI_2,
        },
        line(p3(0.0, 150.0, -200.0), p3(0.0, 0.0, -200.0)),
        line(p3(0.0, 0.0, -200.0), Point3::ORIGIN),
    ]);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sides = vec![
        Segment::line(p(-45.0, -1.0), p(45.0, -1.0)),
        Segment::line(p(45.0, -1.0), p(45.0, 1.0)),
        Segment::line(p(45.0, 1.0), p(-45.0, 1.0)),
        Segment::line(p(-45.0, 1.0), p(-45.0, -1.0)),
    ];
    let bar = Region::new(sides, vec![], res).unwrap();
    // the plane at piece `s` of the one sweep: past the bend the path's frames carry it from the
    // first line, where it is drawn a quarter turn behind what comes home, or already swept so
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let long = if s < 5 { -half } else { half };
    let whole = Path::new(&pieces, res).unwrap();
    let from = whole.joints().nth(s).unwrap().1;
    let st = scx_make::frames(&whole, &[scx_make::Stop::At(from)])
        .unwrap()
        .remove(0);
    let along = st.turn.apply(Vec3::new(0.0, half, long));
    let plane = Frame::new(st.at, *st.tangent, along).unwrap();
    pieces.rotate_left(s);
    let path = Path::new(&pieces, res).unwrap();
    let made = run(|cx| sweep(&bar, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx))
        .map_err(|e| format!("{e:?}"))?;
    crate::sweep_corner_beside_arc::assert_cut_flat(&path, &made.faces.warnings);
    let b = &made.body;
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let volume = mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .volume;
    let r = run(|cx| scx_check::check(b, cx, Scope::Import)).unwrap();
    let wrong = format!("{:?} {:?}", r.class, r.list);
    Ok((
        volume,
        named(&made.faces.warnings),
        inside(b, p3(90.0, 29.0, 29.0)),
        wrong,
    ))
}

/// The profile's plane may stand off the path within the zone, and its run is swept where it
/// stands: the disc 1e-6 short of the touch, moved 5e-6 toward the mitre plane, is past it, and
/// moved as far the other way it is not.
#[test]
fn a_mitre_is_asked_of_a_profile_off_its_path() {
    let mut wrong = Vec::new();
    for (off, unmitred) in [(5e-6, &[0][..]), (-5e-6, &[][..])] {
        let doc = Document::default();
        let path = Path::new(&pieces(Bend::Exact, false), doc.resolution()).unwrap();
        let at = p3(0.0, off / SQRT_2, off / SQRT_2);
        let plane = Frame::new(at, Vec3::X, Vec3::Y).unwrap();
        let radius = 25.0 * SQRT_2 - 1e-6;
        let disc = Region::new(
            vec![Segment::circle(
                Point2::new(0.0, 0.0),
                radius,
                Sense::Forward,
            )],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        let got =
            run(|cx| sweep(&disc, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx)).map(|m| {
                crate::sweep_corner_beside_arc::assert_cut_flat(&path, &m.faces.warnings);
                named(&m.faces.warnings)
            });
        if !matches!(&got, Ok(v) if v == unmitred) {
            wrong.push(format!("{off}: {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The corners `warnings` say are not mitred.
fn named(warnings: &[scx_brep::op::Warning]) -> Vec<usize> {
    let corner = |w: &scx_brep::op::Warning| match w.kind {
        WarningKind::CornerNotMitred { corner } => Some(corner),
        _ => None,
    };
    warnings.iter().filter_map(corner).collect()
}

/// The bar from `lo` to `hi` across the path and 1 high, swept along a line of 20 and, after a
/// corner of `turn` to the left, round an arc of `radius` through 1 rad that goes on to the left or
/// back to the right: its volume and the one it should have, for a corner so slight that no level
/// of the bar comes to the halving plane a second time.
fn beside_the_centre(
    left: bool,
    turn: f64,
    radius: f64,
    [lo, hi]: [f64; 2],
) -> Result<[f64; 2], String> {
    let res = Document::default().resolution();
    let side = if left { 1.0 } else { -1.0 };
    let centre = [-side * radius * sin(turn), side * radius * cos(turn)];
    let pieces = [
        line(p3(-20.0, 0.0, 0.0), Point3::ORIGIN),
        Piece::Arc {
            centre: p3(centre[0], centre[1], 0.0),
            axis: if left { UnitVec3::Z } else { -UnitVec3::Z },
            start: Point3::ORIGIN,
            angle: 1.0,
        },
    ];
    let path = Path::new(&pieces, res).unwrap();
    // across the path, then up
    let plane = Frame::new(p3(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let p = Point2::new;
    let sides = vec![
        Segment::line(p(lo, 0.0), p(hi, 0.0)),
        Segment::line(p(hi, 0.0), p(hi, 1.0)),
        Segment::line(p(hi, 1.0), p(lo, 1.0)),
        Segment::line(p(lo, 1.0), p(lo, 0.0)),
    ];
    let bar = Region::new(sides, vec![], res).unwrap();
    let made = run(|cx| sweep(&bar, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx))
        .map_err(|e| format!("{e:?}"))?;
    let b = &made.body;
    let r = run(|cx| scx_check::check(b, cx, Scope::Import)).unwrap();
    assert!(r.list.is_empty() && r.class == Class::Solid, "{:?}", r.list);
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let volume = mass(b, &spec, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .volume;
    // each level's own way: the line at that height as far as the circle of the arc's, and what is
    // left of the arc from there
    let start = atan2(-centre[1], -centre[0]);
    let steps = 400_000;
    let step = (hi - lo) / f64::from(steps);
    let own = |k: i32| {
        let at = lo + step * (f64::from(k) + 0.5);
        let r = radius - side * at;
        let up = at - centre[1];
        let across = side * (r * r - up * up).max(0.0).sqrt();
        let gone = (atan2(up, across) - start) * side;
        20.0 + centre[0] + across + r * (1.0 - gone)
    };
    Ok([volume, (0..steps).map(own).sum::<f64>() * step])
}

/// The bar reaches 2 towards the centre of an arc that begins at a slight corner, and stops short of
/// it by more than the resolution or by less. Beside an arc that turns back it is built either way.
/// Beside one that goes on turning a narrow gap is refused by name; what is built is right.
#[test]
fn a_bar_that_all_but_reaches_an_arc_s_centre_is_right_or_refused() {
    let off = |[got, want]: [f64; 2]| (got / want - 1.0).abs();
    for turn in [1.0, 0.2_f64] {
        for gap in [2e-5, 5e-6] {
            let made = beside_the_centre(false, turn.to_radians(), 2.0 + gap, [-2.0, 1.0]);
            assert!(off(made.clone().unwrap()) < 1e-7, "{turn} {gap}: {made:?}");
        }
    }
    let built = [(1.0, 1e-3), (0.2, 1e-4)];
    let refused = [(1.0, 1e-4), (1.0, 2e-5), (0.2, 2e-5)];
    for (turn, gap) in built.into_iter().chain(refused) {
        match beside_the_centre(true, f64::to_radians(turn), 2.0 + gap, [-1.0, 2.0]) {
            Ok(made) => assert!(off(made) < 1e-8, "{turn} {gap}: {made:?}"),
            Err(e) => {
                assert!(refused.contains(&(turn, gap)), "{turn} {gap}: {e}");
                assert!(e.starts_with("Unsupported(Corner"), "{turn} {gap}: {e}");
            }
        }
    }
}
