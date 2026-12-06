// Written for solidcorex. Apache-2.0.
//! The pin's fillet-sense tests (`tests.rs`, its `solve_sensed`) and its one-constraint residual
//! test (`coincident_tangent_tests.rs`) replayed against `scx_sketch::fillet::solve_sensed` and
//! `scx_sketch::constraint_residual` (research 88, PF1362 slice 4): rows of the sketch replay
//! (`t_sketch_replay`).
//!
//! Each scene is the pin test's drawing as a system: an arc is its centre, its two ends held
//! on a circle (radius 5 by constraint) and the lines tangent at its ends (`TangentLineAt` at
//! the shared end). The pin's arc record is the scene's [`Fillet`]; a swap the solve reports
//! is applied to it as the pin applies it to its record. The pin's held point is a fixed one,
//! and its drag of it a least-motion solve.
//! The assertions are the pin test's own.

#![allow(
    clippy::disallowed_methods,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_sketch::fillet::{Fillet, FilletLine, SensedError, solve_sensed};
use scx_sketch::{
    CircleVar, Constraint, ConstraintId, Objective, PointVar, Prepare, Side, System,
    constraint_residual, solve,
};

type Run = fn() -> Result<String, String>;

/// A system with its values.
struct Scene {
    sys: System,
    x: Vec<f64>,
}

impl Scene {
    fn new() -> Self {
        Self {
            sys: System::new(),
            x: Vec::new(),
        }
    }
    fn pt(&mut self, p: (f64, f64), fixed: bool) -> PointVar {
        let v = if fixed {
            self.sys.fixed_point()
        } else {
            self.sys.point()
        };
        self.x.extend([p.0, p.1]);
        v
    }
    fn add(&mut self, c: Constraint) -> ConstraintId {
        self.sys.add(c).expect("constraint")
    }
    fn at(&self, x: &[f64], p: PointVar) -> (f64, f64) {
        (x[p.x.index()], x[p.y.index()])
    }
    fn set(&mut self, p: PointVar, q: (f64, f64)) {
        self.x[p.x.index()] = q.0;
        self.x[p.y.index()] = q.1;
    }
}

/// A filleted corner: `far1 -> a` tangent at `a`, the arc about `c` from `a` counter-clockwise
/// to `b`, `b -> far2` tangent at `b`, radius 5.
struct Corner {
    s: Scene,
    fillet: Fillet,
    pts: Vec<PointVar>,
    far2: PointVar,
}

/// `fixed` fixes every point, `hold` the far end of the second line; `hv` adds the pin's
/// horizontal first line and vertical second.
#[allow(clippy::too_many_arguments)]
fn corner(
    far1: (f64, f64),
    a: (f64, f64),
    c: (f64, f64),
    b: (f64, f64),
    far2: (f64, f64),
    fixed: bool,
    hold: bool,
    hv: bool,
) -> Corner {
    let mut s = Scene::new();
    let f1 = s.pt(far1, fixed);
    let pa = s.pt(a, fixed);
    let pc = s.pt(c, fixed);
    let pb = s.pt(b, fixed);
    let f2 = s.pt(far2, fixed || hold);
    let radius = s.sys.var();
    s.x.push(5.0);
    let circle = CircleVar { centre: pc, radius };
    if hv {
        s.add(Constraint::Horizontal { a: f1, b: pa });
        s.add(Constraint::Vertical { a: pb, b: f2 });
    }
    s.add(Constraint::Radius {
        circle,
        radius: 5.0,
    });
    s.add(Constraint::OnCircle { p: pa, circle });
    s.add(Constraint::OnCircle { p: pb, circle });
    let t1 = s.add(Constraint::TangentLineAt {
        circle,
        a: f1,
        b: pa,
        p: pa,
    });
    let t2 = s.add(Constraint::TangentLineAt {
        circle,
        a: pb,
        b: f2,
        p: pb,
    });
    let fillet = Fillet {
        centre: pc,
        start: pa,
        end: pb,
        lines: vec![
            FilletLine {
                touch: pa,
                far: f1,
                tangent: t1,
            },
            FilletLine {
                touch: pb,
                far: f2,
                tangent: t2,
            },
        ],
    };
    Corner {
        s,
        fillet,
        pts: vec![f1, pa, pc, pb, f2],
        far2: f2,
    }
}

fn plain(sys: &System, x: &[f64]) -> Result<Vec<f64>, String> {
    solve(
        sys,
        x,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|s| s.values)
    .map_err(|e| format!("solve: {e}"))
}

fn sensed(
    sys: &System,
    f: &Fillet,
    x: &[f64],
    reference: &[f64],
) -> Result<(Vec<f64>, bool), SensedError> {
    sensed_for(sys, f, x, reference, Objective::Feasible)
}

fn sensed_for(
    sys: &System,
    f: &Fillet,
    x: &[f64],
    reference: &[f64],
    objective: Objective,
) -> Result<(Vec<f64>, bool), SensedError> {
    solve_sensed(
        sys,
        core::slice::from_ref(f),
        x,
        reference,
        Resolution::DEFAULT,
        Prepare::Construct,
        objective,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|s| (s.solved.values, s.swapped[0]))
}

/// The fillet as stored after `swapped`.
fn stored(f: &Fillet, swapped: bool) -> Fillet {
    let mut g = f.clone();
    if swapped {
        core::mem::swap(&mut g.start, &mut g.end);
    }
    g
}

fn sweep_deg(s: &Scene, x: &[f64], f: &Fillet) -> f64 {
    let (c, a, b) = (s.at(x, f.centre), s.at(x, f.start), s.at(x, f.end));
    ((b.1 - c.1).atan2(b.0 - c.0) - (a.1 - c.1).atan2(a.0 - c.0))
        .rem_euclid(2.0 * PI)
        .to_degrees()
}

/// Each line leaves the arc at its touch point along the arc's travel (the pin's helper).
fn lines_leave(s: &Scene, x: &[f64], f: &Fillet) -> bool {
    let c = s.at(x, f.centre);
    f.lines.iter().all(|l| {
        let p = s.at(x, l.touch);
        let far = s.at(x, l.far);
        let outward = if l.touch == f.end { 1.0 } else { -1.0 };
        let along = (-(p.1 - c.1), p.0 - c.0);
        (along.0 * (far.0 - p.0) + along.1 * (far.1 - p.1)) * outward > 1e-6
    })
}

/// `x` with every point mirrored to `80 - x` (the radius kept).
fn mirrored(c: &Corner, x: &[f64], extra: &[PointVar]) -> Vec<f64> {
    let mut m = x.to_vec();
    for p in c.pts.iter().chain(extra) {
        m[p.x.index()] = 80.0 - x[p.x.index()];
    }
    m
}

fn corner_135(fixed: bool) -> Corner {
    let s = FRAC_1_SQRT_2;
    let end = (35.0 + 5.0 * s, 15.0 - 5.0 * s);
    corner(
        (10.0, 10.0),
        (35.0, 10.0),
        (35.0, 15.0),
        end,
        (end.0 + 10.0, end.1 + 10.0),
        fixed,
        false,
        false,
    )
}

fn short_arc_against_mirrored_reference() -> Result<String, String> {
    let c = corner_135(true);
    let x = plain(&c.s.sys, &c.s.x)?;
    let sw0 = sweep_deg(&c.s, &x, &c.fillet);
    if (sw0 - 45.0).abs() >= 1e-6 {
        return Err(format!("first sweep {sw0}"));
    }
    let reference = mirrored(&c, &x, &[]);
    let (y, swapped) =
        sensed(&c.s.sys, &c.fillet, &x, &reference).map_err(|e| format!("refused: {e}"))?;
    let f = stored(&c.fillet, swapped);
    let sw = sweep_deg(&c.s, &y, &f);
    if (sw - 45.0).abs() < 1e-6 && lines_leave(&c.s, &y, &f) {
        Ok(format!("sweep {sw:.6} deg kept, lines leave"))
    } else {
        Err(format!("sweep {sw}, swapped {swapped}"))
    }
}

/// The midpoint's residual as the caller's record holds it after the solve.
fn midpoint_residual(
    sys: &System,
    id: ConstraintId,
    swapped: bool,
    x: &[f64],
) -> Result<f64, String> {
    if !swapped {
        return constraint_residual(sys, id, x).map_err(|e| format!("residual: {e}"));
    }
    let Constraint::PointAlongArc {
        p,
        centre,
        start,
        end,
        t,
    } = sys.constraints()[id.index()]
    else {
        return Err("not an along-arc constraint".into());
    };
    let mut turned = sys.clone();
    let k = turned
        .add(Constraint::PointAlongArc {
            p,
            centre,
            start: end,
            end: start,
            t,
        })
        .map_err(|e| format!("{e}"))?;
    constraint_residual(&turned, k, x).map_err(|e| format!("residual: {e}"))
}

fn midpoint_when_the_solve_swaps_its_ends() -> Result<String, String> {
    let mut c = corner_135(true);
    let m = c.s.pt((37.0, 11.0), false);
    let id = c.s.add(Constraint::PointAlongArc {
        p: m,
        centre: c.fillet.centre,
        start: c.fillet.start,
        end: c.fillet.end,
        t: 0.5,
    });
    let x = plain(&c.s.sys, &c.s.x)?;
    let reference = mirrored(&c, &x, &[m]);
    match sensed(&c.s.sys, &c.fillet, &x, &reference) {
        Err(e) => Ok(format!("refused: {e}")),
        Ok((y, swapped)) => {
            let r = midpoint_residual(&c.s.sys, id, swapped, &y)?;
            if r < 1e-6 {
                Ok(format!("ok, swapped {swapped}, midpoint residual {r:.1e}"))
            } else {
                Err(format!("reported ok with the midpoint {r} off"))
            }
        }
    }
}

fn three_quarter_fillet_mirrored() -> Result<String, String> {
    let (fa, fb) = (-FRAC_PI_2, -FRAC_PI_2 + 300f64.to_radians());
    let (pa, pb) = (
        (5.0 * fa.cos(), 5.0 * fa.sin()),
        (5.0 * fb.cos(), 5.0 * fb.sin()),
    );
    let (da, db) = ((-fa.sin(), fa.cos()), (-fb.sin(), fb.cos()));
    let far1 = (pa.0 - da.0 * 10.0, pa.1 - da.1 * 10.0);
    let far2 = (pb.0 + db.0 * 10.0, pb.1 + db.1 * 10.0);
    let mut c = corner(far1, pa, (0.0, 0.0), pb, far2, true, false, false);
    if !lines_leave(&c.s, &c.s.x, &c.fillet) {
        return Err("the drawn fillet's lines do not leave it".into());
    }
    let before = c.s.x.clone();
    for p in c.pts.clone() {
        let q = c.s.at(&before, p);
        c.s.set(p, (-q.0, q.1));
    }
    let (y, swapped) =
        sensed(&c.s.sys, &c.fillet, &c.s.x, &before).map_err(|e| format!("refused: {e}"))?;
    let f = stored(&c.fillet, swapped);
    let sw = sweep_deg(&c.s, &y, &f);
    if (sw - 300.0).abs() < 1e-6 && lines_leave(&c.s, &y, &f) {
        Ok(format!("sweep {sw:.6} deg, swapped {swapped}, lines leave"))
    } else {
        Err(format!("sweep {sw}, swapped {swapped}"))
    }
}

/// The pin's `filleted_corner` (horizontal `l1`, vertical `l2`, the quarter arc about
/// (35, 15)) solved; with `free_turn` the same drawing without the horizontal and vertical and
/// its second line's far end held, started where the first solve left it.
fn filleted_corner(free_turn: bool) -> Result<(Corner, Vec<f64>), String> {
    let pts = [
        (10.0, 10.0),
        (35.0, 10.0),
        (35.0, 15.0),
        (40.0, 15.0),
        (40.0, 30.0),
    ];
    let c = corner(pts[0], pts[1], pts[2], pts[3], pts[4], false, false, true);
    let x = plain(&c.s.sys, &c.s.x)?;
    if !free_turn {
        return Ok((c, x));
    }
    let d = corner(pts[0], pts[1], pts[2], pts[3], pts[4], false, true, false);
    Ok((d, x))
}

fn follows_its_corner_when_it_mirrors() -> Result<String, String> {
    let (mut c, x) = filleted_corner(false)?;
    let q = c.s.pt((40.0, -20.0), true);
    c.s.add(Constraint::Coincident { a: c.far2, b: q });
    let mut start = x;
    start.extend([40.0, -20.0]);
    let (y, swapped) =
        sensed(&c.s.sys, &c.fillet, &start, &start).map_err(|e| format!("refused: {e}"))?;
    let f = stored(&c.fillet, swapped);
    let sw = sweep_deg(&c.s, &y, &f);
    if (sw - 90.0).abs() < 1e-6 && lines_leave(&c.s, &y, &f) {
        Ok(format!("sweep {sw:.6} deg, swapped {swapped}, lines leave"))
    } else {
        Err(format!("sweep {sw}, swapped {swapped}"))
    }
}

fn midpoint_when_the_corner_mirrors() -> Result<String, String> {
    let (mut c, x) = filleted_corner(false)?;
    let m = c.s.pt((38.0, 12.0), false);
    let id = c.s.add(Constraint::PointAlongArc {
        p: m,
        centre: c.fillet.centre,
        start: c.fillet.start,
        end: c.fillet.end,
        t: 0.5,
    });
    let q = c.s.pt((40.0, -20.0), true);
    c.s.add(Constraint::Coincident { a: c.far2, b: q });
    let mut start = x;
    start.extend([38.0, 12.0, 40.0, -20.0]);
    match sensed(&c.s.sys, &c.fillet, &start, &start) {
        Err(e) => Ok(format!("refused: {e}")),
        Ok((y, swapped)) => {
            let r = midpoint_residual(&c.s.sys, id, swapped, &y)?;
            if r < 1e-6 {
                Ok(format!("ok, swapped {swapped}, midpoint residual {r:.1e}"))
            } else {
                Err(format!("reported ok with the midpoint {r} off"))
            }
        }
    }
}

fn folded_through_flat_is_refused() -> Result<String, String> {
    let (c, x0) = filleted_corner(true)?;
    let mut x = x0;
    let mut refused = None;
    for step in 1..=16 {
        let t = f64::from(step) / 16.0 * PI;
        let reference = x.clone();
        let mut start = x.clone();
        let a = FRAC_PI_2 - t;
        start[c.far2.x.index()] = 40.0 + 15.0 * a.cos();
        start[c.far2.y.index()] = 10.0 + 15.0 * a.sin();
        // The pin's drag of a held point leaves the rest where it can: least motion (a feasible
        // solve carries the whole rigid corner along with the held point instead).
        match sensed_for(
            &c.s.sys,
            &c.fillet,
            &start,
            &reference,
            Objective::LeastMotion,
        ) {
            Ok((y, _)) => x = y,
            Err(SensedError::Folded { constraints }) if !constraints.is_empty() => {
                refused = Some(step);
                break;
            }
            Err(e) => return Err(format!("step {step}: {e}")),
        }
    }
    match refused {
        Some(s) if (7..=9).contains(&s) => Ok(format!("refused as a fold at step {s}")),
        r => Err(format!("refused at {r:?}")),
    }
}

fn residual_shows_a_violated_tying_constraint() -> Result<String, String> {
    let mut s = Scene::new();
    let a = s.pt((-5.0, 3.0), false);
    let end = s.pt((5.0, 3.0), false);
    let centre = s.pt((0.0, 0.0), false);
    let radius = s.sys.var();
    s.x.push(5.0);
    let circle = CircleVar { centre, radius };
    let q = s.pt((0.0, 5.0), false);
    s.add(Constraint::OnCircle { p: q, circle });
    s.add(Constraint::Coincident { a: end, b: q });
    let free = s.add(Constraint::TangentLine {
        circle,
        a,
        b: end,
        side: Side::Right,
    });
    let touch = s.add(Constraint::TangentLineAt {
        circle,
        a,
        b: end,
        p: end,
    });
    let r = constraint_residual(&s.sys, free, &s.x).map_err(|e| format!("{e}"))?;
    let rt = constraint_residual(&s.sys, touch, &s.x).map_err(|e| format!("{e}"))?;
    // The distance from the centre to the line is 3 against a radius of 5.
    if (r - 2.0).abs() < 1e-12 && rt > 1e-6 {
        Ok(format!("touch-free {r}, at the touch point {rt}"))
    } else {
        Err(format!("touch-free {r}, at the touch point {rt}"))
    }
}

const CASES: &[(&str, Run)] = &[
    (
        "tests.rs::a_fillet_the_solve_leaves_in_place_keeps_its_short_arc_against_a_mirrored_reference",
        short_arc_against_mirrored_reference,
    ),
    (
        "tests.rs::a_midpoint_on_a_fillet_stays_satisfied_when_the_solve_swaps_its_ends",
        midpoint_when_the_solve_swaps_its_ends,
    ),
    (
        "tests.rs::a_mirrored_fillet_over_three_quarters_of_a_turn_stays_the_arc_its_lines_leave",
        three_quarter_fillet_mirrored,
    ),
    (
        "tests.rs::a_fillet_follows_its_corner_when_the_corner_mirrors",
        follows_its_corner_when_it_mirrors,
    ),
    (
        "tests.rs::a_midpoint_on_a_fillet_stays_satisfied_when_the_corner_mirrors",
        midpoint_when_the_corner_mirrors,
    ),
    (
        "tests.rs::a_fillet_folded_through_flat_is_refused_like_a_fold",
        folded_through_flat_is_refused,
    ),
    (
        "coincident_tangent_tests.rs::constraint_residual_still_shows_a_violated_tying_constraint",
        residual_shows_a_violated_tying_constraint,
    ),
];

/// The rows: `(key, outcome, detail)`.
pub fn rows() -> Vec<(String, &'static str, String)> {
    CASES
        .iter()
        .map(|(key, run)| match run() {
            Ok(d) => ((*key).to_string(), "match-truth", d),
            Err(e) => ((*key).to_string(), "differs", e),
        })
        .collect()
}
