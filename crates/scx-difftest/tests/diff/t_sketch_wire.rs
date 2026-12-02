// Written for solidcorex. Apache-2.0.
//! The pin's 3-D wire sketch tests (`wire_solve_tests.rs`) replayed against
//! `scx_sketch::wire` (research 88 PT25), rows of the sketch replay (`t_sketch_replay`).
//!
//! Each test's scene is the drawn points, curves and constraints the pin's sketch record
//! builds; what the record itself does (names, ids, saving, refusing a constraint as it is
//! added) is the application's and stays listed in `sketch_replay_unsupported.txt`. Where
//! the record resolves a reference to fixed geometry (a model edge's end, the sketch's own
//! 2-D point in its frame, a model plane) the scene passes that place as a fixed operand; a
//! reference the record cannot resolve (no frame, an unresolved plane, a world point on a
//! model plane) is a constraint with no operands. A driven dimension is no constraint of the
//! solve: it is measured after. The assertions are the pin test's own, at its tolerances.

#![allow(clippy::disallowed_methods)]

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_sketch::wire::{
    CurveShape, Operand, WIRE_WORK, WireConstraint, WireCurve, WireKind, WirePlane, WireReport,
    WireSystem, arc_through, solve_wires,
};

const PI: f64 = std::f64::consts::PI;

fn v(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn sub(a: Point3, b: Point3) -> Vec3 {
    Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}

fn dist(a: Point3, b: Point3) -> f64 {
    sub(a, b).length()
}

fn close(a: Point3, b: Point3) -> bool {
    dist(a, b) < 1e-7
}

/// A scene: the system and, after each solve, the points where the solve put them.
#[derive(Default)]
struct Sc {
    sys: WireSystem,
}

type Line = (usize, usize);

impl Sc {
    fn curve(&mut self, pts: &[Point3], shape: CurveShape) -> usize {
        let first = self.sys.points.len();
        self.sys.points.extend_from_slice(pts);
        self.sys.curves.push(WireCurve {
            first,
            len: pts.len(),
            shape,
        });
        first
    }
    fn pt(&mut self, p: Point3) -> usize {
        self.curve(&[p], CurveShape::Through)
    }
    fn line(&mut self, a: Point3, b: Point3) -> Line {
        let f = self.curve(&[a, b], CurveShape::Through);
        (f, f + 1)
    }
    fn arc(&mut self, a: Point3, b: Point3, c: Point3) -> [usize; 3] {
        let f = self.curve(&[a, b, c], CurveShape::Arc);
        [f, f + 1, f + 2]
    }
    fn at(&self, s: usize) -> Point3 {
        self.sys.points[s]
    }
    fn add(&mut self, kind: WireKind, pts: &[usize]) -> usize {
        self.add_ops(
            kind,
            Some(pts.iter().map(|s| Operand::Moving(*s)).collect()),
        )
    }
    fn add_ops(&mut self, kind: WireKind, operands: Option<Vec<Operand>>) -> usize {
        self.sys.constraints.push(WireConstraint { kind, operands });
        self.sys.constraints.len() - 1
    }
    fn fix(&mut self, s: usize) -> usize {
        let at = self.at(s);
        self.add(WireKind::Fix { at }, &[s])
    }
    fn fix_at(&mut self, s: usize, at: Point3) -> usize {
        self.add(WireKind::Fix { at }, &[s])
    }
    fn join(&mut self, a: usize, b: usize) -> usize {
        self.add(WireKind::Coincident, &[a, b])
    }
    /// The pin's `angle_kind`: reversed flags by the ends that meet, else start to end both.
    fn angle(&mut self, a: Line, b: Line, deg: f64) -> usize {
        let (ea, eb) = ([a.0, a.1], [b.0, b.1]);
        let mut flags = (false, false);
        'meet: for (ia, pa) in ea.iter().enumerate() {
            for (ib, pb) in eb.iter().enumerate() {
                if dist(self.at(*pa), self.at(*pb)) < 1e-9 || self.joined(*pa, *pb) {
                    flags = (ia == 1, ib == 1);
                    break 'meet;
                }
            }
        }
        self.add(
            WireKind::Angle {
                a_reversed: flags.0,
                b_reversed: flags.1,
                value: deg.to_radians(),
            },
            &[a.0, a.1, b.0, b.1],
        )
    }
    fn joined(&self, p: usize, q: usize) -> bool {
        self.sys.constraints.iter().any(|c| {
            c.kind == WireKind::Coincident
                && matches!(c.operands.as_deref(), Some([Operand::Moving(a), Operand::Moving(b)])
                    if (*a == p && *b == q) || (*a == q && *b == p))
        })
    }
    /// The pin's `tangent_kind`: the first line end and arc end that meet.
    fn tangent(&mut self, l: Line, a: [usize; 3]) -> Option<usize> {
        for (le, lp) in [l.0, l.1].into_iter().enumerate() {
            for (ae, ap) in [(0, a[0]), (2, a[2])] {
                if dist(self.at(lp), self.at(ap)) < 1e-9 || self.joined(lp, ap) {
                    return Some(self.add(
                        WireKind::Tangent {
                            line_at_end: le == 1,
                            arc_at_end: ae == 2,
                        },
                        &[l.0, l.1, a[0], a[1], a[2]],
                    ));
                }
            }
        }
        None
    }
    /// Solve as the pin's `solve_wires(None)` (or a drag of `hold`), placing the points.
    fn solve_held(&mut self, hold: Option<usize>) -> Result<WireReport, String> {
        let mut budget = Budget::new(WIRE_WORK);
        let s = solve_wires(&self.sys, hold, true, &mut budget, &Stop::default())
            .map_err(|e| format!("{e:?}"))?;
        self.sys.points = s.points;
        Ok(s.report)
    }
    fn solve(&mut self) -> Result<WireReport, String> {
        self.solve_held(None)
    }
    fn measure(&self, kind: WireKind, pts: &[usize]) -> Option<f64> {
        let at: Vec<Point3> = pts.iter().map(|s| self.at(*s)).collect();
        kind.measure(&at)
    }
}

fn xy() -> WirePlane {
    WirePlane::origin_square_to(Axis::Z)
}
fn yz() -> WirePlane {
    WirePlane::origin_square_to(Axis::X)
}
fn xz() -> WirePlane {
    WirePlane::origin_square_to(Axis::Y)
}

/// The failed checks of a case, `Ok` with what holds.
type Out = Result<String, String>;

macro_rules! want {
    ($c:expr, $($m:tt)*) => {
        let held: bool = $c;
        if !held {
            return Err(format!($($m)*));
        }
    };
}

fn sketch_without_constraints() -> Out {
    let mut s = Sc::default();
    s.line(v(0.0, 0.0, 0.0), v(10.0, 3.0, 4.0));
    let before = s.sys.points.clone();
    let r = s.solve()?;
    want!(r.ok && r.dof == 6, "{r:?}");
    want!(s.sys.points == before, "moved");
    Ok("dof 6, nothing moves".into())
}

fn along_axis() -> Out {
    let mut s = Sc::default();
    let l = s.line(v(0.0, 0.0, 0.0), v(100.0, 2.0, -3.0));
    s.add(WireKind::AlongAxis { axis: Axis::X }, &[l.0, l.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let (a, b) = (s.at(l.0), s.at(l.1));
    want!(
        (a.y - b.y).abs() < 1e-9 && (a.z - b.z).abs() < 1e-9,
        "{a:?} {b:?}"
    );
    want!(((b.x - a.x) - 100.0).abs() < 1e-6, "run {}", b.x - a.x);
    want!(r.dof == 4, "dof {}", r.dof);
    Ok("ends' y and z agree, run 100, dof 4".into())
}

fn fixed_corner() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(50.0, 1.0, 1.0));
    let b = s.line(v(50.0, 1.0, 1.0), v(49.0, 2.0, 40.0));
    s.join(a.1, b.0);
    s.fix_at(a.0, v(0.0, 0.0, 0.0));
    s.add(WireKind::AlongAxis { axis: Axis::X }, &[a.0, a.1]);
    s.add(WireKind::AlongAxis { axis: Axis::Z }, &[b.0, b.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(a.0), v(0.0, 0.0, 0.0)), "start moved");
    let corner = s.at(a.1);
    want!(close(corner, s.at(b.0)), "joint");
    want!(corner.y.abs() < 1e-9 && corner.z.abs() < 1e-9, "{corner:?}");
    let top = s.at(b.1);
    want!(
        (top.x - corner.x).abs() < 1e-9 && (top.y - corner.y).abs() < 1e-9,
        "{top:?}"
    );
    want!(r.dof == 2, "dof {}", r.dof);
    Ok("run on X, rise vertical, dof 2".into())
}

fn point_on_line(o: Point3, d: Point3, q: Point3) -> Result<(Sc, usize, WireReport), String> {
    let mut s = Sc::default();
    let l = s.line(o, v(o.x + d.x, o.y + d.y, o.z + d.z));
    s.fix(l.0);
    s.fix(l.1);
    let q = s.pt(q);
    s.add(WireKind::PointOnLine, &[q, l.0, l.1]);
    let r = s.solve()?;
    Ok((s, q, r))
}

fn point_slides() -> Out {
    let (s, q, r) = point_on_line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0), v(4.0, 3.0, 4.0))?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(q), v(4.0, 0.0, 0.0)), "{:?}", s.at(q));
    want!(r.dof == 1, "dof {}", r.dof);
    Ok("to (4,0,0), dof 1".into())
}

fn far_from_origin() -> Out {
    let o = v(4.0e5, -3.0e5, 2.5e5);
    let (_, _, r) = point_on_line(
        o,
        v(3.0e5, 4.0e5, 1.2e5),
        v(o.x + 1.0e5, o.y + 1.0e5, o.z + 3.0e4),
    )?;
    want!(r.ok && r.dof == 1, "{r:?}");
    Ok("dof 1 at 400 m".into())
}

fn conflicting() -> Out {
    let mut s = Sc::default();
    let l = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    s.fix_at(l.0, v(0.0, 0.0, 0.0));
    s.fix_at(l.1, v(0.0, 10.0, 0.0));
    let k = s.add(WireKind::AlongAxis { axis: Axis::X }, &[l.0, l.1]);
    let before = s.sys.points.clone();
    let r = s.solve()?;
    want!(!r.ok && r.failing == vec![k], "{r:?}");
    want!(s.sys.points == before, "moved");
    Ok("fails the axis, nothing moves".into())
}

fn held_point() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(10.0, 0.0, 0.0), v(10.0, 0.0, 10.0));
    s.join(a.1, b.0);
    s.fix_at(a.0, v(0.0, 0.0, 0.0));
    s.add(WireKind::AlongAxis { axis: Axis::Z }, &[b.0, b.1]);
    s.sys.points[b.0] = v(20.0, 5.0, 0.0);
    let r = s.solve_held(Some(b.0))?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(b.0), v(20.0, 5.0, 0.0)), "{:?}", s.at(b.0));
    want!(close(s.at(a.1), v(20.0, 5.0, 0.0)), "{:?}", s.at(a.1));
    let top = s.at(b.1);
    want!(
        (top.x - 20.0).abs() < 1e-9 && (top.y - 5.0).abs() < 1e-9,
        "{top:?}"
    );
    Ok("held at (20,5,0), joint and rise follow".into())
}

/// An arc whose through point is held on the line between its fixed ends.
fn squeezed(s: &mut Sc, coincide: bool) -> [usize; 3] {
    let a = s.arc(v(0.0, 0.0, 0.0), v(5.0, 5.0, 0.0), v(10.0, 0.0, 0.0));
    let l = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    s.fix(l.0);
    s.fix(l.1);
    s.add(WireKind::PointOnLine, &[a[1], l.0, l.1]);
    if coincide {
        s.join(a[0], l.0);
        s.join(a[2], l.1);
    }
    a
}

fn arc_squeezed() -> Out {
    let mut s = Sc::default();
    squeezed(&mut s, true);
    let before = s.sys.points.clone();
    let r = s.solve()?;
    want!(!r.ok, "{r:?}");
    want!(s.sys.points == before, "the arc changed");
    Ok("fails, the arc keeps its shape".into())
}

fn rebuild_holds_back_own_group() -> Out {
    let mut s = Sc::default();
    let a = squeezed(&mut s, false);
    let good = s.line(v(20.0, 0.0, 0.0), v(21.0, 1.0, 30.0));
    s.add(WireKind::AlongAxis { axis: Axis::Z }, &[good.0, good.1]);
    let arc_before: Vec<Point3> = a.iter().map(|i| s.at(*i)).collect();
    let r = s.solve()?;
    want!(!r.ok, "{r:?}");
    want!(
        a.iter().map(|i| s.at(*i)).collect::<Vec<_>>() == arc_before,
        "the arc changed"
    );
    let d = sub(s.at(good.1), s.at(good.0));
    want!(d.x.abs() < 1e-9 && d.y.abs() < 1e-9, "{d:?}");
    Ok("the arc fails and keeps its shape, the other line solves".into())
}

fn control_spline() -> Out {
    let mut s = Sc::default();
    let ctrl = [
        v(0.0, 0.0, 0.0),
        v(10.0, 20.0, 5.0),
        v(30.0, 25.0, -10.0),
        v(50.0, 0.0, 15.0),
    ];
    let f = s.curve(&ctrl, CurveShape::Control);
    let r = s.solve()?;
    want!(r.dof == 12, "dof {}", r.dof);
    s.add(WireKind::OnPlane { plane: xy() }, &[f + 2]);
    let r = s.solve()?;
    want!(r.ok && r.dof == 11, "{r:?}");
    let moved = s.at(f + 2);
    want!(
        moved.z.abs() < 1e-9 && close(moved, v(30.0, 25.0, 0.0)),
        "{moved:?}"
    );
    let mut want = ctrl;
    want[2] = moved;
    want!(s.sys.points[f..f + 4] == want, "other control points moved");
    Ok("dof 12, then on XY (30,25,0), dof 11".into())
}

fn drawn_one_at_a_time() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 1.0, 1.0));
    let b = s.line(v(10.0, 1.0, 1.0), v(10.0, 10.0, 1.0));
    s.join(a.1, b.0);
    let c = s.line(v(10.0, 1.0, 1.0), v(10.0, 1.0, 10.0));
    s.join(b.0, c.0);
    let q = s.pt(v(10.0, 10.0, 1.0));
    s.join(b.1, q);
    // A world-space curve at a's start, not joined.
    s.line(v(0.0, 0.0, 0.0), v(0.0, 5.0, 0.0));
    s.fix_at(a.0, v(0.0, 0.0, 0.0));
    s.add(WireKind::AlongAxis { axis: Axis::X }, &[a.0, a.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let corner = s.at(a.1);
    want!(corner.y.abs() < 1e-9 && corner.z.abs() < 1e-9, "{corner:?}");
    want!(
        close(s.at(b.0), corner) && close(s.at(c.0), corner),
        "corner split"
    );
    want!(close(s.at(q), s.at(b.1)), "q left b's end");
    want!(r.dof == 13, "dof {}", r.dof);
    Ok("corner on X with all three ends, dof 13".into())
}

fn joined_fixed_twice() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(10.0, 0.0, 0.0), v(10.0, 10.0, 0.0));
    s.join(a.1, b.0);
    s.fix_at(a.1, v(10.0, 0.0, 0.0));
    let k = s.fix_at(b.0, v(11.0, 0.0, 0.0));
    let before = s.sys.points.clone();
    let r = s.solve()?;
    want!(!r.ok && r.failing == vec![k], "{r:?}");
    want!(s.sys.points == before, "moved");
    Ok("the second fix fails, nothing moves".into())
}

fn too_large() -> Out {
    let mut s = Sc::default();
    let mut ids: Vec<Line> = Vec::new();
    for i in 0..520 {
        let x = f64::from(i);
        let l = s.line(v(x, 0.0, 0.0), v(x + 1.0, 0.1, 0.0));
        if let Some(prev) = ids.last().copied() {
            s.sys.points[l.0] = s.at(prev.1);
            s.join(prev.1, l.0);
        }
        ids.push(l);
    }
    for l in &ids {
        s.add(WireKind::AlongAxis { axis: Axis::X }, &[l.0, l.1]);
    }
    let before = s.sys.points.clone();
    let r = s.solve()?;
    want!(!r.ok, "{r:?}");
    want!(
        r.oversized.map(|o| o.unknowns) == Some(1563),
        "{:?}",
        r.oversized
    );
    want!(s.sys.points == before, "moved");
    Ok("oversized 1563 unknowns, nothing moves".into())
}

fn failing_group_leaves_others() -> Out {
    let mut s = Sc::default();
    let bad = s.line(v(0.0, 0.0, 0.0), v(0.0, 10.0, 0.0));
    s.fix(bad.0);
    s.fix(bad.1);
    s.add(WireKind::AlongAxis { axis: Axis::X }, &[bad.0, bad.1]);
    let good = s.line(v(20.0, 0.0, 0.0), v(21.0, 1.0, 30.0));
    s.add(WireKind::AlongAxis { axis: Axis::Z }, &[good.0, good.1]);
    let r = s.solve()?;
    want!(!r.ok, "{r:?}");
    let d = sub(s.at(good.1), s.at(good.0));
    want!(d.x.abs() < 1e-9 && d.y.abs() < 1e-9, "{d:?}");
    want!(
        close(s.at(bad.1), v(0.0, 10.0, 0.0)),
        "the failing line moved"
    );
    Ok("the conflict stays, the other line solves".into())
}

fn length_dimension() -> Out {
    let mut s = Sc::default();
    let l = s.line(v(0.0, 0.0, 0.0), v(3.0, 4.0, 0.0));
    s.fix(l.0);
    s.add(WireKind::Distance { value: 10.0 }, &[l.0, l.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(l.1), v(6.0, 8.0, 0.0)), "{:?}", s.at(l.1));
    want!(r.dof == 2, "dof {}", r.dof);
    Ok("end to (6,8,0), dof 2".into())
}

fn axis_distance_side() -> Out {
    let mut s = Sc::default();
    let a = s.pt(v(10.0, 0.0, 0.0));
    let b = s.pt(v(3.0, 5.0, 1.0));
    s.fix(a);
    s.add(
        WireKind::AxisDistance {
            axis: Axis::X,
            reversed: true,
            value: 20.0,
        },
        &[a, b],
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(b), v(-10.0, 5.0, 1.0)), "{:?}", s.at(b));
    Ok("to (-10,5,1)".into())
}

fn angle_turns_free_line() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(0.0, 0.0, 0.0), v(5.0, 0.0, 5.0));
    s.fix(a.0);
    s.fix(a.1);
    s.fix(b.0);
    let k = s.angle(a, b, 90.0);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let end = s.at(b.1);
    want!(end.x.abs() < 1e-7 && end.z > 0.0, "{end:?}");
    let m = s.measure(s.sys.constraints[k].kind, &[a.0, a.1, b.0, b.1]);
    want!(m.is_some_and(|m| (m - PI / 2.0).abs() < 1e-9), "{m:?}");
    Ok("square to the first, measures 90°".into())
}

fn radius_dimension() -> Out {
    let mut s = Sc::default();
    let a = s.arc(v(-5.0, 0.0, 0.0), v(0.0, 5.0, 0.0), v(5.0, 0.0, 0.0));
    s.fix(a[0]);
    s.fix(a[2]);
    s.add(WireKind::Radius { value: 8.0 }, &a);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let rad = arc_through(s.at(a[0]), s.at(a[1]), s.at(a[2])).map(|c| c.1);
    want!(rad.is_some_and(|r| (r - 8.0).abs() < 1e-7), "{rad:?}");
    Ok("radius 8".into())
}

fn driven_measures() -> Out {
    let mut s = Sc::default();
    let l = s.line(v(0.0, 0.0, 0.0), v(3.0, 4.0, 12.0));
    let r = s.solve()?;
    want!(r.ok && r.dof == 6, "{r:?}");
    let m = s.measure(WireKind::Distance { value: 1.0 }, &[l.0, l.1]);
    want!(m.is_some_and(|m| (m - 13.0).abs() < 1e-9), "{m:?}");
    s.fix_at(l.0, v(0.0, 0.0, 0.0));
    s.add(
        WireKind::AxisDistance {
            axis: Axis::Z,
            reversed: false,
            value: 12.0,
        },
        &[l.0, l.1],
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    Ok("dof 6, measures 13 (the record's refusals are the application's)".into())
}

fn angle_at_joint() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(10.0, 0.0, 0.0), v(0.0, 0.0, 0.0));
    let b = s.line(v(10.0, 0.0, 0.0), v(20.0, 0.0, 0.0));
    s.join(a.0, b.0);
    s.fix(a.0);
    s.fix(a.1);
    let k = s.angle(a, b, 60.0);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let m = s.measure(s.sys.constraints[k].kind, &[a.0, a.1, b.0, b.1]);
    want!(
        m.is_some_and(|m| (m - 60f64.to_radians()).abs() < 1e-9),
        "{m:?}"
    );
    let (corner, tip, far) = (s.at(b.0), s.at(b.1), s.at(a.1));
    let (u, w) = (sub(far, corner), sub(tip, corner));
    want!(
        (u.dot(w) / (u.length() * w.length()) - 0.5).abs() < 1e-9,
        "corner angle"
    );
    want!((w.length() - 10.0).abs() < 2.0, "leg {}", w.length());
    Ok("corner opens to 60°, leg about 10".into())
}

fn angles_0_and_180() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(0.0, 5.0, 0.0), v(8.0, 9.0, 3.0));
    let c = s.line(v(0.0, -5.0, 0.0), v(-8.0, -7.0, 1.0));
    for p in [a.0, a.1, b.0, c.0] {
        s.fix(p);
    }
    s.angle(a, b, 0.0);
    s.angle(a, c, 180.0);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let (db, dc) = (sub(s.at(b.1), s.at(b.0)), sub(s.at(c.1), s.at(c.0)));
    want!(
        db.y.abs() < 1e-9 && db.z.abs() < 1e-9 && db.x > 0.0,
        "{db:?}"
    );
    want!(
        dc.y.abs() < 1e-9 && dc.z.abs() < 1e-9 && dc.x < 0.0,
        "{dc:?}"
    );
    want!(r.dof == 2, "dof {}", r.dof);
    Ok("parallel either way, dof 2".into())
}

fn driven_any_number() -> Out {
    let mut s = Sc::default();
    let l = s.line(v(0.0, 0.0, 0.0), v(1.5e6, 0.0, 0.0));
    let a = s.arc(v(0.0, 0.0, 0.0), v(5.0, 1e-3, 0.0), v(10.0, 0.0, 0.0));
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let long = s.measure(WireKind::Distance { value: 0.0 }, &[l.0, l.1]);
    want!(long.is_some_and(|m| (m - 1.5e6).abs() < 1e-6), "{long:?}");
    let rad = s.measure(WireKind::Radius { value: 0.0 }, &a);
    want!(rad.is_some_and(|m| m > 1e3), "{rad:?}");
    Ok("measures 1.5e6 and a radius past 1e3".into())
}

fn angle_stalled_beside_distance() -> Out {
    let mut s = Sc::default();
    let k = 1.0 / 13.0;
    let dir = Vec3::new(3.0 * k, 4.0 * k, 12.0 * k);
    let a = s.line(
        v(0.0, 0.0, 0.0),
        v(dir.x * 1000.0, dir.y * 1000.0, dir.z * 1000.0),
    );
    let b = s.line(
        v(0.0, 0.0, 0.0),
        v(dir.x * 700.0, dir.y * 700.0, dir.z * 700.0),
    );
    s.join(a.0, b.0);
    s.fix(a.0);
    s.fix(a.1);
    s.add(WireKind::Distance { value: 700.0 }, &[b.0, b.1]);
    s.angle(a, b, 40.0);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let w = sub(s.at(b.1), v(0.0, 0.0, 0.0));
    want!(
        (w.length() - 700.0).abs() < 1e-6
            && (w.dot(dir) / w.length() - 40f64.to_radians().cos()).abs() < 1e-9,
        "{w:?}"
    );
    Ok("turned to 40°, 700 long".into())
}

fn angle_building_scale() -> Out {
    for l in [1000.0f64, 5000.0, 20000.0] {
        let mut s = Sc::default();
        let a = s.line(v(0.0, 0.0, 0.0), v(l, 0.0, 0.0));
        let b = s.line(v(0.0, l / 2.0, 0.0), v(l, l / 2.0, 1e-10 * l));
        s.fix(a.0);
        s.fix(a.1);
        s.fix(b.0);
        s.add(WireKind::Distance { value: l }, &[b.0, b.1]);
        let k = s.angle(a, b, 50.0);
        let r = s.solve()?;
        want!(r.ok, "{l}: {r:?}");
        let m = s.measure(s.sys.constraints[k].kind, &[a.0, a.1, b.0, b.1]);
        want!(
            m.is_some_and(|m| (m - 50f64.to_radians()).abs() < 1e-9),
            "{l}: {m:?}"
        );
    }
    Ok("50° at 1, 5 and 20 m".into())
}

fn parallel_perpendicular_equal() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(0.0, 5.0, 0.0), v(8.0, 6.0, 2.0));
    let c = s.line(v(0.0, 0.0, 0.0), v(1.0, 9.0, 3.0));
    for p in [a.0, a.1, b.0, c.0] {
        s.fix(p);
    }
    s.add(WireKind::Parallel, &[a.0, a.1, b.0, b.1]);
    s.add(WireKind::Equal { arcs: false }, &[a.0, a.1, b.0, b.1]);
    s.add(WireKind::Perpendicular, &[a.0, a.1, c.0, c.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(b.1), v(10.0, 5.0, 0.0)), "{:?}", s.at(b.1));
    want!(s.at(c.1).x.abs() < 1e-7, "{:?}", s.at(c.1));
    Ok("b ends at (10,5,0), c square".into())
}

fn collinear() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(20.0, 3.0, 4.0), v(30.0, 3.0, 4.0));
    s.fix(a.0);
    s.fix(a.1);
    s.add(WireKind::Collinear, &[a.0, a.1, b.0, b.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    for p in [b.0, b.1] {
        let q = s.at(p);
        want!(q.y.abs() < 1e-7 && q.z.abs() < 1e-7, "{q:?}");
    }
    Ok("b on the X axis".into())
}

fn quarter(s: &mut Sc) -> [usize; 3] {
    let h = std::f64::consts::FRAC_1_SQRT_2 * 10.0;
    let a = s.arc(v(10.0, 0.0, 0.0), v(h, h, 0.0), v(0.0, 10.0, 0.0));
    for p in a {
        s.fix(p);
    }
    a
}

fn line_turns_tangent() -> Out {
    let mut s = Sc::default();
    let arc = quarter(&mut s);
    let l = s.line(v(0.0, 10.0, 0.0), v(-8.0, 13.0, 1.0));
    want!(s.tangent(l, arc).is_some(), "they meet");
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let end = s.at(l.1);
    want!(
        (end.y - 10.0).abs() < 1e-7 && end.z.abs() < 1e-7 && end.x < 0.0,
        "{end:?}"
    );
    want!(close(s.at(l.0), v(0.0, 10.0, 0.0)), "start moved");
    let far = s.line(v(50.0, 50.0, 0.0), v(60.0, 50.0, 0.0));
    want!(s.tangent(far, arc).is_none(), "a far line took a tangent");
    Ok("runs along -X from the arc's end".into())
}

fn tangent_never_folds_back() -> Out {
    let mut s = Sc::default();
    let h = std::f64::consts::FRAC_1_SQRT_2 * 10.0;
    let arc = s.arc(v(10.0, 0.0, 0.0), v(h, h, 0.0), v(0.0, 10.0, 0.0));
    let l = s.line(v(0.0, 10.0, 0.0), v(8.0, 10.5, 0.0));
    s.join(arc[2], l.0);
    for p in arc {
        s.fix(p);
    }
    want!(s.tangent(l, arc).is_some(), "they meet");
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let d = sub(s.at(l.1), s.at(l.0));
    want!(d.x < 0.0 && d.y.abs() < 1e-9 && d.z.abs() < 1e-9, "{d:?}");
    Ok("runs on in -X".into())
}

fn tangent_at_arc_start() -> Out {
    let mut s = Sc::default();
    let h = std::f64::consts::FRAC_1_SQRT_2 * 10.0;
    let arc = s.arc(v(10.0, 0.0, 0.0), v(h, h, 0.0), v(0.0, 10.0, 0.0));
    let l = s.line(v(11.0, -8.0, 0.5), v(10.0, 0.0, 0.0));
    s.join(arc[0], l.1);
    for p in arc {
        s.fix(p);
    }
    let k = s.tangent(l, arc);
    want!(
        k.is_some_and(|k| s.sys.constraints[k].kind
            == WireKind::Tangent {
                line_at_end: true,
                arc_at_end: false
            }),
        "{k:?}"
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let d = sub(s.at(l.0), s.at(l.1));
    want!(d.y < 0.0 && d.x.abs() < 1e-9 && d.z.abs() < 1e-9, "{d:?}");
    Ok("line end at the arc's start, runs back in -Y".into())
}

fn plane_relations() -> Out {
    let mut s = Sc::default();
    let l = s.line(v(0.0, 0.0, 0.0), v(10.0, 1.0, 7.0));
    s.fix(l.0);
    s.add(WireKind::ParallelToPlane { plane: xy() }, &[l.0, l.1]);
    let q = s.pt(v(3.0, 4.0, 5.0));
    s.add(WireKind::OnPlane { plane: yz() }, &[q]);
    let p = s.pt(v(1.0, -2.0, 3.0));
    s.add(
        WireKind::PlaneDistance {
            plane: xz(),
            reversed: true,
            value: 6.0,
        },
        &[p],
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(s.at(l.1).z.abs() < 1e-7, "{:?}", s.at(l.1));
    want!(close(s.at(q), v(0.0, 4.0, 5.0)), "{:?}", s.at(q));
    want!(close(s.at(p), v(1.0, -6.0, 3.0)), "{:?}", s.at(p));
    let m = s.line(v(0.0, 0.0, 0.0), v(3.0f64.sqrt(), 0.0, 1.0));
    let k = WireKind::PlaneAngle {
        plane: xy(),
        reversed: false,
        value: 0.0,
    };
    let a = s.measure(k, &[m.0, m.1]);
    want!(a.is_some_and(|a| (a - PI / 6.0).abs() < 1e-12), "{a:?}");
    Ok("end on z=0, q to (0,4,5), r to (1,-6,3), measures 30°".into())
}

fn angles_to_a_plane() -> Out {
    let mut s = Sc::default();
    let flat = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let slope = s.line(v(0.0, 5.0, 0.0), v(3.0f64.sqrt() * 5.0, 5.0, 5.0));
    let up = s.line(v(0.0, 9.0, 0.0), v(0.1, 9.0, 10.0));
    for l in [flat, slope, up] {
        s.fix(l.0);
    }
    for (l, deg) in [(flat, 80.0f64), (slope, 0.0), (up, 90.0)] {
        s.add(
            WireKind::PlaneAngle {
                plane: xy(),
                reversed: false,
                value: deg.to_radians(),
            },
            &[l.0, l.1],
        );
    }
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let dir = |l: Line| {
        let d = sub(s.at(l.1), s.at(l.0));
        d * (1.0 / d.length())
    };
    want!(
        (dir(flat).z - 80f64.to_radians().sin()).abs() < 1e-9,
        "{:?}",
        dir(flat)
    );
    want!(dir(slope).z.abs() < 1e-9, "{:?}", dir(slope));
    want!((dir(up).z - 1.0).abs() < 1e-9, "{:?}", dir(up));
    Ok("80°, 0° and 90° to XY".into())
}

fn perpendicular_from_parallel() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.line(v(0.0, 5.0, 0.0), v(10.0, 5.0, 0.0));
    s.fix(a.0);
    s.fix(a.1);
    s.fix(b.0);
    s.add(WireKind::Perpendicular, &[a.0, a.1, b.0, b.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let d = sub(s.at(b.1), s.at(b.0));
    want!(d.x.abs() < 1e-9 && d.length() > 1.0, "{d:?}");
    Ok("nudged off parallel, square".into())
}

fn perpendicular_hair_off() -> Out {
    let mut s = Sc::default();
    let a = s.line(v(0.0, 0.0, 0.0), v(5000.0, 0.0, 0.0));
    let b = s.line(v(0.0, 2500.0, 0.0), v(5000.0, 2500.0, 5e-7));
    s.fix(a.0);
    s.fix(a.1);
    s.fix(b.0);
    s.add(WireKind::Distance { value: 5000.0 }, &[b.0, b.1]);
    s.add(WireKind::Perpendicular, &[a.0, a.1, b.0, b.1]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let d = sub(s.at(b.1), s.at(b.0));
    want!(
        d.x.abs() < 1e-6 && (d.length() - 5000.0).abs() < 1e-6,
        "{d:?}"
    );
    Ok("square, 5000 long".into())
}

fn equal_arcs_one_radius() -> Out {
    let mut s = Sc::default();
    let a = s.arc(v(0.0, 0.0, 0.0), v(5.0, 5.0, 0.0), v(10.0, 0.0, 0.0));
    let b = s.arc(v(0.0, 20.0, 0.0), v(3.0, 23.0, 0.0), v(6.0, 20.0, 0.0));
    for p in a {
        s.fix(p);
    }
    s.fix(b[0]);
    s.fix(b[2]);
    s.add(
        WireKind::Equal { arcs: true },
        &[a[0], a[1], a[2], b[0], b[1], b[2]],
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let rad = |s: &Sc, x: [usize; 3]| {
        s.measure(WireKind::Radius { value: 0.0 }, &x)
            .unwrap_or(f64::NAN)
    };
    let (ra, rb) = (rad(&s, a), rad(&s, b));
    want!(
        (ra - rb).abs() < 1e-7 && (ra - 5.0).abs() < 1e-9,
        "{ra} {rb}"
    );
    Ok("both radius 5 (saving is the application's)".into())
}

fn equal_arcs_from_semicircle() -> Out {
    let mut s = Sc::default();
    let a = s.arc(v(0.0, 0.0, 0.0), v(3.0, 3.0, 0.0), v(6.0, 0.0, 0.0));
    let b = s.arc(v(0.0, 20.0, 0.0), v(3.0, 23.0, 0.0), v(6.0, 20.0, 0.0));
    for x in [a, b] {
        s.fix(x[0]);
        s.fix(x[2]);
    }
    s.add(WireKind::Radius { value: 5.0 }, &a);
    s.add(
        WireKind::Equal { arcs: true },
        &[a[0], a[1], a[2], b[0], b[1], b[2]],
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let rad = |x: [usize; 3]| {
        s.measure(WireKind::Radius { value: 0.0 }, &x)
            .unwrap_or(f64::NAN)
    };
    want!(
        (rad(a) - 5.0).abs() < 1e-7 && (rad(b) - 5.0).abs() < 1e-7,
        "{} {}",
        rad(a),
        rad(b)
    );
    Ok("both radius 5 from a semicircle".into())
}

fn jacobian_holds_points() -> Out {
    let plane = xy();
    let kinds = [
        WireKind::Equal { arcs: true },
        WireKind::Tangent {
            line_at_end: false,
            arc_at_end: false,
        },
        WireKind::Collinear,
        WireKind::Angle {
            a_reversed: false,
            b_reversed: false,
            value: 1.0,
        },
        WireKind::PointOnLine,
        WireKind::PlaneDistance {
            plane,
            reversed: false,
            value: 1.0,
        },
    ];
    for k in kinds {
        want!(k.operands().is_some_and(|n| 3 * n <= 18), "{k:?}");
    }
    Ok("every kind reads at most 6 points".into())
}

fn held_to_model_edge() -> Out {
    let mut s = Sc::default();
    let edge = (v(0.0, 0.0, 10.0), v(50.0, 0.0, 10.0));
    let rim = |t: f64| v(20.0 * t.cos(), 20.0 * t.sin(), 30.0);
    let a = s.line(v(1.0, 2.0, 12.0), v(30.0, 5.0, 15.0));
    let q = s.pt(v(3.0, 25.0, 31.0));
    s.add_ops(
        WireKind::Coincident,
        Some(vec![Operand::Moving(a.0), Operand::Fixed(edge.0)]),
    );
    s.add_ops(
        WireKind::PointOnLine,
        Some(vec![
            Operand::Moving(a.1),
            Operand::Fixed(edge.0),
            Operand::Fixed(edge.1),
        ]),
    );
    // The rim's exact circle, as three of its points.
    s.add_ops(
        WireKind::PointOnCurve,
        Some(vec![
            Operand::Moving(q),
            Operand::Fixed(rim(0.0)),
            Operand::Fixed(rim(PI / 2.0)),
            Operand::Fixed(rim(PI)),
        ]),
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(a.0), edge.0), "{:?}", s.at(a.0));
    let end = s.at(a.1);
    want!(end.y.abs() < 1e-7 && (end.z - 10.0).abs() < 1e-7, "{end:?}");
    let qa = s.at(q);
    want!(
        (qa.z - 30.0).abs() < 1e-7 && ((qa.x * qa.x + qa.y * qa.y).sqrt() - 20.0).abs() < 1e-7,
        "{qa:?}"
    );
    want!(r.dof == 2, "dof {}", r.dof);
    s.add_ops(
        WireKind::Distance { value: 10.0 },
        Some(vec![Operand::Fixed(edge.1), Operand::Moving(a.1)]),
    );
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    let end = s.at(a.1);
    want!(
        close(end, v(40.0, 0.0, 10.0)) || close(end, v(60.0, 0.0, 10.0)),
        "{end:?}"
    );
    Ok("on the edge's end, line and rim, dof 2; then 10 from its end".into())
}

fn held_to_own_2d() -> Out {
    // The frame 10 above XY: the 2-D point (5,5), line y=20 and circle of 8 about (40,0).
    let lift = |x: f64, y: f64| v(x, y, 10.0);
    let build = |placed: bool| {
        let mut s = Sc::default();
        let a = s.line(v(4.0, 6.0, 30.0), v(3.0, 22.0, 31.0));
        let q = s.pt(v(45.0, 3.0, 14.0));
        let ops = |o: Vec<Operand>| placed.then_some(o);
        s.add_ops(
            WireKind::Coincident,
            ops(vec![Operand::Moving(a.0), Operand::Fixed(lift(5.0, 5.0))]),
        );
        s.add_ops(
            WireKind::PointOnLine,
            ops(vec![
                Operand::Moving(a.1),
                Operand::Fixed(lift(0.0, 20.0)),
                Operand::Fixed(lift(10.0, 20.0)),
            ]),
        );
        s.add_ops(
            WireKind::PointOnCurve,
            ops(vec![
                Operand::Moving(q),
                Operand::Fixed(lift(48.0, 0.0)),
                Operand::Fixed(lift(40.0, 8.0)),
                Operand::Fixed(lift(32.0, 0.0)),
            ]),
        );
        (s, a, q)
    };
    let (mut s, a, q) = build(true);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(close(s.at(a.0), v(5.0, 5.0, 10.0)), "{:?}", s.at(a.0));
    let end = s.at(a.1);
    want!(
        (end.y - 20.0).abs() < 1e-7 && (end.z - 10.0).abs() < 1e-7,
        "{end:?}"
    );
    let qa = s.at(q);
    let rq = ((qa.x - 40.0) * (qa.x - 40.0) + qa.y * qa.y).sqrt();
    want!(
        (qa.z - 10.0).abs() < 1e-7 && (rq - 8.0).abs() < 1e-7,
        "{qa:?}"
    );
    let (mut s, _, _) = build(false);
    let r = s.solve()?;
    want!(!r.ok && r.failing.len() == 3, "{r:?}");
    Ok("on the frame's point, line and circle; without a frame all 3 fail".into())
}

fn held_on_model_plane() -> Out {
    let mut s = Sc::default();
    let q = s.pt(v(10.0, 0.0, 10.0));
    let k = s.add_ops(WireKind::OnPlane { plane: xy() }, None);
    let r = s.solve()?;
    want!(!r.ok && r.failing == vec![k], "{r:?}");
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let n = Vec3::new(h, 0.0, h);
    s.sys.constraints[k] = WireConstraint {
        kind: WireKind::OnPlane {
            plane: WirePlane {
                origin: v(0.0, 0.0, 5.0),
                normal: n,
            },
        },
        operands: Some(vec![Operand::Moving(q)]),
    };
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(
        sub(s.at(q), v(0.0, 0.0, 5.0)).dot(n).abs() < 1e-9,
        "{:?}",
        s.at(q)
    );
    Ok("unresolved fails, resolved holds it on the plane".into())
}

fn rejected_anchor() -> Out {
    let mut s = Sc::default();
    let a = s.pt(v(0.0, 0.0, 0.0));
    let b = s.pt(v(5.0, 0.0, 0.0));
    let c = s.pt(v(0.0, 0.0, 0.0));
    let d = s.pt(v(5.0, 0.0, 0.0));
    let free = s.pt(v(0.0, 0.0, 9.0));
    // The sketch's 2-D reference point, moved to x = 10 in its XY frame.
    s.add_ops(
        WireKind::Coincident,
        Some(vec![Operand::Moving(a), Operand::Fixed(v(10.0, 0.0, 0.0))]),
    );
    s.fix_at(a, v(0.0, 0.0, 0.0));
    let ax = |value| WireKind::AxisDistance {
        axis: Axis::X,
        reversed: false,
        value,
    };
    let dependent = s.add(ax(5.0), &[a, b]);
    s.fix_at(c, v(0.0, 0.0, 0.0));
    s.add(ax(8.0), &[c, d]);
    s.add(WireKind::OnPlane { plane: xy() }, &[free]);
    let r = s.solve()?;
    want!(!r.ok && r.failing.contains(&dependent), "{r:?}");
    want!(s.at(a) == v(0.0, 0.0, 0.0), "{:?}", s.at(a));
    want!(s.at(b) == v(5.0, 0.0, 0.0), "{:?}", s.at(b));
    want!((s.at(d).x - 8.0).abs() < 1e-7, "{:?}", s.at(d));
    want!(s.at(free).z.abs() < 1e-7, "{:?}", s.at(free));
    Ok("the dependent group stays, the others commit".into())
}

fn model_plane_never_mixes() -> Out {
    let mut s = Sc::default();
    let q = s.pt(v(3.0, 4.0, 20.0));
    // A world point on a component's model plane: the record gives it no operands.
    s.add_ops(
        WireKind::OnPlane {
            plane: WirePlane {
                origin: v(0.0, 0.0, 10.0),
                normal: Vec3::new(0.0, 0.0, 1.0),
            },
        },
        None,
    );
    let r = s.solve()?;
    want!(!r.ok && r.failing == vec![0], "{r:?}");
    want!(s.at(q) == v(3.0, 4.0, 20.0), "moved");
    s.sys.constraints.clear();
    s.add(WireKind::OnPlane { plane: xy() }, &[q]);
    let r = s.solve()?;
    want!(r.ok, "{r:?}");
    want!(s.at(q).z.abs() < 1e-7, "{:?}", s.at(q));
    Ok("fails without moving; on XY it solves".into())
}

/// The replayed tests: key (after `wire_solve_tests.rs::`), whether what they state is a
/// closed form (`true`) or the pin's own behaviour, and the scene.
type Case = (&'static str, bool, fn() -> Out);

const CASES: &[Case] = &[
    (
        "a_sketch_without_3d_constraints_moves_nothing_and_counts_three_freedoms_per_point",
        true,
        sketch_without_constraints,
    ),
    (
        "along_axis_turns_a_line_onto_the_axis_and_keeps_its_length_along_it",
        true,
        along_axis,
    ),
    (
        "a_fixed_corner_holds_and_joined_lines_stay_joined",
        true,
        fixed_corner,
    ),
    ("a_point_on_a_line_slides_onto_it", true, point_slides),
    (
        "conflicting_constraints_fail_name_the_conflict_and_move_nothing",
        false,
        conflicting,
    ),
    (
        "a_held_point_stays_where_it_was_put_and_the_rest_follows",
        true,
        held_point,
    ),
    (
        "an_arc_squeezed_into_a_line_fails_instead_of_breaking_the_curve",
        false,
        arc_squeezed,
    ),
    (
        "a_solved_control_spline_stays_the_spline_over_its_control_points",
        true,
        control_spline,
    ),
    (
        "curves_drawn_one_at_a_time_join_the_ends_they_meet_once",
        true,
        drawn_one_at_a_time,
    ),
    (
        "freedoms_are_counted_exactly_far_from_the_origin",
        true,
        far_from_origin,
    ),
    (
        "joined_points_fixed_in_two_places_conflict",
        false,
        joined_fixed_twice,
    ),
    (
        "a_group_too_large_to_solve_fails_saying_so_and_moves_nothing",
        false,
        too_large,
    ),
    (
        "a_failing_group_leaves_the_others_to_solve",
        false,
        failing_group_leaves_others,
    ),
    (
        "a_curve_that_cannot_be_rebuilt_holds_back_only_its_own_group",
        false,
        rebuild_holds_back_own_group,
    ),
    (
        "a_length_dimension_stretches_a_line_along_itself",
        true,
        length_dimension,
    ),
    ("an_axis_distance_keeps_its_side", true, axis_distance_side),
    (
        "an_angle_dimension_turns_the_free_line",
        true,
        angle_turns_free_line,
    ),
    (
        "a_radius_dimension_resizes_an_arc_through_fixed_ends",
        true,
        radius_dimension,
    ),
    (
        "a_driven_dimension_measures_without_constraining_and_a_second_one_is_refused",
        true,
        driven_measures,
    ),
    (
        "an_angle_at_a_joint_is_the_corner_and_turns_parallel_lines_apart",
        true,
        angle_at_joint,
    ),
    (
        "angles_of_0_and_180_degrees_hold_lines_parallel_either_way",
        true,
        angles_0_and_180,
    ),
    (
        "a_driven_dimension_takes_any_number_it_measures_and_opens_again",
        true,
        driven_any_number,
    ),
    (
        "an_angle_stalled_beside_a_solved_distance_is_still_turned",
        true,
        angle_stalled_beside_distance,
    ),
    (
        "an_angle_beside_a_length_solves_at_building_scale",
        true,
        angle_building_scale,
    ),
    (
        "parallel_perpendicular_and_equal_hold_between_free_lines",
        true,
        parallel_perpendicular_equal,
    ),
    (
        "collinear_puts_the_second_line_on_the_first",
        true,
        collinear,
    ),
    (
        "a_line_turns_tangent_to_the_arc_it_leaves",
        true,
        line_turns_tangent,
    ),
    (
        "plane_relations_and_dimensions_use_the_origin_planes",
        true,
        plane_relations,
    ),
    (
        "angles_to_a_plane_drive_from_lying_in_it_to_standing_square",
        true,
        angles_to_a_plane,
    ),
    (
        "perpendicular_turns_lines_that_start_parallel",
        true,
        perpendicular_from_parallel,
    ),
    (
        "a_tangent_line_leaves_the_arc_the_way_it_runs_and_never_folds_back",
        true,
        tangent_never_folds_back,
    ),
    (
        "equal_arcs_hold_one_radius_survive_a_save_and_go_with_an_arc",
        true,
        equal_arcs_one_radius,
    ),
    (
        "no_constraint_reads_more_points_than_its_jacobian_holds",
        false,
        jacobian_holds_points,
    ),
    (
        "perpendicular_turns_lines_a_hair_off_parallel_beside_a_length",
        true,
        perpendicular_hair_off,
    ),
    (
        "equal_arcs_from_a_semicircle_follow_a_radius",
        true,
        equal_arcs_from_semicircle,
    ),
    (
        "a_tangent_at_the_arc_s_start_from_the_line_s_end_runs_back_before_it",
        true,
        tangent_at_arc_start,
    ),
    (
        "a_drawn_point_is_held_to_an_included_model_edge_its_end_line_and_circle",
        true,
        held_to_model_edge,
    ),
    (
        "a_drawn_point_is_held_to_the_sketchs_own_2d_point_line_and_circle",
        true,
        held_to_own_2d,
    ),
    (
        "a_drawn_point_is_held_on_a_model_plane_once_it_is_resolved",
        true,
        held_on_model_plane,
    ),
    (
        "a_rejected_anchor_keeps_its_dependent_group_but_valid_groups_still_commit",
        false,
        rejected_anchor,
    ),
    (
        "model_plane_constraints_never_mix_component_planes_with_world_fixed_points",
        false,
        model_plane_never_mixes,
    ),
];

/// The replayed tests' rows: key, outcome, detail.
pub fn rows() -> Vec<(String, &'static str, String)> {
    CASES
        .iter()
        .map(|(name, truth, run)| {
            let key = format!("wire_solve_tests.rs::{name}");
            match run() {
                Ok(d) if *truth => (key, "match-truth", d),
                Ok(d) => (key, "match-pin", d),
                Err(e) => (key, "differs", e),
            }
        })
        .collect()
}
