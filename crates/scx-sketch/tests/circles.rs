// Written for solidcorex. Apache-2.0.
//! SK10 truths (research 79 §41): circles and arcs with a radius, and the tangent, radius and
//! equal constraints, against closed forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::units::Resolution;
use scx_sketch::rank::analyze;
use scx_sketch::{
    CircleVar, Constraint, Contact, PointVar, Side, SolveError, Solved, System, SystemError, solve,
};

fn run(system: &System, start: &[f64]) -> Result<Solved, SolveError> {
    solve(
        system,
        start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn dof(system: &System, x: &[f64]) -> usize {
    analyze(
        system,
        x,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .dof()
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (x[p.x.index()], x[p.y.index()])
}

fn near(got: (f64, f64), want: (f64, f64), tol: f64) {
    assert!(
        (got.0 - want.0).abs() <= tol && (got.1 - want.1).abs() <= tol,
        "{got:?} vs {want:?}"
    );
}

/// Start values: each variable in creation order.
fn start(n: usize, set: &[(usize, f64)]) -> Vec<f64> {
    let mut x = vec![0.0; n];
    for &(i, v) in set {
        x[i] = v;
    }
    x
}

fn put(x: &mut [f64], p: PointVar, v: (f64, f64)) {
    x[p.x.index()] = v.0;
    x[p.y.index()] = v.1;
}

/// Two fixed lines through the origin, the x axis and the y axis.
fn axes(s: &mut System) -> [PointVar; 4] {
    [
        s.fixed_point(),
        s.fixed_point(),
        s.fixed_point(),
        s.fixed_point(),
    ]
}

fn axes_start(x: &mut [f64], ax: [PointVar; 4]) {
    put(x, ax[0], (-10.0, 0.0));
    put(x, ax[1], (10.0, 0.0));
    put(x, ax[2], (0.0, -10.0));
    put(x, ax[3], (0.0, 10.0));
}

/// A circle of radius 3 tangent to both axes in the first quadrant: its centre is the
/// intersection of the two parallels at 3, placed by construction with no LM iteration.
#[test]
fn a_fillet_circle_between_two_lines_is_constructed() {
    let mut s = System::new();
    let ax = axes(&mut s);
    let c = s.circle();
    s.add(Constraint::Radius {
        circle: c,
        radius: 3.0,
    })
    .unwrap();
    // Above the x axis (left of -x -> +x); right of the y axis (-y -> +y).
    for (a, b, side) in [(ax[0], ax[1], Side::Left), (ax[2], ax[3], Side::Right)] {
        s.add(Constraint::TangentLine {
            circle: c,
            a,
            b,
            side,
        })
        .unwrap();
    }
    let mut x = start(s.len_vars(), &[]);
    axes_start(&mut x, ax);
    put(&mut x, c.centre, (2.0, 4.0));
    x[c.radius.index()] = 1.0;
    let out = run(&s, &x).unwrap();
    assert!(out.components.is_empty(), "{:?}", out.components);
    assert_eq!(out.construction.placed, 1);
    assert_eq!(at(&out.values, c.centre), (3.0, 3.0));
    assert_eq!(out.values[c.radius.index()], 3.0);
    assert_eq!(dof(&s, &out.values), 0);
}

/// The same fillet as an arc whose ends lie on the lines, tangent at those ends: centre
/// (3, 3), touch points (3, 0) and (0, 3), and the joint is rigid (dof 0). The touch-free
/// form over the same ends meets the same point but leaves each touch point a double root,
/// so its first-order rank counts two freedoms (the reason the touch-point form exists).
#[test]
fn a_fillet_arc_tangent_at_its_ends_is_rigid() {
    for at_touch in [true, false] {
        let mut s = System::new();
        let ax = axes(&mut s);
        let c = s.circle();
        let t = [s.point(), s.point()];
        s.add(Constraint::Radius {
            circle: c,
            radius: 3.0,
        })
        .unwrap();
        for (i, (a, b, side)) in [(ax[0], ax[1], Side::Left), (ax[2], ax[3], Side::Right)]
            .into_iter()
            .enumerate()
        {
            s.add(Constraint::PointOnLine { p: t[i], a, b }).unwrap();
            s.add(Constraint::OnCircle { p: t[i], circle: c }).unwrap();
            let tangent = if at_touch {
                Constraint::TangentLineAt {
                    circle: c,
                    a,
                    b,
                    p: t[i],
                }
            } else {
                Constraint::TangentLine {
                    circle: c,
                    a,
                    b,
                    side,
                }
            };
            s.add(tangent).unwrap();
        }
        let mut x = start(s.len_vars(), &[]);
        axes_start(&mut x, ax);
        put(&mut x, c.centre, (2.6, 3.3));
        put(&mut x, t[0], (2.8, 0.2));
        put(&mut x, t[1], (-0.1, 3.4));
        let out = run(&s, &x).unwrap();
        let tol = if at_touch { 1e-9 } else { 1e-4 };
        near(at(&out.values, c.centre), (3.0, 3.0), tol);
        near(at(&out.values, t[0]), (3.0, 0.0), tol);
        near(at(&out.values, t[1]), (0.0, 3.0), tol);
        assert_eq!(dof(&s, &out.values), if at_touch { 0 } else { 2 });
    }
}

/// A circle of radius 2 above the x axis and outside the circle of radius 2 at (0, 5): its
/// centre is at height 2 and 4 from (0, 5), so at (±√7, 2); the start's side picks +√7.
#[test]
fn a_circle_tangent_to_a_line_and_a_circle_meets_the_closed_form() {
    let mut s = System::new();
    let ax = axes(&mut s);
    let fixed = CircleVar {
        centre: s.fixed_point(),
        radius: s.fixed_var(),
    };
    let c = s.circle();
    s.add(Constraint::Radius {
        circle: c,
        radius: 2.0,
    })
    .unwrap();
    s.add(Constraint::TangentLine {
        circle: c,
        a: ax[0],
        b: ax[1],
        side: Side::Left,
    })
    .unwrap();
    s.add(Constraint::TangentCircles {
        a: fixed,
        b: c,
        contact: Contact::Outside,
    })
    .unwrap();
    for (from, want) in [((2.0, 2.5), 7f64.sqrt()), ((-3.0, 1.0), -(7f64.sqrt()))] {
        let mut x = start(s.len_vars(), &[]);
        axes_start(&mut x, ax);
        put(&mut x, fixed.centre, (0.0, 5.0));
        x[fixed.radius.index()] = 2.0;
        put(&mut x, c.centre, from);
        let out = run(&s, &x).unwrap();
        assert!(out.components.is_empty());
        near(at(&out.values, c.centre), (want, 2.0), 1e-14);
        assert_eq!(dof(&s, &out.values), 0);
    }
}

/// Circles on the x axis touching the fixed circle of radius 5 at the origin: outside with
/// radius 2 the centre is at 7, inside with radius 2 at 3, and the fixed one inside a circle
/// of radius 8 at 3 too.
#[test]
fn circle_contacts_meet_their_closed_forms() {
    for (contact, r, want) in [
        (Contact::Outside, 2.0, 7.0),
        (Contact::BInsideA, 2.0, 3.0),
        (Contact::AInsideB, 8.0, 3.0),
    ] {
        let mut s = System::new();
        let fixed = CircleVar {
            centre: s.fixed_point(),
            radius: s.fixed_var(),
        };
        let c = s.circle();
        s.add(Constraint::Radius {
            circle: c,
            radius: r,
        })
        .unwrap();
        s.add(Constraint::Horizontal {
            a: fixed.centre,
            b: c.centre,
        })
        .unwrap();
        s.add(Constraint::TangentCircles {
            a: fixed,
            b: c,
            contact,
        })
        .unwrap();
        let mut x = start(s.len_vars(), &[]);
        x[fixed.radius.index()] = 5.0;
        put(&mut x, c.centre, (want + 0.4, 0.7));
        let out = run(&s, &x).unwrap();
        assert_eq!(at(&out.values, c.centre), (want, 0.0), "{contact:?}");
        assert_eq!(dof(&s, &out.values), 0);
    }
}

/// Two circles tangent at a named touch point: with both centres fixed on the x axis and the
/// touch point on both circles, the touch point is where the centre line meets them.
#[test]
fn circles_tangent_at_a_touch_point_put_it_on_the_centre_line() {
    let mut s = System::new();
    let a = CircleVar {
        centre: s.fixed_point(),
        radius: s.fixed_var(),
    };
    let b = s.circle();
    let p = s.point();
    s.add(Constraint::Radius {
        circle: b,
        radius: 1.5,
    })
    .unwrap();
    s.add(Constraint::OnCircle { p, circle: a }).unwrap();
    s.add(Constraint::OnCircle { p, circle: b }).unwrap();
    s.add(Constraint::TangentCirclesAt { a, b, p }).unwrap();
    s.add(Constraint::Horizontal {
        a: a.centre,
        b: b.centre,
    })
    .unwrap();
    let mut x = start(s.len_vars(), &[]);
    put(&mut x, a.centre, (1.0, 2.0));
    x[a.radius.index()] = 2.5;
    put(&mut x, b.centre, (5.2, 2.3));
    put(&mut x, p, (3.4, 2.4));
    let out = run(&s, &x).unwrap();
    near(at(&out.values, b.centre), (5.0, 2.0), 1e-9);
    near(at(&out.values, p), (3.5, 2.0), 1e-9);
    assert_eq!(dof(&s, &out.values), 0);
}

/// An equal radius is a class: the second circle's radius is the first's, exactly, and both
/// radius rows leave the solve.
#[test]
fn equal_radii_are_eliminated_exactly() {
    let mut s = System::new();
    let a = s.circle();
    let b = s.circle();
    s.add(Constraint::Radius {
        circle: a,
        radius: 4.25,
    })
    .unwrap();
    s.add(Constraint::EqualRadius { a, b }).unwrap();
    let x = start(
        s.len_vars(),
        &[(a.radius.index(), 1.0), (b.radius.index(), 7.0)],
    );
    let out = run(&s, &x).unwrap();
    assert_eq!(out.values[a.radius.index()], 4.25);
    assert_eq!(out.values[b.radius.index()], 4.25);
    assert_eq!(out.construction.eliminated, 2);
    // Each circle keeps its centre's two freedoms.
    assert_eq!(dof(&s, &out.values), 4);
}

/// An arc (a circle and two ends on it) with a fixed centre and radius: its ends slide, so
/// two freedoms; held at a radius of 5 from (1, 1), the ends stay on that circle.
#[test]
fn an_arcs_ends_stay_on_its_circle() {
    let mut s = System::new();
    let c = CircleVar {
        centre: s.fixed_point(),
        radius: s.var(),
    };
    let e = [s.point(), s.point()];
    s.add(Constraint::Radius {
        circle: c,
        radius: 5.0,
    })
    .unwrap();
    for p in e {
        s.add(Constraint::OnCircle { p, circle: c }).unwrap();
    }
    let mut x = start(s.len_vars(), &[]);
    put(&mut x, c.centre, (1.0, 1.0));
    x[c.radius.index()] = 4.0;
    put(&mut x, e[0], (5.0, 1.0));
    put(&mut x, e[1], (1.0, 4.0));
    let out = run(&s, &x).unwrap();
    for p in e {
        let (px, py) = at(&out.values, p);
        assert!((hypot(px - 1.0, py - 1.0) - 5.0).abs() < 1e-12);
    }
    assert_eq!(dof(&s, &out.values), 2);
}

/// Equal lengths: a segment from the fixed (10, 0) along its level, as long as the fixed
/// 3-4-5 segment, ends at (15, 0) from a start on that side.
#[test]
fn equal_lengths_meet_the_closed_form() {
    let mut s = System::new();
    let f = [s.fixed_point(), s.fixed_point(), s.fixed_point()];
    let p = s.point();
    s.add(Constraint::EqualLength {
        a0: f[0],
        b0: f[1],
        a1: f[2],
        b1: p,
    })
    .unwrap();
    s.add(Constraint::Horizontal { a: f[2], b: p }).unwrap();
    let mut x = start(s.len_vars(), &[]);
    put(&mut x, f[1], (3.0, 4.0));
    put(&mut x, f[2], (10.0, 0.0));
    put(&mut x, p, (14.0, 1.0));
    let out = run(&s, &x).unwrap();
    near(at(&out.values, p), (15.0, 0.0), 1e-12);
    assert_eq!(dof(&s, &out.values), 0);
}

/// Conflicting radii on one class are unmet, named.
#[test]
fn conflicting_radii_are_refused() {
    let mut s = System::new();
    let a = s.circle();
    let b = s.circle();
    s.add(Constraint::Radius {
        circle: a,
        radius: 2.0,
    })
    .unwrap();
    s.add(Constraint::Radius {
        circle: b,
        radius: 3.0,
    })
    .unwrap();
    s.add(Constraint::EqualRadius { a, b }).unwrap();
    let x = start(s.len_vars(), &[]);
    match run(&s, &x) {
        Err(SolveError::Inconsistent { unmet, .. }) => assert!(!unmet.is_empty()),
        other => panic!("{other:?}"),
    }
}

#[test]
fn bad_radii_and_unknown_radius_vars_are_refused() {
    let mut s = System::new();
    let c = s.circle();
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            s.add(Constraint::Radius {
                circle: c,
                radius: r
            }),
            Err(SystemError::BadRadius { .. })
        ));
    }
    let mut other = System::new();
    let far = {
        let _ = other.circle();
        other.circle()
    };
    assert!(matches!(
        s.add(Constraint::EqualRadius { a: c, b: far }),
        Err(SystemError::UnknownVar { .. })
    ));
}

/// A circle tangent to a line through its own fixed centre: the only solution has a radius
/// of 0, a point, not a circle. The solve refuses it by name rather than return it (the pin
/// fails such a tangent too, research 79 `SK10b`).
#[test]
fn a_tangent_circle_centred_on_its_line_collapses() {
    let mut s = System::new();
    let [a, b] = [s.fixed_point(), s.fixed_point()];
    let c = CircleVar {
        centre: s.fixed_point(),
        radius: s.var(),
    };
    s.add(Constraint::TangentLine {
        circle: c,
        a,
        b,
        side: Side::Left,
    })
    .unwrap();
    let mut x = start(s.len_vars(), &[]);
    put(&mut x, b, (10.0, 0.0));
    put(&mut x, c.centre, (5.0, 0.0));
    x[c.radius.index()] = 2.0;
    match run(&s, &x) {
        Err(SolveError::Collapsed {
            radius,
            value,
            constraints,
            ..
        }) => {
            assert_eq!(radius, c.radius);
            assert!(value.abs() <= Resolution::DEFAULT.zone().mm());
            assert_eq!(constraints.len(), 1);
            assert_eq!(constraints[0].index(), 0);
        }
        other => panic!("{other:?}"),
    }
}

/// An arc whose centre the elimination moves by `(3, 4)` keeps its ends' places on it: they
/// are carried by the centre's move, so with the radius held they are already a solution
/// and the arc translates rather than turning (the pin's carry of seeded centres).
#[test]
fn an_arc_is_carried_with_its_moved_centre() {
    let mut s = System::new();
    let o = s.fixed_point();
    let c = s.circle();
    let e = [s.point(), s.point()];
    s.add(Constraint::HorizontalDistance {
        a: o,
        b: c.centre,
        distance: 3.0,
    })
    .unwrap();
    s.add(Constraint::VerticalDistance {
        a: o,
        b: c.centre,
        distance: 4.0,
    })
    .unwrap();
    s.add(Constraint::Radius {
        circle: c,
        radius: 6.0,
    })
    .unwrap();
    for p in e {
        s.add(Constraint::OnCircle { p, circle: c }).unwrap();
    }
    let mut x = start(s.len_vars(), &[]);
    x[c.radius.index()] = 6.0;
    put(&mut x, e[0], (0.0, 6.0));
    put(&mut x, e[1], (0.0, -6.0));
    let out = run(&s, &x).unwrap();
    near(at(&out.values, e[0]), (3.0, 10.0), 1e-12);
    near(at(&out.values, e[1]), (3.0, -2.0), 1e-12);
}
