// Written for solidcorex. Apache-2.0.
//! The net's meetings against their closed forms (the pin's `reach::net` tests, on scx's
//! natural continuation).

use std::sync::Arc;

use super::*;
use scx_nurbs::KnotVector;

const H: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// A rational net: rows along u (degree `p`) of points and weights, columns along v.
fn nurbs(p: usize, q: usize, rows: Vec<Vec<([f64; 3], f64)>>) -> Surface {
    let (nr, nc) = (rows.len(), rows[0].len());
    let ends = |deg: usize| {
        let mut k = vec![0.0; deg + 1];
        k.extend(vec![1.0; deg + 1]);
        k
    };
    let u = KnotVector::new(p, ends(p)).unwrap();
    let v = KnotVector::new(q, ends(q)).unwrap();
    let flat: Vec<_> = rows.into_iter().flatten().collect();
    let points = scx_nurbs_surface::Net::new(nr, nc, flat.iter().map(|x| x.0).collect()).unwrap();
    let weights = scx_nurbs_surface::Net::new(nr, nc, flat.iter().map(|x| x.1).collect()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(u, v, points, Some(weights)).unwrap(),
    ))
}

/// The pin's `quarter_cylinder`: the quarter of the cylinder of radius `r` about z from
/// `(r, 0)` to `(0, r)`, 3 high, as a bare rational net (u along the arc, degree 2; v along
/// the axis, degree 1).
pub(in crate::replace::reach) fn quarter_cylinder(r: f64) -> Surface {
    let row = |x: f64, y: f64, w: f64| vec![([x, y, 0.0], w), ([x, y, 3.0], w)];
    nurbs(2, 1, vec![row(r, 0.0, 1.0), row(r, r, H), row(0.0, r, 1.0)])
}

/// The line `x0 + tau u` at one point of an edge (a piece of no width).
fn line(x0: Vec3, u: Vec3) -> LinePiece {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    LinePiece {
        x0_mid: point(x0),
        u_mid: point(u),
        x0_over: point(x0),
        dx0_over: point(zero),
        u_over: point(u),
        du_over: point(zero),
        mid_x0: x0,
        mid_u: u,
        mid_dx0: zero,
        mid_du: zero,
        dt: Ivl::from(0.0),
    }
}

fn holds(x: Ivl, want: f64) -> bool {
    x.lo <= want && want <= x.hi && x.hi - x.lo < 1e-9
}

/// The pin's `a_line_meets_a_net_and_its_extension_where_the_closed_forms_say`, past the
/// side on the natural continuation: the rational arc continued stays on its circle, so
/// past `(0, 2)` the line `x = -1` meets the cylinder at `y = sqrt 3` (the pin's Ruled
/// extension, the tangent plane `y = 2`, at 2).
#[test]
fn a_line_meets_a_net_and_its_continuation_where_the_closed_forms_say() {
    let s = quarter_cylinder(2.0);
    let n = Net::of(&s).unwrap();
    let mut guess = Guess::from([0.5, 0.5]);
    let met = line_meets_piece(
        &n,
        &line(Vec3::new(0.0, 0.0, 1.5), Vec3::new(H, H, 0.0)),
        &mut guess,
    )
    .unwrap();
    assert!(holds(met.0, 2.0), "{met:?}");
    // Newton from the side's point `(0, 2)` (a foot from there may run to the circle's far
    // side, where the line meets it at `-sqrt 3`)
    let mut guess = Guess::from([1.0, 0.5]);
    guess.line = Some([1.0, 0.5, 2.0]);
    let met = line_meets_piece(
        &n,
        &line(Vec3::new(-1.0, 0.0, 1.5), Vec3::new(0.0, 1.0, 0.0)),
        &mut guess,
    )
    .unwrap();
    assert!(holds(met.0, 3.0_f64.sqrt()), "{met:?}");
    assert!(holds(met.1.unwrap(), 3.0_f64.sqrt()), "{met:?}");
}

/// The pin's `a_small_part_far_from_the_origin_is_met`: a quarter cylinder of radius 0.002
/// about a line 1000 from the origin, met by a line from its axis at the radius.
#[test]
fn a_small_part_far_from_the_origin_is_met() {
    let (c, r, h) = (1000.0, 0.002, 0.003);
    let row = |x: f64, y: f64, w: f64| vec![([c + x, c + y, c], w), ([c + x, c + y, c + h], w)];
    let s = nurbs(2, 1, vec![row(r, 0.0, 1.0), row(r, r, H), row(0.0, r, 1.0)]);
    let n = Net::of(&s).unwrap();
    let mut guess = Guess::from([0.5, 0.5]);
    let met = line_meets_piece(
        &n,
        &line(Vec3::new(c, c, c + h / 2.0), Vec3::new(H, H, 0.0)),
        &mut guess,
    )
    .unwrap();
    assert!(holds(met.0, r), "{met:?}");
}

/// The pin's `line_meets_piece_eliminates_first_order_wrapping_on_curved_net`: the line
/// from the circle of radius 2 inward along the radius, over a piece of 0.1 radians about
/// a quarter turn's middle, meets the cylinder at `tau = 0` in every section; the
/// predictor's box is of the order of the piece's square.
#[test]
fn the_predictor_proves_a_moving_line_with_a_small_box() {
    let s = quarter_cylinder(2.0);
    let n = Net::of(&s).unwrap();
    let (r, z, tm, half) = (2.0_f64, 1.0_f64, core::f64::consts::FRAC_PI_4, 0.05_f64);
    let dt = Ivl::new(-half, half);
    let (t0, t1) = (tm - half, tm + half);
    let cos_over = Ivl::new(scx_num::fmath::cos(t1), scx_num::fmath::cos(t0));
    let sin_over = Ivl::new(scx_num::fmath::sin(t0), scx_num::fmath::sin(t1));
    let (cm, sm) = (scx_num::fmath::cos(tm), scx_num::fmath::sin(tm));
    let x0_mid = Vec3::new(r * cm, r * sm, z);
    let u_mid = Vec3::new(-cm, -sm, 0.0);
    let dx0_over = Vec3::new(
        Ivl::from(-r) * sin_over,
        Ivl::from(r) * cos_over,
        Ivl::from(0.0),
    );
    let du_over = Vec3::new(sin_over, Ivl::from(-1.0) * cos_over, Ivl::from(0.0));
    let piece = LinePiece {
        x0_mid: point(x0_mid),
        u_mid: point(u_mid),
        x0_over: point(x0_mid) + dx0_over * dt,
        dx0_over,
        u_over: point(u_mid) + du_over * dt,
        du_over,
        mid_x0: x0_mid,
        mid_u: u_mid,
        mid_dx0: Vec3::new(-r * sm, r * cm, 0.0),
        mid_du: Vec3::new(sm, -cm, 0.0),
        dt,
    };
    let mut guess = Guess::from([0.5, 0.3]);
    let (tau, mid) = line_meets_piece(&n, &piece, &mut guess).unwrap();
    assert!(
        tau.lo <= 0.0 && 0.0 <= tau.hi && tau.mag() < 0.05,
        "{tau:?}"
    );
    let mid = mid.unwrap();
    assert!(
        mid.lo <= 0.0 && 0.0 <= mid.hi && mid.mag() < 1e-11,
        "{mid:?}"
    );
}

/// A sphere of radius 2.5 about `(0, 0, 1)` meets the cylinder of radius 2 at heights
/// `1 -+ 1.5`: in every normal section of the circle of radius 2 at height 0, the meeting
/// nearest the edge is 0.5 below it, on the net continued past its side `v = 0`.
#[test]
fn a_sphere_meets_the_net_below_its_edge_in_every_section() {
    let s = quarter_cylinder(2.0);
    let n = Net::of(&s).unwrap();
    let q = Axial::Sphere {
        centre: Vec3::new(0.0, 0.0, 1.0),
        radius: 2.5,
    };
    let (r, tm, half) = (2.0_f64, 0.6_f64, 0.05_f64);
    let h = Ivl::new(-half, half);
    let (t0, t1) = (tm - half, tm + half);
    let (cos_over, sin_over) = (
        Ivl::new(scx_num::fmath::cos(t1), scx_num::fmath::cos(t0)),
        Ivl::new(scx_num::fmath::sin(t0), scx_num::fmath::sin(t1)),
    );
    let zero = Ivl::from(0.0);
    let p_over = Vec3::new(Ivl::from(r) * cos_over, Ivl::from(r) * sin_over, zero);
    let t_over = Vec3::new(Ivl::from(-r) * sin_over, Ivl::from(r) * cos_over, zero);
    let over = Moving {
        p: p_over,
        p_rate: t_over,
        t: t_over,
        t_rate: Vec3::new(zero, zero, zero) - p_over,
    };
    let (c, s_) = (
        Ivl::from(scx_num::fmath::cos(tm)),
        Ivl::from(scx_num::fmath::sin(tm)),
    );
    let p_mid = Vec3::new(Ivl::from(r) * c, Ivl::from(r) * s_, zero);
    let t_mid = Vec3::new(Ivl::from(-r) * s_, Ivl::from(r) * c, zero);
    let mid = Moving {
        p: p_mid,
        p_rate: t_mid,
        t: t_mid,
        t_rate: Vec3::new(zero, zero, zero) - p_mid,
    };
    let mut guess = Guess::from([0.5, 0.0]);
    let (upper, lower) = section_quadric_meets(&n, &q, &over, &mid, h, &mut guess).unwrap();
    // over 0.1 radians the bound is within a tenth of the distance; halving tightens it
    assert!((0.5..0.55).contains(&upper), "{upper}");
    assert!(lower <= 0.5 && lower > 0.5 - 1e-9, "{lower}");
}

/// A closed direction's parts are moved by whole turns onto the range, and a part past an
/// end is taken round the seam (the pin's closed arm of `Net::parts`).
#[test]
fn a_box_round_a_seam_is_cut_into_parts_on_the_range() {
    let s = quarter_cylinder(1.0);
    let Surface::Nurbs(ns) = &s else {
        unreachable!()
    };
    let n = Net {
        n: ns,
        period: [Some((0.0, 1.0)), None],
    };
    let parts = n.parts(0, Ivl::new(0.9, 1.2)).unwrap();
    assert_eq!(parts.len(), 2, "{parts:?}");
    assert!(parts[0].lo == 0.9 && parts[0].hi == 1.0, "{parts:?}");
    assert!(
        parts[1].lo == 0.0 && parts[1].hi >= 0.2 - 1e-15,
        "{parts:?}"
    );
    // a box a whole turn on is the same box
    let moved = n.parts(0, Ivl::new(2.25, 2.5)).unwrap();
    assert_eq!(moved.len(), 1, "{moved:?}");
    assert!((moved[0].lo - 0.25).abs() < 1e-15, "{moved:?}");
    // wider than the period: nothing
    assert!(n.parts(0, Ivl::new(0.0, 1.5)).is_none());
    // an open direction is taken whole, past its ends too
    assert_eq!(n.parts(1, Ivl::new(-0.5, 1.5)).unwrap().len(), 1);
}

/// The plane `y = 1` and the quarter cylinder of radius 2 meet on the line `x = sqrt 3`.
fn y_is_one() -> Tangent {
    Tangent {
        point: Vec3::new(0.0, 1.0, 0.0),
        normal: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// The plane `z = h`.
fn at_height(h: f64) -> Tangent {
    Tangent {
        point: Vec3::new(0.0, 0.0, h),
        normal: Vec3::new(0.0, 0.0, 1.0),
    }
}

/// The distance from the vertex `(2, 0, 0)` of the quarter cylinder of radius 2 to the
/// point `(sqrt 3, 1, z)`.
fn from_the_vertex(z: f64) -> f64 {
    let dx = 2.0 - 3.0_f64.sqrt();
    (dx * dx + 1.0 + z * z).sqrt()
}

fn near(got: f64, want: f64) -> bool {
    got >= want && got - want < 1e-9
}

/// The pin's `a_plane_meets_two_nets_and_a_net_and_a_quadric_where_the_closed_forms_say`
/// (the corner arms, on the quarter cylinder): from its vertex `(2, 0, 0)`, the planes
/// `y = 1` and `z = -1/2` meet it on its continuation at `(sqrt 3, 1, -1/2)`, as do the
/// plane `y = 1` with the sphere of radius 2.5 about `(0, 0, 1)`, the two spheres about
/// `(0, 0, 1)` and `(0, 4, -1/2)`, and the plane `z = -1/2` with a net that is the plane
/// `y = 1`.
#[test]
fn three_surfaces_meet_a_net_at_a_corner_where_the_closed_forms_say() {
    let s = quarter_cylinder(2.0);
    let n = Net::of(&s).unwrap();
    let p = Vec3::new(2.0, 0.0, 0.0);
    let foot = [0.0, 0.0];
    let want = from_the_vertex(-0.5);
    let sine = scx_num::fmath::sin(scx_surface::MARGIN_ANGLE);
    let Some(Corner::Within(r)) =
        corner_with_net(p, y_is_one(), at_height(-0.5), &n, sine, 1e-7, foot)
    else {
        panic!("planes")
    };
    assert!(near(r, want), "{r} {want}");
    let ball = Axial::Sphere {
        centre: Vec3::new(0.0, 0.0, 1.0),
        radius: 2.5,
    };
    let r = plane_quadric_and_net_meet(&n, &ball, y_is_one(), p, foot).unwrap();
    assert!(near(r, want), "{r} {want}");
    let other = Axial::Sphere {
        centre: Vec3::new(0.0, 4.0, -0.5),
        radius: 12.0_f64.sqrt(),
    };
    let r = quadrics_and_net_meet(&n, &ball, &other, p, foot).unwrap();
    assert!(near(r, want), "{r} {want}");
    let wall = nurbs(
        1,
        1,
        vec![
            vec![([0.0, 1.0, -2.0], 1.0), ([0.0, 1.0, 2.0], 1.0)],
            vec![([3.0, 1.0, -2.0], 1.0), ([3.0, 1.0, 2.0], 1.0)],
        ],
    );
    let m = Net::of(&wall).unwrap();
    let r = plane_and_nets_meet(&n, &m, at_height(-0.5), p, [foot, [2.0 / 3.0, 0.5]]).unwrap();
    assert!(near(r, want), "{r} {want}");
}

/// The pin's `a_row_on_the_plane_is_the_corners_only_through_its_vertex`: the plane
/// `z = 0` holds the net's row `v = 0`, which passes the vertex, so the corner with the
/// plane `y = 1` is where that row crosses it, `(sqrt 3, 1, 0)` (the planes' line runs
/// along the net's row there); the plane `z = 1/2` holds no row and is met on the line.
#[test]
fn a_row_on_the_plane_is_the_corners_only_through_its_vertex() {
    let s = quarter_cylinder(2.0);
    let n = Net::of(&s).unwrap();
    let p = Vec3::new(2.0, 0.0, 0.0);
    assert_eq!(n.rows_through(at_height(0.0), 1e-7, p), vec![2]);
    assert!(
        n.rows_through(at_height(0.0), 1e-7, Vec3::new(5.0, 0.0, 0.0))
            .is_empty()
    );
    assert!(n.rows_through(at_height(0.5), 1e-7, p).is_empty());
    let sine = scx_num::fmath::sin(scx_surface::MARGIN_ANGLE);
    let Some(Corner::Within(r)) =
        corner_with_net(p, at_height(0.0), y_is_one(), &n, sine, 1e-7, [0.0, 0.0])
    else {
        panic!("row")
    };
    assert!(near(r, from_the_vertex(0.0)), "{r}");
    // planes within the tangent angle meet in no line near the vertex
    let tilted = Tangent {
        point: Vec3::new(0.0, 1.0, 0.0),
        normal: Vec3::new(0.0, 1.0, 1e-3).normalized().unwrap().as_vec(),
    };
    assert_eq!(
        corner_with_net(p, y_is_one(), tilted, &n, sine, 1e-7, [0.0, 0.0]),
        Some(Corner::Nowhere)
    );
}

/// The pin's `a_plane_quadric_net_corner_still_certifies_at_large_axial_heights`: a net that
/// is the plane `x = 1`, the cylinder of radius 2 about z and the plane `z = H` meet at
/// `(1, sqrt 3, H)`, `sqrt 3 - 1.5` from `(1, 1.5, H)`, whatever `H`.
#[test]
fn a_plane_quadric_net_corner_still_certifies_at_large_axial_heights() {
    let q = Axial::Cone {
        origin: Vec3::ZERO,
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius: 2.0,
        slope: 0.0,
    };
    let want = 3.0_f64.sqrt() - 1.5;
    for h in [0.0, -1e6, 1e6, 1000.0] {
        let wall = nurbs(
            1,
            1,
            vec![
                vec![([1.0, 0.0, h - 1.0], 1.0), ([1.0, 0.0, h + 1.0], 1.0)],
                vec![([1.0, 3.0, h - 1.0], 1.0), ([1.0, 3.0, h + 1.0], 1.0)],
            ],
        );
        let n = Net::of(&wall).unwrap();
        let p = Vec3::new(1.0, 1.5, h);
        let r = plane_quadric_and_net_meet(&n, &q, at_height(h), p, [0.5, 0.5])
            .unwrap_or_else(|| panic!("H={h}: not certified"));
        assert!(r >= want && r <= want + 1e-8, "H={h}: {r} vs {want}");
    }
}
