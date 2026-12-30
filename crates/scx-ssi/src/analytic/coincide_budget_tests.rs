// Written for solidcorex. Apache-2.0.
//! The decision site `CoincideBudget` ([`super::intersect_lens_under`], row PF4645): a bilinear
//! saddle net of 75 by 75 pieces and the same surface with a knot inserted in each `u` span
//! (150 by 75 pieces, so Stage 0's structural shortcut does not answer): 16875 pieces between
//! them, past the pin's 16384 units of exact work before the first cell is restricted. Under
//! Prove the pair is certified one surface; under Sample it is not (the pin's boolean then
//! reads it by its tolerance checks), and the decision carries the site's mark.

use std::sync::Arc;

use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Closed, Surface};

use super::{
    Beyond, Contact, Intersection, Rims, ThinLens, intersect, intersect_lens_under,
    intersect_unless_one,
};

const SPANS: u32 = 75;

/// The saddle's row at `x`, a pole every unit in `y`: `z = (x^2 - y^2) / 64`, exact.
fn row(x: f64) -> Vec<[f64; 3]> {
    (0..=SPANS)
        .map(|j| {
            let y = f64::from(j);
            [x, y, (x * x - y * y) / 64.0]
        })
        .collect()
}

/// A degree-one knot vector through `breaks`, its ends doubled.
fn knots(mut breaks: Vec<f64>) -> KnotVector {
    breaks.insert(0, 0.0);
    breaks.push(f64::from(SPANS));
    KnotVector::new(1, breaks).unwrap()
}

/// The net of `rows`, one per `u` break in `u`, over its whole domain.
fn net(u: Vec<f64>, rows: &[Vec<[f64; 3]>]) -> (Surface, Extent2d) {
    let s = NurbsSurface::new(
        knots(u),
        knots((0..=SPANS).map(f64::from).collect()),
        Net::new(rows.len(), (SPANS + 1) as usize, rows.concat()).unwrap(),
        None,
    )
    .unwrap();
    let end = f64::from(SPANS);
    (
        Surface::Nurbs(Arc::new(s)),
        Extent2d::from_bounds(0.0, 0.0, end, end).unwrap(),
    )
}

/// The saddle on unit spans, and the same with a knot in the middle of each `u` span (the
/// inserted row the mean of its neighbours, exact in binary).
fn pair() -> [(Surface, Extent2d); 2] {
    let u: Vec<f64> = (0..=SPANS).map(f64::from).collect();
    let rows: Vec<_> = u.iter().map(|&x| row(x)).collect();
    let mut fine_u = vec![0.0];
    let mut fine_rows = vec![row(0.0)];
    for (w, x) in rows.windows(2).zip(&u[1..]) {
        let [p, q] = w else { unreachable!() };
        let mid = p
            .iter()
            .zip(q)
            .map(|(p, q)| {
                [
                    0.5 * (p[0] + q[0]),
                    0.5 * (p[1] + q[1]),
                    0.5 * (p[2] + q[2]),
                ]
            })
            .collect();
        fine_u.extend([x - 0.5, *x]);
        fine_rows.extend([mid, q.clone()]);
    }
    [net(u, &rows), net(fine_u, &fine_rows)]
}

fn under(proofs: Proofs) -> (bool, bool) {
    let [(a, ae), (b, be)] = pair();
    let acc = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let mut marked = false;
    let closed = intersect_lens_under(
        proofs,
        &a,
        &ae,
        &b,
        &be,
        [acc, acc],
        res,
        Rims::default(),
        ThinLens::Touch,
        super::Places::AsStored,
        Beyond::default(),
    )
    .settle_with(|_| marked = true);
    let one = matches!(closed, Closed::Solved(Intersection::Coincident(_)));
    (one, marked)
}

#[test]
fn a_coincidence_past_the_budget_is_read_by_the_general_method_under_sample() {
    assert_eq!(under(Proofs::Prove), (true, false));
    assert_eq!(under(Proofs::Sample), (false, true));
}

/// The extrusion of a profile, from its degree, inside knots, poles and weights.
fn extruded(p: usize, inside: &[f64], poles: &[[f64; 2]], w: &[f64]) -> NurbsSurface<3> {
    let ends = |x: f64| std::iter::repeat_n(x, p + 1);
    let across = ends(0.0).chain(inside.iter().copied()).chain(ends(1.0));
    let row = |z: f64| poles.iter().map(move |&[x, y]| [x, y, z]);
    let net = Net::new(2, poles.len(), row(0.0).chain(row(8.0)).collect()).unwrap();
    let w = Net::new(2, w.len(), [w, w].concat()).unwrap();
    NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(p, across.collect()).unwrap(),
        net,
        Some(w),
    )
    .unwrap()
}

/// A quarter turn of a cone about z, its weights times `gauge`.
fn cone(gauge: f64) -> NurbsSurface<3> {
    let turn = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let along = [[4.0, 0.0], [5.0, 3.0]];
    let points = turn.map(|[x, y]| along.map(|[r, z]| [r * x, r * y, z]));
    let w = [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0].map(|w| [gauge * w; 2]);
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points.concat()).unwrap(),
        Some(Net::new(3, 2, w.concat()).unwrap()),
    )
    .unwrap()
}

/// Two nets certified one surface touch along no line where the certificate is not asked: what is asked
/// after it tells none, over the whole of both, over parts that overlap, and for one part in the other.
#[test]
fn one_surface_has_no_line_of_touch_where_it_is_not_certified() {
    let nets = [
        // an arch, one with an inflection, one with a corner, one that crosses itself, and a conic whose
        // weights stay exact at the knot put in
        extruded(2, &[], &[[0.0, 0.0], [4.0, 6.0], [8.0, 0.0]], &[1.0; 3]),
        extruded(
            3,
            &[],
            &[[0.0, 0.0], [3.0, 5.0], [5.0, -5.0], [8.0, 0.0]],
            &[1.0; 4],
        ),
        extruded(1, &[0.5], &[[0.0, 0.0], [4.0, 3.0], [8.0, 0.0]], &[1.0; 3]),
        extruded(
            3,
            &[],
            &[[0.0, 0.0], [12.0, 8.0], [-4.0, 8.0], [8.0, 0.0]],
            &[1.0; 4],
        ),
        extruded(
            2,
            &[],
            &[[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]],
            &[1.0, 3.0, 5.0],
        ),
        cone(1.0),
    ];
    let acc = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for (i, n) in nets.into_iter().enumerate() {
        let d = n.domain();
        let part = |[a, b]: [f64; 2]| {
            let at = |t: f64| d.min() + (d.max() - d.min()) * t;
            Extent2d::spanning(at(a), at(b)).unwrap()
        };
        let mid = |[a, b]: [f64; 2]| a + if i == 4 { 0.5 } else { 0.375 } * (b - a);
        // the revolution's weights round at a knot put in: its copy has them all doubled
        let fine = if i == 5 {
            cone(2.0)
        } else {
            let at = mid([d.min().y, d.max().y]);
            n.insert_knot(ParamAxis::V, at, 1).unwrap()
        };
        let [n, fine] = [n, fine].map(|n| Surface::Nurbs(Arc::new(n)));
        for (ae, be) in [
            ([0.0, 1.0], [0.0, 1.0]),
            ([0.0, 0.75], [0.25, 1.0]),
            ([0.25, 0.75], [0.0, 1.0]),
        ] {
            let (ae, be) = (part(ae), part(be));
            for (a, b) in [(&n, &fine), (&fine, &n)] {
                let one = intersect(a, &ae, b, &be, [acc, acc], res);
                assert!(
                    matches!(one, Closed::Solved(Intersection::Coincident(_))),
                    "net {i}: {one:?}"
                );
                let told = intersect_unless_one(a, &ae, b, &be, [acc, acc], res);
                let touches = match &told {
                    Closed::Solved(Intersection::Pieces { curves, .. }) => {
                        curves.iter().any(|c| c.contact == Contact::Tangent)
                    }
                    _ => false,
                };
                assert!(!touches, "net {i}: {told:?}");
            }
        }
    }
}
