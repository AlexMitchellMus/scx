// Written for solidcorex. Apache-2.0.
//! A plane against a blend's law net (a rational cubic by quadratic NURBS) whose crossing
//! turns along the net's `u` at the rim of the net's box (row PF1214): the box is the round
//! face's, which ends where its crossing with the block's side face turns, so the crossing
//! runs tangent to the box's `u` rim there. The net is the law net of the curved
//! `RollingBall` round past a cliff (scx-blend `law`), read from `pf1214_net.txt`: lines naming
//! the knots and the net's size, then rows `x y z w`.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::intersect;
use super::frame;

fn net(text: &str) -> (Surface, f64) {
    let mut lines = text.lines();
    let mut knots = || -> (usize, Vec<f64>) {
        let l = lines.next().unwrap_or_default();
        let w: Vec<&str> = l.split_whitespace().collect();
        let d = w.get(1).and_then(|d| d.parse().ok()).unwrap_or(0);
        (d, w.iter().skip(2).filter_map(|x| x.parse().ok()).collect())
    };
    let (du, ku) = knots();
    let (dv, kv) = knots();
    let size: Vec<usize> = lines
        .next()
        .unwrap_or_default()
        .split_whitespace()
        .skip(1)
        .filter_map(|x| x.parse().ok())
        .collect();
    let (rows, cols) = (size[0], size[1]);
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for l in lines {
        let x: Vec<f64> = l
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect();
        pts.push([x[0], x[1], x[2]]);
        ws.push(x[3]);
    }
    let u1 = ku.last().copied().unwrap_or_default();
    let made = (|| {
        let u = KnotVector::new(du, ku).ok()?;
        let v = KnotVector::new(dv, kv).ok()?;
        let p = Net::new(rows, cols, pts).ok()?;
        let w = Net::new(rows, cols, ws).ok()?;
        NurbsSurface::new(u, v, p, Some(w)).ok()
    })();
    let Some(n) = made else {
        panic!("the net is read")
    };
    (Surface::Nurbs(Arc::new(n)), u1)
}

/// The plane `y = 0` against the net over the round face's box, whose `u` rim the crossing
/// runs tangent to near the box's corner: traced by the certified intersector (main refused
/// `Unresolved` there, size 8.1e-6), every branch on both surfaces within the resolution,
/// one through the place where the crossing touches the rim.
#[test]
fn a_plane_crossing_a_net_tangent_to_its_box_s_rim_is_traced() {
    let (b, u1) = net(include_str!("pf1214_net.txt"));
    let a = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let ae = Extent2d::from_bounds(-2e-300, -2e-300, 10.000000000000004, 30.000000000000014);
    let be = Extent2d::from_bounds(-0.22651780166601426, 0.0, u1, 1.0);
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    let acc = [
        Accuracy::new(Length::from_mm(0.0)).unwrap(),
        Accuracy::new(Length::from_mm(4.361264097982044e-6)).unwrap(),
    ];
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = intersect(
        &a,
        &ae,
        &b,
        &be,
        acc,
        res,
        Length::from_mm(5e-6),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(!t.branches.is_empty());
    let graze = [0.576263694232066, 0.0, 29.42498385567871];
    let mut nearest = f64::INFINITY;
    for br in &t.branches {
        let d = br.curve.domain();
        for i in 0..=200 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 200.0;
            let p = br.curve.point(s, Approach::Above).unwrap();
            assert!(p[1].abs() <= 1e-5, "{p:?} off the plane");
            let q = scx_num::vector3d::Point3::new(p[0], p[1], p[2]);
            let foot = b
                .invert(q, None, Some(&be), &mut budget, &stop)
                .unwrap()
                .into_foot();
            assert!(foot.distance <= 1e-5, "{p:?} {} off the net", foot.distance);
            let (dx, dz) = (p[0] - graze[0], p[2] - graze[2]);
            let g = (dx * dx + dz * dz).sqrt();
            nearest = nearest.min(g);
        }
    }
    assert!(nearest <= 1e-3, "no branch passes the rim touch: {nearest}");
}
