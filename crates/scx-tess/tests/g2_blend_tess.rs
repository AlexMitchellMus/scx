// Written for solidcorex. Apache-2.0.
//! Regression tests for tessellation of `Surface::Procedural(Definition::Blend)` G2
//! `Fullness::Unimodal` fillet faces (both straight and curved) under plain
//! `MeshTolerance::display(0.05)` and `with_min_angle(0.25)`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::{BTreeSet, HashMap};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, Fullness, NetFit, Section, Side, Size, SmoothOrder, Support};
use scx_surface::{BlendSurface, Cylinder, Plane, Procedural, Surface};
use scx_tess::{
    DisplayMesh, MeshTolerance, PlanStats, TessSpec, display_mesh, spec_for, tessellate,
};

struct Clamped {
    u: Vec<f64>,
    v: Vec<f64>,
    degrees: [usize; 2],
    p: Vec<Vec<[f64; 3]>>,
    w: Option<Vec<Vec<f64>>>,
}

impl Clamped {
    fn from_net(n: &NurbsSurface<3>) -> Self {
        use ParamAxis::{U, V};
        Self {
            u: n.knots(U).to_vec(),
            v: n.knots(V).to_vec(),
            degrees: [n.degree(U), n.degree(V)],
            p: n.points().rows().map(<[_]>::to_vec).collect(),
            w: n.weights().map(|w| w.rows().map(<[_]>::to_vec).collect()),
        }
    }

    fn corners(&self) -> [[f64; 3]; 4] {
        let (m, n) = (self.p.len() - 1, self.p[0].len() - 1);
        [self.p[0][0], self.p[m][0], self.p[m][n], self.p[0][n]]
    }

    fn sheet_on(&self, surface: Surface) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let [c00, c10, c11, c01] = self.corners().map(|[x, y, z]| {
            d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
                .unwrap()
        });
        let (m, n) = (self.p.len() - 1, self.p[0].len() - 1);
        let (u0, u1) = (
            self.u[self.degrees[0]],
            self.u[self.u.len() - 1 - self.degrees[0]],
        );
        let (v0, v1) = (
            self.v[self.degrees[1]],
            self.v[self.v.len() - 1 - self.degrees[1]],
        );
        let weights = |ws: Vec<usize>, along_v: bool, fixed: usize| {
            self.w.as_ref().map(|w| {
                ws.iter()
                    .map(|&k| if along_v { w[fixed][k] } else { w[k][fixed] })
                    .collect::<Vec<_>>()
            })
        };
        let along_u = |j: usize| {
            let ks: Vec<usize> = (0..=m).collect();
            let pts = ks.iter().map(|&i| self.p[i][j]).collect();
            let k = KnotVector::new(self.degrees[0], self.u.clone()).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts, weights(ks, false, j)).unwrap(),
            ))
        };
        let along_v = |i: usize| {
            let ks: Vec<usize> = (0..=n).collect();
            let pts = ks.iter().map(|&j| self.p[i][j]).collect();
            let k = KnotVector::new(self.degrees[1], self.v.clone()).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts, weights(ks, true, i)).unwrap(),
            ))
        };
        let mut side = |curve: Curve, lo: f64, hi: f64, ends| {
            let shape = EdgeShape::Curve {
                curve,
                interval: Extent1d::new(lo, hi).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let bottom = side(along_u(0), u0, u1, [c00, c10]);
        let right = side(along_v(m), v0, v1, [c10, c11]);
        let top = side(along_u(n), u0, u1, [c01, c11]);
        let left = side(along_v(0), v0, v1, [c00, c01]);
        let line = |origin: [f64; 2], dir: [f64; 2], lo: f64, hi: f64| UseGeom::Pcurve {
            curve: Curve2::Line(
                Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1])).unwrap(),
            ),
            interval: Extent1d::new(lo, hi).unwrap(),
        };
        let (fw, rv) = (Sense::Forward, Sense::Reversed);
        let uses = vec![
            EdgeUse::new(bottom, fw, line([0.0, v0], [1.0, 0.0], u0, u1)),
            EdgeUse::new(right, fw, line([u1, 0.0], [0.0, 1.0], v0, v1)),
            EdgeUse::new(top, rv, line([0.0, v1], [1.0, 0.0], u0, u1)),
            EdgeUse::new(left, rv, line([u0, 0.0], [0.0, 1.0], v0, v1)),
        ];
        let face = FaceRecord::new(surface, [outside, outside], vec![LoopRecord::new(uses)]);
        d.add_face(face).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }
}

fn straight_g2_unimodal(radius: f64, length: f64) -> (Brep, Surface, NurbsSurface<3>) {
    let x = Vec3::X;
    let supports = [Vec3::Z, Vec3::Y].map(|z| {
        let plane = Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap());
        let rail = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        Support::new(
            Arc::new(Surface::Plane(plane)),
            Side::Front,
            Curve2::Line(rail),
        )
    });
    let spine = Curve::Line(Line::new(Point3::ORIGIN, x).unwrap());
    let blend = Blend::new(
        supports,
        spine,
        Size::Constant(Length::from_mm(radius)),
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        },
    )
    .unwrap();
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let run = Extent1d::new(0.0, length).unwrap();
    let net = blend
        .to_nurbs(run, 1e-6, NetFit::Exact, &mut budget, &stop)
        .unwrap();
    let proc_surf = Procedural::new(BlendSurface::from(net)).unwrap();
    let n = proc_surf.net().clone();
    let surf = Surface::Procedural(Arc::new(proc_surf));
    let body = Clamped::from_net(&n).sheet_on(surf.clone());
    (body, surf, n)
}

fn curved_g2_unimodal(
    wall_radius: f64,
    fillet_radius: f64,
    sweep: f64,
) -> (Brep, Surface, NurbsSurface<3>) {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(wall_radius), Sense::Forward).unwrap();
    let plane = Plane::new(frame);
    let cyl_rail =
        Line2::new(Point2::new(0.0, fillet_radius), Vec2::new(wall_radius, 0.0)).unwrap();
    let plane_rail = Curve2::Circle(
        Circle2::new(
            Frame2::WORLD,
            Length::from_mm(wall_radius + fillet_radius),
            Sense::Forward,
        )
        .unwrap(),
    );
    let supports = [
        Support::new(
            Arc::new(Surface::Cylinder(cyl)),
            Side::Front,
            Curve2::Line(cyl_rail),
        ),
        Support::new(Arc::new(Surface::Plane(plane)), Side::Front, plane_rail),
    ];
    let spine = Curve::Circle(
        Circle::new(
            Frame::new(Point3::new(0.0, 0.0, fillet_radius), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(wall_radius + fillet_radius),
            Sense::Forward,
        )
        .unwrap(),
    );
    let blend = Blend::new(
        supports,
        spine,
        Size::Constant(Length::from_mm(fillet_radius)),
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        },
    )
    .unwrap();
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let run = Extent1d::new(0.0, sweep).unwrap();
    let net = blend
        .to_nurbs(run, 1e-6, NetFit::Exact, &mut budget, &stop)
        .unwrap();
    let proc_surf = Procedural::new(BlendSurface::from(net)).unwrap();
    let n = proc_surf.net().clone();
    let surf = Surface::Procedural(Arc::new(proc_surf));
    let body = Clamped::from_net(&n).sheet_on(surf.clone());
    (body, surf, n)
}

fn spec_display(body: &Brep, min_angle: Option<f64>) -> TessSpec {
    let mut spec = spec_for(&MeshTolerance::display(0.05), body).unwrap();
    if let Some(a) = min_angle {
        spec = spec.with_min_angle(a).unwrap();
    }
    spec
}

#[derive(Debug)]
struct Metrics {
    verts: usize,
    tris: usize,
    interior_verts: usize,
    max_normal_err_deg: f64,
    p95_normal_err_deg: f64,
    min_angle_deg: f64,
    zero_area_tris: usize,
    flipped_tris: usize,
    max_sag: f64,
    unshaped: usize,
    open_interior_edges: usize,
    bad_boundary_edges: usize,
}

fn analyze(
    mesh: &DisplayMesh,
    surface: &Surface,
    net: &NurbsSurface<3>,
    stats: &PlanStats,
) -> Metrics {
    let mut boundary_verts = BTreeSet::new();
    let mut boundary_edges = BTreeSet::new();
    for e in mesh.edges() {
        for &p in &e.points {
            boundary_verts.insert(p);
        }
        for w in e.points.windows(2) {
            boundary_edges.insert((w[0].min(w[1]), w[0].max(w[1])));
        }
    }
    let mut used = BTreeSet::new();
    let mut half_edges: HashMap<(u32, u32), usize> = HashMap::new();
    let mut undir_edges: HashMap<(u32, u32), usize> = HashMap::new();
    for t in mesh.triangles() {
        for &i in t {
            used.insert(i);
        }
        for [a, b] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
            *half_edges.entry((a, b)).or_default() += 1;
            *undir_edges.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let interior_verts = used.iter().filter(|i| !boundary_verts.contains(i)).count();
    let open_interior_edges = undir_edges
        .iter()
        .filter(|(k, _)| !boundary_edges.contains(*k))
        .filter(|(_, c)| **c != 2)
        .count()
        + half_edges
            .iter()
            .filter(|((a, b), _)| !boundary_edges.contains(&((*a).min(*b), (*a).max(*b))))
            .filter(|((a, b), c)| **c != 1 || half_edges.get(&(*b, *a)).copied().unwrap_or(0) != 1)
            .count();
    let bad_boundary_edges = boundary_edges
        .iter()
        .filter(|k| undir_edges.get(*k).copied().unwrap_or(0) != 1)
        .count();

    let mut errs = Vec::new();
    let mut min_angle_deg = f64::INFINITY;
    let mut zero_area_tris = 0;
    let mut flipped_tris = 0;
    let d = net.domain();
    let (u0, u1) = (d.min().x, d.max().x);
    let (v0, v1) = (d.min().y, d.max().y);

    let project = |p: Point3| -> Option<Vec3> {
        let nu = 16;
        let nv = 16;
        let mut best_uv = Point2::new(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let mut best_d2 = f64::INFINITY;
        for i in 0..=nu {
            let u = u0 + (u1 - u0) * (i as f64 / nu as f64);
            for j in 0..=nv {
                let v = v0 + (v1 - v0) * (j as f64 / nv as f64);
                let uv = Point2::new(u, v);
                let d2 = (surface.point(uv) - p).length_squared();
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_uv = uv;
                }
            }
        }
        let mut uv = best_uv;
        for _ in 0..20 {
            let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
            let (Some(q), Some(su), Some(sv)) = (jet.get(0, 0), jet.get(1, 0), jet.get(0, 1))
            else {
                break;
            };
            let r = Vec3::new(q.x - p.x, q.y - p.y, q.z - p.z);
            let g00 = su.dot(su);
            let g01 = su.dot(sv);
            let g11 = sv.dot(sv);
            let det = g00 * g11 - g01 * g01;
            if det.abs() < 1e-24 {
                break;
            }
            let rhs0 = -r.dot(su);
            let rhs1 = -r.dot(sv);
            let du = (g11 * rhs0 - g01 * rhs1) / det;
            let dv = (-g01 * rhs0 + g00 * rhs1) / det;
            uv.x = (uv.x + du).clamp(u0, u1);
            uv.y = (uv.y + dv).clamp(v0, v1);
            if du.abs() < 1e-11 && dv.abs() < 1e-11 {
                break;
            }
        }
        Some(surface.normal(uv, [Approach::Above; 2])?.as_vec())
    };

    for (t, ns) in mesh.triangles().iter().zip(mesh.normals()) {
        let [a, b, c] = t.map(|i| mesh.positions()[i as usize]);
        let area2 = (b - a).cross(c - a).length();
        if area2 <= 1e-12 {
            zero_area_tris += 1;
        } else {
            for (e1, e2) in [(b - a, c - a), (c - b, a - b), (a - c, b - c)] {
                if let Ok(ang) = e1.angle_between(e2) {
                    min_angle_deg = min_angle_deg.min(ang.to_degrees());
                }
            }
            let tn = (b - a).cross(c - a);
            let avg_n = ns[0] + ns[1] + ns[2];
            if tn.dot(avg_n) <= 0.0 {
                flipped_tris += 1;
            }
        }
        for [wa, wb, wc] in [
            [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
        ] {
            let p = Point3::new(
                wa * a.x + wb * b.x + wc * c.x,
                wa * a.y + wb * b.y + wc * c.y,
                wa * a.z + wb * b.z + wc * c.z,
            );
            let ni = (ns[0] * wa + ns[1] * wb + ns[2] * wc).normalized();
            if let (Some(ni), Some(nt)) = (ni, project(p)) {
                let dot = ni.as_vec().dot(nt).abs().clamp(0.0, 1.0);
                errs.push(dot.acos().to_degrees());
            }
        }
    }
    errs.sort_by(f64::total_cmp);
    let max_normal_err_deg = errs.last().copied().unwrap_or(0.0);
    let p95_normal_err_deg = errs
        .get((errs.len() as f64 * 0.95) as usize)
        .copied()
        .unwrap_or(0.0);
    let max_sag = mesh
        .sag()
        .iter()
        .map(|(_, l)| l.mm())
        .fold(0.0_f64, f64::max);

    Metrics {
        verts: used.len(),
        tris: mesh.triangles().len(),
        interior_verts,
        max_normal_err_deg,
        p95_normal_err_deg,
        min_angle_deg,
        zero_area_tris,
        flipped_tris,
        max_sag,
        unshaped: stats.unshaped.len(),
        open_interior_edges,
        bad_boundary_edges,
    }
}

#[test]
fn straight_g2_unimodal_is_compact_rail_aligned_and_smooth() {
    let (sb, ss, sn) = straight_g2_unimodal(2.0, 36.0);
    let nb = Clamped::from_net(&sn).sheet_on(Surface::Nurbs(Arc::new(sn.clone())));

    let mut baseline = None;
    for (label, body) in [("Procedural(Blend)", &sb), ("Nurbs(exact_net)", &nb)] {
        for (mode, angle) in [("plain", None), ("min_angle(0.25)", Some(0.25))] {
            let spec = spec_display(body, angle);
            let (m, st) =
                display_mesh(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let met = analyze(&m, &ss, &sn, &st);
            assert!(
                st.unmeshed.is_empty(),
                "{label} [{mode}]: {:?}",
                st.unmeshed
            );
            assert_eq!(met.open_interior_edges, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.bad_boundary_edges, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.zero_area_tris, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.flipped_tris, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.unshaped, 0, "{label} [{mode}]: {met:?}");
            assert!(met.tris < 250, "{label} [{mode}]: too many tris: {met:?}");
            assert!(
                met.max_normal_err_deg < 1.0,
                "{label} [{mode}]: max normal err too high: {met:?}"
            );
            assert!(
                met.max_sag <= 0.05 + 1e-9,
                "{label} [{mode}]: sag over chord: {met:?}"
            );

            // Verify every interior vertex lies on the exact Cartesian product of rail x stations
            // and end (y, z) stations (zero staggered interior vertices near either rail).
            let mut boundary_set = BTreeSet::new();
            let mut rail_xs = BTreeSet::new();
            let mut end_yzs = BTreeSet::new();
            for e in m.edges() {
                for &p in &e.points {
                    boundary_set.insert(p);
                }
                let p0 = m.positions()[e.points[0] as usize];
                let p1 = m.positions()[e.points[e.points.len() - 1] as usize];
                if (p1.x - p0.x).abs() > 1.0 {
                    for &i in &e.points[1..e.points.len() - 1] {
                        rail_xs.insert((m.positions()[i as usize].x * 1e4).round() as i64);
                    }
                } else {
                    for &i in &e.points[1..e.points.len() - 1] {
                        let p = m.positions()[i as usize];
                        end_yzs.insert(((p.y * 1e4).round() as i64, (p.z * 1e4).round() as i64));
                    }
                }
            }
            assert_eq!(
                met.interior_verts,
                rail_xs.len() * end_yzs.len(),
                "{label} [{mode}]: interior count must equal rail_xs * end_yzs"
            );
            for (i, p) in m.positions().iter().enumerate() {
                if !boundary_set.contains(&(i as u32)) {
                    let xk = (p.x * 1e4).round() as i64;
                    let yzk = ((p.y * 1e4).round() as i64, (p.z * 1e4).round() as i64);
                    assert!(
                        rail_xs.contains(&xk) && end_yzs.contains(&yzk),
                        "{label} [{mode}]: staggered interior vertex {p:?}"
                    );
                }
            }

            // Procedural(Blend) and Nurbs(exact_net) must match identically under both specs.
            match baseline {
                None => baseline = Some((met.verts, met.tris, met.max_normal_err_deg)),
                Some((v, t, err)) => {
                    assert_eq!((met.verts, met.tris), (v, t), "{label} [{mode}]: {met:?}");
                    assert!(
                        (met.max_normal_err_deg - err).abs() < 1e-9,
                        "{label} [{mode}]: {met:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn curved_g2_unimodal_is_clean_and_accurate() {
    for (wall_r, sweep) in [
        (2.0, std::f64::consts::FRAC_PI_2),
        (6.0, std::f64::consts::FRAC_PI_2),
        (20.0, std::f64::consts::FRAC_PI_2),
    ] {
        let (cb, cs, cn) = curved_g2_unimodal(wall_r, 2.0, sweep);
        for (mode, angle) in [("plain", None), ("min_angle(0.25)", Some(0.25))] {
            let spec = spec_display(&cb, angle);
            let (m, st) = display_mesh(&cb, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let met = analyze(&m, &cs, &cn, &st);
            assert!(
                st.unmeshed.is_empty(),
                "wall_r={wall_r} [{mode}]: {:?}",
                st.unmeshed
            );
            assert_eq!(
                met.open_interior_edges, 0,
                "wall_r={wall_r} [{mode}]: {met:?}"
            );
            assert_eq!(
                met.bad_boundary_edges, 0,
                "wall_r={wall_r} [{mode}]: {met:?}"
            );
            assert_eq!(met.zero_area_tris, 0, "wall_r={wall_r} [{mode}]: {met:?}");
            assert_eq!(met.flipped_tris, 0, "wall_r={wall_r} [{mode}]: {met:?}");
            assert_eq!(met.unshaped, 0, "wall_r={wall_r} [{mode}]: {met:?}");
            assert!(
                met.min_angle_deg >= 5.0,
                "wall_r={wall_r} [{mode}]: sliver pinch {met:?}"
            );
            assert!(
                met.max_normal_err_deg < 2.0,
                "wall_r={wall_r} [{mode}]: max normal err too high {met:?}"
            );
            assert!(
                met.p95_normal_err_deg < 1.2,
                "wall_r={wall_r} [{mode}]: p95 normal err too high {met:?}"
            );
            assert!(
                met.max_sag <= 0.05 + 1e-9,
                "wall_r={wall_r} [{mode}]: sag over chord {met:?}"
            );
        }
    }
}

#[test]
fn straight_g2_unimodal_proved_tessellate_succeeds() {
    let (sb, _, _) = straight_g2_unimodal(2.0, 36.0);
    let spec = spec_display(&sb, None);
    let mesh = tessellate(&sb, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(!mesh.triangles.is_empty());
    assert_eq!(mesh.chord_bound.len(), 1);
    assert!(mesh.chord_bound[0].1 <= spec.chord());
}
