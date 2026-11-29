#![allow(missing_docs, clippy::pedantic, clippy::unwrap_used, clippy::print_stderr)]
use std::time::Instant;

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

fn copy<T: Copy>() {}

#[test]
fn time() {
    let f = Frame::new(Point3::new(1.0, -2.0, 0.5), Vec3::new(1.0, 1.0, 2.0), Vec3::new(1.0, -1.0, 0.0)).unwrap();
    let mm = Length::from_mm;
    let s = Sense::Forward;
    let kinds = [
        ("plane", Surface::Plane(Plane::new(f))),
        ("cylinder", Surface::Cylinder(Cylinder::new(f, mm(2.0), s).unwrap())),
        ("cone", Surface::Cone(Cone::new(f, mm(1.5), 0.4, s).unwrap())),
        ("sphere", Surface::Sphere(Sphere::new(f, mm(3.0), s).unwrap())),
        ("torus", Surface::Torus(Torus::new(f, mm(4.0), mm(1.2), s).unwrap())),
    ];
    copy::<Plane>();
    copy::<Cylinder>();
    copy::<Cone>();
    copy::<Sphere>();
    copy::<Torus>();
    let n = 2_000_000;
    for (name, k) in &kinds {
        let t = Instant::now();
        let mut sink = 0.0;
        for i in 0..n {
            let d = mm(0.1 + f64::from(i % 7) * 0.01);
            let (o, _) = std::hint::black_box(k).offset(d).unwrap();
            if let Surface::Cone(c) = &o { sink += c.radius().mm(); }
        }
        let ns = t.elapsed().as_secs_f64() / f64::from(n) * 1e9;
        // the hand-written baseline: build the same kind again
        let t = Instant::now();
        for i in 0..n {
            let d = 0.1 + f64::from(i % 7) * 0.01;
            let o = match std::hint::black_box(k) {
                Surface::Plane(p) => Surface::Plane(Plane::new(*p.frame())),
                Surface::Cylinder(c) => Surface::Cylinder(Cylinder::new(*c.frame(), mm(c.radius().mm() + d), s).unwrap()),
                Surface::Cone(c) => Surface::Cone(Cone::new(*c.frame(), mm(c.radius().mm() + d), c.half_angle(), s).unwrap()),
                Surface::Sphere(c) => Surface::Sphere(Sphere::new(*c.frame(), mm(c.radius().mm() + d), s).unwrap()),
                Surface::Torus(c) => Surface::Torus(Torus::new(*c.frame(), c.major(), mm(c.minor().mm() + d), s).unwrap()),
                _ => unreachable!(),
            };
            if let Surface::Cone(c) = &o { sink += c.radius().mm(); }
        }
        let base = t.elapsed().as_secs_f64() / f64::from(n) * 1e9;
        eprintln!("TIME {name}: offset {ns:.1} ns, bare constructor {base:.1} ns, ({sink})");
    }
}

#[test]
fn trig() {
    let n = 2_000_000;
    let mut sink = 0.0;
    let t = Instant::now();
    for i in 0..n { let (s, c) = scx_num::fmath::sin_cos(std::hint::black_box(0.4 + f64::from(i % 7) * 0.01)); sink += s + c; }
    let a = t.elapsed().as_secs_f64() / f64::from(n) * 1e9;
    let t = Instant::now();
    for i in 0..n { let h = std::hint::black_box(0.4 + f64::from(i % 7) * 0.01); sink += scx_num::fmath::sin(h) + scx_num::fmath::cos(h); }
    let b = t.elapsed().as_secs_f64() / f64::from(n) * 1e9;
    let t = Instant::now();
    for i in 0..n { let h = std::hint::black_box(0.4 + f64::from(i % 7) * 0.01); sink += h.sin() + h.cos(); }
    let c = t.elapsed().as_secs_f64() / f64::from(n) * 1e9;
    eprintln!("TIME fmath::sin_cos {a:.1} ns, fmath::sin + cos {b:.1} ns, std {c:.1} ns ({sink})");
}
