// Written for solidcorex. Apache-2.0.
//! A clipped cylinder whose two remaining wall faces lean independently.
use super::*;

fn cap(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.99999 && p.frame().origin().z > 16.))
        .unwrap()
        .id()
}

fn rounded(b: &Brep, cx: &mut Cx<'_>) -> Brep {
    let edge = b
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x < -8. && v.point().y > 1.)
                && (e.start().point().z - e.end().point().z).abs() > 14.
        })
        .unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    scx_blend::blend(b, &[ask], cx).unwrap().done.body
}

#[test]
fn the_far_wall_curls_around_the_heal_but_never_meets_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let angle = 0.03_f64;
    let (sin, cos) = (scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
    let at = Frame::new(
        Point3::new(-9.5, -15., -3.),
        Vec3::new(-sin, 0., cos),
        Vec3::new(cos, 0., sin),
    )
    .unwrap();
    let clip = scx_make::block(&at, [mm(30.), mm(25.), mm(23.)], cx)
        .unwrap()
        .body;
    let cyl = scx_make::cylinder(&Frame::WORLD, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&clip, &cyl, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let far = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_)) && f.bounding_box().unwrap().min().y < -8.
        })
        .unwrap()
        .id();
    let turn = Motion::Rotate {
        point: Point3::new(0., 0., 8.5),
        axis: Vec3::Y.normalized().unwrap(),
        angle: -angle,
    };
    let stock = direct::move_faces(&b, &[far], turn, cx).unwrap().body;
    let first = rounded(&stock, cx);
    let original = valid(&first, cx);
    for dz in [-0.3, 0.3] {
        let shift = Motion::Offset(mm(dz));
        let moved = direct::move_faces(&stock, &[cap(&stock)], shift, cx)
            .unwrap()
            .body;
        let reference = rounded(&moved, cx);
        let got = direct::move_faces(&first, &[cap(&first)], shift, cx).unwrap();
        assert_eq!(got.changes.faces.kept(cap(&first)), &[cap(&got.body)]);
        assert_eq!(got.body.faces().len(), reference.faces().len());
        assert_eq!(got.body.edges().len(), reference.edges().len());
        assert!((valid(&got.body, cx) - valid(&reference, cx)).abs() < 1e-6);
        for vertex in reference.vertices() {
            assert!(
                got.body
                    .vertices()
                    .any(|v| v.point().distance(vertex.point()) < 1e-7)
            );
        }
        let back =
            direct::move_faces(&got.body, &[cap(&got.body)], Motion::Offset(mm(-dz)), cx).unwrap();
        assert!((valid(&back.body, cx) - original).abs() < 1e-6);
    }
}

/// A ring with a gap, straight or tapered by `taper` in its height, and a post standing in the
/// gap: one side of the post is flat, the other bent and leaning, so the edge between them
/// heals over one box, and the ring's walls end on both sides of the post's planes. The post's
/// corner looks at the ring's inner end edge from `room` away. The second body has the edge
/// sharp.
fn post_in_a_gap(taper: f64, seam: f64, room: f64, cx: &mut Cx<'_>) -> [Brep; 2] {
    use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
    let at = |x, y, z| Point3::new(x, y, z);
    let mut block = |o: Point3, s: [f64; 3]| {
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, s.map(mm), cx).unwrap().body
    };
    let (base, open) = (
        block(at(-20., -20., 0.), [40., 40., 5.]),
        block(at(0., -3., 2.), [30., 6., 20.]),
    );
    let along = Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.);
    let f = Frame::new(at(0., 0., 4.), Vec3::Z, along).unwrap();
    let mut wall = |r: f64| {
        if taper == 0. {
            scx_make::cylinder(&f, mm(r), mm(12.), cx).unwrap().body
        } else {
            let ends = [mm(r), mm(r + 12. * taper)];
            scx_make::cone(&f, ends, mm(12.), cx).unwrap().body
        }
    };
    let (out, hole) = (wall(14.), wall(10.));
    let run =
        |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| scx_boolean::boolean(a, b, op, cx).unwrap().body;
    let ring = run(&run(&out, &hole, Subtract, cx), &open, Subtract, cx);
    let stand = run(&base, &ring, Union, cx);
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let (e1, e2) = (Vec3::new(-h, -h, 0.), Vec3::new(h, -h, 0.));
    let r = 10. + 5.5 * taper;
    let corner = at((r * r - 9_f64).sqrt(), 3. - room, 4.);
    let f = Frame::new(corner, Vec3::Z, e1).unwrap();
    let post = scx_make::block(&f, [mm(3.), mm(3.), mm(10.)], cx)
        .unwrap()
        .body;
    let lean = Vec3::Z * scx_num::fmath::cos(0.2) + e2 * scx_num::fmath::sin(0.2);
    let f = Frame::new(corner + Vec3::Z * 5.5 + e1 * 20. - lean * 30., lean, e1).unwrap();
    let side = scx_make::cylinder(&f, mm(20.), mm(60.), cx).unwrap().body;
    let post = run(&post, &side, Intersect, cx);
    let edge = post
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let d = v.point() - corner;
                d.x.abs().max(d.y.abs()) < 0.1
            })
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(1.)),
        section: Section::Circle,
    };
    let round = scx_blend::blend(&post, &[ask], cx).unwrap().done.body;
    [
        run(&stand, &round, Union, cx),
        run(&stand, &post, Union, cx),
    ]
}

#[test]
fn a_post_between_a_rings_ends_heals_beside_straight_and_tapered_walls() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let round = |b: &Brep| {
        b.faces()
            .find(|f| {
                !matches!(
                    f.surface(),
                    Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
                )
            })
            .unwrap()
            .id()
    };
    for taper in [0., 0.1, -0.1] {
        // The seam in the gap, in the wall's middle and near its end.
        for seam in [0., 0.5, 3.] {
            let [b, sharp] = post_in_a_gap(taper, seam, 1., cx);
            let got = direct::delete_faces(&b, &[round(&b)], cx).unwrap().body;
            assert_eq!(got.faces().len(), sharp.faces().len(), "{taper} {seam}");
            let (v, want) = (valid(&got, cx), valid(&sharp, cx));
            assert!((v - want).abs() < 1e-6, "{taper} {seam}: {v} {want}");
        }
        // The sharp corner would stand inside the wall: no clearance is found.
        let [b, _] = post_in_a_gap(taper, 3., -0.1, cx);
        assert!(
            direct::delete_faces(&b, &[round(&b)], cx).is_err(),
            "{taper}"
        );
    }
}
