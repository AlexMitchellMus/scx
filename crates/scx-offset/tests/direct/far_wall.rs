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

/// A post of `side` by `side`, `height` high, from `corner` along `e1`: the side square to `e1`
/// is bent and leans, and the upright edge at the corner is rounded by 1; and the same sharp.
fn bent_post(corner: Point3, e1: Vec3, [side, height]: [f64; 2], cx: &mut Cx<'_>) -> [Brep; 2] {
    let f = Frame::new(corner, Vec3::Z, e1).unwrap();
    let post = scx_make::block(&f, [mm(side), mm(side), mm(height)], cx)
        .unwrap()
        .body;
    let e2 = Vec3::Z.cross(e1);
    let lean = Vec3::Z * scx_num::fmath::cos(0.2) + e2 * scx_num::fmath::sin(0.2);
    let f = Frame::new(corner + Vec3::Z * 5.5 + e1 * 20. - lean * 30., lean, e1).unwrap();
    let round = scx_make::cylinder(&f, mm(20.), mm(60.), cx).unwrap().body;
    let post = scx_boolean::boolean(&post, &round, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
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
    [round, post]
}

/// A ring with a gap, straight or tapered by `taper` in its height, and a post standing in the
/// gap: one side of the post is flat, the other bent and leaning, so the edge between them
/// heals over one box, and the ring's walls end on both sides of the post's planes. The post's
/// corner looks at the ring's inner end edge from `room` away. The second body has the edge
/// sharp.
fn post_in_a_gap(taper: f64, seam: f64, room: f64, cx: &mut Cx<'_>) -> [Brep; 2] {
    use scx_boolean::BooleanOp::{Subtract, Union};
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
    let e1 = Vec3::new(-h, -h, 0.);
    let r = 10. + 5.5 * taper;
    let corner = at((r * r - 9_f64).sqrt(), 3. - room, 4.);
    let [round, post] = bent_post(corner, e1, [3., 10.], cx);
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

/// A pocket whose wall, radius 12 at its floor, is tapered by `taper`, in a block at `at`, and
/// in it a post `height` high from the floor, its corner `out` from the axis at the angle
/// `turn` + 45 degrees, rounded there.
fn post_in_a_pocket(
    at: Vec3,
    [taper, seam, turn, out]: [f64; 4],
    height: f64,
    cx: &mut Cx<'_>,
) -> Brep {
    use scx_boolean::BooleanOp::Subtract;
    let p = |x, y, z| Point3::new(x, y, z) + at;
    let way = |a: f64| Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
    let f = Frame::new(p(-20., -20., 0.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&f, [mm(40.), mm(40.), mm(20.)], cx)
        .unwrap()
        .body;
    let f = Frame::new(p(0., 0., 5.), Vec3::Z, way(seam)).unwrap();
    let ends = [mm(12.), mm(12. + 16. * taper)];
    let drum = scx_make::cone(&f, ends, mm(16.), cx).unwrap().body;
    let c = way(turn + std::f64::consts::FRAC_PI_4) * out;
    let [post, _] = bent_post(p(c.x, c.y, 4.), -way(turn), [5., height + 1.], cx);
    let tool = scx_boolean::boolean(&drum, &post, Subtract, cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&block, &tool, Subtract, cx)
        .unwrap()
        .body
}

/// The post's lid raised or lowered, its round kept. Beside the origin the walls are clear and
/// the body is right. `2^30` mm out the healed post's new rails fail the check, wall or no
/// wall (`CurveShape`, `EndPoles`), so the clearance is not used and the move is refused, there
/// and a little beside.
fn moves_where_its_rails_are_sound(shape: [f64; 4], beside: Vec3) {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let lid = |b: &Brep, z: f64| {
        b.faces()
            .find(|f| f.uses().all(|u| (u.start().point().z - z).abs() < 1e-3))
            .unwrap()
            .id()
    };
    let far = 1_073_741_824.;
    let b = post_in_a_pocket(Vec3::ZERO, shape, 9., cx);
    for dz in [0.3, -0.3] {
        let by = Motion::Offset(mm(dz));
        let got = direct::move_faces(&b, &[lid(&b, 14.)], by, cx)
            .unwrap()
            .body;
        let want = post_in_a_pocket(Vec3::ZERO, shape, 9. + dz, cx);
        let (v, want) = (valid(&got, cx), valid(&want, cx));
        assert!((v - want).abs() < 1e-6, "{shape:?} {dz}: {v} {want}");
    }
    let out = Vec3::new(far, -far, 0.);
    for at in [out, out + beside] {
        let b = post_in_a_pocket(at, shape, 9., cx);
        for dz in [0.3, -0.3] {
            let by = Motion::Offset(mm(dz));
            let got = direct::move_faces(&b, &[lid(&b, 14. + at.z)], by, cx);
            let why = format!("{:?}", got.map(|d| d.report).unwrap_err());
            assert!(
                why.contains("PatchIntersectsFace"),
                "{shape:?} {at:?}: {why}"
            );
        }
    }
}

#[test]
fn a_post_beside_a_narrowing_wall_moves_where_its_new_round_can_be_told_sound() {
    let shape = [-0.1, std::f64::consts::FRAC_PI_4, 0., 10.913129394111];
    moves_where_its_rails_are_sound(shape, Vec3::new(1., 0., 0.));
}

#[test]
fn a_post_beside_a_widening_wall_moves_where_its_new_round_can_be_told_sound() {
    let shape = [0.1, 0.24, 2.4, 11.511633602682];
    moves_where_its_rails_are_sound(shape, Vec3::new(-7.7, -3.1, 2.2));
}
