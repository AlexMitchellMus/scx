// Written for solidcorex. Apache-2.0.
//! What lets a post be taken for a solid cylinder, and what the walks are paid.
use super::*;
use scx_brep::op::PlainCx;
use scx_brep::{Document, op::Done};
use scx_num::budget::Stop;

const SIDES: u32 = 200;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64, seam: Vec3) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, seam).unwrap()
}
fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(at[0], at[1], at[2], Vec3::X), size.map(mm), cx)
        .unwrap()
        .body
}
fn rod(x: f64, z: f64, r: f64, h: f64, cx: &mut Cx<'_>) -> Brep {
    scx_make::cylinder(&frame(x, 0., z, Vec3::X), mm(r), mm(h), cx)
        .unwrap()
        .body
}
fn cut(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}
fn add(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, BooleanOp::Union, cx)
        .unwrap()
        .body
}
/// A cube of 20 mm, its top at z = 10, and a post of radius 3 across its rim x = 10.
fn posted(cx: &mut Cx<'_>) -> Brep {
    let stock = block([-10.; 3], [20.; 3], cx);
    let post = rod(8., 10., 3., 6., cx);
    add(&stock, &post, cx)
}
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 3.).abs() < 1e-9),
        )
        .unwrap()
        .id()
}
fn read(b: &Brep, cx: &mut Cx<'_>) -> Overhang {
    let mut budget = cx.budget();
    overhang(b, &[side(b)], Vec3::X, cx, &mut budget)
        .unwrap()
        .expect("a post across the rim")
}
fn full(b: &Brep) -> bool {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let over = read(b, cx);
    let mut budget = cx.budget();
    over.full(b, cx, &mut budget).unwrap()
}
/// A prism of [`SIDES`] sides about a line along x, its last end at `x`.
fn many_sided(x: f64, y: f64, z: f64, cx: &mut Cx<'_>) -> Brep {
    let n = SIDES as usize;
    let ring = |x: f64| {
        (0..SIDES).map(move |i| {
            let a = std::f64::consts::TAU * f64::from(i) / f64::from(SIDES);
            let (s, c) = scx_num::fmath::sin_cos(a);
            Point3::new(x, y + 5. * c, z + 5. * s)
        })
    };
    let points: Vec<_> = ring(x - 4.).chain(ring(x)).collect();
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    faces.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let faces: Vec<&[usize]> = faces.iter().map(Vec::as_slice).collect();
    scx_make::polyhedron(&points, &faces, cx).unwrap().body
}
/// What `f` is charged. One unit less is not enough, and a stop is heard.
fn cost<T>(f: impl Fn(&mut Cx<'_>) -> Result<T, OffsetError>) -> u64 {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let before = cx.scratch.charged();
    assert!(f(cx).is_ok());
    let cost = cx.scratch.charged() - before;
    assert!(f(&mut PlainCx::with_budget(cost).cx(&d)).is_ok());
    for limit in [0, cost / 2, cost - 1] {
        let e = f(&mut PlainCx::with_budget(limit).cx(&d)).err().unwrap();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit} of {cost}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let e = f(&mut PlainCx::new().cx_stopping(&d, &stop)).err().unwrap();
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled, "{e:?}");
    cost
}

/// Openings that bite the rim add no inner loop to a face. What they have above the foot, inside
/// the wall, keeps the post from being taken for a solid one.
#[test]
fn a_post_with_an_opening_on_the_rim_is_not_full() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = posted(cx);
    assert!(full(&b));
    for seam in [Vec3::X, -Vec3::X, Vec3::Y] {
        for z in [10., 10.4, 13.] {
            let ball = scx_make::sphere(&frame(10., 0., z, seam), mm(0.7), cx)
                .unwrap()
                .body;
            assert!(!full(&cut(&b, &ball, cx)), "ball at {z}, seam {seam:?}");
        }
        let cone = scx_make::cone(&frame(10., 0., -12., seam), [mm(1.2), mm(0.)], mm(25.), cx)
            .unwrap()
            .body;
        assert!(!full(&cut(&b, &cone, cx)), "cone, seam {seam:?}");
    }
    let drill = rod(10., -20., 0.8, 33., cx);
    assert!(!full(&cut(&b, &drill, cx)));
    let slot = block([9.4, -0.5, 9.], [1.2, 1., 1.8], cx);
    assert!(!full(&cut(&b, &slot, cx)));
}

/// What stays below the foot or beside the wall is not in the post.
#[test]
fn what_is_below_or_beside_leaves_a_post_full() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = posted(cx);
    let notch = block([9., -0.5, 4.], [5., 1., 5.], cx);
    assert!(full(&cut(&b, &notch, cx)));
    let cavity = block([-8., -8., -8.], [14., 16., 14.], cx);
    assert!(full(&cut(&b, &cavity, cx)));
    let step = block([-10., -10., 10.], [14., 20., 9.], cx);
    assert!(full(&add(&b, &step, cx)));
    let boss = rod(-4., 10., 2., 4., cx);
    assert!(full(&add(&b, &boss, cx)));
}

/// A long face wholly below the foot is walked to learn that, and each edge of it is paid.
#[test]
fn a_long_face_below_the_foot_is_paid_for() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plain = posted(cx);
    let more = many_sided(-9., 0., 0., cx);
    let long = add(&plain, &more, cx);
    let walk = |b: &Brep| {
        let over = read(b, &mut PlainCx::new().cx(&Document::default()));
        cost(|cx| {
            let mut budget = cx.budget();
            assert!(over.full(b, cx, &mut budget)?);
            Ok(())
        })
    };
    // The end's edges, and each side with its four.
    assert!(walk(&long) >= walk(&plain) + u64::from(6 * SIDES - 10));
}

/// A flat in line with the moved wall, clear of it by its last edge only, is paid edge by edge;
/// and what heals a bore leaves it what is left of one grant.
#[test]
fn a_late_miss_is_paid_from_what_is_left() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let tool = rod(8., 0., 3., 6., cx);
    let ids = [side(&tool)];
    // Its end at x = 11 touches the wall's plane there, 20 mm aside.
    let stock = many_sided(11., 25., 3., cx);
    let miss = |cx: &mut Cx<'_>| internal_contact(&tool, &stock, &ids, Vec3::ZERO, false, cx);
    assert!(!miss(cx).unwrap());
    let contact = cost(miss);
    // Every face, and every edge of the one end.
    assert!(contact >= u64::from(2 * SIDES));

    let plate = add(
        &block([-10.; 3], [20.; 3], cx),
        &many_sided(11., 13., 3., cx),
        cx,
    );
    let drill = rod(0., -20., 3., 40., cx);
    let bored = cut(&plate, &drill, cx).compact().0;
    let ids = [side(&bored)];
    // Closing a plain bore costs nothing by itself.
    let heal = |cx: &mut Cx<'_>| {
        let mut budget = cx.budget();
        for _ in 0..50 {
            super::super::tick(cx, &mut budget)?;
        }
        scx_local::delete_picks_alone(&bored, &ids, cx).map_err(OffsetError::Local)
    };
    let healed: Done<_> = heal(cx).unwrap();
    let v = Vec3::X * 8.;
    let contact = cost(|cx| internal_contact(&bored, &healed.body, &ids, v, false, cx));
    let healing = cost(heal);
    assert!(healing >= 50);
    let both = cost(|cx| untouched(&bored, &ids, v, cx, heal));
    assert!(contact >= u64::from(2 * SIDES));
    assert!(both >= healing + contact, "{both}");
}
