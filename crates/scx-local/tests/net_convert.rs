// Written for solidcorex. Apache-2.0.
//! Faces put on NURBS surfaces ([`convert_faces`], PF11032; the pin's ops
//! `surface_cvs::convert_faces` and its `convert_tests`): a face with a net of its own is that
//! net's whole box after, so the net reads and an edit takes it; every edge and vertex stays; the
//! volumes are the closed forms'.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use crate::common::{doc, mm, plain, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    FaceConverted, LocalCause, LocalError, LocalRefusal, NetUnsupported, NurbsForm, convert_faces,
    face_net, move_face_cvs, surface_net,
};
use scx_make::{EditableUnsupported, Span};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Flaw, Plane, Surface};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The outline `segs`, with `holes`, extruded along z from 0 to `h`.
fn extrude(
    segs: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let region = Region::new(segs, holes, doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(h));
    scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap()
}

fn polygon(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|k| {
            let (a, b) = (pts[k], pts[(k + 1) % pts.len()]);
            Segment::line(p(a.0, a.1), p(b.0, b.1))
        })
        .collect()
}

/// The sector of radius 5 about the origin from the angle `from` to `to` (degrees).
fn sector(from: f64, to: f64) -> Vec<Segment> {
    let at = |d: f64| {
        if d == 90.0 {
            p(0.0, 5.0)
        } else {
            let a = d.to_radians();
            p(5.0 * fmath::cos(a), 5.0 * fmath::sin(a))
        }
    };
    let o = p(0.0, 0.0);
    vec![
        Segment::line(o, at(from)),
        Segment::arc(o, at(from), at(to), Sense::Forward),
        Segment::line(at(to), o),
    ]
}

fn full(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
}

fn faces_of(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// `faces` of `b` converted, and held to what a conversion promises: each face asked for reported
/// once, in order; every edge of `b` with the curve, interval, ends and accuracy it had, used by the
/// same faces, and every vertex where it was; one collapsed edge more for each three-sided plane;
/// faces not asked for on their surfaces; the volume `b`'s; the full check clean. A face on its own
/// net has the net `face_net` read before, untrimmed; any other reads as trimmed.
fn converted(b: &Brep, faces: &[FaceId]) -> (Brep, Vec<NurbsForm>) {
    let before: Vec<_> = faces
        .iter()
        .map(|&f| with_cx(|cx| face_net(b, f, cx)))
        .collect();
    let made = with_cx(|cx| convert_faces(b, faces, cx).unwrap());
    let r = made.done.body;
    assert_eq!(made.faces.iter().map(|c| c.face).collect::<Vec<_>>(), faces);
    full(&r);
    let (was, now) = (vol(b), vol(&r));
    assert!((now - was).abs() <= 1e-11 * was, "{now} vs {was}");
    let mut poles = 0;
    for (c, net) in made.faces.iter().zip(before) {
        let read = surface_net(&r, c.face, 1 << 16).unwrap();
        match c.form {
            NurbsForm::Net => {
                let net = net.unwrap();
                assert_eq!(read.edit_refusal(), None);
                assert_eq!(read.surface.points(), net.surface.points());
                assert_eq!(read.surface.weights(), net.surface.weights());
                let after = with_cx(|cx| face_net(&r, c.face, cx).unwrap());
                let kept = |s: &[(scx_brep::EdgeId, scx_nurbs_surface::Boundary)]| {
                    s.iter()
                        .copied()
                        .filter(|&(e, _)| b.edge(e).is_some())
                        .collect::<Vec<_>>()
                };
                assert_eq!(kept(&after.sides), net.sides);
                poles += after.sides.len() - net.sides.len();
            }
            NurbsForm::Trimmed(_) => assert!(read.trimmed.is_some()),
            NurbsForm::Already => {}
        }
    }
    assert_eq!(r.edges().len(), b.edges().len() + poles);
    assert_eq!(r.faces().len(), b.faces().len());
    assert_eq!(r.vertices().len(), b.vertices().len());
    for e in b.edges() {
        let k = r.edge(e.id()).unwrap();
        assert_eq!((k.shape(), k.ends()), (e.shape(), e.ends()));
        assert_eq!(k.accuracy(), e.accuracy());
        let by = |e: scx_brep::Edge<'_>| e.uses().map(|u| u.face().id()).collect::<Vec<_>>();
        assert_eq!(by(k), by(e));
    }
    for v in b.vertices() {
        assert_eq!(r.vertex(v.id()).unwrap().point(), v.point());
    }
    for f in b.faces().filter(|f| !faces.contains(&f.id())) {
        assert_eq!(r.face(f.id()).unwrap().surface(), f.surface());
    }
    (r, made.faces.into_iter().map(|c| c.form).collect())
}

/// The index of the net point of face `f` at `at` (to 1e-12 in each coordinate).
fn index_at(b: &Brep, f: FaceId, at: [f64; 3]) -> (usize, usize) {
    let net = with_cx(|cx| face_net(b, f, cx).unwrap());
    let pts = net.surface.points();
    (0..pts.nrows())
        .flat_map(|i| (0..pts.ncols()).map(move |j| (i, j)))
        .find(|&(i, j)| {
            let q = pts.get(i, j).unwrap();
            (0..3).all(|k| (q[k] - at[k]).abs() <= 1e-12)
        })
        .unwrap_or_else(|| panic!("no net point at {at:?}"))
}

fn moved(b: &Brep, f: FaceId, from: [f64; 3], to: [f64; 3]) -> Brep {
    let c = index_at(b, f, from);
    with_cx(|cx| move_face_cvs(b, f, &[(c, to)], cx).unwrap()).body
}

/// A 2 by 3 by 4 box, at the origin and off it: its top alone, then every face, on their nets. The
/// top's corner raised 1 after either gives the volume it gives on the box: `24 + 6 / 4 = 25.5`. A
/// second conversion changes nothing.
#[test]
fn a_boxs_faces_are_their_whole_nets_and_take_an_edit() {
    for (x, y) in [(0.0, 0.0), (0.3, 0.1)] {
        let m = extrude(
            polygon(&[(x, y), (x + 2.0, y), (x + 2.0, y + 3.0), (x, y + 3.0)]),
            vec![],
            4.0,
        );
        for faces in [vec![m.faces.end], faces_of(&m.body)] {
            let (r, forms) = converted(&m.body, &faces);
            assert!(forms.iter().all(|f| *f == NurbsForm::Net), "{forms:?}");
            let up = moved(&r, m.faces.end, [x, y, 4.0], [x, y, 5.0]);
            full(&up);
            assert!((vol(&up) - 25.5).abs() < 1e-10, "{}", vol(&up));
            let (_, again) = converted(&r, &faces);
            assert!(again.iter().all(|f| *f == NurbsForm::Already));
        }
    }
}

/// A prism on the triangle (0, 0), (4, 0), (0, 3), 4 tall: its ends' nets have one side drawn to
/// a point, one edge more each. Each corner of the top raised 1 after, the top stays flat over a
/// third of the rise: `24 + 6 / 3 = 26`.
#[test]
fn a_triangles_net_is_whole_with_a_side_drawn_to_a_point() {
    let m = extrude(polygon(&[(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)]), vec![], 4.0);
    for faces in [vec![m.faces.end], faces_of(&m.body)] {
        let (r, forms) = converted(&m.body, &faces);
        assert!(forms.iter().all(|f| *f == NurbsForm::Net), "{forms:?}");
        for (x, y) in [(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)] {
            let up = moved(&r, m.faces.end, [x, y, 4.0], [x, y, 5.0]);
            full(&up);
            assert!((vol(&up) - 26.0).abs() < 1e-10, "{}", vol(&up));
        }
    }
}

/// A cylinder (radius 5, height 10): its wall is its form's whole box; its caps, circles of one
/// edge, have no net and stay trimmed on their planes' images. Three points of the bottom rim moved
/// 1 along y after give the pin's volume of the same edit on the cylinder, 824.668071567320908
/// (`net_edit.rs`, where it is held to the ruled solid's).
#[test]
fn a_whole_cylinders_wall_is_its_whole_net() {
    let m =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = m.faces.wall;
    let caps = [m.faces.top, m.faces.bottom];
    let (r, forms) = converted(&m.body, &[wall, caps[0], caps[1]]);
    let round = |face| {
        let why = EditableUnsupported::Sides { count: 1 };
        NurbsForm::Trimmed(NetUnsupported::Editable { face, why })
    };
    assert_eq!(forms, [NurbsForm::Net, round(caps[0]), round(caps[1])]);

    let (r1, _) = converted(&m.body, &[wall]);
    let moves = [(5.0, 5.0), (0.0, 5.0), (-5.0, 5.0)]
        .map(|(x, y)| (index_at(&r1, wall, [x, y, 0.0]), [x, y + 1.0, 0.0]));
    let up = with_cx(|cx| move_face_cvs(&r1, wall, &moves, cx).unwrap()).body;
    full(&up);
    let pin = 824.668_071_567_320_9;
    assert!((vol(&up) - pin).abs() < 1e-9 * pin, "{} vs {pin}", vol(&up));
    // With the caps on their images too, the moved rim bounds a face that is trimmed: refused.
    let got = with_cx(|cx| move_face_cvs(&r, wall, &moves, cx));
    let neighbour = NetUnsupported::Neighbour {
        face: m.faces.bottom,
    };
    assert!(
        matches!(&got, Err(LocalError::Unsupported(LocalCause::Net(w))) if *w == neighbour),
        "{got:?}"
    );
}

/// The pin's `a_sphere_converts_with_its_poles_and_seam`, `a_torus_converts` and
/// `a_cone_converts_with_and_without_its_apex`: each round face its form's whole box.
#[test]
fn round_faces_with_seams_and_poles_are_their_whole_nets() {
    let run = |b: &Brep, f: FaceId| {
        let (_, forms) = converted(b, &[f]);
        assert_eq!(forms, [NurbsForm::Net]);
    };
    let z = plain();
    let s = scx_make::sphere(&z, mm(5.0), &mut PlainCx::new().cx(&doc())).unwrap();
    run(&s.body, faces_of(&s.body)[0]);
    let t = scx_make::torus(&z, mm(10.0), mm(2.0), &mut PlainCx::new().cx(&doc())).unwrap();
    run(&t.body, faces_of(&t.body)[0]);
    for top in [5.0, 0.0] {
        let c = scx_make::cone(
            &z,
            [mm(10.0), mm(top)],
            mm(10.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        run(&c.body, c.faces.wall);
    }
}

/// A quarter disc (radius 5) extruded 1 high: its ends' nets take the arc as a side, in the
/// arc's own angle, so the arc stays the circle its cylinder's wall has too. The top's pole raised 1
/// after makes the top a quarter cone: `25 pi / 4 (1 + 1 / 3) = 25 pi / 3`. The same edit of the
/// disc's plane face is refused, its arc's wall being a cylinder (`net_edit_plane.rs`).
/// solidcore gives 23.942851100432012 for "the centre raised 1" on another net: its loop starts at
/// (0, 5), so that corner is the one drawn to a point, and the centre is an ordinary corner.
#[test]
fn an_arc_is_a_side_of_its_faces_net_and_stays_a_circle() {
    let m = extrude(sector(0.0, 90.0), vec![], 1.0);
    let faces = faces_of(&m.body);
    let (r, forms) = converted(&m.body, &faces);
    assert!(forms.iter().all(|f| *f == NurbsForm::Net), "{forms:?}");
    let (r1, _) = converted(&m.body, &[m.faces.end]);
    for b in [r, r1] {
        let up = moved(&b, m.faces.end, [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]);
        full(&up);
        let truth = 25.0 * PI / 3.0;
        assert!((vol(&up) - truth).abs() < 1e-11 * truth, "{}", vol(&up));
    }
}

/// A sector from 30 to 150 degrees: its arc crosses a quarter of its circle, where the net's side
/// changes pace, so the ends keep their trims, naming the arc, and the walls are their nets.
#[test]
fn an_arc_off_its_sides_pace_leaves_its_face_trimmed() {
    let m = extrude(sector(30.0, 150.0), vec![], 1.0);
    let faces = [m.faces.end, m.faces.walls[0][0], m.faces.walls[0][1]];
    let (_, forms) = converted(&m.body, &faces);
    let NurbsForm::Trimmed(NetUnsupported::Trimmed { face, edge }) = forms[0] else {
        panic!("{:?}", forms[0]);
    };
    assert_eq!(face, m.faces.end);
    let shape = m.body.edge(edge).unwrap().shape();
    assert!(
        matches!(
            shape,
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(_),
                ..
            }
        ),
        "{shape:?}"
    );
    assert_eq!(forms[1..], [NurbsForm::Net; 2]);
}

/// A plane of five edges, one with a hole and a dart whose spline folds keep their trims, each
/// saying why, on bodies whose walls are their nets.
#[test]
fn planes_with_no_net_stay_trimmed_and_say_why() {
    let five = [(0.0, 0.0), (4.0, 0.0), (5.0, 3.0), (2.0, 5.0), (-1.0, 3.0)];
    let square = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
    let dart = [(0.0, 0.0), (4.0, 0.0), (1.0, 1.0), (0.0, 4.0)];
    let ring = Segment::circle_seamed_at(p(5.0, 5.0), 2.0, p(7.0, 5.0), Sense::Forward).unwrap();
    for (m, why) in [
        (
            extrude(polygon(&five), vec![], 1.0),
            EditableUnsupported::Sides { count: 5 },
        ),
        (
            extrude(polygon(&square), vec![vec![ring]], 3.0),
            EditableUnsupported::Holes,
        ),
        (
            extrude(polygon(&dart), vec![], 1.0),
            EditableUnsupported::Folds,
        ),
    ] {
        let faces = faces_of(&m.body);
        let (_, forms) = converted(&m.body, &faces);
        for (face, form) in faces.into_iter().zip(forms) {
            let want = if [m.faces.start, m.faces.end].contains(&face) {
                NurbsForm::Trimmed(NetUnsupported::Editable { face, why })
            } else {
                NurbsForm::Net
            };
            assert_eq!(form, want);
        }
    }
}

/// A plane off its edges by a quarter of the resolution, as an import may write it: the pin's
/// `a_plane_whose_edges_lie_off_it_stays_where_it_was`. Each face of a 10 mm cube is on its net,
/// the net's points on the moved plane, not on the edges.
#[test]
fn a_plane_off_its_edges_stays_where_it_was() {
    let cube = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
    let m = extrude(cube, vec![], 10.0);
    let off = 0.25 * doc().resolution().zone().mm();
    let mut d = m.body.edit();
    let up = Frame::new(
        Point3::new(0.0, 0.0, 10.0 + off),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    d.face_mut(m.faces.end).unwrap().surface = Surface::Plane(Plane::new(up));
    let b = d.finish(&doc()).unwrap().0;
    let made = with_cx(|cx| convert_faces(&b, &[m.faces.end], cx).unwrap());
    let face = m.faces.end;
    let want = FaceConverted {
        face,
        form: NurbsForm::Net,
        basis: None,
    };
    assert_eq!(made.faces, [want]);
    full(&made.done.body);
    let read = surface_net(&made.done.body, face, 4).unwrap();
    assert_eq!(read.trimmed, None);
    for i in 0..2 {
        for j in 0..2 {
            assert_eq!(read.surface.points().get(i, j).unwrap()[2], 10.0 + off);
        }
    }
}

/// The pin's `a_body_with_a_converted_flat_face_takes_the_next_operation`: a prism 8 tall drilled
/// through (radius 1), with its top converted and with every face. The outlines: a 20 by 10
/// trapezoid (150 mm²); a triangle (100); a 15 by 10 plate with a half circle of radius 5 on its
/// right (`150 + 25 pi / 2`) and the slot with one on both ends (`150 + 25 pi`), whose nets have no
/// normal where an arc runs on smoothly from a side: those ends keep their trims and name the flaw.
#[test]
fn a_body_with_a_converted_flat_face_is_drilled() {
    let half = |x: f64, a: f64, b: f64| Segment::arc(p(x, 5.0), p(x, a), p(x, b), Sense::Forward);
    let line = |a: (f64, f64), b: (f64, f64)| Segment::line(p(a.0, a.1), p(b.0, b.1));
    let (bottom, top) = (
        line((0.0, 0.0), (15.0, 0.0)),
        line((15.0, 10.0), (0.0, 10.0)),
    );
    for (what, segs, area) in [
        (
            "trapezoid",
            polygon(&[(0.0, 0.0), (20.0, 0.0), (15.0, 10.0), (5.0, 10.0)]),
            150.0,
        ),
        (
            "triangle",
            polygon(&[(0.0, 0.0), (20.0, 0.0), (10.0, 10.0)]),
            100.0,
        ),
        (
            "round end",
            vec![
                bottom,
                half(15.0, 0.0, 10.0),
                top,
                line((0.0, 10.0), (0.0, 0.0)),
            ],
            150.0 + 12.5 * PI,
        ),
        (
            "slot",
            vec![bottom, half(15.0, 0.0, 10.0), top, half(0.0, 10.0, 0.0)],
            150.0 + 25.0 * PI,
        ),
    ] {
        let m = extrude(segs, vec![], 8.0);
        let at = Frame::new(
            Point3::new(9.0, 4.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let drill =
            scx_make::cylinder(&at, mm(1.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
        for faces in [vec![m.faces.end], faces_of(&m.body)] {
            let (r, forms) = converted(&m.body, &faces);
            let smooth = matches!(what, "round end" | "slot");
            for (f, form) in faces.iter().zip(&forms) {
                let end = [m.faces.start, m.faces.end].contains(f);
                let flat = matches!(
                    form,
                    NurbsForm::Trimmed(NetUnsupported::Flaw {
                        flaw: Flaw::FlatCorner { .. },
                        ..
                    })
                );
                assert_eq!(flat, end && smooth, "{what}: {form:?}");
                assert!(flat || *form == NurbsForm::Net, "{what}: {form:?}");
            }
            let cut = with_cx(|cx| {
                boolean(&r, &drill.body, BooleanOp::Subtract, cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .body
            });
            full(&cut);
            let truth = 8.0 * (area - PI);
            let got = vol(&cut);
            assert!(
                (got - truth).abs() < 1e-9 * truth,
                "{what}: {got} vs {truth}"
            );
        }
    }
}

/// No faces, a face the body does not hold (with one it does), and a face asked for twice.
#[test]
fn a_conversion_names_what_it_was_asked_wrongly() {
    let square = polygon(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
    let m = extrude(square, vec![], 1.0);
    let ask = |faces: &[FaceId]| with_cx(|cx| convert_faces(&m.body, faces, cx));
    assert!(matches!(
        ask(&[]),
        Err(LocalError::Refused(LocalRefusal::NoFaces))
    ));
    let none = FaceId::from_raw(u32::MAX);
    assert!(matches!(
        ask(&[m.faces.end, none]),
        Err(LocalError::Refused(LocalRefusal::NoFace(f))) if f == none
    ));
    let twice = ask(&[m.faces.end, m.faces.start, m.faces.end]).unwrap();
    let asked: Vec<_> = twice.faces.iter().map(|c| c.face).collect();
    assert_eq!(asked, [m.faces.end, m.faces.start]);
}
