// Written for solidcorex. Apache-2.0.
//! Sizes and sections against trigonometry (row `BL17`'s truth). Between planes every chord
//! and chamfer is a plane face, so the blended body is the input less a prism: its volume
//! is the input's less `½ d1 d2 sin a` times the edge's length, for setbacks `d1`, `d2`
//! across the wedge `a`, and the new face's vertices lie at the setbacks. Each body passes
//! the check as a solid.
//!
//! - a ball's chord of radius `r` is the equal chamfer of `r cot(a/2)`: the same plane;
//! - two distances land at their faces, swapped with the face named;
//! - a distance and an angle land where the triangle of the edge and the feet puts them
//!   (the angle at the first foot read back from the feet, not from the formula);
//! - a chord width `w` sets equal setbacks `w / (2 sin(a/2))`;
//! - a chamfer that folds, an angle too large, a face off the edge and a chamfer with a
//!   round section are refused by name; a corner of chords is routed to row BL17.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerRoute, InsertError, PlanError, Size, SizeError,
    TraceError, blend, classify, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The equilateral prism of side 10 on `z = 0`, 10 high: every vertical edge a 60 degree
/// wedge.
fn prism() -> Brep {
    let doc = Document::default();
    let pts = [[0.0, 0.0], [10.0, 0.0], [5.0, 5.0 * 3.0_f64.sqrt()]];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn prism_volume() -> f64 {
    25.0 * 3.0_f64.sqrt() * 10.0
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The plane face through `q` square to `n`.
fn face_on(body: &Brep, q: Point3, n: Vec3) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(pl) => {
                let z = pl.frame().z().as_vec();
                (z.dot(n).abs() > 1.0 - 1e-9) && (q - pl.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .expect("no plane face there")
        .id()
}

fn chamfer(edges: Vec<EdgeId>, size: Size) -> BlendAsk {
    BlendAsk {
        edges,
        size,
        section: Section::Chord,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The blended body, sound, with its one made face's vertices.
fn chamfered(body: &Brep, ask: BlendAsk) -> (Brep, Vec<Point3>) {
    let got = run(body, &[ask]).unwrap();
    let out = got.done.body;
    sound(&out);
    assert_eq!(got.made.len(), 1);
    let face = out.face(got.made[0].face()).unwrap();
    assert!(matches!(face.surface(), Surface::Plane(_)), "{face:?}");
    let pts = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .collect::<Vec<_>>();
    (out, pts)
}

fn has(pts: &[Point3], q: Point3) {
    assert!(
        pts.iter().any(|x| (*x - q).length() < 1e-9),
        "no vertex at {q:?} in {pts:?}"
    );
}

/// The block's top front edge along x (at `y = 0`, `z = 10`) and its two faces.
fn top_front(body: &Brep) -> (EdgeId, FaceId, FaceId) {
    let e = edge_at(body, p(5.0, 0.0, 10.0));
    let top = face_on(body, p(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0));
    let front = face_on(body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    (e, top, front)
}

#[test]
fn a_balls_chord_is_the_equal_chamfer_of_r_cot_half_the_wedge() {
    // the block's right angle and the prism's 60 degrees
    for r in [0.5, 1.0, 2.0] {
        let body = block();
        let (e, _, _) = top_front(&body);
        let d = r / fmath::tan(0.25 * PI);
        let (round, rp) = chamfered(&body, chamfer(vec![e], Size::Radius(mm(r))));
        let (cham, cp) = chamfered(
            &body,
            chamfer(vec![e], Size::Chamfer(Chamfer::Equal(mm(d)))),
        );
        close(vol(&round), 1000.0 - 0.5 * d * d * 10.0);
        close(vol(&cham), vol(&round));
        for q in [p(0.0, d, 10.0), p(10.0, 0.0, 10.0 - d)] {
            has(&rp, q);
            has(&cp, q);
        }

        let body = prism();
        let e = edge_at(&body, p(0.0, 0.0, 5.0));
        let d = r / fmath::tan(0.5 * FRAC_PI_3);
        let (round, _) = chamfered(&body, chamfer(vec![e], Size::Radius(mm(r))));
        let (cham, cp) = chamfered(
            &body,
            chamfer(vec![e], Size::Chamfer(Chamfer::Equal(mm(d)))),
        );
        let removed = 0.5 * d * d * fmath::sin(FRAC_PI_3) * 10.0;
        close(vol(&round), prism_volume() - removed);
        close(vol(&cham), vol(&round));
        has(&cp, p(d, 0.0, 0.0));
        has(&cp, p(0.5 * d, 0.5 * d * 3.0_f64.sqrt(), 10.0));
    }
}

#[test]
fn two_distances_land_on_their_faces_and_swap_with_the_face_named() {
    let body = block();
    let (e, top, front) = top_front(&body);
    for (a, b) in [(1.0, 2.0), (2.5, 0.75)] {
        let ask = |along| {
            chamfer(
                vec![e],
                Size::Chamfer(Chamfer::Distances {
                    first: mm(a),
                    second: mm(b),
                    along,
                }),
            )
        };
        let (out, pts) = chamfered(&body, ask(top));
        close(vol(&out), 1000.0 - 0.5 * a * b * 10.0);
        has(&pts, p(0.0, a, 10.0));
        has(&pts, p(10.0, 0.0, 10.0 - b));
        let (out, pts) = chamfered(&body, ask(front));
        close(vol(&out), 1000.0 - 0.5 * a * b * 10.0);
        has(&pts, p(0.0, b, 10.0));
        has(&pts, p(10.0, 0.0, 10.0 - a));
    }
    // across 60 degrees, on the prism's edge at the origin
    let body = prism();
    let e = edge_at(&body, p(0.0, 0.0, 5.0));
    let floor = face_on(&body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let (a, b) = (2.0, 3.0);
    let ask = chamfer(
        vec![e],
        Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along: floor,
        }),
    );
    let (out, pts) = chamfered(&body, ask);
    close(
        vol(&out),
        prism_volume() - 0.5 * a * b * fmath::sin(FRAC_PI_3) * 10.0,
    );
    has(&pts, p(a, 0.0, 0.0));
    has(&pts, p(0.5 * b, 0.5 * b * 3.0_f64.sqrt(), 10.0));
}

#[test]
fn a_distance_and_angle_land_where_the_triangle_puts_them() {
    // the wedge, the distance, the angle: on the block's right angle and the prism's 60
    let cases = [
        (FRAC_PI_2, 2.0, PI / 6.0),
        (FRAC_PI_2, 1.5, PI / 3.0),
        (FRAC_PI_3, 2.0, 50.0_f64.to_radians()),
        (FRAC_PI_3, 1.0, FRAC_PI_3),
    ];
    for (wedge, d, angle) in cases {
        let (body, e, along, base) = if wedge == FRAC_PI_2 {
            let body = block();
            let (e, top, _) = top_front(&body);
            (body, e, top, 1000.0)
        } else {
            let body = prism();
            let e = edge_at(&body, p(0.0, 0.0, 5.0));
            let floor = face_on(&body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
            (body, e, floor, prism_volume())
        };
        let ask = chamfer(
            vec![e],
            Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(d),
                angle,
                along,
            }),
        );
        let got = run(&body, &[ask]).unwrap();
        let out = &got.done.body;
        sound(out);
        // the other setback read off the new face's vertices: the one off `along`
        let pts: Vec<Point3> = out.vertices().map(scx_brep::Vertex::point).collect();
        let (foot1, foot2) = if wedge == FRAC_PI_2 {
            has(&pts, p(0.0, d, 10.0));
            let q = pts
                .iter()
                .find(|q| q.y.abs() < 1e-9 && q.x.abs() < 1e-9 && q.z > 1e-6 && q.z < 10.0 - 1e-6)
                .unwrap();
            // in the plane square to the edge: the edge at the origin, `along` first
            ((d, 0.0), (0.0, 10.0 - q.z))
        } else {
            has(&pts, p(d, 0.0, 0.0));
            let q = pts
                .iter()
                .find(|q| q.z.abs() < 1e-9 && q.y > 1e-6 && q.y < 4.0)
                .unwrap();
            ((d, 0.0), (q.x, q.y))
        };
        // the angle at the first foot between the way back to the edge and the chamfer
        let (u, v) = ((-foot1.0, -foot1.1), (foot2.0 - foot1.0, foot2.1 - foot1.1));
        let got_angle = fmath::atan2(u.0 * v.1 - u.1 * v.0, u.0 * v.0 + u.1 * v.1).abs();
        assert!((got_angle - angle).abs() < 1e-9, "{got_angle} != {angle}");
        let d2 = fmath::hypot(foot2.0, foot2.1);
        close(vol(out), base - 0.5 * d * d2 * fmath::sin(wedge) * 10.0);
    }
}

#[test]
fn a_chord_width_sets_equal_setbacks() {
    for w in [1.0, 2.0, 3.0] {
        let body = block();
        let (e, _, _) = top_front(&body);
        let d = w / (2.0 * fmath::sin(0.25 * PI));
        let (out, pts) = chamfered(&body, chamfer(vec![e], Size::ChordWidth(mm(w))));
        close(vol(&out), 1000.0 - 0.5 * d * d * 10.0);
        has(&pts, p(0.0, d, 10.0));
        has(&pts, p(0.0, 0.0, 10.0 - d));
    }
}

/// The trace's refusal of ask 0, by its size cause.
fn size_cause(err: InsertError) -> SizeError {
    match err {
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::Size { cause, .. },
            ..
        }) => cause,
        other => panic!("not a size refusal: {other:?}"),
    }
}

#[test]
fn a_fold_a_wide_angle_and_a_face_off_the_edge_are_refused_by_name() {
    let body = prism();
    let e = edge_at(&body, p(0.0, 0.0, 5.0));
    let floor = face_on(&body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let top = face_on(&body, p(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0));
    // 1 along the floor and 3 up the other face fold at 60 degrees: 1 < 3 cos 60
    let fold = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(3.0),
        along: floor,
    });
    let err = run(&body, &[chamfer(vec![e], fold)]).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused);
    let cause = size_cause(err);
    assert!(matches!(cause, SizeError::Folds { .. }), "{cause:?}");
    assert_eq!(cause.name(), "size_folds");

    let wide = Size::Chamfer(Chamfer::DistanceAngle {
        distance: mm(1.0),
        angle: 2.0 * FRAC_PI_3,
        along: floor,
    });
    let cause = size_cause(run(&body, &[chamfer(vec![e], wide)]).unwrap_err());
    match cause {
        SizeError::AngleTooLarge { room, .. } => assert!((room - 2.0 * FRAC_PI_3).abs() < 1e-9),
        other => panic!("{other:?}"),
    }

    let off = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(1.0),
        along: top,
    });
    let cause = size_cause(run(&body, &[chamfer(vec![e], off)]).unwrap_err());
    assert_eq!(cause, SizeError::NotAlong { edge: e, face: top });

    let round = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Circle,
    };
    let cause = size_cause(run(&body, &[round]).unwrap_err());
    assert_eq!(
        cause,
        SizeError::ChamferNeedsChord {
            section: Section::Circle
        }
    );

    let zero = Size::Chamfer(Chamfer::Equal(mm(0.0)));
    let cause = size_cause(run(&body, &[chamfer(vec![e], zero)]).unwrap_err());
    assert!(matches!(cause, SizeError::NotPositive { .. }), "{cause:?}");
}

#[test]
fn a_corner_of_chords_is_row_bl17_and_a_conic_is_refused() {
    let body = block();
    let corner =
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(&body, q));
    for (edges, kind) in [(corner.to_vec(), "ball"), (corner[..2].to_vec(), "mitre")] {
        for size in [
            Size::Radius(mm(1.0)),
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
        ] {
            let asks = [chamfer(edges.clone(), size)];
            let doc = Document::default();
            let plan = plan(
                &body,
                &asks,
                doc.resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let rows: Vec<_> = plan
                .corners()
                .iter()
                .filter_map(
                    |c| match classify(&body, &plan, &asks, c, &BlendOptions::default()) {
                        CornerRoute::Unsupported { row, .. } => Some(row),
                        _ => None,
                    },
                )
                .collect();
            assert!(rows.contains(&"BL17"), "{kind}: {rows:?}");
            assert!(matches!(
                run(&body, &asks).unwrap_err(),
                InsertError::Corner { .. }
            ));
        }
    }
    let conic = BlendAsk {
        edges: vec![corner[0]],
        size: Size::Radius(mm(1.0)),
        section: Section::Conic(Rho::new(0.5).unwrap()),
    };
    assert_eq!(
        run(&body, &[conic]).unwrap_err(),
        InsertError::Section { ask: 0 }
    );
}

#[test]
fn the_wedge_conversion_inverts_the_setbacks() {
    // the offsets give back the setbacks by the right triangles (module docs of `size`)
    let (e, f, g) = {
        let body = block();
        let (e, top, front) = top_front(&body);
        (e, top, front)
    };
    for wedge in [0.4, FRAC_PI_3, FRAC_PI_2, 2.0, 2.8] {
        for (a, b) in [(1.0, 1.2), (2.0, 1.5), (0.7, 0.8)] {
            let size = Size::Chamfer(Chamfer::Distances {
                first: mm(a),
                second: mm(b),
                along: g,
            });
            let Ok(at) = size.at_wedge(e, [f, g], wedge, Section::Chord) else {
                continue;
            };
            let [r1, r2] = at.offsets;
            let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
            // support 0 is `f`, so the setbacks come back swapped
            close((r2 + r1 * c) / s, b);
            close((r1 + r2 * c) / s, a);
            assert_eq!(at.setbacks, [b, a]);
        }
    }
}
