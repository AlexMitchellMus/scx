// Written for solidcorex. Apache-2.0.
//! SH6: a bead on a flat panel, judged against its section's closed forms: its footprint, its
//! crown, its flanks' angle, its 26 faces, and every crease's cubic pieces on both of the
//! surfaces it joins within the bound they are proved within.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_4;

use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_sheetmetal::{
    Bead, BeadEnd, BeadFrom, BeadPart, BeadPiece, BeadRefusal, BeadSection, BeadShape, CREASE_TOL,
    CentreSide, FormEdge, FormFace, FormSurface, PanelId, Skin, bead_flank_angle, bead_footprint,
};

const T: f64 = 1.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A bead 2 deep and 10 wide (45°, R 1 at the base and the crown, ramps 6 long) from `a` to `b`.
fn bead(a: Point2, b: Point2, from: BeadFrom) -> Bead {
    Bead {
        panel: PanelId::new(0),
        start: a,
        end: b,
        from,
        section: BeadSection {
            depth: 2.0,
            width: 10.0,
            angle: FRAC_PI_4,
            base_radius: 1.0,
            crown_radius: 1.0,
            end_length: 6.0,
        },
    }
}

/// Along +y at x = 50, from y 40 to 360.
fn along_y(from: BeadFrom) -> Bead {
    bead(p(50.0, 40.0), p(50.0, 360.0), from)
}

fn half(a: f64) -> f64 {
    fmath::tan(a / 2.0)
}

/// The footprint is the width at the virtual sharps plus a base bend's setback either side, and
/// runs a base bend's setback along the ramps past each end (pin `bead_tests.rs:73`).
#[test]
fn the_footprint_is_the_width_and_the_centreline_and_the_base_bends_setbacks() {
    let fp = bead_footprint(&along_y(BeadFrom::Near), T).unwrap();
    let xf = 5.0 + half(FRAC_PI_4);
    let sq = half(fmath::atan(2.0 / 6.0));
    let xs: Vec<f64> = fp.iter().map(|q| q.x).collect();
    let ys: Vec<f64> = fp.iter().map(|q| q.y).collect();
    let (x0, x1) = (
        xs.iter().copied().fold(f64::MAX, f64::min),
        xs.iter().copied().fold(f64::MIN, f64::max),
    );
    let (y0, y1) = (
        ys.iter().copied().fold(f64::MAX, f64::min),
        ys.iter().copied().fold(f64::MIN, f64::max),
    );
    assert!(
        (x1 - x0 - 2.0 * xf).abs() < 1e-12 && ((x0 + x1) / 2.0 - 50.0).abs() < 1e-12,
        "{fp:?}"
    );
    assert!(
        (y0 - (40.0 - sq)).abs() < 1e-12 && (y1 - (360.0 + sq)).abs() < 1e-12,
        "{fp:?}"
    );
    // Counter-clockwise.
    let area: f64 = fp
        .iter()
        .zip(fp.iter().cycle().skip(1))
        .map(|(a, b)| a.x * b.y - b.x * a.y)
        .sum();
    assert!(area > 0.0, "{fp:?}");
}

/// The crown is the width less the flanks' and the crown bends' run either side, and the
/// centreline less the ramps'.
#[test]
fn the_crown_is_the_width_and_length_the_bends_leave() {
    let shape = BeadShape::new(&along_y(BeadFrom::Near), T).unwrap();
    let ro = 1.0 + T;
    let width = 10.0 - 2.0 * (2.0 / fmath::tan(FRAC_PI_4) + ro * half(FRAC_PI_4));
    let beta = fmath::atan(2.0 / 6.0);
    let length = 320.0 - 2.0 * (6.0 + ro * half(beta));
    let crown = shape.crown();
    assert!((crown.width - width).abs() < 1e-12, "{crown:?}");
    assert!((crown.length - length).abs() < 1e-12, "{crown:?}");
}

/// The flanks' angle that leaves a crown is the one whose run across, (width − crown) / 2, the
/// depth rises over; a crown no narrower than the width is refused (pin `bead_tests.rs:383`).
#[test]
fn the_flank_angle_leaves_the_crown_asked_for() {
    assert!((bead_flank_angle(2.0, 10.0, 6.0).unwrap() - FRAC_PI_4).abs() < 1e-12);
    assert!(matches!(
        bead_flank_angle(2.0, 10.0, 10.0),
        Err(BeadRefusal::CrownWidth { .. })
    ));
    assert!(matches!(
        bead_flank_angle(2.0, 10.0, -1.0),
        Err(BeadRefusal::CrownWidth { .. })
    ));
    assert_eq!(
        bead_flank_angle(f64::NAN, 10.0, 6.0),
        Err(BeadRefusal::NotFinite)
    );
}

/// What does not fit is refused, with what would.
#[test]
fn sections_that_do_not_fit_are_refused() {
    let with = |f: &dyn Fn(&mut BeadSection)| {
        let mut b = along_y(BeadFrom::Near);
        f(&mut b.section);
        bead_footprint(&b, T)
    };
    assert!(
        matches!(with(&|s| s.depth = 0.5), Err(BeadRefusal::ShallowFlanks { min_depth, .. }) if min_depth > 0.5)
    );
    assert!(
        matches!(with(&|s| s.width = 3.0), Err(BeadRefusal::NoCrown { min_width, .. }) if min_width > 3.0)
    );
    assert!(matches!(
        with(&|s| s.angle = 0.0),
        Err(BeadRefusal::Angle { .. })
    ));
    assert!(matches!(
        with(&|s| s.base_radius = 0.0),
        Err(BeadRefusal::Radius)
    ));
    assert!(matches!(
        with(&|s| {
            s.base_radius = 1e-3;
            s.crown_radius = 1e-3;
            s.angle = 0.01;
        }),
        Err(BeadRefusal::GentleBend { rise }) if rise < 1e-6
    ));
    assert!(matches!(
        with(&|s| s.crown_radius = 1e-10),
        Err(BeadRefusal::Radius)
    ));
    assert!(matches!(
        with(&|s| s.depth = f64::NAN),
        Err(BeadRefusal::NotFinite)
    ));
    let short = bead(p(50.0, 40.0), p(50.0, 50.0), BeadFrom::Near);
    assert!(
        matches!(bead_footprint(&short, T), Err(BeadRefusal::TooShort { length, min_length }) if (length - 10.0).abs() < 1e-12 && min_length > 10.0)
    );
    let none = bead(p(50.0, 40.0), p(50.0, 40.0), BeadFrom::Near);
    assert_eq!(bead_footprint(&none, T), Err(BeadRefusal::NoLength));
}

fn find(faces: &[FormFace], part: BeadPart, skin: Skin) -> &FormFace {
    faces
        .iter()
        .find(|f| f.part == part && f.skin == skin)
        .unwrap()
}

/// A bead has 26 faces, each a part of its own: the crown, three pieces on either side and three
/// on either ramp, on each skin. The crown stands the depth out of the face the bead stands out
/// of (the raised skin's) and a thickness less (the under skin's); each side and end is where
/// its name says; every way out leaves the material.
#[test]
fn a_bead_has_its_26_faces_where_their_parts_say() {
    for from in [BeadFrom::Near, BeadFrom::Far] {
        let shape = BeadShape::new(&along_y(from), T).unwrap();
        let (faces, _) = shape.faces().unwrap();
        assert_eq!(faces.len(), 26, "{from:?}");
        for (i, f) in faces.iter().enumerate() {
            assert!(
                faces
                    .iter()
                    .skip(i + 1)
                    .all(|g| (g.part, g.skin) != (f.part, f.skin)),
                "{from:?}: {:?} twice",
                f.part
            );
        }
        // Depth runs into the material from the surface; the face it stands out of, and the way
        // out of the material from it, in depth.
        let (face, out) = match from {
            BeadFrom::Near => (0.0, -1.0),
            BeadFrom::Far => (T, 1.0),
        };
        let crown = |skin| find(&faces, BeadPart::Crown, skin).point.z;
        assert!(((crown(Skin::Raised) - face) * out - 2.0).abs() < 1e-12);
        assert!(((crown(Skin::Under) - face) * out - 1.0).abs() < 1e-12);
        assert!((find(&faces, BeadPart::Crown, Skin::Raised).out.z * out - 1.0).abs() < 1e-12);
        assert!((find(&faces, BeadPart::Crown, Skin::Under).out.z * out + 1.0).abs() < 1e-12);
        for skin in [Skin::Raised, Skin::Under] {
            for piece in [BeadPiece::BaseBend, BeadPiece::Slope, BeadPiece::CrownBend] {
                // Along +y the centreline's left is −x.
                let l = find(
                    &faces,
                    BeadPart::Across {
                        side: CentreSide::Left,
                        piece,
                    },
                    skin,
                );
                let r = find(
                    &faces,
                    BeadPart::Across {
                        side: CentreSide::Right,
                        piece,
                    },
                    skin,
                );
                assert!(l.point.x < 50.0 && r.point.x > 50.0, "{from:?} {piece:?}");
                let s = find(
                    &faces,
                    BeadPart::Along {
                        end: BeadEnd::Start,
                        piece,
                    },
                    skin,
                );
                let e = find(
                    &faces,
                    BeadPart::Along {
                        end: BeadEnd::End,
                        piece,
                    },
                    skin,
                );
                assert!(s.point.y < 200.0 && e.point.y > 200.0, "{from:?} {piece:?}");
            }
        }
    }
}

/// The raised skin's left base bend is the cylinder of radius R about the line a base radius
/// out of the face, at the footprint's left edge: x = 50 − xf.
#[test]
fn a_bend_lies_on_its_closed_form_cylinder() {
    let shape = BeadShape::new(&along_y(BeadFrom::Near), T).unwrap();
    let (faces, _) = shape.faces().unwrap();
    let f = find(
        &faces,
        BeadPart::Across {
            side: CentreSide::Left,
            piece: BeadPiece::BaseBend,
        },
        Skin::Raised,
    );
    let FormSurface::Cylinder {
        origin,
        axis,
        radius,
    } = f.surface
    else {
        panic!("{:?}", f.surface)
    };
    let xf = 5.0 + half(FRAC_PI_4);
    assert_eq!(radius, 1.0);
    assert!((origin.x - (50.0 - xf)).abs() < 1e-12 && (origin.z + 1.0).abs() < 1e-12);
    assert!(axis.x.abs() < 1e-15 && (axis.y.abs() - 1.0).abs() < 1e-15 && axis.z == 0.0);
}

/// The cubic Bézier at `u` of four control points.
fn bezier(c: &[Point3], u: f64) -> Point3 {
    let v = 1.0 - u;
    let w = [v * v * v, 3.0 * v * v * u, 3.0 * v * u * u, u * u * u];
    let s = c
        .iter()
        .zip(w)
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, (p, w)| s + p.to_vec() * w);
    s.to_point()
}

/// How far `q` lies from a face's surface: its cylinder, or the plane of its straight edges.
fn off_surface(f: &FormFace, q: Point3) -> f64 {
    match f.surface {
        FormSurface::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let d = q - origin;
            let along = axis * d.dot(axis);
            ((d - along).length() - radius).abs()
        }
        FormSurface::Plane => {
            let pts: Vec<Point3> = f
                .edges
                .iter()
                .filter_map(|e| match e {
                    FormEdge::Line { start, end } => Some([*start, *end]),
                    FormEdge::Chain { .. } => None,
                })
                .flatten()
                .collect();
            let n = (pts[1] - pts[0]).cross(pts[2] - pts[0]);
            let n = n / n.length();
            (q - pts[0]).dot(n).abs()
        }
    }
}

/// Every crease is proved within the tolerance, and every point of its cubic pieces lies within
/// that bound of both surfaces it joins (each face's own, at 64 points a piece). Each face's
/// loop closes end to end.
#[test]
fn every_crease_lies_on_both_its_surfaces_within_its_bound() {
    for from in [BeadFrom::Near, BeadFrom::Far] {
        let b = bead(p(30.0, 70.0), p(250.0, 180.0), from);
        let shape = BeadShape::new(&b, T).unwrap();
        let (faces, work) = shape.faces().unwrap();
        assert!(work.pieces > 0);
        let mut chains = 0;
        for f in &faces {
            for (e, next) in f.edges.iter().zip(f.edges.iter().cycle().skip(1)) {
                let end = match e {
                    FormEdge::Line { end, .. } => *end,
                    FormEdge::Chain { ctrl, .. } => *ctrl.last().unwrap(),
                };
                let start = match next {
                    FormEdge::Line { start, .. } => *start,
                    FormEdge::Chain { ctrl, .. } => ctrl[0],
                };
                assert_eq!(end, start, "{from:?} {:?}", f.part);
                let FormEdge::Chain { ctrl, bound } = e else {
                    continue;
                };
                chains += 1;
                assert!(*bound <= CREASE_TOL, "{bound}");
                assert_eq!(ctrl.len() % 3, 1);
                for piece in ctrl.windows(4).step_by(3) {
                    for k in 0..=64 {
                        let q = bezier(piece, f64::from(k) / 64.0);
                        let off = off_surface(f, q);
                        assert!(
                            off <= bound + 1e-12,
                            "{from:?} {:?}: {off} > {bound}",
                            f.part
                        );
                    }
                }
            }
        }
        assert!(chains > 0);
    }
}

/// A bead so large that rounding alone passes the crease tolerance is refused with the bound
/// it reached, not followed past it.
#[test]
fn a_crease_that_cannot_be_proved_is_refused() {
    let b = Bead {
        panel: PanelId::new(0),
        start: p(0.0, 0.0),
        end: p(0.0, 1e6),
        from: BeadFrom::Near,
        section: BeadSection {
            depth: 2000.0,
            width: 6e5,
            angle: 0.01,
            base_radius: 1e7,
            crown_radius: 1e7,
            end_length: 4e5,
        },
    };
    let shape = BeadShape::new(&b, T).unwrap();
    assert!(
        matches!(shape.faces(), Err(BeadRefusal::Crease { off }) if off > CREASE_TOL),
        "{:?}",
        shape.faces().map(|(_, w)| w)
    );
}
