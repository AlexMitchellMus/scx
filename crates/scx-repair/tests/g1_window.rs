// Written for solidcorex. Apache-2.0.
//! Row PF1792: a G1 patch of a loop standing as a height field over its plane takes the
//! matched fill with its tangent rows, so it meets the faces round it within the pin's angle
//! (SolidCraft's `fill::general_tests::a_five_sided_window_fills_g1`, the pin's
//! `a_five_sided_window_fills_g1_and_through_a_point`: under 0.1 degree along the rim). The
//! body is SolidCraft's: a cylinder r 10, z 0 to 40, with a pentagonal window cut through its
//! wall, taken as its wall and ends (a sheet open at the window).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{G1_ANGLE, Tangency};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_repair::{Continuity, Fill, patch_loop};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn window() -> Brep {
    let text = include_str!("data/five_sided_window.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The edge passing nearest `at`.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=200)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 200.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The window's five rim edges, by SolidCraft's picks.
fn rim(b: &Brep) -> Vec<EdgeId> {
    [
        [9.999730275845472, -0.07344664961346772, 15.14645142638505],
        [8.861947475446549, 4.633129281859787, 18.5472334442747],
        [8.8426524929319, -4.66984977159279, 18.670736985635696],
        [9.525006817792004, 3.0453645300712124, 23.783819574483964],
        [9.559961323120111, -2.9337926819132196, 23.87079673696072],
    ]
    .iter()
    .map(|p| edge_near(b, Point3::new(p[0], p[1], p[2])))
    .collect()
}

/// Asked G1, the window takes the matched fill on a 20 x 20 grid (SD142): one face, its normal within the pin's 0.1
/// degree of the wall's at the stations, every join proved within [`G1_ANGLE`], and the
/// body closes to a solid holding about the whole cylinder.
#[test]
fn a_five_sided_window_patched_g1_meets_the_wall_within_a_tenth_of_a_degree() {
    let open = window();
    let edges = rim(&open);
    let p = with_cx(|cx| patch_loop(&open, &edges, Continuity::G1, &[], 0.0, cx)).unwrap();
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Matched, 1), "{h:?}");
    let m = h.matched.unwrap();
    assert!(m.angle < 0.1f64.to_radians(), "{m:?}");
    assert!(m.curvature_tol.is_infinite(), "G1 asks no curvature: {m:?}");
    // SD142: the grid is sized by how far the last fell short (16 spans just short in
    // deviation), not doubled to 32 as the pin's G2 grids are.
    assert_eq!(m.spans, [20, 20], "{m:?}");
    assert_eq!(h.joins.len(), 5, "{:?}", h.joins);
    for j in &h.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{j:?}"
        );
    }
    let s = &p.done.body;
    let class = with_cx(|cx| scx_check::check(s, cx, Scope::Import).unwrap().class);
    assert_eq!(class, scx_check::Class::Solid);
    let v = scx_mass::volume(
        s,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // The window (about 60 mm^2 of the wall) takes a surface G1 to the wall round it, not
    // the wall itself: the volume is the cylinder's within a few hundredths of a mm over it.
    let cylinder = core::f64::consts::PI * 100.0 * 40.0;
    eprintln!("g1 window: {m:?}, volume {v} (cylinder {cylinder})");
    assert!((v - cylinder).abs() < 3.0, "{v} against {cylinder}");
}

/// The pin's `a_five_sided_window_fills_g1_and_through_a_point`, its second half (row
/// PF1797): through a point half a millimetre out from the wall in the window's middle, at
/// G0 and at G1, the body closes to a solid holding more than the cylinder. At G1 the
/// matched fill passes within its tolerance of the point. At G0 the pin's general fill takes
/// it (row PF1849): five patches about a centre, the pin's volume 12592.1030332365 mm^3
/// (303f928276), through the point within 9.19e-6; the pin's held form of each ellipse
/// edge (its arc in one rational quadratic span) and spokes leaving the halves' middles at
/// their weight are what keep the patches from folding here.
#[test]
fn a_five_sided_window_patched_through_a_point_at_g0_and_g1() {
    let open = window();
    let edges = rim(&open);
    let point = [Point3::new(10.5, 0.0, 20.0)];
    let cylinder = core::f64::consts::PI * 100.0 * 40.0;
    for g in [Continuity::G0, Continuity::G1] {
        let p = with_cx(|cx| patch_loop(&open, &edges, g, &point, 0.0, cx)).unwrap();
        let h = &p.holes[0];
        if g == Continuity::G0 {
            assert_eq!((h.fill, h.faces.len()), (Fill::Iso, 5), "{h:?}");
        } else {
            assert_eq!((h.fill, h.faces.len()), (Fill::Matched, 1), "{h:?}");
            let m = h.matched.unwrap();
            assert!(m.points <= m.tol && m.deviation <= m.tol, "{m:?}");
            assert!(m.angle < 0.1f64.to_radians(), "{m:?}");
        }
        let s = &p.done.body;
        let class = with_cx(|cx| scx_check::check(s, cx, Scope::Import).unwrap().class);
        assert_eq!(class, scx_check::Class::Solid, "{g:?}");
        let v = scx_mass::volume(
            s,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        eprintln!("window through a point {g:?}: volume {v} (cylinder {cylinder})");
        assert!(v > cylinder, "{g:?}: {v} against {cylinder}");
        if g == Continuity::G0 {
            // 4.4e-5 of the volume short of the pin's (0.56 mm^3 over the window). The point
            // sits by the centre the five patches share. The pin holds it at a foot on the
            // edge of the patch of its nearest grid sample, 9.19e-6 off. Here it is held at
            // its nearest foot, 8.8e-6 off, inside the next patch. So each round's point row
            // differs, though both fills pass the point
            // (bug:fill-point-foot-on-first-grid-patch, row PF2022).
            assert!((v - 12_592.103_033_236_5).abs() <= 5e-5 * v, "{v}");
        }
    }
}
