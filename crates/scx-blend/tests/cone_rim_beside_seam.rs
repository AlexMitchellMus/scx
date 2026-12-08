// Written for solidcorex. Apache-2.0.
//! The pin's SolidCraft #25576 and #27122 cones (`a_cones_rim_rounded_past_a_notch_beside_its_seam_builds_as_turned_elsewhere`,
//! `..._builds_at_radii_past_the_notch_s`; row `PF2218`): a frustum `r 2` at `z = 0` to
//! `r 1` at `z = 3`, its seam the ruling at `+x`; a notch `r 0.12` from `z = 2` up through
//! the top's rim, its axis at `(0.99281, 0.11973)`, its circle from `0.6131` rad as SolidCraft
//! makes it; then every edge of the top (the rim and the notch's edge) rounded. The notch
//! reaches `0.0085` across the cone's seam (`y = 0`), so the notch's wall meets the cone in a
//! curve the seam splits `0.0026` below the rim. The frustum is a solid of revolution about
//! z, so turning the notch by `t` about z builds the same part, its seam turned by `-t`.
//!
//! Before the round the part is `7 pi - 0.041661962815` (the frustum `pi h (R^2 + R r + r^2)
//! / 3`, less the notch's cylinder below the cone's side and the lens above it, by quadrature
//! in the pin's test). The round takes off a little less than `0.670926 r^2` (its section
//! along the rim's arc and the notch's edge, the corners overcounted): more than 0.97 of it.
//! The volumes are the issue's table (SolidCraft's, to 9 decimals), which the pin meets.
//!
//! In the pin's own Boolean's body the cone's seam ends on the notch's wall; scx turns that
//! seam off the wall before the blend (`seam::lift`, row `PF39`), and where the two pieces
//! of the wall's curve do not join (two fitted curves whose ends differ by a rounding) their
//! vertex stays bare. The side edge's walk to the rail's end steps across it as across the
//! seam's vertex (`chain::side_chain`); it refused `blend_trim` before (row `PF2218`). The
//! pin's captured bodies are in `fillets_pin_tests`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The part before the round (the pin test's hand-worked value).
const BEFORE: f64 = 7.0 * core::f64::consts::PI - 0.041_661_962_815;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The part with its notch turned `turn` degrees about z from S2989's place.
fn part(turn: f64) -> Brep {
    let t = turn.to_radians();
    let (c, s) = if turn == 0.0 {
        (1.0, 0.0)
    } else {
        (fmath::cos(t), fmath::sin(t))
    };
    let axis = [
        c * 0.992_806_241_411_158_9 - s * 0.119_732_063_437_692_67,
        s * 0.992_806_241_411_158_9 + c * 0.119_732_063_437_692_67,
    ];
    let cone = with_cx(|cx| {
        scx_make::cone(
            &frame([0.0; 3], [1.0, 0.0, 0.0]),
            [mm(2.0), mm(1.0)],
            mm(3.0),
            cx,
        )
    })
    .unwrap()
    .body;
    // the notch's circle from 0.6131 rad about +z, as SolidCraft's cylinder starts it
    let (cs, ss) = (fmath::cos(0.6131), fmath::sin(0.6131));
    let notch = with_cx(|cx| {
        scx_make::cylinder(
            &frame([axis[0], axis[1], 2.0], [cs, ss, 0.0]),
            mm(0.12),
            mm(1.0),
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&cone, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Every edge of the top face at z = 3: the rim's pieces and the notch's edge (the pin's two
/// picks, each with its smooth chain).
fn top_edges(b: &Brep) -> Vec<EdgeId> {
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 3.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap();
    let mut out: Vec<EdgeId> = top.uses().map(|u| u.record().edge).collect();
    out.sort_unstable();
    out.dedup();
    out
}

fn rounded(b: &Brep, r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: top_edges(b),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// Rounds the part at radius `r` with the notch turned by each of `turns`, each Full-check
/// solid, taking off between 0.97 of the estimate and the estimate, at `want` where given
/// (the issue's table), all to one volume.
fn builds(r: f64, turns: &[f64], want: Option<f64>) {
    let mut volumes = Vec::new();
    let mut failed = Vec::new();
    let estimate = 0.670_926 * r * r;
    for &turn in turns {
        let case = format!("R{r}, notch turned {turn}");
        let p = part(turn);
        let v0 = vol(&p);
        assert!((v0 - BEFORE).abs() < 1e-9, "{case}: {v0} before the round");
        let b = match rounded(&p, r) {
            Ok(b) => b,
            Err(e) => {
                failed.push(format!("{case}: {e}"));
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "{case}");
        let v = vol(&b);
        let taken = BEFORE - v;
        assert!(
            taken > 0.97 * estimate && taken < estimate,
            "{case}: the round takes off {taken}, the estimate {estimate}"
        );
        if let Some(want) = want {
            assert!((v - want).abs() < 1e-8, "{case}: {v}, want {want}");
        }
        volumes.push(v);
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
    for v in &volumes {
        assert!(
            (v - volumes[0]).abs() < 1e-9 * volumes[0],
            "R{r}: {volumes:?}"
        );
    }
}

#[test]
fn a_cones_rim_rounded_past_a_notch_beside_its_seam_builds_as_turned_elsewhere() {
    builds(0.1, &[20.0, 45.0, 0.0], None);
}

/// The issue's table (#27122), the seam turned 20 degrees and beside the notch; at R0.14 also
/// turned 90 and swept past the end of the wall's curve across the seam.
#[test]
fn a_cones_rim_rounded_past_a_notch_beside_its_seam_builds_at_radii_past_the_notch_s() {
    let table = [
        (0.05, 21.947_837_542, false),
        (0.10, 21.942_887_506, false),
        (0.12, 21.939_982_273, false),
        (0.13, 21.938_331_270, false),
        (0.14, 21.936_547_969, true),
        (0.16, 21.932_584_367, false),
        (0.20, 21.923_068_454, false),
    ];
    for (r, want, issues) in table {
        let turns: &[f64] = if issues {
            &[
                0.0, -20.0, -90.0, 0.03, 0.05, 0.065, 0.07, 0.071, 0.0715, 0.075,
            ]
        } else {
            &[0.0, -20.0]
        };
        builds(r, turns, Some(want));
    }
}
