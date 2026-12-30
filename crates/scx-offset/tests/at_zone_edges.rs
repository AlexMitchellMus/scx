// Written for solidcorex. Apache-2.0.
//! Edges the zone long to the last bit (row PF3449): a step's riser left the zone tall by an
//! offset or a move of its tread, and a rib drafted to a top the zone wide. Each is made at
//! the zone and a unit in the last place either side of it (the draft by its angle, a quarter
//! of a unit of the top's width at a time). The replacement decides a
//! straight edge's length by the exact predicate scx-check's `DegenerateEdge` uses, so what
//! is built passes the full check with nothing undecided, and what is refused is refused for
//! an edge the check would find degenerate.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_local::{LocalError, LocalRefusal, Motion, ReplaceRefusal, move_faces};
use scx_num::fmath::atan;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_offset::{Join, OffsetError, draft_faces, offset_faces};
use scx_surface::Plane;

use crate::sc_b11::{extrude_in, extrude_xy, face_at, frame, mm, polygon, vol, with_cx};

/// The full check of a body built at the knife: a solid with nothing found and nothing left
/// undecided (before PF3449 the riser's and the column's edges left `DegenerateEdge`
/// undecided, `Why::Enclosure`).
fn decided(case: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(
        r.is_clean() && r.class == scx_check::Class::Solid && r.undecided.is_empty(),
        "{case}: {r:?}"
    );
}

/// An L-section bar 10 deep: a floor 20 wide at `y = 10`, its left half raised to `top`.
fn step(top: f64) -> Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    )
}

/// The tread of [`step`] raised to the highest double leaving a riser not under the zone
/// (`at`, 1.4e-10 of a zone past it, a unit of `10`'s last place), one ulp lower (`over`) and
/// one higher (`under`, 3.8e-11 of a zone short). At and over, the offset and the move both
/// build the step (8 faces) and the full check decides every edge. Under, both land the tread
/// on the top (6 faces, the step gone with its warning, PF3448, PF7149): the heights are
/// compared as they are, so a riser short of the zone by less than a unit in the last place
/// of the span is still under it.
#[test]
fn a_riser_the_zone_tall_to_one_ulp_builds_decided() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let b = step(top);
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let mut at = 10.0 + 2.0 * zone;
    while top - at < zone {
        at = f64::next_down(at);
    }
    while top - f64::next_up(at) >= zone {
        at = f64::next_up(at);
    }
    for (name, y) in [
        ("over", f64::next_down(at)),
        ("at", at),
        ("under", f64::next_up(at)),
    ] {
        // exact: y and 10 are within a factor of two
        let d = y - 10.0;
        let stands = top - y >= zone;
        let off = with_cx(|cx| offset_faces(&b, &[(tread, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("offset {name}: {e:?}"));
        decided(&format!("offset {name}"), &off.body);
        assert_eq!(
            off.body.faces().len(),
            if stands { 8 } else { 6 },
            "offset {name}"
        );
        assert_eq!(off.report.warnings.is_empty(), stands, "offset {name}");
        let mv =
            with_cx(|cx| move_faces(&b, &[tread], Motion::Translate(Vec3::new(0.0, d, 0.0)), cx))
                .unwrap_or_else(|e| panic!("move {name}: {e:?}"));
        decided(&format!("move {name}"), &mv.body);
        assert_eq!(
            mv.body.faces().len(),
            if stands { 8 } else { 6 },
            "move {name}"
        );
        assert_eq!(mv.report.warnings.is_empty(), stands, "move {name}");
    }
}

/// A ridge one millimetre wide and high on a 20 by 10 bar, 10 deep (#2683).
/// Moving both flanks at x = 10 used to lose the ridge with `FeatureRemoved`
/// even at the resolution. Moving just one could lose it with `FaceUsedUp`.
#[test]
fn a_ridge_left_exactly_the_resolution_wide_stays() {
    use scx_brep::op::{Removal, WarningKind};
    use scx_brep::{Document, Entity};
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;

    let bar = extrude_xy(
        polygon(&[
            [0., 0.],
            [20., 0.],
            [20., 10.],
            [11., 10.],
            [11., 11.],
            [10., 11.],
            [10., 10.],
            [0., 10.],
        ]),
        0.,
        10.,
    );
    let left = face_at(&bar, [10., 10.5, 5.]);
    let right = face_at(&bar, [11., 10.5, 5.]);
    let zone = bar.resolution().zone().mm();
    let turn = Affine::rotation(Point3::new(0., 0., 0.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let shift = |x| Affine::translation(Vec3::new(x, 0., 0.));
    for (name, map, share) in [
        ("both", Affine::IDENTITY, 0.5),
        ("right at zero", shift(-10.), 0.),
        ("left turned far out", turn * shift(810.), 1.),
        ("both turned", turn, 0.25),
    ] {
        let doc = Document::default();
        let mut edit = bar.edit();
        edit.transform(&map, &doc).unwrap();
        let b = edit.finish(&doc).unwrap().0;
        for k in [0.99, 1., 1.01] {
            let case = format!("{name} at {k} zones");
            let width = k * zone;
            let (a, b_move) = (share * (1. - width), (1. - share) * (1. - width));
            let asks: Vec<_> = [(left, mm(-a)), (right, mm(-b_move))]
                .into_iter()
                .filter(|(_, d)| d.mm() != 0.)
                .collect();
            let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let out = &made.body;
            decided(&case, out);
            let want = 2000. + if k < 1. { 0. } else { 10. * width };
            let got = vol(out);
            assert!((got - want).abs() < 1e-9, "{case}: {got} vs {want}");
            if k < 1. {
                assert_eq!(out.faces().len(), 6, "{case}");
                for wall in [left, right] {
                    assert!(
                        made.report.warnings.iter().any(|w| {
                            w.entity == Entity::Face(wall)
                                && w.kind
                                    == WarningKind::FeatureRemoved {
                                        how: Removal::Collapsed,
                                    }
                        }),
                        "{case}: {:?}",
                        made.report.warnings
                    );
                }
                let [loss] = out.removed() else {
                    panic!("{case}: {:?}", out.removed())
                };
                assert_eq!(loss.how, Removal::Collapsed);
                assert!(loss.bound >= 10. * width, "{case}: {loss:?}");
            } else {
                assert_eq!(out.faces().len(), 10, "{case}");
                assert!(
                    made.report.warnings.is_empty(),
                    "{case}: {:?}",
                    made.report.warnings
                );
                assert!(out.removed().is_empty(), "{case}");
                // Each end of the crest has its own edge, in the requested place.
                for z in [0., 10.] {
                    let p = map.apply(Point3::new(10. + a, 11., z));
                    let q = map.apply(Point3::new(11. - b_move, 11., z));
                    let spans =
                        |u: Point3, v: Point3| (u - p).length() < 1e-11 && (v - q).length() < 1e-11;
                    assert!(
                        out.edges().any(|e| {
                            let (u, v) = (e.start().point(), e.end().point());
                            (spans(u, v) || spans(v, u)) && ((u - v).length() - width).abs() < 1e-11
                        }),
                        "{case} at z = {z}"
                    );
                }
            }
        }
    }
}

/// A floor 20 wide and 10 deep under `z = 0`, a rib 1e-3 wide and 1 tall standing on it
/// about `x = 10`.
fn rib() -> Brep {
    let (a, b) = (10.0 - 5e-4, 10.0 + 5e-4);
    extrude_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[
            [0.0, -10.0],
            [20.0, -10.0],
            [20.0, 0.0],
            [b, 0.0],
            [b, 1.0],
            [a, 1.0],
            [a, 0.0],
            [0.0, 0.0],
        ]),
        Vec::new(),
        -10.0,
        0.0,
    )
}

/// The rib's two walls drafted in toward a top the zone wide: the angle swept a quarter of
/// a unit of `10`'s last place of the top's width at a time across the knife, and drafted
/// out the same. Narrowing, the draft builds while the top's edges are past the zone and
/// refuses `GapDoesNotClose` from where they are within it on (one switch, no flicker); every
/// body built, narrowed or widened, passes the full check with nothing undecided. Before
/// PF3449 a top the zone wide to rounding built a body whose top edges the check left
/// undecided, or refused, by which side its points rounded to.
#[test]
fn a_rib_drafted_to_a_top_the_zone_wide_builds_decided_or_refuses() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let body = rib();
    let walls = [
        face_at(&body, [10.0 - 5e-4, 5.0, 0.5]),
        face_at(&body, [10.0 + 5e-4, 5.0, 0.5]),
    ];
    let width = (10.0 + 5e-4) - (10.0 - 5e-4);
    let floor = Plane::new(scx_num::frame::Frame::WORLD);
    let base = atan(0.5 * (width - zone));
    let mut refused = Vec::new();
    for j in -6_i32..=6 {
        let angle = base + f64::from(j) * 2.5e-16;
        for sign in [1.0, -1.0] {
            let case = format!("j {j} sign {sign}");
            match with_cx(|cx| {
                draft_faces(
                    &body,
                    &walls,
                    &floor,
                    UnitVec3::Z,
                    scx_local::DraftAngle::FromPull(sign * angle),
                    cx,
                )
            }) {
                Ok(done) => {
                    decided(&case, &done.body);
                    assert_eq!(done.body.faces().len(), 10, "{case}");
                }
                Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::GapDoesNotClose { .. },
                )))) if sign > 0.0 => refused.push(j),
                Err(e) => panic!("{case}: {e:?}"),
            }
        }
    }
    // the narrowed top refuses from one angle on, and builds short of it
    let first = refused.first().copied().unwrap_or(7);
    assert!(refused.iter().copied().eq(first..=6), "{refused:?}");
    assert!(
        (-5..=5).contains(&first),
        "the knife is in the sweep: {refused:?}"
    );
}
