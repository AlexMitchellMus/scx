// Written for solidcorex. Apache-2.0.
//! Blocks held as nets, turned and far from the origin, where a coordinate is rounded by about as much
//! as the kernel's own small lengths (rows `PF9581` and `PF10049`): whether one was built was up to the
//! last bits of its corners.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeShape};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::sin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block of `size` at `frame` as nets.
fn nets(frame: &Frame, size: [f64; 3]) -> Brep {
    let made = with(Proofs::Prove, |cx| {
        scx_make::block(frame, size.map(Length::from_mm), cx)
    });
    let twin = scx_bodyq::nurbs_twin(&made.unwrap().body, &[]).unwrap();
    assert!(twin.kept.is_empty(), "{:?}", twin.kept);
    twin.body
}

/// Holds `b` to `volume` within `off`, and to a clean full check.
fn holds(case: &str, b: &Brep, volume: f64, off: f64) {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let asked = RelAccuracy::new(1e-10).unwrap();
    let got = scx_mass::volume(b, asked, &mut scratch, &mut budget, &Stop::new());
    let got = got.unwrap().value;
    assert!((got - volume).abs() < off, "{case}: {got} against {volume}");
    let check = with(Proofs::Prove, |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full).unwrap()
    });
    assert!(check.is_clean(), "{case}: {check:?}");
}

/// The frame at `o` along `z` and `x`, turned by the `n`-th of some turns of about 1e-7: none at 0.
fn turned(o: [f64; 3], z: [f64; 3], x: [f64; 3], n: u32) -> Frame {
    let k = f64::from(n);
    let by = Vec3::new(sin(1.7 * k), sin(2.3 * k), sin(3.1 * k)) * 1e-7;
    let [o, z, x] = [o, z, x].map(|[a, b, c]| Vec3::new(a, b, c));
    Frame::new(Point3::ORIGIN + o, z + by, x - by).unwrap()
}

/// The block of `size` at `frame` on nets, the three edges at its far corner chamfered by `r`.
fn chamfered(case: &str, frame: &Frame, size: [f64; 3], r: f64, proofs: Proofs) -> Brep {
    let body = nets(frame, size);
    let at_corner = |e: &Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let d = curve.point(interval.mid()) - frame.origin();
        let axes = [*frame.x(), *frame.y(), *frame.z()].into_iter().zip(size);
        axes.filter(|(e, s)| (d.dot(*e) - s).abs() < 1e-6).count() == 2
    };
    let edges: Vec<_> = (body.edges()).filter(at_corner).map(Edge::id).collect();
    assert_eq!(edges.len(), 3, "{case}");
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(r))),
        section: Section::Chord,
    };
    let made = with(proofs, |cx| blend(&body, &[ask], cx));
    made.unwrap_or_else(|e| panic!("{case}: {e:?}")).done.body
}

/// What [`chamfered`] leaves of the block: each two of the three prisms share `r^3 / 3`, all three
/// `r^3 / 4`.
fn left([a, b, c]: [f64; 3], r: f64) -> f64 {
    a * b * c - (a + b + c) * r * r / 2.0 + 0.75 * r * r * r
}

/// Row `PF9581`: the three edges at one corner of a block on nets take a chamfer 5e6 mm out. Each two
/// chamfers' mitre is marched on their nets, which have weights, and its steps are corrected until they
/// are under 5e-10 mm, where a coordinate is rounded by 9e-10 mm. Of 300 turns of 1e-7 of the first
/// block 79 to 101 were refused, `Untraced`.
///
/// Truth: [`left`]. The room is 220 mm2 of chamfers at a twentieth of the resolution.
#[test]
fn a_blocks_corner_on_nets_is_chamfered_far_out() {
    for (o, z, x, size, r) in [
        (
            [-4_427_026.076_707_447, -4_699_093.856_770_21, -3_957_202.5],
            [0.973_365_990_024, 0.635_339_905_427, 0.281_029_907_918],
            [0.754_508_377_217, 0.449_550_492_807, -0.912_554_254_292],
            [36.873_875_139_969, 12.740_832_879_078, 12.657_335_417_244],
            1.397_893_555_511,
        ),
        (
            [-1_031_371.864_368, -2_217_081.528_693_982, 151_923.630_445],
            [0.858_450_772_646, 0.060_078_272_768, 0.056_401_677_475],
            [0.957_459_824_318, 0.143_999_207_479, -0.124_540_153_276],
            [38.106_755_310_91, 26.604_320_024_307, 6.742_469_129_926],
            1.213_565_967_993,
        ),
    ] {
        let truth = left(size, r);
        for n in 0..6 {
            let frame = turned(o, z, x, n);
            for proofs in BOTH {
                let case = format!("{o:?} turn {n} {proofs:?}");
                let body = chamfered(&case, &frame, size, r, proofs);
                holds(&case, &body, truth, 1.1e-4);
            }
        }
    }
}

/// Row `PF10049`: two blocks on nets, side by side 7e5 mm out, unite. An edge of the first starts
/// 1.2e-10 mm past the second's wall, a rounding of its coordinates, and the crossing of the two was
/// proved just before it.
#[test]
fn two_blocks_on_nets_side_by_side_unite_far_out() {
    for (o, z, x, [a, b, c]) in [
        (
            [
                579_924.388_449_98,
                -44_558.863_278_267_06,
                -688_021.809_465_904,
            ],
            [
                -0.503_777_420_747_654_4,
                -0.651_317_109_999_304_9,
                0.966_223_695_922_381_8,
            ],
            [
                0.471_480_905_184_124_44,
                0.487_549_600_165_200_44,
                -0.346_280_247_234_543_2,
            ],
            [
                17.650_910_203_123_257,
                10.737_946_770_967_588,
                15.515_827_486_375_631,
            ],
        ),
        (
            [
                -656_499.959_264_709_7,
                -517_229.488_821_558_8,
                -17_507.513_932_249_964,
            ],
            [
                0.631_196_768_000_294_3,
                0.726_468_784_264_654,
                -0.532_699_854_121_193_1,
            ],
            [
                -0.635_904_773_636_318_8,
                -0.226_632_717_451_608_96,
                -0.122_778_768_914_539_87,
            ],
            [
                21.718_062_433_880_064,
                12.882_326_164_518_911,
                10.424_037_096_006_204,
            ],
        ),
    ] {
        let first = turned(o, z, x, 0);
        let beside = first.origin() + *first.x() * a;
        let second = Frame::new(beside, *first.z(), *first.x()).unwrap();
        let (one, two) = (nets(&first, [a, b, c]), nets(&second, [5.0, b, c]));
        for proofs in BOTH {
            let case = format!("{o:?} {proofs:?}");
            let done = with(proofs, |cx| boolean(&one, &two, BooleanOp::Union, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            // each keeps its own five faces: the walls the two share are gone
            assert_eq!(done.body.faces().len(), 10, "{case}");
            holds(&case, &done.body, (a + 5.0) * b * c, 1e-5);
        }
    }
}

/// Two corners chamfered 7e5 mm out whose volume stands farther off the ideal than the others': a
/// measured limit of accuracy, pinned against the ideal figure. The chamfers' trims on their nets stand
/// up to 4.7e-7 and 2.6e-6 mm off the ideal planes, within the resolution, over 120 and 160 mm2.
#[test]
fn a_corners_chamfers_on_nets_stand_off_their_planes_within_the_resolution() {
    for (o, z, x, size, r, ideal, off) in [
        (
            [
                -259.827_751_901_009_5,
                231_987.575_102_179_51,
                155_394.903_145_727,
            ],
            [
                0.304_683_003_771_314_63,
                -0.673_503_504_310_310_8,
                0.945_051_638_710_261_7,
            ],
            [
                0.711_874_699_357_614_8,
                0.814_015_380_787_657_1,
                -0.014_692_176_082_925_501,
            ],
            [
                11.238_704_910_197_514,
                34.595_472_534_652_075,
                14.289_196_349_629_274,
            ],
            1.492_641_558_780_532_4,
            5_491.275_620_291_147,
            3e-5,
        ),
        (
            [
                629_337.542_335_097_8,
                -394_551.020_044_964_9,
                134.203_188_517_290_07,
            ],
            [
                -0.866_014_604_722_858_5,
                0.443_688_691_166_645_1,
                -0.283_525_133_807_710_7,
            ],
            [
                -0.066_312_133_020_884_01,
                -0.312_459_208_896_079_6,
                -0.479_650_319_342_356_25,
            ],
            [
                35.649_194_167_479_706,
                24.523_045_051_282_914,
                15.331_765_080_386_079,
            ],
            1.576_530_442_702_906_3,
            13_312.547_983_384_96,
            1.5e-4,
        ),
    ] {
        assert!((left(size, r) - ideal).abs() < 1e-9 * ideal, "{ideal}");
        let frame = turned(o, z, x, 0);
        for proofs in BOTH {
            let case = format!("{o:?} {proofs:?}");
            let body = chamfered(&case, &frame, size, r, proofs);
            holds(&case, &body, ideal, off);
        }
    }
}
