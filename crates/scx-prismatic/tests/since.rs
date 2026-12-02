// Written for solidcorex. Apache-2.0.
//! The scoped contract at a feature's exit (research 74 CF7): a feature that edits a proved
//! body proves only what it touched (`scx_check::contract_since`). Its verdict is the whole
//! contract's on every result here, a chain of features stays scoped, and the change's
//! certified volume (`scx_mass::net_volume_since`) holds the closed-form volume.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft};
use scx_check::{Contacts, contract};
use scx_mass::{SignedVolume, net_volume_certified, net_volume_since};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{
    Depth, Extent, ExtrudeCut, Hole, Layout, Pattern, Pocket, Seed, Shape, extrude_cut, hole,
    pattern, pocket,
};
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The block 40 x 30 x 20 with its low corner at the origin.
fn slab() -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 20.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

const SLAB: f64 = 40.0 * 30.0 * 20.0;

fn down(x: f64, y: f64) -> Frame {
    frame([x, y, 20.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The same content as `b` in a body never proved (no certificate).
fn fresh(b: &Brep) -> Brep {
    let d: Draft = b.edit();
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

fn rect(w: f64, h: f64) -> Region {
    let p = Point2::new;
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [p(-a, -b), p(a, -b), p(a, b), p(-a, b)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn disc(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn simple(x: f64, y: f64, d: f64, depth: Depth) -> Hole {
    Hole {
        at: down(x, y),
        shape: Shape::Simple { diameter: d },
        depth,
    }
}

type Step = Box<dyn Fn(&Brep, &mut Cx<'_>) -> Brep>;

/// Each feature of the chain, as a step from a body to its proved result.
fn steps() -> Vec<(&'static str, Step)> {
    vec![
        (
            "through hole",
            Box::new(|b, cx| {
                let h = simple(8.0, 8.0, 4.0, Depth::Through);
                hole(b, &h, cx).unwrap().body.into_body()
            }),
        ),
        (
            "blind hole",
            Box::new(|b, cx| {
                let h = simple(30.0, 8.0, 5.0, Depth::Blind(7.0));
                hole(b, &h, cx).unwrap().body.into_body()
            }),
        ),
        (
            "rectangular pocket",
            Box::new(|b, cx| {
                let r = rect(10.0, 6.0);
                let p = Pocket {
                    profile: &r,
                    plane: down(20.0, 20.0),
                    depth: 5.0,
                };
                pocket(b, &p, cx).unwrap().body.into_body()
            }),
        ),
        (
            "round pocket",
            Box::new(|b, cx| {
                let d = disc(2.0);
                let p = Pocket {
                    profile: &d,
                    plane: down(8.0, 22.0),
                    depth: 3.0,
                };
                pocket(b, &p, cx).unwrap().body.into_body()
            }),
        ),
        (
            "hole pattern",
            Box::new(|b, cx| {
                let p = Pattern {
                    seed: Seed::Hole(simple(14.0, 26.0, 1.5, Depth::Through)),
                    layout: Layout::Linear {
                        step: Vec3::new(4.0, 0.0, 0.0),
                        count: 4,
                    },
                };
                pattern(b, &p, cx).unwrap().body.into_body()
            }),
        ),
        (
            "cut in two",
            Box::new(|b, cx| {
                let r = rect(80.0, 80.0);
                let c = ExtrudeCut {
                    profile: &r,
                    plane: frame([19.0, 15.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    extent: Extent::Blind(2.0),
                };
                extrude_cut(b, &c, cx).unwrap().body.into_body()
            }),
        ),
    ]
}

/// Along a chain of features each result is proved scoped (its input was proved), passes
/// the whole contract too, and is the same body the same feature makes from an input never
/// proved (which it proves whole).
#[test]
fn scoped_and_full_agree_on_a_chain_of_features() {
    let mut body = slab();
    run(|cx| contract(&body, cx, Contacts::Refused)).unwrap();
    for (what, step) in steps() {
        let scoped = run(|cx| step(&body, cx));
        let whole = run(|cx| step(&fresh(&body), cx));
        assert!(scoped.same_content(&whole), "{what}: the same body");
        run(|cx| contract(&fresh(&scoped), cx, Contacts::Refused))
            .unwrap_or_else(|e| panic!("{what}: the whole contract refuses: {e}"));
        body = scoped;
    }
    assert!(body.shells().count() >= 3, "the cut left two solids");
}

fn solid_shell(b: &Brep) -> scx_brep::ShellId {
    b.regions()
        .find(|r| r.is_solid())
        .and_then(|r| r.shells().next())
        .unwrap()
        .id()
}

/// The change's enclosure added to the slab's certified volume holds the drilled slab's
/// closed-form volume, at a fraction of the cells; an unchanged body returns the prior.
#[test]
fn the_change_holds_the_closed_form_volume() {
    let before = slab();
    let shell = solid_shell(&before);
    let stop = Stop::new();
    let prior = net_volume_certified(
        &before,
        shell,
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert!(prior.is_firm());
    assert!(prior.lo <= SLAB && SLAB <= prior.hi);

    let same = net_volume_since(
        &before,
        &fresh(&before),
        shell,
        prior,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert_eq!((same.lo, same.hi, same.cells), (prior.lo, prior.hi, 0));

    let h = simple(20.0, 15.0, 6.0, Depth::Through);
    let after = run(|cx| hole(&before, &h, cx)).unwrap().body.into_body();
    assert_eq!(solid_shell(&after), shell, "the shell keeps its id");
    let want = SLAB - PI * 9.0 * 20.0;
    let got = net_volume_since(
        &before,
        &after,
        shell,
        prior,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert!(got.lo <= want && want <= got.hi, "{got:?} holds {want}");
    let sum = SignedVolume::of(got.lo, got.hi).unwrap();
    assert!(sum.is_firm(), "{sum:?}");
}
