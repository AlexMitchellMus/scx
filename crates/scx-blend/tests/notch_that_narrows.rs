// Written for solidcorex. Apache-2.0.
//! Row `PF11201` (the pin's #42534): a round or a chamfer along an edge that ends at a conical notch
//! shallower than the blend follows the notch's wall below its floor, whichever way it narrows.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{block, cut, frame, full_clean, mm, p3, round_or_chamfer, vol};

/// A bar with a notch in its top, about an upright axis in its front face.
#[derive(Debug, Clone, Copy)]
struct Notched {
    size: [f64; 3],
    /// How far along the bar the notch stands.
    at: f64,
    /// Its radius at the top, its depth, and how much narrower it is for each mm down.
    top: f64,
    deep: f64,
    taper: f64,
}

impl Notched {
    fn body(&self) -> Brep {
        self.placed(&Frame::WORLD)
    }

    fn placed(&self, at: &Frame) -> Brep {
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let mut cx = cx.cx(&doc);
        let bar = scx_make::block(at, self.size.map(mm), &mut cx)
            .unwrap()
            .body;
        // a millimetre of the tool stands above the top
        let foot = frame(
            at.to_world(p3(self.at, 0.0, self.size[2] - self.deep)),
            at.z().into(),
            at.x().into(),
        );
        let ends = [self.top - self.taper * self.deep, self.top + self.taper].map(mm);
        let tool = scx_make::cone(&foot, ends, mm(self.deep + 1.0), &mut cx).unwrap();
        cut(&bar, &tool.body)
    }

    /// What a blend of `r` along the top front edge takes off, from the bar's end to the notch's wall
    /// carried on down: at `y` behind the front it is `h` deep, and at the depth `u` the wall stands
    /// `sqrt(a^2 - y^2)` before the notch's axis, `a = top - taper u`.
    fn taken(&self, r: f64, round: bool) -> f64 {
        // the wall's integral over `u`, by its primitive in `a`
        let f = |a: f64, y: f64| {
            let x = (a * a - y * y).max(0.0).sqrt();
            0.5 * (a * x - y * y * fmath::ln(a + x))
        };
        // y = r t^2 takes the root at the front out of the sum
        let n = 4000_u32;
        let step = 1.0 / f64::from(n);
        (0..=n)
            .map(|i| {
                let t = f64::from(i) * step;
                let y = r * t * t;
                let h = if round {
                    r - r * t * (2.0 - t * t).sqrt()
                } else {
                    r - y
                };
                let wall = if self.taper == 0.0 {
                    h * (self.top * self.top - y * y).sqrt()
                } else {
                    (f(self.top, y) - f(self.top - self.taper * h, y)) / self.taper
                };
                let w = match i {
                    0 => 1.0,
                    _ if i == n => 1.0,
                    _ if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * (self.at * h - wall) * 2.0 * r * t
            })
            .sum::<f64>()
            * step
            / 3.0
    }
}

/// The blend of `r` along the edge at `pick`, held to what it is to take off, 1e-4 at the most apart.
fn takes(b: &Brep, pick: Point3, (r, round): (f64, bool), want: f64, what: &str) {
    let got = round_or_chamfer(b, &[pick], r, round).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let took = vol(b) - vol(&got);
    assert!((took - want).abs() < 1e-4, "{what}: {took} for {want}");
    full_clean(&got, what);
}

/// Notches that narrow down and that widen, shallower than the blend and deeper.
#[test]
fn a_blend_deeper_than_a_conical_notch_follows_its_wall() {
    for (size, at, top) in [
        ([47.5, 17.5, 17.5], 40.0, 5.0),
        ([25.0, 12.0, 14.0], 15.0, 6.0),
    ] {
        for deep in [0.4, 2.5] {
            for taper in [-0.394, 0.1, 0.8] {
                let n = Notched {
                    size,
                    at,
                    top,
                    deep,
                    taper,
                };
                let b = n.body();
                for r in [0.9, 3.0] {
                    for round in [true, false] {
                        let what = format!("{n:?}, round {round} {r}");
                        let want = n.taken(r, round);
                        takes(&b, p3(0.25 * at, 0.0, size[2]), (r, round), want, &what);
                    }
                }
            }
        }
    }
}

/// An edge between two notches, each less deep than the blend: both ends follow their walls.
#[test]
fn a_blend_between_two_conical_notches_follows_both() {
    let n = Notched {
        size: [48.0, 17.5, 17.5],
        at: 24.0,
        top: 5.0,
        deep: 1.0,
        taper: 0.4,
    };
    // the notch of `n` at 40 and at 8: from the middle of the bar each way what `n` leaves of 24
    let far = Notched { at: 40.0, ..n }.body();
    let near = Notched { at: 8.0, ..n }.body();
    let b = crate::sc::b3::op(&far, &near, scx_boolean::BooleanOp::Intersect);
    for (r, round) in [(2.0, true), (3.0, true), (2.0, false), (3.0, false)] {
        let half = Notched { at: 16.0, ..n }.taken(r, round);
        let what = format!("round {round} {r}");
        takes(&b, p3(24.0, 0.0, 17.5), (r, round), 2.0 * half, &what);
    }
}

/// Notches whose axis leans along the edge or off it, held to what the whole bar's blend takes off
/// before the notch's tool carried on far below the blend.
#[test]
fn a_blend_follows_a_leaning_notch() {
    let bar = block([0.0; 3], [47.5, 17.5, 17.5]);
    for lean in [[-0.2, 0.0], [0.0, 0.2], [0.15, 0.15]] {
        for taper in [-0.1, 0.4] {
            let z = Vec3::new(lean[0], lean[1], 1.0);
            let z = z * (1.0 / z.length());
            let tool = |deep: f64| {
                let f = frame(
                    p3(40.0, 0.0, 17.5) - z * deep,
                    z,
                    Vec3::new(1.0, 0.0, -lean[0]),
                );
                let ends = [mm(5.0 - taper * deep), mm(5.0 + 3.0 * taper)];
                let doc = Document::default();
                scx_make::cone(&f, ends, mm(deep + 3.0), &mut PlainCx::new().cx(&doc))
                    .unwrap()
                    .body
            };
            let b = cut(&bar, &tool(1.0));
            for (r, round) in [(3.0, true), (3.0, false)] {
                let whole = round_or_chamfer(&bar, &[p3(23.75, 0.0, 17.5)], r, round).unwrap();
                let gone = cut(&cut(&bar, &whole), &tool(9.0));
                let left = cut(&gone, &block([40.0, -1.0, 0.0], [60.0, 20.0, 20.0]));
                let what = format!("lean {lean:?}, taper {taper}, round {round}");
                takes(&b, p3(10.0, 0.0, 17.5), (r, round), vol(&left), &what);
            }
        }
    }
}

/// Turned and 1e5 out, where the size that would still fit the notch's wall is not read for a chamfer.
#[test]
fn a_notch_turned_and_far_out_is_followed() {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    for (k, z, x) in [
        (0.0, [0.3, -0.5, 0.8], [1.0, 0.2, 0.1]),
        (1e5, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (1e5, [0.3, -0.5, 0.8], [1.0, 0.2, 0.1]),
        (1e5, [-0.7, 0.1, -0.2], [0.1, 0.2, 1.0]),
    ] {
        let at = Frame::new(p3(k, -k, k), v(z), v(x)).unwrap();
        for taper in [-0.394, 0.1] {
            let n = Notched {
                size: [47.5, 17.5, 17.5],
                at: 40.0,
                top: 5.0,
                deep: 1.0,
                taper,
            };
            let pick = at.to_world(p3(10.0, 0.0, 17.5));
            for blend in [(2.0, true), (2.0, false)] {
                let what = format!("{k} out, {z:?} up, taper {taper}, {blend:?}");
                takes(
                    &n.placed(&at),
                    pick,
                    blend,
                    n.taken(blend.0, blend.1),
                    &what,
                );
            }
        }
    }
}

/// The notch's edge picked after 13 others takes off what it does alone, and the others what they do
/// without it.
#[test]
fn a_notch_is_followed_behind_many_other_picks() {
    let n = Notched {
        size: [47.5, 17.5, 17.5],
        at: 40.0,
        top: 5.0,
        deep: 1.0,
        taper: 0.1,
    };
    let mut b = n.body();
    let mut picks = Vec::new();
    for i in 0..13_u32 {
        let x = 1.0 + 3.0 * f64::from(i);
        b = cut(&b, &block([x, 14.0, 14.0], [x + 1.0, 19.0, 19.0]));
        picks.push(p3(x + 2.0, 17.5, 17.5));
    }
    picks.pop();
    for round in [true, false] {
        let others = round_or_chamfer(&b, &picks, 2.0, round).unwrap();
        let mut all = picks.clone();
        all.push(p3(10.0, 0.0, 17.5));
        let got =
            round_or_chamfer(&b, &all, 2.0, round).unwrap_or_else(|e| panic!("{round}: {e:?}"));
        let took = vol(&others) - vol(&got);
        let want = n.taken(2.0, round);
        assert!((took - want).abs() < 1e-4, "{round}: {took} for {want}");
        full_clean(&got, "behind many");
    }
}

/// A grant that runs out anywhere on the way is told as that, never as a flat end or a size.
#[test]
fn a_short_grant_is_told_as_one() {
    let n = Notched {
        size: [47.5, 17.5, 17.5],
        at: 40.0,
        top: 5.0,
        deep: 1.0,
        taper: 0.1,
    };
    let (b, doc) = (n.body(), Document::default());
    let edge = b
        .edges()
        .find(|e| {
            e.middle()
                .is_some_and(|m| (m - p3(17.5, 0.0, 17.5)).length() < 1e-6)
        })
        .unwrap()
        .id();
    let ask = scx_blend::BlendAsk {
        edges: vec![edge],
        size: scx_blend::Size::Radius(mm(2.0)),
        section: scx_surface::blend::Section::Circle,
    };
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = scx_blend::blend(&b, std::slice::from_ref(&ask), &mut own.cx(&doc));
        (made.map(|_| ()), own.charged())
    };
    let (made, whole) = run(1 << 40);
    assert!(made.is_ok(), "{made:?}");
    for i in 0..40 {
        let grant = whole * i / 40;
        let (made, _) = run(grant);
        assert!(
            matches!(&made, Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted),
            "{grant} of {whole}: {made:?}"
        );
    }
}
