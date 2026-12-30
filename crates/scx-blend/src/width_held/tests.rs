// Written for solidcorex. Apache-2.0.
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

use super::*;
use crate::insert::{blend_step, widths_held};
use crate::{BlendOptions, Size};

/// The three ways out of the look: a width that is there, a spent budget and a stop. The blend is made
/// once, and each look has a scratch of its own, so that it alone is told.
#[test]
fn the_look_for_a_width_is_paid_and_told_on_every_way_out() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let size = [30., 20., 3.].map(Length::from_mm);
    let body = scx_make::block(&frame, size, &mut cx).unwrap().body;
    // the two top edges at the corner over the origin
    let edges: Vec<EdgeId> = (body.edges())
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            p.z + q.z > 5. && (p.x + q.x < 1. || p.y + q.y < 1.)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 2);
    let ask = BlendAsk {
        edges,
        size: Size::ChordWidth(Length::from_mm(2.)),
        section: Section::Circle,
    };
    let read = crate::by_radius::read(&body, &[ask], &mut Budget::unlimited(), &cx);
    let read = read.unwrap().unwrap();
    let made = blend_step(&body, &read.asks, &BlendOptions::default(), &mut cx).unwrap();
    let before = made.done.report.work;
    let look = |grant: u64, stopped: bool| {
        let (settings, mut scratch) = (Settings::new().with_budget(grant), Scratch::new());
        let stop = Stop::new();
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = widths_held(&body, &read, made.clone(), 0, &mut cx);
        let got = got.map(|m| m.done.report.work - before);
        (got, scratch.charged(), scratch.unreported())
    };
    let (got, all, _) = look(u64::MAX, false);
    assert_eq!(got.unwrap(), all);
    assert!(look(all, false).0.is_ok());
    for grant in [0, 1, all / 2, all - 1] {
        let (got, charged, unreported) = look(grant, false);
        assert!(
            matches!(got, Err(InsertError::Exhausted(_))),
            "{grant} of {all}"
        );
        assert!(charged > grant && charged <= all, "{charged} for {grant}");
        assert_eq!(unreported, before + charged);
    }
    let (got, charged, unreported) = look(u64::MAX, true);
    assert!(matches!(got, Err(InsertError::Stopped)));
    assert_eq!([charged, unreported], [0, before]);
}
