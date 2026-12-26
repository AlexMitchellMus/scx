// Written for solidcorex. Apache-2.0.
//! QIF's datums, datum reference frames and characteristics as PMI records on the bodies read:
//! what `write::requirements` states, the other way.
//!
//! A record that cannot be read is named in [`Model::skipped`] with its number. An element of a
//! definition that a record has no place for, such as a projected zone, is named too, and the
//! record is read without it. One that would make the record another requirement
//! ([`ANOTHER`]) is not read past: then the record is named.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::Entity;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_step::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Limits, Location, Material, Measured, On,
    Qualifier, Record, Size, Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind,
    Zone,
};
use scx_surface::Surface;

use super::document::{
    Document, R, Unread, V3, boolean, cross, direction, identifier, may, moved, need, reference,
    unit,
};
use super::model::{Model, ModelBody, persistent};
use super::tree::{At, Wrong};
use super::units::Quantity;
use crate::uuid::Uuid;
use crate::write::{Mark, PERSISTENT_ID};

/// The kinds of tolerance and their characteristics' names.
const KINDS: [(&str, ToleranceKind); 15] = [
    ("Straightness", ToleranceKind::Straightness),
    ("Flatness", ToleranceKind::Flatness),
    ("Circularity", ToleranceKind::Roundness),
    ("Cylindricity", ToleranceKind::Cylindricity),
    ("LineProfile", ToleranceKind::LineProfile),
    ("SurfaceProfile", ToleranceKind::SurfaceProfile),
    ("Parallelism", ToleranceKind::Parallelism),
    ("Perpendicularity", ToleranceKind::Perpendicularity),
    ("Angularity", ToleranceKind::Angularity),
    ("Position", ToleranceKind::Position),
    ("Coaxiality", ToleranceKind::Coaxiality),
    ("Concentricity", ToleranceKind::Concentricity),
    ("Symmetry", ToleranceKind::Symmetry),
    ("CircularRunout", ToleranceKind::CircularRunout),
    ("TotalRunout", ToleranceKind::TotalRunout),
];

/// The sizes and their characteristics' names.
const SIZES: [(&str, Size); 6] = [
    ("CurveLength", Size::CurveLength),
    ("Diameter", Size::Diameter),
    ("SphericalDiameter", Size::SphericalDiameter),
    ("Radius", Size::Radius),
    ("SphericalRadius", Size::SphericalRadius),
    ("Thickness", Size::Thickness),
];

/// The elements of a definition that say how it is named or counted, not what is required.
const ASIDE: [&str; 3] = ["Attributes", "Description", "Name"];

/// The elements that put a tolerance's zone elsewhere, or let it hold less, than the record of its
/// value says.
const ANOTHER: [&str; 4] = [
    "OuterDisposition",
    "UnequallyDisposedZone",
    "OffsetZone",
    "OrientationOnly",
];

/// The kinds whose definition must say what the zone's shape is.
const SHAPED: [ToleranceKind; 4] = [
    ToleranceKind::Straightness,
    ToleranceKind::Position,
    ToleranceKind::Coaxiality,
    ToleranceKind::Concentricity,
];

struct Work<'d, 't, 'a> {
    d: &'d mut Document<'t, 'a>,
    bodies: &'d [ModelBody],
    /// The items each number of a body's entity stands for.
    items: BTreeMap<u32, Vec<On>>,
    /// The letters of each datum read, by its definition's number.
    letters: BTreeMap<u32, String>,
    /// Those letters.
    taken: BTreeSet<String>,
    /// The letters that several definitions have.
    doubled: BTreeSet<String>,
    /// The letters of the datum that lists each target, by the target's number; `None` where
    /// two do.
    listed: BTreeMap<u32, Option<String>>,
}

/// Reads the requirements of the document `root` into `out`, whose bodies are read, but for
/// those numbered in `foreign`, which are of another part.
pub(super) fn read<'t, 'a>(
    d: &mut Document<'t, 'a>,
    root: At<'t, 'a>,
    foreign: &BTreeSet<u32>,
    out: &mut Model,
) -> Result<(), Wrong> {
    let mut items: BTreeMap<u32, Vec<On>> = BTreeMap::new();
    for e in out.bodies.iter().flat_map(|b| &b.entities) {
        let item = match e.entity {
            Entity::Face(f) => Item::Face(f),
            Entity::Edge(x) => Item::Edge(x),
            Entity::Vertex(v) => Item::Vertex(v),
            Entity::Region(_) | Entity::Shell(_) => continue,
        };
        let on = On { body: e.body, item };
        items.entry(e.id).or_default().push(on);
    }
    let mut w = Work {
        d,
        bodies: &out.bodies,
        items,
        letters: BTreeMap::new(),
        taken: BTreeSet::new(),
        doubled: BTreeSet::new(),
        listed: BTreeMap::new(),
    };
    let list = |path: &[&'static str]| -> Result<Vec<At<'t, 'a>>, Wrong> {
        let mut at = Some(root);
        for name in path {
            at = match at {
                Some(e) => e.only(name)?,
                None => None,
            };
        }
        let all = at.into_iter().flat_map(At::children);
        Ok(all
            .filter(|e| e.number().is_none_or(|id| !foreign.contains(&id)))
            .collect())
    };
    let r = &mut out.requirements;
    let datums = list(&["DatumDefinitions"])?;
    let mut letters = BTreeSet::new();
    for l in datums.iter().filter_map(|e| e.child("DatumLabel")) {
        if !letters.insert(l.text()) {
            w.doubled.insert(l.text().to_owned());
        }
    }
    for e in datums.iter().copied() {
        let read = w.datum(e);
        if let Some((datum, uuid)) = w.keep(e, read) {
            let record = Record::Datum(r.pmi.datums.len());
            note(&mut out.numbers, &mut r.marks, record, e, None, uuid);
            r.pmi.datums.push(datum);
        }
    }
    let targets = list(&["DatumTargetDefinitions"])?;
    for e in datums {
        w.targets_of(e);
    }
    for e in targets {
        let read = w.target(e);
        if let Some((target, uuid)) = w.keep(e, read) {
            let record = Record::Target(r.pmi.targets.len());
            note(&mut out.numbers, &mut r.marks, record, e, None, uuid);
            r.pmi.targets.push(target);
        }
    }
    for e in list(&["Characteristics", "CharacteristicNominals"])? {
        let read = w.characteristic(e);
        let Some(c) = w.keep(e, read) else { continue };
        let record = match c {
            Characteristic::Dimension(x) => {
                r.pmi.dimensions.push(x);
                Record::Dimension(r.pmi.dimensions.len() - 1)
            }
            Characteristic::Tolerance(x) => {
                r.pmi.tolerances.push(x);
                Record::Tolerance(r.pmi.tolerances.len() - 1)
            }
        };
        let mark = w.may(e, e, "CharacteristicDesignator");
        let designator = mark.and_then(|m| w.may(e, m, "Designator")).map(At::text);
        let uuid = mark.and_then(|m| {
            let read = may(m, "UUID").and_then(|u| u.map(identifier).transpose());
            w.d.uuid(e, "UUID", read)
        });
        note(&mut out.numbers, &mut r.marks, record, e, designator, uuid);
    }
    r.pmi.standard = w.standard(root);
    out.skipped.append(&mut w.d.skipped);
    Ok(())
}

/// Notes the number of the record read from `e`, and its mark if it has one.
fn note(
    numbers: &mut Vec<(Record, u32)>,
    marks: &mut Vec<Mark>,
    record: Record,
    e: At<'_, '_>,
    designator: Option<&str>,
    uuid: Option<Uuid>,
) {
    if let Some(id) = e.number() {
        numbers.push((record, id));
    }
    if designator.is_some() || uuid.is_some() {
        marks.push(Mark {
            record,
            designator: designator.unwrap_or_default().to_owned(),
            uuid,
        });
    }
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

enum Characteristic {
    Dimension(Dimension<On>),
    Tolerance(Tolerance<On>),
}

fn material(e: Option<At<'_, '_>>) -> R<Option<Material>> {
    match e.map(At::text) {
        // Without a modifier a tolerance or datum applies regardless of size.
        None | Some("NONE" | "REGARDLESS") => Ok(None),
        Some("MAXIMUM") => Ok(Some(Material::Maximum)),
        Some("LEAST") => Ok(Some(Material::Least)),
        Some(other) => Err(Unread::word(other)),
    }
}

impl<'t, 'a> Work<'_, 't, 'a> {
    /// What is read of `e`; otherwise `e` is named as not read.
    fn keep<T>(&mut self, e: At<'t, 'a>, read: R<T>) -> Option<T> {
        match read {
            Ok(x) => Some(x),
            Err(why) => {
                self.name(e, e.name(), why);
                None
            }
        }
    }

    fn name(&mut self, of: At<'t, 'a>, element: &str, why: Unread) {
        self.d.note(of, element, why);
    }

    /// The child `name` of `e`, a part of `of`; two are named and none is taken.
    fn may(&mut self, of: At<'t, 'a>, e: At<'t, 'a>, name: &'static str) -> Option<At<'t, 'a>> {
        may(e, name).unwrap_or_else(|why| {
            self.name(of, name, why);
            None
        })
    }

    /// Names a target that the datum `e` lists and that is no target of the document.
    fn targets_of(&mut self, e: At<'t, 'a>) {
        // The datum is named already if its list cannot be read.
        for id in self.d.list(e, "DatumTargetIds").unwrap_or_default() {
            let there = self.d.by_id.get(&id);
            if there.is_none_or(|t| t.name() != "DatumTarget") {
                self.name(e, "DatumTargetIds", Unread::Reference(id));
            }
        }
    }

    /// Names the entities that `n` lists itself where they are not those of its features, `items`.
    fn again(&mut self, n: At<'t, 'a>, items: &[On]) -> R<()> {
        let ids = self.d.list(n, "EntityInternalIds")?;
        if ids.is_empty() {
            return Ok(());
        }
        self.d.spend(items.len())?;
        let entity = |on: &On| match on.item {
            Item::Centre(f) => (on.body, Item::Face(f)),
            item => (on.body, item),
        };
        let own: BTreeSet<_> = items.iter().map(entity).collect();
        let mut same = true;
        for id in ids {
            let on = self.items.get(&id).map_or(&[][..], Vec::as_slice);
            self.d.spend(on.len())?;
            same &= !on.is_empty() && on.iter().all(|on| own.contains(&entity(on)));
        }
        if !same {
            let name = "EntityInternalIds";
            self.name(n, name, Unread::Undecided(name));
        }
        Ok(())
    }

    /// Names the elements of `e` that are not `known`.
    fn rest(&mut self, of: At<'t, 'a>, e: At<'t, 'a>, known: &[&str]) {
        for c in e.children() {
            let name = c.name();
            // `false` is what leaving the element out says.
            let says = !matches!(c.text(), "false" | "0");
            if says && !ASIDE.contains(&name) && !known.contains(&name) {
                self.name(of, name, Unread::kind_of(c));
            }
        }
    }

    /// The items of the feature nominal `f`, a group's those of its members.
    fn feature(&mut self, f: At<'t, 'a>) -> R<Vec<On>> {
        let mut out = Vec::new();
        let mut seen = BTreeSet::new();
        let mut open = vec![f];
        while let Some(f) = open.pop() {
            let id = f.number().ok_or(Unread::Id)?;
            if !f.name().ends_with("FeatureNominal") {
                return Err(Unread::Reference(id));
            }
            // Entities of another document: the feature is not whole.
            if let Some(x) = may(f, "EntityExternalIds")? {
                return Err(Unread::kind_of(x));
            }
            self.d.spend(1)?;
            if !seen.insert(id) {
                continue;
            }
            for e in self.d.list(f, "EntityInternalIds")? {
                // An entity of a body that is not read, or a note's: the feature is not whole.
                let on = self.items.get(&e).ok_or(Unread::Reference(e))?;
                out.extend_from_slice(on);
            }
            let members = self.d.list(f, "FeatureNominalIds")?;
            for m in members.iter().rev() {
                open.push(self.d.at(*m)?);
            }
        }
        self.d.spend(out.len())?;
        let mut seen = BTreeSet::new();
        out.retain(|on| seen.insert(*on));
        if out.is_empty() {
            return Err(Unread::NoItems);
        }
        Ok(out)
    }

    /// The items of each feature `of` lists.
    fn features(&mut self, of: At<'t, 'a>) -> R<Vec<Vec<On>>> {
        let ids = self.d.list(of, "FeatureNominalIds")?;
        let mut out = Vec::with_capacity(ids.len());
        for id in ids {
            let f = self.d.at(id)?;
            out.push(self.feature(f)?);
        }
        if out.is_empty() {
            return Err(Unread::NoItems);
        }
        Ok(out)
    }

    fn datum(&mut self, e: At<'t, 'a>) -> R<(Datum<On>, Option<Uuid>)> {
        let id = e.number().ok_or(Unread::Id)?;
        let letters = need(e, "DatumLabel")?.text().to_owned();
        if letters.is_empty() || self.taken.contains(&letters) {
            return Err(Unread::word(&letters));
        }
        let items = self.features(e)?.into_iter().flatten().collect();
        let targets = self.d.list(e, "DatumTargetIds")?;
        let uuid = self.d.uuid(e, PERSISTENT_ID, persistent(e));
        // Only now: a frame or target may only name a datum that is read.
        self.taken.insert(letters.clone());
        self.letters.insert(id, letters.clone());
        for t in targets {
            let letters = self.d.copy(&letters)?;
            self.listed
                .entry(t)
                .and_modify(|l| {
                    l.take_if(|l| *l != letters);
                })
                .or_insert(Some(letters));
        }
        Ok((Datum { letters, items }, uuid))
    }

    /// The datums of the frame `d/DatumReferenceFrameId` names, in order, for the characteristic
    /// `of`.
    fn frame(&mut self, of: At<'t, 'a>, d: At<'t, 'a>) -> R<Vec<Compartment>> {
        let Some(r) = may(d, "DatumReferenceFrameId")? else {
            return Ok(Vec::new());
        };
        let f = self.d.follow(r)?;
        if f.name() != "DatumReferenceFrame" {
            return Err(Unread::Reference(f.number().ok_or(Unread::Id)?));
        }
        self.rest(of, f, &["Datums"]);
        let mut out: Vec<(usize, Compartment)> = Vec::new();
        for x in may(f, "Datums")?.into_iter().flat_map(At::children) {
            self.d.spend(1)?;
            let rank = need(need(x, "Precedence")?, "PrecedenceEnum")?.text();
            let rank = ["PRIMARY", "SECONDARY", "TERTIARY"]
                .iter()
                .position(|p| *p == rank)
                .ok_or_else(|| Unread::word(rank))?;
            self.rest(of, x, &["Precedence", "SimpleDatum", "CompoundDatum"]);
            let all = if let Some(s) = may(x, "SimpleDatum")? {
                if x.child("CompoundDatum").is_some() {
                    return Err(Unread::Undecided("CompoundDatum"));
                }
                vec![self.simple(of, s)?]
            } else {
                let mut all = Vec::new();
                let compound = need(x, "CompoundDatum")?;
                self.rest(of, compound, &["Datum"]);
                for c in compound.children() {
                    if c.name() == "Datum" {
                        self.d.spend(1)?;
                        all.push(self.simple(of, need(c, "SimpleDatum")?)?);
                    }
                }
                all
            };
            if all.is_empty() || out.iter().any(|o| o.0 == rank) {
                return Err(Unread::kind_of(x));
            }
            out.push((rank, Compartment(all)));
        }
        out.sort_by_key(|o| o.0);
        if out.is_empty() {
            return Err(Unread::Missing("Datums"));
        }
        // A second datum without a first is not the first.
        if out.iter().enumerate().any(|(k, o)| o.0 != k) {
            return Err(Unread::Undecided("Precedence"));
        }
        Ok(out.into_iter().map(|o| o.1).collect())
    }

    fn simple(&mut self, of: At<'t, 'a>, s: At<'t, 'a>) -> R<DatumRef> {
        let d = self.d.follow(need(s, "DatumDefinitionId")?)?;
        let id = d.number().ok_or(Unread::Id)?;
        let letters = self.letters.get(&id).ok_or(Unread::Reference(id))?;
        let letters = self.d.copy(letters)?;
        // The feature as it is made says something else than its nominal.
        if may(s, "ReferencedComponent")?.is_some_and(|c| c.text() != "NOMINAL") {
            self.name(of, "ReferencedComponent", Unread::word("ACTUAL"));
        }
        self.rest(
            of,
            s,
            &[
                "DatumDefinitionId",
                "MaterialModifier",
                "ReferencedComponent",
            ],
        );
        Ok(DatumRef {
            letters,
            material: material(may(s, "MaterialModifier")?)?,
        })
    }

    fn characteristic(&mut self, n: At<'t, 'a>) -> R<Characteristic> {
        let kind = n
            .name()
            .strip_suffix("CharacteristicNominal")
            .ok_or_else(|| Unread::kind_of(n))?;
        let d = self.d.follow(need(n, "CharacteristicDefinitionId")?)?;
        if d.name().strip_suffix("CharacteristicDefinition") != Some(kind) {
            return Err(Unread::kind_of(d));
        }
        if let Some((_, k)) = KINDS.iter().find(|(name, _)| *name == kind) {
            return self.tolerance(n, d, *k).map(Characteristic::Tolerance);
        }
        self.beside(n)?;
        self.designated(n, d);
        let size = SIZES.iter().find(|(name, _)| *name == kind).map(|s| s.1);
        let (measured, quantity) = match (size, kind) {
            (Some(size), _) => {
                let mut features = self.features(n)?;
                self.again(n, &features.concat())?;
                let measured = if features.len() == 1 {
                    let items = features.swap_remove(0);
                    Measured::Size { size, items }
                } else {
                    Measured::Pattern { size, features }
                };
                (measured, Quantity::Length)
            }
            (None, "DistanceBetween") => {
                let [from, to] = self.pair(n)?;
                self.straight(n, &from, &to)?;
                let measured = Measured::Distance {
                    location: Location::Linear,
                    from,
                    to,
                };
                (measured, Quantity::Length)
            }
            (None, "AngleBetween") => {
                let [from, to] = self.pair(n)?;
                // In a plane it is the angle of what the two look like there.
                match need(n, "AnalysisMode")?.text() {
                    "THREEDIMENSIONAL" => {}
                    other => return Err(Unread::word(other)),
                }
                (Measured::Angle { from, to }, Quantity::Angle)
            }
            _ => return Err(Unread::kind_of(n)),
        };
        self.dimension(n, d, measured, quantity)
            .map(Characteristic::Dimension)
    }

    /// Names what the nominal `n` says beside what is read of it.
    ///
    /// # Errors
    ///
    /// For a characteristic that holds in a zone of its features only, which no record says.
    fn beside(&mut self, n: At<'t, 'a>) -> R<()> {
        if let Some(z) = may(n, "FeatureZoneIds")? {
            return Err(Unread::kind_of(z));
        }
        self.rest(
            n,
            n,
            &[
                "CharacteristicDefinitionId",
                "FeatureNominalIds",
                "FeatureNominalPairs",
                "TargetValue",
                // The same in another unit.
                "TargetDualValue",
                "AnalysisMode",
                "AnalysisVector",
                // The entities of the features again ([`Self::again`]).
                "EntityInternalIds",
                // The record's mark, and a tolerance's name.
                "CharacteristicDesignator",
                // The normal of the plane of a line profile's own curve.
                "Vector",
            ],
        );
        Ok(())
    }

    /// Whether the distance `n` between `from` and `to` is the straight one, as a record's is.
    /// One along a direction is too, where that is the one the two are apart in: a plane's
    /// normal, or square to two parallel axes.
    fn straight(&self, n: At<'t, 'a>, from: &[On], to: &[On]) -> R<()> {
        let mode = need(n, "AnalysisMode")?.text();
        if mode == "THREEDIMENSIONAL" {
            return Ok(());
        }
        if mode == "ONEDIMENSIONAL" {
            let stated = direction(need(n, "AnalysisVector")?)?;
            if self
                .apart(from, to)
                .is_some_and(|own| dot(own, stated).abs() > 1.0 - 1e-9)
            {
                return Ok(());
            }
        }
        Err(Unread::word(mode))
    }

    /// The direction in which `from` and `to` are apart, where their shapes have one.
    fn apart(&self, from: &[On], to: &[On]) -> Option<V3> {
        enum End {
            Plane(V3),
            Axis(V3, V3),
            Other,
        }
        let vec = |v: UnitVec3| [v.x, v.y, v.z];
        let end = |on: &[On]| {
            // Several may be apart in several directions.
            let [on] = on else {
                return self.parallel(on).map(End::Plane);
            };
            let (Item::Face(f) | Item::Centre(f)) = on.item else {
                return Some(End::Other);
            };
            let face = self.bodies.get(on.body)?.built.body.face(f)?;
            Some(match face.surface() {
                Surface::Plane(p) => End::Plane(vec(p.frame().z())),
                Surface::Cylinder(c) => {
                    let o = c.frame().origin();
                    End::Axis([o.x, o.y, o.z], vec(c.frame().z()))
                }
                _ => End::Other,
            })
        };
        match (end(from)?, end(to)?) {
            (End::Plane(a), End::Plane(b)) => (dot(a, b).abs() > 1.0 - 1e-9).then_some(a),
            (End::Plane(a), _) | (_, End::Plane(a)) => Some(a),
            (End::Axis(p, a), End::Axis(q, b)) if dot(a, b).abs() > 1.0 - 1e-9 => {
                let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
                unit(moved(d, a, -dot(d, a)))
            }
            _ => None,
        }
    }

    /// The normal that all of `on` have, if they are planes.
    fn parallel(&self, on: &[On]) -> Option<V3> {
        let mut normal: Option<V3> = None;
        for on in on {
            let (Item::Face(f) | Item::Centre(f)) = on.item else {
                return None;
            };
            let Surface::Plane(p) = self.bodies.get(on.body)?.built.body.face(f)?.surface() else {
                return None;
            };
            let z = p.frame().z();
            let z = [z.x, z.y, z.z];
            if dot(*normal.get_or_insert(z), z).abs() <= 1.0 - 1e-9 {
                return None;
            }
        }
        normal
    }

    /// Names the balloon number of the definition `d` where the nominal `n` has another: the
    /// record has the nominal's.
    fn designated(&mut self, n: At<'t, 'a>, d: At<'t, 'a>) {
        let name = "CharacteristicDesignator";
        let of = |e: At<'t, 'a>| Some(e.child(name)?.child("Designator")?.text());
        if d.child(name).is_some() && of(n) != of(d) {
            self.name(n, name, Unread::Undecided(name));
        }
    }

    /// The items at the two ends of a distance or angle. A single cylinder is there by its
    /// axis, as QIF measures from it.
    fn pair(&mut self, n: At<'t, 'a>) -> R<[Vec<On>; 2]> {
        let ends = if let Some(p) = may(n, "FeatureNominalPairs")? {
            if n.child("FeatureNominalIds").is_some() {
                let name = "FeatureNominalIds";
                self.name(n, name, Unread::word(name));
            }
            let mut pairs = p.children();
            let (Some(one), None) = (pairs.next(), pairs.next()) else {
                return Err(Unread::kind_of(p));
            };
            [
                self.d.follow(need(one, "FirstFeature")?)?,
                self.d.follow(need(one, "SecondFeature")?)?,
            ]
        } else {
            // Some systems list the two where the schema's text wants a pair.
            let ids = self.d.list(n, "FeatureNominalIds")?;
            let [a, b] = ids.as_slice() else {
                return Err(Unread::Missing("FeatureNominalPairs"));
            };
            [self.d.at(*a)?, self.d.at(*b)?]
        };
        let distance = n.name().starts_with("Distance");
        let mut out = [Vec::new(), Vec::new()];
        for (slot, f) in out.iter_mut().zip(ends) {
            *slot = self.feature(f)?;
            if let ([on], "CylinderFeatureNominal", true) =
                (slot.as_mut_slice(), f.name(), distance)
                && let Item::Face(face) = on.item
            {
                on.item = Item::Centre(face);
            }
        }
        self.again(n, &out.concat())?;
        Ok(out)
    }

    /// The value `e` states of a requirement, in mm or radians.
    fn value(&self, e: At<'t, 'a>, quantity: Quantity) -> R<f64> {
        let unit = match quantity {
            Quantity::Length => e.given("linearUnit"),
            Quantity::Angle => e.given("angularUnit"),
        };
        let factor = self.d.units.pmi(quantity, unit).ok_or(Unread::Unit)?;
        super::units::scaled(e.text(), factor).ok_or(Unread::Number)
    }

    fn dimension(
        &mut self,
        n: At<'t, 'a>,
        d: At<'t, 'a>,
        measured: Measured<On>,
        quantity: Quantity,
    ) -> R<Dimension<On>> {
        let value = self.value(need(n, "TargetValue")?, quantity)?;
        let qualifier = match may(d, "DimensionType")?.map(At::text) {
            None => None,
            Some("BASIC_OR_TED") => Some(Qualifier::Theoretical),
            Some("REFERENCE_OR_AUXILIARY") => Some(Qualifier::Auxiliary),
            Some(other) => return Err(Unread::word(other)),
        };
        let toleranced = may(d, "Tolerance")?;
        let fit = may(d, "LimitsAndFitsSpecification")?;
        let free = may(d, "NonTolerance")?;
        if [toleranced, fit, free].iter().flatten().count() > 1 {
            return Err(Unread::Undecided("Tolerance"));
        }
        let limits = if let Some(t) = toleranced {
            self.rest(
                n,
                t,
                &[
                    "MaxValue",
                    "MinValue",
                    "DefinedAsLimit",
                    // The same in another unit.
                    "MaxDualValue",
                    "MinDualValue",
                ],
            );
            // One side alone, or a tolerance stated elsewhere, is no pair of deviations.
            let upper = self.value(need(t, "MaxValue")?, quantity)?;
            let lower = self.value(need(t, "MinValue")?, quantity)?;
            let from = if boolean(need(t, "DefinedAsLimit")?.text())? {
                value
            } else {
                0.0
            };
            let (upper, lower) = (upper - from, lower - from);
            if lower > upper {
                return Err(Unread::Number);
            }
            Some(Limits::Deviations { upper, lower })
        } else if let Some(f) = fit {
            Some(Limits::Fit {
                deviation: self.d.copy(need(f, "FormVariance")?.text())?,
                grade: self.d.copy(need(f, "Grade")?.text())?,
            })
        } else {
            need(d, "NonTolerance")?;
            None
        };
        self.rest(
            n,
            d,
            &[
                "DimensionType",
                "Tolerance",
                "LimitsAndFitsSpecification",
                "NonTolerance",
                "CharacteristicDesignator",
            ],
        );
        Ok(Dimension {
            measured,
            value,
            limits,
            qualifier,
            datum: None,
        })
    }

    fn tolerance(&mut self, n: At<'t, 'a>, d: At<'t, 'a>, kind: ToleranceKind) -> R<Tolerance<On>> {
        let items: Vec<On> = {
            let mut seen = BTreeSet::new();
            let all = self.features(n)?.into_iter().flatten();
            all.filter(|on| seen.insert(*on)).collect()
        };
        self.beside(n)?;
        self.designated(n, d);
        self.again(n, &items)?;
        let mut segments = Vec::new();
        for nth in [
            "SecondCompositeSegment",
            "ThirdCompositeSegment",
            "FourthCompositeSegment",
        ] {
            let whole =
                |c: &At<'_, '_>| c.name().starts_with(nth) && c.name().ends_with("Definition");
            let mut all = d.children().filter(whole);
            segments.push(all.next());
            if all.next().is_some() {
                return Err(Unread::Repeated(nth));
            }
        }
        // A third without a second is not the second.
        if !segments.is_sorted_by_key(Option::is_none) {
            return Err(Unread::Undecided("CompositeSegment"));
        }
        // From the last frame up: each holds the one below it.
        let mut below: Vec<Tolerance<On>> = Vec::new();
        for s in segments.into_iter().rev().flatten() {
            self.d.spend(items.len())?;
            let t = self.one_frame(n, s, kind, items.clone(), below)?;
            below = vec![t];
        }
        let mut t = self.one_frame(n, d, kind, items, below)?;
        let name = self.may(n, n, "Name").map_or("", At::text);
        t.name = self.d.copy(name)?;
        Ok(t)
    }

    /// The frame that `d`, a definition or a segment of one, states.
    fn one_frame(
        &mut self,
        n: At<'t, 'a>,
        d: At<'t, 'a>,
        kind: ToleranceKind,
        items: Vec<On>,
        lower: Vec<Tolerance<On>>,
    ) -> R<Tolerance<On>> {
        if let Some(c) = d
            .children()
            .find(|c| ANOTHER.contains(&c.name()) && !matches!(c.text(), "false" | "0"))
        {
            return Err(Unread::kind_of(c));
        }
        let value_mm = self.value(need(d, "ToleranceValue")?, Quantity::Length)?;
        // Zero is one, at a material condition: the bonus alone.
        if value_mm < 0.0 {
            return Err(Unread::Number);
        }
        let zone = match may(d, "ZoneShape")? {
            None => None,
            Some(z) => {
                let mut all = z.children();
                match (all.next(), all.next()) {
                    (Some(one), None) => Some(one),
                    _ => return Err(Unread::Undecided("ZoneShape")),
                }
            }
        };
        let zone = match zone {
            None if SHAPED.contains(&kind) => return Err(Unread::Missing("ZoneShape")),
            None => Zone::Width,
            Some(z) => match z.name() {
                "DiametricalZone" => Zone::Diameter,
                "SphericalZone" => Zone::SphericalDiameter,
                "NonDiametricalZone" | "PlanarZone" => Zone::Width,
                _ => return Err(Unread::kind_of(z)),
            },
        };
        let known = [
            "ToleranceValue",
            "ZoneShape",
            "MaterialCondition",
            "DatumReferenceFrameId",
            "CharacteristicDesignator",
            // The same in another unit.
            "ToleranceDualValue",
        ];
        for c in d
            .children()
            .filter(|c| c.name().contains("CompositeSegment"))
        {
            // Read as a frame below, unless it is one of a kind with none.
            if !c.name().ends_with("Definition") {
                self.name(n, c.name(), Unread::kind_of(c));
            }
        }
        let segments: Vec<&str> = d
            .children()
            .map(At::name)
            .filter(|c| c.contains("CompositeSegment"))
            .collect();
        let known: Vec<&str> = known.into_iter().chain(segments).collect();
        self.rest(n, d, &known);
        Ok(Tolerance {
            kind,
            name: String::new(),
            value_mm,
            zone,
            material: material(may(d, "MaterialCondition")?)?,
            datums: self.frame(n, d)?,
            items,
            lower,
        })
    }

    fn target(&mut self, e: At<'t, 'a>) -> R<(Target<On>, Option<Uuid>)> {
        let id = e.number().ok_or(Unread::Id)?;
        let label = need(e, "DatumTargetLabel")?.text();
        // The datum that lists the target, or else the one its label begins with.
        let letters = label.trim_end_matches(|c: char| c.is_ascii_digit());
        let datum = match self.listed.get(&id) {
            // Two datums list it, or the one that does is not the one it is named after.
            Some(None) => return Err(Unread::Undecided("DatumTargetIds")),
            Some(Some(d))
                if d != letters
                    && self.taken.contains(letters)
                    && !label.starts_with(d.as_str()) =>
            {
                return Err(Unread::Undecided("DatumTargetLabel"));
            }
            Some(Some(d)) => d.clone(),
            None if self.doubled.contains(letters) => {
                return Err(Unread::Undecided("DatumTargetLabel"));
            }
            None => self.taken.get(letters).cloned().ok_or(Unread::NoItems)?,
        };
        let own = label.strip_prefix(datum.as_str()).unwrap_or(label);
        if own.is_empty() {
            return Err(Unread::word(label));
        }
        let zone = self.d.follow(need(e, "TargetZoneId")?)?;
        let own_feature = may(e, "FeatureNominalId")?;
        let of_zone = may(zone, "SurfaceFeatureNominalId")?;
        if let (Some(a), Some(b)) = (own_feature, of_zone)
            && reference(a)? != reference(b)?
        {
            return Err(Unread::Undecided("FeatureNominalId"));
        }
        let feature = own_feature
            .or(of_zone)
            .map(|f| self.d.follow(f))
            .transpose()?;
        let movable = may(e, "MovableDatumTarget")?
            .map(|m| direction(need(m, "DatumTargetTranslationDirection")?))
            .transpose()?;
        let kind = self.zone(zone, feature, movable)?;
        // A target on faces or an edge has no place for it.
        if movable.is_some() && !matches!(kind, TargetKind::Placed { .. }) {
            let name = "MovableDatumTarget";
            self.name(e, name, Unread::word(name));
        }
        Ok((
            Target {
                datum,
                id: own.to_owned(),
                kind,
            },
            self.d.uuid(e, PERSISTENT_ID, persistent(e)),
        ))
    }

    /// What the feature zone `z` is of a datum target.
    fn zone(
        &mut self,
        z: At<'t, 'a>,
        feature: Option<At<'t, 'a>>,
        movable: Option<V3>,
    ) -> R<TargetKind<On>> {
        let mut entities = |name: &'static str| -> R<Vec<On>> {
            let mut out = Vec::new();
            for id in self.d.list(z, name)? {
                out.extend_from_slice(self.items.get(&id).ok_or(Unread::Reference(id))?);
            }
            Ok(out)
        };
        let (faces, edges) = (entities("FaceIds")?, entities("EdgeIds")?);
        if z.name() == "FeatureZoneAreaIrregular" {
            return if faces.is_empty() {
                Err(Unread::NoItems)
            } else {
                Ok(TargetKind::Area(faces))
            };
        }
        if let Some(c) = may(z, "CurveIds")? {
            return Err(Unread::kind_of(c));
        }
        if !edges.is_empty() {
            // Round an area they are its outline.
            return if z.name().starts_with("FeatureZoneCurve") && faces.is_empty() {
                Ok(TargetKind::Curve(edges))
            } else {
                Err(Unread::word("EdgeIds"))
            };
        }
        // A point and a line lie on a plane whose normal is theirs.
        let normal = || -> R<V3> {
            let f = feature.ok_or(Unread::Missing("FeatureNominalId"))?;
            direction(need(f, "Normal")?)
        };
        let round = |d: &Document<'t, 'a>| -> R<(V3, f64, V3)> {
            let c = need(z, "Circle")?;
            Ok((
                d.point(need(c, "CenterPoint")?)?,
                d.size(c, "Diameter")?,
                direction(need(c, "Normal")?)?,
            ))
        };
        let (shape, origin, n, x) = match z.name() {
            "FeatureZonePoint" => {
                let p = self.d.point(need(z, "Point")?)?;
                (TargetShape::Point, p, normal()?, None)
            }
            "FeatureZoneCurveLine" => {
                let l = need(z, "Line")?;
                let a = self.d.point(need(l, "StartPoint")?)?;
                let b = self.d.point(need(l, "EndPoint")?)?;
                let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let x = unit(ab).ok_or(Unread::Degenerate)?;
                let length = ab[0] * x[0] + ab[1] * x[1] + ab[2] * x[2];
                let middle = moved(a, x, 0.5 * length);
                (TargetShape::Line { length }, middle, normal()?, Some(x))
            }
            "FeatureZoneAreaCircular" => {
                let (c, diameter, n) = round(self.d)?;
                (TargetShape::Circle { diameter }, c, n, None)
            }
            "FeatureZoneCurveCircular" => {
                let (c, diameter, n) = round(self.d)?;
                (TargetShape::CircularCurve { diameter }, c, n, None)
            }
            "FeatureZoneAreaRectangular" => {
                let r = need(z, "Rectangle")?;
                let (length, width) = (self.d.size(r, "Length")?, self.d.size(r, "Width")?);
                let x = direction(need(r, "LengthDirection")?)?;
                let y = direction(need(r, "WidthDirection")?)?;
                if dot(x, y).abs() > 1e-9 {
                    return Err(Unread::Undecided("WidthDirection"));
                }
                let corner = self.d.point(need(r, "CornerPoint")?)?;
                let middle = moved(moved(corner, x, 0.5 * length), y, 0.5 * width);
                let n = unit(cross(x, y)).ok_or(Unread::Degenerate)?;
                (TargetShape::Rectangle { length, width }, middle, n, Some(x))
            }
            _ => return Err(Unread::kind_of(z)),
        };
        let vec = |v: V3| Vec3::new(v[0], v[1], v[2]);
        // Where nothing says the length direction, any one across the normal.
        let x = x.unwrap_or_else(|| {
            if n[0].abs() < 0.9 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            }
        });
        let at = Frame::new(Point3::new(origin[0], origin[1], origin[2]), vec(n), vec(x))
            .ok_or(Unread::Degenerate)?;
        Ok(TargetKind::Placed {
            shape,
            at,
            on: match feature {
                Some(f) => self.feature(f)?,
                None => faces,
            },
            movable,
        })
    }

    /// The standard the characteristics follow, if it is one a part can state. Any other is named.
    fn standard(&mut self, root: At<'t, 'a>) -> Option<Standard> {
        let c = root.child("Characteristics")?;
        match self.stated(c) {
            Ok(s) => s,
            Err(why) => {
                self.name(c, "FormalStandardId", why);
                None
            }
        }
    }

    fn stated(&mut self, characteristics: At<'t, 'a>) -> R<Option<Standard>> {
        let Some(id) = may(characteristics, "FormalStandardId")? else {
            return Ok(None);
        };
        let s = self.d.follow(id)?;
        if s.name() != "Standard" {
            return Err(Unread::Reference(s.number().ok_or(Unread::Id)?));
        }
        let designator = need(s, "Designator")?.text();
        let organization = need(s, "Organization")?;
        let Some(organization) = may(organization, "StandardsOrganizationEnum")? else {
            // As a part without a standard is written: the element is required.
            return if designator == "not stated" {
                Ok(None)
            } else {
                Err(Unread::word(designator))
            };
        };
        // Written `ASME Y14.5-2009`, `Y14.5 2009`, or `Y14.5` and a year of its own.
        let year = may(s, "Year")?.map_or("", At::text);
        self.d.spend(designator.len() + year.len())?;
        let words = || {
            let split = |c: char| !c.is_ascii_alphanumeric() && c != '.';
            designator.split(split).chain(year.split(split))
        };
        let has = |names: &[&str]| words().any(|w| names.contains(&w));
        // An edition by its year; two years are no edition.
        let is_year = |w: &&str| w.len() == 4 && (w.starts_with("19") || w.starts_with("20"));
        let mut years = words()
            .filter(is_year)
            .filter(|w| w.bytes().all(|c| c.is_ascii_digit()));
        let edition = years.next();
        if years.any(|y| Some(y) != edition) {
            return Err(Unread::Undecided("Year"));
        }
        let y14 = has(&["Y14.5", "Y14.5M"]);
        match (organization.text(), edition) {
            ("ASME", Some("2009")) if y14 => Ok(Some(Standard::Asme2009)),
            ("ASME", Some("1994")) if y14 => Ok(Some(Standard::Asme1994)),
            ("ISO", _) if has(&["1101"]) => Ok(Some(Standard::Iso1101)),
            _ => Err(Unread::word(designator)),
        }
    }
}
