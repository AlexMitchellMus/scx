// Written for solidcorex. Apache-2.0.
//! Geometric validation properties (CAx-IF recommended practice): the volume, surface area and
//! centroid of a part, written beside its shape so a reader can check what it built, and read
//! back by [`validation_properties`].
//!
//! A property is a `PROPERTY_DEFINITION` named `geometric validation property` on the part's
//! `PRODUCT_DEFINITION_SHAPE`, with a `PROPERTY_DEFINITION_REPRESENTATION` to a
//! `REPRESENTATION` of one `MEASURE_REPRESENTATION_ITEM` (`volume measure`, `surface area
//! measure`) or one `CARTESIAN_POINT` (`centre point`). The measures are in SI base units
//! (cubic and square metres, so no prefix is left to read): the unit says what the number is.
//! The centroid is in the context's millimetres, like every coordinate.
//!
//! The values come from [`scx_mass::mass`] at the accuracy the caller asks for, and are written
//! only where the integrator's own estimate is within it; otherwise the part is listed in
//! [`Written::omitted`](super::Written::omitted) with the cause.

use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_mass::{MassError, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::{Exchange, P21Error, Writer};

/// Cubic metres per cubic millimetre.
const M3_PER_MM3: f64 = 1e-9;
/// Square metres per square millimetre.
const M2_PER_MM2: f64 = 1e-6;

/// The validation properties a part's bodies have, in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Validation {
    /// The part (its index in the list written).
    pub part: usize,
    /// The volume of its solids, mm^3; `None` when it has none.
    pub volume: Option<f64>,
    /// The area of its boundary (sheets included), mm^2.
    pub area: f64,
    /// The centroid of its solids' volume; `None` when it has none.
    pub centroid: Option<[f64; 3]>,
    /// The integrator's error estimate of the volume.
    pub volume_error: f64,
    /// The integrator's error estimate of the area.
    pub area_error: f64,
}

/// The sums of a part's bodies.
pub(crate) fn totals(
    part: usize,
    bodies: &[&Brep],
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Validation, MassError> {
    let spec = MassSpec::new(accuracy).with_about(Point3::new(0.0, 0.0, 0.0));
    let (mut volume, mut area, mut first) = (0.0, 0.0, [0.0; 3]);
    let (mut volume_error, mut area_error) = (0.0, 0.0);
    for b in bodies.iter().filter(|b| b.faces().len() > 0) {
        let m = mass(b, &spec, scratch, budget, stop)?;
        volume += m.volume;
        area += m.area;
        first = [
            first[0] + m.first.x,
            first[1] + m.first.y,
            first[2] + m.first.z,
        ];
        volume_error += m.error.volume;
        area_error += m.error.area;
    }
    let solid = volume > 0.0;
    Ok(Validation {
        part,
        volume: solid.then_some(volume),
        area,
        centroid: solid.then(|| first.map(|x| x / volume)),
        volume_error,
        area_error,
    })
}

/// Whether the estimate is within `accuracy` of the value: what "proved" means for a number the
/// integrator estimates.
pub(crate) fn within(v: &Validation, accuracy: RelAccuracy) -> bool {
    let a = accuracy.get();
    v.volume.is_none_or(|x| v.volume_error <= a * x.abs()) && v.area_error <= a * v.area.abs()
}

fn s(text: &str) -> Param {
    Param::Str(text.to_owned())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

/// Writes `v` on the part's `PRODUCT_DEFINITION_SHAPE` `pds`, in the context `ctx`.
pub(crate) fn write(
    w: &mut Writer,
    v: &Validation,
    name: &str,
    pds: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let property = |w: &mut Writer, what: &str, rep_name: &str, item: u64| {
        let rep = w.add_distinct(Instance::simple(
            "REPRESENTATION",
            vec![s(rep_name), Param::List(vec![r(item)]), r(ctx)],
        ))?;
        let pd = w.add_distinct(Instance::simple(
            "PROPERTY_DEFINITION",
            vec![
                s("geometric validation property"),
                s(&format!("{what} of {name}")),
                r(pds),
            ],
        ))?;
        w.add_distinct(Instance::simple(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![r(pd), r(rep)],
        ))
        .map(|_| ())
    };
    if let Some(volume) = v.volume {
        let unit = w.add(Instance::complex(vec![
            Record::new("NAMED_UNIT", vec![Param::Derived]),
            Record::new(
                "SI_UNIT",
                vec![Param::Unset, Param::Enum("CUBIC_METRE".into())],
            ),
            Record::new("VOLUME_UNIT", vec![]),
        ]))?;
        let item = w.add_distinct(Instance::simple(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                s("volume measure"),
                Param::typed("VOLUME_MEASURE", Param::Real(volume * M3_PER_MM3)),
                r(unit),
            ],
        ))?;
        property(w, "volume", "volume", item)?;
    }
    let unit = w.add(Instance::complex(vec![
        Record::new("AREA_UNIT", vec![]),
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new(
            "SI_UNIT",
            vec![Param::Unset, Param::Enum("SQUARE_METRE".into())],
        ),
    ]))?;
    let item = w.add_distinct(Instance::simple(
        "MEASURE_REPRESENTATION_ITEM",
        vec![
            s("surface area measure"),
            Param::typed("AREA_MEASURE", Param::Real(v.area * M2_PER_MM2)),
            r(unit),
        ],
    ))?;
    property(w, "area", "surface area", item)?;
    if let Some(c) = v.centroid {
        let item = w.add_distinct(Instance::simple(
            "CARTESIAN_POINT",
            vec![
                s("centre point"),
                Param::List(c.iter().map(|x| Param::Real(*x)).collect()),
            ],
        ))?;
        property(w, "centroid", "centroid", item)?;
    }
    Ok(())
}

/// The validation properties a file carries on a `PRODUCT_DEFINITION_SHAPE`, in millimetres:
/// what [`write`](super::write) wrote and any file that states the same entities with an SI
/// unit without a prefix. A measure whose unit is anything else is not read.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FileValidation {
    /// The `PRODUCT_DEFINITION_SHAPE` the properties are on.
    pub definition: u64,
    /// The volume, mm^3.
    pub volume: Option<f64>,
    /// The surface area, mm^2.
    pub area: Option<f64>,
    /// The centroid, mm.
    pub centroid: Option<[f64; 3]>,
}

/// The factor from the measure's unit to square or cubic millimetres: an SI unit with no
/// prefix of the base `want`.
fn si_factor(ex: &Exchange, unit: &Param, want: &str, per_mm: f64) -> Option<f64> {
    let u = ex.get(unit.as_ref_id()?)?;
    let si = u.record("SI_UNIT")?;
    (matches!(si.first(), Some(Param::Unset)) && si.get(1)?.as_enum() == Some(want))
        .then_some(1.0 / per_mm)
}

/// Reads the geometric validation properties of `ex`, in entity order of their definitions.
#[must_use]
pub fn validation_properties(ex: &Exchange) -> Vec<FileValidation> {
    let mut out: Vec<FileValidation> = Vec::new();
    for (_, e) in ex.instances() {
        let Some(link) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let (Some(pd), Some(rep)) = (
            link.first()
                .and_then(Param::as_ref_id)
                .and_then(|id| ex.get(id)),
            link.get(1)
                .and_then(Param::as_ref_id)
                .and_then(|id| ex.get(id)),
        ) else {
            continue;
        };
        let Some(pdp) = pd.record("PROPERTY_DEFINITION") else {
            continue;
        };
        if pdp.first().and_then(Param::as_str) != Some("geometric validation property") {
            continue;
        }
        let Some(definition) = pdp.get(2).and_then(Param::as_ref_id) else {
            continue;
        };
        let at = out
            .iter()
            .position(|f| f.definition == definition)
            .unwrap_or_else(|| {
                out.push(FileValidation {
                    definition,
                    ..FileValidation::default()
                });
                out.len() - 1
            });
        let Some(items) = rep.params().get(1).and_then(Param::as_list) else {
            continue;
        };
        for item in items
            .iter()
            .filter_map(Param::as_ref_id)
            .filter_map(|i| ex.get(i))
        {
            let p = item.params();
            let name = p.first().and_then(Param::as_str);
            let value = p.get(1).and_then(Param::as_f64);
            let unit = p.get(2);
            let Some(slot) = out.get_mut(at) else {
                continue;
            };
            match (item.name(), name) {
                ("MEASURE_REPRESENTATION_ITEM", Some("volume measure")) => {
                    slot.volume = value
                        .zip(unit.and_then(|u| si_factor(ex, u, "CUBIC_METRE", M3_PER_MM3)))
                        .map(|(x, f)| x * f);
                }
                ("MEASURE_REPRESENTATION_ITEM", Some("surface area measure")) => {
                    slot.area = value
                        .zip(unit.and_then(|u| si_factor(ex, u, "SQUARE_METRE", M2_PER_MM2)))
                        .map(|(x, f)| x * f);
                }
                ("CARTESIAN_POINT", Some("centre point")) => {
                    let c: Vec<f64> = p
                        .get(1)
                        .and_then(Param::as_list)
                        .unwrap_or_default()
                        .iter()
                        .filter_map(Param::as_f64)
                        .collect();
                    slot.centroid = <[f64; 3]>::try_from(c).ok();
                }
                _ => {}
            }
        }
    }
    out
}
