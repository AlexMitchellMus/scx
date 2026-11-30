// Written for solidcorex. Apache-2.0.
//! The STEP import on cases the pin's kernel-level import tests pose, judged against closed
//! forms and the standard (research 81 §38, TP-kernel-a): a whole torus however its seams are
//! listed, and with its seams written as SEAM_EDGE uses (ISO 10303-42, a subtype of
//! oriented_edge); a plane face with a slit for an inner bound; a file under an AP242 edition
//! not known here; several named bodies; a solid mapped several times in one part; a face
//! listing its bound past reason; and conic edges spoilt at each parameter. The helpers are
//! those of `tp_step.rs` (research 81 §27).

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    dead_code
)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::protocol::Doubt;
use scx_p21::{Exchange, parse};
use scx_step::{BuildError, Built, Import, ImportWarning, ReadOptions, World, build, import, read};

type V = [f64; 3];

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn sub3(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn neg(a: V) -> V {
    [-a[0], -a[1], -a[2]]
}

fn b(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

fn list(ids: &[u64]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// Writes a STEP data section one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn pt(&mut self, p: V) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }
    fn dir(&mut self, d: V) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(d[0]),
            real(d[1]),
            real(d[2])
        ))
    }
    fn axis(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (self.pt(o), self.dir(z), self.dir(x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: V) -> u64 {
        let p = self.pt(p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    /// A line edge from `a` to `b`; with `same_sense` false its LINE runs from b to a.
    fn line_edge(&mut self, (va, pa): (u64, V), (vb, pb): (u64, V), same_sense: bool) -> u64 {
        let (o, d) = if same_sense {
            (pa, sub3(pb, pa))
        } else {
            (pb, sub3(pa, pb))
        };
        let (o, d) = (self.pt(o), self.dir(d));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},{})", b(same_sense)))
    }
    fn circle(&mut self, c: V, z: V, x: V, r: f64) -> u64 {
        let a = self.axis(c, z, x);
        self.add(format!("CIRCLE('',#{a},{})", real(r)))
    }
    fn oe(&mut self, edge: u64, orientation: bool) -> u64 {
        self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{})", b(orientation)))
    }
    fn bound(&mut self, oes: &[u64], outer: bool, orientation: bool) -> u64 {
        let l = self.add(format!("EDGE_LOOP('',({}))", list(oes)));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{l},{})", b(orientation)))
    }
    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let a = self.axis(o, z, x);
        self.add(format!("PLANE('',#{a})"))
    }
    fn face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) -> u64 {
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            list(bounds),
            b(same_sense)
        ))
    }
    /// The file: millimetres, radians, an uncertainty of 1e-7 mm, every item in one
    /// representation.
    fn file(self, items: &[u64]) -> Exchange {
        self.file_in(items, 1e-7, false)
    }

    /// [`W::file`] with the file's uncertainty (in the file's unit) and its length unit the
    /// inch when `inch`.
    fn file_in(mut self, items: &[u64], uncertainty: f64, inch: bool) -> Exchange {
        self.rep(items, uncertainty, inch);
        exchange(&self.s)
    }

    /// [`W::file`] with the representation the shape of one part.
    fn part(mut self, items: &[u64]) -> Exchange {
        let rep = self.rep(items, 1e-7, false);
        let app = self.add("APPLICATION_CONTEXT('')");
        let ctx = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let product = self.add("PRODUCT('p','p','',())");
        let formation = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let pd = self.add(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{ctx})"
        ));
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
        exchange(&self.s)
    }

    /// The shape representation of `items`, with its context; its id.
    fn rep(&mut self, items: &[u64], uncertainty: f64, inch: bool) -> u64 {
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let l = if inch {
            let m = self.add(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm})"
            ));
            let d = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
            self.add(format!(
                "(CONVERSION_BASED_UNIT('INCH',#{m})LENGTH_UNIT()NAMED_UNIT(#{d}))"
            ))
        } else {
            mm
        };
        let a = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{l},'distance_accuracy_value','')",
            real(uncertainty)
        ));
        let c = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list(items)
        ))
    }
}

fn exchange(data: &str) -> Exchange {
    exchange_under("AUTOMOTIVE_DESIGN", data)
}

/// The file under the schema name `schema`.
fn exchange_under(schema: &str, data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('{schema}'));ENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// How a box is written.
#[derive(Clone, Copy, Default)]
struct BoxStyle {
    /// Every other face on a plane facing into the box, with same_sense .F.
    flip_faces: bool,
    /// Every other edge with same_sense .F. (its line running from its end to its start).
    flip_edges: bool,
    /// Every face's bound written the other way round with orientation .F.
    flip_bounds: bool,
    /// One face's same_sense written wrong (its plane facing in, same_sense .T.).
    wrong_face: bool,
    /// One edge's same_sense written wrong (its line running from start to end, same_sense .F.).
    wrong_edge: bool,
    /// The first edge starts at a second VERTEX_POINT at its first corner's point moved by
    /// the given distance along x (0 for the same point).
    dup_vertex: Option<f64>,
    /// Corner 0's VERTEX_POINT written the given distance along x off the corner its edges'
    /// lines run through.
    off_vertex: Option<f64>,
}

/// The box from `lo` to `hi`: its faces (outward normals), with the extra inner bounds of
/// its top and bottom faces written by `inner` (given the face's axis sign).
fn box_faces(
    w: &mut W,
    lo: V,
    hi: V,
    style: BoxStyle,
    inner: &mut dyn FnMut(&mut W, f64) -> Vec<u64>,
) -> Vec<u64> {
    let corner = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    let vs: Vec<(u64, V)> = (0..8)
        .map(|i| {
            let mut at = corner(i);
            if i == 0 {
                at[0] += style.off_vertex.unwrap_or(0.0);
            }
            (w.vertex(at), corner(i))
        })
        .collect();
    let mut edges: std::collections::BTreeMap<(usize, usize), u64> = Default::default();
    let mut faces = Vec::new();
    let mut count = 0;
    for a in 0..3 {
        for side in [false, true] {
            let (bx, cx) = ((a + 1) % 3, (a + 2) % 3);
            let bit = |axis: usize| 1usize << axis;
            let base = if side { bit(a) } else { 0 };
            let mut ring = [
                base,
                base | bit(bx),
                base | bit(bx) | bit(cx),
                base | bit(cx),
            ];
            if !side {
                ring.reverse();
            }
            let mut oes = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let key = (p.min(q), p.max(q));
                let e = if let Some(e) = edges.get(&key) {
                    *e
                } else {
                    let n = edges.len();
                    let flip = style.flip_edges && n % 2 == 1;
                    let e = if style.wrong_edge && n == 3 {
                        // Its line runs from start to end, but it says it runs against it.
                        let (va, pa) = vs[key.0];
                        let (vb, pb) = vs[key.1];
                        let (o, d) = (w.pt(pa), w.dir(sub3(pb, pa)));
                        let v = w.add(format!("VECTOR('',#{d},1.)"));
                        let l = w.add(format!("LINE('',#{o},#{v})"));
                        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.F.)"))
                    } else if let Some(off) = style.dup_vertex.filter(|_| n == 0) {
                        let at = [vs[key.0].1[0] + off, vs[key.0].1[1], vs[key.0].1[2]];
                        let twin = (w.vertex(at), at);
                        w.line_edge(twin, vs[key.1], !flip)
                    } else {
                        w.line_edge(vs[key.0], vs[key.1], !flip)
                    };
                    edges.insert(key, e);
                    e
                };
                oes.push(w.oe(e, p == key.0));
            }
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let mut center = [
                0.5 * (lo[0] + hi[0]),
                0.5 * (lo[1] + hi[1]),
                0.5 * (lo[2] + hi[2]),
            ];
            center[a] = if side { hi[a] } else { lo[a] };
            let mut bounds = if style.flip_bounds {
                let rev: Vec<u64> = oes
                    .iter()
                    .rev()
                    .map(|&oe| {
                        // The same edges, the other way round.
                        let line =
                            w.s.lines()
                                .find(|l| l.starts_with(&format!("#{oe}=")))
                                .unwrap()
                                .to_string();
                        let flipped = if line.ends_with(".T.);") {
                            line.replace(".T.);", ".F.);")
                        } else {
                            line.replace(".F.);", ".T.);")
                        };
                        let body = flipped.split_once('=').unwrap().1.trim_end_matches(';');
                        w.add(body)
                    })
                    .collect();
                vec![w.bound(&rev, true, false)]
            } else {
                vec![w.bound(&oes, true, true)]
            };
            if a == 2 {
                bounds.extend(inner(w, normal[2]));
            }
            let flip = style.flip_faces && count % 2 == 1;
            let wrong = style.wrong_face && count == 4;
            let plane = w.plane(center, if flip || wrong { neg(normal) } else { normal }, x);
            faces.push(w.face(&bounds, plane, !flip));
            count += 1;
        }
    }
    faces
}

fn closed_shell(w: &mut W, faces: &[u64]) -> u64 {
    w.add(format!("CLOSED_SHELL('',({}))", list(faces)))
}

fn cube(style: BoxStyle) -> Exchange {
    let mut w = W::default();
    let faces = box_faces(&mut w, [0.0; 3], [10.0, 20.0, 30.0], style, &mut |_, _| {
        Vec::new()
    });
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    w.file(&[solid])
}

/// The file's one body, built in a document at the default resolution.
fn try_built(ex: &Exchange) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// The file's one body, built, with no findings and nothing raised.
#[track_caller]
fn built(ex: &Exchange) -> Built {
    let b = try_built(ex).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    b
}

/// [regions, shells, faces, edges, vertices]. A solid's closed shell is two shells, one
/// each side: the outside's and the material's (a void's, the cavity's and the lining).
fn counts(b: &Built) -> [usize; 5] {
    let body = &b.body;
    [
        body.regions().len(),
        body.shells().len(),
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// The solid regions' volume; `volume` refuses a body set inside out, so a value is also
/// the proof every shell faces away from its material.
fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sheet_area(b: &Built) -> f64 {
    area(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{got} against {want}"
    );
}

/// Every body of the file, built in one import at the default resolution.
fn imported(ex: &Exchange) -> Import {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(ex, &ReadOptions::default(), &mut cx).unwrap()
}

/// The whole torus about +z, major radius 10, minor 2, as one face bounded by its two seam
/// circles from their one shared vertex: the equator `eu` and the meridian `ev`. `uses`
/// writes the loop's four uses from the two edges; the result is the solid.
fn torus(w: &mut W, uses: &mut dyn FnMut(&mut W, u64, u64) -> Vec<u64>) -> u64 {
    let v = w.vertex([12.0, 0.0, 0.0]);
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    let ring = uses(w, eu, ev);
    let bound = w.bound(&ring, true, true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("TOROIDAL_SURFACE('',#{a},10.,2.)"));
    let face = w.face(&[bound], surface, true);
    let shell = closed_shell(w, &[face]);
    w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"))
}

/// Pappus: the tube's disk, pi r^2, swept round the circle of its centre, 2 pi R.
const TORUS_VOLUME: f64 = 2.0 * PI * PI * 10.0 * 4.0;

/// A loop round the two seams of a torus is the same loop from whichever use it is listed:
/// meridian first or equator first, at each of its four rotations, the ring is whole.
#[test]
fn a_torus_loop_round_its_seams_is_whole_from_any_first_use() {
    for start in 0..4 {
        for meridian_first in [false, true] {
            let mut w = W::default();
            let solid = torus(&mut w, &mut |w, eu, ev| {
                // Counter-clockwise in (u, v) about the outward normal.
                let mut ring = vec![
                    w.oe(eu, true),
                    w.oe(ev, true),
                    w.oe(eu, false),
                    w.oe(ev, false),
                ];
                if meridian_first {
                    // The same cycle read from the meridian's reversed use: v down, u, v up, u back.
                    ring.rotate_left(3);
                }
                ring.rotate_left(start);
                ring
            });
            let s = built(&w.file(&[solid]));
            assert_eq!(counts(&s), [2, 2, 1, 2, 1], "{start} {meridian_first}");
            near(vol(&s), TORUS_VOLUME);
        }
    }
}

/// ISO 10303-42 makes SEAM_EDGE a subtype of oriented_edge that adds the pcurve the use runs
/// along: a torus whose two seams are each used once as an ORIENTED_EDGE and once as a
/// SEAM_EDGE is the same whole ring.
#[test]
fn a_torus_bounded_by_seam_edge_uses_is_a_whole_ring() {
    let mut w = W::default();
    let solid = torus(&mut w, &mut |w, eu, ev| {
        // A pcurve of the parameter plane; the reader takes the edge's own curve.
        let ctx = w.add(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
             REPRESENTATION_CONTEXT('',''))",
        );
        let o = w.add("CARTESIAN_POINT('',(0.,0.))");
        let d = w.add("DIRECTION('',(1.,0.))");
        let vec = w.add(format!("VECTOR('',#{d},1.)"));
        let line = w.add(format!("LINE('',#{o},#{vec})"));
        let rep = w.add(format!("DEFINITIONAL_REPRESENTATION('',(#{line}),#{ctx})"));
        let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let surface = w.add(format!("TOROIDAL_SURFACE('',#{ax},10.,2.)"));
        let pcurve = w.add(format!("PCURVE('',#{surface},#{rep})"));
        let back_u = w.add(format!("SEAM_EDGE('',*,*,#{eu},.F.,#{pcurve})"));
        let back_v = w.add(format!("SEAM_EDGE('',*,*,#{ev},.F.,#{pcurve})"));
        vec![w.oe(eu, true), w.oe(ev, true), back_u, back_v]
    });
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    near(vol(&s), TORUS_VOLUME);
}

/// A plane face whose inner bound is a slit, one line edge used both ways, cuts nothing from
/// the solid: the cube keeps its volume and every edge but the slit's has two uses, the
/// slit's own two uses being on one face.
#[test]
#[ignore = "bug (81 §38): the built body fails validation, a slit inner loop (zero area in uv) is \
            judged to turn the wrong way (loop_orientation)"]
fn a_plane_face_with_a_slit_for_an_inner_bound_keeps_the_solid_closed() {
    for orientation in [true, false] {
        let mut w = W::default();
        let faces = box_faces(
            &mut w,
            [0.0; 3],
            [1.0; 3],
            BoxStyle::default(),
            &mut |w, sign| {
                if sign < 0.0 {
                    return Vec::new();
                }
                let (p, q) = ([0.3, 0.5, 1.0], [0.7, 0.5, 1.0]);
                let (vp, vq) = (w.vertex(p), w.vertex(q));
                let e = w.line_edge((vp, p), (vq, q), true);
                let uses = [w.oe(e, true), w.oe(e, false)];
                vec![w.bound(&uses, false, orientation)]
            },
        );
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('slit',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert_eq!(counts(&s)[2..], [6, 13, 10], "{orientation}");
        near(vol(&s), 1.0);
    }
}

/// The 10 x 20 x 30 box's faces, in their own closed shell, named.
fn named_box(w: &mut W, name: &str, lo: V, hi: V) -> u64 {
    let faces = box_faces(w, lo, hi, BoxStyle::default(), &mut |_, _| Vec::new());
    let shell = closed_shell(w, &faces);
    w.add(format!("MANIFOLD_SOLID_BREP('{name}',#{shell})"))
}

/// A file under an AP242 identifier that names no edition (Edition 9 does not exist; ISO
/// 10303-442 has editions 1 to 4) is read as AP242 with one warning saying so, and its body is
/// built; under Edition 4's identifier there is no warning.
#[test]
fn an_unknown_ap242_edition_is_read_with_a_warning() {
    const AP242: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";
    for (id, doubt) in [
        ("1 0 10303 442 9 1 4", true),
        ("1 0 10303 442 7 1 4", false),
    ] {
        let mut w = W::default();
        let solid = named_box(&mut w, "box", [0.0; 3], [10.0, 20.0, 30.0]);
        w.rep(&[solid], 1e-7, false);
        let i = imported(&exchange_under(&format!("{AP242} {{ {id} }}"), &w.s));
        let want = if doubt {
            vec![ImportWarning::Protocol(Doubt::UnknownEdition(
                id.to_owned(),
            ))]
        } else {
            Vec::new()
        };
        assert_eq!(i.read.report.warnings, want, "{id}");
        assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
        assert_eq!(i.built.len(), 1);
        near(vol(&i.built[0]), 6000.0);
    }
}

/// Two solids in one representation are two bodies, each keeping its own name and volume.
#[test]
fn several_bodies_keep_their_names_and_volumes() {
    let mut w = W::default();
    let left = named_box(&mut w, "left", [0.0; 3], [1.0, 2.0, 3.0]);
    let right = named_box(&mut w, "right", [5.0, 0.0, 0.0], [9.0, 5.0, 6.0]);
    let i = imported(&w.file(&[left, right]));
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    let got: Vec<(&str, u64)> = i
        .built
        .iter()
        .map(|b| (b.name.as_str(), b.entity))
        .collect();
    assert_eq!(got, vec![("left", left), ("right", right)]);
    near(vol(&i.built[0]), 6.0);
    near(vol(&i.built[1]), 120.0);
}

/// One part's shape maps one cube representation at x = 0, 30 and 60 and lists a spare solid
/// of its own: the cube is built once and placed three times, translated by each target
/// (ISO 10303-43, mapped_item: the map's origin onto the target), and the spare once, where
/// it is.
#[test]
fn a_solid_mapped_three_times_in_a_part_is_placed_at_each_target() {
    let mut w = W::default();
    let cube = named_box(&mut w, "cube", [0.0; 3], [10.0, 10.0, 10.0]);
    let spare = named_box(&mut w, "spare", [0.0, 50.0, 0.0], [1.0, 51.0, 1.0]);
    let origin = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let source = w.rep(&[cube, origin], 1e-7, false);
    let map = w.add(format!("REPRESENTATION_MAP(#{origin},#{source})"));
    let mut items = vec![spare];
    for x in [0.0, 30.0, 60.0] {
        let target = w.axis([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        items.push(w.add(format!("MAPPED_ITEM('',#{map},#{target})")));
    }
    let ex = w.part(&items);
    let i = imported(&ex);
    assert!(i.unbuilt.is_empty(), "{:?}", i.unbuilt);
    assert_eq!(i.built.len(), 2, "each body built once");
    let tree = &i.read.products;
    let mut xs: Vec<f64> = tree
        .placements_of(cube)
        .map(|p| match &p.world {
            World::Placed(a) => {
                let t = a.translation_part();
                assert!(t.y.abs() < 1e-12 && t.z.abs() < 1e-12, "{t:?}");
                t.x
            }
            World::Unplaced(u) => panic!("unplaced: {u:?}"),
        })
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs, vec![0.0, 30.0, 60.0]);
    let spares: Vec<_> = tree.placements_of(spare).collect();
    assert_eq!(spares.len(), 1);
    match &spares[0].world {
        World::Placed(a) => assert!(a.translation_part().x.abs() < 1e-12),
        World::Unplaced(u) => panic!("unplaced: {u:?}"),
    }
}

/// A face listing one bound thousands of times uses each of its edges thousands of times:
/// the import answers with a typed refusal, never a panic and never a body.
#[test]
fn a_face_listing_its_bound_past_reason_is_refused() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [1.0; 3],
        BoxStyle::default(),
        &mut |w, sign| {
            if sign < 0.0 {
                return Vec::new();
            }
            let (p, q, r) = ([0.2, 0.2, 1.0], [0.8, 0.2, 1.0], [0.5, 0.8, 1.0]);
            let (vp, vq, vr) = (w.vertex(p), w.vertex(q), w.vertex(r));
            let e1 = w.line_edge((vp, p), (vq, q), true);
            let e2 = w.line_edge((vq, q), (vr, r), true);
            let e3 = w.line_edge((vr, r), (vp, p), true);
            let uses = [w.oe(e1, false), w.oe(e3, false), w.oe(e2, false)];
            let hole = w.bound(&uses, false, true);
            vec![hole; 5000]
        },
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('many',#{shell})"));
    let ex = w.file(&[solid]);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match import(&ex, &ReadOptions::default(), &mut cx) {
        Err(e) => assert!(!e.name().is_empty()),
        Ok(i) => {
            assert!(
                i.built.is_empty(),
                "built a face with 5000 copies of one hole"
            );
            assert_eq!(i.unbuilt.len() + i.read.skipped.len(), 1);
        }
    }
}

/// A plane sheet bounded by a hyperbola arc and its chord, with the conic written as given.
fn conic_sheet(conic: &str, p1: V, p2: V, same_vertex: bool) -> Exchange {
    let mut w = W::default();
    let v1 = w.vertex(p1);
    let v2 = if same_vertex { v1 } else { w.vertex(p2) };
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let curve = w.add(conic.replace("{a}", &a.to_string()));
    let e1 = w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{curve},.T.)"));
    let e2 = w.line_edge((v2, p2), (v1, p1), true);
    let (o1, o2) = (w.oe(e1, true), w.oe(e2, true));
    let bound = w.bound(&[o1, o2], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    w.file(&[model])
}

/// Conic edges spoilt at each parameter (a zero, negative, missing, huge or tiny semi-axis, a
/// parabola of no focal distance, ends that are not on the conic, both ends one vertex): each
/// file is a typed answer, never a panic, and never a body built in silence over a conic its
/// ends are not on.
#[test]
fn spoilt_conic_edges_are_typed_answers_never_a_panic() {
    let (c, s) = (fmath::cosh(1.5), fmath::sinh(1.5));
    let (p1, p2) = ([c, -s, 0.0], [c, s, 0.0]);
    let cases = [
        "HYPERBOLA('',#{a},0.,1.)",
        "HYPERBOLA('',#{a},1.,0.)",
        "HYPERBOLA('',#{a},-1.,1.)",
        "HYPERBOLA('',#{a},1.,$)",
        "HYPERBOLA('',#{a},1.E300,1.)",
        "HYPERBOLA('',#{a},1.E-300,1.)",
        "HYPERBOLA('',#{a},5.,4.)",
        "PARABOLA('',#{a},0.)",
        "PARABOLA('',#{a},1.)",
    ];
    for conic in cases {
        for same_vertex in [false, true] {
            let ex = conic_sheet(conic, p1, p2, same_vertex);
            let Ok(r) = read(&ex, &ReadOptions::default()) else {
                continue;
            };
            for body in &r.bodies {
                let doc = Document::default();
                let (settings, stop) = (Settings::new(), Stop::new());
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                if let Ok(b) = build(&ex, body, &mut cx) {
                    // Built: the ends off the conic were raised or noted, never passed over.
                    assert!(
                        !b.raised.is_empty() || !b.notes.is_empty() || !b.findings.list.is_empty(),
                        "{conic} {same_vertex}: built in silence"
                    );
                }
            }
        }
    }
    // The control: the true hyperbola through those ends is built clean.
    let ex = conic_sheet("HYPERBOLA('',#{a},1.,1.)", p1, p2, false);
    let r = read(&ex, &ReadOptions::default()).unwrap();
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = build(&ex, &r.bodies[0], &mut cx).unwrap();
    assert!(b.raised.is_empty() && b.notes.is_empty());
}
