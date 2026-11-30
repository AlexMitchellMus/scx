// Written for solidcorex. Apache-2.0.
//! STL read and write (research 78 ME8): write then read bit-equal (binary for `f32`
//! points, ASCII for every finite `f64`, `-0` included); the round-trip volume of a box
//! against its closed form (the pin's `IO/lib.rs:2296` check, with the box's own volume
//! in place of pin numbers); each bad facet refused by its index; a wrong count, a hostile
//! count, a truncated file; the `u32::MAX` limit; several ASCII solids; a binary header
//! that begins `solid`; the facets welded into a closed mesh.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::Document;
use scx_mesh::stl::{self, Format, StlError, Word};
use scx_mesh::{Weld, weld};
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

/// The twelve triangles of the box from the origin to (a, b, c), outward.
fn cuboid(a: f64, b: f64, c: f64) -> Vec<[Point3; 3]> {
    let v = [
        p(0.0, 0.0, 0.0),
        p(a, 0.0, 0.0),
        p(a, b, 0.0),
        p(0.0, b, 0.0),
        p(0.0, 0.0, c),
        p(a, 0.0, c),
        p(a, b, c),
        p(0.0, b, c),
    ];
    let q = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    q.iter()
        .flat_map(|f| [[v[f[0]], v[f[1]], v[f[2]]], [v[f[0]], v[f[2]], v[f[3]]]])
        .collect()
}

/// Signed volume by the divergence theorem: the sum of `a . (b x c) / 6`.
fn volume(t: &[[Point3; 3]]) -> f64 {
    t.iter()
        .map(|[a, b, c]| {
            (a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                + a.z * (b.x * c.y - b.y * c.x))
                / 6.0
        })
        .sum()
}

fn bits(t: &[[Point3; 3]]) -> Vec<[u64; 9]> {
    t.iter()
        .map(|[a, b, c]| [a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z].map(f64::to_bits))
        .collect()
}

#[test]
fn binary_round_trip_is_bit_equal_for_singles() {
    let mut t = cuboid(10.0, 20.0, 30.0);
    t.push([
        p(-0.0, 0.5, f64::from(f32::MIN_POSITIVE)),
        p(1.25, -3.0, f64::from(1e30f32)),
        p(7.0, 8.0, 9.0),
    ]);
    let bytes = stl::write(&t, Format::Binary).unwrap();
    assert_eq!(bytes.len(), 84 + 50 * t.len());
    let back = stl::read(&bytes).unwrap();
    assert_eq!(bits(&back), bits(&t));
    // -0 kept.
    assert!(back[12][0].x.is_sign_negative());
}

#[test]
fn ascii_round_trip_is_bit_equal_for_doubles() {
    let mut t = cuboid(0.1, 0.2, 0.3);
    t.push([
        p(-0.0, 1.0 / 3.0, 1e-300),
        p(f64::MAX, f64::MIN_POSITIVE, -1e300),
        p(std::f64::consts::PI, 5e-324, 2.5),
    ]);
    let bytes = stl::write(&t, Format::Ascii).unwrap();
    assert_eq!(bits(&stl::read(&bytes).unwrap()), bits(&t));
}

#[test]
fn round_trip_volume_is_the_boxes() {
    // Integers: every product and sum is exact, so the volume is 6000 itself.
    let t = cuboid(10.0, 20.0, 30.0);
    assert_eq!(volume(&t), 6000.0);
    for f in [Format::Binary, Format::Ascii] {
        let back = stl::read(&stl::write(&t, f).unwrap()).unwrap();
        assert_eq!(back.len(), 12);
        assert_eq!(volume(&back), 6000.0, "{f:?}");
    }
    // Not single-precision exact: ASCII keeps the box's own volume bit for bit; binary
    // moves each coordinate by at most 2^-24 relative, so the volume by at most 3 * 2^-24.
    let (a, b, c) = (0.1, 0.7, 1.3);
    let t = cuboid(a, b, c);
    let ascii = stl::read(&stl::write(&t, Format::Ascii).unwrap()).unwrap();
    assert_eq!(volume(&ascii).to_bits(), volume(&t).to_bits());
    assert!((volume(&t) - a * b * c).abs() < 1e-15);
    let bin = stl::read(&stl::write(&t, Format::Binary).unwrap()).unwrap();
    let rel = (volume(&bin) - a * b * c).abs() / (a * b * c);
    assert!(rel < 3.0 * (1.0 / 16_777_216.0) * 1.01, "{rel}");
}

#[test]
fn read_facets_weld_to_the_closed_box() {
    let t = stl::read(&stl::write(&cuboid(10.0, 20.0, 30.0), Format::Binary).unwrap()).unwrap();
    let m = weld(
        &t,
        Weld::Exact,
        &Document::with_resolution(Resolution::DEFAULT),
    )
    .unwrap();
    assert_eq!((m.positions().len(), m.triangles().len()), (8, 12));
    assert!(m.check_closed().is_ok());
}

#[test]
fn widening_is_exact() {
    // A binary facet with a coordinate 0.1f32: the f64 is that f32's exact value.
    let mut b = stl::write(
        &[[p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)]],
        Format::Binary,
    )
    .unwrap();
    b[84 + 12 + 12..84 + 12 + 16].copy_from_slice(&0.1f32.to_le_bytes());
    let t = stl::read(&b).unwrap();
    assert_eq!(t[0][1].x.to_bits(), f64::from(0.1f32).to_bits());
    assert_ne!(t[0][1].x, 0.1);
}

fn one_facet_binary() -> Vec<u8> {
    stl::write(&cuboid(1.0, 2.0, 3.0), Format::Binary).unwrap()
}

#[test]
fn bad_binary_facet_is_refused_by_index() {
    for (facet, off, v) in [
        (0usize, 12, f32::NAN),
        (5, 12 + 12 + 8, f32::INFINITY),
        (11, 12 + 24 + 4, f32::NEG_INFINITY),
    ] {
        let mut b = one_facet_binary();
        let o = 84 + 50 * facet + off;
        b[o..o + 4].copy_from_slice(&v.to_le_bytes());
        assert_eq!(stl::read(&b), Err(StlError::NotFinite { facet }));
    }
    // The normal is ignored, garbage included.
    let mut b = one_facet_binary();
    b[84..88].copy_from_slice(&f32::NAN.to_le_bytes());
    assert!(stl::read(&b).is_ok());
    // The first bad facet is named.
    let mut b = one_facet_binary();
    for facet in [7, 3] {
        let o = 84 + 50 * facet + 12;
        b[o..o + 4].copy_from_slice(&f32::NAN.to_le_bytes());
    }
    assert_eq!(stl::read(&b), Err(StlError::NotFinite { facet: 3 }));
}

#[test]
fn wrong_counts_and_short_files_are_refused() {
    let good = one_facet_binary();
    // A header count that is one too many, one too few, and zero.
    for declared in [13u32, 11, 0] {
        let mut b = good.clone();
        b[80..84].copy_from_slice(&declared.to_le_bytes());
        assert_eq!(
            stl::read(&b),
            Err(StlError::Count {
                declared,
                present: 12,
                extra: 0
            })
        );
    }
    // A partial facet at the end.
    let mut b = good.clone();
    b.truncate(b.len() - 7);
    assert_eq!(
        stl::read(&b),
        Err(StlError::Count {
            declared: 12,
            present: 11,
            extra: 43
        })
    );
    // Trailing bytes.
    let mut b = good;
    b.push(0);
    assert_eq!(
        stl::read(&b),
        Err(StlError::Count {
            declared: 12,
            present: 12,
            extra: 1
        })
    );
    assert_eq!(stl::read(&[]), Err(StlError::TooShort { len: 0 }));
    assert_eq!(stl::read(&[0; 83]), Err(StlError::TooShort { len: 83 }));
    assert_eq!(stl::read(b"solid"), Err(StlError::TooShort { len: 5 }));
}

#[test]
fn hostile_count_reserves_nothing() {
    // A header claiming 4 billion facets over an empty body: refused on the bytes, so
    // nothing is reserved (the test would abort on a 200 GB reservation).
    let mut b = vec![0u8; 84];
    b[80..84].copy_from_slice(&u32::MAX.to_le_bytes());
    assert_eq!(
        stl::read(&b),
        Err(StlError::Count {
            declared: u32::MAX,
            present: 0,
            extra: 0
        })
    );
    // An empty binary file is no facets.
    assert_eq!(stl::read(&[0; 84]).unwrap().len(), 0);
}

#[test]
fn binary_header_that_begins_solid_is_binary() {
    let mut b = one_facet_binary();
    b[..24].copy_from_slice(b"solid exported by others");
    assert_eq!(stl::read(&b).unwrap().len(), 12);
    // With a wrong count it is a binary count error, not ASCII.
    b[80..84].copy_from_slice(&3u32.to_le_bytes());
    assert!(matches!(
        stl::read(&b),
        Err(StlError::Count { declared: 3, .. })
    ));
}

fn ascii(body: &str) -> Vec<u8> {
    format!("solid t\n{body}endsolid t\n").into_bytes()
}

const GOOD: &str =
    "facet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\n";

#[test]
fn ascii_faults_are_typed_and_indexed() {
    let ok = format!("{GOOD}{GOOD}");
    assert_eq!(stl::read(&ascii(&ok)).unwrap().len(), 2);
    let bad = |second: &str| stl::read(&ascii(&format!("{GOOD}{second}")));
    assert_eq!(
        bad(&GOOD.replace("vertex 1 0 0", "vertex nan 0 0")),
        Err(StlError::NotFinite { facet: 1 })
    );
    assert_eq!(
        bad(&GOOD.replace("vertex 1 0 0", "vertex 1e999 0 0")),
        Err(StlError::NotFinite { facet: 1 })
    );
    assert_eq!(
        bad(&GOOD.replace("vertex 1 0 0", "vertex 1 0")),
        Err(StlError::Expected {
            facet: 1,
            word: Word::Number
        })
    );
    assert_eq!(
        bad(&GOOD.replace("vertex 1 0 0", "vertex 1 zero 0")),
        Err(StlError::Expected {
            facet: 1,
            word: Word::Number
        })
    );
    assert_eq!(
        bad(&GOOD.replace("vertex 0 1 0\n", "")),
        Err(StlError::Expected {
            facet: 1,
            word: Word::Vertex
        })
    );
    assert_eq!(
        bad(&GOOD.replace("endloop\n", "vertex 5 5 5\nendloop\n")),
        Err(StlError::ExtraVertex { facet: 1 })
    );
    assert_eq!(
        bad(&GOOD.replace("endfacet\n", "")),
        Err(StlError::Expected {
            facet: 1,
            word: Word::EndFacet
        })
    );
    // Cut off mid-file: no endsolid, the count of facets read is named.
    assert_eq!(
        stl::read(format!("solid t\n{GOOD}").as_bytes()),
        Err(StlError::Expected {
            facet: 1,
            word: Word::EndSolid
        })
    );
}

#[test]
fn ascii_quirks_are_read() {
    // Latin-1 name, upper-case words, CRLF, no newline at the end, several solids,
    // a name with spaces, an empty solid.
    let mut s = b"solid caf\xe9 \xe8 name\r\n".to_vec();
    s.extend(GOOD.to_uppercase().replace('\n', "\r\n").as_bytes());
    s.extend(b"endsolid caf\xe9\r\nsolid two\n");
    s.extend(GOOD.as_bytes());
    s.extend(b"endsolid two\nsolid empty\nendsolid empty");
    let t = stl::read(&s).unwrap();
    assert_eq!(t.len(), 2);
    assert_eq!(t[1][1].x, 1.0);
    assert_eq!(stl::read(b"solid x\nendsolid x\n").unwrap().len(), 0);
    // Garbage after the last solid.
    let mut s = ascii(GOOD);
    s.extend(b"junk\n");
    assert_eq!(
        stl::read(&s),
        Err(StlError::Expected {
            facet: 1,
            word: Word::Solid
        })
    );
}

#[test]
fn write_refusals() {
    let nan = [[p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, f64::NAN, 0.0)]];
    let mut t = cuboid(1.0, 1.0, 1.0);
    t.push(nan[0]);
    for f in [Format::Binary, Format::Ascii] {
        assert_eq!(stl::write(&t, f), Err(StlError::NotFinite { facet: 12 }));
    }
    let big = [[p(0.0, 0.0, 0.0), p(1e39, 0.0, 0.0), p(0.0, 1.0, 0.0)]];
    assert_eq!(
        stl::write(&big, Format::Binary),
        Err(StlError::OutOfRange { facet: 0 })
    );
    assert!(stl::write(&big, Format::Ascii).is_ok());
    // No facets: a valid, empty file in both formats.
    for f in [Format::Binary, Format::Ascii] {
        assert_eq!(stl::read(&stl::write(&[], f).unwrap()).unwrap().len(), 0);
    }
}

#[test]
fn normals_are_the_unit_normals() {
    let t = [
        [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(0.0, 2.0, 0.0)],
        [p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0), p(2.0, 2.0, 2.0)],
    ];
    let b = stl::write(&t, Format::Binary).unwrap();
    let f = |o: usize| f32::from_le_bytes(b[o..o + 4].try_into().unwrap());
    assert_eq!([f(84), f(88), f(92)], [0.0, 0.0, 1.0]);
    assert_eq!([f(134), f(138), f(142)], [0.0, 0.0, 0.0]);
}

#[test]
fn writes_are_deterministic() {
    let t = cuboid(0.1, 0.7, 1.3);
    for f in [Format::Binary, Format::Ascii] {
        assert_eq!(stl::write(&t, f).unwrap(), stl::write(&t, f).unwrap());
    }
}
