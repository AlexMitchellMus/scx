// Written for solidcorex. Apache-2.0.
//! A ply that stands in a layer many times, with many angles, is measured once a table.

#![allow(clippy::unwrap_used)]

use super::super::{
    Basis, LaminateTable, Orientation, OrientationKind, Rosette, Sequence, TableKind, measured,
};
use super::*;

const MANY: usize = 1000;

/// An angle of representation `#entity`, on `rosette`.
fn angle(entity: usize, rosette: Option<usize>) -> Orientation {
    Orientation {
        entity: entity as u64,
        kind: OrientationKind::Unspecified,
        name: String::new(),
        angle: 0.5,
        rosette,
    }
}

/// A part of two tables: `MANY` uses of one ply with `orientations` in the one sequence of each.
/// The first has the basis 0, the second the basis 1.
fn repeated(orientations: Vec<Orientation>) -> Composites {
    let table = |entity: u64, rosette| LaminateTable {
        entity,
        part: Some(1),
        kind: TableKind::Ply,
        name: String::new(),
        description: String::new(),
        sequences: vec![Sequence {
            entity: Some(entity + 1),
            name: String::new(),
            entries: vec![0; MANY],
        }],
        thickness: None,
        base_surface: None,
        shapes: Vec::new(),
        rosettes: vec![rosette],
    };
    let rosette = |entity| Rosette {
        entity,
        name: String::new(),
        basis: Basis::Unread,
        transformed: false,
    };
    Composites {
        tables: vec![table(10, 0), table(20, 1)],
        plies: vec![Ply {
            definition: 5,
            kind: PlyKind::Ply,
            name: String::new(),
            material: None,
            thickness: None,
            percentage: None,
            orientations,
            shapes: Vec::new(),
            table: None,
            pieces: Vec::new(),
        }],
        rosettes: vec![rosette(30), rosette(31), rosette(32)],
        ..Composites::default()
    }
}

/// How many orientations and bases the values of the first table's sequence, of that table and of
/// the part count, and how many times the ply's angles were gone through for all of them.
fn counted(c: &Composites) -> ([[usize; 2]; 3], usize) {
    let (places, mut angles) = (Places::new(c), Angles::default());
    let of = [On::Sequence(11), On::Table(10), On::Part(1)].map(|on| {
        let found = places.found(on, &Areas::new(), &mut angles);
        [Quantity::Orientations, Quantity::Rosettes].map(|q| {
            match found.iter().find(|f| f.0 == q).unwrap().1 {
                Found::Count(n) => n,
                _ => usize::MAX,
            }
        })
    });
    (of, angles.walks)
}

#[test]
fn a_repeated_ply_is_measured_once_a_table_whatever_comes_of_it() {
    let on = |rosette| move |k| angle(100 + k, Some(rosette));
    // Two on the first table's basis, at the start: it is not said which.
    let early = (0..MANY).map(on(0)).collect();
    assert_eq!(counted(&repeated(early)), ([[0, 0]; 3], 2));
    // One on it, the last of all.
    let mut late: Vec<_> = (1..MANY).map(on(2)).collect();
    late.push(angle(100, Some(0)));
    assert_eq!(counted(&repeated(late)), ([[1, 1]; 3], 2));
    // None on it.
    let miss = (0..MANY).map(on(2)).collect();
    assert_eq!(counted(&repeated(miss)), ([[0, 0]; 3], 2));
}

/// The walk ends at the second angle on a basis of the table, and what it gives does not hang on
/// the order of the angles.
#[test]
fn an_angle_is_found_in_one_walk_that_ends_at_the_second() {
    let c = repeated(Vec::new());
    let table = &c.tables[0];
    let mut seen = 0;
    let early: Vec<_> = (0..MANY).map(|k| angle(100 + k, Some(0))).collect();
    let got = measured(table, early.iter().inspect(|_| seen += 1));
    assert_eq!((got, seen), (None, 2));

    let (none, zero, other) = (angle(7, None), angle(7, Some(0)), angle(7, Some(2)));
    let (far, bare) = (angle(8, Some(2)), angle(8, None));
    for (of, want) in [
        (vec![&none], Some(&none)),
        (vec![&none, &none], Some(&none)),
        // A basis is preferred to none, the table's or not.
        (vec![&none, &zero], Some(&zero)),
        (vec![&none, &other], Some(&other)),
        // Two bases of one angle, or two angles: the table's, else it is not said which.
        (vec![&zero, &other], Some(&zero)),
        (vec![&other, &angle(7, Some(1))], None),
        (vec![&zero, &far], Some(&zero)),
        (vec![&none, &far], None),
        (vec![&none, &bare], None),
        (vec![&zero, &angle(8, Some(0))], None),
    ] {
        assert_eq!(measured(table, of.iter().copied()), want, "{of:?}");
        assert_eq!(measured(table, of.iter().rev().copied()), want, "{of:?}");
    }
}
