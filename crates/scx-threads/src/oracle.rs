// Written for solidcorex. Apache-2.0.
//! What the oracle tests compare: a generated row of one of the database's csv files, cell by
//! cell.
//!
//! Compiled for the tests only. Each family keeps what exists only to reproduce the
//! database's files (its rows, the database's spellings and ids) in its own test-only
//! submodule `<family>::oracle`, never in its public API. This module holds only what those
//! share: the row and cell types. (The catalogue's columns come with the catalogue, row
//! `LP2-A6`.)

use crate::types::Provenance;

/// One cell of a generated row, as the oracle tests compare it with the csv file's cell.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Cell {
    /// The csv cell is empty.
    Empty,
    /// A number: the csv cell read as an `f64` must be exactly this, the sign of a zero
    /// included.
    Number(f64),
    /// Text that must be the csv cell exactly.
    Text(String),
    /// A provenance: the csv cell must name exactly this one.
    Provenance(Provenance),
    /// Free text that is not reproduced: the csv cell is non-empty exactly when this is true.
    Present(bool),
}

impl Cell {
    /// A number, or an empty cell for `None`.
    pub(crate) fn number(v: Option<f64>) -> Cell {
        v.map_or(Cell::Empty, Cell::Number)
    }

    /// Text.
    pub(crate) fn text(s: impl Into<String>) -> Cell {
        Cell::Text(s.into())
    }
}

/// A row of a database csv file as a family generates it: a key that names the row, and its
/// cells by column.
#[derive(Clone, Debug, PartialEq, Default)]
pub(crate) struct Row {
    /// What identifies the row in its file, built from the file's key columns joined by `|`.
    pub(crate) key: String,
    /// The generated cells, by column name.
    pub(crate) cells: Vec<(&'static str, Cell)>,
}

impl Row {
    /// An empty row with this key.
    pub(crate) fn new(key: impl Into<String>) -> Row {
        Row {
            key: key.into(),
            cells: Vec::new(),
        }
    }

    /// Adds a cell.
    pub(crate) fn push(&mut self, column: &'static str, cell: Cell) {
        self.cells.push((column, cell));
    }

    /// The cell of a column, if the row has one.
    pub(crate) fn get(&self, column: &str) -> Option<&Cell> {
        self.cells
            .iter()
            .find(|(c, _)| *c == column)
            .map(|(_, v)| v)
    }
}
