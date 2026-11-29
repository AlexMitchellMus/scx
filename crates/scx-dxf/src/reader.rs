// Written for solidcorex. Apache-2.0.
//! [`Reader`]: the file's section structure over [`Tokens`].

use scx_num::budget::{Budget, Stop};

use crate::error::{DxfError, Malformed};
use crate::tokens::{Group, Tokens, Value};

/// What the file holds, in order.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Item<'a> {
    /// `SECTION` and its name (`HEADER`, `TABLES`, `BLOCKS`, `ENTITIES`, ...).
    Section(&'a [u8]),
    /// A group inside the section. The structural groups (`0 SECTION`, `2 name`, `0 ENDSEC`,
    /// `0 EOF`) are not given as groups.
    Group(Group<'a>),
    /// `ENDSEC`.
    EndSection,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum State {
    Outside,
    Inside,
    Done,
}

/// A DXF file as sections of groups.
#[derive(Clone, Debug)]
pub struct Reader<'a> {
    tokens: Tokens<'a>,
    state: State,
}

impl<'a> Reader<'a> {
    /// Starts reading `bytes` (see [`Tokens::new`]).
    ///
    /// # Errors
    ///
    /// As [`Tokens::new`].
    pub fn new(bytes: &'a [u8]) -> Result<Self, DxfError> {
        Ok(Self {
            tokens: Tokens::new(bytes)?,
            state: State::Outside,
        })
    }

    /// The tokenizer underneath.
    #[must_use]
    pub const fn tokens(&self) -> &Tokens<'a> {
        &self.tokens
    }

    /// The next item, `None` after `EOF` (or at the end of a file that has no `EOF`, between
    /// sections). Comments (group 999) between sections are skipped.
    ///
    /// # Errors
    ///
    /// As [`Tokens::next_group`], and [`Malformed`] for a file whose structure is not
    /// sections: a `SECTION` with no name, one inside a section, an `ENDSEC` outside one, a
    /// group between sections, or the end of the file inside a section.
    pub fn next_item(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Item<'a>>, DxfError> {
        loop {
            if self.state == State::Done {
                return Ok(None);
            }
            let at = self.tokens.line();
            let Some(g) = self.tokens.next_group(budget, stop)? else {
                return match self.state {
                    State::Inside => Err(DxfError::malformed(at, Malformed::UnclosedSection)),
                    _ => Ok(None),
                };
            };
            let word = match (g.code, g.value) {
                (0, Value::Text(w)) => Some(w),
                _ => None,
            };
            match (self.state, word) {
                (State::Outside, Some(b"SECTION")) => {
                    let name_at = self.tokens.line();
                    return match self.tokens.next_group(budget, stop)? {
                        Some(Group {
                            code: 2,
                            value: Value::Text(name),
                        }) => {
                            self.state = State::Inside;
                            Ok(Some(Item::Section(name)))
                        }
                        _ => Err(DxfError::malformed(name_at, Malformed::SectionWithoutName)),
                    };
                }
                (State::Outside, Some(b"EOF")) => self.state = State::Done,
                (State::Outside, Some(b"ENDSEC")) => {
                    return Err(DxfError::malformed(at, Malformed::EndWithoutSection));
                }
                (State::Outside, _) if g.code == 999 => {}
                (State::Outside, _) => {
                    return Err(DxfError::malformed(
                        at,
                        Malformed::GroupOutsideSection { code: g.code },
                    ));
                }
                (State::Inside, Some(b"ENDSEC")) => {
                    self.state = State::Outside;
                    return Ok(Some(Item::EndSection));
                }
                (State::Inside, Some(b"SECTION")) => {
                    return Err(DxfError::malformed(at, Malformed::NestedSection));
                }
                (State::Inside, _) => return Ok(Some(Item::Group(g))),
                (State::Done, _) => return Ok(None),
            }
        }
    }
}
