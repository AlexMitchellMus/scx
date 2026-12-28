// Written for solidcorex. Apache-2.0.
//! Work a caller with a budget pays for before each step of it, in readings that otherwise look at
//! no budget (a face's boundary, its seam's lines).

/// Asked before each step for what it takes, in enclosures of one span of a curve or a wall; the
/// reading ends where the answer is `false`. Without a payer every step is free.
pub(crate) struct Paying<'a>(Option<&'a mut dyn FnMut(u64) -> bool>);

impl Paying<'_> {
    /// Nobody pays, and nothing is reckoned.
    pub(crate) const fn free() -> Self {
        Self(None)
    }

    /// Whether the next step, which takes `work`, may be done.
    // perf: one test for a reading nobody pays for; `work` is not reckoned there
    pub(crate) fn takes(&mut self, work: impl FnOnce() -> u64) -> bool {
        self.0.as_mut().is_none_or(|pay| pay(work()))
    }
}

/// `read` with `pay` asked before each step.
///
/// # Errors
///
/// The first error of `pay`; what was read until then is dropped, and `pay` not asked again.
pub(crate) fn paid<T, E>(
    pay: &mut impl FnMut(u64) -> Result<(), E>,
    read: impl FnOnce(&mut Paying<'_>) -> T,
) -> Result<T, E> {
    let mut failed: Option<E> = None;
    let mut ask = |work: u64| {
        if failed.is_none() {
            failed = pay(work).err();
        }
        failed.is_none()
    };
    let out = read(&mut Paying(Some(&mut ask)));
    failed.map_or(Ok(out), Err)
}
