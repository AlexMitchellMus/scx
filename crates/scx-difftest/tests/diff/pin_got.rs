// Written for solidcorex. Apache-2.0.
//! The shape the pin's outcome checks share (80 QK13): a pin run's answer as labelled
//! numbers (`Got`), the call that makes it (`PinCall`), and its record encoding.
//!
//! A case names its pin call with `pin_call!(expr)`. Under `cfg(scx_pin_recorder)` that holds
//! the call itself, which the recorder runs; in the tests it holds only the call's text, which
//! keys the recorded answer (the input hash is the case's name and that text).

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec};

/// A pin run's answer: labelled measures, each a number or the pin's failure text.
pub type Got = Vec<(&'static str, Result<f64, String>)>;

/// A case's pin call: its text, and under the recorder the call.
pub struct PinCall {
    /// The call, as written in the case list.
    pub text: &'static str,
    /// What the recorder runs.
    #[cfg(scx_pin_recorder)]
    pub run: fn() -> Got,
}

/// `PinCall` of the expression `$e` (a `Got`).
macro_rules! pin_call {
    ($e:expr) => {
        $crate::pin_got::PinCall {
            text: stringify!($e),
            #[cfg(scx_pin_recorder)]
            run: || $e,
        }
    };
}
pub(crate) use pin_call;

impl PinCall {
    /// What the record is keyed by: the case and the call's text.
    pub fn inputs(&self, case: &str) -> u64 {
        pin_cache::hash(&format!("{case} {}", self.text))
    }
}

/// `got`, written.
#[cfg(scx_pin_recorder)]
pub fn enc_got(e: &mut Enc, got: &Got) {
    e.u(got.len() as u64);
    for (label, r) in got {
        e.s(label);
        match r {
            Ok(v) => {
                e.w("ok");
                e.f(*v);
            }
            Err(t) => {
                e.w("err");
                e.s(t);
            }
        }
    }
}

/// A `Got`, read.
pub fn dec_got(d: &mut Dec<'_>) -> Result<Got, String> {
    let n = d.u()?;
    let mut out = Vec::new();
    for _ in 0..n {
        // the labels are a handful of words; a leaked copy per read gives the `'static` the
        // judging code compares by
        let label: &'static str = Box::leak(d.s()?.into_boxed_str());
        let r = match d.w()?.as_str() {
            "ok" => Ok(d.f()?),
            "err" => Err(d.s()?),
            w => return Err(format!("`{w}` is not ok or err")),
        };
        out.push((label, r));
    }
    Ok(out)
}
