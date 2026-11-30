// Written for solidcorex. Apache-2.0.
//! The pin's reader over the same file: the smoke column of research 74 §7.3. The pin is a
//! signal only. A file it reads and we do not is looked at; its volume is not a truth.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::time::Instant;

use solidcore::Kernel;
use solidcore::mass::integrator::properties::brep_volume_default;

/// What the pin made of a file.
#[derive(Clone, Debug)]
pub struct Pin {
    /// `opened` when it read at least one solid, `refused` otherwise.
    pub status: &'static str,
    /// The solids it read.
    pub solids: usize,
    /// The solids it listed as failed.
    pub failures: usize,
    /// The sum of the solids' volumes where every one converted and integrated.
    pub volume: Option<f64>,
    /// Wall time to read and integrate, ms.
    pub ms: f64,
}

/// Reads `text` with the pin's STEP reader (a panic is a refusal).
pub fn read(text: &str) -> Pin {
    let t = Instant::now();
    let r = catch_unwind(AssertUnwindSafe(|| {
        let Ok(ex) = solidcore_step::p21::parse(text) else {
            return (0, 0, None);
        };
        let s = solidcore_step::topology::read_solids(&ex);
        let mut volume = Some(0.0);
        for solid in &s.solids {
            let mut k = Kernel::default();
            let v = solidcore_convert::brep::to_kernel_body(&mut k, &solid.brep, false)
                .ok()
                .and_then(|mut b| brep_volume_default(&k, &mut b, 1e-6).ok());
            volume = volume.zip(v).map(|(a, b)| a + b);
        }
        (s.solids.len(), s.failures.len(), volume)
    }));
    let (solids, failures, volume) = r.unwrap_or((0, 0, None));
    Pin {
        status: if solids > 0 { "opened" } else { "refused" },
        solids,
        failures,
        volume,
        ms: t.elapsed().as_secs_f64() * 1e3,
    }
}
