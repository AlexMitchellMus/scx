// Written for solidcorex. Apache-2.0.
//! The difftest's build script (the pin checkout's check, `SCX_PIN_COMMIT` and the pin
//! sources it writes to `OUT_DIR`), plus `cfg(scx_pin_recorder)`, under which the difftest's
//! sources build their pin drivers.

#[path = "../scx-difftest/build.rs"]
mod difftest;

fn main() -> std::process::ExitCode {
    println!("cargo:rustc-check-cfg=cfg(scx_pin_recorder)");
    println!("cargo:rustc-cfg=scx_pin_recorder");
    difftest::main()
}
