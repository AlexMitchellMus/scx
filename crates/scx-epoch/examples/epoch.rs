// Written for solidcorex. Apache-2.0.
//! Prints the results epoch of this build. `cargo xtask release` writes it to `RESULTS_EPOCH`.
fn main() {
    println!("{}", scx_epoch::EPOCH);
}
