# scx-pin-record

Runs the pinned solidcore to record the pin's answers for `scx-difftest`. It is its own
workspace; build it by its manifest.

## Setup (once per worktree)

The pin checkout is reached through a gitignored link, `.scx-pin`, at the repository root,
so the crate builds from any worktree, however deep it sits:

    cargo xtask link-pin            # finds sc-wt/scx-pin-<pin> beside the repository or above it
    cargo xtask link-pin DIR        # or name the checkout (also read from $SCX_PIN_DIR)

The pin is the commit `scx-difftest`'s build script names. The checkout must be clean and at
that commit (or have the same `solidcore/` tree). Then, for example:

    cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example record -- ...

`scx-bench` links the pin the same way. A missing link shows as a missing path dependency
manifest under `.scx-pin`.
