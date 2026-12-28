# Releases on crates.io

How scx's crates are published, and how a fix in scx reaches SolidCraft.

`scx-cadir-model` is on crates.io. The 47 other crates that SolidCraft needs are being prepared; until their first release, take them from the repository, as [11-api.md](11-api.md#depending-on-the-kernel) describes. Whether SolidCraft takes them from crates.io is for its maintainers to decide, on [solidcraft#42580](https://github.com/tangency-labs/solidcraft/issues/42580#issuecomment-8164346431).

## What gets published

| Crates | Version | Status |
|---|---|---|
| `scx-cadir-model` | Its own number, released when the crate changes | Published: 0.1.0, 2026-12-28 |
| The 47 other crates that SolidCraft needs | One line of numbers for all of them, see [below](#version-numbers) | In preparation |
| `scx-import-sc`, which opens bodies saved by solidcore | Not published: it moves to SolidCraft, as a package of its own there | |
| Everything that serves tests, benchmarks, fuzzing, the case lab or the comparison with the pinned solidcore; prototypes; `xtask` | Never published | |

## Rules for every release

- **One commit on main.** A version is published from one exact commit on this repository's `main`, from a clean checkout. There is no separate stable branch, so a release holds everything that landed before its commit.
- **Three confirmations, for that exact commit.** Any of the three can stop the release.
  1. The scx maintainers: it passed the gate, nothing known in it is wrong, and its API breaks are named.
  2. The SolidCraft side of the scx work: SolidCraft builds and works with it.
  3. The publisher: the packages are right. The publisher then publishes them.
- **A published version is permanent.** It can be yanked, not changed or deleted. A mistake is normally fixed by a newer version, because SolidCraft's dependency check refuses yanked crates.
- **A known regression on main holds up every release.** Fix or revert it on `main` first.

### Checks on the packages

- `cargo package --list` holds only what belongs in the crate, with `LICENSE` and `NOTICE`.
- `cargo publish --dry-run` passes, no path into the workspace is left in the packed manifest, and the crate is under crates.io's 10 MB limit.
- The unpacked crate builds. Its tests pass, in the package where it holds them and otherwise in the repository at the same commit.
- After publishing, an empty project downloads and builds the version.

## The kernel crates

### Version numbers

- The 47 crates share the workspace's version, and every release publishes all of them. They require each other at exactly that version, so two releases never mix in one build. They require `scx-cadir-model` by a compatible version.
- **No API break since the last release:** 0.N.P becomes 0.N.P+1. **An API break:** 0.N becomes 0.N+1.0, and the release notes list it. `cargo semver-checks` against the last release decides which.
- Before 1.0, public fields and enums that can't grow without a break are allowed ([01 §7.4](01-architecture.md#74-platforms-semver-and-features) asks for more at 1.0).

### Preparing one

- `cargo xtask publish-manifests` writes what the manifests have to say, and the licence copies. `cargo xtask lint` fails where a new crate or dependency doesn't follow it. The list of published crates is in `xtask/src/publish.rs`.
- `cargo xtask release VERSION` prepares the release commit: the version, the manifests, `Cargo.lock` and the results epoch. It lands on `main` through review and the gate like any other change. That commit is the one that is tested and published.
- The packages hold no tests. The tests of many crates need `scx-testkit`, which isn't published, so they run in the repository on the same commit. The release check builds a program that uses every crate from its package, and compares `scx-epoch`'s key with the repository's.

### Tests against SolidCraft

- Before every release: a SolidCraft test run that also compares times and opens a set of saved designs. A release without an API break can still change shapes, because it holds everything that landed on `main`.
- With an API break: SolidCraft's full tests and a comparison of all the saved designs as well.

### From a fix in scx to SolidCraft

1. Make the fix on current `main` here. In your SolidCraft checkout, point `[patch.crates-io]` at your local scx. Patch **all** the scx crates SolidCraft uses: with only some of them, the same type exists twice and the build fails. If `main` has moved to a new 0.N, raise SolidCraft's requirement too, or cargo ignores the patch with only a warning.
2. Send the scx pull request as [AGENTS.md](../AGENTS.md#sending-a-pull-request-for-review) describes, and say that SolidCraft waits for it.
3. When it has landed and is released, move your SolidCraft pull request to the published version and take the patch out.

### Still to do

- The release check, and a regular release: about once a day, and sooner for an urgent fix.
- `scx-blend` grows quickly. Without its tests its package is about 5.5 MB; it has to be split before it reaches 10 MB, with every public path kept.

The first release of the 47 takes about seven hours, once: crates.io takes 5 new names at once from one account, then one every 10 minutes. New versions of existing crates go 30 at once, then one a minute.
