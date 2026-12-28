# Releases on crates.io

How scx's crates are published, and how a fix in scx reaches SolidCraft.

**Agreed so far: only `scx-cadir-model`.** The rest of this page is a proposal. It waits for the SolidCraft maintainers' answer on [solidcraft#42580](https://github.com/tangency-labs/solidcraft/issues/42580#issuecomment-8164346431). Until then, take every other crate from the repository, as [11-api.md](11-api.md#depending-on-the-kernel) describes.

## What gets published

| Crates | Version | Status |
|---|---|---|
| `scx-cadir-model` | Its own number, released when the crate changes | Agreed; 0.1.0 is being prepared |
| The 48 other crates that SolidCraft needs | One line of numbers for all of them, see [below](#version-numbers) | Proposed |
| Tests, benchmarks, fuzzing, the case lab, prototypes, `xtask` | Never published | |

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
- The unpacked crate builds and its tests pass.
- After publishing, an empty project downloads and builds the version.

## The kernel crates (proposed)

### Version numbers

- **No API break since the last release:** 0.N.P becomes 0.N.P+1. Only the crates that changed are published, those whose requirements change with them, and `scx-epoch`.
- **An API break:** 0.N becomes 0.N+1.0, and all 48 are published.
- Kernel crates require each other by compatible ranges. `scx-epoch` requires the exact version of every other one. An application that depends on it gets one tested set, and its cache key matches the code it runs.

### Tests against SolidCraft

- Before every release: a SolidCraft test run that also compares times and opens a set of saved designs. A release without an API break can still change shapes, because it holds everything that landed on `main`.
- With an API break: SolidCraft's full tests and a comparison of all the saved designs as well.

### From a fix in scx to SolidCraft

1. Make the fix on current `main` here. In your SolidCraft checkout, point `[patch.crates-io]` at your local scx. Patch **all** the scx crates SolidCraft uses: with only some of them, the same type exists twice and the build fails. If `main` has moved to a new 0.N, raise SolidCraft's requirement too, or cargo ignores the patch with only a warning.
2. Send the scx pull request as [AGENTS.md](../AGENTS.md#sending-a-pull-request-for-review) describes, and say that SolidCraft waits for it.
3. When it has landed and is released, move your SolidCraft pull request to the published version and take the patch out.

### What has to change here first

- The crates depend on each other by path, without versions, and are marked `publish = false`.
- `LICENSE` and `NOTICE` have to be in every published crate.
- `scx-epoch` works out its digest from the whole repository's source when it is built, so it doesn't build from a package. The packed crate has to give the same digest as a checkout of the same commit.
- `scx-blend` is close to the 10 MB limit, at about 9.8 MB packed.
- [01 §7.4](01-architecture.md#74-platforms-semver-and-features) asks for `cargo semver-checks` and for types that can grow without a break. What holds before 1.0 is still to be decided.

The first release of the 48 takes over seven hours, once: crates.io takes 5 new names at once from one account, then one every 10 minutes. New versions of existing crates go 30 at once, then one a minute.
