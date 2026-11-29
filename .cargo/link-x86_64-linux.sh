#!/bin/sh
# Written for solidcorex. Apache-2.0.
# The linker driver for x86_64 Linux (.cargo/config.toml). rustc calls it as it would call
# `cc`, with its own flags (the bundled lld by default). When `ld.mold` is on PATH it links
# with mold instead, which takes about half the CPU of a wide relink (docs/research/82).
# Without mold it is plain `cc`, so such a machine (CI included) links exactly as before.
# SCX_LINKER=default forces the default linker.
if [ "${SCX_LINKER:-}" != default ] && command -v ld.mold >/dev/null 2>&1; then
    exec cc "$@" -fuse-ld=mold
fi
exec cc "$@"
