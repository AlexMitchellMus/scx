#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Per-cause scoreboard over the blessed difftest count files (research 82, row XT11).

Read-only. For every corpus it groups the calls scx does not build by cause and says, where the
corpus records it, whether the pin builds the call (a gap) or also fails (parity). A corpus that
does not record the pin's outcome for a call gives "pin unknown": nothing is guessed and the pin
is never run. The booleans and fillets count lines end with / carry `pin=<category>` (research 82 XT11b);
fillets also carries its cause. Usage: python3 xtask/xt11_scoreboard.py [--top N] [--dir DIR]
"""
import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

DEFAULT_DIR = Path(__file__).resolve().parent.parent / "crates/scx-difftest/tests/diff"
NO_CAUSE = "(no cause recorded)"
BUILDS, FAILS, UNKNOWN = "builds", "fails", "unknown"


def norm(s):  # drop per-call numbers so one cause is one row
    return re.sub(r"EdgeId\(\d+\)", "EdgeId(N)", s)


def lines(path):
    for ln in path.read_text().splitlines():
        if ln.strip() and not ln.startswith("#"):
            yield ln.rstrip("\n")


def split3(ln):
    p = ln.split(" ", 2)
    return p[0], p[1], (p[2] if len(p) > 2 else "-")


# Each reader yields (built, cause, pin, has_cause) for every call. `built` is true when scx
# gives the right answer (a build that met its truth, or a refusal the truth asks for).

def pin_field(det):
    """Split a trailing `pin=<category>` token off a detail: (detail, pin)."""
    m = re.search(r"(?:^| )pin=(\w+)(?: (.*))?$", det)
    if not m:
        return det, UNKNOWN
    pin = BUILDS if m.group(1) == "built" else UNKNOWN if m.group(1) == "input" else FAILS
    return (det[: m.start()] + " " + (m.group(2) or "")).strip() or "-", pin


def booleans(d):
    # `key outcome detail pin=<category>`: `built ...` is built, `refused truth <name>` is a
    # refusal the case expects. For anything else the pin category says gap or parity.
    for ln in lines(d / "booleans_count.txt"):
        _, o, det = split3(ln)
        det, pin = pin_field(det)
        if o == "built" or (o == "refused" and det.startswith("truth")):
            yield True, None, None, True
        else:
            yield False, f"{o} {det}", pin, det != "-"


def fillets(d):
    # `key outcome verdict pin=<category> <cause>`; the cause is `-` only for a build.
    for ln in lines(d / "fillets_count.txt"):
        k, o, rest = split3(ln)
        verdict, _, rest = rest.partition(" ")
        pin = UNKNOWN
        if rest.startswith("pin="):
            pc, _, cause = rest[4:].partition(" ")
            cause = norm(re.sub(r" \(.*$", "", cause)) or "-"
            pin = BUILDS if pc == "built" else UNKNOWN if pc == "input" else FAILS
        else:
            cause = "-"
        if o == "built" or (o == "refused" and verdict == "truth"):
            yield True, None, None, True
        else:
            yield False, f"{o} {cause}" if cause != "-" else f"{o} {NO_CAUSE}", pin, cause != "-"


def replay(name, refuse_fails_pin):
    # blend/defeature/sketch/step/cadir: the pin is not run; a case is one of the pin's own
    # tests. `refused`/`refused-by-name` is by definition a case where the pin's test expects a
    # refusal (pin fails). Every other non-built class leaves the pin's outcome unrecorded.
    def read(d):
        for ln in lines(d / name):
            _, o, det = split3(ln)
            if o in ("built", "match-truth", "match-pin", "covered"):
                yield True, None, None, True
                continue
            if name == "sketch_replay_count.txt":
                det = det.split(" ; ")[0]
                if "kind missing:" in det:  # several missing kinds: the first is the cause
                    det = det.split(", ")[0]
            det = norm(det)
            pin = FAILS if o in refuse_fails_pin else UNKNOWN
            yield False, f"{o} {det}", pin, det != "-"
    return read


def offset(d):
    # `name truth=<vol|refuse> scx=<o> pin=<o>`: both sides recorded.
    for ln in lines(d / "offset_replay_count.txt"):
        m = re.match(r"\S+ truth=(\S+) scx=(\S+) pin=(.*)$", ln)
        truth, scx, pin = m.groups()
        if scx.startswith("truth") or (truth == "refuse" and scx.startswith("refused")):
            yield True, None, None, True
            continue
        p = (BUILDS if pin.startswith("truth") else
             UNKNOWN if pin.startswith("input") else FAILS)
        det = re.sub(r"differs:.*", "differs", scx)
        yield False, det, p, True


CORPORA = [
    ("booleans", booleans),
    ("fillets", fillets),
    ("blend_replay", replay("blend_replay_count.txt", {"refused"})),
    ("defeature_replay", replay("defeature_replay_count.txt", {"refused-by-name"})),
    ("sketch_replay", replay("sketch_replay_count.txt", {"refused-by-name"})),
    ("step_replay", replay("step_replay_count.txt", {"refused-by-name"})),
    ("cadir_replay", replay("cadir_replay_count.txt", {"refused-by-name"})),
    ("offset_replay", offset),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=Path, default=DEFAULT_DIR)
    ap.add_argument("--top", type=int, default=0, help="print only the first N cause rows")
    a = ap.parse_args()
    rows = []  # corpus, cause, not_built, builds, fails, unknown
    totals = {}
    for corpus, reader in CORPORA:
        cause = defaultdict(lambda: [0, 0, 0, 0])
        calls = built = nocause = 0
        for ok, c, pin, has in reader(a.dir):
            calls += 1
            if ok:
                built += 1
                continue
            nocause += not has
            r = cause[c]
            r[0] += 1
            r[{BUILDS: 1, FAILS: 2, UNKNOWN: 3}[pin]] += 1
        totals[corpus] = (calls, built, nocause, [sum(r[i] for r in cause.values()) for i in range(4)])
        rows += [(corpus, c, *r) for c, r in cause.items()]
    # the unsupported list of the sketch harness must agree with its count file
    un = a.dir / "sketch_replay_unsupported.txt"
    if un.exists():
        listed = sum(1 for _ in lines(un))
        cnt = sum(1 for ln in lines(a.dir / "sketch_replay_count.txt")
                  if split3(ln)[1] in ("unsupported", "pending", "skipped-D"))
        if listed != cnt:
            print(f"warning: sketch_replay_unsupported.txt has {listed} rows, count file {cnt}",
                  file=sys.stderr)
    rows.sort(key=lambda r: (-r[3], -r[5], -r[2], r[0], r[1]))
    w = min(max([len(r[1]) for r in rows] + [5]), 100)
    hdr = f"{'corpus':<17} {'cause':<{w}} {'not-built':>9} {'pin-builds':>10} {'pin-fails':>9} {'pin-unknown':>11}"
    print(hdr)
    for r in rows[: a.top or None]:
        print(f"{r[0]:<17} {r[1][:w]:<{w}} {r[2]:>9} {r[3]:>10} {r[4]:>9} {r[5]:>11}")
    print("\ntotals per corpus")
    print(f"{'corpus':<17} {'calls':>6} {'built':>6} {'not-built':>9} {'pin-builds':>10} {'pin-fails':>9} {'pin-unknown':>11} {'no-cause':>8}")
    for corpus, _ in CORPORA:
        calls, built, nc, t = totals[corpus]
        print(f"{corpus:<17} {calls:>6} {built:>6} {t[0]:>9} {t[1]:>10} {t[2]:>9} {t[3]:>11} {nc:>8}")


if __name__ == "__main__":
    main()
