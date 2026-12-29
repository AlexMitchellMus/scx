# Written for solidcorex. Apache-2.0.
# pack_release.py: what it refuses in a packed manifest, and when a version counts as published already.
import io
import tarfile
import tempfile
import unittest
import urllib.error
from pathlib import Path
from unittest import mock

import pack_release

ALL = {"scx-base": "0.1.1", "scx-num": "0.1.1", "scx-cadir-model": "0.1.0"}


def manifest(package=None, **tables):
    return {"package": {"name": "scx-num", "version": "0.1.1", "publish": ["crates-io"], **(package or {})}, **tables}


def crate(**files):
    out = io.BytesIO()
    with tarfile.open(fileobj=out, mode="w:gz") as t:
        for name, text in files.items():
            entry = tarfile.TarInfo("scx-num-0.1.1/" + name)
            entry.size = len(text)
            t.addfile(entry, io.BytesIO(text))
    return out.getvalue()


class Manifests(unittest.TestCase):
    def wrong(self, m):
        return list(pack_release.wrong_manifest("scx-num", "0.1.1", m, ALL))

    def test_a_right_one(self):
        needs = {"scx-base": {"version": "=0.1.1"}, "scx-cadir-model": {"version": "=0.1.0"}, "libm": {"version": "0.2"}}
        self.assertEqual(self.wrong(manifest(dependencies=needs)), [])

    def test_wrong_ones(self):
        table = {
            "another version": manifest({"version": "0.1.0"}),
            "for any registry": manifest({"publish": True}),
            "a path": manifest(dependencies={"scx-base": {"version": "=0.1.1", "path": "../scx-base"}}),
            "a git source": manifest(dependencies={"libm": {"git": "https://example.com/libm"}}),
            "a loose version": manifest(dependencies={"scx-base": {"version": "0.1.1"}}),
            "an older version": manifest(dependencies={"scx-base": "=0.1.0"}),
            "another name": manifest(dependencies={"base": {"version": "=0.1.1", "package": "scx-base"}}),
            "an unpublished crate": manifest(dependencies={"scx-testkit": {"version": "=0.1.1"}}),
            "in dev-dependencies": manifest(**{"dev-dependencies": {"scx-testkit": "=0.1.1"}}),
            "for one target": manifest(target={"cfg(unix)": {"dependencies": {"scx-base": "0.1"}}}),
        }
        for why, m in table.items():
            self.assertEqual(len(self.wrong(m)), 1, why)


class Published(unittest.TestCase):
    def test_the_commit_and_the_comments_do_not_count(self):
        a = crate(**{"src/lib.rs": b"x", "Cargo.toml": b"m", "Cargo.toml.orig": b"# a", ".cargo_vcs_info.json": b"1"})
        b = crate(**{"src/lib.rs": b"x", "Cargo.toml": b"m", "Cargo.toml.orig": b"# b", ".cargo_vcs_info.json": b"2"})
        c = crate(**{"src/lib.rs": b"y", "Cargo.toml": b"m"})
        self.assertEqual(pack_release.contents(a), pack_release.contents(b))
        self.assertNotEqual(pack_release.contents(a), pack_release.contents(c))

    def test_what_is_left_to_upload(self):
        todo = [("scx-base", "0.1.1"), ("scx-cadir-model", "0.1.0")]
        there = {"scx-cadir-model": "sum"}
        with mock.patch.object(pack_release, "published_sum", lambda n, v: there.get(n)), mock.patch.object(pack_release, "pack"):
            with mock.patch.object(pack_release, "same_as_published", return_value=True):
                self.assertEqual(pack_release.missing(todo, None), todo[:1])
            with mock.patch.object(pack_release, "same_as_published", return_value=False):
                with self.assertRaisesRegex(SystemExit, "raise the version"):
                    pack_release.missing(todo, None)

    def test_a_changed_crate_is_a_fault_but_on_main(self):
        with tempfile.TemporaryDirectory() as d:
            sums = Path(d) / "SUMS"
            sums.write_text("old")
            with (mock.patch.object(pack_release, "commit", return_value="c"),
                  mock.patch.object(pack_release, "crates", return_value=([], None)),
                  mock.patch.object(pack_release, "missing", side_effect=pack_release.Changed("x"))):
                with mock.patch("sys.argv", ["p", str(sums), "--main"]):
                    pack_release.main()
                self.assertFalse(sums.exists())
                with mock.patch("sys.argv", ["p", str(sums)]), self.assertRaises(pack_release.Changed):
                    pack_release.main()


class Fetch(unittest.TestCase):
    def tries(self, *answers):
        """(what fetch gave, how often it waited)"""
        def answer(*_, **__):
            a = left.pop(0)
            if isinstance(a, bytes):
                return io.BytesIO(a)
            raise a if isinstance(a, Exception) else urllib.error.HTTPError("u", a, "", {}, io.BytesIO())

        left = list(answers)
        with mock.patch("urllib.request.urlopen", answer), mock.patch("time.sleep") as sleep:
            try:
                got = pack_release.fetch("https://u")
            except OSError:
                got = "gave up"
        return got, sleep.call_count

    def test_an_outage_is_waited_for(self):
        self.assertEqual(self.tries(b"x"), (b"x", 0))
        self.assertEqual(self.tries(503, urllib.error.URLError("down"), TimeoutError(), 429, b"x"), (b"x", 4))
        self.assertEqual(self.tries(*[503] * 5), ("gave up", 4))

    def test_an_answer_is_not_asked_for_again(self):
        self.assertEqual(self.tries(404), (None, 0))
        self.assertEqual(self.tries(403), ("gave up", 0))


if __name__ == "__main__":
    unittest.main()
