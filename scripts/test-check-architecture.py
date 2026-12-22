"""Give every structure rule one small workspace that passes and one that is refused."""

from pathlib import Path
import tempfile
import unittest
from unittest import mock

import check_architecture as arch
from structure import layers, lints, source

MANIFEST = "[package]\n\n[lints]\nworkspace = true\n"
CLIPPY = """
max-struct-bools = 2 # The reason.
disallowed-methods = [
    { path = "a#b", reason = "c" }, # Why.
]
"""
CANARY = 'fn canaries() {\n    canary!("a#b", x::a#b::<u8>);\n}\n'
LIBRARY = "crates/hexachem-naming/src/"
TOOL = "crates/naming-corpus/src/main.rs"
GOOD = {
    "clippy.toml": CLIPPY,
    "crates/hexachem-naming/Cargo.toml": MANIFEST,
    "crates/naming-corpus/Cargo.toml": MANIFEST,
    lints.CANARIES: CANARY,
    LIBRARY + "lib.rs": "mod first;\nmod second;\nmod third;\n",
    LIBRARY + "first.rs": "",
    LIBRARY + "second.rs": "use crate::first::Item;\n",
    LIBRARY + "third.rs": "",
    TOOL: "fn main() {}\n",
}


def uses(*names, kind=None):
    return {"dependencies": [{"name": name, "kind": kind} for name in names]}


def lines(count):
    return "    step();\n" * count


class CheckArchitecture(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name).resolve()
        self.packages = {"hexachem-naming": uses("thiserror"),
                         "naming-corpus": uses("hexachem-naming", "inchi")}
        for name, text in GOOD.items():
            self.write(name, text)
        for name, value in (("MODULES", ["first", "second", "third"]),
                            ("LIBRARIES", {"inchi", "thiserror"})):
            rule = mock.patch.object(layers, name, value)
            rule.start()
            self.addCleanup(rule.stop)

    def write(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    def problems(self):
        return arch.check(self.root, self.packages)

    def refused(self, sentence):
        found = self.problems()
        self.assertEqual(len(found), 1, found)
        self.assertIn(sentence, found[0])

    def test_good_workspace(self):
        self.assertEqual(self.problems(), [])

    def test_each_dependency_rule(self):
        library, tool = "hexachem-naming", "naming-corpus"
        for crate, package, sentence in (
            (library, uses("thiserror", tool), "hexachem-naming -> naming-corpus goes against"),
            (library, uses("thiserror", "inchi"), "Only naming-corpus may use the library inchi"),
            (library, uses("thiserror", "rand"), "The library rand is new"),
            (library, uses("thiserror", "rand", kind="dev"), "The library rand is new"),
            (library, uses(), "No manifest names the library thiserror"),
            ("new-crate", uses(), "The crate new-crate has no layer"),
        ):
            with self.subTest(sentence), mock.patch.dict(self.packages, {crate: package}):
                self.refused(sentence)
        with mock.patch.dict(self.packages, {library: uses("thiserror", tool, kind="dev")}):
            self.assertEqual(self.problems(), [])
        with mock.patch.object(layers, "LAYER_OF", {**layers.LAYER_OF, "old-crate": 1}):
            self.refused("The crate old-crate is no longer in the workspace")

    def test_each_source_rule(self):
        name = LIBRARY + "third.rs"
        for text, sentence in (
            ("use std::{fs, io};\n", "third.rs uses the disk"),
            ("fn f() { std::thread::yield_now() }\n", "third.rs uses the disk"),
            ("#[cfg(windows)]\nfn f() {}\n", "third.rs uses the disk"),
            ("fn f() { std::time::Instant::now() }\n", "third.rs uses the disk"),
            ("#[non_exhaustive]\npub enum A {}\n", "third.rs:1 uses `#[non_exhaustive]`"),
            ("fn f() -> Result<Vec<Option<u8>>, String> {}\n", "returns plain text as an error"),
            ("fn f(a: f32, b: usize, c: u8) {}\n", "takes three plain numbers or more"),
            ('#[allow(a, reason = "b")]\nfn f() {}\n', "switches a warning off with `allow`"),
            ("fn f();\n" * 501, "third.rs has 501 code lines and the limit is 500"),
            (f"fn long() {{\n{lines(101)}}}\n", "::long has 101 code lines and the limit is 100"),
        ):
            with self.subTest(sentence):
                self.write(name, text)
                self.refused(sentence)

    def test_what_is_allowed(self):
        self.write(LIBRARY + "third.rs", (
            "// std::fs, #[non_exhaustive]\n"
            'const A: &str = "std::fs { crate::reader";\n'
            "use std::io::Read;\n"
            '#[expect(dead_code, reason = "b")]\n'
            "fn f(a: f32, b: f32, c: Atom) -> Result<String, Error> {}\n"
            f"fn short() {{\n{lines(100)}\n    // a comment\n}}\n"
            "#[cfg(test)]\nmod tests {\n    use std::fs;\n}\n"
            "#[cfg(test)]\nmod checks;\n"))
        self.write(LIBRARY + "third/checks.rs", "use std::fs;\n" * 501)
        self.write(TOOL, "use std::env;\n\nfn main() {}\n")
        self.assertEqual(self.problems(), [])

    def test_module_order(self):
        for text in ("use crate::third::A;\n", "fn f() { super::third::g() }\n", "use crate::{third::*, x};\n"):
            with self.subTest(text):
                self.write(LIBRARY + "first.rs", text)
                self.refused("The module first uses third, which stands after it")
        self.write(LIBRARY + "first.rs", "")
        # The later module is named through what the root of the crate exports.
        root = GOOD[LIBRARY + "lib.rs"]
        self.write(LIBRARY + "lib.rs", root + "pub use third::A;\n")
        self.write(LIBRARY + "first.rs", "use crate::A;\n")
        self.refused("The module first uses third")
        self.write(LIBRARY + "first.rs", "")
        self.write(LIBRARY + "lib.rs", root + "mod fourth;\n")
        self.write(LIBRARY + "fourth.rs", "")
        self.refused("The module fourth of hexachem-naming has no place")
        (self.root / LIBRARY / "fourth.rs").unlink()
        (self.root / LIBRARY / "third.rs").unlink()
        self.write(LIBRARY + "lib.rs", "mod first;\nmod second;\n")
        self.refused("hexachem-naming has no module third any more")

    def test_circles_of_imports(self):
        self.write(LIBRARY + "first.rs", "use crate::second::A;\n")
        found = "\n".join(self.problems())
        self.assertIn("hexachem-naming::first is in a circle of imports (first -> second -> first)", found)
        self.assertIn("The module first uses second, which stands after it", found)

    def test_each_lint_rule(self):
        crate = "crates/hexachem-naming/clippy.toml"
        for name, text, sentence in (
            ("crates/naming-corpus/Cargo.toml", "[package]\n", "does not take the shared lints"),
            (lints.CANARIES, "", "clippy.toml forbids `a#b` without a canary"),
            (lints.CANARIES, CANARY + 'canary!("c::d", c::d);\n', "a canary for `c::d`, which clippy.toml"),
            (lints.CANARIES, CANARY.replace("x::a#b", "x::a#bc"), "The canary for `a#b`"),
            (crate, CLIPPY.replace("= 2", "= 3"), "misses its line `max-struct-bools = 2`"),
            (crate, CLIPPY.replace('"c"', '"d"'), "misses its line `{ path = \"a#b\", reason = \"c\" }`"),
        ):
            with self.subTest(sentence):
                self.write(name, text)
                self.refused(sentence)
                self.write(name, GOOD.get(name, CLIPPY + "max-fn-params-bools = 1\n"))
        self.assertEqual(self.problems(), [])

    def test_import_order(self):
        name = LIBRARY + "third.rs"
        start = "//! A file.\n\n"
        for text, line in (
            ("use kurbo::A;\n\nuse std::fmt;\n", 5),
            ("use crate::first::A;\nuse kurbo::{\n    B,\n};\n", 4),
            ("use std::fmt;\nuse kurbo::A;\n", 4),
            ("mod own;\n\nuse own::A;\nuse kurbo::B;\n", 6),
        ):
            with self.subTest(text):
                self.write(name, start + text)
                self.refused(f"{name}:{line} is an import out of place")
        for text in (
            "use std::fmt;\nuse std::io::{\n    A,\n};\n\nuse ::kurbo::A;\n\nuse super::B;\nuse crate::C;\n",
            "use crate::A;\npub use kurbo::B;\n",
            "use crate::A;\n\n// Another block.\nuse kurbo::B;\n",
            "use crate::A;\n\n#[cfg(test)]\nmod tests {\n    use crate::B;\n    use std::fmt;\n}\n",
            "mod own;\n\nuse kurbo::B;\n\nuse own::A;\n",
        ):
            with self.subTest(text):
                self.write(name, start + text)
                self.assertEqual(self.problems(), [])

    def test_code_after_a_test_only_part_still_counts(self):
        for code in (
            "struct S {\n#[cfg(test)]\nlast: u8\n}\nKEPT",
            "struct S {\n#[cfg(test)]\nfirst: Vec<(u8, u8)>,\nKEPT: u8,\n}",
            "#[cfg(test)]\nfn g<A, B>(a: [u8; 3]) {}\nKEPT",
        ):
            with self.subTest(code):
                self.assertIn("KEPT", source.without_tests(source.mask(code)))


if __name__ == "__main__":
    unittest.main()
