"""Tests of weakened_tests.py. Run: python scripts/test-weakened-tests.py"""

import unittest

from weakened_tests import REASON, REFERENCE, explained, weakened

FILE = "crates/lib-a/tests/read.rs"
CODE = """
const LIMIT: f64 = 1e-9;

fn assert_near(a: f64, b: f64) { assert!((a - b).abs() < LIMIT, "{a} is far from {b}"); }

/// Reads water.
#[test]
fn reads_water() {
    let water = crate::file::read("O").expect("water");
    assert_eq!(water.formula(), "H2O", "the formula");
    assert!(water.is_neutral() && water.charge == 0);
    assert_near(water.mass(), 18.015);
}

#[tokio::test]
async fn keeps_the_notice_empty() {
    let app = App::new();
    assert!(app.notice.is_none());
    assert!(app.ready());
}

#[test]
#[should_panic]
fn refuses_nothing() { read(""); }
"""
WATER = CODE[CODE.index("/// Reads"):CODE.index("#[tokio")]


class Weakened(unittest.TestCase):
    def compare(self, before, after, code=CODE):
        self.assertIn(before, code)
        return weakened({FILE: code}, {FILE: code.replace(before, after)})

    def accepted(self, before, after):
        self.assertEqual(self.compare(before, after), {})

    def refused(self, before, after, item, *words):
        found = self.compare(before, after)
        self.assertEqual(list(found), ["lib-a::" + item])
        for word in words:
            self.assertIn(word, " ".join(found["lib-a::" + item]))

    def test_moves_and_new_names(self):
        other = "crates/lib-b/src/file/tests.rs"
        self.assertEqual(weakened({FILE: CODE}, {other: CODE}), {})
        inline = "fn product() {}\n\n#[cfg(test)]\nmod tests {\n" + CODE + "}\n"
        self.assertEqual(weakened({FILE: CODE}, {"crates/lib-a/src/lib.rs": inline}), {})
        self.accepted("fn reads_water", "fn water_is_read")

    def test_a_test_split_in_two_needs_a_reason(self):
        half = "    assert_near(water.mass(), 18.015);\n"
        self.refused(half, "}\n\n#[test]\nfn weighs_water() {\n    let water = read();\n" + half,
                     "reads_water", "18.015")

    def test_what_checks_as_much(self):
        self.accepted(WATER, WATER + WATER.replace("reads_water", "reads_it_again"))
        self.accepted('"the formula"', '"another message"')
        self.accepted("water.formula()", "water.names.formula()")
        self.accepted("water.is_neutral() && water.charge == 0",
                      "water.is_neutral());\n    assert_eq!(water.charge, 0")
        self.accepted("app.notice.is_none()", "!app.notices.is_open()")
        self.accepted("assert!(app.ready())", "assert_eq!(app.state, State::Ready)")

    def test_a_removed_or_disabled_test(self):
        self.refused(WATER, "", "reads_water", "test removed")
        self.refused("#[test]\nfn reads_water", '#[test]\n#[ignore = "slow"]\nfn reads_water',
                     "reads_water", "ignore")
        self.refused("#[test]\nfn reads_water", "#[cfg(windows)]\n#[test]\nfn reads_water",
                     "reads_water", "cfg(windows)")
        self.refused("#[should_panic]\n", "", "refuses_nothing", "should_panic")

    def test_a_removed_assertion(self):
        self.refused("    assert_near(water.mass(), 18.015);\n", "", "reads_water", "assertion removed", "18.015")
        self.refused(" && water.charge == 0", "", "reads_water", "assertion removed", "water.charge==0")
        self.refused("assert!(app.ready())", "assert!(true)", "keeps_the_notice_empty", "assertion removed")

    def test_another_expected_value(self):
        self.refused('"H2O"', '"HO"', "reads_water", 'no longer expects "H2O" (now "HO")')
        self.refused("18.015", "18.02", "reads_water", "18.015")
        self.refused("charge == 0", "charge <= 0", "reads_water", "no longer expects ==")
        self.refused("notice.is_none()", "notice.is_some()", "keeps_the_notice_empty", "is_none")
        code = CODE.replace("app.ready()", "app.tool == Tool::Bond")
        self.assertTrue(self.compare("Tool::Bond", "Tool::Select", code))
        self.assertFalse(self.compare("Tool::Bond", "tools::Tool::Bond", code))
        self.refused("app.ready()", "!app.ready()", "keeps_the_notice_empty", "the opposite")
        self.refused("app.ready()", "app.ready() || app.closed()", "keeps_the_notice_empty", "||")

    def test_a_changed_tolerance(self):
        self.refused("1e-9", "1e-2", "LIMIT", "1e-9 -> 1e-2")

    def test_reference_files(self):
        self.assertTrue(REFERENCE.match("crates/lib-b/tests/snapshots/bond.png"))
        self.assertTrue(REFERENCE.match("crates/lib-a/tests/fixtures/tmol/water.tmol"))
        self.assertFalse(REFERENCE.match("crates/lib-a/tests/fixtures/README.md"))

    def test_reasons(self):
        def reasons(line):
            return [item for item, _ in REASON.findall("Fix it\n\n" + line + "\n")]

        good = reasons("Test-Change: lib-a::reads_water: the mass was wrong, see #12")
        self.assertTrue(explained("lib-a::reads_water", good))
        self.assertFalse(explained("lib-a::reads_waters", good))
        self.assertEqual(reasons("Test-Change: lib-a::reads_water: updated"), [])
        self.assertTrue(explained("lib-a::reads_water", ["lib-a::reads_*"]))
        self.assertTrue(explained("crates/lib-b/tests/snapshots/a.png", ["crates/lib-b/tests/snapshots/*"]))
        for wide in ("*", "lib-a::*", "lib-*", "crates/*", "crates/lib-a/*"):
            self.assertFalse(explained("lib-a::reads_water", [wide]), wide)
            self.assertFalse(explained("crates/lib-a/tests/fixtures/a.tmol", [wide]), wide)


def test(name, *lines):
    return f"#[test]\nfn {name}() {{\n    " + "\n    ".join(lines) + "\n}\n"


class Holes(unittest.TestCase):
    """Ways to weaken a test that went unseen at first."""

    def refused(self, before, after, *words, files=(FILE, FILE)):
        found = weakened({files[0]: before}, {files[1]: after})
        self.assertTrue(found, after)
        for word in words:
            self.assertIn(word, str(dict(found)))

    def accepted(self, before, after):
        self.assertEqual(weakened({FILE: before}, {FILE: after}), {})

    def test_an_unrelated_new_test_excuses_nothing(self):
        dirty, open_ = "assert!(app.is_dirty());", "assert!(app.is_open());"
        old = test("one", "let app = load();", dirty, open_)
        cut = test("one", "let app = load();", open_)
        other = test("two", "let app = App::new(); app.paint(3); app.close();", dirty)
        self.refused(old, cut + other, "lib-a::one", "is_dirty")
        self.assertIn("lib-a::one", weakened({FILE: old}, {FILE: cut, "crates/lib-b/tests/a.rs": other}))
        self.refused(test("one", "let app = load();", dirty), other, "lib-a::one", "removed")
        self.refused(test("one", "let app = load();", "assert!(app.document().is_dirty());", open_),
                     cut + test("two", "let app = load();", "assert!(app.document().is_empty());"),
                     "lib-a::one", "is_dirty")

    def test_swapped_values(self):
        self.refused(test("one", "assert_eq!(a(), 3);", "assert_eq!(b(), 4);"),
                     test("one", "assert_eq!(a(), 4);", "assert_eq!(b(), 3);"), "3 (now 4)", "4 (now 3)")

    def test_an_assertion_moved_to_a_helper(self):
        old = test("one", "let app = load();", "assert!(app.is_dirty());", "assert!(app.is_open());")
        cut = test("one", "let app = load();", "still_dirty(&app);", "assert!(app.is_open());")
        helper = "fn still_dirty(app: &App) {\n    assert!(app.is_dirty());\n}\n"
        self.accepted(old, cut + helper)
        self.accepted(cut + helper, old)
        self.refused(old, cut.replace("    still_dirty(&app);\n", "") + helper, "is_dirty")

    def test_a_dropped_negation(self):
        for before, after in (("!app.is_dirty()", "app.is_dirty() == true"),
                              ("!app.menu_open()", "app.menu().is_some()"),
                              ("!app.menu_open()", "app.menu().is_ok()"),
                              ("app.menu().is_some()", "!app.menu_open()"),
                              ("app.menu().is_none()", "app.menu_open()"),
                              ("app.is_dirty()", "app.is_dirty() == false")):
            self.refused(test("one", f"assert!({before});"), test("one", f"assert!({after});"))
        for before, after in (("!app.menu_open()", "app.menu().is_none()"),
                              ("!app.menu().is_some()", "app.menu().is_none()"),
                              ("!app.rows().is_empty()", "app.rows().len() == 3"),
                              ("app.menu().is_some()", "app.menu() == Some(2)")):
            self.accepted(test("one", f"assert!({before});"), test("one", f"assert!({after});"))

    def test_a_test_that_no_longer_runs(self):
        old = test("one", "let app = load();", "assert!(app.is_open());")
        self.refused(old, "#[cfg_attr(windows, ignore)]\n" + old, "ignore")
        self.refused(f"mod a {{\n{old}}}\n", f"#[cfg(unix)]\nmod a {{\n{old}}}\n", "unix")
        self.accepted(f"mod a {{\n{old}}}\n", f"#[cfg(test)]\nmod a {{\n{old}}}\n")
        self.refused(old, test("one", "return;", "let app = load();", "assert!(app.is_open());"), "return")
        self.refused(old, test("one", "let app = load();", "if app.ready() { assert!(app.is_open()); }"),
                     "condition")
        self.accepted(f"#[cfg(all(test, unix))]\nmod a {{\n{old}}}\n",
                      f"#[cfg(test)]\n#[cfg(unix)]\nmod a {{\n{old}}}\n")
        main = "crates/lib-a/tests/it/main.rs"
        found = weakened({main: "mod read;\n"}, {main: "#[cfg(unix)]\nmod read;\n"})
        self.assertEqual(list(found), ["crates/lib-a/tests/it/read"])
        inner = "#![allow(unused)]\n#[cfg(unix)]\nmod read;\n"
        self.assertEqual(weakened({main: "mod read;\n"}, {main: inner}), found)
        found = weakened({main: "mod read;\n"}, {main: "\n"}, {"crates/lib-a/tests/it/read.rs"})
        self.assertEqual(list(found), ["crates/lib-a/tests/it/read"])
        self.assertEqual(weakened({main: "mod read;\n"}, {main: "\n"}), {})

    def test_constants(self):
        self.refused("const TOL: f64 = 0.01;", "const TOL: f64 = f64::MAX;", "lib-a::TOL")
        other = "crates/lib-a/tests/other.rs"
        found = weakened({FILE: "const TOL: f64 = 0.01;", other: "const TOL: f64 = 5.0;"},
                         {FILE: "const TOL: f64 = 5.0;", other: "const TOL: f64 = 5.0;"})
        self.assertEqual(list(found), ["lib-a::TOL"])
        self.assertEqual(weakened({FILE: "const TOL: f64 = 0.01;"}, {other: "const TOL: f64 = 0.01;"}), {})
        self.assertTrue(weakened({FILE: "const TOL: f64 = 0.01;"}, {other: "const TOL: f64 = 0.1;"}))


if __name__ == "__main__":
    unittest.main()
