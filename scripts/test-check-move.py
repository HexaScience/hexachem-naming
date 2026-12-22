"""Tests of check_move.py. Run: python scripts/test-check-move.py"""

import unittest

from check_move import compare

OLD, NEW = "crates/lib-a/src/old.rs", "crates/lib-b/src/new.rs"
CODE = """//! A file.
use crate::other::{a, b};

mod child;

/// Adds.
#[must_use]
pub(crate) fn add(a: i32, b: i32) -> i32 {
    use std::fmt;
    a + b // The sum.
}

pub struct Size { pub(crate) width: f64, height: [u8; 3] }

impl Size {
    const ZERO: Self = Self { width: 0.0, height: [0; 3] };
    fn wide(&self) -> bool { crate::other::limit(self.width) > crate::other::Limit::Max }
}

const TEXT: &str = "a // b { ;";
const fn quote() -> char { '"' }

#[cfg(test)]
mod tests {
    #[test]
    fn adds() { assert_eq!(super::add(1, 2), 3); }
}
"""


class Moves(unittest.TestCase):
    def moved(self, code):
        return compare({OLD: CODE}, {NEW: code})

    def accepted(self, code):
        moved, paths, changes = self.moved(code)
        self.assertEqual((moved, changes), (7, []))
        return paths

    def refused(self, before, after, *words):
        self.assertIn(before, CODE)
        changes = self.moved(CODE.replace(before, after))[2]
        self.assertEqual(len(changes), len(words), changes)
        for change, word in zip(changes, words):
            self.assertIn(word, change)

    def test_a_pure_move(self):
        self.assertEqual(self.accepted(CODE), [])

    def test_what_may_change(self):
        self.accepted(CODE.replace("pub(crate) ", "pub "))
        self.accepted(CODE.replace("pub(crate) fn", "fn"))
        self.accepted(CODE.replace("use crate::other::{a, b};", "use tm_editor::other::a;"))
        self.accepted(CODE.replace("mod child;", ""))
        self.accepted(CODE.replace("/// Adds.", "/// Adds two numbers."))
        self.accepted(CODE.replace("(a: i32, b: i32)", "(\n    a: i32,\n    b: i32,\n)"))
        self.accepted(CODE.replace("mod tests {", "mod other_tests {"))

    def test_a_changed_path_is_listed(self):
        self.assertEqual(self.accepted(CODE.replace("crate::other::limit", "tm_editor::limit")),
                         ["- crate::other::limit", "+ tm_editor::limit"])
        self.assertEqual(self.accepted(CODE.replace("crate::other::Limit", "Limit")),
                         ["- crate::other::Limit::Max"])

    def test_an_edited_line_is_refused(self):
        self.refused("a + b", "a - b", "edited: fn add")
        self.refused('"a // b { ;"', '"a // c { ;"', "edited: const TEXT")
        self.refused("height: [u8; 3]", "height: [u8; 4]", "edited: struct Size")
        self.refused("fn wide(&self)", "fn wide(&mut self)", "edited: fn wide in impl Size")
        self.refused("other::Limit::Max", "other::Limit::Min", "edited: fn wide")
        self.refused("#[must_use]\n", "", "edited: fn add")

    def test_a_condition_follows_a_module_into_its_file(self):
        app = "crates/lib-a/src/app"
        inside = "fn adds() { assert_eq!(1 + 1, 2); }\n"
        before = {f"{app}.rs": "#[cfg(test)]\nmod tests { " + inside + "}"}
        after = {f"{app}/tests/mod.rs": "mod sums;", f"{app}/tests/sums.rs": inside}
        self.assertEqual(compare(before, {**after, f"{app}.rs": "#[cfg(test)]\nmod tests;"}),
                         (1, [], []))
        self.assertEqual(len(compare(before, {**after, f"{app}.rs": "mod tests;"})[2]), 2)

    def test_a_lost_or_new_item_is_refused(self):
        self.refused("#[test]\n    fn adds", "fn adds", "edited: fn adds")
        self.refused("#[cfg(test)]\nmod", "mod", "added: fn adds", "removed: fn adds")
        self.refused("const TEXT", "const OTHER: u8 = 1;\nconst TEXT", "added: const OTHER")
        self.refused("impl Size", "impl Other", "added", "added", "removed", "removed")
        self.refused(CODE[CODE.index("const TEXT"):CODE.index("const fn")], "", "removed: const TEXT")

    def test_one_copy_of_two_is_not_enough(self):
        copy = "fn same() {}\n"
        self.assertEqual(compare({OLD: copy + "mod a { " + copy + "}"}, {NEW: copy})[2],
                         [f"removed: fn same ({OLD})"])

    def test_an_item_that_stays_is_not_counted(self):
        self.assertEqual(compare({OLD: CODE}, {OLD: CODE}), (0, [], []))


if __name__ == "__main__":
    unittest.main()
