"""Tests of prove_regression.py on a small repository, with a small script in place of Cargo.

Run: python scripts/test-prove-regression.py
"""

import contextlib
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import prove_regression

LIBRARY = "crates/a/src/lib.rs"
CODE = "pub fn answer() -> u32 { %s }\n\n#[cfg(test)]\nmod tests {\n%s}\n"
OLD_TEST = "    #[test]\n    fn is_small() { assert!(super::answer() < 50); }\n"
NEW_TEST = "    #[test]\n    fn is_right() { assert_eq!(super::answer(), 42); }\n"
# It prints what `cargo test` would print for the code in the current folder.
CARGO = f"""
from pathlib import Path
import sys
product, _, tests = Path("{LIBRARY}").read_text().partition("#[cfg(test)]")
if "added()" in tests and "added()" not in product:
    sys.exit("error[E0425]: cannot find function `added`")
for name in sys.argv[sys.argv.index("--") + 1:]:
    wrong = name == "is_right" and "42" not in product
    print(f"test tests::{{name}} ... {{'FAILED' if wrong else 'ok'}}")
    if wrong:
        print(f"thread 'tests::{{name}}' (7) panicked at src/lib.rs:8:27:")
        print("assertion `left == right` failed")
"""


class Proof(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name, "repository")
        self.root.mkdir()
        cargo = Path(folder.name, "cargo.py")
        cargo.write_text(CARGO, encoding="utf-8")
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.root)
        # A Git hook sets variables that would send these commands to the real repository.
        clean = {name: value for name, value in os.environ.items() if not name.startswith("GIT_")}
        for change in (mock.patch.dict(os.environ, clean, clear=True),
                       mock.patch.object(prove_regression, "CARGO", [sys.executable, "-B", str(cargo)])):
            change.start()
            self.addCleanup(change.stop)
        self.git("init", "-q", "-b", "main")
        self.commit(CODE % (41, OLD_TEST))
        self.git("checkout", "-q", "-b", "work")

    def git(self, *words):
        settings = ["-c", "user.name=t", "-c", "user.email=t@example.com", "-c", "core.autocrlf=false",
                    "-c", "commit.gpgsign=false"]
        return subprocess.run(["git", *settings, *words], check=True, stdout=subprocess.PIPE).stdout.decode()

    def commit(self, code):
        path = Path(LIBRARY)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(code.encode())
        self.git("add", "-A")
        self.git("commit", "-q", "-m", "change")

    def prove(self, *names, worktrees=1):
        """The exit code or message, and the output. Our worktree may not stay behind."""
        output = io.StringIO()
        output.reconfigure = lambda **_: None
        with mock.patch.object(sys, "argv", ["prove", "--base", "main", "--repeat", "2", *names]), \
                contextlib.redirect_stdout(output), contextlib.redirect_stderr(io.StringIO()):
            try:
                code = prove_regression.main()
            except SystemExit as stopped:
                code = stopped.code
        self.assertEqual(len(self.git("worktree", "list").splitlines()), worktrees)
        self.assertEqual(list(Path(".tmp").glob("*")), [])
        return code, output.getvalue()

    def test_a_test_that_fails_without_the_fix_is_a_proof(self):
        self.commit(CODE % (42, OLD_TEST + NEW_TEST))
        code, output = self.prove("is_right")
        self.assertEqual(code, 0, output)
        self.assertIn("| `a::is_right` | fails: assertion `left == right` failed (src/lib.rs:8:27) "
                      "| passes 2 of 2 |", output)

    def test_a_test_that_passes_without_the_fix_is_not(self):
        self.commit(CODE % (42, OLD_TEST.replace("50", "60")))
        code, output = self.prove()
        self.assertEqual(code, 1)
        self.assertIn("proves nothing", output)

    def test_a_fix_that_does_not_work_is_refused(self):
        self.commit(CODE % (43, OLD_TEST + NEW_TEST))
        code, output = self.prove()
        self.assertEqual(code, 1)
        self.assertIn("passes 0 of 2", output)

    def test_a_build_error_proves_nothing(self):
        self.commit(CODE % ("42 }\npub fn added() -> u32 { 42", NEW_TEST.replace("answer()", "added()")))
        code, output = self.prove()
        self.assertIn("No test ran without the fix", code)
        self.assertIn("E0425", output)

    def test_no_test_or_an_unknown_name(self):
        self.commit(CODE % (42, OLD_TEST))
        self.assertIn("no test", self.prove()[0])
        self.commit(CODE % (42, OLD_TEST + NEW_TEST))
        self.assertIn("is_small", self.prove("is_small")[0])

    def test_the_message_counts_the_tests_that_prove_nothing(self):
        self.commit(CODE % (42, OLD_TEST.replace("50", "60") + NEW_TEST))
        code, output = self.prove()
        self.assertEqual(code, 0, output)
        self.assertIn("1 of 2 tests prove the fix", output)
        self.assertIn("1 proves nothing", output)
        self.assertEqual(self.prove("is_small", "is_right")[0], 1)

    def test_another_worktree_whose_folder_is_away_stays_known(self):
        self.commit(CODE % (42, OLD_TEST + NEW_TEST))
        away = Path("..", "away")
        self.git("worktree", "add", "-q", "--detach", str(away))
        away.rename(Path("..", "elsewhere"))
        self.assertEqual(self.prove("is_right", worktrees=2)[0], 0)

    def test_the_variables_of_a_git_hook_are_ignored(self):
        self.commit(CODE % (42, OLD_TEST + NEW_TEST))
        wrong = {"GIT_DIR": "nowhere", "GIT_WORK_TREE": "nowhere", "GIT_INDEX_FILE": "nowhere"}
        os.environ.update(wrong)
        self.assertEqual(self.prove("is_right")[0], 0)


if __name__ == "__main__":
    unittest.main()
