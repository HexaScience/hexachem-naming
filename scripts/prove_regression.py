"""Show that the tests of a fix fail without the fix, and pass with it.

    python scripts/prove_regression.py                   every test that the branch adds or changes
    python scripts/prove_regression.py NAME...           these tests, which must all fail before
    python scripts/prove_regression.py --base A --head B NAME...

It checks out the head commit in a temporary worktree, puts the product code of the base back
under the tests of the head, and runs the tests there: they must fail. Then it puts the fix back
and runs them again: they must pass every time. A build error proves nothing, so the test must
only call functions that the base already has.

It reads commits only, and compiles in the worktree. Both disappear at the end. The first build
of a large crate is long and takes several gigabytes. The output is a table for the pull request.
"""

import argparse
from collections import defaultdict
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from check_move import git, read
from weakened_tests import REFERENCE, match_tests, split, tests_of

CARGO = ["cargo"]
RESULT = re.compile(r"^test (?:\S+::)?(\w+)(?: - should panic)? \.\.\. (ok|FAILED)", re.M)


def changed_tests(base, head, paths):
    """Return the tests that the branch adds or changes, as {(crate, name): file}."""
    names = {path for path in paths if path.endswith(".rs")}
    sides = [[test for file, source in sorted(read(commit, names).items())
              for test in tests_of(file, source) if test.is_test] for commit in (base, head)]
    pairs, _, new = match_tests(*sides)
    new += [after for before, after in pairs if before.words != after.words]
    return {tuple(test.name.split("::")): test.file for test in new}


def remove_fix(base, head, paths, folder):
    """Put the product code of `base` in `folder`, under the tests of `head`."""
    kept = {path for path in paths
            if "/tests/" in path or REFERENCE.match(path) or path.endswith("Cargo.toml")}
    rust = {path for path in paths - kept if path.endswith(".rs")}
    old, new = read(base, rust), read(head, rust)
    present = set(git("ls-tree", "-r", "-z", "--name-only", base, "--", "crates").split("\0"))
    for path in sorted((paths - kept) & present):
        target = folder / path
        if path in new:
            product = split(path, old[path])[0]
            if not product:
                continue
            content = (product + "\n" + split(path, new[path])[1]).encode()
        else:
            content = subprocess.run(["git", "show", f"{base}:{path}"], check=True,
                                     stdout=subprocess.PIPE).stdout
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(content)


def targets(folder, crate, files):
    """The options that make Cargo build only the programs that hold these tests."""
    options = set()
    root = folder / "crates" / crate
    for file in files:
        inside = Path(file).relative_to(f"crates/{crate}")
        if inside.parts[0] == "src":
            options |= {("--lib",)} if (root / "src/lib.rs").is_file() else set()
            options |= {("--bins",)} if (root / "src/main.rs").is_file() else set()
        else:
            name = Path(inside.parts[1]).stem
            known = (root / "tests" / f"{name}.rs", root / "tests" / name / "main.rs")
            options.add(("--test", name) if any(path.is_file() for path in known) else ("--tests",))
    return [word for option in sorted(options) for word in option]


def run(folder, tests):
    """Return {(crate, name): set of results}, and the whole output."""
    # The old code under new tests may leave unused items, which must not stop the build.
    env = {**os.environ, "CARGO_TARGET_DIR": str(folder / "target"), "CARGO_BUILD_WARNINGS": "allow",
           "CARGO_INCREMENTAL": "0", "CARGO_TERM_COLOR": "never"}
    results, output = defaultdict(set), ""
    for crate in sorted({crate for crate, _ in tests}):
        names = sorted(name for owner, name in tests if owner == crate)
        files = [file for (owner, _), file in tests.items() if owner == crate]
        command = [*CARGO, "test", "--locked", "--no-fail-fast", "-p", crate, "--all-features",
                   *targets(folder, crate, files), "--", *names]
        print("$", *command, file=sys.stderr, flush=True)
        text = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT).stdout.decode("utf-8", "replace")
        output += text
        for name, result in RESULT.findall(text):
            if name in names:
                results[crate, name].add(result)
    return results, output


def reason(name, output):
    """The place and the first line of the failure of a test."""
    found = re.search(rf"thread '(?:\S+::)?{name}'[^\n]* panicked at ([^\n]+):\r?\n([^\r\n]*)", output)
    return f"{found[2].replace('|', '/')} ({found[1]})" if found else "no message"


def compare(base, head, paths, tests, repeat):
    """Run the tests without and with the fix, in a worktree that is removed at the end."""
    # Copies stay under .tmp/ of the main clone (decision 0003).
    copies = Path(git("rev-parse", "--path-format=absolute", "--git-common-dir").strip()).parent / ".tmp"
    copies.mkdir(exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="prove-", dir=copies))
    try:
        git("worktree", "add", "--quiet", "--detach", str(folder), head)
        remove_fix(base, head, paths, folder)
        before, output = run(folder, tests)
        after = []
        if before:
            git("-C", str(folder), "checkout", "--quiet", "--force", head, "--", ".")
            # Cargo compares dates: the files of the fix must be newer than the first build.
            for path in filter(Path.is_file, (folder / path for path in paths)):
                path.touch()
            after = [run(folder, tests)[0] for _ in range(repeat)]
        return before, output, after
    finally:
        shutil.rmtree(folder, ignore_errors=True)
        # Forget this worktree only: `prune` would also forget one whose disk is not connected.
        subprocess.run(["git", "worktree", "remove", "--force", str(folder)], stderr=subprocess.DEVNULL)
        if folder.exists():
            print(f"Delete this folder by hand: {folder}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--base", default="origin/main")
    parser.add_argument("--head", default="HEAD")
    parser.add_argument("--repeat", type=int, default=3, help="number of runs with the fix")
    parser.add_argument("names", nargs="*", help="test functions that must all fail without the fix")
    options = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    # A Git hook sets variables that would send every Git command to another folder.
    for name in git("rev-parse", "--local-env-vars").split():
        os.environ.pop(name, None)
    head = git("rev-parse", "--verify", options.head + "^{commit}").strip()
    base = git("merge-base", options.base, head).strip()
    paths = set(filter(None, git("diff", "--no-renames", "--name-only", "-z", base, head,
                                 "--", "crates").split("\0")))
    tests = changed_tests(base, head, paths)
    if options.names:
        unknown = set(options.names) - {name for _, name in tests}
        if unknown:
            sys.exit(f"Not added or changed by this branch: {', '.join(sorted(unknown))}")
        tests = {test: file for test, file in tests.items() if test[1] in options.names}
    if not tests:
        sys.exit("This branch adds or changes no test.")

    before, output, after = compare(base, head, paths, tests, options.repeat)
    if not before:
        print(*output.splitlines()[-25:], sep="\n")
        sys.exit("No test ran without the fix, which proves nothing. The last lines are above.")
    print(f"Base `{base[:12]}`, head `{head[:12]}`.\n")
    print("| Test | Without the fix | With the fix |\n| --- | --- | --- |")
    failed, passed = 0, True
    for test in sorted(tests):
        if "FAILED" in before[test]:
            failed += 1
            shown = f"fails: {reason(test[1], output)}"
        else:
            shown = "passes, so it proves nothing" if before[test] else "did not run"
        good = sum(results[test] == {"ok"} for results in after)
        passed = passed and good == options.repeat
        print(f"| `{'::'.join(test)}` | {shown} | passes {good} of {options.repeat} |")
    proven = failed == len(tests) if options.names else failed > 0
    idle = len(tests) - failed
    print(f"\n{failed} of {len(tests)} tests prove the fix"
          + (f", {idle} {'proves' if idle == 1 else 'prove'} nothing." if idle else "."))
    if not passed:
        print("Some tests do not pass every time with the fix.")
    print("Result: " + ("proven." if proven and passed else "not proven."))
    return int(not (proven and passed))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except subprocess.CalledProcessError as error:
        sys.exit(f"The proof could not run: {error}")
