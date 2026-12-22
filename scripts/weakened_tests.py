"""List the existing tests that a branch weakens without a written reason.

    python scripts/weakened_tests.py                      compare HEAD with origin/main
    python scripts/weakened_tests.py --base A --head B    compare two commits

It reads commits only and compiles nothing. It reports:

- a test that disappears or is ignored, a new condition (`#[cfg]`) on a test or on its module, and
  one more `return` in a test;
- an assertion that disappears, checks less, or moves inside an `if` or a `match`;
- another expected value: a number, a text, a named choice such as `Tool::Bond`, a yes or no, or
  a comparison sign in an assertion;
- another numeric constant of the test code, such as a tolerance;
- a reference file, under `fixtures/` or `snapshots/`, that changes or disappears.

A test may go to another file or crate, or get another name, and its assertions may go to a new
function that it calls. An assertion may name its functions and variables in another way. Those are
not reported. An assertion that goes to another test is reported, even when a test is split in two:
nothing shows that the other test checks the same case.

The script does not see these changes, so the reviewer looks for them:

- a removed row in a table of cases, or another value in a variable;
- a function that takes the place of another in an assertion, or other steps before it;
- two assertions with the same subject that change places;
- a loop that no longer runs, or a check made with `expect` or `?` that disappears;
- a constant that gets another name and another value.

A line in a commit message of the branch gives the reason. The item is a test, a constant or a
file, as the report writes it. It may end with `*`, after at least four letters of the name:

    Test-Change: naming-corpus::reads_acetone: the old structure was wrong, see rule P-64
"""

import argparse
from collections import Counter, defaultdict, namedtuple
import re
import subprocess
import sys

from check_move import CLOSING, end_of_group, git, plain, tokens
from check_move import split as split_items
from structure.source import end_of_item, mask

REFERENCE = re.compile(r"crates/[^/]+/(?:.+/)?(?:fixtures|snapshots)/(?!.*\.md$)")
TEST_FILE = re.compile(r"/tests/|(?:/|_)tests\.rs$")
TEST_BLOCK = re.compile(
    r"^[ \t]*#\[cfg\((?:all\()?\s*test\b[^\n]*\]\s*(?:#\[[^\]]*\]\s*)*(?P<module>mod \w+ \{)", re.M)
# Files in src/ that only `#[cfg(test)]` loads and whose name does not say so.
TEST_MODULES = set()
ASSERTION = re.compile(r"(?:prop_)?assert(?:_\w+)?")
MODIFIERS = {"async", "const", "unsafe", "extern"}
# What an assertion expects, in text whose words are separated by spaces.
VALUE = re.compile(
    r'(?:br|cr|r)#*".*?"#*|[bc]?"(?:\\.|[^"\\])*"|b?\'(?:\\.[^\']*|[^\\\'])\''
    r"|(?<![.\w] )(?<!\w)\d\w*(?: \. \d\w*)?(?:(?<=[eE]) [-+] \d+)?"
    r"|\b(?:true|false|is_some|is_none|is_ok|is_err)\b"
    r"|(?<=:: )[A-Z]\w*\b(?! ::)"
    r"|[=!<>] =|(?<!-) > |(?<!:) < |! (?=[\w(])|& &",
    re.S,
)
# Words that say yes or no. An odd number of the negative ones makes the assertion negative, so
# `is_none()` may become `!is_open()`, but not `is_open()`.
SIGNS = {"!", "is_some", "is_none", "is_ok", "is_err"}
NEGATIVE = re.compile(r"\b(?:is_none|is_err|is_empty)\b|= = (?:false|None|Err)\b(?! \.)|! (?=[\w(])")
# After a bracket or a comma, `||` starts a closure.
OR = re.compile(r"(?<![(,=] )\| \|")
NUMBER = re.compile(r"\bconst (\w+): (?:f32|f64|[iu](?:8|16|32|64|128|size)) = ([^;]+);")
REASON = re.compile(r"^Test-Change:[ \t]*(\S+?):[ \t]+(\S.{14,})$", re.M)
WIDE_ITEM = re.compile(r"[\w-]+::\w{4,}\*|crates/[^/*]+/[^*]*/\*")

Test = namedtuple("Test", "name file is_test limits checks words")
Check = namedtuple("Check", "kind text values guards")


def functions(words):
    """Yield the attributes, name and body of each function, also in `impl` and `mod` blocks.

    A condition on a module counts for each function inside.
    """
    at, attributes, end, around = 0, [], len(words), []
    while at < end:
        around = [(after, texts) for after, texts in around if after > at]
        if words[at] == "#" and words[at + 1:at + 2] == ["["]:
            after = end_of_group(words, at + 1)
            attributes.append(" ".join(words[at + 2:after - 1]))
            at = after
            continue
        if words[at] == "mod" and words[at + 2:at + 3] == ["{"]:
            around.append((end_of_group(words, at + 2), attributes))
        if words[at] == "fn":
            body = at + 2
            while body < end and words[body] not in ("{", ";"):
                body = end_of_group(words, body) if words[body] in ("(", "[") else body + 1
            after = end_of_group(words, body) if words[body:body + 1] == ["{"] else body + 1
            outside = [text for _, texts in around for text in texts]
            yield attributes + outside, words[at + 1], words[body:after]
            at = after
        else:
            at += 1
            if words[at - 1] in MODIFIERS or words[at - 1].startswith('"'):
                continue
        attributes = []


def assertions(body):
    """Yield the position of each assertion, and the number of `if` and `match` around it."""
    blocks, header = [], set()
    for at, word in enumerate(body):
        if word == "{":
            blocks.append(bool(header & {"if", "else", "match"}))
        elif word == "}" and blocks:
            blocks.pop()
        header = set() if word in ("{", "}", ";") else header | {word}
        if ASSERTION.fullmatch(word):
            yield at, sum(blocks)


def pieces(words, separator):
    """Cut the words at a separator that stands outside every bracket."""
    found, at, first = [], 0, 0
    while at < len(words):
        if words[at] in CLOSING:
            at = end_of_group(words, at)
        elif words[at:at + len(separator)] == separator:
            found.append(words[first:at])
            at = first = at + len(separator)
        else:
            at += 1
    return found + [words[first:]]


def checks_of(name, words, guards):
    """What one assertion checks, without the message that it shows when it fails."""
    macro = words[0] == "!"
    arguments = [part for part in pieces(words[1 + macro:-1], [","]) if part]
    kind = name.replace("prop_", "")
    if macro and kind in ("assert_eq", "assert_ne"):
        sign = ["=" if kind == "assert_eq" else "!", "="]
        conditions = [arguments[0] + sign + arguments[1]]
    elif macro and kind == "assert":
        # `assert!(a && b)` is the same as two assertions.
        either = len(pieces(arguments[0], ["|", "|"])) > 1
        conditions = [arguments[0]] if either else pieces(arguments[0], ["&", "&"])
    else:
        conditions = [words[1 + macro:-1]]
    for condition in conditions:
        # The text of an `expect` is a message, not a result.
        text = re.sub(r'(\. expect(?:_err)? \() "[^"]*"', r"\1", plain(condition)[0])
        if text and text != "true":
            values = Counter(value.strip() for value in VALUE.findall(text))
            plain_kind = "assert" if macro and kind[6:] in ("", "_eq", "_ne") else kind
            yield Check(plain_kind, text, values, guards)


def inner_attributes(words):
    """Return the `#![...]` lines at the top of a file, and the words after them."""
    texts, at = [], 0
    while words[at:at + 3] == ["#", "!", "["]:
        after = end_of_group(words, at + 2)
        texts.append(" ".join(words[at + 3:after - 1]))
        at = after
    return texts, words[at:]


def conditions(attributes):
    """Return what each `cfg` asks for, one by one. `test` itself does not count."""
    found = set()
    for text in attributes:
        words = text.split(" ") if text.startswith("cfg (") else []
        if words[2:4] == ["all", "("]:
            found |= {" ".join(part) for part in pieces(words[4:-2], [","]) if part}
        elif words:
            found.add(" ".join(words[2:-1]))
    return {f"cfg ( {text} )" for text in found - {"test"}}


def tests_of(file, source):
    """The tests of a file, and its other functions that contain an assertion."""
    crate = file.split("/")[1]
    whole_file, words = inner_attributes(tokens(source))
    for attributes, name, body in functions(words):
        checks = []
        for at, guards in assertions(body):
            opening = at + 1 + (body[at + 1:at + 2] == ["!"])
            if body[opening:opening + 1] in (["("], ["["], ["{"]):
                checks += checks_of(body[at], body[at + 1:end_of_group(body, opening)], guards)
        is_test = any(re.search(r"(?:^|:: )test\b(?! \))", text) and not text.startswith("cfg")
                      for text in attributes)
        limits = conditions(attributes + whole_file) | {
            text for text in attributes if re.match(r"ignore|should_panic|cfg_attr \(.*\bignore\b", text)}
        if is_test or checks:
            yield Test(f"{crate}::{name}", file, is_test, limits, checks, Counter(body))


def alike(left, right):
    """How much two counters share, from 0 to 1."""
    total = sum((left | right).values())
    return sum((left & right).values()) / total if total else 1.0


def same_subject(left, right):
    """How much two assertions share apart from the values they expect, from 0 to 1."""
    return alike(*(Counter(VALUE.sub("", check.text).split()) for check in (left, right)))


def take_pairs(old, new, score, least):
    """Remove the best pairs from both lists, and return them."""
    ranked = sorted(((score(left, right), -i, -j) for i, left in enumerate(old)
                     for j, right in enumerate(new)), reverse=True)
    pairs, used_old, used_new = [], set(), set()
    for value, i, j in ranked:
        if value >= least and -i not in used_old and -j not in used_new:
            used_old.add(-i)
            used_new.add(-j)
            pairs.append((old[-i], new[-j]))
    old[:] = [item for i, item in enumerate(old) if i not in used_old]
    new[:] = [item for j, item in enumerate(new) if j not in used_new]
    return pairs


def match_tests(before, after):
    """Pair the tests by name, then by content. Return the pairs, the lost and the new ones."""
    old, new = defaultdict(list), defaultdict(list)
    for side, tests in ((old, before), (new, after)):
        for test in tests:
            side[test.name.split("::")[1], test.is_test].append(test)
    pairs, lost, gained = [], [], []
    for key in {**old, **new}:
        pairs += take_pairs(old[key], new[key], lambda left, right: (
            (left.file == right.file) + alike(left.words, right.words)), 0)
        lost += old[key]
        gained += new[key]
    pairs += take_pairs(lost, gained, lambda left, right: (
        alike(left.words, right.words) if left.is_test == right.is_test else 0), 0.6)
    return pairs, lost, gained


def short(text):
    """The text of an assertion as a line of the report."""
    return re.sub(r" ?([^\w\s]) ?", r"\1", text)[:100]


def less(old, new):
    """Say what the new form of an assertion no longer checks, or None."""
    lost, added = old.values - new.values, new.values - old.values
    for sign in SIGNS:
        del lost[sign]
    if lost:
        change = f" (now {', '.join(map(short, sorted(added)))})" if added else ""
        return f"no longer expects {', '.join(map(short, sorted(lost)))}{change}: {short(old.text)}"
    if (len(NEGATIVE.findall(old.text)) - len(NEGATIVE.findall(new.text))) % 2:
        return f"now expects the opposite: {short(old.text)} -> {short(new.text)}"
    if len(OR.findall(new.text)) > len(OR.findall(old.text)):
        return f"now accepts another case (||): {short(old.text)}"
    if new.guards > old.guards:
        return f"now runs under one more condition (if, match): {short(old.text)}"
    return None


def split(file, source):
    """The production code and the test code of a file."""
    if TEST_FILE.search(file) or file in TEST_MODULES:
        return "", source
    code, production, tests, at = mask(source), "", "", 0
    for module in TEST_BLOCK.finditer(code):
        if module.start() >= at:
            end = end_of_item(code, module.start("module"))
            production += source[at:module.start()]
            tests += source[module.start():end] + "\n"
            at = end
    return production + source[at:], tests


def constants(files):
    """Return the numeric constants of the test code, as {(file, name): value}."""
    return {(file, name): value for file, source in files.items()
            for name, value in NUMBER.findall(split(file, source)[1])}


def changed_constants(before, after):
    """Yield the item and the change of each constant that has another value."""
    old, new = constants(before), constants(after)
    for (file, name), value in old.items():
        # A constant that left its file is looked for where it is new.
        now = [new[file, name]] if (file, name) in new else [
            other for (path, twin), other in new.items() if twin == name and (path, twin) not in old]
        if now and value not in now:
            yield f"{file.split('/')[1]}::{name}", f"constant changed: {value} -> {', '.join(sorted(now))}"


def module_lines(files):
    """Return the conditions of each `mod name;` line, as {(module path without `.rs`, file): set}."""
    found = {}
    for file, source in files.items():
        folder, _, name = file[:-len(".rs")].rpartition("/")
        # Each file directly in `tests/` is a program of its own.
        if name not in ("lib", "main", "mod") and not folder.endswith("/tests"):
            folder += "/" + name
        for attributes, kind, _, item, _ in split_items(inner_attributes(tokens(source))[1]):
            if kind == "mod" and item[-1] == ";":
                found[f"{folder}/{item[-2]}", file] = conditions(
                    re.findall(r"# \[ (cfg \( .*?\)) \](?= #|$)", " ".join(attributes)))
    return found


def weakened(before, after, still_there=frozenset()):
    """Compare two sets of files {path: source}. Return {item: [what changed]}.

    `still_there` holds the paths of the test files of the new commit.
    """
    found = defaultdict(list)
    sides = [[test for file, source in sorted(files.items()) for test in tests_of(file, source)]
             for files in (before, after)]
    pairs, lost, gained = match_tests(*sides)

    def report_missing(old, new, check, now):
        """Report an assertion, unless a function that the test calls now holds it."""
        # A helper that is gone gave its assertions to the tests that called it.
        places = [other for left, other in pairs if left.words[old.name.split("::")[1]]] if new is None else [
            other for other in gained if new.words[other.name.split("::")[1]]]
        for place in places:
            for twin in place.checks:
                if twin.kind == check.kind and twin.text == check.text:
                    return
        if new is None and old.is_test:
            found[old.name][:] = ["test removed or rewritten"]
        else:
            found[old.name].append(less(check, now) if now else f"assertion removed: {short(check.text)}")

    for old, new in pairs:
        for limit in map(short, sorted(new.limits - old.limits)):
            found[old.name].append(f"now has #[{limit}]")
        if any("should_panic" in limit for limit in old.limits - new.limits):
            found[old.name].append("no longer has #[should_panic]")
        if old.is_test and new.words["return"] > old.words["return"]:
            found[old.name].append("now has one more `return`, which may skip assertions")
        left, right = list(old.checks), list(new.checks)
        same = take_pairs(left, right, lambda a, b: (
            (a.kind, a.text) == (b.kind, b.text)) + (a.guards == b.guards) / 2, 1)
        same += take_pairs(left, right, lambda a, b: (
            alike(a.values, b.values) + 4 * same_subject(a, b)), 0)
        for check, now in same:
            if less(check, now):
                report_missing(old, new, check, now)
        for check in left:
            report_missing(old, new, check, None)
    for test in lost:
        if test.is_test:
            found[test.name].append("test removed or rewritten")
        else:
            for check in test.checks:
                report_missing(test, None, check, None)
    for item, change in changed_constants(before, after):
        found[item].append(change)
    old, new = module_lines(before), module_lines(after)
    declared = {module for module, _ in new}
    for (module, file), limits in old.items():
        for limit in sorted(new.get((module, file), set()) - limits):
            found[module].append(f"its `mod` line now has #[{short(limit)}]")
        if module not in declared and {module + ".rs", module + "/mod.rs"} & still_there:
            found[module].append("its `mod` line is gone, so nothing compiles it")
    return dict(found)


def read(commit, names):
    """The text of each file that the commit holds, read with one Git process."""
    query = "".join(f"{commit}:{name}\n" for name in names).encode()
    data = subprocess.run(["git", "cat-file", "--batch"], input=query, check=True,
                          stdout=subprocess.PIPE).stdout
    texts, at = {}, 0
    for name in names:
        end = data.index(b"\n", at)
        header = data[at:end].split()
        at = end + 1
        if header[-1] != b"missing":
            size = int(header[-1])
            texts[name] = data[at:at + size].decode("utf-8", "replace")
            at += size + 1
    return texts


def report(base, head):
    """Return {item: [what changed]} between two commits."""
    changed = git("diff", "--name-status", "-z", "-M100%", base, head, "--", "crates").split("\0")
    old, new, files = set(), set(), {}
    at = 0
    while at < len(changed) - 1:
        status, path = changed[at], changed[at + 1]
        at += 3 if status[0] == "R" else 2
        if status[0] == "R":
            continue
        if path.endswith(".rs"):
            old.add(path)
            new.add(path)
        elif status in ("M", "D") and REFERENCE.match(path):
            files[path] = ["reference file changed" if status == "M" else "reference file removed"]
    present = {path for path in git("ls-tree", "-r", "-z", "--name-only", head, "--", "crates").split("\0")
               if path.endswith(".rs")}
    return {**weakened(read(base, sorted(old)), read(head, sorted(new)), present), **files}


def explained(item, reasons):
    return any(item == reason or (WIDE_ITEM.fullmatch(reason) and item.startswith(reason[:-1]))
               for reason in reasons)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--base", default="origin/main")
    parser.add_argument("--head", default="HEAD")
    options = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    if options.base.startswith("origin/") and "origin" not in git("remote").split():
        print("Weakened tests: not compared, because this repository has no remote `origin` yet.")
        return 0
    base = git("merge-base", options.base, options.head).strip()
    found = report(base, options.head)
    reasons = [item for item, _ in REASON.findall(git("log", "--format=%B", f"{base}..{options.head}"))]
    missing = {item: changes for item, changes in found.items() if not explained(item, reasons)}
    for item, changes in sorted(missing.items()):
        print(item, *changes, sep="\n  ")
    print(f"Weakened tests: {len(found)}, without a reason: {len(missing)}.")
    if missing:
        print("Repair the product code or restore the test. If the old expectation was wrong, add to a commit "
              "message:\nTest-Change: <item as written above>: <why, in 15 characters or more>")
    return int(bool(missing))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except subprocess.CalledProcessError as error:
        sys.exit(f"The comparison could not run: {error}")
