"""Show whether a commit that moves Rust code changes anything else.

    python scripts/check_move.py                  compare HEAD with its parent
    python scripts/check_move.py BASE [HEAD]      compare two commits

A function, type, constant or test may go to another file. These may change on the way: its
visibility, `use` and `mod` lines, comments, line breaks, and the path in front of a name
(`crate::file::open` and `tm_io::open` are both `open`). The changed paths are listed, since a
name may exist in two places. Every other difference is refused, with the name of the item.

It is a help for the reviewer of a move, not a part of `make check`. It needs Python 3.9 or
later and Git.
"""

import argparse
from collections import Counter, defaultdict, namedtuple
import re
import subprocess
import sys

COMMENT = re.compile(r"//[^\n]*|/\*.*?\*/", re.S)
TOKEN = re.compile(
    r"//[^\n]*|/\*.*?\*/|\s+"
    r"|(?:br|cr|r)(?P<hashes>#*)\".*?\"(?P=hashes)"
    r"|[bc]?\"(?:\\.|[^\"\\])*\""
    r"|b?'(?:\\(?:u\{[^}]*\}|x..|.)|[^\\'\n])'"
    r"|'?\w+|::|.",
    re.S,
)
ROOT = re.compile(r"crate|self|super|tm_\w+")
VISIBLE_IN = {"crate", "super", "self", "in"}
KINDS = {"fn", "struct", "enum", "union", "trait", "type", "const", "static", "mod", "impl",
         "use", "macro_rules", "extern"}
# These end at a semicolon even after a closing brace.
TO_SEMICOLON = {"const", "static", "type", "use"}
CLOSING = {"(": ")", "[": "]", "{": "}"}

# `text` is what must stay the same, and `paths` the long names as they are written.
Item = namedtuple("Item", "name text paths file")


def tokens(source):
    """The words and signs of a file, without comments, spaces and visibility."""
    found = [match[0] for match in TOKEN.finditer(source)
             if not match[0].isspace() and not COMMENT.match(match[0])]
    kept, at = [], 0
    while at < len(found):
        if found[at] == "pub":
            at += 1
            if found[at] == "(" and found[at + 1] in VISIBLE_IN:
                at = end_of_group(found, at)
        else:
            kept.append(found[at])
            at += 1
    return kept


def end_of_group(words, start):
    """The position after the bracket that closes the one at `start`."""
    depth = 0
    for at in range(start, len(words)):
        depth += (words[at] in CLOSING) - (words[at] in CLOSING.values())
        if depth == 0:
            return at + 1
    return len(words)


def kind_of(words, at):
    """The keyword of the item that starts at `at`, and its position."""
    while at < len(words):
        if words[at] in KINDS and not (words[at] in ("const", "extern") and "fn" in words[at + 1:at + 4]):
            return words[at], at
        if words[at] in "{(;":
            break
        at += 1
    return "", at


def split(words):
    """The items of a file or of a block: attributes, keyword, keyword position, end."""
    start = 0
    while start < len(words):
        at = start
        while words[at:at + 1] == ["#"]:
            inner = words[at + 1] == "!"
            at = end_of_group(words, at + 1 + inner)
            if inner:
                break
        kind, keyword = kind_of(words, at)
        end = at
        while end < len(words) and words[end] != ";":
            brace = words[end] == "{"
            end = end_of_group(words, end) if words[end] in CLOSING else end + 1
            if brace and kind not in TO_SEMICOLON:
                break
        else:
            end += 1
        yield words[start:at], kind, keyword, words[start:end], start
        start = max(end, start + 1)


def items(words, file, context=()):
    """Every item of a file. Those of an `impl` or a `mod` block count one by one."""
    for attributes, kind, keyword, item, start in split(words):
        name = " ".join(item[keyword - start:keyword - start + 2]) or " ".join(item[:6])
        if kind == "use" or (kind == "mod" and item[-1] == ";"):
            continue
        if kind in ("impl", "mod"):
            opening = item.index("{", keyword - start)
            # The name of a module may change, the condition on it may not.
            header = attributes + (item[keyword - start:opening] if kind == "impl" else [])
            text, paths = plain(header)
            yield from items(item[opening + 1:-1], file, context + ((text,) if text else ()))
            if kind == "impl" and opening == len(item) - 2:
                yield Item(text, (context, text), paths, file)
            continue
        text, paths = plain(item)
        inside = " in ".join(("",) + context[-1:])
        yield Item(name + inside, (context, text), paths, file)


def plain(words):
    """The text of an item without its inner `use` lines and the start of its paths."""
    text, paths, at = [], [], 0
    while at < len(words):
        if words[at] == "use" and (not text or text[-1] in "{};"):
            at = words.index(";", at) + 1
            continue
        if ROOT.fullmatch(words[at]) and words[at + 1:at + 2] == ["::"]:
            end = at + 1
            while words[end:end + 1] == ["::"] and re.match(r"\w", words[end + 1]):
                end += 2
            path = words[at:end:2]
            # The modules go away: what counts starts at a type, or is the last name.
            first = next((n for n, part in enumerate(path) if part[0].isupper()), len(path) - 1)
            text += "::".join(path[first:]).replace("::", " :: ").split()
            paths.append("::".join(path))
            at = end
            continue
        # rustfmt adds a last comma when it breaks a line.
        if words[at] in CLOSING.values() and text and text[-1] == ",":
            text.pop()
        text.append(words[at])
        at += 1
    return " ".join(text), paths


def conditions(found):
    """The attributes of each `mod name;` line, by the path of the module without `.rs`."""
    written = {}
    for file, source in found.items():
        folder, _, name = file.removesuffix(".rs").rpartition("/")
        if name not in ("lib", "main", "mod"):
            folder += "/" + name
        for attributes, kind, _, item, _ in split(tokens(source)):
            if kind == "mod" and item[-1] == ";" and attributes:
                written[f"{folder}/{item[-2]}"] = plain(attributes)[0]
    return written


def compare(before, after):
    """The number of items that moved, the changed paths, and one line for each other change."""
    old, new = defaultdict(list), defaultdict(list)
    for side, found in ((old, before), (new, after)):
        behind = conditions(found)
        for file, source in sorted(found.items()):
            context = tuple(text for module, text in sorted(behind.items())
                            if file.removesuffix(".rs") == module or file.startswith(module + "/"))
            for item in items(tokens(source), file, context):
                side[item.text].append(item)
    moved, paths, lost, gained = 0, Counter(), [], []
    for text in {**old, **new}:
        left, right = old[text], new[text]
        both = min(len(left), len(right))
        stayed = Counter(item.file for item in left) & Counter(item.file for item in right)
        moved += both - min(both, sum(stayed.values()))
        if both:
            written = Counter(left[0].paths), Counter(right[0].paths)
            paths.update(f"- {path}" for path in written[0] - written[1])
            paths.update(f"+ {path}" for path in written[1] - written[0])
        lost += left[both:]
        gained += right[both:]
    changes = []
    for item in lost:
        twin = next((other for other in gained if other.name == item.name), None)
        if twin:
            gained.remove(twin)
            changes.append(f"edited: {item.name} ({item.file} -> {twin.file})")
        else:
            changes.append(f"removed: {item.name} ({item.file})")
    changes += [f"added: {item.name} ({item.file})" for item in gained]
    return moved, sorted(paths, key=lambda path: path[2:].split("::")[::-1]), sorted(changes)


def git(*arguments):
    return subprocess.run(["git", *arguments], check=True, stdout=subprocess.PIPE).stdout.decode()


def read(commit, names):
    """The text of each file that the commit holds."""
    present = git("ls-tree", "-r", "-z", "--name-only", "--full-tree", commit).split("\0")
    return {name: git("show", f"{commit}:{name}") for name in names & set(present)}


def main():
    parser = argparse.ArgumentParser(description="Compare the Rust items of two commits.")
    parser.add_argument("base", nargs="?", default="HEAD~1", help="the commit before the move")
    parser.add_argument("head", nargs="?", default="HEAD", help="the commit after it")
    options = parser.parse_args()
    changed = git("diff", "--no-renames", "--name-only", "-z", options.base, options.head, "--", ":/*.rs")
    names = set(filter(None, changed.split("\0")))
    moved, paths, changes = compare(read(options.base, names), read(options.head, names))
    if paths:
        print("Paths written in another way, to read:", *paths, sep="\n  ")
    if changes:
        print("Changes that are not a move:", *changes, sep="\n  ")
    print(f"{moved} items moved to another file, {len(changes)} other changes.")
    return int(bool(changes))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except subprocess.CalledProcessError as error:
        sys.exit(f"The comparison could not run: {error}")
