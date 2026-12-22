"""Read the Rust files of the workspace and keep only the code that ships.

Every other check works on this text, so comments, strings and tests never count.
"""

from dataclasses import dataclass
from pathlib import Path
import re

COMMENT_OR_TEXT = re.compile(
    r"//[^\n]*"
    r"|/\*.*?\*/"
    r"|\bb?r(?P<hashes>#*)\".*?\"(?P=hashes)"
    r"|\"(?:\\.|[^\"\\])*\""
    r"|'(?:\\(?:u\{[^}]*\}|x..|.)|[^\\'\n])'",
    re.S,
)
TEST_ONLY = re.compile(r"#\[cfg\((?:all\()?\s*test\b[^\]]*\]")
ITEM = re.compile(
    r"\s*(?:#\[[^\]]*\]\s*)*(?:pub(?:\([^)]*\))?\s+)?(?:(?:async|const|unsafe|extern\s+x+)\s+)*"
    r"(?:fn|mod|impl|struct|enum|trait|use|type|static|const|macro_rules!)"
)
MODULE_FILE = re.compile(r"(?:#\[path = (x+)\]\s*)?(?:pub(?:\([^)]*\))?\s+)?\bmod\s+(\w+)\s*;")
FUNCTION = re.compile(r"\bfn\s+(\w+)")


@dataclass
class File:
    """One source file: `module` is its path in the crate, such as ("app", "lookups")."""

    crate: str
    name: str
    module: tuple
    code: str

    def line(self, position):
        return self.code.count("\n", 0, position) + 1


def mask(text):
    """Blank the comments and fill the strings with x. Every character keeps its position."""

    def fill(match):
        return re.sub(r"[^\n]", " " if match[0].startswith(("//", "/*")) else "x", match[0])

    return COMMENT_OR_TEXT.sub(fill, text)


def end_of_item(code, start):
    """Where the item, field or match arm that begins at `start` ends."""
    stops = ";" if ITEM.match(code, start) else ";,"
    depth = 0
    for sign in re.compile(r"[(\[{}\]);,]").finditer(code, start):
        if sign[0] in "([{":
            depth += 1
        elif sign[0] in ")]}":
            depth -= 1
            if depth < 0:
                return sign.start()
            if depth == 0 and sign[0] == "}":
                return sign.end()
        elif depth == 0 and sign[0] in stops:
            return sign.end()
    return len(code)


def without_tests(code):
    """Blank everything behind `#[cfg(test)]`."""
    kept, position = [], 0
    while match := TEST_ONLY.search(code, position):
        end = end_of_item(code, match.end())
        kept += [code[position : match.start()], re.sub(r"[^\n]", " ", code[match.start() : end])]
        position = end
    return "".join(kept) + code[position:]


def code_lines(code):
    return sum(1 for line in code.split("\n") if line.strip())


def functions(code):
    """The name and the number of code lines of each function body."""
    for match in FUNCTION.finditer(code):
        end = end_of_item(code, match.start())
        opening = code.find("{", match.end(), end)
        if opening >= 0:
            yield match[1], code_lines(code[opening + 1 : end - 1])


def read_crate(root, crate):
    """The files of a crate that ship, found by following its `mod` lines."""
    source = root / "crates" / crate / "src"
    shipped, tests = {}, set()

    def follow(path, module, only_tests):
        raw = path.read_text(encoding="utf-8")
        everything = mask(raw)
        code = without_tests(everything)
        if only_tests:
            tests.add(path)
        else:
            shipped[path] = File(crate, path.relative_to(root).as_posix(), module, code)
        folder = path.parent if path.stem in ("lib", "main", "mod") else path.parent / path.stem
        for match in MODULE_FILE.finditer(everything):
            child = match[2]
            if match[1]:
                choices = [path.parent / raw[match.start(1) + 1 : match.end(1) - 1]]
            else:
                choices = [folder / f"{child}.rs", folder / child / "mod.rs"]
            for choice in choices:
                if choice.is_file() and choice not in shipped and choice not in tests:
                    hidden = not code[match.start(2) : match.end(2)].strip()
                    follow(choice, module + (child,), only_tests or hidden)

    for entry in ("lib.rs", "main.rs"):
        if (source / entry).is_file():
            follow(source / entry, () if entry == "lib.rs" else ("main",), False)
    # A file that no `mod` line names yet still counts, so that nobody forgets it.
    for path in sorted(source.rglob("*.rs")):
        if path not in shipped and path not in tests:
            module = path.relative_to(source).with_suffix("").parts
            code = without_tests(mask(path.read_text(encoding="utf-8")))
            shipped[path] = File(crate, path.relative_to(root).as_posix(), module, code)
    return sorted(shipped.values(), key=lambda file: file.name)
