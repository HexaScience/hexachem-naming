"""Every crate takes the lint tables of the root Cargo.toml and the root clippy.toml.

Every call that clippy.toml forbids has a canary, a call that proves that the entry works.

Python 3.9 has no TOML reader, so the files are read line by line: write one entry per line.
"""

import re

CANARIES = "crates/naming-corpus/tests/it/forbidden_calls.rs"
FORBIDDEN = re.compile(r'path = "([^"]*)"')
CANARY = re.compile(r'\bcanary!\(\s*"([^"]*)",([^;]*)\);')

ENTRY = re.compile(r"([\w-]+)\s*=\s*(.*)")
INHERITS = re.compile(r"^\[lints\]\s*^workspace\s*=\s*true\b", re.M)
TEXT_OR_COMMENT = re.compile(r"(\"[^\"]*\")|#.*")


def entries(text):
    """The lines that are neither blank nor a comment."""
    lines = (TEXT_OR_COMMENT.sub(lambda match: match[1] or "", line) for line in text.splitlines())
    return [line.strip() for line in lines if line.strip()]


def settings(text):
    """Each line of a clippy.toml, with the setting it belongs to."""
    found, setting = [], ""
    for line in entries(text):
        entry = ENTRY.fullmatch(line)
        setting = entry[1] if entry else setting
        found.append((setting, line.rstrip(",")))
    return found


def check(root):
    """One sentence for each crate that leaves the shared lints."""
    problems = []
    for manifest in sorted(root.glob("crates/*/Cargo.toml")):
        text, name = manifest.read_text(encoding="utf-8"), manifest.relative_to(root).as_posix()
        if not INHERITS.search(text):
            problems.append(f"{name} does not take the shared lints: add `[lints]` with `workspace = true`.")

    config = root / "clippy.toml"
    wanted = settings(config.read_text(encoding="utf-8")) if config.is_file() else []
    for path in sorted([*root.glob("crates/*/clippy.toml"), *root.glob("crates/*/.clippy.toml")]):
        present = settings(path.read_text(encoding="utf-8"))
        problems += [
            f"{path.relative_to(root).as_posix()} replaces the root clippy.toml and misses its line "
            f"`{line}` of `{setting}`: copy every line of the root file."
            for setting, line in wanted
            if (setting, line) not in present
        ]
    return problems + check_canaries(root, wanted)


def check_canaries(root, wanted):
    """Clippy skips an entry whose function is gone, so only a canary shows that it works."""
    path = root / CANARIES
    canaries = dict(CANARY.findall(path.read_text(encoding="utf-8"))) if path.is_file() else {}
    forbidden = [
        entry[1] for setting, line in wanted
        if setting.startswith("disallowed-") and (entry := FORBIDDEN.search(line))
    ]
    return [
        f"clippy.toml forbids `{name}` without a canary: add `canary!(\"{name}\", ...);` to {CANARIES}."
        for name in forbidden
        if name not in canaries
    ] + [
        f"{CANARIES} has a canary for `{name}`, which clippy.toml does not forbid: "
        "put the entry back, or remove the canary."
        for name in canaries
        if name not in forbidden
    ] + [
        f"The canary for `{name}` in {CANARIES} names another function: call `{name}` there."
        for name, call in canaries.items()
        if not re.search(rf"(?<!\w){re.escape(name.split('::')[-1])}(?!\w)", call)
    ]
