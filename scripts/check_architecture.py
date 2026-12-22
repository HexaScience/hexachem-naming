"""Check the structure of the workspace without compiling it.

    python scripts/check_architecture.py        check, as `make arch` does

Every limit is a hard limit: no list of accepted exceptions exists. The rules and the numbers are
in scripts/structure/. It needs Python 3.9 or later, its standard library and `cargo metadata`.
"""

import json
from pathlib import Path
import subprocess
import sys

from structure import import_order, layers, lints, modules, patterns, sizes, source

ROOT = Path(__file__).resolve().parents[1]


def read_workspace(root):
    """The packages of the workspace by name, as Cargo reads their manifests."""
    command = ["cargo", "metadata", "--locked", "--offline", "--no-deps", "--format-version", "1"]
    data = json.loads(subprocess.run(command, cwd=root, check=True, stdout=subprocess.PIPE).stdout)
    return {package["name"]: package for package in data["packages"]}


def check(root, packages):
    """One sentence for each place that breaks a rule."""
    problems = layers.check(packages) + lints.check(root)
    files = []
    for crate in sorted(packages):
        crate_files = source.read_crate(root, crate)
        graph = modules.imports(crate_files)
        problems += [
            f"The module {crate}::{name} is in a circle of imports ({way}): "
            "pass the data as a parameter instead of importing back."
            for name, way in modules.cycles(graph).items()
        ]
        if crate == layers.LIBRARY:
            problems += layers.module_order(graph)
        files += crate_files
    problems += [
        f"{place} is an import out of place: write std first, then the other crates, "
        "then this crate, with one blank line between these groups."
        for place in import_order.misplaced(files)
    ]
    return problems + layers.system_access(files) + patterns.problems(files) + sizes.too_long(files)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    problems = check(ROOT, read_workspace(ROOT))
    print(*problems, sep="\n", end="\n" if problems else "", file=sys.stderr)
    print("Structure: refused." if problems else "Structure: every rule holds.")
    return int(bool(problems))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"The structure check could not run: {error}")
