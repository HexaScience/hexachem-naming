"""Which crate and which module may use which other one, and which outside library.

LAYERS, OWNERS, LIBRARIES and MODULES are the rule itself: they change only with an accepted
decision. MODULES also has to name every top-level module of the library.
"""

import re

# A crate uses only crates of a layer above it in this list. Every crate is listed once.
LAYERS = [
    ("the library", {"hexachem-naming"}),
    ("tools for development", {"naming-corpus"}),
]
LAYER_OF = {crate: number for number, (_, crates) in enumerate(LAYERS) for crate in crates}

# The outside libraries that our manifests may name, tests included. Adding one needs a reason in
# the pull request, and a decision when the library itself would use it.
LIBRARIES = {"inchi", "regex-automata", "roxmltree", "thiserror"}

# The only crate that may name each of these libraries.
OWNERS = {"inchi": "naming-corpus"}

LIBRARY = "hexachem-naming"
# The top-level modules of the library. A module uses only modules that stand before it, so no
# circle of imports is possible.
MODULES = [
    # What the caller sees
    "molecule", "reading", "options",
    # Shared by the stages
    "budget", "locant", "tree", "fragment", "draft",
    # Tables and grammar
    "vocabulary", "grammar",
    # From a text to trees
    "text", "tokens", "words",
    # From a tree to fragments
    "notation", "rings", "suffixes", "replacement", "sugars", "components",
    # From fragments to a molecule
    "assembly", "stereo",
    # From the molecules of the parts to a salt
    "salts",
    # The entry point
    "reader",
]

# The library receives a text and gives the same result on every system.
PURE_CRATES = {LIBRARY}
SYSTEM = re.compile(
    r"\bstd::(?:fs|net|process|env|thread)\b"
    r"|\buse\s+std::\{[^;]*\b(?:fs|net|process|env|thread)\b"
    r"|\b(?:SystemTime|Instant)::now\b"
    r"|\bcfg(?:!|_attr)?\s*\([^)\n]*\b(?:target_os|target_family|windows|unix)\b"
)


def check(packages):
    """One sentence for each crate or library in the wrong place."""
    problems = []
    for crate in sorted(set(packages) - set(LAYER_OF)):
        problems.append(
            f"The crate {crate} has no layer: add it to LAYERS in scripts/structure/layers.py, "
            "in the first layer where it fits."
        )
    for crate in sorted(set(LAYER_OF) - set(packages)):
        problems.append(
            f"The crate {crate} is no longer in the workspace: "
            "remove it from LAYERS in scripts/structure/layers.py."
        )
    for crate, package in sorted(packages.items()):
        for library in sorted({dependency["name"] for dependency in package["dependencies"]}):
            owner = OWNERS.get(library, crate)
            if owner != crate:
                problems.append(
                    f"Only {owner} may use the library {library}: remove it from "
                    f"crates/{crate}/Cargo.toml."
                )
    for name in upward_dependencies(packages):
        problems.append(
            f"The dependency {name} goes against the layers: move the code they share down into a "
            "crate that both may use, instead of adding this dependency."
        )
    for name in sorted(libraries(packages) - LIBRARIES):
        problems.append(
            f"The library {name} is new: check on crates.io that it is the one you mean and that "
            "it is maintained, then add it to LIBRARIES in scripts/structure/layers.py."
        )
    for name in sorted(LIBRARIES - libraries(packages)):
        problems.append(
            f"No manifest names the library {name} any more: "
            "remove it from LIBRARIES in scripts/structure/layers.py."
        )
    return problems


def upward_dependencies(packages):
    """The crates that use a crate of their own layer or of a later one. Tests may do so."""
    return sorted(
        f"{crate} -> {dependency['name']}"
        for crate, package in packages.items()
        for dependency in package["dependencies"]
        if dependency["kind"] != "dev"
        and crate in LAYER_OF
        and LAYER_OF.get(dependency["name"], -1) >= LAYER_OF[crate]
    )


def libraries(packages):
    """The outside libraries that our manifests name, tests and build scripts included."""
    named = {d["name"] for package in packages.values() for d in package["dependencies"]}
    return named - set(packages)


def module_order(graph):
    """One sentence for each module of the library that is unknown or names a later module."""
    place = {name: number for number, name in enumerate(MODULES)}
    uses = {}
    for module, targets in graph.items():
        if module:
            uses.setdefault(module[0], set()).update(target[0] for target in targets if target)
    problems = [
        f"The module {name} of {LIBRARY} has no place: add it to MODULES in "
        "scripts/structure/layers.py, after every module that it uses."
        for name in sorted(set(uses) - set(place))
    ] + [
        f"{LIBRARY} has no module {name} any more: remove it from MODULES in "
        "scripts/structure/layers.py."
        for name in MODULES if name not in uses
    ]
    return problems + [
        f"The module {name} uses {target}, which stands after it in MODULES of "
        "scripts/structure/layers.py: receive the data as a parameter, or move the shared part to "
        "an earlier module."
        for name in sorted(uses)
        for target in sorted(uses[name] & set(place))
        if name in place and place[target] > place[name]
    ]


def system_access(files):
    return [
        f"{file.name} uses the disk, the network, threads, the clock or the operating system: "
        "receive the text or the limit as a parameter instead."
        for file in files if file.crate in PURE_CRATES and SYSTEM.search(file.code)
    ]
