"""Find the modules of a crate that import each other in a circle."""

import re

USE = re.compile(r"(\bpub(?:\([^)]*\))?\s+)?\buse\s+([^;]+);")
PATH = re.compile(r"\b(?:crate|super|self)(?:\s*::\s*\w+)+")

def split_use(tree, prefix=()):
    """`a::{b, c::d}` gives the paths (a, b) and (a, c, d)."""
    head, brace, inside = tree.partition("{")
    path = prefix + tuple(re.findall(r"\w+|\*", head.split(" as ")[0]))
    if not brace:
        return [path]
    paths, depth, item = [], 0, ""
    for char in inside[: inside.rfind("}")] + ",":
        depth += (char == "{") - (char == "}")
        if char == "," and depth == 0:
            paths += split_use(item, path) if item.strip() else []
            item = ""
        else:
            item += char
    return paths


def from_root(path, module):
    """The path from the root of the crate, or None when it starts in another crate."""
    if path[0] == "crate":
        return path[1:]
    if path[0] not in ("self", "super"):
        return None
    ups = path.count("super")
    return module[: len(module) - ups] + path[ups + path.count("self") :]


def imports(files):
    """The modules that each module names, looking once through `pub use`."""
    known = {file.module for file in files}
    named, exported = {}, {}
    for file in files:
        module = file.module
        targets = named.setdefault(module, [])
        for match in USE.finditer(file.code):
            for path in split_use(match[2]):
                target = from_root(path, module)
                if target is None and module + path[:1] in known:
                    target = module + path
                if target:
                    targets.append(target)
                    if match[1]:
                        exported[module + target[-1:]] = target
        for match in PATH.finditer(USE.sub("", file.code)):
            targets.append(from_root(tuple(re.findall(r"\w+", match[0])), module))

    def resolve(target):
        for end in range(len(target), 0, -1):
            if target[:end] in known:
                return target[:end]
            if target[:end] in exported:
                target = exported[target[:end]]
                break
        while target and target not in known:
            target = target[:-1]
        return target

    return {module: {resolve(target) for target in targets} for module, targets in named.items()}


def cycles(graph):
    """Each top-level module that leads back to itself, with the shortest way back."""
    top = {}
    for module, targets in graph.items():
        if module:
            others = {target[0] for target in targets if target} - {module[0]}
            top.setdefault(module[0], set()).update(others)
    found = {}
    for start in sorted(top):
        ways, queue = {start: start}, [start]
        for current in queue:
            for target in sorted(top.get(current, ())):
                if target == start:
                    found.setdefault(start, f"{ways[current]} -> {start}")
                elif target not in ways:
                    ways[target] = f"{ways[current]} -> {target}"
                    queue.append(target)
    return found
