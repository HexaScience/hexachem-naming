"""Find the files whose imports are not in three groups: std, other crates, this crate.

rustfmt sorts the lines of a group, but its stable version cannot make the groups.
"""

import re

# The private `use` lines at the start of a line. `pub use` is part of what the file offers.
USE = re.compile(r"^(?:#\[[^\n]*\]\n)*use\s+(?:::)?(\w+)[^;]*;[^\n]*\n(\n?)", re.M)
OWN_MODULE = re.compile(r"\bmod\s+(\w+)")
STANDARD = {"std", "core", "alloc"}
THIS_CRATE = {"crate", "self", "super"}


def first_misplaced(code):
    """Where the first import stands that breaks the groups, or None.

    An import that follows something else, such as a comment, starts a new block.
    """
    own = THIS_CRATE | set(OWN_MODULE.findall(code))
    group, end, blank = 0, None, False
    for match in USE.finditer(code):
        rank = 1 if match[1] in STANDARD else 3 if match[1] in own else 2
        if match.start() == end and (rank < group or (rank != group) != blank):
            return match.start()
        group, end, blank = rank, match.end(), bool(match[2])
    return None


def misplaced(files):
    found = ((file, first_misplaced(file.code)) for file in files)
    return [f"{file.name}:{file.line(start)}" for file, start in found if start is not None]
