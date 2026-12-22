"""Measure files and functions."""

from structure.source import code_lines, functions

FILE_LINES = 500
FUNCTION_LINES = 100


def too_long(files):
    """One sentence for each file or function over its limit."""
    problems = []
    for file in files:
        lines = code_lines(file.code)
        if lines > FILE_LINES:
            problems.append(f"{file.name} has {lines} code lines and the limit is {FILE_LINES}: "
                            "move a part with one clear purpose into a new file.")
        problems += [
            f"{file.name}::{name} has {lines} code lines and the limit is {FUNCTION_LINES}: "
            "move a part of it into another function."
            for name, lines in functions(file.code) if lines > FUNCTION_LINES
        ]
    return problems
