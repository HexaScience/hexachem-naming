"""Find constructions that product code does not use."""

import re

PARAMETERS = re.compile(r"\bfn\s+\w+[^({;]*\((?:[^()]|\([^()]*\))*\)")
NUMBER = re.compile(r":\s*(?:f32|f64|[iu](?:8|16|32|64|128|size))\b")


def bare_numbers(code):
    """The functions that take three numbers or more without a name for what they are."""
    for match in PARAMETERS.finditer(code):
        if len(NUMBER.findall(match[0])) >= 3:
            yield match


# What finds the places in the code of a file, and what to write instead.
PATTERNS = [
    (re.compile(r"#\[non_exhaustive\]").finditer,
     "uses `#[non_exhaustive]`: remove it, because it hides forgotten cases from the compiler."),
    # `Result<T, String>`, where T may itself hold two levels of `<>`.
    (re.compile(r"\bResult\s*<(?:[^<>]|<(?:[^<>]|<[^<>]*>)*>)*,\s*String\s*>").finditer,
     "returns plain text as an error: return an error enum instead of `Result<_, String>`."),
    (bare_numbers,
     "takes three plain numbers or more: pass a struct with named fields, or an identifier type."),
    (re.compile(r"#!?\[(?:cfg_attr\((?!test\b)[^\]]*?)?\ballow\(").finditer,
     "switches a warning off with `allow`: fix the cause, or write `#[expect(..., reason = ...)]`."),
]


def problems(files):
    return [
        f"{file.name}:{file.line(match.start())} {sentence}"
        for file in files
        for find, sentence in PATTERNS
        for match in find(file.code)
    ]
