"""Check that the Markdown of the repository leads somewhere.

    python scripts/check_docs.py        check, as `make doc-links` does

Every relative link names a file or a folder of the repository, with the right capitals, and
its `#anchor` names a heading of that page. Every crate is named in ARCHITECTURE.md. A
decision has the header and the titles of docs/decisions/template.md, and a number of its own.
Links to other sites are not opened. It needs Python 3.9 or later and Git.
"""

import posixpath
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
MAP = "ARCHITECTURE.md"
# An accepted decision is never rewritten, so a page that it names may be gone.
DECISION = re.compile(r"docs/decisions/\d{4}-")
HEADER = re.compile(r"# (\d{4}) · \S.*\n\n- Date: \d{4}-\d\d-\d\d\n"
                    r"- Status: (?:proposed|accepted|superseded by \d{4})\n- Decided by: \S")
TITLES = ("Context", "Decision", "Rejected", "Consequences", "Revisit when")

FENCE = re.compile(r"^[ >]*(`{3,}|~{3,}).*?(?:^[ >]*\1[`~]*[ \t]*$|\Z)", re.M | re.S)
INLINE_CODE = re.compile(r"(?<!`)(`+)(?!`)((?:(?!\n\s*\n).)+?)(?<!`)\1(?!`)", re.S)
COMMENT = re.compile(r"<!--.*?-->", re.S)
LINK = re.compile(
    r"\]\(\s*(?:<([^>\n]*)>|((?:[^\s()]|\([^\s()]*\))+))(?:\s+[\"'(][^)]*)?\s*\)"  # [text](target)
    r"|^ {0,3}\[[^\]\n]+\]:\s*<?([^\s>]+)"  # [name]: target
    r"|<(?:a|img)\b[^>]*?\b(?:href|src)=\"([^\"]*)\"",  # HTML
    re.M,
)
HEADING = re.compile(r"^ {0,3}#{1,6}[ \t]+(.+?)[ \t]*#*[ \t]*$", re.M)
HTML_ID = re.compile(r"<[^>]*\b(?:id|name)=\"([^\"]+)\"")
CRATE = re.compile(r"crates/([^/]+)/Cargo\.toml")


def blank(match):
    """Remove a piece of text and keep its line breaks, so that line numbers stay right."""
    return "\n" * match[0].count("\n")


def anchors(text):
    """The anchors that GitHub gives to the headings of a page."""
    text = COMMENT.sub(blank, FENCE.sub(blank, text))
    found, seen = set(HTML_ID.findall(text)), {}
    for title in HEADING.findall(text):
        title = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", title)
        title = re.sub(r"<[^>]+>", "", title) if "`" not in title else title
        slug = re.sub(r"[^\w\- ]", "", title.strip().lower()).replace(" ", "-")
        number = seen.get(slug, 0)
        seen[slug] = number + 1
        found.add(f"{slug}-{number}" if number else slug)
    return found


def links(text):
    """The line and the target of each link, without the examples written as code."""
    for rule in (FENCE, COMMENT, INLINE_CODE):
        text = rule.sub(blank, text)
    for match in LINK.finditer(text):
        yield text.count("\n", 0, match.start()) + 1, next(filter(None, match.groups()), "")


def dead_links(paths, read):
    """One sentence for each link that leads nowhere."""
    places = {"."} | set(paths)
    for path in paths:
        places.update(parent.as_posix() for parent in Path(path).parents)
    problems, known = [], {}
    for page in sorted(path for path in paths if path.endswith(".md") and not DECISION.match(path)):
        for line, target in links(read(page)):
            if re.match(r"[a-z][a-z0-9+.-]*:|//", target, re.I):
                continue
            name, _, anchor = unquote(target).partition("#")
            name = name.partition("?")[0]
            folder = "" if name.startswith("/") else posixpath.dirname(page)
            goal = posixpath.normpath(posixpath.join(folder, name.lstrip("/"))) if name else page
            if goal not in places:
                problems.append(f"{page}:{line} links to {target}, but {goal} does not exist: "
                                "correct the path, capitals included, or remove the link.")
            elif anchor and goal.endswith(".md"):
                if goal not in known:
                    known[goal] = anchors(read(goal))
                if anchor not in known[goal]:
                    problems.append(f"{page}:{line} links to {target}, but {goal} has no heading "
                                    f"for #{anchor}: use the anchor of a heading that exists.")
    return problems


def missing_crates(paths, read):
    """One sentence for each crate that the map of the code forgets."""
    if MAP not in paths:
        return [f"{MAP} is missing: restore it."]
    text = read(MAP)
    return [f"{MAP} does not name `{crate[1]}`: add it to the table of the layers."
            for crate in map(CRATE.fullmatch, sorted(paths)) if crate and f"`{crate[1]}`" not in text]


def bad_decisions(paths, read):
    """One sentence for each decision that does not follow the template."""
    problems, owners = [], {}
    for page in sorted(filter(DECISION.match, paths)):
        number = posixpath.basename(page)[:4]
        text = read(page)
        header = HEADER.match(text)
        if not header or header[1] != number:
            problems.append(f"{page} does not start as docs/decisions/template.md does: "
                            f"copy its first lines and fill them in, with the number {number}.")
        problems += [f"{page} has no title `## {title}`: add it, as in docs/decisions/template.md."
                     for title in TITLES if f"\n## {title}\n" not in text]
        if owners.setdefault(number, page) != page:
            problems.append(f"{page} has the number of {owners[number]}: take a free one.")
    return problems


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT, check=True, stdout=subprocess.PIPE).stdout.decode("utf-8")
    paths = {path for path in listed.split("\0") if path and (ROOT / path).is_file()}

    def read(path):
        return (ROOT / path).read_text(encoding="utf-8")

    problems = dead_links(paths, read) + missing_crates(paths, read) + bad_decisions(paths, read)
    print(*problems, sep="\n", end="\n" if problems else "", file=sys.stderr)
    print("Documentation: refused." if problems else "Documentation: links and decisions are right.")
    return int(bool(problems))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, subprocess.CalledProcessError) as error:
        sys.exit(f"The documentation check could not run: {error}")
