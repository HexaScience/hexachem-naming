"""Write what the fuzz target starts from: `make fuzz` runs this first.

- fuzz/corpus/read/: one file for each name of the corpus and of its lists;
- fuzz/words.dict: the words of the tables, which libFuzzer puts into the names.

Both are made from files of the repository, so they are not kept in it.
"""

import hashlib
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = ROOT / "crates/naming-corpus/fixtures"
TABLES = ROOT / "crates/hexachem-naming/resources"
TOKEN = re.compile(r"<token\b[^>]*>([^<]+)</token>")
COMMENT = re.compile(r"<!--.*?-->", re.S)


def names(text):
    """The names of a fixture: the first column of each line that is no comment."""
    lines = (line for line in text.splitlines() if line and not line.startswith("#"))
    return [line.partition("\t")[0] for line in lines]


def words(xml):
    """The spellings of a table."""
    tokens = TOKEN.findall(COMMENT.sub("", xml))
    return {word for token in tokens for word in token.split("|") if word}


def entry(word):
    """A line of a libFuzzer dictionary."""
    signs = (chr(byte) if 32 <= byte < 127 and byte not in b'"\\' else f"\\x{byte:02x}"
             for byte in word.encode())
    return f'"{"".join(signs)}"\n'


def main():
    seeds = ROOT / "fuzz/corpus/read"
    seeds.mkdir(parents=True, exist_ok=True)
    count = 0
    for path in sorted(FIXTURES.glob("*/*.txt")):
        for name in names(path.read_text(encoding="utf-8")):
            data = name.encode()
            (seeds / hashlib.sha1(data).hexdigest()).write_bytes(data)
            count += 1
    found = set()
    for path in sorted(TABLES.glob("*.xml")):
        found |= words(path.read_text(encoding="utf-8"))
    lines = "".join(entry(word) for word in sorted(found))
    (ROOT / "fuzz/words.dict").write_text(lines, encoding="utf-8", newline="\n")
    print(f"Fuzz seeds: {count} names, {len(found)} words.")


if __name__ == "__main__":
    main()
