"""Tests of check_docs.py. Run: python scripts/test-check-docs.py"""

import unittest

import check_docs as docs

GOOD = {
    "ARCHITECTURE.md": "# Map\n\n`lib-core` holds the model.\n",
    "README.md": "# Title\n\nSee [the map](ARCHITECTURE.md#map) and [the top](#title).\n",
    "crates/lib-core/Cargo.toml": "",
    "docs/guide.md": "# Guide\n\n## A `code` title, twice!\n\n## A `code` title, twice!\n",
    "docs/images/a b.png": "",
}


def problems(**changes):
    """The refusals for the good repository with some files changed; `__` stands for `/`."""
    files = {**GOOD, **{name.replace("__", "/") + ".md": text for name, text in changes.items()}}
    return docs.dead_links(set(files), files.get) + docs.missing_crates(set(files), files.get)


class Links(unittest.TestCase):
    def accepted(self, text):
        self.assertEqual(problems(docs__page=text), [])

    def refused(self, text, words):
        found = problems(docs__page=text)
        self.assertEqual(len(found), 1, found)
        self.assertIn(words, found[0])

    def test_good_repository_passes(self):
        self.assertEqual(problems(), [])

    def test_every_way_to_write_a_good_link(self):
        self.accepted("[a](guide.md) [b](../README.md 'Title') [c](images/) [d](/README.md)")
        self.accepted("![a](images/a%20b.png) ![b](<images/a b.png>)")
        self.accepted("[a][x]\n\n[x]: guide.md\n")
        self.accepted('<img src="images/a%20b.png" alt=""> <a href="guide.md">a</a>')
        self.accepted("[a](https://example.org/x.md) [b](mailto:a@example.org) [c](//example.org)")

    def test_dead_link_is_refused_with_its_line(self):
        self.refused("# Page\n\n[a](gone.md)\n", "docs/page.md:3 links to gone.md, but docs/gone.md does")
        self.refused("[a][x]\n\n[x]: gone.md\n", "docs/page.md:3")
        self.refused('<img src="images/gone.png">', "docs/images/gone.png")
        self.refused("[![logo](images/a%20b.png)](gone.md)", "docs/gone.md")

    def test_link_out_of_the_repository_is_refused(self):
        self.refused("[a](../../README.md)", "../README.md does not exist")

    def test_wrong_capitals_are_refused(self):
        self.refused("[a](Guide.md)", "docs/Guide.md")

    def test_anchors(self):
        self.accepted("[a](guide.md#a-code-title-twice) [b](guide.md#a-code-title-twice-1)")
        self.accepted("# Été d’ici\n\n[a](#été-dici)\n")
        self.accepted("# [Linked](guide.md) title\n\n[a](#linked-title)\n")
        self.accepted('<a id="here"></a>\n\n[a](#here)\n')
        self.refused("[a](guide.md#gone)", "docs/guide.md has no heading for #gone")
        self.refused("```sh\n# Comment\n```\n\n[a](#comment)\n", "#comment")

    def test_examples_written_as_code_are_not_links(self):
        self.accepted("`[a](gone.md)` and ``[b](`gone.md`)``\n\n```md\n[c](gone.md)\n```\n")
        self.accepted("<!-- [a](gone.md) -->")

    def test_a_lone_backtick_does_not_hide_the_next_paragraph(self):
        self.refused("A ` alone.\n\n[a](gone.md) and ` again.", "docs/gone.md")

    def test_accepted_decisions_are_left_alone(self):
        dead = {"docs/decisions/0001-x.md": "[a](gone.md)", "docs/decisions/README.md": "[a](gone.md)"}
        found = docs.dead_links(set(dead), dead.get)
        self.assertEqual([line.split(":")[0] for line in found], ["docs/decisions/README.md"])


class Crates(unittest.TestCase):
    def test_a_crate_missing_from_the_map_is_refused(self):
        files = {**GOOD, "crates/lib-cor/Cargo.toml": "", "crates/lib-core/fuzz/Cargo.toml": ""}
        found = docs.missing_crates(set(files), files.get)
        self.assertEqual(len(found), 1, found)
        self.assertIn("does not name `lib-cor`", found[0])

    def test_a_missing_map_is_refused(self):
        self.assertIn("is missing", docs.missing_crates(set(), GOOD.get)[0])


class Decisions(unittest.TestCase):
    GOOD = ("# 0165 · A choice\n\n- Date: 2026-12-22\n- Status: proposed\n- Decided by: nobody yet\n"
            + "".join(f"\n## {title}\n\nText.\n" for title in docs.TITLES))

    def refused(self, *words, **pages):
        files = {f"docs/decisions/{name[1:]}-x.md": text for name, text in pages.items()}
        found = docs.bad_decisions(set(files), files.get)
        self.assertEqual(len(found), len(words), found)
        for word, line in zip(words, found):
            self.assertIn(word, line)

    def test_the_template(self):
        self.refused(_0165=self.GOOD)
        self.refused(_0165=self.GOOD.replace("proposed", "superseded by 0170"))
        template = (docs.ROOT / "docs/decisions/template.md").read_text(encoding="utf-8")
        self.refused(_0165=template.replace("NNNN", "0165", 1).replace("YYYY-MM-DD", "2026-12-22"))

    def test_a_wrong_header_is_refused(self):
        for old, new in (("0165", "0166"), ("2026-12-22", "today"), ("proposed", "done"), ("nobody yet", "")):
            with self.subTest(new):
                self.refused("does not start", _0165=self.GOOD.replace(old, new))

    def test_a_missing_title_is_refused(self):
        self.refused("`## Rejected`", _0165=self.GOOD.replace("## Rejected", "## Refused"))

    def test_a_number_is_used_once(self):
        files = {"docs/decisions/0165-a.md": self.GOOD, "docs/decisions/0165-b.md": self.GOOD}
        found = docs.bad_decisions(set(files), files.get)
        self.assertEqual(found, ["docs/decisions/0165-b.md has the number of docs/decisions/0165-a.md: take a free one."])


if __name__ == "__main__":
    unittest.main()
