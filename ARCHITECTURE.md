# Architecture

Read this page before you add a file or a dependency. It says which part does what and which part may use which. [docs/PLAN.md](docs/PLAN.md) says where each part comes from, and [docs/coding-style.md](docs/coding-style.md) how to write code.

## Two crates

| Crate | What it does |
| --- | --- |
| `hexachem-naming` | The library. Text in, structure or reason out. Pure Rust. |
| `naming-corpus` | A development tool, never published. It reads the names of OPSIN's tests and compares the structures through the InChI library of IUPAC, which needs a C compiler. |

`fuzz/` holds a third one, `hexachem-naming-fuzz`, in a workspace of its own because it needs a nightly compiler. `make fuzz` runs it.

## What happens to a name

```text
text -> words and tokens -> trees, the most likely first
for each tree:
    components -> assembly -> stereo -> Molecule
the first tree without a doubt gives the answer
```

1. `text` checks the length and brings the spelling to one form.
2. `words` asks `tokens` for every way to cut each word, and groups the words by word rules (an ester, a salt, one plain word). Each result is a `Tree`. The trees are sorted.
3. `components` moves the parts of the tree to their place, gives each group a fragment, and applies prefixes, rings, suffixes and positions.
4. `assembly` joins the fragments, places the double bonds and checks the valences.
5. `stereo` places the configurations.
6. `reader` runs 3 to 5 on each tree, and asks `salts` whether the finished molecule answers what the words left open. It takes the first structure without a doubt about its words, else the first structure with its doubts, else the first reason to refuse. A doubt that no other reading of the words can settle, such as an ester or a salt, ends the search. Compounds side by side give way to a later tree that binds them all.

A name such as `disodium;sulfate` goes through 2 to 6 once for each part, and `salts` puts the molecules side by side.

This order is the one of OPSIN, and so is the order of the steps inside 3 and 4. It decides what a name means, so it is not changed for style.

## Modules

A module may use only the modules above it in this table. `make arch` checks it, so two modules can never use each other. The list is `MODULES` in [`scripts/structure/layers.py`](scripts/structure/layers.py).

| Module | What it owns |
| --- | --- |
| `molecule` | The structure that the caller receives, and its SMILES. It is checked once and does not change. |
| `reading` | The answer: `Reading`, `Doubt`, `Refusal`, and why the tables cannot load |
| `options` | The choices and the limits of the caller |
| `budget` | The work that is left for this name |
| `locant` | The label of a position, in its normal form |
| `tree` | The parts of a name: what each one is, and how they are nested |
| `fragment` | Atoms, bonds and fragments while they are being built, and the questions about them: rings, valence, conjugation, equivalent atoms, CIP priorities |
| `draft` | One tree, its fragments and its doubts, what its words leave open, how far its parts reach, and what a prefix changes on its own group |
| `vocabulary` | The words and rules of `resources/`, as typed tables |
| `grammar` | Which kinds of token may follow each other |
| `text` | The spelling of the text |
| `tokens` | The ways to cut one word |
| `words` | The word rules, and the sorted trees |
| `notation` | The SMILES texts of the tables, as fragments and as atoms that replace others |
| `rings` | Fused, bridged and spiro rings, chains of rings, phanes, and their numbers |
| `suffixes` | `-ol`, `-oic acid`, `-yl` and the others |
| `replacement` | `thio`, `peroxy`, `amide` and the others that replace oxygen |
| `sugars` | Carbohydrates: ring closure, chain length, configuration |
| `components` | The order of the steps between a tree and its fragments |
| `assembly` | The bonds between fragments, one rule for each word rule, the charges, and the check of the finished `Molecule` |
| `stereo` | The configurations that the terms of a name ask for, and the finished `Molecule` |
| `salts` | Salts written with semicolons, as `disodium;sulfate`: where the parts end, what is a salt and what a mixture, and the doubts about charges and metals. For names with spaces, the doubts about an ester, a salt or compounds side by side |
| `reader` | `NameReader`: the stages in order, and the choice between trees |

## Rules and the check behind each one

| Rule | Checked by |
| --- | --- |
| A module uses only the modules above it. | `make arch` |
| The library opens no file or connection, starts no program or thread, reads no clock or variable of the system, and has no code for one system only. | `make arch` |
| A new library needs its name in `scripts/structure/layers.py`. The library crate takes one only after an accepted decision. | `make arch` for the name; a reviewer checks the decision |
| Only `naming-corpus` uses the InChI library. | `make arch` and `make deny-local` |
| No `unsafe` code. | The compiler |
| A file has at most 500 lines of code, a function at most 100. There are no exceptions. | `make arch` |
| A text of a table becomes a type while loading. The engine compares types, not texts. | Review |
| Every loop whose length depends on the name pays the `Budget`. | Review |
| No structure of the corpus is wrong. | `make test` |
| A hostile text ends with an answer, on a stack of 1 MiB. | `make test`, and `make fuzz` for made-up texts |

## Where new code goes

| You add | Put it in |
| --- | --- |
| A word that OPSIN does not know | A table of our own beside `resources/`, with its source. Files from OPSIN stay as they are. |
| A rule about words | The module that owns the subject. `components` and `assembly` only call it. |
| A question about atoms, such as "is it in a ring" | `fragment` |
| A name that must work | `crates/naming-corpus/fixtures/`, with the source of the expected structure |
| A tool for developers | `naming-corpus`, or a Python script in `scripts/` |
