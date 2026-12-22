# Changelog

Versions follow [Semantic Versioning](https://semver.org). Before 1.0, a new minor version can change the interface.

## 0.1.0 (2026-12-22)

First version. It reads English chemical names and gives a structure, a structure with doubts, or a refusal with its reason.

It covers what [OPSIN](https://github.com/dan2097/opsin) covers, apart from polymers, homology groups and axes such as `(Ra)`, and adds salts with semicolons as PubChem writes them.

| Names | Result |
| --- | --- |
| 1,466 names of OPSIN's tests | All give the right structure |
| 112,775 names from PubChem | 107,545 give the structure of PubChem, 2,130 of these with a doubt |
| | 872 give another one with a doubt, 278 another one without a doubt |
| | 4,080 are refused |

In a comparison on 680,000 made-up names, no crash was found. Answers that differ from OPSIN were sorted by cause and checked by sample.

Known limits:

- A configuration that needs the CIP rules 3 to 5 is refused.
- Relative and racemic names give a molecule marked as such, which SMILES cannot hold.
- The library is not on crates.io.
