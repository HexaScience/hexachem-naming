# 0003 · The rules of HexaChem, with limits that have no exceptions

- Date: 2026-12-22
- Status: proposed
- Decided by: nobody yet

## Context

HexaChem has strict rules for its code, and a list of older places that still break them. This repository starts empty, so it needs no such list. The library also reads names that a stranger may have written.

## Decision

- The rules are those of HexaChem that make sense for a library: same Rust version, same lints, same layout, same import order, same checks in `make check`. [The coding style](../coding-style.md) lists them.
- A file has at most 500 lines of code and a function at most 100. The modules of the library have an order, and a module uses only earlier ones. There is no list of exceptions: a change that breaks a limit is refused.
- One lint is off for good, `struct_field_names`: names such as `max_bytes` and `max_atoms` in one struct are clear.
- The library holds no `unsafe` code and does not reach files, network, clock, programs or threads.
- A name has at most 2,048 bytes, 10,000,000 units of work and 4,096 atoms by default. The caller can change these numbers. Work is counted in steps and not in seconds, so that a name gives the same answer on every computer. The numbers will be measured again when the corpus is read.
- A library is added with its name in `scripts/structure/layers.py`. One used by `hexachem-naming` also needs an accepted decision. `thiserror` is the first.
- The pre-push hook scans with Gitleaks, blocks credential files and then runs `make tidy`. Nobody goes around it. Local copies of the repository stay under `.tmp/` of the clone.

## Rejected

- A list of tolerated places, as HexaChem has: it is useful for old code only.
- A limit in seconds: a slow computer would refuse a name that a fast one reads.

## Consequences

The long classes of OPSIN have to be cut into parts with a clear purpose, which costs time in each package. Some tables written as code may need to become data files to fit.

## Revisit when

The corpus shows that a real name needs more than a tenth of a limit, or a rule forces code that is harder to read.
