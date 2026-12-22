# 0005 · Two libraries for the tables, and doubtful names shown with their doubt

- Date: 2026-12-22
- Status: accepted
- Decided by: @electrosenpai

## Context

[The plan](../PLAN.md) left four choices to the owner. Package B cannot start without the first one.

## Decision

- `hexachem-naming` may use `roxmltree` to read the XML tables and `regex-automata` for the expressions of tokens such as locants. Both are general libraries, pure Rust, under MIT or Apache-2.0. Package B adds them.
- HexaChem shows a doubtful structure together with its doubt. The library keeps giving the two together, and has no function that hides the doubt.
- After the first milestone, a developer's computer may run OPSIN in Java to compare more names. It stays a development tool: neither the library nor `make check` needs Java.

## Rejected

- Our own XML reader and expression engine: about 2,000 lines that are not chemistry.
- Refusing every ambiguous name: many names in common use are ambiguous for OPSIN, and the doubt tells the reader what to check.

## Consequences

The library has three direct dependencies with `thiserror`. A new one needs its own decision.

## Revisit when

One of the two libraries is no longer maintained, or readers miss the doubt in HexaChem.
