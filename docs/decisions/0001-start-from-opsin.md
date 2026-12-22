# 0001 · Start from OPSIN and write the engine again

- Date: 2026-12-22
- Status: accepted
- Decided by: the owner of the project

## Context

HexaChem turns chemical names into structures, offline. It wants a library in Rust that the team understands, that follows its rules, and that anybody can use. The rules of chemical names fill several books, and one open program covers most of them: OPSIN, in Java, under the MIT licence, about 29,300 lines of code without comments. OPSIN has 48 files of tables and grammar, and 1,466 test names with their structures.

## Decision

- The engine is written from OPSIN's source (commit `408aaece2f84867d3d22fc0bd50ceab2054874ce`) and the published IUPAC recommendations. No other name reader is read or used for it.
- The tables and the test names of OPSIN are taken as they are. The code is new: our modules, our types, our rules of style.
- The order of OPSIN's steps is kept where it decides what a name means. [The plan](../PLAN.md) says where.
- Daniel Lowe and the OPSIN contributors are credited in `NOTICE`, `LICENSE-OPSIN` and `README.md`. Code written while reading other code is a derived work, so the credit is an obligation of the MIT licence, and it stays.
- The text and the tables of the IUPAC recommendations are not copied.

## Rejected

- Calling OPSIN itself: it needs a Java machine on every computer.
- Writing from the IUPAC books alone: the books do not say how to read the many names that do not follow them, and years of corrections in OPSIN would be lost.
- A line by line translation: it would keep one class of 4,900 lines and an XML tree whose meaning is in texts, which our rules refuse.

## Consequences

The tables can follow new versions of OPSIN. A correction in OPSIN's code has to be read and written again by hand. The notice travels with every copy.

## Revisit when

OPSIN changes its licence, or its tables change their format.
