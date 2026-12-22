# 0002 · Mozilla Public License 2.0, with OPSIN's MIT notice

- Date: 2026-12-22
- Status: proposed
- Decided by: nobody yet

## Context

The library is public. OPSIN's MIT licence allows any licence for our own work, as long as its notice stays with every copy. HexaChem is under MPL-2.0, and the scripts of this repository come from it.

## Decision

Our files are under MPL-2.0 (`LICENSE`). The files taken from OPSIN stay under MIT, and `LICENSE-OPSIN` and `NOTICE` go with every copy of the library, in source or in compiled form.

MPL-2.0 works file by file: a program under any licence may use the library, and somebody who changes one of our files and distributes it has to publish that file.

## Rejected

- MIT, or MIT with Apache-2.0: the usual choice for a Rust library and the easiest one to adopt, and it would let OPSIN take our corrections back. It also lets anybody close a changed copy. It is the best second choice.
- GPL or LGPL: a closed program could not use the library, or only with work, and HexaChem refuses these licences.

## Consequences

HexaChem and this library can exchange files freely. OPSIN cannot take our code under MIT unless its authors here agree, so we send corrections to OPSIN as separate contributions. Changing to MIT later needs the agreement of every contributor, so this is easiest to settle before the first outside contribution.

## Revisit when

Other projects refuse the library because of its licence, or the OPSIN contributors ask to share code.
