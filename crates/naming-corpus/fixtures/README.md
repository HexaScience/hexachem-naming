# Names of OPSIN's tests

These files come from the tests of [OPSIN](https://github.com/dan2097/opsin), commit `408aaece2f84867d3d22fc0bd50ceab2054874ce`, folders `opsin-inchi/src/test/resources/uk/ac/cam/ch/wwmm/opsin/` (names) and `opsin-core/src/test/resources/uk/ac/cam/ch/wwmm/opsin/` (lists). They were written by Daniel Lowe and the OPSIN contributors, and they stay under the MIT licence ([LICENSE-OPSIN](../../../LICENSE-OPSIN)). Only the line endings differ.

- `names/`: 32 families, 1,466 names. Each line is a name, a tab and the InChI of its structure. OPSIN reads them with radicals allowed.
- `lists/ambiguous.txt`: 39 names that must give a doubt because they fit several structures.
- `lists/unambiguous.txt`: 65 names that must not give that doubt.
- `lists/uninterpretable.txt`: 77 texts that must be refused.
- `lists/chalcogenAcidLocants.txt`: 26 names with the oxygen, sulfur, selenium or tellurium atoms that end the acid.

An empty line and a line that starts with `#` are not names. A new name of our own goes in a new file, with the source of its structure in a comment.
