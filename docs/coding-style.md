# Coding style

This page lists what a reviewer expects from a change, and says which tool already checks it. You do not have to read Rust to use it. Where code goes is explained in [ARCHITECTURE.md](../ARCHITECTURE.md).

`make check` runs every check named here, except on a rule marked "review", which only a reader can judge. A warning stops the build like an error.

## Rules

A lint is a rule of Clippy or of the Rust compiler. The lints of the project are listed in the root [`Cargo.toml`](../Cargo.toml). A permanent exception there has a reason.

| Rule | Checked by |
| --- | --- |
| The layout is the one of `cargo fmt`, with lines of 100 characters and LF line endings. | `make fmt` |
| Imports come in three groups: `std`, other crates, this crate. One blank line separates them. | `make arch` |
| A file has at most 500 lines of code and a function at most 100. Comments, blank lines and tests do not count. | `make arch` |
| Product code does not stop the program: no `unwrap`, `panic!`, `todo!`, `unimplemented!` or `exit`. It returns an error. | `make clippy` |
| `expect` and `unreachable!` need an exception that proves the case cannot happen. | `make clippy` |
| A function takes at most 7 parameters. | `make clippy` |
| Every public item has a documentation comment, and its links work. | `make clippy`, `make doc` |
| Product code does not call the functions listed in the root [`clippy.toml`](../clippy.toml): they read files without a limit, start programs, wait or open connections. | `make clippy` |
| No `unsafe` code. | `make clippy` |
| An error type is an enum, so that the caller can tell the cases apart. `Result<_, String>` is refused. | `make arch` |
| `#[non_exhaustive]` is refused: it hides a forgotten case from the compiler. | `make arch` |
| A `match` on an enum names every variant instead of `_`. For one variant, use `if let` or `matches!`. | `make clippy` |
| A function does not take three bare numbers or more. It takes a struct with named fields. | `make arch` |
| A library is known, has an accepted licence and comes in one version. | `make arch`, `make deny-local` |
| Links between Markdown pages work, each crate is in `ARCHITECTURE.md`, and a new decision follows [the template](decisions/template.md). | `make doc-links` |
| English words are spelled correctly. | `make typos` |
| A module uses only the modules before it in the list of [ARCHITECTURE.md](../ARCHITECTURE.md#modules). | `make arch` |
| A loop whose length depends on the name pays the `Budget`. Recursion has a fixed depth. | Review |
| A step that has to keep the order of OPSIN says so in a comment, with the name of the Java method. | Review |
| A function does not take several yes/no values. An enum names the choice. | Review |
| A comment gives the reason for the code. The story of a change goes in the commit message. | Review |
| A name says what the thing holds or does. `Manager`, `Helper` and `Util` say nothing. | Review |
| A refusal names the part of the name that it is about. | Review |
| An existing test is not removed, disabled or loosened without a written reason. | `make weakened-tests` |
| A bug fix comes with a test that fails without it. | Review, with `make prove-regression` |
| A new expected structure names its source. | Review |
| The reason written on an exception is true. | Review |

Test code may use `unwrap` and `panic!`, since a test should stop at the first surprise. A file under `tests/` starts with one `#![allow(..., reason = "...")]` for this. Copy it from `crates/hexachem-naming/tests/it/main.rs`.

## When a check refuses your change

Read the message first: it names the place and what to do.

### A size went over its limit

Move a part that has one clear purpose into a new file or function. Do not shorten the names or squeeze the lines.

There is no list of exceptions. A long `match` with one line per case is often a table: move it to a constant, or to a data file.

### A module uses a later one

Move the shared part to an earlier module, or pass the value as an argument. The order is `MODULES` in [`scripts/structure/layers.py`](../scripts/structure/layers.py). Changing it needs the agreement of the people whose packages it touches.

### A lint is wrong for one place

Fix the code if you can. Otherwise write an exception on the smallest item, with a reason that proves the code is right:

```rust
#[expect(clippy::expect_used, reason = "the list was filled just above")]
```

Use `#[expect]`: it warns when it is no longer needed. `#[allow]` is refused in product code and stays for tests.

### A call is forbidden

The message names the replacement. If no replacement works, put `#[expect(clippy::disallowed_methods, reason = "...")]` on that one statement and explain it in the pull request.

To forbid another function, add it to `clippy.toml` with a reason, then add its canary to `crates/naming-corpus/tests/it/forbidden_calls.rs`. A canary is a use of the function that must be refused. It proves that the rule works, because Clippy says nothing when a listed function no longer exists. `make arch` refuses a rule without a canary.

### A test is weaker than before

When a test turns red, repair the product code first. `make weakened-tests` compares the commits of the branch with `main` and lists each test, expected value, tolerance or reference file that changed. If the old expectation was wrong or no longer applies, say why in a commit message, one line for each item, as in `Test-Change: naming-corpus::the_corpus_is_complete: ten names were added`. An empty commit (`git commit --allow-empty`) can carry the line. Splitting a test in two also needs a line. The check does not see everything: a removed row in a table of cases, a value kept in a variable or a loop that no longer runs goes unnoticed, so the reviewer still reads the tests. The full list is at the top of `scripts/weakened_tests.py`. For a bug fix, `make prove-regression TESTS="name_of_the_test"` runs the test without the fix, then with it, and prints a table for the pull request.

### A library is new

1. Look for a library that the project already has.
2. Check the new one on crates.io: licence, last version, tests, downloads, no C code, support for Windows, macOS and Linux.
3. Add its name to `LIBRARIES` in [`scripts/structure/layers.py`](../scripts/structure/layers.py), and give the reason in the pull request. In `hexachem-naming` it also needs an accepted decision.
4. Run `make deny` and `make msrv`.

### The spelling check refuses a right word

Add the word to [`_typos.toml`](../_typos.toml). Never change an identifier, a user text or a test file to please this check.

### The layout check complains about line endings

Your editor or your Git settings wrote CRLF. With nothing left to commit, run this in Git Bash or a terminal:

```sh
git ls-files -z | xargs -0 rm -f && git checkout -- .
```

## While you work

- To compile unfinished code despite its warnings: `CARGO_BUILD_WARNINGS=warn cargo test -p hexachem-naming`.
- To move code, make a commit that does nothing else. `python scripts/check_move.py` then lists every item of the last commit that changed on the way, apart from its visibility, imports, paths and comments. Give its result in the pull request.

## Changing a rule

Making a rule stricter needs no decision. Adding a permanent exception to the lints, changing a limit or the owner of a library, and accepting another licence each need an accepted [decision](decisions/README.md).
