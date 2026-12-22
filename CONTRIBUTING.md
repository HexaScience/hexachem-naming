# Contributing

This page explains how to propose a change. The working rules, for people and for AI assistants, are in [AGENTS.md](AGENTS.md). If the two pages disagree, AGENTS.md is right.

Everything in the repository and on GitHub is written in plain English.

## Before you start

1. Look for an open issue about your idea or your problem, and open one if there is none. A report about a wrong structure needs the name, the structure you expected, and its source.
2. Say in a comment that you take the issue, after checking that nobody has it. The packages of [docs/PLAN.md](docs/PLAN.md) say which files each piece of work owns.
3. Install Git, GNU Make, Python 3.9 or later, [rustup](https://rustup.rs) and a C compiler. On Windows, use Git Bash and the C++ build tools of Visual Studio. Then follow [SECURITY.md](SECURITY.md#before-contributing), and install the two tools of `make check`:

   ```sh
   cargo install cargo-deny --version 0.20.2 --locked
   cargo install typos-cli --version 1.53.0 --locked
   ```

4. Read [ARCHITECTURE.md](ARCHITECTURE.md) to find where the change goes, and [docs/coding-style.md](docs/coding-style.md) for the rules it has to follow.

A choice that binds the project, such as a licence or a new library in `hexachem-naming`, needs an accepted [decision](docs/decisions/README.md) first.

## Where the chemistry comes from

Write the code from the source of [OPSIN](https://github.com/dan2097/opsin), the published IUPAC recommendations and [docs/PLAN.md](docs/PLAN.md). Name the OPSIN file or the IUPAC rule in the pull request. Do not copy sentences or tables of the IUPAC recommendations: they are under copyright. Do not take code or data from another name reader. If you have worked on one, say so in the issue first.

## Make the change

- Work on a branch that starts from `main`, named `issue/<number>-<topic>`.
- Add a test that fails without your change. For a bug fix, `make prove-regression TESTS="name_of_the_test"` shows it, and its table goes in the pull request. If you remove or loosen an existing test, give the reason in a commit message on a line `Test-Change: <test>: <reason>` ([details](docs/coding-style.md#a-test-is-weaker-than-before)).
- A wrong structure is worse than a refusal. When a case is not covered, return a refusal with its reason.

## Check it

| Command | When |
| --- | --- |
| `make tidy` | At any time. It runs the part of `make check` that compiles nothing. The hook of `git push` runs it too. |
| `make check` | Before every pull request is ready. It checks the structure, links, libraries, spelling, layout, lints, tests and documentation. |
| `make corpus` | To see how many names of the corpus are equal, refused and different. |
| `make measure` | When a change may cost time. It gives the time and the work of loading, of the corpus and of hostile names. |
| `make fuzz` | When a change reads the text in a new way. It tries made-up names for `FUZZ_SECONDS`, 60 by default. The Makefile lists what to install. |
| `make msrv` | When a `Cargo.toml` file or a library changes. It compiles with the oldest Rust version that the project supports. |
| `make deny` | When a library changes. It also looks for known security problems, and needs the network. |

## Open the pull request

1. Open it as a draft. Write `Closes #<number>` for each issue it finishes, or `Refs #<number>` if work remains.
2. Fill in the template: what changed, which commands you ran, and on which system. If an AI assistant helped, name the assistant and its model.
3. Mark it ready when the points of the issue are done and `make check` passes on your computer.

Keep one subject per pull request, small enough for a reviewer to read in full. Move code in one commit and change it in another.

## Review and merge

- Merging needs two approvals on the latest commit, and every change request resolved.
- The tests on GitHub do not start by themselves on a pull request. A [maintainer](MAINTAINERS.md) reads the change and then starts them. Each push cancels that approval ([decision 0004](docs/decisions/0004-maintainers-and-approved-ci.md)).
- Only the owner named in [MAINTAINERS.md](MAINTAINERS.md#who-owns-what) approves changes to `.github/`, `.agents/` and `.claude/`.

By contributing, you agree that your work is distributed under the licence of the project ([decision 0002](docs/decisions/0002-licence.md)).
