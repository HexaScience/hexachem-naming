# Working in this repository

These rules are for people and for AI assistants. Read [ARCHITECTURE.md](ARCHITECTURE.md), [docs/PLAN.md](docs/PLAN.md) and [docs/coding-style.md](docs/coding-style.md) before you write code. They follow the rules of HexaChem, the program that will use this library.

## Sources

- Write the engine from OPSIN's source (commit `408aaece2f84867d3d22fc0bd50ceab2054874ce`), the published IUPAC recommendations and the plan. Read no other name reader for it. If you have, say so and leave the engine to somebody else.
- Do not copy the text or the tables of the IUPAC recommendations.
- Files taken from OPSIN stay as they are and keep their notice ([NOTICE](NOTICE)). To change what one says, write a decision first.

## Work

1. Take one package of the plan, or one issue. Check that it is free, assign yourself, and list the files you will change. Two people never change the same file at the same time.
2. Use one worktree for each pull request, under `.tmp/` of the clone: `git fetch origin && git worktree add .tmp/issue-<n> -b issue/<n>-<topic> origin/main`. Remove it when the pull request is merged or closed.
3. Open the pull request early, as a draft. Name the assistant and the model at the top of the Handoff, then the system, the checks you ran, the limits and where work resumes.
4. Mark it ready when its acceptance criteria hold and `make check` passes on your computer, with `make msrv` when a dependency changed.
5. A merge needs two approvals on the latest commit and no open change request. A review approves or requests changes; it never only comments.

Never push to `main`. Do not publish on crates.io and do not create a version tag: a maintainer does.

## Structures

- A wrong structure is worse than a refusal. When the code meets a case that it does not cover, it returns a `Refusal` with its reason.
- Raise the number of right structures in `crates/naming-corpus/tests/it/corpus.rs` with each package. The number of different structures stays zero.
- Never change an expected structure to make a test pass. If OPSIN's value is wrong, show the source that says so.
- Where the plan says "keep the order", keep OPSIN's order of steps, even when it looks odd.

## Security

Follow [SECURITY.md](SECURITY.md) before the first push. Never go around the hooks (`--no-verify`, `git commit -n`, another `core.hooksPath`). If a hook blocks, stop, show its message and fix the cause. Keep secrets, personal paths and private data out of files, commits and pull requests.

## Rust

- `make check` before each pull request. Warnings block.
- Search crates.io before you write something that is not chemistry. A library must be known, tested, pure Rust and under an accepted licence. Name the ones you looked at in the pull request.
- Do not run Miri on your computer. It takes hours, and this repository forbids `unsafe` code.

## Writing

Plain English, short sentences, no sales language and no em dashes. A binding choice goes in [docs/decisions/](docs/decisions/README.md). An accepted decision is not rewritten: a new one replaces it.
