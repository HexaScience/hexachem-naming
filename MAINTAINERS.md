# Maintainers

These four people maintain hexachem-naming. They review and merge pull requests, and they decide when CI runs on a contribution from someone else ([decision 0004](docs/decisions/0004-maintainers-and-approved-ci.md)).

| GitHub |
| --- |
| [@BridgEnzo](https://github.com/BridgEnzo) |
| [@MatthieuMention](https://github.com/MatthieuMention) |
| [@electrosenpai](https://github.com/electrosenpai) |
| [@Neorty](https://github.com/Neorty) |

The machine-readable list is the `*` line of [`.github/CODEOWNERS`](.github/CODEOWNERS). The scripts and workflows read only that line, and a script test checks that it names the same accounts as this table. To add or remove a maintainer, change both in the same pull request.

## What changes for a maintainer's pull request

- CI does not run on it by itself. A maintainer runs `make check` before opening the pull request, and `make msrv` when a dependency changes.
- It still needs two approvals on its latest commit.

## Pull requests from anyone else

CI stays pending. A maintainer reads the changes, then adds the `ci:approved` label to start the test workflows. Each new push removes the label, so the new commits wait for another look.

## Who owns what

[`.github/CODEOWNERS`](.github/CODEOWNERS) makes the four maintainers owners of every path, except `.github/`, `.agents/` and `.claude/` (workflows, repository settings and assistant skills), which only @electrosenpai owns.
