# Security

## Reporting a problem

Use "Report a vulnerability" on the Security page of the repository on GitHub, not a public issue. Good reports are a name that makes the library panic, run without end or use memory without a limit, since a program may read names that a stranger wrote. Give the name, the version and the system.

A secret that has already been pushed must be revoked and replaced. Tell a maintainer privately, with the file, the commit and the type of secret. Deleting it in a new commit leaves the value in the history.

## Before contributing

1. Install [Gitleaks 8.30.1](https://github.com/gitleaks/gitleaks/releases/tag/v8.30.1). Check the SHA-256 of the archive against the release's `checksums.txt`, then check that `gitleaks` is on the `PATH`.
2. At the root of each clone, enable the hook with `git config --local core.hooksPath .githooks`. Check it with `git config --local --get core.hooksPath`.
3. Let the hook run its checks on every push. A finding of Gitleaks or a credential file blocks the push. Fix the cause, and never go around the hook.

The hook scans the outgoing commits and their metadata (ref names, commit messages, tag annotations) with Gitleaks on your computer, and blocks commits that touch credential files (`.env`, keys, certificates). The scanner uses its built-in rules and redacts its findings. Nothing is sent anywhere. After the scan, the hook runs `make tidy`, the quick checks of `make check`, and a refusal stops the push. These checks read the files on disk, so the hook runs them only when the pushed commit is the one checked out and nothing differs from it. Otherwise it says that they did not run.

## Rules of the repository

- Keep keys, tokens, certificates and passwords out of Git, issues, pull requests and prompts. Keep private logs, data and personal paths out too: the repository is public.
- CI has read permissions, except the job that removes the label `ci:approved` and the weekly security grade ([decision 0006](docs/decisions/0006-openssf-scorecard.md)). Actions are pinned to a commit. The workflows use the runners of GitHub and never a machine of the team, because they may run code from outside ([decision 0004](docs/decisions/0004-maintainers-and-approved-ci.md)).
- Two people review changes to the hook, the workflows and the security rules.

## Rules of the library

- A name is hostile input. Its length, the work it takes and the atoms it makes have limits, and a name that reaches one is refused ([`Limits`](crates/hexachem-naming/src/options.rs)).
- The library does not panic, holds no `unsafe` code, opens no file or connection, starts no program or thread and reads no clock. `make check` refuses most of these ([docs/coding-style.md](docs/coding-style.md)).
- Recursion over a name has a fixed depth, or uses a list instead of the stack.
