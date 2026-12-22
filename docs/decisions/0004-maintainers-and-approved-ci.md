# 0004 · Four maintainers, and CI that starts after approval

- Date: 2026-12-22
- Status: proposed
- Decided by: nobody yet

## Context

The repository is public. Anybody can open a pull request, and a workflow that runs its code runs a stranger's code. HexaChem already has a gate for this and the same four maintainers.

## Decision

- The maintainers are the accounts of the `*` line of `.github/CODEOWNERS`. One account owns `.github/`, `.agents/` and `.claude/`.
- No workflow runs on an ordinary push. The tests run for a version tag, by hand, or on a pull request after a maintainer adds the label `ci:approved`. A new push removes the label.
- Workflows use the runners of GitHub, never a machine of the team. Actions are pinned to a commit, and tokens can only read, except the one that removes the label.
- A merge needs two approvals on the latest commit.

### Settings of the repository

Files cannot set these, so the owner sets them on GitHub before the first outside contribution:

1. Actions, General: ask for approval before running workflows of all outside contributors, and give the workflow token read permission only.
2. A rule on `main`: pull request required, two approvals, approval of the code owners, approvals dropped after a push, no force push, no deletion.
3. A rule on the tags `v*`: only maintainers create them.
4. Security: private vulnerability reporting, secret scanning and push protection on.
5. The labels `ci:approved` and `status:free` exist.

## Rejected

- Tests on every push: they cost minutes and run code that nobody has read.
- The team's own server as a runner: code from outside must not run there.

## Consequences

A pull request can be merged with tests that ran only on the author's computer. The version tag runs them on Windows, macOS and Linux before anything is published.

## Revisit when

The list of maintainers changes, or a fault reaches a version tag that a test on the pull request would have found.
