# 0006 · A public security grade from OpenSSF Scorecard

- Date: 2026-12-22
- Status: accepted
- Decided by: @electrosenpai
- Replaces: in 0004, "tokens can only read, except the one that removes the label"

## Context

The repository is public, and the people who use the library cannot easily see how it is protected. OpenSSF Scorecard checks this from outside: pinned actions, token rights, reviews, branch rules, fuzzing, known vulnerabilities. It is free for public repositories.

## Decision

- `.github/workflows/scorecard.yml` runs Scorecard every Monday and by hand, on `main` only. It does not run on a push or a pull request, and it builds nothing.
- The results are public: the grade is on scorecard.dev and in a badge in the README. The findings are on the Security page of the repository.
- Its job has two write rights that no other workflow has: `security-events` to show the findings, and `id-token` to prove to the Scorecard API where they come from.
- The grade blocks nothing. A finding is a question to look at, and we do not change a working rule only to raise the number.

## Rejected

- Scorecard on every push to `main`: 0004 keeps ordinary pushes free of workflows, and the grade changes slowly.
- A personal token so that Scorecard reads every branch setting: a secret to protect and renew, for one check.
- Codecov now: the tests run in CI only for a version tag, by hand or after approval, so the number would seldom move.

## Consequences

Weak points of the repository become public at the same time as we see them. A person must keep the three pinned actions of this file up to date.

## Revisit when

The Scorecard API refuses our results, or the tests run on each pull request, which would make coverage useful.
