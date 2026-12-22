#!/usr/bin/env python3
"""Gate the test workflows behind a maintainer's `ci:approved` label (decision 0004).

    python3 scripts/ci_gate.py check
    GH_TOKEN=... python3 scripts/ci_gate.py approval <pull request number>

`check` runs first in each test workflow (`Checks` and `Secrets`).
Outside a pull request (push to `main`, tag, manual run) it lets the jobs run. On a
pull request it lets them run only when the event is the `ci:approved` label being
added by a maintainer, that is an account on the `*` line of `.github/CODEOWNERS`.
It reads EVENT_NAME, LABEL and SENDER from the environment and exits 1 to stop the jobs.

`approval` runs from the `CI approval` workflow, on `main`'s code, never the pull
request's. ACTION is `synchronize` after a push: the label is removed, so new commits
wait for a maintainer again. ACTION is `labeled` when someone adds the label: if
SENDER is not a maintainer, the label is removed. Each removal leaves a comment.

It uses only the standard library.
"""

from __future__ import annotations

import json
import os
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

CODEOWNERS = Path(__file__).resolve().parent.parent / ".github" / "CODEOWNERS"
LABEL = "ci:approved"


def owners(text: str) -> list[str]:
    """Return the accounts of the `*` line. As on GitHub, the last such line wins."""
    found: list[str] = []
    for line in text.splitlines():
        fields = line.split("#", 1)[0].split()
        if fields and fields[0] == "*":
            found = fields[1:]
    if not found:
        raise ValueError("CODEOWNERS has no owner on a `*` line")
    for owner in found:
        if not re.fullmatch(r"@[A-Za-z0-9][A-Za-z0-9-]*", owner):
            raise ValueError(f"CODEOWNERS: {owner} is not a user account written @login")
    return list({owner.lower(): owner[1:] for owner in found}.values())


def maintainers() -> set[str]:
    return {login.lower() for login in owners(CODEOWNERS.read_text(encoding="utf-8"))}


def is_maintainer(login: str) -> bool:
    return bool(login) and login.lower() in maintainers()


def check(environment: dict[str, str]) -> int:
    event = environment.get("EVENT_NAME", "")
    if event != "pull_request":
        print(f"Not a pull request ({event or 'unknown event'}): the jobs run.")
        return 0
    label = environment.get("LABEL", "")
    sender = environment.get("SENDER", "")
    if label != LABEL:
        print(f"::notice::CI is pending. A maintainer starts it by adding the {LABEL} label.")
        return 1
    if not is_maintainer(sender):
        print(f"::error::{sender or 'Someone'} added {LABEL} but is not a maintainer (MAINTAINERS.md).")
        return 1
    print(f"{sender} approved this run.")
    return 0


def api(method: str, path: str, body: dict[str, Any] | None = None) -> Any:
    root = os.environ.get("GITHUB_API_URL", "https://api.github.com")
    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN")
    if not token:
        raise ValueError("set GH_TOKEN")
    request = urllib.request.Request(
        f"{root}/{path}",
        method=method,
        data=None if body is None else json.dumps(body).encode(),
        headers={
            "Accept": "application/vnd.github+json",
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/json",
            "X-GitHub-Api-Version": "2022-11-28",
        },
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        data = response.read()
        return json.loads(data) if data else None


def remove_label(issue: str, reason: str) -> None:
    try:
        api("DELETE", f"{issue}/labels/{urllib.parse.quote(LABEL, safe='')}")
    except urllib.error.HTTPError as error:
        if error.code != 404:  # 404: the label is already gone
            raise
        print(f"{LABEL} was already removed.")
        return
    api("POST", f"{issue}/comments", {"body": reason})
    print(f"Removed {LABEL}.")


def approval(number: str, environment: dict[str, str]) -> int:
    repository = environment.get("GITHUB_REPOSITORY", "HexaScience/hexachem-naming")
    issue = f"repos/{repository}/issues/{number}"
    action = environment.get("ACTION", "")
    sender = environment.get("SENDER", "")
    if action == "synchronize":
        remove_label(
            issue,
            f"New commits were pushed, so CI is pending again. A maintainer can add `{LABEL}` "
            "after reading them (decision 0004).",
        )
    elif action == "labeled" and environment.get("LABEL") == LABEL and not is_maintainer(sender):
        remove_label(
            issue,
            f"Only a maintainer listed in `MAINTAINERS.md` can approve a CI run, so `{LABEL}` "
            f"added by @{sender} was removed (decision 0004).",
        )
    else:
        print("Nothing to do.")
    return 0


def main(arguments: list[str]) -> int:
    try:
        if arguments == ["check"]:
            return check(dict(os.environ))
        if len(arguments) == 2 and arguments[0] == "approval" and re.fullmatch(r"[1-9][0-9]*", arguments[1]):
            return approval(arguments[1], dict(os.environ))
    except (OSError, ValueError) as error:  # URLError, HTTPError and JSONDecodeError included
        print(f"::error::CI gate failed: {error}")
        return 1
    print("Usage: ci_gate.py check | ci_gate.py approval <pull request number>", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
