#!/usr/bin/env python3
"""Tests for scripts/ci_gate.py, with a stand-in GitHub API on localhost."""

from __future__ import annotations

import io
import json
import os
import re
import tempfile
import threading
import unittest
from contextlib import redirect_stderr, redirect_stdout
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from unittest import mock

import ci_gate

ISSUE = "/repos/o/r/issues/7"
ROOT = Path(__file__).resolve().parent.parent


class FakeGitHub(BaseHTTPRequestHandler):
    def reply(self, status: int, payload: object | None) -> None:
        data = b"" if payload is None else json.dumps(payload).encode()
        self.send_response(status)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_DELETE(self) -> None:
        self.server.calls.append(("DELETE", self.path))
        if self.path == f"{ISSUE}/labels/ci%3Aapproved" and self.server.labelled:
            self.server.labelled = False
            self.reply(200, [])
        else:
            self.reply(404, {"message": "Label does not exist"})

    def do_POST(self) -> None:
        body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
        self.server.calls.append(("POST", self.path))
        self.server.comments.append(body["body"])
        self.reply(201, {})

    def log_message(self, *_: object) -> None:
        pass


class CiGateTests(unittest.TestCase):
    def run_main(self, arguments: list[str], environment: dict[str, str], labelled: bool = True):
        """Return the exit status, the API calls, the comments and the output."""
        server = HTTPServer(("127.0.0.1", 0), FakeGitHub)
        server.labelled, server.calls, server.comments = labelled, [], []
        threading.Thread(target=server.serve_forever, args=(0.01,), daemon=True).start()
        environment = {
            "GITHUB_API_URL": f"http://127.0.0.1:{server.server_port}",
            "GITHUB_REPOSITORY": "o/r",
            "GH_TOKEN": "stand-in",
            "no_proxy": "127.0.0.1",
            **environment,
        }
        output = io.StringIO()
        try:
            with tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "CODEOWNERS"
                path.write_text("* @Alice @bob\n/.github/ @Alice\n", encoding="utf-8")
                with (
                    mock.patch.dict(os.environ, environment, clear=True),
                    mock.patch.object(ci_gate, "CODEOWNERS", path),
                    redirect_stdout(output),
                    redirect_stderr(output),
                ):
                    status = ci_gate.main(arguments)
        finally:
            server.shutdown()
            server.server_close()
        return status, server.calls, server.comments, output.getvalue()

    def check(self, **environment: str) -> int:
        return self.run_main(["check"], environment)[0]

    def test_push_tag_and_manual_runs_are_not_gated(self) -> None:
        for event in ("push", "workflow_dispatch", "merge_group"):
            with self.subTest(event):
                self.assertEqual(self.check(EVENT_NAME=event), 0)

    def test_maintainer_label_starts_the_jobs(self) -> None:
        self.assertEqual(self.check(EVENT_NAME="pull_request", LABEL="ci:approved", SENDER="alice"), 0)

    def test_other_label_keeps_ci_pending(self) -> None:
        self.assertEqual(self.check(EVENT_NAME="pull_request", LABEL="area:tooling", SENDER="Alice"), 1)

    def test_pull_request_without_label_keeps_ci_pending(self) -> None:
        self.assertEqual(self.check(EVENT_NAME="pull_request", SENDER="Alice"), 1)

    def test_label_from_someone_else_is_refused(self) -> None:
        for sender in ("mallory", ""):
            with self.subTest(sender):
                self.assertEqual(self.check(EVENT_NAME="pull_request", LABEL="ci:approved", SENDER=sender), 1)

    def test_push_removes_the_label_and_explains(self) -> None:
        status, calls, comments, _ = self.run_main(["approval", "7"], {"ACTION": "synchronize", "SENDER": "mallory"})
        self.assertEqual(status, 0)
        self.assertEqual(calls, [("DELETE", f"{ISSUE}/labels/ci%3Aapproved"), ("POST", f"{ISSUE}/comments")])
        self.assertIn("pending again", comments[0])

    def test_push_without_the_label_posts_nothing(self) -> None:
        status, calls, comments, _ = self.run_main(
            ["approval", "7"], {"ACTION": "synchronize", "SENDER": "Alice"}, labelled=False
        )
        self.assertEqual((status, len(calls), comments), (0, 1, []))

    def test_label_from_someone_else_is_removed(self) -> None:
        status, calls, comments, _ = self.run_main(
            ["approval", "7"], {"ACTION": "labeled", "LABEL": "ci:approved", "SENDER": "mallory"}
        )
        self.assertEqual((status, len(calls)), (0, 2))
        self.assertIn("@mallory", comments[0])

    def test_label_from_a_maintainer_stays(self) -> None:
        status, calls, _, _ = self.run_main(
            ["approval", "7"], {"ACTION": "labeled", "LABEL": "ci:approved", "SENDER": "BOB"}
        )
        self.assertEqual((status, calls), (0, []))

    def test_bad_arguments_fail(self) -> None:
        for arguments in ([], ["approval"], ["approval", "07"], ["approval", "x"], ["run"]):
            with self.subTest(arguments):
                self.assertEqual(self.run_main(arguments, {})[0], 1)

    def test_maintainers_md_matches_the_codeowners_list(self) -> None:
        text = (ROOT / "MAINTAINERS.md").read_text(encoding="utf-8")
        listed = {login.lower() for login in re.findall(r"\[@([A-Za-z0-9-]+)\]", text)}
        codeowners = ci_gate.CODEOWNERS.read_text(encoding="utf-8")
        self.assertEqual(listed, {login.lower() for login in ci_gate.owners(codeowners)})
        self.assertEqual(listed, {"electrosenpai", "matthieumention", "neorty", "bridgenzo"})

    def test_configuration_paths_belong_to_jb_alone(self) -> None:
        rules = {}
        for line in ci_gate.CODEOWNERS.read_text(encoding="utf-8").splitlines():
            fields = line.split("#", 1)[0].split()
            if fields:
                rules[fields[0]] = fields[1:]
        for path in ("/.github/", "/.agents/", "/.claude/"):
            with self.subTest(path):
                self.assertEqual(rules.get(path), ["@electrosenpai"])


WORKFLOWS = {path.name: path.read_text(encoding="utf-8") for path in (ROOT / ".github/workflows").glob("*.yml")}


def jobs(name: str) -> dict[str, str]:
    """The text of each job of a workflow, under its name."""
    parts = re.split(r"^  ([\w-]+):\n", WORKFLOWS[name].split("\njobs:\n")[1], flags=re.MULTILINE)
    return dict(zip(parts[1::2], parts[2::2]))


def needs(job: str) -> set[str]:
    return set(re.findall(r"[\w-]+", re.search(r"^    needs: \[(.*)\]$", job, re.MULTILINE)[1]))


class WorkflowTests(unittest.TestCase):
    """The rules of decision 0004 that a workflow file can break."""

    called = {name: job.rsplit("/", 1)[1].strip() for name, job in jobs("version.yml").items()
              if "    uses: ./.github/workflows/" in job}

    def test_a_version_waits_for_every_test_workflow(self) -> None:
        gated = {name for name, text in WORKFLOWS.items() if "uses: ./.github/workflows/ci-gate.yml" in text}
        self.assertEqual(set(self.called.values()), gated)
        self.assertEqual(set(self.called), needs(jobs("version.yml")["every-workflow"]))

    def test_a_skipped_job_is_seen(self) -> None:
        names = set(jobs("checks.yml"))
        self.assertEqual(needs(jobs("checks.yml")["every-job"]), names - {"every-job"})

    def test_nothing_runs_on_an_ordinary_push(self) -> None:
        for name, text in WORKFLOWS.items():
            with self.subTest(name):
                events = text.split("\non:\n")[1].split("\npermissions:")[0]
                if "\n  push:" in "\n" + events:
                    self.assertIn("tags: ['v*']", events)
                    self.assertNotIn("branches", events)

    def test_a_pull_request_waits_for_the_gate(self) -> None:
        for name, text in WORKFLOWS.items():
            if "\n  pull_request:" in text:
                with self.subTest(name):
                    self.assertIn("\n  pull_request:\n    types: [labeled]\n", text)
                    for job, body in jobs(name).items():
                        self.assertTrue(job == "gate" or "gate" in re.search(r"^    needs: (.*)$", body, re.M)[1], job)

    def test_every_action_is_pinned_and_every_runner_is_hosted(self) -> None:
        for name, text in WORKFLOWS.items():
            self.assertNotIn("self-hosted", text, name)
            for action in re.findall(r"uses: (\S+)", text):
                self.assertRegex(action, r"^\./|@[0-9a-f]{40}$", name)


if __name__ == "__main__":
    unittest.main()
