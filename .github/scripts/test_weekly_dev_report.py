#!/usr/bin/env python3
"""Unit and regression tests for weekly-dev-report.py (stdlib unittest)."""

from __future__ import annotations

import datetime as dt
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT_PATH = Path(__file__).with_name("weekly-dev-report.py")
spec = importlib.util.spec_from_file_location("weekly_dev_report", SCRIPT_PATH)
assert spec is not None and spec.loader is not None
wdr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wdr)


class WeeklyDevReportTests(unittest.TestCase):
    def test_no_mention_neutralizes_handles_but_keeps_emails(self) -> None:
        raw = "Credit @alice and (@org/team); contact user@noaa.gov"
        self.assertEqual(
            wdr.no_mention(raw),
            "Credit @\u200balice and (@\u200borg/team); contact user@noaa.gov",
        )

    def test_truncate_drops_details_before_line_cut(self) -> None:
        md = (
            "## Header\nBody line\n<details>\n<summary>NEWS</summary>\n"
            + ("+ news entry\n" * 400)
            + "</details>\n_Footnote_\n"
        )
        out = wdr.truncate_comment_markdown(md, max_len=300)
        self.assertLessEqual(len(out), 300)
        self.assertNotIn("<details>", out)
        self.assertNotIn("</details>", out)
        self.assertIn("NEWS.md additions omitted", out)

        long_body = "\n".join(f"- item {i}: description text" for i in range(400))
        out2 = wdr.truncate_comment_markdown(long_body, max_len=450)
        self.assertLessEqual(len(out2), 450)
        self.assertIn("Report truncated to fit GitHub's comment size limit", out2)

    def test_scheduled_window_anchors_to_sunday_10utc(self) -> None:
        # Delayed Sunday cron starting at 10:42:19Z still anchors to last Sunday 10:00:00Z.
        now_utc = dt.datetime(2026, 12, 6, 10, 42, 19, tzinfo=dt.timezone.utc)
        label, ts, _ = wdr.parse_since_window("", now_utc, scheduled=True)
        self.assertEqual(label, "2026-11-29")
        self.assertEqual(ts, "2026-11-29T10:00:00Z")

        # Manual run uses exact now - 7 days.
        _, manual_ts, _ = wdr.parse_since_window("", now_utc, scheduled=False)
        self.assertEqual(manual_ts, "2026-11-29T10:42:19Z")

    def test_first_parent_base_includes_merged_pr_with_older_commits(self) -> None:
        """Regression test for Review #1: PR commits older than `since` merged after `since`."""
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)

            def git(*args: str, date: str | None = None) -> str:
                env = os.environ.copy()
                env["GIT_AUTHOR_NAME"] = "Test"
                env["GIT_AUTHOR_EMAIL"] = "test@example.org"
                env["GIT_COMMITTER_NAME"] = "Test"
                env["GIT_COMMITTER_EMAIL"] = "test@example.org"
                if date:
                    env["GIT_AUTHOR_DATE"] = date
                    env["GIT_COMMITTER_DATE"] = date
                return subprocess.run(
                    ["git", *args],
                    cwd=repo,
                    env=env,
                    capture_output=True,
                    text=True,
                    check=True,
                ).stdout.strip()

            git("init", "-b", "dev")
            (repo / "R").mkdir()
            (repo / "R" / "base.R").write_text("x <- 1\n", encoding="utf-8")
            git("add", ".")
            git("commit", "-m", "Base on dev", date="2026-12-01T00:00:00Z")
            dev_base = git("rev-parse", "HEAD")

            # Side branch commit authored BEFORE the report window starts (Dec 3),
            # while another commit lands on dev BEFORE the window too (Dec 2).
            git("checkout", "-b", "feature")
            (repo / "R" / "feature.R").write_text("f <- function() 42\n", encoding="utf-8")
            git("add", ".")
            git("commit", "-m", "Feature work before window", date="2026-12-02T12:00:00Z")

            git("checkout", "dev")
            (repo / "R" / "base.R").write_text("x <- 2\n", encoding="utf-8")
            git("add", ".")
            git("commit", "-m", "Earlier dev commit", date="2026-12-02T06:00:00Z")
            expected_fp_base = git("rev-parse", "HEAD")
            self.assertNotEqual(dev_base, expected_fp_base)

            # Merge feature into dev INSIDE the report window (since = 2026-12-03T00:00:00Z).
            git("merge", "--no-ff", "feature", "-m", "Merge PR", date="2026-12-04T00:00:00Z")
            git("update-ref", "refs/remotes/origin/dev", "HEAD")

            old_cwd = os.getcwd()
            try:
                os.chdir(repo)
                metrics = wdr.collect_branch_metrics("dev", "2026-12-03T00:00:00Z", {"gh-pages"})
                self.assertEqual(metrics["primary"]["base_sha"], expected_fp_base)
                r_paths = [rf["path"] for rf in metrics["primary"]["diff"]["r_files"]]
                self.assertIn("R/feature.R", r_paths)

                with self.assertRaises(SystemExit) as ctx:
                    wdr.collect_branch_metrics("does-not-exist", "2026-12-03T00:00:00Z", set())
                self.assertIn("not found among remote branches", str(ctx.exception))
            finally:
                os.chdir(old_cwd)

    def test_api_unavailable_renders_notice_not_no_activity(self) -> None:
        git_stub = {
            "primary_branch": "dev",
            "primary": {
                "name": "dev",
                "head_short": "abcdef1",
                "base_short": "1234567",
                "commits_in_period": 0,
                "non_merge_in_period": 0,
                "first_parent_commits": 0,
                "diff": {
                    "categories": {},
                    "r_files": [],
                    "binary_files": [],
                    "total_files": 0,
                    "total_text_files": 0,
                    "total_add": 0,
                    "total_del": 0,
                    "excl_renv_add": 0,
                    "excl_renv_del": 0,
                    "news_added_lines": [],
                },
            },
            "active_branches": [],
            "excluded_branches": ["gh-pages"],
            "total_unique_commits": 0,
            "total_unique_non_merge": 0,
        }
        gh_err = {
            "error": "connection refused",
            "issues_opened": [],
            "issues_closed": [],
            "issues_open_from_period": [],
            "prs_opened": [],
            "prs_closed": [],
            "prs_merged": [],
            "all_open_prs": [],
        }
        md = wdr.render_markdown(
            "owner/repo", "2026-11-28", "2026-11-28T10:00:00Z", "2026-12-05", git_stub, gh_err
        )
        self.assertIn("GitHub API unavailable (connection refused)", md)
        self.assertNotIn("No pull request activity", md)
        self.assertNotIn("No issue activity", md)
        self.assertNotIn("No new commits, issues, or pull requests recorded", md)

    def test_quiet_week_still_lists_older_open_prs(self) -> None:
        """Copilot review on #207: a quiet week must not drop the open PRs' titles."""
        diff = {
            "categories": {}, "r_files": [], "binary_files": [], "total_files": 0,
            "total_text_files": 0, "total_add": 0, "total_del": 0,
            "excl_renv_add": 0, "excl_renv_del": 0, "news_added_lines": [],
        }
        git_stub = {
            "primary_branch": "dev",
            "primary": {
                "name": "dev", "head_short": "abcdef1", "base_short": "abcdef1",
                "commits_in_period": 0, "non_merge_in_period": 0,
                "first_parent_commits": 0, "diff": diff,
            },
            "active_branches": [], "excluded_branches": ["gh-pages"],
            "total_unique_commits": 0, "total_unique_non_merge": 0,
        }
        empty = {
            "issues_opened": [], "issues_closed": [], "issues_open_from_period": [],
            "prs_opened": [], "prs_closed": [], "prs_merged": [],
        }
        open_pr = {
            "number": 42, "title": "Older in-flight work by @alice",
            "url": "https://github.com/owner/repo/pull/42",
            "created_date": "2026-10-01", "base": "dev",
        }
        md = wdr.render_markdown(
            "owner/repo", "2026-11-28", "2026-11-28T10:00:00Z", "2026-12-05",
            git_stub, {**empty, "all_open_prs": [open_pr]},
        )
        self.assertIn("**Currently Open (1)**", md)
        self.assertIn("[#42](https://github.com/owner/repo/pull/42)", md)
        self.assertIn("Older in-flight work by @\u200balice", md)
        self.assertNotIn("No new commits, issues, or pull requests recorded", md)

        # With no open PRs either, the quiet-week shortcut still applies.
        md_quiet = wdr.render_markdown(
            "owner/repo", "2026-11-28", "2026-11-28T10:00:00Z", "2026-12-05",
            git_stub, {**empty, "all_open_prs": []},
        )
        self.assertIn("No new commits, issues, or pull requests recorded", md_quiet)
        self.assertNotIn("Currently Open", md_quiet)


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    unittest.main()
