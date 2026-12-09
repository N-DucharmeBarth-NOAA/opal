#!/usr/bin/env python3
"""Generate a periodic development report across all branches and post it to a
rolling GitHub Discussion.

Uses only the Python standard library so it can run directly in GitHub Actions
with the built-in GITHUB_TOKEN and no external secrets or packages.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any


def run_git(args: list[str], check: bool = True) -> str:
    proc = subprocess.run(
        ["git", *args],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=check,
    )
    return proc.stdout.strip()


def detect_repo() -> str:
    env_repo = os.environ.get("GITHUB_REPOSITORY", "").strip()
    if env_repo:
        return env_repo
    url = run_git(["remote", "get-url", "origin"], check=False)
    m = re.search(r"github\.com[:/]([^/]+/[^/.]+?)(?:\.git)?$", url)
    if not m:
        raise RuntimeError(f"Could not determine GitHub repository from origin URL: {url!r}")
    return m.group(1)


def no_mention(text: str) -> str:
    """Insert a zero-width space after '@' before handles to prevent notifications."""
    return re.sub(r"(?<![A-Za-z0-9])@(?=[A-Za-z0-9])", "@\u200b", text)


def most_recent_sunday_10utc(now_utc: dt.datetime) -> dt.datetime:
    """Return the most recent Sunday 10:00:00 UTC at or before `now_utc`."""
    days_since_sunday = (now_utc.weekday() + 1) % 7
    anchor = (now_utc - dt.timedelta(days=days_since_sunday)).replace(
        hour=10, minute=0, second=0, microsecond=0
    )
    if anchor > now_utc:
        anchor -= dt.timedelta(days=7)
    return anchor


def parse_since_window(
    since_arg: str | None, now_utc: dt.datetime, scheduled: bool = False
) -> tuple[str, str, dt.datetime]:
    """Return (display_date, git_iso_timestamp, utc_datetime).

    - Explicit YYYY-MM-DD starts at 00:00:00Z on that date.
    - Explicit ISO-8601 timestamp uses that exact UTC instant.
    - Omitted/blank with `scheduled=True` anchors to `most_recent_sunday_10utc - 7 days`
      so GitHub Actions cron queue delays do not drift consecutive weekly windows.
    - Omitted/blank on manual runs defaults to `now_utc - 7 days`.
    """
    if since_arg and since_arg.strip():
        s = since_arg.strip()
        if re.fullmatch(r"\d{4}-\d{2}-\d{2}", s):
            try:
                d = dt.date.fromisoformat(s)
            except ValueError as exc:
                raise SystemExit(f"Invalid --since date {s!r}; expected YYYY-MM-DD.") from exc
            since_dt = dt.datetime(d.year, d.month, d.day, tzinfo=dt.timezone.utc)
            return d.isoformat(), since_dt.strftime("%Y-%m-%dT%H:%M:%SZ"), since_dt
        try:
            parsed = dt.datetime.fromisoformat(s.replace("Z", "+00:00"))
        except ValueError as exc:
            raise SystemExit(
                f"Invalid --since value {s!r}; expected YYYY-MM-DD or ISO-8601 timestamp."
            ) from exc
        if parsed.tzinfo is None:
            parsed = parsed.replace(tzinfo=dt.timezone.utc)
        else:
            parsed = parsed.astimezone(dt.timezone.utc)
        return parsed.date().isoformat(), parsed.strftime("%Y-%m-%dT%H:%M:%SZ"), parsed

    if scheduled:
        since_dt = most_recent_sunday_10utc(now_utc) - dt.timedelta(days=7)
    else:
        since_dt = (now_utc - dt.timedelta(days=7)).replace(microsecond=0)
    return since_dt.date().isoformat(), since_dt.strftime("%Y-%m-%dT%H:%M:%SZ"), since_dt


def classify_path(path: str) -> str:
    if path == "renv.lock" or path.startswith("renv/"):
        return "renv / Lockfile"
    if path.startswith("R/"):
        return "R source (R/)"
    if path.startswith("tests/"):
        return "Tests (tests/)"
    if (
        path.startswith("man/")
        or path.startswith("vignettes/")
        or path in {"NEWS.md", "_pkgdown.yml"}
        or path.startswith("README")
    ):
        return "Docs, man & vignettes"
    if path.startswith(".github/"):
        return "CI & GitHub config (.github/)"
    if path.startswith("dev/") or path.startswith("data-raw/"):
        return "Dev & data-raw scripts"
    if path in {"DESCRIPTION", "NAMESPACE"}:
        return "Package metadata"
    return "Other"


def list_remote_branches(exclude: set[str]) -> list[tuple[str, str]]:
    """Return [(branch_name, full_ref)] for all origin branches not in exclude."""
    raw = run_git(
        [
            "for-each-ref",
            "--sort=-committerdate",
            "--format=%(refname)\t%(refname:short)",
            "refs/remotes/origin",
        ],
        check=False,
    )
    branches: list[tuple[str, str]] = []
    for line in raw.splitlines():
        parts = line.split("\t", 1)
        if len(parts) != 2:
            continue
        full_ref, short_ref = parts
        if full_ref == "refs/remotes/origin/HEAD" or not short_ref.startswith("origin/"):
            continue
        name = short_ref[len("origin/") :]
        if name in exclude:
            continue
        branches.append((name, full_ref))
    return branches


def compute_diff_stats(base_sha: str | None, head_sha: str) -> dict[str, Any]:
    empty_tree = "4b825dc642cb6eb9a060e54bf8d69288fbee4904"
    diff_args = [base_sha or empty_tree, head_sha]

    numstat_raw = run_git(["diff", "--numstat", *diff_args, "--"], check=False)
    categories: dict[str, dict[str, int]] = {}
    r_files: list[dict[str, Any]] = []
    binary_files: list[str] = []
    total_text_files = 0
    total_add = 0
    total_del = 0
    excl_renv_add = 0
    excl_renv_del = 0

    for line in numstat_raw.splitlines():
        parts = line.split("\t", 2)
        if len(parts) != 3:
            continue
        add_s, del_s, path = parts
        if add_s == "-" or del_s == "-":
            binary_files.append(path)
            continue
        add_n, del_n = int(add_s), int(del_s)
        total_text_files += 1
        total_add += add_n
        total_del += del_n
        cat = classify_path(path)
        if cat != "renv / Lockfile":
            excl_renv_add += add_n
            excl_renv_del += del_n
        entry = categories.setdefault(cat, {"files": 0, "add": 0, "del": 0})
        entry["files"] += 1
        entry["add"] += add_n
        entry["del"] += del_n
        if path.startswith("R/"):
            r_files.append({"path": path, "add": add_n, "del": del_n, "churn": add_n + del_n})

    r_files.sort(key=lambda x: (-x["churn"], x["path"]))

    news_diff = run_git(["diff", "--unified=0", *diff_args, "--", "NEWS.md"], check=False)
    news_added_lines: list[str] = []
    for line in news_diff.splitlines():
        if line.startswith(("+++", "@@", "diff ", "index ")):
            continue
        if line.startswith("+"):
            news_added_lines.append(line[1:])

    return {
        "categories": categories,
        "r_files": r_files,
        "binary_files": binary_files,
        "total_files": total_text_files + len(binary_files),
        "total_text_files": total_text_files,
        "total_add": total_add,
        "total_del": total_del,
        "excl_renv_add": excl_renv_add,
        "excl_renv_del": excl_renv_del,
        "news_added_lines": news_added_lines,
    }


def collect_branch_metrics(
    primary_branch: str, since_ts: str, exclude_branches: set[str]
) -> dict[str, Any]:
    all_branches = list_remote_branches(exclude_branches)
    if not all_branches:
        raise SystemExit("No remote branches found under refs/remotes/origin.")

    branch_map = dict(all_branches)
    if primary_branch not in branch_map:
        raise SystemExit(
            f"Primary branch {primary_branch!r} not found among remote branches: "
            + ", ".join(sorted(branch_map))
        )
    primary_ref = branch_map[primary_branch]

    # Deduplicated commit counts across all non-excluded remote branches.
    all_refs = [ref for _, ref in all_branches]
    total_unique_commits = int(
        run_git(["rev-list", "--count", f"--since={since_ts}", *all_refs, "--"]) or "0"
    )
    total_unique_non_merge = int(
        run_git(["rev-list", "--no-merges", "--count", f"--since={since_ts}", *all_refs, "--"])
        or "0"
    )

    active_branches: list[dict[str, Any]] = []
    primary_report: dict[str, Any] | None = None

    for name, ref in all_branches:
        commits_in_period = int(
            run_git(["rev-list", "--count", f"--since={since_ts}", ref, "--"]) or "0"
        )
        if commits_in_period == 0 and name != primary_branch:
            continue

        head_sha = run_git(["rev-parse", ref])
        head_short = head_sha[:7]
        non_merge_in_period = int(
            run_git(["rev-list", "--no-merges", "--count", f"--since={since_ts}", ref, "--"])
            or "0"
        )
        latest_raw = run_git(
            ["log", "-n", "1", "--date=short", "--format=%ad\t%s", ref, "--"], check=False
        )
        latest_date, latest_subject = (latest_raw.split("\t", 1) + [""])[:2]

        if name == primary_branch:
            base_sha = (
                run_git(
                    ["rev-list", "--first-parent", "-n", "1", f"--before={since_ts}", ref, "--"],
                    check=False,
                )
                or None
            )
            first_parent_range = f"{base_sha}..{head_sha}" if base_sha else head_sha
            first_parent_commits = int(
                run_git(["rev-list", "--first-parent", "--count", first_parent_range, "--"]) or "0"
            )
            diff = compute_diff_stats(base_sha, head_sha)
            unmerged_commits = 0
            status = "primary"
        else:
            unmerged_commits = int(
                run_git(["rev-list", "--count", f"{primary_ref}..{ref}", "--"]) or "0"
            )
            unmerged_in_period = int(
                run_git(
                    ["rev-list", "--count", f"--since={since_ts}", f"{primary_ref}..{ref}", "--"]
                )
                or "0"
            )
            if unmerged_commits == 0:
                base_sha = head_sha
                diff = compute_diff_stats(head_sha, head_sha)
                status = f"merged into {primary_branch}"
            else:
                mb = run_git(["merge-base", primary_ref, ref], check=False) or None
                before_base = (
                    run_git(
                        [
                            "rev-list",
                            "--first-parent",
                            "-n",
                            "1",
                            f"--before={since_ts}",
                            ref,
                            "--",
                        ],
                        check=False,
                    )
                    or None
                )
                if mb and before_base:
                    is_anc = (
                        subprocess.run(
                            ["git", "merge-base", "--is-ancestor", mb, before_base]
                        ).returncode
                        == 0
                    )
                    base_sha = before_base if is_anc else mb
                else:
                    base_sha = before_base or mb
                diff = compute_diff_stats(base_sha, head_sha)
                status = f"{unmerged_in_period} unmerged in period ({unmerged_commits} ahead of {primary_branch})"
            first_parent_commits = 0

        entry = {
            "name": name,
            "ref": ref,
            "head_sha": head_sha,
            "head_short": head_short,
            "base_sha": base_sha,
            "base_short": base_sha[:7] if base_sha else None,
            "commits_in_period": commits_in_period,
            "non_merge_in_period": non_merge_in_period,
            "first_parent_commits": first_parent_commits,
            "unmerged_commits": unmerged_commits,
            "latest_date": latest_date,
            "latest_subject": latest_subject,
            "status": status,
            "diff": diff,
        }
        if name == primary_branch:
            primary_report = entry
        if commits_in_period > 0:
            active_branches.append(entry)

    active_branches.sort(
        key=lambda b: (0 if b["name"] == primary_branch else 1, -b["commits_in_period"], b["name"])
    )

    assert primary_report is not None
    return {
        "primary_branch": primary_branch,
        "primary": primary_report,
        "active_branches": active_branches,
        "total_remote_branches": len(all_branches),
        "excluded_branches": sorted(exclude_branches),
        "total_unique_commits": total_unique_commits,
        "total_unique_non_merge": total_unique_non_merge,
    }


def github_get_json(url: str, token: str | None) -> Any:
    api_base = os.environ.get("GITHUB_API_URL", "https://api.github.com").rstrip("/")
    if url.startswith("https://api.github.com"):
        url = api_base + url[len("https://api.github.com") :]
    headers = {
        "User-Agent": "opal-weekly-dev-report",
        "Accept": "application/vnd.github+json",
    }
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))


def github_graphql(query: str, variables: dict[str, Any], token: str) -> dict[str, Any]:
    graphql_url = os.environ.get("GITHUB_GRAPHQL_URL", "https://api.github.com/graphql")
    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    req = urllib.request.Request(
        graphql_url,
        data=payload,
        headers={
            "User-Agent": "opal-weekly-dev-report",
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/json",
        },
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    if data.get("errors"):
        raise RuntimeError(f"GitHub GraphQL error: {data['errors']}")
    return data["data"]


def parse_gh_timestamp(ts: str | None) -> dt.datetime | None:
    if not ts:
        return None
    return dt.datetime.fromisoformat(ts.replace("Z", "+00:00"))


def collect_github_activity(repo: str, since_dt: dt.datetime, token: str | None) -> dict[str, Any]:
    since_param = since_dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    items: list[dict[str, Any]] = []
    page = 1
    while True:
        query = urllib.parse.urlencode(
            {"state": "all", "since": since_param, "per_page": 100, "page": page}
        )
        url = f"https://api.github.com/repos/{repo}/issues?{query}"
        batch = github_get_json(url, token)
        if not batch:
            break
        items.extend(batch)
        if len(batch) < 100:
            break
        page += 1

    issues_opened: list[dict[str, Any]] = []
    issues_closed: list[dict[str, Any]] = []
    issues_open_from_period: list[dict[str, Any]] = []
    prs_opened: list[dict[str, Any]] = []
    prs_closed: list[dict[str, Any]] = []
    prs_merged: list[dict[str, Any]] = []

    for item in items:
        created = parse_gh_timestamp(item.get("created_at"))
        closed = parse_gh_timestamp(item.get("closed_at"))
        is_pr = "pull_request" in item
        merged_at = (
            parse_gh_timestamp(item.get("pull_request", {}).get("merged_at"))
            if is_pr
            else None
        )

        opened_in_period = created is not None and created >= since_dt
        closed_in_period = closed is not None and closed >= since_dt
        merged_in_period = merged_at is not None and merged_at >= since_dt

        if not (opened_in_period or closed_in_period or merged_in_period):
            continue

        record = {
            "number": item["number"],
            "title": item["title"],
            "state": item["state"],
            "url": item["html_url"],
            "created_date": created.strftime("%Y-%m-%d") if created else "",
            "closed_date": closed.strftime("%Y-%m-%d") if closed else "",
            "merged": merged_at is not None,
        }

        if is_pr:
            if opened_in_period:
                prs_opened.append(record)
            if closed_in_period:
                prs_closed.append(record)
            if merged_in_period:
                prs_merged.append(record)
        else:
            if opened_in_period:
                issues_opened.append(record)
            if closed_in_period:
                issues_closed.append(record)
            if item["state"] == "open":
                issues_open_from_period.append(record)

    # Fetch all currently open PRs across the repository (including older in-flight PRs).
    all_open_prs: list[dict[str, Any]] = []
    pr_page = 1
    while True:
        pr_query = urllib.parse.urlencode({"state": "open", "per_page": 100, "page": pr_page})
        pr_url = f"https://api.github.com/repos/{repo}/pulls?{pr_query}"
        pr_batch = github_get_json(pr_url, token)
        if not pr_batch:
            break
        for pr_item in pr_batch:
            created = parse_gh_timestamp(pr_item.get("created_at"))
            all_open_prs.append(
                {
                    "number": pr_item["number"],
                    "title": pr_item["title"],
                    "url": pr_item["html_url"],
                    "created_date": created.strftime("%Y-%m-%d") if created else "",
                    "base": pr_item.get("base", {}).get("ref", ""),
                }
            )
        if len(pr_batch) < 100:
            break
        pr_page += 1

    return {
        "error": None,
        "issues_opened": issues_opened,
        "issues_closed": issues_closed,
        "issues_open_from_period": issues_open_from_period,
        "prs_opened": prs_opened,
        "prs_closed": prs_closed,
        "prs_merged": prs_merged,
        "all_open_prs": all_open_prs,
    }


CATEGORY_ORDER = [
    "R source (R/)",
    "Tests (tests/)",
    "Docs, man & vignettes",
    "Dev & data-raw scripts",
    "CI & GitHub config (.github/)",
    "Package metadata",
    "Other",
    "renv / Lockfile",
]


def render_markdown(
    repo: str,
    since_label: str,
    since_ts: str,
    report_date: str,
    git_data: dict[str, Any],
    gh_data: dict[str, Any],
) -> str:
    primary_name = git_data["primary_branch"]
    primary = git_data["primary"]
    pdiff = primary["diff"]
    gh_error = gh_data.get("error")
    compare_url = (
        f"https://github.com/{repo}/compare/{primary['base_short']}...{primary['head_short']}"
        if primary["base_short"]
        else f"https://github.com/{repo}/tree/{primary_name}"
    )

    lines: list[str] = []
    lines.append(f"## Development Report ({since_label} to {report_date})")
    lines.append("")
    excluded_note = (
        f"excluding `{', '.join(git_data['excluded_branches'])}`; "
        if git_data["excluded_branches"]
        else ""
    )
    lines.append(
        f"**Scope:** Remote branches on `origin` ({excluded_note}fork-only branches appear under "
        f"Pull Requests) since `{since_ts}` · Primary branch `{primary_name}` "
        f"([`{primary['base_short'] or 'start'}..{primary['head_short']}`]({compare_url}))"
    )
    lines.append("")

    # Executive summary
    lines.append("### Executive Summary")
    lines.append("")
    lines.append("| Metric | Count | Notes |")
    lines.append("| --- | ---: | --- |")
    lines.append(
        f"| **Unique commits (all branches)** | **{git_data['total_unique_commits']}** "
        f"| {git_data['total_unique_non_merge']} non-merge across {len(git_data['active_branches'])} active branch(es) |"
    )
    lines.append(
        f"| **Commits on `{primary_name}`** | **{primary['commits_in_period']}** "
        f"| {primary['non_merge_in_period']} non-merge, {primary['first_parent_commits']} first-parent |"
    )
    lines.append(
        f"| **Files changed (`{primary_name}`)** | **{pdiff['total_files']}** "
        f"| {pdiff['total_text_files']} text + {len(pdiff['binary_files'])} binary |"
    )
    net_all = pdiff["total_add"] - pdiff["total_del"]
    net_ex = pdiff["excl_renv_add"] - pdiff["excl_renv_del"]
    lines.append(
        f"| **Lines added / deleted (`{primary_name}`, all)** | **+{pdiff['total_add']:,} / -{pdiff['total_del']:,}** "
        f"| Net {net_all:+,} |"
    )
    lines.append(
        f"| **Lines added / deleted (`{primary_name}`, excl. `renv`)** | **+{pdiff['excl_renv_add']:,} / -{pdiff['excl_renv_del']:,}** "
        f"| Net {net_ex:+,} |"
    )
    if gh_error:
        lines.append("| **Issues opened / closed** | **—** | GitHub API unavailable |")
        lines.append("| **PRs opened / merged (closed)** | **—** | GitHub API unavailable |")
    else:
        lines.append(
            f"| **Issues opened / closed** | **{len(gh_data['issues_opened'])} / {len(gh_data['issues_closed'])}** "
            f"| {len(gh_data['issues_open_from_period'])} opened in period still open |"
        )
        lines.append(
            f"| **PRs opened / merged (closed)** | **{len(gh_data['prs_opened'])} / {len(gh_data['prs_merged'])} ({len(gh_data['prs_closed'])})** "
            f"| {len(gh_data['all_open_prs'])} total currently open in repo |"
        )
    lines.append("")

    footnote = (
        "_Note: Commit counts and branch windows use Git committer timestamps (UTC), "
        "so rebased or amended commits appear in the period they were rewritten._"
    )

    if (
        not gh_error
        and git_data["total_unique_commits"] == 0
        and not gh_data["issues_opened"]
        and not gh_data["issues_closed"]
        and not gh_data["prs_opened"]
        and not gh_data["prs_closed"]
        and not gh_data["all_open_prs"]
    ):
        lines.append(f"No new commits, issues, or pull requests recorded since `{since_ts}`.")
        lines.append("")
        lines.append(footnote)
        return "\n".join(lines) + "\n"

    # Active branches table
    lines.append("### Active Branches")
    lines.append("")
    if git_data["active_branches"]:
        lines.append("| Branch | Commits | Files | Lines (excl. `renv`) | Status | Latest Commit |")
        lines.append("| --- | ---: | ---: | ---: | --- | --- |")
        for b in git_data["active_branches"]:
            bd = b["diff"]
            b_url = f"https://github.com/{repo}/tree/{urllib.parse.quote(b['name'], safe='/')}"
            lines_cell = (
                f"+{bd['excl_renv_add']:,} / -{bd['excl_renv_del']:,}"
                if bd["total_files"] > 0
                else "—"
            )
            subj = no_mention(b["latest_subject"]).replace("|", "\\|")
            if len(subj) > 70:
                subj = subj[:67] + "..."
            lines.append(
                f"| [`{b['name']}`]({b_url}) | {b['commits_in_period']} | {bd['total_files']} "
                f"| {lines_cell} | {b['status']} | {b['latest_date']}: {subj} |"
            )
    else:
        lines.append("_No branches had new commits in this period._")
    lines.append("")

    # Code diff breakdown for primary branch
    if pdiff["total_files"] > 0:
        lines.append(f"### Code Diff by Category (`{primary_name}`)")
        lines.append("")
        lines.append("| Category | Files | Added | Deleted | Net |")
        lines.append("| --- | ---: | ---: | ---: | ---: |")
        for cat in CATEGORY_ORDER:
            info = pdiff["categories"].get(cat)
            if not info:
                continue
            net = info["add"] - info["del"]
            lines.append(
                f"| {cat} | {info['files']} | +{info['add']:,} | -{info['del']:,} | {net:+,} |"
            )
        if pdiff["binary_files"]:
            lines.append(
                f"| Binary files (`.rds`, etc.) | {len(pdiff['binary_files'])} | — | — | — |"
            )
        lines.append("")

    if pdiff["r_files"]:
        lines.append(f"#### R Source Changes (`{primary_name}` — `R/`)")
        lines.append("")
        for rf in pdiff["r_files"][:15]:
            lines.append(f"- `{rf['path']}`: **+{rf['add']:,} / -{rf['del']:,}**")
        if len(pdiff["r_files"]) > 15:
            lines.append(f"- *…and {len(pdiff['r_files']) - 15} more `R/` files*")
        lines.append("")

    # Unmerged work on other branches
    other_unmerged = [
        b
        for b in git_data["active_branches"]
        if b["name"] != primary_name and b["unmerged_commits"] > 0 and b["diff"]["total_files"] > 0
    ]
    if other_unmerged:
        lines.append("### Unmerged Work on Other Branches")
        lines.append("")
        for b in other_unmerged:
            bd = b["diff"]
            c_url = (
                f"https://github.com/{repo}/compare/{b['base_short']}...{b['head_short']}"
                if b["base_short"]
                else f"https://github.com/{repo}/tree/{urllib.parse.quote(b['name'], safe='/')}"
            )
            lines.append(
                f"#### `{b['name']}` ([`{b['base_short'] or 'start'}..{b['head_short']}`]({c_url}))"
            )
            lines.append(
                f"- {b['commits_in_period']} commit(s) in period ({b['status']}); "
                f"{bd['total_files']} files, **+{bd['excl_renv_add']:,} / -{bd['excl_renv_del']:,}** (excl. `renv`)"
            )
            for rf in bd["r_files"][:8]:
                lines.append(f"  - `{rf['path']}`: +{rf['add']:,} / -{rf['del']:,}")
            lines.append("")

    # Pull Requests & Issues
    if gh_error:
        lines.append("### Pull Requests & Issues")
        lines.append("")
        lines.append(
            f"_GitHub API unavailable ({no_mention(gh_error)}); pull requests and issues not reported._"
        )
        lines.append("")
    else:
        lines.append("### Pull Requests (All Branches)")
        lines.append("")
        if gh_data["prs_merged"]:
            lines.append(f"**Merged ({len(gh_data['prs_merged'])})**")
            for pr in gh_data["prs_merged"]:
                lines.append(
                    f"- [#{pr['number']}]({pr['url']}) ({pr['closed_date']}): {no_mention(pr['title'])}"
                )
            lines.append("")
        closed_unmerged = [pr for pr in gh_data["prs_closed"] if not pr["merged"]]
        if closed_unmerged:
            lines.append(f"**Closed Without Merging ({len(closed_unmerged)})**")
            for pr in closed_unmerged:
                lines.append(
                    f"- [#{pr['number']}]({pr['url']}) ({pr['closed_date']}): {no_mention(pr['title'])}"
                )
            lines.append("")
        if gh_data["all_open_prs"]:
            lines.append(f"**Currently Open ({len(gh_data['all_open_prs'])})**")
            for pr in gh_data["all_open_prs"]:
                base_note = f" → `{pr['base']}`" if pr.get("base") else ""
                lines.append(
                    f"- [#{pr['number']}]({pr['url']}) (opened {pr['created_date']}{base_note}): {no_mention(pr['title'])}"
                )
            lines.append("")
        if not (gh_data["prs_merged"] or closed_unmerged or gh_data["all_open_prs"]):
            lines.append("_No pull request activity in this period._")
            lines.append("")

        lines.append("### Issues")
        lines.append("")
        if gh_data["issues_closed"]:
            lines.append(f"**Closed ({len(gh_data['issues_closed'])})**")
            for iss in gh_data["issues_closed"]:
                lines.append(
                    f"- [#{iss['number']}]({iss['url']}) ({iss['closed_date']}): {no_mention(iss['title'])}"
                )
            lines.append("")
        if gh_data["issues_open_from_period"]:
            lines.append(
                f"**Opened in Period & Still Open ({len(gh_data['issues_open_from_period'])})**"
            )
            for iss in gh_data["issues_open_from_period"]:
                lines.append(
                    f"- [#{iss['number']}]({iss['url']}) (opened {iss['created_date']}): {no_mention(iss['title'])}"
                )
            lines.append("")
        if not (gh_data["issues_closed"] or gh_data["issues_open_from_period"]):
            lines.append("_No issue activity in this period._")
            lines.append("")

    # NEWS.md additions (collapsible so Discussion comments stay scannable)
    news_lines = [ln for ln in pdiff["news_added_lines"] if ln.strip()]
    if news_lines:
        lines.append("<details>")
        lines.append(
            f"<summary><strong>NEWS.md additions on <code>{primary_name}</code></strong></summary>"
        )
        lines.append("")
        lines.extend(no_mention(ln) for ln in pdiff["news_added_lines"])
        lines.append("")
        lines.append("</details>")
        lines.append("")

    lines.append(footnote)
    lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def truncate_comment_markdown(body_md: str, max_len: int = 64000) -> str:
    """Safely fit `body_md` within GitHub's Discussion comment limit without breaking Markdown."""
    if len(body_md) <= max_len:
        return body_md

    news_omitted_note = (
        "\n\n---\n_NEWS.md additions omitted to fit GitHub's comment size limit; "
        "see the workflow run artifact for the full Markdown file._\n"
    )
    trunc_note = (
        "\n\n---\n_Report truncated to fit GitHub's comment size limit; "
        "see the workflow run artifact for the full Markdown file._\n"
    )

    stripped = re.sub(r"\n<details>.*?</details>\n?", "\n", body_md, flags=re.S)
    if len(stripped) + len(news_omitted_note) <= max_len:
        return stripped.rstrip() + news_omitted_note

    budget = max_len - len(trunc_note)
    cut = stripped.rfind("\n", 0, budget)
    prefix = stripped[:cut] if cut > 0 else stripped[:budget]
    return prefix.rstrip() + trunc_note


def find_open_discussion_by_title(
    owner: str, name: str, title: str, token: str
) -> dict[str, Any] | None:
    """Paginate open discussions ordered by UPDATED_AT DESC to find an exact title match."""
    query = """
    query($owner: String!, $name: String!, $cursor: String) {
      repository(owner: $owner, name: $name) {
        discussions(
          first: 50,
          after: $cursor,
          states: [OPEN],
          orderBy: {field: UPDATED_AT, direction: DESC}
        ) {
          pageInfo { hasNextPage endCursor }
          nodes { id number title url closed }
        }
      }
    }
    """
    cursor: str | None = None
    while True:
        conn = github_graphql(query, {"owner": owner, "name": name, "cursor": cursor}, token)[
            "repository"
        ]["discussions"]
        for d in conn["nodes"]:
            if not d["closed"] and d["title"] == title:
                return d
        if not conn["pageInfo"]["hasNextPage"]:
            return None
        cursor = conn["pageInfo"]["endCursor"]


def post_to_rolling_discussion(
    repo: str,
    title: str,
    category_pref: str,
    discussion_number: int | None,
    body_md: str,
    token: str,
) -> None:
    owner, name = repo.split("/", 1)
    meta_query = """
    query($owner: String!, $name: String!) {
      repository(owner: $owner, name: $name) {
        id
        hasDiscussionsEnabled
        discussionCategories(first: 25) {
          nodes { id name slug }
        }
      }
    }
    """
    repo_meta = github_graphql(meta_query, {"owner": owner, "name": name}, token)["repository"]
    if not repo_meta["hasDiscussionsEnabled"]:
        print(
            "::warning::GitHub Discussions are not enabled on this repository; skipping Discussion post.",
            file=sys.stderr,
        )
        return

    target: dict[str, Any] | None = None
    if discussion_number is not None:
        q_num = """
        query($owner: String!, $name: String!, $num: Int!) {
          repository(owner: $owner, name: $name) {
            discussion(number: $num) { id number title url closed }
          }
        }
        """
        target = github_graphql(
            q_num, {"owner": owner, "name": name, "num": discussion_number}, token
        )["repository"]["discussion"]
        if target is None:
            raise RuntimeError(f"Discussion #{discussion_number} not found in {repo}.")
    else:
        target = find_open_discussion_by_title(owner, name, title, token)

    if target is None:
        categories = repo_meta["discussionCategories"]["nodes"]
        if not categories:
            raise RuntimeError("No Discussion categories found in repository.")
        chosen_cat = None
        for pref in (category_pref, "Announcements", "General"):
            if not pref:
                continue
            for c in categories:
                if c["name"].lower() == pref.lower() or c["slug"].lower() == pref.lower():
                    chosen_cat = c
                    break
            if chosen_cat:
                break
        chosen_cat = chosen_cat or categories[0]

        intro = (
            "Automated weekly development reports across all repository branches are posted "
            "as comments in this thread every Sunday night (11:00 PM NZDT / 10:00 PM NZST).\n\n"
            "**Subscribe** to this discussion (right sidebar) to receive each report by email "
            "via your GitHub notification settings."
        )
        create_mut = """
        mutation($repoId: ID!, $catId: ID!, $title: String!, $body: String!) {
          createDiscussion(input: {
            repositoryId: $repoId,
            categoryId: $catId,
            title: $title,
            body: $body
          }) {
            discussion { id number title url }
          }
        }
        """
        target = github_graphql(
            create_mut,
            {
                "repoId": repo_meta["id"],
                "catId": chosen_cat["id"],
                "title": title,
                "body": intro,
            },
            token,
        )["createDiscussion"]["discussion"]
        print(f"Created rolling Discussion #{target['number']}: {target['url']}")

    body_md = truncate_comment_markdown(body_md, max_len=64000)

    comment_mut = """
    mutation($discussionId: ID!, $body: String!) {
      addDiscussionComment(input: {discussionId: $discussionId, body: $body}) {
        comment { url }
      }
    }
    """
    res = github_graphql(
        comment_mut, {"discussionId": target["id"], "body": body_md}, token
    )["addDiscussionComment"]["comment"]
    print(f"Posted report comment to Discussion #{target['number']}: {res['url']}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", default=None, help="GitHub owner/repo (default: auto-detect)")
    parser.add_argument(
        "--primary-branch",
        default="dev",
        help="Primary integration branch for detailed diff breakdown (default: dev)",
    )
    parser.add_argument(
        "--exclude-branches",
        default="gh-pages",
        help="Comma-separated remote branch names to exclude (default: gh-pages)",
    )
    parser.add_argument(
        "--since",
        default="",
        help="Start date YYYY-MM-DD or ISO-8601 UTC timestamp (default: 7 days ago)",
    )
    parser.add_argument(
        "--scheduled",
        action="store_true",
        help="Anchor default 7-day window to most recent Sunday 10:00 UTC",
    )
    parser.add_argument("--out-md", default="weekly-dev-report.md", help="Markdown output path")
    parser.add_argument(
        "--post-discussion",
        action="store_true",
        help="Post the report as a comment on the rolling GitHub Discussion",
    )
    parser.add_argument(
        "--discussion-title",
        default="Weekly Development Reports",
        help="Title of the rolling GitHub Discussion",
    )
    parser.add_argument(
        "--discussion-category",
        default="Announcements",
        help="Preferred Discussion category if creating the rolling thread",
    )
    parser.add_argument(
        "--discussion-number",
        type=int,
        default=None,
        help="Optional existing Discussion number to post to",
    )
    args = parser.parse_args()

    repo = args.repo or detect_repo()
    now_utc = dt.datetime.now(dt.timezone.utc)
    since_label, since_ts, since_dt = parse_since_window(args.since, now_utc, args.scheduled)
    report_date = now_utc.date().isoformat()
    exclude = {b.strip() for b in args.exclude_branches.split(",") if b.strip()}
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")

    git_data = collect_branch_metrics(args.primary_branch, since_ts, exclude)
    try:
        gh_data = collect_github_activity(repo, since_dt, token)
    except (urllib.error.URLError, TimeoutError, OSError, RuntimeError) as exc:
        err_msg = " ".join(str(exc).split())
        print(
            f"::warning::GitHub API request failed ({err_msg}); issue/PR tables will be omitted.",
            file=sys.stderr,
        )
        gh_data = {
            "error": err_msg,
            "issues_opened": [],
            "issues_closed": [],
            "issues_open_from_period": [],
            "prs_opened": [],
            "prs_closed": [],
            "prs_merged": [],
            "all_open_prs": [],
        }

    md = render_markdown(repo, since_label, since_ts, report_date, git_data, gh_data)
    Path(args.out_md).write_text(md, encoding="utf-8")
    print(f"Wrote {args.out_md}")

    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        with open(summary_path, "a", encoding="utf-8") as fh:
            fh.write(md)

    if args.post_discussion:
        if not token:
            raise SystemExit("GITHUB_TOKEN is required when --post-discussion is set.")
        post_to_rolling_discussion(
            repo=repo,
            title=args.discussion_title,
            category_pref=args.discussion_category,
            discussion_number=args.discussion_number,
            body_md=md,
            token=token,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
