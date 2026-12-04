#!/usr/bin/env bash
# ntc-prbody.sh — gather the raw material for a PR title + body (commits + diffstat) so the
# agent can compose a paste-ready block for the GitHub UI. The agent fills Summary/Testing/
# Affects and presents it fenced. NOTE: the PR body must NOT carry a Claude-Session URL
# (that stays on the commit footer only).
#
# Usage:  ntc-prbody.sh [<base-ref>]
#   base defaults to the first of: prod/main, origin/main, main, master.
set -uo pipefail

BASE="${1:-}"
if [ -z "$BASE" ]; then
  for b in prod/main origin/main main master; do
    git rev-parse --verify -q "$b" >/dev/null 2>&1 && { BASE="$b"; break; }
  done
fi
[ -n "$BASE" ] || { echo "no base ref found (pass one explicitly)" >&2; exit 2; }

BR="$(git rev-parse --abbrev-ref HEAD)"
echo "branch : $BR"
echo "base   : $BASE"
echo "suggested title: ${BR#claude/}"
echo
echo "commits (non-merge) on $BR not in $BASE:"
git log --no-merges --format='  - %s' "$BASE..HEAD" 2>/dev/null || echo "  (none)"
echo
echo "diffstat ($BASE...HEAD):"
git diff --stat "$BASE...HEAD" 2>/dev/null | sed 's/^/  /' | tail -30
echo
echo "NOTE: compose the PR body from this (Summary / Changes / Testing / Affects results)."
echo "      Omit the Claude-Session URL from the PR body. For agent->prod, confirm the diff"
echo "      is overlay-free (no .claude/*, no CLAUDE.md block) and carries no AppleDouble files."
