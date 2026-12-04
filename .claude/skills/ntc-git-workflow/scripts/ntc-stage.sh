#!/usr/bin/env bash
# ntc-stage.sh — mechanical staging for NTC work on a claude/<topic> branch:
#   branch guard · strip AppleDouble/macOS cruft · commit · push to the agent fork.
# The commit message (WITH this session's attribution footer) is read from STDIN, so the
# live Claude-Session URL is never hardcoded in this script.
#
# Usage:
#   ntc-stage.sh <<'MSG'
#   <subject line>
#
#   <optional body>
#
#   Co-Authored-By: Claude Opus 4.8 <noreply@anthropic.com>
#   Claude-Session: <this session's URL>
#   MSG
#
# Then append a dated line to .claude/ntc-changelog.md yourself (the agent->EO channel).
set -uo pipefail

BR="$(git rev-parse --abbrev-ref HEAD)"
case "$BR" in
  main|master|pre_RHEL_master_archive)
    echo "Refusing: on '$BR'. Create a topic branch first:  git checkout -b claude/<topic>" >&2; exit 2;;
esac

# Strip AppleDouble / macOS metadata so it never reaches a branch or a prod PR.
find . -path ./.git -prune -o \( -name '._*' -o -name '.DS_Store' -o -name '.AppleDouble' \) -print -delete 2>/dev/null
for pat in '._*' '.DS_Store' '.AppleDouble'; do
  grep -qxF "$pat" .gitignore 2>/dev/null || echo "$pat" >> .gitignore
done

# Push to the agent fork: 'agent' on the cluster (2-remote), 'origin' in a cloud session.
REMOTE=agent; git remote get-url agent >/dev/null 2>&1 || REMOTE=origin

git add -A
if git diff --cached --quiet; then echo "Nothing staged to commit." >&2; exit 1; fi
git commit -F -          # full message (incl. footer) from stdin

for i in 1 2 3 4; do git push -u "$REMOTE" "HEAD:$BR" && break || { echo "push retry $i…" >&2; sleep $((i*3)); }; done
echo "staged '$BR' -> $REMOTE. Next: append a dated line to .claude/ntc-changelog.md (agent->EO)."
