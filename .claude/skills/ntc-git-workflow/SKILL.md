---
name: ntc-git-workflow
description: >
  Use for any NTC git/GitHub work — staging a branch, pushing to the fork, deciding what's
  allowed where (cloud vs cluster), writing a PR title+body to paste into GitHub, or
  troubleshooting repo state and merges on the cluster. The human tests and opens/merges PRs
  through the GitHub UI; the agent stages clean branches and WALKS THE HUMAN THROUGH cluster
  git commands to diagnose state and resolve merges. Knows the two-remote topology
  (prod = NascentTranscriptionCore, agent = ntc-agnt fork), where 403s happen, and that prod
  stays overlay-free. Aliases: git, github, stage branch, push, commit, open PR, pull request,
  PR body, PR title, merge conflict, reconcile, diverged, fork sync, repo state, git help.
---

# NTC git / GitHub workflow

## Topology (two remotes)
- **`prod`** = `NascentTranscriptionCore/<repo>` — canonical/production. **The human tests here
  and opens/merges PRs through the GitHub UI.** Kept **overlay-free**.
- **`agent`** = `ntc-agnt/<repo>` — the fork. Agents push `claude/<topic>` branches here; it
  carries the `.claude/` management overlay on its default branch.
- **Cluster** clone has **both** remotes. **Cloud session** has only the fork (as `origin`);
  `prod` is out of scope.

## What's allowed where (don't fight 403s) — detail in `reference/permissions.md`
Cloud sessions can commit + push/fetch the **agent** fork and use `gh api` REST on it.
**Blocked in cloud (route to the cluster/human, never retry):** deleting a remote branch,
changing repo settings (default branch), cross-fork compare, reading/pushing **prod**,
opening an agent→prod PR, `gh` GraphQL/porcelain. On the cluster the human has full git+gh.

## Workflow 1 — stage a branch (the rote path)
Run `scripts/ntc-stage.sh` (reads the commit message, incl. this session's footer, from stdin):
it guards against committing on a default branch, **strips AppleDouble/macOS cruft**
(`._*`, `.DS_Store`) and gitignores it, commits, and pushes to `agent`/`origin` with retry.
- **Commit footer:** keep the full attribution footer (`Co-Authored-By:` + `Claude-Session:`)
  on the **commit**. (The PR body does NOT get the session URL — see Workflow 2.)
- After pushing, append a dated line to `.claude/ntc-changelog.md` (the agent→EO channel).

## Workflow 2 — PR title + body for the GitHub UI (you don't open the PR)
The human opens/merges PRs in the browser, so the deliverable is **paste-ready text**. Run
`scripts/ntc-prbody.sh [base]` to gather the commits + diffstat, then present a fenced block:

````
**Title:** <conventional prefix>: <concise topic>

```markdown
## Summary
<1–2 lines: what & why>

## Changes
- <bullet per meaningful change>

## Testing
<what was validated — e.g. slurmless e2e green off-cluster; cluster run pending>

## Affects results: <yes|no>
```
````
Rules: **omit the Claude-Session URL** from the PR body; mirror a repo PR template if one
exists (none do today); for an **agent→prod** PR confirm the diff is **overlay-free and
AppleDouble-free** (Workflow 4).

## Workflow 3 — diagnose repo state & troubleshoot merges on the cluster (the core)
When a merge or sync goes sideways, **walk the human through commands and interpret the
output** — don't guess. The full decision tree is in `reference/merge-troubleshooting.md`.
First moves, always:
```bash
git status -sb && git remote -v
git fetch --all
git log --oneline --left-right --graph prod/main...agent/main   # < prod-only | > fork-only
git branch -vv
```
Then branch to: merge-conflict resolution · fork↔prod divergence (merge prod into agent,
overlay stays fork-only — **never** `git reset --hard` blind or the GitHub "Sync fork" button)
· "is my change upstream?" (`git branch --contains`, `git log prod/main..agent/main -- <file>`)
· AppleDouble cruft in `status`/`diff` (clean it). Hand the human exact commands; read back
their output before the next step.

## Workflow 4 — propagate code agent → prod (overlay-stripped)
Prod stays overlay-free, so **never** merge/PR a whole fork branch to prod (it would drag the
`.claude/` overlay + AppleDouble). Produce a **code-only** change:
- `scripts/upstream-diff.sh <fork-dir> prod/main` (meta-repo) → overlay-stripped patch, **or**
- on the cluster: `git checkout agent/<branch> -- <code paths>` onto a prod branch (exclude
  `.claude/*`, the `CLAUDE.md` NTC block, and any `._*`/`.DS_Store`).
Then the human opens the agent→prod PR in the UI with the Workflow-2 title/body.

## Guardrails (nevers)
Never commit on a default branch (use `claude/<topic>`) · never open/attempt an agent→prod PR
from a cloud session · never whole-branch merge/PR to prod (overlay + AppleDouble leak) ·
never `git reset --hard` or the "Sync fork" button to reconcile without a left-right check ·
never retry a policy 403/400 — route it to the cluster/human · always strip AppleDouble ·
commit footer carries the session URL, the PR body does not.
