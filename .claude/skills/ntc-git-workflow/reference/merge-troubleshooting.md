# Cluster git-state & merge troubleshooting playbook

The agent's job here is **diagnostic**: hand the human exact commands to run on the cluster,
read the output back, then pick the next step. Don't act blind, and don't reach for
destructive fixes. Remotes: `prod` = NascentTranscriptionCore, `agent` = ntc-agnt fork.

## Step 0 — orient (always run first)
```bash
git status -sb                 # branch, ahead/behind, dirty/unmerged
git remote -v                  # confirm prod + agent URLs (watch for a mislabelled remote!)
git fetch --all
git branch -vv                 # which local branch tracks which remote
git log --oneline --left-right --graph prod/main...agent/main   # '<' prod-only | '>' fork-only
```
Interpretation:
- **0 ahead / 0 behind** → in sync. Done.
- **ahead only** → local/fork has unpushed or un-upstreamed work (often the overlay — expected).
- **behind only** → fast-forward is safe (`git merge --ff-only`).
- **both (diverged)** → go to §Divergence.
- A **remote pointing at the wrong repo** (e.g. two remotes both on prod) is a common trap —
  fix with `git remote set-url <name> <url>` before trusting any comparison.

## Merge conflict
```bash
git status                                  # "Unmerged paths"
git diff --name-only --diff-filter=U        # exactly which files conflict
git diff <file>                             # see the <<<<<<< / ======= / >>>>>>> hunks
```
Resolve by meaning, not reflex:
- **Append-only logs** (`.claude/ntc-changelog.md`): keep **both** sides' entries (union), newest first.
- **One side is a superset** (e.g. the fork already has all of prod's content): `git checkout --ours <file>` (merging into the fork) or `--theirs`, after confirming with `git diff` that nothing unique is dropped.
- **Genuine code conflict:** edit to the intended result, remove the markers.
Then: `git add <files> && git commit --no-edit`. Abort anytime with `git merge --abort`.

## Divergence: fork `agent` behind `prod` (the usual reconcile)
Goal: clear "behind" while keeping the fork's overlay and any un-upstreamed code.
```bash
git checkout -B sync agent/main
git merge prod/main            # absorb prod; resolve conflicts per above (often just the changelog)
git push agent HEAD:main
```
- **Never** the GitHub "Sync fork" button on a diverged fork — it offers only "discard N commits
  and match upstream," which wipes the overlay and any un-upstreamed code.
- **Never** `git reset --hard prod/main` to "fix" it — same data loss. Reset is only safe when a
  left-right check shows the fork has **nothing** of its own (rare).

## "Is my change already on prod?"
```bash
git branch -a --contains <sha>               # which branches contain a commit
git log --oneline prod/main..agent/main -- <path>   # fork commits touching a file, not on prod
git diff prod/main agent/main -- '*.yml' scripts/   # CONTENT delta (ignores history shape)
```
Empty content diff on the code paths → it's effectively upstream (history may still differ).

## AppleDouble / macOS cruft in the tree
If `git status`/`diff` shows `._*` or `.DS_Store`:
```bash
find . -path ./.git -prune -o \( -name '._*' -o -name '.DS_Store' \) -print -delete
printf '._*\n.DS_Store\n.AppleDouble\n' >> .gitignore   # if not already ignored
git add -A && git commit -m "chore: drop AppleDouble/macOS cruft"
```
Always clean these before an agent→prod change — they must never reach canonical.

## Blocked here? (cloud session)
If `git push --delete`, a settings change, a cross-fork compare, or anything touching `prod`
returns 403/400, you're in a cloud session — **stop, don't retry**; these run on the cluster
(or in the GitHub UI by the human). See `reference/permissions.md`.
