---
name: ntc-sandbox-bootstrap
description: >
  Use when you need to RUN an NTC tool or pipeline step in the cloud sandbox (not just
  read or edit code) — on a fresh container, after the venv/container expired, or when a
  tool is simply missing. Covers FAST, conda-free tool installation (apt-get / precompiled
  binaries — never the full cluster conda build), re-bootstrapping the repos + smartSlurm
  after a container reset, and a ready-to-use environment setup_script. Pairs with
  development-sandbox-harness (which bootstraps the slurmless mock-Slurm harness itself).
  Aliases: sandbox bootstrap, re-bootstrap, bootstrap sandbox, install tools, tool install,
  missing tool, container expired, venv expired, setup sandbox, apt install, fast install,
  run a pipeline in the sandbox.
---

# NTC sandbox bootstrap (fast, conda-free tool install)

## The policy (why this skill exists)
The cluster runs pinned **conda** envs (ntc_basic, proseq_env, …). **Do NOT replicate that
build in the sandbox** — it is slow and brittle (Bioconductor pins, CUDA). To run a tool
here, install **only what the task needs**, by the most expedient route:

**apt → precompiled/static binary → compile-from-source → (venv for Python tools).**
Conda is a last resort and almost never needed. The repo-clone bootstrap (`setup_sandbox.sh`)
is already conda-free; keep it that way.

Sandbox reality (validated 2026-12-04): **Ubuntu 24.04, root, apt works through the proxy.**

## Install matrix (what to run) — full table in `reference/fast-install-table.md`
| Need | Route | Notes |
|---|---|---|
| **Compiled NGS** — samtools, bowtie, bowtie2, bedtools, STAR (`rna-star`), kallisto, tabix, pigz, seqtk, fastqc | **apt** (`apt-get install -y …`) | seconds; bowtie 1.3.1 + bedtools 2.31.1 = cluster exactly; STAR/kallisto newer than cluster |
| **Python bio** — cutadapt, multiqc, umi_tools | **isolated venv** (`python3 -m venv`) | **NOT apt** (its `python3-dnaio` is broken) and **not** `--break-system-packages`; venv gives cutadapt 5.2 / multiqc 1.35 |
| **R + Bioconductor** (DESeq2, limma, …) | **apt `r-bioc-*`** on demand | `apt-get install -y r-bioc-deseq2` → **R 4.3.3 + DESeq2 1.42.0 = production pins**, prebuilt (no compile), ~5 min download |
| **R ≥ 4.4** (NTC-029 migration) | **CRAN apt repo / CRAN binaries** | apt on 24.04 caps at R 4.3.3; add cloud.r-project.org for 4.4+ |
| **NIH_scripts** — make_heatmap (+ `*_optimized`), trim_and_filter, bedgraphs2stdBedGraph, extract_fragments, bowtie2stdBedGraph | **nothing** — static binaries in the repo | call them from the checkout |
| **UCSC** — bedGraphToBigWig, bigWigMerge | **static binary** | fetch from hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/ |
| **dREG** (Rgtsvm/CUDA) | **don't** | not sandbox-viable; test on the cluster |

**Version parity:** apt is for *convenience* testing. When a result must match production
byte-for-byte, pull the **exact** version as a static binary (STAR/kallisto GitHub releases)
rather than whatever apt ships.

## Re-bootstrap after a container/venv expiry
The container is ephemeral — reclaimed on inactivity, re-cloned fresh. To get back to a
runnable state:
1. **Repos** — if gone, re-clone what you need (or run `scripts/setup_sandbox.sh` from the
   meta-repo, which clones the ntc-agnt forks + smartSlurm; it does not touch conda).
2. **Harness** (for an rAP e2e) — resolve smartSlurm per `development-sandbox-harness`
   (`development_sandbox/bootstrap.sh`); it mocks Slurm, but real tool payloads still need
   the tools below.
3. **Tools** — run `scripts/sandbox-setup.sh` (this skill) for the common set, or install
   the single tool you need from the matrix. Add `/opt/ntc-pyenv/bin` to PATH for the
   Python tools.

## The common-set convenience script (install per-task by default)
**Default: install only what your task needs** (per the matrix). Agents on different
pipelines need different tools — and some need none — so **don't pre-bake a fixed set**.
`scripts/sandbox-setup.sh` is an *optional* convenience that installs the whole common NGS
set + the Python venv in one go (validated, idempotent, non-interactive); run it **in a live
session** only when you know you'll use several of these tools. **Pre-baking it into the
environment's Setup-script field is not recommended** for the same reason — prefer on-demand,
single-tool installs.

## Verify before you rely on a tool
Always confirm the tool actually runs: `samtools --version`, `bowtie2 --version`,
`STAR --version`, `/opt/ntc-pyenv/bin/cutadapt --version`, and for R:
`Rscript -e 'library(DESeq2); packageVersion("DESeq2")'`. A present binary that errors on
`--version` (e.g. apt cutadapt) means you took the wrong route — switch per the matrix.
