# Fast-install reference (NTC cloud sandbox)

Empirically validated 2026-12-04 on **Ubuntu 24.04 LTS, root, apt via the agent proxy**.
Times are wall-clock in this sandbox. Policy: apt → static binary → compile → venv (Python);
**never the full cluster conda build**.

## Compiled NGS tools — `apt-get install -y <pkg>`
| Tool | apt package | apt version | Cluster pin | Time |
|---|---|---|---|---|
| samtools | `samtools` | 1.19.2 | 1.21 | ~4 s (batch) |
| bowtie1 | `bowtie` | 1.3.1 | **1.3.1 (=)** | ~4 s |
| bowtie2 | `bowtie2` | 2.5.2 | 2.5.4 | ~3 s |
| bedtools | `bedtools` | **2.31.1 (=)** | 2.31.1 | ~3 s |
| STAR | `rna-star` | 2.7.11b | 2.7.3a | ~4 s |
| kallisto | `kallisto` | 0.48.0 | 0.51.1 | ~4 s |
| tabix/htslib | `tabix` | 1.19 | — | ~4 s |
| pigz | `pigz` | 2.8 | — | ~4 s |
| seqtk | `seqtk` | 1.4 | 1.4 | ~4 s |
| fastqc | `fastqc` | 0.12.1 | 0.12.1 | ~4 s |

All launch cleanly (`--version`). Batch install of the whole set ≈ 4 s after `apt-get update` (~11 s).

## Python bio tools — isolated venv (NOT apt, NOT --break-system-packages)
```bash
apt-get install -y python3-venv
python3 -m venv /opt/ntc-pyenv
/opt/ntc-pyenv/bin/pip install cutadapt multiqc umi_tools
export PATH=/opt/ntc-pyenv/bin:$PATH
```
- Result: **cutadapt 5.2, multiqc 1.35** in ~36 s. (Cluster: cutadapt 5.1, multiqc 1.30.)
- **Why not apt:** `apt install cutadapt` pulls a broken `python3-dnaio` → `ModuleNotFoundError: No module named 'dnaio._core'`. `pip --break-system-packages` still collides with the broken apt module. The venv is isolated and clean.

## R + Bioconductor — apt `r-bioc-*` on demand (prebuilt, no compile, no conda)
```bash
apt-get install -y r-bioc-deseq2     # pulls R + the Bioc dep tree as .debs
```
- Result: **R 4.3.3 + DESeq2 1.42.0** — *both exactly the production `ntc-basic.yml` pins*. Loads and runs a real DE (`DESeqDataSetFromMatrix`→`DESeq`→`results`), exit 0.
- Time: **~4m51s**, all **download** (84+ `.deb`s), **zero compilation** — vs a conda solve that is slower and often fails. Still too slow to bake into every cold start → install on demand.
- Other Bioc pkgs are apt-packaged too (`r-bioc-biocgenerics`, `r-bioc-s4vectors`, `r-bioc-iranges`, …) and CRAN deps as `r-cran-*`.
- **R ≥ 4.4** (NTC-029 target): apt on 24.04 caps at **R 4.3.3**. For newer R, add the CRAN apt repo (`deb https://cloud.r-project.org/bin/linux/ubuntu noble-cran40/`) or use CRAN binaries, then install Bioc via `BiocManager` (compiles — slower) or matching `r-bioc-*` if available.

## NIH_scripts — zero install
`make_heatmap` + the `*_optimized` siblings, `trim_and_filter_{PE,SE}`,
`bedgraphs2stdBedGraph`, `extract_fragments`, `bowtie2stdBedGraph` ship as **static binaries**
in the repo. Call them from the checkout; do not build.

## UCSC tools — static binary
`bedGraphToBigWig`, `bigWigMerge`: not in apt. Fetch from
`hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/<tool>`, `chmod +x`. (prepareBrowser expects
these from the scripts dir, not PATH.)

## Not sandbox-viable
**dREG** (Rgtsvm + CUDA 11.8) — GPU/compile stack; test on the cluster, not here.
