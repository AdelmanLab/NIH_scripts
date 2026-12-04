#!/usr/bin/env bash
# sandbox-setup.sh — fast, conda-free tool install for the NTC cloud sandbox (Ubuntu).
#
# OPTIONAL common-set convenience. Default is to install ONLY what your task needs
# (see the skill's matrix) — agents on different pipelines need different tools, some none.
# Run this in a live session when you know you'll use several of these. Pre-baking it into
# the environment Setup-script field is NOT recommended (installs tools agents may not need).
#
# POLICY: do NOT replicate the cluster conda build. Compiled NGS tools come from apt
# (seconds); Python bio tools go in an isolated venv (apt's python3-dnaio is broken);
# R+Bioconductor are installed ON DEMAND (a ~5 min cold-start cost — not baked here).
# Idempotent + non-interactive. Validated 2026-12-04 on Ubuntu 24.04 (apt via the proxy).
set -uo pipefail
export DEBIAN_FRONTEND=noninteractive

# 1) Compiled / C NGS tools — apt, prebuilt, fast. Versions ~match the cluster
#    (bowtie 1.3.1 + bedtools 2.31.1 are exact; STAR/kallisto are newer — see the skill
#    for pulling version-exact static binaries when parity matters).
apt-get update -qq
apt-get install -y -qq \
  samtools bowtie bowtie2 bedtools rna-star kallisto tabix pigz seqtk fastqc \
  git wget curl ca-certificates python3-venv || echo "WARN: some apt tools failed; see log"

# 2) Python bio tools — isolated venv (NOT apt: its cutadapt/python3-dnaio is broken;
#    NOT conda). Session uses them via /etc/profile.d or by prefixing the venv bin.
if [ ! -x /opt/ntc-pyenv/bin/cutadapt ]; then
  python3 -m venv /opt/ntc-pyenv
  /opt/ntc-pyenv/bin/pip -q install --upgrade pip
  /opt/ntc-pyenv/bin/pip -q install cutadapt multiqc umi_tools || echo "WARN: venv pip install issue"
fi
echo 'export PATH=/opt/ntc-pyenv/bin:$PATH' > /etc/profile.d/ntc-pyenv.sh
export PATH=/opt/ntc-pyenv/bin:$PATH

# 3) R + Bioconductor — NOT baked (full R+Bioc .deb tree is ~5 min per cold start).
#    Install on demand when a task needs R, by the apt r-bioc-* route (prebuilt, no compile):
#        apt-get install -y r-bioc-deseq2     # pulls R 4.3.3 + DESeq2 1.42.0 (= production pins)
#    For R >= 4.4 (NTC-029 migration): add the CRAN apt repo (cloud.r-project.org) or use
#    CRAN binaries — apt on 24.04 tops out at R 4.3.3.

# 4) NIH_scripts tools (make_heatmap + *_optimized, trim_and_filter, bedgraphs2stdBedGraph,
#    extract_fragments, bowtie2stdBedGraph) ship as STATIC BINARIES in the repo — no install;
#    call them directly from the checkout.

# 5) UCSC tools (bedGraphToBigWig, bigWigMerge) are not in apt — fetch static binaries from
#    hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/ on demand (see the skill).

echo "ntc sandbox ready: $(samtools --version 2>/dev/null|head -1) | $(bowtie2 --version 2>/dev/null|head -1) | cutadapt $(/opt/ntc-pyenv/bin/cutadapt --version 2>/dev/null)"
exit 0
