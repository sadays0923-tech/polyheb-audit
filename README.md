# `polyheb-audit` (v2.0.0): Two-Tier UTR-Asymmetry & Feature-Space Auditor for Polyploid RNA-Seq

[![CI](https://github.com/sadays0923-tech/polyheb-audit/actions/workflows/ci.yml/badge.svg)](https://github.com/sadays0923-tech/polyheb-audit/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25317058.svg)](https://doi.org/10.5281/zenodo.25317058)
[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-blue.svg)](https://www.python.org/)
[![Bioconductor R](https://img.shields.io/badge/Bioconductor-tximport%20%7C%20DESeq2-1B365D.svg)](https://bioconductor.org/)

**`polyheb-audit`** implements the Two-Tier Polyploid RNA-Seq Auditing & Rescue Protocol accompanying our *Plant Methods* methodology manuscript:

> *A Two-Tier Auditing Protocol (`polyheb-audit`) Mitigates UTR-Asymmetry Distortion in Polyploid Homoeolog Expression Bias and Cross-Species Stress Meta-Analyses*

---

## What's New in v2.0.0

1. **Direct Multi-Engine Ingestion (Zero Manual Table Formatting)**: Auto-detects and parses native outputs from **Salmon (`quant.sf`)**, **kallisto (`abundance.tsv`)**, **RSEM (`*.genes.results` / `*.isoforms.results`)**, **StringTie (`-A gene_abund.tab`)**, **featureCounts**, and generic tables—automatically aggregating transcripts to genes via `--gff` or `--tx2gene` and converting abundances into exact Bioconductor `tximport(countsFromAbundance = "scaledTPM")` counts ($\rho = 1.000000$).
2. **Tier-2 Equalized-UTR Shared-Window Rescue (`--rescue-ref`)**: Automatically builds a symmetry-restored transcriptome FASTA (`rescued_transcriptome.fa`) that equalizes 5'- and 3'-UTRs of Tier-2 high-asymmetry homoeologs ($|\Delta\mathrm{UTR}| \ge 0.50$) to their shared annotated window ($|\Delta\mathrm{UTR}| = 0.0$) while keeping Tier-1 safe loci at full length.
3. **Batch Multi-Sample Mode (`--samplesheet`) + DESeq2 Export**: Audits entire replicated experiments in one command and exports DESeq2-ready `deseq2_scaledTPM_gene_counts.tsv`, `paired_homoeolog_scaledTPM_counts.tsv`, per-sample diagnostics, and cross-sample recurrent Dual-Trap risk tables.
4. **Standalone Interactive HTML Audit Reports (`audit_report.html`)**: Zero-dependency HTML dashboard generated automatically for every mode (KPI cards, embedded diagnostic figures, live gene search, Tier filter buttons, column sorting, and filtered CSV export).
5. **Production Packaging & CI**: Standard `pyproject.toml` (`pip install -e .` installs the global `polyheb-audit` command), full `pytest` test suite, and GitHub Actions CI across Python 3.9–3.12.

---

## Installation

```bash
# Option A: Standard editable pip install (recommended)
git clone https://github.com/sadays0923-tech/polyheb-audit.git
cd polyheb-audit
pip install -e ".[dev]"

# Option B: Conda / Mamba environment (includes Bioconductor R tximport/DESeq2/metafor)
conda env create -f environment.yml
conda activate polyheb-audit
```

---

## 30-Second Quick Start (4 Built-In Demos)

```bash
# 1. Pairwise allotetraploid demo (60 switchgrass K-N pairs)
polyheb-audit --demo --outdir demo_pairs_out

# 2. Hexaploid triad demo (100 real bread wheat A-B-D triads, 7-class ternary)
polyheb-audit --demo-triads --outdir demo_triads_out

# 3. Multi-sample, multi-engine batch demo (Salmon + kallisto + RSEM + StringTie + featureCounts)
polyheb-audit --demo-batch --outdir demo_batch_out

# 4. Tier-2 Equalized-UTR Shared-Window rescue demo
polyheb-audit --demo-rescue --outdir demo_rescue_out
```

Open `*/audit_report.html` in any browser to explore the interactive report.

---

## Production Usage Examples

### 1. Audit directly from Salmon / kallisto / RSEM / StringTie / featureCounts
```bash
polyheb-audit \
  --pairs homoeolog_pairs.tsv \
  --quant sample1/quant.sf \
  --cds-quant sample1_cds/quant.sf \
  --gff genome.gff3.gz \
  --outdir sample1_audit
```

### 2. Batch-audit a full experiment & export DESeq2 `scaledTPM` count matrices
```bash
polyheb-audit \
  --samplesheet samplesheet.tsv \
  --pairs homoeolog_pairs.tsv \
  --gff genome.gff3.gz \
  --outdir experiment_batch_audit
```
`samplesheet.tsv` columns: `sample_id`, `condition`, `quant_path` (optional: `quant_format`, `cds_quant_path`).

### 3. Audit allohexaploid wheat A–B–D triads (Ramírez-González 7-class geometry)
```bash
polyheb-audit \
  --triads wheat_triads.tsv \
  --quant wheat_sample/abundance.tsv \
  --gff wheat_iwgsc.gff3.gz \
  --outdir wheat_triad_audit
```
*Benchmark*: Processes all **14,577 expressed bread wheat triads** in **0.29 s** with **13.8 MB** peak Python memory on a single CPU core.

### 4. Build a Tier-2 Equalized-UTR Shared-Window rescue transcriptome FASTA
```bash
polyheb-audit \
  --rescue-ref \
  --pairs homoeolog_pairs.tsv \
  --mrna-fa full_mrna.fna.gz \
  --cds-fa primary_cds.fna.gz \
  --utr-cutoff 0.50 \
  --outdir tier2_rescue_ref
# Re-index tier2_rescue_ref/rescued_transcriptome.fa with Salmon or kallisto
```

---

## Repository Structure

```text
polyheb-audit/
├── .github/workflows/ci.yml                 # GitHub Actions CI (Python 3.9-3.12 + pytest + CLI demos)
├── polyheb_audit/
│   ├── __init__.py
│   ├── io_parsers.py                        # Native Salmon/kallisto/RSEM/StringTie/featureCounts/GFF3 parsers
│   ├── core.py                              # Pairs, hexaploid triads, & batch multi-sample audit engines
│   ├── rescue.py                            # Tier-2 Equalized-UTR shared-window rescue FASTA builder
│   ├── report_html.py                       # Zero-dependency interactive HTML audit dashboard
│   └── cli.py                               # CLI entry point (polyheb-audit)
├── polyheb_audit.py                         # Backward-compatible standalone launcher
├── scripts/
│   └── tximport_scaledTPM_paired_DESeq2.R   # Native Bioconductor R reference workflow
├── examples/
│   ├── demo_switchgrass_60pairs/            # 60 switchgrass K-N pairs (incl. 6 flagship loci)
│   ├── demo_wheat_100triads/                # 100 real bread wheat A-B-D triads
│   ├── demo_multiengine/                    # 5-engine native outputs (Salmon/kallisto/RSEM/StringTie/FC) + GFF3
│   └── demo_rescue/                         # Tier-2 rescue FASTA + pairs fixture
├── tests/
│   └── test_polyheb_audit.py                # Comprehensive pytest/unittest test suite
├── pyproject.toml                           # PEP 621 package specification
├── environment.yml                          # Conda/Mamba environment (Python + Bioconductor R)
├── CITATION.cff                             # Automatic GitHub/Zenodo citation metadata
├── LICENSE                                  # MIT License
└── README.md
```

---

## Testing

```bash
pytest -v
```

---

## Citation

If you use `polyheb-audit` in your research, please cite the v2.0.0 release:

> Wu, S. (2026). *polyheb-audit: Two-Tier UTR-Asymmetry & Feature-Space Auditor for Polyploid RNA-Seq* (Version 2.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25317058

- **Version DOI (v2.0.0):** `10.5281/zenodo.25317058`
- **Concept DOI (all versions):** `10.5281/zenodo.25317057`
