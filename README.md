# R Pipelines & Consensus Differential Expression Framework

[![R](https://img.shields.io/badge/R-4.3%2B-blue.svg)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.18%2B-green.svg)](https://bioconductor.org/)
[![Docker](https://img.shields.io/badge/Docker-rnaseq%2Fr__de%3Alatest-purple.svg)](https://www.docker.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A publication-grade, modular R/Bioconductor analysis suite for bulk RNA sequencing datasets of arbitrary size ($N$ samples). This codebase provides dual-track quantification reconciliation, latent batch and technical surrogate variable modeling (`svaseq`), a 6-way consensus differential expression framework across multiple statistical methods, orthogonal external cohort validation, and non-coding RNA biotype stratification with functional enrichment.

---

## Repository Structure

```
.
├── 01_pre_de_and_tximport/
│   ├── run_pre_de_audit.R                      # Transcript-to-gene summarization & variance stabilization
│   ├── run_tximport.R                          # Gene-level count & length-scaled TPM matrix generator
│   └── test_txi.R                              # Smoke test validating tximport data integrity
├── 02_qc_biotype_and_sva/
│   ├── module_2_01_dual_track_qc_and_sva.R     # Protein-coding filtering & svaseq latent confounder modeling
│   └── polish_module_2_01_plots.R              # Publication figure polishing (facet order & scales)
├── 03_consensus_de_and_sensitivity/
│   ├── module_2_02_consensus_de_and_cohort_sensitivity.R  # 6-way SV-adjusted consensus DE & sensitivity
│   └── polish_module_2_02_plots.R              # Volcano & sensitivity plot aesthetic polishing
├── 04_external_validation_tcga_gtex/
│   └── module_2_03_tcga_gtex_validation.R      # Orthogonal validation in uniformly processed external cohorts
├── 05_enrichment_and_delncrna/
│   ├── module_2_04_delncrna_and_go_kegg_enrichment.R # Biotype stratification, GO/KEGG ORA/GSEA & co-expression
│   └── polish_module_2_04_go_dotplot.R         # Publication dotplot with distinct shapes & zero clipping
└── runners/
    ├── run_module_2_03.sh                      # Containerized runner for external validation
    └── run_module_2_04.sh                      # Containerized runner for DElncRNA & functional enrichment
```

---

## Pipeline Overview & Workflow Modules

### Module 01: Pre-DE & `tximport`
- **Transcript Summarization:** Summarizes transcript-level pseudoalignment quantifications (`abundance.tsv` / `abundance.h5`) to gene-level counts and TPM matrices using `tximport`, calculating gene-level feature lengths and preserving library-size scaling offsets.
- **Normalization Diagnostics:** Audits count distributions, library sizes, and variance-stabilized transformations (`vst`) across all biological replicates.

### Module 02: Dual-Track QC, Biotype Filtering & Surrogate Variable Analysis
- **Biotype Stratification:** Maps gene identifiers to comprehensive genomic annotations, separating `protein_coding` features from non-coding biotypes and applying configurable low-count filtering ($cpm \ge 1.0$ in $\ge K$ samples).
- **Latent Confounder Modeling:** Replaces naive batch subtraction (which risks removing condition-correlated biology) with **`svaseq`**. Evaluates technical surrogate variables orthogonal to the primary biological contrast, capturing hidden variation (library preparation batches, flowcell differences, unmodeled degradation).
- **Sample Diagnostics:** Computes inter-sample Pearson/Spearman correlation matrices and generates comparative before-and-after SVA PCA projections.

### Module 03: 6-Way SV-Adjusted Consensus Differential Expression & Sensitivity
- **Multi-Method Statistical Modeling:** Fits differential expression across dual quantification tracks (alignment-based vs. alignment-free) and three complementary statistical frameworks:
  1. `DESeq2` (negative binomial generalized linear model with Wald test)
  2. `edgeR` (quasi-likelihood F-test with TMM normalization)
  3. `limma-voom` (empirical Bayes linear modeling with precision weights)
- **Consensus Tiering:** Classifies genes into robust consensus tiers based on simultaneous significance (`|log2FC| >= threshold` and `FDR < 0.05`) across models.
- **Cohort Sensitivity Analysis:** Tests marker stability via leave-one-cohort-out analysis to ensure biomarkers are not driven by single-cohort technical artifacts.

### Module 04: Orthogonal External Validation
- **Cross-Platform Validation:** Evaluates discovery consensus signatures against independent, uniformly re-aligned and re-quantified public cohorts (such as UCSC Xena Toil).
- **Concordance Analysis:** Quantifies log2 fold-change directional agreement, Pearson correlation, and statistical significance across discovery and validation cohorts.
- **Artifact Filtering:** Flags and purges capture-method artifacts (such as non-polyadenylated replication-dependent histone clusters) from poly(A) validation sets.

### Module 05: Biotype Stratification (DEmRNAs / DElncRNAs), GO/KEGG & Co-Expression
- **DElncRNA Discovery:** Extends consensus differential expression to long non-coding RNA biotypes.
- **Functional Enrichment:** Performs over-representation analysis (ORA) and ranked gene set enrichment analysis (GSEA) using `clusterProfiler` across Gene Ontology (BP, CC, MF) and KEGG pathways against the exact expressed gene universe.
- **Co-Expression Networks:** Identifies significant Spearman correlations between validated non-coding transcripts and protein-coding effectors to infer biological mechanisms.

---

### Expected Input Format (For Students)

Pipelines expect a standard sample manifest `samplesheet.csv` with the following 4 columns:
```csv
sample_id,cohort,condition,strandedness
SAMPLE_01,Cohort_A,Tumor,RF
SAMPLE_02,Cohort_A,Normal,RF
SAMPLE_03,Cohort_B,Tumor,unstranded
SAMPLE_04,Cohort_B,Normal,unstranded
```

#### 2-Step Execution Workflow:
```bash
# 1. Clone the repository
git clone https://github.com/Silico-Notes/R_pipelines_and_scripts.git
cd R_pipelines_and_scripts

# 2. Run analysis using containerized Docker execution
docker run --rm \
    -v "$(pwd):/scripts:ro" \
    -v "/path/to/data:/data:ro" \
    -v "/path/to/results:/results:rw" \
    -e PROJECT_DIR=/data \
    -e OUT_DIR=/results \
    -w /results \
    rnaseq/r_de:latest \
    Rscript /scripts/01_pre_de_and_tximport/run_tximport.R
```

---

## Quick Start & Configuration

Set user-configurable environment variables to point to your dataset directories:

```bash
export PROJECT_DIR="./data"
export OUT_DIR="./results"
export REF_DIR="./reference"
export SAMPLESHEET="./data/samplesheet.csv"

# Run SVA and Quality Control
Rscript 02_qc_biotype_and_sva/module_2_01_dual_track_qc_and_sva.R

# Run 6-Way Consensus Differential Expression
Rscript 03_consensus_de_and_sensitivity/module_2_02_consensus_de_and_cohort_sensitivity.R
```

### Docker Execution
```bash
docker run --rm \
    -v "$(pwd)/data:/data:ro" \
    -v "$(pwd)/results:/results:rw" \
    -w /results \
    rnaseq/r_de:latest \
    Rscript /scripts/module_2_01_dual_track_qc_and_sva.R
```
