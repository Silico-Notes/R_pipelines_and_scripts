# Paired Patient-Level Pseudobulk DE (`edgeR` Quasi-Likelihood)

Cancer-agnostic R CLI script (`02_scrna_paired_pseudobulk_generic.R`) for fitting paired `~ patient + group` generalized linear quasi-likelihood models (`edgeR::filterByExpr`, TMM normalization, robust dispersion, `glmQLFit`, `glmQLFTest`) on raw integer UMI pseudobulk count matrices, with optional paired patient-level pathway score comparisons.

## Usage

```bash
Rscript 02_scrna_paired_pseudobulk_generic.R \
  --counts-csv data/pseudobulk_counts_raw_umi.csv \
  --meta-csv data/pseudobulk_meta.csv \
  --patient-col sample_id \
  --group-col group \
  --ref-group Low \
  --test-group High \
  --pathway-scores-csv data/cell_pathway_scores.csv \
  --seed 42 \
  --outdir results/paired_pseudobulk
```

Companion Python scripts (Visium `cKDTree` spatial niche exclusion, DepMap 24Q4 + HPA XML concordance, and GTEx v8 + HPA specificity audit) live in `Silico-Notes/python_scripts` under `08_cross_modal_validation/`.
