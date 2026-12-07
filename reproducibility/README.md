This directory contains Jupyter notebooks and scripts used to reproduce the analyses and figures presented in the ASCEND manuscript and supplementary materials.

| File | Description |
|---|---|
| `ASCEND_gene_discovery_results.ipynb` | Gene discovery results and conditional analyses across phenotypes. |
| `ASCEND_statistical_validation.ipynb` | Statistical calibration, power and robustness analyses. |
| `DCP_statistical_analysis.ipynb` | Diagnostic causal probability estimation and robustness analyses. |
| `OMIM_phenotype_overlap.ipynb` | Between-phenotype overlap of OMIM-associated genes. |
| `duplicates_stability.ipynb` | Effect of duplicated observations on statistical calibration. |
| `functional_analysis.ipynb` | Functional enrichment and gene category comparisons. |
| `method_performance_comparison.ipynb` | Benchmarking of ASCEND against other gene discovery methods. |
| `null_MR_sims.py` | Mutation-rate-weighted sampling of variants for calibration analyses. |
| `synonymous_count_distributions.ipynb` | Observed and expected distributions of synonymous de novo variants. |
| `wFDR_weights_from_shet.ipynb` | Estimation of gene weights for weighted FDR control. |

The `data/` directory contains input tables required by the notebooks. Notebooks should be run from the `reproducibility/` directory.

Analyses involving restricted-access sequencing data are subject to the corresponding data-access agreements.*
