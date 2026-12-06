# ASCEND-Diag

ASCEND-Diag estimates diagnostic causal probabilities (DCPs) for *de novo* variants using ASCEND-derived reference cohort data, mutation-rate annotations, variant functional class, and missense pathogenicity scores.

The main ASCEND pipeline tests genes for association with disease through enrichment and clustering of *de novo* variants. ASCEND-Diag instead estimates the probability that an observed variant contributes causally to the phenotype of an individual proband, conditional on the selected reference phenotype and the assumptions of the diagnostic model.

ASCEND-Diag supports predicted loss-of-function (pLoF) SNVs, candidate frameshift indels, and missense variants. The program can annotate a small set of patient variants or a genome-wide table of candidate coding variants.

## Contents of this directory

```text
diag/
  ASCEND_Diag.py
  README.md
  gene_list_file.txt

  NDD_ref_var_info.txt.gz
  NDD_ref_sum_stats.txt.gz

  ASD_ref_var_info.txt.gz
  ASD_ref_sum_stats.txt.gz

  CHD_ref_var_info.txt.gz
  CHD_ref_sum_stats.txt.gz

  DEE_ref_var_info.txt.gz
  DEE_ref_sum_stats.txt.gz
```

The eight compressed reference files are derived from the variant-level and gene-level outputs of the main ASCEND pipeline. They can be read directly without decompression.

The existing `gene_list_file.txt` contains a list of Ensembl gene IDs and is retained for reference. The current `ASCEND_Diag.py` does not read this file or apply a gene whitelist automatically. Genes are evaluated based on the availability of the required reference information. Users wishing to restrict annotation to a particular gene set can filter their target-variant table accordingly.

## Installation

ASCEND-Diag is a standalone Python 3 program and uses the same dependencies as the main ASCEND pipeline: NumPy, pandas, and SciPy. Python 3.10 or later and the package versions specified in the main ASCEND `requirements.txt` are recommended.

From the repository root:

```bash
pip install -r requirements.txt
```

No additional Python packages are needed.

## Reference cohorts

| Prefix | Reference phenotype |
| --- | --- |
| NDD | Neurodevelopmental disorders |
| ASD | Autism spectrum disorder |
| CHD | Congenital heart disease / congenital diaphragmatic hernia |
| DEE | Developmental and epileptic encephalopathies |

For each phenotype, use the variant-level and gene-level files as a matched pair. For example, use `NDD_ref_var_info.txt.gz` together with `NDD_ref_sum_stats.txt.gz`.

Users may also construct a reference cohort by running the main ASCEND workflow on their own disease cohort and retaining the corresponding observed-variant and per-gene results files. The two files must describe the same reference cohort and use consistent variant annotations and mutation-rate estimates.

## Required inputs

All three input tables may be plain-text or gzip-compressed tab-separated files with headers. Additional columns in the target-variant table are preserved in the output.

### 1. Annotated target variants (`--muttargs`)

A table of variants for which DCPs should be calculated. This may be a genome-wide annotation table (for example, `../data/muttargs5_noOL_RQC_format.txt.gz`) or an ASCEND-annotated subset of variants from one or more probands. Raw VCF files must first be annotated using the ASCEND preprocessing workflow; this script does not itself annotate raw alleles with mutation targets.

Required columns:

| Column | Description |
| --- | --- |
| `ensembl_gene_id` | Ensembl gene identifier |
| `LOFTEE-flag` | Indicator of a high-confidence pLoF SNV |
| `Synonymous-flag` | Indicator of a synonymous variant |
| `AlphaMissense_MT` | Mutation-rate-transformed AlphaMissense score |
| `REVEL_MT` | Mutation-rate-transformed REVEL score |
| `PrimateAI-3D_MT` | Mutation-rate-transformed PrimateAI-3D score |

If present, `Frameshift-indel-flag` is used to identify candidate frameshift indels, which are evaluated using the pLoF model. The `_MT` columns must contain the ASCEND mutation-rate-transformed scores, not the original raw pathogenicity scores. A missense score is used when its transformed value is finite and strictly between zero and one.

For in-cohort annotation (`--target-count 0`), the target table must also contain `#CHROM`, `POS`, `REF`, and `ALT` for matching variants to the reference table. Matching includes the Ensembl gene identifier.

### 2. Reference cohort observed variants (`--ref-variants`)

A table containing annotated variants observed in the selected reference cohort, such as an ASCEND `*_observed_variants.tsv` file.

Required columns:

```text
ensembl_gene_id
AlphaMissense_MT
REVEL_MT
PrimateAI-3D_MT
```

For in-cohort annotation, `#CHROM`, `POS`, `REF`, and `ALT` are also required, and the combined variant/gene keys in the reference table must be unique.

`SAMPLE_RECURRENCE` may be present. In the current implementation, missense reference counts and score likelihoods are based on rows with valid transformed scores, rather than on recurrence-weighted copies of those rows. A warning is issued when recurrence exceeds one. This follows the convention used in the diagnostic implementation on which the script is based.

### 3. Reference cohort gene-level results (`--ref-sumstats`)

A per-gene ASCEND results table, such as a `*_sumstats_results.txt` file.

Required columns:

| Column | Description |
| --- | --- |
| `ENS_ID` | Unique Ensembl gene identifier |
| `syn_varN` | Observed synonymous variant count |
| `LoF_total_varN` | Combined observed pLoF SNV and frameshift indel count (or SNV-only count if indels were not analyzed) |
| `LoF_total_lambda` | Corresponding combined pLoF mutation expectation on the ASCEND per-observed-synonymous-variant scale |
| `LoF_enrich_lambda` | Cohort-scaled Poisson expectation used for the pLoF enrichment test |
| `AM_lambda` | Gene-level mutation expectation for AlphaMissense-scored variants |
| `REVEL_lambda` | Gene-level mutation expectation for REVEL-scored variants |
| `PAI_lambda` | Gene-level mutation expectation for PrimateAI-3D-scored variants |

The script uses ASCEND's existing combined pLoF count and mutation expectation; it does not independently estimate frameshift mutation rates. The missense mutation expectations are scaled internally by the total number of observed synonymous variants in the reference cohort.

Missing observed pLoF counts are interpreted as zero when both associated mutation expectations are finite. Missing mutation-rate information remains missing. The genome-wide synonymous count must be positive.

## Basic usage

The commands below assume the current working directory is `diag/`.

### Annotate variants from an independent proband

```bash
python ASCEND_Diag.py \
    --muttargs target_variants.tsv.gz \
    --ref-variants NDD_ref_var_info.txt.gz \
    --ref-sumstats NDD_ref_sum_stats.txt.gz \
    --output target_variants_NDD_DCP.tsv.gz \
    --colname NDD \
    --target-count 1 \
    --p-d 0.01 \
    --p-null 0.3 \
    --no-precompute
```

`--target-count 1` is the default and is intended for a hypothetical incoming variant that is not already included in the reference cohort. `--no-precompute` avoids calculating missense posteriors for every gene in the reference when only a small target table is being annotated.

The prevalence and pLoF misannotation values above are explicit example settings. Users should select values appropriate to their phenotype and annotation scheme.

### Genome-wide annotation

To calculate DCPs for the genome-wide ASCEND coding-SNV annotation table, use the same model with eager gene-level precomputation (the default):

```bash
python ASCEND_Diag.py \
    --muttargs ../data/muttargs5_noOL_RQC_format.txt.gz \
    --ref-variants NDD_ref_var_info.txt.gz \
    --ref-sumstats NDD_ref_sum_stats.txt.gz \
    --output NDD_genomewide_DCP.tsv.gz \
    --colname NDD \
    --target-count 1 \
    --p-d 0.01 \
    --p-null 0.3
```

To use another reference phenotype, substitute the matching pair of reference files, set `--colname` to the appropriate prefix, and specify the corresponding phenotype prevalence. The output of one run in the default output format can be used as the input of the next run with a different prefix to accumulate DCP columns for multiple phenotypes.

### Annotate variants already included in the reference cohort

```bash
python ASCEND_Diag.py \
    --muttargs NDD_ref_var_info.txt.gz \
    --ref-variants NDD_ref_var_info.txt.gz \
    --ref-sumstats NDD_ref_sum_stats.txt.gz \
    --output NDD_in_cohort_DCP.tsv.gz \
    --colname NDD \
    --target-count 0 \
    --p-d 0.01 \
    --p-null 0.3
```

`--target-count 0` uses the existing reference variant count and, for missense variants, removes the focal variant's score likelihood before applying its focal score update. This avoids using that score twice. Use this mode only for variants already represented in the reference cohort, with matching variant keys and transformed scores. For independent incoming variants, use `--target-count 1` instead.

## Diagnostic model

### Predicted loss-of-function variants

The pLoF DCP is estimated from the gene-level observed and expected pLoF counts, the assumed phenotype prevalence (`--p-d`), and the assumed pLoF misannotation probability (`--p-null`). When frameshift indels have been included in the reference ASCEND analysis, their counts and mutation expectations are combined with those of pLoF SNVs. All qualifying pLoF variants within a gene share the same DCP for a given reference model and target-count setting.

### Missense variants

For each of AlphaMissense, REVEL and PrimateAI-3D, ASCEND-Diag combines gene-level missense enrichment, the distribution of observed transformed missense scores in the reference cohort, and a genome-wide Beta hyperprior fitted using the NDD reference data. The pathogenic score density is modeled as a mixture of two Beta distributions; the benign transformed score density is uniform.

Let `T` denote the gene-level causal fraction and `f_P(x)` the pathogenic density of a transformed score `x`. The missense DCP is calculated as:

```text
DCP(x) = E[T | reference] * f_P(x)
         / (1 - E[T | reference] + E[T | reference] * f_P(x))
```

In the independent-variant setting, the gene-level posterior uses the reference scores and an enrichment count that includes one hypothetical incoming observation. The focal score is then incorporated through the above update. In the in-cohort setting, the focal score likelihood is removed from the gene-level posterior before the focal update.

The fitted pathogenic mixture parameters and NDD hyperprior parameters are included in the script. The hyperpriors are not refitted separately for each incoming reference cohort. The built-in pathogenic mixture parameters are stored to six decimal places; full-precision or alternative parameters may be supplied via JSON files (see below).

## Command-line options

| Option | Description |
| --- | --- |
| `--muttargs` | Annotated target-variant table (required) |
| `--ref-variants` | Reference cohort observed-variant table (required) |
| `--ref-sumstats` | Reference cohort per-gene results table (required) |
| `--output` | Output TSV; a `.gz` suffix enables gzip compression (required) |
| `--colname` | Prefix for the default DCP columns, e.g. `NDD` (default: no prefix); alias: `--cohort-prefix` |
| `--target-count` | `1` for an independent incoming variant (default); `0` for a variant already counted in the reference cohort |
| `--p-d` | Assumed phenotype prevalence (default: 0.01; must be between 0 and 1, exclusive) |
| `--p-null` | Assumed pLoF misannotation probability (default: 0.0; at least 0 and less than 1) |
| `--output-format` | `legacy` (default), `modern`, or `both` |
| `--with-ci` | Also calculate missense 95% posterior credible-interval endpoints; use `modern` or `both` to retain them |
| `--no-precompute` | Calculate gene-level missense posteriors on demand rather than precomputing them for all reference genes |
| `--chunksize` | Number of target rows per I/O chunk (default: 50,000) |
| `--grid-points` | Number of points in the posterior integration grid (default: 4,001) |
| `--cache-genes` | Maximum number of cached gene/score posteriors in in-cohort mode (default: 96) |
| `--pathogenic-params-json` | Override the fitted pathogenic two-Beta mixture parameters |
| `--hyperpriors-json` | Override the NDD-fitted Beta hyperprior parameters |
| `--gene-table-out` | Optional per-gene, per-score posterior summary table |
| `--quiet` | Suppress informational progress messages |

For the complete command-line help:

```bash
python ASCEND_Diag.py --help
```

### Custom model parameters

The optional JSON files use `AlphaMissense_MT`, `REVEL_MT`, and `PrimateAI-3D_MT` as keys. Each value in the pathogenic-parameter file is an array `[a1, b1, a2, b2, pi]`, defining the density `(1-pi) * Beta(a1,b1) + pi * Beta(a2,b2)`. Each value in the hyperprior file is an array `[alpha, beta]` defining the corresponding Beta hyperprior.

Unless an alternative model is intended, the built-in fitted parameters should be retained.

## Output

ASCEND-Diag writes the original target-variant table with additional columns appended. Missing or unavailable estimates are represented by `NA`.

### Default output (`--output-format legacy`)

Three final DCP columns are added per run. With `--colname NDD`, these are:

```text
NDD_PP_AlphaMissense_MT_4
NDD_PP_REVEL_MT_4
NDD_PP_PrimateAI-3D_MT_4
```

The `_4` suffix is retained for compatibility with the ASCEND-Diag variant-level data distributed on Zenodo. For missense variants, each column contains the corresponding score-specific hyperprior-adjusted DCP estimate. For qualifying pLoF variants, the same enrichment-based pLoF DCP is reported in all three columns. Synonymous variants and variants without the necessary reference or score information receive `NA` where an estimate cannot be calculated.

### Detailed output (`--output-format modern` or `both`)

The detailed output includes the following additional statistics:

| Column or pattern | Description |
| --- | --- |
| `pLoF_DCP` | pLoF diagnostic causal probability |
| `pLoF_DCP_CI_low`, `pLoF_DCP_CI_high` | 95% posterior credible-interval endpoints for pLoF DCP |
| `AM_DCP`, `REVEL_DCP`, `PAI_DCP` | Final missense DCP for each score |
| `*_DCP_no_hyperprior` | Missense DCP estimated without the fitted Beta hyperprior |
| `*_DCP_score_corrected` | Missense DCP based on the hyperprior and reference score likelihood without the gene-level enrichment term |
| `*_DCP_CI_low`, `*_DCP_CI_high` | Missense 95% posterior credible-interval endpoints, when `--with-ci` is supplied |
| `pLoF_status`, `AM_status`, `REVEL_status`, `PAI_status` | Status fields indicating successful inference or reasons why an estimate is unavailable |

`modern` reports the detailed columns without the three legacy-compatible columns; `both` includes both sets. The detailed columns do not receive a phenotype prefix, so separate outputs are recommended when using these modes for different reference phenotypes.

## Notes and limitations

- DCPs are conditional on the reference cohort and the assumptions of the ASCEND-Diag model. The incoming proband should be ascertained under a phenotype comparable to that of the reference cohort.
- DCPs are not penetrance estimates or generic, phenotype-independent probabilities of variant pathogenicity. Estimates for different phenotypes or different missense scores are not mutually exclusive probabilities and need not sum to one.
- Diagnostic estimates depend on the accuracy of mutation rates, functional annotations, fitted score distributions, and the phenotype prevalence and pLoF misannotation parameters. Selection of genes based on association evidence from the same data may introduce winner's curse; independent reference data are preferable for evaluation when available.
- ASCEND-Diag is research-use software. Its output should not be used as the sole basis for clinical diagnosis or medical management.

## Data availability

Genome-wide precomputed DCPs (`var_diag_probs.txt.gz`) and their column descriptions are distributed via the ASCEND Zenodo deposit, linked in the [main README](../README.md). An interactive browser is available at <https://genetics.bwh.harvard.edu/ascend-diag/>.
