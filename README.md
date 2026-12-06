# ASCEND

**ASCEND (Association Statistics for Clustering and ENrichment of De novo variants)** is a Python tool for gene-level association testing using observed *de novo* variation. ASCEND integrates evidence from predicted loss-of-function (pLoF) variant enrichment, missense variant enrichment and missense variant clustering, and performs weighted false-discovery rate (FDR) control.

ASCEND supports both single-cohort analyses and meta-analysis of multiple cohorts using shareable gene-level summary statistics. Variant-level data can be processed locally, allowing cohorts to contribute to a meta-analysis without sharing individual-level genotypes or complete variant lists. A standalone, dependency-free Python 2.7/3 preprocessor is provided for this purpose.

**ASCEND-Diag** is a companion tool for estimating variant-level diagnostic causal probabilities (DCPs) using disease-specific reference cohorts, gene-level enrichment and variant-level annotations. Its implementation and usage are described in [diag/README.md](diag/README.md).

## Installation

ASCEND requires Python 3.10 or later and NumPy, SciPy and pandas. To obtain the code, download the repository from GitHub or clone it:

```bash
git clone https://github.com/hms-dbmi/ASCEND.git
cd ASCEND
```

Create a conda environment and install the dependencies:

```bash
conda create -n ascend python=3.10 'numpy>=2.0' 'scipy>=1.14' 'pandas>=2.0'
conda activate ascend
```

Alternatively, install the dependencies in an existing Python environment:

```bash
pip install -r requirements.txt
```

The previously documented analysis environment used Python 3.10.18, NumPy 2.2.6, SciPy 1.14.0 and pandas 2.3.2.

The standalone `src/python2and3_preprocess.py` script requires only the Python standard library and is designed for Python 2.7 and Python 3. It does not require the environment described above.

## Reference data

Large reference files for the gene-discovery pipeline are distributed separately through [Zenodo][zenodo]. Download `ASCEND_data_dir.zip` from the version corresponding to this software release. The revised archive includes the updated gene-level FDR weights and coding-position counts needed for frameshift indel analysis.

Download the archive and unpack it into the repository root:

```bash
unzip ASCEND_data_dir.zip
```

The main pipeline uses the following reference files in `data/`:

| File | Description |
| --- | --- |
| `muttargs5_noOL_RQC_format.txt.gz` | Variant annotations and mutation-rate-transformed scores |
| `BY_GENE_MR_5.txt.gz` | Gene-level mutation-rate expectations |
| `ENS_ID2Gene_ID.txt.gz` | Ensembl gene ID to gene name mapping |
| `ALLVARS_MR_dist_by_pos5.txt.gz` | Mutation-rate-scaled missense position reference |
| `Uprod_dists.txt.gz` | Reference distributions for permutation-based clustering |
| `gene_wFDR_weights_Sfacs50_quant.tsv` | Gene-level weights for weighted FDR |
| `dominant_genes_ENS.txt` | Ensembl IDs used to annotate dominant disease genes |
| `coding_positions_by_gene.tsv.gz` | Gene-level coding-position counts (`ENS_ID`, `posN`); required for frameshift indel analysis |

The standalone synonymous allele recurrence analysis additionally requires a synonymous mutation-rate count table (e.g. `synonymous_counts_by_MR.tsv`; see below). This is an optional reference for that analysis, not a requirement of the core gene-discovery pipeline.

By default, `ASCEND_main.py` looks for reference files in `../data` relative to the script itself. Use `--data_dir` to specify an alternative directory, or the individual reference-file options shown by `--advanced-help`.

## Quick start

All commands below assume that the current working directory is the repository root.

### Single-cohort analysis

Run ASCEND using a VCF-like file containing observed *de novo* variants:

```bash
python src/ASCEND_main.py --i cohort.vcf.gz --o cohort_out --verbose
```

To include short candidate frameshift indels in the pLoF burden test:

```bash
python src/ASCEND_main.py --i cohort.vcf.gz --o cohort_out \
    --include_indels --verbose
```

To additionally run synonymous variant quality-control tests:

```bash
python src/ASCEND_main.py --i cohort.vcf.gz --o cohort_out \
    --include_indels --synonymous_qc --verbose
```

### Analysis from summary statistics

ASCEND accepts both observed per-gene summary statistics and reference-annotated summary statistics produced by the pipeline. The input type is detected automatically.

```bash
python src/ASCEND_main.py --i cohort_sumstats.tsv --o cohort_out
```

For example, the joined, reference-annotated summary statistics from an earlier ASCEND run can be analyzed again without preprocessing the VCF:

```bash
python src/ASCEND_main.py --i cohort_out_sumstats.txt --o cohort_reanalysis
```

If the input contains frameshift indel data and these variants are to be included in the burden test, also supply `--include_indels`.

### Meta-analysis of multiple cohorts

Supply a comma-separated list of input files to `--i` (without spaces, or quote the entire list):

```bash
python src/ASCEND_main.py \
    --i cohort1_sumstats.tsv,cohort2_sumstats.tsv,cohort3_sumstats.tsv \
    --o meta_analysis --include_indels --synonymous_qc --verbose
```

Multiple VCF-like files, multiple summary-statistics files, or a combination of the two can be supplied. ASCEND adds reference annotations as needed, sums the observed per-gene counts and missense score statistics, concatenates the observed missense positions, and calculates association statistics on the combined data. It does not combine cohort-level association P-values.

Use non-overlapping cohorts, consistent genome builds and the same ASCEND reference annotations. For indel-enabled meta-analysis, prepare all constituent cohorts with frameshift indel inclusion enabled. The software does not deduplicate samples across input cohorts.

## Input files

### Variant-level input

ASCEND accepts plain-text (`.vcf`) or gzip-compressed (`.vcf.gz`) VCF-like files with chromosome, position, reference allele and alternate allele in standard VCF columns (1, 2, 4 and 5, respectively). Input variants must use the same genome build and chromosome naming convention as the annotation table.

Each non-header variant row represents one observed *de novo* allele. Repeated occurrences of the same allele must be represented by repeated rows. ASCEND does not extract *de novo* events from sample genotypes, so input variants should already have been called and filtered. Use biallelic, sequence-resolved records.

SNVs are matched to the packaged ASCEND annotation table by exact chromosome-position-reference-alternate identity. Variants not represented in the reference do not contribute to the corresponding SNV statistics.

By default, indels are excluded. With `--include_indels`, candidate frameshift indels are identified by an absolute REF/ALT length difference greater than zero, less than 30 nucleotides, and not divisible by three. They are assigned to genes using the chromosome-position coordinate in the ASCEND annotation table. The length threshold can be changed with `--max_indel_length`. The resulting counts are separate from the pLoF SNV counts in the summary statistics and are combined with them for association testing.

### Observed summary-statistics input

The observed summary-statistics format is a tab-separated file with one row per represented gene and the following columns:

| Column | Description |
| --- | --- |
| `ENS_ID` | Ensembl gene identifier |
| `AM_y` | Sum of mutation-rate-transformed AlphaMissense scores |
| `REVEL_y` | Sum of mutation-rate-transformed REVEL scores |
| `PAI_y` | Sum of mutation-rate-transformed PrimateAI-3D scores |
| `Lof_varN` | Number of observed pLoF SNVs |
| `indel_varN` | Number of observed candidate frameshift indels |
| `syn_varN` | Number of observed synonymous variants |
| `missense_positions` | Comma-separated genomic positions of observed scored missense variants, including repeated positions for recurrent observations |

Missing values are represented by `NA`. Counts and score sums incorporate variant recurrence. These score sums are computed from the ASCEND annotation table, not directly from raw pathogenicity prediction scores.

Older observed summary-statistics files without `indel_varN` can still be used for SNV-only analyses. When using frameshift information, preserve the `indel_varN` column and specify `--include_indels` during the association analysis. The main pipeline also accepts its own reference-annotated summary-statistics output.

## Standalone preprocessing (Python 2.7 and Python 3)

For users who cannot install the full ASCEND environment, `python2and3_preprocess.py` provides a standalone implementation of the preprocessing step. Only the variant annotation reference is needed. The script can be copied to a protected computing environment together with that reference file.

```bash
python src/python2and3_preprocess.py \
    --i cohort.vcf.gz --o cohort \
    --annotation data/muttargs5_noOL_RQC_format.txt.gz \
    --include_indels
```

The script produces `cohort_sumstats.tsv`, which can be used directly by `ASCEND_main.py` or combined with summary statistics from other cohorts. By default, it does not produce a variant-level output file. Add `--write_variants` to also produce `cohort_variants.tsv` if a local variant-level analysis is needed.

Only share outputs permitted by the applicable data-access and privacy policies. Gene-level summary statistics include missense variant positions; review these fields before sharing. The optional variant table is not required for gene-level meta-analysis.

## Association statistics

ASCEND calculates three broad classes of gene-level association evidence:

1. **pLoF enrichment:** a one-sided Poisson test comparing the observed pLoF burden with the mutation-rate expectation. With `--include_indels`, frameshift indel counts and expectations are added to those of pLoF SNVs. Frameshift mutational target size is approximated by the number of coding positions and scaled using the observed cohort-wide frameshift-to-pLoF SNV ratio.
2. **Missense enrichment:** Poisson-Irwin-Hall tests based on mutation-rate-transformed AlphaMissense, REVEL and PrimateAI-3D scores. The three missense enrichment P-values are combined using the Cauchy combination test (CCT).
3. **Missense clustering:** a test of the spatial distribution of observed missense variants using mutation-rate-scaled positions. The default uses the Gamma approximation; alternative chi-squared and permutation-based calculations are available.

Mutation-rate expectations are scaled by the total observed synonymous variant count by default. The `--syn_N` option allows the scaling count to be supplied explicitly.

The three broad evidence classes are combined using Fisher's method with equal component weights. The default, `fisher_discrete`, accounts for the discrete distribution of the Poisson burden P-value in the combination null. The other available options are `fisher` (conventional Fisher combination) and `fisher_restricted` (the Poisson component is omitted when the observed burden count is zero).

Unequal weighting of the association components is not used. This is distinct from gene-level weighting for multiple-testing correction, which is retained.

## Weighted FDR and gene censoring

By default, ASCEND performs weighted Benjamini-Hochberg (BH) correction using the packaged gene-level constraint-based weights. An alternative weight file may be supplied with `--gene_constraint_file`. The weight file is a TSV with columns `ENS_ID` and `lowCI_95_wFDR_weight_2beta`; genes absent from the file receive a weight of one.

The weighted ranking statistic is `FCT_all_Qval = FCT_all_Pval / wFDR_weight`. Despite its historical name, `FCT_all_Qval` is **not** a BH-adjusted FDR value. The adjusted value is reported in `FCT_all_wFDR`.

To perform censored weighted BH, supply a headerless, one-column file of Ensembl gene IDs to be excluded from that multiple-testing procedure (for example, a prespecified list of genes associated with clonal expansion or clonal hematopoiesis):

```bash
python src/ASCEND_main.py --i cohort_sumstats.tsv --o cohort_out \
    --include_indels --censor_genes_file excluded_genes.txt \
    --normalize_weights
```

The ordinary weighted BH results remain in the output. The additional `FCT_all_cens_wFDR` column contains adjusted values calculated after removing the listed genes from the testing set. Censored genes receive `NA` in that column. The censoring list is user-supplied; no list is applied automatically.

`--normalize_weights` rescales the weights to have mean one over the relevant testing set before BH. To add Boolean rejection flags at a specified FDR threshold, use `--add_reject_flags --alpha 0.01`, for example. Adjusted FDR values are reported independently of this flag threshold.

## Synonymous variant quality control

ASCEND includes two complementary QC utilities based on synonymous variants.

### Gene-level QC

The `synonymous_qc.py` module performs three analyses using per-gene synonymous counts and mutation-rate expectations:

- A test for an excess of genes with at least two synonymous variants.
- A negative binomial overdispersion analysis.
- A Monte Carlo L1 test comparing the observed histogram of synonymous counts per gene with the expected histogram under a conditional multinomial null.

These tests can be run as part of the main pipeline using `--synonymous_qc`. They can also be run independently on reference-annotated summary statistics or ASCEND association results containing `syn_lambda` and `syn_varN`:

```bash
python src/synonymous_qc.py --i cohort_out_sumstats.txt \
    --o cohort_qc --n_sim 1000
```

For a meta-analysis, individual cohorts may be assessed separately as well as after merging. The tests are intended to flag potential departures from the mutation-rate model, including those arising from sample overlap or technical differences between cohorts; they do not themselves remove samples or genes.

### Synonymous allele recurrence QC

The `synonymous_recurrence.py` script evaluates excess recurrence of individual synonymous alleles and provides a model-based estimate of the fraction of duplicated samples. Unlike gene-level QC, it requires allele-level recurrence information or a recurrence histogram.

Run it on observed-variant tables generated by ASCEND:

```bash
python src/synonymous_recurrence.py \
    --syn-cnt-file data/synonymous_counts_by_MR.tsv \
    --output-prefix recurrence_qc \
    cohort1_observed_variants.tsv cohort2_observed_variants.tsv
```

The script aggregates identical alleles across the supplied files using the `SAMPLE_RECURRENCE` column. The synonymous mutation-rate count file must contain two tab-separated columns, without a header: the number of synonymous alleles in each mutation-rate bin (`N`) and the corresponding mutation rate (`MR`). Use a reference table corresponding to the analyzed mutation targets.

Alternatively, supply an aggregate recurrence histogram directly. Keys denote the number of occurrences of an allele and values denote the number of distinct synonymous alleles with that recurrence:

```bash
python src/synonymous_recurrence.py \
    --syn-cnt-file data/synonymous_counts_by_MR.tsv \
    --recurrence-hist '{1:12447,2:69,3:5,5:1,6:1}' \
    --output-prefix recurrence_qc
```

The default count model is Poisson. A negative binomial model with variance `(1 + overdisp_param) * mean` can be specified using `--overdisp-param`. The duplicate-fraction estimate is model-dependent and should be interpreted as a QC diagnostic rather than a direct identification of overlapping samples.

## Output files

The main pipeline writes tab-separated files using the prefix supplied with `--o`. The principal outputs are:

| File | Description |
| --- | --- |
| `<prefix>_sumstats.txt` | Combined, reference-annotated gene-level summary statistics |
| `<prefix>_component_pvals.tsv` | Summary statistics with component association P-values |
| `<prefix>_sumstats_results.txt` | Final combined P-values and weighted FDR results |

For each VCF input, observed summary statistics (`<prefix>_<input_name>_observed_sumstats.tsv`) and observed variant annotations (`<prefix>_<input_name>_observed_variants.tsv`) are also written. Use `--no_variant_tables` to suppress the latter. The pipeline additionally writes intermediate reference-annotated files when reference annotation is needed.

The main association result columns include:

| Column | Description |
| --- | --- |
| `LoF_total_varN` | Observed count used in the pLoF burden test |
| `LoF_total_lambda` | Combined pLoF mutation-rate expectation per unit of synonymous count |
| `LoF_enrich_lambda` | Scaled Poisson mean used for the pLoF burden test |
| `indel_lambda` | Frameshift mutation-rate expectation, when indel analysis is enabled |
| `LoF_enrich_Pval` | pLoF enrichment P-value |
| `AM_MisEnrich_Pval`, `REVEL_MisEnrich_Pval`, `PAI_MisEnrich_Pval` | Score-specific missense enrichment P-values |
| `CCT_mis_enrich_Pval` | Combined missense enrichment P-value |
| `Missense_Clust_Pval` | Missense clustering P-value |
| `FCT_all_Pval` | Overall combined association P-value |
| `wFDR_weight` | Gene-level FDR weight |
| `FCT_all_Qval` | Weighted P-value used for ranking genes |
| `FCT_all_wFDR` | Weighted BH-adjusted value |
| `censor_flag`, `FCT_all_cens_wFDR` | Censoring indicator and censored weighted BH-adjusted value, when requested |

The final output is sorted by `FCT_all_Qval` when weighted FDR is calculated, or by `FCT_all_Pval` otherwise (when combination is enabled).

With `--synonymous_qc`, the main pipeline additionally writes:

- `<prefix>_synonymous_qc_summary.tsv`
- `<prefix>_synonymous_histogram.tsv`
- `<prefix>_synonymous_nb_top_genes.tsv`

The standalone recurrence tool writes `<output-prefix>_summary.tsv` and either `<output-prefix>_aggregated_synonymous_sites.tsv` (allele-level input) or `<output-prefix>_recurrence_histogram.tsv` (histogram input) when `--output-prefix` is provided.

## Command-line options

To display the main and advanced options:

```bash
python src/ASCEND_main.py --help
python src/ASCEND_main.py --advanced-help
```

Selected options are listed below. All options not shown here are described in the advanced help.

| Option | Description |
| --- | --- |
| `--i` | Comma-separated input VCF and/or summary-statistics files (required) |
| `--o` | Output prefix (required) |
| `--include_indels` | Include candidate frameshift indels (off by default) |
| `--max_indel_length` | Exclusive upper bound on indel length (default: 30) |
| `--combine_method` | `fisher_discrete` (default), `fisher`, or `fisher_restricted` |
| `--clust_method` | `gamma` (default), `chi2`, or `permut` |
| `--m` | Minimum number of missense variants for clustering (default: 2) |
| `--suppress_clust` | Skip the clustering test |
| `--syn_N` | Override the synonymous count used for mutation-rate scaling |
| `--sumstats_stage` | `auto` (default), `observed`, or `reference` |
| `--data_dir` | Alternative reference-data directory |
| `--coding_positions_file` | Alternative coding-position count reference |
| `--no_variant_tables` | Suppress observed variant tables |
| `--gene_constraint_file` | Alternative gene-level FDR weight file |
| `--censor_genes_file` | Headerless list of Ensembl gene IDs for censored weighted BH |
| `--normalize_weights` | Normalize gene-level weights to mean one before BH (off by default) |
| `--skip_fdr` | Skip weighted FDR calculation |
| `--synonymous_qc` | Run gene-level synonymous QC |
| `--syn_qc_n_sim` | Number of Monte Carlo simulations for synonymous histogram QC (default: 1000) |
| `--verbose` | Print progress and diagnostic information |

## Auxiliary utility

`subtract_variants.py` subtracts observations in one VCF-like file from another while preserving recurrence. For example, if an allele is observed three times in the first file and once in the second, it is retained twice in the output:

```bash
python src/subtract_variants.py cohort_full.vcf.gz cohort_subset.vcf.gz \
    --output cohort_difference.vcf.gz --verbose
```

The script operates on exact chromosome-position-reference-alternate identity. It does not identify overlapping individuals from genotype data.

## Example

Two example VCF-like datasets (`test_vars1.vcf.gz` and `test_vars2.vcf.gz`), each containing 1,000 randomly selected variants including indels, are provided in [example/](example/). To check the installation and run the example workflow:

```bash
python check_setup.py
cd example
bash lazy-test.sh
```

The example demonstrates SNV-only and frameshift-enabled analyses, standalone preprocessing, summary-statistics meta-analysis, alternative clustering methods, and synonymous QC. The allele-level recurrence example requires the additional synonymous mutation-rate count table. If that file is unavailable, omit the recurrence step. Outputs are written to `example/results/`. See [example/README.md](example/README.md) for details.

## ASCEND-Diag

ASCEND-Diag estimates the diagnostic causal probability of an observed *de novo* variant for a specified phenotype. For pLoF variants (including candidate frameshift indels), it uses the gene-level burden and corresponding mutation expectation. For missense variants, it integrates gene-level enrichment, mutation-rate-transformed pathogenicity scores, and fitted Beta hyperpriors.

The [diag/](diag/) directory contains `ASCEND_Diag.py` and matched, gzip-compressed reference cohort variant tables and gene-level results for NDD, ASD, CHD and DEE. It uses the same Python dependencies as ASCEND.

For example, from the repository root, annotate a table of variants from an independent proband using the NDD reference cohort:

```bash
python diag/ASCEND_Diag.py \
    --muttargs target_variants.tsv.gz \
    --ref-variants diag/NDD_ref_var_info.txt.gz \
    --ref-sumstats diag/NDD_ref_sum_stats.txt.gz \
    --output target_variants_NDD_DCP.tsv.gz \
    --colname NDD --target-count 1 \
    --p-d 0.01 --p-null 0.3 --no-precompute
```

The target variants must be annotated using the ASCEND annotation conventions. The prevalence and pLoF misannotation parameters shown above are example settings. See [diag/README.md](diag/README.md) for input specifications, model parameters, in-cohort inference, output formats and further examples.

## Reproducibility

Scripts used to reproduce the analyses presented in the manuscript are provided in the [reproducibility/](reproducibility/) directory, which has its own README and is separate from the ASCEND software package.

## Data availability

The [ASCEND Zenodo deposit][zenodo] contains:

- `ASCEND_data_dir.zip`: reference files required to run ASCEND;
- `GeneInfo.tsv.gz`: precomputed gene-level annotations and ASCEND association statistics;
- `GeneInfo_README.txt`: description of the gene-level table;
- `var_diag_probs.txt.gz`: precomputed ASCEND-Diag diagnostic causal probabilities for coding SNVs;
- `var_diag_probs_README.txt`: description of the variant-level table.

An interactive browser for exploring ASCEND association statistics and ASCEND-Diag diagnostic causal probabilities is available at <https://genetics.bwh.harvard.edu/ascend-diag/>.

## License and contact

ASCEND is distributed under the [MIT License](LICENSE). For questions, bug reports or feature requests, please use the [GitHub Issues](https://github.com/hms-dbmi/ASCEND/issues) page.

<!-- Replace the link below with the revised version-specific DOI (or the concept DOI) once confirmed. -->
[zenodo]: https://zenodo.org/records/24671071
