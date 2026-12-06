# ASCEND example

This directory contains two small example VCF-like files, `test_vars1.vcf.gz` and `test_vars2.vcf.gz`, each containing 1,000 randomly selected variants, including indels. They are intended to illustrate the ASCEND gene-level association and summary-statistics meta-analysis workflows, rather than to represent real disease cohorts or reproduce the results described in the manuscript.

## Running the example

Install the Python dependencies and unpack the ASCEND reference data into `data/`, as described in the [main README](../README.md). From the repository root, check the installation:

```bash
python3 check_setup.py
```

Then run:

```bash
cd example
bash lazy-test.sh
```

The script uses `test_vars1.vcf.gz` and `test_vars2.vcf.gz` as its inputs. The script can also be run using a different Python executable, for example `PYTHON=python bash lazy-test.sh` in an activated environment. All generated files are written to `example/results/` (created automatically); repeated runs overwrite outputs with the same names.

## What the script demonstrates

1. **Single-cohort analysis (SNVs only).** Run ASCEND on the first example VCF with default settings. Indels are excluded.
2. **Single-cohort analysis including frameshift indels.** Repeat the analysis with `--include_indels`, combining candidate frameshift indels and pLoF SNVs in the LoF-like burden test. Run gene-level synonymous QC using `--synonymous_qc`.
3. **Portable preprocessing.** Convert the second example VCF into observed gene-level summary statistics using `python2and3_preprocess.py`, including candidate frameshift indels. The script uses only the Python standard library and is compatible with Python 2.7 and Python 3. An observed-variant table is also generated for recurrence QC.
4. **Summary-statistics meta-analysis.** Combine the observed summary statistics from both cohorts and calculate gene-level association statistics, weighted FDR and gene-level synonymous QC. No variant-level data are required for the meta-analysis itself. Both cohorts have been preprocessed with indels enabled.
5. **Chi-square clustering.** Reanalyze the reference-annotated meta-analysis summary statistics with `--clust_method chi2`.
6. **Permutation-based clustering.** Reanalyze the same summary statistics with `--clust_method permut`, using the packaged permutation distributions. The default analysis in the earlier steps uses the Gamma approximation.
7. **Synonymous allele recurrence QC.** Use the observed-variant tables from both cohorts to assess excess synonymous recurrence with `synonymous_recurrence.py`.

All association analyses use equal-weight discrete Fisher P-value combination and the packaged gene-level weights for weighted FDR by default.

## Example commands

The following commands illustrate the same workflows individually. Run them from `example/`.

### Single-cohort analysis

```bash
python3 ../src/ASCEND_main.py --i test_vars1.vcf.gz --o cohort1
```

Including candidate frameshift indels and synonymous QC:

```bash
python3 ../src/ASCEND_main.py --i test_vars1.vcf.gz --o cohort1_indels \
    --include_indels --synonymous_qc
```

### Meta-analysis

ASCEND can analyze multiple VCFs directly:

```bash
python3 ../src/ASCEND_main.py \
    --i test_vars1.vcf.gz,test_vars2.vcf.gz --o meta \
    --include_indels
```

Alternatively, preprocess each cohort separately using the portable preprocessor:

```bash
python3 ../src/python2and3_preprocess.py \
    --i test_vars1.vcf.gz --o cohort1_portable --include_indels

python3 ../src/python2and3_preprocess.py \
    --i test_vars2.vcf.gz --o cohort2_portable --include_indels
```

Combine the resulting observed summary statistics:

```bash
python3 ../src/ASCEND_main.py \
    --i cohort1_portable_sumstats.tsv,cohort2_portable_sumstats.tsv \
    --o meta_from_sumstats --include_indels --synonymous_qc
```

The standalone preprocessor can also be run with `python2.7` instead of `python3`. Only the full association pipeline and statistical QC tools require the Python 3 environment and the packages in `requirements.txt`.

### Alternative clustering approximations

Reuse the reference-annotated summary statistics generated above:

```bash
python3 ../src/ASCEND_main.py --i meta_from_sumstats_sumstats.txt \
    --o meta_chi2 --include_indels --clust_method chi2

python3 ../src/ASCEND_main.py --i meta_from_sumstats_sumstats.txt \
    --o meta_permut --include_indels --clust_method permut
```

## Output files

The principal outputs of `lazy-test.sh` are:

| File in `results/` | Description |
| --- | --- |
| `cohort1_snv_sumstats_results.txt` | Single-cohort SNV-only association results |
| `cohort1_sumstats_results.txt` | Single-cohort results including candidate frameshift indels |
| `cohort2_sumstats.tsv` | Observed gene-level summary statistics from portable preprocessing |
| `meta_sumstats.txt` | Combined reference-annotated gene-level summary statistics |
| `meta_sumstats_results.txt` | Meta-analysis results using the default Gamma clustering approximation |
| `meta_chi2_sumstats_results.txt` | Meta-analysis results using the chi-square clustering approximation |
| `meta_permut_sumstats_results.txt` | Meta-analysis results using permutation-based clustering |
| `cohort1_synonymous_qc_summary.tsv`, `meta_synonymous_qc_summary.tsv` | Gene-level synonymous QC results |
| `recurrence_summary.tsv` | Allele-level synonymous recurrence QC results |
| `recurrence_aggregated_synonymous_sites.tsv` | Aggregated synonymous allele recurrence information |

Additional intermediate files are produced during preprocessing and reference annotation, along with synonymous histogram and overdispersion QC outputs. The final association tables include component P-values, the combined P-value (`FCT_all_Pval`), the weighted P-value (`FCT_all_Qval`) and weighted BH-adjusted values (`FCT_all_wFDR`).

The example is a demonstration of the available analysis modes. Numerical results and QC statistics should not be interpreted as findings in a disease cohort.

See the [main ASCEND README](../README.md) for the full input/output specifications, reference data requirements and advanced options.
