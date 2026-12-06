#!/usr/bin/env bash
# Run the ASCEND gene-discovery example using two small variant cohorts.
set -euo pipefail

# Resolve paths relative to this script, regardless of the working directory.
EXAMPLE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$EXAMPLE_DIR"
PYTHON="${PYTHON:-python3}"
SRC=../src
DATA=../data
OUT=results

# The two example datasets distributed with ASCEND.
VCF1=test_vars1.vcf.gz
VCF2=test_vars2.vcf.gz
if [[ ! -f "$VCF1" || ! -f "$VCF2" ]]; then
    echo "Both test_vars1.vcf.gz and test_vars2.vcf.gz must be present in example/." >&2
    exit 1
fi

mkdir -p "$OUT"

# 1. Single-cohort analysis, excluding indels (default settings).
echo "[1/7] SNV-only analysis"
"$PYTHON" "$SRC/ASCEND_main.py" \
    --i "$VCF1" --o "$OUT/cohort1_snv" --verbose

# 2. Single-cohort analysis including candidate frameshift indels and gene-level QC.
echo "[2/7] Frameshift-enabled analysis with synonymous QC"
"$PYTHON" "$SRC/ASCEND_main.py" \
    --i "$VCF1" --o "$OUT/cohort1" \
    --include_indels --synonymous_qc --verbose

# 3. Preprocess the second cohort using the standalone Python 2/3 script.
echo "[3/7] Portable preprocessing"
"$PYTHON" "$SRC/python2and3_preprocess.py" \
    --i "$VCF2" --o "$OUT/cohort2" \
    --annotation "$DATA/muttargs5_noOL_RQC_format.txt.gz" \
    --include_indels --write_variants

# 4. Meta-analyze the two cohorts using only observed gene-level summary statistics.
echo "[4/7] Summary-statistics meta-analysis"
"$PYTHON" "$SRC/ASCEND_main.py" \
    --i "$OUT/cohort1_test_vars1_observed_sumstats.tsv,$OUT/cohort2_sumstats.tsv" \
    --o "$OUT/meta" --include_indels --synonymous_qc --verbose

# 5-6. Reuse the reference-annotated meta-analysis input to demonstrate
# alternative clustering methods (no need to preprocess the VCFs again).
echo "[5/7] Chi-square clustering"
"$PYTHON" "$SRC/ASCEND_main.py" \
    --i "$OUT/meta_sumstats.txt" --o "$OUT/meta_chi2" \
    --include_indels --clust_method chi2 --verbose

echo "[6/7] Permutation-based clustering"
"$PYTHON" "$SRC/ASCEND_main.py" \
    --i "$OUT/meta_sumstats.txt" --o "$OUT/meta_permut" \
    --include_indels --clust_method permut --verbose

# 7. Allele-level synonymous recurrence QC across the two cohorts.
echo "[7/7] Synonymous recurrence QC"
"$PYTHON" "$SRC/synonymous_recurrence.py" \
    --syn-cnt-file "$DATA/synonymous_counts_by_MR.tsv" \
    --output-prefix "$OUT/recurrence" \
    "$OUT/cohort1_test_vars1_observed_variants.tsv" \
    "$OUT/cohort2_variants.tsv"

echo "ASCEND example completed. Outputs are in $EXAMPLE_DIR/$OUT/"
