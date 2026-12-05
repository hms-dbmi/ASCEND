#!/usr/bin/env python3
"""
synonymous_recurrence.py

Standalone synonymous per-position recurrence QC for ASCEND.

Takes one or more ASCEND *_observed_variants.tsv files, aggregates exact
variants across files, updates SAMPLE_RECURRENCE by summing recurrence for
the same CHROM/POS/REF/ALT allele, then runs the synonymous recurrence test.

The synonymous mutation-rate count file must be a headerless two-column TSV:

    N    MR

where N is the number of synonymous sites in a mutation-rate bin and MR is
the mutation rate for that bin.

Examples
--------
From ASCEND observed-variant files:

python synonymous_recurrence.py \
    --syn-cnt-file synonymous_counts_by_MR.tsv \
    cohort1_observed_variants.tsv \
    cohort2_observed_variants.tsv \
    cohort3_observed_variants.tsv

Or directly from a recurrence histogram:

python synonymous_recurrence.py \
    --syn-cnt-file synonymous_counts_by_MR.tsv \
    --recurrence-hist '{1:12447,2:69,3:5,5:1,6:1}'

Optional Negative Binomial overdispersion:
    --overdisp-param 0.2

This uses a Negative Binomial model satisfying:

    Var = (1 + overdisp_param) * mean

If --overdisp-param is omitted or set to 0, the original Poisson model is used.

The script also estimates the fraction of duplicate samples by maximum
likelihood from the excess synonymous recurrence and reports the interval
within 2 log-likelihood units of the MLE.

Optional output:
    --output-prefix qc/syn_recurrence

writes:
    qc/syn_recurrence_summary.tsv

For observed-variant input it also writes:
    qc/syn_recurrence_aggregated_synonymous_sites.tsv

For direct histogram input it instead writes:
    qc/syn_recurrence_recurrence_histogram.tsv

Dependencies:
    numpy
    pandas
    scipy
"""

from __future__ import print_function

import argparse
import ast
import os

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import binom, nbinom, poisson


CHROM_CANDIDATES = ("#CHROM", "CHROM", "chr", "chrom", "chromosome")
REQUIRED_VARIANT_COLUMNS = (
    "POS",
    "REF",
    "ALT",
    "Synonymous-flag",
    "SAMPLE_RECURRENCE",
)


def find_chrom_column(columns):
    for col in CHROM_CANDIDATES:
        if col in columns:
            return col
    raise ValueError(
        "Could not find chromosome column. Expected one of: {0}".format(
            ", ".join(CHROM_CANDIDATES)
        )
    )


def read_synonymous_count_file(filename):
    df = pd.read_csv(
        filename,
        sep="\t",
        header=None,
        names=["N", "MR"],
        usecols=[0, 1],
    )

    if df.empty:
        raise ValueError("Synonymous count file is empty: {0}".format(filename))

    df["N"] = pd.to_numeric(df["N"], errors="raise")
    df["MR"] = pd.to_numeric(df["MR"], errors="raise")

    if (df["N"] < 0).any():
        raise ValueError("Column N contains negative values.")
    if (df["MR"] < 0).any():
        raise ValueError("Column MR contains negative values.")

    total_N = df["N"].sum()
    norm_fac = (df["N"] * df["MR"]).sum()

    if total_N <= 0:
        raise ValueError("The synonymous count file contains no sites (sum N <= 0).")
    if norm_fac <= 0:
        raise ValueError(
            "The synonymous mutation-rate normalization factor is <= 0."
        )

    df["MR_scale_1"] = df["MR"] / norm_fac
    return df


def read_observed_variant_file(filename):
    df = pd.read_csv(filename, sep="\t")

    missing = [col for col in REQUIRED_VARIANT_COLUMNS if col not in df.columns]
    if missing:
        raise ValueError(
            "{0} is missing required column(s): {1}".format(
                filename,
                ", ".join(missing),
            )
        )

    chrom_col = find_chrom_column(df.columns)
    if chrom_col != "#CHROM":
        df = df.rename(columns={chrom_col: "#CHROM"})

    df["SAMPLE_RECURRENCE"] = pd.to_numeric(
        df["SAMPLE_RECURRENCE"],
        errors="raise",
    )

    if (df["SAMPLE_RECURRENCE"] < 0).any():
        raise ValueError(
            "SAMPLE_RECURRENCE contains negative values in {0}".format(filename)
        )

    return df


def aggregate_observed_variants(filenames):
    """
    Aggregate exact variants across any number of observed-variant files.

    Exact variant identity:
        #CHROM, POS, REF, ALT

    SAMPLE_RECURRENCE is summed across files.
    Other annotation columns are taken from the first occurrence.
    """
    if not filenames:
        raise ValueError("At least one observed-variant file is required.")

    frames = []

    for filename in filenames:
        df = read_observed_variant_file(filename)
        frames.append(df)

    combined = pd.concat(frames, ignore_index=True, sort=False)

    key_cols = ["#CHROM", "POS", "REF", "ALT"]

    first_rows = (
        combined
        .drop_duplicates(subset=key_cols, keep="first")
        .copy()
    )

    recurrence = (
        combined
        .groupby(key_cols, dropna=False, sort=False)["SAMPLE_RECURRENCE"]
        .sum()
        .reset_index()
        .rename(columns={"SAMPLE_RECURRENCE": "_aggregated_recurrence"})
    )

    aggregated = first_rows.merge(
        recurrence,
        on=key_cols,
        how="left",
        validate="one_to_one",
    )

    aggregated["SAMPLE_RECURRENCE"] = aggregated["_aggregated_recurrence"]
    aggregated = aggregated.drop(columns=["_aggregated_recurrence"])

    return aggregated


def select_synonymous_variants(df):
    syn_flag = pd.to_numeric(df["Synonymous-flag"], errors="coerce")
    syn = df.loc[syn_flag == 1].copy().reset_index(drop=True)

    if syn.empty:
        raise ValueError("No synonymous variants were found in the input file(s).")

    return syn



def parse_recurrence_histogram(hist_string):
    """
    Parse a recurrence histogram supplied on the command line.

    Example:
        {1:12447,2:69,3:5,5:1,6:1}

    Keys are recurrence counts and values are numbers of distinct sites.
    """
    try:
        obj = ast.literal_eval(hist_string)
    except (ValueError, SyntaxError) as exc:
        raise ValueError(
            "Could not parse --recurrence-hist as a dictionary: {0}".format(exc)
        )

    if not isinstance(obj, dict):
        raise ValueError("--recurrence-hist must evaluate to a dictionary.")

    if not obj:
        raise ValueError("--recurrence-hist cannot be empty.")

    histogram = {}

    for recurrence, n_sites in obj.items():
        # Reject bool explicitly because bool is a subclass of int.
        if isinstance(recurrence, bool) or isinstance(n_sites, bool):
            raise ValueError(
                "Recurrence histogram keys and values must be integers."
            )

        try:
            recurrence_int = int(recurrence)
            n_sites_int = int(n_sites)
        except (TypeError, ValueError):
            raise ValueError(
                "Recurrence histogram keys and values must be integers."
            )

        if recurrence_int != recurrence or n_sites_int != n_sites:
            raise ValueError(
                "Recurrence histogram keys and values must be exact integers."
            )

        if recurrence_int < 1:
            raise ValueError(
                "Recurrence histogram keys must be >= 1."
            )

        if n_sites_int < 0:
            raise ValueError(
                "Recurrence histogram site counts must be >= 0."
            )

        if n_sites_int == 0:
            continue

        histogram[recurrence_int] = (
            histogram.get(recurrence_int, 0) + n_sites_int
        )

    if not histogram:
        raise ValueError(
            "--recurrence-hist contains no sites with positive counts."
        )

    return dict(sorted(histogram.items()))


def recurrence_histogram_from_synonymous_df(df_syn):
    """Return {recurrence: number_of_sites} from a synonymous-site table."""
    recurrence = pd.to_numeric(
        df_syn["SAMPLE_RECURRENCE"],
        errors="raise",
    )

    if (recurrence < 1).any():
        raise ValueError(
            "All synonymous SAMPLE_RECURRENCE values must be >= 1."
        )

    if not np.all(np.equal(recurrence, np.floor(recurrence))):
        raise ValueError(
            "All synonymous SAMPLE_RECURRENCE values must be integers."
        )

    counts = recurrence.astype(int).value_counts().sort_index()

    return {
        int(k): int(v)
        for k, v in counts.items()
    }


def summarize_recurrence_histogram(histogram):
    """
    Convert a recurrence histogram into the sufficient observed quantities
    used by the recurrence test.
    """
    n_sites = int(sum(histogram.values()))
    n_vars = int(
        sum(
            recurrence * n_sites_at_recurrence
            for recurrence, n_sites_at_recurrence in histogram.items()
        )
    )
    n_recurrent = int(
        sum(
            n_sites_at_recurrence
            for recurrence, n_sites_at_recurrence in histogram.items()
            if recurrence > 1
        )
    )
    observed_max = int(max(histogram))

    return n_vars, n_sites, n_recurrent, observed_max



def count_pmf(k, mean, overdisp_param):
    """
    PMF for the per-site count model.

    overdisp_param = 0:
        Poisson(mean)

    overdisp_param > 0:
        Negative Binomial with

            E[X]   = mean
            Var[X] = (1 + overdisp_param) * mean

        scipy.stats.nbinom uses parameters (n, p), with

            mean = n * (1-p) / p
            var  = n * (1-p) / p**2

        Therefore:

            p = 1 / (1 + overdisp_param)
            n = mean / overdisp_param

        The shape parameter n is allowed to be non-integer.
    """
    if overdisp_param == 0:
        return poisson.pmf(k, mean)

    if mean == 0:
        k_arr = np.asarray(k)
        out = np.zeros_like(k_arr, dtype=float)
        out[k_arr == 0] = 1.0
        if np.ndim(k) == 0:
            return float(out)
        return out

    n = mean / overdisp_param
    p = 1.0 / (1.0 + overdisp_param)
    return nbinom.pmf(k, n, p)


def count_sf_zero(mean, overdisp_param):
    """Return P(X > 0) under the selected per-site count model."""
    if overdisp_param == 0:
        return poisson.sf(0, mean)

    if mean == 0:
        return 0.0

    n = mean / overdisp_param
    p = 1.0 / (1.0 + overdisp_param)
    return nbinom.sf(0, n, p)



def expected_recurrent_fraction(df_syn_cnt, n_variants, overdisp_param):
    """
    Expected fraction of observed synonymous sites that are recurrent under
    the mutation model, for a specified number of independent variant events.
    """
    if n_variants <= 0:
        raise ValueError("n_variants must be > 0.")

    nom = 0.0
    denom = 0.0

    for _, row in df_syn_cnt.iterrows():
        lam = row["MR_scale_1"] * n_variants
        n_sites_in_bin = row["N"]

        nom += count_pmf(1, lam, overdisp_param) * n_sites_in_bin
        denom += count_sf_zero(lam, overdisp_param) * n_sites_in_bin

    if denom <= 0:
        raise ValueError(
            "Expected number of observed synonymous sites is zero; "
            "cannot calculate recurrence probability."
        )

    return float(1.0 - nom / denom)


def duplicate_profile_loglik(
    duplicated_unique_fraction,
    df_syn_cnt,
    n_variants_observed,
    n_sites,
    n_recurrent,
    overdisp_param,
):
    """
    Binomial log-likelihood for the duplicate-sample fraction.

    Model
    -----
    Let q be the fraction of unique biological samples that have one
    duplicate copy in the input data.

    A de novo variant carried by such a sample is therefore observed twice.
    The observed variant-copy count is inflated by a factor (1 + q), so for a
    candidate q the expected number of independent mutation events is

        n_independent = n_variants_observed / (1 + q).

    If p0(q) is the expected recurrence probability from independent mutation
    at that mutation burden, then an otherwise singleton site becomes
    recurrent when its carrier is duplicated. Thus

        p_recurrent(q) = p0(q) + (1 - p0(q)) * q.

    The observed number of recurrent sites is modeled as

        Binomial(n_sites, p_recurrent(q)).

    This is intentionally the same recurrence-indicator likelihood underlying
    the existing synonymous recurrence test.
    """
    q = float(duplicated_unique_fraction)

    if q < 0.0 or q > 1.0:
        return -np.inf

    n_independent = n_variants_observed / (1.0 + q)

    p0 = expected_recurrent_fraction(
        df_syn_cnt,
        n_independent,
        overdisp_param,
    )

    p_recurrent = p0 + (1.0 - p0) * q

    # Avoid log(0) at numerical boundaries.
    eps = np.finfo(float).eps
    p_recurrent = min(max(p_recurrent, eps), 1.0 - eps)

    return float(
        binom.logpmf(
            n_recurrent,
            n_sites,
            p_recurrent,
        )
    )


def estimate_duplicate_fraction(
    df_syn_cnt,
    n_variants_observed,
    n_sites,
    n_recurrent,
    overdisp_param,
    loglik_drop=2.0,
):
    """
    Maximum-likelihood estimate of the duplicate fraction.

    Returns two equivalent parameterizations:

    1. Duplicated_unique_sample_fraction:
       q = duplicated biological samples / unique biological samples.

    2. Duplicate_record_fraction:
       d = extra duplicate records / all submitted sample records
         = q / (1 + q).

    The reported support interval contains parameter values whose profile
    log-likelihood is within `loglik_drop` units of the maximum. By default
    this is the requested 2-log-likelihood-unit interval.
    """
    if loglik_drop <= 0:
        raise ValueError("loglik_drop must be > 0.")

    def loglik(q):
        return duplicate_profile_loglik(
            q,
            df_syn_cnt=df_syn_cnt,
            n_variants_observed=n_variants_observed,
            n_sites=n_sites,
            n_recurrent=n_recurrent,
            overdisp_param=overdisp_param,
        )

    result = minimize_scalar(
        lambda q: -loglik(q),
        bounds=(0.0, 1.0),
        method="bounded",
        options={"xatol": 1e-12},
    )

    # Explicitly compare the boundaries because bounded optimization does not
    # return an exact boundary MLE.
    candidates = [
        (float(result.x), loglik(float(result.x))),
        (0.0, loglik(0.0)),
        (1.0, loglik(1.0)),
    ]

    q_mle, ll_max = max(candidates, key=lambda x: x[1])
    target = ll_max - loglik_drop

    # Lower profile-likelihood boundary.
    if q_mle == 0.0 or loglik(0.0) >= target:
        q_low = 0.0
    else:
        q_low = float(
            brentq(
                lambda q: loglik(q) - target,
                0.0,
                q_mle,
            )
        )

    # Upper profile-likelihood boundary.
    if q_mle == 1.0 or loglik(1.0) >= target:
        q_high = 1.0
    else:
        q_high = float(
            brentq(
                lambda q: loglik(q) - target,
                q_mle,
                1.0,
            )
        )

    def q_to_duplicate_record_fraction(q):
        return q / (1.0 + q)

    d_mle = q_to_duplicate_record_fraction(q_mle)
    d_low = q_to_duplicate_record_fraction(q_low)
    d_high = q_to_duplicate_record_fraction(q_high)

    n_independent_mle = n_variants_observed / (1.0 + q_mle)

    p0_mle = expected_recurrent_fraction(
        df_syn_cnt,
        n_independent_mle,
        overdisp_param,
    )
    p_recurrent_mle = p0_mle + (1.0 - p0_mle) * q_mle

    return {
        "Duplicated_unique_sample_fraction_MLE": float(q_mle),
        "Duplicated_unique_sample_fraction_LL2_low": float(q_low),
        "Duplicated_unique_sample_fraction_LL2_high": float(q_high),
        "Duplicate_record_fraction_MLE": float(d_mle),
        "Duplicate_record_fraction_LL2_low": float(d_low),
        "Duplicate_record_fraction_LL2_high": float(d_high),
        "Duplicate_loglik_MLE": float(ll_max),
        "Expected_independent_synonymous_variants_at_duplicate_MLE":
            float(n_independent_mle),
        "Expected_recurrent_fraction_at_duplicate_MLE":
            float(p_recurrent_mle),
    }


def synonymous_recurrence_test_from_histogram(
    df_syn_cnt,
    recurrence_histogram,
    overdisp_param=0.0,
):
    """
    Run the recurrence analysis directly from a histogram:

        {recurrence_count: number_of_distinct_sites}

    Example:
        {1:12447, 2:69, 3:5, 5:1, 6:1}
    """
    if not np.isfinite(overdisp_param):
        raise ValueError("overdisp_param must be finite.")
    if overdisp_param < 0:
        raise ValueError("overdisp_param must be >= 0.")

    n_vars, n_sites, n_recurrent, observed_max = (
        summarize_recurrence_histogram(recurrence_histogram)
    )

    if n_vars <= 0:
        raise ValueError("Total synonymous variant count is <= 0.")

    work = df_syn_cnt.copy()
    work["MR_scale_2"] = work["MR_scale_1"] * n_vars

    max_k = observed_max + 2
    k_range = np.arange(0, max_k)
    pdf_vals = np.zeros_like(k_range, dtype=float)

    nom = 0.0
    denom = 0.0

    for _, row in work.iterrows():
        lam = row["MR_scale_2"]
        n_sites_in_bin = row["N"]

        pdf_vals += count_pmf(k_range, lam, overdisp_param) * n_sites_in_bin
        nom += count_pmf(1, lam, overdisp_param) * n_sites_in_bin
        denom += count_sf_zero(lam, overdisp_param) * n_sites_in_bin

    if denom <= 0:
        raise ValueError(
            "Expected number of observed synonymous sites is zero; "
            "cannot calculate recurrence probability."
        )

    p_recurrent = 1.0 - nom / denom
    expected_recurrent_sites = n_sites * p_recurrent

    p_binom = float(
        binom.sf(
            n_recurrent - 1,
            n_sites,
            p_recurrent,
        )
    )

    # Preserve the truncated-PDF diagnostic from the original code.
    pdf_sum = pdf_vals.sum()
    if pdf_sum > 0:
        pdf_norm = pdf_vals / pdf_sum
    else:
        pdf_norm = np.full_like(pdf_vals, np.nan, dtype=float)

    if len(pdf_norm) > 1 and np.nansum(pdf_norm[1:]) > 0:
        p_recurrent_pdf = float(
            1.0 - pdf_norm[1] / np.nansum(pdf_norm[1:])
        )
    else:
        p_recurrent_pdf = np.nan

    duplicate_estimate = estimate_duplicate_fraction(
        df_syn_cnt=df_syn_cnt,
        n_variants_observed=n_vars,
        n_sites=n_sites,
        n_recurrent=n_recurrent,
        overdisp_param=overdisp_param,
        loglik_drop=2.0,
    )

    summary = {
        "Count_model": (
            "Poisson"
            if overdisp_param == 0
            else "NegativeBinomial"
        ),
        "Overdispersion_param": float(overdisp_param),
        "N_synonymous_variants_total": int(n_vars),
        "N_synonymous_sites": int(n_sites),
        "N_recurrent_synonymous_sites": int(n_recurrent),
        "Expected_recurrent_fraction": p_recurrent,
        "Expected_recurrent_fraction_truncated_PDF": p_recurrent_pdf,
        "Expected_recurrent_synonymous_sites": expected_recurrent_sites,
        "Binomial_Pvalue": p_binom,
    }

    summary.update(duplicate_estimate)

    return summary


def synonymous_recurrence_test(df_syn_cnt, df_syn, overdisp_param=0.0):
    """
    Run the recurrence analysis from an aggregated synonymous-site DataFrame.
    """
    recurrence_histogram = recurrence_histogram_from_synonymous_df(df_syn)

    return synonymous_recurrence_test_from_histogram(
        df_syn_cnt,
        recurrence_histogram,
        overdisp_param=overdisp_param,
    )



def print_summary(summary, n_input_files=None, recurrence_histogram=None):
    if n_input_files is not None:
        print("Number of input files:", n_input_files)
    if recurrence_histogram is not None:
        print("Recurrence histogram:", recurrence_histogram)
    print("Count model:", summary["Count_model"])
    print("Overdispersion parameter:", summary["Overdispersion_param"])
    print(
        "Total synonymous variant count:",
        summary["N_synonymous_variants_total"],
    )
    print("Number of synonymous sites:", summary["N_synonymous_sites"])
    print(
        "Number of recurrent synonymous sites:",
        summary["N_recurrent_synonymous_sites"],
    )
    print(
        "Expected recurrent fraction:",
        summary["Expected_recurrent_fraction"],
    )
    print(
        "Expected recurrent fraction (truncated PDF):",
        summary["Expected_recurrent_fraction_truncated_PDF"],
    )
    print(
        "Expected recurrent sites:",
        summary["Expected_recurrent_synonymous_sites"],
    )
    print("Binomial P-value:", summary["Binomial_Pvalue"])
    print(
        "Estimated duplicate-record fraction:",
        summary["Duplicate_record_fraction_MLE"],
        "({0:.3f}%)".format(
            100.0 * summary["Duplicate_record_fraction_MLE"]
        ),
    )
    print(
        "2-log-likelihood interval for duplicate-record fraction:",
        "[{0}, {1}]".format(
            summary["Duplicate_record_fraction_LL2_low"],
            summary["Duplicate_record_fraction_LL2_high"],
        ),
    )
    print(
        "Fraction of unique biological samples duplicated (MLE):",
        summary["Duplicated_unique_sample_fraction_MLE"],
    )
    print(
        "2-log-likelihood interval for duplicated unique-sample fraction:",
        "[{0}, {1}]".format(
            summary["Duplicated_unique_sample_fraction_LL2_low"],
            summary["Duplicated_unique_sample_fraction_LL2_high"],
        ),
    )


def write_outputs(
    output_prefix,
    summary,
    df_syn=None,
    recurrence_histogram=None,
    n_input_files=None,
    input_mode=None,
):
    summary_file = output_prefix + "_summary.tsv"

    out_dir = os.path.dirname(os.path.abspath(summary_file))
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir)

    summary_out = dict(summary)
    summary_out["Input_mode"] = input_mode
    summary_out["N_input_files"] = (
        n_input_files
        if n_input_files is not None
        else np.nan
    )

    ordered_cols = [
        "Input_mode",
        "N_input_files",
        "Count_model",
        "Overdispersion_param",
        "N_synonymous_variants_total",
        "N_synonymous_sites",
        "N_recurrent_synonymous_sites",
        "Expected_recurrent_fraction",
        "Expected_recurrent_fraction_truncated_PDF",
        "Expected_recurrent_synonymous_sites",
        "Binomial_Pvalue",
        "Duplicate_record_fraction_MLE",
        "Duplicate_record_fraction_LL2_low",
        "Duplicate_record_fraction_LL2_high",
        "Duplicated_unique_sample_fraction_MLE",
        "Duplicated_unique_sample_fraction_LL2_low",
        "Duplicated_unique_sample_fraction_LL2_high",
        "Duplicate_loglik_MLE",
        "Expected_independent_synonymous_variants_at_duplicate_MLE",
        "Expected_recurrent_fraction_at_duplicate_MLE",
    ]

    pd.DataFrame([summary_out], columns=ordered_cols).to_csv(
        summary_file,
        sep="\t",
        index=False,
    )

    print("Summary written to:", summary_file)

    if df_syn is not None:
        sites_file = output_prefix + "_aggregated_synonymous_sites.tsv"
        df_syn.to_csv(
            sites_file,
            sep="\t",
            index=False,
        )
        print("Aggregated synonymous sites written to:", sites_file)

    if recurrence_histogram is not None:
        histogram_file = output_prefix + "_recurrence_histogram.tsv"
        histogram_df = pd.DataFrame(
            [
                {
                    "SAMPLE_RECURRENCE": recurrence,
                    "N_SITES": n_sites,
                }
                for recurrence, n_sites
                in sorted(recurrence_histogram.items())
            ]
        )
        histogram_df.to_csv(
            histogram_file,
            sep="\t",
            index=False,
        )
        print("Recurrence histogram written to:", histogram_file)



def build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Run the ASCEND synonymous per-position recurrence test from "
            "one or more observed-variant files or from a direct recurrence "
            "histogram."
        )
    )

    parser.add_argument(
        "observed_variant_files",
        nargs="*",
        help=(
            "One or more ASCEND *_observed_variants.tsv files. "
            "SAMPLE_RECURRENCE is summed for identical variants across files. "
            "Do not supply these when using --recurrence-hist."
        ),
    )

    parser.add_argument(
        "--recurrence-hist",
        "--recurrence_hist",
        dest="recurrence_hist",
        default=None,
        help=(
            "Optional direct recurrence histogram in dictionary form, e.g. "
            "'{1:12447,2:69,3:5,5:1,6:1}'. Keys are recurrence counts and "
            "values are numbers of distinct synonymous sites. This is an "
            "alternative to supplying observed-variant files."
        ),
    )

    parser.add_argument(
        "--syn-cnt-file",
        required=True,
        help=(
            "Headerless two-column TSV containing N and MR for synonymous "
            "mutation-rate bins."
        ),
    )

    parser.add_argument(
        "--overdisp-param",
        "--overdisp_param",
        dest="overdisp_param",
        type=float,
        default=0.0,
        help=(
            "Optional non-negative overdispersion parameter. Default: 0 "
            "(Poisson). If >0, use a Negative Binomial count model with "
            "Var = (1 + overdisp_param) * mean."
        ),
    )

    parser.add_argument(
        "--output-prefix",
        default=None,
        help=(
            "Optional output prefix. If supplied, writes a one-row summary "
            "and the aggregated synonymous-site table."
        ),
    )

    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    if args.recurrence_hist is not None and args.observed_variant_files:
        parser.error(
            "Supply either observed_variant_files or --recurrence-hist, not both."
        )

    if args.recurrence_hist is None and not args.observed_variant_files:
        parser.error(
            "Supply at least one observed-variant file or --recurrence-hist."
        )

    df_syn_cnt = read_synonymous_count_file(args.syn_cnt_file)

    if args.recurrence_hist is not None:
        recurrence_histogram = parse_recurrence_histogram(
            args.recurrence_hist
        )

        summary = synonymous_recurrence_test_from_histogram(
            df_syn_cnt,
            recurrence_histogram,
            overdisp_param=args.overdisp_param,
        )

        print_summary(
            summary,
            recurrence_histogram=recurrence_histogram,
        )

        if args.output_prefix is not None:
            write_outputs(
                output_prefix=args.output_prefix,
                summary=summary,
                recurrence_histogram=recurrence_histogram,
                input_mode="recurrence_histogram",
            )

    else:
        aggregated = aggregate_observed_variants(
            args.observed_variant_files
        )

        df_syn = select_synonymous_variants(aggregated)

        recurrence_histogram = recurrence_histogram_from_synonymous_df(
            df_syn
        )

        summary = synonymous_recurrence_test_from_histogram(
            df_syn_cnt,
            recurrence_histogram,
            overdisp_param=args.overdisp_param,
        )

        print_summary(
            summary,
            n_input_files=len(args.observed_variant_files),
        )

        if args.output_prefix is not None:
            write_outputs(
                output_prefix=args.output_prefix,
                summary=summary,
                df_syn=df_syn,
                n_input_files=len(args.observed_variant_files),
                input_mode="observed_variant_files",
            )


if __name__ == "__main__":
    main()
