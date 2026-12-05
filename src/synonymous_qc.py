#!/usr/bin/env python3
"""
synonymous_qc.py

Synonymous-variant quality-control tests for ASCEND summary statistics.

The script expects an ASCEND reference-annotated / results-style per-gene
summary-statistics table containing at least:

    syn_lambda
    syn_varN

It calculates:

1. synonymous_2plus_binomial_test
2. fit_synonymous_nb_overdispersion
3. synonymous_histogram_L1_test

and writes three main outputs:

    <prefix>_synonymous_qc_summary.tsv
    <prefix>_synonymous_histogram.tsv
    <prefix>_synonymous_nb_top_genes.tsv

The histogram file contains the observed histogram, the expected histogram
under the conditional multinomial null used by the L1 test, and per-bin
signed/absolute deviations.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import gammaln
from scipy.stats import binom, binomtest, poisson


# ---------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------

def read_table(path: str) -> pd.DataFrame:
    """Read a TSV/TSV.GZ table."""
    return pd.read_csv(path, sep="\t", compression="infer")


def write_tsv(df: pd.DataFrame, path: str) -> None:
    """Write a TSV with ASCEND-style NA representation."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, na_rep="NA")


def as_jsonable(x):
    """Convert numpy scalars/arrays to JSON-serializable objects."""
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        if np.isnan(x):
            return None
        return float(x)
    if isinstance(x, np.ndarray):
        return [as_jsonable(v) for v in x]
    if isinstance(x, dict):
        return {k: as_jsonable(v) for k, v in x.items()}
    if isinstance(x, list):
        return [as_jsonable(v) for v in x]
    return x


# ---------------------------------------------------------------------
# Core data preparation
# ---------------------------------------------------------------------

def prepare_synonymous_counts(
    df: pd.DataFrame,
    total_syn_count: Optional[float] = None,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
) -> tuple[np.ndarray, np.ndarray, float, pd.DataFrame]:
    """
    Extract observed synonymous counts and calculate expected gene-specific
    means under the Poisson null.

    Expected count:

        mu_g = syn_lambda_g * total_syn_count

    By default:

        total_syn_count = sum(syn_varN)

    Returns
    -------
    y : ndarray
        Observed synonymous counts.
    mu : ndarray
        Expected synonymous counts under the Poisson null.
    total_syn_count : float
        Total count used for scaling.
    tmp : DataFrame
        Filtered two-column table used for the tests.
    """
    required = {syn_lambda_col, syn_var_col}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(
            "Input table is missing required columns: "
            + ", ".join(sorted(missing))
        )

    tmp = df[[syn_lambda_col, syn_var_col]].copy()
    tmp = tmp[~pd.isna(tmp[syn_lambda_col])].copy()
    tmp[syn_var_col] = tmp[syn_var_col].fillna(0)

    y_float = tmp[syn_var_col].to_numpy(dtype=float)
    rate = tmp[syn_lambda_col].to_numpy(dtype=float)

    if np.any(~np.isfinite(y_float)):
        raise ValueError(f"{syn_var_col} contains non-finite values.")
    if np.any(~np.isfinite(rate)):
        raise ValueError(f"{syn_lambda_col} contains non-finite values.")
    if np.any(y_float < 0):
        raise ValueError(f"{syn_var_col} must be non-negative.")
    if np.any(rate < 0):
        raise ValueError(f"{syn_lambda_col} must be non-negative.")

    if np.any(np.abs(y_float - np.round(y_float)) > 1e-8):
        raise ValueError(f"{syn_var_col} must contain integer counts.")

    y = np.round(y_float).astype(int)

    if total_syn_count is None:
        total_syn_count = float(y.sum())
    else:
        total_syn_count = float(total_syn_count)
        if total_syn_count < 0:
            raise ValueError("total_syn_count must be non-negative.")

    mu = rate * total_syn_count

    impossible = (mu == 0) & (y > 0)
    if np.any(impossible):
        n_bad = int(np.sum(impossible))
        raise ValueError(
            f"{n_bad} gene(s) have {syn_lambda_col}=0 but {syn_var_col}>0."
        )

    return y, mu, total_syn_count, tmp


# ---------------------------------------------------------------------
# Test 1: >=2 synonymous variants per gene
# ---------------------------------------------------------------------

def synonymous_2plus_binomial_test(
    df: pd.DataFrame,
    total_syn_count: Optional[float] = None,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
) -> dict:
    """
    One-sided binomial test for enrichment of genes carrying >=2 synonymous
    variants.

    Null success probability is the mean gene-specific Poisson probability of
    observing >=2 variants.
    """
    y, mu, total_syn_count, _ = prepare_synonymous_counts(
        df,
        total_syn_count=total_syn_count,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    n_genes = len(y)
    if n_genes == 0:
        raise ValueError("No genes available after filtering missing syn_lambda.")

    p_ge2 = poisson.sf(1, mu)
    p_null = float(np.mean(p_ge2))
    observed_ge2 = int(np.sum(y >= 2))
    expected_ge2 = float(np.sum(p_ge2))

    result = binomtest(
        k=observed_ge2,
        n=n_genes,
        p=p_null,
        alternative="greater",
    )

    return {
        "synonymous_2plus_binomial_pvalue": float(result.pvalue),
        "synonymous_2plus_observed_genes": observed_ge2,
        "synonymous_2plus_expected_genes": expected_ge2,
        "synonymous_2plus_null_probability": p_null,
        "n_genes_for_2plus_test": n_genes,
    }


# ---------------------------------------------------------------------
# Test 2: Negative-binomial overdispersion fit
# ---------------------------------------------------------------------

def fit_synonymous_nb_overdispersion(
    df: pd.DataFrame,
    total_syn_count: Optional[float] = None,
    alpha_max: float = 100.0,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
) -> dict:
    """
    Fit a Negative Binomial variance-inflation model:

        E[X_g]   = mu_g
        Var[X_g] = (1 + alpha) * mu_g

    and compare its likelihood with the Poisson model.

    The Negative Binomial parameterization is:

        r_g = mu_g / alpha
        p   = 1 / (1 + alpha)

    so that E[X_g] = r_g * (1 - p) / p = mu_g and
    Var[X_g] = mu_g * (1 + alpha).

    Returns a dictionary containing alpha_hat, the Poisson and NB
    log-likelihoods, and their difference.
    """
    if alpha_max <= 0:
        raise ValueError("alpha_max must be positive.")

    y, mu, total_syn_count, _ = prepare_synonymous_counts(
        df,
        total_syn_count=total_syn_count,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    informative = mu > 0
    y = y[informative].astype(float)
    mu = mu[informative].astype(float)

    if len(y) == 0:
        raise ValueError("No informative genes with positive synonymous expectation.")

    poisson_loglik = float(np.sum(poisson.logpmf(y, mu)))

    def nb_loglik(alpha: float) -> float:
        if alpha <= 1e-12:
            return poisson_loglik

        r = mu / alpha
        p = 1.0 / (1.0 + alpha)

        ll = (
            gammaln(y + r)
            - gammaln(r)
            - gammaln(y + 1.0)
            + r * np.log(p)
            + y * np.log1p(-p)
        )
        return float(np.sum(ll))

    result = minimize_scalar(
        lambda a: -nb_loglik(a),
        bounds=(1e-8, alpha_max),
        method="bounded",
    )

    alpha_hat = float(result.x)
    nb_ll = float(-result.fun)

    # NB includes Poisson as the alpha=0 boundary. If numerical optimization
    # gives a slightly worse value, choose the boundary solution.
    if nb_ll <= poisson_loglik:
        alpha_hat = 0.0
        nb_ll = poisson_loglik

    delta_loglik = nb_ll - poisson_loglik

    return {
        "synonymous_nb_alpha_hat": alpha_hat,
        "synonymous_poisson_loglik": poisson_loglik,
        "synonymous_nb_loglik": nb_ll,
        "synonymous_nb_delta_loglik": float(delta_loglik),
        "synonymous_nb_lrt_stat": float(2.0 * delta_loglik),
        "n_genes_for_nb_fit": int(len(y)),
        "synonymous_nb_alpha_max": float(alpha_max),
    }



def synonymous_nb_gene_contributions(
    df: pd.DataFrame,
    alpha_hat: float,
    total_syn_count: Optional[float] = None,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
) -> pd.DataFrame:
    """
    Calculate each gene's contribution to the fitted NB-vs-Poisson
    log-likelihood difference.

    For gene g:

        delta_loglik_g = log P_NB(y_g | mu_g, alpha_hat)
                         - log P_Poisson(y_g | mu_g)

    Positive values indicate genes fit better under the fitted NB model;
    negative values indicate genes fit better under the Poisson model.
    """
    required = {syn_lambda_col, syn_var_col}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(
            "Input table is missing required columns: "
            + ", ".join(sorted(missing))
        )

    # Preserve useful gene identifiers if present.
    id_cols = [
        c for c in ["ENS_ID", "Gene_Name", "GeneID"]
        if c in df.columns
    ]

    cols = id_cols + [syn_lambda_col, syn_var_col]
    tmp = df[cols].copy()
    tmp = tmp[~pd.isna(tmp[syn_lambda_col])].copy()
    tmp[syn_var_col] = tmp[syn_var_col].fillna(0)

    y_float = tmp[syn_var_col].to_numpy(dtype=float)
    rate = tmp[syn_lambda_col].to_numpy(dtype=float)

    if np.any(np.abs(y_float - np.round(y_float)) > 1e-8):
        raise ValueError(f"{syn_var_col} must contain integer counts.")

    y = np.round(y_float).astype(int)

    if total_syn_count is None:
        total_syn_count = float(y.sum())
    else:
        total_syn_count = float(total_syn_count)

    mu = rate * total_syn_count

    impossible = (mu == 0) & (y > 0)
    if np.any(impossible):
        n_bad = int(np.sum(impossible))
        raise ValueError(
            f"{n_bad} gene(s) have {syn_lambda_col}=0 but {syn_var_col}>0."
        )

    informative = mu > 0
    tmp = tmp.loc[informative].copy()
    y = y[informative].astype(float)
    mu = mu[informative].astype(float)

    poisson_ll = poisson.logpmf(y, mu)

    if alpha_hat <= 1e-12:
        nb_ll = poisson_ll.copy()
    else:
        r = mu / alpha_hat
        p = 1.0 / (1.0 + alpha_hat)
        nb_ll = (
            gammaln(y + r)
            - gammaln(r)
            - gammaln(y + 1.0)
            + r * np.log(p)
            + y * np.log1p(-p)
        )

    delta = nb_ll - poisson_ll

    tmp["expected_synonymous"] = mu
    tmp["poisson_loglik"] = poisson_ll
    tmp["nb_loglik"] = nb_ll
    tmp["delta_loglik"] = delta
    tmp["abs_delta_loglik"] = np.abs(delta)

    tmp = tmp.sort_values(
        "delta_loglik",
        ascending=False,
        kind="mergesort",
    ).reset_index(drop=True)

    tmp.insert(0, "rank", np.arange(1, len(tmp) + 1))

    return tmp


# ---------------------------------------------------------------------
# Test 3: Histogram L1 test
# ---------------------------------------------------------------------

def _choose_histogram_tail_bin(
    y: np.ndarray,
    p: np.ndarray,
    total_count: int,
    tail_prob: float,
) -> int:
    """
    Choose the first aggregated tail bin.

    Bins are:
        0, 1, ..., k_tail - 1, >= k_tail

    The choice is based on both the conditional null distribution and the
    observed maximum, so observed outliers are not hidden before the tail unless
    they are truly in the final tail class.
    """
    if total_count == 0:
        return 1

    if not (0 < tail_prob < 1):
        raise ValueError("tail_prob must be between 0 and 1.")

    null_q = binom.ppf(1.0 - tail_prob, total_count, p)
    null_q = null_q[np.isfinite(null_q)]

    null_k = int(np.max(null_q)) + 1 if len(null_q) else 1
    obs_k = int(np.max(y)) + 1 if len(y) else 1

    # k_tail is the first value included in the aggregated tail.
    return max(1, null_k, obs_k)


def _conditional_histogram_expected(
    p: np.ndarray,
    total_count: int,
    k_tail: int,
) -> np.ndarray:
    """
    Expected number of genes in each synonymous-count histogram bin under:

        (Y_1, ..., Y_G) | N ~ Multinomial(N, p_1, ..., p_G)

    Marginally, Y_g | N ~ Binomial(N, p_g).

    Bins are:
        0, 1, ..., k_tail - 1, >= k_tail
    """
    G = len(p)

    expected = np.array([
        np.sum(binom.pmf(k, total_count, p))
        for k in range(k_tail)
    ], dtype=float)

    expected_tail = float(G - expected.sum())
    expected = np.append(expected, expected_tail)

    # Guard against tiny numerical negatives in the tail.
    expected[-1] = max(0.0, expected[-1])
    return expected


def _poisson_histogram_expected(mu: np.ndarray, k_tail: int) -> np.ndarray:
    """
    Unconditional Poisson expected histogram.

    This is not used for the L1 p-value but is useful for diagnostics.
    """
    G = len(mu)

    expected = np.array([
        np.sum(poisson.pmf(k, mu))
        for k in range(k_tail)
    ], dtype=float)

    expected_tail = float(G - expected.sum())
    expected = np.append(expected, expected_tail)
    expected[-1] = max(0.0, expected[-1])
    return expected


def _observed_histogram(y: np.ndarray, k_tail: int) -> np.ndarray:
    """
    Observed histogram with bins:

        0, 1, ..., k_tail - 1, >= k_tail
    """
    observed = np.array(
        [np.sum(y == k) for k in range(k_tail)]
        + [np.sum(y >= k_tail)],
        dtype=float,
    )
    return observed


def build_synonymous_histogram_table(
    y: np.ndarray,
    mu: np.ndarray,
    total_syn_count: float,
    tail_prob: float = 1e-10,
) -> tuple[pd.DataFrame, dict]:
    """
    Build observed/expected synonymous-count histogram and per-bin deviations.

    The conditional expected histogram is used by the L1 test. The Poisson
    expected histogram is reported for interpretability.
    """
    N = int(y.sum())
    G = int(len(y))

    if G == 0:
        raise ValueError("No genes available for histogram.")

    if N == 0:
        k_tail = 1
        p = np.repeat(1.0 / G, G)
    else:
        if mu.sum() <= 0:
            raise ValueError("Total synonymous expectation is zero but observed total is positive.")
        p = mu / mu.sum()
        k_tail = _choose_histogram_tail_bin(y, p, N, tail_prob=tail_prob)

    observed = _observed_histogram(y, k_tail)
    expected_conditional = _conditional_histogram_expected(p, N, k_tail)
    expected_poisson = _poisson_histogram_expected(mu, k_tail)

    signed_conditional = observed - expected_conditional
    abs_conditional = np.abs(signed_conditional)

    signed_poisson = observed - expected_poisson
    abs_poisson = np.abs(signed_poisson)

    bin_labels = [str(k) for k in range(k_tail)] + [f">={k_tail}"]
    bin_lower = list(range(k_tail)) + [k_tail]
    bin_upper = list(range(k_tail)) + [np.nan]
    is_tail = [False] * k_tail + [True]

    hist_df = pd.DataFrame({
        "bin_label": bin_labels,
        "bin_lower": bin_lower,
        "bin_upper": bin_upper,
        "is_tail_bin": is_tail,
        "observed_genes": observed.astype(int),
        "expected_genes_conditional": expected_conditional,
        "signed_deviation_conditional": signed_conditional,
        "abs_deviation_conditional": abs_conditional,
        "expected_genes_poisson": expected_poisson,
        "signed_deviation_poisson": signed_poisson,
        "abs_deviation_poisson": abs_poisson,
        "observed_fraction": observed / G,
        "expected_fraction_conditional": expected_conditional / G,
        "expected_fraction_poisson": expected_poisson / G,
    })

    summary = {
        "n_genes_for_histogram": G,
        "observed_total_synonymous": N,
        "total_syn_count_for_scaling": float(total_syn_count),
        "histogram_tail_bin_lower": int(k_tail),
        "histogram_L1_observed": float(abs_conditional.sum()),
    }

    return hist_df, summary


def synonymous_histogram_L1_test(
    df: pd.DataFrame,
    total_syn_count: Optional[float] = None,
    n_sim: int = 1000,
    batch_size: int = 100,
    tail_prob: float = 1e-10,
    seed: int = 12345,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
) -> dict:
    """
    Monte Carlo L1 goodness-of-fit test for synonymous counts.

    Conditions on the observed total number of synonymous variants:

        (Y_1, ..., Y_G) | N ~ Multinomial(N, p_1, ..., p_G)

    where p_g is proportional to syn_lambda_g.

    Histogram bins are:
        0, 1, ..., k_tail - 1, >= k_tail

    Statistic:
        T = sum_k |O_k - E_k|
    """
    if n_sim < 1:
        raise ValueError("n_sim must be at least 1.")
    if batch_size < 1:
        raise ValueError("batch_size must be at least 1.")

    y, mu, total_syn_count, _ = prepare_synonymous_counts(
        df,
        total_syn_count=total_syn_count,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    hist_df, hist_summary = build_synonymous_histogram_table(
        y=y,
        mu=mu,
        total_syn_count=total_syn_count,
        tail_prob=tail_prob,
    )

    G = len(y)
    N = int(y.sum())

    if N == 0:
        return {
            "synonymous_histogram_L1_pvalue": 1.0,
            "synonymous_histogram_L1_observed": 0.0,
            "synonymous_histogram_L1_n_sim": int(n_sim),
            "synonymous_histogram_L1_n_extreme": int(n_sim),
            "synonymous_histogram_L1_seed": int(seed),
            **hist_summary,
            "histogram": hist_df,
        }

    p = mu / mu.sum()
    k_tail = int(hist_summary["histogram_tail_bin_lower"])
    expected = hist_df["expected_genes_conditional"].to_numpy(dtype=float)
    T_obs = float(hist_summary["histogram_L1_observed"])

    rng = np.random.default_rng(seed)

    n_extreme = 0
    n_done = 0

    while n_done < n_sim:
        b = min(batch_size, n_sim - n_done)

        # b x G matrix. This conditions on the observed synonymous total N.
        sim = rng.multinomial(N, p, size=b)

        hist = np.empty((b, k_tail + 1), dtype=float)
        for k in range(k_tail):
            hist[:, k] = np.sum(sim == k, axis=1)
        hist[:, -1] = np.sum(sim >= k_tail, axis=1)

        T_sim = np.sum(np.abs(hist - expected[None, :]), axis=1)

        n_extreme += int(np.sum(T_sim >= T_obs))
        n_done += b

    pvalue = float((n_extreme + 1) / (n_sim + 1))

    return {
        "synonymous_histogram_L1_pvalue": pvalue,
        "synonymous_histogram_L1_observed": T_obs,
        "synonymous_histogram_L1_n_sim": int(n_sim),
        "synonymous_histogram_L1_n_extreme": int(n_extreme),
        "synonymous_histogram_L1_seed": int(seed),
        **hist_summary,
        "histogram": hist_df,
    }


# ---------------------------------------------------------------------
# Combined runner
# ---------------------------------------------------------------------

def run_synonymous_qc(
    df: pd.DataFrame,
    total_syn_count: Optional[float] = None,
    n_sim: int = 1000,
    batch_size: int = 100,
    tail_prob: float = 1e-10,
    seed: int = 12345,
    alpha_max: float = 100.0,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """
    Run all synonymous QC calculations.

    Returns
    -------
    summary_df : DataFrame
        One-row summary table.
    histogram_df : DataFrame
        Per-bin histogram/deviation table.
    summary_dict : dict
        Same information as summary_df, as a dictionary.
    """
    y, mu, total_syn_count_resolved, _ = prepare_synonymous_counts(
        df,
        total_syn_count=total_syn_count,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    basic_summary = {
        "n_genes_with_syn_lambda": int(len(y)),
        "observed_total_synonymous": int(y.sum()),
        "total_syn_count_for_scaling": float(total_syn_count_resolved),
        "sum_expected_synonymous": float(mu.sum()),
        "mean_expected_synonymous_per_gene": float(np.mean(mu)) if len(mu) else np.nan,
        "max_observed_synonymous_per_gene": int(np.max(y)) if len(y) else 0,
    }

    binom_summary = synonymous_2plus_binomial_test(
        df,
        total_syn_count=total_syn_count_resolved,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    nb_summary = fit_synonymous_nb_overdispersion(
        df,
        total_syn_count=total_syn_count_resolved,
        alpha_max=alpha_max,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    l1_result = synonymous_histogram_L1_test(
        df,
        total_syn_count=total_syn_count_resolved,
        n_sim=n_sim,
        batch_size=batch_size,
        tail_prob=tail_prob,
        seed=seed,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    histogram_df = l1_result.pop("histogram")

    summary = {
        **basic_summary,
        **binom_summary,
        **nb_summary,
        **l1_result,
    }

    summary_df = pd.DataFrame([summary])

    return summary_df, histogram_df, summary


def write_synonymous_qc_outputs(
    df: pd.DataFrame,
    output_prefix: str,
    total_syn_count: Optional[float] = None,
    n_sim: int = 1000,
    batch_size: int = 100,
    tail_prob: float = 1e-10,
    seed: int = 12345,
    alpha_max: float = 100.0,
    top_nb_genes: int = 100,
    syn_lambda_col: str = "syn_lambda",
    syn_var_col: str = "syn_varN",
    write_json: bool = False,
) -> dict:
    """
    Run synonymous QC and write all standard ASCEND QC outputs.

    Intended as the pipeline-facing entry point for ASCEND_main.py.
    """
    if top_nb_genes < 1:
        raise ValueError("top_nb_genes must be at least 1.")

    summary_df, histogram_df, summary = run_synonymous_qc(
        df=df,
        total_syn_count=total_syn_count,
        n_sim=n_sim,
        batch_size=batch_size,
        tail_prob=tail_prob,
        seed=seed,
        alpha_max=alpha_max,
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    write_tsv(
        summary_df,
        f"{output_prefix}_synonymous_qc_summary.tsv",
    )
    write_tsv(
        histogram_df,
        f"{output_prefix}_synonymous_histogram.tsv",
    )

    nb_gene_contrib = synonymous_nb_gene_contributions(
        df=df,
        alpha_hat=float(summary["synonymous_nb_alpha_hat"]),
        total_syn_count=float(summary["total_syn_count_for_scaling"]),
        syn_lambda_col=syn_lambda_col,
        syn_var_col=syn_var_col,
    )

    write_tsv(
        nb_gene_contrib.head(top_nb_genes),
        f"{output_prefix}_synonymous_nb_top_genes.tsv",
    )

    if write_json:
        with open(
            f"{output_prefix}_synonymous_qc_summary.json",
            "w",
        ) as fout:
            json.dump(
                as_jsonable(summary),
                fout,
                indent=2,
                sort_keys=True,
            )

    return summary


def compact_console_summary(summary: dict) -> pd.DataFrame:
    """Return only the main test results for printing to stdout."""
    keep = [
        "synonymous_2plus_binomial_pvalue",
        "synonymous_nb_alpha_hat",
        "synonymous_nb_delta_loglik",
        "synonymous_nb_lrt_stat",
        "synonymous_histogram_L1_pvalue",
        "synonymous_histogram_L1_observed",
    ]
    return pd.DataFrame([{k: summary.get(k, np.nan) for k in keep}])


# ---------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run synonymous-count quality-control tests on ASCEND per-gene "
            "summary statistics."
        )
    )

    parser.add_argument(
        "--i",
        required=True,
        help="Input ASCEND per-gene summary-statistics/results TSV or TSV.GZ.",
    )
    parser.add_argument(
        "--o",
        required=True,
        help="Output prefix.",
    )
    parser.add_argument(
        "--total_syn_count",
        type=float,
        default=None,
        help=(
            "Total synonymous count used to scale syn_lambda. "
            "Default: sum(syn_varN)."
        ),
    )
    parser.add_argument(
        "--syn_lambda_col",
        default="syn_lambda",
        help="Column containing synonymous mutation-rate weights. Default: syn_lambda.",
    )
    parser.add_argument(
        "--syn_var_col",
        default="syn_varN",
        help="Column containing observed synonymous counts. Default: syn_varN.",
    )

    parser.add_argument(
        "--n_sim",
        type=int,
        default=1000,
        help="Number of Monte Carlo simulations for the histogram L1 test.",
    )
    parser.add_argument(
        "--batch_size",
        type=int,
        default=100,
        help="Monte Carlo batch size for the histogram L1 test.",
    )
    parser.add_argument(
        "--tail_prob",
        type=float,
        default=1e-10,
        help=(
            "Tail probability used to choose the final aggregated histogram "
            "tail bin. Default: 1e-10."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=12345,
        help="Random seed for the histogram L1 test.",
    )
    parser.add_argument(
        "--alpha_max",
        type=float,
        default=100.0,
        help="Upper bound for Negative Binomial overdispersion alpha.",
    )
    parser.add_argument(
        "--top_nb_genes",
        type=int,
        default=100,
        help=(
            "Number of genes with the largest positive contribution to the "
            "NB-vs-Poisson log-likelihood difference to write. Default: 100."
        ),
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Also write <prefix>_synonymous_qc_summary.json.",
    )

    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    df = read_table(args.i)

    summary = write_synonymous_qc_outputs(
        df=df,
        output_prefix=args.o,
        total_syn_count=args.total_syn_count,
        n_sim=args.n_sim,
        batch_size=args.batch_size,
        tail_prob=args.tail_prob,
        seed=args.seed,
        alpha_max=args.alpha_max,
        top_nb_genes=args.top_nb_genes,
        syn_lambda_col=args.syn_lambda_col,
        syn_var_col=args.syn_var_col,
        write_json=args.json,
    )

    # Print only the main test results to stdout; keep the full summary file unchanged.
    console_df = compact_console_summary(summary)
    print(console_df.to_csv(sep="\t", index=False, na_rep="NA"), end="")


if __name__ == "__main__":
    main()
