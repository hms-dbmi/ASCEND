"""
combine.py

P-value combination utilities for ASCEND.

The missense-score P-values are first combined by CCT / ACAT, as in the
current ASCEND implementation.

The broader evidence classes can then be combined using one of three
Fisher/product-test variants:

    fisher
        Fisher combination treating the Poisson burden P-value
        as a continuous P-value.

    fisher_restricted
        Fisher combination in which the Poisson burden component
        is included only when the observed Poisson count is > 0.

    fisher_discrete
        Exact discrete-continuous Fisher combination. The Poisson
        count is treated as discrete and is convolved with the null
        distribution of the continuous Fisher statistic.

The default broad-evidence method is fisher_discrete with equal weights.

Missing P-values are omitted row-by-row, matching the original ASCEND
FCT_ind behavior.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import cauchy, chi2, gamma, poisson


# ---------------------------------------------------------------------
# Cauchy combination: preserved from the current ASCEND implementation
# ---------------------------------------------------------------------

def CCT_ind(p_values, weights_vec=None):
    # Check for NaN values
    p_values = np.array([p for p in p_values if not np.isnan(p)])
    if 0 in p_values:
        return 0

    # Compute/normalize the weights
    if weights_vec is None:
        l = len(p_values)
        weights_vec = np.array([1.0 / l for i in range(l)])

    weights_vec = np.array(weights_vec) / np.sum(weights_vec)

    # Apply tangent transformation to P-values
    transformed_p_values = np.tan(np.pi * (0.5 - p_values))

    # Calculate the test statistic
    test_statistic = np.sum(weights_vec * transformed_p_values)

    # Calculate the combined P-value
    combined_p_value = cauchy.sf(test_statistic)

    return combined_p_value


def CCT(pvals, weights_vec=None):
    # pvals : list of arrays of Ps to be combined
    pvals = np.array(pvals)
    if pvals.ndim == 1:
        return CCT_ind(pvals, weights_vec)

    return np.array([CCT_ind(pvals[i], weights_vec) for i in range(len(pvals))])


# ---------------------------------------------------------------------
# Original Fisher combination: preserved for backward compatibility
# ---------------------------------------------------------------------

def FCT_ind(p_values):
    # Check for NaN values
    p_values = np.array([p for p in p_values if not np.isnan(p)])
    if 0 in p_values:
        return 0

    L = len(p_values)
    return chi2.sf(np.sum(-2 * np.log(p_values)), 2 * L)


def FCT(pvals):
    pvals = np.array(pvals)
    if pvals.ndim == 1:
        return FCT_ind(pvals)

    return np.array([FCT_ind(pvals[i]) for i in range(len(pvals))])


# ---------------------------------------------------------------------
# Fisher combinations with one Poisson burden component
# ---------------------------------------------------------------------

def fisher_standard_poisson_ind(
    poisson_count,
    poisson_lambda,
    continuous_pvalues,
    poisson_pvalue=None,
):
    """
    Standard Fisher combination.

    The Poisson upper-tail P-value is treated as though it were a continuous
    Uniform(0,1) P-value. This is conservative because the Poisson P-value is
    discrete/super-uniform.

    poisson_count and poisson_lambda are accepted for a common interface with
    the restricted and discrete methods. If poisson_pvalue is None, the
    upper-tail Poisson P-value is calculated directly.
    """
    if poisson_pvalue is None:
        poisson_pvalue = poisson.sf(
            poisson_count - 1,
            poisson_lambda,
        )

    continuous_pvalues = np.asarray(
        continuous_pvalues,
        dtype=float,
    )

    p_values = np.concatenate((
        np.array([poisson_pvalue], dtype=float),
        continuous_pvalues,
    ))

    return FCT_ind(p_values)


def fisher_restricted_poisson_ind(
    poisson_count,
    poisson_lambda,
    continuous_pvalues,
    poisson_pvalue=None,
):
    """
    Restricted-Poisson Fisher combination.

    If K = 0:
        combine only the continuous P-values.

    If K > 0:
        include the Poisson P-value and treat it as continuous.

    This reproduces the restricted-Poisson rule in the supplied simulation
    code.
    """
    if poisson_pvalue is None:
        poisson_pvalue = poisson.sf(
            poisson_count - 1,
            poisson_lambda,
        )

    continuous_pvalues = np.asarray(
        continuous_pvalues,
        dtype=float,
    )

    if poisson_count == 0:
        return FCT_ind(continuous_pvalues)

    p_values = np.concatenate((
        np.array([poisson_pvalue], dtype=float),
        continuous_pvalues,
    ))

    return FCT_ind(p_values)


def fisher_discrete_poisson_ind(
    poisson_count,
    poisson_lambda,
    continuous_pvalues,
    poisson_pvalue=None,
    poisson_tail_tol=1e-12,
):
    """
    Exact discrete-continuous Fisher combination.

    Statistic:

        T = -log(P_Poisson) - sum_i log(P_i)

    where the first component is generated by the exact Poisson count
    distribution and the remaining components are treated as independent
    continuous null P-values.

    The continuous negative-log sum is evaluated with its Gamma
    null distribution and convolved with the Poisson count distribution.

    poisson_pvalue is used only to preserve ASCEND's original missing-value
    behavior. If it is NaN, the Poisson component is omitted, just as FCT_ind
    omits a missing P-value.
    """
    continuous_pvalues = np.asarray(
        continuous_pvalues,
        dtype=float,
    )

    # Same NA treatment as the original FCT: omit missing P-values.
    nonmissing = ~np.isnan(continuous_pvalues)
    p_cont = continuous_pvalues[nonmissing]

    if poisson_pvalue is not None and np.isnan(poisson_pvalue):
        return FCT_ind(p_cont)

    if 0 in p_cont:
        return 0

    # No continuous components: ordinary discrete Poisson upper-tail P-value.
    if len(p_cont) == 0:
        return float(
            poisson.sf(
                poisson_count - 1,
                poisson_lambda,
            )
        )

    log_p_discrete = poisson.logsf(
        poisson_count - 1,
        poisson_lambda,
    )

    if np.isneginf(log_p_discrete):
        return 0

    discrete_stat = -log_p_discrete

    continuous_stat = np.sum(-np.log(p_cont))

    T_obs = (
        discrete_stat
        + continuous_stat
    )

    k_max = int(
        poisson.ppf(
            1 - poisson_tail_tol,
            poisson_lambda,
        )
    )

    k_max = max(
        k_max,
        int(poisson_count),
    )

    combined_p = 0.0

    for k in range(k_max + 1):
        mass_k = poisson.pmf(
            k,
            poisson_lambda,
        )

        log_p_k = poisson.logsf(
            k - 1,
            poisson_lambda,
        )

        discrete_k = -log_p_k

        remaining = (
            T_obs
            - discrete_k
        )

        # Once the discrete component alone reaches the observed statistic,
        # all larger Poisson counts also qualify.
        if remaining <= 0:
            combined_p += poisson.sf(
                k - 1,
                poisson_lambda,
            )
            break

        # Preserve the original equal-weight survival-function calculation.
        if len(p_cont) == 1:
            continuous_tail = float(np.exp(-remaining))
        else:
            continuous_tail = float(
                gamma.sf(remaining, a=len(p_cont), scale=1.0)
            )

        combined_p += (
            mass_k
            * continuous_tail
        )

    return float(
        np.clip(
            combined_p,
            0.0,
            1.0,
        )
    )


def combine_pvalues_ind(
    poisson_count,
    poisson_lambda,
    poisson_pvalue,
    continuous_pvalues,
    method="fisher_discrete",
    poisson_tail_tol=1e-12,
):
    """
    Combine one Poisson burden component with continuous ASCEND components.

    method:
        "fisher"
        "fisher_restricted"
        "fisher_discrete"

    The default is "fisher_discrete" with equal weights.
    """
    if method == "fisher":
        return fisher_standard_poisson_ind(
            poisson_count=poisson_count,
            poisson_lambda=poisson_lambda,
            continuous_pvalues=continuous_pvalues,
            poisson_pvalue=poisson_pvalue,
        )

    if method == "fisher_restricted":
        return fisher_restricted_poisson_ind(
            poisson_count=poisson_count,
            poisson_lambda=poisson_lambda,
            continuous_pvalues=continuous_pvalues,
            poisson_pvalue=poisson_pvalue,
        )

    if method == "fisher_discrete":
        return fisher_discrete_poisson_ind(
            poisson_count=poisson_count,
            poisson_lambda=poisson_lambda,
            continuous_pvalues=continuous_pvalues,
            poisson_pvalue=poisson_pvalue,
            poisson_tail_tol=poisson_tail_tol,
        )

    raise ValueError(
        "method must be one of: "
        "'fisher', 'fisher_restricted', 'fisher_discrete'"
    )


# ---------------------------------------------------------------------
# DataFrame helpers
# ---------------------------------------------------------------------

def combine_columns(
    df: pd.DataFrame,
    columns: list[str],
    method: str,
    output_column: str,
    weights_vec=None,
) -> pd.DataFrame:
    """
    Add a combined-P-value column to a DataFrame.

    This helper preserves the current ASCEND CCT/FCT interface.
    """
    missing = [col for col in columns if col not in df.columns]
    if missing:
        raise ValueError(f"Input DataFrame is missing columns: {missing}")

    method = method.upper()
    pval_matrix = df[columns].to_numpy(dtype=float)

    out_df = df.copy()

    if method == "CCT":
        out_df[output_column] = CCT(
            pval_matrix,
            weights_vec=weights_vec,
        )

    elif method == "FCT":
        out_df[output_column] = FCT(
            pval_matrix,
        )

    else:
        raise ValueError(
            "method must be one of: 'CCT', 'FCT'"
        )

    return out_df


def add_missense_cct(
    df: pd.DataFrame,
    score_ids: list[str] | None = None,
    output_column: str = "CCT_mis_enrich_Pval",
    weights_vec=None,
) -> pd.DataFrame:
    """
    Combine missense enrichment P-values across score models using CCT.

    By default, combines:
        AM_MisEnrich_Pval
        REVEL_MisEnrich_Pval
        PAI_MisEnrich_Pval
    """
    if score_ids is None:
        score_ids = ["AM", "REVEL", "PAI"]

    columns = [
        f"{score_id}_MisEnrich_Pval"
        for score_id in score_ids
    ]

    return combine_columns(
        df=df,
        columns=columns,
        method="CCT",
        output_column=output_column,
        weights_vec=weights_vec,
    )


def add_fisher_all(
    df: pd.DataFrame,
    columns: list[str] | None = None,
    output_column: str = "FCT_all_Pval",
) -> pd.DataFrame:
    """
    Backward-compatible version of the original ASCEND broad Fisher
    combination.

    NaNs are omitted row by row, matching FCT_ind.
    """
    if columns is None:
        columns = [
            "LoF_enrich_Pval",
            "CCT_mis_enrich_Pval",
            "Missense_Clust_Pval",
        ]

    return combine_columns(
        df=df,
        columns=columns,
        method="FCT",
        output_column=output_column,
    )


def add_combined_pvalues(
    df: pd.DataFrame,
    poisson_lambda,
    method: str = "fisher_discrete",
    poisson_count_column: str = "Lof_varN",
    poisson_pvalue_column: str = "LoF_enrich_Pval",
    continuous_columns: list[str] | None = None,
    output_column: str = "FCT_all_Pval",
    poisson_tail_tol: float = 1e-12,
) -> pd.DataFrame:
    """
    Add the final ASCEND combined P-value.

    Parameters
    ----------
    df
        Gene-level table containing the Poisson count/P-value and the
        continuous evidence-class P-values.

    poisson_lambda
        Gene-specific Poisson expectation used for the burden test. May be
        either:
            * a column name in df;
            * a scalar;
            * an array/Series with one value per row.

        Keeping this explicit allows statistics.py to define the burden model
        (LoF SNVs alone, or LoF SNVs + frameshift indels) without hard-coding
        that model in combine.py.

    method
        "fisher", "fisher_restricted", or "fisher_discrete".
        Default: "fisher_discrete".

    poisson_count_column
        Column containing the observed burden count.

    poisson_pvalue_column
        Column containing the previously calculated Poisson burden P-value.
        Its NaN status is used to reproduce the original ASCEND FCT missing-
        value behavior.

    continuous_columns
        Continuous P-value columns. By default:
            CCT_mis_enrich_Pval
            Missense_Clust_Pval

    output_column
        Name of the final combined-P-value column.

    poisson_tail_tol
        Tail probability used to truncate the discrete Poisson convolution.
    """
    if continuous_columns is None:
        continuous_columns = [
            "CCT_mis_enrich_Pval",
            "Missense_Clust_Pval",
        ]

    required_columns = (
        [poisson_count_column, poisson_pvalue_column]
        + continuous_columns
    )

    missing = [
        col
        for col in required_columns
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Input DataFrame is missing columns: {missing}"
        )

    if isinstance(poisson_lambda, str):
        lambda_values = df[
            poisson_lambda
        ].to_numpy(dtype=float)

    elif np.isscalar(poisson_lambda):
        lambda_values = np.repeat(
            float(poisson_lambda),
            len(df),
        )

    else:
        lambda_values = np.asarray(
            poisson_lambda,
            dtype=float,
        )

    out_df = df.copy()

    combined = []

    for i in range(len(df)):
        row = df.iloc[i]

        continuous_pvalues = row[
            continuous_columns
        ].to_numpy(dtype=float)

        combined.append(
            combine_pvalues_ind(
                poisson_count=row[
                    poisson_count_column
                ],
                poisson_lambda=lambda_values[i],
                poisson_pvalue=row[
                    poisson_pvalue_column
                ],
                continuous_pvalues=continuous_pvalues,
                method=method,
                poisson_tail_tol=poisson_tail_tol,
            )
        )

    out_df[
        output_column
    ] = combined

    return out_df
