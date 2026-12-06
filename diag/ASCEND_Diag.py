#!/usr/bin/env python3
"""Genome-wide ASCEND-Diag DCP annotation with NDD-fitted hyperpriors.

Required inputs (TSV or TSV.gz):
  --muttargs          genome-wide ASCEND coding-SNP annotation/mutation-target table
  --ref-variants      ASCEND *observed* per-variant table for the reference cohort
  --ref-sumstats      ASCEND per-gene results for the SAME reference cohort

By default, output is the original muttargs table plus three legacy-compatible
DCP columns: PP_AlphaMissense_MT_4, PP_REVEL_MT_4, PP_PrimateAI-3D_MT_4.
Pass --colname ASD to obtain ASD_PP_AlphaMissense_MT_4, etc.
For pLoF variants, all three contain the same pLoF DCP. For missense variants,
they contain the corresponding score-specific DCP; for synonymous variants NA.
Use --output-format both to also preserve modern pLoF_DCP, AM_DCP, REVEL_DCP,
PAI_DCP, *_DCP_no_hyperprior and status columns. Use modern for the old output.

Missing reference LoF counts are interpreted as zero when both LoF reference
expectations are finite; missing mutation-rate information remains NA.

The missense model matches diagn_rerun_DCP_with_hyperpriors.ipynb:
  posterior(T) propto enrichment(T|n,mu,p_D)
      * Beta(T; fitted NDD alpha, beta)
      * product_i [T f_path(score_i) + (1-T)]
  DCP(x) = E[T|reference] * f_path(x) /
           (1-E[T|reference] + E[T|reference]*f_path(x)).

f_path is the pathogenic ClinVar two-Beta mixture; the benign transformed
score density is uniform.  NDD hyperpriors come from the full-precision saved fit results. Pathogenic
score mixtures are transcribed at the 6-decimal precision printed in the
source notebook (not the older fits from calc_diag_probs_v2.py); for exact
full-precision mixtures, provide --pathogenic-params-json.  The hyperprior is NOT refitted
on the incoming cohort.  The LoF posterior uses ASCEND's already-combined
LoF+indel count/expectation, without a missense hyperprior.

Semantics:
  --target-count 1  hypothetical independent incoming SNP (default):
      use n_reference + 1 in the enrichment term and all reference scores.
  --target-count 0  SNP already counted in the SAME reference cohort:
      use n_reference, remove precisely its own score likelihood before the
      focal update. We require an exact variant-key match including gene ID;
      variants not observed in the reference receive NA, not an unjustified
      in-cohort DCP. This is mathematically equivalent to leave-one-out score
      inference in the notebook, but computed much faster from the full-gene
      posterior by dividing out the focal likelihood.

Missense reference counts follow the latest notebook helper: the number of
reference rows with valid scores (0 < MT < 1); SAMPLE_RECURRENCE is not
multiplied into the score likelihood or the count. A warning is printed when
that column contains recurrence greater than 1. Recurrent observed variants
can require explicit expansion if each copy is intended to contribute.

This is a standalone Python program: numpy, pandas, scipy only.

Example, independent annotations:
  python ascend_dcp_genomewide.py \
    --muttargs coding_muttargs.tsv.gz \
    --ref-variants NDD_refcohort_observed_variants.tsv \
    --ref-sumstats NDD_refcohort_sumstats_results.txt \
    --output NDD_genomewide_DCP.tsv.gz --target-count 1 \
    --colname NDD --p-d 0.01 --p-null 0.3

Example, variants already in the reference cohort (all other rows -> NA):
  python ascend_dcp_genomewide.py \
    --muttargs coding_muttargs.tsv.gz \
    --ref-variants PCGC_observed_variants.tsv \
    --ref-sumstats PCGC_sumstats_results.txt \
    --output PCGC_in_cohort_DCP.tsv.gz --target-count 0
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
import sys
import time
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, invgamma

LOG = logging.getLogger("ascend-dcp")

# Numerical defaults recovered from the executed original diagn_rerun_DCP_cleaned notebook.
# Pathogenic mixtures are printed to six decimals; NDD hyperpriors retain full precision.
# The newer hyperprior-adjusted notebook calls these parameters
# MIS_2BETA_PARAMS_DICT and MIS_HYPERPRIOR_PARAMS, respectively.
PATHOGENIC_PARAMS = {
    "AlphaMissense_MT": (1.880629, 0.997002, 8.291691, 1.166338, 0.733022),
    "REVEL_MT": (1.188199, 0.812235, 4.562927, 0.816636, 0.742710),
    "PrimateAI-3D_MT": (1.471729, 0.875660, 4.214442, 0.866708, 0.825541),
}
# Above printed table is rounded to six decimals; full-precision pathogenic
# fits can be supplied through --pathogenic-params-json for exact reproduction.
HYPERPRIORS = {
    "AlphaMissense_MT": (0.7128782699438881, 0.6044372099526143),
    "REVEL_MT": (0.6846600276803285, 0.5011943788615009),
    "PrimateAI-3D_MT": (0.9699987442204585, 0.7277170491648675),
}
SCORE_INFO = {
    "AlphaMissense_MT": ("AM", "AM_lambda"),
    "REVEL_MT": ("REVEL", "REVEL_lambda"),
    "PrimateAI-3D_MT": ("PAI", "PAI_lambda"),
}
GENE = "ensembl_gene_id"
VARIANT_KEY = ("#CHROM", "POS", "REF", "ALT", GENE)
REF_LOF = ("LoF_total_varN", "LoF_total_lambda", "LoF_enrich_lambda")


@dataclass
class Posterior:
    mean: float
    lo: float
    hi: float
    density: np.ndarray | None = None


@dataclass
class GeneScore:
    status: str
    n_ref: int = 0
    mu: float = np.nan
    adjusted: Posterior | None = None
    old: Posterior | None = None
    score_only: Posterior | None = None


def _read_tsv(path: str, usecols=None):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                       usecols=usecols, low_memory=False)


def _require_columns(actual, expected, where):
    missing = set(expected) - set(actual)
    if missing:
        raise ValueError(f"{where}: missing columns {sorted(missing)}")


def _numeric(s):
    return pd.to_numeric(s, errors="coerce").to_numpy(dtype=float)


def _chrom(series):
    s = series.astype(str).str.strip().str.replace(r"^chr", "", case=False, regex=True).str.upper()
    return s.replace({"M": "MT"})


def _normalized_key(df):
    _require_columns(df.columns, VARIANT_KEY, "Variant table")
    pos = pd.to_numeric(df["POS"], errors="coerce")
    if pos.isna().any() or (pos < 1).any() or (pos % 1 != 0).any():
        raise ValueError("Non-integer/missing POS in variant table")
    return pd.MultiIndex.from_arrays(
        [_chrom(df["#CHROM"]), pos.astype(np.int64),
         df["REF"].str.strip().str.upper(), df["ALT"].str.strip().str.upper(),
         df[GENE].str.strip()],
        names=VARIANT_KEY,
    )


def _check_param_dict(params, lengths, name):
    for score in SCORE_INFO:
        if score not in params:
            raise ValueError(f"{name}: missing {score}")
        arr = np.asarray(params[score], dtype=float)
        if len(arr) != lengths or not np.all(np.isfinite(arr)) or np.any(arr <= 0):
            raise ValueError(f"{name}: invalid parameters for {score}: {arr}")
        if lengths == 5 and arr[-1] > 1:
            raise ValueError(f"{name}: mixture probability out of bounds: {score}")
    return {k: tuple(map(float, params[k])) for k in SCORE_INFO}


def _path_pdf(x, params):
    a1, b1, a2, b2, pi = params
    return (1 - pi) * beta.pdf(x, a1, b1) + pi * beta.pdf(x, a2, b2)


def _focal_update(T, fx):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.divide(T * fx, 1.0 - T + T * fx)


def _trapz_weights(grid):
    # ∫f dT ≈ sum(w_i*f_i); necessary to match notebook grid integration.
    w = np.empty_like(grid)
    w[0] = (grid[1] - grid[0]) / 2
    w[-1] = (grid[-1] - grid[-2]) / 2
    w[1:-1] = (grid[2:] - grid[:-2]) / 2
    return w


def _posterior_on_grid(grid, weights, logpost, keep_density):
    finite = np.isfinite(logpost)
    if not finite.any():
        raise FloatingPointError("All posterior grid logweights are nonfinite")
    values = np.zeros(len(grid), dtype=float)
    values[finite] = np.exp(logpost[finite] - np.max(logpost[finite]))
    norm = np.dot(values, weights)
    if not np.isfinite(norm) or norm <= 0:
        raise FloatingPointError("Posterior normalizer is zero/nonfinite")
    values /= norm
    mean = float(np.dot(grid * values, weights))
    cdf = np.concatenate(([0.0], np.cumsum(
        (values[:-1] + values[1:]) * np.diff(grid) / 2
    )))
    cdf /= cdf[-1]
    lo, hi = np.interp([0.025, 0.975], cdf, grid)
    return Posterior(mean, float(lo), float(hi), values if keep_density else None)


def _invgamma_interval_prob(lo, hi, shape, scale):
    prob = invgamma.sf(lo, a=shape, scale=scale) - invgamma.sf(hi, a=shape, scale=scale)
    if not np.isfinite(prob) or prob <= 0:
        prob = invgamma.cdf(hi, a=shape, scale=scale) - invgamma.cdf(lo, a=shape, scale=scale)
    return float(prob)


def _truncated_quantile(q, lo, shape, scale):
    mass = _invgamma_interval_prob(lo, 1.0, shape, scale)
    if mass <= 0 or not np.isfinite(mass):
        raise FloatingPointError("Invalid truncated inverse-gamma interval mass")
    sx = np.clip(invgamma.sf(lo, a=shape, scale=scale) - q * mass,
                 np.finfo(float).tiny, 1.0)
    return float(invgamma.isf(sx, a=shape, scale=scale))


def _plof_posterior(mu, n, p_D, p_null):
    """Analytic pLoF mean/95% interval as in diagnostics_core_stable_retry.py."""
    a = p_D / (1 - p_null * (1 - p_D))
    if n:
        denominator = _invgamma_interval_prob(a, 1.0, n + 1, mu)
        numerator = _invgamma_interval_prob(a, 1.0, n, mu)
        if denominator <= 0 or not np.isfinite(denominator):
            raise FloatingPointError("Invalid pLoF posterior mass")
        mean_T1 = np.clip(mu / n * (numerator / denominator), a, 1.0)
        mean = (1 - mean_T1) / (1 - p_D)
    else:
        # Rare case: 0 observed and no target added. Keep defined, as in core.
        grid = np.linspace(0, (1-a)/(1-p_D), 5001)
        t1 = 1 - grid*(1-p_D)
        pdf = invgamma.pdf(t1, a=1, scale=mu)
        mean = np.trapezoid(grid*pdf, grid) / np.trapezoid(pdf, grid)
    q1 = _truncated_quantile(0.975, a, n+1, mu)
    q2 = _truncated_quantile(0.025, a, n+1, mu)
    ci_low = np.clip((1-q1)/(1-p_D), 0, (1-a)/(1-p_D))
    ci_high = np.clip((1-q2)/(1-p_D), 0, (1-a)/(1-p_D))
    return float(mean), float(ci_low), float(ci_high)


class ReferenceModel:
    def __init__(self, variants_path, sumstats_path, *, target_count, p_D, p_null,
                 path_params, hyperpriors, grid_points=4001, cached_genes=96):
        self.target_count = target_count
        self.p_D = p_D
        self.p_null = p_null
        self.path_params = path_params
        self.hyperpriors = hyperpriors
        self.T = np.linspace(1e-5, 1-1e-5, grid_points)
        self.w = _trapz_weights(self.T)
        self.score_log_prior = {
            score: beta.logpdf(self.T, *self.hyperpriors[score])
            for score in SCORE_INFO
        }

        ss = _read_tsv(str(sumstats_path))
        _require_columns(ss.columns,
                         ["ENS_ID", "syn_varN", *REF_LOF,
                          *(lambda_col for _, lambda_col in SCORE_INFO.values())],
                         "ASCEND reference sumstats")
        if (ss["ENS_ID"] == "").any() or ss["ENS_ID"].duplicated().any():
            raise ValueError("Reference ENS_ID must be nonmissing and unique")
        syn = _numeric(ss["syn_varN"])
        if np.any(np.isfinite(syn) & (syn < 0)) or np.any(np.isinf(syn)):
            raise ValueError("Invalid synonymous reference counts")
        self.syn_total = float(np.nansum(syn))
        if self.syn_total <= 0:
            raise ValueError("Reference syn_varN genome-wide sum must be positive")
        self.ss = ss.set_index("ENS_ID", drop=True)
        self.gene_ids = list(self.ss.index)
        LOG.info("Reference sumstats: %s genes, synonymous total=%g, missing syn_varN=%d",
                 f"{len(ss):,}", self.syn_total, np.isnan(syn).sum())

        self.reference_scores = {score: {} for score in SCORE_INFO}
        # Read only necessary columns to minimize RAM, plus coordinates for
        # target_count=0. Pandas callable usecols matches existing fields.
        wanted = {GENE, *SCORE_INFO}
        if target_count == 0:
            wanted.update(VARIANT_KEY)
        table = _read_tsv(str(variants_path), usecols=lambda c: c in wanted or c == "SAMPLE_RECURRENCE")
        _require_columns(table.columns, [GENE, *SCORE_INFO], "ASCEND reference variants")
        if (table[GENE] == "").any():
            raise ValueError("Missing gene ID in reference variant file")
        if "SAMPLE_RECURRENCE" in table:
            rec = _numeric(table["SAMPLE_RECURRENCE"])
            recurring = (np.isfinite(rec) & (rec > 1)).sum()
            if recurring:
                LOG.warning("%s reference rows have SAMPLE_RECURRENCE>1; notebook counts rows, "
                            "not recurrence-weighted copies", f"{recurring:,}")
        for score in SCORE_INFO:
            vals = _numeric(table[score])
            good = np.isfinite(vals) & (vals > 0) & (vals < 1)
            small = pd.DataFrame({GENE: table[GENE].loc[good].to_numpy(),
                                  "v": vals[good]})
            self.reference_scores[score] = {
                gene: group["v"].to_numpy(dtype=float)
                for gene, group in small.groupby(GENE, sort=False)
            }
            LOG.info("Reference scored rows %s: %s in %s genes",
                     score, f"{good.sum():,}", f"{len(self.reference_scores[score]):,}")

        self.ref_key = None
        self.ref_keys_unique = None
        self.ref_scores_flat = None
        if target_count == 0:
            _require_columns(table.columns, VARIANT_KEY,
                             "ASCEND reference variants in --target-count 0")
            idx = _normalized_key(table)
            if not idx.is_unique:
                examples = list(idx[idx.duplicated()].unique()[:4])
                raise ValueError("Duplicate gene+coordinate reference keys in target-count=0; "
                                 f"collapse recurrence first. Examples: {examples}")
            self.ref_key = idx
            self.ref_scores_flat = {
                score: _numeric(table[score]) for score in SCORE_INFO
            }
            LOG.info("Reference variant coordinate index ready: %s unique keys", f"{len(idx):,}")
        self.ref_rows = len(table)
        del table

        self.plof = self._prepare_plof()
        cache_size = None if target_count == 1 else cached_genes
        self.score_fit = lru_cache(maxsize=cache_size)(self._compute_gene_score)

    def _prepare_plof(self):
        result = {}
        lof_arrays = [pd.to_numeric(self.ss[c],errors="coerce").to_numpy(dtype=float)
                      for c in REF_LOF]
        for gene, n, target, mu in zip(self.gene_ids, *lof_arrays):
            # ASCEND encodes zero observed LoF/frameshift-indel counts as NA.
            # Only interpret NA as zero when both reference expectations exist;
            # genuinely missing mutation-rate information must stay missing.
            if np.isnan(n) and np.isfinite(target) and np.isfinite(mu):
                n = 0.0
            values = (n, target, mu)
            if not (np.isfinite(n) and np.isfinite(target) and np.isfinite(mu)):
                result[gene] = (np.nan, np.nan, np.nan, "missing_lof_reference")
            elif min(values) < 0 or n != int(n):
                result[gene] = (np.nan, np.nan, np.nan, "invalid_lof_reference")
            elif mu <= 0:
                result[gene] = (np.nan, np.nan, np.nan, "zero_lof_expectation")
            else:
                try:
                    a, lo, hi = _plof_posterior(mu, int(n) + self.target_count,
                                                 self.p_D, self.p_null)
                    result[gene] = (a, lo, hi, "ok")
                except (FloatingPointError, ValueError, OverflowError):
                    result[gene] = (np.nan, np.nan, np.nan, "numerical_failure")
        LOG.info("pLoF posterior precomputed for %s genes; status counts: %s",
                 f"{len(result):,}", dict(Counter(row[3] for row in result.values())))
        return result

    def _compute_gene_score(self, gene, score):
        if gene not in self.ss.index:
            return GeneScore("gene_not_in_reference")
        raw = self.ss.at[gene, SCORE_INFO[score][1]]
        lam = pd.to_numeric(pd.Series([raw]), errors="coerce").iloc[0]
        if pd.isna(lam):
            return GeneScore("missing_reference_lambda")
        if not np.isfinite(lam) or lam <= 0:
            return GeneScore("invalid_reference_lambda")
        mu = float(lam) * self.syn_total
        scores = self.reference_scores[score].get(gene, np.empty(0, dtype=float))
        n_ref = len(scores)
        n = n_ref + self.target_count
        a = self.p_D
        T1 = 1 - self.T * (1-a)
        norm = _invgamma_interval_prob(a, 1.0, n+1, mu)
        if not np.isfinite(norm) or norm <= 0:
            return GeneScore("numerical_failure_enrichment", n_ref, mu)
        enrich_pdf = (1-a) * invgamma.pdf(T1, a=n+1, scale=mu) / norm
        # Match the original helper's 1e-300 floor in the enrichment term.
        log_enrich = np.log(np.maximum(enrich_pdf, 1e-300))
        params = self.path_params[score]
        fx = _path_pdf(scores, params)
        if np.any(~np.isfinite(fx)):
            return GeneScore("numerical_failure_score_pdf", n_ref, mu)
        # Matrix vectorizes likelihood over all observed gene scores.
        # Keep log-space for numerical stability.
        if len(fx):
            with np.errstate(divide="ignore", invalid="ignore"):
                likelihood = np.sum(np.log1p(self.T[:, None] * (fx[None, :] - 1)), axis=1)
        else:
            likelihood = np.zeros_like(self.T)
        keep_density = self.target_count == 0
        try:
            adj = _posterior_on_grid(
                self.T, self.w, log_enrich + self.score_log_prior[score] + likelihood,
                keep_density)
            old = _posterior_on_grid(
                self.T, self.w, log_enrich + likelihood, keep_density)
            corrected = _posterior_on_grid(
                self.T, self.w, self.score_log_prior[score] + likelihood,
                keep_density)
        except (FloatingPointError, ValueError, OverflowError):
            return GeneScore("numerical_failure_grid", n_ref, mu)
        return GeneScore("ok", n_ref, mu, adj, old, corrected)

    def precompute(self):
        if self.target_count == 1:
            LOG.info("Computing all reference gene/score posteriors once...")
            t = time.monotonic()
            for i, gene in enumerate(self.gene_ids, start=1):
                for score in SCORE_INFO:
                    self.score_fit(gene, score)
                if i % 2000 == 0:
                    LOG.info("Gene posteriors: %s/%s, %.1fs", f"{i:,}",
                             f"{len(self.gene_ids):,}", time.monotonic()-t)
            LOG.info("Finished per-gene precomputation in %.1fs", time.monotonic()-t)
        else:
            LOG.info("target_count=0: lazy per-gene density cache (max %d gene/score pairs) "
                     "to avoid holding every 4001-point posterior in RAM", self.score_fit.cache_info().maxsize)

    def gene_table(self, path):
        """Optional gene-by-score summary for inspection/audit (not a cache input)."""
        with (gzip.open(path, "wt") if str(path).endswith(".gz") else open(path,"w")) as f:
            f.write("ENS_ID\tscore\tn_reference\tmu_reference\tgene_posterior_mean\tgene_posterior_mean_no_hyperprior\tgene_score_only_hyperprior_mean\tstatus\n")
            for gene in self.gene_ids:
                for score in SCORE_INFO:
                    fit = self.score_fit(gene, score)
                    f.write("\t".join([gene, score, str(fit.n_ref), str(fit.mu),
                                       str(fit.adjusted.mean) if fit.adjusted else "NA",
                                       str(fit.old.mean) if fit.old else "NA",
                                       str(fit.score_only.mean) if fit.score_only else "NA",
                                       fit.status]) + "\n")
        LOG.info("Wrote per-gene posterior table: %s", path)


def _incohort_dcp(full_posterior, x, fx, T, w, *, with_ci=False):
    """Exact leave-one-score-out update from full posterior (vectorized).

    full(T) ∝ p_enrich(T|n_ref)*hyperprior(T)*L_all(T).
    Divide by focal likelihood L_x(T) to obtain leave-one-out posterior,
    then apply focal Bayes update to its mean. This matches the notebook.
    Operates in batches to limit memory for wide genomic chunks.
    """
    if full_posterior is None or full_posterior.density is None:
        return np.full(len(x), np.nan), np.full(len(x),np.nan), np.full(len(x),np.nan)
    density = full_posterior.density
    dcp = np.empty(len(fx), dtype=float)
    ci_lo = np.full(len(fx), np.nan)
    ci_hi = np.full(len(fx), np.nan)
    for start in range(0, len(fx), 96):
        stop = min(start+96, len(fx))
        ratio = 1.0 + (fx[start:stop, None] - 1.0) * T[None, :]
        # All focal likelihoods are positive for T∈(0,1).
        minus = density[None, :] / ratio
        norm = minus @ w
        mean_minus = (minus * T[None,:]) @ w / norm
        dcp[start:stop] = _focal_update(mean_minus, fx[start:stop])
        if with_ci:
            minus = minus / norm[:, None]
            cdf = np.concatenate((np.zeros((len(minus),1)), np.cumsum(
                (minus[:,:-1] + minus[:,1:]) * np.diff(T)[None,:] / 2,
                axis=1)),axis=1)
            cdf /= cdf[:,-1,None]
            # Row-wise interpolation needed for varying cumulative densities.
            for j in range(len(minus)):
                qlow, qhigh = np.interp([0.025,0.975],cdf[j],T)
                ci_lo[start+j] = _focal_update(qlow,fx[start+j])
                ci_hi[start+j] = _focal_update(qhigh,fx[start+j])
    return dcp, ci_lo, ci_hi


def annotate_chunk(df, model, *, with_ci=False, colname="", output_format="legacy"):
    """Annotate a chunk, optionally emitting three backward-compatible DCP columns.

    legacy: original variant columns + the three <cohort>_PP_<score>_4 columns.
    both:   legacy columns plus all modern diagnostic/status columns.
    modern: unchanged modern diagnostic/status output (no legacy columns).
    """
    original_columns = list(df.columns)
    if output_format not in ("legacy", "both", "modern"):
        raise ValueError("output_format must be legacy, both, or modern")
    cohort = str(colname).strip().rstrip("_")
    if any(c in cohort for c in "\t\r\n"):
        raise ValueError("colname must not contain tabs or newlines")
    cohort_prefix = f"{cohort}_" if cohort else ""
    legacy_names = [f"{cohort_prefix}PP_{score}_4" for score in SCORE_INFO]
    if output_format in ("legacy", "both"):
        existing = set(legacy_names).intersection(original_columns)
        if existing:
            raise ValueError(f"Input already contains requested legacy columns: {sorted(existing)}")
    needed = [GENE, "LOFTEE-flag", "Synonymous-flag", *SCORE_INFO]
    _require_columns(df.columns, needed, "Genome-wide muttargs")
    if any(c in df.columns for c in ("AM_DCP", "REVEL_DCP", "PAI_DCP", "pLoF_DCP")):
        raise ValueError("muttargs already contains a DCP output column")

    syn = _numeric(df["Synonymous-flag"]) == 1
    plof = (_numeric(df["LOFTEE-flag"]) == 1)
    if "Frameshift-indel-flag" in df:
        plof |= (_numeric(df["Frameshift-indel-flag"]) == 1)
    plof &= ~syn
    missense = ~syn & ~plof
    genes = df[GENE].astype(str).str.strip()
    ref_row = np.full(len(df), -1, dtype=np.int64)
    if model.target_count == 0:
        ref_row = model.ref_key.get_indexer(_normalized_key(df))
    eligible_in_cohort = (ref_row >= 0) if model.target_count == 0 else np.ones(len(df),dtype=bool)
    out = df.copy()
    n = len(df)

    # Initialize a consistent output schema, including NA/status for variants
    # not scored (synonymous, unmatched, missing score/target).
    numeric_cols = ["pLoF_DCP", "pLoF_DCP_CI_low", "pLoF_DCP_CI_high"]
    for score, (prefix, _) in SCORE_INFO.items():
        numeric_cols += [f"{prefix}_DCP",f"{prefix}_DCP_no_hyperprior",
                         f"{prefix}_DCP_score_corrected"]
        if with_ci:
            numeric_cols += [f"{prefix}_DCP_CI_low",f"{prefix}_DCP_CI_high"]
    for c in numeric_cols:
        out[c] = np.nan
    out["pLoF_status"] = np.full(n, "not_plof", dtype=object)
    for prefix, _ in SCORE_INFO.values():
        out[f"{prefix}_status"] = np.full(n,"not_missense",dtype=object)

    # pLoF per-gene lookup: all qualifying SNPs in gene share a posterior.
    ix_plof = np.flatnonzero(plof)
    if len(ix_plof):
        pp = [model.plof.get(genes.iat[i], (np.nan,np.nan,np.nan,"gene_not_in_reference"))
              if eligible_in_cohort[i] else (np.nan,np.nan,np.nan,"variant_not_in_reference")
              for i in ix_plof]
        for column_idx, column in enumerate(["pLoF_DCP", "pLoF_DCP_CI_low", "pLoF_DCP_CI_high","pLoF_status"]):
            out.iloc[ix_plof, out.columns.get_loc(column)] = [v[column_idx] for v in pp]

    for score, (prefix, _) in SCORE_INFO.items():
        val = _numeric(df[score])
        eligible = missense & (np.isfinite(val) & (val>0) & (val<1))
        statuses = np.full(n, "not_missense",dtype=object)
        statuses[missense] = "missing_or_invalid_score"
        if model.target_count == 0:
            statuses[eligible & ~eligible_in_cohort] = "variant_not_in_reference"
        else:
            statuses[eligible] = "ok"
        if model.target_count == 0:
            matched = eligible & eligible_in_cohort
            if matched.any():
                orig = model.ref_scores_flat[score][ref_row[matched]]
                good = np.isfinite(orig) & (orig>0) & (orig<1)
                agrees = good & np.isclose(orig, val[matched], atol=1e-10, rtol=1e-8)
                good_ix = np.flatnonzero(matched)
                statuses[good_ix[~good]] = "reference_score_missing"
                statuses[good_ix[good & ~agrees]] = "reference_score_mismatch"
                eligible[good_ix[~agrees]] = False
                statuses[good_ix[agrees]] = "ok"
        subset = np.flatnonzero(eligible)
        # Evaluate the costly two-Beta pdf ONCE per score and chunk, rather
        # than calling scipy thousands of times for individual genes.
        fx_all = np.full(n, np.nan)
        if len(subset):
            fx_all[subset] = _path_pdf(val[subset], model.path_params[score])
        # Single O(N) grouping pass; never repeatedly scan the whole chunk
        # for each gene (which would make genome-wide scoring quadratic).
        for gene, ix_group in pd.Series(subset).groupby(genes.iloc[subset].to_numpy(), sort=False):
            idx = ix_group.to_numpy(dtype=int)
            fit = model.score_fit(gene,score)
            if fit.status != "ok":
                statuses[idx] = fit.status
                continue
            fx = fx_all[idx]
            valid_fx = np.isfinite(fx) & (fx>0)
            if not valid_fx.all():
                statuses[idx[~valid_fx]] = "invalid_focal_likelihood"
                idx = idx[valid_fx]
                fx = fx[valid_fx]
            if not len(idx):
                continue
            if model.target_count == 1:
                dcp = _focal_update(fit.adjusted.mean,fx)
                plain = _focal_update(fit.old.mean,fx)
                scoreonly = _focal_update(fit.score_only.mean,fx)
                if with_ci:
                    low = _focal_update(fit.adjusted.lo,fx)
                    high = _focal_update(fit.adjusted.hi,fx)
            else:
                x = val[idx]
                dcp, low, high = _incohort_dcp(
                    fit.adjusted,x,fx,model.T,model.w,with_ci=with_ci)
                plain,_,_ = _incohort_dcp(fit.old,x,fx,model.T,model.w)
                scoreonly,_,_ = _incohort_dcp(fit.score_only,x,fx,model.T,model.w)
            out.iloc[idx,out.columns.get_loc(f"{prefix}_DCP")] = dcp
            out.iloc[idx,out.columns.get_loc(f"{prefix}_DCP_no_hyperprior")] = plain
            out.iloc[idx,out.columns.get_loc(f"{prefix}_DCP_score_corrected")] = scoreonly
            if with_ci:
                out.iloc[idx,out.columns.get_loc(f"{prefix}_DCP_CI_low")] = low
                out.iloc[idx,out.columns.get_loc(f"{prefix}_DCP_CI_high")] = high
        out[f"{prefix}_status"] = statuses

    if output_format == "modern":
        return out

    # Legacy schema: one DCP column per missense score. All three carry the
    # identical gene-level pLoF DCP for pLoF variants. For missense variants,
    # each column receives the corresponding score-specific DCP. Synonymous
    # variants and ineligible variants remain NA.
    for score, (prefix, _) in SCORE_INFO.items():
        legacy_column = f"{cohort_prefix}PP_{score}_4"
        out[legacy_column] = np.where(
            plof,
            out["pLoF_DCP"].to_numpy(dtype=float),
            out[f"{prefix}_DCP"].to_numpy(dtype=float),
        )

    if output_format == "legacy":
        # Exactly three new DCP columns per cohort (plus all input columns).
        return out[original_columns + legacy_names]
    return out


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--muttargs",required=True,help="Full genome-wide ASCEND coding SNP feature table (.tsv[.gz])")
    p.add_argument("--ref-variants",required=True,help="ASCEND observed reference-cohort variants (.tsv[.gz])")
    p.add_argument("--ref-sumstats",required=True,help="ASCEND reference-cohort per-gene results (.tsv[.gz])")
    p.add_argument("--output",required=True,help="Annotated TSV; .gz enables gzip output")
    p.add_argument("--colname", "--cohort-prefix", dest="colname", default="",
                   help="Cohort name prefixed to legacy columns (e.g. ASD -> ASD_PP_AlphaMissense_MT_4). Default: no prefix")
    p.add_argument("--output-format", choices=["legacy", "both", "modern"], default="legacy",
                   help="legacy: exactly three DCP columns plus original input (default); both: legacy plus modern diagnostic columns; modern: original output schema")
    p.add_argument("--target-count",type=int,choices=[0,1],default=1)
    p.add_argument("--p-d",type=float,default=0.01,help="Phenotype prevalence; default 0.01")
    p.add_argument("--p-null",type=float,default=0.0,help="pLoF misannotation rate; default 0")
    p.add_argument("--chunksize",type=int,default=50000,help="Rows per I/O chunk; default 50000")
    p.add_argument("--grid-points",type=int,default=4001,help="DCP integration grid; default 4001")
    p.add_argument("--cache-genes",type=int,default=96,help="Number of cached gene-score posteriors in target_count=0")
    p.add_argument("--pathogenic-params-json",default=None,
                   help="Override pathogenic mixture parameters: mapping score -> [a1,b1,a2,b2,pi]")
    p.add_argument("--hyperpriors-json",default=None,
                   help="Override NDD Beta hyperprior parameters: mapping score -> [alpha,beta]")
    p.add_argument("--with-ci",action="store_true",help="Also calculate missense 95%% credible-interval endpoints (slower for target-count=0)")
    p.add_argument("--gene-table-out",default=None,help="Optional per-gene posterior summary TSV")
    p.add_argument("--no-precompute",action="store_true",help="Skip eager precomputation in target_count=1 (compute each gene on demand)")
    p.add_argument("--quiet",action="store_true")
    args=p.parse_args(argv)
    if not 0 < args.p_d < 1 or not 0 <= args.p_null < 1:
        p.error("--p-d must be in (0,1), --p-null in [0,1)")
    if args.chunksize <= 0 or args.grid_points < 101 or args.cache_genes < 1:
        p.error("--chunksize>0, --grid-points>=101, --cache-genes>=1 required")
    paths=[Path(args.muttargs).resolve(),Path(args.ref_variants).resolve(),
           Path(args.ref_sumstats).resolve()]
    if Path(args.output).resolve() in paths:
        p.error("Output must not overwrite any input")
    return args


def main(argv=None):
    args=parse_args(argv)
    logging.basicConfig(level=logging.WARNING if args.quiet else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    pathological = PATHOGENIC_PARAMS
    hyper = HYPERPRIORS
    if args.pathogenic_params_json:
        pathological=json.loads(Path(args.pathogenic_params_json).read_text())
    if args.hyperpriors_json:
        hyper=json.loads(Path(args.hyperpriors_json).read_text())
    pathological=_check_param_dict(pathological, 5,"pathogenic scores")
    hyper=_check_param_dict(hyper, 2,"NDD hyperpriors")
    LOG.info("target_count=%d; p_D=%g; p_null=%g; hyperprior-adjusted DCP enabled",
             args.target_count,args.p_d,args.p_null)
    start=time.monotonic()
    model=ReferenceModel(args.ref_variants,args.ref_sumstats,
                         target_count=args.target_count,p_D=args.p_d,
                         p_null=args.p_null,path_params=pathological,
                         hyperpriors=hyper,grid_points=args.grid_points,
                         cached_genes=args.cache_genes)
    if not args.no_precompute:
        model.precompute()
    if args.gene_table_out:
        model.gene_table(args.gene_table_out)
    output_path=Path(args.output)
    output_path.parent.mkdir(parents=True,exist_ok=True)
    n_rows=0
    stats=Counter()
    reader=pd.read_csv(args.muttargs,sep="\t",dtype=str,keep_default_na=False,
                       chunksize=args.chunksize,low_memory=False)
    open_output = (lambda: gzip.open(output_path,"wt",compresslevel=3)) if str(output_path).endswith(".gz") else (lambda: open(output_path,"w"))
    with open_output() as out:
        for chunk_num,chunk in enumerate(reader,1):
            annotated=annotate_chunk(chunk,model,with_ci=args.with_ci,
                                     colname=args.colname,output_format=args.output_format)
            for c in ["AM_status","REVEL_status","PAI_status","pLoF_status"]:
                if c in annotated.columns:
                    stats.update({f"{c}:{k}":int(v) for k,v in annotated[c].value_counts().items()})
            annotated.to_csv(out,sep="\t",index=False,header=(chunk_num==1),na_rep="NA")
            n_rows+=len(chunk)
            if not args.quiet:
                LOG.info("Wrote %s rows (%s chunks; %.1fs elapsed)",f"{n_rows:,}",
                         f"{chunk_num:,}",time.monotonic()-start)
    LOG.info("Finished %s variants in %.1fs -> %s",f"{n_rows:,}",time.monotonic()-start,args.output)
    LOG.info("Status counts: %s",dict(stats))
    if n_rows == 0:
        LOG.warning("Input table contained no variants")

if __name__ == "__main__":
    main()
