#!/usr/bin/env python3
"""
ASCEND_main.py

End-to-end ASCEND workflow.

Pipeline stages
---------------
1. preprocess.py
       VCF -> observed per-gene summary statistics
       optionally including short candidate frameshift indels

2. reference.py
       add gene-level mutation-rate reference information, gene names,
       missense mutation-rate coordinates, and optionally per-gene coding
       position counts (posN)

3. statistics.py
       calculate LoF-like burden, missense enrichment, and missense
       clustering P-values

4. combine.py
       combine missense score P-values by CCT, then combine broad evidence
       classes using one of:
           fisher
           fisher_restricted
           fisher_discrete

       The default is fisher_discrete with equal weights.

5. fdr.py
       add ASCEND weighted-BH / censored weighted-BH results

6. synonymous_qc.py
       optional synonymous-control analysis at the end of the pipeline

Unlike the lower-level modules, ASCEND_main.py knows where packaged ASCEND
reference/config files live. By default it looks in ../data relative to this
file. Individual paths can be overridden from the command line.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------
# ASCEND modules
# ---------------------------------------------------------------------

try:
    from . import combine
    from . import fdr
    from . import preprocess
    from . import reference
    from . import statistics
    from . import synonymous_qc
except ImportError:
    import combine
    import fdr
    import preprocess
    import reference
    import statistics
    import synonymous_qc


# ---------------------------------------------------------------------
# Packaged data
# ---------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_DATA_DIR = (SCRIPT_DIR / "../data").resolve()

DEFAULT_DATA_FILES = {
    "annotation_file":
        "muttargs5_noOL_RQC_format.txt.gz",

    "by_gene_MR_file":
        "BY_GENE_MR_5.txt.gz",

    "ENS2GeneID_file":
        "ENS_ID2Gene_ID.txt.gz",

    "MR_dist_file":
        "ALLVARS_MR_dist_by_pos5.txt.gz",

    "Uprod_file":
        "Uprod_dists.txt.gz",

    "gene_constraint_file":
        "gene_wFDR_weights_Sfacs50_quant.tsv",

    "OMIM_genes_file":
        "dominant_genes_ENS.txt",

    "coding_positions_file":
        "coding_positions_by_gene.tsv.gz",
}


def resolve_data_paths(
    data_dir: str | None = None,
) -> dict[str, str]:
    """Resolve packaged ASCEND data paths."""
    base = (
        Path(data_dir).resolve()
        if data_dir is not None
        else DEFAULT_DATA_DIR
    )

    return {
        key: str(base / filename)
        for key, filename
        in DEFAULT_DATA_FILES.items()
    }


def use_default_if_none(
    value,
    default_value,
):
    """Use default_value only when value is None."""
    return (
        default_value
        if value is None
        else value
    )


# ---------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------

def write_tsv(
    df: pd.DataFrame,
    output_file: str,
) -> None:
    """Write an ASCEND TSV using NA for missing values."""
    Path(
        output_file
    ).parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    df.to_csv(
        output_file,
        sep="\t",
        index=False,
        na_rep="NA",
    )


def read_tsv(
    path_str: str,
) -> pd.DataFrame:
    """Read TSV/TSV.GZ with inferred compression."""
    return pd.read_table(
        path_str,
        sep="\t",
        compression="infer",
    )


def validate_columns(
    columns,
    required,
    source_name: str = "",
) -> None:
    """Raise a readable error if required columns are missing."""
    missing = (
        set(required)
        - set(columns)
    )

    if missing:
        label = (
            f" in {source_name}"
            if source_name
            else ""
        )

        raise ValueError(
            f"Missing required columns{label}: "
            f"{sorted(missing)}"
        )


def require_existing_file(
    path_str: str | None,
    label: str,
) -> None:
    """Require a reference/config/input file to exist."""
    if path_str is None:
        raise ValueError(
            f"{label} is required but was not supplied."
        )

    if not Path(
        path_str
    ).exists():
        raise FileNotFoundError(
            f"{label} does not exist: {path_str}"
        )


def split_input_files(
    input_files,
) -> dict[str, list[str]]:
    """Split inputs into VCF and non-VCF summary-stat files."""
    vcf_files = []
    sumstat_files = []

    for file_name in input_files:
        file_name = file_name.strip()

        if not file_name:
            continue

        if (
            file_name.endswith(".vcf")
            or file_name.endswith(".vcf.gz")
        ):
            vcf_files.append(
                file_name
            )
        else:
            sumstat_files.append(
                file_name
            )

    return {
        "vcfs": vcf_files,
        "sumstats": sumstat_files,
    }


def file_mask_from_path(
    path_str: str,
) -> str:
    """Create a stable output mask from an input filename."""
    base = os.path.basename(
        path_str
    )

    for suffix in [
        ".vcf.gz",
        ".vcf",
        ".tsv.gz",
        ".tsv",
        ".txt.gz",
        ".txt",
    ]:
        if base.endswith(
            suffix
        ):
            base = base[
                : -len(suffix)
            ]
            break

    return base


# ---------------------------------------------------------------------
# Preprocessing and reference annotation
# ---------------------------------------------------------------------

def require_reference_args(
    by_gene_MR_file: str | None,
    ENS2GeneID_file: str | None,
    MR_dist_file: str | None,
) -> None:
    """Require the standard reference-annotation inputs."""
    require_existing_file(
        by_gene_MR_file,
        "by-gene mutation-rate reference file",
    )

    require_existing_file(
        ENS2GeneID_file,
        "ENS_ID-to-gene-name mapping file",
    )

    require_existing_file(
        MR_dist_file,
        "per-position MR-distance reference file",
    )


def preprocess_one_vcf(
    vcf_file: str,
    annotation_file: str,
    out_prefix: str,
    write_variant_table: bool = True,
    include_indels: bool = False,
    max_indel_length: int = 30,
) -> str:
    """
    Preprocess one VCF and return the observed per-gene summary-stat filename.
    """
    require_existing_file(
        vcf_file,
        "input VCF",
    )

    require_existing_file(
        annotation_file,
        "variant annotation/mutation-target file",
    )

    vcf_mask = file_mask_from_path(
        vcf_file
    )

    sample_prefix = (
        f"{out_prefix}_{vcf_mask}"
    )

    (
        gene_stats,
        observed_variants,
    ) = preprocess.preprocess_vcf(
        vcf_file=vcf_file,
        annotation_file=annotation_file,
        keep_variant_table=write_variant_table,
        include_indels=include_indels,
        max_indel_length=max_indel_length,
    )

    observed_sumstats_file = (
        f"{sample_prefix}_observed_sumstats.tsv"
    )

    write_tsv(
        gene_stats,
        observed_sumstats_file,
    )

    if write_variant_table:
        observed_variants_file = (
            f"{sample_prefix}_observed_variants.tsv"
        )

        write_tsv(
            observed_variants,
            observed_variants_file,
        )

    return observed_sumstats_file


def add_reference_to_observed_sumstats(
    observed_sumstats_file: str,
    by_gene_MR_file: str,
    ENS2GeneID_file: str,
    MR_dist_file: str,
    out_prefix: str,
    include_indels: bool = False,
    coding_positions_file: str | None = None,
) -> str:
    """
    Add ASCEND reference annotations to one observed summary-stat file.
    """
    require_reference_args(
        by_gene_MR_file,
        ENS2GeneID_file,
        MR_dist_file,
    )

    if include_indels:
        require_existing_file(
            coding_positions_file,
            "per-gene coding-position file",
        )

    sample_mask = file_mask_from_path(
        observed_sumstats_file
    )

    reference_file = (
        f"{out_prefix}_{sample_mask}"
        "_reference_annotated.tsv"
    )

    reference.update_sumstats_file_with_reference(
        observed_sumstats_file=observed_sumstats_file,
        by_gene_mr_file=by_gene_MR_file,
        gene_name_file=ENS2GeneID_file,
        mr_dist_file=MR_dist_file,
        output_file=reference_file,
        include_indels=include_indels,
        coding_positions_file=coding_positions_file,
    )

    return reference_file


def detect_sumstats_stage(
    sumstats_file: str,
) -> str:
    """
    Detect whether a non-VCF input is observed or reference-annotated.

    Returns
    -------
    "observed" or "reference"
    """
    df_head = pd.read_table(
        sumstats_file,
        sep="\t",
        compression="infer",
        nrows=5,
    )

    cols = set(
        df_head.columns
    )

    reference_markers = {
        "AM_lambda",
        "REVEL_lambda",
        "PAI_lambda",
        "Lof_lambda",
        "syn_lambda",
        "missense_lambda",
        "missense_MTs",
        "missense_MTs_by_pos",
    }

    if reference_markers.issubset(
        cols
    ):
        return "reference"

    observed_markers = {
        "Lof_varN",
        "syn_varN",
        "missense_positions",
    }

    if (
        observed_markers.issubset(
            cols
        )
        and (
            "ENS_ID" in cols
            or "#ENS_ID" in cols
        )
    ):
        return "observed"

    raise ValueError(
        "Could not detect whether "
        f"{sumstats_file} is an observed or "
        "reference-annotated summary-stat file. "
        "Use --sumstats_stage observed or reference."
    )


def prepare_reference_annotated_inputs(
    input_files,
    out_prefix: str,
    annotation_file: str | None = None,
    by_gene_MR_file: str | None = None,
    ENS2GeneID_file: str | None = None,
    MR_dist_file: str | None = None,
    coding_positions_file: str | None = None,
    include_indels: bool = False,
    max_indel_length: int = 30,
    sumstats_stage: str = "auto",
    write_variant_tables: bool = True,
    verbose: bool = False,
) -> list[str]:
    """
    Convert all supplied inputs to reference-annotated summary-stat files.
    """
    file_process_dict = split_input_files(
        input_files
    )

    reference_annotated_files = []

    # -------------------------------------------------------------
    # VCF inputs
    # -------------------------------------------------------------

    if file_process_dict[
        "vcfs"
    ]:
        require_existing_file(
            annotation_file,
            "variant annotation/mutation-target file",
        )

        require_reference_args(
            by_gene_MR_file,
            ENS2GeneID_file,
            MR_dist_file,
        )

        if include_indels:
            require_existing_file(
                coding_positions_file,
                "per-gene coding-position file",
            )

    for vcf_file in file_process_dict[
        "vcfs"
    ]:
        if verbose:
            print(
                f"Preprocessing VCF: {vcf_file}"
            )

        observed_sumstats_file = (
            preprocess_one_vcf(
                vcf_file=vcf_file,
                annotation_file=annotation_file,
                out_prefix=out_prefix,
                write_variant_table=write_variant_tables,
                include_indels=include_indels,
                max_indel_length=max_indel_length,
            )
        )

        if verbose:
            print(
                "Adding reference annotations: "
                f"{observed_sumstats_file}"
            )

        reference_file = (
            add_reference_to_observed_sumstats(
                observed_sumstats_file=
                    observed_sumstats_file,

                by_gene_MR_file=
                    by_gene_MR_file,

                ENS2GeneID_file=
                    ENS2GeneID_file,

                MR_dist_file=
                    MR_dist_file,

                out_prefix=
                    out_prefix,

                include_indels=
                    include_indels,

                coding_positions_file=
                    coding_positions_file,
            )
        )

        reference_annotated_files.append(
            reference_file
        )

    # -------------------------------------------------------------
    # Per-gene summary-stat inputs
    # -------------------------------------------------------------

    for sumstats_file in file_process_dict[
        "sumstats"
    ]:
        require_existing_file(
            sumstats_file,
            "input summary-stat file",
        )

        stage = (
            detect_sumstats_stage(
                sumstats_file
            )
            if sumstats_stage == "auto"
            else sumstats_stage
        )

        if stage == "reference":
            if verbose:
                print(
                    "Using reference-annotated "
                    f"summary stats: {sumstats_file}"
                )

            reference_annotated_files.append(
                sumstats_file
            )

        elif stage == "observed":
            require_reference_args(
                by_gene_MR_file,
                ENS2GeneID_file,
                MR_dist_file,
            )

            if include_indels:
                require_existing_file(
                    coding_positions_file,
                    "per-gene coding-position file",
                )

            if verbose:
                print(
                    "Adding reference annotations "
                    "to observed summary stats: "
                    f"{sumstats_file}"
                )

            reference_file = (
                add_reference_to_observed_sumstats(
                    observed_sumstats_file=
                        sumstats_file,

                    by_gene_MR_file=
                        by_gene_MR_file,

                    ENS2GeneID_file=
                        ENS2GeneID_file,

                    MR_dist_file=
                        MR_dist_file,

                    out_prefix=
                        out_prefix,

                    include_indels=
                        include_indels,

                    coding_positions_file=
                        coding_positions_file,
                )
            )

            reference_annotated_files.append(
                reference_file
            )

        else:
            raise ValueError(
                "--sumstats_stage must be one of: "
                "auto, observed, reference."
            )

    if not reference_annotated_files:
        raise ValueError(
            "No usable input files were supplied."
        )

    if verbose:
        print(
            "Reference-annotated inputs:"
        )
        for file_name in (
            reference_annotated_files
        ):
            print(
                f"  {file_name}"
            )

    return reference_annotated_files


# ---------------------------------------------------------------------
# Join cohorts
# ---------------------------------------------------------------------

def combine_two_values(
    val1,
    val2,
):
    """
    Sum observed values while preserving ASCEND missing-value behavior.
    """
    if (
        pd.isna(val1)
        and pd.isna(val2)
    ):
        return np.nan

    if pd.isna(
        val1
    ):
        return val2

    if pd.isna(
        val2
    ):
        return val1

    return (
        val1
        + val2
    )


def concat_two_cells(
    val1,
    val2,
):
    """Concatenate comma-separated cells while preserving NA."""
    if (
        pd.isna(val1)
        and pd.isna(val2)
    ):
        return np.nan

    if pd.isna(
        val1
    ):
        return val2

    if pd.isna(
        val2
    ):
        return val1

    return ",".join(
        str(val1).split(",")
        + str(val2).split(",")
    )


def join2_sumstat_dfs(
    df1: pd.DataFrame,
    df2: pd.DataFrame,
) -> pd.DataFrame:
    """
    Join two reference-annotated ASCEND summary-stat DataFrames.
    """
    validate_columns(
        df1.columns,
        {"ENS_ID"},
        "first summary-stat DataFrame",
    )

    validate_columns(
        df2.columns,
        {"ENS_ID"},
        "second summary-stat DataFrame",
    )

    df1 = (
        df1
        .sort_values(
            by="ENS_ID"
        )
        .reset_index(
            drop=True
        )
    )

    df2 = (
        df2
        .sort_values(
            by="ENS_ID"
        )
        .reset_index(
            drop=True
        )
    )

    if len(
        df1
    ) != len(
        df2
    ):
        raise ValueError(
            "Cannot join summary-stat files with "
            "different numbers of genes: "
            f"{len(df1)} vs {len(df2)}"
        )

    if not df1[
        "ENS_ID"
    ].equals(
        df2["ENS_ID"]
    ):
        raise ValueError(
            "Cannot join summary-stat files: "
            "ENS_ID columns do not match after sorting."
        )

    constant_columns = [
        "ENS_ID",
        "Gene_Name",
        "AM_lambda",
        "REVEL_lambda",
        "PAI_lambda",
        "Lof_lambda",
        "syn_lambda",
        "missense_lambda",
    ]

    # posN is reference information and must never be summed.
    posN_present = (
        "posN" in df1.columns
        or "posN" in df2.columns
    )

    if posN_present:
        validate_columns(
            df1.columns,
            {"posN"},
            "first summary-stat DataFrame",
        )

        validate_columns(
            df2.columns,
            {"posN"},
            "second summary-stat DataFrame",
        )

        constant_columns.append(
            "posN"
        )

    sum_columns = [
        "AM_y",
        "REVEL_y",
        "PAI_y",
        "Lof_varN",
        "syn_varN",
    ]

    # New reference files contain indel_varN even for SNV-only runs.
    indel_present = (
        "indel_varN" in df1.columns
        or "indel_varN" in df2.columns
    )

    if indel_present:
        validate_columns(
            df1.columns,
            {"indel_varN"},
            "first summary-stat DataFrame",
        )

        validate_columns(
            df2.columns,
            {"indel_varN"},
            "second summary-stat DataFrame",
        )

        sum_columns.append(
            "indel_varN"
        )

    concat_columns = [
        "missense_positions",
        "missense_MTs",
        "missense_MTs_by_pos",
    ]

    validate_columns(
        df1.columns,
        constant_columns
        + sum_columns
        + concat_columns,
        "first summary-stat DataFrame",
    )

    validate_columns(
        df2.columns,
        constant_columns
        + sum_columns
        + concat_columns,
        "second summary-stat DataFrame",
    )

    sum_df = pd.DataFrame()

    for col in constant_columns:
        sum_df[
            col
        ] = df1[
            col
        ]

    for col in sum_columns:
        sum_df[
            col
        ] = [
            combine_two_values(
                val1,
                val2,
            )
            for val1, val2
            in zip(
                df1[col],
                df2[col],
            )
        ]

    for col in concat_columns:
        sum_df[
            col
        ] = [
            concat_two_cells(
                val1,
                val2,
            )
            for val1, val2
            in zip(
                df1[col],
                df2[col],
            )
        ]

    return sum_df


def join_sumstat_files(
    sumstat_filelist,
) -> pd.DataFrame:
    """Join multiple reference-annotated summary-stat files."""
    if not sumstat_filelist:
        raise ValueError(
            "sumstat_filelist is empty."
        )

    current_df = read_tsv(
        sumstat_filelist[0]
    )

    for sumstat_file in (
        sumstat_filelist[1:]
    ):
        next_df = read_tsv(
            sumstat_file
        )

        current_df = (
            join2_sumstat_dfs(
                current_df,
                next_df,
            )
        )

    return current_df


# ---------------------------------------------------------------------
# P-value combination
# ---------------------------------------------------------------------

def add_combination_statistics(
    df: pd.DataFrame,
    combine_method: str = "fisher_discrete",
    poisson_tail_tol: float = 1e-12,
) -> pd.DataFrame:
    """
    Add the ASCEND missense CCT and final broad-evidence combined P-value.

    Broad-evidence component order:
        1. LoF / LoF+frameshift burden
        2. CCT-combined missense enrichment
        3. missense clustering

    The three evidence classes are combined with equal weights.
    """
    out_df = combine.add_missense_cct(
        df
    )

    out_df = combine.add_combined_pvalues(
        df=out_df,
        poisson_lambda=
            "LoF_enrich_lambda",

        method=
            combine_method,

        poisson_count_column=
            "LoF_total_varN",

        poisson_pvalue_column=
            "LoF_enrich_Pval",

        continuous_columns=[
            "CCT_mis_enrich_Pval",
            "Missense_Clust_Pval",
        ],

        output_column=
            "FCT_all_Pval",

        poisson_tail_tol=
            poisson_tail_tol,
    )

    return out_df


# ---------------------------------------------------------------------
# FDR
# ---------------------------------------------------------------------

def add_fdr_if_requested(
    df: pd.DataFrame,
    gene_constraint_file: str | None = None,
    OMIM_genes_file: str | None = None,
    censor_genes_file: str | None = None,
    skip_fdr: bool = False,
    normalize_weights: bool = False,
    add_reject_flags: bool = False,
    alpha: float = 0.05,
) -> pd.DataFrame:
    """Add ASCEND weighted/censored FDR columns unless skipped."""
    if skip_fdr:
        return df

    out_df = df.copy()

    if gene_constraint_file is not None:
        require_existing_file(
            gene_constraint_file,
            "gene wFDR weight file",
        )

        if OMIM_genes_file is not None:
            require_existing_file(
                OMIM_genes_file,
                "dominant-gene annotation file",
            )

        out_df = (
            fdr.add_gene_constraint_to_df(
                out_df,
                gene_constraint_file=
                    gene_constraint_file,

                OMIM_genes_file=
                    OMIM_genes_file,
            )
        )

    else:
        validate_columns(
            out_df.columns,
            {"wFDR_weight"},
            "results DataFrame",
        )

    censor_col = None

    if censor_genes_file is not None:
        require_existing_file(
            censor_genes_file,
            "censor genes file",
        )

        censor_col = (
            "censor_flag"
        )

        out_df = (
            fdr.add_censor_flag_to_df(
                out_df,
                censor_genes_file=
                    censor_genes_file,

                output_censor_col=
                    censor_col,
            )
        )

    out_df = fdr.add_fdr_columns(
        out_df,
        p_col="FCT_all_Pval",
        weight_col="wFDR_weight",
        normalize_weights=normalize_weights,
        censor_col=censor_col,
        add_reject_flags=add_reject_flags,
        alpha=alpha,
    )

    return out_df


# ---------------------------------------------------------------------
# End-to-end pipeline
# ---------------------------------------------------------------------

def run_pipeline(
    input_files,
    out_prefix: str,

    annotation_file: str | None = None,
    by_gene_MR_file: str | None = None,
    ENS2GeneID_file: str | None = None,
    MR_dist_file: str | None = None,
    Uprod_file: str | None = None,

    include_indels: bool = False,
    coding_positions_file: str | None = None,
    max_indel_length: int = 30,

    sumstats_stage: str = "auto",
    write_variant_tables: bool = True,

    syn_N: float | None = None,
    na_for0s: bool = False,

    clust_method: str = "gamma",
    clip_n_by: int = 2,
    clip_clust_pvals_by: float = 1e-10,
    suppress_clust: bool = False,

    skip_combine: bool = False,
    combine_method: str = "fisher_discrete",
    poisson_tail_tol: float = 1e-12,

    skip_fdr: bool = False,
    gene_constraint_file: str | None = None,
    OMIM_genes_file: str | None = None,
    censor_genes_file: str | None = None,
    normalize_weights: bool = False,
    add_reject_flags: bool = False,
    alpha: float = 0.05,

    run_synonymous_qc: bool = False,
    syn_qc_n_sim: int = 1000,
    syn_qc_batch_size: int = 100,
    syn_qc_tail_prob: float = 1e-10,
    syn_qc_seed: int = 12345,
    syn_qc_alpha_max: float = 100.0,
    syn_qc_top_genes: int = 100,
    syn_qc_json: bool = False,

    verbose: bool = False,
) -> pd.DataFrame:
    """
    Run the full ASCEND analysis.
    """

    # -------------------------------------------------------------
    # 1. Preprocess / reference annotate inputs
    # -------------------------------------------------------------

    reference_files = (
        prepare_reference_annotated_inputs(
            input_files=input_files,
            out_prefix=out_prefix,

            annotation_file=
                annotation_file,

            by_gene_MR_file=
                by_gene_MR_file,

            ENS2GeneID_file=
                ENS2GeneID_file,

            MR_dist_file=
                MR_dist_file,

            coding_positions_file=
                coding_positions_file,

            include_indels=
                include_indels,

            max_indel_length=
                max_indel_length,

            sumstats_stage=
                sumstats_stage,

            write_variant_tables=
                write_variant_tables,

            verbose=
                verbose,
        )
    )

    # -------------------------------------------------------------
    # 2. Join cohorts
    # -------------------------------------------------------------

    if verbose:
        print(
            "Joining summary-stat files..."
        )

    sumstat_df = (
        join_sumstat_files(
            reference_files
        )
    )

    joined_sumstats_file = (
        f"{out_prefix}_sumstats.txt"
    )

    write_tsv(
        sumstat_df,
        joined_sumstats_file,
    )

    if syn_N is None:
        resolved_syn_N = (
            sumstat_df[
                "syn_varN"
            ].sum()
        )
    else:
        resolved_syn_N = syn_N

    if verbose:
        print(
            "Wrote joined summary stats: "
            f"{joined_sumstats_file}"
        )

        print(
            "Total synonymous variant N used "
            f"for scaling: {resolved_syn_N}"
        )

    # If a caller supplies an already reference-annotated input, check here
    # that the new indel reference information is available.
    if include_indels:
        validate_columns(
            sumstat_df.columns,
            {
                "indel_varN",
                "posN",
            },
            "joined reference-annotated summary stats",
        )

    # -------------------------------------------------------------
    # 3. Component association statistics
    # -------------------------------------------------------------

    if (
        clust_method == "permut"
    ):
        require_existing_file(
            Uprod_file,
            "Uprod clustering distribution file",
        )

    if verbose:
        print(
            "Calculating component "
            "association statistics..."
        )

    stats_df = (
        statistics.add_association_statistics(
            sumstat_df,
            syn_N=resolved_syn_N,
            na_for0s=na_for0s,
            clust_method=clust_method,
            clip_n_by=clip_n_by,
            clip_clust_pvals_by=
                clip_clust_pvals_by,
            suppress_clust=
                suppress_clust,
            Uprod_file=Uprod_file,
            include_indels=
                include_indels,
            verbose=verbose,
        )
    )

    component_pvals_file = (
        f"{out_prefix}_component_pvals.tsv"
    )

    write_tsv(
        stats_df,
        component_pvals_file,
    )

    if verbose:
        print(
            "Wrote component P-values: "
            f"{component_pvals_file}"
        )

    # -------------------------------------------------------------
    # 4. P-value combination
    # -------------------------------------------------------------

    results_df = stats_df

    if not skip_combine:
        if verbose:
            print(
                "Combining component P-values "
                f"with {combine_method} "
                "(equal weights)..."
            )

        results_df = (
            add_combination_statistics(
                results_df,
                combine_method=
                    combine_method,
                poisson_tail_tol=
                    poisson_tail_tol,
            )
        )

    elif not skip_fdr:
        raise ValueError(
            "--skip_combine cannot be used while FDR "
            "calculation is enabled. Also supply --skip_fdr."
        )

    # -------------------------------------------------------------
    # 5. FDR
    # -------------------------------------------------------------

    if not skip_fdr:
        if verbose:
            print(
                "Adding weighted/censored "
                "FDR columns..."
            )

        results_df = (
            add_fdr_if_requested(
                results_df,
                gene_constraint_file=
                    gene_constraint_file,
                OMIM_genes_file=
                    OMIM_genes_file,
                censor_genes_file=
                    censor_genes_file,
                skip_fdr=
                    skip_fdr,
                normalize_weights=
                    normalize_weights,
                add_reject_flags=
                    add_reject_flags,
                alpha=
                    alpha,
            )
        )

    # -------------------------------------------------------------
    # 6. Final result file
    # -------------------------------------------------------------

    if (
        "FCT_all_Qval"
        in results_df.columns
    ):
        results_df = (
            results_df
            .sort_values(
                by="FCT_all_Qval",
                na_position="last",
            )
            .reset_index(
                drop=True
            )
        )

    elif (
        "FCT_all_Pval"
        in results_df.columns
    ):
        results_df = (
            results_df
            .sort_values(
                by="FCT_all_Pval",
                na_position="last",
            )
            .reset_index(
                drop=True
            )
        )

    final_results_file = (
        f"{out_prefix}_sumstats_results.txt"
    )

    write_tsv(
        results_df,
        final_results_file,
    )

    if verbose:
        print(
            "Wrote final results: "
            f"{final_results_file}"
        )

    # -------------------------------------------------------------
    # 7. Optional synonymous-control analysis
    # -------------------------------------------------------------

    if run_synonymous_qc:
        if verbose:
            print(
                "Running synonymous-control analysis..."
            )

        qc_summary = (
            synonymous_qc.write_synonymous_qc_outputs(
                df=results_df,
                output_prefix=out_prefix,
                total_syn_count=
                    resolved_syn_N,
                n_sim=
                    syn_qc_n_sim,
                batch_size=
                    syn_qc_batch_size,
                tail_prob=
                    syn_qc_tail_prob,
                seed=
                    syn_qc_seed,
                alpha_max=
                    syn_qc_alpha_max,
                top_nb_genes=
                    syn_qc_top_genes,
                write_json=
                    syn_qc_json,
            )
        )

        if verbose:
            print(
                synonymous_qc
                .compact_console_summary(
                    qc_summary
                )
                .to_string(
                    index=False
                )
            )

    return results_df


# ---------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------

def _advanced_help(
    show_advanced: bool,
    text: str,
) -> str:
    """Hide advanced CLI help unless --advanced-help is requested."""
    return (
        text
        if show_advanced
        else argparse.SUPPRESS
    )


def build_parser(
    show_advanced: bool = False,
) -> argparse.ArgumentParser:
    """Construct the ASCEND command-line parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Run the end-to-end ASCEND pipeline."
        )
    )

    # -------------------------------------------------------------
    # Main user-facing options
    # -------------------------------------------------------------

    parser.add_argument(
        "--i",
        required=True,
        help=(
            "Comma-separated VCF and/or "
            "per-gene summary-stat files."
        ),
    )

    parser.add_argument(
        "--o",
        required=True,
        help="Output prefix.",
    )

    parser.add_argument(
        "--include_indels",
        action="store_true",
        help=(
            "Include short candidate frameshift indels "
            "in the LoF-like burden analysis."
        ),
    )

    parser.add_argument(
        "--combine_method",
        default="fisher_discrete",
        choices=[
            "fisher",
            "fisher_restricted",
            "fisher_discrete",
        ],
        help=(
            "Broad-evidence P-value combination method. "
            "Default: fisher_discrete."
        ),
    )

    parser.add_argument(
        "--synonymous_qc",
        action="store_true",
        help=(
            "Run synonymous-control analyses at the end "
            "of the pipeline."
        ),
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print progress and diagnostic information.",
    )

    parser.add_argument(
        "--advanced-help",
        action="store_true",
        help="Show advanced command-line options and exit.",
    )

    # -------------------------------------------------------------
    # Packaged/reference paths
    # -------------------------------------------------------------

    parser.add_argument(
        "--data_dir",
        default=None,
        help=_advanced_help(
            show_advanced,
            "Directory containing packaged ASCEND data files. "
            "Default: ../data relative to ASCEND_main.py.",
        ),
    )

    parser.add_argument(
        "--annotation",
        default=None,
        help=_advanced_help(
            show_advanced,
            "Variant annotation/mutation-target table.",
        ),
    )

    parser.add_argument(
        "--by_gene_MR",
        default=None,
        help=_advanced_help(
            show_advanced,
            "By-gene mutation-rate reference.",
        ),
    )

    parser.add_argument(
        "--ENS2GeneID",
        default=None,
        help=_advanced_help(
            show_advanced,
            "ENS_ID-to-gene-name mapping file.",
        ),
    )

    parser.add_argument(
        "--MR_dist",
        default=None,
        help=_advanced_help(
            show_advanced,
            "Per-position missense MR-distance reference.",
        ),
    )

    parser.add_argument(
        "--Uprod_file",
        default=None,
        help=_advanced_help(
            show_advanced,
            "Permutation clustering distribution file.",
        ),
    )

    parser.add_argument(
        "--coding_positions_file",
        default=None,
        help=_advanced_help(
            show_advanced,
            "Per-gene coding-position count file containing "
            "ENS_ID and posN. Default: "
            "../data/coding_positions_by_gene.tsv.gz relative "
            "to ASCEND_main.py.",
        ),
    )

    # -------------------------------------------------------------
    # Input/preprocessing controls
    # -------------------------------------------------------------

    parser.add_argument(
        "--sumstats_stage",
        default="auto",
        choices=[
            "auto",
            "observed",
            "reference",
        ],
        help=_advanced_help(
            show_advanced,
            "How to treat non-VCF summary-stat inputs.",
        ),
    )

    parser.add_argument(
        "--no_variant_tables",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Do not write observed variant tables.",
        ),
    )

    parser.add_argument(
        "--max_indel_length",
        type=int,
        default=30,
        help=_advanced_help(
            show_advanced,
            "Candidate frameshift indels must have absolute "
            "REF/ALT length difference below this threshold. "
            "Default: 30 nt.",
        ),
    )

    # -------------------------------------------------------------
    # Statistical controls
    # -------------------------------------------------------------

    parser.add_argument(
        "--syn_N",
        type=float,
        default=None,
        help=_advanced_help(
            show_advanced,
            "Total synonymous count used for mutation-rate "
            "scaling. Default: sum(syn_varN).",
        ),
    )

    parser.add_argument(
        "--r",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Convert LoF P-values equal to 1 to NA "
            "before P-value combination.",
        ),
    )

    parser.add_argument(
        "--clust_method",
        default="gamma",
        choices=[
            "gamma",
            "chi2",
            "permut",
        ],
        help=_advanced_help(
            show_advanced,
            "Missense clustering P-value method.",
        ),
    )

    parser.add_argument(
        "--m",
        type=int,
        default=2,
        help=_advanced_help(
            show_advanced,
            "Minimum number of missense variants for "
            "clustering. Default: 2.",
        ),
    )

    parser.add_argument(
        "--c",
        type=float,
        default=1e-10,
        help=_advanced_help(
            show_advanced,
            "Lower clipping threshold for clustering P-values.",
        ),
    )

    parser.add_argument(
        "--suppress_clust",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Suppress missense clustering P-value calculation.",
        ),
    )

    # -------------------------------------------------------------
    # Combination controls
    # -------------------------------------------------------------

    parser.add_argument(
        "--poisson_tail_tol",
        type=float,
        default=1e-12,
        help=_advanced_help(
            show_advanced,
            "Poisson tail tolerance for discrete Fisher "
            "convolution. Default: 1e-12.",
        ),
    )

    parser.add_argument(
        "--skip_combine",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Do not calculate combined P-values.",
        ),
    )

    # -------------------------------------------------------------
    # FDR controls
    # -------------------------------------------------------------

    parser.add_argument(
        "--skip_fdr",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Do not calculate weighted FDR.",
        ),
    )

    parser.add_argument(
        "--gene_constraint_file",
        default=None,
        help=_advanced_help(
            show_advanced,
            "Gene-level ASCEND wFDR weight file.",
        ),
    )

    parser.add_argument(
        "--OMIM_genes_file",
        default=None,
        help=_advanced_help(
            show_advanced,
            "One-column ENS_ID file used to add OMIM_flag.",
        ),
    )

    parser.add_argument(
        "--censor_genes_file",
        default=None,
        help=_advanced_help(
            show_advanced,
            "One-column ENS_ID file defining genes removed "
            "from censored weighted BH.",
        ),
    )

    parser.add_argument(
        "--normalize_weights",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Normalize wFDR weights to mean one before BH.",
        ),
    )

    parser.add_argument(
        "--add_reject_flags",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Also add Boolean FDR rejection columns.",
        ),
    )

    parser.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        help=_advanced_help(
            show_advanced,
            "FDR threshold used only for rejection flags.",
        ),
    )

    # -------------------------------------------------------------
    # Synonymous QC controls
    # -------------------------------------------------------------

    parser.add_argument(
        "--syn_qc_n_sim",
        type=int,
        default=1000,
        help=_advanced_help(
            show_advanced,
            "Monte Carlo simulations for synonymous histogram "
            "L1 QC. Default: 1000.",
        ),
    )

    parser.add_argument(
        "--syn_qc_batch_size",
        type=int,
        default=100,
        help=_advanced_help(
            show_advanced,
            "Monte Carlo batch size for synonymous QC.",
        ),
    )

    parser.add_argument(
        "--syn_qc_tail_prob",
        type=float,
        default=1e-10,
        help=_advanced_help(
            show_advanced,
            "Tail probability for the final synonymous "
            "histogram bin.",
        ),
    )

    parser.add_argument(
        "--syn_qc_seed",
        type=int,
        default=12345,
        help=_advanced_help(
            show_advanced,
            "Random seed for synonymous QC.",
        ),
    )

    parser.add_argument(
        "--syn_qc_alpha_max",
        type=float,
        default=100.0,
        help=_advanced_help(
            show_advanced,
            "Upper bound for synonymous NB overdispersion alpha.",
        ),
    )

    parser.add_argument(
        "--syn_qc_top_genes",
        type=int,
        default=100,
        help=_advanced_help(
            show_advanced,
            "Number of genes reported as largest NB-vs-Poisson "
            "likelihood contributors.",
        ),
    )

    parser.add_argument(
        "--syn_qc_json",
        action="store_true",
        help=_advanced_help(
            show_advanced,
            "Also write synonymous QC summary as JSON.",
        ),
    )

    return parser


def main() -> None:
    """Command-line entry point."""

    # Print advanced help without requiring --i/--o.
    if "--advanced-help" in sys.argv:
        parser = build_parser(
            show_advanced=True
        )
        parser.print_help()
        return

    parser = build_parser(
        show_advanced=False
    )

    args = parser.parse_args()

    default_paths = (
        resolve_data_paths(
            args.data_dir
        )
    )

    annotation_file = (
        use_default_if_none(
            args.annotation,
            default_paths[
                "annotation_file"
            ],
        )
    )

    by_gene_MR_file = (
        use_default_if_none(
            args.by_gene_MR,
            default_paths[
                "by_gene_MR_file"
            ],
        )
    )

    ENS2GeneID_file = (
        use_default_if_none(
            args.ENS2GeneID,
            default_paths[
                "ENS2GeneID_file"
            ],
        )
    )

    MR_dist_file = (
        use_default_if_none(
            args.MR_dist,
            default_paths[
                "MR_dist_file"
            ],
        )
    )

    Uprod_file = (
        use_default_if_none(
            args.Uprod_file,
            default_paths[
                "Uprod_file"
            ],
        )
    )

    gene_constraint_file = (
        use_default_if_none(
            args.gene_constraint_file,
            default_paths[
                "gene_constraint_file"
            ],
        )
    )

    OMIM_genes_file = (
        use_default_if_none(
            args.OMIM_genes_file,
            default_paths[
                "OMIM_genes_file"
            ],
        )
    )

    coding_positions_file = (
        use_default_if_none(
            args.coding_positions_file,
            default_paths[
                "coding_positions_file"
            ],
        )
    )

    input_files = [
        x.strip()
        for x in args.i.split(",")
        if x.strip()
    ]

    if not input_files:
        raise ValueError(
            "--i did not contain any input files."
        )

    if args.verbose:
        print(
            "ASCEND data directory: "
            f"{Path(annotation_file).parent}"
        )

    run_pipeline(
        input_files=input_files,
        out_prefix=args.o,

        annotation_file=
            annotation_file,

        by_gene_MR_file=
            by_gene_MR_file,

        ENS2GeneID_file=
            ENS2GeneID_file,

        MR_dist_file=
            MR_dist_file,

        Uprod_file=
            Uprod_file,

        include_indels=
            args.include_indels,

        coding_positions_file=
            coding_positions_file,

        max_indel_length=
            args.max_indel_length,

        sumstats_stage=
            args.sumstats_stage,

        write_variant_tables=
            not args.no_variant_tables,

        syn_N=
            args.syn_N,

        na_for0s=
            args.r,

        clust_method=
            args.clust_method,

        clip_n_by=
            args.m,

        clip_clust_pvals_by=
            args.c,

        suppress_clust=
            args.suppress_clust,

        skip_combine=
            args.skip_combine,

        combine_method=
            args.combine_method,

        poisson_tail_tol=
            args.poisson_tail_tol,

        skip_fdr=
            args.skip_fdr,

        gene_constraint_file=
            gene_constraint_file,

        OMIM_genes_file=
            OMIM_genes_file,

        censor_genes_file=
            args.censor_genes_file,

        normalize_weights=
            args.normalize_weights,

        add_reject_flags=
            args.add_reject_flags,

        alpha=
            args.alpha,

        run_synonymous_qc=
            args.synonymous_qc,

        syn_qc_n_sim=
            args.syn_qc_n_sim,

        syn_qc_batch_size=
            args.syn_qc_batch_size,

        syn_qc_tail_prob=
            args.syn_qc_tail_prob,

        syn_qc_seed=
            args.syn_qc_seed,

        syn_qc_alpha_max=
            args.syn_qc_alpha_max,

        syn_qc_top_genes=
            args.syn_qc_top_genes,

        syn_qc_json=
            args.syn_qc_json,

        verbose=
            args.verbose,
    )


if __name__ == "__main__":
    main()
