#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
ASCEND_preprocess_portable.py

Portable, dependency-light preprocessing for ASCEND.

Compatibility
-------------
Designed to run on:
    Python 2.7
    Python 3.x

Python dependencies:
    standard library only

Input
-----
A VCF/VCF.GZ-like file containing one observed de novo variant per data row,
plus the ASCEND variant annotation table.

The script intentionally follows the ASCEND preprocessing convention:
each non-header VCF row contributes one observation. It does not inspect
sample genotype columns.

Output
------
One observed per-gene summary-statistics file:

    <prefix>_sumstats.tsv

with columns:

    ENS_ID
    AM_y
    REVEL_y
    PAI_y
    Lof_varN
    indel_varN
    syn_varN
    missense_positions

This file can subsequently be reference-annotated and analyzed by ASCEND.

Optional:
    <prefix>_variants.tsv

containing the matched observed annotation rows.

Variant handling
----------------
SNVs / equal-length substitutions:
    matched to the annotation table by exact CHROM-POS-REF-ALT identity.

Indels:
    ignored by default.

With --include_indels, a candidate frameshift indel is included when:

    0 < abs(len(ALT) - len(REF)) < max_indel_length

and the length difference is not divisible by 3.

Candidate indels are mapped to genes by CHROM-POS coordinate in the ASCEND
annotation table. The ASCEND reference is assumed to assign a represented
coding coordinate to one gene.

Example
-------
    python ASCEND_preprocess_portable.py \
        --i cohort.vcf.gz \
        --o cohort \
        --annotation muttargs5_noOL_RQC_format.txt.gz

With frameshift indels:

    python ASCEND_preprocess_portable.py \
        --i cohort.vcf.gz \
        --o cohort \
        --annotation muttargs5_noOL_RQC_format.txt.gz \
        --include_indels
"""

from __future__ import print_function

import argparse
import gzip
import io
import os
import sys
from collections import OrderedDict


# ---------------------------------------------------------------------
# Python 2 / 3 compatibility helpers
# ---------------------------------------------------------------------

PY3 = sys.version_info[0] >= 3

try:
    text_type = unicode
except NameError:
    text_type = str


def to_text(value):
    """Convert bytes/other values to text on both Python 2 and Python 3."""
    if isinstance(value, text_type):
        return value

    if isinstance(value, bytes):
        return value.decode("utf-8")

    return text_type(value)


def open_binary_read(path):
    """Open plain or gzip-compressed input as a binary stream."""
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def iter_text_lines(path):
    """Yield decoded UTF-8 text lines from plain or gzip input."""
    handle = open_binary_read(path)
    try:
        for raw_line in handle:
            yield to_text(raw_line)
    finally:
        handle.close()


def open_text_write(path):
    """Open UTF-8 text output compatibly on Python 2 and Python 3."""
    return io.open(path, "w", encoding="utf-8", newline="")


# ---------------------------------------------------------------------
# ASCEND schemas
# ---------------------------------------------------------------------

REQUIRED_ANNOTATION_COLUMNS = (
    "#CHROM",
    "POS",
    "REF",
    "ALT",
    "ensembl_gene_id",
    "Synonymous-flag",
    "LOFTEE-flag",
    "AlphaMissense_MT",
    "REVEL_MT",
    "PrimateAI-3D_MT",
)

SUMMARY_COLUMNS = (
    "ENS_ID",
    "AM_y",
    "REVEL_y",
    "PAI_y",
    "Lof_varN",
    "indel_varN",
    "syn_varN",
    "missense_positions",
)

FRAME_SHIFT_INDEL_FLAG = "Frameshift-indel-flag"
RECURRENCE_COLUMN = "SAMPLE_RECURRENCE"


# ---------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------

def write_row(handle, values):
    """Write one tab-separated row."""
    handle.write(u"\t".join(to_text(x) for x in values))
    handle.write(u"\n")


def make_variant_id(chrom, pos, ref, alt):
    return u"\t".join((chrom, pos, ref, alt))


def make_coordinate_id(chrom, pos):
    return u"\t".join((chrom, pos))


def is_indel(ref, alt):
    return len(ref) != len(alt)


def is_candidate_frameshift_indel(ref, alt, max_indel_length):
    indel_length = abs(len(alt) - len(ref))

    return (
        indel_length > 0
        and indel_length < max_indel_length
        and indel_length % 3 != 0
    )


def is_missing_score(value):
    """Return True for annotation-table representations of missing scores."""
    if value is None:
        return True

    value = value.strip()

    return value in ("", "NA", "NaN", "nan", ".")


def parse_score(value, column_name, variant_label):
    """Parse a mutation-target score with a useful error message."""
    if is_missing_score(value):
        return None

    try:
        return float(value)
    except ValueError:
        raise ValueError(
            "Could not parse {0}='{1}' for variant {2}".format(
                column_name,
                value,
                variant_label,
            )
        )


def format_float(value):
    """Compact floating-point representation on both Python 2 and Python 3."""
    return repr(float(value))


def default_annotation_path():
    """
    Default packaged ASCEND annotation path relative to this script.

    If the script is under src/, this resolves to:
        ../data/muttargs5_noOL_RQC_format.txt.gz
    """
    script_dir = os.path.dirname(os.path.abspath(__file__))
    return os.path.abspath(
        os.path.join(
            script_dir,
            "..",
            "data",
            "muttargs5_noOL_RQC_format.txt.gz",
        )
    )


# ---------------------------------------------------------------------
# Observed VCF parsing
# ---------------------------------------------------------------------

def read_observed_variants(vcf_file, include_indels=False, max_indel_length=30):
    """
    Read one VCF/VCF.GZ-like input.

    Returns
    -------
    exact_variant_counts
        exact CHROM-POS-REF-ALT -> recurrence count for non-indels.

    indels_by_coordinate
        CHROM-POS -> OrderedDict of distinct candidate indels.

        Each indel record is:
            [chrom, pos, ref, alt, recurrence]
    """
    exact_variant_counts = {}
    indels_by_coordinate = OrderedDict()

    line_number = 0

    for line in iter_text_lines(vcf_file):
        line_number += 1

        if not line:
            continue

        if line.startswith("#"):
            continue

        fields = line.rstrip("\r\n").split("\t")

        if len(fields) < 5:
            raise ValueError(
                "Malformed VCF line {0}: expected at least 5 tab-separated "
                "fields.".format(line_number)
            )

        chrom = fields[0]
        pos = fields[1]
        ref = fields[3]
        alt = fields[4]

        # Preserve the current ASCEND assumption of one ALT allele per row.
        if "," in alt:
            raise ValueError(
                "Multi-allelic ALT encountered at {0}:{1}. "
                "Split multi-allelic records before ASCEND preprocessing."
                .format(chrom, pos)
            )

        if is_indel(ref, alt):
            if (
                include_indels
                and is_candidate_frameshift_indel(
                    ref,
                    alt,
                    max_indel_length,
                )
            ):
                coordinate_id = make_coordinate_id(chrom, pos)
                variant_id = make_variant_id(chrom, pos, ref, alt)

                if coordinate_id not in indels_by_coordinate:
                    indels_by_coordinate[coordinate_id] = OrderedDict()

                coord_records = indels_by_coordinate[coordinate_id]

                if variant_id not in coord_records:
                    coord_records[variant_id] = [
                        chrom,
                        pos,
                        ref,
                        alt,
                        0,
                    ]

                coord_records[variant_id][4] += 1

            # All indels bypass the ordinary exact-variant path.
            continue

        variant_id = make_variant_id(chrom, pos, ref, alt)

        exact_variant_counts[variant_id] = (
            exact_variant_counts.get(variant_id, 0) + 1
        )

    return exact_variant_counts, indels_by_coordinate


# ---------------------------------------------------------------------
# Per-gene accumulator
# ---------------------------------------------------------------------

def new_gene_record(ens_id):
    return {
        "ENS_ID": ens_id,

        "AM_y": 0.0,
        "REVEL_y": 0.0,
        "PAI_y": 0.0,

        "has_AM": False,
        "has_REVEL": False,
        "has_PAI": False,

        "Lof_varN": 0,
        "indel_varN": 0,
        "syn_varN": 0,

        "missense_positions": [],
    }


def get_gene_record(gene_records, ens_id):
    if ens_id not in gene_records:
        gene_records[ens_id] = new_gene_record(ens_id)
    return gene_records[ens_id]


def update_gene_from_snv(
    gene_record,
    fields,
    idx,
    recurrence,
):
    """
    Update one gene from one exact-matched non-indel annotation row.

    Classification order matches the ASCEND preprocessing code:
        synonymous
        LoF
        missense score evidence
    """
    if fields[idx["Synonymous-flag"]] == "1":
        gene_record["syn_varN"] += recurrence
        return

    if fields[idx["LOFTEE-flag"]] == "1":
        gene_record["Lof_varN"] += recurrence
        return

    chrom = fields[idx["#CHROM"]]
    pos = fields[idx["POS"]]
    ref = fields[idx["REF"]]
    alt = fields[idx["ALT"]]

    variant_label = "{0}:{1}:{2}:{3}".format(
        chrom,
        pos,
        ref,
        alt,
    )

    score_columns = (
        ("AlphaMissense_MT", "AM_y", "has_AM"),
        ("REVEL_MT", "REVEL_y", "has_REVEL"),
        ("PrimateAI-3D_MT", "PAI_y", "has_PAI"),
    )

    has_any_missense_score = False

    for source_col, sum_col, flag_col in score_columns:
        score = parse_score(
            fields[idx[source_col]],
            source_col,
            variant_label,
        )

        if score is not None:
            gene_record[sum_col] += score * recurrence
            gene_record[flag_col] = True
            has_any_missense_score = True

    if has_any_missense_score:
        try:
            pos_int = int(pos)
        except ValueError:
            raise ValueError(
                "Non-integer POS '{0}' for variant {1}".format(
                    pos,
                    variant_label,
                )
            )

        gene_record["missense_positions"].extend(
            [pos_int] * recurrence
        )


# ---------------------------------------------------------------------
# Annotation-table scan
# ---------------------------------------------------------------------

def scan_annotation_and_aggregate(
    annotation_file,
    exact_variant_counts,
    indels_by_coordinate,
    variant_output_file=None,
):
    """
    Stream the ASCEND annotation table once and aggregate observed variants.

    This avoids pandas/numpy and avoids loading the large annotation table into
    memory.
    """
    gene_records = OrderedDict()
    mapped_indel_coordinates = set()

    variant_out = None

    if variant_output_file is not None:
        variant_out = open_text_write(variant_output_file)

    try:
        line_iter = iter_text_lines(annotation_file)

        try:
            header_line = next(line_iter)
        except StopIteration:
            raise ValueError(
                "Annotation file is empty: {0}".format(annotation_file)
            )

        header = header_line.rstrip("\r\n").split("\t")

        missing = [
            col
            for col in REQUIRED_ANNOTATION_COLUMNS
            if col not in header
        ]

        if missing:
            raise ValueError(
                "Annotation file is missing required columns: {0}".format(
                    ", ".join(missing)
                )
            )

        idx = {}
        for i, column in enumerate(header):
            idx[column] = i

        if variant_out is not None:
            write_row(
                variant_out,
                list(header)
                + [RECURRENCE_COLUMN, FRAME_SHIFT_INDEL_FLAG],
            )

        for line in line_iter:
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) < len(header):
                raise ValueError(
                    "Malformed annotation row: expected at least {0} fields, "
                    "observed {1}.".format(
                        len(header),
                        len(fields),
                    )
                )

            chrom = fields[idx["#CHROM"]]
            pos = fields[idx["POS"]]
            ref = fields[idx["REF"]]
            alt = fields[idx["ALT"]]

            # ---------------------------------------------------------
            # Exact-match non-indel path
            # ---------------------------------------------------------
            variant_id = make_variant_id(
                chrom,
                pos,
                ref,
                alt,
            )

            recurrence = exact_variant_counts.get(variant_id)

            if recurrence is not None:
                ens_id = fields[idx["ensembl_gene_id"]]
                gene_record = get_gene_record(
                    gene_records,
                    ens_id,
                )

                update_gene_from_snv(
                    gene_record,
                    fields,
                    idx,
                    recurrence,
                )

                if variant_out is not None:
                    write_row(
                        variant_out,
                        list(fields)
                        + [recurrence, 0],
                    )

            # ---------------------------------------------------------
            # Coordinate-mapped frameshift-indel path
            # ---------------------------------------------------------
            coordinate_id = make_coordinate_id(
                chrom,
                pos,
            )

            if (
                coordinate_id in indels_by_coordinate
                and coordinate_id not in mapped_indel_coordinates
            ):
                ens_id = fields[idx["ensembl_gene_id"]]
                gene_record = get_gene_record(
                    gene_records,
                    ens_id,
                )

                for indel_record in indels_by_coordinate[
                    coordinate_id
                ].values():
                    indel_chrom = indel_record[0]
                    indel_pos = indel_record[1]
                    indel_ref = indel_record[2]
                    indel_alt = indel_record[3]
                    indel_recurrence = indel_record[4]

                    gene_record["indel_varN"] += indel_recurrence

                    if variant_out is not None:
                        output_fields = ["NA"] * len(header)

                        output_fields[idx["#CHROM"]] = indel_chrom
                        output_fields[idx["POS"]] = indel_pos
                        output_fields[idx["REF"]] = indel_ref
                        output_fields[idx["ALT"]] = indel_alt
                        output_fields[
                            idx["ensembl_gene_id"]
                        ] = ens_id

                        output_fields[
                            idx["Synonymous-flag"]
                        ] = "0"

                        output_fields[
                            idx["LOFTEE-flag"]
                        ] = "0"

                        write_row(
                            variant_out,
                            output_fields
                            + [indel_recurrence, 1],
                        )

                # ASCEND's coding-coordinate reference is assumed to map a
                # represented coordinate to a unique gene. Marking it here
                # prevents multiple annotation alleles at the same coordinate
                # from duplicating an observed indel.
                mapped_indel_coordinates.add(
                    coordinate_id
                )

    finally:
        if variant_out is not None:
            variant_out.close()

    return gene_records


# ---------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------

def write_summary(gene_records, output_file):
    """Write the observed per-gene ASCEND summary-statistics table."""
    out = open_text_write(output_file)

    try:
        write_row(out, SUMMARY_COLUMNS)

        for gene_record in gene_records.values():
            missense_positions = gene_record[
                "missense_positions"
            ]

            row = [
                gene_record["ENS_ID"],

                (
                    format_float(gene_record["AM_y"])
                    if gene_record["has_AM"]
                    else "NA"
                ),

                (
                    format_float(gene_record["REVEL_y"])
                    if gene_record["has_REVEL"]
                    else "NA"
                ),

                (
                    format_float(gene_record["PAI_y"])
                    if gene_record["has_PAI"]
                    else "NA"
                ),

                gene_record["Lof_varN"],
                gene_record["indel_varN"],
                gene_record["syn_varN"],

                (
                    ",".join(
                        to_text(x)
                        for x in missense_positions
                    )
                    if missense_positions
                    else "NA"
                ),
            ]

            write_row(out, row)

    finally:
        out.close()


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def preprocess(
    vcf_file,
    annotation_file,
    output_prefix,
    include_indels=False,
    max_indel_length=30,
    write_variants=False,
):
    """
    Run portable ASCEND preprocessing and return the summary-stat file path.
    """
    if not os.path.exists(vcf_file):
        raise IOError(
            "Input VCF does not exist: {0}".format(vcf_file)
        )

    if not os.path.exists(annotation_file):
        raise IOError(
            "Annotation file does not exist: {0}".format(annotation_file)
        )

    if max_indel_length <= 0:
        raise ValueError(
            "max_indel_length must be positive."
        )

    exact_variant_counts, indels_by_coordinate = (
        read_observed_variants(
            vcf_file,
            include_indels=include_indels,
            max_indel_length=max_indel_length,
        )
    )

    summary_file = output_prefix + "_sumstats.tsv"

    variant_file = None
    if write_variants:
        variant_file = output_prefix + "_variants.tsv"

    gene_records = scan_annotation_and_aggregate(
        annotation_file=annotation_file,
        exact_variant_counts=exact_variant_counts,
        indels_by_coordinate=indels_by_coordinate,
        variant_output_file=variant_file,
    )

    write_summary(
        gene_records,
        summary_file,
    )

    return summary_file


def build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Portable standard-library-only preprocessing for ASCEND "
            "(Python 2.7 / Python 3 compatible)."
        )
    )

    parser.add_argument(
        "--i",
        required=True,
        help=(
            "Input VCF/VCF.GZ-like file. One non-header row is treated "
            "as one observed de novo variant."
        ),
    )

    parser.add_argument(
        "--o",
        required=True,
        help="Output prefix.",
    )

    parser.add_argument(
        "--annotation",
        default=None,
        help=(
            "ASCEND variant annotation table. Default: "
            "../data/muttargs5_noOL_RQC_format.txt.gz relative to this script."
        ),
    )

    parser.add_argument(
        "--include_indels",
        action="store_true",
        help=(
            "Also include short candidate frameshift indels mapped to genes "
            "by CHROM-POS."
        ),
    )

    parser.add_argument(
        "--max_indel_length",
        type=int,
        default=30,
        help=(
            "Candidate indels must have absolute REF/ALT length difference "
            "below this threshold. Default: 30."
        ),
    )

    parser.add_argument(
        "--write_variants",
        action="store_true",
        help=(
            "Also write the matched observed variant table "
            "<prefix>_variants.tsv."
        ),
    )

    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    annotation_file = (
        args.annotation
        if args.annotation is not None
        else default_annotation_path()
    )

    summary_file = preprocess(
        vcf_file=args.i,
        annotation_file=annotation_file,
        output_prefix=args.o,
        include_indels=args.include_indels,
        max_indel_length=args.max_indel_length,
        write_variants=args.write_variants,
    )

    print(summary_file)


if __name__ == "__main__":
    main()
