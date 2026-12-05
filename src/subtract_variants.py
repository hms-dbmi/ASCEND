#!/usr/bin/env python3
"""
subtract_variants.py

Subtract variants in a second VCF-like file from a first VCF-like file,
respecting recurrence/multiplicity.

Variant identity is defined by:
    CHROM, POS, REF, ALT

The files may either:
  1. have a header containing CHROM/POS/REF/ALT columns, or
  2. have no header, in which case VCF positional columns are assumed:

         column 1 = CHROM
         column 2 = POS
         column 4 = REF
         column 5 = ALT

     i.e. zero-based indices 0, 1, 3, 4.

This works for both standard VCF-like rows:
    CHROM POS ID REF ALT ...

and the user's current format:
    CHROM POS INFO REF ALT ID

because CHROM/POS/REF/ALT occupy the same positions.

Example:
    If FILE1 contains the same variant 3 times and FILE2 contains it once,
    the output contains that variant 2 times.

All rows/columns from FILE1 are preserved, except for subtracted rows.
Input/output may be plain text or gzip-compressed.
"""

from __future__ import print_function

import argparse
import collections
import gzip
import io
import itertools
import os


CHROM_ALIASES = ("#CHROM", "CHROM", "chr", "chrom", "chromosome")

# Used when there is no header.
POSITIONAL_INDICES = (0, 1, 3, 4)  # CHROM, POS, REF, ALT


def open_text(filename, mode="rt"):
    """Open plain-text or .gz file in text mode."""
    if filename.endswith(".gz"):
        return gzip.open(filename, mode)
    return io.open(filename, mode, encoding="utf-8")


def split_fields(line):
    return line.rstrip("\r\n").split()


def find_chrom_column(header):
    for name in CHROM_ALIASES:
        if name in header:
            return name
    return None


def looks_like_header(fields):
    """
    Return True when a row looks like a named column header.

    We require named POS, REF and ALT columns plus a recognizable chromosome
    column. Otherwise the row is treated as data and positional VCF columns
    are used.
    """
    chrom_col = find_chrom_column(fields)
    return (
        chrom_col is not None
        and "POS" in fields
        and "REF" in fields
        and "ALT" in fields
    )


def get_named_indices(header):
    chrom_col = find_chrom_column(header)

    if chrom_col is None:
        raise ValueError("Header does not contain a chromosome column.")

    return (
        header.index(chrom_col),
        header.index("POS"),
        header.index("REF"),
        header.index("ALT"),
    )


def prepare_reader(handle):
    """
    Inspect the beginning of a VCF-like file.

    Returns:
        metadata_lines
        header_line or None
        indices for CHROM/POS/REF/ALT
        iterator over data lines

    If no header is present, the first data line is put back into the iterator.
    """
    metadata = []

    for line in handle:
        if not line.strip():
            continue

        # VCF metadata, but not a possible #CHROM header.
        if line.startswith("##"):
            metadata.append(line.rstrip("\r\n"))
            continue

        fields = split_fields(line)

        if looks_like_header(fields):
            header_line = line.rstrip("\r\n")
            indices = get_named_indices(fields)
            return metadata, header_line, indices, handle

        # No recognizable header: this is the first data row.
        # Use positional VCF columns and put this row back.
        return (
            metadata,
            None,
            POSITIONAL_INDICES,
            itertools.chain([line], handle),
        )

    raise ValueError("Input file contains no data.")


def variant_key(fields, indices, filename, line_number):
    if len(fields) <= max(indices):
        raise ValueError(
            "{0}: line {1} has too few columns. "
            "For a headerless file at least 5 columns are required "
            "(CHROM POS <column3> REF ALT).".format(
                filename, line_number
            )
        )

    chrom_i, pos_i, ref_i, alt_i = indices

    return (
        fields[chrom_i],
        fields[pos_i],
        fields[ref_i],
        fields[alt_i],
    )


def count_variants(filename):
    """Count CHROM/POS/REF/ALT occurrences in a file."""
    counts = collections.Counter()

    with open_text(filename, "rt") as handle:
        metadata, header_line, indices, data_iter = prepare_reader(handle)

        line_number = len(metadata) + (1 if header_line is not None else 0)

        for line in data_iter:
            line_number += 1

            if not line.strip():
                continue

            # Ignore comment lines occurring later in a file.
            if line.startswith("#"):
                continue

            fields = split_fields(line)
            key = variant_key(fields, indices, filename, line_number)
            counts[key] += 1

    return counts


def subtract_variants(first_file, second_file, output_file, verbose=False):
    """
    Write the multiset difference FILE1 - FILE2.

    For every CHROM/POS/REF/ALT variant v:

        N_output(v) = max(N_file1(v) - N_file2(v), 0)
    """
    subtract_counts = count_variants(second_file)

    n_first = 0
    n_removed = 0
    n_written = 0

    out_dir = os.path.dirname(os.path.abspath(output_file))
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir)

    with open_text(first_file, "rt") as inp:
        metadata, header_line, indices, data_iter = prepare_reader(inp)

        with open_text(output_file, "wt") as out:
            # Preserve VCF metadata/header from FILE1 if present.
            for line in metadata:
                out.write(line + "\n")

            if header_line is not None:
                out.write(header_line + "\n")

            line_number = len(metadata) + (1 if header_line is not None else 0)

            for line in data_iter:
                line_number += 1

                if not line.strip():
                    continue

                if line.startswith("#"):
                    out.write(line.rstrip("\r\n") + "\n")
                    continue

                fields = split_fields(line)
                key = variant_key(fields, indices, first_file, line_number)
                n_first += 1

                if subtract_counts[key] > 0:
                    subtract_counts[key] -= 1
                    n_removed += 1
                    continue

                # Normalize output delimiter to tabs.
                out.write("\t".join(fields) + "\n")
                n_written += 1

    if verbose:
        print("Variants in first file:", n_first)
        print("Variants removed:", n_removed)
        print("Variants written:", n_written)
        print(
            "Occurrences in second file not present enough times in first:",
            sum(subtract_counts.values()),
        )


def build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Subtract FILE2 variants from FILE1 by CHROM/POS/REF/ALT, "
            "respecting recurrence. Headerless files are accepted using "
            "VCF positional columns 1,2,4,5."
        )
    )

    parser.add_argument(
        "file1",
        help="First VCF-like file: variants to subtract from.",
    )
    parser.add_argument(
        "file2",
        help="Second VCF-like file: variants to remove.",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output file. A .gz suffix writes gzip-compressed output.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print subtraction counts.",
    )

    return parser


def main():
    args = build_parser().parse_args()

    subtract_variants(
        first_file=args.file1,
        second_file=args.file2,
        output_file=args.output,
        verbose=args.verbose,
    )


if __name__ == "__main__":
    main()
