"""
ASCEND preprocessing utilities.

This module converts observed de novo variants from a VCF-like file into
per-gene observed summary statistics used by later ASCEND pipeline steps.

SNVs / non-indel variants are matched to the packaged variant annotation table
by exact CHROM-POS-REF-ALT identity.

When include_indels=True, short candidate frameshift indels are additionally
identified directly from the input VCF and mapped to genes by CHROM-POS
coordinate in the same annotation table. An indel is treated as a candidate
frameshift when the absolute REF/ALT length difference is >0, <30 nt, and not
divisible by three.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field

import pandas as pd


# ---------------------------------------------------------------------
# Annotation / output schemas
# ---------------------------------------------------------------------

# Columns used to identify an ordinary annotated variant.
VARIANT_KEY_COLUMNS = ("#CHROM", "POS", "REF", "ALT")

# Coordinate key used to map candidate indels to coding genes.
COORDINATE_KEY_COLUMNS = ("#CHROM", "POS")

# Flag added by preprocessing to distinguish coordinate-mapped frameshift
# indels from exact annotation-table matches.
FRAME_SHIFT_INDEL_FLAG = "Frameshift-indel-flag"

# Minimal columns required in the variant annotation / mutation-target table.
REQUIRED_ANNOTATION_COLUMNS = {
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
}

# Output schema for per-gene observed summary statistics.
#
# Lof_varN and indel_varN intentionally remain separate. Later statistics.py
# may combine them for the LoF-like burden test while the final ASCEND output
# still reports the two observed classes separately.
GENE_SUMMARY_COLUMNS = [
    "ENS_ID",
    "AM_y",
    "REVEL_y",
    "PAI_y",
    "Lof_varN",
    "indel_varN",
    "syn_varN",
    "missense_positions",
]


# ---------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------

def open_text(path_str: str):
    """Open a plain-text or gzip-compressed file for reading as text."""
    if path_str.endswith(".gz"):
        return gzip.open(path_str, "rt")
    return open(path_str, "r")


def make_variant_id(chrom: str, pos: str, ref: str, alt: str) -> str:
    """Create the same exact-variant key for VCF and annotation-table rows."""
    return f"{chrom}_{pos}_{ref}_{alt}"


def make_coordinate_id(chrom: str, pos: str) -> str:
    """Create the CHROM-POS key used for candidate-indel gene lookup."""
    return f"{chrom}_{pos}"


def validate_columns(
    columns: list[str],
    required: set[str],
    source_name: str = "",
) -> None:
    """Raise an error if a table is missing required columns."""
    missing = required - set(columns)
    if missing:
        label = f" in {source_name}" if source_name else ""
        raise ValueError(
            f"Missing required columns{label}: {sorted(missing)}"
        )


# ---------------------------------------------------------------------
# VCF parsing / indel classification
# ---------------------------------------------------------------------

def is_indel(ref: str, alt: str) -> bool:
    """Return True when REF and ALT differ in length."""
    return len(ref) != len(alt)


def is_candidate_frameshift_indel(
    ref: str,
    alt: str,
    max_indel_length: int = 30,
) -> bool:
    """
    Return whether a variant is a short candidate frameshift indel.

    The indel length is defined as:

        abs(len(ALT) - len(REF))

    which removes the VCF anchoring base from the effective insertion/deletion
    length.

    A candidate frameshift indel must have:

        0 < length difference < max_indel_length

    and the length difference must not be divisible by three.
    """
    indel_length = abs(len(alt) - len(ref))

    return (
        indel_length > 0
        and indel_length < max_indel_length
        and indel_length % 3 != 0
    )


@dataclass
class ObservedIndel:
    """One distinct candidate frameshift indel observed in the input VCF."""

    chrom: str
    pos: str
    ref: str
    alt: str
    recurrence: int = 0

    @property
    def variant_id(self) -> str:
        return make_variant_id(
            self.chrom,
            self.pos,
            self.ref,
            self.alt,
        )

    @property
    def coordinate_id(self) -> str:
        return make_coordinate_id(
            self.chrom,
            self.pos,
        )


def read_vcf_observed_counts(
    vcf_file: str,
    include_indels: bool = False,
    max_indel_length: int = 30,
) -> tuple[dict[str, int], dict[str, dict[str, ObservedIndel]]]:
    """
    Read one VCF/VCF.GZ and collect observed variant recurrences.

    Returns
    -------
    exact_variant_counts
        Mapping exact CHROM-POS-REF-ALT variant IDs to recurrence counts.
        Indels are excluded from this dictionary so that --include_indels
        completely controls whether indels enter ASCEND.

    indels_by_coordinate
        Mapping CHROM-POS coordinate -> {variant_id: ObservedIndel} for short
        candidate frameshift indels. Empty when include_indels=False.

    Notes
    -----
    Non-indel variants preserve the original ASCEND exact-match behavior.
    Candidate frameshift indels are mapped to genes later by coordinate.
    """
    exact_variant_counts: dict[str, int] = {}
    indels_by_coordinate: dict[str, dict[str, ObservedIndel]] = {}

    with open_text(vcf_file) as fin:
        for line in fin:
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                raise ValueError(
                    f"Malformed VCF line with <5 fields: {line}"
                )

            chrom = fields[0]
            pos = fields[1]
            ref = fields[3]
            alt = fields[4]

            if is_indel(ref, alt):
                if (
                    include_indels
                    and is_candidate_frameshift_indel(
                        ref,
                        alt,
                        max_indel_length=max_indel_length,
                    )
                ):
                    variant_id = make_variant_id(
                        chrom,
                        pos,
                        ref,
                        alt,
                    )
                    coordinate_id = make_coordinate_id(
                        chrom,
                        pos,
                    )

                    coord_variants = indels_by_coordinate.setdefault(
                        coordinate_id,
                        {},
                    )

                    if variant_id not in coord_variants:
                        coord_variants[variant_id] = ObservedIndel(
                            chrom=chrom,
                            pos=pos,
                            ref=ref,
                            alt=alt,
                            recurrence=0,
                        )

                    coord_variants[variant_id].recurrence += 1

                # All indels are excluded from the ordinary exact-variant path.
                continue

            variant_id = make_variant_id(
                chrom,
                pos,
                ref,
                alt,
            )
            exact_variant_counts[variant_id] = (
                exact_variant_counts.get(variant_id, 0) + 1
            )

    return exact_variant_counts, indels_by_coordinate


def read_vcf_variant_counts(vcf_file: str) -> dict[str, int]:
    """
    Backward-compatible exact-variant count reader.

    This reproduces the original non-indel ASCEND preprocessing input used by
    older callers. New pipeline code should normally call
    read_vcf_observed_counts().
    """
    exact_variant_counts, _ = read_vcf_observed_counts(
        vcf_file=vcf_file,
        include_indels=False,
    )
    return exact_variant_counts


# ---------------------------------------------------------------------
# Match observed variants to the packaged annotation table
# ---------------------------------------------------------------------

def _make_indel_annotation_row(
    header: list[str],
    annotation_row_fields: list[str],
    idx: dict[str, int],
    observed_indel: ObservedIndel,
) -> dict:
    """
    Construct an observed-variant row for a coordinate-mapped indel.

    The annotation table is used only to determine that the coordinate is in a
    represented coding region and to obtain its unique ensembl_gene_id.
    Allele-specific SNV annotations from the matched annotation row are not
    copied onto the indel.
    """
    row = {
        column: pd.NA
        for column in header
    }

    row["#CHROM"] = observed_indel.chrom
    row["POS"] = observed_indel.pos
    row["REF"] = observed_indel.ref
    row["ALT"] = observed_indel.alt

    row["ensembl_gene_id"] = annotation_row_fields[
        idx["ensembl_gene_id"]
    ]

    # These SNV-specific annotations do not apply to the coordinate-mapped
    # frameshift indel. Explicit zeros prevent accidental classification as
    # synonymous, LoF SNV, or missense.
    row["Synonymous-flag"] = "0"
    row["LOFTEE-flag"] = "0"
    row["AlphaMissense_MT"] = pd.NA
    row["REVEL_MT"] = pd.NA
    row["PrimateAI-3D_MT"] = pd.NA

    row["SAMPLE_RECURRENCE"] = observed_indel.recurrence
    row[FRAME_SHIFT_INDEL_FLAG] = 1

    return row


def subset_observed_variants(
    variant_counts: dict[str, int],
    annotation_file: str,
    indels_by_coordinate: (
        dict[str, dict[str, ObservedIndel]] | None
    ) = None,
) -> pd.DataFrame:
    """
    Subset the annotation table to observed variants.

    Ordinary variants are matched by exact CHROM-POS-REF-ALT identity.

    Candidate frameshift indels are mapped by CHROM-POS coordinate. The
    annotation table is assumed to map each represented coding coordinate to a
    single gene. Only the first annotation-table row encountered for a matched
    indel coordinate is used, preventing repeated rows at the same coordinate
    from duplicating the observed indel.

    The returned table contains the original annotation columns plus:
        SAMPLE_RECURRENCE
        Frameshift-indel-flag
    """
    if indels_by_coordinate is None:
        indels_by_coordinate = {}

    rows = []
    mapped_indel_coordinates: set[str] = set()

    with open_text(annotation_file) as fin:
        header = fin.readline().rstrip("\n").split("\t")

        validate_columns(
            header,
            REQUIRED_ANNOTATION_COLUMNS,
            str(annotation_file),
        )

        idx = {
            name: i
            for i, name in enumerate(header)
        }

        for line in fin:
            fields = line.rstrip("\n").split("\t")

            chrom = fields[idx["#CHROM"]]
            pos = fields[idx["POS"]]

            # ---------------------------------------------------------
            # Existing exact-match path for ordinary variants
            # ---------------------------------------------------------
            variant_id = make_variant_id(
                chrom,
                pos,
                fields[idx["REF"]],
                fields[idx["ALT"]],
            )

            recurrence = variant_counts.get(variant_id)

            if recurrence is not None:
                row = dict(zip(header, fields))
                row["SAMPLE_RECURRENCE"] = recurrence
                row[FRAME_SHIFT_INDEL_FLAG] = 0
                rows.append(row)

            # ---------------------------------------------------------
            # Coordinate-match path for candidate frameshift indels
            # ---------------------------------------------------------
            coordinate_id = make_coordinate_id(
                chrom,
                pos,
            )

            if (
                coordinate_id in indels_by_coordinate
                and coordinate_id not in mapped_indel_coordinates
            ):
                for observed_indel in (
                    indels_by_coordinate[coordinate_id].values()
                ):
                    rows.append(
                        _make_indel_annotation_row(
                            header=header,
                            annotation_row_fields=fields,
                            idx=idx,
                            observed_indel=observed_indel,
                        )
                    )

                mapped_indel_coordinates.add(
                    coordinate_id
                )

    output_columns = list(header)

    if "SAMPLE_RECURRENCE" not in output_columns:
        output_columns.append("SAMPLE_RECURRENCE")

    if FRAME_SHIFT_INDEL_FLAG not in output_columns:
        output_columns.append(FRAME_SHIFT_INDEL_FLAG)

    # Preserve columns even when no variants match so downstream code receives
    # a well-formed empty table.
    return pd.DataFrame(
        rows,
        columns=output_columns,
    )


# ---------------------------------------------------------------------
# Per-gene observed summary statistics
# ---------------------------------------------------------------------

@dataclass
class GeneObservedStats:
    """Accumulator for observed variant counts and score sums in one gene."""

    ens_id: str

    lof_count: int = 0
    indel_count: int = 0
    syn_count: int = 0

    am_score_sum: float = 0.0
    revel_score_sum: float = 0.0
    pai_score_sum: float = 0.0

    has_am: bool = False
    has_revel: bool = False
    has_pai: bool = False

    missense_positions: list[int] = field(
        default_factory=list
    )

    def update_from_variant_row(
        self,
        row: pd.Series,
    ) -> None:
        """
        Update this gene's observed summary statistics using one variant row.

        Classification order is intentional:
            1. coordinate-mapped candidate frameshift indel
            2. synonymous SNV
            3. LoF SNV
            4. missense evidence
        """
        recurrence = int(
            row["SAMPLE_RECURRENCE"]
        )

        # Frameshift indels remain a separate observed count. They are combined
        # with LoF SNVs only later, in statistics.py.
        if str(
            row.get(
                FRAME_SHIFT_INDEL_FLAG,
                0,
            )
        ) == "1":
            self.indel_count += recurrence
            return

        # Synonymous variants are used later for cohort-level mutation-rate
        # scaling.
        if str(
            row["Synonymous-flag"]
        ) == "1":
            self.syn_count += recurrence
            return

        # LoF SNVs contribute to the LoF SNV count.
        if str(
            row["LOFTEE-flag"]
        ) == "1":
            self.lof_count += recurrence
            return

        # Remaining coding variants with available score-based mutation targets
        # are treated as missense evidence.
        position = int(
            row["POS"]
        )

        has_any_missense_score = False

        if (
            pd.notna(row["AlphaMissense_MT"])
            and row["AlphaMissense_MT"] != "NA"
        ):
            self.am_score_sum += (
                float(row["AlphaMissense_MT"])
                * recurrence
            )
            self.has_am = True
            has_any_missense_score = True

        if (
            pd.notna(row["REVEL_MT"])
            and row["REVEL_MT"] != "NA"
        ):
            self.revel_score_sum += (
                float(row["REVEL_MT"])
                * recurrence
            )
            self.has_revel = True
            has_any_missense_score = True

        if (
            pd.notna(row["PrimateAI-3D_MT"])
            and row["PrimateAI-3D_MT"] != "NA"
        ):
            self.pai_score_sum += (
                float(row["PrimateAI-3D_MT"])
                * recurrence
            )
            self.has_pai = True
            has_any_missense_score = True

        # Store one position per observed recurrence. This preserves recurrence
        # information for the later missense-clustering statistic.
        if has_any_missense_score:
            self.missense_positions.extend(
                [position] * recurrence
            )

    def to_record(self) -> dict:
        """Convert the accumulator to one output-table row."""
        return {
            "ENS_ID": self.ens_id,
            "AM_y": (
                self.am_score_sum
                if self.has_am
                else pd.NA
            ),
            "REVEL_y": (
                self.revel_score_sum
                if self.has_revel
                else pd.NA
            ),
            "PAI_y": (
                self.pai_score_sum
                if self.has_pai
                else pd.NA
            ),
            "Lof_varN": self.lof_count,
            "indel_varN": self.indel_count,
            "syn_varN": self.syn_count,
            "missense_positions": (
                ",".join(
                    map(
                        str,
                        self.missense_positions,
                    )
                )
                if self.missense_positions
                else pd.NA
            ),
        }


def aggregate_gene_observed_stats(
    observed_variants: pd.DataFrame,
) -> pd.DataFrame:
    """
    Aggregate observed annotated variants into one row per gene.

    Output columns are observed quantities only. Reference expectations,
    coding-position counts, indel-rate scaling, and mutation-rate-scaled
    coordinates are added later in the ASCEND pipeline.
    """
    validate_columns(
        list(observed_variants.columns),
        REQUIRED_ANNOTATION_COLUMNS,
        "observed variant table",
    )

    gene_stats: dict[
        str,
        GeneObservedStats,
    ] = {}

    for _, row in observed_variants.iterrows():
        ens_id = row["ensembl_gene_id"]

        if ens_id not in gene_stats:
            gene_stats[ens_id] = (
                GeneObservedStats(
                    ens_id=ens_id
                )
            )

        gene_stats[
            ens_id
        ].update_from_variant_row(
            row
        )

    records = [
        x.to_record()
        for x in gene_stats.values()
    ]

    return pd.DataFrame.from_records(
        records,
        columns=GENE_SUMMARY_COLUMNS,
    )


# ---------------------------------------------------------------------
# Public preprocessing entry points
# ---------------------------------------------------------------------

def preprocess_vcf(
    vcf_file: str,
    annotation_file: str,
    keep_variant_table: bool = False,
    include_indels: bool = False,
    max_indel_length: int = 30,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame | None,
]:
    """
    Convert one VCF into observed per-gene ASCEND summary statistics.

    Parameters
    ----------
    vcf_file
        Input VCF or VCF.GZ containing observed de novo variants.

    annotation_file
        Full ASCEND annotated mutation-target table.

    keep_variant_table
        If True, also return the observed annotated variants.

    include_indels
        If True, additionally include short candidate frameshift indels.
        Default False preserves the previous SNV-only ASCEND behavior.

    max_indel_length
        Candidate indels must have an absolute REF/ALT length difference
        strictly below this threshold. Default: 30 nt.

    Returns
    -------
    gene_stats
        One row per observed gene with observed summary statistics.

    observed_variants
        Subset/mapping of the annotation table, or None when
        keep_variant_table=False.
    """
    (
        variant_counts,
        indels_by_coordinate,
    ) = read_vcf_observed_counts(
        vcf_file=vcf_file,
        include_indels=include_indels,
        max_indel_length=max_indel_length,
    )

    observed_variants = subset_observed_variants(
        variant_counts=variant_counts,
        annotation_file=annotation_file,
        indels_by_coordinate=indels_by_coordinate,
    )

    gene_stats = aggregate_gene_observed_stats(
        observed_variants
    )

    if keep_variant_table:
        return (
            gene_stats,
            observed_variants,
        )

    return gene_stats, None


def write_tsv(
    df: pd.DataFrame,
    output_file: str,
) -> None:
    """Write a DataFrame as TSV using NA for missing values."""
    df.to_csv(
        output_file,
        sep="\t",
        index=False,
        na_rep="NA",
    )


def preprocess_vcf_to_files(
    vcf_file: str,
    annotation_file: str,
    output_prefix: str,
    write_variant_table: bool = True,
    include_indels: bool = False,
    max_indel_length: int = 30,
) -> str:
    """
    Run VCF preprocessing and write output tables.

    Writes
    ------
    {output_prefix}_sumstats.tsv
    {output_prefix}_variants.tsv
        when write_variant_table=True

    Returns
    -------
    str
        Path to the observed per-gene summary-statistics file.
    """
    (
        gene_stats,
        observed_variants,
    ) = preprocess_vcf(
        vcf_file=vcf_file,
        annotation_file=annotation_file,
        keep_variant_table=write_variant_table,
        include_indels=include_indels,
        max_indel_length=max_indel_length,
    )

    sumstats_file = (
        f"{output_prefix}_sumstats.tsv"
    )

    write_tsv(
        gene_stats,
        sumstats_file,
    )

    if (
        write_variant_table
        and observed_variants is not None
    ):
        variant_file = (
            f"{output_prefix}_variants.tsv"
        )

        write_tsv(
            observed_variants,
            variant_file,
        )

    return sumstats_file
