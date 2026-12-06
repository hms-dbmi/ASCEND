#!/usr/bin/env python3
r"""Mutation-rate-weighted null simulations for ASCEND calibration.

Draw independent batches of a fixed number of coding variants from the
ASCEND annotation table, with replacement and with probabilities proportional
to their Roulette mutation rates. Sampling is hierarchical: genes are drawn
according to their total mutation rate, then variants within each gene are
sampled according to their relative mutation rates. The resulting variant
counts follow a multinomial distribution conditional on the batch size.

Input: a gzip-compressed, tab-separated ASCEND variant annotation table.
Required columns: ensembl_gene_id, RouletteMR, Synonymous-flag, LOFTEE-flag.
The input should contain the variant universe to be used for the null model.

Outputs:
    <out_prefix>_tab.txt.gz       condensed sampling table
    <out_prefix>_batch_<i>.txt   original annotations for sampled rows,
                                 with an appended SAMPLE_RECURRENCE column
    Batch files have a .txt.gz extension when --gzip_out is specified.
    Batch indices start at zero; recurrence counts sum to N_vars per batch.

Example (from the reproducibility directory):
    python null_MR_sims.py --i ../data/muttargs5_noOL_RQC_format.txt.gz \
        --N_batches 100 --N_vars 10000 --out_prefix roulette_10k \
        --gzip_out --seed 12345

Repeat with N_vars=1000, 10000 and 100000 for the calibration analysis.
Requires Python 3 and NumPy. No other packages are required.
"""

import argparse
import gzip
import re
import time

import numpy as np


# 1. Prepare the compact mutation-rate table.

def MR_scaling_calculate(infile, verbose=True):
    """Sum Roulette mutation rates over all input rows."""
    t0 = time.time()
    if verbose:
        print(f"Calculating the MR scaling factor from {infile} ...")
    with gzip.open(infile, 'rt') as f:
        header = f.readline().strip().split('\t')
        MR_idx = header.index("RouletteMR")
        total_MR = 0.0
        for line in f:
            fields = line.strip().split('\t')
            MR = float(fields[MR_idx])
            total_MR += MR
    t1 = time.time()
    if verbose:
        print(f"... Done in {t1-t0:.2f} seconds. Total MR = {total_MR:.15e}")
    return total_MR


def tab_prepare(infile, out_prefix, MR_scaling_fac=-1, verbose=True):
    """Write row indices, numeric Ensembl IDs, scaled rates and class codes."""
    if MR_scaling_fac == -1:
        MR_scaling_fac = MR_scaling_calculate(infile, verbose=verbose)

    outfile_name = f"{out_prefix}_tab.txt.gz"
    if verbose:
        print(f"Preparing the table {outfile_name} ...")
    t0 = time.time()

    with gzip.open(infile, 'rt') as f, gzip.open(outfile_name, 'wt') as out:
        header = f.readline().strip().split('\t')
        out.write("#line_ID\tENS_ID_int\tMR_scaled\tannot\n")
        ENS_ID_idx = header.index("ensembl_gene_id")
        MR_idx = header.index("RouletteMR")
        syn_flag_idx = header.index("Synonymous-flag")
        LoF_flag_idx = header.index("LOFTEE-flag")

        for i, line in enumerate(f):
            fields = line.strip().split('\t')
            ENS_ID = fields[ENS_ID_idx]
            MR = float(fields[MR_idx])

            # Extract the numeric part of the Ensembl gene ID.
            ENS_ID_int = int(re.sub(r'[^0-9]', '', ENS_ID))
            MR_scaled = MR / MR_scaling_fac

            # Class codes: synonymous (0), other (1), pLoF (2).
            syn_flag = fields[syn_flag_idx] == '1'
            LoF_flag = fields[LoF_flag_idx] == '1'
            annot = 0 if syn_flag else (2 if LoF_flag else 1)

            out.write(f"{i}\t{ENS_ID_int}\t{MR_scaled}\t{annot}\n")

    t1 = time.time()
    if verbose:
        print(f"... Done in {t1-t0:.2f} seconds.")
    return outfile_name


# 2. Construct per-gene sampling distributions.


class GeneData:
    """Mutation rates and original row indices for a single gene."""

    def __init__(self, init_line_list):
        self.ENS_ID_int = int(init_line_list[1])
        self.MR_arr = []
        self.index_arr = []
        self.MR_sum = np.nan
        self.norm_MR_arr = np.nan

    def update(self, line_list):
        self.MR_arr.append(float(line_list[2]))
        self.index_arr.append(int(line_list[0]))

    def update_MR_sum(self):
        self.MR_sum = np.sum(self.MR_arr)
        self.norm_MR_arr = np.array(self.MR_arr) / self.MR_sum  # normalized MR array for sampling


def parse_condensed_table(infile, verbose=True):
    """Load the compact table and normalize rates within each gene."""
    if verbose:
        print(f"Parsing the condensed table {infile} ...")
    t0 = time.time()
    gene_objs = {}

    with gzip.open(infile, 'rt') as f:
        next(f)  # Skip the header.
        for line in f:
            fields = line.strip().split('\t')
            ENS_ID_int = int(fields[1])
            if not gene_objs.get(ENS_ID_int):
                gene_objs[ENS_ID_int] = GeneData(fields)

            gene_objs[ENS_ID_int].update(fields)

    # Update MR_sum for each gene object
    for gene_obj in gene_objs.values():
        gene_obj.update_MR_sum()

    t1 = time.time()
    if verbose:
        print(f"... Done in {t1-t0:.2f} seconds.")

    return gene_objs


# 3. Draw replicate samples under the mutation-rate null model.


def sample_variants(gene_objs, N_vars=1, verbose=True):
    """Draw N_vars row indices with replacement by hierarchical sampling."""
    if verbose:
        print(f"Sampling {N_vars} variants...")
    t0 = time.time()

    # Get the list of gene objects and their corresponding weights (MR_sum)
    gene_list = list(gene_objs.values())
    gene_weights = np.array([gene_obj.MR_sum for gene_obj in gene_list])
    gene_weights /= np.sum(gene_weights)  # Normalize weights to sum to 1 to avoid numerical issues

    # Consume the initial draw to preserve the seeded random-number stream
    # used for the manuscript simulations. Only the second draw is used.
    t_gene_sample = time.time()
    np.random.choice(gene_list, size=N_vars, replace=True, p=gene_weights)

    # Draw gene indices, then sample variants within each selected gene.
    sampled_gene_ids = np.random.choice(
        len(gene_list), size=N_vars, replace=True, p=gene_weights
    )

    if verbose:
        print(f"...... gene sampling done in {time.time() - t_gene_sample:.4f} seconds.")
    t_variant_sample = time.time()

    # Preallocate output; avoids repeated np.append reallocations
    index_batch = np.empty(N_vars, dtype=int)

    # Count how many times each gene was selected
    gene_counts = np.bincount(sampled_gene_ids, minlength=len(gene_list))

    pos = 0
    for gene_idx, gene_obj in enumerate(gene_list):
        count = gene_counts[gene_idx]
        if count == 0:
            continue

        # Sample all variants for this gene in one call
        variant_pos = np.random.choice(
            len(gene_obj.index_arr),
            size=count,
            replace=True,
            p=gene_obj.norm_MR_arr
        )
        sampled_variant_indices = np.asarray(gene_obj.index_arr)[variant_pos]

        # Fill the batch output in-place
        index_batch[pos:pos + count] = sampled_variant_indices
        pos += count
    if verbose:
        print(f"...... variant sampling done in {time.time() - t_variant_sample:.4f} seconds.")

    t1 = time.time()
    if verbose:
        print(f"... Done in {t1-t0:.2f} seconds.")

    return gene_objs, index_batch


def run_sims(gene_objs, N_vars, N_batches, verbose=True):
    """Generate batches and track row multiplicity in each batch."""

    if verbose:

        print(f"Running {N_batches} batches of sampling with {N_vars} variants each ...")
    t0 = time.time()

    batch2indice = {}  # Batch index -> sampled row indices
    indice2batch = {}  # Row index -> batch index -> multiplicity

    for batch_ind in range(N_batches):
        gene_objs, index_batch = sample_variants(gene_objs, N_vars=N_vars, verbose=verbose)
        for idx in index_batch:
            if idx not in indice2batch:
                indice2batch[idx] = {}
            if batch_ind not in indice2batch[idx]:
                indice2batch[idx][batch_ind] = 0
            indice2batch[idx][batch_ind] += 1
        batch2indice[batch_ind] = index_batch


    t1 = time.time()
    if verbose:
        print(f"... Done in {t1-t0:.2f} seconds.")

    return batch2indice, indice2batch


# 4. Recover the original annotations and write replicate tables.


def write_batches_to_files(infile, batch2indice, indice2batch, out_prefix,
                           verbose=True, gzip_bool=False):
    """Write one row per sampled input row, with its recurrence count."""
    if verbose:
        print(f"Writing batches to files ...")
    t0 = time.time()

    if verbose:

        print(f"... Reading the original table {infile} to create a mapping from line number to line content ...")
    t01 = time.time()
    # Read the original table and create a mapping from line number to line content
    line_mapping = {}
    with gzip.open(infile, 'rt') as f:
        header = f.readline()
        i = 0
        for line in f:
            if indice2batch.get(i):  # Only store lines that are in indice2batch
                line_mapping[i] = line.strip()
            i += 1
    t02 = time.time()
    if verbose:
        print(f"....... Done reading the original table in {t02-t01:.2f} seconds.")

    t11 = time.time()
    if verbose:
        print(f"... Writing batches to files ...")
    # For each batch, write the corresponding lines to a new file
    if gzip_bool:
        open_func, file_ext, open_mode = gzip.open, '.txt.gz', 'wt'
    else:
        open_func, file_ext, open_mode = open, '.txt', 'w'

    for batch_ind, indices in batch2indice.items():
        indices = list(set(indices))  # Get unique indices for the batch
        out_file_name = f"{out_prefix}_batch_{batch_ind}" + file_ext
        with open_func(out_file_name, open_mode) as out:
            out.write(header.strip() + '\t' + "SAMPLE_RECURRENCE\n")  # Write the header
            for idx in indices:
                multiplicity = indice2batch[idx][batch_ind]
                line_content = line_mapping[idx]
                out.write(f"{line_content}\t{multiplicity}\n")
        if verbose:
            print(f"Batch {batch_ind} written to {out_file_name} with {len(indices)} unique indices.")
    t12 = time.time()
    if verbose:
        print(f"....... Done writing batches to files in {t12-t11:.2f} seconds.")
    t1 = time.time()
    if verbose:
        print(f"... Done in {t1-t0:.2f} seconds.")


def main(infile, N_batches, N_vars, out_prefix, verbose=True, gzip_out_bool=False):
    """Run the complete null-sampling workflow."""
    t0 = time.time()
    if verbose:
        print(f"Simulation with {N_batches} batches and {N_vars} variants per batch ...")
    # Step 1: Prepare the table
    outfile_name = tab_prepare(infile, out_prefix, MR_scaling_fac=-1, verbose=verbose)

    # Step 2: Parse the condensed table
    gene_objs = parse_condensed_table(outfile_name, verbose=verbose)

    # Step 3: Run simulations to sample variants
    batch2indice, indice2batch = run_sims(gene_objs, N_vars=N_vars, N_batches=N_batches, verbose=verbose)

    # Step 4: Write batches to files
    write_batches_to_files(infile, batch2indice, indice2batch, out_prefix, verbose=verbose, gzip_bool=gzip_out_bool)

    t1 = time.time()
    if verbose:
        print(f"Simulation done in {t1-t0:.2f} seconds.")


if __name__ == "__main__":
    arg_parser = argparse.ArgumentParser(description="Generate Roulette mutation-rate-weighted null samples for ASCEND.")
    arg_parser.add_argument("--i", type=str, required=True, help="Input table file (gzipped).")
    arg_parser.add_argument("--N_batches", type=int, required=True, help="Number of batches to sample.")
    arg_parser.add_argument("--N_vars", type=int, required=True, help="Number of variants to sample in each batch.")
    arg_parser.add_argument("--out_prefix", type=str, required=True, help="Output prefix for the batch files.")
    arg_parser.add_argument("--verbose", action="store_true", help="Print progress messages (default).", default=True)
    arg_parser.add_argument("--gzip_out", action="store_true", help="Output batch files in gzipped format.", default=False)
    arg_parser.add_argument("--seed", type=int, help="Random seed for reproducibility.", default=None)
    arg_parser.add_argument("--quiet", dest="verbose", action="store_false",
                            help="Suppress progress messages.")
    args = arg_parser.parse_args()
    if args.N_batches <= 0 or args.N_vars <= 0:
        arg_parser.error("--N_batches and --N_vars must be positive.")

    if args.seed is not None:
        np.random.seed(args.seed)

    main(args.i,
         args.N_batches,
         args.N_vars,
         args.out_prefix,
         verbose=args.verbose,
         gzip_out_bool=args.gzip_out)
