#!/usr/bin/env python3

# Written by Olivier Coen. Released under the MIT license.

"""Correct_batch_effects.py: apply reCombat to count data."""

import argparse
import logging
import os
import json
import sys
from pathlib import Path

import config

ALLOWED_FILE_FORMATS = [".csv", ".tsv", ".dat"]
ALLOWED_MODELS = ["linear", "ridge", "lasso", "elastic_net"]

DEFAULT_MODEL = "elastic_net"
DEFAULT_CONV_CRITERION = 1e-4 # reComBat default
DEFAULT_MAX_ITER = 1000  # reComBat default

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# OUTFILES
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

NB_ORPHANS_OUTFILE = "nb_excluded_orphan_samples.txt"
NB_CLIPPED_OUTFILE = "nb_clipped_samples.txt"

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# DEFAULT CONFIG
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

DEFAULT_RECOMBAT_CONFIG = {
    "copy_X": False,  # to avoid unnecessary data duplication since original data are not used again
    "selection": "random",  # for faster convergence
    "random_state": 42,  # for reproducible output across multiple runs
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# PARSING ARGUMENTS
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def parse_args() -> argparse.Namespace:
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--counts",
        type=Path,
        dest="count_file",
        required=True,
        help="Parquet gathering all count data",
    )
    parser.add_argument(
        "--design",
        type=Path,
        dest="design_file",
        required=True,
        help="Design file",
    )
    parser.add_argument(
        "--model",
        type=str,
        required=False,
        choices=ALLOWED_MODELS,
        default=DEFAULT_MODEL,
        help="Choose which regression model should be used to standardise the data. You can choose between linear, ridge, lasso and elastic_net regression. By default the elastic_net model is used.",
    )
    parser.add_argument(
        "--config",
        type=Path,
        dest="config_file",
        required=False,
        help="A JSON file specifying the keyword arguments for the relevant scikit-learn regression classes.",
    )
    parser.add_argument(
        "--conv-criterion",
        type=float,
        dest="conv_criterion",
        required=False,
        default=DEFAULT_CONV_CRITERION,
        help="The convergence criterion for the parametric empirical Bayes optimization. Relative, rather than absolute convergence criteria are used. The default is 1e-4.",
    )
    parser.add_argument(
        "--max-iter",
        type=float,
        dest="max_iter",
        required=False,
        default=DEFAULT_MAX_ITER,
        help="The maximum number of iterations for the parametric empirical Bayes optimization. The default is 1000.",
    )
    parser.add_argument(
        "--clip-negative-values",
        action="store_true",
        dest="clip_negative_values",
        required=False,
        help="Whether clip output negative values to 0.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        dest="outfile",
        required=True,
        help="Output file",
    )
    parser.add_argument(
        "--threads",
        type=int,
        required=True,
        help="Number of parallel threads for numpy",
    )
    return parser.parse_args()

args = parse_args()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# LIMITING RESOURCES CONSUMED BY NUMPY AND POLARS
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# must be a string
n_threads = str(args.threads)

# Set the number of threads to n_threads
os.environ.update(
    {
        "OMP_NUM_THREADS": n_threads,
        "OPENBLAS_NUM_THREADS": n_threads,
        "MKL_NUM_THREADS": n_threads,
        "NUMEXPR_NUM_THREADS": n_threads,
        "POLARS_MAX_THREADS": n_threads,
    },
)

# late import to allow modifying env vars beforehand
import polars as pl  # noqa: I001, E402
from recombat import ReComBat  # noqa: E402
from common import export_parquet  # noqa: E402

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# SET UP LOGGING
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# FUNCTIONS
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def remove_orphan_samples(df: pl.DataFrame, design_df: pl.DataFrame) -> tuple[pl.DataFrame, int]:
    """Remove samples from batches containing only one sample."""
    n_samples_per_batch_df = design_df.group_by("batch").agg(n_samples=pl.col("sample").n_unique())
    batch_having_unique_samples = n_samples_per_batch_df.filter(pl.col("n_samples") == 1)[
        "batch"
    ].to_list()
    for batch in batch_having_unique_samples:
        batch_row = design_df.filter(pl.col("batch") == batch)
        sample = batch_row["sample"].item()
        logger.warning(f"Sample {sample} in batch {batch} is orphan. Removing this sample.")
        df = df.drop(sample)
    return df, len(batch_having_unique_samples)


def build_config(config_file: Path | None) -> dict:
    """Build config from default and config file.

    The default config entries are overwritten by the config file entries, whenever present.
    """
    recombat_config = dict(DEFAULT_RECOMBAT_CONFIG)
    if config_file is not None:
        with open(config_file) as f:
            recombat_config.update(json.load(f))
    return recombat_config

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# MAIN
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def main():

    # ----------------------------------------------------
    # PARSING DATA
    # ----------------------------------------------------

    logger.info(f"Parsing counts from {args.count_file}")
    df = pl.read_parquet(args.count_file)
    logger.info(f"Getting design from {args.design_file}")
    design_df = pl.read_csv(args.design_file)

    # restricting the design to samples present in the count dataset
    design_df = design_df.filter(pl.col("sample").is_in(df.columns))

    # ----------------------------------------------------
    # REMOVING SAMPLES FROM BATCHES CONTAINING ONLY ONE SAMPLE
    # ----------------------------------------------------

    df, nb_orphans = remove_orphan_samples(df, design_df)
    logger.info(f"Removed {nb_orphans} samples that were unique in their batch")

    samples = [col for col in df.columns if col != config.GENE_ID_COLNAME]
    if not samples:
        logger.error("No samples left after removing orphan samples")
        sys.exit(100)

    # ----------------------------------------------------
    # align the design on the matrix columns (same order, same samples)
    # ----------------------------------------------------

    design_df = pl.DataFrame({"sample": samples}).join(design_df, on="sample", how="left")

    unrelated_samples_df = design_df.filter(pl.col("batch").is_null())

    if not unrelated_samples_df.is_empty():
        unrelated_samples = unrelated_samples_df["sample"].to_list()
        raise ValueError(
            f"Some samples were not present in the design dataframe: {unrelated_samples}.",
        )

    # ----------------------------------------------------
    # BUILD RECOMBAT CONFIG FILE
    # ----------------------------------------------------

    recombat_config = build_config(args.config_file)

    # ----------------------------------------------------
    # RECOMBAT
    # ----------------------------------------------------

    # get batches in the same order as in the count dataset
    batch_series = design_df["batch"]

    if len(batch_series.unique()) == 1:
        logger.info("Only one batch found. Skipping batch correction.")

    else:

        # INSTANTIATE MODEL
        model = ReComBat(
            model=args.model,
            config=recombat_config,
            conv_criterion=args.conv_criterion,
            max_iter=args.max_iter,
        )

        gene_ids = df.select(config.GENE_ID_COLNAME)
        df = df.drop(config.GENE_ID_COLNAME)

        # FIT AND TRANSFORM
        transformed_data = model.fit_transform(
            df.to_numpy().T, # recombat needs gene IDs as columns and samples as rows
            batch_series.to_numpy(),
        )

        # transpose back the recombat transformed dataframe
        # to have gene IDs as rows and samples as columns
        transformed_df_without_gene_ids = pl.DataFrame(transformed_data.T, schema=df.columns)

        # add the gene IDs
        # if the number of transformed rows is different from the number of gene IDS, raise an error
        df = pl.concat(
            [gene_ids, transformed_df_without_gene_ids],
            how="horizontal",
            strict=True,
        )

    # ----------------------------------------------------
    # OPTIONAL: CLIP NEGATIVE VALUES TO 0 (SAFETY NET)
    # ----------------------------------------------------

    if args.clip_negative_values and samples:
        n_genes = df.height
        n_samples = df.width
        n_values = n_genes * n_samples

        n_neg_values = df.select(pl.sum_horizontal(pl.col(samples) < 0)).sum().item()
        logger.info(
            f"Clipping {n_neg_values} ({100 * n_neg_values / n_values:.2f}%) negative values to 0",
        )
        df = df.with_columns(pl.col(samples).clip(0))

        with open(NB_CLIPPED_OUTFILE, "w") as fout:
            fout.write(str(n_neg_values))

    # ----------------------------------------------------
    # EXPORT
    # ----------------------------------------------------

    with open(NB_ORPHANS_OUTFILE, "w") as fout:
        fout.write(str(nb_orphans))

    logger.info(f"Exporting corrected counts to {args.outfile}")
    export_parquet(df, args.outfile)

    logger.info("Done")


if __name__ == "__main__":
    main()
