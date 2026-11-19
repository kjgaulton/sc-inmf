#!/usr/bin/env python3
"""
top_genes_to_gmt.py

Convert top_genes_per_factor.csv (long format: factor, rank, gene, loading --
written by run_curated_nmf.R, run_spectra.py and run_liger_nmf.R) into a GMT
file with one line per factor:

    <factor>\t<description>\t<gene1>\t<gene2>\t...

Genes are written in rank order (highest loading first), tab-separated, the
standard GMT layout. The repo's own loaders (load_signatures() and the
enrichment scripts) accept this as well as comma-separated genes.

Usage:
    python top_genes_to_gmt.py --input top_genes_per_factor.csv --output factors.gmt
    python top_genes_to_gmt.py --input top_genes_per_factor.csv --n_top 100 \
        --description "cell_type=AT2" --name_prefix AT2_

Requires: pandas
"""

import argparse
import re
import sys

import pandas as pd


def natural_key(name):
    """Sort 'F_factor2' before 'F_factor10' by trailing integer."""
    m = re.search(r"(\d+)$", name)
    return (name[: m.start()], int(m.group(1))) if m else (name, 0)


def parse_args():
    p = argparse.ArgumentParser(
        description="Convert top_genes_per_factor.csv to a GMT file, one line per factor.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input", required=True, help="Path to top_genes_per_factor.csv.")
    p.add_argument("--output", default=None,
                   help="Output GMT path [default: <input without .csv>.gmt].")
    p.add_argument("--n_top", type=int, default=None,
                   help="Keep only the top N genes per factor by rank [default: all genes in the file].")
    p.add_argument("--description", default="",
                   help="Text for the GMT description column on every line, e.g. "
                        "'cell_type=AT2;identity=true' to use the repo's annotation fields. "
                        "Empty falls back to 'top_genes_per_factor'.")
    p.add_argument("--name_prefix", default="",
                   help="String prepended to each factor name in the GMT.")
    p.add_argument("--min_genes", type=int, default=1,
                   help="Skip factors with fewer than this many genes.")
    return p.parse_args()


def main():
    args = parse_args()
    sep = "\t" if args.input.lower().endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(args.input, sep=sep)

    missing = {"factor", "gene"} - set(df.columns)
    if missing:
        sys.exit(f"Input is missing required column(s): {', '.join(sorted(missing))}")

    # Order genes by rank if present, else by descending loading, else file order.
    if "rank" in df.columns:
        df = df.sort_values(["factor", "rank"], kind="stable")
    elif "loading" in df.columns:
        df = df.sort_values(["factor", "loading"], ascending=[True, False], kind="stable")

    desc = args.description or "top_genes_per_factor"
    out_path = args.output or (args.input[:-4] if args.input.lower().endswith(".csv") else args.input) + ".gmt"

    n_written = 0
    with open(out_path, "w") as fh:
        for factor in sorted(df["factor"].unique(), key=natural_key):
            genes = df.loc[df["factor"] == factor, "gene"].dropna().astype(str).tolist()
            genes = list(dict.fromkeys(g for g in genes if g))  # dedupe, keep order
            if args.n_top is not None:
                genes = genes[: args.n_top]
            if len(genes) < args.min_genes:
                print(f"Skipping {factor}: only {len(genes)} gene(s)", file=sys.stderr)
                continue
            fh.write("\t".join([args.name_prefix + str(factor), desc] + genes) + "\n")
            n_written += 1

    print(f"Wrote {n_written} gene set(s) to {out_path}")


if __name__ == "__main__":
    main()
