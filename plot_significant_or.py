#!/usr/bin/env python3
"""
plot_significant_or.py

Plot a signed-odds-ratio jitter chart, one column per factor/program, from a
"significant modifications" table -- the kind of file produced by
run_topgenes_enrichment_directional.R / run_fgsea_factor_loadings_directional.R
(and then filtered to just the significant rows), with columns:

    factor, comparison, up_n_overlap, up_expected, up_odds_ratio, up_pval,
    up_padj, up_state, down_n_overlap, down_expected, down_odds_ratio,
    down_pval, down_padj, down_state, category

`category` is expected to be one of "up_only", "down_only", or
"both_enriched" (a row can appear as both an up point and a down point if
both directions are independently significant for that factor x comparison).

For each row, the significant direction's odds ratio is taken and SIGNED:
positive for an up-regulated-gene enrichment, negative for a
down-regulated-gene enrichment. Every factor gets its own column of
jittered points (colored by direction) so it's easy to see, at a glance,
which modifications significantly shift each program and in which
direction -- every point with |signed OR| above --label_thresh (default 5)
is labeled with its gene/comparison name, horizontally, per factor.

Usage:
    python plot_significant_or.py --input tmp_significant.csv --output beta_factor_significant_or.pdf
    python plot_significant_or.py --input tmp_significant.csv --cap 15 --max_points_per_factor 60
    python plot_significant_or.py --input tmp_significant.csv --label_thresh 8

Requires: pandas, numpy, matplotlib
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

UP_COLOR = "#eb6834"
DOWN_COLOR = "#2a78d6"
MUTED = "#898781"
BAND_COLOR = "#f1efe8"
GRID_COLOR = "#e1e0d9"


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot a signed-OR jitter chart (one column per factor) from a significant-modifications CSV.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input", required=True, help="Path to the significant-modifications CSV/TSV.")
    p.add_argument("--output", default=None,
                   help="Output PDF path [default: <input>_or_plot.pdf next to --input].")
    p.add_argument("--sep", default=None,
                   help="Field separator for --input. Default: auto-detect from file extension "
                        "(.tsv -> tab, else comma).")
    p.add_argument("--cap", type=float, default=10,
                   help="Y-axis cap: signed odds ratios beyond +/-cap are pinned to the edge "
                        "and drawn as diamond markers, so one extreme value doesn't compress "
                        "every other program onto a few pixels.")
    p.add_argument("--max_points_per_factor", type=int, default=40,
                   help="Max jittered points drawn per factor. Factors with more significant "
                        "rows than this are randomly subsampled for display (the labeled "
                        "top +/- hits are always included regardless of subsampling).")
    p.add_argument("--label_thresh", type=float, default=5.0,
                   help="Every point with |signed OR| above this threshold is labeled with its "
                        "gene/comparison name (horizontally). Set higher for factors with many "
                        "significant hits to avoid label clutter.")
    p.add_argument("--seed", type=int, default=7, help="RNG seed for jitter and subsampling.")
    p.add_argument("--title", default="Significant modification odds ratios per factor",
                   help="Plot title.")
    return p.parse_args()


def natural_factor_key(name):
    """Sort 'Prefix_factor2' before 'Prefix_factor10' by trailing integer, not lexically."""
    m = re.search(r"(\d+)$", name)
    return (name[: m.start()], int(m.group(1))) if m else (name, 0)


def load_significant_table(path, sep=None):
    if sep is None:
        sep = "\t" if path.lower().endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(path, sep=sep)
    required = {"factor", "comparison", "up_odds_ratio", "down_odds_ratio", "category"}
    missing = required - set(df.columns)
    if missing:
        sys.exit(f"Input is missing required column(s): {', '.join(sorted(missing))}")
    return df


def to_signed_rows(df):
    """Expand each row into one or two signed-OR records (one per significant direction)."""
    records = []
    for row in df.itertuples(index=False):
        row = row._asdict() if hasattr(row, "_asdict") else dict(zip(df.columns, row))
        cat = row["category"]
        if cat in ("up_only", "both_enriched"):
            records.append({"factor": row["factor"], "comparison": row["comparison"],
                            "direction": "u", "signed_or": float(row["up_odds_ratio"])})
        if cat in ("down_only", "both_enriched"):
            records.append({"factor": row["factor"], "comparison": row["comparison"],
                            "direction": "d", "signed_or": -float(row["down_odds_ratio"])})
    out = pd.DataFrame.from_records(records)
    if out.empty:
        sys.exit("No rows with category in {up_only, down_only, both_enriched} were found.")
    return out


def plot(df_signed, factors, cap, max_points_per_factor, label_thresh, seed, title, output_path):
    rng = np.random.default_rng(seed)
    fig, ax = plt.subplots(figsize=(max(8, 0.75 * len(factors) + 3), 6.5))

    for i in range(len(factors)):
        if i % 2 == 0:
            ax.axvspan(i - 0.5, i + 0.5, color=BAND_COLOR, alpha=0.5, zorder=0)

    for i, f in enumerate(factors):
        sub = df_signed[df_signed["factor"] == f]
        if sub.empty:
            continue

        # Every point past the label threshold must stay visible (and labeled),
        # even if the factor gets subsampled below for display purposes.
        to_label = sub[sub["signed_or"].abs() > label_thresh]
        must_keep_idx = set(to_label.index)

        if len(sub) > max_points_per_factor:
            sampled = sub.drop(index=must_keep_idx, errors="ignore")
            n_fill = max(0, max_points_per_factor - len(must_keep_idx))
            if n_fill > 0 and len(sampled) > 0:
                sampled = sampled.sample(n=min(n_fill, len(sampled)),
                                         random_state=seed)
            else:
                sampled = sampled.iloc[0:0]
            shown = pd.concat([sub.loc[list(must_keep_idx)], sampled]) if must_keep_idx else sampled
        else:
            shown = sub

        jitter = (rng.random(len(shown)) - 0.5) * 0.32
        jitter_by_idx = dict(zip(shown.index, jitter))
        raw = shown["signed_or"].to_numpy()
        y_clamped = np.clip(raw, -cap, cap)
        off_scale = np.abs(raw) > cap
        colors = np.where(shown["direction"].to_numpy() == "u", UP_COLOR, DOWN_COLOR)

        ax.scatter((i + jitter)[~off_scale], y_clamped[~off_scale], s=16,
                  c=colors[~off_scale], alpha=0.55, linewidths=0, zorder=3)
        if off_scale.any():
            ax.scatter((i + jitter)[off_scale], y_clamped[off_scale], s=26,
                      c=colors[off_scale], alpha=0.85, linewidths=1,
                      edgecolors=colors[off_scale], zorder=4, marker="D")

        # Horizontal labels for every point past the threshold, placed near
        # its (possibly clamped) point, using the same jitter x-offset.
        for idx, r in to_label.iterrows():
            xv = i + jitter_by_idx.get(idx, 0.0)
            yv = float(np.clip(r["signed_or"], -cap, cap))
            va = "bottom" if r["signed_or"] >= 0 else "top"
            dy = 0.35 if r["signed_or"] >= 0 else -0.35
            ax.text(xv, yv + dy, r["comparison"], fontsize=6.5, ha="center", va=va,
                   color=MUTED, zorder=6, rotation=0)

    ax.axhline(0, color=MUTED, lw=1)
    ax.set_xlim(-0.5, len(factors) - 0.5)
    ax.set_ylim(-cap * 1.25, cap * 1.25)
    ax.set_xticks(range(len(factors)))
    ax.set_xticklabels(factors, rotation=40, ha="right")
    ax.tick_params(axis="x", length=0)

    tick_vals = sorted({-cap, -cap / 2, 0, cap / 2, cap})
    ax.set_yticks(tick_vals)
    ax.set_yticklabels([f"<= {v:g}" if v == -cap else f">= {v:g}" if v == cap else f"{v:g}"
                        for v in tick_vals])
    ax.set_ylabel("Signed odds ratio")
    ax.set_title(title)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="y", color=GRID_COLOR, lw=0.8, zorder=0)

    legend_elems = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=UP_COLOR, markersize=8,
                   label="Up-regulated genes enriched (+OR)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=DOWN_COLOR, markersize=8,
                   label="Down-regulated genes enriched (-OR)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="white",
                   markeredgecolor=MUTED, markersize=7, label=f"Off-scale (beyond +/-{cap:g})"),
    ]
    ax.legend(handles=legend_elems, loc="upper right", frameon=False, fontsize=9)

    fig.text(0.01, 0.01,
             f"Diamond markers = value beyond +/-{cap:g}, pinned to the edge so all programs "
             f"share one scale. Labels mark every point with |signed OR| > {label_thresh:g}.",
             fontsize=8, color=MUTED)

    fig.tight_layout(rect=[0, 0.03, 1, 1])
    fig.savefig(output_path, format="pdf")
    print(f"Saved: {output_path}")


def main():
    args = parse_args()
    output_path = args.output
    if output_path is None:
        output_path = re.sub(r"\.(csv|tsv|txt)$", "", args.input, flags=re.IGNORECASE) + "_or_plot.pdf"

    df = load_significant_table(args.input, sep=args.sep)
    df_signed = to_signed_rows(df)
    factors = sorted(df_signed["factor"].unique(), key=natural_factor_key)

    plot(df_signed, factors, cap=args.cap, max_points_per_factor=args.max_points_per_factor,
        label_thresh=args.label_thresh, seed=args.seed, title=args.title, output_path=output_path)


if __name__ == "__main__":
    main()
