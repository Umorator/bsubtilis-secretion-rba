"""
05_plot_claims_grid.py — publication-quality robustness figure.

Plots the 11 chapter claims (rows) against the 9 parameter combinations
(columns, grouped by secretion capacity, sub-labelled by ATP cost).
Green = claim supported, red = not supported, grey = not evaluable.
The nominal combination (1x capacity, 1x ATP) is outlined.

Input : results/per_variant_claims.csv   (from 04_analyze_sweep.py)
Output: results/fig_claims_grid.png / .pdf
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(THIS_DIR, "results")

CLAIMS = [
    ("C1",  "T1", "Asn is the best supplement for all four natural proteins"),
    ("C2",  "T1", "Top-5 supplements within {Asn, Asp, Gln, Glu, Met}"),
    ("C3",  "T2", "Top-5 intrinsic benefit set = {Asn, Asp, Gln, Glu, Met}"),
    ("C4",  "T3", "R$^2$(metabolic cost vs. phosphate content) < 0.30"),
    ("C5",  "T3", "Met is the most expensive amino acid (Met > Trp)"),
    ("C6",  "T3", "Cognate supplement optimal for the majority of homopolypeptides"),
    ("C7",  "T3", "All exceptions are amidated precursors (Gln or Asn)"),
    ("C8",  "T4", "E3 shows the largest |Δ proteome| among 'Both' proteins"),
    ("C9",  "T4", "PDH, Pta and AckA all pass the dual threshold"),
    ("C10", "T4", "Condition-specific proteome sets unchanged"),
    ("C11", "T4", "PDH, Pta and AckA fluxes increase at high load"),
]

# columns grouped by capacity, ATP ascending inside each group
COLS = []
for cap in (0.5, 1.0, 1.5):
    for atp in (0.5, 1.0, 1.5):
        def fmt(f):
            return str(f).rstrip("0").rstrip(".") if f != int(f) else str(int(f))
        COLS.append((f"cap{fmt(cap)}x_atp{fmt(atp)}x", cap, atp))

GREEN = "#1a9850"
RED = "#d73027"
GREY = "#d9d9d9"

GROUP_RANGES = {"T1": (0, 2), "T2": (2, 3), "T3": (3, 7), "T4": (7, 11)}


def main():
    df = pd.read_csv(os.path.join(RESULTS, "per_variant_claims.csv"), index_col=0)

    n_rows, n_cols = len(CLAIMS), len(COLS)
    DX = 1.18          # column pitch (extra horizontal breathing room)
    fig, ax = plt.subplots(figsize=(12.6, 6.6))

    for j, (variant, cap, atp) in enumerate(COLS):
        x = j * DX
        for i, (cid, group, label) in enumerate(CLAIMS):
            val = df.loc[variant, cid] if variant in df.index else np.nan
            y = n_rows - 1 - i
            if pd.isna(val):
                face, txt, tcol = GREY, "n.d.", "#595959"
            elif val:
                face, txt, tcol = GREEN, "", "white"
            else:
                face, txt, tcol = RED, "", "white"
            ax.add_patch(Rectangle((x, y), DX - 0.14, 0.92, facecolor=face,
                                   edgecolor="white", linewidth=1.5))
            if txt:
                ax.text(x + (DX - 0.14) / 2, y + 0.46, txt, ha="center",
                        va="center", fontsize=7.5, color=tcol)

        # nominal column outline
        if cap == 1.0 and atp == 1.0:
            ax.add_patch(Rectangle((x - 0.04, -0.08), DX - 0.06, n_rows + 0.1,
                                   fill=False, edgecolor="black",
                                   linewidth=2.2, zorder=5))
            ax.text(x + (DX - 0.14) / 2, n_rows + 1.02, "nominal",
                    ha="center", fontsize=8.5, fontweight="bold")

    # capacity group headers + ATP sublabels
    for g, cap in enumerate((0.5, 1.0, 1.5)):
        x0 = g * 3 * DX
        ax.text(x0 + 1.5 * DX - 0.07, n_rows + 0.60, f"capacity {cap:g}×",
                ha="center", fontsize=10, fontweight="bold")
        ax.plot([x0 + 0.05, x0 + 3 * DX - 0.19],
                [n_rows + 0.34, n_rows + 0.34],
                color="black", lw=1.0, clip_on=False)
    for j, (_, cap, atp) in enumerate(COLS):
        ax.text(j * DX + (DX - 0.14) / 2, n_rows + 0.06, f"ATP {atp:g}×",
                ha="center", va="bottom", fontsize=8)

    # row labels + support counts
    for i, (cid, group, label) in enumerate(CLAIMS):
        y = n_rows - 1 - i + 0.46
        vals = df[cid]
        n_eval = vals.notna().sum()
        n_sup = int((vals == True).sum())  # noqa: E712
        ax.text(-0.25, y, f"{cid}  {label}", ha="right", va="center",
                fontsize=9.5)
        col = GREEN if n_sup == n_eval else (RED if n_sup <= n_eval / 2 else "#e69500")
        ax.text(n_cols * DX + 0.12, y, f"{n_sup}/{n_eval}", ha="left",
                va="center", fontsize=9.5, fontweight="bold", color=col)

    # task-group side strips (close to the claim labels)
    for group, (r0, r1) in GROUP_RANGES.items():
        y_top = n_rows - r0
        y_bot = n_rows - r1
        ax.text(-11.7, (y_top + y_bot) / 2, group, ha="center", va="center",
                fontsize=10, fontweight="bold", rotation=90)

    # column separators between capacity groups
    for xs in (3 * DX - 0.07, 6 * DX - 0.07):
        ax.plot([xs, xs], [0, n_rows], color="black", lw=1.2, clip_on=False)

    ax.set_xlim(-12.1, n_cols * DX + 1.5)
    ax.set_ylim(-0.4, n_rows + 1.45)
    ax.axis("off")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(RESULTS, f"fig_claims_grid.{ext}"),
                    dpi=300, bbox_inches="tight", facecolor="white")
    print("saved fig_claims_grid.png/.pdf")


if __name__ == "__main__":
    main()
