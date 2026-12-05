# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
10_threshold_sensitivity.py — robustness of the dual-threshold classification.

Fills the chapter TODO: reclassifies proteins and pathways over a 3x3 grid of
thresholds (flux fold change x proteome-fraction shift) using the SAME
growth-rate-normalised rule as 09_pathway_changefold_analysis.py, and reports
min/max counts plus whether the six Table 3.1 proteins are recovered as
'Both' (upregulated) under every threshold combination.

No new simulations are needed: this only re-reads the summary CSVs produced
by 09_pathway_changefold_analysis.py.

Inputs (first match wins):
    runtime/outputs/pathway_changefold_analysis/summary_proteins_with_flux.csv
    results/pathway_analysis/summary_proteins_with_flux.csv   (shipped copy)
Outputs:
    results/threshold_sensitivity/threshold_sensitivity_proteins.csv
    results/threshold_sensitivity/threshold_sensitivity_pathways.csv
    results/threshold_sensitivity/threshold_sensitivity.png
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# --- Grid (mirrors the chapter TODO) ----------------------------------------
FC_GRID = [1.3, 1.5, 2.0]
DELTA_GRID = [0.0025, 0.005, 0.01]          # fraction units = 0.25 / 0.5 / 1.0 pp

# --- Growth-rate normalisation (identical to 09_pathway_changefold_analysis) -
MU_LOW = 0.612    # mu at 0.001 mmol/gDW subtilisin + 10 mM Asn (h^-1)
MU_HIGH = 0.329   # mu at 0.01  mmol/gDW subtilisin + 10 mM Asn (h^-1)
MU_RATIO = MU_HIGH / MU_LOW

# --- Table 3.1 proteins (must stay 'Both' and upregulated) -------------------
TABLE31 = {
    "BSU14610": "dihydrolipoyl dehydrogenase (E3)",
    "BSU14580": "PDH E1alpha",
    "BSU14590": "PDH E1beta",
    "BSU14600": "PDH E2",
    "BSU37660": "phosphate acetyltransferase (Pta)",
    "BSU29470": "acetate kinase (AckA)",
}


def find_input(name):
    candidates = [
        _rp(os.path.join("outputs", "pathway_changefold_analysis", name)),
        _os.path.join(_os.path.dirname(RUNTIME), "results", "pathway_analysis", name),
    ]
    for c in candidates:
        if os.path.exists(c):
            return c
    raise FileNotFoundError(name + " not found in: " + "; ".join(candidates))


def classify_proteins(df, fc_thr, d_thr):
    """Apply the dual-threshold rule to the flux_in_both subset."""
    sub = df[df["flux_in_both"] == True].copy()  # noqa: E712
    norm_fc = sub["flux_fold_change"] / MU_RATIO
    big_flux = (norm_fc >= fc_thr) | (norm_fc <= 1 / fc_thr)
    big_delta = sub["delta"].abs() >= d_thr
    both = big_flux & big_delta
    d_only = ~big_flux & big_delta
    f_only = big_flux & ~big_delta
    below = ~big_flux & ~big_delta
    return sub, both, d_only, f_only, below


def main():
    out_dir = _os.path.join(_os.path.dirname(RUNTIME), "results", "threshold_sensitivity")
    os.makedirs(out_dir, exist_ok=True)

    proteins = pd.read_csv(find_input("summary_proteins_with_flux.csv"))
    pathways = pd.read_csv(find_input("summary_pathways.csv"))

    # ---- protein grid ------------------------------------------------------
    rows = []
    for fc in FC_GRID:
        for d in DELTA_GRID:
            sub, both, d_only, f_only, below = classify_proteins(proteins, fc, d)
            up_both = sub[both & (sub["delta"] > 0)]
            recovered = sorted(set(TABLE31) & set(up_both["bsu"]))
            rows.append({
                "fc_threshold": fc,
                "delta_threshold_pp": d * 100,
                "n_both": int(both.sum()),
                "n_both_up": int((both & (sub["delta"] > 0)).sum()),
                "n_both_down": int((both & (sub["delta"] < 0)).sum()),
                "n_delta_only": int(d_only.sum()),
                "n_flux_only": int(f_only.sum()),
                "n_below": int(below.sum()),
                "table31_recovered": len(recovered),
                "table31_missing": ";".join(sorted(set(TABLE31) - set(recovered))),
            })
    prot_grid = pd.DataFrame(rows)
    prot_grid.to_csv(os.path.join(out_dir, "threshold_sensitivity_proteins.csv"),
                     index=False)

    # ---- pathway grid (raw fold change, as in the chapter pipeline) --------
    rows = []
    for fc in FC_GRID:
        for d in DELTA_GRID:
            sig_fc = (pathways["fold_change"] >= fc) | (pathways["fold_change"] <= 1 / fc)
            sig_d = pathways["delta"].abs() >= d
            rows.append({
                "fc_threshold": fc,
                "delta_threshold_pp": d * 100,
                # strict: both criteria (dual-threshold, as for proteins)
                "n_significant_and": int((sig_fc & sig_d).sum()),
                # lenient: either criterion (the 'significant' flag used by
                # 09_pathway_changefold_analysis.py in summary_pathways.csv)
                "n_significant_or": int((sig_fc | sig_d).sum()),
                "n_fc_only": int((sig_fc & ~sig_d).sum()),
                "n_delta_only": int((~sig_fc & sig_d).sum()),
            })
    path_grid = pd.DataFrame(rows)
    path_grid.to_csv(os.path.join(out_dir, "threshold_sensitivity_pathways.csv"),
                     index=False)

    # ---- figure ------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    for ax, (grid, col, title) in zip(axes, [
            (prot_grid, "n_both", "Proteins classified 'Both'"),
            (prot_grid, "n_both_up", "  of which upregulated"),
            (path_grid, "n_significant_and", "Significant pathways (AND rule)")]):
        piv = grid.pivot(index="delta_threshold_pp", columns="fc_threshold",
                         values=col)
        im = ax.imshow(piv.values, cmap="viridis")
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                ax.text(j, i, int(piv.values[i, j]), ha="center", va="center",
                        color="white" if piv.values[i, j] < piv.values.max() * 0.7
                        else "black", fontsize=11, fontweight="bold")
        ax.set_xticks(range(len(piv.columns)), [str(c) for c in piv.columns])
        ax.set_yticks(range(len(piv.index)), [f"{v:g}" for v in piv.index])
        ax.set_xlabel("Flux fold-change threshold")
        ax.set_ylabel(r"$\Delta$ proteome threshold (pp)")
        ax.set_title(title)
        fig.colorbar(im, ax=ax, shrink=0.85)
    fig.suptitle("Threshold sensitivity of the dual classification "
                 "(357 proteins with flux in both conditions)", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "threshold_sensitivity.png"),
                dpi=300, bbox_inches="tight")

    # ---- console summary (numbers for the chapter TODO sentence) ------------
    print("=" * 72)
    print("THRESHOLD SENSITIVITY (protein level, growth-normalised flux FC)")
    print("=" * 72)
    print(prot_grid.to_string(index=False))
    print()
    print(f"'Both' count range        : {prot_grid['n_both'].min()}-"
          f"{prot_grid['n_both'].max()}")
    print(f"'Delta-only' count range  : {prot_grid['n_delta_only'].min()}-"
          f"{prot_grid['n_delta_only'].max()}")
    print(f"'Flux-only' count range   : {prot_grid['n_flux_only'].min()}-"
          f"{prot_grid['n_flux_only'].max()}")
    print(f"Table 3.1 proteins recovered as upregulated 'Both': "
          f"{prot_grid['table31_recovered'].min()}-{prot_grid['table31_recovered'].max()} "
          f"of 6")
    missing = prot_grid[prot_grid["table31_recovered"] < 6]
    if len(missing):
        print("  NOT recovered under:")
        print(missing[["fc_threshold", "delta_threshold_pp", "table31_missing"]]
              .to_string(index=False))
    print()
    print("Pathway level:")
    print(f"  significant pathways (AND) range: {path_grid['n_significant_and'].min()}-"
          f"{path_grid['n_significant_and'].max()}")
    print()
    print(f"Saved to: {out_dir}")


if __name__ == "__main__":
    main()
