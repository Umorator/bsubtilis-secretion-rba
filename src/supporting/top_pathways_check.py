# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Which enzymes appear in each of the three top-upregulated pathways,
and where do the three overlap? With correct per-protein Δ.
"""
import pandas as pd
import os

BASE = RUNTIME
LOW  = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.001\outputs\proteome_kegg_mapped_with_flux.csv")
HIGH = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.01\outputs\proteome_kegg_mapped_with_flux.csv")

low  = pd.read_csv(LOW)
high = pd.read_csv(HIGH)

TARGETS = ["Pyruvate metabolism",
           "Lipoic acid metabolism",
           "Propanoate metabolism"]

for df in (low, high):
    df["label"] = (df["gene_name"].fillna("")
                   .str.replace(r"^\(RefSeq\)\s*", "", regex=True)
                   .replace("", pd.NA)
                   .fillna(df["bsu"]))

# ─────────────────────────────────────────────────────────────
# per-protein aggregates (MATCH THE PIPELINE: SUM the fraction)
# ─────────────────────────────────────────────────────────────
def collapse(df):
    return df.groupby("bsu").agg({
        "label":            "first",
        "fraction":         "sum",          # ← sum across pathway rows
        "flux_low":         "first",
        "flux_high":        "first",
        "flux_fold_change": "first",
    }).reset_index()

lo = collapse(low).rename(columns={"fraction": "frac_low"})
hi = collapse(high).rename(columns={"fraction": "frac_high"})

prot = hi.merge(lo[["bsu", "frac_low"]], on="bsu", how="left").fillna(0)
prot["delta"] = prot["frac_high"] - prot["frac_low"]

# ─────────────────────────────────────────────────────────────
# BSU → set of pathways (union from both files)
# ─────────────────────────────────────────────────────────────
bsu_to_paths = {}
for df in (low, high):
    for _, r in df.iterrows():
        bsu, p = r.get("bsu"), r.get("pathway_name")
        if isinstance(bsu, str) and isinstance(p, str):
            bsu_to_paths.setdefault(bsu, set()).add(p)

# ─────────────────────────────────────────────────────────────
# Per-pathway listing
# ─────────────────────────────────────────────────────────────
print("=" * 110)
print("PROTEINS PER PATHWAY")
print("=" * 110)

pathway_members = {}
for target in TARGETS:
    bsus = [b for b, ps in bsu_to_paths.items() if target in ps]
    sub = prot[prot["bsu"].isin(bsus)].sort_values("delta", ascending=False)
    pathway_members[target] = set(sub["bsu"])
    print(f"\n--- {target} ({len(sub)} proteins) ---")
    print(f"{'bsu':10s} {'label':50s} "
          f"{'frac_low%':>10s} {'frac_high%':>11s} {'Δprot%':>9s} {'flux_FC':>9s}")
    for _, r in sub.iterrows():
        fc = r["flux_fold_change"]
        if pd.isna(fc):         fc_str = "—"
        elif fc == float("inf"):fc_str = "∞"
        else:                   fc_str = f"{fc:.2f}×"
        print(f"{r['bsu']:10s} {str(r['label'])[:50]:50s} "
              f"{r['frac_low']*100:>10.4f} {r['frac_high']*100:>11.4f} "
              f"{r['delta']*100:>+9.4f} {fc_str:>9s}")

# ─────────────────────────────────────────────────────────────
# Overlaps
# ─────────────────────────────────────────────────────────────
print("\n" + "=" * 110)
print("OVERLAPS")
print("=" * 110)
for i, p1 in enumerate(TARGETS):
    for p2 in TARGETS[i+1:]:
        ov = pathway_members[p1] & pathway_members[p2]
        print(f"\n{p1}  ∩  {p2}  →  {len(ov)} shared")
        for bsu in sorted(ov):
            r = prot[prot["bsu"] == bsu].iloc[0]
            print(f"  {bsu}  {str(r['label'])[:55]:55s}  Δprot={r['delta']*100:>+7.4f}%")

core = pathway_members[TARGETS[0]] & pathway_members[TARGETS[1]] & pathway_members[TARGETS[2]]
print("\n" + "=" * 110)
print(f"SHARED BY ALL THREE ({len(core)})")
print("=" * 110)
for bsu in sorted(core):
    r = prot[prot["bsu"] == bsu].iloc[0]
    print(f"  {bsu}  {str(r['label'])[:60]:60s}  Δprot={r['delta']*100:>+7.4f}%")

union = pathway_members[TARGETS[0]] | pathway_members[TARGETS[1]] | pathway_members[TARGETS[2]]
print("\n" + "=" * 110)
print(f"UNION ({len(union)} proteins touched by any of the three pathways)")
print("=" * 110)
print(f"{'bsu':10s} {'label':50s} {'frac_low%':>10s} {'frac_high%':>11s} {'Δprot%':>9s} {'flux_FC':>9s}")
for bsu in sorted(union):
    r = prot[prot["bsu"] == bsu].iloc[0]
    fc = r["flux_fold_change"]
    if pd.isna(fc):         fc_str = "—"
    elif fc == float("inf"):fc_str = "∞"
    else:                   fc_str = f"{fc:.2f}×"
    print(f"{bsu:10s} {str(r['label'])[:50]:50s} "
          f"{r['frac_low']*100:>10.4f} {r['frac_high']*100:>11.4f} "
          f"{r['delta']*100:>+9.4f} {fc_str:>9s}")