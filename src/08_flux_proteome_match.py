# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Match RBA fluxes to BSU loci using ONLY the model's own structure:
  Reaction.Enzyme → Enzyme.Subunits  (primary)
  Protein.associatedReactions        (fallback)

No manual BSU tags — the model is the source of truth.
"""
import json, os
import pandas as pd
import numpy as np

BASE = RUNTIME
LOW_DIR  = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.001")
HIGH_DIR = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.01")

model = json.load(open(os.path.join(HIGH_DIR, "ModelStructure.json")))
low   = json.load(open(os.path.join(LOW_DIR,  r"outputs\flux_distribution_predicted.json")))
high  = json.load(open(os.path.join(HIGH_DIR, r"outputs\flux_distribution_predicted.json")))

reactions = model["Reaction"]
enzymes   = model.get("Enzyme", {})
proteins  = model.get("Protein", {})

# ─────────────────────────────────────────────────────────────
# BRIDGE: reaction_id → list of BSUs (model-derived only)
# ─────────────────────────────────────────────────────────────
reaction_to_bsus = {}

# Route 1 — primary
for rid, rxn in reactions.items():
    eid = rxn.get("Enzyme")
    if not eid or eid not in enzymes:
        continue
    subunits = enzymes[eid].get("Subunits") or {}
    bsus = [s for s in subunits if s.startswith("BSU")]
    if bsus:
        reaction_to_bsus[rid] = bsus

# Route 2 — fallback via Protein.associatedReactions
for bsu, prot in proteins.items():
    if not bsu.startswith("BSU"):
        continue
    for rid in prot.get("associatedReactions") or []:
        reaction_to_bsus.setdefault(rid, [])
        if bsu not in reaction_to_bsus[rid]:
            reaction_to_bsus[rid].append(bsu)

print(f"Reactions mapped to BSU: {len(reaction_to_bsus)} / {len(reactions)}")

# ─────────────────────────────────────────────────────────────
# BUILD PER-BSU FLUX (signed aggregation)
# ─────────────────────────────────────────────────────────────
rows = []
for rid, bsus in reaction_to_bsus.items():
    lo = low.get(rid, 0.0)   # missing = 0.0 (RBA omits zero-flux entries)
    hi = high.get(rid, 0.0)
    for b in bsus:
        rows.append({
            "bsu":         b,
            "reaction_id": rid,
            "flux_low":    lo,
            "flux_high":   hi,
        })

flux_df = pd.DataFrame(rows)
print(f"Flux rows (bsu × reaction): {len(flux_df)}")

# signed sum: net flux change per BSU
flux_df["d_flux"] = flux_df["flux_high"] - flux_df["flux_low"]

flux_per_bsu = flux_df.groupby("bsu").agg(
    flux_low    = ("flux_low", "sum"),
    flux_high   = ("flux_high", "sum"),
    d_flux      = ("d_flux", "sum"),
    n_flux_rxns = ("reaction_id", "count"),
).reset_index()

def flux_fold(row):
    lo, hi = row["flux_low"], row["flux_high"]
    if lo == 0 and hi == 0: return np.nan
    if lo == 0:             return np.inf
    if hi == 0:             return 0.0
    return hi / lo

flux_per_bsu["flux_fold_change"] = flux_per_bsu.apply(flux_fold, axis=1)
flux_per_bsu["log2_flux_fold_change"] = np.log2(
    flux_per_bsu["flux_fold_change"].replace([np.inf, -np.inf, 0], np.nan)
)

flux_per_bsu.to_csv(os.path.join(HIGH_DIR, r"outputs\flux_per_bsu.csv"), index=False)
print(f"✅ flux_per_bsu.csv saved ({len(flux_per_bsu)} BSUs)")

# ─────────────────────────────────────────────────────────────
# SHOW WHAT THE MODEL SAYS FOR THE KEY ENZYMES
# ─────────────────────────────────────────────────────────────
print("\n" + "=" * 100)
print("KEY PYRUVATE-NODE ENZYMES — model-derived mapping")
print("=" * 100)
for rid in ["Epyk", "EptsI", "EmleA", "Epdh", "Epta", "EackA", "Tpyr"]:
    bsus = reaction_to_bsus.get(rid, [])
    lo = low.get(rid, 0.0)
    hi = high.get(rid, 0.0)
    print(f"  {rid:8s}  BSUs={bsus}  LOW={lo:+.4f}  HIGH={hi:+.4f}")

# ─────────────────────────────────────────────────────────────
# MERGE ONTO PROTEOME CSVs
# ─────────────────────────────────────────────────────────────
def annotate(prot_csv, out_csv):
    df = pd.read_csv(prot_csv)
    df = df.merge(flux_per_bsu, on="bsu", how="left")
    df["has_flux"] = df["n_flux_rxns"].notna()
    df.to_csv(out_csv, index=False)
    n_bsu  = df.loc[df["has_flux"], "bsu"].nunique()
    n_rows = int(df["has_flux"].sum())
    print(f"  {os.path.basename(out_csv)}: {len(df)} rows, "
          f"{n_bsu} unique BSUs with flux ({n_rows} rows)")

print("\nAnnotating proteome CSVs:")
annotate(os.path.join(LOW_DIR,  r"outputs\proteome_kegg_mapped.csv"),
         os.path.join(LOW_DIR,  r"outputs\proteome_kegg_mapped_with_flux.csv"))
annotate(os.path.join(HIGH_DIR, r"outputs\proteome_kegg_mapped.csv"),
         os.path.join(HIGH_DIR, r"outputs\proteome_kegg_mapped_with_flux.csv"))