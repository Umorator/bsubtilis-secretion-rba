# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Pathway-level flux analysis following proteome pathway analysis.

For every pathway that showed a significant proteome change, compute:
  - per-reaction flux change (each reaction listed once per pathway it belongs to)
  - fractional-weighted pathway sums (no double-counting)
  - total protein change (sum of proteome fractions)
  - concordance between protein and flux direction
  - reaction-level detail with enzyme names

Outputs:
  - reaction_flux_detail.csv            (one row per reaction)
  - pathway_reaction_matrix.csv         (one row per pathway × reaction pair)
  - pathway_flux_summary_weighted.csv   (one row per pathway, weighted sums)
  - pathway_flux_summary_unweighted.csv (one row per pathway, for reference)
  - console report grouped by tier (Both / FC Only / Δ Only)
"""
import json, os, re
import pandas as pd
import numpy as np

# ─────────────────────────────────────────────────────────────
# 0. PATHS
# ─────────────────────────────────────────────────────────────
BASE = RUNTIME
HIGH_DIR = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.01")
LOW_DIR  = os.path.join(BASE, r"data\M_Subtilisin_BestSupp_ASN_POI0.001")
GENE_CSV = os.path.join(BASE, r"outputs\pathway_changefold_analysis\gene_fold_changes_sorted_by_delta.csv")
OUT_DIR  = os.path.join(BASE, r"outputs\pathway_changefold_analysis\flux_analysis")
os.makedirs(OUT_DIR, exist_ok=True)

model = json.load(open(os.path.join(HIGH_DIR, "ModelStructure.json")))
low   = json.load(open(os.path.join(LOW_DIR,  r"outputs\flux_distribution_predicted.json")))
high  = json.load(open(os.path.join(HIGH_DIR, r"outputs\flux_distribution_predicted.json")))
genes = pd.read_csv(GENE_CSV)

reactions   = model["Reaction"]
metabolites = model["Metabolite"]

# ─────────────────────────────────────────────────────────────
# 1. ENZYME NAME RESOLUTION
# ─────────────────────────────────────────────────────────────
bsu_to_name = dict(zip(genes["bsu"], genes["gene_name_clean"]))
bsu_to_path = {}   # BSU -> set of KEGG pathway names

low_map  = pd.read_csv(os.path.join(LOW_DIR,  r"outputs\proteome_kegg_mapped.csv"))
high_map = pd.read_csv(os.path.join(HIGH_DIR, r"outputs\proteome_kegg_mapped.csv"))
for df in (low_map, high_map):
    for _, r in df.iterrows():
        bsu  = r.get("bsu")
        path = r.get("pathway_name")
        if isinstance(bsu, str) and isinstance(path, str):
            bsu_to_path.setdefault(bsu, set()).add(path)

# model enzyme section
enzyme_to_bsu      = {}
reaction_to_enzyme = {}
for key in ["Enzyme", "Protein", "Enzymes", "Proteins"]:
    if key in model:
        for eid, e in model[key].items():
            for bk in ["BSU","bsu","Gene","gene","Locus","locus","GeneID","gene_id"]:
                if bk in e and isinstance(e[bk], str) and e[bk].startswith("BSU"):
                    enzyme_to_bsu[eid] = e[bk]
                    break
            for rid in (e.get("Reactions") or e.get("ReactionIDs") or
                        e.get("Reaction") or e.get("reactions") or []):
                if isinstance(rid, str):
                    reaction_to_enzyme[rid] = eid

reaction_to_bsu = {}
for rid in reactions:
    m = re.search(r"(BSU\d+)", rid)
    if m:
        reaction_to_bsu[rid] = m.group(1)

# manual BSU overrides for pyruvate-node reactions
MANUAL_BSK = {
    "Epyk":"BSU35000","Epdh":"BSU14610","EptsI":"BSU35700",
    "EmleA":"BSU34160","EmalS":"BSU34160","EmaeA":"BSU34160","EytsJ":"BSU34160",
    "Epyc":"BSU18040","Eldh":"BSU17920","EalaT":"BSU29490",
    "EilvBH1":"BSU25310","EilvBH2":"BSU25310","EalsS":"BSU25290",
    "EdapA":"BSU16770","Edxs":"BSU13780","Esda":"BSU30400","Eald":"BSU34910",
    "EdhbB":"BSU32000","EmetC":"BSU27220","EtrpEG":"BSU22640",
    "EpabC":"BSU09530","EmenD":"BSU30790",
}

def resolve_bsu(rid):
    if rid in MANUAL_BSK: return MANUAL_BSK[rid]
    if rid in reaction_to_bsu: return reaction_to_bsu[rid]
    if rid in reaction_to_enzyme and reaction_to_enzyme[rid] in enzyme_to_bsu:
        return enzyme_to_bsu[reaction_to_enzyme[rid]]
    return None

def resolve_name(rid):
    bsu = resolve_bsu(rid)
    if bsu and bsu in bsu_to_name and str(bsu_to_name[bsu]).strip():
        return bsu_to_name[bsu]
    n = (reactions[rid].get("Name") or "").strip()
    return n if n else rid

# ─────────────────────────────────────────────────────────────
# 2. REACTION → PATHWAY(S)
# ─────────────────────────────────────────────────────────────
def reaction_pathways(rid):
    bsu = resolve_bsu(rid)
    if bsu and bsu in bsu_to_path:
        return sorted(bsu_to_path[bsu])
    return []

# ─────────────────────────────────────────────────────────────
# 3. REACTION-LEVEL FLUX TABLE
# ─────────────────────────────────────────────────────────────
rows = []
for rid, rxn in reactions.items():
    lo = low.get(rid, 0.0)
    hi = high.get(rid, 0.0)
    if lo == 0.0 and hi == 0.0:
        continue
    bsu   = resolve_bsu(rid)
    paths = reaction_pathways(rid)
    rows.append({
        "reaction_id": rid,
        "bsu":         bsu or "",
        "enzyme":      resolve_name(rid),
        "pathways":    "; ".join(paths) if paths else "(unmapped)",
        "n_pathways":  len(paths),
        "flux_low":    lo,
        "flux_high":   hi,
        "d_flux":      hi - lo,
        "abs_d_flux":  abs(hi - lo),
        "fold_change": (hi / lo) if lo != 0 else np.nan,
    })

rxn_df = pd.DataFrame(rows)
rxn_df.to_csv(os.path.join(OUT_DIR, "reaction_flux_detail.csv"), index=False)
print(f"✅ reaction_flux_detail.csv — {len(rxn_df)} reactions")

# ─────────────────────────────────────────────────────────────
# 4. PATHWAY × REACTION MATRIX — no double-counting
# ─────────────────────────────────────────────────────────────
pair_rows = []
for _, r in rxn_df.iterrows():
    if r["pathways"] == "(unmapped)":
        continue
    for p in r["pathways"].split("; "):
        pair_rows.append({
            "pathway":     p,
            "reaction_id": r["reaction_id"],
            "bsu":         r["bsu"],
            "enzyme":      r["enzyme"],
            "flux_low":    r["flux_low"],
            "flux_high":   r["flux_high"],
            "d_flux":      r["d_flux"],
            "abs_d_flux":  r["abs_d_flux"],
        })

pairs = pd.DataFrame(pair_rows)

# fractional weighting: a reaction annotated to N pathways contributes
# 1/N of its Δflux to each. Summing over all pathways then equals the
# total model-wide flux change (no inflation).
pairs["n_paths"]             = pairs.groupby("reaction_id")["pathway"].transform("count")
pairs["weighted_d_flux"]     = pairs["d_flux"]      / pairs["n_paths"]
pairs["weighted_abs_d_flux"] = pairs["abs_d_flux"]  / pairs["n_paths"]

pairs.to_csv(os.path.join(OUT_DIR, "pathway_reaction_matrix.csv"), index=False)
print(f"✅ pathway_reaction_matrix.csv — {len(pairs)} (pathway, reaction) pairs")

# ── weighted pathway summary ──
pathway_summary_weighted = pairs.groupby("pathway").agg(
    n_reactions            = ("reaction_id", "nunique"),
    sum_weighted_abs_flux  = ("weighted_abs_d_flux", "sum"),
    sum_weighted_signed    = ("weighted_d_flux", "sum"),
).reset_index()

# ── unweighted summary (kept for reference) ──
pathway_summary_unweighted = pairs.groupby("pathway").agg(
    n_reactions            = ("reaction_id", "nunique"),
    sum_abs_d_flux         = ("abs_d_flux", "sum"),
    sum_signed_d_flux      = ("d_flux", "sum"),
).reset_index()
pathway_summary_unweighted.to_csv(
    os.path.join(OUT_DIR, "pathway_flux_summary_unweighted.csv"), index=False
)

# ─────────────────────────────────────────────────────────────
# 5. PROTEIN-SIDE AGGREGATION PER PATHWAY
# ─────────────────────────────────────────────────────────────
prot_path = genes.copy()
prot_path["pathway"] = prot_path["bsu"].map(
    lambda b: "; ".join(sorted(bsu_to_path.get(b, []))) or "(unmapped)"
)
prot_expanded = prot_path.assign(
    pathway=prot_path["pathway"].str.split("; ")
).explode("pathway")

protein_agg = prot_expanded.groupby("pathway").agg(
    n_proteins          = ("bsu", "nunique"),
    sum_fraction_low    = ("fraction_low", "sum"),
    sum_fraction_high   = ("fraction_high", "sum"),
    n_both              = ("classification", lambda s: (s == "Both").sum()),
    n_fc_only           = ("classification", lambda s: (s == "Fold Change Only").sum()),
    n_delta_only        = ("classification", lambda s: (s == "Δ Proteome Only").sum()),
    n_significant       = ("classification", lambda s: (s != "Not Significant").sum()),
).reset_index()
protein_agg["delta_proteome"] = protein_agg["sum_fraction_high"] - protein_agg["sum_fraction_low"]

# ─────────────────────────────────────────────────────────────
# 6. MERGE — weighted pathway summary + protein side
# ─────────────────────────────────────────────────────────────
merged = pd.merge(protein_agg, pathway_summary_weighted, on="pathway", how="outer").fillna(0)

def concordance(row):
    dp = row["delta_proteome"]
    df = row["sum_weighted_signed"]
    if dp == 0 or df == 0:
        return "neutral"
    if dp > 0 and df > 0: return "concordant_up"
    if dp < 0 and df < 0: return "concordant_down"
    return "discordant"

merged["concordance"] = merged.apply(concordance, axis=1)
merged = merged.sort_values("sum_weighted_abs_flux", ascending=False)

merged.to_csv(os.path.join(OUT_DIR, "pathway_flux_summary_weighted.csv"), index=False)
print(f"✅ pathway_flux_summary_weighted.csv — {len(merged)} pathways")

# ─────────────────────────────────────────────────────────────
# 7. CONSOLE REPORT
# ─────────────────────────────────────────────────────────────
pd.set_option("display.max_colwidth", 45)
pd.set_option("display.width", 220)

cols = ["pathway","n_proteins","n_significant","n_both",
        "delta_proteome","n_reactions","sum_weighted_abs_flux",
        "sum_weighted_signed","concordance"]

print("\n" + "=" * 120)
print("PATHWAY-LEVEL FLUX VS PROTEOME — WEIGHTED (no double-counting)")
print("=" * 120)
print(merged[cols].head(40).to_string(index=False))

print("\n" + "=" * 120)
print("TIER 1 — PATHWAYS CONTAINING 'Both' PROTEINS")
print("=" * 120)
tier1 = merged[merged["n_both"] > 0].sort_values("n_both", ascending=False)
print(tier1[cols].to_string(index=False))

print("\n" + "=" * 120)
print("TIER 2 — PATHWAYS WITH ≥3 'Fold Change Only' PROTEINS")
print("=" * 120)
tier2 = merged[merged["n_fc_only"] >= 3].sort_values("n_fc_only", ascending=False)
print(tier2[cols].to_string(index=False))

print("\n" + "=" * 120)
print("TIER 3 — PATHWAYS WITH 'Δ Proteome Only' PROTEINS")
print("=" * 120)
tier3 = merged[merged["n_delta_only"] > 0]
print(tier3[cols].to_string(index=False))

# ─────────────────────────────────────────────────────────────
# 8. PER-PATHWAY REACTION LISTING (Table 2, for thesis)
# ─────────────────────────────────────────────────────────────
print("\n" + "=" * 120)
print("REACTIONS PER PATHWAY — each reaction listed once, no summing")
print("=" * 120)
# only show pathways with at least one reaction having non-zero Δflux
active_paths = pairs[pairs["d_flux"] != 0]["pathway"].unique()
for pathway in sorted(active_paths):
    sub = pairs[pairs["pathway"] == pathway].sort_values(
        "d_flux", key=lambda s: s.abs(), ascending=False
    )
    print(f"\n  {pathway}")
    for _, r in sub.iterrows():
        marker = "  ←" if abs(r["d_flux"]) > 1e-6 else ""
        print(f"    {r['reaction_id']:8s}  {r['enzyme'][:48]:48s}  "
              f"Δflux = {r['d_flux']:+.4f}  "
              f"({r['flux_low']:+.3f} → {r['flux_high']:+.3f}){marker}")

# ─────────────────────────────────────────────────────────────
# 9. CONCORDANCE SUMMARY
# ─────────────────────────────────────────────────────────────
print("\n" + "=" * 120)
print("CONCORDANCE BETWEEN PROTEOME AND FLUX DIRECTION (weighted)")
print("=" * 120)
conc = merged["concordance"].value_counts()
print(conc.to_string())
total = conc.sum()
for k, v in conc.items():
    print(f"  {k:18s}  {v:3d}  ({100*v/total:.1f}%)")

# ─────────────────────────────────────────────────────────────
# 10. FOCUS NODES
# ─────────────────────────────────────────────────────────────
FOCUS_PATHS = [
    "Pyruvate metabolism", "Glycolysis / Gluconeogenesis",
    "Citrate cycle (TCA cycle)", "Oxidative phosphorylation",
    "Protein export", "Bacterial secretion system",
    "Acetate metabolism", "Butanoate metabolism",
]
print("\n" + "=" * 120)
print("FOCUS NODES — PYRUVATE / ENERGY / SECRETION")
print("=" * 120)
focus = merged[merged["pathway"].isin(FOCUS_PATHS)]
if len(focus):
    print(focus[cols].to_string(index=False))
else:
    print("  No focus pathways matched. Check pathway naming in your KEGG mapping.")

print(f"\n✅ All outputs saved to: {OUT_DIR}")