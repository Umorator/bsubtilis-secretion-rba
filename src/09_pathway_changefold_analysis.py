# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Comprehensive summary of proteome + flux changes between LOW (0.001) and
HIGH (0.01) subtilisin production.

Outputs:
  summary_pathways.csv                — pathway-level proteome changes
  summary_proteins_with_flux.csv      — protein-level proteome + flux
  summary_unique_low.csv              — proteins only present at LOW
  summary_unique_high.csv             — proteins only present at HIGH
  summary_flux_movers.csv             — reactions ranked by |Δflux|
  summary_pathway_proteins.csv        — classified proteins grouped by KEGG pathway
  summary_report.txt                  — full console report (saved and printed)
"""
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os
import sys
import warnings
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
warnings.filterwarnings('ignore')

# ============================================
# STYLE
# ============================================
plt.style.use('default')
sns.set_theme(style="whitegrid", font_scale=1.2)
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = 11
plt.rcParams['axes.linewidth'] = 1.5
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['savefig.bbox'] = 'tight'

# ============================================
# 1. SETUP
# ============================================
output_folder = _rp(r"outputs\pathway_changefold_analysis")
thesis_figures_folder = os.path.join(output_folder, "thesis_figures")
os.makedirs(thesis_figures_folder, exist_ok=True)

low_path  = _rp(r"data\M_Subtilisin_BestSupp_ASN_POI0.001\outputs\proteome_kegg_mapped_with_flux.csv")
high_path = _rp(r"data\M_Subtilisin_BestSupp_ASN_POI0.01\outputs\proteome_kegg_mapped_with_flux.csv")

FC_THRESHOLD    = 1.5
DELTA_THRESHOLD = 0.005

# --- Growth-rate normalisation for flux fold changes -------------------------
# Bulk metabolic fluxes scale with the growth rate, so raw flux fold changes
# conflate enzyme-specific changes with the global downscaling of fluxes at
# high load (bulk median raw flux FC ~0.59x). Dividing by the growth-rate
# ratio removes this background (bulk median becomes ~1.0) and allows a
# SYMMETRIC 1.5-fold criterion in both directions.
# TODO: fill in the predicted growth rates from the two subtilisin simulations
#       (same runs that produced the input CSVs), then rerun.
MU_LOW  = 0.612   # growth rate at 0.001 mmol/gDW subtilisin + 10 mM Asn  (h^-1)
MU_HIGH = 0.329   # growth rate at 0.01  mmol/gDW subtilisin + 10 mM Asn  (h^-1)
if MU_LOW is None or MU_HIGH is None:
    raise ValueError(
        "Set MU_LOW and MU_HIGH to the predicted growth rates of the two "
        "subtilisin simulations before running (see thesis Table/Results)."
    )
MU_RATIO = MU_HIGH / MU_LOW

# ============================================
# TEE: write to stdout and to a file
# ============================================
class Tee:
    """Write to multiple streams at once (terminal + file)."""
    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for s in self.streams:
            s.write(data)
            s.flush()

    def flush(self):
        for s in self.streams:
            s.flush()

    def isatty(self):
        return False


def open_report(path):
    """Open a report file and return (file_handle, Tee)."""
    fh = open(path, "w", encoding="utf-8")
    tee = Tee(sys.stdout, fh)
    return fh, tee


# ============================================
# 2. LOAD
# ============================================
low  = pd.read_csv(low_path)
high = pd.read_csv(high_path)

for df in (low, high):
    df['definition'] = df['definition'].fillna('')
    df['gene_name']  = df['gene_name'].fillna('')

# preserve KEGG pathway mapping per BSU BEFORE filtering
bsu_to_pathways = {}
for df in (low, high):
    for _, r in df.iterrows():
        bsu = r.get('bsu')
        p   = r.get('pathway_name')
        pid = r.get('pathway_id')
        if isinstance(bsu, str) and isinstance(p, str):
            bsu_to_pathways.setdefault(bsu, set()).add((pid, p))

BROAD_CATEGORIES = [
    'Metabolic pathways',
    'Biosynthesis of secondary metabolites',
    'Microbial metabolism in diverse environments',
    'Carbon metabolism',
]
REDUNDANT_CATEGORIES = ['Protein export']
ALL_FILTER_CATEGORIES = BROAD_CATEGORIES + REDUNDANT_CATEGORIES

low_f  = low[~low['pathway_name'].isin(ALL_FILTER_CATEGORIES)].copy()
high_f = high[~high['pathway_name'].isin(ALL_FILTER_CATEGORIES)].copy()

# ========== PATHWAY AGGREGATION (Figure 1) ==========
low_pathway = low_f.groupby('pathway_name').agg({
    'fraction': 'sum', 'pathway_level1': 'first', 'pathway_id': 'first'
}).reset_index().rename(columns={'fraction': 'fraction_low'})

high_pathway = high_f.groupby('pathway_name').agg({
    'fraction': 'sum', 'pathway_level1': 'first', 'pathway_id': 'first'
}).reset_index().rename(columns={'fraction': 'fraction_high'})

merged = pd.merge(low_pathway, high_pathway,
                  on=['pathway_name', 'pathway_id', 'pathway_level1'],
                  how='outer').fillna(0)
merged['delta'] = merged['fraction_high'] - merged['fraction_low']
merged['fold_change'] = np.where(merged['fraction_low'] > 1e-10,
                                 merged['fraction_high'] / merged['fraction_low'], np.inf)
merged['log2_fold_change'] = np.log2(merged['fold_change'].replace([np.inf, -np.inf], np.nan))

merged['significant_fc']    = (merged['fold_change'] >= FC_THRESHOLD) | (merged['fold_change'] <= 1/FC_THRESHOLD)
merged['significant_delta'] = abs(merged['delta']) >= DELTA_THRESHOLD
merged['significant']       = merged['significant_fc'] | merged['significant_delta']
merged['classification'] = 'Below threshold'
merged.loc[ merged['significant_fc'] & ~merged['significant_delta'], 'classification'] = 'FC Only'
merged.loc[~merged['significant_fc'] &  merged['significant_delta'], 'classification'] = 'Δ Proteome Only'
merged.loc[ merged['significant_fc'] &  merged['significant_delta'], 'classification'] = 'Both'

# ========== PROTEIN AGGREGATION ==========
flux_cols = ['flux_low', 'flux_high', 'd_flux', 'flux_fold_change',
             'log2_flux_fold_change', 'n_flux_rxns', 'has_flux']

def collapse_bsu(df):
    return df.groupby(['bsu']).agg({
        'gene_name':  'first',
        'definition': 'first',
        'fraction':   'sum',
        **{c: 'first' for c in flux_cols if c in df.columns},
    }).reset_index()

low_protein  = collapse_bsu(low).rename(columns={'fraction': 'fraction_low'})
high_protein = collapse_bsu(high).rename(columns={'fraction': 'fraction_high'})

low_protein  = low_protein.drop(columns=[c for c in flux_cols if c in low_protein.columns and c != 'has_flux'])
high_protein = high_protein.drop(columns=[c for c in flux_cols if c in high_protein.columns and c != 'has_flux'])

protein_merged = pd.merge(low_protein, high_protein,
                          on=['bsu', 'gene_name', 'definition'],
                          how='outer').fillna(0)

protein_merged['delta'] = protein_merged['fraction_high'] - protein_merged['fraction_low']
protein_merged['fold_change'] = np.where(protein_merged['fraction_low'] > 1e-10,
                                         protein_merged['fraction_high'] / protein_merged['fraction_low'],
                                         np.inf)
protein_merged['log2_fold_change'] = np.log2(
    protein_merged['fold_change'].replace([np.inf, -np.inf], np.nan)
)
protein_merged['significant_fc']    = (protein_merged['fold_change'] >= FC_THRESHOLD) | (protein_merged['fold_change'] <= 1/FC_THRESHOLD)
protein_merged['significant_delta'] = abs(protein_merged['delta']) >= DELTA_THRESHOLD
protein_merged['significant']       = protein_merged['significant_fc'] | protein_merged['significant_delta']
protein_merged['classification'] = 'Below threshold'
protein_merged.loc[ protein_merged['significant_fc'] & ~protein_merged['significant_delta'], 'classification'] = 'FC Only'
protein_merged.loc[~protein_merged['significant_fc'] &  protein_merged['significant_delta'], 'classification'] = 'Δ Proteome Only'
protein_merged.loc[ protein_merged['significant_fc'] &  protein_merged['significant_delta'], 'classification'] = 'Both'

flux_per_bsu = (high[['bsu'] + [c for c in flux_cols if c in high.columns]]
                .drop_duplicates(subset=['bsu']))
protein_merged = protein_merged.merge(flux_per_bsu, on='bsu', how='left')
protein_merged['has_flux'] = protein_merged['has_flux'].fillna(False).astype(bool)

protein_merged['flux_in_both'] = (
    protein_merged['has_flux'] &
    (protein_merged['flux_low'].fillna(0) != 0) &
    (protein_merged['flux_high'].fillna(0) != 0)
)

protein_merged['gene_name_clean'] = protein_merged['gene_name'].str.replace(r'^\(RefSeq\)\s*', '', regex=True)
protein_merged['gene_name_clean'] = protein_merged['gene_name_clean'].fillna(protein_merged['bsu'])
protein_merged['label'] = protein_merged.apply(
    lambda r: r['gene_name_clean'] if str(r['gene_name_clean']).strip() else r['bsu'], axis=1
)

# ============================================
# FLUX CLASSIFICATION — exactly FOUR categories
# ============================================
def flux_class(delta_prot, ffc_norm):
    big_prot = abs(delta_prot) >= DELTA_THRESHOLD
    big_flux = (pd.notna(ffc_norm)
                and (ffc_norm >= FC_THRESHOLD or ffc_norm <= 1 / FC_THRESHOLD))
    if big_prot and big_flux: return 'Both'
    if big_flux:              return 'Flux Fold Change Only'
    if big_prot:              return 'Δ Proteome Only'
    return 'Below threshold'

# Growth-rate-normalised flux fold change (removes growth-scaling background)
protein_merged['flux_fc_norm'] = protein_merged['flux_fold_change'] / MU_RATIO
protein_merged['log2_flux_fc_norm'] = np.log2(
    protein_merged['flux_fc_norm'].where(protein_merged['flux_fc_norm'] > 0)
)
protein_merged['flux_classification'] = protein_merged.apply(
    lambda r: flux_class(r['delta'], r['flux_fc_norm']), axis=1
)

FLUX_COLOR = {
    'Both':                  '#e74c3c',
    'Δ Proteome Only':       '#3498db',
    'Flux Fold Change Only': '#f39c12',
    'Below threshold':       '#bdc3c7',
}

# ============================================
# 2.5 CSV OUTPUTS + COMPREHENSIVE REPORT
# ============================================
report_path = os.path.join(output_folder, "summary_report.txt")
report_fh, tee = open_report(report_path)
sys.stdout = tee

print("\n" + "#" * 90)
print("# COMPREHENSIVE SUMMARY: PROTEOME + FLUX CHANGES (LOW 0.001 vs HIGH 0.01)")
print("#" * 90)

pathway_csv = os.path.join(output_folder, "summary_pathways.csv")
merged.sort_values('delta', ascending=False).to_csv(pathway_csv, index=False)
print(f"\n✅ Saved: {pathway_csv}")

prot_csv = os.path.join(output_folder, "summary_proteins_with_flux.csv")
prot_out = protein_merged[[
    'bsu', 'label', 'definition',
    'fraction_low', 'fraction_high', 'delta', 'fold_change', 'classification',
    'flux_low', 'flux_high', 'd_flux', 'flux_fold_change',
    'n_flux_rxns', 'has_flux', 'flux_in_both', 'flux_classification'
]].copy().sort_values('delta', ascending=False)
prot_out.to_csv(prot_csv, index=False)
print(f"✅ Saved: {prot_csv}")

uniq_low = protein_merged[(protein_merged['fraction_low'] > 0) &
                          (protein_merged['fraction_high'] == 0)].copy()
uniq_low = uniq_low.sort_values('fraction_low', ascending=False)
uniq_low_csv = os.path.join(output_folder, "summary_unique_low.csv")
uniq_low[['bsu', 'label', 'definition', 'fraction_low']].to_csv(uniq_low_csv, index=False)
print(f"✅ Saved: {uniq_low_csv} ({len(uniq_low)} proteins)")

uniq_high = protein_merged[(protein_merged['fraction_high'] > 0) &
                           (protein_merged['fraction_low'] == 0)].copy()
uniq_high = uniq_high.sort_values('fraction_high', ascending=False)
uniq_high_csv = os.path.join(output_folder, "summary_unique_high.csv")
uniq_high[['bsu', 'label', 'definition', 'fraction_high']].to_csv(uniq_high_csv, index=False)
print(f"✅ Saved: {uniq_high_csv} ({len(uniq_high)} proteins)")

flux_movers = protein_merged[protein_merged['flux_in_both']].copy()
flux_movers = flux_movers.sort_values('flux_fold_change', ascending=False)
flux_movers_csv = os.path.join(output_folder, "summary_flux_movers.csv")
flux_movers[['bsu', 'label', 'definition',
             'flux_low', 'flux_high', 'd_flux', 'flux_fold_change',
             'fraction_low', 'fraction_high', 'delta', 'flux_classification']].to_csv(flux_movers_csv, index=False)
print(f"✅ Saved: {flux_movers_csv}")

# ============================================
# 3. CONSOLE REPORT
# ============================================
pd.set_option('display.max_colwidth', 60)
pd.set_option('display.width', 220)

print("\n" + "=" * 90)
print("1. OVERALL COUNTS")
print("=" * 90)
print(f"Total proteins measured:           {len(protein_merged)}")
print(f"Proteins with any flux data:       {protein_merged['has_flux'].sum()}")
print(f"Proteins with flux in BOTH cond.:  {protein_merged['flux_in_both'].sum()}")
print(f"Proteins unique to LOW (0.001):    {len(uniq_low)}")
print(f"Proteins unique to HIGH (0.01):    {len(uniq_high)}")

print("\nFlux-based classification counts (only among flux_in_both):")
df_both = protein_merged[protein_merged['flux_in_both']]
for cat in ['Both', 'Flux Fold Change Only', 'Δ Proteome Only', 'Below threshold']:
    n = (df_both['flux_classification'] == cat).sum()
    print(f"  {cat:28s}  {n}")

# ---------- 1b. Not-significant range and downregulated list ----------
not_sig = df_both[df_both['flux_classification'] == 'Below threshold'].copy()
if len(not_sig) > 0:
    ffc = not_sig['flux_fold_change'].dropna()
    abs_delta = not_sig['delta'].abs()
    print("\n" + "=" * 90)
    print("1b. NOT-SIGNIFICANT PROTEINS (neither threshold met)")
    print("=" * 90)
    print(f"n                     : {len(not_sig)}")
    if len(ffc) > 0:
        print(f"flux_FC min           : {ffc.min():.3f}")
        print(f"flux_FC max           : {ffc.max():.3f}")
        print(f"flux_FC median        : {ffc.median():.3f}")
    print(f"|Δ proteome| min      : {abs_delta.min()*100:.4f}%")
    print(f"|Δ proteome| max      : {abs_delta.max()*100:.4f}%")

    down = not_sig[not_sig['delta'] < 0].sort_values('delta')
    up   = not_sig[not_sig['delta'] > 0].sort_values('delta', ascending=False)
    print(f"\nDownregulated (Δ < 0): n = {len(down)}")
    print(f"Upregulated   (Δ > 0): n = {len(up)}")

    if len(down) > 0:
        print(f"\nDownregulated not-significant proteins (sorted by Δ%):")
        print(f"{'bsu':10s} {'label':45s} {'Δ%':>9s} {'flux_FC':>9s}")
        for _, r in down.iterrows():
            ffc_val = r['flux_fold_change']
            ffc_str = f"{ffc_val:.3f}" if pd.notna(ffc_val) else "—"
            print(f"{r['bsu']:10s} {str(r['label'])[:45]:45s} "
                  f"{r['delta']*100:>+8.4f} {ffc_str:>9s}")

    # KEGG pathways represented among downregulated not-significant proteins
    down_bsus = set(down['bsu']) if len(down) > 0 else set()
    pathway_counts = {}
    for bsu in down_bsus:
        for pid, pname in bsu_to_pathways.get(bsu, []):
            pathway_counts[pname] = pathway_counts.get(pname, 0) + 1

    if pathway_counts:
        print("\nKEGG pathways represented among downregulated not-significant proteins:")
        for pname, n in sorted(pathway_counts.items(), key=lambda x: -x[1]):
            print(f"  {n:3d}  {pname}")

# ---------- 2. Pathway-level changes ----------
print("\n" + "=" * 90)
print("2. PATHWAY-LEVEL CHANGES (proteome)")
print("=" * 90)
sig_paths = merged[merged['significant']].sort_values('delta', ascending=False)

print(f"\nTop 15 pathways by increased proteome fraction (HIGH > LOW):")
print(f"{'pathway':50s} {'Δ%':>8s} {'FC':>7s} {'class':>20s}")
for _, r in sig_paths[sig_paths['delta'] > 0].head(15).iterrows():
    print(f"{r['pathway_name'][:50]:50s} {r['delta']*100:>+7.4f} {r['fold_change']:>7.2f} {r['classification']:>20s}")

print(f"\nTop 15 pathways by decreased proteome fraction (HIGH < LOW):")
for _, r in sig_paths[sig_paths['delta'] < 0].tail(15).iterrows():
    print(f"{r['pathway_name'][:50]:50s} {r['delta']*100:>+7.4f} {r['fold_change']:>7.2f} {r['classification']:>20s}")

# ---------- 3. Proteins with 'Both' flux classification ----------
print("\n" + "=" * 90)
print("3. PROTEINS WITH 'Both' FLUX CLASSIFICATION (strongest signal)")
print("=" * 90)
both = df_both[df_both['flux_classification'] == 'Both'].sort_values('delta', ascending=False)
print(f"{'bsu':10s} {'label':45s} {'Δ%':>8s} {'prot_FC':>8s} {'flux_FC':>9s}")
for _, r in both.iterrows():
    ffc = r['flux_fold_change']
    ffc_str = f"{ffc:.2f}x" if pd.notna(ffc) and ffc != np.inf else ("∞" if ffc == np.inf else "—")
    print(f"{r['bsu']:10s} {str(r['label'])[:45]:45s} {r['delta']*100:>+7.4f} {r['fold_change']:>8.2f} {ffc_str:>9s}")

# ---------- 3b. Growth-normalisation check ----------
print("\n" + "=" * 90)
print("3b. GROWTH-NORMALISATION CHECK (flux FC divided by mu_HIGH/mu_LOW)")
print("=" * 90)
print(f"mu_LOW = {MU_LOW} h^-1   mu_HIGH = {MU_HIGH} h^-1   ratio = {MU_RATIO:.4f}")

ns_norm = df_both[df_both['flux_classification'] == 'Below threshold']['flux_fc_norm'].dropna()
ns_raw  = df_both[df_both['flux_classification'] == 'Below threshold']['flux_fold_change'].dropna()
if len(ns_raw) > 0:
    print(f"Bulk ('Below threshold') raw flux FC median        : {ns_raw.median():.3f}")
    print(f"Bulk ('Below threshold') normalised flux FC median : {ns_norm.median():.3f}  (should be ~1.0)")

amt = protein_merged[protein_merged['definition'].str.contains(
    'minomethyltransferase', case=False, na=False)]
if len(amt) > 0:
    print("\nAminomethyltransferase check (expected to enter 'Both' under symmetric normalised FC):")
    for _, r in amt.iterrows():
        ffcn = r['flux_fc_norm']
        ffcn_str = f"{ffcn:.3f}" if pd.notna(ffcn) else "—"
        print(f"  {r['bsu']:10s} {str(r['label'])[:40]:40s} "
              f"delta={r['delta']*100:+.4f}%  raw_flux_FC={r['flux_fold_change']:.3f}  "
              f"norm_flux_FC={ffcn_str}  ->  {r['flux_classification']}")

# ---------- 4. Top flux movers ----------
print("\n" + "=" * 90)
print("4. TOP FLUX MOVERS")
print("=" * 90)
print("\nTop 15 by flux increase (HIGH/LOW):")
print(f"{'bsu':10s} {'label':40s} {'flux_LOW':>10s} {'flux_HIGH':>10s} {'flux_FC':>9s}")
for _, r in flux_movers.head(15).iterrows():
    print(f"{r['bsu']:10s} {str(r['label'])[:40]:40s} {r['flux_low']:>10.4f} {r['flux_high']:>10.4f} {r['flux_fold_change']:>8.2f}x")

print("\nTop 15 by flux decrease (HIGH/LOW):")
for _, r in flux_movers.tail(15).iterrows():
    print(f"{r['bsu']:10s} {str(r['label'])[:40]:40s} {r['flux_low']:>10.4f} {r['flux_high']:>10.4f} {r['flux_fold_change']:>8.2f}x")

# ---------- 5. Unique to LOW ----------
print("\n" + "=" * 90)
print("5. PROTEINS UNIQUE TO LOW CONDITION")
print("=" * 90)
if len(uniq_low) == 0:
    print("(none)")
else:
    print(f"{'bsu':10s} {'label':50s} {'fraction_LOW %':>15s}")
    for _, r in uniq_low.iterrows():
        print(f"{r['bsu']:10s} {str(r['label'])[:50]:50s} {r['fraction_low']*100:>14.4f}")

# ---------- 6. Unique to HIGH ----------
print("\n" + "=" * 90)
print("6. PROTEINS UNIQUE TO HIGH CONDITION")
print("=" * 90)
if len(uniq_high) == 0:
    print("(none)")
else:
    print(f"{'bsu':10s} {'label':50s} {'fraction_HIGH %':>15s}")
    for _, r in uniq_high.iterrows():
        print(f"{r['bsu']:10s} {str(r['label'])[:50]:50s} {r['fraction_high']*100:>14.4f}")

# ---------- 7. Pathway breakdown from KEGG annotation ----------
print("\n" + "=" * 90)
print("7. PATHWAYS WITH FLUX-CLASSIFIED PROTEINS (from KEGG annotation)")
print("=" * 90)

SIGNIFICANT_CLASSES = ['Both', 'Flux Fold Change Only', 'Δ Proteome Only']

rows = []
for _, r in df_both.iterrows():
    if r['flux_classification'] not in SIGNIFICANT_CLASSES:
        continue
    for pid, pname in bsu_to_pathways.get(r['bsu'], []):
        rows.append({
            'pathway_id':          pid,
            'pathway_name':        pname,
            'bsu':                 r['bsu'],
            'label':               r['label'],
            'delta':               r['delta'],
            'prot_FC':             r['fold_change'],
            'flux_FC':             r['flux_fold_change'],
            'flux_classification': r['flux_classification'],
        })

pathway_prot = pd.DataFrame(rows)
pathway_prot_csv = os.path.join(output_folder, "summary_pathway_proteins.csv")
if len(pathway_prot) > 0:
    pathway_prot.sort_values(['pathway_name', 'delta'], ascending=[True, False]).to_csv(pathway_prot_csv, index=False)
    print(f"✅ Saved: {pathway_prot_csv} ({len(pathway_prot)} rows)")
else:
    print("No classified proteins with KEGG pathway annotation.")

if len(pathway_prot) > 0:
    pathway_order = (pathway_prot
                     .groupby('pathway_name')['delta']
                     .apply(lambda s: s.abs().sum())
                     .sort_values(ascending=False)
                     .index)

    for pathway in pathway_order:
        sub = pathway_prot[pathway_prot['pathway_name'] == pathway]
        n      = len(sub)
        n_both = (sub['flux_classification'] == 'Both').sum()
        n_flux = (sub['flux_classification'] == 'Flux Fold Change Only').sum()
        n_dp   = (sub['flux_classification'] == 'Δ Proteome Only').sum()
        print(f"\n--- {pathway} "
              f"({n} proteins: {n_both} Both, {n_flux} Flux FC only, {n_dp} Δ Proteome only) ---")
        for _, r in sub.sort_values('delta', ascending=False).iterrows():
            ffc = r['flux_FC']
            if pd.isna(ffc):
                ffc_str = '—'
            elif ffc == np.inf:
                ffc_str = '∞'
            else:
                ffc_str = f'{ffc:.2f}x'
            print(f"  {r['bsu']:10s} {str(r['label'])[:45]:45s} "
                  f"Δ%={r['delta']*100:>+7.4f}  "
                  f"prot_FC={r['prot_FC']:>6.2f}  "
                  f"flux_FC={ffc_str:>8s}  "
                  f"[{r['flux_classification']}]")

print("\n" + "#" * 90)
print("# END OF REPORT")
print("#" * 90)

# ---------- restore stdout and close report ----------
sys.stdout = sys.__stdout__
report_fh.close()
print(f"✅ Saved: {report_path}")


# ============================================
# 4. FIGURE 1 — PATHWAY LEVEL
# ============================================
def create_pathway_fraction_figure(merged, output_path):
    significant_pathways = merged[merged['significant']].copy()
    significant_pathways = significant_pathways.sort_values('delta', ascending=False)
    top_up   = significant_pathways[significant_pathways['delta'] > 0].head(15)
    top_down = significant_pathways[significant_pathways['delta'] < 0].tail(15)
    plot_data = pd.concat([top_up, top_down])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18, 9))

    ns_mask    = merged['classification'] == 'Below threshold'
    fc_mask    = merged['classification'] == 'FC Only'
    delta_mask = merged['classification'] == 'Δ Proteome Only'
    both_mask  = merged['classification'] == 'Both'

    ax1.scatter(merged.loc[ns_mask, 'fraction_low']*100, merged.loc[ns_mask, 'fraction_high']*100,
                alpha=0.4, s=80, c='#bdc3c7', edgecolors='white', linewidth=0.5, label='Below threshold')
    ax1.scatter(merged.loc[fc_mask, 'fraction_low']*100, merged.loc[fc_mask, 'fraction_high']*100,
                alpha=0.7, s=120, c='#f39c12', edgecolors='black', linewidth=0.5,
                label='FC Only', zorder=3)
    ax1.scatter(merged.loc[delta_mask, 'fraction_low']*100, merged.loc[delta_mask, 'fraction_high']*100,
                alpha=0.7, s=120, c='#3498db', edgecolors='black', linewidth=0.5,
                label='Δ Proteome Only', zorder=3)
    ax1.scatter(merged.loc[both_mask, 'fraction_low']*100, merged.loc[both_mask, 'fraction_high']*100,
                alpha=0.9, s=180, c='#e74c3c', edgecolors='black', linewidth=1,
                label='Both', zorder=5)
    max_val = max(merged['fraction_low'].max(), merged['fraction_high'].max()) * 100
    ax1.plot([0, max_val], [0, max_val], 'k--', linewidth=1.5, label='No Change', alpha=0.7)

    examples = {'Both': None, 'FC Only': None, 'Δ Proteome Only': None}
    for classification in examples.keys():
        class_data = merged[merged['classification'] == classification]
        if len(class_data) > 0:
            if classification == 'Both':
                preferred = ['Lipoic acid metabolism', 'Lipoid acid metabolism', 'Pyruvate metabolism']
                for pref in preferred:
                    match = class_data[class_data['pathway_name'].str.contains(pref, case=False, na=False)]
                    if len(match) > 0:
                        examples[classification] = match.iloc[0]; break
                if examples[classification] is None:
                    examples[classification] = class_data.iloc[0]
            elif classification == 'FC Only':
                preferred = ['Bacterial secretion system']
                for pref in preferred:
                    match = class_data[class_data['pathway_name'].str.contains(pref, case=False, na=False)]
                    if len(match) > 0:
                        examples[classification] = match.iloc[0]; break
                if examples[classification] is None:
                    examples[classification] = class_data.iloc[0]
            else:
                preferred = ['Ribosome', 'Biosynthesis of amino acids', 'Glycolysis']
                for pref in preferred:
                    match = class_data[class_data['pathway_name'].str.contains(pref, case=False, na=False)]
                    if len(match) > 0:
                        examples[classification] = match.iloc[0]; break
                if examples[classification] is None:
                    examples[classification] = class_data.iloc[0]

    for classification, row in examples.items():
        if row is not None:
            color_map = {'Both': '#e74c3c', 'FC Only': '#f39c12', 'Δ Proteome Only': '#3498db'}
            x_pos = row['fraction_low'] * 100
            y_pos = row['fraction_high'] * 100
            pathway_name = row['pathway_name']
            if 'Lipoic' in pathway_name or 'Lipoid' in pathway_name:
                xytext_offset = (15, 20); ha='left'; va='bottom'
            elif 'Biosynthesis of amino acids' in pathway_name:
                xytext_offset = (-150, 10); ha='right'; va='bottom'
            elif 'Bacterial secretion' in pathway_name:
                xytext_offset = (5, 5); ha='left'; va='bottom'
            else:
                xytext_offset = (5, 5); ha='left'; va='bottom'
            ax1.annotate(pathway_name[:30],
                xy=(x_pos, y_pos), xytext=xytext_offset, textcoords='offset points',
                fontsize=11, fontweight='bold', color=color_map[classification],
                ha=ha, va=va,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                          edgecolor=color_map[classification], alpha=0.9, linewidth=1.5),
                arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0.3',
                                color=color_map[classification], lw=1.5, shrinkA=0, shrinkB=3))

    ax1.set_xlabel('Proteome Fraction at 0.001 mmol/gDCW (%)', fontsize=16, fontweight='bold')
    ax1.set_ylabel('Proteome Fraction at 0.01 mmol/gDCW (%)', fontsize=16, fontweight='bold')
    ax1.legend(handles=[
        Patch(facecolor='#e74c3c', label='Both', alpha=0.9),
        Patch(facecolor='#3498db', label='Δ Proteome Only', alpha=0.7),
        Patch(facecolor='#f39c12', label='FC Only', alpha=0.7),
        Patch(facecolor='#bdc3c7', label='Below threshold', alpha=0.4),
        Line2D([0], [0], color='black', linestyle='--', linewidth=1.5, label='No Change')
    ], loc='upper left', fontsize=12, framealpha=0.9)
    ax1.grid(True, alpha=0.3)
    ax1.set_aspect('equal', adjustable='box')

    colors = []
    for _, row in plot_data.iterrows():
        if   row['classification'] == 'Both':            colors.append('#e74c3c')
        elif row['classification'] == 'Δ Proteome Only': colors.append('#3498db')
        elif row['classification'] == 'FC Only':colors.append('#f39c12')
    y_pos = np.arange(len(plot_data))
    bars = ax2.barh(y_pos, plot_data['delta'] * 100, color=colors,
                    edgecolor='black', linewidth=0.5, height=0.7)
    for bar, (_, data) in zip(bars, plot_data.iterrows()):
        delta_pct = data['delta'] * 100
        fc = data['fold_change'] if data['fold_change'] != np.inf else '∞'
        label = f'{fc:.2f}x' if isinstance(fc, float) else '∞'
        if delta_pct > 0:
            ax2.text(bar.get_width() + 0.02, bar.get_y() + bar.get_height()/2,
                     label, va='center', fontsize=11, fontweight='bold')
        else:
            ax2.text(bar.get_width() - 0.02, bar.get_y() + bar.get_height()/2,
                     label, va='center', ha='right', fontsize=11, fontweight='bold')
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([n[:40] + ('...' if len(n)>40 else '') for n in plot_data['pathway_name']],
                        fontsize=11)
    ax2.axvline(0, color='black', linewidth=1.5)
    ax2.set_xlabel('Change in Proteome Fraction (%)', fontsize=16, fontweight='bold')
    ax2.grid(True, alpha=0.3, axis='x')
    ax2.axvline( DELTA_THRESHOLD * 100, color='gray', linestyle='--', alpha=0.7, linewidth=1.5)
    ax2.axvline(-DELTA_THRESHOLD * 100, color='gray', linestyle='--', alpha=0.7, linewidth=1.5)
    ax2.set_xlim(plot_data['delta'].min()*100*1.3, plot_data['delta'].max()*100*1.3)
    ax2.legend(handles=[
        Patch(facecolor='#e74c3c', label='Both'),
        Patch(facecolor='#3498db', label='Δ Proteome Only'),
        Patch(facecolor='#f39c12', label='FC Only'),
        Line2D([0], [0], color='gray', linestyle='--', linewidth=1.5,
               label=f'Threshold (±{DELTA_THRESHOLD*100:.1f}%)')
    ], loc='upper right', fontsize=12, framealpha=0.9)

    plt.tight_layout()
    fig.text(0.02, 0.98, 'A', fontsize=18, fontweight='bold', va='top', ha='left')
    fig.text(0.47, 0.98, 'B', fontsize=18, fontweight='bold', va='top', ha='left')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"\n✅ Figure 1 (Pathway-level) saved: {output_path}")


# ============================================
# 5. FIGURE 2 — PROTEIN LEVEL
# ============================================
def create_protein_fraction_figure(protein_merged, output_path):
    df = protein_merged.copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18, 9))

    # ---------- Panel A: ONLY proteins with flux in BOTH conditions ----------
    df_plot = df[df['flux_in_both']].copy()

    draw_order = ['Below threshold', 'Flux Fold Change Only',
                  'Δ Proteome Only', 'Both']
    size_map   = {'Below threshold': 80, 'Flux Fold Change Only': 120,
                  'Δ Proteome Only': 120, 'Both': 180}
    alpha_map  = {'Below threshold': 0.5, 'Flux Fold Change Only': 0.7,
                  'Δ Proteome Only': 0.7, 'Both': 0.9}
    edge_map   = {'Below threshold': 'white', 'Flux Fold Change Only': 'black',
                  'Δ Proteome Only': 'black', 'Both': 'black'}
    zorder_map = {'Below threshold': 2, 'Flux Fold Change Only': 3,
                  'Δ Proteome Only': 4, 'Both': 5}

    for cat in draw_order:
        m = df_plot['flux_classification'] == cat
        if not m.any():
            continue
        ax1.scatter(df_plot.loc[m, 'fraction_low']*100,
                    df_plot.loc[m, 'fraction_high']*100,
                    alpha=alpha_map[cat], s=size_map[cat],
                    c=FLUX_COLOR[cat],
                    edgecolors=edge_map[cat], linewidth=0.5,
                    label=cat, zorder=zorder_map[cat])

    if len(df_plot) > 0:
        max_val = max(df_plot['fraction_low'].max(), df_plot['fraction_high'].max()) * 100
    else:
        max_val = 1.0
    ax1.plot([0, max_val], [0, max_val], 'k--', linewidth=1.5, label='No Change', alpha=0.7)

    examples = {'Both': None, 'Flux Fold Change Only': None, 'Δ Proteome Only': None}
    for cat in examples.keys():
        sub = df_plot[df_plot['flux_classification'] == cat].copy()
        if len(sub) > 0:
            sub['abs_delta'] = sub['delta'].abs()
            sub = sub.sort_values('abs_delta', ascending=False)
            examples[cat] = sub.iloc[0]

    OFFSETS = {
        'Both':                  (5, 5),
        'Flux Fold Change Only': (80, 30),
        'Δ Proteome Only':       (60, 10),
    }

    for cat, row in examples.items():
        if row is None:
            continue
        x_pos = row['fraction_low'] * 100
        y_pos = row['fraction_high'] * 100
        protein_name = str(row['label'])
        if len(protein_name) > 30:
            protein_name = protein_name[:27] + '...'

        xytext_offset = OFFSETS[cat]
        ha = 'left' if xytext_offset[0] >= 0 else 'right'
        va = 'bottom' if xytext_offset[1] >= 0 else 'top'

        ax1.annotate(protein_name,
            xy=(x_pos, y_pos), xytext=xytext_offset, textcoords='offset points',
            fontsize=11, fontweight='bold', color=FLUX_COLOR[cat],
            ha=ha, va=va,
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                      edgecolor=FLUX_COLOR[cat], alpha=0.9, linewidth=1.5),
            arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0.2',
                            color=FLUX_COLOR[cat], lw=1.5, shrinkA=0, shrinkB=3))

    ax1.set_xlabel('Proteome Fraction at 0.001 mmol/gDCW (%)', fontsize=16, fontweight='bold')
    ax1.set_ylabel('Proteome Fraction at 0.01 mmol/gDCW (%)', fontsize=16, fontweight='bold')
    ax1.legend(handles=[
        Patch(facecolor=FLUX_COLOR['Both'],                  label='Both', alpha=0.9),
        Patch(facecolor=FLUX_COLOR['Δ Proteome Only'],       label='Δ Proteome Only', alpha=0.7),
        Patch(facecolor=FLUX_COLOR['Flux Fold Change Only'], label='Flux Fold Change Only', alpha=0.7),
        Patch(facecolor=FLUX_COLOR['Below threshold'],       label='Below threshold', alpha=0.5),
        Line2D([0], [0], color='black', linestyle='--', linewidth=1.5, label='No Change')
    ], loc='upper left', fontsize=11, framealpha=0.9)
    ax1.grid(True, alpha=0.3)
    ax1.set_aspect('equal', adjustable='box')

    ylo, yhi = ax1.get_ylim()
    ax1.set_ylim(ylo, yhi * 1.05)

    # ---------- Panel B ----------
    df_flux = df[df['flux_in_both']].copy()
    df_flux = df_flux[df_flux['flux_fold_change'].notna()].copy()

    if len(df_flux) == 0:
        ax2.text(0.5, 0.5, "No proteins with flux in both conditions",
                 ha='center', va='center', transform=ax2.transAxes, fontsize=14)
    else:
        df_flux = df_flux.sort_values('delta', ascending=False)
        top_up   = df_flux[df_flux['delta'] > 0].head(15)
        top_down = df_flux[df_flux['delta'] < 0].tail(15)
        plot_data = pd.concat([top_up, top_down]).drop_duplicates(subset=['bsu'])

        colors = [FLUX_COLOR.get(c, '#bdc3c7') for c in plot_data['flux_classification']]

        y_pos = np.arange(len(plot_data))
        bars = ax2.barh(y_pos, plot_data['delta'] * 100, color=colors,
                        edgecolor='black', linewidth=0.5, height=0.7)

        for bar, (_, data) in zip(bars, plot_data.iterrows()):
            dpct = data['delta'] * 100
            ffc = data['flux_fold_change']
            if pd.isna(ffc):     label = 'ns'
            elif ffc == np.inf:  label = '∞'
            elif ffc == 0:       label = '0x'
            else:                label = f'{ffc:.2f}x'
            if dpct > 0:
                ax2.text(bar.get_width() + 0.02, bar.get_y() + bar.get_height()/2,
                         label, va='center', ha='left', fontsize=11, fontweight='bold')
            else:
                ax2.text(bar.get_width() - 0.02, bar.get_y() + bar.get_height()/2,
                         label, va='center', ha='right', fontsize=11, fontweight='bold')

        labels = [n[:40] + ('...' if len(n)>40 else '') for n in plot_data['label']]
        ax2.set_yticks(y_pos)
        ax2.set_yticklabels(labels, fontsize=11)
        ax2.axvline(0, color='black', linewidth=1.5)
        ax2.axvline( DELTA_THRESHOLD * 100, color='gray', linestyle='--', alpha=0.7, linewidth=1.5)
        ax2.axvline(-DELTA_THRESHOLD * 100, color='gray', linestyle='--', alpha=0.7, linewidth=1.5)

        xmin, xmax = plot_data['delta'].min()*100, plot_data['delta'].max()*100
        if xmin == xmax:
            xmin -= 0.1; xmax += 0.1
        pad = max(0.5, (xmax - xmin) * 0.3)
        ax2.set_xlim(xmin - pad, xmax + pad)

    ax2.set_xlabel('Change in Proteome Fraction (%)', fontsize=16, fontweight='bold')
    ax2.grid(True, alpha=0.3, axis='x')

    ax2.legend(handles=[
        Patch(facecolor=FLUX_COLOR['Both'],                  label='Both'),
        Patch(facecolor=FLUX_COLOR['Δ Proteome Only'],       label='Δ Proteome Only'),
        Patch(facecolor=FLUX_COLOR['Flux Fold Change Only'], label='Flux Fold Change Only'),
        Patch(facecolor=FLUX_COLOR['Below threshold'],       label='Below threshold'),
        Line2D([0], [0], color='gray', linestyle='--', linewidth=1.5,
               label=f'Δ threshold (±{DELTA_THRESHOLD*100:.1f}%)')
    ], loc='upper right', fontsize=11, framealpha=0.9, bbox_to_anchor=(1.0, 1.0))

    plt.tight_layout()
    fig.text(0.02, 0.98, 'A', fontsize=18, fontweight='bold', va='top', ha='left')
    fig.text(0.47, 0.98, 'B', fontsize=18, fontweight='bold', va='top', ha='left')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"\n✅ Figure 2 (Protein-level, flux-classified) saved: {output_path}")


# ============================================
# 6. FIGURE 3 — VOLCANO
# ============================================
def create_protein_volcano_figure(protein_merged, output_path):
    df = protein_merged.copy()
    df = df[df['flux_in_both']].copy()
    df = df[df['log2_flux_fc_norm'].notna()].copy()

    if len(df) == 0:
        print("⚠️  Fig 3 skipped: no proteins with flux in both conditions")
        return

    fig, ax = plt.subplots(figsize=(16, 14))
    categories = {
        'Below threshold':       FLUX_COLOR['Below threshold'],
        'Flux Fold Change Only': FLUX_COLOR['Flux Fold Change Only'],
        'Δ Proteome Only':       FLUX_COLOR['Δ Proteome Only'],
        'Both':                  FLUX_COLOR['Both'],
    }
    for category, color in categories.items():
        mask = df['flux_classification'] == category
        data = df[mask]
        if len(data) > 0:
            ax.scatter(data['log2_flux_fc_norm'], data['delta']*100,
                       c=color, label=category, s=120, alpha=0.7,
                       edgecolors='white', linewidth=0.5)

    ax.axvline(np.log2(FC_THRESHOLD), color='gray', linestyle='--', linewidth=1.5, alpha=0.7)
    ax.axvline(-np.log2(FC_THRESHOLD), color='gray', linestyle='--', linewidth=1.5, alpha=0.7)
    ax.axhline( DELTA_THRESHOLD*100, color='gray', linestyle='--', linewidth=1.5, alpha=0.7)
    ax.axhline(-DELTA_THRESHOLD*100, color='gray', linestyle='--', linewidth=1.5, alpha=0.7)

    both_genes = df[df['flux_classification'] == 'Both'].copy()
    placed = []
    for _, r in both_genes.iterrows():
        x, y = r['log2_flux_fc_norm'], r['delta'] * 100
        name = str(r['label'])
        if len(name) > 32:
            name = name[:29] + '...'
        lx, ly = x + 0.15, y + 0.1
        for (px, py) in placed:
            if abs(lx - px) < 0.3 and abs(ly - py) < 0.3:
                lx += 0.2; ly += 0.2
        placed.append((lx, ly))
        ax.annotate(name, xy=(x, y), xytext=(lx, ly),
                    fontsize=11, fontweight='bold', color='black',
                    ha='left', va='center',
                    bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                              edgecolor=FLUX_COLOR['Both'], alpha=0.95, linewidth=1.2),
                    arrowprops=dict(arrowstyle='->', color=FLUX_COLOR['Both'],
                                    lw=1.2, shrinkA=0, shrinkB=3))

    ax.set_xlabel('log$_2$ growth-normalised flux fold change (0.01 / 0.001)', fontsize=18, fontweight='bold')
    ax.set_ylabel('Δ Proteome Fraction (%)', fontsize=18, fontweight='bold')

    ax.legend(handles=[
        Patch(facecolor=FLUX_COLOR['Both'],                  label='Both', alpha=0.7),
        Patch(facecolor=FLUX_COLOR['Δ Proteome Only'],       label='Δ Proteome Only', alpha=0.7),
        Patch(facecolor=FLUX_COLOR['Flux Fold Change Only'], label='Flux Fold Change Only', alpha=0.7),
        Patch(facecolor=FLUX_COLOR['Below threshold'],       label='Below threshold', alpha=0.5),
        Line2D([0], [0], color='gray', linestyle='--', linewidth=1.5,
               label=f'Thresholds (log$_2$FC={np.log2(FC_THRESHOLD):.2f}, Δ={DELTA_THRESHOLD*100:.1f}%)')
    ], loc='upper right', fontsize=13, framealpha=0.9)

    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"\n✅ Figure 3 (Flux volcano) saved: {output_path}")


# ============================================
# 7. EXECUTION
# ============================================
if __name__ == "__main__":
    fig1_path = os.path.join(thesis_figures_folder, "Fig1_Pathway_Proteome_Changes.png")
    create_pathway_fraction_figure(merged, fig1_path)

    fig2_path = os.path.join(thesis_figures_folder, "Fig2_Protein_Flux_Changes.png")
    create_protein_fraction_figure(protein_merged, fig2_path)

    fig3_path = os.path.join(thesis_figures_folder, "Fig3_Protein_Flux_Volcano.png")
    create_protein_volcano_figure(protein_merged, fig3_path)

    print("\n✅ All three figures have been generated successfully!")
    print(f"\nOutputs saved to: {output_folder}")