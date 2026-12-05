# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Re-check lipoate-related genes using the corrected BSU locus tags.

Correct tags (SubtiWiki, B. subtilis 168):
  lipA  BSU_32330   lipoyl synthase
  lipM  BSU_24530   octanoyltransferase
  lipL  BSU_37640   lipoyl:protein ligase / amidotransferase
"""
import pandas as pd
import numpy as np

low_path  = _rp(r"data\M_Subtilisin_BestSupp_ASN_POI0.001\outputs\proteome_kegg_mapped_with_flux.csv")
high_path = _rp(r"data\M_Subtilisin_BestSupp_ASN_POI0.01\outputs\proteome_kegg_mapped_with_flux.csv")

low  = pd.read_csv(low_path)
high = pd.read_csv(high_path)
for df in (low, high):
    df['definition'] = df['definition'].fillna('')
    df['gene_name']  = df['gene_name'].fillna('')

def collapse_bsu(df):
    return df.groupby(['bsu']).agg({
        'gene_name':  'first',
        'definition': 'first',
        'fraction':   'sum',
    }).reset_index()

low_p  = collapse_bsu(low).rename(columns={'fraction': 'fraction_low'})
high_p = collapse_bsu(high).rename(columns={'fraction': 'fraction_high'})
merged = pd.merge(low_p, high_p, on=['bsu', 'gene_name', 'definition'], how='outer').fillna(0)
merged['delta'] = merged['fraction_high'] - merged['fraction_low']
merged['fold_change'] = np.where(merged['fraction_low'] > 1e-10,
                                 merged['fraction_high'] / merged['fraction_low'],
                                 np.inf)

# Normalise BSU tags so we can compare with or without underscore
merged['bsu_norm'] = merged['bsu'].str.replace('_', '', regex=False)

LIPOATE_GENES = {
    "BSU32330": ("lipA", "lipoyl synthase (radical SAM, sulfur insertion)"),
    "BSU24530": ("lipM", "octanoyltransferase (octanoyl -> GcvH)"),
    "BSU37640": ("lipL", "lipoyl:protein ligase / amidotransferase (lipoyl-GcvH -> E2)"),
    # consumers, for comparison
    "BSU14600": ("pdhC / E2", "PDH E2"),
    "BSU14610": ("pdhD / E3", "PDH + ODH E3"),
    "BSU24060": ("bkdD / E3", "BCKDH E3"),
    "BSU24570": ("gcvT", "aminomethyltransferase T-protein"),
    # glycine cleavage scaffold / other components
    "BSU24540": ("gcvL / lpd", "glycine cleavage L-protein"),
    "BSU24550": ("gcvP", "glycine cleavage P-protein"),
    "BSU24560": ("gcvH", "glycine cleavage H-protein (lipoyl scaffold)"),
}

present_norm = set(merged['bsu_norm'])

print("=" * 100)
print("LIPOATE-RELATED GENES, CORRECTED BSU TAGS")
print("=" * 100)
print(f"{'bsu':10s} {'gene':12s} {'present':>8s} {'low%':>10s} {'high%':>10s} {'delta%':>10s} {'fold':>8s}")
print("-" * 100)

for bsu, (gene, role) in LIPOATE_GENES.items():
    if bsu in present_norm:
        r = merged[merged['bsu_norm'] == bsu].iloc[0]
        fc = r['fold_change']
        fc_str = f"{fc:.3f}" if np.isfinite(fc) else "inf"
        print(f"{bsu:10s} {gene:12s} {'YES':>8s} "
              f"{r['fraction_low']*100:>10.5f} {r['fraction_high']*100:>10.5f} "
              f"{r['delta']*100:>+10.5f} {fc_str:>8s}")
    else:
        print(f"{bsu:10s} {gene:12s} {'no':>8s} {'—':>10s} {'—':>10s} {'—':>10s} {'—':>8s}")

# Details for present entries
print("\n" + "=" * 100)
print("DETAILS")
print("=" * 100)
for bsu, (gene, role) in LIPOATE_GENES.items():
    if bsu in present_norm:
        r = merged[merged['bsu_norm'] == bsu].iloc[0]
        print(f"\n{bsu}  ({gene})  —  {role}")
        print(f"  bsu in file : {r['bsu']}")
        print(f"  gene_name   : {r['gene_name']}")
        print(f"  definition  : {r['definition']}")
        print(f"  low  %      : {r['fraction_low']*100:.5f}")
        print(f"  high %      : {r['fraction_high']*100:.5f}")
        print(f"  delta       : {r['delta']*100:+.5f} pp")
        print(f"  fold change : {r['fold_change']:.3f}")

# Also dump any BSU in the relevant genomic ranges
for prefix, label in [("BSU323", "lipA region"),
                      ("BSU245", "glycine cleavage / lipM region"),
                      ("BSU376", "lipL region")]:
    print("\n" + "=" * 100)
    print(f"ALL PROTEINS IN {prefix}xx RANGE  ({label})")
    print("=" * 100)
    region = merged[merged['bsu_norm'].str.startswith(prefix, na=False)].sort_values('bsu_norm')
    if len(region) == 0:
        print("(none)")
    else:
        for _, r in region.iterrows():
            print(f"{r['bsu']:10s}  {str(r['gene_name'])[:45]:45s}  "
                  f"Δ%={r['delta']*100:+.5f}  fold={r['fold_change']:.3f}")