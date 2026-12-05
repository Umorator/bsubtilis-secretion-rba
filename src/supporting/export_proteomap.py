# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

#!/usr/bin/env python3
"""
Proteomap builder for Bacillus subtilis RBA simulations.
Maps BSU locus tags -> KEGG pathways -> interactive treemap.
"""

import os
import time
import re
import pandas as pd
from bioservices import KEGG
import plotly.express as px

# ── CONFIG ──────────────────────────────────────────────────────────
CSV_PATH = _rp(r"data\M_Subtilisin_BestSupp_ASN_POI0.01\outputs\proteome_predicted.csv")
# Output files (saved next to the input CSV by default)
OUT_DIR = os.path.dirname(CSV_PATH)
OUT_CSV = os.path.join(OUT_DIR, "proteome_kegg_mapped.csv")
OUT_HTML = os.path.join(OUT_DIR, "proteomap.html")
OUT_PNG = os.path.join(OUT_DIR, "proteomap.png")

# KEGG organism code for B. subtilis 168
ORG = "bsu"

# Delay between KEGG calls (seconds) — be polite to the server
DELAY = 0.4

# ── 1. READ YOUR RBA CSV ────────────────────────────────────────────
def load_rba_data(path):
    """
    Your file looks tab-separated with quotes.
    We strip quotes, split on whitespace/tabs, and keep only BSU rows.
    """
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip().strip('"')
            if not line:
                continue
            # Split on any whitespace or tab
            parts = re.split(r'\s+', line)
            if len(parts) != 2:
                continue
            gene, val = parts[0], parts[1]
            # Skip non-gene rows (e.g. "average_protein")
            if not gene.startswith("BSU"):
                continue
            try:
                val = float(val)
            except ValueError:
                continue
            rows.append({"bsu": gene, "value": val})
    return pd.DataFrame(rows)

# ── 2. QUERY KEGG VIA BIOSERVICES ───────────────────────────────────
def fetch_kegg_annotations(df, org=ORG):
    """
    For each BSU gene, query KEGG and extract:
      - gene name
      - KO (orthology)
      - pathway IDs & names
    Returns a long-format DataFrame (one row per gene-pathway pair).
    """
    k = KEGG()
    records = []

    print(f"Querying KEGG for {len(df)} genes (organism: {org}) ...")
    print("This may take a few minutes (~0.4 s per gene).")

    for idx, row in df.iterrows():
        bsu = row["bsu"]
        value = row["value"]
        kegg_id = f"{org}:{bsu}"

        try:
            entry = k.get(kegg_id)
            if not entry or entry.startswith("Error"):
                print(f"  [!] Not found in KEGG: {bsu}")
                continue

            # Parse the flat file
            name = None
            definition = None
            ko = None
            pathways = []

            current_section = None
            for line in entry.splitlines():
                section = line[:12].strip()
                if section:
                    current_section = section

                if current_section == "NAME" and name is None:
                    name = line[12:].strip().split(",")[0]  # take first synonym
                if current_section == "DEFINITION" and definition is None:
                    definition = line[12:].strip()
                if current_section == "ORTHOLOGY":
                    # Format: "K02825  some description"
                    ortho = line[12:].strip()
                    if ortho:
                        ko = ortho.split()[0]
                if current_section == "PATHWAY":
                    pw = line[12:].strip()
                    if pw:
                        pathways.append(pw)

            # If no pathway assigned, still keep the gene with "Unclassified"
            if not pathways:
                pathways = ["Unclassified  Unclassified"]

            for pw in pathways:
                # Split "bsu03010  Ribosome" into id and name
                if "  " in pw:
                    pw_id, pw_name = pw.split("  ", 1)
                else:
                    pw_id, pw_name = pw, pw

                # Build hierarchy for treemap:
                # Level 1 = pathway, Level 2 = KO, Level 3 = gene
                records.append({
                    "bsu": bsu,
                    "value": value,
                    "gene_name": name or bsu,
                    "definition": definition or "",
                    "ko": ko or "No_KO",
                    "pathway_id": pw_id,
                    "pathway_name": pw_name,
                    "pathway_level1": pw_name.split()[0] if pw_name else "Other",  # rough category
                })

            print(f"  [OK] {bsu}: {len(pathways)} pathway(s), KO={ko}")

        except Exception as e:
            print(f"  [X] Error on {bsu}: {e}")

        time.sleep(DELAY)

    return pd.DataFrame(records)

# ── 3. AGGREGATE VALUES (one gene can belong to multiple pathways) ──
def aggregate_for_treemap(mapped_df):
    """
    For proteomap visualization, we need one row per hierarchical leaf.
    If a gene appears in multiple pathways, its value is duplicated
    (standard for proteomaps — each pathway shows its contribution).
    """
    # Optional: normalize to fraction of total proteome
    total = mapped_df["value"].sum()
    mapped_df["fraction"] = mapped_df["value"] / total
    mapped_df["percent"] = mapped_df["fraction"] * 100
    return mapped_df

# ── 4. BUILD INTERACTIVE TREEMAP ────────────────────────────────────
def build_treemap(df, out_html, out_png):
    """
    Creates a plotly treemap:
      - Size = RBA predicted value (or fraction)
      - Color = pathway
      - Hierarchy: pathway -> KO -> gene
    """
    # Use log10(value) for color scale if values span many orders of magnitude
    df["log_value"] = df["value"].apply(lambda x: max(1e-12, x))
    df["log_value"] = df["log_value"].apply(lambda x: x if x > 0 else 1e-12)

    fig = px.treemap(
        df,
        path=[px.Constant("B. subtilis Proteome"), "pathway_name", "ko", "gene_name"],
        values="value",
        color="log_value",
        color_continuous_scale="RdBu_r",  # or "Viridis", "Plasma"
        hover_data=["bsu", "definition", "percent"],
        title="B. subtilis Proteomap (RBA predicted abundances)",
    )

    fig.update_traces(
        textinfo="label+value",
        textfont_size=12,
        hovertemplate=(
            "<b>%{label}</b><br>"
            "BSU: %{customdata[0]}<br>"
            "Definition: %{customdata[1]}<br>"
            "Value: %{value:.2e}<br>"
            "Fraction: %{customdata[2]:.4f}%<br>"
            "<extra></extra>"
        )
    )

    fig.update_layout(
        margin=dict(t=50, l=25, r=25, b=25),
        coloraxis_colorbar=dict(title="Abundance (log scale)"),
    )

    fig.write_html(out_html)
    print(f"\n[✓] Interactive proteomap saved to:\n    {out_html}")

    # Static PNG (requires kaleido: pip install kaleido)
    try:
        fig.write_image(out_png, width=1600, height=1200, scale=2)
        print(f"[✓] Static PNG saved to:\n    {out_png}")
    except Exception as e:
        print(f"[!] Could not save PNG (install kaleido? pip install kaleido): {e}")

    return fig

# ── MAIN ────────────────────────────────────────────────────────────
if __name__ == "__main__":
    # 1. Load
    print("=" * 60)
    print("STEP 1: Loading RBA predicted proteome")
    print("=" * 60)
    rba_df = load_rba_data(CSV_PATH)
    print(f"Loaded {len(rba_df)} gene entries.\n")

    # 2. Query KEGG
    print("=" * 60)
    print("STEP 2: Querying KEGG via bioservices")
    print("=" * 60)
    mapped_df = fetch_kegg_annotations(rba_df)

    if mapped_df.empty:
        print("\n[!] No KEGG annotations found. Check your internet or gene IDs.")
        exit(1)

    # 3. Aggregate / normalize
    print("\n" + "=" * 60)
    print("STEP 3: Aggregating values")
    print("=" * 60)
    mapped_df = aggregate_for_treemap(mapped_df)
    print(f"Total mapped rows: {len(mapped_df)} (genes may map to multiple pathways)")

    # 4. Save CSV
    mapped_df.to_csv(OUT_CSV, index=False)
    print(f"[✓] Mapped data saved to:\n    {OUT_CSV}")

    # 5. Build treemap
    print("\n" + "=" * 60)
    print("STEP 4: Building proteomap treemap")
    print("=" * 60)
    fig = build_treemap(mapped_df, OUT_HTML, OUT_PNG)

    print("\n" + "=" * 60)
    print("DONE! Open the HTML file in your browser to explore.")
    print("=" * 60)