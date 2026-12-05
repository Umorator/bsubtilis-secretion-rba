# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

#!/usr/bin/env python3
"""
Prepare proteome data for bionic-vis upload.
Reads your CSV and writes a 2-column TSV: BSU_ID <TAB> abundance
"""

import os
import re
import pandas as pd

INPUT_CSV = _rp(r"data\M_Subtilisin_BestSupp_ASN_POI0.01\outputs\proteome_predicted.csv")
OUT_TSV = os.path.join(os.path.dirname(INPUT_CSV), "proteome_for_bionicvis.tsv")

# ── 1. Read raw file ───────────────────────────────────────────────
rows = []
with open(INPUT_CSV, "r", encoding="utf-8") as f:
    for line in f:
        line = line.strip().strip('"')
        if not line:
            continue
        parts = re.split(r'\s+', line)
        if len(parts) != 2:
            continue
        gene, val = parts[0], parts[1]
        if not gene.startswith("BSU"):
            continue
        try:
            val = float(val)
        except ValueError:
            continue
        if val <= 0:
            continue
        rows.append((gene, val))

df = pd.DataFrame(rows, columns=["id", "value"])

# ── 2. Sum duplicates (bionic-vis requires unique IDs) ────────────
df = df.groupby("id", as_index=False)["value"].sum()

# ── 3. Sort by value descending (optional, nice for inspection) ───
df = df.sort_values("value", ascending=False)

# ── 4. Write TSV ──────────────────────────────────────────────────
# bionic-vis wants NO header, or a header commented out with #
with open(OUT_TSV, "w", encoding="utf-8") as f:
    f.write("# id\tvalue\n")  # commented header
    for _, row in df.iterrows():
        f.write(f"{row['id']}\t{row['value']:.10e}\n")

print(f"[✓] Written {len(df)} entries to:\n    {OUT_TSV}")
print(f"    Total abundance: {df['value'].sum():.4e}")
print(f"    Top 5 entries:")
print(df.head().to_string(index=False))