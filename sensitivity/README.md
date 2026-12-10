# Chapter 3 — Sensitivity analysis of secretion capacity and secretion ATP cost

Robustness check for the two load-bearing RBA parameters of Chapter 3:

| Parameter | Where it lives | Nominal | Swept values |
|---|---|---|---|
| Secretion capacity `secretion_efficiency_CM` (aa/h) | `model/parameters.xml` | 144 000 (40 aa/s) | 72 000 / 144 000 / 216 000 |
| Secretion ATP cost (ATP per residue), `<processingMap id="secretion">` | `model/processes.xml` | **7.0** | 3.5 / 7.0 / 10.5 |

Full 3×3 grid → 9 parameter combinations. The nominal combination
(`cap1x_atp1x`) is **not re-simulated**: the existing Chapter 3 outputs are
ingested instead (`03_ingest_nominal.py`). Only 8 variants need new runs.

> **Nominal ATP cost.** The implemented model uses **7.0 ATP per secreted
> residue**. All scripts and outputs in this directory therefore use 7.0 as
> the nominal value; the ±50 % sweep covers 3.5–10.5 ATP per residue.

## Files

```
sensitivity/
  sweep_config.py        shared paths, grid, constants, AA maps
  01_make_variants.py    builds the 8 patched model copies (no solver needed)
  02_run_sweep.py        runs the T1-T4 task battery on variant(s) (needs rba + Gurobi)
  03_ingest_nominal.py   converts existing Chapter 3 outputs -> nominal variant
  04_analyze_sweep.py    claims battery -> robustness table, tornado, detection freq.
  05_plot_claims_grid.py plots the per-claim robustness grid
  bsu_pathway_map.csv    static BSU -> gene/pathway annotation
  results/               analysis outputs
```

All paths resolve relative to the repository root and this folder, so the
pipeline can be run unchanged from any checkout location.

## What is run per variant (mirrors the Chapter 3 scripts exactly)

| Task | Design | Runs | Mirrors |
|---|---|---|---|
| T1 | 4 natural proteins × (NONE + 20 supplements), POI 0.01 | 84 | `src/07_natural_protein_simulations.py` |
| T2 | poly-Lys control × (NONE + 20 supplements), POI 0 | 21 | `src/06_relative_benefit_control.py` |
| T3 | 20 homopolypeptides × (NONE + 20 supplements), POI 0.01 | 420 | `src/02_homopolypeptide_supplementation_sweep.py` |
| T4 | subtilisin + Asn, POI 0.01 (HIGH) and 0.001 (LOW), full outputs | 2 | Inputs to `src/09_pathway_changefold_analysis.py` |

≈ 527 RBA solves per variant, ~4 200 for the whole sweep.

## How to run

Use the repository's `rba_gurobi` Conda environment and an activated Gurobi
license.

From the repository root:

```bash
cd sensitivity

# 1. create the 8 model variants (seconds, no solver)
python 01_make_variants.py

# 2. ingest the existing nominal results (seconds, no solver)
python 03_ingest_nominal.py

# 3. run the sweep — one console per variant if your Gurobi license allows,
#    otherwise sequentially. Each variant is resumable: re-running skips
#    finished rows/runs.
python 02_run_sweep.py --variant cap0.5x_atp0.5x --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap0.5x_atp1x   --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap0.5x_atp1.5x --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap1x_atp0.5x   --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap1x_atp1.5x   --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap1.5x_atp0.5x --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap1.5x_atp1x   --tasks T1,T2,T3,T4
python 02_run_sweep.py --variant cap1.5x_atp1.5x --tasks T1,T2,T3,T4
# (or: python 02_run_sweep.py --variant all)

# 4. analyze (works on partial data — run it any time to check progress)
python 04_analyze_sweep.py
```

Practical tips:

- Time one cheap task first to estimate the total:
  `python 02_run_sweep.py --variant cap1x_atp1.5x --tasks T2` (21 solves),
  then multiply: T2 ≈ 21 solves, the full battery ≈ 527.
- `--tasks T3` alone is the long pole (420 solves/variant).
- `--force` re-runs rows that already have results.
- `--dry-run` prints the plan without solving.

## Outputs (`sensitivity/results/`)

- **`robustness_table.csv`** — the table for the thesis: one row per claim,
  support n/9, and which variants fail it.
- `per_variant_claims.csv` — the full variant × claim boolean matrix.
- **`fig_robustness.png`** — bar chart of claim support (green ≥ 8/9,
  amber ≥ 6/9, red below).
- `tornado_data.csv` + **`fig_tornado.png`** — how much the quantitative
  scalars move (WT growth, Asn benefit, Met relative cost, subtilisin
  growth, E3 Δproteome) across the grid.
- `rank_agreement.csv` — Spearman ρ of each variant's rankings vs nominal
  (T1 per protein, T2, T3 matrix, T3 relative cost).
- `detection_frequency_T4.csv` — per-BSU stability of the T4 classifications
  across variants (in how many variants each protein passes the dual
  threshold / is condition-specific). This is the answer to "gene names can
  change": you report detection frequencies, not single-run lists.

## The claims battery (C1–C11)

C1 Asn best supplement for all 4 natural proteins (T1) · C2 top-5 ⊆
{asn,asp,gln,glu,met} (T1) · C3 top-5 benefit = {N,D,Q,E,M} (T2) · C4
R²(relative cost, phosphate cost) < 0.30 (T3) · C5 Met most expensive,
Trp < Met (T3) · C6 cognate best in ≥ 13/20 (T3) · C7 exception pattern
P/S→gln, D→asn, A/E→{asn,gln} (T3) · C8 E3 (BSU14610) largest |Δ| among
dual-threshold proteins (T4) · C9 PDH E1α/E1β/E2 + Pta + AckA all pass the
dual threshold (T4) · C10 condition-specific proteome sets match the
nominal (Jaccard ≥ 0.5) and pyruvate kinase stays LOW-only (T4) · C11
Epdh/Epta/EackA fluxes increase HIGH vs LOW (T4).

All 11 reproduce exactly on the ingested nominal data.

## Interpreting the results

Use `robustness_table.csv` and `per_variant_claims.csv` to assess claim-level
robustness, `tornado_data.csv` for quantitative changes, and
`detection_frequency_T4.csv` for the stability of protein-level
classifications. The figures in `results/` summarize these outputs.
