# Chapter 3 — Sensitivity analysis of secretion capacity and secretion ATP cost

Robustness check for the two load-bearing RBA parameters of Chapter 3:

| Parameter | Where it lives | Nominal | Swept values |
|---|---|---|---|
| Secretion capacity `secretion_efficiency_CM` (aa/h) | `model/parameters.xml` | 144 000 (40 aa/s) | 72 000 / 144 000 / 216 000 |
| Secretion ATP cost (ATP per residue), `<processingMap id="secretion">` | `model/processes.xml` | **7.0** | 3.5 / 7.0 / 10.5 |

Full 3×3 grid → 9 parameter combinations. The nominal combination
(`cap1x_atp1x`) is **not re-simulated**: the existing Chapter 3 outputs are
ingested instead (`03_ingest_nominal.py`). Only 8 variants need new runs.

> **Note on the ATP nominal.** The thesis text states 6 ATP/residue, but the
> model implements 7.0 (all four species in the secretion processing map).
> 7.0 is therefore the nominal here; the ±50 % sweep (3.5–10.5) brackets both
> values and the literature range (~4–10 ATP/aa). Fix the thesis text to say
> 7, or justify 6.

## Files

```
sensitivity_analysis/
  sweep_config.py        shared paths, grid, constants, AA maps
  01_make_variants.py    builds the 8 patched model copies (no solver needed)
  02_run_sweep.py        runs the T1-T4 task battery on variant(s) (needs rbapy+gurobi)
  03_ingest_nominal.py   converts existing Chapter 3 outputs -> nominal variant
  04_analyze_sweep.py    claims battery -> robustness table, tornado, detection freq.
  bsu_pathway_map.csv    static BSU -> gene/pathway annotation (written by 03)
  results/               analysis outputs (written by 04)
```

All paths are relative to this folder: it works unchanged as long as it sits
at `<Chapter_3_MetabolicEng>/sensitivity_analysis/` next to `RBA_approach/`
and `synthetic_proteins/`.

## What is run per variant (mirrors the Chapter 3 scripts exactly)

| Task | Design | Runs | Mirrors |
|---|---|---|---|
| T1 | 4 natural proteins × (NONE + 20 supplements), POI 0.01 | 84 | `simulate_POIs_cosine_similarity.py` |
| T2 | poly-Lys control × (NONE + 20 supplements), POI 0 | 21 | `single_0_protein_aa_supplementation.py` |
| T3 | 20 homopolypeptides × (NONE + 20 supplements), POI 0.01 | 420 | `amino_acid_supplementation_heatmaps.py` |
| T4 | subtilisin + Asn, POI 0.01 (HIGH) and 0.001 (LOW), full outputs | 2 | `Pathway_changeFold_analysis.py` inputs |

≈ 527 RBA solves per variant, ~4 200 for the whole sweep.

## How to run (on the machine with rbapy + gurobi)

Use the same Python environment you used for the Chapter 3 scripts.

```bash
cd <Chapter_3_MetabolicEng>/sensitivity_analysis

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

## Outputs (`sensitivity_analysis/results/`)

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

## Suggested thesis text (new short subsection, e.g. §3.2.8)

> **Sensitivity of the secretion parameters.** Two model parameters were
> set from literature estimates rather than fitted: the secretion capacity
> (40 aa s⁻¹ per machinery unit) and the ATP cost of secretion
> (7 ATP per residue). Both were varied independently by ±50 %
> (3 × 3 grid, nine combinations) and the complete simulation battery of
> Sections 3.2.1–3.2.6 was repeated for each combination. The qualitative
> conclusions were robust: [X] of [11] pre-registered claims held in all
> nine combinations, and [Y] held in at least [Z] (Table 3.X). Quantitative
> outputs varied modestly (e.g. the Asn supplementation benefit ranged from
> a to b %; Fig. 3.X), and protein rankings were preserved (median Spearman
> ρ = r). Gene-level flux reallocations were detected stably: the PDH/PDH-
> bypass proteins passed the dual threshold in [n]/9 combinations
> (Table 3.Y). We therefore conclude that the results of this chapter depend
> on the structure of the secretion allocation problem rather than on the
> precise parameter values.

Report the claims qualitatively (robust/not robust), the scalars
quantitatively (tornado), and the gene lists as detection frequencies.
