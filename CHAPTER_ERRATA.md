# Chapter 3 — code/text consistency notes

Every item below was verified against the current pipeline outputs (December
2026). "Chapter" = `% chaptersChapter_3..txt` draft; "current" = the outputs
produced by the scripts in this repository. **The code and figures are
correct; the chapter text predates the final pipeline run in the places
listed here.** (Delete this file before making the repository public if you
prefer.)

## Must fix in the chapter text

1. **Dual-threshold counts (§3.3.2, Fig. `protein_changes`, Methods §flux-level).**
   Chapter: "Six proteins met both criteria, ten met only the proteome
   criterion, none met only the flux criterion, and the remaining 341 met
   neither."
   Current (`summary_proteins_with_flux.csv`, `summary_report.txt`):
   **9 Both / 7 Δ-proteome-only / 86 flux-FC-only / 255 below threshold**
   (357 proteins with flux in both conditions — that number is unchanged and
   correct; 365 with ≥1 mapped reaction is also correct).
   The thesis **figures already show the current classification** — only the
   text is stale. Cause: the text predates the growth-rate normalisation of
   flux fold changes (`flux_fc_norm = FC / (0.329/0.612)`).

2. **Three down-regulated 'Both' proteins missing from the narrative.**
   Besides the six up-regulated proteins of Table 3.1 (all correct:
   E3 +5.33 pp/FC 1.91; PDH E1α/E1β/E2 +2.82 pp/FC 1.91; Pta +1.48 pp/FC 2.41;
   AckA +0.84 pp/FC 2.41), the current classification adds:
   BSU28290 ketol-acid reductoisomerase (−0.57 pp, norm. FC 1.53),
   BSU24570 aminomethyltransferase / GcvT (−0.90 pp, FC 0.106),
   BSU22730 nucleoside diphosphate kinase (−1.01 pp, norm. FC 1.54).
   Note the chapter's own amt numbers (it quotes 0.58 %→0.07 %; the CSV says
   1.014 %→0.118 %) pass both thresholds, so the "six" claim is internally
   inconsistent either way.

3. **Δ-only list is 7, not 5.** In addition to GAPDH, FBA, IDH, MDH and
   fumarase (all confirmed), the current run adds **BSU35670
   UTP–glucose-1-phosphate uridylyltransferase** (Δ −0.586 pp, FC 0.537) and
   **BSU36900 serine hydroxymethyltransferase** (Δ −0.799 pp, FC 0.732).

4. **Below-threshold summary stats.** Chapter: "FC 0.29–1.26, median 0.59;
   325 down, 16 up". Current: **FC 0.41–0.81, median 0.537; 255 down, 0 up**.

5. **"CtaB" → "CtaG".** BSU14930, the cytochrome *c* oxidase assembly factor
   uniquely present at high load, is CtaG (the chapter says CtaB).

6. **Pathway-level claims (§3.3.1).** "30 pathways strongly altered" → the
   pipeline flags **45** pathways as significant (FC ≥ 1.5 or |Δ| ≥ 0.5 pp;
   only 3 pass the strict AND of both). The largest *relative* increase is
   **Bacterial secretion system (FC 5.86)**, then Quorum sensing (5.69) —
   not lipoic acid biosynthesis (FC 1.85). Pyruvate metabolism remains the
   largest *absolute* increase (+1.26 pp, lipoic acid second at +1.12 pp).

7. **Secretion ATP cost: 7, not 6.** The model implements **7.0 ATP per
   secreted residue** (80 stoichiometries in `<processingMap id="secretion">`,
   `processes.xml`). The chapter says 6 in both §3.2.1 and Methods. Either
   correct the text to 7 (recommended — the ±50 % sweep covers 3.5–10.5) or
   rebuild the model and re-run everything.

8. **Software versions (Methods).** "rbapy and rbatools (version 1.0)" → the
   installed and used version is **rba 3.0** (`rba.__version__`).

9. **§3.2.3 exceptions to the cognate-supplement rule.** At POI 0.01 the
   actual exceptions are: Poly-Ala, Poly-Glu, Poly-Gly, Poly-Pro, Poly-Ser →
   Gln; Poly-Asp → Asn (i.e. 14/20 cognate, all six exceptions amidated).
   The chapter says Poly-Glu and Poly-Ala go to Asn (they go to **Gln**; for
   Poly-Glu, Asn is only third at 0.37994 vs Gln 0.40131 — not a near-tie)
   and omits Poly-Gly (Gln best by a 0.90 % margin).

10. **§3.2.6 benefit range.** "5–9 %" → the top-five relative benefits at
    POI 0 are Asn 12.0 %, Gln 11.4 %, Glu 10.6 %, Asp 6.8 %, Met 6.5 %
    (i.e. ~6.5–12 %).

## Minor / cosmetic

11. R² for cost-vs-phosphate: caption says 0.235, text 0.24; recomputed from
    `aa_frequencies_costs_SMU.csv` = **0.2423** (0.6007 without Met/Trp ✓).
12. Fig-5 simulation script previously defaulted to POI 0.005 while Methods
    states 0.01; the repository keeps only the POI = 0.01 version
    (`src/07_natural_protein_simulations.py`), which is the one matching the
    chapter figures.
13. A leftover exploratory plot (`shared_genes_plot.py`) hardcoded a third,
    older classification (5 both / 48 flux-only / 322). Deleted — do not cite
    those numbers anywhere.

## Chapter TODO now filled

Line ~492 ("after running the 3×3 grid, report min/max counts") is answered
by `src/10_threshold_sensitivity.py`
(`results/threshold_sensitivity/`):

| Metric | Range over FC ∈ {1.3, 1.5, 2.0} × Δ ∈ {0.25, 0.5, 1.0} pp |
|---|---|
| Proteins 'Both' | 5–12 (9 at nominal) |
| 'Both', up-regulated | 5–6 (6 at nominal) |
| Δ-proteome-only | 1–14 (7 at nominal) |
| Flux-FC-only | 2–138 (86 at nominal) |
| Table 3.1 proteins recovered | **6/6 under 8 of 9 grids**; only at Δ ≥ 1.0 pp does AckA (Δ = 0.84 pp) drop out (5/6) |
| Significant pathways (strict AND) | 0–14 (3 at nominal; 45 under the lenient OR rule) |

Suggested sentence: *"Across the 3×3 threshold grid (FC 1.3–2.0, Δ 0.25–1.0
pp), 5–12 proteins met both criteria (9 at nominal thresholds), and all six
proteins of Table 3.1 were recovered under every combination except the
strictest proteome threshold (Δ ≥ 1 pp), where acetate kinase (Δ = 0.84 pp)
falls just below the cutoff."*
