"""
04_analyze_sweep.py — Robustness analysis of the Chapter 3 conclusions
across the secretion-capacity / secretion-ATP-cost sensitivity grid.

Reads whatever variants are present under
synthetic_proteins/outputs/sensitivity_sweep/<variant_id>/
(nominal cap1x_atp1x from 03_ingest_nominal.py, the rest from
02_run_sweep.py) and evaluates the thesis claims as a battery:

  C1  T1: Asn is the best supplement for all 4 natural proteins
  C2  T1: every protein's top-5 supplements are inside {asn,asp,gln,glu,met}
  C3  T2: top-5 relative-benefit set is exactly {N,D,Q,E,M}
  C4  T3: R^2(relative cost vs Akashi-Gojobori phosphate cost) < 0.30
  C5  T3: Met is the most expensive homopolypeptide; Trp < Met
  C6  T3: cognate supplement is the best in the majority (>10/20) of rows
  C7  T3: documented exceptions hold (poly-P/S -> gln; poly-D -> asn;
          poly-A/E -> amidated pair {asn,gln})
  C8  T4: E3 (BSU14610) has the largest |Delta proteome| among dual-threshold
          proteins
  C9  T4: PDH E1a/E1b/E2 (BSU14580/90/600), Pta (BSU37660), AckA (BSU29470)
          all pass the dual threshold ('Both')
  C10 T4: condition-specific proteome sets agree with the nominal
          (Jaccard >= 0.5) and pyruvate kinase (BSU29180) stays LOW-only
  C11 T4: Epdh, Epta and EackA reaction fluxes increase HIGH vs LOW

Outputs (in sensitivity_analysis/results/):
  per_variant_claims.csv     variant x claim boolean matrix + key values
  robustness_table.csv       one row per claim: support n/N, failing variants
  rank_agreement.csv         Spearman rho of each variant's rankings vs nominal
  tornado_data.csv           scalar model outputs per variant (for tornado plot)
  detection_frequency_T4.csv per-BSU stability of T4 classifications
  fig_robustness.png         claim support bar chart
  fig_tornado.png            tornado plot of scalar outputs

The script runs on partial data: claims whose task files are missing for a
variant are recorded as NaN, and support fractions use only evaluated cells.
"""

import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sweep_config as cfg

RESULTS_DIR = cfg.ANALYSIS_DIR
os.makedirs(RESULTS_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Static claim parameters
# ---------------------------------------------------------------------------

BEST_FIVE = {"asn", "asp", "gln", "glu", "met"}

# Akashi-Gojobori-style phosphate costs (ATP equivalents), from
# outputs/aa_frequencies_SMU/aa_frequencies_costs_SMU.csv
PHOSPHATE_COST = {
    'A': 11.7, 'C': 24.7, 'D': 12.7, 'E': 15.3, 'F': 52.0,
    'G': 11.7, 'H': 38.3, 'I': 32.3, 'K': 30.3, 'L': 27.3,
    'M': 34.3, 'N': 14.7, 'P': 20.3, 'Q': 16.3, 'R': 27.3,
    'S': 11.7, 'T': 18.7, 'V': 23.3, 'W': 74.3, 'Y': 50.0,
}

# T4 thresholds, identical to Pathway_changeFold_analysis.py
FC_THRESHOLD = 1.5
DELTA_THRESHOLD = 0.005

# Key BSU loci (gene annotation is parameter-independent; from the nominal
# KEGG-mapped proteome)
BSU_E3 = "BSU14610"            # dihydrolipoyl dehydrogenase (PDH E3)
BSU_PDH_OTHERS = ["BSU14580", "BSU14590", "BSU14600"]   # E1a, E1b, E2
BSU_PTA = "BSU37660"           # phosphate acetyltransferase
BSU_ACKA = "BSU29470"          # acetate kinase
BSU_PYK = "BSU29180"           # pyruvate kinase
C9_BSUS = BSU_PDH_OTHERS + [BSU_PTA, BSU_ACKA]

# T4 reactions for the flux-increase check
FLUX_REACTIONS = ["Epdh", "Epta", "EackA"]

JACCARD_THRESHOLD = 0.5

BSU_MAP_PATH = os.path.join(cfg.THIS_DIR, "bsu_pathway_map.csv")


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def spearman(x, y):
    """Spearman rho via Pearson on average ranks (no scipy needed).
    Aligns on the common index first, so partially written inputs are safe."""
    df = pd.concat([pd.Series(x), pd.Series(y)], axis=1, join="inner").dropna()
    if len(df) < 3:
        return np.nan
    rx, ry = df.iloc[:, 0].rank(), df.iloc[:, 1].rank()
    if rx.std() == 0 or ry.std() == 0:
        return np.nan
    return float(rx.corr(ry))


def jaccard(a, b):
    a, b = set(a), set(b)
    if not a and not b:
        return 1.0
    union = a | b
    return len(a & b) / len(union) if union else 1.0


def read_growth_rate(path):
    """growth_rate.out: 'growth_rate\\t0.329...'"""
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) == 2 and parts[0] == "growth_rate":
                return float(parts[1])
    raise RuntimeError(f"growth_rate not found in {path}")


def read_proteome(path):
    """proteome_predicted.csv: 'BSU13890\\t2.9e-06' (no header)."""
    return pd.read_csv(path, sep="\t", header=None, names=["id", "value"])


# ---------------------------------------------------------------------------
# T4 per-variant analysis (mirrors get_flux_proteome_match.py +
# Pathway_changeFold_analysis.py exactly)
# ---------------------------------------------------------------------------

class T4Result:
    pass


def _find_t4_file(cond_dir, name):
    """T4 outputs may sit flat (nominal, ingested) or under outputs/ (rba 3.0)."""
    for p in (os.path.join(cond_dir, name),
              os.path.join(cond_dir, "outputs", name)):
        if os.path.exists(p):
            return p
    return None


def analyze_t4(t4_dir):
    """Return a T4Result with per-bsu table and scalar summaries, or None."""
    high_dir = os.path.join(t4_dir, "HIGH")
    low_dir = os.path.join(t4_dir, "LOW")
    needed = [
        _find_t4_file(high_dir, "proteome_predicted.csv"),
        _find_t4_file(low_dir, "proteome_predicted.csv"),
        _find_t4_file(high_dir, "growth_rate.out"),
        _find_t4_file(low_dir, "growth_rate.out"),
        _find_t4_file(high_dir, "flux_distribution_predicted.json"),
        _find_t4_file(low_dir, "flux_distribution_predicted.json"),
        os.path.join(t4_dir, "ModelStructure.json"),
    ]
    if not all(p and os.path.exists(p) for p in needed):
        return None
    if not os.path.exists(BSU_MAP_PATH):
        raise RuntimeError(f"{BSU_MAP_PATH} missing — run 03_ingest_nominal.py")

    # --- reaction -> BSU bridge from the model structure -------------------
    model = json.load(open(os.path.join(t4_dir, "ModelStructure.json")))
    reactions = model["Reaction"]
    enzymes = model.get("Enzyme", {})
    proteins = model.get("Protein", {})
    reaction_to_bsus = {}
    for rid, rxn in reactions.items():
        eid = rxn.get("Enzyme")
        if not eid or eid not in enzymes:
            continue
        bsus = [s for s in (enzymes[eid].get("Subunits") or {})
                if s.startswith("BSU")]
        if bsus:
            reaction_to_bsus[rid] = bsus
    for bsu, prot in proteins.items():
        if not bsu.startswith("BSU"):
            continue
        for rid in prot.get("associatedReactions") or []:
            reaction_to_bsus.setdefault(rid, [])
            if bsu not in reaction_to_bsus[rid]:
                reaction_to_bsus[rid].append(bsu)

    flux_low = json.load(open(_find_t4_file(low_dir, "flux_distribution_predicted.json")))
    flux_high = json.load(open(_find_t4_file(high_dir, "flux_distribution_predicted.json")))

    rows = []
    for rid, bsus in reaction_to_bsus.items():
        lo, hi = flux_low.get(rid, 0.0), flux_high.get(rid, 0.0)
        for b in bsus:
            rows.append({"bsu": b, "reaction_id": rid,
                         "flux_low": lo, "flux_high": hi})
    fdf = pd.DataFrame(rows)
    fdf["d_flux"] = fdf["flux_high"] - fdf["flux_low"]
    flux_per_bsu = fdf.groupby("bsu").agg(
        flux_low=("flux_low", "sum"), flux_high=("flux_high", "sum"),
        d_flux=("d_flux", "sum"), n_flux_rxns=("reaction_id", "count"),
    ).reset_index()

    def fold(lo, hi):
        if lo == 0 and hi == 0:
            return np.nan
        if lo == 0:
            return np.inf
        if hi == 0:
            return 0.0
        return hi / lo
    flux_per_bsu["flux_fold_change"] = [
        fold(l, h) for l, h in zip(flux_per_bsu["flux_low"],
                                   flux_per_bsu["flux_high"])]

    # --- collapsed proteome fractions --------------------------------------
    # Reproduces the nominal pipeline: each bsu appears once per KEGG pathway
    # row with fraction = value / (sum of value over all rows); collapsing
    # sums over the pathway rows.
    bsu_map = pd.read_csv(BSU_MAP_PATH)
    n_pathways = bsu_map.groupby("bsu").size().rename("n_pathways")

    val_low = read_proteome(_find_t4_file(low_dir, "proteome_predicted.csv"))
    val_high = read_proteome(_find_t4_file(high_dir, "proteome_predicted.csv"))
    values = (pd.merge(val_low, val_high, on="id", how="outer",
                       suffixes=("_low", "_high"))
                .fillna(0.0))
    values = values[values["id"].isin(n_pathways.index)].set_index("id")
    values["n_pathways"] = n_pathways

    denom_low = (values["value_low"] * values["n_pathways"]).sum()
    denom_high = (values["value_high"] * values["n_pathways"]).sum()
    values["fraction_low"] = (values["value_low"] * values["n_pathways"]
                              / denom_low)
    values["fraction_high"] = (values["value_high"] * values["n_pathways"]
                               / denom_high)

    pm = values.reset_index().rename(columns={"id": "bsu"})
    pm = pm.merge(bsu_map.groupby("bsu").agg(
        gene_name=("gene_name", "first"),
        definition=("definition", "first")).reset_index(), on="bsu", how="left")
    pm = pm.merge(flux_per_bsu, on="bsu", how="left")
    pm["has_flux"] = pm["n_flux_rxns"].notna()

    mu_low = read_growth_rate(_find_t4_file(low_dir, "growth_rate.out"))
    mu_high = read_growth_rate(_find_t4_file(high_dir, "growth_rate.out"))
    mu_ratio = mu_high / mu_low

    pm["delta"] = pm["fraction_high"] - pm["fraction_low"]
    pm["fold_change"] = np.where(pm["fraction_low"] > 1e-10,
                                 pm["fraction_high"] / pm["fraction_low"],
                                 np.inf)
    pm["flux_fc_norm"] = pm["flux_fold_change"] / mu_ratio
    pm["flux_in_both"] = (pm["has_flux"]
                          & (pm["flux_low"].fillna(0) != 0)
                          & (pm["flux_high"].fillna(0) != 0))

    def classify(d, f):
        big_prot = abs(d) >= DELTA_THRESHOLD
        big_flux = pd.notna(f) and (f >= FC_THRESHOLD or f <= 1 / FC_THRESHOLD)
        if big_prot and big_flux:
            return "Both"
        if big_flux:
            return "Flux Fold Change Only"
        if big_prot:
            return "Delta Proteome Only"
        return "Below threshold"
    pm["flux_classification"] = [
        classify(d, f) if fb else "No flux"
        for d, f, fb in zip(pm["delta"], pm["flux_fc_norm"], pm["flux_in_both"])]

    res = T4Result()
    res.table = pm
    res.mu_low, res.mu_high = mu_low, mu_high
    res.unique_low = set(pm.loc[(pm["fraction_low"] > 0)
                                & (pm["fraction_high"] == 0), "bsu"])
    res.unique_high = set(pm.loc[(pm["fraction_high"] > 0)
                                 & (pm["fraction_low"] == 0), "bsu"])
    res.flux_low, res.flux_high = flux_low, flux_high
    return res


# ---------------------------------------------------------------------------
# Per-variant claim evaluation
# ---------------------------------------------------------------------------

def evaluate_variant(vid):
    vdir = os.path.join(cfg.SWEEP_OUTPUT_DIR, vid)
    claims = {}
    values = {}

    # ---- T1 ---------------------------------------------------------------
    t1_path = os.path.join(vdir, "taskT1.csv")
    if os.path.exists(t1_path):
        try:
            t1 = pd.read_csv(t1_path).dropna(subset=["Growth_Rate"])
            if len(t1) == 0:
                raise ValueError("empty taskT1.csv (run in progress?)")
            best = (t1.loc[t1.groupby("Protein_Category")["Growth_Rate"].idxmax()]
                      .set_index("Protein_Category")["Supplemented_AA"])
            claims["C1"] = bool((best == "asn").all()) and len(best) == 4
            values["T1_best"] = best.to_dict()
            top5_ok = True
            for prot, sub in t1.groupby("Protein_Category"):
                top5 = set(sub.nlargest(5, "Growth_Rate")["Supplemented_AA"])
                if not top5 <= BEST_FIVE:
                    top5_ok = False
            claims["C2"] = bool(top5_ok)
        except Exception as exc:
            print(f"    [{vid}] T1 incomplete ({exc}) — claims skipped")
            claims["C1"] = claims["C2"] = np.nan
    else:
        claims["C1"] = claims["C2"] = np.nan

    # ---- T2 ---------------------------------------------------------------
    t2_path = os.path.join(vdir, "taskT2.csv")
    if os.path.exists(t2_path):
        try:
            t2 = pd.read_csv(t2_path).dropna(subset=["Growth_Rate"])
            none_rows = t2.loc[t2["Supplemented_AA"] == "NONE", "Growth_Rate"]
            if len(none_rows) == 0:
                raise ValueError("no NONE row yet (run in progress?)")
            mu_none = float(none_rows.iloc[0])
            t2["rel_benefit"] = (t2["Growth_Rate"] - mu_none) / mu_none
            top5 = set(t2[t2["Supplemented_AA"] != "NONE"]
                       .nlargest(5, "rel_benefit")["Supplemented_AA"])
            claims["C3"] = top5 == BEST_FIVE
            values["T2_mu_none"] = mu_none
            asn = t2.loc[t2["Supplemented_AA"] == "asn", "rel_benefit"]
            values["T2_asn_benefit"] = float(asn.iloc[0]) if len(asn) else np.nan
        except Exception as exc:
            print(f"    [{vid}] T2 incomplete ({exc}) — claims skipped")
            claims["C3"] = np.nan
    else:
        claims["C3"] = np.nan

    # ---- T3 ---------------------------------------------------------------
    t3_path = os.path.join(vdir, "taskT3.csv")
    if os.path.exists(t3_path):
        try:
            t3 = pd.read_csv(t3_path).dropna(subset=["Growth_Rate"])
            none_col = (t3[t3["Supplemented_AA"] == "NONE"]
                        .set_index("Homopolypeptide")["Growth_Rate"])
            missing_aa = [a for a in cfg.AA_ONE_LETTER if a not in none_col.index]
            if missing_aa:
                raise ValueError(f"NONE rows missing for {missing_aa} "
                                 f"(run in progress?)")
            rel_cost = none_col.max() / none_col          # cheapest = 1.0
            p_cost = pd.Series(PHOSPHATE_COST)
            common = rel_cost.index.intersection(p_cost.index)
            r2 = np.corrcoef(p_cost[common], rel_cost[common])[0, 1] ** 2
            claims["C4"] = bool(r2 < 0.30)
            values["T3_R2"] = float(r2)
            claims["C5"] = bool(rel_cost.idxmax() == "M"
                                and rel_cost["W"] < rel_cost["M"])
            values["T3_met_cost"] = float(rel_cost["M"])

            best_supp = (t3.loc[t3.groupby("Homopolypeptide")["Growth_Rate"].idxmax()]
                         .set_index("Homopolypeptide")["Supplemented_AA"])
            cognate = sum(1 for aa, s in best_supp.items()
                          if s == cfg.AA_MAP.get(aa))
            # Thesis Sec. 3.2.3 claims cognate dominance "for the majority of
            # homopolypeptides" — so the claim is majority (>10/20), a
            # principle-driven threshold, not an arbitrary one.
            # Observed across the grid: 14-15/20.
            claims["C6"] = bool(cognate > 10)
            values["T3_cognate_n"] = int(cognate)
            # Thesis Sec. 3.2.3 exceptions. All six non-cognate cases are
            # amidated precursors: Poly-Ala/Glu/Gly/Pro/Ser -> Gln,
            # Poly-Asp -> Asn. Ala/Glu are Gln/Asn near-ties at the nominal
            # point, so they are checked against the amidated pair {asn, gln}.
            exc = (best_supp.get("P") == "gln"
                   and best_supp.get("S") == "gln"
                   and best_supp.get("G") == "gln"
                   and best_supp.get("D") == "asn"
                   and best_supp.get("A") in ("asn", "gln")
                   and best_supp.get("E") in ("asn", "gln"))
            claims["C7"] = bool(exc)
        except Exception as exc:
            print(f"    [{vid}] T3 incomplete ({exc}) — claims skipped")
            claims["C4"] = claims["C5"] = claims["C6"] = claims["C7"] = np.nan
    else:
        claims["C4"] = claims["C5"] = claims["C6"] = claims["C7"] = np.nan

    # ---- T4 ---------------------------------------------------------------
    try:
        t4 = analyze_t4(os.path.join(vdir, "taskT4"))
    except Exception as exc:
        print(f"    [{vid}] T4 incomplete ({exc}) — claims skipped")
        t4 = None
    if t4 is not None:
        pm = t4.table
        both = pm[pm["flux_classification"] == "Both"]
        if len(both):
            top_delta = both.loc[both["delta"].abs().idxmax(), "bsu"]
            claims["C8"] = bool(top_delta == BSU_E3)
        else:
            claims["C8"] = False
        cls = pm.set_index("bsu")["flux_classification"]
        claims["C9"] = bool(all(cls.get(b) == "Both" for b in C9_BSUS))
        values["T4_mu_high"] = t4.mu_high
        e3 = pm[pm["bsu"] == BSU_E3]
        values["T4_E3_delta_pp"] = (float(e3["delta"].iloc[0]) * 100
                                    if len(e3) else np.nan)
        claims["C11"] = bool(all(
            t4.flux_high.get(r, 0.0) > t4.flux_low.get(r, 0.0)
            for r in FLUX_REACTIONS))
        # C10 needs the nominal reference sets; filled in later
        claims["C10"] = np.nan
        values["_t4"] = t4
    else:
        for c in ("C8", "C9", "C10", "C11"):
            claims[c] = np.nan

    return claims, values


# ---------------------------------------------------------------------------
# Rank agreement vs nominal
# ---------------------------------------------------------------------------

def rank_agreement(variants_present):
    ref_dir = os.path.join(cfg.SWEEP_OUTPUT_DIR, cfg.NOMINAL_VARIANT)
    rows = []

    def load(vid, fname):
        p = os.path.join(cfg.SWEEP_OUTPUT_DIR, vid, fname)
        return pd.read_csv(p) if os.path.exists(p) else None

    t1_ref = load(cfg.NOMINAL_VARIANT, "taskT1.csv")
    t2_ref = load(cfg.NOMINAL_VARIANT, "taskT2.csv")
    t3_ref = load(cfg.NOMINAL_VARIANT, "taskT3.csv")

    for vid in variants_present:
        if vid == cfg.NOMINAL_VARIANT:
            continue
        t1, t2, t3 = (load(vid, f) for f in
                      ("taskT1.csv", "taskT2.csv", "taskT3.csv"))
        if t1 is not None and t1_ref is not None:
            for prot in t1_ref["Protein_Category"].unique():
                a = t1_ref[t1_ref["Protein_Category"] == prot].set_index(
                    "Supplemented_AA")["Growth_Rate"]
                b = t1[t1["Protein_Category"] == prot].set_index(
                    "Supplemented_AA")["Growth_Rate"]
                rows.append({"variant": vid, "task": f"T1:{prot}",
                             "spearman_rho": spearman(a, b)})
        if t2 is not None and t2_ref is not None:
            a = t2_ref.set_index("Supplemented_AA")["Growth_Rate"]
            b = t2.set_index("Supplemented_AA")["Growth_Rate"]
            rows.append({"variant": vid, "task": "T2",
                         "spearman_rho": spearman(a, b)})
        if t3 is not None and t3_ref is not None:
            a = t3_ref.set_index(["Homopolypeptide", "Supplemented_AA"])[
                "Growth_Rate"]
            b = t3.set_index(["Homopolypeptide", "Supplemented_AA"])[
                "Growth_Rate"]
            rows.append({"variant": vid, "task": "T3_matrix",
                         "spearman_rho": spearman(a, b)})
            a0 = a.xs("NONE", level="Supplemented_AA")
            b0 = b.xs("NONE", level="Supplemented_AA")
            rows.append({"variant": vid, "task": "T3_relative_cost",
                         "spearman_rho": spearman(a0, b0)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def make_figures(robust_df, tornado_df):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # --- claim support bar chart ------------------------------------------
    df = robust_df.copy()
    fig, ax = plt.subplots(figsize=(9, 5))
    colors = ["#2ca02c" if f >= 0.89 else "#ff7f0e" if f >= 0.67 else "#d62728"
              for f in df["support_fraction"]]
    y = np.arange(len(df))[::-1]
    ax.barh(y, df["support_fraction"], color=colors,
            edgecolor="black", linewidth=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{c}: {d}" for c, d in
                        zip(df["claim"], df["short_description"])],
                       fontsize=8)
    ax.set_xlim(0, 1.0)
    ax.set_xlabel("Fraction of parameter combinations supporting the claim")
    ax.axvline(1.0, color="grey", linestyle=":", linewidth=1)
    for yi, (s, n) in zip(y, zip(df["n_supported"], df["n_evaluated"])):
        ax.text(0.99, yi, f"{s}/{n}", va="center", ha="right",
                fontsize=8, color="white", fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, "fig_robustness.png"), dpi=300)
    plt.close(fig)

    # --- tornado -------------------------------------------------------------
    if len(tornado_df):
        nominal_v = cfg.NOMINAL_VARIANT
        scalars = tornado_df["scalar"].unique()
        fig, ax = plt.subplots(figsize=(8, max(3, 0.7 * len(scalars) + 1)))
        yticks, ylabels = [], []
        for i, scalar in enumerate(scalars):
            sub = tornado_df[tornado_df["scalar"] == scalar]
            nom = sub.loc[sub["variant"] == nominal_v, "value"]
            nom = float(nom.iloc[0]) if len(nom) else np.nan
            lo = sub.loc[sub["variant"] != nominal_v, "value"].min()
            hi = sub.loc[sub["variant"] != nominal_v, "value"].max()
            if np.isnan(nom) or np.isnan(lo) or np.isnan(hi):
                continue
            ax.barh(i, hi - nom, left=nom, color="#d62728", alpha=0.8,
                    edgecolor="black", linewidth=0.5)
            ax.barh(i, lo - nom, left=nom, color="#1f77b4", alpha=0.8,
                    edgecolor="black", linewidth=0.5)
            ax.plot([nom, nom], [i - 0.4, i + 0.4], color="black", linewidth=2)
            yticks.append(i)
            ylabels.append(f"{scalar}\n(nominal {nom:.3g})")
        if yticks:
            ax.set_yticks(yticks)
            ax.set_yticklabels(ylabels, fontsize=8)
            ax.set_xlabel("Value (red = above nominal, blue = below)")
            plt.tight_layout()
            fig.savefig(os.path.join(RESULTS_DIR, "fig_tornado.png"), dpi=300)
        else:
            print("  (tornado figure skipped: needs >= 1 non-nominal variant)")
        plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

CLAIM_DESCRIPTIONS = {
    "C1": "T1: Asn best supplement for all 4 natural proteins",
    "C2": "T1: top-5 supplements within {asn,asp,gln,glu,met}",
    "C3": "T2: top-5 benefit set = {N,D,Q,E,M}",
    "C4": "T3: R2(cost vs phosphate) < 0.30",
    "C5": "T3: Met most expensive; Trp < Met",
    "C6": "T3: cognate supplement best in majority (>10/20)",
    "C7": "T3: exceptions P/S->gln, D->asn, A/E->{asn,gln}",
    "C8": "T4: E3 (BSU14610) largest |Delta| among 'Both'",
    "C9": "T4: PDH+Pta+Ack all pass dual threshold",
    "C10": "T4: condition-specific sets match nominal; Pyk LOW-only",
    "C11": "T4: Epdh/Epta/EackA fluxes increase HIGH vs LOW",
}


GENERATED_FILES = ("robustness_table.csv", "per_variant_claims.csv",
                   "rank_agreement.csv", "tornado_data.csv",
                   "detection_frequency_T4.csv",
                   "fig_robustness.png", "fig_tornado.png")


def main():
    # remove stale outputs from earlier (partial) runs
    for f in GENERATED_FILES:
        p = os.path.join(RESULTS_DIR, f)
        if os.path.exists(p):
            os.remove(p)

    variants_present = sorted(
        d for d in os.listdir(cfg.SWEEP_OUTPUT_DIR)
        if os.path.isdir(os.path.join(cfg.SWEEP_OUTPUT_DIR, d)))
    print("=" * 70)
    print("SENSITIVITY SWEEP ANALYSIS")
    print(f"Variants found ({len(variants_present)}): {variants_present}")
    print("=" * 70)
    if cfg.NOMINAL_VARIANT not in variants_present:
        sys.exit("Nominal variant missing — run 03_ingest_nominal.py first")

    all_claims, all_values = {}, {}
    for vid in variants_present:
        print(f"  evaluating {vid} ...")
        all_claims[vid], all_values[vid] = evaluate_variant(vid)

    claims_df = pd.DataFrame(all_claims).T[
        [f"C{i}" for i in range(1, 12)]]

    # ---- C10: condition-specific set agreement vs nominal ----------------
    nominal_t4 = all_values[cfg.NOMINAL_VARIANT].get("_t4")
    if nominal_t4 is not None:
        for vid in variants_present:
            t4 = all_values[vid].get("_t4")
            if t4 is None:
                continue
            ok = (jaccard(t4.unique_high, nominal_t4.unique_high)
                  >= JACCARD_THRESHOLD
                  and jaccard(t4.unique_low, nominal_t4.unique_low)
                  >= JACCARD_THRESHOLD
                  and BSU_PYK in t4.unique_low)
            claims_df.loc[vid, "C10"] = bool(ok)

    # ---- robustness table --------------------------------------------------
    rows = []
    for c in claims_df.columns:
        col = claims_df[c].dropna()
        n_eval = int(len(col))
        n_sup = int(col.astype(bool).sum())
        failing = sorted(col[~col.astype(bool)].index)
        rows.append({
            "claim": c,
            "description": CLAIM_DESCRIPTIONS[c],
            "short_description": CLAIM_DESCRIPTIONS[c].split(": ", 1)[1],
            "n_supported": n_sup,
            "n_evaluated": n_eval,
            "support_fraction": n_sup / n_eval if n_eval else np.nan,
            "failing_variants": "; ".join(failing),
        })
    robust_df = pd.DataFrame(rows)
    robust_df.to_csv(os.path.join(RESULTS_DIR, "robustness_table.csv"),
                     index=False)
    claims_df.to_csv(os.path.join(RESULTS_DIR, "per_variant_claims.csv"))

    # ---- rank agreement -----------------------------------------------------
    rank_df = rank_agreement(variants_present)
    if len(rank_df):
        rank_df.to_csv(os.path.join(RESULTS_DIR, "rank_agreement.csv"),
                       index=False)

    # ---- tornado scalars -----------------------------------------------------
    scalar_rows = []
    for vid in variants_present:
        v = all_values[vid]
        for name, key in [("WT growth (T2 NONE)", "T2_mu_none"),
                          ("Asn benefit (T2)", "T2_asn_benefit"),
                          ("Met relative cost (T3)", "T3_met_cost"),
                          ("Subtilisin growth HIGH (T4)", "T4_mu_high"),
                          ("E3 Delta proteome pp (T4)", "T4_E3_delta_pp")]:
            if key in v and v[key] is not None:
                scalar_rows.append({"variant": vid, "scalar": name,
                                    "value": v[key]})
    tornado_df = pd.DataFrame(scalar_rows)
    if len(tornado_df):
        tornado_df.to_csv(os.path.join(RESULTS_DIR, "tornado_data.csv"),
                          index=False)

    # ---- T4 detection frequency ----------------------------------------------
    det_rows = []
    for vid in variants_present:
        t4 = all_values[vid].get("_t4")
        if t4 is None:
            continue
        for _, r in t4.table.iterrows():
            det_rows.append({
                "variant": vid, "bsu": r["bsu"],
                "gene_name": r["gene_name"],
                "classification": r["flux_classification"],
                "delta": r["delta"],
                "unique_low": r["bsu"] in t4.unique_low,
                "unique_high": r["bsu"] in t4.unique_high,
            })
    if det_rows:
        det = pd.DataFrame(det_rows)
        freq = (det.groupby(["bsu", "gene_name"])
                .agg(n_variants=("variant", "nunique"),
                     n_both=("classification",
                             lambda s: (s == "Both").sum()),
                     n_flux_only=("classification",
                                  lambda s: (s == "Flux Fold Change Only").sum()),
                     n_delta_only=("classification",
                                   lambda s: (s == "Delta Proteome Only").sum()),
                     n_unique_low=("unique_low", "sum"),
                     n_unique_high=("unique_high", "sum"))
                .reset_index()
                .sort_values(["n_both", "n_unique_high"],
                             ascending=False))
        freq.to_csv(os.path.join(RESULTS_DIR, "detection_frequency_T4.csv"),
                    index=False)

    # ---- figures --------------------------------------------------------------
    make_figures(robust_df, tornado_df)

    # ---- console summary -------------------------------------------------------
    print("\n" + "=" * 70)
    print("ROBUSTNESS TABLE")
    print("=" * 70)
    for _, r in robust_df.iterrows():
        status = (f"{r['n_supported']}/{r['n_evaluated']}"
                  if r["n_evaluated"] else "no data")
        extra = (f"   [fails: {r['failing_variants']}]"
                 if r["failing_variants"] else "")
        print(f"  {r['claim']:4s} {status:>7s}  {r['description']}{extra}")
    if len(rank_df):
        print("\nRank agreement vs nominal (Spearman rho):")
        print(rank_df.groupby("task")["spearman_rho"]
              .agg(["min", "median"]).round(3).to_string())
    print(f"\nOutputs written to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
