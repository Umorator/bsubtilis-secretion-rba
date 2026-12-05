"""
03_ingest_nominal.py — Reuse the existing Chapter 3 results as the nominal
sweep variant (cap1x_atp1x), so the nominal does not have to be re-simulated.

Converts the original outputs into the same tidy format that 02_run_sweep.py
produces for every other variant:

  outputs/sensitivity_sweep/cap1x_atp1x/taskT1.csv   <- POIs_simulations_cosine_similarity/supplementation_results_POI_0.01.csv
  outputs/sensitivity_sweep/cap1x_atp1x/taskT2.csv   <- aa_supplementation/lysine_supplementation_results.csv
  outputs/sensitivity_sweep/cap1x_atp1x/taskT3.csv   <- aa_supplementation/heatmap_POI_0_010000.csv
  outputs/sensitivity_sweep/cap1x_atp1x/taskT4/HIGH|LOW/  <- M_Subtilisin_BestSupp_ASN_POI0.01|0.001 outputs

Also writes sensitivity_analysis/bsu_pathway_map.csv, the static
bsu -> (gene_name, definition, KEGG pathways) annotation used by
04_analyze_sweep.py (gene annotation does not depend on the sweep
parameters, so it is extracted once from the nominal run).

Usage:  python 03_ingest_nominal.py
"""

import os
import shutil
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sweep_config as cfg

NOMINAL_OUT = os.path.join(cfg.SWEEP_OUTPUT_DIR, cfg.NOMINAL_VARIANT)

# Original Chapter 3 output locations
T1_SRC = os.path.join(cfg.OUTPUTS_DIR, "POIs_simulations_cosine_similarity",
                      "supplementation_results_POI_0.01.csv")
T2_SRC = os.path.join(cfg.OUTPUTS_DIR, "aa_supplementation",
                      "lysine_supplementation_results.csv")
T3_SRC = os.path.join(cfg.OUTPUTS_DIR, "aa_supplementation",
                      "heatmap_POI_0_010000.csv")
T4_SRC = {
    "HIGH": os.path.join(cfg.DATA_DIR, "M_Subtilisin_BestSupp_ASN_POI0.01"),
    "LOW": os.path.join(cfg.DATA_DIR, "M_Subtilisin_BestSupp_ASN_POI0.001"),
}
T4_FILES = ("reactions.out", "proteome_predicted.csv", "growth_rate.out",
            "flux_distribution_predicted.json")

BSU_MAP_OUT = os.path.join(cfg.THIS_DIR, "bsu_pathway_map.csv")


def ingest_t1():
    df = pd.read_csv(T1_SRC)
    out = df[["Protein_Category", "Protein_ID", "Length",
              "Supplemented_AA", "Growth_Rate"]].copy()
    # keep exactly the 4 categories x 21 supplements used in the sweep
    out = out[out["Protein_Category"].isin(cfg.T1_CATEGORIES.keys())]
    n_expected = len(cfg.T1_CATEGORIES) * (1 + len(cfg.AA_THREE_LETTER))
    assert len(out) == n_expected, f"T1: {len(out)} rows, expected {n_expected}"
    out.to_csv(os.path.join(NOMINAL_OUT, "taskT1.csv"), index=False)
    print(f"  T1: {len(out)} rows "
          f"({out['Protein_Category'].nunique()} proteins)")


def ingest_t2():
    df = pd.read_csv(T2_SRC)
    if "NONE" in df["Supplement"].values:
        out = df[["Supplement", "Growth_Rate"]].rename(
            columns={"Supplement": "Supplemented_AA"})
    else:
        # No explicit NONE row: recover the baseline from
        # Relative_Benefit = (mu_supp - mu_none) / mu_none (each row gives an
        # estimate; they should agree to machine precision).
        baselines = df["Growth_Rate"] / (1.0 + df["Relative_Benefit"])
        mu_none = baselines.mean()
        spread = baselines.max() - baselines.min()
        print(f"  T2: NONE baseline mu={mu_none:.6f} "
              f"(recovered, spread over {len(df)} rows = {spread:.2e})")
        if spread > 1e-3:
            print("  WARNING: baseline estimates inconsistent — check T2 source")
        rows = [{"Supplemented_AA": "NONE", "Growth_Rate": mu_none}]
        for _, r in df.iterrows():
            rows.append({"Supplemented_AA": r["Supplement"],
                         "Growth_Rate": r["Growth_Rate"]})
        out = pd.DataFrame(rows)
    n_expected = 1 + len(cfg.AA_THREE_LETTER)
    assert len(out) == n_expected, f"T2: {len(out)} rows, expected {n_expected}"
    mu_none = float(out.loc[out["Supplemented_AA"] == "NONE", "Growth_Rate"].iloc[0])
    out.to_csv(os.path.join(NOMINAL_OUT, "taskT2.csv"), index=False)
    print(f"  T2: {len(out)} rows (NONE baseline mu={mu_none:.6f})")


def ingest_t3():
    wide = pd.read_csv(T3_SRC, index_col=0)
    wide.index.name = "Homopolypeptide"
    long = (wide.reset_index()
                .melt(id_vars="Homopolypeptide",
                      var_name="Supplemented_AA",
                      value_name="Growth_Rate"))
    n_expected = len(cfg.AA_ONE_LETTER) * (1 + len(cfg.AA_THREE_LETTER))
    assert len(long) == n_expected, f"T3: {len(long)} rows, expected {n_expected}"
    missing = set(cfg.AA_ONE_LETTER) - set(long["Homopolypeptide"].unique())
    assert not missing, f"T3: homopolymers missing: {missing}"
    long.to_csv(os.path.join(NOMINAL_OUT, "taskT3.csv"), index=False)
    print(f"  T3: {len(long)} rows "
          f"({long['Homopolypeptide'].nunique()} homopolymers)")


def ingest_t4():
    for label, src_dir in T4_SRC.items():
        dst_dir = os.path.join(NOMINAL_OUT, "taskT4", label)
        os.makedirs(dst_dir, exist_ok=True)
        for fname in T4_FILES:
            src = os.path.join(src_dir, "outputs", fname)
            if not os.path.exists(src):
                print(f"  WARNING: {src} not found — skipped")
                continue
            shutil.copy2(src, os.path.join(dst_dir, fname))
        print(f"  T4 {label}: copied from {src_dir}")
    # ModelStructure.json for the reaction -> BSU bridge
    shutil.copy2(os.path.join(T4_SRC["HIGH"], "ModelStructure.json"),
                 os.path.join(NOMINAL_OUT, "taskT4", "ModelStructure.json"))
    print("  T4: ModelStructure.json copied")


def extract_bsu_map():
    # Union over BOTH conditions: e.g. pyruvate kinase (BSU29180) is not
    # expressed at HIGH and would be missing from a HIGH-only map.
    keep = ["bsu", "gene_name", "definition", "pathway_id", "pathway_name"]
    frames = []
    for label, src_dir in T4_SRC.items():
        src = os.path.join(src_dir, "outputs", "proteome_kegg_mapped.csv")
        if not os.path.exists(src):
            src = os.path.join(src_dir, "outputs",
                               "proteome_kegg_mapped_with_flux.csv")
        frames.append(pd.read_csv(src)[keep])
    out = (pd.concat(frames, ignore_index=True)
             .drop_duplicates(subset=["bsu", "pathway_id"]))
    out["gene_name"] = (out["gene_name"].astype(str)
                        .str.replace(r"^\(RefSeq\)\s*", "", regex=True))
    out.to_csv(BSU_MAP_OUT, index=False)
    print(f"  BSU map: {out['bsu'].nunique()} BSUs, "
          f"{len(out)} bsu-pathway rows -> {BSU_MAP_OUT}")


def main():
    for name, path in [("T1", T1_SRC), ("T2", T2_SRC), ("T3", T3_SRC)]:
        if not os.path.exists(path):
            sys.exit(f"{name} source not found: {path}")
    os.makedirs(NOMINAL_OUT, exist_ok=True)

    print("=" * 70)
    print(f"INGESTING NOMINAL RESULTS -> {NOMINAL_OUT}")
    print("=" * 70)
    ingest_t1()
    ingest_t2()
    ingest_t3()
    ingest_t4()
    extract_bsu_map()
    print("=" * 70)
    print("Done. Nominal variant cap1x_atp1x is ready for 04_analyze_sweep.py.")


if __name__ == "__main__":
    main()
