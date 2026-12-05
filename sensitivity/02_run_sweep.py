"""
02_run_sweep.py — Run the Chapter 3 task battery on one sensitivity variant.

Tasks (mirroring the original Chapter 3 scripts):
  T1  4 natural proteins x (NONE + 20 supplements) at POI 0.01
        (simulate_POIs_cosine_similarity.py)
  T2  poly-Lys control at POI 0.0 x (NONE + 20 supplements)
        (single_0_protein_aa_supplementation.py)
  T3  20 homopolypeptides x (NONE + 20 supplements) at POI 0.01
        (amino_acid_supplementation_heatmaps.py)
  T4  subtilisin + Asn at POI 0.01 (HIGH) and 0.001 (LOW), full RBA outputs
        (reactions.out, proteome_predicted.csv, growth_rate.out)

Results are written to
  synthetic_proteins/outputs/sensitivity_sweep/<variant_id>/taskT{1,2,3}.csv
  synthetic_proteins/outputs/sensitivity_sweep/<variant_id>/taskT4/{HIGH,LOW}/

The script is resumable: rows/runs already on disk are skipped unless
--force is given. The nominal variant (cap1x_atp1x) should NOT be rerun —
use 03_ingest_nominal.py to reuse the existing Chapter 3 outputs instead.

Requires the RBA environment (rbapy + gurobi). Run from anywhere:
    python 02_run_sweep.py --variant cap0.5x_atp1x --tasks T1,T2,T3,T4
    python 02_run_sweep.py --variant all --tasks T3        # one task, all variants
    python 02_run_sweep.py --variant all --tasks T1,T2,T3,T4 --dry-run
"""

import argparse
import json
import os
import shutil
import sys
import tempfile
import time
import warnings

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import sweep_config as cfg

sys.path.insert(0, cfg.RBA_SCRIPTS_DIR)  # the utils/ package lives there

warnings.filterwarnings("ignore")


# ---------------------------------------------------------------------------
# Model helpers (mirror the original scripts)
# ---------------------------------------------------------------------------

def create_temp_model(source_path):
    temp_dir = tempfile.mkdtemp(prefix="rba_sens_")
    temp_model_path = os.path.join(temp_dir, "model")
    shutil.copytree(source_path, temp_model_path)
    return temp_model_path


def cleanup_temp_model(temp_path):
    if temp_path and os.path.exists(temp_path):
        try:
            shutil.rmtree(os.path.dirname(temp_path), ignore_errors=True)
        except Exception:
            pass


def configure_model(model_path, poi_value, supplement_aa,
                    homopolypeptide_aa=None, composition=None, length=320):
    """Apply POI / protein / fractions / supplementation to a model copy."""
    from utils.POI_concentration_changer import POIConcentrationChanger
    from utils.homopolypeptide_builder import HomopolypeptideBuilder
    from utils.subcellular_fractions_changer import SubcellularFractionsChanger
    from utils.aminoacid_supplementater import AminoAcidSupplementation

    poi_changer = POIConcentrationChanger(model_path, auto_backup=False)
    poi_changer.set_poi(poi_value)
    poi_changer.apply()

    builder = HomopolypeptideBuilder(model_path, auto_backup=False)
    if composition is not None:
        builder.set_composition(composition, length=length)
    else:
        builder.set_homopolypeptide(homopolypeptide_aa, length=length)
    builder.apply()

    frac_changer = SubcellularFractionsChanger(model_path, auto_backup=False)
    frac_changer.set_fractions(sec=cfg.SECRETION_FRACTION,
                               membrane=cfg.MEMBRANE_FRACTION,
                               cytoplasm=cfg.CYTOPLASM_FRACTION)
    frac_changer.apply()

    supp_changer = AminoAcidSupplementation(model_path, auto_backup=False)
    if supplement_aa:
        supp_changer.set_supplementation(supplement_aa,
                                         concentration=cfg.SUPPLEMENT_CONCENTRATION)
    else:
        supp_changer.set_supplementation(None)
    supp_changer.apply()


def solve_mu(model_path, verbose=False):
    import rba
    model = rba.RbaModel.from_xml(model_path)
    results = model.solve(lp_solver="gurobi", mu_min=0., mu_max=2.5,
                          bissection_tol=1e-4, verbose=verbose,
                          solve_grid=False)
    return results


def run_growth_sim(model_path, poi_value, supplement_aa,
                   homopolypeptide_aa=None, composition=None, length=320):
    """Configure + solve, return mu_opt or None."""
    try:
        configure_model(model_path, poi_value, supplement_aa,
                        homopolypeptide_aa, composition, length)
        return solve_mu(model_path).mu_opt
    except Exception as exc:
        print(f"    Error: {exc}")
        return None


# ---------------------------------------------------------------------------
# Resumable tidy-CSV store for T1-T3
# ---------------------------------------------------------------------------

class ResultsStore:
    def __init__(self, path, key_cols):
        self.path = path
        self.key_cols = key_cols
        self.rows = []
        self._done = set()
        if os.path.exists(path):
            df = pd.read_csv(path)
            self.rows = df.to_dict("records")
            for r in self.rows:
                self._done.add(tuple(str(r[k]) for k in key_cols))

    def has(self, key_values):
        return tuple(str(v) for v in key_values) in self._done

    def add(self, row):
        self.rows.append(row)
        self._done.add(tuple(str(row[k]) for k in self.key_cols))
        pd.DataFrame(self.rows).to_csv(self.path, index=False)


# ---------------------------------------------------------------------------
# T1: natural proteins x supplements
# ---------------------------------------------------------------------------

def load_t1_proteins():
    df_freq = pd.read_csv(cfg.FREQUENCIES_CSV)
    proteins = {}
    for display, category in cfg.T1_CATEGORIES.items():
        rows = df_freq[df_freq["Category"] == category]
        if rows.empty:
            raise RuntimeError(f"Category {category} missing in {cfg.FREQUENCIES_CSV}")
        row = rows.iloc[0]
        comp = {aa: float(row[f"freq_{aa}"]) for aa in cfg.AA_ONE_LETTER}
        if category == "Proteome_Average":
            length = 320
        else:
            lv = row.get("Length")
            length = int(lv) if pd.notna(lv) else 320
        proteins[display] = {
            "protein_id": row["Protein_ID"],
            "length": length,
            "composition": comp,
        }
    return proteins


def task_t1(model_path, out_dir, force=False, dry_run=False):
    proteins = load_t1_proteins()
    store = ResultsStore(os.path.join(out_dir, "taskT1.csv"),
                         ["Protein_Category", "Supplemented_AA"])
    supplements = [None] + cfg.AA_THREE_LETTER
    for name, data in proteins.items():
        missing = [s for s in supplements
                   if force or not store.has([name, s if s else "NONE"])]
        if not missing:
            print(f"  T1 {name}: complete, skipping")
            continue
        print(f"  T1 {name} ({data['protein_id']}, L={data['length']}): "
              f"{len(missing)} run(s)")
        if dry_run:
            continue
        temp = create_temp_model(model_path)
        try:
            for supp in missing:
                mu = None
                for _ in range(cfg.MAX_RETRIES):
                    mu = run_growth_sim(temp, cfg.POI_T1, supp,
                                        composition=data["composition"],
                                        length=data["length"])
                    if mu is not None:
                        break
                    time.sleep(0.5)
                store.add({
                    "Protein_Category": name,
                    "Protein_ID": data["protein_id"],
                    "Length": data["length"],
                    "Supplemented_AA": supp if supp else "NONE",
                    "Growth_Rate": mu,
                })
                print(f"    {(supp or 'NONE'):>5}: "
                      + (f"mu={mu:.6f}" if mu is not None else "infeasible"))
        finally:
            cleanup_temp_model(temp)


# ---------------------------------------------------------------------------
# T2: poly-Lys control at POI 0
# ---------------------------------------------------------------------------

def task_t2(model_path, out_dir, force=False, dry_run=False):
    store = ResultsStore(os.path.join(out_dir, "taskT2.csv"), ["Supplemented_AA"])
    supplements = [None] + cfg.AA_THREE_LETTER
    missing = [s for s in supplements
               if force or not store.has([s if s else "NONE"])]
    if not missing:
        print("  T2: complete, skipping")
        return
    print(f"  T2 poly-K @ POI 0: {len(missing)} run(s)")
    if dry_run:
        return
    temp = create_temp_model(model_path)
    try:
        for supp in missing:
            mu = None
            for _ in range(cfg.MAX_RETRIES):
                mu = run_growth_sim(temp, cfg.POI_T2, supp,
                                    homopolypeptide_aa="K",
                                    length=cfg.HOMOPOLYMER_LENGTH)
                if mu is not None:
                    break
                time.sleep(0.5)
            store.add({"Supplemented_AA": supp if supp else "NONE",
                       "Growth_Rate": mu})
            print(f"    {(supp or 'NONE'):>5}: "
                  + (f"mu={mu:.6f}" if mu is not None else "infeasible"))
    finally:
        cleanup_temp_model(temp)


# ---------------------------------------------------------------------------
# T3: homopolypeptide x supplement matrix
# ---------------------------------------------------------------------------

def task_t3(model_path, out_dir, force=False, dry_run=False):
    store = ResultsStore(os.path.join(out_dir, "taskT3.csv"),
                         ["Homopolypeptide", "Supplemented_AA"])
    supplements = [None] + cfg.AA_THREE_LETTER
    for aa in cfg.AA_ONE_LETTER:
        missing = [s for s in supplements
                   if force or not store.has([aa, s if s else "NONE"])]
        if not missing:
            print(f"  T3 poly-{aa}: complete, skipping")
            continue
        print(f"  T3 poly-{aa} ({cfg.AA_NAMES[aa]}): {len(missing)} run(s)")
        if dry_run:
            continue
        temp = create_temp_model(model_path)
        try:
            for supp in missing:
                mu = None
                for _ in range(cfg.MAX_RETRIES):
                    mu = run_growth_sim(temp, cfg.POI_T3, supp,
                                        homopolypeptide_aa=aa,
                                        length=cfg.HOMOPOLYMER_LENGTH)
                    if mu is not None:
                        break
                    time.sleep(0.5)
                store.add({"Homopolypeptide": aa,
                           "Supplemented_AA": supp if supp else "NONE",
                           "Growth_Rate": mu})
                print(f"    {(supp or 'NONE'):>5}: "
                      + (f"mu={mu:.6f}" if mu is not None else "infeasible"))
        finally:
            cleanup_temp_model(temp)


# ---------------------------------------------------------------------------
# T4: subtilisin + Asn, full outputs, HIGH (0.01) and LOW (0.001)
# ---------------------------------------------------------------------------

T4_REQUIRED = ("reactions.out", "proteome_predicted.csv", "growth_rate.out")


def task_t4(model_path, out_dir, force=False, dry_run=False):
    proteins = load_t1_proteins()
    subt = proteins["Subtilisin"]

    # The reaction -> BSU bridge is derived from ModelStructure.json; keep a
    # copy next to the outputs so the analysis is self-contained.
    bridge_dst = os.path.join(out_dir, "taskT4", "ModelStructure.json")
    if not os.path.exists(bridge_dst):
        os.makedirs(os.path.dirname(bridge_dst), exist_ok=True)
        shutil.copy2(os.path.join(model_path, "ModelStructure.json"), bridge_dst)

    for label, poi in (("HIGH", cfg.POI_T4_HIGH), ("LOW", cfg.POI_T4_LOW)):
        cond_dir = os.path.join(out_dir, "taskT4", label)
        done = all(os.path.exists(os.path.join(cond_dir, f))
                   or os.path.exists(os.path.join(cond_dir, "outputs", f))
                   for f in T4_REQUIRED)
        if done and not force:
            print(f"  T4 {label}: complete, skipping")
            continue
        print(f"  T4 {label} (subtilisin + asn @ POI {poi}, full outputs)")
        if dry_run:
            continue
        os.makedirs(cond_dir, exist_ok=True)
        temp = create_temp_model(model_path)
        try:
            configure_model(temp, poi, "asn",
                            composition=subt["composition"],
                            length=subt["length"])
            results = solve_mu(temp)

            # rba 3.0 API: the three writers land in <cond_dir>/outputs/
            # (same layout as the original M_Subtilisin model folders)
            out_subdir = os.path.join(cond_dir, "outputs")
            os.makedirs(out_subdir, exist_ok=True)
            results.write(cond_dir)           # growth_rate.out, reactions.out, ...
            results.write_fluxes(cond_dir)    # flux_distribution_predicted.json
            results.write_proteins(cond_dir)  # proteome_predicted.csv

            with open(os.path.join(cond_dir, "mu.txt"), "w") as fh:
                fh.write(f"{results.mu_opt}\n")

            missing = [f for f in T4_REQUIRED
                       if not (os.path.exists(os.path.join(cond_dir, f))
                               or os.path.exists(os.path.join(out_subdir, f)))]
            if missing:
                print(f"    WARNING: expected outputs missing: {missing}")
            print(f"    mu={results.mu_opt:.6f} -> {cond_dir}")
        except Exception as exc:
            print(f"    T4 {label} FAILED: {exc}")
        finally:
            cleanup_temp_model(temp)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

TASKS = {"T1": task_t1, "T2": task_t2, "T3": task_t3, "T4": task_t4}


def run_variant(vid, cap, atp, tasks, force=False, dry_run=False):
    if vid == cfg.NOMINAL_VARIANT and not dry_run:
        print(f"\n[skip] {vid} is the nominal variant — "
              f"use 03_ingest_nominal.py instead of rerunning it.")
        return
    model_path = cfg.variant_model_path(cap, atp)
    if not os.path.isdir(model_path):
        print(f"\n[skip] {vid}: model not found at {model_path} "
              f"(run 01_make_variants.py first)")
        return
    out_dir = os.path.join(cfg.SWEEP_OUTPUT_DIR, vid)
    os.makedirs(out_dir, exist_ok=True)

    print("\n" + "=" * 70)
    print(f"VARIANT {vid}  (capacity x{cap}, ATP x{atp})")
    print(f"  model:  {model_path}")
    print(f"  output: {out_dir}")
    print(f"  tasks:  {', '.join(tasks)}"
          + ("   [DRY RUN — no simulations]" if dry_run else ""))
    print("=" * 70)
    for t in tasks:
        TASKS[t](model_path, out_dir, force=force, dry_run=dry_run)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--variant", required=True,
                        help="variant id (e.g. cap0.5x_atp1x) or 'all'")
    parser.add_argument("--tasks", default="T1,T2,T3,T4",
                        help="comma-separated subset of T1,T2,T3,T4")
    parser.add_argument("--force", action="store_true",
                        help="rerun even where output rows/files exist")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the plan without solving (no rba needed)")
    args = parser.parse_args()

    tasks = [t.strip().upper() for t in args.tasks.split(",")]
    bad = [t for t in tasks if t not in TASKS]
    if bad:
        sys.exit(f"Unknown task(s): {bad}. Choose from {list(TASKS)}")

    if args.variant == "all":
        variants = list(cfg.all_variants())
    else:
        match = [(v, c, a) for v, c, a in cfg.all_variants()
                 if v == args.variant]
        if not match:
            sys.exit(f"Unknown variant '{args.variant}'. "
                     f"Valid: {[v for v, _, _ in cfg.all_variants()]} or 'all'")
        variants = match

    t0 = time.time()
    for vid, cap, atp in variants:
        run_variant(vid, cap, atp, tasks, force=args.force,
                    dry_run=args.dry_run)
    print(f"\nTotal wall time: {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
