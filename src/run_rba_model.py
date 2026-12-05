# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
run_rba_model.py — solve an RBA model directory and write its outputs.

Usage:
    python src/run_rba_model.py runtime/data/M_base
    python src/run_rba_model.py runtime/data/M_Subtilisin_BestSupp_ASN_POI0.01

Solves the growth-rate maximisation with Gurobi (same settings as the
chapter pipeline) and writes into <model_dir>/outputs/:
    - growth_rate.out + reaction/protein summaries  (results.write)
    - flux_distribution_predicted.json              (results.write_fluxes)
    - proteome_predicted.csv                        (results.write_proteins)

Requires the rba_gurobi conda environment (rbapy 3.0 + gurobipy).
"""

import argparse


def solve_mu(model_path, verbose=False):
    import rba
    model = rba.RbaModel.from_xml(model_path)
    results = model.solve(lp_solver="gurobi", mu_min=0., mu_max=2.5,
                          bissection_tol=1e-4, verbose=verbose,
                          solve_grid=False)
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model_dir", help="Path to the RBA model directory")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    print(f"Loading model: {args.model_dir}")
    results = solve_mu(args.model_dir, verbose=args.verbose)
    print(f"mu_opt = {results.mu_opt:.6f} h^-1")

    # rba 3.0 API: the three writers land in <model_dir>/outputs/
    results.write(args.model_dir)
    results.write_fluxes(args.model_dir)
    results.write_proteins(args.model_dir)
    print(f"Outputs written to {_os.path.join(args.model_dir, 'outputs')}")


if __name__ == "__main__":
    main()
