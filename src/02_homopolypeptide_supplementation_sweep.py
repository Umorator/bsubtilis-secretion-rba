# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Script: amino_acid_supplementation_heatmaps.py

Purpose: Generate 20×20 heatmaps showing growth rates for each homopolypeptide
         supplemented with each of the 20 amino acids.
"""

import os
import time
import shutil
import tempfile
import warnings
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# Import modules
from utils.subcellular_fractions_changer import SubcellularFractionsChanger
from utils.POI_concentration_changer import POIConcentrationChanger
from utils.homopolypeptide_builder import HomopolypeptideBuilder
from utils.aminoacid_supplementater import AminoAcidSupplementation

warnings.filterwarnings('ignore')

# ============================================
# CONFIGURATION
# ============================================

model_path = _rp(r"data\M_base")
output_folder = _rp(r"outputs\aa_supplementation")
os.makedirs(output_folder, exist_ok=True)

print("=" * 80)
print("AMINO ACID SUPPLEMENTATION HEATMAPS (DEBUG MODE)")
print("=" * 80)
print(f"Source model: {model_path}")
print(f"Output: {output_folder}")

# POI concentrations
POI_CONCENTRATIONS = [0.001, 0.01]

# All 20 amino acids
AA_ONE_LETTER = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
                 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']

AA_THREE_LETTER = ['ala', 'arg', 'asn', 'asp', 'cys', 'gln', 'glu', 'gly',
                   'his', 'ile', 'leu', 'lys', 'met', 'phe', 'pro', 'ser',
                   'thr', 'trp', 'tyr', 'val']

AA_MAP = {
    'A': 'ala', 'C': 'cys', 'D': 'asp', 'E': 'glu', 'F': 'phe',
    'G': 'gly', 'H': 'his', 'I': 'ile', 'K': 'lys', 'L': 'leu',
    'M': 'met', 'N': 'asn', 'P': 'pro', 'Q': 'gln', 'R': 'arg',
    'S': 'ser', 'T': 'thr', 'V': 'val', 'W': 'trp', 'Y': 'tyr'
}

AA_NAMES = {
    'A': 'Ala', 'C': 'Cys', 'D': 'Asp', 'E': 'Glu', 'F': 'Phe',
    'G': 'Gly', 'H': 'His', 'I': 'Ile', 'K': 'Lys', 'L': 'Leu',
    'M': 'Met', 'N': 'Asn', 'P': 'Pro', 'Q': 'Gln', 'R': 'Arg',
    'S': 'Ser', 'T': 'Thr', 'V': 'Val', 'W': 'Trp', 'Y': 'Tyr'
}

# Fixed parameters
SECRETION_FRACTION = 0.1
MEMBRANE_FRACTION = 0.2
CYTOPLASM_FRACTION = 1.0 - SECRETION_FRACTION - MEMBRANE_FRACTION
SUPPLEMENT_CONCENTRATION = 10
MAX_RETRIES = 2

# ============================================
# DEBUG FUNCTION: Read current settings from XML
# ============================================

def read_current_settings(model_path):
    """Read and print current model settings."""
    import xml.etree.ElementTree as ET
    
    print("\n" + "=" * 60)
    print("CURRENT MODEL SETTINGS")
    print("=" * 60)
    
    # Read parameters.xml
    params_file = os.path.join(model_path, 'parameters.xml')
    if os.path.exists(params_file):
        tree = ET.parse(params_file)
        root = tree.getroot()
        
        for func in root.findall('.//function'):
            func_id = func.get('id')
            if func_id == 'homopolypeptide':
                for param in func.findall('.//parameter'):
                    if param.get('id') == 'CONSTANT':
                        print(f"  POI Concentration: {param.get('value')}")
            elif func_id == 'fraction_protein_Secreted':
                for param in func.findall('.//parameter'):
                    if param.get('id') == 'CONSTANT':
                        print(f"  Secretion Fraction: {param.get('value')}")
            elif func_id == 'fraction_protein_Cytoplasm':
                for param in func.findall('.//parameter'):
                    if param.get('id') == 'CONSTANT':
                        print(f"  Cytoplasm Fraction: {param.get('value')}")
    
    # Read proteins.xml
    proteins_file = os.path.join(model_path, 'proteins.xml')
    if os.path.exists(proteins_file):
        tree = ET.parse(proteins_file)
        root = tree.getroot()
        
        for macromolecule in root.findall('.//macromolecule'):
            if macromolecule.get('id') == 'homopolypeptide_loc_Cytoplasm':
                print(f"  Compartment: {macromolecule.get('compartment')}")
                print("  Composition:")
                for comp_ref in macromolecule.findall('.//componentReference'):
                    comp_id = comp_ref.get('component')
                    stoich = float(comp_ref.get('stoichiometry'))
                    if stoich > 0:
                        print(f"    {comp_id}: {stoich:.0f}")
    
    # Read medium.tsv
    medium_file = os.path.join(model_path, 'medium.tsv')
    if os.path.exists(medium_file):
        df = pd.read_csv(medium_file, sep='\t')
        print("  Amino Acid Supplementation:")
        for aa, met in AminoAcidSupplementation.AA_TO_METABOLITE.items():
            if met in df['Metabolite'].values:
                conc = df.loc[df['Metabolite'] == met, 'Concentration'].values[0]
                if conc > 0:
                    print(f"    {aa.upper()}: {conc} mM")
    
    print("=" * 60)

# ============================================
# FUNCTIONS
# ============================================

def create_temp_model(source_path):
    """Create a temporary copy of the model."""
    temp_dir = tempfile.mkdtemp(prefix="rba_model_")
    temp_model_path = os.path.join(temp_dir, "model")
    shutil.copytree(source_path, temp_model_path)
    return temp_model_path

def cleanup_temp_model(temp_path):
    """Clean up temporary model."""
    if temp_path and os.path.exists(temp_path):
        try:
            parent_dir = os.path.dirname(temp_path)
            shutil.rmtree(parent_dir, ignore_errors=True)
        except:
            pass

def run_simulation(model_path, homopolypeptide_aa, poi_value, supplement_aa, verbose=False, debug=False):
    """
    Run a single simulation.
    """
    try:
        # 1. Set POI concentration
        poi_changer = POIConcentrationChanger(model_path, auto_backup=False)
        poi_changer.set_poi(poi_value)
        poi_changer.apply()
        
        # 2. Set homopolypeptide composition
        builder = HomopolypeptideBuilder(model_path, auto_backup=False)
        builder.set_homopolypeptide(homopolypeptide_aa, length=320)
        builder.apply()
        
        # 3. Set secretion fraction
        frac_changer = SubcellularFractionsChanger(model_path, auto_backup=False)
        frac_changer.set_fractions(
            sec=SECRETION_FRACTION,
            membrane=MEMBRANE_FRACTION,
            cytoplasm=CYTOPLASM_FRACTION
        )
        frac_changer.apply()
        
        # 4. Set amino acid supplementation
        supp_changer = AminoAcidSupplementation(model_path, auto_backup=False)
        if supplement_aa:
            supp_changer.set_supplementation(supplement_aa, concentration=SUPPLEMENT_CONCENTRATION)
        else:
            supp_changer.set_supplementation(None)
        supp_changer.apply()
        
        # DEBUG: Print settings
        if debug:
            print(f"\n  >>> DEBUG: Running simulation with:")
            print(f"      Homopolypeptide: {homopolypeptide_aa} ({AA_NAMES[homopolypeptide_aa]})")
            print(f"      POI: {poi_value}")
            print(f"      Supplement: {supplement_aa if supplement_aa else 'NONE'}")
            read_current_settings(model_path)
        
        # 5. Run RBA
        import rba
        model = rba.RbaModel.from_xml(model_path)
        results = model.solve(
            lp_solver="gurobi",
            mu_min=0.,
            mu_max=2.5,
            bissection_tol=1e-4,
            verbose=verbose,
            solve_grid=False
        )
        
        return results.mu_opt
        
    except Exception as e:
        if verbose or debug:
            print(f"    Error: {str(e)}")
        return None

def run_homopolypeptide_sweep(temp_model_path, homopolymer_aa, poi_value, debug_first=False):
    """
    Run all supplementations for a single homopolypeptide at a given POI.
    """
    print(f"\n  🔬 POI = {poi_value}")
    print("  " + "-" * 50)
    
    results = {}
    supplements = [None] + AA_THREE_LETTER
    total = len(supplements)
    
    for idx, supp_aa in enumerate(supplements, 1):
        # Use the three-letter code as the key (lowercase), or 'NONE'
        supp_key = supp_aa if supp_aa else 'NONE'
        supp_display = supp_aa.upper() if supp_aa else 'NONE'
        print(f"    [{idx:2d}/{total}] {supp_display:4s}...", end=" ", flush=True)
        
        # Debug first few runs
        debug = debug_first and idx <= 3
        
        mu = None
        for attempt in range(MAX_RETRIES):
            mu = run_simulation(temp_model_path, homopolymer_aa, poi_value, supp_aa, 
                               verbose=False, debug=debug)
            if mu is not None:
                break
            time.sleep(0.5)
        
        if mu is not None:
            print(f"✅ μ = {mu:.6f}")
        else:
            print(f"❌ infeasible")
        
        # Store with the correct key (lowercase three-letter code)
        results[supp_key] = mu
    
    return results

def run_full_supplementation_sweep():
    """
    Run the full 20×20 supplementation sweep for both POI levels.
    """
    
    # Initialize results DataFrames - dynamically create based on POI_CONCENTRATIONS
    results_dfs = {}
    
    total_homopolymers = len(AA_ONE_LETTER)
    total_supplements = 1 + len(AA_THREE_LETTER)
    total_runs = total_homopolymers * total_supplements * len(POI_CONCENTRATIONS)
    
    print(f"\n{'='*60}")
    print(f"RUNNING FULL SWEEP")
    print(f"Homopolypeptides: {total_homopolymers}")
    print(f"Supplements per homopolypeptide: {total_supplements} (NONE + 20)")
    print(f"POI levels: {len(POI_CONCENTRATIONS)}")
    print(f"Total runs: {total_runs}")
    print(f"{'='*60}")
    
    # Create a DataFrame for each POI concentration
    for poi in POI_CONCENTRATIONS:
        df = pd.DataFrame(index=AA_ONE_LETTER, columns=['NONE'] + AA_THREE_LETTER)
        results_dfs[poi] = df
    
    for homopolymer_aa in AA_ONE_LETTER:
        print(f"\n{'='*60}")
        print(f"📌 Homopolypeptide: {homopolymer_aa} ({AA_NAMES[homopolymer_aa]})")
        print(f"{'='*60}")
        
        # Run for each POI concentration
        for poi_idx, poi_value in enumerate(POI_CONCENTRATIONS):
            # Create a fresh temp model for this POI level
            temp_model_path = create_temp_model(model_path)
            print(f"📁 Temp model created for POI={poi_value}")
            
            # Debug first few runs only for the first POI level
            debug_first = (poi_idx == 0)
            
            # Run the sweep for this POI
            results = run_homopolypeptide_sweep(temp_model_path, homopolymer_aa, poi_value, debug_first=debug_first)
            
            # Store results in the appropriate DataFrame
            for supp, mu in results.items():
                results_dfs[poi_value].loc[homopolymer_aa, supp] = mu
            
            # Clean up
            cleanup_temp_model(temp_model_path)
            print(f"🧹 Temp model cleaned up")
    
    return results_dfs

def create_heatmap(results_df, poi_value, output_folder):
    """Create professional heatmap with dynamic color scaling."""
    data = results_df.astype(float)
    
    # Get min and max values (ignore NaN)
    valid_data = data.values[~np.isnan(data.values)]
    if len(valid_data) > 0:
        vmin = valid_data.min()
        vmax = valid_data.max()
        # Add a small buffer for better visualization
        vmin = max(0, vmin - 0.02)  # Don't go below 0
        vmax = vmax + 0.02
    else:
        vmin = 0
        vmax = 0.7
    
    # Create column labels for display (uppercase three-letter codes)
    col_labels = ['NONE'] + [aa.upper() for aa in AA_THREE_LETTER]
    
    fig, ax = plt.subplots(figsize=(18, 14))
    
    sns.heatmap(data,
                annot=True,
                fmt='.3f',
                cmap='RdYlGn',
                cbar_kws={'label': 'Growth Rate (h⁻¹)'},
                linewidths=0.5,
                linecolor='white',
                ax=ax,
                square=True,
                vmin=vmin,
                vmax=vmax,
                annot_kws={'size': 8})
    
    poi_label = f"POI = {poi_value}"
    ax.set_title(f'Amino Acid Supplementation Screen\n{poi_label}\n(Scale: {vmin:.3f} - {vmax:.3f} h⁻¹)', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.set_xlabel('Supplemented Amino Acid', fontsize=12)
    ax.set_ylabel('Homopolypeptide Produced', fontsize=12)
    
    # Set x-tick labels to uppercase
    ax.set_xticklabels(col_labels, rotation=45, ha='right', fontsize=9)
    
    # Set y-tick labels with amino acid names
    y_labels = [f"{aa} ({AA_NAMES[aa]})" for aa in AA_ONE_LETTER]
    ax.set_yticklabels(y_labels, rotation=0, fontsize=9)
    
    if data.isna().any().any():
        ax.text(0.5, -0.06, 'Gray = infeasible', 
                transform=ax.transAxes, ha='center', 
                fontsize=10, style='italic', color='gray')
    
    plt.tight_layout()
    
    # Use the actual POI value in the filename
    poi_clean = f"POI_{poi_value:.6f}".replace('.', '_')
    output_path = os.path.join(output_folder, f'heatmap_{poi_clean}.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Heatmap saved: {output_path}")

def create_comparison_heatmap(results_dfs, output_folder):
    """Create comparison heatmap showing difference between POI levels."""
    # Use the first two POI concentrations for comparison
    poi_values = sorted(results_dfs.keys())
    if len(poi_values) < 2:
        print("  ⚠️ Need at least 2 POI concentrations for comparison heatmap")
        return
    
    poi_low = poi_values[0]
    poi_high = poi_values[1]
    
    df_low = results_dfs[poi_low]
    df_high = results_dfs[poi_high]
    
    diff_df = df_high.astype(float) - df_low.astype(float)
    
    # Get min and max difference values (ignore NaN)
    valid_data = diff_df.values[~np.isnan(diff_df.values)]
    if len(valid_data) > 0:
        max_abs = max(abs(valid_data.min()), abs(valid_data.max()))
        # Add a small buffer
        vmin = -max_abs - 0.02
        vmax = max_abs + 0.02
    else:
        vmin = -0.3
        vmax = 0.3
    
    col_labels = ['NONE'] + [aa.upper() for aa in AA_THREE_LETTER]
    
    fig, ax = plt.subplots(figsize=(18, 14))
    
    sns.heatmap(diff_df,
                annot=True,
                fmt='+.3f',
                cmap='RdBu_r',
                cbar_kws={'label': 'Growth Rate Difference (High - Low)'},
                linewidths=0.5,
                linecolor='white',
                ax=ax,
                square=True,
                center=0,
                vmin=vmin,
                vmax=vmax,
                annot_kws={'size': 8})
    
    ax.set_title(f'Amino Acid Supplementation Screen\nDifference: POI {poi_high} - POI {poi_low}\n(Scale: {vmin:.3f} - {vmax:.3f} h⁻¹)', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.set_xlabel('Supplemented Amino Acid', fontsize=12)
    ax.set_ylabel('Homopolypeptide Produced', fontsize=12)
    
    ax.set_xticklabels(col_labels, rotation=45, ha='right', fontsize=9)
    
    y_labels = [f"{aa} ({AA_NAMES[aa]})" for aa in AA_ONE_LETTER]
    ax.set_yticklabels(y_labels, rotation=0, fontsize=9)
    
    plt.tight_layout()
    
    output_path = os.path.join(output_folder, 'heatmap_comparison.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Comparison heatmap saved: {output_path}")
    
    return diff_df

def generate_summary(results_dfs, output_folder):
    """Generate summary statistics with min/max values."""
    summary_data = []
    
    # Get the first POI concentration for comparison
    poi_values = sorted(results_dfs.keys())
    
    for homopolymer in AA_ONE_LETTER:
        row_data = {'Homopolypeptide': homopolymer, 'Name': AA_NAMES[homopolymer]}
        
        for poi in poi_values:
            df = results_dfs[poi]
            row = df.loc[homopolymer].astype(float)
            
            row_data[f'Best_Supplement_POI_{poi}'] = row.idxmax() if not row.isna().all() else 'N/A'
            row_data[f'Best_Growth_POI_{poi}'] = row.max() if not row.isna().all() else np.nan
            row_data[f'Worst_Growth_POI_{poi}'] = row.min() if not row.isna().all() else np.nan
            row_data[f'Feasible_POI_{poi}'] = row.notna().sum()
        
        summary_data.append(row_data)
    
    summary_df = pd.DataFrame(summary_data)
    summary_df.to_csv(os.path.join(output_folder, 'summary_statistics.csv'), index=False)
    print(f"  ✓ Summary statistics saved")
    
    # Print overall min/max for each POI
    print("\n  Overall min/max values:")
    for poi in poi_values:
        df = results_dfs[poi]
        valid_data = df.values[~np.isnan(df.values)]
        if len(valid_data) > 0:
            print(f"    POI {poi}: min = {valid_data.min():.4f}, max = {valid_data.max():.4f}")
    
    return summary_df

def save_results(results_dfs, output_folder):
    """Save results to CSV for each POI concentration."""
    for poi, df in results_dfs.items():
        poi_clean = f"POI_{poi:.6f}".replace('.', '_')
        output_path = os.path.join(output_folder, f'heatmap_{poi_clean}.csv')
        df.to_csv(output_path)
        print(f"  ✓ Results saved: {output_path}")

# ============================================
# MAIN
# ============================================

def main():
    print("\n" + "=" * 80)
    print("RUNNING 20×20 SUPPLEMENTATION SCREEN (WITH DEBUG)")
    print("=" * 80)
    print(f"Source model: {model_path}")
    print(f"Homopolypeptides: {len(AA_ONE_LETTER)} (A through Y)")
    print(f"Supplements: {len(AA_THREE_LETTER)} + NONE")
    print(f"POI levels: {len(POI_CONCENTRATIONS)}")
    print(f"Total simulations: {len(AA_ONE_LETTER) * (1 + len(AA_THREE_LETTER)) * len(POI_CONCENTRATIONS)}")
    print("=" * 80)
    print("⚠️  Debug mode: First 3 runs of the first POI level will print settings")
    print("=" * 80)
    
    start_time = time.time()
    
    # Run the sweep
    results_dfs = run_full_supplementation_sweep()
    
    # Save results
    print("\n" + "=" * 60)
    print("SAVING RESULTS")
    print("=" * 60)
    save_results(results_dfs, output_folder)
    
    # Create heatmaps for each POI concentration
    print("\n" + "=" * 60)
    print("CREATING HEATMAPS")
    print("=" * 60)
    for poi, df in results_dfs.items():
        create_heatmap(df, poi, output_folder)
    
    # Create comparison heatmap (if at least 2 POI levels)
    if len(POI_CONCENTRATIONS) >= 2:
        print("\n" + "=" * 60)
        print("CREATING COMPARISON HEATMAP")
        print("=" * 60)
        create_comparison_heatmap(results_dfs, output_folder)
    
    # Generate summary
    print("\n" + "=" * 60)
    print("GENERATING SUMMARY STATISTICS")
    print("=" * 60)
    generate_summary(results_dfs, output_folder)
    
    elapsed = time.time() - start_time
    print(f"\n⏱️  Total time: {elapsed/60:.1f} minutes")
    
    # Print summary
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)
    
    for poi, df in results_dfs.items():
        feasible = df.notna().sum().sum()
        total = df.size
        print(f"\nPOI {poi}:")
        print(f"  Feasible: {feasible}/{total} ({feasible/total*100:.1f}%)")
    
    print("\n" + "=" * 80)
    print("✅ AMINO ACID SUPPLEMENTATION HEATMAPS COMPLETE!")
    print(f"📁 Output folder: {output_folder}")
    print("=" * 80)

if __name__ == "__main__":
    main()