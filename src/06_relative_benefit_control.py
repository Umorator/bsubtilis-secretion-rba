# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Script: amino_acid_supplementation_single_protein.py

Purpose: Test a single protein (Lysine) at 0 concentration and supplement
         each amino acid one at a time to find which rescues growth.
         Calculates relative benefit for each amino acid.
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
print("AMINO ACID SUPPLEMENTATION - SINGLE PROTEIN (LYSINE AT 0)")
print("=" * 80)
print(f"Source model: {model_path}")
print(f"Output: {output_folder}")

# POI concentrations - ONLY 0 for Lysine
POI_CONCENTRATIONS = [0.0]

# Only test Lysine (K)
HOMOPOLYPEPTIDE_TO_TEST = 'K'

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
    'A': 'Alanine', 'C': 'Cysteine', 'D': 'Aspartate', 'E': 'Glutamate', 'F': 'Phenylalanine',
    'G': 'Glycine', 'H': 'Histidine', 'I': 'Isoleucine', 'K': 'Lysine', 'L': 'Leucine',
    'M': 'Methionine', 'N': 'Asparagine', 'P': 'Proline', 'Q': 'Glutamine', 'R': 'Arginine',
    'S': 'Serine', 'T': 'Threonine', 'V': 'Valine', 'W': 'Tryptophan', 'Y': 'Tyrosine'
}

# Reverse mapping: three-letter to one-letter
THREE_TO_ONE = {v: k for k, v in AA_MAP.items()}

# Fixed parameters
SECRETION_FRACTION = 0.1
MEMBRANE_FRACTION = 0.2
CYTOPLASM_FRACTION = 1.0 - SECRETION_FRACTION - MEMBRANE_FRACTION
SUPPLEMENT_CONCENTRATION = 10
MAX_RETRIES = 2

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

def run_single_protein_supplementation():
    """
    Run supplementation screen for a single protein (Lysine) at POI = 0.
    Tests each amino acid individually.
    """
    
    # Initialize results dictionary
    results = {}
    
    total_supplements = 1 + len(AA_THREE_LETTER)  # NONE + 20
    total_runs = total_supplements
    
    print(f"\n{'='*60}")
    print(f"RUNNING SUPPLEMENTATION SCREEN FOR LYSINE")
    print(f"Homopolypeptide: {HOMOPOLYPEPTIDE_TO_TEST} ({AA_NAMES[HOMOPOLYPEPTIDE_TO_TEST]})")
    print(f"POI: 0.0")
    print(f"Supplements: {total_supplements} (NONE + 20)")
    print(f"Total runs: {total_runs}")
    print(f"{'='*60}")
    print(f"NOTE: Each simulation supplements ONLY ONE amino acid at a time")
    print(f"{'='*60}")
    
    print(f"\n{'='*60}")
    print(f"📌 Testing: {HOMOPOLYPEPTIDE_TO_TEST} ({AA_NAMES[HOMOPOLYPEPTIDE_TO_TEST]})")
    print(f"{'='*60}")
    
    # Create a fresh temp model
    temp_model_path = create_temp_model(model_path)
    print(f"📁 Temp model created")
    
    # Test POI = 0 with all supplements
    supplements = [None] + AA_THREE_LETTER
    total = len(supplements)
    
    for idx, supp_aa in enumerate(supplements, 1):
        # Use the three-letter code as the key (lowercase), or 'NONE'
        supp_key = supp_aa if supp_aa else 'NONE'
        supp_display = supp_aa.upper() if supp_aa else 'NONE'
        print(f"    [{idx:2d}/{total}] {supp_display:4s}...", end=" ", flush=True)
        
        # Debug first few runs
        debug = idx <= 3
        
        mu = None
        for attempt in range(MAX_RETRIES):
            mu = run_simulation(temp_model_path, HOMOPOLYPEPTIDE_TO_TEST, 0.0, supp_aa, 
                               verbose=False, debug=debug)
            if mu is not None:
                break
            time.sleep(0.5)
        
        if mu is not None:
            print(f"✅ μ = {mu:.6f}")
        else:
            print(f"❌ infeasible")
        
        # Store with the correct key
        results[supp_key] = mu
    
    # Clean up
    cleanup_temp_model(temp_model_path)
    print(f"🧹 Temp model cleaned up")
    
    return results

def calculate_relative_benefit(results):
    """
    Calculate relative benefit from amino acid supplementation results.
    
    Relative Benefit = (Growth_rate_with_supplement - Growth_rate_without_supplement) / Growth_rate_without_supplement
    
    Parameters:
    -----------
    results : dict
        Dictionary with supplement as key and growth rate as value
        Example: {'NONE': 0.123, 'ala': 0.456, 'arg': 0.789, ...}
    
    Returns:
    --------
    dict : Dictionary with one-letter amino acid code as key and relative benefit as value
    """
    
    # Get the no-supplement growth rate (baseline)
    baseline_rate = results.get('NONE', 0.0)
    
    # If baseline is 0 or very small, handle it carefully
    if baseline_rate < 1e-10:
        print("Warning: Baseline growth rate is 0 or very small. Using absolute growth rates instead of relative.")
        # Use absolute growth rates as benefit
        relative_benefit = {}
        for aa, rate in results.items():
            if aa != 'NONE':
                # Convert three-letter to one-letter
                one_letter = THREE_TO_ONE.get(aa, aa)
                relative_benefit[one_letter] = rate
        return relative_benefit
    
    # Calculate relative benefit for each amino acid
    relative_benefit = {}
    for aa, rate in results.items():
        if aa != 'NONE':
            # Convert three-letter to one-letter
            one_letter = THREE_TO_ONE.get(aa, aa)
            # Relative benefit = (growth_with_supplement - growth_without) / growth_without
            if rate is not None and not np.isnan(rate):
                relative_benefit[one_letter] = (rate - baseline_rate) / baseline_rate
            else:
                relative_benefit[one_letter] = -1.0  # Infeasible
    
    return relative_benefit

def create_results_plot(results, output_folder):
    """Create a bar plot of the results."""
    
    # Convert to DataFrame for easy plotting
    df = pd.DataFrame({
        'Supplement': list(results.keys()),
        'Growth_Rate': list(results.values())
    })
    
    # Sort by growth rate (descending)
    df_sorted = df.sort_values('Growth_Rate', ascending=False)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))
    
    # Color code: NONE in red, others in blue
    colors = ['red' if x == 'NONE' else 'steelblue' for x in df_sorted['Supplement']]
    
    bars = ax.bar(df_sorted['Supplement'], df_sorted['Growth_Rate'], color=colors, 
                  edgecolor='black', linewidth=0.5)
    
    # Add value labels
    for bar, rate in zip(bars, df_sorted['Growth_Rate']):
        if not pd.isna(rate):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height + 0.005,
                    f'{rate:.3f}',
                    ha='center', va='bottom', fontsize=9)
    
    ax.set_xlabel('Supplemented Amino Acid', fontsize=12)
    ax.set_ylabel('Growth Rate (h⁻¹)', fontsize=12)
    ax.set_title(f'Growth Rate with Single Amino Acid Supplementation\nLysine Homopolypeptide (POI = 0)', 
                 fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3, axis='y')
    ax.set_xticklabels(df_sorted['Supplement'], rotation=45, ha='right')
    
    # Add legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor='red', label='No Supplement'),
                      Patch(facecolor='steelblue', label='Supplemented')]
    ax.legend(handles=legend_elements, loc='upper right')
    
    plt.tight_layout()
    output_path = os.path.join(output_folder, 'lysine_supplementation_results.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Results plot saved: {output_path}")
    
    return df_sorted

def create_relative_benefit_plot(relative_benefit, output_folder):
    """Create a bar plot of relative benefit values."""
    
    # Convert to DataFrame
    df = pd.DataFrame({
        'Amino_Acid': list(relative_benefit.keys()),
        'Relative_Benefit': list(relative_benefit.values())
    })
    
    # Sort by relative benefit (descending)
    df_sorted = df.sort_values('Relative_Benefit', ascending=False)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))
    
    # Color code: positive = green, negative/zero = red
    colors = ['#2ecc71' if x > 0 else '#e74c3c' if x < 0 else '#95a5a6' 
              for x in df_sorted['Relative_Benefit']]
    
    bars = ax.bar(df_sorted['Amino_Acid'], df_sorted['Relative_Benefit'], color=colors, 
                  edgecolor='black', linewidth=0.5)
    
    # Add value labels
    for bar, value in zip(bars, df_sorted['Relative_Benefit']):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height + (0.01 if height >= 0 else -0.01),
                f'{value:.3f}',
                ha='center', va='bottom' if height >= 0 else 'top', fontsize=9)
    
    ax.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
    ax.set_xlabel('Amino Acid', fontsize=12)
    ax.set_ylabel('Relative Benefit', fontsize=12)
    ax.set_title(f'Relative Benefit of Amino Acid Supplementation\nLysine Homopolypeptide (POI = 0)', 
                 fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3, axis='y')
    
    # Add legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor='#2ecc71', label='Positive Benefit'),
                      Patch(facecolor='#e74c3c', label='Negative Benefit'),
                      Patch(facecolor='#95a5a6', label='No Benefit')]
    ax.legend(handles=legend_elements, loc='upper right')
    
    plt.tight_layout()
    output_path = os.path.join(output_folder, 'relative_benefit_plot.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Relative benefit plot saved: {output_path}")
    
    return df_sorted

def create_summary_table(results, output_folder):
    """Create a summary table with rankings and relative benefit."""
    
    # Calculate relative benefit
    relative_benefit = calculate_relative_benefit(results)
    
    # Convert results to DataFrame
    df = pd.DataFrame({
        'Supplement': list(results.keys()),
        'Growth_Rate': list(results.values())
    })
    
    # Add one-letter code, full name, and relative benefit
    def get_aa_info(supp):
        if supp == 'NONE':
            return 'NONE', 'No Supplement', 0.0
        else:
            one_letter = THREE_TO_ONE.get(supp, supp)
            name = AA_NAMES.get(one_letter, supp)
            benefit = relative_benefit.get(one_letter, 0.0)
            return one_letter, name, benefit
    
    df['One_Letter'] = df['Supplement'].apply(lambda x: get_aa_info(x)[0])
    df['AA_Name'] = df['Supplement'].apply(lambda x: get_aa_info(x)[1])
    df['Relative_Benefit'] = df['Supplement'].apply(lambda x: get_aa_info(x)[2])
    
    # Add ranking based on growth rate
    df_sorted = df.sort_values('Growth_Rate', ascending=False).reset_index(drop=True)
    df_sorted['Rank'] = df_sorted.index + 1
    
    # Reorder columns
    df_sorted = df_sorted[['Rank', 'Supplement', 'One_Letter', 'AA_Name', 'Growth_Rate', 'Relative_Benefit']]
    
    # Save to CSV
    output_csv = os.path.join(output_folder, 'lysine_supplementation_results.csv')
    df_sorted.to_csv(output_csv, index=False)
    print(f"  ✓ Results saved: {output_csv}")
    
    # Print summary
    print("\n" + "=" * 60)
    print("SUMMARY OF RESULTS WITH RELATIVE BENEFIT")
    print("=" * 60)
    
    # Check if no supplement works
    no_supp_row = df[df['Supplement'] == 'NONE']
    if len(no_supp_row) > 0:
        no_supp = no_supp_row['Growth_Rate'].values[0]
        print(f"\nNo supplementation: {no_supp if not pd.isna(no_supp) else 'infeasible'}")
    
    # Best and worst supplements
    df_no_none = df[df['Supplement'] != 'NONE'].dropna(subset=['Growth_Rate'])
    if len(df_no_none) > 0:
        best = df_no_none.loc[df_no_none['Growth_Rate'].idxmax()]
        worst = df_no_none.loc[df_no_none['Growth_Rate'].idxmin()]
        
        print(f"\n✅ BEST supplement: {best['Supplement']} ({best['AA_Name']})")
        print(f"   Growth rate: {best['Growth_Rate']:.6f} h⁻¹")
        print(f"   Relative benefit: {best['Relative_Benefit']:.4f}")
        
        print(f"\n❌ WORST supplement: {worst['Supplement']} ({worst['AA_Name']})")
        print(f"   Growth rate: {worst['Growth_Rate']:.6f} h⁻¹")
        print(f"   Relative benefit: {worst['Relative_Benefit']:.4f}")
        
        # Top 5 by relative benefit
        print(f"\n🏆 TOP 5 BY RELATIVE BENEFIT:")
        top5_benefit = df_no_none.nlargest(5, 'Relative_Benefit')
        for i, row in top5_benefit.iterrows():
            print(f"   {row['Supplement']} ({row['AA_Name']}): {row['Relative_Benefit']:.4f}")
        
        # Check if any supplement outperforms no supplement
        if len(no_supp_row) > 0 and not pd.isna(no_supp):
            better_than_none = df_no_none[df_no_none['Growth_Rate'] > no_supp]
            print(f"\n📊 Supplements that outperform no supplementation: {len(better_than_none)}/{len(df_no_none)}")
            if len(better_than_none) > 0:
                print("   " + ", ".join([f"{row['Supplement']} ({row['AA_Name']})" 
                                        for _, row in better_than_none.iterrows()]))
    
    return df_sorted, relative_benefit

# ============================================
# MAIN
# ============================================

def main():
    print("\n" + "=" * 80)
    print("RUNNING SUPPLEMENTATION SCREEN FOR LYSINE (POI = 0)")
    print("=" * 80)
    print(f"Source model: {model_path}")
    print(f"Homopolypeptide: {HOMOPOLYPEPTIDE_TO_TEST} ({AA_NAMES[HOMOPOLYPEPTIDE_TO_TEST]})")
    print(f"Supplements: {len(AA_THREE_LETTER)} + NONE")
    print(f"POI: 0.0")
    print(f"Total simulations: {1 + len(AA_THREE_LETTER)}")
    print("=" * 80)
    print("⚠️  Testing ONLY Lysine at POI = 0")
    print("=" * 80)
    
    start_time = time.time()
    
    # Run the supplementation screen for a single protein
    results = run_single_protein_supplementation()
    
    # Calculate relative benefit
    relative_benefit = calculate_relative_benefit(results)
    
    # Print relative benefit values in alphabetical order
    print("\n" + "=" * 60)
    print("RELATIVE BENEFIT VALUES (Alphabetical Order)")
    print("=" * 60)
    for aa in AA_ONE_LETTER:
        print(f"  {aa}: {relative_benefit.get(aa, 0.0):.4f}")
    
    # Create results plot (growth rates)
    print("\n" + "=" * 60)
    print("CREATING GROWTH RATE PLOT")
    print("=" * 60)
    df_sorted = create_results_plot(results, output_folder)
    
    # Create relative benefit plot
    print("\n" + "=" * 60)
    print("CREATING RELATIVE BENEFIT PLOT")
    print("=" * 60)
    df_benefit = create_relative_benefit_plot(relative_benefit, output_folder)
    
    # Create summary table with relative benefit
    print("\n" + "=" * 60)
    print("CREATING SUMMARY TABLE")
    print("=" * 60)
    summary_df, relative_benefit = create_summary_table(results, output_folder)
    
    elapsed = time.time() - start_time
    print(f"\n⏱️  Total time: {elapsed/60:.1f} minutes")
    
    # Print summary
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)
    
    feasible = sum(1 for v in results.values() if not pd.isna(v))
    total = len(results)
    
    print(f"\nFeasible: {feasible}/{total} ({feasible/total*100:.1f}%)")
    
    # Find best supplement
    valid_results = {k: v for k, v in results.items() if not pd.isna(v)}
    if valid_results:
        best_supp = max(valid_results, key=valid_results.get)
        best_rate = valid_results[best_supp]
        print(f"\n✅ Best supplement: {best_supp}")
        print(f"   Growth rate: {best_rate:.6f} h⁻¹")
        
        # Find best relative benefit
        best_benefit_aa = max(relative_benefit, key=relative_benefit.get)
        best_benefit = relative_benefit[best_benefit_aa]
        print(f"\n✅ Best relative benefit: {best_benefit_aa} ({best_benefit:.4f})")
    
    # Save relative benefit to CSV in alphabetical order
    alphabet_order = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 
                      'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']
    
    benefit_data = []
    for aa in alphabet_order:
        benefit_data.append({
            'Amino_Acid': aa,
            'Relative_Benefit': relative_benefit.get(aa, 0.0)
        })
    
    benefit_df = pd.DataFrame(benefit_data)
    benefit_csv = os.path.join(output_folder, 'relative_benefit_values.csv')
    benefit_df.to_csv(benefit_csv, index=False)
    print(f"\n📁 Relative benefit values saved (alphabetical order): {benefit_csv}")
    
    print("\n" + "=" * 80)
    print("✅ AMINO ACID SUPPLEMENTATION SCREEN COMPLETE!")
    print(f"📁 Output folder: {output_folder}")
    print("=" * 80)

if __name__ == "__main__":
    main()