# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Script: simulate_and_visualize_all_proteins.py

Purpose: 
1. Use pre-calculated frequencies from selected_proteins_frequencies.csv
2. Run RBA simulations for 4 proteins (Max, Min, Subtilisin, Proteome Average)
   with all 20 amino acid supplements
3. Generate results CSV and create figures
4. Run POI concentration sweep with fixed Asn supplementation for specific productivity analysis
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
import xml.etree.ElementTree as ET
from typing import Optional, Dict
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# Import RBA modules
from utils.subcellular_fractions_changer import SubcellularFractionsChanger
from utils.POI_concentration_changer import POIConcentrationChanger
from utils.aminoacid_supplementater import AminoAcidSupplementation
from utils.homopolypeptide_builder import HomopolypeptideBuilder

warnings.filterwarnings('ignore')

print("=" * 80)
print("SIMULATE AND VISUALIZE ALL PROTEINS")
print("=" * 80)

# ============================================
# CONFIGURATION
# ============================================

model_path = _rp(r"data\M_base")
output_folder = _rp(r"outputs\POIs_simulations_cosine_similarity")

# Create output folder with error handling
try:
    os.makedirs(output_folder, exist_ok=True)
    test_file = os.path.join(output_folder, 'test_write.txt')
    with open(test_file, 'w') as f:
        f.write('test')
    os.remove(test_file)
    print(f"✓ Output folder ready: {output_folder}")
except Exception as e:
    print(f"⚠️ Warning: Issue with output folder: {e}")
    output_folder = _rp(r"outputs\POIs_simulations_cosine_similarity")
    os.makedirs(output_folder, exist_ok=True)
    print(f"✓ Using alternative output folder: {output_folder}")

# Load the frequencies CSV (pre-calculated)
frequencies_csv_path = _rp(r"data\proteome\selected_proteins_frequencies.csv")

print(f"\nLoading frequencies from: {frequencies_csv_path}")
try:
    df_freq = pd.read_csv(frequencies_csv_path)
    print(f"  Rows: {len(df_freq)}")
    print(f"  Columns: {df_freq.columns.tolist()}")
except Exception as e:
    print(f"❌ Error loading frequencies CSV: {e}")
    print("Please check the file path and try again.")
    exit(1)

# ============================================
# DEFINE AMINO ACID MAPPINGS
# ============================================

AA_DISPLAY_ORDER = ['A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I', 'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V']

AA_THREE_LETTER_NAMES = {
    'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
    'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
    'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
    'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val'
}

AA_THREE_LETTER_DISPLAY = [AA_THREE_LETTER_NAMES[aa] for aa in AA_DISPLAY_ORDER]

AA_THREE_LETTER = {
    'A': 'ala', 'R': 'arg', 'N': 'asn', 'D': 'asp', 'C': 'cys',
    'Q': 'gln', 'E': 'glu', 'G': 'gly', 'H': 'his', 'I': 'ile',
    'L': 'leu', 'K': 'lys', 'M': 'met', 'F': 'phe', 'P': 'pro',
    'S': 'ser', 'T': 'thr', 'W': 'trp', 'Y': 'tyr', 'V': 'val'
}

AA_THREE_LETTER_LIST = [AA_THREE_LETTER[aa] for aa in AA_DISPLAY_ORDER]

AA_THREE_LETTER_SIM = ['ala', 'arg', 'asn', 'asp', 'cys', 'gln', 'glu', 'gly',
                       'his', 'ile', 'leu', 'lys', 'met', 'phe', 'pro', 'ser',
                       'thr', 'trp', 'tyr', 'val']

# Secretary Machinery target frequencies
target_freq = {
    'A': 0.068801667, 'R': 0.044815279, 'N': 0.039257058, 'D': 0.049725928,
    'C': 0.004201465, 'Q': 0.040629764, 'E': 0.0668671, 'G': 0.066106033,
    'H': 0.015674165, 'I': 0.069757469, 'L': 0.086760696, 'K': 0.130989049,
    'M': 0.032042001, 'F': 0.043575347, 'P': 0.026490615, 'S': 0.044951822,
    'T': 0.056481488, 'W': 0.008002415, 'Y': 0.026856425, 'V': 0.078014216
}

# Fixed parameters
POI_CONCENTRATION_B = 0.01  # For Part B (heatmap)
SECRETION_FRACTION = 0.1
MEMBRANE_FRACTION = 0.2
CYTOPLASM_FRACTION = 1.0 - SECRETION_FRACTION - MEMBRANE_FRACTION
SUPPLEMENT_CONCENTRATION = 10
MAX_RETRIES = 2
BIOLOGICAL_MIN_GROWTH_RATE = 0.2  # Minimum biologically feasible growth rate

# Categories to process
categories = ['Max_Similarity_Target', 'Min_Similarity_Target', 'Subtilisin_P04189', 'Proteome_Average']

category_display = {
    'Max_Similarity_Target': 'Most_Similar',
    'Min_Similarity_Target': 'Least_Similar',
    'Subtilisin_P04189': 'Subtilisin',
    'Proteome_Average': 'Proteome_Average'
}

category_colors = {
    'Max_Similarity_Target': '#2E86AB',
    'Min_Similarity_Target': '#A23B72',
    'Subtilisin_P04189': '#F39C12',
    'Proteome_Average': '#4A4A4A'
}

# ============================================
# EXTRACT PROTEIN DATA FROM FREQUENCIES CSV
# ============================================

def extract_protein_id(protein_id):
    """Extract the middle part of protein ID"""
    if '|' in str(protein_id):
        parts = str(protein_id).split('|')
        if len(parts) >= 2:
            return parts[1]
    return str(protein_id)

print("\n" + "=" * 60)
print("PROTEIN COMPOSITIONS (FROM PRE-CALCULATED FREQUENCIES)")
print("=" * 60)

protein_data = {}

for category in categories:
    freq_rows = df_freq[df_freq['Category'] == category]
    if freq_rows.empty:
        print(f"  ⚠️ Warning: '{category}' not found in frequencies CSV")
        continue
    
    display_name = category_display.get(category, category)
    
    composition = {}
    for aa in AA_DISPLAY_ORDER:
        col_name = f'freq_{aa}'
        if col_name in freq_rows.columns:
            composition[aa] = freq_rows.iloc[0][col_name]
        else:
            composition[aa] = 0
    
    composition_sim = {}
    for aa in ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']:
        col_name = f'freq_{aa}'
        if col_name in freq_rows.columns:
            composition_sim[aa] = freq_rows.iloc[0][col_name]
        else:
            composition_sim[aa] = 0
    
    protein_id = freq_rows.iloc[0]['Protein_ID']
    protein_short = extract_protein_id(protein_id)
    cosine = freq_rows.iloc[0]['Cosine_Similarity_Target'] if 'Cosine_Similarity_Target' in freq_rows.columns else 0
    
    if category == 'Proteome_Average':
        length = 320
    else:
        if 'Length' in freq_rows.columns:
            length_val = freq_rows.iloc[0]['Length']
            if pd.notna(length_val):
                length = int(length_val)
            else:
                length = 320
        else:
            length = 320
    
    protein_data[display_name] = {
        'category': category,
        'protein_id': protein_id,
        'protein_short': protein_short,
        'length': length,
        'cosine_similarity': cosine,
        'composition': composition,
        'composition_sim': composition_sim,
        'color': category_colors.get(category, '#808080')
    }
    
    print(f"\n{display_name}:")
    print(f"  Protein: {protein_id}")
    print(f"  Short ID: {protein_short}")
    print(f"  Length: {length}")
    print(f"  Cosine Similarity: {cosine:.6f}")

if len(protein_data) == 0:
    print("ERROR: No protein data loaded. Exiting.")
    exit(1)

# ============================================
# SIMULATION FUNCTIONS
# ============================================

def create_temp_model(source_path):
    """Create a temporary copy of the model."""
    temp_dir = tempfile.mkdtemp(prefix="rba_model_")
    
    for item in os.listdir(source_path):
        src_path = os.path.join(source_path, item)
        dst_path = os.path.join(temp_dir, item)
        if os.path.isdir(src_path):
            shutil.copytree(src_path, dst_path)
        else:
            shutil.copy2(src_path, dst_path)
    
    return temp_dir

def cleanup_temp_model(temp_path):
    """Clean up temporary model."""
    if temp_path and os.path.exists(temp_path):
        try:
            shutil.rmtree(temp_path, ignore_errors=True)
        except:
            pass

def run_simulation(model_path, protein_composition, protein_length, 
                   poi_value, supplement_aa, verbose=False, debug=False):
    """Run a single simulation using HomopolypeptideBuilder."""
    try:
        poi_changer = POIConcentrationChanger(model_path, auto_backup=False)
        poi_changer.set_poi(poi_value)
        poi_changer.apply()
        
        builder = HomopolypeptideBuilder(model_path, auto_backup=False)
        builder.set_composition(protein_composition, length=protein_length)
        builder.apply()
        
        frac_changer = SubcellularFractionsChanger(model_path, auto_backup=False)
        frac_changer.set_fractions(
            sec=SECRETION_FRACTION,
            membrane=MEMBRANE_FRACTION,
            cytoplasm=CYTOPLASM_FRACTION
        )
        frac_changer.apply()
        
        supp_changer = AminoAcidSupplementation(model_path, auto_backup=False)
        if supplement_aa:
            supp_changer.set_supplementation(supplement_aa, concentration=SUPPLEMENT_CONCENTRATION)
        else:
            supp_changer.set_supplementation(None)
        supp_changer.apply()
        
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

def run_simulation_with_poi_concentration(model_path, protein_composition, protein_length,
                                          poi_value, supplement_aa, supplement_concentration,
                                          verbose=False):
    """Run a single simulation with specific POI concentration and fixed supplement concentration."""
    try:
        poi_changer = POIConcentrationChanger(model_path, auto_backup=False)
        poi_changer.set_poi(poi_value)
        poi_changer.apply()
        
        builder = HomopolypeptideBuilder(model_path, auto_backup=False)
        builder.set_composition(protein_composition, length=protein_length)
        builder.apply()
        
        frac_changer = SubcellularFractionsChanger(model_path, auto_backup=False)
        frac_changer.set_fractions(
            sec=SECRETION_FRACTION,
            membrane=MEMBRANE_FRACTION,
            cytoplasm=CYTOPLASM_FRACTION
        )
        frac_changer.apply()
        
        supp_changer = AminoAcidSupplementation(model_path, auto_backup=False)
        if supplement_aa:
            supp_changer.set_supplementation(supplement_aa, concentration=supplement_concentration)
        else:
            supp_changer.set_supplementation(None)
        supp_changer.apply()
        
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
        if verbose:
            print(f"    Error: {str(e)}")
        return None

def run_full_supplementation_sweep():
    """Run the full supplementation sweep for all proteins at POI=0.01."""
    
    results_list = []
    
    total_proteins = len(protein_data)
    total_supplements = 1 + len(AA_THREE_LETTER_SIM)
    total_runs = total_proteins * total_supplements
    
    print(f"\n{'='*60}")
    print(f"RUNNING FULL SWEEP AT POI={POI_CONCENTRATION_B}")
    print(f"Proteins: {total_proteins}")
    print(f"Supplements per protein: {total_supplements} (NONE + 20)")
    print(f"Total runs: {total_runs}")
    print(f"{'='*60}")
    
    for protein_idx, (protein_key, data) in enumerate(protein_data.items(), 1):
        print(f"\n{'='*60}")
        print(f"📌 Protein {protein_idx}/{total_proteins}: {protein_key}")
        print(f"   {data['protein_id']}")
        print(f"   Short ID: {data['protein_short']}")
        print(f"   Length: {data['length']}")
        print(f"   Cosine Similarity: {data['cosine_similarity']:.6f}")
        print(f"{'='*60}")
        
        temp_model_path = create_temp_model(model_path)
        print(f"📁 Temp model created")
        
        supplements = [None] + AA_THREE_LETTER_SIM
        total = len(supplements)
        
        for idx, supp_aa in enumerate(supplements, 1):
            supp_key = supp_aa if supp_aa else 'NONE'
            supp_display = supp_aa.upper() if supp_aa else 'NONE'
            print(f"    [{idx:2d}/{total}] {supp_display:4s}...", end=" ", flush=True)
            
            mu = None
            for attempt in range(MAX_RETRIES):
                mu = run_simulation(temp_model_path, data['composition_sim'], 
                                  data['length'], POI_CONCENTRATION_B, supp_aa, 
                                  verbose=False, debug=False)
                if mu is not None:
                    break
                time.sleep(0.5)
            
            if mu is not None:
                print(f"✅ μ = {mu:.6f}")
            else:
                print(f"❌ infeasible")
            
            results_list.append({
                'Protein_Category': protein_key,
                'Protein_ID': data['protein_id'],
                'Protein_Short': data['protein_short'],
                'Length': data['length'],
                'Cosine_Similarity': data['cosine_similarity'],
                'Supplemented_AA': supp_key,
                'Growth_Rate': mu,
                'Growth_Rate_Normalized': mu / data['length'] if mu is not None else None
            })
        
        cleanup_temp_model(temp_model_path)
        print(f"🧹 Temp model cleaned up")
    
    return pd.DataFrame(results_list)

def run_poi_concentration_sweep():
    """Run POI concentration sweep with fixed Asn supplementation for all 4 proteins."""
    
    poi_concentrations = np.logspace(-4, 2, 20)  # 20 points from 1e-4 to 100
    
    results_list = []
    
    total_proteins = len(protein_data)
    total_concentrations = len(poi_concentrations)
    total_runs = total_proteins * total_concentrations
    
    print(f"\n{'='*60}")
    print(f"RUNNING POI CONCENTRATION SWEEP WITH ASN SUPPLEMENTATION")
    print(f"Proteins: {total_proteins}")
    print(f"POI concentrations: {total_concentrations} (0.0001 to 100 mmol/gDCW)")
    print(f"Asn supplementation: {SUPPLEMENT_CONCENTRATION} mM (fixed)")
    print(f"Total runs: {total_runs}")
    print(f"{'='*60}")
    
    for protein_idx, (protein_key, data) in enumerate(protein_data.items(), 1):
        print(f"\n{'='*60}")
        print(f"📌 Protein {protein_idx}/{total_proteins}: {protein_key}")
        print(f"   {data['protein_id']}")
        print(f"   Short ID: {data['protein_short']}")
        print(f"{'='*60}")
        
        temp_model_path = create_temp_model(model_path)
        print(f"📁 Temp model created")
        
        for conc_idx, poi_conc in enumerate(poi_concentrations, 1):
            print(f"    [{conc_idx:2d}/{total_concentrations}] POI = {poi_conc:.6f} mmol/gDCW...", end=" ", flush=True)
            
            mu = None
            for attempt in range(MAX_RETRIES):
                mu = run_simulation_with_poi_concentration(
                    temp_model_path, 
                    data['composition_sim'], 
                    data['length'], 
                    poi_conc,
                    'asn',
                    SUPPLEMENT_CONCENTRATION,
                    verbose=False
                )
                if mu is not None:
                    break
                time.sleep(0.5)
            
            if mu is not None:
                specific_productivity = mu * poi_conc
                is_biologically_feasible = mu >= BIOLOGICAL_MIN_GROWTH_RATE
                print(f"✅ μ = {mu:.6f}, SP = {specific_productivity:.6f}, {'FEASIBLE' if is_biologically_feasible else 'INFEASIBLE'}")
            else:
                specific_productivity = None
                is_biologically_feasible = False
                print(f"❌ infeasible")
            
            results_list.append({
                'Protein_Category': protein_key,
                'Protein_ID': data['protein_id'],
                'Protein_Short': data['protein_short'],
                'Length': data['length'],
                'Cosine_Similarity': data['cosine_similarity'],
                'POI_Concentration': poi_conc,
                'Growth_Rate': mu,
                'Specific_Productivity': specific_productivity,
                'Biologically_Feasible': is_biologically_feasible
            })
        
        cleanup_temp_model(temp_model_path)
        print(f"🧹 Temp model cleaned up")
    
    return pd.DataFrame(results_list)

# ============================================
# RUN SIMULATIONS
# ============================================

print("\n" + "=" * 80)
print("RUNNING RBA SIMULATIONS - PART A: FULL SUPPLEMENTATION SWEEP")
print("=" * 80)
print(f"POI concentration: {POI_CONCENTRATION_B} mmol/gDCW")
print(f"Total simulations: {len(protein_data) * (1 + len(AA_THREE_LETTER_SIM))}")

start_time = time.time()
results_df = run_full_supplementation_sweep()
elapsed = time.time() - start_time
print(f"\n⏱️  Simulation time: {elapsed/60:.1f} minutes")

# Save results
results_path = os.path.join(output_folder, f'supplementation_results_POI_{POI_CONCENTRATION_B}.csv')
results_df.to_csv(results_path, index=False)
print(f"✓ Results saved: {results_path}")

# ============================================
# CREATE FIGURES A AND B
# ============================================

print("\n" + "=" * 60)
print("CREATING FIGURES A AND B")
print("=" * 60)

row_order = list(protein_data.keys())

x = np.arange(len(AA_DISPLAY_ORDER))
width = 0.15

# Calculate benefit matrix
benefit_matrix = []
for protein_key in row_order:
    subset = results_df[results_df['Protein_Category'] == protein_key]
    baseline_row = subset[subset['Supplemented_AA'] == 'NONE']
    baseline = baseline_row['Growth_Rate'].iloc[0] if not baseline_row.empty else np.nan
    
    benefits = []
    for aa_three in AA_THREE_LETTER_SIM:
        row = subset[subset['Supplemented_AA'] == aa_three]
        if not row.empty and row['Growth_Rate'].iloc[0] is not None:
            growth = row['Growth_Rate'].iloc[0]
            if baseline is not None and baseline > 0:
                benefit = ((growth - baseline) / baseline) * 100
            else:
                benefit = np.nan
        else:
            benefit = np.nan
        benefits.append(benefit)
    benefit_matrix.append(benefits)

data_matrix = np.array(benefit_matrix)

y_labels = []
for protein_key in row_order:
    data = protein_data[protein_key]
    y_labels.append(f"{data['protein_short']} (cos θ = {data['cosine_similarity']:.2f})")

# ============================================
# PANEL A: BARPLOT
# ============================================

fig_a, ax_a = plt.subplots(figsize=(20, 10))

width = 0.15
offset_start = -2.5 * width

for i, (protein_key, data) in enumerate(protein_data.items()):
    values = [data['composition'][aa] for aa in AA_DISPLAY_ORDER]
    offset = offset_start + i * width
    label = f"{data['protein_short']} (cos θ = {data['cosine_similarity']:.2f})"
    ax_a.bar(x + offset, values, width, label=label, 
             color=data['color'], alpha=0.8, edgecolor='black', 
             linewidth=0.8, zorder=2)

target_values = [target_freq[aa] for aa in AA_DISPLAY_ORDER]
for i, (aa, target_val) in enumerate(zip(AA_DISPLAY_ORDER, target_values)):
    ax_a.scatter(i, target_val, color='red', s=120, zorder=5, 
                 edgecolor='darkred', linewidth=2, marker='o', 
                 label='Secretory Machinery' if i == 0 else "")
    ax_a.plot([i, i], [0, target_val], color='red', linestyle='--', 
              linewidth=1.5, alpha=0.7, zorder=1)

ax_a.set_xlabel('Amino Acid', fontsize=14, fontweight='bold', labelpad=10)
ax_a.set_ylabel('Frequency', fontsize=14, fontweight='bold', labelpad=10)
ax_a.set_xticks(x)
ax_a.set_xticklabels(AA_THREE_LETTER_DISPLAY, fontsize=12, rotation=45, ha='right')
ax_a.set_ylim(0, 0.30)
ax_a.grid(True, alpha=0.2, axis='y', linestyle='--', linewidth=0.5)
ax_a.set_axisbelow(True)

legend_elements = [Line2D([0], [0], color='red', linestyle='--', linewidth=1.5, 
                         marker='o', markersize=8, markerfacecolor='red',
                         label='Secretory Machinery')]

legend1 = ax_a.legend(handles=list(ax_a.get_legend_handles_labels()[0]) + legend_elements,
                     loc='upper right', fontsize=10, framealpha=0.95, 
                     edgecolor='black', fancybox=True, shadow=True)
legend1.get_frame().set_linewidth(0.5)

ax_a.set_facecolor('#F8F9FA')
for spine in ax_a.spines.values():
    spine.set_linewidth(0.5)
    spine.set_color('#CCCCCC')

ax_a.text(-0.06, 1.02, 'A', transform=ax_a.transAxes, fontsize=18, 
          fontweight='bold', va='bottom', ha='right')

plt.tight_layout()
plt.savefig(os.path.join(output_folder, 'Panel_A_composition_barplot.png'), dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(os.path.join(output_folder, 'Panel_A_composition_barplot.pdf'), dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
print("✓ Panel A saved: Panel_A_composition_barplot.png/pdf")

# ============================================
# PANEL B: HEATMAP (with red colormap)
# ============================================

fig_b, ax_b = plt.subplots(figsize=(20, 6))

# Use red sequential colormap for positive values
cmap = sns.light_palette("red", as_cmap=True)
vmin = 0
vmax = np.nanmax(data_matrix) if not np.all(np.isnan(data_matrix)) else 10

im = ax_b.imshow(data_matrix, cmap=cmap, aspect='auto', 
                 vmin=vmin, vmax=vmax, interpolation='nearest')

x_labels_display = AA_THREE_LETTER_DISPLAY
ax_b.set_xticks(np.arange(len(x_labels_display)))
ax_b.set_xticklabels(x_labels_display, rotation=45, ha='right', fontsize=12)

ax_b.set_yticks(np.arange(len(y_labels)))
ax_b.set_yticklabels(y_labels, fontsize=12)

for i, protein_key in enumerate(row_order):
    color = protein_data[protein_key]['color']
    ax_b.get_yticklabels()[i].set_color(color)
    ax_b.get_yticklabels()[i].set_fontweight('bold')

cbar = plt.colorbar(im, ax=ax_b, fraction=0.046, pad=0.02)
cbar.set_label('Relative Benefit (%)', rotation=270, labelpad=30, 
               fontsize=13, fontweight='bold')

ax_b.set_xticks(np.arange(-0.5, len(x_labels_display), 1), minor=True)
ax_b.set_yticks(np.arange(-0.5, len(y_labels), 1), minor=True)
ax_b.grid(which='minor', color='white', linestyle='-', linewidth=0.5)

ax_b.set_xlabel('Supplemented Amino Acid', fontsize=14, fontweight='bold', labelpad=10)
ax_b.set_ylabel('Protein', fontsize=14, fontweight='bold', labelpad=10)

# Add text annotations
for i in range(data_matrix.shape[0]):
    for j in range(data_matrix.shape[1]):
        value = data_matrix[i, j]
        if not np.isnan(value):
            if value > 0.5:
                text = f'+{value:.0f}%'
            elif value < -0.5:
                text = f'{value:.0f}%'
            else:
                text = '0%'
            
            if vmax > 0:
                color = 'white' if value > vmax * 0.5 else 'black'
            else:
                color = 'black'
            ax_b.text(j, i, text, ha='center', va='center', 
                     color=color, fontsize=10, fontweight='bold')

# Mark TOP 5 supplements with GREEN boxes for each protein
for i, protein_key in enumerate(row_order):
    subset = results_df[results_df['Protein_Category'] == protein_key]
    if not subset.empty:
        subset_no_none = subset[subset['Supplemented_AA'] != 'NONE'].copy()
        subset_no_none = subset_no_none.dropna(subset=['Growth_Rate'])
        
        if not subset_no_none.empty:
            top5 = subset_no_none.nlargest(5, 'Growth_Rate')
            
            for _, top_row in top5.iterrows():
                best_aa = top_row['Supplemented_AA']
                if best_aa in AA_THREE_LETTER_SIM:
                    j = AA_THREE_LETTER_SIM.index(best_aa)
                    rect = plt.Rectangle((j-0.5, i-0.5), 1, 1, fill=False, 
                                        edgecolor='green', linewidth=3)
                    ax_b.add_patch(rect)

ax_b.text(-0.06, 1.02, 'B', transform=ax_b.transAxes, fontsize=18, 
          fontweight='bold', va='bottom', ha='right')

plt.tight_layout()
plt.savefig(os.path.join(output_folder, 'Panel_B_supplementation_heatmap.png'), dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(os.path.join(output_folder, 'Panel_B_supplementation_heatmap.pdf'), dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
print("✓ Panel B saved: Panel_B_supplementation_heatmap.png/pdf")

# ============================================
# RUN POI CONCENTRATION SWEEP FOR FIGURE C
# ============================================

print("\n" + "=" * 80)
print("RUNNING POI CONCENTRATION SWEEP WITH ASN SUPPLEMENTATION (FIGURE C)")
print("=" * 80)

start_time_c = time.time()
poi_results_df = run_poi_concentration_sweep()
elapsed_c = time.time() - start_time_c
print(f"\n⏱️  POI sweep time: {elapsed_c/60:.1f} minutes")

# Save POI sweep results
poi_results_path = os.path.join(output_folder, f'poi_concentration_sweep_with_asn.csv')
poi_results_df.to_csv(poi_results_path, index=False)
print(f"✓ POI sweep results saved: {poi_results_path}")

# ============================================
# CREATE COMBINED FIGURE: A + B + C
# ============================================

print("\n" + "=" * 60)
print("CREATING COMBINED FIGURE (A + B + C)")
print("=" * 60)

fig_combined = plt.figure(figsize=(20, 22))
gs = fig_combined.add_gridspec(3, 1, height_ratios=[1.8, 1.2, 1.2], hspace=0.35)

# --- Panel A: Barplot ---
ax1 = fig_combined.add_subplot(gs[0])

for i, (protein_key, data) in enumerate(protein_data.items()):
    values = [data['composition'][aa] for aa in AA_DISPLAY_ORDER]
    offset = offset_start + i * width
    label = f"{data['protein_short']} (cos θ = {data['cosine_similarity']:.2f})"
    ax1.bar(x + offset, values, width, label=label, 
             color=data['color'], alpha=0.8, edgecolor='black', 
             linewidth=0.8, zorder=2)

for i, (aa, target_val) in enumerate(zip(AA_DISPLAY_ORDER, target_values)):
    ax1.scatter(i, target_val, color='red', s=120, zorder=5, 
               edgecolor='darkred', linewidth=2, marker='o')
    ax1.plot([i, i], [0, target_val], color='red', linestyle='--', 
             linewidth=1.5, alpha=0.7, zorder=1)

ax1.set_xlabel('Amino Acid', fontsize=13, fontweight='bold', labelpad=8)
ax1.set_ylabel('Frequency', fontsize=13, fontweight='bold', labelpad=8)
ax1.set_xticks(x)
ax1.set_xticklabels(AA_THREE_LETTER_DISPLAY, fontsize=11, rotation=45, ha='right')
ax1.set_ylim(0, 0.30)
ax1.grid(True, alpha=0.2, axis='y', linestyle='--', linewidth=0.5)
ax1.set_axisbelow(True)

legend_elements = [Line2D([0], [0], color='red', linestyle='--', linewidth=1.5, 
                         marker='o', markersize=8, markerfacecolor='red',
                         label='Secretory Machinery')]

legend1 = ax1.legend(handles=list(ax1.get_legend_handles_labels()[0]) + legend_elements,
                     loc='upper right', fontsize=9, framealpha=0.95, 
                     edgecolor='black', fancybox=True, shadow=True)
legend1.get_frame().set_linewidth(0.5)

ax1.set_facecolor('#F8F9FA')
for spine in ax1.spines.values():
    spine.set_linewidth(0.5)
    spine.set_color('#CCCCCC')

ax1.text(-0.06, 1.02, 'A', transform=ax1.transAxes, fontsize=16, 
         fontweight='bold', va='bottom', ha='right')

# --- Panel B: Heatmap ---
ax2 = fig_combined.add_subplot(gs[1])

im = ax2.imshow(data_matrix, cmap=cmap, aspect='auto', 
                vmin=vmin, vmax=vmax, interpolation='nearest')

ax2.set_xticks(np.arange(len(x_labels_display)))
ax2.set_xticklabels(x_labels_display, rotation=45, ha='right', fontsize=11)

ax2.set_yticks(np.arange(len(y_labels)))
ax2.set_yticklabels(y_labels, fontsize=11)

for i, protein_key in enumerate(row_order):
    color = protein_data[protein_key]['color']
    ax2.get_yticklabels()[i].set_color(color)
    ax2.get_yticklabels()[i].set_fontweight('bold')

cbar = plt.colorbar(im, ax=ax2, fraction=0.046, pad=0.02)
cbar.set_label('Relative Benefit (%)', rotation=270, labelpad=30, 
               fontsize=12, fontweight='bold')

ax2.set_xticks(np.arange(-0.5, len(x_labels_display), 1), minor=True)
ax2.set_yticks(np.arange(-0.5, len(y_labels), 1), minor=True)
ax2.grid(which='minor', color='white', linestyle='-', linewidth=0.5)

ax2.set_xlabel('Supplemented Amino Acid', fontsize=13, fontweight='bold', labelpad=8)
ax2.set_ylabel('Protein', fontsize=13, fontweight='bold', labelpad=8)

for i in range(data_matrix.shape[0]):
    for j in range(data_matrix.shape[1]):
        value = data_matrix[i, j]
        if not np.isnan(value):
            if value > 0.5:
                text = f'+{value:.0f}%'
            elif value < -0.5:
                text = f'{value:.0f}%'
            else:
                text = '0%'
            
            if vmax > 0:
                color = 'white' if value > vmax * 0.5 else 'black'
            else:
                color = 'black'
            ax2.text(j, i, text, ha='center', va='center', 
                    color=color, fontsize=9, fontweight='bold')

# Mark TOP 5 supplements with GREEN boxes
for i, protein_key in enumerate(row_order):
    subset = results_df[results_df['Protein_Category'] == protein_key]
    if not subset.empty:
        subset_no_none = subset[subset['Supplemented_AA'] != 'NONE'].copy()
        subset_no_none = subset_no_none.dropna(subset=['Growth_Rate'])
        
        if not subset_no_none.empty:
            top5 = subset_no_none.nlargest(5, 'Growth_Rate')
            
            for _, top_row in top5.iterrows():
                best_aa = top_row['Supplemented_AA']
                if best_aa in AA_THREE_LETTER_SIM:
                    j = AA_THREE_LETTER_SIM.index(best_aa)
                    rect = plt.Rectangle((j-0.5, i-0.5), 1, 1, fill=False, 
                                        edgecolor='green', linewidth=2)
                    ax2.add_patch(rect)

ax2.text(-0.06, 1.02, 'B', transform=ax2.transAxes, fontsize=16, 
         fontweight='bold', va='bottom', ha='right')

# --- Panel C: Specific Productivity with Growth Rate Coloring ---
ax3 = fig_combined.add_subplot(gs[2])

markers = {
    'Most_Similar': 'o',
    'Least_Similar': 's',
    'Subtilisin': '^',
    'Proteome_Average': 'D'
}

# Get actual min and max growth rates from the data
all_growth_rates = poi_results_df['Growth_Rate'].dropna()
growth_min = all_growth_rates.min()
growth_max = all_growth_rates.max()

print(f"\nGrowth rate range: {growth_min:.3f} to {growth_max:.3f} h⁻¹")

# Create a colormap for growth rate with actual min/max
growth_cmap = plt.cm.RdYlGn  # Red for low growth, Green for high growth
growth_norm = plt.Normalize(vmin=growth_min, vmax=growth_max)

for protein_key in row_order:
    subset = poi_results_df[poi_results_df['Protein_Category'] == protein_key]
    data = protein_data[protein_key]
    
    label = f"{data['protein_short']}"
    
    marker = markers.get(protein_key, 'o')
    
    # Plot with growth rate coloring
    scatter = ax3.scatter(subset['POI_Concentration'], 
                         subset['Specific_Productivity'],
                         label=label,
                         c=subset['Growth_Rate'],
                         cmap=growth_cmap,
                         norm=growth_norm,
                         marker=marker,
                         s=100, alpha=0.8, edgecolors='black', linewidth=1.5, 
                         zorder=3)
    
    # Connect points with lines
    ax3.plot(subset['POI_Concentration'], 
             subset['Specific_Productivity'],
             color='gray', 
             alpha=0.3, linestyle='-', 
             linewidth=1.5, zorder=2)

# Add colorbar for growth rate with actual scale
cbar_c = plt.colorbar(scatter, ax=ax3, fraction=0.046, pad=0.02)
cbar_c.set_label('Growth Rate (h$^{-1}$)', rotation=270, labelpad=20, 
                 fontsize=12, fontweight='bold')
# Set colorbar ticks to show actual values
cbar_c.set_ticks([growth_min, (growth_min + growth_max)/2, growth_max])
cbar_c.set_ticklabels([f'{growth_min:.2f}', f'{(growth_min + growth_max)/2:.2f}', f'{growth_max:.2f}'])

ax3.set_xlabel('POI Concentration (mmol/gDCW)', fontsize=13, fontweight='bold', labelpad=8)
ax3.set_ylabel('Specific Productivity\n(mmol gDCW$^{-1}$ h$^{-1}$)', 
               fontsize=13, fontweight='bold', labelpad=8)
ax3.set_xscale('log')

ax3.legend(loc='upper left', 
           fontsize=10, 
           framealpha=0.95,
           edgecolor='black',
           ncol=1,
           title='Proteins',
           title_fontsize=10)

ax3.grid(True, alpha=0.3, linestyle='--', which='both', zorder=1)
ax3.set_axisbelow(True)

ax3.set_facecolor('#F8F9FA')
for spine in ax3.spines.values():
    spine.set_linewidth(0.5)
    spine.set_color('#CCCCCC')

ax3.text(-0.06, 1.02, 'C', transform=ax3.transAxes, fontsize=16, 
         fontweight='bold', va='bottom', ha='right')

plt.tight_layout()

# Save combined figure with error handling
try:
    plt.savefig(os.path.join(output_folder, 'Figure_ABC_combined.png'), dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(os.path.join(output_folder, 'Figure_ABC_combined.pdf'), dpi=300, bbox_inches='tight', facecolor='white')
    print("✓ Combined figure saved: Figure_ABC_combined.png/pdf")
except Exception as e:
    print(f"⚠️ Error saving combined figure to output folder: {e}")
    try:
        plt.savefig('Figure_ABC_combined.png', dpi=300, bbox_inches='tight', facecolor='white')
        print("✓ Combined figure saved to current directory")
    except Exception as e2:
        print(f"❌ Error saving combined figure: {e2}")

plt.close()

# ============================================
# PRINT SPECIFIC PRODUCTIVITY SUMMARY
# ============================================

print("\n" + "=" * 60)
print("SPECIFIC PRODUCTIVITY SUMMARY")
print("=" * 60)

for protein_key in row_order:
    subset = poi_results_df[poi_results_df['Protein_Category'] == protein_key]
    data = protein_data[protein_key]
    
    valid_data = subset.dropna(subset=['Specific_Productivity'])
    feasible_data = valid_data[valid_data['Biologically_Feasible'] == True]
    
    if not feasible_data.empty:
        max_idx = feasible_data['Specific_Productivity'].idxmax()
        max_sp = feasible_data.loc[max_idx, 'Specific_Productivity']
        max_poi = feasible_data.loc[max_idx, 'POI_Concentration']
        max_mu = feasible_data.loc[max_idx, 'Growth_Rate']
        
        print(f"\n{data['protein_short']} (cos θ = {data['cosine_similarity']:.2f}):")
        print(f"  Max Specific Productivity: {max_sp:.6f} mmol·gDCW⁻¹·h⁻¹")
        print(f"  At POI concentration: {max_poi:.6f} mmol/gDCW")
        print(f"  Corresponding growth rate: {max_mu:.6f} h⁻¹")

# ============================================
# FINAL SUMMARY
# ============================================

print("\n" + "=" * 80)
print("FINAL SUMMARY")
print("=" * 80)

feasible = results_df['Growth_Rate'].notna().sum()
total = len(results_df)
print(f"Part A - Full Supplementation Sweep (POI {POI_CONCENTRATION_B} mmol/gDCW):")
print(f"  Feasible: {feasible}/{total} ({feasible/total*100:.1f}%)")

feasible_c = poi_results_df['Growth_Rate'].notna().sum()
total_c = len(poi_results_df)
print(f"\nPart C - POI Concentration Sweep with Asn:")
print(f"  Feasible: {feasible_c}/{total_c} ({feasible_c/total_c*100:.1f}%)")

print("\n📊 Top 5 Supplements (Part A):")
print("-" * 60)

for protein_key in row_order:
    subset = results_df[results_df['Protein_Category'] == protein_key]
    data = protein_data[protein_key]
    subset_no_none = subset[subset['Supplemented_AA'] != 'NONE'].copy()
    subset_no_none = subset_no_none.dropna(subset=['Growth_Rate'])
    
    if not subset_no_none.empty:
        top5 = subset_no_none.nlargest(5, 'Growth_Rate')
        print(f"\n{data['protein_short']}:")
        for idx, (_, row) in enumerate(top5.iterrows(), 1):
            print(f"  {idx}. {row['Supplemented_AA']}: {row['Growth_Rate']:.6f} h⁻¹")

print("\n📊 Optimal POI Concentrations (Part C):")
print("-" * 60)

for protein_key in row_order:
    subset = poi_results_df[poi_results_df['Protein_Category'] == protein_key]
    data = protein_data[protein_key]
    valid_data = subset.dropna(subset=['Specific_Productivity'])
    feasible_data = valid_data[valid_data['Biologically_Feasible'] == True]
    
    if not feasible_data.empty:
        max_idx = feasible_data['Specific_Productivity'].idxmax()
        max_poi = feasible_data.loc[max_idx, 'POI_Concentration']
        max_sp = feasible_data.loc[max_idx, 'Specific_Productivity']
        max_mu = feasible_data.loc[max_idx, 'Growth_Rate']
        print(f"{data['protein_short']:<20} POI={max_poi:.6f}  μ={max_mu:.3f}  SP={max_sp:.6f}")

print("\n" + "=" * 80)
print("✅ ALL COMPLETE!")
print("=" * 80)
print(f"\n📁 Output folder: {output_folder}")