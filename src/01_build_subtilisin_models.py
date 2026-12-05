# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Script: create_subtilisin_models.py

Purpose: Create 4 RBA models for subtilisin E with different POI concentrations:
         - Model 1: 0.001 POI, No supplementation
         - Model 2: 0.001 POI, ASN supplementation
         - Model 3: 0.01 POI, No supplementation
         - Model 4: 0.01 POI, ASN supplementation
"""

import os
import shutil
import xml.etree.ElementTree as ET
import pandas as pd
import time
from typing import Optional, Dict, List

print("=" * 80)
print("CREATE SUBTILISIN MODELS (4 CONCENTRATIONS)")
print("=" * 80)

# ============================================
# CONFIGURATION
# ============================================

base_model_path = _rp(r"data\M_base")
output_base_path = _rp(r"data")

# Load the CSV with protein data
csv_path = _rp(r"data\proteome\selected_proteins_cosine.csv")

# POI concentrations to test
POI_CONCENTRATIONS = [0.001, 0.01]  # Changed from 0.005 to 0.01

# Fractions (matching your original script)
SECRETION_FRACTION = 0.1
MEMBRANE_FRACTION = 0.2
CYTOPLASM_FRACTION = 1.0 - SECRETION_FRACTION - MEMBRANE_FRACTION

# Supplement concentration
SUPPLEMENT_CONCENTRATION = 10.0  # mM

# BEST SUPPLEMENT - MANUALLY SET TO ASN (Asparagine)
BEST_SUPPLEMENT = 'asn'  # Three-letter code for Asparagine
BEST_SUPPLEMENT_UPPER = 'ASN'

# AA mapping
AA_ONE_TO_THREE = {
    'A': 'ala', 'C': 'cys', 'D': 'asp', 'E': 'glu', 'F': 'phe',
    'G': 'gly', 'H': 'his', 'I': 'ile', 'K': 'lys', 'L': 'leu',
    'M': 'met', 'N': 'asn', 'P': 'pro', 'Q': 'gln', 'R': 'arg',
    'S': 'ser', 'T': 'thr', 'V': 'val', 'W': 'trp', 'Y': 'tyr'
}

# ============================================
# LOAD PROTEIN DATA
# ============================================

print("\n1. Loading protein data...")

# Read CSV
df = pd.read_csv(csv_path, encoding='utf-8')
df.columns = df.columns.str.strip()

# Clean column names
if 'Category' not in df.columns:
    category_col = None
    for col in df.columns:
        if col.lower() == 'category':
            category_col = col
            break
    if category_col:
        df.rename(columns={category_col: 'Category'}, inplace=True)

# Find 'Subtilisin' protein - try different category names
print("\nLooking for subtilisin in categories...")
print(f"Available categories: {df['Category'].unique().tolist()}")

# Try to find subtilisin by different possible category names
subtilisin_categories = ['Subtilisin', 'Subtilisin_P04189', 'Subtilisin_E', 'P04189']
subtilisin_row = None

for cat in subtilisin_categories:
    if cat in df['Category'].values:
        subtilisin_row = df[df['Category'] == cat].iloc[0]
        print(f"Found subtilisin in category: {cat}")
        break

# If not found by category, try to find by protein ID
if subtilisin_row is None:
    print("Looking for subtilisin by Protein_ID (P04189)...")
    p04189_rows = df[df['Protein_ID'].str.contains('P04189', na=False)]
    if not p04189_rows.empty:
        subtilisin_row = p04189_rows.iloc[0]
        print(f"Found subtilisin by Protein_ID")

if subtilisin_row is None:
    print("ERROR: Could not find subtilisin in the CSV file.")
    print("Available categories:")
    print(df['Category'].unique().tolist())
    print("\nAvailable Protein_IDs (first 10):")
    print(df['Protein_ID'].head(10).tolist())
    exit(1)

protein_id = subtilisin_row['Protein_ID']
protein_short = protein_id.split('|')[1] if '|' in protein_id else protein_id
sequence = subtilisin_row['Sequence']
length = int(subtilisin_row['Length'])
cosine_sim = float(subtilisin_row['Cosine_Similarity']) if 'Cosine_Similarity' in subtilisin_row.index else 0

print(f"\nSubtilisin E Protein:")
print(f"  ID: {protein_id}")
print(f"  Short: {protein_short}")
print(f"  Length: {length}")
print(f"  Cosine Similarity: {cosine_sim:.6f}")

# Calculate amino acid composition
def calculate_composition(seq: str) -> Dict[str, float]:
    """Calculate amino acid composition as fraction."""
    seq_len = len(seq)
    comp = {}
    for aa in ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
               'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']:
        comp[aa] = seq.count(aa) / seq_len if seq_len > 0 else 0
    return comp

composition = calculate_composition(sequence)

print("\nProtein Composition (fraction):")
for aa, frac in sorted(composition.items(), key=lambda x: x[1], reverse=True):
    if frac > 0.01:
        three_letter = AA_ONE_TO_THREE.get(aa, aa.lower())
        print(f"  {aa} ({three_letter}): {frac:.4f} ({frac*100:.2f}%)")

# Display ASN content specifically
asn_content = composition.get('N', 0)  # 'N' is one-letter code for Asparagine
print(f"\n  ⭐ Asparagine (ASN) content: {asn_content:.4f} ({asn_content*100:.2f}%)")

# ============================================
# CONFIRM BEST SUPPLEMENT
# ============================================

print("\n2. Best Supplement Configuration:")
print(f"  Best Supplement: {BEST_SUPPLEMENT_UPPER} (Asparagine)")
print(f"  Supplement Concentration: {SUPPLEMENT_CONCENTRATION} mM")
print(f"  Reason: Based on simulation results showing maximum growth rate improvement")

# ============================================
# CREATE MODELS
# ============================================

def create_model(model_name: str, poi_concentration: float, 
                 supplement: Optional[str] = None, 
                 supplement_concentration: float = 10.0) -> str:
    """
    Create an RBA model for subtilisin E.
    
    Args:
        model_name: Name for the model directory
        poi_concentration: POI concentration value
        supplement: Three-letter code for supplement (e.g., 'asn') or None for no supplement
        supplement_concentration: Concentration in mM
    
    Returns:
        Path to the created model
    """
    
    model_path = os.path.join(output_base_path, model_name)
    
    print(f"\n{'='*60}")
    print(f"Creating Model: {model_name}")
    print(f"{'='*60}")
    print(f"  POI Concentration: {poi_concentration}")
    print(f"  Supplement: {supplement.upper() if supplement else 'NONE'}")
    
    # 1. Copy the model
    print(f"\n1. Copying base model...")
    if os.path.exists(model_path):
        try:
            shutil.rmtree(model_path)
            time.sleep(0.5)
        except PermissionError:
            print(f"  ⚠️ Permission error, retrying...")
            time.sleep(2)
            shutil.rmtree(model_path, ignore_errors=True)
    
    shutil.copytree(base_model_path, model_path)
    print(f"  ✓ Model copied to: {model_path}")
    
    # 2. Modify proteins.xml - Set protein composition
    print(f"\n2. Setting protein composition...")
    proteins_file = os.path.join(model_path, 'model', 'proteins.xml')
    tree = ET.parse(proteins_file)
    root = tree.getroot()
    
    for macromolecule in root.findall('.//macromolecule'):
        if macromolecule.get('id') == 'homopolypeptide_loc_Cytoplasm':
            macromolecule.set('compartment', 'Secreted')
            
            # Set composition based on actual protein
            for comp_ref in macromolecule.findall('.//componentReference'):
                comp_id = comp_ref.get('component')
                if comp_id in composition:
                    # Convert fraction to stoichiometry (length * fraction)
                    stoich = composition[comp_id] * length
                    comp_ref.set('stoichiometry', str(float(stoich)))
            break
    
    tree.write(proteins_file, encoding='utf-8', xml_declaration=True)
    print(f"  ✓ Protein composition set (length={length})")
    
    # 3. Modify parameters.xml - Set POI concentration and fractions
    print(f"\n3. Setting parameters...")
    params_file = os.path.join(model_path, 'model', 'parameters.xml')
    tree = ET.parse(params_file)
    root = tree.getroot()
    
    # Set POI concentration
    for func in root.findall('.//function'):
        if func.get('id') == 'homopolypeptide':
            for param in func.findall('.//parameter'):
                if param.get('id') == 'CONSTANT':
                    param.set('value', str(poi_concentration))
            break
    
    # Set fractions
    for func in root.findall('.//function'):
        func_id = func.get('id')
        if func_id == 'fraction_protein_Secreted':
            for param in func.findall('.//parameter'):
                if param.get('id') == 'CONSTANT':
                    param.set('value', str(SECRETION_FRACTION))
        elif func_id == 'fraction_protein_Cytoplasm':
            for param in func.findall('.//parameter'):
                if param.get('id') == 'CONSTANT':
                    param.set('value', str(CYTOPLASM_FRACTION))
    
    tree.write(params_file, encoding='utf-8', xml_declaration=True)
    print(f"  ✓ POI concentration: {poi_concentration}")
    print(f"  ✓ Secretion: {SECRETION_FRACTION*100:.0f}%")
    print(f"  ✓ Cytoplasm: {CYTOPLASM_FRACTION*100:.0f}%")
    print(f"  ✓ Membrane: {MEMBRANE_FRACTION*100:.0f}%")
    
    # 4. Modify medium.tsv - Set supplementation
    print(f"\n4. Setting supplementation...")
    medium_file = os.path.join(model_path, 'model', 'medium.tsv')
    
    # Read medium with proper encoding
    encodings = ['utf-8', 'latin-1', 'cp1252', 'iso-8859-1']
    df_med = None
    for encoding in encodings:
        try:
            df_med = pd.read_csv(medium_file, sep='\t', encoding=encoding)
            break
        except:
            continue
    
    if df_med is not None:
        # AA to metabolite mapping
        aa_to_metabolite = {
            'ala': 'M_ala', 'arg': 'M_arg', 'asn': 'M_asn', 'asp': 'M_asp',
            'cys': 'M_cys', 'gln': 'M_gln', 'glu': 'M_glu', 'gly': 'M_gly',
            'his': 'M_his', 'ile': 'M_ile', 'leu': 'M_leu', 'lys': 'M_lys',
            'met': 'M_met', 'phe': 'M_phe', 'pro': 'M_pro', 'ser': 'M_ser',
            'thr': 'M_thr', 'trp': 'M_trp', 'tyr': 'M_tyr', 'val': 'M_val'
        }
        
        # First, set all amino acids to 0
        for aa, metabolite in aa_to_metabolite.items():
            if metabolite in df_med['Metabolite'].values:
                df_med.loc[df_med['Metabolite'] == metabolite, 'Concentration'] = 0
        
        # Then, set the specific supplement if provided
        if supplement and supplement in aa_to_metabolite:
            metabolite = aa_to_metabolite[supplement]
            if metabolite in df_med['Metabolite'].values:
                df_med.loc[df_med['Metabolite'] == metabolite, 'Concentration'] = supplement_concentration
                print(f"  ✓ Supplement: {supplement.upper()} at {supplement_concentration} mM")
            else:
                print(f"  ⚠️ Metabolite {metabolite} not found in medium")
        else:
            print(f"  ✓ No supplementation (all AAs set to 0)")
        
        df_med.to_csv(medium_file, sep='\t', index=False, encoding='utf-8')
    
    print(f"  ✓ Model created successfully!")
    return model_path

# ============================================
# CREATE THE FOUR MODELS
# ============================================

print("\n" + "=" * 80)
print("CREATING 4 SUBTILISIN MODELS WITH DIFFERENT POI CONCENTRATIONS")
print("=" * 80)

models_created = []

for poi_conc in POI_CONCENTRATIONS:
    # Model: No supplementation
    model_name_no_supp = f"M_Subtilisin_NoSupp_POI{poi_conc}"
    model_path_no_supp = create_model(
        model_name_no_supp, 
        poi_concentration=poi_conc,
        supplement=None
    )
    models_created.append({
        'name': model_name_no_supp,
        'path': model_path_no_supp,
        'poi': poi_conc,
        'supplement': 'NONE'
    })
    
    # Model: With ASN supplementation (BEST SUPPLEMENT)
    model_name_with_supp = f"M_Subtilisin_BestSupp_{BEST_SUPPLEMENT_UPPER}_POI{poi_conc}"
    model_path_with_supp = create_model(
        model_name_with_supp,
        poi_concentration=poi_conc,
        supplement=BEST_SUPPLEMENT
    )
    models_created.append({
        'name': model_name_with_supp,
        'path': model_path_with_supp,
        'poi': poi_conc,
        'supplement': BEST_SUPPLEMENT_UPPER
    })

# ============================================
# CREATE SUMMARY TABLE
# ============================================

print("\n" + "=" * 80)
print("MODELS CREATED SUCCESSFULLY!")
print("=" * 80)

print(f"\n📊 Subtilisin E Protein: {protein_short}")
print(f"   Length: {length}")
print(f"   Cosine Similarity: {cosine_sim:.6f}")
print(f"   Asparagine (ASN) Content: {asn_content:.4f} ({asn_content*100:.2f}%)")
print(f"   Best Supplement: {BEST_SUPPLEMENT_UPPER} (Asparagine)")

print("\n📁 Models Created (4 total):")
print("-" * 80)

# Create summary DataFrame
summary_data = []
for i, model in enumerate(models_created, 1):
    print(f"\n{i}. {model['name']}:")
    print(f"   Path: {model['path']}")
    print(f"   POI Concentration: {model['poi']}")
    print(f"   Supplement: {model['supplement']}")
    print(f"   Supplement Concentration: {SUPPLEMENT_CONCENTRATION if model['supplement'] != 'NONE' else 'N/A'} mM")
    
    summary_data.append({
        'Model #': i,
        'Model Name': model['name'],
        'POI Concentration': model['poi'],
        'Supplement': model['supplement'],
        'Supplement Conc (mM)': SUPPLEMENT_CONCENTRATION if model['supplement'] != 'NONE' else 0,
        'Path': model['path']
    })

# Create and save summary table
summary_df = pd.DataFrame(summary_data)
summary_path = os.path.join(output_base_path, 'Subtilisin_Models_Summary.csv')
summary_df.to_csv(summary_path, index=False)
print(f"\n📄 Summary table saved to: {summary_path}")

# ============================================
# PRINT COMPARISON TABLE
# ============================================

print("\n" + "=" * 80)
print("COMPARISON TABLE")
print("=" * 80)

print("\nPOI Concentration | No Supplementation       | Best Supplement (ASN)")
print("-" * 80)
for poi_conc in POI_CONCENTRATIONS:
    no_supp_model = next((m for m in models_created if m['poi'] == poi_conc and m['supplement'] == 'NONE'), None)
    supp_model = next((m for m in models_created if m['poi'] == poi_conc and m['supplement'] != 'NONE'), None)
    
    no_supp_name = no_supp_model['name'] if no_supp_model else 'N/A'
    supp_name = supp_model['name'] if supp_model else 'N/A'
    
    print(f"{poi_conc:>16} | {no_supp_name:<25} | {supp_name}")

# ============================================
# SAVE MODEL INFORMATION FOR REFERENCE
# ============================================

info_file = os.path.join(output_base_path, 'Subtilisin_Models_Info.txt')
with open(info_file, 'w') as f:
    f.write("=" * 80 + "\n")
    f.write("SUBTILISIN E MODELS - CONFIGURATION\n")
    f.write("=" * 80 + "\n\n")
    
    f.write(f"Protein: {protein_short}\n")
    f.write(f"Protein ID: {protein_id}\n")
    f.write(f"Length: {length}\n")
    f.write(f"Cosine Similarity: {cosine_sim:.6f}\n")
    f.write(f"Asparagine (ASN) Content: {asn_content:.4f} ({asn_content*100:.2f}%)\n\n")
    
    f.write("Model Configuration:\n")
    f.write("-" * 80 + "\n")
    f.write(f"Base Model: {base_model_path}\n")
    f.write(f"Secretion Fraction: {SECRETION_FRACTION*100:.0f}%\n")
    f.write(f"Membrane Fraction: {MEMBRANE_FRACTION*100:.0f}%\n")
    f.write(f"Cytoplasm Fraction: {CYTOPLASM_FRACTION*100:.0f}%\n")
    f.write(f"Supplement Concentration: {SUPPLEMENT_CONCENTRATION} mM\n")
    f.write(f"Best Supplement: {BEST_SUPPLEMENT_UPPER} (Asparagine)\n\n")
    
    f.write("Models Created:\n")
    f.write("-" * 80 + "\n")
    for i, model in enumerate(models_created, 1):
        f.write(f"\n{i}. {model['name']}\n")
        f.write(f"   Path: {model['path']}\n")
        f.write(f"   POI: {model['poi']}\n")
        f.write(f"   Supplement: {model['supplement']}\n")

print(f"\n📄 Model information saved to: {info_file}")

print("\n" + "=" * 80)
print("✅ ALL 4 SUBTILISIN MODELS CREATED!")
print("=" * 80)

print(f"""
📋 Summary of Created Models:
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
Model 1: {models_created[0]['name']}
  - POI: 0.001 | Supplement: NONE

Model 2: {models_created[1]['name']}
  - POI: 0.001 | Supplement: ASN (10 mM)

Model 3: {models_created[2]['name']}
  - POI: 0.01 | Supplement: NONE

Model 4: {models_created[3]['name']}
  - POI: 0.01 | Supplement: ASN (10 mM)
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

🔬 Key Comparisons:
1. Effect of POI concentration (0.001 vs 0.01) with no supplementation
   → Compare Model 1 vs Model 3

2. Effect of POI concentration (0.001 vs 0.01) with ASN supplementation
   → Compare Model 2 vs Model 4

3. Effect of ASN supplementation at low POI (0.001)
   → Compare Model 1 vs Model 2

4. Effect of ASN supplementation at higher POI (0.01)
   → Compare Model 3 vs Model 4

💡 Expected Results:
- ASN supplementation should improve growth rate since the protein contains 
  {asn_content*100:.1f}% Asparagine
- Higher POI (0.01) may show different supplementation effects than lower POI (0.001)
- Subtilisin E is naturally secreted, making it more relevant for secretion studies
""")