# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

"""
Script: plot_aa_supplementation_heatmaps.py

Purpose: Plot the amino acid supplementation heatmaps from CSV files.
"""

import os
import re
import warnings
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings('ignore')

# ============================================
# CONFIGURATION
# ============================================

input_folder = _rp(r"outputs\aa_supplementation")
output_folder = os.path.join(input_folder, "plots")
os.makedirs(output_folder, exist_ok=True)

print("=" * 80)
print("PLOT AMINO ACID SUPPLEMENTATION HEATMAPS")
print("=" * 80)
print(f"Input folder: {input_folder}")
print(f"Output folder: {output_folder}")

# ============================================
# AMINO ACID MAPPINGS - IN ALPHABETICAL ORDER
# ============================================

AA_ONE_LETTER = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
                 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']

AA_THREE_LETTER = ['ala', 'cys', 'asp', 'glu', 'phe', 'gly', 'his', 'ile', 
                   'lys', 'leu', 'met', 'asn', 'pro', 'gln', 'arg', 'ser',
                   'thr', 'val', 'trp', 'tyr']

AA_MAP = {
    'A': 'Ala', 'C': 'Cys', 'D': 'Asp', 'E': 'Glu', 'F': 'Phe',
    'G': 'Gly', 'H': 'His', 'I': 'Ile', 'K': 'Lys', 'L': 'Leu',
    'M': 'Met', 'N': 'Asn', 'P': 'Pro', 'Q': 'Gln', 'R': 'Arg',
    'S': 'Ser', 'T': 'Thr', 'V': 'Val', 'W': 'Trp', 'Y': 'Tyr'
}

POLY_NAMES = {aa: f"Poly-{AA_MAP[aa]}" for aa in AA_ONE_LETTER}
SUPP_NAMES = {aa: aa.upper() for aa in AA_THREE_LETTER}

# ============================================
# AUTO-DETECT AND LOAD CSV FILES
# ============================================

def detect_and_load_csv_files(input_folder):
    """Automatically detect and load all heatmap_POI_*.csv files."""
    
    # Find all files matching the pattern
    # Updated pattern to handle the format: heatmap_POI_0_001000.csv
    # The number after the last underscore is the decimal part
    pattern = r'heatmap_POI_(\d+)_(\d+)\.csv$'
    csv_files = []
    
    for filename in os.listdir(input_folder):
        match = re.match(pattern, filename)
        if match:
            # Extract POI value from filename
            whole = int(match.group(1))
            decimal_str = match.group(2)
            
            # Calculate POI value correctly for the decimal format
            # For "001000" -> 0.001
            # For "010000" -> 0.010
            # For "100000" -> 0.100
            # For "1000000" -> 1.000 (if that ever occurs)
            
            # Remove trailing zeros to get the significant digits
            decimal_trimmed = decimal_str.rstrip('0')
            if decimal_trimmed == '':
                # All zeros (e.g., "000000")
                poi_value = float(whole)
            else:
                # Calculate decimal value
                # Count digits in the decimal string (before removing zeros)
                total_digits = len(decimal_str)
                decimal_value = int(decimal_trimmed) / (10 ** len(decimal_trimmed))
                poi_value = whole + decimal_value
            
            csv_files.append((filename, poi_value))
    
    if not csv_files:
        print(f"  ⚠️  No heatmap_POI_*.csv files found in {input_folder}")
        return {}
    
    # Sort by POI value
    csv_files.sort(key=lambda x: x[1])
    
    print(f"\n📁 Found {len(csv_files)} CSV files:")
    
    data = {}
    
    for filename, poi_value in csv_files:
        file_path = os.path.join(input_folder, filename)
        
        try:
            df = pd.read_csv(file_path, index_col=0)
            
            # Reorder rows to alphabetical order
            df = df.reindex(AA_ONE_LETTER)
            
            # Reorder columns to alphabetical order (NONE + three-letter codes)
            col_order = ['NONE'] + AA_THREE_LETTER
            df = df[col_order]
            
            # Store with POI value as key
            data[poi_value] = df
            
            print(f"  ✓ Loaded: {filename} → POI = {poi_value:.6f} ({df.shape[0]} rows, {df.shape[1]} columns)")
            
        except Exception as e:
            print(f"  ✗ Error loading {filename}: {str(e)}")
    
    return data

# ============================================
# FUNCTION: Get scale range for a dataset (NO BUFFER)
# ============================================

def get_scale_range(data):
    """Get min and max values for color scaling - NO BUFFER."""
    if data is None:
        return 0, 0.7
    valid_data = data.values[~np.isnan(data.values)]
    if len(valid_data) > 0:
        vmin = valid_data.min()
        vmax = valid_data.max()
    else:
        vmin = 0
        vmax = 0.7
    return vmin, vmax

# ============================================
# FUNCTION: Get global scale range across all datasets (NO BUFFER)
# ============================================

def get_global_scale_range(all_data):
    """Get min and max values across ALL datasets - NO BUFFER."""
    
    all_values = []
    
    for df in all_data.values():
        if df is not None:
            valid = df.values[~np.isnan(df.values)]
            if len(valid) > 0:
                all_values.extend(valid)
    
    if len(all_values) > 0:
        vmin = min(all_values)
        vmax = max(all_values)
    else:
        vmin = 0
        vmax = 0.7
    
    return vmin, vmax

# ============================================
# FUNCTION: Create heatmap
# ============================================

def create_heatmap(data, poi_value, output_folder, 
                   vmin=None, vmax=None, cmap='RdYlGn'):
    """Create a single heatmap."""
    
    if data is None:
        return
    
    if vmin is None or vmax is None:
        vmin, vmax = get_scale_range(data)
    
    poi_label = f"POI = {poi_value:.6f}"
    
    fig, ax = plt.subplots(figsize=(18, 14))
    
    sns.heatmap(data,
                annot=True,
                fmt='.3f',
                cmap=cmap,
                cbar_kws={'label': 'Growth Rate (h⁻¹)'},
                linewidths=0.5,
                linecolor='white',
                ax=ax,
                square=True,
                vmin=vmin,
                vmax=vmax,
                annot_kws={'size': 8})
    
    ax.set_title(f'Amino Acid Supplementation Screen\n{poi_label}\n(Scale: {vmin:.3f} - {vmax:.3f} h⁻¹)', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.set_xlabel('Supplemented Amino Acid', fontsize=12)
    ax.set_ylabel('Homopolypeptide Produced', fontsize=12)
    
    x_labels = ['NONE'] + [SUPP_NAMES[aa] for aa in AA_THREE_LETTER]
    ax.set_xticklabels(x_labels, rotation=45, ha='right', fontsize=9)
    
    y_labels = [POLY_NAMES[aa] for aa in AA_ONE_LETTER]
    ax.set_yticklabels(y_labels, rotation=0, fontsize=9)
    
    if data.isna().any().any():
        ax.text(0.5, -0.06, 'Gray = infeasible', 
                transform=ax.transAxes, ha='center', 
                fontsize=10, style='italic', color='gray')
    
    plt.tight_layout()
    
    poi_clean = f"POI_{poi_value:.6f}".replace('.', '_')
    output_path = os.path.join(output_folder, f'heatmap_{poi_clean}.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {output_path}")

# ============================================
# FUNCTION: Create normalized heatmap
# ============================================

def create_normalized_heatmap(data, poi_value, output_folder):
    """Create a normalized heatmap."""
    
    if data is None:
        return
    
    normalized_data = data.copy()
    for idx in normalized_data.index:
        row = normalized_data.loc[idx]
        row_max = row.max()
        if row_max > 0 and not np.isnan(row_max):
            normalized_data.loc[idx] = row / row_max
        else:
            normalized_data.loc[idx] = np.nan
    
    poi_label = f"POI = {poi_value:.6f}"
    
    fig, ax = plt.subplots(figsize=(18, 14))
    
    sns.heatmap(normalized_data,
                annot=True,
                fmt='.2f',
                cmap='RdYlGn',
                cbar_kws={'label': 'Normalized Growth Rate\n(μ / μ_max for each homopolypeptide)'},
                linewidths=0.5,
                linecolor='white',
                ax=ax,
                square=True,
                vmin=0,
                vmax=1,
                annot_kws={'size': 8})
    
    ax.set_title(f'Amino Acid Supplementation Screen\n{poi_label} (Normalized by row maximum)\n(Scale: 0.00 - 1.00)', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.set_xlabel('Supplemented Amino Acid', fontsize=12)
    ax.set_ylabel('Homopolypeptide Produced', fontsize=12)
    
    x_labels = ['NONE'] + [SUPP_NAMES[aa] for aa in AA_THREE_LETTER]
    ax.set_xticklabels(x_labels, rotation=45, ha='right', fontsize=9)
    
    y_labels = [POLY_NAMES[aa] for aa in AA_ONE_LETTER]
    ax.set_yticklabels(y_labels, rotation=0, fontsize=9)
    
    if normalized_data.isna().any().any():
        ax.text(0.5, -0.06, 'Gray = infeasible', 
                transform=ax.transAxes, ha='center', 
                fontsize=10, style='italic', color='gray')
    
    plt.tight_layout()
    
    poi_clean = f"POI_{poi_value:.6f}".replace('.', '_')
    output_path = os.path.join(output_folder, f'heatmap_{poi_clean}_normalized.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {output_path}")

# ============================================
# FUNCTION: Create combined figure
# ============================================

def create_combined_figure(all_data, output_folder):
    """Create a combined figure with all heatmaps."""
    
    if len(all_data) < 2:
        print(f"  ⚠️  Need at least 2 POI concentrations for combined figure (found {len(all_data)})")
        return
    
    # Sort POI values
    poi_values = sorted(all_data.keys())
    
    # Global scale - NO BUFFER
    global_vmin, global_vmax = get_global_scale_range(all_data)
    
    # Determine number of subplots
    n_plots = len(poi_values)
    n_cols = min(3, n_plots)  # Max 3 columns
    n_rows = (n_plots + n_cols - 1) // n_cols
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(8*n_cols, 5*n_rows))
    
    # Flatten axes if needed
    if n_rows == 1 and n_cols == 1:
        axes = [axes]
    else:
        axes = axes.flatten()
    
    for i, poi in enumerate(poi_values):
        if i >= len(axes):
            break
            
        ax = axes[i]
        df = all_data[poi]
        
        sns.heatmap(df, annot=True, fmt='.3f', cmap='RdYlGn',
                    cbar_kws={'label': 'Growth Rate (h⁻¹)'},
                    linewidths=0.5, linecolor='white', ax=ax, square=True,
                    vmin=global_vmin, vmax=global_vmax, annot_kws={'size': 6})
        
        ax.set_title(f'POI = {poi:.6f}\n(Scale: {global_vmin:.3f}-{global_vmax:.3f})', 
                     fontsize=12, fontweight='bold')
        ax.set_xlabel('Supplement', fontsize=9)
        
        if i % n_cols == 0:
            ax.set_ylabel('Homopolypeptide', fontsize=9)
        else:
            ax.set_ylabel('', fontsize=9)
        
        ax.set_xticklabels(['NONE'] + [SUPP_NAMES[aa][:3] for aa in AA_THREE_LETTER], 
                           rotation=45, ha='right', fontsize=6)
        
        if i % n_cols == 0:
            ax.set_yticklabels([POLY_NAMES[aa] for aa in AA_ONE_LETTER], rotation=0, fontsize=6)
        else:
            ax.set_yticklabels([])
    
    # Hide unused subplots
    for i in range(len(poi_values), len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    output_path = os.path.join(output_folder, 'heatmap_combined.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Combined figure saved: {output_path}")

# ============================================
# MAIN
# ============================================

def main():
    print("\n📁 Auto-detecting and loading CSV files...")
    all_data = detect_and_load_csv_files(input_folder)
    
    if not all_data:
        print("\n❌ No CSV files found. Exiting.")
        return
    
    # Print scales being used (NO BUFFER)
    print("\n" + "=" * 60)
    print("SCALES (NO BUFFER)")
    print("=" * 60)
    
    for poi_value, df in sorted(all_data.items()):
        vmin, vmax = get_scale_range(df)
        print(f"  POI {poi_value:.6f}: {vmin:.4f} - {vmax:.4f}")
    
    if len(all_data) >= 2:
        global_vmin, global_vmax = get_global_scale_range(all_data)
        print(f"\n  Global scale: {global_vmin:.4f} - {global_vmax:.4f}")
    
    print("\n" + "=" * 60)
    print("GENERATING PLOTS")
    print("=" * 60)
    
    # Generate individual heatmaps
    for poi_value, df in sorted(all_data.items()):
        print(f"\n📊 POI = {poi_value:.6f}")
        create_heatmap(df, poi_value, output_folder)
        create_normalized_heatmap(df, poi_value, output_folder)
    
    # Generate combined figure
    if len(all_data) >= 2:
        print("\n📊 Combined figure...")
        create_combined_figure(all_data, output_folder)
    
    print("\n" + "=" * 80)
    print("✅ PLOTTING COMPLETE!")
    print(f"📁 Output folder: {output_folder}")
    print("=" * 80)

if __name__ == "__main__":
    main()