# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import xml.etree.ElementTree as ET
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict
import os

# Define file paths
processes_file = _rp(r"data\M_base\model\processes.xml")
proteins_file = _rp(r"data\M_base\model\proteins.xml")
output_dir = _rp(r"outputs\aa_frequencies_SMU")

# Create output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Amino acid cost data (growth rate - higher is cheaper)
aa_costs_raw = {
    'A': 0.364532471,
    'C': 0.288391113,
    'D': 0.350799561,
    'E': 0.347518921,
    'F': 0.288543701,
    'G': 0.35484314,
    'H': 0.282058716,
    'I': 0.289306641,
    'K': 0.317153931,
    'L': 0.316772461,
    'M': 0.209579468,
    'N': 0.340194702,
    'P': 0.333862305,
    'Q': 0.321578979,
    'R': 0.273895264,
    'S': 0.363235474,
    'T': 0.318756104,
    'V': 0.340194702,
    'W': 0.297546387,
    'Y': 0.294189453
}

def normalize_costs(cost_dict):
    """Normalize costs so the cheapest (highest growth rate) = 1.0"""
    max_growth = max(cost_dict.values())
    normalized = {aa: max_growth / growth_rate for aa, growth_rate in cost_dict.items()}
    return normalized

def parse_processes_xml(filepath):
    """Extract secretory machinery protein IDs from processes.xml"""
    tree = ET.parse(filepath)
    root = tree.getroot()
    
    # Find the P_Sec process
    protein_ids = []
    for process in root.findall('.//process'):
        if process.get('id') == 'P_Sec':
            for species_ref in process.findall('.//speciesReference'):
                protein_id = species_ref.get('species')
                # Remove location suffix for matching
                protein_id_clean = protein_id.split('_loc_')[0]
                protein_ids.append(protein_id_clean)
    
    return protein_ids

def parse_proteins_xml(filepath, protein_ids):
    """Extract amino acid composition for specific proteins from proteins.xml"""
    tree = ET.parse(filepath)
    root = tree.getroot()
    
    # Dictionary to store compositions for each protein
    compositions = {}
    
    # Find all macromolecules
    for macromolecule in root.findall('.//macromolecule'):
        protein_id = macromolecule.get('id')
        
        # Check if this protein is in our list (with or without location suffix)
        protein_base = protein_id.split('_loc_')[0]
        if protein_base in protein_ids:
            # Extract composition
            comp = {}
            for comp_ref in macromolecule.findall('.//componentReference'):
                aa = comp_ref.get('component')
                stoich = float(comp_ref.get('stoichiometry'))
                comp[aa] = stoich
            
            compositions[protein_id] = comp
    
    return compositions

def calculate_total_composition(compositions, stoichiometries):
    """Calculate total amino acid composition weighted by stoichiometry"""
    total_comp = defaultdict(float)
    
    for protein_id, comp in compositions.items():
        # Get stoichiometry for this protein (default to 1.0 if not found)
        stoich = stoichiometries.get(protein_id, 1.0)
        
        for aa, count in comp.items():
            total_comp[aa] += count * stoich
    
    return total_comp

def get_stoichiometries_from_processes(filepath):
    """Extract stoichiometries for secretory machinery proteins"""
    tree = ET.parse(filepath)
    root = tree.getroot()
    
    stoichiometries = {}
    for process in root.findall('.//process'):
        if process.get('id') == 'P_Sec':
            for species_ref in process.findall('.//speciesReference'):
                protein_id = species_ref.get('species')
                stoich = float(species_ref.get('stoichiometry'))
                stoichiometries[protein_id] = stoich
    
    return stoichiometries

def plot_frequencies(comp_df, output_dir):
    """Create frequency plot and save as PNG"""
    fig, ax = plt.subplots(figsize=(12, 7))
    
    # Create color gradient
    colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(comp_df)))
    
    # Plot frequencies
    bars = ax.bar(comp_df['Amino_Acid'], comp_df['Frequency_Percent'], 
                  color=colors, edgecolor='black', linewidth=0.5)
    
    # Customize the plot
    ax.set_xlabel('Amino Acid', fontsize=14, fontweight='bold')
    ax.set_ylabel('Frequency (%)', fontsize=14, fontweight='bold')
    ax.set_title('Amino Acid Frequencies in Secretory Machinery', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.grid(True, alpha=0.3, axis='y', linestyle='--')
    ax.set_axisbelow(True)
    
    # Add value labels on bars
    for bar, freq in zip(bars, comp_df['Frequency_Percent']):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height + 0.3,
                f'{freq:.1f}%',
                ha='center', va='bottom', fontsize=9, rotation=0)
    
    # Improve x-axis labels
    ax.set_xticklabels(comp_df['Amino_Acid'], rotation=0, fontsize=11)
    
    plt.tight_layout()
    
    # Save the figure
    output_png = os.path.join(output_dir, 'aa_frequencies_SMU.png')
    plt.savefig(output_png, dpi=300, bbox_inches='tight')
    print(f"Figure saved to: {output_png}")
    
    plt.show()
    
    return fig

def plot_costs(comp_df, output_dir):
    """Create relative cost plot and save as PNG"""
    fig, ax = plt.subplots(figsize=(12, 7))
    
    # Create color gradient (red for expensive, green for cheap)
    colors = plt.cm.RdYlGn_r(np.linspace(0.2, 0.8, len(comp_df)))
    
    # Plot relative costs
    bars = ax.bar(comp_df['Amino_Acid'], comp_df['Relative_Cost'], 
                  color=colors, edgecolor='black', linewidth=0.5)
    
    # Customize the plot
    ax.set_xlabel('Amino Acid', fontsize=14, fontweight='bold')
    ax.set_ylabel('Relative Cost (Cheapest = 1.0)', fontsize=14, fontweight='bold')
    ax.set_title('Relative Biosynthetic Cost of Amino Acids in Secretory Machinery', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.grid(True, alpha=0.3, axis='y', linestyle='--')
    ax.set_axisbelow(True)
    
    # Add value labels on bars
    for bar, cost in zip(bars, comp_df['Relative_Cost']):
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height + 0.05,
                f'{cost:.2f}x',
                ha='center', va='bottom', fontsize=9, rotation=0)
    
    # Add a horizontal line at cost = 1.0 (cheapest)
    ax.axhline(y=1.0, color='black', linestyle='-', linewidth=1, alpha=0.5)
    
    # Improve x-axis labels
    ax.set_xticklabels(comp_df['Amino_Acid'], rotation=0, fontsize=11)
    
    plt.tight_layout()
    
    # Save the figure
    output_png = os.path.join(output_dir, 'aa_relative_costs_SMU.png')
    plt.savefig(output_png, dpi=300, bbox_inches='tight')
    print(f"Figure saved to: {output_png}")
    
    plt.show()
    
    return fig

def plot_frequency_vs_cost(comp_df, output_dir):
    """Create scatter plot of frequency vs cost"""
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Create scatter plot with labeled points
    for _, row in comp_df.iterrows():
        ax.scatter(row['Relative_Cost'], row['Frequency_Percent'], 
                  s=200, c='steelblue', alpha=0.7, edgecolors='black', linewidth=1)
        ax.annotate(row['Amino_Acid'], 
                   (row['Relative_Cost'], row['Frequency_Percent']),
                   xytext=(5, 5), textcoords='offset points',
                   fontsize=10, fontweight='bold')
    
    # Add trend line
    z = np.polyfit(comp_df['Relative_Cost'], comp_df['Frequency_Percent'], 1)
    p = np.poly1d(z)
    x_line = np.linspace(comp_df['Relative_Cost'].min(), comp_df['Relative_Cost'].max(), 100)
    ax.plot(x_line, p(x_line), "r--", alpha=0.5, label=f'Trend (r² = {np.corrcoef(comp_df["Relative_Cost"], comp_df["Frequency_Percent"])[0,1]**2:.3f})')
    
    # Customize the plot
    ax.set_xlabel('Relative Biosynthetic Cost (Cheapest = 1.0)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Frequency (%)', fontsize=14, fontweight='bold')
    ax.set_title('Amino Acid Frequency vs Biosynthetic Cost', 
                 fontsize=16, fontweight='bold', pad=20)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.legend(loc='best', fontsize=11)
    
    plt.tight_layout()
    
    # Save the figure
    output_png = os.path.join(output_dir, 'aa_frequency_vs_cost_SMU.png')
    plt.savefig(output_png, dpi=300, bbox_inches='tight')
    print(f"Figure saved to: {output_png}")
    
    plt.show()
    
    return fig

# Main execution
def main():
    print("="*60)
    print("AMINO ACID FREQUENCY AND COST ANALYSIS - SECRETORY MACHINERY")
    print("="*60)
    
    # Normalize costs
    print("\n[1/5] Normalizing amino acid costs...")
    aa_costs = normalize_costs(aa_costs_raw)
    cheapest_aa = min(aa_costs, key=aa_costs.get)
    print(f"      Cheapest amino acid (cost = 1.0): {cheapest_aa}")
    print(f"      Most expensive: {max(aa_costs, key=aa_costs.get)} (cost = {aa_costs[max(aa_costs, key=aa_costs.get)]:.2f}x)")
    
    # Get protein IDs and stoichiometries from processes.xml
    print("\n[2/5] Extracting secretory machinery proteins from processes.xml...")
    protein_ids = parse_processes_xml(processes_file)
    stoichiometries = get_stoichiometries_from_processes(processes_file)
    
    print(f"      Found {len(protein_ids)} secretory proteins:")
    for pid in protein_ids:
        print(f"        - {pid}")
    
    # Get compositions from proteins.xml
    print("\n[3/5] Extracting amino acid compositions from proteins.xml...")
    compositions = parse_proteins_xml(proteins_file, protein_ids)
    print(f"      Found compositions for {len(compositions)} proteins")
    
    # Calculate total composition
    print("\n[4/5] Calculating total amino acid composition...")
    total_comp = calculate_total_composition(compositions, stoichiometries)
    
    # Convert to DataFrame
    aa_order = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 
                'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']
    
    comp_df = pd.DataFrame({
        'Amino_Acid': aa_order,
        'Count': [total_comp.get(aa, 0) for aa in aa_order]
    })
    
    # Calculate frequencies (relative abundance)
    total_count = comp_df['Count'].sum()
    comp_df['Frequency'] = comp_df['Count'] / total_count
    comp_df['Frequency_Percent'] = comp_df['Frequency'] * 100
    
    # Add cost data
    comp_df['Raw_Cost'] = comp_df['Amino_Acid'].map(aa_costs_raw)
    comp_df['Relative_Cost'] = comp_df['Amino_Acid'].map(aa_costs)
    
    # Sort by amino acid (alphabetical order)
    comp_df = comp_df.sort_values('Amino_Acid').reset_index(drop=True)
    
    # Print summary
    print(f"\n      Total amino acids: {total_count:.0f}")
    print(f"      Number of proteins: {len(compositions)}")
    
    # Calculate cost-weighted metrics
    weighted_cost = (comp_df['Frequency'] * comp_df['Relative_Cost']).sum()
    print(f"      Average weighted cost: {weighted_cost:.3f}x")
    
    print("\n[5/5] Creating figures...")
    
    # Create and save figures
    plot_frequencies(comp_df, output_dir)
    plot_costs(comp_df, output_dir)
    plot_frequency_vs_cost(comp_df, output_dir)
    
    # Save CSV
    output_csv = os.path.join(output_dir, 'aa_frequencies_costs_SMU.csv')
    comp_df.to_csv(output_csv, index=False)
    print(f"CSV saved to: {output_csv}")
    
    # Print tables
    print("\n" + "="*60)
    print("COMPLETE TABLE (Sorted Alphabetically)")
    print("="*60)
    print(comp_df[['Amino_Acid', 'Count', 'Frequency_Percent', 'Relative_Cost']].to_string(index=False))
    
    print("\n" + "="*60)
    print("TOP 5 MOST ABUNDANT AMINO ACIDS")
    print("="*60)
    top5 = comp_df.nlargest(5, 'Frequency')[['Amino_Acid', 'Frequency_Percent', 'Relative_Cost']]
    for _, row in top5.iterrows():
        print(f"  {row['Amino_Acid']}: {row['Frequency_Percent']:.1f}% (cost: {row['Relative_Cost']:.2f}x)")
    
    print("\n" + "="*60)
    print("TOP 5 MOST EXPENSIVE AMINO ACIDS")
    print("="*60)
    expensive5 = comp_df.nlargest(5, 'Relative_Cost')[['Amino_Acid', 'Relative_Cost', 'Frequency_Percent']]
    for _, row in expensive5.iterrows():
        print(f"  {row['Amino_Acid']}: {row['Relative_Cost']:.2f}x (frequency: {row['Frequency_Percent']:.1f}%)")
    
    print("\n" + "="*60)
    print("COMPLETED SUCCESSFULLY!")
    print(f"Output directory: {output_dir}")
    print("="*60)
    
    return comp_df

if __name__ == "__main__":
    comp_df = main()