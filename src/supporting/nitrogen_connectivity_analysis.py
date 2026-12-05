# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import rba
import numpy as np
import pandas as pd
import networkx as nx
from collections import defaultdict
import matplotlib.pyplot as plt
from scipy.sparse import lil_matrix
import os
import seaborn as sns

# Set style for professional plots
plt.style.use('seaborn-v0_8-whitegrid')
sns.set_palette("husl")

# ============================================
# 0. PATHS
# ============================================
model_path = _rp(r"data\M_base")
output_dir = _rp(r"outputs\aminoacid_connectivity")

# Create output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)
print(f"Output directory: {output_dir}")

# ============================================
# 1. LOAD MODEL & EXTRACT DATA
# ============================================
model = rba.RbaModel.from_xml(model_path) 
mets = [s.id for s in model.metabolism.species]
rxns = [r.id for r in model.metabolism.reactions]
n_mets = len(mets)
n_rxns = len(rxns)

print(f"Metabolites: {n_mets}, Reactions: {n_rxns}")

# ============================================
# 2. BUILD STOICHIOMETRIC MATRIX
# ============================================
def build_stoichiometric_matrix(metabolites, reactions):
    """
    Build stoichiometry matrix from metabolites and reactions.
    Returns a scipy.sparse.lil_matrix.
    """
    m_index = {m: i for i, m in enumerate(metabolites)}
    S = lil_matrix((len(metabolites), len(reactions)))

    for r_index, reaction in enumerate(reactions):
        # Add reactants (negative coefficients)
        for reactant in reaction.reactants:
            S[m_index[reactant.species], r_index] = -reactant.stoichiometry
        # Add products (positive coefficients)
        for product in reaction.products:
            S[m_index[product.species], r_index] = product.stoichiometry
            
    return S

# Create the stoichiometric matrix
S_sparse = build_stoichiometric_matrix(mets, model.metabolism.reactions)
S = S_sparse.toarray()
print(f"Stoichiometric matrix shape: {S.shape}")
print(f"Non-zero entries: {np.count_nonzero(S)}")

# ============================================
# 3. BUILD THE GRAPH
# ============================================
G = nx.DiGraph()
G.add_nodes_from(mets)

# For each reaction, add edges from reactants to products
for rxn_idx, rxn_id in enumerate(rxns):
    stoich_col = S[:, rxn_idx]
    
    # Find reactants (negative coefficients) and products (positive coefficients)
    reactants = [mets[i] for i in range(n_mets) if stoich_col[i] < 0]
    products = [mets[i] for i in range(n_mets) if stoich_col[i] > 0]
    
    # Add edges from each reactant to each product
    for reactant in reactants:
        for product in products:
            if G.has_edge(reactant, product):
                G[reactant][product]['reactions'].append(rxn_id)
            else:
                G.add_edge(reactant, product, reactions=[rxn_id])

print(f"Graph has {G.number_of_nodes()} nodes and {G.number_of_edges()} edges")

# ============================================
# 4. IDENTIFY CYTOPLASMIC AMINO ACIDS
# ============================================
standard_amino_acids = [
    'ala', 'arg', 'asn', 'asp', 'cys', 'gln', 'glu', 'gly', 
    'his', 'ile', 'leu', 'lys', 'met', 'phe', 'pro', 'ser', 
    'thr', 'trp', 'tyr', 'val'
]

# Only use cytoplasmic forms
aa_cytoplasmic = {}

for aa in standard_amino_acids:
    # Look for cytoplasmic form (M_aa_c)
    cytoplasmic_id = f"M_{aa}_c"
    if cytoplasmic_id in mets:
        aa_cytoplasmic[aa] = cytoplasmic_id
    else:
        # Try alternative naming
        alt_id = f"M_{aa}_L_c"  # L-form
        if alt_id in mets:
            aa_cytoplasmic[aa] = alt_id
        else:
            # Check if any variant exists
            variants = [m for m in mets if m.startswith(f"M_{aa}")]
            if variants:
                aa_cytoplasmic[aa] = variants[0]

print(f"\nFound {len(aa_cytoplasmic)} cytoplasmic amino acids")
for aa, met_id in aa_cytoplasmic.items():
    print(f"  {aa.upper()}: {met_id}")

# ============================================
# 5. CALCULATE CENTRALITY METRICS
# ============================================
connected_nodes = [n for n in G.nodes() if G.degree(n) > 0]
print(f"\nConnected metabolites: {len(connected_nodes)} out of {G.number_of_nodes()}")

if len(connected_nodes) == 0:
    print("\nERROR: No connected nodes found!")
    exit()

G_connected = G.subgraph(connected_nodes)

print("\nCalculating centrality metrics...")

# Degree centrality
in_degree = dict(G_connected.in_degree())
out_degree = dict(G_connected.out_degree())
degree_total = {node: in_degree[node] + out_degree[node] for node in G_connected.nodes()}
max_degree = max(degree_total.values()) if degree_total else 1

# Betweenness centrality
print("Calculating betweenness centrality...")
betweenness = nx.betweenness_centrality(G_connected)

# Branching factor and substrate diversity
branching_factor = {}
substrate_diversity = {}
for met in G_connected.nodes():
    branching_factor[met] = len(list(G_connected.successors(met)))
    substrate_diversity[met] = len(list(G_connected.predecessors(met)))

# ============================================
# 6. COMPILE RESULTS
# ============================================
results = []

for aa, met_id in aa_cytoplasmic.items():
    if met_id in G_connected.nodes():
        results.append({
            'amino_acid': aa.upper(),
            'metabolite_id': met_id,
            'degree_total': degree_total.get(met_id, 0),
            'in_degree': in_degree.get(met_id, 0),
            'out_degree': out_degree.get(met_id, 0),
            'betweenness': betweenness.get(met_id, 0),
            'branching_factor': branching_factor.get(met_id, 0),
            'substrate_diversity': substrate_diversity.get(met_id, 0)
        })

df_results = pd.DataFrame(results)
df_results = df_results.sort_values('degree_total', ascending=False)

print(f"\nAnalyzed {len(df_results)} amino acids")
print(df_results.head(10).to_string(index=False))

# ============================================
# 7. CREATE THESIS PLOTS
# ============================================
print("\nCreating thesis plots...")

# Set color palette
colors = sns.color_palette("Blues_r", 10)

# ============================================
# PLOT 1: STACKED BAR CHART (RECOMMENDED)
# ============================================
def create_bar_chart(df_results, output_dir):
    """Publication-quality stacked bar chart showing in/out degree"""
    
    fig, ax = plt.subplots(figsize=(12, 10))
    
    # Get top 15
    top_15 = df_results.nlargest(15, 'degree_total').copy()
    top_15 = top_15.sort_values('degree_total', ascending=True)  # For horizontal bars
    
    y_pos = np.arange(len(top_15))
    
    # Create stacked bars
    bars1 = ax.barh(y_pos, top_15['in_degree'], 
                    color='#2E86AB', alpha=0.85, label='In-Degree (Reactant)')
    bars2 = ax.barh(y_pos, top_15['out_degree'], 
                    color='#A23B72', alpha=0.85, left=top_15['in_degree'], 
                    label='Out-Degree (Product)')
    
    # Add total degree labels
    for i, (idx, row) in enumerate(top_15.iterrows()):
        total = row['degree_total']
        ax.text(total + 0.5, i, f'{total}', 
                va='center', fontsize=11, fontweight='bold')
    
    # Customize
    ax.set_yticks(y_pos)
    ax.set_yticklabels(top_15['amino_acid'], fontsize=13, fontweight='bold')
    ax.set_xlabel('Degree (Number of Connections)', fontsize=14, fontweight='bold')
    ax.set_title('Amino Acid Connectivity in the Cytosolic Metabolic Network',
                fontsize=16, fontweight='bold', pad=20)
    ax.legend(loc='lower right', fontsize=12, framealpha=0.9)
    ax.grid(axis='x', alpha=0.3)
    ax.set_facecolor('#f8f9fa')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    plt.tight_layout()
    
    # Save
    path = os.path.join(output_dir, 'thesis_connectivity_bar.png')
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.show()
    print(f"Bar chart saved to: {path}")

create_bar_chart(df_results, output_dir)

# ============================================
# PLOT 2: SCATTER PLOT (Degree vs Betweenness)
# ============================================
def create_scatter_plot(df_results, output_dir):
    """Publication-quality scatter plot showing degree vs betweenness"""
    
    fig, ax = plt.subplots(figsize=(12, 10))
    
    # Create scatter with size = branching factor, color = substrate diversity
    scatter = ax.scatter(
        df_results['degree_total'],
        df_results['betweenness'],
        s=df_results['branching_factor'] * 20 + 30,
        c=df_results['substrate_diversity'],
        cmap='viridis',
        alpha=0.8,
        edgecolors='black',
        linewidth=1.5,
        vmin=df_results['substrate_diversity'].min(),
        vmax=df_results['substrate_diversity'].max()
    )
    
    # Add labels
    for _, row in df_results.iterrows():
        ax.annotate(
            row['amino_acid'],
            (row['degree_total'], row['betweenness']),
            fontsize=11,
            fontweight='bold',
            xytext=(5, 5),
            textcoords='offset points',
            bbox=dict(boxstyle="round,pad=0.3", facecolor='white', alpha=0.8, edgecolor='none')
        )
    
    # Add median lines
    med_deg = df_results['degree_total'].median()
    med_bet = df_results['betweenness'].median()
    ax.axhline(y=med_bet, color='gray', linestyle='--', alpha=0.4, linewidth=1)
    ax.axvline(x=med_deg, color='gray', linestyle='--', alpha=0.4, linewidth=1)
    
    # Labels and title
    ax.set_xlabel('Total Degree (Connectivity)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Betweenness Centrality (Bridging Role)', fontsize=14, fontweight='bold')
    ax.set_title('Connectivity vs Bridging Role of Cytosolic Amino Acids',
                fontsize=16, fontweight='bold', pad=20)
    
    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('Substrate Diversity\n(Unique Precursors)', 
                   fontsize=12, fontweight='bold', rotation=270, labelpad=20)
    
    # Size legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', label='Low Branching',
               markersize=6, markerfacecolor='gray', markeredgecolor='black'),
        Line2D([0], [0], marker='o', color='w', label='Medium Branching',
               markersize=10, markerfacecolor='gray', markeredgecolor='black'),
        Line2D([0], [0], marker='o', color='w', label='High Branching',
               markersize=16, markerfacecolor='gray', markeredgecolor='black'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10, framealpha=0.9)
    
    ax.grid(alpha=0.3)
    ax.set_facecolor('#f8f9fa')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    plt.tight_layout()
    
    # Save
    path = os.path.join(output_dir, 'thesis_connectivity_scatter.png')
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.show()
    print(f"Scatter plot saved to: {path}")

create_scatter_plot(df_results, output_dir)

# ============================================
# PLOT 3: LOLLIPOP PLOT (Elegant Alternative)
# ============================================
def create_lollipop_plot(df_results, output_dir):
    """Publication-quality lollipop plot showing connectivity and branching"""
    
    fig, ax = plt.subplots(figsize=(12, 10))
    
    # Get top 20
    top_20 = df_results.nlargest(20, 'degree_total').copy()
    top_20 = top_20.sort_values('degree_total', ascending=True)
    
    y_pos = np.arange(len(top_20))
    
    # Color by branching factor
    colors = plt.cm.viridis(top_20['branching_factor'] / top_20['branching_factor'].max())
    
    # Draw stems
    for i, (idx, row) in enumerate(top_20.iterrows()):
        ax.plot([0, row['degree_total']], [i, i], 
                color='gray', alpha=0.5, linewidth=2)
    
    # Draw circles
    scatter = ax.scatter(
        top_20['degree_total'],
        y_pos,
        s=top_20['branching_factor'] * 25 + 50,
        c=top_20['branching_factor'],
        cmap='viridis',
        alpha=0.85,
        edgecolors='black',
        linewidth=1.5
    )
    
    # Add degree labels
    for i, (idx, row) in enumerate(top_20.iterrows()):
        ax.text(row['degree_total'] + 0.5, i, f"{row['degree_total']}", 
                va='center', fontsize=10, fontweight='bold')
    
    # Customize
    ax.set_yticks(y_pos)
    ax.set_yticklabels(top_20['amino_acid'], fontsize=12, fontweight='bold')
    ax.set_xlabel('Total Degree (Connectivity)', fontsize=14, fontweight='bold')
    ax.set_title('Amino Acid Connectivity with Branching Factor',
                fontsize=16, fontweight='bold', pad=20)
    
    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('Branching Factor\n(Unique Products)', 
                   fontsize=12, fontweight='bold', rotation=270, labelpad=20)
    
    ax.grid(axis='x', alpha=0.3)
    ax.set_facecolor('#f8f9fa')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    plt.tight_layout()
    
    # Save
    path = os.path.join(output_dir, 'thesis_connectivity_lollipop.png')
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.show()
    print(f"Lollipop plot saved to: {path}")

create_lollipop_plot(df_results, output_dir)

# ============================================
# 8. SAVE RESULTS
# ============================================
csv_path = os.path.join(output_dir, 'amino_acid_cytoplasmic_results.csv')
df_results.to_csv(csv_path, index=False)
print(f"\nResults saved to: {csv_path}")

# ============================================
# 9. GENERATE SUMMARY
# ============================================
summary_path = os.path.join(output_dir, 'amino_acid_summary.txt')
with open(summary_path, 'w') as f:
    f.write("="*80 + "\n")
    f.write("CYTOPLASMIC AMINO ACID CONNECTIVITY ANALYSIS\n")
    f.write("="*80 + "\n\n")
    
    f.write(f"Model: {model_path}\n")
    f.write(f"Total metabolites: {n_mets}\n")
    f.write(f"Total reactions: {n_rxns}\n")
    f.write(f"Connected metabolites: {len(connected_nodes)}\n")
    f.write(f"Amino acids analyzed: {len(df_results)}\n\n")
    
    f.write("TOP 15 MOST CONNECTED AMINO ACIDS:\n")
    f.write("-"*80 + "\n")
    f.write(f"{'Rank':<6} {'AA':<8} {'Degree':<10} {'In':<8} {'Out':<8} {'Betweenness':<14} {'Branching':<10} {'Substrates':<10}\n")
    f.write("-"*80 + "\n")
    for i, row in df_results.head(15).iterrows():
        f.write(f"{i+1:<6} {row['amino_acid']:<8} {row['degree_total']:<10} "
                f"{row['in_degree']:<8} {row['out_degree']:<8} "
                f"{row['betweenness']:<14.6f} {row['branching_factor']:<10} "
                f"{row['substrate_diversity']:<10}\n")

print(f"Summary saved to: {summary_path}")

print("\n" + "="*80)
print("ANALYSIS COMPLETE!")
print("="*80)
print(f"\nAll outputs saved to: {output_dir}")
print(f"  - Results: amino_acid_cytoplasmic_results.csv")
print(f"  - Summary: amino_acid_summary.txt")
print(f"  - Bar Chart: thesis_connectivity_bar.png")
print(f"  - Scatter Plot: thesis_connectivity_scatter.png")
print(f"  - Lollipop Plot: thesis_connectivity_lollipop.png")

print("\nRECOMMENDATION FOR THESIS:")
print("  Use the BAR CHART (thesis_connectivity_bar.png) as your main figure.")
print("  It clearly shows in-degree vs out-degree and is easy to interpret.")
print("  The scatter plot or lollipop plot can be used as supplementary figures.")